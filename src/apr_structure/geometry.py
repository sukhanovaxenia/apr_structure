#!/usr/bin/env python3
"""Generic homomeric mmCIF preparation, SASA and contacts; canonical reference mapping."""

from pathlib import Path
from collections import defaultdict
import csv, hashlib, math
import numpy as np
import freesasa
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Data.PDBData import protein_letters_3to1
from Bio.Align import PairwiseAligner
from scipy.spatial import cKDTree

AA = protein_letters_3to1
MAX = dict(
    zip(
        "ARNDCQEGHILKMFPSTWYV",
        [
            129,
            274,
            195,
            193,
            167,
            225,
            223,
            104,
            224,
            197,
            201,
            236,
            224,
            240,
            159,
            155,
            172,
            285,
            263,
            174,
        ],
    )
)
SIDE = {
    "A": "CB",
    "R": "CB CG CD NE CZ NH1 NH2",
    "N": "CB CG OD1 ND2",
    "D": "CB CG OD1 OD2",
    "C": "CB SG",
    "Q": "CB CG CD OE1 NE2",
    "E": "CB CG CD OE1 OE2",
    "G": "",
    "H": "CB CG ND1 CD2 CE1 NE2",
    "I": "CB CG1 CG2 CD1",
    "L": "CB CG CD1 CD2",
    "K": "CB CG CD CE NZ",
    "M": "CB CG SD CE",
    "F": "CB CG CD1 CD2 CE1 CE2 CZ",
    "P": "CB CG CD",
    "S": "CB OG",
    "T": "CB OG1 CG2",
    "W": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    "Y": "CB CG CD1 CD2 CE1 CE2 CZ OH",
    "V": "CB CG1 CG2",
}
BACKBONE = {"N", "CA", "C", "O", "OXT"}
BOND = {"C": 1.70, "N": 1.55, "O": 1.52, "P": 1.80, "S": 1.80}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def seqsha(s):
    return hashlib.sha256(s.encode()).hexdigest()


def write_tsv(path, rows, columns=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    cols = columns or (list(rows[0]) if rows else [])
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def sequence_map(reference, entity):
    """Use full polymer sequence; never align only the incomplete ATOM sequence."""
    if reference == entity:
        return {i: i for i in range(1, len(entity) + 1)}
    aligner = PairwiseAligner(
        mode="global",
        match_score=2,
        mismatch_score=-3,
        open_gap_score=-10,
        extend_gap_score=-0.5,
    )
    als = aligner.align(reference, entity)

    def mapping(al):
        return {
            int(j) + 1: int(i) + 1 for i, j in zip(*al.indices) if i >= 0 and j >= 0
        }

    first = mapping(als[0])
    for k, al in enumerate(als):
        if k > 100:
            raise ValueError(
                "Too many equally optimal mappings; manual mapping required"
            )
        if mapping(al) != first:
            raise ValueError("Ambiguous full-polymer mapping; manual mapping required")
    bad = [
        (j, i, entity[j - 1], reference[i - 1])
        for j, i in first.items()
        if entity[j - 1] != reference[i - 1]
    ]
    if bad or len(first) != len(entity):
        raise ValueError(
            f"Noncanonical polymer/tag: mismatches={bad}; mapped={len(first)}/{len(entity)}. Curate separately."
        )
    return first


def prepare(spec, cfg, reference):
    d = MMCIF2Dict(str(spec["file"]))
    ref = reference
    if any(t != "polypeptide(L)" for t in d["_entity_poly.type"]):
        raise ValueError(
            "Built-in backend supports protein homomers only; use precomputed context tables for RNA/DNA/heteropolymer assemblies"
        )
    seqs = {
        e: "".join(s.split())
        for e, s, t in zip(
            d["_entity_poly.entity_id"],
            d["_entity_poly.pdbx_seq_one_letter_code_can"],
            d["_entity_poly.type"],
        )
        if t == "polypeptide(L)"
    }
    mappings = {e: sequence_map(ref, s) for e, s in seqs.items()}
    cols = {k[11:]: v for k, v in d.items() if k.startswith("_atom_site.")}
    n = len(cols["id"])
    models = set(cols.get("pdbx_PDB_model_num", ["1"] * n))
    if models != {"1"}:
        raise ValueError(f"Expected one assembly coordinate model, got {models}")
    grouped = defaultdict(list)
    for i in range(n):
        a = {k: v[i] for k, v in cols.items()}
        if a["type_symbol"] in ("H", "D") or a["label_comp_id"] in ("HOH", "DOD"):
            continue
        key = (
            a["label_asym_id"],
            a["auth_seq_id"],
            a.get("pdbx_PDB_ins_code", "?"),
            a["label_comp_id"],
        )
        grouped[key].append(a)
    prot_chains = sorted(
        {k[0] for k, v in grouped.items() if v[0]["label_entity_id"] in mappings}
    )
    if len(prot_chains) != spec["expected_chains"]:
        raise ValueError(
            f"Assembly chain count {len(prot_chains)} != {spec['expected_chains']}"
        )
    if len(prot_chains) > 25:
        raise ValueError(
            "PDB export supports at most 25 protein chains (A-Y); use external tables/mapping for larger assemblies"
        )
    chainmap = {c: chr(65 + i) for i, c in enumerate(prot_chains)}
    atoms = []
    residues = []
    ligands = []
    selected_ligands = []
    classifier = freesasa.Classifier()
    for key, aa in grouped.items():
        labels = sorted(
            {a["label_alt_id"] for a in aa if a["label_alt_id"] not in (".", "?")}
        )
        # One conformer per residue. Blank atoms are shared; ties prefer A then lexical order.
        chosen = (
            sorted(
                labels,
                key=lambda x: (
                    -np.mean(
                        [float(a["occupancy"]) for a in aa if a["label_alt_id"] == x]
                    ),
                    x != "A",
                    x,
                ),
            )[0]
            if labels
            else ""
        )
        keep = [
            a
            for a in aa
            if a["label_alt_id"] in (".", "?", chosen) and float(a["occupancy"]) > 0
        ]
        a0 = aa[0]
        entity = a0["label_entity_id"]
        isprot = entity in mappings
        if not isprot:
            ligand = {
                "label_chain": key[0],
                "auth_chain": a0["auth_asym_id"],
                "auth_resi": key[1],
                "resname": key[3],
                "atoms": len(keep),
                "altloc": chosen,
                "min_occupancy": min((float(x["occupancy"]) for x in keep), default=0),
                "included": key[3] in cfg["sasa"]["keep_ligands"],
            }
            ligands.append(ligand)
            if not ligand["included"]:
                continue
            li = len(selected_ligands)
            selected_ligands.append(ligand)
        else:
            if key[3] not in AA:
                raise ValueError(
                    f"Nonstandard protein residue {key}; require explicit chemistry policy"
                )
            pos = mappings[entity][int(a0["label_seq_id"])]
            one = AA[key[3]]
            if one != ref[pos - 1]:
                raise ValueError(
                    f"ATOM residue differs from canonical reference: {key} -> {pos}"
                )
            names = {a["label_atom_id"] for a in keep}
            expected = set(("N CA C O " + SIDE[one]).split())
            missing = sorted(expected - names)
            occupancy = min((float(a["occupancy"]) for a in keep), default=0)
            b = float(np.mean([float(a["B_iso_or_equiv"]) for a in keep]))
            residues.append(
                {
                    "chain": chainmap[key[0]],
                    "label_chain": key[0],
                    "auth_chain": a0["auth_asym_id"],
                    "auth_resi": key[1],
                    "icode": key[2] if key[2] not in (".", "?") else "",
                    "label_seq_id": int(a0["label_seq_id"]),
                    "uniprot_pos": pos,
                    "aa": one,
                    "resname": key[3],
                    "missing_atoms": ",".join(missing),
                    "altloc": chosen,
                    "min_occupancy": occupancy,
                    "b_or_plddt": b,
                    "eligible": not missing
                    and occupancy >= cfg["quality"]["minimum_occupancy"]
                    and (
                        spec["source"] != "alphafold"
                        or b >= cfg["quality"]["minimum_plddt"]
                    ),
                }
            )
            ri = len(residues) - 1
        names = []
        for a in keep:
            name = a["label_atom_id"]
            element = a["type_symbol"]
            names.append(name)
            rad = classifier.radius(key[3], name) if isprot else BOND.get(element, -1)
            if rad <= 0:
                raise ValueError(f"Unknown radius {key}/{name}/{element}")
            atoms.append(
                {
                    "residue": ri if isprot else -1,
                    "ligand": -1 if isprot else li,
                    "name": name,
                    "element": element,
                    "xyz": [float(a[z]) for z in ("Cartn_x", "Cartn_y", "Cartn_z")],
                    "radius": rad,
                    "occupancy": float(a["occupancy"]),
                    "b": float(a["B_iso_or_equiv"]),
                }
            )
        if len(names) != len(set(names)):
            raise ValueError(f"Duplicate atom names after conformer selection: {key}")
    if len({(r["chain"], r["uniprot_pos"]) for r in residues}) != len(residues):
        raise ValueError("Nonunique residue mapping")
    audit = {
        "structure": spec["id"],
        "source": spec["source"],
        "raw_sha256": sha(spec["file"]),
        "sequence_sha256": seqsha(ref),
        "chains": chainmap,
        "n_residues": len(residues),
        "eligible_residues": sum(r["eligible"] for r in residues),
        "n_atoms": len(atoms),
        "ligands": ligands,
        "missing_positions": {
            c: sorted(
                set(range(1, len(ref) + 1))
                - {r["uniprot_pos"] for r in residues if r["chain"] == c}
            )
            for c in chainmap.values()
        },
        "assembly_operations": None,
    }
    audit["assembly_operations"] = {
        k: d.get(k)
        for k in [
            "_pdbx_struct_assembly.id",
            "_pdbx_struct_assembly.details",
            "_pdbx_struct_assembly_gen.oper_expression",
        ]
    }
    return ref, residues, atoms, selected_ligands, audit


def sasa(atoms, indices, cfg, algorithm="lr"):
    idx = list(indices)
    if algorithm == "sr":
        # Independent Fibonacci-sphere SR implementation. The installed FreeSASA SR
        # failed an isolated-sphere control; do not use that engine for validation.
        xyz = np.array([atoms[i]["xyz"] for i in idx], float)
        radii = (
            np.array([atoms[i]["radius"] for i in idx]) + cfg["sasa"]["probe_radius"]
        )
        count = cfg["sasa"]["sr_points"]
        k = np.arange(count, dtype=float)
        z = 1 - 2 * (k + 0.5) / count
        theta = k * math.pi * (3 - math.sqrt(5))
        rho = np.sqrt(1 - z * z)
        unit = np.column_stack([rho * np.cos(theta), rho * np.sin(theta), z])
        tree = cKDTree(xyz)
        answer = {}
        for j, i in enumerate(idx):
            surface = xyz[j] + unit * radii[j]
            stree = cKDTree(surface)
            exposed = np.ones(count, dtype=bool)
            neighbors = tree.query_ball_point(xyz[j], radii[j] + radii.max())
            for other in neighbors:
                if (
                    other == j
                    or np.linalg.norm(xyz[j] - xyz[other]) >= radii[j] + radii[other]
                ):
                    continue
                hidden = stree.query_ball_point(xyz[other], radii[other])
                exposed[hidden] = False
                if not exposed.any():
                    break
            answer[i] = float(4 * math.pi * radii[j] ** 2 * exposed.mean())
        return answer
    params = {
        "algorithm": freesasa.LeeRichards
        if algorithm == "lr"
        else freesasa.ShrakeRupley,
        "probe-radius": cfg["sasa"]["probe_radius"],
        "n-points": cfg["sasa"]["sr_points"],
        "n-slices": cfg["sasa"]["lr_slices"],
        "n-threads": 1,
    }
    result = freesasa.calcCoord(
        [v for i in idx for v in atoms[i]["xyz"]],
        [atoms[i]["radius"] for i in idx],
        freesasa.Parameters(params),
    )
    return {i: result.atomArea(j) for j, i in enumerate(idx)}


def aggregate(areas, atoms, n):
    total = np.zeros(n)
    sc = np.zeros(n)
    bb = np.zeros(n)
    for i, area in areas.items():
        a = atoms[i]
        r = a["residue"]
        if r < 0:
            continue
        total[r] += area
        if a["name"] in BACKBONE:
            bb[r] += area
        else:
            sc[r] += area
    return total, sc, bb


def write_pdb(path, atoms, residues, ligands, indices):
    """Analysis copy uses canonical numbering and unique A-Y chain IDs; raw is immutable."""
    if len(indices) > 99999 or any(r["uniprot_pos"] > 9999 for r in residues):
        raise ValueError("Structure exceeds supported PDB export limits")
    lines = [
        "HEADER    APR STRUCTURE COPY; SEE MAPPING TSV",
        "CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1           1",
    ]
    # Unit cell is a parser placeholder, never used to generate crystal mates.
    prev = None
    for serial, i in enumerate(indices, 1):
        a = atoms[i]
        ri = a["residue"]
        if ri >= 0:
            r = residues[ri]
            chain = r["chain"]
            num = r["uniprot_pos"]
            rn = r["resname"]
            record = "ATOM"
        else:
            chain = "Z"
            num = 500 + a["ligand"]
            rn = ligands[a["ligand"]]["resname"]
            record = "HETATM"
        if prev is not None and chain != prev:
            lines.append("TER")
        prev = chain
        x, y, z = a["xyz"]
        name = a["name"]
        atomname = f" {name:<3}" if len(name) < 4 else name[:4]
        lines.append(
            f"{record:<6}{serial:5d} {atomname} {rn:>3} {chain}{num:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{a['occupancy']:6.2f}{a['b']:6.2f}          {a['element']:>2}"
        )
    lines.extend(["TER", "END"])
    Path(path).write_text("\n".join(lines) + "\n")


def contacts(atoms, residues, cutoff, exclude):
    idx = [i for i, a in enumerate(atoms) if a["residue"] >= 0]
    pairs = cKDTree([atoms[i]["xyz"] for i in idx]).query_pairs(
        cutoff, output_type="ndarray"
    )
    counts = defaultdict(lambda: [0, float("inf")])
    for x, y in pairs:
        ax, ay = atoms[idx[x]], atoms[idx[y]]
        i, j = ax["residue"], ay["residue"]
        if i == j:
            continue
        if i > j:
            i, j = j, i
        r, s = residues[i], residues[j]
        if (
            r["chain"] == s["chain"]
            and abs(r["uniprot_pos"] - s["uniprot_pos"]) <= exclude
        ):
            continue
        q = counts[i, j]
        q[0] += 1
        q[1] = min(q[1], float(np.linalg.norm(np.array(ax["xyz"]) - ay["xyz"])))
    return [
        {
            "i": i,
            "j": j,
            "chain_i": residues[i]["chain"],
            "pos_i": residues[i]["uniprot_pos"],
            "chain_j": residues[j]["chain"],
            "pos_j": residues[j]["uniprot_pos"],
            "kind": "intra"
            if residues[i]["chain"] == residues[j]["chain"]
            else "inter",
            "atom_pairs": v[0],
            "min_distance": v[1],
        }
        for (i, j), v in sorted(counts.items())
    ]
