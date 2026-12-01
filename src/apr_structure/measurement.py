"""Optional first-stage measurements for new protein homomers."""

import shutil
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from .io import read_config, read_fasta, resolve, write_tsv, write_json
from .geometry import prepare
from .coordinate_engine import analyze


def enrich(spec, parameters, reference, directory):
    _, residues, atoms, ligands, _ = prepare(spec, parameters, reference)
    data = pd.read_csv(directory / "residues.tsv", sep="\t", keep_default_na=False)
    hb_path = directory / "backbone_hbonds.tsv"
    hb = (
        pd.read_csv(hb_path, sep="\t")
        if hb_path.stat().st_size > 2
        else pd.DataFrame(columns=["kind", "donor_i", "acceptor_i"])
    )
    coordinates = {i: {} for i in range(len(residues))}
    for atom in atoms:
        if atom["residue"] >= 0:
            coordinates[atom["residue"]][atom["name"]] = np.array(atom["xyz"])
    lookup = {(r["chain"], r["uniprot_pos"]): i for i, r in enumerate(residues)}
    incomplete = {i for i, r in enumerate(residues) if r["missing_atoms"]}
    bad_atoms = [a["xyz"] for a in atoms if a["residue"] in incomplete]
    tree = cKDTree(bad_atoms) if bad_atoms else None
    for i, row in enumerate(residues):
        prev = lookup.get((row["chain"], row["uniprot_pos"] - 1))
        xyz = coordinates[i]
        donor = (
            prev is not None
            and row["aa"] != "P"
            and "N" in xyz
            and {"C", "O"} <= coordinates[prev].keys()
            and np.linalg.norm(xyz["N"] - coordinates[prev]["C"]) <= 1.8
        )
        acceptor = {"C", "O"} <= xyz.keys()
        data.loc[i, "bb_NH_available"] = bool(donor)
        data.loc[i, "bb_CO_available"] = bool(acceptor)
        for context in ["mono"] + (["assembly"] if spec["expected_chains"] > 1 else []):
            selected = hb[hb.kind == "intra"] if context == "mono" else hb
            occupied = int(bool(donor) and (selected.donor_i == i).any()) + int(
                bool(acceptor) and (selected.acceptor_i == i).any()
            )
            capacity = int(bool(donor)) + int(acceptor)
            data.loc[i, f"{context}_bb_site_saturation_proxy"] = (
                occupied / capacity if capacity else np.nan
            )
        data.loc[i, "near_incomplete_residue_5A"] = bool(
            tree and any(tree.query_ball_point(x, 5) for x in xyz.values())
        )
        data.loc[i, "near_sequence_gap_2res"] = any(
            (row["chain"], p) not in lookup
            for p in range(
                max(1, row["uniprot_pos"] - 2),
                min(len(reference), row["uniprot_pos"] + 2) + 1,
            )
        )
    data.to_csv(directory / "residues.tsv", sep="\t", index=False)
    contacts = []
    for li, ligand in enumerate(ligands):
        xyz = np.array([a["xyz"] for a in atoms if a["ligand"] == li])
        for i, row in enumerate(residues):
            if not coordinates[i] or not len(xyz):
                continue
            distances = cdist(np.array(list(coordinates[i].values())), xyz)
            if (distances <= 5).any():
                contacts.append(
                    dict(
                        ligand_index=li,
                        resname=ligand["resname"],
                        protein_chain=row["chain"],
                        uniprot_pos=row["uniprot_pos"],
                        aa=row["aa"],
                        minimum_distance=float(distances.min()),
                        heavy_atom_pairs_within_5A=int((distances <= 5).sum()),
                        interpretation="proximity_not_H_bond",
                    )
                )
    write_tsv(
        directory / "ligand_contacts.tsv",
        contacts,
        [
            "ligand_index",
            "resname",
            "protein_chain",
            "uniprot_pos",
            "aa",
            "minimum_distance",
            "heavy_atom_pairs_within_5A",
            "interpretation",
        ],
    )


def measure(config_path, dssp=None, selected=None, overwrite=False):
    cfg = read_config(config_path)
    refs = read_fasta(resolve(cfg, cfg["reference_fasta"]))
    selected = set(selected or [s["id"] for s in cfg["structures"]])
    if selected - {s["id"] for s in cfg["structures"]}:
        raise ValueError("Unknown --structure ID")
    for original in cfg["structures"]:
        if original["id"] not in selected:
            continue
        if not original.get("mmcif"):
            raise ValueError(
                "Raw measurement requires mmcif in each selected structure"
            )
        if not original.get("assembly_description"):
            raise ValueError(
                "Describe the supplied assembly or monomer; biological assembly is not inferred"
            )
        directory = resolve(cfg, original["metrics_dir"])
        if directory.exists() and any(directory.iterdir()):
            marker = directory / "measurement_state.json"
            if not overwrite or not marker.exists():
                raise ValueError(
                    "Use a fresh metrics_dir; --overwrite only replaces this backend’s own output"
                )
            shutil.rmtree(directory)
        directory.mkdir(parents=True, exist_ok=True)
        write_json(
            directory / "measurement_state.json",
            dict(tool="apr-structure", status="running"),
        )
        spec = dict(
            original,
            file=str(resolve(cfg, original["mmcif"])),
            role="configured_structure",
        )
        parameters = dict(
            quality=dict(minimum_occupancy=0.95, minimum_plddt=70),
            sasa=dict(
                probe_radius=1.4,
                sr_points=2000,
                lr_slices=100,
                keep_ligands=original.get("keep_ligands", []),
            ),
            contacts=dict(
                cutoff_angstrom=5.0, exclude_same_chain_sequence_separation_le=2
            ),
        )
        for key in parameters:
            parameters[key].update(cfg.get(key, {}))
        parameters["sasa"]["keep_ligands"] = original.get("keep_ligands", [])
        try:
            analyze(spec, parameters, dssp, refs[spec["protein"]], directory)
            enrich(spec, parameters, refs[spec["protein"]], directory)
            source = directory / (
                "assembly_ligand.pdb"
                if spec["expected_chains"] > 1
                else "mono_A_ligand.pdb"
            )
            shutil.copy2(source, directory / "coordinates.pdb")
            write_json(
                directory / "measurement_state.json",
                dict(tool="apr-structure", status="complete"),
            )
        except Exception as exc:
            write_json(
                directory / "measurement_state.json",
                dict(tool="apr-structure", status="failed", error=str(exc)),
            )
            raise
