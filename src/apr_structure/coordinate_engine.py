"""Optional coordinate backend; accepts a supplied biological assembly, not an ASU guess."""

import json, subprocess, datetime
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from .geometry import MAX, aggregate, contacts, prepare, sasa, write_pdb, write_tsv


def run_dssp(pdb, out, residues, exe):
    if not exe:
        return {}, {"status": "not_run", "reason": "mkdssp not found"}
    proc = subprocess.run(
        [exe, "--output-format=dssp", str(pdb), str(out)],
        capture_output=True,
        text=True,
        timeout=300,
    )
    log = {
        "command": [exe, "--output-format=dssp", str(pdb), str(out)],
        "returncode": proc.returncode,
        "stderr": proc.stderr,
        "stdout": proc.stdout,
    }
    if proc.returncode or not out.exists():
        return {}, dict(log, status="failed")
    records = {}
    started = False
    for line in out.read_text().splitlines():
        if "  #  RESIDUE AA STRUCTURE" in line:
            started = True
            continue
        if not started or len(line) < 115 or line[13] == "!":
            continue
        idx = int(line[:5])
        pos = int(line[5:10])
        chain = line[11]
        aa = line[13]
        if aa.islower():
            aa = "C"
        records[chain, pos] = {
            "dssp_index": idx,
            "aa": aa,
            "ss": line[16].strip() or "C",
            "bp1": int(line[25:29]),
            "bp2": int(line[29:33]),
            "hbonds": [
                (int(line[38:45]), float(line[46:50])),
                (int(line[50:56]), float(line[57:61])),
                (int(line[61:67]), float(line[68:72])),
                (int(line[72:78]), float(line[79:83])),
            ],
        }
    expected = {(r["chain"], r["uniprot_pos"]): r["aa"] for r in residues}
    if not records:
        raise ValueError(f"Empty DSSP output {out}")
    for key, r in records.items():
        if key not in expected or r["aa"] != expected[key]:
            raise ValueError(f"DSSP residue mapping mismatch {key}")
    eligible = {
        (r["chain"], r["uniprot_pos"])
        for r in residues
        if not set(r["missing_atoms"].split(",")) & {"N", "CA", "C", "O"}
    }
    cov = len(eligible & records.keys()) / len(eligible)
    if cov < 0.95:
        raise ValueError(f"DSSP backbone coverage only {cov:.3f}")
    return records, dict(
        log, status="computed", residues=len(records), backbone_coverage=cov
    )


def backbone_hbonds(atoms, residues):
    """Kabsch-Sander electrostatic proxy; reconstructed H, no protonation/water claims."""
    coord = defaultdict(dict)
    for a in atoms:
        if a["residue"] >= 0:
            coord[a["residue"]][a["name"]] = np.array(a["xyz"])
    lookup = {(r["chain"], r["uniprot_pos"]): i for i, r in enumerate(residues)}
    acceptors = [i for i in coord if {"C", "O"} <= coord[i].keys()]
    if not acceptors:
        return []
    tree = cKDTree([coord[i]["O"] for i in acceptors])
    out = []
    for i, r in enumerate(residues):
        p = lookup.get((r["chain"], r["uniprot_pos"] - 1))
        v = coord[i]
        if (
            p is None
            or r["aa"] == "P"
            or "N" not in v
            or not {"C", "O"} <= coord[p].keys()
        ):
            continue
        N = v["N"]
        Cprev = coord[p]["C"]
        Oprev = coord[p]["O"]
        if np.linalg.norm(N - Cprev) > 1.8:
            continue
        H = N + (Cprev - Oprev) / np.linalg.norm(Cprev - Oprev)
        for k in tree.query_ball_point(N, 5.2):
            j = acceptors[k]
            s = residues[j]
            if (
                r["chain"] == s["chain"]
                and abs(r["uniprot_pos"] - s["uniprot_pos"]) <= 1
            ):
                continue
            C, O = coord[j]["C"], coord[j]["O"]
            ds = [
                np.linalg.norm(O - N),
                np.linalg.norm(C - H),
                np.linalg.norm(O - H),
                np.linalg.norm(C - N),
            ]
            if min(ds) < 0.5:
                continue
            energy = 27.888 * (1 / ds[0] + 1 / ds[1] - 1 / ds[2] - 1 / ds[3])
            if energy < -0.5:
                out.append(
                    {
                        "donor_i": i,
                        "acceptor_i": j,
                        "donor_chain": r["chain"],
                        "donor_pos": r["uniprot_pos"],
                        "acceptor_chain": s["chain"],
                        "acceptor_pos": s["uniprot_pos"],
                        "energy_kcal_mol_proxy": max(-9.9, energy),
                        "kind": "intra" if r["chain"] == s["chain"] else "inter",
                    }
                )
    return out


def strand_table(records, residues, hbonds):
    byidx = {r["dssp_index"]: k for k, r in records.items()}
    runs = []
    membership = {}
    for ch in sorted({r["chain"] for r in residues}):
        pos = sorted(p for c, p in records if c == ch and records[c, p]["ss"] == "E")
        run = []
        for p in pos:
            if run and p != run[-1] + 1:
                runs.append((ch, run))
                run = []
            run.append(p)
        if run:
            runs.append((ch, run))
    for k, (ch, ps) in enumerate(runs):
        for p in ps:
            membership[ch, p] = k
    out = []
    for k, (ch, ps) in enumerate(runs):
        interior = ps[1:-1]
        neighbors = []
        degree = []
        nh = []
        for p in interior:
            rr = records[ch, p]
            ns = {
                membership[byidx[bp]]
                for bp in (rr["bp1"], rr["bp2"])
                if bp in byidx
                and byidx[bp] in membership
                and membership[byidx[bp]] != k
            }
            neighbors.extend(ns)
            degree.append(len(ns))
            nh.append(
                sum(
                    (x["donor_chain"], x["donor_pos"]) == (ch, p)
                    or (x["acceptor_chain"], x["acceptor_pos"]) == (ch, p)
                    for x in hbonds
                )
            )
        one_fraction = float(np.mean(np.array(degree) == 1)) if degree else None
        out.append(
            {
                "strand_id": f"{ch}_S{k + 1}",
                "chain": ch,
                "start": ps[0],
                "end": ps[-1],
                "length": len(ps),
                "interior_n": len(interior),
                "partner_strand_count": len(set(neighbors)),
                "fraction_interior_one_partner_strand": one_fraction,
                "mean_interior_backbone_hbonds_proxy": float(np.mean(nh))
                if nh
                else None,
                "edge_candidate": bool(
                    len(ps) >= 4 and one_fraction is not None and one_fraction >= 0.5
                ),
                "interpretation": "topological candidate; inspect both faces, caps, solvent exposure and uncertainty",
            }
        )
    return out


def analyze(spec, cfg, dssp, reference, out):
    sid = spec["id"]
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    if spec.get("excluded_reason"):
        (out / "status.json").write_text(
            json.dumps(
                {"status": "excluded", "reason": spec["excluded_reason"]}, indent=2
            )
        )
        return
    ref, res, atoms, lig, audit = prepare(spec, cfg, reference)
    n = len(res)
    protein = [i for i, a in enumerate(atoms) if a["residue"] >= 0]
    chains = sorted({r["chain"] for r in res})
    ci = {
        ch: [i for i in protein if res[atoms[i]["residue"]]["chain"] == ch]
        for ch in chains
    }
    # Assign each retained cofactor to its closest protein chain; preserve audit.
    owner = {}
    for li, L in enumerate(lig):
        xyz = np.array([a["xyz"] for a in atoms if a["ligand"] == li])
        dd = {
            ch: float(np.min(cKDTree([atoms[i]["xyz"] for i in ci[ch]]).query(xyz)[0]))
            for ch in chains
        }
        owner[li] = min(dd, key=dd.get)
        L["owner_chain"] = owner[li]
        L["chain_min_distances"] = dd
    metrics = {}
    contexts = {}
    for ch in chains:
        contexts[f"mono_{ch}_protein"] = ci[ch]
        contexts[f"mono_{ch}_ligand"] = ci[ch] + [
            i
            for i, a in enumerate(atoms)
            if a["ligand"] >= 0 and owner[a["ligand"]] == ch
        ]
    if len(chains) > 1:
        contexts["assembly_protein"] = protein
        contexts["assembly_ligand"] = list(range(len(atoms)))
    for name, idx in contexts.items():
        print(sid, name, flush=True)
        for alg in ["lr", "sr"]:
            area = sasa(atoms, idx, cfg, alg)
            metrics[name, alg] = aggregate(area, atoms, n)
        if (
            name == "assembly_ligand"
            or name.startswith("mono_")
            and name.endswith("ligand")
            or name == "assembly_protein"
        ):
            write_pdb(out / f"{name}.pdb", atoms, res, lig, idx)
    rows = []
    for i, r in enumerate(res):
        rr = dict(r, protein=spec["protein"], structure=sid, source=spec["source"])
        for state in ["mono_protein", "mono_ligand"] + (
            ["assembly_protein", "assembly_ligand"] if len(chains) > 1 else []
        ):
            name = state.replace("mono_", f"mono_{r['chain']}_")
            for alg in ["lr", "sr"]:
                total, sc, bb = metrics[name, alg]
                rr[f"{state}_sasa_{alg}"] = float(total[i])
                rr[f"{state}_rsa_{alg}"] = float(total[i] / MAX[r["aa"]])
                if alg == "lr":
                    rr[f"{state}_sidechain_sasa"] = float(sc[i])
                    rr[f"{state}_backbone_sasa"] = float(bb[i])
        if len(chains) > 1:
            rr["delta_sasa_oligomer"] = (
                rr["mono_protein_sasa_lr"] - rr["assembly_protein_sasa_lr"]
            )
            rr["delta_rsa_oligomer"] = rr["delta_sasa_oligomer"] / MAX[r["aa"]]
            rr["delta_sasa_ligand_assembly"] = (
                rr["assembly_protein_sasa_lr"] - rr["assembly_ligand_sasa_lr"]
            )
            if (
                rr["delta_sasa_oligomer"] < -0.2
                or rr["delta_sasa_ligand_assembly"] < -0.2
            ):
                raise ValueError("SASA monotonicity violated")
        rr["delta_sasa_ligand_mono"] = (
            rr["mono_protein_sasa_lr"] - rr["mono_ligand_sasa_lr"]
        )
        ca = [a["xyz"] for a in atoms if a["residue"] == i and a["name"] == "CA"]
        for k, v in zip(["ca_x", "ca_y", "ca_z"], ca[0] if ca else [None] * 3):
            rr[k] = v
        rows.append(rr)
    cont = contacts(
        atoms,
        res,
        cfg["contacts"]["cutoff_angstrom"],
        cfg["contacts"]["exclude_same_chain_sequence_separation_le"],
    )
    hb = backbone_hbonds(atoms, res)
    dlogs = {}
    # DSSP on protein-only canonical-coordinate copies, including explicit monomer contexts.
    contexts_dssp = {"assembly": protein} if len(chains) > 1 else {}
    contexts_dssp.update({f"mono_{ch}": ci[ch] for ch in chains})
    allstrands = []
    for ctx, idx in contexts_dssp.items():
        pp = out / f"{ctx}_dssp_input.pdb"
        write_pdb(pp, atoms, res, lig, idx)
        rr = [r for r in res if ctx == "assembly" or r["chain"] == ctx[5:]]
        rec, log = run_dssp(pp, out / f"{ctx}.dssp", rr, dssp)
        dlogs[ctx] = log
        for row in rows:
            if ctx != "assembly" and row["chain"] != ctx[5:]:
                continue
            val = rec.get((row["chain"], row["uniprot_pos"]))
            row["ss_assembly" if ctx == "assembly" else "ss_mono"] = (
                val["ss"] if val else "NA"
            )
        strands = strand_table(
            rec,
            rr,
            hb if ctx == "assembly" else [x for x in hb if x["kind"] == "intra"],
        )
        for x in strands:
            x["context"] = ctx
        allstrands += strands
    # Counts have explicit units: unique residues and heavy-atom pairs.
    for i, row in enumerate(rows):
        for kind in ["intra", "inter"]:
            cc = [x for x in cont if x["kind"] == kind and i in (x["i"], x["j"])]
            row[f"{kind}_contact_residues"] = len(cc)
            row[f"{kind}_contact_atom_pairs"] = sum(x["atom_pairs"] for x in cc)
            row[f"{kind}_backbone_hbonds_proxy"] = sum(
                x["kind"] == kind and i in (x["donor_i"], x["acceptor_i"]) for x in hb
            )
        row["eligible"] = bool(row["eligible"])
        if spec["source"] == "alphafold":
            row["plddt"] = row["b_or_plddt"]
        else:
            row["b_factor"] = row["b_or_plddt"]
    pair = []
    for j, ch1 in enumerate(chains):
        for ch2 in chains[j + 1 :]:
            aa = sasa(atoms, ci[ch1] + ci[ch2], cfg, "lr")
            pair_total = sum(aa.values())
            solo = sum(metrics[f"mono_{ch1}_protein", "lr"][0]) + sum(
                metrics[f"mono_{ch2}_protein", "lr"][0]
            )
            cc = [x for x in cont if {x["chain_i"], x["chain_j"]} == {ch1, ch2}]
            pair.append(
                {
                    "chain_i": ch1,
                    "chain_j": ch2,
                    "total_surface_loss_A2": float(solo - pair_total),
                    "interface_area_half_loss_A2": float((solo - pair_total) / 2),
                    "unique_residue_pairs": len(cc),
                    "heavy_atom_pairs": sum(x["atom_pairs"] for x in cc),
                }
            )
    summary = []
    for ch in chains:
        rr = [r for r in rows if r["chain"] == ch]
        eligible = [r for r in rr if r["eligible"]]
        x = {
            "structure": sid,
            "protein": spec["protein"],
            "chain": ch,
            "role": spec["role"],
            "observed_residues": len(rr),
            "eligible_residues": len(eligible),
            "retained_ligand": sum(x["owner_chain"] == ch for x in lig),
        }
        states = ["mono_protein", "mono_ligand"] + (
            ["assembly_protein", "assembly_ligand"] if len(chains) > 1 else []
        )
        for state in states:
            x[f"{state}_total_sasa_A2"] = sum(r[f"{state}_sasa_lr"] for r in rr)
            x[f"{state}_mean_rsa_eligible"] = float(
                np.mean([r[f"{state}_rsa_lr"] for r in eligible])
            )
            x[f"{state}_buried_fraction_025"] = float(
                np.mean([r[f"{state}_rsa_lr"] < 0.25 for r in eligible])
            )
            x[f"{state}_mean_abs_lr_sr_rsa"] = float(
                np.mean([abs(r[f"{state}_rsa_lr"] - r[f"{state}_rsa_sr"]) for r in rr])
            )
        summary.append(x)
    write_tsv(out / "residues.tsv", rows)
    write_tsv(out / "contacts.tsv", cont)
    write_tsv(out / "backbone_hbonds.tsv", hb)
    write_tsv(
        out / "strands.tsv",
        allstrands,
        [
            "strand_id",
            "chain",
            "start",
            "end",
            "length",
            "interior_n",
            "partner_strand_count",
            "fraction_interior_one_partner_strand",
            "mean_interior_backbone_hbonds_proxy",
            "edge_candidate",
            "interpretation",
            "context",
        ],
    )
    write_tsv(
        out / "interfaces.tsv",
        pair,
        [
            "chain_i",
            "chain_j",
            "total_surface_loss_A2",
            "interface_area_half_loss_A2",
            "unique_residue_pairs",
            "heavy_atom_pairs",
        ],
    )
    write_tsv(out / "summary.tsv", summary)
    audit["retained_ligands"] = lig
    audit["dssp"] = dlogs
    audit["parameters"] = cfg
    audit["status"] = "computed"
    audit["time_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
    audit["apr_status"] = "not_analyzed_here"
    (out / "status.json").write_text(json.dumps(audit, indent=2))
    return summary
