"""Export protein-specific PyMOL views with verified coordinate mapping."""

import os
import re
import shutil
from pathlib import Path
from .io import resolve, write_json, write_tsv

APR_COLORS = [
    "tv_orange",
    "magenta",
    "cyan",
    "yellow",
    "salmon",
    "lime",
    "violet",
    "wheat",
]

THREE = dict(
    zip(
        "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
        "ARNDCQEGHILKMFPSTWYV",
    )
)


def pdb_residues(path):
    records = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            key = (line[21].strip(), line[22:26].strip() + line[26].strip())
            aa = THREE.get(line[17:20].strip())
            if key in records and records[key] != aa:
                raise ValueError("Ambiguous display coordinates")
            records[key] = aa
    return records


def generate_views(cfg, structures, calls, out):
    target = out / "pymol"
    target.mkdir(parents=True, exist_ok=True)
    shutil.copy2(Path(__file__).with_name("pymol_viewer.py"), target / "viewer.py")
    commands = ["run viewer.py"]
    manifest = []
    for structure in structures:
        spec = structure["spec"]
        sid = spec["id"]
        pid = spec["protein"]
        if not spec.get("coordinates"):
            manifest.append(dict(structure=sid, status="not_generated_no_coordinates"))
            continue
        coordinates = resolve(cfg, spec["coordinates"])
        if coordinates.suffix.lower() != ".pdb":
            raise ValueError(
                "PyMOL display currently requires a PDB plus explicit/canonical mapping"
            )
        available = pdb_residues(coordinates)
        mapping = {}
        if spec.get("coordinate_map"):
            import csv

            with resolve(cfg, spec["coordinate_map"]).open() as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    key = (row["chain"], int(row["position"]))
                    if key in mapping:
                        raise ValueError("Duplicate coordinate-map key")
                    mapping[key] = (row["display_chain"], row["display_resi"])
        elif spec.get("coordinate_numbering") != "canonical":
            raise ValueError(
                "Declare canonical display numbering or provide coordinate_map"
            )
        rows = []
        for row in structure["data"].to_dict("records"):
            key = (row["chain"], row["position"])
            display = (
                mapping.get(key, key)
                if not spec.get("coordinate_map")
                else mapping[key]
            )
            chain, resi = str(display[0]), str(display[1])
            if not re.fullmatch(r"[A-Za-z0-9]", chain) or not re.fullmatch(
                r"-?\d+[A-Za-z]?", resi
            ):
                raise ValueError("Unsupported display chain/residue identifier")
            if available.get((chain, resi)) != row["aa"]:
                raise ValueError(
                    f"Display-coordinate mapping mismatch: {sid} {key} -> {display}"
                )
            import math

            rows.append(
                dict(
                    chain=row["chain"],
                    position=row["position"],
                    display_chain=chain,
                    display_resi=resi,
                    rsa=float(row["rsa_native"])
                    if math.isfinite(row["rsa_native"])
                    else None,
                    interface=bool(
                        math.isfinite(row["delta_sasa_assembly"])
                        and row["delta_sasa_assembly"] >= 5
                    ),
                    eligible=bool(row["eligible"]),
                )
            )
        native_calls = [c for c in calls if c["protein"] == pid]
        view = dict(
            structure=sid,
            protein=pid,
            source=spec["source"],
            assembly_description=spec.get("assembly_description", ""),
            coordinate_file=os.path.relpath(coordinates, target),
            expected_chains=spec["expected_chains"],
            has_assembly_context=structure["native_metric"] == "rsa_assembly",
            ligand_names=spec.get("keep_ligands", []),
            residues=rows,
            aprs=[
                dict(
                    {
                        k: c[k]
                        for k in ["apr_id", "start", "end", "sequence", "confidence"]
                    },
                    color=APR_COLORS[i % len(APR_COLORS)],
                )
                for i, c in enumerate(native_calls)
            ],
            **spec.get("view", {}),
        )
        write_json(target / f"{sid}.json", view)
        write_tsv(
            target / f"{sid}_legend.tsv",
            [
                dict(selection=f"APR_{i:02d}", **call)
                for i, call in enumerate(view["aprs"], 1)
            ],
        )
        (target / f"{sid}.pml").write_text(
            f'run viewer.py\npython\nshow_structure("{sid}.json", render=False)\npython end\n'
        )
        commands.append(
            f'python\nshow_structure("{sid}.json", render=True)\npython end'
        )
        examples = (
            f"# Run from this pymol directory: pymol {sid}.pml\n"
            "# Available scenes: assembly, monomer, RSA; interface for oligomers.\n"
            "# Selectors below use mapped observed residues; absent coordinates are not invented.\n"
            "scene assembly, recall\n"
        )
        for i, call in enumerate(view["aprs"], 1):
            examples += f"# {call['apr_id']}: {call['sequence']}; {call['confidence']}; colour {call['color']}\nselect current_APR, APR_{i:02d}\nshow sticks, current_APR\nzoom current_APR, 8\n"
        (target / f"{sid}_commands.pml").write_text(examples)
        manifest.append(
            dict(
                structure=sid,
                status="generated_and_mapping_verified",
                native_calls=len(view["aprs"]),
            )
        )
    commands.append("quit")
    (target / "render_all.pml").write_text("\n".join(commands) + "\n")
    write_json(target / "view_manifest.json", manifest)
    return manifest
