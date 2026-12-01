"""Command-line interface; study configuration contains all protein-specific choices."""

import argparse
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from . import __version__
from .io import (
    read_config,
    resolve,
    read_fasta,
    import_amyloscope,
    load_structure,
    sha,
    write_json,
    write_tsv,
)


def load_study(path):
    cfg = read_config(path)
    references = read_fasta(resolve(cfg, cfg["reference_fasta"]))
    for spec in cfg["structures"]:
        if spec["protein"] not in references:
            raise ValueError("Unknown protein in structure config")
        if spec["source"] not in ("experimental", "alphafold", "predicted"):
            raise ValueError("Declare source as experimental, alphafold or predicted")
    calls, excluded = import_amyloscope(cfg, references)
    structures = [load_structure(cfg, s, references) for s in cfg["structures"]]
    return cfg, references, calls, excluded, structures


def provenance(cfg):
    paths = {
        cfg["_file"],
        resolve(cfg, cfg["reference_fasta"]),
        resolve(cfg, cfg["apr"]["regions"]),
    }
    for key in ["prediction_config", "prediction_fasta"]:
        if cfg["apr"].get(key):
            paths.add(resolve(cfg, cfg["apr"][key]))
    if cfg.get("alignment"):
        paths.add(resolve(cfg, cfg["alignment"]))
    for spec in cfg["structures"]:
        paths.update(resolve(cfg, spec["metrics_dir"]).glob("*.tsv"))
        status = resolve(cfg, spec["metrics_dir"]) / "status.json"
        if status.exists():
            paths.add(status)
        for key in ["coordinates", "coordinate_map"]:
            if spec.get(key):
                paths.add(resolve(cfg, spec[key]))
    return {os.path.relpath(p, cfg["_base"]): sha(p) for p in sorted(paths)}


def run(path, overwrite=False):
    cfg, references, calls, excluded, structures = load_study(path)
    out = resolve(cfg, cfg["output_dir"])
    if out == cfg["_base"] or out in cfg["_base"].parents:
        raise ValueError(
            "Output must be a dedicated directory, not the study root or its parent"
        )
    if out.exists() and any(out.iterdir()):
        marker = out / "run_state.json"
        if (
            not overwrite
            or not marker.exists()
            or json.loads(marker.read_text()).get("tool") != "apr-structure"
        ):
            raise ValueError(
                "Nonempty output: use a new output_dir or --overwrite on this tool’s own prior run"
            )
        shutil.rmtree(out)
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / "run_state.json", dict(tool="apr-structure", status="running"))
    hashes = provenance(cfg)
    try:
        write_tsv(out / "validated_aprs.tsv", calls)
        write_tsv(out / "excluded_aprs.tsv", excluded)
        for structure in structures:
            write_tsv(
                out / "normalized" / f"{structure['spec']['id']}.tsv",
                structure["data"].to_dict("records"),
            )
        from .analysis import analyze
        from .homology import group_and_measure
        from .visualization import generate_views
        from .report import make_report

        print(
            f"Validated {len(calls)} APRs against full prediction sequences", flush=True
        )
        result = analyze(structures, calls, cfg, out)
        print(
            "Measured native APRs and completed coverage-aware null tests", flush=True
        )
        groups = group_and_measure(cfg, references, calls, structures, out)
        views = generate_views(cfg, structures, calls, out)
        make_report(cfg, structures, calls, out)
        if provenance(cfg) != hashes:
            raise ValueError(
                "An input changed during analysis; results are not a stable snapshot"
            )
        versions = {
            name: importlib.metadata.version(name)
            for name in ["numpy", "pandas", "matplotlib", "PyYAML"]
        }
        code = {p.name: sha(p) for p in Path(__file__).parent.glob("*.py")}
        write_json(
            out / "run_manifest.json",
            dict(
                tool="apr-structure",
                version=__version__,
                status="complete",
                python=sys.version,
                versions=versions,
                source_code_sha256=code,
                input_sha256=hashes,
                selected_APRs=len(calls),
                excluded_APRs=len(excluded),
                structures=len(structures),
                homologous_groups=len({g["group"] for g in groups}),
                pymol_views=views,
                primary_tests_computed=sum(
                    r["inferential_role"] == "primary" and r["status"] == "computed"
                    for r in result["statistics"]
                ),
                primary_tests_unavailable=sum(
                    r["inferential_role"] == "primary" and r["status"] != "computed"
                    for r in result["statistics"]
                ),
            ),
        )
        write_json(
            out / "run_state.json", dict(tool="apr-structure", status="complete")
        )
        print(f"Complete: {out}", flush=True)
    except Exception as exc:
        write_json(
            out / "run_state.json",
            dict(tool="apr-structure", status="failed", error=str(exc)),
        )
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="apr-structure",
        description="Validate supplied APRs, measure structure contexts and create PyMOL views.",
    )
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ["validate", "run", "views", "report", "render", "measure"]:
        sub = commands.add_parser(name)
        sub.add_argument("config", type=Path)
        if name == "run":
            sub.add_argument("--overwrite", action="store_true")
        if name == "render":
            sub.add_argument(
                "--pymol",
                default=shutil.which("pymol")
                or "/Applications/PyMOL.app/Contents/bin/pymol",
            )
        if name == "measure":
            sub.add_argument("--dssp", default=shutil.which("mkdssp"))
            sub.add_argument("--structure", action="append")
            sub.add_argument("--overwrite", action="store_true")
    args = parser.parse_args(argv)
    try:
        if args.command == "run":
            run(args.config, args.overwrite)
            return 0
        if args.command == "measure":
            from .measurement import measure

            measure(args.config, args.dssp, args.structure, args.overwrite)
            return 0
        cfg, refs, calls, excluded, structures = load_study(args.config)
        out = resolve(cfg, cfg["output_dir"])
        if args.command == "validate":
            print(
                json.dumps(
                    dict(
                        status="passed",
                        APRs=len(calls),
                        excluded=len(excluded),
                        proteins=list(refs),
                        structures=[s["spec"]["id"] for s in structures],
                    ),
                    indent=2,
                )
            )
            return 0
        if args.command == "views":
            from .visualization import generate_views

            generate_views(cfg, structures, calls, out)
            return 0
        if args.command == "render":
            if not (out / "pymol/render_all.pml").exists():
                raise ValueError("Run analysis or views first")
            import uuid

            token = str(uuid.uuid4())
            environment = dict(os.environ, APR_STRUCTURE_RENDER_TOKEN=token)
            subprocess.run(
                [args.pymol, "-cq", "render_all.pml"],
                cwd=out / "pymol",
                check=True,
                env=environment,
            )
            for structure in structures:
                spec = structure["spec"]
                if not spec.get("coordinates"):
                    continue
                if not (out / f"pymol/{spec['id']}.pse").exists():
                    raise ValueError("PyMOL session was not saved")
                receipt = out / f"pymol/{spec['id']}_render.json"
                if (
                    not receipt.exists()
                    or json.loads(receipt.read_text()).get("render_token") != token
                ):
                    raise ValueError(
                        "PyMOL did not complete the current render; stale sessions are not accepted"
                    )
        from .report import make_report

        make_report(cfg, structures, calls, out)
        return 0
    except (
        ValueError,
        KeyError,
        FileNotFoundError,
        subprocess.CalledProcessError,
    ) as exc:
        parser.exit(2, f"Error: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
