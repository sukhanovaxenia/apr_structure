"""Explicit input contracts and canonical sequence validation."""

import csv
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sequence_sha(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


def read_fasta(path, aligned=False):
    records = {}
    name = None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError(f"Duplicate FASTA ID: {name}")
            records[name] = ""
        elif line.strip():
            if name is None:
                raise ValueError("Sequence precedes FASTA header")
            records[name] += line.strip().upper()
    allowed = set("ACDEFGHIKLMNPQRSTVWY" + ("-" if aligned else ""))
    if not records or any(not seq or set(seq) - allowed for seq in records.values()):
        raise ValueError(f"Empty or unsupported amino-acid sequence in {path}")
    return records


def read_config(path):
    path = Path(path).resolve()
    if path.suffix.lower() == ".json":
        cfg = json.loads(path.read_text())
    else:
        import yaml

        cfg = yaml.safe_load(path.read_text())
    if cfg.get("schema_version") != 1:
        raise ValueError("Expected schema_version: 1")
    cfg["_base"] = path.parent
    cfg["_file"] = path
    ids = [s["id"] for s in cfg["structures"]]
    if len(ids) != len(set(ids)):
        raise ValueError("Structure IDs must be unique")
    for sid in ids:
        if not re.fullmatch(r"[A-Za-z0-9_-]+", sid):
            raise ValueError(
                "Structure IDs must use letters, digits, underscore or hyphen"
            )
    return cfg


def resolve(cfg, value):
    path = Path(value).expanduser()
    return path.resolve() if path.is_absolute() else (cfg["_base"] / path).resolve()


def write_tsv(path, rows, fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    if fields is None:
        fields = list(dict.fromkeys(k for row in rows for k in row)) or ["status"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fields,
            lineterminator="\n",
            extrasaction="raise",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: ("NA" if isinstance(v, float) and not np.isfinite(v) else v)
                    for k, v in row.items()
                }
            )


def write_json(path, data):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(
        json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )


def boolean(value):
    if str(value).lower() in ("true", "1"):
        return True
    if str(value).lower() in ("false", "0"):
        return False
    raise ValueError(f"Invalid boolean: {value!r}")


def import_amyloscope(cfg, references):
    settings = cfg["apr"]
    path = resolve(cfg, settings["regions"])
    mapping = settings.get("id_map", {p: p for p in references})
    prediction_sequences = None
    if settings.get("prediction_config"):
        source = resolve(cfg, settings["prediction_config"])
        if source.suffix == ".json":
            metadata = json.loads(source.read_text())
        else:
            import yaml

            metadata = yaml.safe_load(source.read_text())
        records = metadata["proteins"]
        if len({p["id"] for p in records}) != len(records):
            raise ValueError("Duplicate protein in prediction config")
        prediction_sequences = {p["id"]: p["sequence"].upper() for p in records}
    elif settings.get("prediction_fasta"):
        prediction_sequences = read_fasta(resolve(cfg, settings["prediction_fasta"]))
    else:
        raise ValueError(
            "The original prediction config or prediction FASTA is required"
        )
    for old, new in mapping.items():
        if new not in references or prediction_sequences.get(old) != references[new]:
            raise ValueError(
                f"Full prediction/reference sequence mismatch: {old} -> {new}"
            )
    columns = dict(
        protein="Protein",
        start="Start",
        end="End",
        sequence="Region",
        confidence="Class",
        tools="Tools",
        locus="Locus",
    )
    columns.update(settings.get("columns", {}))
    coordinates = settings.get("coordinates", "1-inclusive")
    if coordinates not in ("1-inclusive", "0-half-open"):
        raise ValueError(
            "Explicit coordinate convention must be 1-inclusive or 0-half-open"
        )
    selected_classes = settings.get("classes")
    calls = []
    excluded = []
    seen = set()
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = [columns[k] for k in ["protein", "start", "end", "sequence"]]
        if any(c not in (reader.fieldnames or []) for c in required):
            raise ValueError(f"APR source lacks required columns: {required}")
        for line, row in enumerate(reader, 2):
            old = row[columns["protein"]]
            if old not in mapping:
                raise ValueError(f"Unmapped APR protein {old}; no silent row dropping")
            pid = mapping[old]
            seq = references[pid]
            start = int(row[columns["start"]]) + int(coordinates == "0-half-open")
            end = int(row[columns["end"]])
            peptide = row[columns["sequence"]].strip().upper()
            if not 1 <= start <= end <= len(seq) or seq[start - 1 : end] != peptide:
                raise ValueError(
                    f"APR sequence/coordinate mismatch at source row {line}: {pid}:{start}-{end}"
                )
            if row.get("Length") and int(row["Length"]) != end - start + 1:
                raise ValueError(f"Incorrect APR Length at source row {line}")
            confidence = row.get(columns["confidence"], "unspecified")
            record = dict(
                protein=pid,
                apr_id=f"{pid}_{start}_{end}",
                start=start,
                end=end,
                sequence=peptide,
                confidence=confidence,
                called_here=True,
                locus=row.get(columns["locus"], ""),
                tools=row.get(columns["tools"], ""),
                source_row=line,
                source_sha256=sha(path),
                sequence_sha256=sequence_sha(seq),
                source_record=json.dumps(row, sort_keys=True),
            )
            if selected_classes is not None and confidence not in selected_classes:
                excluded.append(dict(record, exclusion_reason="explicit_class_filter"))
                continue
            key = (pid, start, end)
            if key in seen:
                raise ValueError(
                    "Duplicate APR interval after class selection; provide a consolidated table"
                )
            seen.add(key)
            calls.append(record)
    if not calls:
        raise ValueError(
            "No selected APRs; no analysis or negative biological conclusion generated"
        )
    return calls, excluded


# Keys are scientific meanings, values are candidate input-column aliases.
METRICS = {
    "rsa_monomer": ["rsa_monomer", "mono_protein_rsa_lr"],
    "rsa_assembly": ["rsa_assembly", "assembly_protein_rsa_lr", "tet_protein_rsa_lr"],
    "rsa_monomer_ligand": [
        "rsa_monomer_ligand",
        "mono_ligand_rsa_lr",
        "mono_NAD_rsa_lr",
    ],
    "rsa_assembly_ligand": [
        "rsa_assembly_ligand",
        "assembly_ligand_rsa_lr",
        "tet_NAD_rsa_lr",
    ],
    "delta_sasa_assembly": ["delta_sasa_assembly", "delta_sasa_oligomer"],
    "delta_rsa_assembly": ["delta_rsa_assembly", "delta_rsa_oligomer"],
    "delta_sasa_ligand": [
        "delta_sasa_ligand",
        "delta_sasa_ligand_assembly",
        "delta_sasa_NAD_tet",
    ],
    "delta_sasa_ligand_monomer": [
        "delta_sasa_ligand_monomer",
        "delta_sasa_ligand_mono",
        "delta_sasa_NAD_mono",
    ],
    "intra_contact_residues": ["intra_contact_residues"],
    "inter_contact_residues": ["inter_contact_residues"],
    "intra_backbone_hbonds_proxy": ["intra_backbone_hbonds_proxy"],
    "inter_backbone_hbonds_proxy": ["inter_backbone_hbonds_proxy"],
    "bb_saturation_monomer": ["mono_bb_site_saturation_proxy"],
    "bb_saturation_assembly": [
        "assembly_bb_site_saturation_proxy",
        "tet_bb_site_saturation_proxy",
    ],
    "ca_x": ["ca_x"],
    "ca_y": ["ca_y"],
    "ca_z": ["ca_z"],
}


def load_structure(cfg, spec, references):
    pid = spec["protein"]
    sequence = references[pid]
    directory = resolve(cfg, spec["metrics_dir"])
    path = directory / "residues.tsv"
    raw = pd.read_csv(path, sep="\t", keep_default_na=False)
    columns = spec.get("columns", {})
    data = pd.DataFrame()
    for key, default in [
        ("chain", "chain"),
        ("position", "uniprot_pos"),
        ("aa", "aa"),
        ("eligible", "eligible"),
    ]:
        name = columns.get(key, default)
        if name not in raw:
            raise ValueError(f"{path}: required column {name} absent")
        data[key] = raw[name]
    data["chain"] = data.chain.astype(str)
    positions = pd.to_numeric(data.position, errors="raise")
    if (
        not np.isfinite(positions).all()
        or not np.equal(positions, np.floor(positions)).all()
    ):
        raise ValueError("Canonical positions must be finite integers")
    data["position"] = positions.astype(int)
    data["eligible"] = data.eligible.map(boolean)
    if data.duplicated(["chain", "position"]).any():
        raise ValueError(f"Duplicate residue key: {path}")
    expected = int(spec["expected_chains"])
    if expected < 1 or data.chain.nunique() != expected:
        raise ValueError(f"Unexpected number of target chains in {path}")
    for row in data.itertuples():
        if (
            not 1 <= row.position <= len(sequence)
            or sequence[row.position - 1] != row.aa
        ):
            raise ValueError(
                f"Canonical mapping mismatch in {spec['id']}: {row.chain}:{row.position}"
            )
    for metric, candidates in METRICS.items():
        name = columns.get(metric) or next((c for c in candidates if c in raw), None)
        data[metric] = (
            pd.to_numeric(raw[name].replace("NA", np.nan), errors="raise")
            if name
            else np.nan
        )
    if spec.get("ligand_context_available") is False:
        for metric in METRICS:
            if "ligand" in metric:
                data[metric] = np.nan
    context = spec.get("native_context", "assembly" if expected > 1 else "monomer")
    if context not in ("assembly", "monomer"):
        raise ValueError("native_context must be assembly or monomer")
    native = "rsa_" + context
    if not np.isfinite(data.loc[data.eligible, native]).all():
        raise ValueError(
            f"Missing/nonfinite native RSA on eligible residues: {spec['id']}"
        )
    for metric in ["rsa_monomer", native]:
        if (data.loc[data.eligible, metric] < 0).any():
            raise ValueError("Negative RSA")
    data["rsa_native"] = data[native]
    ss_candidates = ["ss_assembly", "ss_tet"] if context == "assembly" else ["ss_mono"]
    ss = columns.get("secondary_structure") or next(
        (c for c in ss_candidates if c in raw), None
    )
    data["secondary_structure"] = raw[ss].replace({"NA": "", "nan": ""}) if ss else ""
    for flag in ["near_incomplete_residue_5A", "near_sequence_gap_2res"]:
        data[flag] = raw[flag].map(boolean) if flag in raw else False
    data["quality_neighbour_flags_available"] = all(
        c in raw for c in ["near_incomplete_residue_5A", "near_sequence_gap_2res"]
    )
    status_path = directory / "status.json"
    status = json.loads(status_path.read_text()) if status_path.exists() else {}
    if status.get("sequence_sha256") and status["sequence_sha256"] != sequence_sha(
        sequence
    ):
        raise ValueError("Structure provenance reference hash mismatch")
    if status.get("status") not in (None, "computed"):
        raise ValueError("Structure was not successfully measured")
    extras = {}
    for name in ["contacts", "strands", "backbone_hbonds", "ligand_contacts"]:
        table = directory / f"{name}.tsv"
        extras[name] = (
            pd.read_csv(table, sep="\t", keep_default_na=False)
            if table.exists() and table.stat().st_size > 2
            else pd.DataFrame()
        )
    return dict(
        spec=spec,
        sequence=sequence,
        data=data,
        raw=raw,
        status=status,
        directory=directory,
        native_metric=native,
        **extras,
    )
