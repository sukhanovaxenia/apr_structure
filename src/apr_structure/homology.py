"""Optional homologous measurement windows from one explicitly supplied alignment."""

from .io import read_fasta, resolve, sha, write_tsv
from .analysis import measure_window


def group_and_measure(cfg, references, calls, structures, out):
    if not cfg.get("alignment"):
        return []
    path = resolve(cfg, cfg["alignment"])
    alignment = read_fasta(path, aligned=True)
    if (
        set(alignment) != set(references)
        or len({len(s) for s in alignment.values()}) != 1
    ):
        raise ValueError(
            "MSA must contain all reference IDs at a common aligned length"
        )
    pos_to_col = {}
    col_to_pos = {}
    for pid, sequence in alignment.items():
        if sequence.replace("-", "") != references[pid]:
            raise ValueError(f"MSA sequence mismatch: {pid}")
        pos = 0
        pos_to_col[pid] = {}
        col_to_pos[pid] = {}
        for col, aa in enumerate(sequence, 1):
            if aa != "-":
                pos += 1
                pos_to_col[pid][pos] = col
                col_to_pos[pid][col] = pos
    threshold = float(cfg.get("grouping", {}).get("minimum_overlap", 0.5))
    span = cfg.get("grouping", {}).get("span", "union")
    if not 0 < threshold <= 1 or span not in ("union", "intersection"):
        raise ValueError("Invalid grouping settings")
    annotated = [
        dict(
            c,
            columns={
                pos_to_col[c["protein"]][p] for p in range(c["start"], c["end"] + 1)
            },
        )
        for c in calls
    ]

    def similarity(a, b):
        return len(a["columns"] & b["columns"]) / min(
            len(a["columns"]), len(b["columns"])
        )

    groups = []
    for call in sorted(
        annotated, key=lambda c: (min(c["columns"]), c["protein"], c["apr_id"])
    ):
        group = next(
            (g for g in groups if all(similarity(call, c) >= threshold for c in g)),
            None,
        )
        if group is None:
            groups.append([call])
        else:
            group.append(call)
    projected = []
    measured = []
    for index, members in enumerate(groups, 1):
        columns = (
            set.union(*(c["columns"] for c in members))
            if span == "union"
            else set.intersection(*(c["columns"] for c in members))
        )
        for pid in references:
            positions = sorted(
                col_to_pos[pid][col] for col in columns if col in col_to_pos[pid]
            )
            native = [c for c in members if c["protein"] == pid]
            native_positions = {
                p for c in native for p in range(c["start"], c["end"] + 1)
            }
            row = dict(
                group=f"G{index:02d}",
                protein=pid,
                positions=",".join(map(str, positions)),
                sequence="".join(references[pid][p - 1] for p in positions),
                alignment_columns=",".join(map(str, sorted(columns))),
                contains_alignment_gaps=len(positions) != len(columns),
                contiguous=bool(
                    positions
                    and positions == list(range(min(positions), max(positions) + 1))
                ),
                called_here=bool(native),
                native_call_ids=",".join(c["apr_id"] for c in native),
                native_called_fraction=len(set(positions) & native_positions)
                / len(positions)
                if positions
                else 0,
                msa_sha256=sha(path),
                status="homologous_measurement_window_not_new_APR",
            )
            projected.append(row)
            if not positions:
                continue
            for structure in structures:
                if structure["spec"]["protein"] == pid:
                    measured.append(
                        dict(
                            row,
                            structure=structure["spec"]["id"],
                            **measure_window(structure, positions),
                        )
                    )
    write_tsv(out / "homologous_groups.tsv", projected)
    write_tsv(out / "homologous_group_metrics.tsv", measured)
    return projected
