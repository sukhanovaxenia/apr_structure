"""Measure supplied APRs without treating chains as biological replicates."""

import numpy as np
import pandas as pd

from .io import METRICS, write_tsv
from .statistics import aa_standardize, exact_shifts, composition_null, stable_seed, bh


def mean_or_none(values):
    a = np.asarray(values, dtype=float)
    a = a[np.isfinite(a)]
    return float(a.mean()) if len(a) else None


def profile(structure, chain=None):
    cache = structure.setdefault("_profiles", {})
    if chain in cache:
        return cache[chain]
    data = structure["data"]
    length = len(structure["sequence"])
    if chain is not None:
        data = data[data.chain == chain]
    expected = 1 if chain is not None else int(structure["spec"]["expected_chains"])
    numeric = list(METRICS) + ["rsa_native"]
    result = pd.DataFrame(index=range(1, length + 1), columns=numeric, dtype=float)
    result["observed"] = False
    result["eligible"] = False
    for position, group in data.groupby("position"):
        complete = len(group) == expected
        result.loc[position, "observed"] = complete
        eligible = complete and bool(group.eligible.all())
        result.loc[position, "eligible"] = eligible
        if eligible:
            for col in numeric:
                values = group[col].to_numpy(float)
                if np.isfinite(values).all():
                    result.loc[position, col] = float(values.mean())
    cache[chain] = result
    return result


def measure_window(structure, positions, chain=None):
    positions = sorted(set(positions))
    data = structure["data"]
    if chain is not None:
        data = data[data.chain == chain]
    prof = profile(structure, chain)
    selected = prof.loc[positions]
    valid = [p for p in positions if bool(prof.loc[p, "eligible"])]
    measured = data[data.position.isin(valid)]
    native = selected.rsa_native.to_numpy(float)
    row = dict(
        n_positions=len(positions),
        n_observed_positions=int(selected.observed.sum()),
        n_eligible_positions=len(valid),
        eligible_coverage=len(valid) / len(positions) if positions else 0,
        missing_or_ineligible_positions=",".join(
            str(p) for p in positions if p not in valid
        ),
        measurement_status="complete"
        if len(valid) == len(positions) and positions
        else "partial_or_missing",
        mean_RSA_native_observed=mean_or_none(native),
        mean_RSA_native_complete=float(native.mean())
        if len(native) and np.isfinite(native).all()
        else None,
        native_context=structure["native_metric"],
        fraction_RSA_below_025=mean_or_none(native[np.isfinite(native)] < 0.25),
    )
    for metric in METRICS:
        if metric.startswith("ca_"):
            continue
        row["mean_" + metric] = mean_or_none(selected[metric])
    ss = measured.secondary_structure
    ss = ss[ss.isin(list("HBEGITSC"))]
    row["secondary_structure_coverage"] = (
        len(ss) / len(measured) if len(measured) else None
    )
    row["fraction_E_among_annotated"] = float((ss == "E").mean()) if len(ss) else None
    flags_available = (
        bool(measured.quality_neighbour_flags_available.all())
        if len(measured)
        else False
    )
    for flag in ["near_incomplete_residue_5A", "near_sequence_gap_2res"]:
        row["fraction_" + flag] = (
            float(measured[flag].mean()) if len(measured) and flags_available else None
        )
    # Rg is calculated in each actual chain; never average coordinates between subunits.
    rgs = []
    for _, part in data[data.position.isin(positions)].groupby("chain"):
        part = part[part.eligible]
        xyz = part[["ca_x", "ca_y", "ca_z"]].to_numpy(float)
        if len(part) == len(positions) and len(part) > 0 and np.isfinite(xyz).all():
            rgs.append(
                float(np.sqrt(np.mean(np.sum((xyz - xyz.mean(axis=0)) ** 2, axis=1))))
            )
    expected = 1 if chain is not None else structure["spec"]["expected_chains"]
    row["mean_within_chain_CA_Rg_A"] = (
        float(np.mean(rgs)) if len(rgs) == expected else None
    )
    return row


def windows(calls):
    if calls:
        yield (
            "ALL_CALLED",
            [(c["start"], c["end"]) for c in calls],
            "union_of_supplied_calls",
        )
    for call in calls:
        yield call["apr_id"], [(call["start"], call["end"])], call["confidence"]


def analyze(structures, calls, cfg, out):
    summary = []
    by_chain = []
    statistics = []
    overlaps = []
    contact_pairs = []
    hbonds = []
    ligand_rows = []
    settings = cfg.get("statistics", {})
    minimum = int(settings.get("minimum_type_count", 5))
    draws = int(settings.get("composition_draws", 10000))
    seed = int(settings.get("seed", 20261120))
    primary = settings.get("primary", "AA_standardized_RSA")
    if primary not in ("AA_standardized_RSA", "RSA"):
        raise ValueError("Primary metric must be RSA or AA_standardized_RSA")
    if minimum < 2:
        raise ValueError("minimum_type_count must be at least 2")
    for structure in structures:
        spec = structure["spec"]
        sid = spec["id"]
        pid = spec["protein"]
        seq = structure["sequence"]
        native = [c for c in calls if c["protein"] == pid]
        prof = profile(structure)
        values = prof.rsa_native.to_numpy(float)
        z = aa_standardize(values, seq, minimum)
        for label, intervals, confidence in windows(native):
            positions = sorted({p for lo, hi in intervals for p in range(lo, hi + 1)})
            base = dict(
                structure=sid,
                protein=pid,
                apr_id=label,
                confidence=confidence,
                source=spec["source"],
                expected_chains=spec["expected_chains"],
                positions=",".join(map(str, positions)),
                sequence="".join(seq[p - 1] for p in positions),
            )
            summary.append(
                dict(base, **measure_window(structure, positions), unit="one_structure")
            )
            for chain in sorted(structure["data"].chain.unique()):
                by_chain.append(
                    dict(
                        base,
                        chain=chain,
                        **measure_window(structure, positions, chain),
                        unit="dependent_chain_diagnostic",
                    )
                )
            family = (
                "experimental" if spec["source"] == "experimental" else "predicted"
            ) + ("_global" if label == "ALL_CALLED" else "_windows")
            for metric, vector in [("RSA", values), ("AA_standardized_RSA", z)]:
                result, null = exact_shifts(vector, intervals)
                row = dict(
                    structure=sid,
                    protein=pid,
                    apr_id=label,
                    metric=metric,
                    context=structure["native_metric"],
                    unit="one_structure_chain_average",
                    null_model="exact_valid_shifts",
                    family=family,
                    **result,
                    inferential_role="primary"
                    if metric == primary
                    else metric + "_diagnostic",
                    structural_missing_positions=",".join(
                        str(p) for p in positions if not np.isfinite(values[p - 1])
                    ),
                    normalization_unavailable_positions=",".join(
                        str(p)
                        for p in positions
                        if np.isfinite(values[p - 1]) and not np.isfinite(vector[p - 1])
                    ),
                )
                statistics.append(row)
                write_tsv(
                    out / "nulls" / f"{sid}__{label}__{metric}.tsv",
                    ({"value": v} for v in null),
                    ["value"],
                )
            result, null = composition_null(
                values,
                seq,
                positions,
                draws,
                stable_seed(seed, sid, label, "composition"),
            )
            statistics.append(
                dict(
                    structure=sid,
                    protein=pid,
                    apr_id=label,
                    metric="RSA",
                    context=structure["native_metric"],
                    unit="one_structure_chain_average",
                    null_model="composition_without_replacement",
                    family=family,
                    inferential_role="exploratory_composition",
                    **result,
                )
            )
            write_tsv(
                out / "nulls" / f"{sid}__{label}__composition.tsv",
                ({"value": v} for v in null),
                ["value"],
            )

        for row in structure["strands"].to_dict("records"):
            for call in native:
                intersect = set(range(call["start"], call["end"] + 1)) & set(
                    range(int(row["start"]), int(row["end"]) + 1)
                )
                if intersect:
                    overlaps.append(
                        dict(
                            structure=sid,
                            protein=pid,
                            apr_id=call["apr_id"],
                            **row,
                            overlap_positions=",".join(map(str, sorted(intersect))),
                            overlap_residues=len(intersect),
                            fraction_strand_covered=len(intersect) / int(row["length"]),
                        )
                    )
        target_chains = set(structure["data"].chain)

        def labels(position, chain):
            if str(chain) not in target_chains:
                return ""
            return ",".join(
                c["apr_id"] for c in native if c["start"] <= int(position) <= c["end"]
            )

        for row in structure["contacts"].to_dict("records"):
            left = labels(row["pos_i"], row["chain_i"])
            right = labels(row["pos_j"], row["chain_j"])
            if left or right:
                contact_pairs.append(
                    dict(
                        structure=sid,
                        protein=pid,
                        **row,
                        apr_i=left,
                        apr_j=right,
                        both_ends_in_APRs=bool(left and right),
                    )
                )
        for row in structure["backbone_hbonds"].to_dict("records"):
            donor = labels(row["donor_pos"], row["donor_chain"])
            acceptor = labels(row["acceptor_pos"], row["acceptor_chain"])
            if donor or acceptor:
                hbonds.append(
                    dict(
                        structure=sid,
                        protein=pid,
                        **row,
                        donor_APRs=donor,
                        acceptor_APRs=acceptor,
                    )
                )
        for row in structure["ligand_contacts"].to_dict("records"):
            hit = labels(
                row.get("uniprot_pos", row.get("position")), row["protein_chain"]
            )
            if hit:
                ligand_rows.append(dict(structure=sid, protein=pid, **row, apr_ids=hit))
    # Experimental/predicted and global/window families remain separate.
    for role in ["primary", "exploratory_composition"]:
        for family in sorted({r["family"] for r in statistics}):
            eligible = [
                r
                for r in statistics
                if r["inferential_role"] == role
                and r["family"] == family
                and r["status"] == "computed"
            ]
            for row, q in zip(eligible, bh([r["p_lower"] for r in eligible])):
                row["q_BH"] = float(q)
                row["family_size"] = len(eligible)
    write_tsv(out / "apr_summary.tsv", summary)
    write_tsv(out / "chain_metrics.tsv", by_chain)
    write_tsv(out / "null_tests.tsv", statistics)
    write_tsv(out / "strand_overlap.tsv", overlaps)
    write_tsv(out / "apr_contact_pairs.tsv", contact_pairs)
    write_tsv(out / "apr_backbone_hbonds.tsv", hbonds)
    write_tsv(out / "apr_ligand_contacts.tsv", ligand_rows)
    return dict(
        summary=summary,
        by_chain=by_chain,
        statistics=statistics,
        strand_overlap=overlaps,
    )
