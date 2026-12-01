"""Null distributions have explicit units and coverage restrictions."""

from collections import Counter
import hashlib
import numpy as np


def stable_seed(seed, *labels):
    raw = ("|".join(map(str, (seed,) + labels))).encode()
    return int.from_bytes(hashlib.sha256(raw).digest()[:8], "big")


def aa_standardize(values, sequence, minimum_count=5):
    values = np.asarray(values, float)
    result = np.full(len(values), np.nan)
    for aa in sorted(set(sequence)):
        indices = [
            i for i, x in enumerate(sequence) if x == aa and np.isfinite(values[i])
        ]
        sample = values[indices]
        if len(indices) >= minimum_count and sample.std(ddof=1) > 1e-12:
            result[indices] = (sample - sample.mean()) / sample.std(ddof=1)
    return result


def exact_shifts(values, intervals):
    """All unique valid circular shifts; an individual linear window may not wrap."""
    values = np.asarray(values, float)
    length = len(values)
    positions = sorted(
        {p - 1 for start, end in intervals for p in range(start, end + 1)}
    )
    if not positions:
        return dict(status="no_positions"), []
    if not np.isfinite(values[positions]).all():
        return dict(
            status="insufficient_coverage",
            missing_positions=",".join(
                str(p + 1) for p in positions if not np.isfinite(values[p])
            ),
        ), []
    observed = float(values[positions].mean())
    seen = set()
    null = []
    for shift in range(length):
        candidate = set()
        valid = True
        for start, end in intervals:
            lo = (start - 1 + shift) % length
            hi = lo + (end - start)
            if hi >= length:
                valid = False
                break
            candidate.update(range(lo, hi + 1))
        key = tuple(sorted(candidate))
        if not valid or key in seen or len(key) != len(positions):
            continue
        if not np.isfinite(values[list(key)]).all():
            continue
        seen.add(key)
        null.append(float(values[list(key)].mean()))
    a = np.asarray(null)
    sd = float(a.std())
    return dict(
        status="computed",
        observed=observed,
        n_unique_valid_masks=len(a),
        p_lower=float(np.mean(a <= observed + 1e-12)),
        p_resolution=1 / len(a),
        null_mean=float(a.mean()),
        null_sd=sd,
        effect_null_sd=(observed - float(a.mean())) / sd if sd > 0 else None,
    ), null


def composition_null(values, sequence, positions, draws, seed):
    values = np.asarray(values, float)
    indices = np.array(positions, dtype=int) - 1
    if draws < 1:
        raise ValueError("Composition draws must be positive")
    if not np.isfinite(values[indices]).all():
        return dict(status="insufficient_coverage"), []
    counts = Counter(sequence[i] for i in indices)
    pools = {
        aa: np.array(
            [i for i, x in enumerate(sequence) if x == aa and np.isfinite(values[i])]
        )
        for aa in sorted(counts)
    }
    if any(len(pools[a]) < n for a, n in counts.items()):
        return dict(status="insufficient_pool"), []
    rng = np.random.default_rng(seed)
    observed = float(values[indices].mean())
    null = []
    for _ in range(draws):
        chosen = np.concatenate(
            [rng.choice(pools[aa], counts[aa], replace=False) for aa in pools]
        )
        null.append(float(values[chosen].mean()))
    return dict(
        status="computed",
        observed=observed,
        draws=draws,
        seed=seed,
        p_lower=(1 + sum(x <= observed + 1e-12 for x in null)) / (draws + 1),
        null_mean=float(np.mean(null)),
        null_sd=float(np.std(null)),
    ), null


def bh(values):
    values = np.asarray(values, float)
    if not len(values):
        return []
    order = np.argsort(values)
    ranked = values[order] * len(values) / np.arange(1, len(values) + 1)
    result = np.empty(len(values))
    result[order] = np.minimum(1, np.minimum.accumulate(ranked[::-1])[::-1])
    return result
