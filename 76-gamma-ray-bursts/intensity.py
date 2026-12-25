"""How bright are the bursts, and what does that say about where they are?

If bursts were standard candles spread evenly through ordinary (Euclidean)
space, the number brighter than a peak flux P would grow as P^-3/2: halve the
flux limit and you see sqrt(8) = 2.8 times as many, because you reach sqrt(2)
times farther into a volume that grows as distance cubed. Real bursts follow
that law only at the bright end. Fainter, there are too few: the population has
an edge (for GRBs, the expanding universe dims and redshifts the most distant
ones).

BATSE measured this with V/Vmax = (C_max / C_min)^-3/2 per burst: C_max is the
burst's peak count rate and C_min the trigger threshold at that moment, so
(C_max / C_min)^-3/2 is how much of the volume it could have been seen in that
it actually sits in. For a homogeneous population <V/Vmax> = 1/2; an edge
makes it smaller.
"""

from __future__ import annotations

import numpy as np

BATSE_CM_COLUMNS = {"64": "cmax_cmin_64", "256": "cmax_cmin_256", "1024": "cmax_cmin_1024"}


def v_over_vmax(df, timescale: str = "max") -> dict:
    """<V/Vmax> = <(Cmax/Cmin)^-3/2> over bursts with Cmax/Cmin >= 1.

    `timescale` is '64', '256', '1024' (ms) or 'max', which uses each burst's
    most favourable timescale: the burst would still have triggered BATSE out
    to the distance where its best timescale reaches threshold.
    """
    if timescale == "max":
        c = df[list(BATSE_CM_COLUMNS.values())].max(axis=1).to_numpy(float)
    else:
        c = df[BATSE_CM_COLUMNS[timescale]].to_numpy(float)
    ok = np.isfinite(c) & (c >= 1.0)
    v = c[ok] ** -1.5
    n = int(ok.sum())
    if n == 0:
        return {"n": 0}
    return {"n": n, "mean": float(v.mean()), "error": float(v.std(ddof=1) / np.sqrt(n)),
            "homogeneous_expectation": 0.5, "homogeneous_sigma": float(1.0 / np.sqrt(12.0 * n)),
            "deviation_from_half_sigma": float((v.mean() - 0.5) / (1.0 / np.sqrt(12.0 * n)))}


def cumulative_counts(p) -> tuple[np.ndarray, np.ndarray]:
    """N(>P) as a step curve: sorted fluxes (descending) and counts 1..n."""
    p = np.sort(np.asarray(p, float)[np.isfinite(p) & (np.asarray(p, float) > 0)])[::-1]
    return p, np.arange(1, len(p) + 1)


def powerlaw_slope(p, p_min: float) -> dict:
    """Maximum-likelihood slope alpha of N(>P) ~ P^-alpha above p_min.

    alpha_hat = n / sum ln(P_i / p_min) (the Hill estimator); its error is
    alpha_hat / sqrt(n). Euclidean homogeneous: alpha = 1.5.
    """
    p = np.asarray(p, float)
    p = p[np.isfinite(p) & (p >= p_min)]
    n = len(p)
    if n < 5:
        return {"p_min": p_min, "n": n}
    s = np.log(p / p_min).sum()
    a = (n - 1) / s  # unbiased version of n / s
    return {"p_min": p_min, "n": n, "alpha": float(a), "error": float(a / np.sqrt(n - 2)),
            "deviation_from_1p5_sigma": float((a - 1.5) / (a / np.sqrt(n - 2)))}


def slope_scan(p, p_mins) -> list[dict]:
    return [powerlaw_slope(p, pm) for pm in p_mins]
