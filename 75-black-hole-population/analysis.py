"""From sampler output and posterior samples to the numbers and curves of the README.

* ``population(catalog)``: our hyperposterior (sequential Monte Carlo in
  ``refine.py``), the merger rate at z = 0.2, every
  hyperparameter's median and 90% interval, derived fractions, and the
  population curves of ``ppd.py`` with 90% bands.
* ``lvk_gwtc4()``: the same quantities from the LVK's own GWTC-4.0 samples,
  evaluated with our code (its curves match theirs; see ``validate.py``).
* ``population_informed()``: every event's masses again with the fitted
  population as the prior, and how many detections the fit predicts.
* ``crude_selection()``: the textbook correction: every event's posterior
  for m1 stacked with weight 1 (what was detected), 1/VT(Mc) (VT from the
  injections) or Mc^(-5/2) (the Euclidean horizon scaling). Approximate by
  design; the hierarchical fit is the real answer. Also: how much of the
  textbook growth of VT the expanding universe and the detectors' band each
  take away, and why the corrected tail of heavy primaries comes out too heavy.
* ``horizons()``: the 50% detection horizon d_L(Mc) per run, from the injections,
  and the distance law an inspiral alone would follow.
* ``gaps()``: per-event gap probabilities, and what the fitted populations say
  about the lower gap (2.5-5 Msun) and the pair-instability gap (50-130 Msun).
* ``graveyard()``: the few numbers quoted with the figure of every weighed object.

Each result is cached in ``data/cache/analysis_*.json`` (numbers) and
``.npz`` (curves); a longer chain, or ``refresh=True``, recomputes.
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

import config as cfg
import events as ev_mod
import inputs
import literature
import population as pop
import ppd

#: Hyperposterior samples used for curves (bands) and for chi_eff draws.
N_CURVE = 800
N_CHI = 300
CHI_DRAWS = 4000
#: Chirp mass at which the textbook V ~ Mc^(5/2) scaling is pinned to the injections' VT.
MC_ANCHOR = 10.0
MC_HEAVY = 60.0                      # ... and the one at which its growth is compared
#: population_informed(): hyperposterior draws, and samples kept per event.
N_INFORMED = 400
N_PE_INFORMED = 8000
ISLAND_EVENT = "GW190521_030229"     # the event whose 90% region falls apart into islands


def _json_path(name: str):
    return cfg.CACHE_DIR / f"analysis_{name}.json"


def _npz_path(name: str):
    return cfg.CACHE_DIR / f"analysis_{name}.npz"


def _save(name: str, numbers: dict, curves: dict | None = None) -> None:
    _json_path(name).write_text(json.dumps(numbers, indent=1))
    if curves is not None:
        np.savez(_npz_path(name), **curves)


def _load(name: str) -> tuple[dict, dict] | None:
    if not _json_path(name).exists():
        return None
    numbers = json.loads(_json_path(name).read_text())
    curves = {}
    if _npz_path(name).exists():
        with np.load(_npz_path(name)) as z:
            curves = {k: z[k] for k in z.files}
    return numbers, curves


def injection_meta(catalog: str) -> dict:
    return json.loads((cfg.CACHE_DIR / f"injections_{catalog}.json").read_text())


# ---------------------------------------------------------------------------
# Describing a hyperposterior
# ---------------------------------------------------------------------------

def _rates(xs: np.ndarray, xi: np.ndarray, n_events: int, time_yr: float,
           zg: pop.ZGrid, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """R(0) and R(0.2) per sample: N_exp ~ Gamma(N_obs, 1) / xi (1/R prior)."""
    kappa = xs[:, pop.IDX["kappa"]]
    n_exp = rng.gamma(n_events, 1.0, size=len(xs)) / xi
    r0 = n_exp / (time_yr * np.array([zg.norm(k) for k in kappa]))
    return r0, r0 * 1.2 ** kappa


def _fractions(xs: np.ndarray, zg: pop.ZGrid) -> dict[str, np.ndarray]:
    """Per-sample fractions quoted by the LVK papers, plus two for the upper gap."""
    a = ppd.spin_ppd(xs)
    t = ppd.tilt_ppd(xs)
    half = ppd.A_GRID <= 0.5
    pos = ppd.CT_GRID >= 0.0
    out = {
        "frac_m1_8_15": ppd.fraction_between(xs, zg, 8.0, 15.0),
        "frac_m1_above_50": ppd.fraction_between(xs, zg, 50.0, 300.0),
        "frac_m1_above_100": ppd.fraction_between(xs, zg, 100.0, 300.0),
        "frac_a_below_half": (np.trapezoid(a[:, half], ppd.A_GRID[half], axis=1)
                              / np.trapezoid(a, ppd.A_GRID, axis=1)),
        "frac_aligned": (np.trapezoid(t[:, pos], ppd.CT_GRID[pos], axis=1)
                         / np.trapezoid(t, ppd.CT_GRID, axis=1)),
    }
    m = ppd.M_GRID
    m99 = np.empty(len(xs))
    for i, x in enumerate(xs):
        p = pop.p_m1_grid(m, ppd._constants(x, zg))
        cdf = np.concatenate([[0.0], np.cumsum(0.5 * (p[1:] + p[:-1]) * np.diff(m))])
        m99[i] = np.interp(0.99, cdf / cdf[-1], m)
    out["m1_99th_percentile"] = m99
    return out


def _feature_35(p: np.ndarray) -> dict:
    """The ~35 Msun feature measured as the GWTC-5.0 paper measures it with PixelPop (its
    section 7 and 8): where p(m1) is largest within 25-40 Msun, p(30)/p(25) and p(30)/p(40),
    and the mean logarithmic slope d ln p / d ln m1 over 40-60 Msun; also p(40)/p(90), how much
    rarer the gap's black holes are. ``p``: one p(m1) per hyperposterior sample on ppd.M_GRID
    (ratios and slopes are the same for dR/dm1)."""
    m = ppd.M_GRID
    lp = np.log(np.maximum(p, 1e-300))

    def at(x):
        return np.array([np.interp(np.log(x), np.log(m), row) for row in lp])

    win = (m >= 25.0) & (m <= 40.0)
    peak = m[win][np.argmax(p[:, win], axis=1)]
    l25, l30, l40, l60, l90 = (at(x) for x in (25.0, 30.0, 40.0, 60.0, 90.0))
    # a peak or a shoulder? the highest local maximum between 22 and 45 Msun, if there is one,
    # over the lowest density between 12 Msun and it (1 = no separate maximum)
    height = np.ones(len(p))
    for i, row in enumerate(p):
        j = np.nonzero((row[1:-1] > row[:-2]) & (row[1:-1] >= row[2:]))[0] + 1
        j = j[(m[j] > 22.0) & (m[j] < 45.0)]
        if j.size:
            k = j[np.argmax(row[j])]
            height[i] = row[k] / row[(m > 12.0) & (m <= m[k])].min()
    return {"m1_peak_25_40": ppd.summarise(peak, 2),
            "m1_peak_25_40_at_edge": float(np.mean((peak <= m[win][0]) | (peak >= m[win][-1]))),
            "m1_local_maximum_22_45": float(np.mean(height > 1.0)),
            "m1_peak_over_dip": ppd.summarise(height, 3),
            "m1_rate_ratio_30_over_25": ppd.summarise(np.exp(l30 - l25), 3),
            "m1_rate_ratio_30_over_40": ppd.summarise(np.exp(l30 - l40), 3),
            "m1_log_slope_40_60": ppd.summarise((l60 - l40) / np.log(60.0 / 40.0), 3),
            "m1_rate_ratio_40_over_90": ppd.summarise(np.exp(l40 - l90), 1)}


def _typical_masses(xs: np.ndarray, zg: pop.ZGrid, rng: np.random.Generator,
                    n: int = CHI_DRAWS) -> dict:
    """What merging black holes weigh in nature: median primary, median of all components, and
    the shares above 20 Msun, in binaries drawn from each population."""
    out = np.empty((len(xs), 4))
    for i, x in enumerate(xs):
        b = ppd.draw_binaries(x, zg, n, rng)
        m = np.concatenate([b["m1"], b["m1"] * b["q"]])
        out[i] = np.median(b["m1"]), np.median(m), np.mean(b["m1"] > 20), np.mean(m > 20)
    return {k: ppd.summarise(out[:, j], 4) for j, k in enumerate(
        ("median_m1", "median_component", "frac_m1_over_20", "frac_components_over_20"))}


def describe(xs: np.ndarray, r0: np.ndarray, r02: np.ndarray, seed: int = cfg.RNG_SEED,
             n_curve: int = N_CURVE, n_chi: int = N_CHI) -> tuple[dict, dict]:
    """Summary numbers (all samples) and curve bands (a random subset) for one hyperposterior."""
    zg = pop.ZGrid(inputs.Z_MAX)
    rng = np.random.default_rng(seed)
    numbers = {"n_samples": int(len(xs)),
               "hyper": {n: ppd.summarise(xs[:, j], 3) for j, n in enumerate(pop.NAMES)},
               "rate_z0": ppd.summarise(r0, 2), "rate_z02": ppd.summarise(r02, 2),
               # the ~35 Msun peak's share of primaries (the third Dirichlet weight)
               "lambda_2": ppd.summarise(1.0 - xs[:, pop.IDX["lambda_0"]]
                                         - xs[:, pop.IDX["lambda_1"]], 3)}
    for k, v in _fractions(xs, zg).items():
        # the heavy tails are fractions of a per cent: keep enough digits
        numbers[k] = ppd.summarise(v, 5 if k.startswith("frac_m1_above") else 4)
    numbers["alpha_2_minus_alpha_1_positive"] = float(
        np.mean(xs[:, pop.IDX["alpha_2"]] > xs[:, pop.IDX["alpha_1"]]))

    pick = rng.choice(len(xs), size=min(n_curve, len(xs)), replace=False)
    xc, rc = xs[pick], r02[pick]
    curves = {"m_grid": ppd.M_GRID, "q_grid": ppd.Q_GRID, "a_grid": ppd.A_GRID,
              "ct_grid": ppd.CT_GRID, "chi_eff_grid": ppd.CHI_EFF_GRID, "z_grid": ppd.Z_GRID}
    blocks = {"dRdm1": ppd.mass_ppd(xc, rc, zg), "p_m1": ppd.mass_ppd(xc, None, zg),
              "p_q": ppd.q_ppd(xc, zg),
              "p_a": ppd.spin_ppd(xc), "p_ct": ppd.tilt_ppd(xc),
              "R_z": ppd.rate_of_z(xc, rc)}
    pick_chi = pick[:min(n_chi, len(pick))]
    chi, stats = ppd.chi_eff_ppd(xs[pick_chi], zg, rng, n=CHI_DRAWS)
    blocks["p_chi_eff"] = chi
    numbers["chi_eff_mean"] = ppd.summarise(stats[:, 0], 3)
    numbers["chi_eff_frac_negative"] = ppd.summarise(stats[:, 1], 4)
    numbers["chi_eff_std"] = ppd.summarise(stats[:, 2], 3)
    numbers.update(_typical_masses(xs[pick_chi], zg, np.random.default_rng(seed + 6)))
    numbers.update(_feature_35(blocks["p_m1"]))
    for k, arr in blocks.items():
        b = ppd.bands(arr)
        for stat, v in b.items():
            curves[f"{k}_{stat}"] = v
    # a few example draws of dR/dm1 (to show that bands are not curves)
    curves["dRdm1_examples"] = blocks["dRdm1"][:20]
    return numbers, curves


# ---------------------------------------------------------------------------
# Our hyperposteriors and the LVK's
# ---------------------------------------------------------------------------

def chain_diagnostics(ch: dict) -> dict:
    tau = np.asarray(ch["tau"], float)
    kept_steps = ch["iterations"] - ch["discard"]
    return {
        "walkers": int(ch["walkers"]), "iterations": int(ch["iterations"]),
        "discarded": int(ch["discard"]), "thin": int(ch["thin"]),
        "tau_max": float(np.nanmax(tau)), "tau_median": float(np.nanmedian(tau)),
        "tau_by_parameter": {n: round(float(t), 1) for n, t in zip(pop.NAMES, tau)},
        "steps_over_tau_max": float(kept_steps / np.nanmax(tau)),
        "independent_samples": float(kept_steps * ch["walkers"] / np.nanmax(tau)),
        "variance_max": float(np.nanmax(ch["blobs"]["variance"])),
        "variance_median": float(np.nanmedian(ch["blobs"]["variance"])),
        "neff_inj_min": float(np.nanmin(ch["blobs"]["neff_inj"])),
        "lnl_max": float(np.max(ch["lnl"])),
    }


def population(catalog: str = "GWTC-5.0", refresh: bool = False) -> tuple[dict, dict]:
    """Our hyperposterior: refine.py's sequential Monte Carlo (start: config.SMC_START),
    tempering and then the polishing sweeps.

    The SMC run itself is cached by refine.py and is not repeated by ``refresh``."""
    import hashlib

    import infer
    import refine

    name = f"ours_{catalog}"
    cached = _load(name)
    rf = refine.refine(catalog, start=cfg.SMC_START)
    tag = hashlib.md5(np.ascontiguousarray(rf["x"]).tobytes()).hexdigest()[:12]
    if cached and not refresh and cached[0].get("refine", {}).get("fingerprint") == tag:
        return cached
    names, _ = ev_mod.bbh_events(catalog)
    meta = injection_meta(catalog)
    zg = pop.ZGrid(inputs.Z_MAX)
    rng = np.random.default_rng(cfg.RNG_SEED + 1)
    xs = rf["x"]
    r0, r02 = _rates(xs, rf["xi"], len(names), meta["total_analysis_time_yr"], zg, rng)
    numbers, curves = describe(xs, r0, r02)
    numbers.update({"catalog": catalog, "n_events": len(names),
                    "analysis_time_yr": meta["total_analysis_time_yr"],
                    "refine": {**refine.summary(rf), "fingerprint": tag},
                    "variance_max": float(np.max(rf["variance"]))})
    if infer.chain_path(catalog).exists():
        # the emcee chain, for comparison (sampled under prior_transform's prior)
        ch = infer.load_chain(catalog)
        numbers["chain"] = chain_diagnostics(ch)
    _save(name, numbers, curves)
    return numbers, curves


def lvk_gwtc4(refresh: bool = False) -> tuple[dict, dict]:
    """The LVK's GWTC-4.0 default-model samples described with our code."""
    name = "lvk_GWTC-4.0"
    cached = _load(name)
    if cached and not refresh:
        return cached
    lvk = literature.gwtc4_hyperposterior()
    xs = lvk["x"]
    r0 = lvk["rate_z0"]
    r02 = r0 * 1.2 ** xs[:, pop.IDX["kappa"]]
    numbers, curves = describe(xs, r0, r02)
    numbers.update({"catalog": "GWTC-4.0 (LVK samples)", "n_events": len(lvk["events"]),
                    "variance_median": float(np.median(lvk["variance"])),
                    "log_likelihood_median": float(np.median(lvk["log_likelihood"]))})
    _save(name, numbers, curves)
    return numbers, curves


def gwtc5_published() -> dict:
    """GWTC-5.0's default-model numbers, parsed from the paper's own macro file.

    Intervals become {median, p05, p95}; percentages become fractions."""
    out = {}
    for k, v in literature.gwtc5_answer().items():
        if isinstance(v, dict) and "median" in v:
            scale = 0.01 if k.startswith(("frac_", "pixelpop_frac")) else 1.0
            out[k] = {"median": v["median"] * scale, "p05": v["5th percentile"] * scale,
                      "p95": v["95th percentile"] * scale}
        elif isinstance(v, dict) and "full" in v:
            out[k] = v["full"]
        else:
            out[k] = v
    return out


# ---------------------------------------------------------------------------
# The fitted population as the prior
# ---------------------------------------------------------------------------

def hpd_region(x: np.ndarray, y: np.ndarray, bins: int = 48, level: float = 0.9,
               smooth: float = 1.0) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """(x centres, y centres, H, threshold): the smallest region holding ``level`` of the
    samples is where the smoothed histogram H[y, x] is at least the threshold."""
    from scipy.ndimage import gaussian_filter

    xr = np.percentile(x, [0.05, 99.95])
    yr = np.percentile(y, [0.05, 99.95])
    pad_x = 0.08 * (xr[1] - xr[0]) + 0.01
    pad_y = 0.08 * (yr[1] - yr[0]) + 0.01
    H, xe, ye = np.histogram2d(x, y, bins=bins, range=[[xr[0] - pad_x, xr[1] + pad_x],
                                                        [yr[0] - pad_y, yr[1] + pad_y]])
    H = gaussian_filter(H, smooth)
    h = np.sort(H.ravel())[::-1]
    c = np.cumsum(h)
    c /= c[-1]
    lev = h[min(np.searchsorted(c, level), h.size - 1)]
    return 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1]), H.T, float(lev)


def islands(x: np.ndarray, y: np.ndarray, at_x: np.ndarray, at_y: np.ndarray) -> np.ndarray:
    """Which separate piece of the 90% region of (x, y) each point (at_x, at_y) lies in
    (1, 2, ...; 0 outside)."""
    from scipy.ndimage import label

    xc, yc, H, lev = hpd_region(x, y)
    lab, _ = label(H >= lev)

    def cell(v, c):
        i = np.rint((v - c[0]) / (c[1] - c[0])).astype(int)
        return i, (i >= 0) & (i < c.size)

    ix, okx = cell(at_x, xc)
    iy, oky = cell(at_y, yc)
    out = np.zeros(len(at_x), int)
    ok = okx & oky
    out[ok] = lab[iy[ok], ix[ok]]
    return out


def _weighted_percentiles(x: np.ndarray, w: np.ndarray, q=(50, 5, 95)) -> list[float]:
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return [float(v) for v in np.interp(np.asarray(q) / 100.0 * c[-1], c, x[o])]


def population_informed(catalog: str = "GWTC-5.0", refresh: bool = False,
                        n_hyper: int = N_INFORMED,
                        n_per_event: int = N_PE_INFORMED) -> tuple[dict, dict]:
    """Each event's masses with the fitted population as the prior; the detections it predicts.

    The LVK's samples were drawn with a default prior, flat in the detector-frame masses,
    which knows nothing of how rare heavy black holes are. Given hyperparameters Lambda,
    weights p(theta | Lambda) / pi_PE(theta), normalised within each event, turn them into
    samples with that population as the prior. Averaging the weights over the hyperposterior
    carries the uncertainty of the population along.

    The prediction is a check of consistency: the found injections, weighted to the
    population, give the share of *detections* with a primary in some range. A population that
    describes the data predicts as many as the events' own probabilities add up to. (It is not
    an independent test, because the same events went into the fit.)"""
    import hashlib

    import injections
    import refine

    name = f"informed_{catalog}"
    rf = refine.refine(catalog, start=cfg.SMC_START)
    tag = hashlib.md5(np.ascontiguousarray(rf["x"]).tobytes()).hexdigest()[:12]
    tag = f"{tag}-{n_hyper}-{n_per_event}"
    cached = _load(name)
    if cached and not refresh and cached[0].get("fingerprint") == tag:
        return cached
    names, _ = ev_mod.bbh_events(catalog)
    pe = inputs.pe_arrays(names, n_per_event, cache=False)
    smp, off = inputs.pe_samples_object(pe), pe["offsets"]
    inj = injections.load(catalog)
    ismp = inputs.injection_samples_object(inj)
    zg = pop.ZGrid(inputs.Z_MAX)
    rng = np.random.default_rng(cfg.RNG_SEED + 5)
    pick = rng.choice(len(rf["x"]), min(n_hyper, len(rf["x"])), replace=False)

    ranges = {"m1_above_50": (50.0, np.inf), "m1_8_15": (8.0, 15.0)}
    inside = {k: (inj["m1"] > lo) & (inj["m1"] < hi) for k, (lo, hi) in ranges.items()}
    share = {k: np.empty(len(pick)) for k in ranges}
    w = np.zeros(smp.n)
    for i, j in enumerate(pick):
        c = ppd._constants(rf["x"][j], zg)
        pop.add_event_weights(*smp.args(), off, c, w)
        lw = pop.log_p_pop_many(*ismp.args(), c)
        wi = np.exp(lw - lw.max())
        for k, sel in inside.items():
            share[k][i] = wi[sel].sum() / wi.sum()
    w /= len(pick)

    m1, m2 = pe["m1"], pe["m1"] * pe["q"]
    lo, hi = cfg.PISN_GAP
    rows = {k: [] for k in ("m1", "m2", "p_m1_gap", "p_m2_gap", "p_m1_above_gap",
                            "p_m1_above_50", "p_m1_8_15", "ess")}
    default = {k: 0.0 for k in ranges}
    for i in range(len(names)):
        sl = slice(off[i], off[i + 1])
        x1, x2, wi = m1[sl], m2[sl], w[sl] / w[sl].sum()
        rows["m1"].append(_weighted_percentiles(x1, wi))
        rows["m2"].append(_weighted_percentiles(x2, wi))
        rows["p_m1_gap"].append(wi[(x1 > lo) & (x1 < hi)].sum())
        rows["p_m2_gap"].append(wi[(x2 > lo) & (x2 < hi)].sum())
        rows["p_m1_above_gap"].append(wi[x1 >= hi].sum())
        rows["p_m1_above_50"].append(wi[x1 > 50.0].sum())
        rows["p_m1_8_15"].append(wi[(x1 > 8.0) & (x1 < 15.0)].sum())
        rows["ess"].append(1.0 / np.sum(wi ** 2))
        for k, (a, b) in ranges.items():
            default[k] += float(np.mean((x1 > a) & (x1 < b)))
    t = {k: np.array(v) for k, v in rows.items()}
    n = len(names)
    # the pieces of GW190521's 90% region in the mass plane (figure 2), with both priors
    import pe_samples
    i = names.index(ISLAND_EVENT)
    sl = slice(off[i], off[i + 1])
    d = pe_samples.load_event(ISLAND_EVENT)
    piece = islands(np.log10(d["mass_1_source"]), np.log10(d["mass_2_source"]),
                    np.log10(m1[sl]), np.log10(m2[sl]))
    wi = w[sl] / w[sl].sum()
    pieces = [{"m1": round(float(np.median(m1[sl][piece == k])), 1),
               "m2": round(float(np.median(m2[sl][piece == k])), 1),
               "default_prior": round(float(np.mean(piece == k)), 4),
               "population_prior": round(float(wi[piece == k].sum()), 5)}
              for k in range(1, piece.max() + 1)]
    either = (t["p_m1_gap"] > 0.9) | (t["p_m2_gap"] > 0.9)
    order = np.argsort(-t["p_m1_gap"])
    numbers = {
        "catalog": catalog, "fingerprint": tag, "n_events": n, "n_hyper": len(pick),
        "n_per_event": n_per_event,
        "effective_samples_per_event_min": round(float(t["ess"].min()), 1),
        "effective_samples_per_event_median": round(float(np.median(t["ess"])), 1),
        "n_m1_more_likely_in_gap": int((t["p_m1_gap"] > 0.5).sum()),
        "n_m2_more_likely_in_gap": int((t["p_m2_gap"] > 0.5).sum()),
        "n_m1_90pc_in_gap": int((t["p_m1_gap"] > 0.9).sum()),
        "n_any_component_90pc_in_gap": int(either.sum()),
        "detections": {k: {
            "predicted_by_the_fit": ppd.summarise(n * share[k], 2),
            "events_default_prior": round(default[k], 2),
            "events_population_prior": round(float(t["p_" + k].sum()), 2)} for k in ranges},
        "n_both_components_90pc_in_gap": int(((t["p_m1_gap"] > 0.9)
                                              & (t["p_m2_gap"] > 0.9)).sum()),
        "islands": {"event": ISLAND_EVENT,
                    "pieces": sorted(pieces, key=lambda p: -p["default_prior"])},
        "events": [{"name": names[i], "m1": [round(v, 2) for v in t["m1"][i]],
                    "m2": [round(v, 2) for v in t["m2"][i]],
                    "p_m1_gap": round(float(t["p_m1_gap"][i]), 4),
                    "p_m2_gap": round(float(t["p_m2_gap"][i]), 4),
                    "p_m1_above_gap": round(float(t["p_m1_above_gap"][i]), 4),
                    "effective_samples": round(float(t["ess"][i]), 1)}
                   for i in order if max(t["p_m1_gap"][i], t["p_m2_gap"][i],
                                         t["p_m1_above_gap"][i]) > 0.1]}
    _save(name, numbers, {"names": np.array(names), **t})
    return numbers, {"names": np.array(names), **t}


# ---------------------------------------------------------------------------
# The textbook selection correction (approximate)
# ---------------------------------------------------------------------------

def _event_m1_histograms(names: list[str], edges: np.ndarray) -> dict:
    """Each event's m1 posterior as a density per Msun on ``edges``, its median Mc, and the
    shares of its samples with 8 < m1 < 15 and m1 > 50 Msun (counted, not read off the bins)."""
    import pe_samples

    out = {"dens": np.empty((len(names), edges.size - 1)), "mc": np.empty(len(names)),
           "frac_m1_8_15": np.empty(len(names)), "frac_m1_above_50": np.empty(len(names)),
           "m1_median": np.empty(len(names))}
    width = np.diff(edges)
    for i, n in enumerate(names):
        d = pe_samples.load_event(n)
        m1 = d["mass_1_source"]
        c = d.get("chirp_mass_source")
        if c is None:
            m2 = d["mass_2_source"]
            c = (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2
        h, _ = np.histogram(m1, bins=edges)
        out["dens"][i] = h / (m1.size * width)
        out["mc"][i] = float(np.median(c))
        out["frac_m1_8_15"][i] = np.mean((m1 > 8.0) & (m1 < 15.0))
        out["frac_m1_above_50"][i] = np.mean(m1 > 50.0)
        out["m1_median"][i] = np.median(m1)
    return out


def crude_selection(catalog: str = "GWTC-5.0", refresh: bool = False,
                    n_boot: int = 400) -> tuple[dict, dict]:
    """Stacked event posteriors weighted by 1, 1/VT(Mc) and the textbook Mc^(-5/2).

    Two questions about the result are answered by changing one thing at a time:

    * ``vt_ratio_heaviest_to_anchor``: VT(60) / VT(10) in the textbook, for the same inspiral
      law in an expanding universe (sensitivity.inspiral_vt), and as measured;
    * ``share_above_50_step_by_step``: the 1/VT-weighted share of primaries above 50 Msun as
      it stands, with every event at its median mass (no smearing by the width of the
      posteriors), with a VT for the merger rate growing as the fit says (heavy binaries are heard
      from farther away, where mergers were more common), with the events' masses informed by the
      fitted population instead of the default prior, and with both."""
    import sensitivity

    name = f"crude_{catalog}"
    informed, per_event = population_informed(catalog)
    cached = _load(name)
    if cached and not refresh and cached[0].get("fingerprint") == informed["fingerprint"]:
        return cached
    names, _ = ev_mod.bbh_events(catalog)
    edges = np.geomspace(3.0, 300.0, 121)
    mid = np.sqrt(edges[1:] * edges[:-1])
    ev = _event_m1_histograms(names, edges)
    dens, mc = ev["dens"], ev["mc"]
    grid = sensitivity.pdet_grid(catalog)
    vt = sensitivity.vt_interp(grid)
    vt_i = vt(mc)
    vt_tb = vt(MC_ANCHOR) * (mc / MC_ANCHOR) ** 2.5
    w_vt, w_tb = 1.0 / vt_i, 1.0 / vt_tb
    observed = dens.sum(axis=0)                       # detected events per Msun
    by_vt = (dens * w_vt[:, None]).sum(axis=0)        # Gpc^-3 yr^-1 Msun^-1
    by_tb = (dens * w_tb[:, None]).sum(axis=0)
    rng = np.random.default_rng(cfg.RNG_SEED + 2)
    boot = np.empty((n_boot, mid.size))
    for b in range(n_boot):
        k = rng.integers(0, len(names), len(names))
        boot[b] = (dens[k] * w_vt[k, None]).sum(axis=0)
    lo, hi = np.percentile(boot, [5, 95], axis=0)

    def shares(key: str) -> dict:
        return {what: float(np.average(ev[key], weights=w)) for what, w in
                (("observed", np.ones(len(names))), ("inverse_vt", w_vt), ("textbook", w_tb))}

    # the same weighting with the fitted growth of the merger rate and the fitted population
    kappa = population(catalog)[0]["hyper"]["kappa"]["median"]
    mc_grid, vt_grown = sensitivity.vt_evolving(catalog, kappa)
    w_grown = 1.0 / np.exp(np.interp(np.log(mc), np.log(mc_grid), np.log(vt_grown)))
    above, above_pop = ev["frac_m1_above_50"], per_event["p_m1_above_50"]
    law = sensitivity.inspiral_vt(np.array([MC_ANCHOR, MC_HEAVY]), catalog)
    numbers = {
        "catalog": catalog, "n_events": len(names), "mc_anchor": MC_ANCHOR,
        "fingerprint": informed["fingerprint"],
        "rate_sum_inverse_vt": float(w_vt.sum()),
        "rate_sum_inverse_vt_bootstrap_p05_p95": [float(np.percentile(
            [w_vt[rng.integers(0, len(names), len(names))].sum() for _ in range(n_boot)], q))
            for q in (5, 95)],
        "rate_textbook": float(w_tb.sum()),
        "rate_z02_with_fitted_growth": float(w_grown.sum()),
        "kappa_of_the_fit": kappa,
        "frac_m1_8_15": shares("frac_m1_8_15"),
        "frac_m1_above_50": shares("frac_m1_above_50"),
        "share_above_50_step_by_step": {
            "as_weighted": float(np.average(above, weights=w_vt)),
            "every_event_at_its_median_mass": float(np.average(ev["m1_median"] > 50.0,
                                                               weights=w_vt)),
            "with_the_fitted_rate_growth": float(np.average(above, weights=w_grown)),
            "with_population_informed_masses": float(np.average(above_pop, weights=w_vt)),
            "with_both": float(np.average(above_pop, weights=w_grown))},
        "vt_ratio_heaviest_to_anchor": {
            "textbook": float((MC_HEAVY / MC_ANCHOR) ** 2.5),
            "inspiral_law_in_the_expanding_universe": float(law[1] / law[0]),
            "injections": float(vt(MC_HEAVY) / vt(MC_ANCHOR))},
        "inspiral_law_over_measured_vt": {f"{m:g}": round(float(
            sensitivity.inspiral_vt(m, catalog)[0] / vt(m)), 3)
            for m in (5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 60.0, 80.0)},
    }
    curves = {"m_edges": edges, "m_mid": mid, "observed": observed, "inverse_vt": by_vt,
              "inverse_vt_p05": lo, "inverse_vt_p95": hi, "textbook": by_tb,
              "event_mc": mc, "event_vt": vt_i,
              "vt_mc": grid["mc_mid"], "vt": grid["vt"], "vt_rel_err": grid["vt_rel_err"],
              "vt_inspiral_law": sensitivity.inspiral_vt(grid["mc_mid"], catalog)}
    _save(name, numbers, curves)
    return numbers, curves


# ---------------------------------------------------------------------------
# Detection horizons
# ---------------------------------------------------------------------------

def horizons(catalog: str = "GWTC-5.0", refresh: bool = False) -> tuple[dict, dict]:
    """50% horizons per run, over the whole run and while both LIGO detectors were on.

    Also: days with each detector combination (GWOSC segments) and the share of
    found injections made in each, the gain in reach between runs, and the distance
    law of a pure inspiral, which O4b's horizon follows until the merger leaves the band."""
    import injections
    import sensitivity

    name = f"horizons_{catalog}"
    cached = _load(name)
    if cached and not refresh and "inspiral_law_HL_O4b" in cached[1]:
        return cached
    grid = sensitivity.pdet_grid(catalog)
    grid_hl = sensitivity.pdet_grid(catalog, network="HL")
    mc = grid["mc_mid"]
    curves = {"mc_mid": mc, "vt": grid["vt"], "vt_rel_err": grid["vt_rel_err"]}
    numbers = {"loud_fraction": grid["loud_fraction"], "loud_fraction_HL": grid_hl["loud_fraction"],
               "reference_n_eff": grid["ref_n_eff"], "reference_n_eff_HL": grid_hl["ref_n_eff"],
               "z_ref_volume_gpc3": grid["z_ref_volume_gpc3"],
               "analysis_time_yr": grid["analysis_time_yr"],
               "horizon_mpc": {}, "horizon_HL_mpc": {}, "networks": {}}
    for key, g in (("", grid), ("HL_", grid_hl)):
        for run in g["runs"]:
            h = sensitivity.horizon(g, run)
            curves[f"horizon_{key}{run}"] = h
            numbers[f"horizon_{key}mpc"][run] = {
                f"{m:.0f}": (round(float(d)) if np.isfinite(d) else None) for m, d in zip(mc, h)}
    # reach of later runs relative to O3a, median over chirp masses 8-40 Msun
    band = (mc >= 8) & (mc <= 40)
    for key in ("", "HL_"):
        ref = curves[f"horizon_{key}O3a"]
        numbers[f"reach_vs_O3a_{key or 'run_'}median"] = {
            run: round(float(np.nanmedian((curves[f"horizon_{key}{run}"] / ref)[band])), 3)
            for run in sensitivity.RUN_NAMES if f"horizon_{key}{run}" in curves}
    # where inspirals are equally loud, d_L ~ [(1 + z) Mc]^(5/6), through O4b's light bins
    h = curves["horizon_HL_O4b"]
    fit = np.isfinite(h) & (mc < sensitivity.LAW_FIT_MC_HORIZON)
    x = h[fit] / ((1 + sensitivity.PLANCK15.z_at_dl(h[fit])) * mc[fit]) ** (5 / 6)
    law = sensitivity.law_distance(float(np.exp(np.mean(np.log(x)))), mc)
    curves["inspiral_law_HL_O4b"] = law
    numbers["horizon_HL_O4b_over_inspiral_law"] = {
        f"{m:.0f}": round(float(d / g), 3) for m, d, g in zip(mc, h, law) if np.isfinite(d)}
    inj = injections.load(catalog)
    code = sensitivity.network_bits(inj["t"], inj["run"])
    for k, run in enumerate(sensitivity.RUN_NAMES):
        if run not in cfg.SEGMENT_DATASETS:
            continue
        d = sensitivity.network_durations(run)
        sel = inj["run"] == k
        d["found_injection_share"] = {
            sensitivity.network_label(int(c)): float(np.mean(code[sel] == c))
            for c in np.unique(code[sel])}
        numbers["networks"][run] = d
    _save(name, numbers, curves)
    return numbers, curves


# ---------------------------------------------------------------------------
# Gaps
# ---------------------------------------------------------------------------

def graveyard() -> dict:
    """The numbers quoted with the figure of every compact object with a measured mass."""
    import catalogue

    gw, ns = catalogue.gw_catalogue(), catalogue.neutron_stars()
    bh = catalogue.em_black_holes()
    m1, m2 = gw["mass_1_source"].to_numpy(), gw["mass_2_source"].to_numpy()
    two = bh[~bh["lower_limit"]]
    mb = bh["m"].to_numpy()
    k = np.random.default_rng(cfg.RNG_SEED + 7).integers(0, len(mb), (20000, len(mb)))
    boot = np.percentile(np.median(mb[k], axis=1), [5, 95])
    lo, hi = cfg.LOWER_GAP
    inside = [f"{r['name']} {what} {r[col]:.2f}" for _, r in gw.iterrows()
              for what, col in (("primary", "mass_1_source"), ("secondary", "mass_2_source"))
              if lo < r[col] < hi]
    return {"n_mergers": len(gw), "median_component": float(np.median(np.r_[m1, m2])),
            "share_of_primaries_above_20": float(np.mean(m1 > 20.0)),
            "heaviest_remnant": float(gw["final_mass_source"].max()),
            "components_in_the_lower_gap": inside,
            "pulsars": {"n": len(ns), "min": float(ns["m"].min()), "max": float(ns["m"].max())},
            "by_light": {"n": len(bh), "n_lower_limits": int(bh["lower_limit"].sum()),
                         "median": round(float(bh["m"].median()), 2),
                         "median_bootstrap_p05_p95": [round(float(v), 2) for v in boot],
                         "lightest_measured": two.sort_values("m").iloc[0][
                             ["name", "m", "p05", "p95"]].to_dict(),
                         "above_20": bh["name"][bh["m"] > 20].tolist()}}


def mass_ratios(summary: pd.DataFrame | None = None) -> dict:
    """How unequal the merging black holes are, event by event (default prior)."""
    import catalogue

    s = summary if summary is not None else catalogue.pe_summary()
    b = s[s["in_gwtc5_bbh"]]
    light = b[(b["m1"] > 8) & (b["m1"] < 15)]
    return {"n_bbh": len(b), "median_of_medians": round(float(b["q"].median()), 3),
            "n_median_below_half": int((b["q"] < 0.5).sum()),
            "below_half_at_95pc": b["gwosc_name"][b["q_p95"] < 0.5].tolist(),
            "m1_8_15": {"n": len(light), "median_m1": round(float(light["m1"].median()), 1),
                        "median_m2": round(float(light["m2"].median()), 1),
                        "median_q": round(float(light["q"].median()), 2)},
            "m1_30_45": {"n": int(((b["m1"] > 30) & (b["m1"] < 45)).sum())}}


def gaps(summary: pd.DataFrame | None = None) -> dict:
    """Which events sit in the gaps, and how confidently: with the LVK's default prior, and
    (``population_prior``) with the fitted population as the prior."""
    import catalogue

    s = summary if summary is not None else catalogue.pe_summary()
    lo, hi = cfg.LOWER_GAP, cfg.PISN_GAP

    def rows(mask, cols):
        sub = s[mask].sort_values(cols[1], ascending=False)
        return [{c: (round(float(r[c]), 3) if not isinstance(r[c], str) else r[c]) for c in cols}
                for _, r in sub.iterrows()]

    upper_cols = ["gwosc_name", "p_m1_pisn_gap", "p_m2_pisn_gap", "p_m1_above_gap", "m1",
                  "m1_p05", "m1_p95", "m2", "m2_p05", "m2_p95", "mf"]
    lower_cols = ["gwosc_name", "p_m1_lower_gap", "p_m2_lower_gap", "m1", "m1_p05", "m1_p95",
                  "m2", "m2_p05", "m2_p95"]
    return {
        "lower_gap_msun": list(lo), "pisn_gap_msun": list(hi),
        "n_events": int(len(s)),
        "upper": {
            "n_m1_more_likely_in_gap": int((s["p_m1_pisn_gap"] > 0.5).sum()),
            "n_m2_more_likely_in_gap": int((s["p_m2_pisn_gap"] > 0.5).sum()),
            "n_any_component_90pc_in_gap": int(((s["p_m1_pisn_gap"] > 0.9)
                                                | (s["p_m2_pisn_gap"] > 0.9)).sum()),
            "n_both_components_90pc_in_gap": int(((s["p_m1_pisn_gap"] > 0.9)
                                                  & (s["p_m2_pisn_gap"] > 0.9)).sum()),
            "n_remnant_above_100": int((s["mf"] > 100).sum()),
            "events": rows((s["p_m1_pisn_gap"] > 0.5) | (s["p_m2_pisn_gap"] > 0.5), upper_cols),
        },
        "lower": {
            "n_component_more_likely_in_gap": int(((s["p_m1_lower_gap"] > 0.5)
                                                   | (s["p_m2_lower_gap"] > 0.5)).sum()),
            "events": rows((s["p_m1_lower_gap"] > 0.05) | (s["p_m2_lower_gap"] > 0.05),
                           lower_cols),
        },
        "population_prior": population_informed("GWTC-5.0")[0],
    }


if __name__ == "__main__":
    import sys

    import numba

    numba.set_num_threads(4)
    what = sys.argv[1:] or ["lvk", "informed", "crude", "horizons", "gaps"]
    if "lvk" in what:
        n, _ = lvk_gwtc4(refresh=True)
        print("LVK GWTC-4.0:", json.dumps({k: n[k] for k in ("rate_z02", "frac_m1_8_15",
                                                              "frac_aligned", "chi_eff_mean")}))
    if "informed" in what:
        n, _ = population_informed(refresh=True)
        print("population as prior:", json.dumps({k: v for k, v in n.items() if k != "events"}))
    if "crude" in what:
        n, _ = crude_selection(refresh=True)
        print("crude:", json.dumps(n, indent=1))
    if "horizons" in what:
        n, _ = horizons(refresh=True)
        print("loud fractions:", n["loud_fraction"])
    if "gaps" in what:
        g = gaps()
        print(json.dumps({k: v for k, v in g["upper"].items() if k != "events"}),
              json.dumps({k: v for k, v in g["lower"].items() if k != "events"}))
    for cat in ("GWTC-4.0", "GWTC-5.0"):
        if cat in what:
            n, _ = population(cat, refresh=True)
            print(cat, json.dumps(n["refine"], indent=1), json.dumps(n["rate_z02"]))
