"""Check our likelihood against the LVK's, sample by sample (GWTC-4.0).

The LVK's GWTC-4.0 popsummary file stores, for each of its 3,962
hyperposterior samples of the default model, the log-likelihood their code
computed, its Monte Carlo variance, the detectable fraction xi ("selection")
and every event's ln Bayes factor. We evaluate our own likelihood, built from
the same 153 events and the same injection campaign, at the same points:

* ln L (ours) - ln L (LVK) should be one constant (the PE-prior normalisation
  constants differ between codes) plus a scatter of order the Monte Carlo
  noise, with no trend across the samples;
* xi should agree to Monte Carlo precision (same injections, same rule);
* the variances should agree: with 2,000 samples per event (config) our
  per-event variances match the LVK's (that is how the number was chosen).

It then
* compares event by event (the file also stores each event's ln Bayes factor
  per sample), against the scatter of our own redrawn samples;
* evaluates our ln L at all 3,962 samples: reweighted by
  exp(ln L_ours - ln L_LVK), they become draws from our GWTC-4.0 posterior
  without any sampler, which is what refine.py's result must reproduce;
* compares our model's densities with the LVK's own population curves
  ("rates on grids") at the same hyperparameters: the same model must give the
  same p(m1), p(q), p(a), p(cos t), up to normalisation conventions.

Why the O4a events differ: the GWTC-4.0 population analysis used O4a samples
from before a late correction to the PE likelihood (a Tukey-window power-loss
factor that made it too sharp; Talbot et al. 2025, arXiv:2508.11091). The
GWTC-4.0 population paper says so in its Dataset section (section 3). The
public files hold the corrected samples, which GWTC-5.0 used.
"""

from __future__ import annotations

import json
import time

import numpy as np

import config as cfg
import inputs
import literature
import population as pop
import ppd

RESULT_PATH = cfg.CACHE_DIR / "validation_gwtc4.json"


def likelihood_check(lvk: dict, like, info: dict, n: int = 300,
                     seed: int = 1) -> tuple[dict, np.ndarray]:
    """Our ln L at n of the LVK's samples; also each event's ln <p/pi> there (n x events)."""
    # same events, same order?
    same_events = lvk["events"] == info["events"]
    lab_lvk = dict(zip(lvk["events"], lvk["labels"]))
    lab_ours = dict(zip(info["events"], info["labels"]))
    label_diff = {e: (lab_ours.get(e), lab_lvk[e]) for e in lvk["events"]
                  if lab_ours.get(e) != lab_lvk[e]}
    rng = np.random.default_rng(seed)
    idx = np.sort(rng.choice(len(lvk["x"]), size=min(n, len(lvk["x"])), replace=False))
    rows, ln_li = [], []
    t0 = time.time()
    for i in idx:
        t = like.terms(lvk["x"][i])
        rows.append((t["lnl"], t["variance"], t["xi"], np.sum(t["var_ev"]),
                     like.n_events ** 2 * t["var_xi"]))
        ln_li.append(t["ln_li"])
    ours = np.array(rows)
    d = ours[:, 0] - lvk["log_likelihood"][idx]
    # does the offset correlate with any hyperparameter? (it should not)
    corr = {name: float(np.corrcoef(lvk["x"][idx, k], d)[0, 1]) for k, name in
            enumerate(pop.NAMES)}
    worst = max(corr, key=lambda k: abs(corr[k]))
    xi_ratio = ours[:, 2] / lvk["selection"][idx]
    return {
        "n_points": int(idx.size), "seconds": round(time.time() - t0, 1),
        "same_event_list": bool(same_events), "pe_label_differences": label_diff,
        "lnl_offset_median": float(np.median(d)), "lnl_offset_scatter_std": float(np.std(d)),
        "lnl_offset_p05_p95": [float(v) for v in np.percentile(d, [5, 95])],
        "lnl_lvk_spread_std": float(np.std(lvk["log_likelihood"][idx])),
        "offset_max_abs_corr": {"parameter": worst, "r": round(corr[worst], 3)},
        "xi_ratio_median": float(np.median(xi_ratio)),
        "xi_ratio_p05_p95": [float(v) for v in np.percentile(xi_ratio, [5, 95])],
        "variance_ours_median": float(np.median(ours[:, 1])),
        "variance_lvk_median": float(np.median(lvk["variance"][idx])),
        "variance_ours_events_median": float(np.median(ours[:, 3])),
        "variance_ours_injections_median": float(np.median(ours[:, 4])),
        "variance_lvk_events_median": float(np.median(lvk["var_ev"][idx].sum(1))),
        # the LVK's "selection_variance" is already relative: Var(xi) / xi^2
        "variance_lvk_selection_median": float(np.median(
            lvk["selection_variance"][idx] * like.n_events ** 2)),
        "fraction_ours_over_cut": float(np.mean(ours[:, 1] >= 1.0)),
        "per_point": {"idx": idx.tolist(), "lnl_ours": ours[:, 0].tolist(),
                      "lnl_lvk": lvk["log_likelihood"][idx].tolist(),
                      "var_ours": ours[:, 1].tolist(), "xi_ours": ours[:, 2].tolist()},
    }, np.array(ln_li)


GROUPS = {"O1-O3": ("GWTC-2.1", "GWTC-3"), "O4a": ("GWTC-4.1",)}


def _residual(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """a - b per event, minus each event's median offset (points x events)."""
    r = a - b
    return r - np.median(r, axis=0)


def _group_stats(r: np.ndarray, x: np.ndarray, cols: np.ndarray) -> dict:
    s = r[:, cols].sum(axis=1)
    return {"n_events": int(cols.size), "summed_residual_std": round(float(np.std(s)), 3),
            **{f"corr_{p}": round(float(np.corrcoef(x[:, pop.IDX[p]], s)[0, 1]), 2)
               for p in ("kappa", "beta_q")}}


def _logmeanexp_by_event(v: np.ndarray, offsets: np.ndarray) -> np.ndarray:
    mx = np.maximum.reduceat(v, offsets[:-1])
    return mx + np.log(np.add.reduceat(np.exp(v - np.repeat(mx, np.diff(offsets))),
                                       offsets[:-1]) / np.diff(offsets))


def _sample_log_likelihoods(names: list[str], pe_m1: np.ndarray, offsets: np.ndarray,
                            keep: np.ndarray) -> np.ndarray:
    """Each used PE sample's ln L (events in ``keep``), redoing inputs.pe_arrays' draws."""
    import pe_samples

    rng = np.random.default_rng(cfg.RNG_SEED)
    out = np.full(pe_m1.size, np.nan)
    for j, name in enumerate(names):
        d = pe_samples.load_event(name)
        n = d["mass_1_source"].size
        sel = (np.sort(rng.choice(n, cfg.N_PE_PER_EVENT, replace=False))
               if n > cfg.N_PE_PER_EVENT else np.arange(n))
        if j in keep:
            a, b = offsets[j], offsets[j + 1]
            assert np.array_equal(d["mass_1_source"][sel], pe_m1[a:b])
            out[a:b] = d["log_likelihood"][sel]
    return out


def event_check(lvk: dict, like, info: dict, idx: np.ndarray, ln_li: np.ndarray,
                z_powers=(0.0, 0.5, 1.0, 1.5, 2.0),
                sharpen=(0.0, 0.05, 0.1, 0.15, 0.2, 0.3)) -> dict:
    """Our ln <p/pi>_i against the LVK's ln BF_i, event by event, at the same Lambda.

    Constant offsets per event are normalisation conventions and are removed.
    What remains is summed over a group of events and compared with the scatter
    between two of our own random draws of 2000 samples per event. For the
    O4a events, the LVK's numbers are then emulated from our samples with
    weights L^eps (undoing the window correction: the old likelihood was
    sharper by 1/w - 1, about 0.07-0.14 for a Tukey window on 2-4 s of data)
    times (1+z)^-k, scanning eps and k.
    """
    x = lvk["x"][idx]
    theirs = lvk["ln_bf"][idx]
    cats = np.array(info["pe_catalogs"])
    r = _residual(ln_li, theirs)
    # our own draw-to-draw noise: the same events with another 2000 samples each
    pe2 = inputs.pe_arrays(info["events"], seed=cfg.RNG_SEED + 1, cache=False)
    like2 = pop.HierarchicalLikelihood(inputs.pe_samples_object(pe2), like.inj, like.n_draw,
                                       like.zgrid, like.time_yr)
    r2 = _residual(np.array([like2.terms(xx)["ln_li"] for xx in x]), ln_li)
    out = {"n_points": int(idx.size), "groups": {}}
    for g, cs in GROUPS.items():
        cols = np.where(np.isin(cats, cs))[0]
        st = _group_stats(r, x, cols)
        st["offset_median"] = round(float(np.median(np.median(ln_li - theirs, 0)[cols])), 3)
        st["redraw_summed_std"] = round(float(np.std(r2[:, cols].sum(axis=1))), 3)
        out["groups"][g] = st
    # emulate the LVK's O4a terms from ours
    o4 = np.where(np.isin(cats, GROUPS["O4a"]))[0]
    off = like.pe.offsets
    lnl = _sample_log_likelihoods(info["events"], like.pe.m1, off, set(o4.tolist()))
    rows = np.concatenate([np.arange(off[j], off[j + 1]) for j in o4])
    sub_off = np.concatenate([[0], np.cumsum(np.diff(off)[o4])])
    l1z, ll = like.pe.l1z[rows], lnl[rows]
    ll = ll - np.repeat(np.maximum.reduceat(ll, sub_off[:-1]), np.diff(sub_off))
    combos = [(k, e) for k in z_powers for e in sharpen]
    emu = np.empty((len(combos), idx.size, o4.size))
    for i, xx in enumerate(x):
        lw = pop.log_p_pop_many(*like.pe.args(), like.constants(xx))[rows]
        for c, (k, e) in enumerate(combos):
            emu[c, i] = (_logmeanexp_by_event(lw + e * ll - k * l1z, sub_off)
                         - _logmeanexp_by_event(e * ll, sub_off))
    grid = []
    for c, (k, e) in enumerate(combos):
        st = _group_stats(_residual(emu[c], theirs[:, o4]), x, np.arange(o4.size))
        grid.append({"z_power": k, "eps": e, **st})
    best = min(grid, key=lambda g: g["summed_residual_std"])
    out["o4a_emulation"] = {"grid": grid, "best": best,
                            "window_only": min((g for g in grid if g["z_power"] == 0.0),
                                               key=lambda g: g["summed_residual_std"])}
    return out


LVK_POINTS = cfg.CACHE_DIR / "validation_lvk_points.npz"


def lvk_points(lvk: dict, like) -> dict:
    """Our ln L, its variance and xi at every one of the LVK's GWTC-4.0 samples (cached)."""
    n = len(lvk["x"])
    if LVK_POINTS.exists():
        with np.load(LVK_POINTS) as z:
            if z["lnl"].size == n:
                return {k: z[k] for k in z.files}
    rows = np.empty((n, 3))
    t0 = time.time()
    for i, x in enumerate(lvk["x"]):
        t = like.terms(x)
        rows[i] = t["lnl"], t["variance"], t["xi"]
    out = {"lnl": rows[:, 0], "variance": rows[:, 1], "xi": rows[:, 2],
           "seconds": np.array(time.time() - t0)}
    np.savez(LVK_POINTS, **out)
    return out


def reweighting(lvk: dict, pts: dict) -> np.ndarray:
    """Weights that turn the LVK's samples into draws from our GWTC-4.0 posterior.

    Same model, same prior, so the ratio of the posteriors is
    exp(lnL_ours - lnL_LVK), and zero where our variance reaches 1. (Regions that
    their cut excluded but ours would allow cannot be reached this way; our
    variances run about 2.5% below theirs.)"""
    d = pts["lnl"] - lvk["log_likelihood"]
    ok = pts["variance"] < 1.0
    lw = np.where(ok, d - np.max(d[ok]), -np.inf)
    w = np.exp(lw)
    return w / w.sum()


def _wquantile(a: np.ndarray, w: np.ndarray, q) -> np.ndarray:
    o = np.argsort(a)
    c = np.cumsum(w[o]) / w.sum()
    return np.interp(q, c - 0.5 * w[o] / w.sum(), a[o])


def predicted_shifts(lvk: dict, pts: dict, n_boot: int = 300, seed: int = 3) -> dict:
    """Our GWTC-4.0 posterior without a sampler: the LVK's samples, reweighted.

    Per hyperparameter: median and 90% interval, and the shift of the median and
    the ratio of the 90% widths in units of the LVK's own (bootstrap errors).
    This is what our sampler should reproduce."""
    w = reweighting(lvk, pts)
    x = lvk["x"]
    flat = np.full(len(x), 1.0 / len(x))
    rng = np.random.default_rng(seed)
    out = {"n_points": int(len(x)), "ess": round(float(1.0 / np.sum(w ** 2)), 1),
           "n_over_variance_cut": int(np.sum(pts["variance"] >= 1.0)),
           "lnl_offset_scatter_std": round(float(np.std(pts["lnl"] - lvk["log_likelihood"])), 3),
           "hyper": {}, "shift_in_lvk_half_widths": {}, "width_ratio_90": {}}
    boots = [rng.integers(0, len(x), len(x)) for _ in range(n_boot)]
    for j, name in enumerate(pop.NAMES):
        a = x[:, j]
        q_w = _wquantile(a, w, [0.05, 0.5, 0.95])
        q_f = _wquantile(a, flat, [0.05, 0.5, 0.95])
        half = 0.5 * (q_f[2] - q_f[0])
        out["hyper"][name] = {"median": round(float(q_w[1]), 4), "p05": round(float(q_w[0]), 4),
                              "p95": round(float(q_w[2]), 4)}
        bs, bw = [], []
        for k in boots:
            qw = _wquantile(a[k], w[k], [0.05, 0.5, 0.95])
            qf = _wquantile(a[k], flat[k], [0.05, 0.5, 0.95])
            bs.append((qw[1] - qf[1]) / half)
            bw.append((qw[2] - qw[0]) / (qf[2] - qf[0]))
        out["shift_in_lvk_half_widths"][name] = {
            "shift": round(float((q_w[1] - q_f[1]) / half), 3), "err": round(float(np.std(bs)), 3)}
        out["width_ratio_90"][name] = {
            "ratio": round(float((q_w[2] - q_w[0]) / (q_f[2] - q_f[0])), 3),
            "err": round(float(np.std(bw)), 3)}
    return out


#: the posterior's tail towards a lower, broader 10 Msun peak: the region emcee misses
TAIL = ("mu_1", 9.0)


def _against_reference(x: np.ndarray, w: np.ndarray, ref: dict) -> dict:
    """Median shifts (in the reference's 90% half-widths) and 90% width ratios of one
    weighted sample set, and its share of the tail."""
    shift, width = {}, {}
    for j, name in enumerate(pop.NAMES):
        a, m, b = ref[name]
        sa, sm, sb = _wquantile(x[:, j], w, [0.05, 0.5, 0.95])
        shift[name] = round(float((sm - m) / (0.5 * (b - a))), 3)
        width[name] = round(float((sb - sa) / (b - a)), 3)
    sh, wr = np.array(list(shift.values())), np.array(list(width.values()))
    narrowest = min(width, key=width.get)
    worst = max(shift, key=lambda k: abs(shift[k]))
    j = pop.IDX[TAIL[0]]
    return {"n_samples": int(len(x)),
            "ess": round(float(w.sum() ** 2 / np.sum(w ** 2)), 1),
            "median_shift_in_reference_half_widths": shift, "width_ratio_90": width,
            "rms_shift": round(float(np.sqrt(np.mean(sh ** 2))), 3),
            "largest_shift": {"parameter": worst, "shift": shift[worst]},
            "width_ratio_median": round(float(np.median(wr)), 3),
            "narrowest": {"parameter": narrowest, "ratio": width[narrowest]},
            "tail_fraction": round(float(np.sum(w[x[:, j] < TAIL[1]]) / np.sum(w)), 4)}


def sampler_check(catalog: str = "GWTC-4.0", n_noise: int = 200, seed: int = 4,
                  n_cut: int = 300) -> dict:
    """Every sampler's GWTC-4.0 result against the sampler-free reference (the LVK's
    samples reweighted to our likelihood): the emcee chain (converted to the published
    prior by weights), and refine.py's SMC runs from each start that has been run.
    Also the noise floor: the same statistics for 2000 draws from the reference itself."""
    import infer
    import refine

    lvk = literature.gwtc4_hyperposterior()
    with np.load(LVK_POINTS) as z:
        pts = {k: z[k] for k in z.files}
    w_ref = reweighting(lvk, pts)
    x_ref = lvk["x"]
    ref = {name: _wquantile(x_ref[:, j], w_ref, [0.05, 0.5, 0.95])
           for j, name in enumerate(pop.NAMES)}
    j = pop.IDX[TAIL[0]]
    out = {"tail": f"{TAIL[0]} < {TAIL[1]}",
           "reference": {"ess": round(float(1.0 / np.sum(w_ref ** 2)), 1),
                         "tail_fraction": round(float(np.sum(w_ref[x_ref[:, j] < TAIL[1]])), 4),
                         "lvk_unweighted_tail_fraction": round(float(np.mean(
                             x_ref[:, j] < TAIL[1])), 4),
                         "hyper": {k: [round(float(t), 4) for t in v] for k, v in ref.items()}},
           "sets": {}}
    if infer.chain_path(catalog).exists():
        ch = infer.load_chain(catalog)
        r = _against_reference(ch["x"], np.exp(pop.ln_prior_correction(ch["x"])), ref)
        r.update({"iterations": int(ch["iterations"]), "walkers": int(ch["walkers"]),
                  "tau_max": round(float(np.nanmax(ch["tau"])), 1)})
        out["sets"]["emcee"] = r
        # the mixture fitted to the chain (refine.py --start chain, and the importance-sampling
        # proposal tried before it): how much of it lies in the tail, and over the variance cut
        from scipy.special import expit

        rng_q = np.random.default_rng(seed + 1)
        q = refine.chain_proposal(catalog)
        vq = q.sample(20000, rng_q)
        xq = np.array([pop.prior_transform(row) for row in expit(vq)])
        like, _ = inputs.build(catalog)
        lt, _ = refine.log_target(vq[:n_cut], infer.LogPosterior(like))
        out["chain_mixture"] = {
            "tail_fraction": round(float(np.mean(xq[:, j] < TAIL[1])), 4),
            "frac_draws_over_variance_cut": round(float(np.mean(~np.isfinite(lt))), 3),
            "draws_checked_against_cut": n_cut}
    for start in refine.STARTS:
        # the particles at the end of tempering, and the final ones (after the polishing
        # sweeps at b = 1)
        for suffix, p in (("_tempering_only", refine.path(catalog, start)),
                          ("", refine.polish_path(catalog, start))):
            if not p.exists():
                continue
            with np.load(p) as z:
                x = z["x"]
                info = refine.summary({k: z[k] for k in z.files})
            r = _against_reference(x, np.ones(len(x)), ref)
            r.update({"evaluations": info["evaluations"], "stages": info["stages"],
                      "seconds": info["seconds"]})
            if "polish" in info:
                r["polish"] = {k: info["polish"][k] for k in (
                    "sweeps", "evaluations", "seconds", "tail_fraction_before",
                    "tail_fraction_after", "acceptance_independence", "last_sweeps")}
            out["sets"][f"smc_{start}_start{suffix}"] = r
    rng = np.random.default_rng(seed)
    rms, spread, tails = [], [], []
    for _ in range(n_noise):
        i = rng.choice(len(x_ref), size=refine.N_PARTICLES, p=w_ref)
        r = _against_reference(x_ref[i], np.ones(len(i)), ref)
        rms.append(r["rms_shift"])
        spread.append(np.std(list(r["width_ratio_90"].values())))
        tails.append(r["tail_fraction"])
    out["noise_floor"] = {"draws": refine.N_PARTICLES, "rms_shift": round(float(np.median(rms)), 3),
                          "width_ratio_scatter": round(float(np.median(spread)), 3),
                          "tail_fraction_scatter": round(float(np.std(tails)), 4)}
    # the reference's own limits: the variance wall, and what our exact moves do to it
    final = refine.polish_path(catalog, cfg.SMC_START)
    x_pol = None
    if final.exists():
        with np.load(final) as z:
            x_pol, var_pol = z["x"], z["variance"]
            hist = json.loads(str(z["polish_json"]))
        out["variance_wall"] = _variance_wall(lvk, pts, w_ref, x_pol, var_pol, rng)
        key = f"smc_{cfg.SMC_START}_start"
        narrowest = out["sets"][key]["narrowest"]["parameter"]
        a, _, b = ref[narrowest]
        jn = pop.IDX[narrowest]
        out["sets"][key]["narrowest_width_ratio_by_sweep"] = {
            h["sweeps"]: round((h["quantiles"][2][jn] - h["quantiles"][0][jn]) / (b - a), 3)
            for h in hist if h["sweeps"] % 24 == 0 or h is hist[-1]}
    if catalog == "GWTC-4.0" and DRIFT_PATH.exists():
        out["reference_drift"] = _drift_summary(ref, x_pol)
    return out


#: below this variance (ours) the LVK's samples are not cut by their own variance cut
WALL = 0.95


def _variance_wall(lvk: dict, pts: dict, w_ref: np.ndarray, x: np.ndarray, var: np.ndarray,
                   rng: np.random.Generator, wall: float = WALL, n_noise: int = 200) -> dict:
    """Our posterior is pressed against the variance cut, and the reference stops short
    of it. Our variances run ~2% below the LVK's, so their cut (at their variance 1)
    excludes a sliver of what ours admits, and no reweighting can put samples where
    their sampler never went. Below `wall` their variances stay under 1, so there the
    reference is complete: compare the two sets there, with the noise floor for as
    many draws."""
    var_ref = pts["variance"]
    ratio = var_ref / lvk["variance"]
    below = var_ref < wall
    w_b = np.where(below, w_ref, 0.0)
    w_b = w_b / w_b.sum()
    x_ref = lvk["x"]
    ref_b = {name: _wquantile(x_ref[:, j], w_b, [0.05, 0.5, 0.95])
             for j, name in enumerate(pop.NAMES)}
    s = var < wall
    rms = [_against_reference(x_ref[rng.choice(len(x_ref), size=int(s.sum()), p=w_b)],
                              np.ones(int(s.sum())), ref_b)["rms_shift"] for _ in range(n_noise)]
    return {"wall": wall,
            "our_over_lvk_variance_median": round(float(np.median(ratio)), 4),
            "our_over_lvk_variance_5_95": [round(float(np.percentile(ratio, 5)), 4),
                                           round(float(np.percentile(ratio, 95)), 4)],
            "lvk_variance_max_below_wall": round(float(np.max(lvk["variance"][below])), 4),
            "polished_fraction_above": round(float(np.mean(~s)), 3),
            "reference_weight_above": round(float(np.sum(w_ref[~below])), 3),
            "below": {**_against_reference(x[s], np.ones(int(s.sum())), ref_b),
                      "reference_ess": round(float(1.0 / np.sum(w_b ** 2)), 1),
                      "noise_floor_rms_shift": round(float(np.median(rms)), 3)}}


DRIFT_PATH = cfg.CACHE_DIR / "reference_drift_GWTC-4.0.npz"
DRIFT_CHECKPOINT = cfg.CACHE_DIR / "reference_drift_GWTC-4.0_checkpoint.npz"
DRIFT_SWEEPS = 60


def reference_drift(sweeps: int = DRIFT_SWEEPS, threads: int | None = None,
                    seed: int = cfg.RNG_SEED + 11) -> dict:
    """Does the reference stay put under moves that leave our posterior invariant?

    The reference (the LVK's GWTC-4.0 samples reweighted to our likelihood) is our
    posterior only as far as the LVK's own nested-sampling run is exact and reaches
    everywhere ours does. Reweighting fixes neither a sampling error in that run nor
    the sliver beyond their variance cut (``_variance_wall``). So draw as many points
    from it as refine.py has particles (systematic resampling) and give them
    refine.py's polishing sweeps: exact Metropolis-Hastings moves for our posterior.
    A set already distributed as our posterior stays put; whatever this one does
    measures the reference's own error. Cached; resumable like the polishing
    (about an hour)."""
    import infer
    import refine
    from scipy.special import expit

    want = {"sweeps": sweeps, "seed": seed, "n": refine.N_PARTICLES,
            "polish_block": refine.POLISH_BLOCK, "polish_folds": refine.POLISH_FOLDS,
            "polish_mix": [refine.POLISH_MIX[0], refine.POLISH_MIX[1],
                           list(refine.POLISH_MIX[2]), refine.POLISH_MIX[3]]}
    if DRIFT_PATH.exists():
        with np.load(DRIFT_PATH) as z:
            if json.loads(str(z["settings"])) == want:
                return {k: z[k] for k in z.files}
    if threads:
        import numba
        numba.set_num_threads(threads)
    lvk = literature.gwtc4_hyperposterior()
    with np.load(LVK_POINTS) as z:
        pts = {k: z[k] for k in z.files}
    w = reweighting(lvk, pts)
    rng = np.random.default_rng(seed)
    n = refine.N_PARTICLES
    idx = np.minimum(np.searchsorted(np.cumsum(w), (rng.uniform() + np.arange(n)) / n),
                     len(w) - 1)
    u = np.clip(np.array([pop.inverse_prior_transform(x) for x in lvk["x"][idx]]),
                1e-12, 1 - 1e-12)
    like, _ = inputs.build("GWTC-4.0")
    post = infer.LogPosterior(like)
    tag = json.dumps({k: val for k, val in want.items() if k != "sweeps"}, sort_keys=True)
    v, _, blobs, info = refine.polish(np.log(u) - np.log1p(-u),
                                      lambda vv: refine.log_target(vv, post), rng, 0.3,
                                      sweeps=sweeps, track=refine._track,
                                      label="GWTC-4.0 reference", checkpoint=DRIFT_CHECKPOINT,
                                      tag=tag)
    out = {"x0": lvk["x"][idx], "x": np.array([pop.prior_transform(r) for r in expit(v)]),
           "variance": blobs[:, 0], "settings": np.array(json.dumps(want)),
           "history": np.array(json.dumps(info["history"])),
           "n_evaluations": np.array(info["n_evaluations"]), "seconds": np.array(info["seconds"])}
    np.savez(DRIFT_PATH, **out)
    return out


def _drift_summary(ref: dict, x_pol: np.ndarray | None) -> dict:
    """reference_drift's result: the set at the start and after the sweeps, against the
    reference; and the polished particles against the moved set (two sets of the same
    size, so the noise is about 1.4 times the noise floor)."""
    with np.load(DRIFT_PATH) as z:
        d = {k: z[k] for k in z.files}
    hist = json.loads(str(d["history"]))
    n = len(d["x"])
    out = {"sweeps": int(hist[-1]["sweeps"]), "seconds": round(float(d["seconds"]), 1),
           "evaluations": int(d["n_evaluations"]),
           "start": _against_reference(d["x0"], np.ones(n), ref),
           "end": _against_reference(d["x"], np.ones(n), ref),
           "tail_fraction_by_sweep": {h["sweeps"]: h["tail_fraction"] for h in hist},
           "acceptance_independence": round(float(np.mean(
               [h["acceptance_independence"] for h in hist[1:]])), 3)}
    if x_pol is not None:
        moved = {name: np.quantile(d["x"][:, j], [0.05, 0.5, 0.95])
                 for j, name in enumerate(pop.NAMES)}
        out["polished_against_moved"] = _against_reference(x_pol, np.ones(len(x_pol)), moved)
    return out


def density_check(lvk: dict, n: int = 200, seed: int = 2) -> dict:
    """Our p(m1), p(q), p(a), p(cos t) vs the LVK's curves at the same Lambda."""
    zg = pop.ZGrid(inputs.Z_MAX)
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(lvk["x"]), size=n, replace=False)
    out = {}
    g = lvk["grids"]
    # mass_1: LVK curves are dR/dm1 (rate x p(m1)); compare shapes after normalising
    m = g["mass_1"]["x"]
    ok = (m > 3.2) & (m < 299.0)       # the LVK grid's last point sits exactly on m_high
    worst, where = [], []
    for i in idx:
        mine = pop.p_m1_grid(m, ppd._constants(lvk["x"][i], zg))
        theirs = g["mass_1"]["rates"][i]
        a, b = mine[ok], theirs[ok]
        sel = (a > 1e-6 * a.max()) & (b > 1e-6 * b.max())
        lr = np.abs(np.log((a[sel] / a[sel].sum()) / (b[sel] / b[sel].sum())))
        k = int(np.argmax(lr))
        worst.append(float(lr[k]))
        where.append((float(m[ok][sel][k]), float(b[sel][k] / b.max())))
    out["m1_shape"] = _worst_summary(worst, where, "m1", "density_over_peak")
    # rate normalisation: LVK curve integral = R at which redshift?
    i0 = idx[0]
    out["m1_curve_integral_over_rate_z0"] = float(
        np.trapezoid(g["mass_1"]["rates"][i0], m) / lvk["rate_z0"][i0])
    # spin magnitude and tilt (normalised densities)
    for key, xg, fn in (("a_1", g["a_1"]["x"], pop.spin_magnitude_pdf),
                        ("cos_tilt_1", g["cos_tilt_1"]["x"], pop.tilt_pdf)):
        worst = 0.0
        for i in idx:
            mine = fn(xg, lvk["x"][i])
            theirs = g[key]["rates"][i]
            mine = mine / np.trapezoid(mine, xg)
            theirs = theirs / np.trapezoid(theirs, xg)
            sel = theirs > 1e-6 * theirs.max()
            worst = max(worst, float(np.max(np.abs(np.log(mine[sel] / theirs[sel])))))
        out[f"{key}_shape_max_abs_log_ratio"] = worst
    # mass ratio: LVK curve is the q marginal (rate-weighted)
    qx = g["mass_ratio"]["x"]
    worst, where = [], []
    for i in idx[:40]:
        mine = ppd.q_ppd(lvk["x"][i:i + 1], zg, q=qx)[0]
        theirs = g["mass_ratio"]["rates"][i]
        sel = (theirs > 1e-4 * theirs.max()) & (qx > 0.05)
        mine_n = mine[sel] / np.trapezoid(mine[sel], qx[sel])
        th_n = theirs[sel] / np.trapezoid(theirs[sel], qx[sel])
        lr = np.abs(np.log(mine_n / th_n))
        k = int(np.argmax(lr))
        worst.append(float(lr[k]))
        where.append((float(qx[sel][k]), float(theirs[sel][k] / theirs.max())))
    out["q_shape"] = _worst_summary(worst, where, "q", "density_over_peak")
    return out


def _worst_summary(worst, where, xname, yname) -> dict:
    """Per hyper-sample worst |ln(ours/LVK)|: typical value and the outlier.

    The outliers sit at near-step features (Gaussian peaks a few tenths of a
    solar mass wide, tapers under 0.1 Msun) where both codes integrate on
    grids; LVK's model class is not public, so its grids are not reproduced.
    """
    w = np.asarray(worst)
    k = int(np.argmax(w))
    return {"n_hyper_samples": int(w.size),
            "median": float(np.median(w)),
            "p95": float(np.percentile(w, 95)),
            "max": float(w[k]),
            f"max_at_{xname}": where[k][0],
            f"max_at_{yname}": where[k][1]}


def main() -> dict:
    import numba
    numba.set_num_threads(12)
    lvk = literature.gwtc4_hyperposterior()
    like, info = inputs.build("GWTC-4.0")
    lik, ln_li = likelihood_check(lvk, like, info)
    idx = np.array(lik["per_point"]["idx"])
    res = {"likelihood": lik, "events": event_check(lvk, like, info, idx, ln_li),
           "predicted_shifts": predicted_shifts(lvk, lvk_points(lvk, like)),
           "densities": density_check(lvk)}
    RESULT_PATH.write_text(json.dumps(res, indent=1))
    show = {k: v for k, v in res["likelihood"].items() if k != "per_point"}
    print(json.dumps(show, indent=1))
    ev = res["events"]
    print(json.dumps({"groups": ev["groups"], "o4a_best": ev["o4a_emulation"]["best"],
                      "o4a_window_only": ev["o4a_emulation"]["window_only"]}, indent=1))
    print(json.dumps(res["predicted_shifts"], indent=1))
    print(json.dumps(res["densities"], indent=1))
    return res


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--drift", action="store_true",
                    help="give the reference refine.py's polishing sweeps (reference_drift; "
                         "about an hour)")
    ap.add_argument("--sweeps", type=int, default=DRIFT_SWEEPS)
    ap.add_argument("--threads", type=int, default=12)
    args = ap.parse_args()
    if args.drift:
        reference_drift(args.sweeps, args.threads)
        print(json.dumps(sampler_check(), indent=1))
    else:
        main()
