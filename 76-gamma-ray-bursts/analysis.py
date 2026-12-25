"""Every analysis of the project, writing data/results.json and data/derived/.

Sections (each a function, called in order by ``run_all``):

1. exposure      GBM's sky exposure from Fermi's position history; checks
                 against an orbit model, GBM's SAA polygons, the trigger
                 positions; BATSE's published exposure re-derived
2. isotropy      dipole and quadrupole statistics for GBM and BATSE samples
                 against two nulls; BATSE's 4B table reproduced
3. durations     T90 mixtures for GBM (the 4th-catalogue window and all),
                 BATSE and Swift; crossover, dip, bootstrap, BIC, skewed fits
4. hardness      HR32 for BATSE (catalogue fluences) and GBM (spectral fits)
5. intensity     <V/Vmax> (BATSE) and the slopes of log N - log P
6. halo          MODEL: the Galactic-halo picture against the BATSE numbers
7. redshifts     short vs long redshift distributions
8. energetics    E_iso and the Amati relation for GBM bursts with redshifts
9. rates         how often bursts go off, seen and over the whole sky
"""

from __future__ import annotations

import json
import time
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from scipy import stats

import catalogs
import durations
import energetics
import exposure
import halo
import intensity
import isotropy
import spectra
from config import (
    CUTOFF_LABEL,
    CUTOFF_MJD,
    DERIVED_DIR,
    GBM_BRIGHT_PEAK_FLUX,
    GBM_SYS_ERROR_DEG,
    GBM_TRIGGER_START_MJD,
    H_ATMOSPHERE_KM,
    H_ATMOSPHERE_RANGE_KM,
    ISOTROPY_N_MC,
    ISOTROPY_N_SCRAMBLE,
    LITERATURE,
    MANIFEST_PATH,
    NAMED_BURSTS,
    RANDOM_SEED,
    RESULTS_PATH,
    T90_CLASSIC_CUT_S,
)


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def _log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---------------------------------------------------------------------------
# 1. Exposure
# ---------------------------------------------------------------------------


def run_exposure() -> dict:
    _log("exposure: Fermi position history")
    checks = exposure.poshist_checks()
    ex = exposure.gbm_exposure(H_ATMOSPHERE_KM, per_day=True)
    decs = ex["dec"]
    variants = {f"{h:g}": exposure.gbm_exposure(h)["exposure"] for h in H_ATMOSPHERE_RANGE_KM}
    ph = exposure.load_poshist()
    incl = exposure.fitted_inclination_deg()
    day_r = np.array([ph["r"][ph["day"] == k].mean() for k in range(len(ph["days"]))])
    polys = exposure.gbm_saa_polygons()
    p5 = polys["GbmSaaPolygon5"]
    model = exposure.orbit_model_exposure(incl, day_r, p5["lon"], p5["lat"])
    mom = isotropy.exposure_moments(decs, ex["exposure"])
    mom_model = isotropy.exposure_moments(decs, model)
    out = {
        "poshist_checks": checks,
        "h_atm_km": H_ATMOSPHERE_KM,
        "sky_mean": exposure.sky_mean(decs, ex["exposure"]),
        "sky_mean_visible_only": exposure.sky_mean(decs, ex["visible"]),
        "saa_fraction": ex["saa_fraction"],
        "at_dec": {f"{d:+.0f}": float(exposure.exposure_at(d, decs, ex["exposure"]))
                   for d in (-89.75, -60, -30, 0, 30, 60, 89.75)},
        "moments": mom,
        "moments_h_variants": {h: isotropy.exposure_moments(decs, e) for h, e in variants.items()},
        "orbit_model": {"inclination_deg": incl, "polygon": "GbmSaaPolygon5", "n_radii": len(day_r),
                        "max_abs_diff": float(np.max(np.abs(model - ex["exposure"]))),
                        "rms_rel_diff": float(np.sqrt(np.mean((model / ex["exposure"] - 1) ** 2))),
                        "moments": mom_model},
        "per_day_spread": {"min_sky_mean": float(min(exposure.sky_mean(decs, c) for c in ex["per_day"])),
                           "max_sky_mean": float(max(exposure.sky_mean(decs, c) for c in ex["per_day"]))},
    }
    # Every GRB trigger must have happened outside the SAA polygon then in force.
    g = catalogs.load_gbm()
    ok = g["geo_lat"].notna().to_numpy()
    met = (g["trigger_time"].to_numpy(float)[ok] - 51910.0) * 86400.0
    inside, _ = exposure.in_gbm_saa(met, g["geo_long"].to_numpy(float)[ok], g["geo_lat"].to_numpy(float)[ok])
    out["triggers_inside_saa"] = {"n_triggers_with_position": int(ok.sum()), "n_inside": int(inside.sum())}

    # Faint bursts are harder to detect toward the Earth's limb. The efficiency
    # vs zenith angle, measured from every burst with a position (whoever
    # supplied it) assuming an isotropic sky, turns the geometric exposure into
    # an effective one. Not from GBM-localized bursts alone: bright bursts within
    # ~100 deg of Fermi's zenith are often in the LAT's view and get LAT or Swift
    # XRT positions (43-62% of them, against 24% at 100-120 deg), which thins the
    # GBM-localized sample away from the limb and fakes a rise toward it (kept
    # below as 'bright_gbm_localized').
    _log("exposure: detection efficiency vs zenith angle")
    zeta = exposure.zenith_angles_deg(g["ra"], g["dec"], g["trigger_time"], g["geo_lat"], g["geo_long"])
    has = g["geo_lat"].notna().to_numpy(bool) & np.isfinite(zeta)
    own = has & g["gbm_position"].to_numpy(bool)
    pf = g["flux_batse_1024"].to_numpy(float)
    t90 = g["t90"].to_numpy(float)
    eff_sets = {"all": has, "long": has & (t90 > T90_CLASSIC_CUT_S), "short": has & (t90 <= T90_CLASSIC_CUT_S),
                "bright": has & (pf >= GBM_BRIGHT_PEAK_FLUX), "faint": has & (pf < 1.5),
                "gbm_localized": own, "bright_gbm_localized": own & (pf >= GBM_BRIGHT_PEAK_FLUX)}
    effs = {k: exposure.detection_efficiency(zeta[s]) for k, s in eff_sets.items()}
    # Each burst's position error (GBM's own: statistical plus the 3.7 deg
    # systematic) blurs its zenith angle and empties the bins at the limb.
    # The measured efficiency stays the baseline; dividing it by what a flat
    # efficiency would look like after the blur bounds the effect from the
    # other side ('blur_corrected' variant, carried into the isotropy results).
    err = np.nan_to_num(g["error_radius"].to_numpy(float), nan=0.0)
    sigma = np.where(g["gbm_position"].to_numpy(bool), np.hypot(err, GBM_SYS_ERROR_DEG), err)
    limb = float(180.0 - exposure.earth_radius_angle_deg(np.mean(ph["r"]), H_ATMOSPHERE_KM))
    rng_eff = np.random.default_rng(RANDOM_SEED + 2)
    blur = {k: exposure.blur_check(zeta[s], sigma[s], limb, efficiency=effs[k]["efficiency"], rng=rng_eff)
            for k, s in eff_sets.items()}
    for k in effs:
        effs[k]["blur_corrected"] = effs[k]["efficiency"] / blur[k]["flat_efficiency_as_observed"]
    out["beyond_limb"] = {
        "n_with_zenith_angle": int(has.sum()),
        "n_zenith_above_112_deg": int(np.sum(zeta[has] > 112)),
        "frac_of_those_gbm_localized": float(np.mean(own[has][zeta[has] > 112])),
        "median_error_deg_of_those": float(np.median(g["error_radius"].to_numpy(float)[has][zeta[has] > 112])),
        "n_without_fermi_position": int(g["geo_lat"].isna().sum()),
        "n_placeholder_fermi_positions_dropped": int(g.attrs.get("n_geo_placeholder", -1)),
    }
    weighted = {k: exposure.gbm_exposure_weighted(effs[k]["edges"], effs[k]["efficiency"])
                for k in ("all", "long", "short", "gbm_localized")}
    flat = exposure.gbm_exposure_weighted(exposure.ZENITH_EDGES_DEG,
                                          np.ones(len(exposure.ZENITH_EDGES_DEG) - 1))
    blur_w = exposure.gbm_exposure_weighted(effs["all"]["edges"], effs["all"]["blur_corrected"])
    out["zenith_efficiency"] = {
        "edges_deg": exposure.ZENITH_EDGES_DEG, "normalized_below_deg": exposure.ZENITH_NORM_MAX_DEG,
        "samples": {k: {"n": e["n"], "efficiency": e["efficiency"], "error": e["error"],
                        "blur_corrected": e["blur_corrected"], **blur[k]} for k, e in effs.items()},
        "limb_deg": limb,
        "blur_corrected_variant": {"moments": isotropy.exposure_moments(decs, blur_w),
                                   "sky_mean": exposure.sky_mean(decs, blur_w)},
        "weighted_moments": {k: isotropy.exposure_moments(decs, w) for k, w in weighted.items()},
        "weighted_sky_mean": {k: exposure.sky_mean(decs, w) for k, w in weighted.items()},
        "flat_efficiency_reproduces_geometric_max_abs_diff": float(np.max(np.abs(flat - ex["exposure"]))),
        "median_zenith_angle_deg": {k: float(np.median(zeta[s])) for k, s in eff_sets.items()},
    }

    # BATSE: our moment code on their published exposure vs the numbers they printed.
    bx = catalogs.load_batse_exposure()
    pub = bx["published_stats"]
    bcheck = {}
    for cat in ("1B", "3B", "4B"):
        m = isotropy.exposure_moments(bx["dec"], bx[cat])
        bcheck[cat] = {"ours": {k: m[k] for k in ("mean_exposure", "cos_theta", "sin2b", "sin_dec", "sin2dec")},
                       "published": {"mean_exposure": pub["mean_exposure"][cat],
                                     "cos_theta": pub["cos_theta"][cat],
                                     "sin2b": pub["sin2b_minus_third"][cat],
                                     "sin_dec": pub["sin_dec"][cat],
                                     "sin2dec": pub["sin2dec_minus_third"][cat]}}
        bcheck[cat]["max_abs_diff"] = max(abs(bcheck[cat]["ours"][k] - bcheck[cat]["published"][k])
                                          for k in bcheck[cat]["ours"])
    out["batse_moment_check"] = bcheck
    out["batse_4b"] = {"sky_mean": exposure.sky_mean(bx["dec"], bx["4B"]),
                       "moments": isotropy.exposure_moments(bx["dec"], bx["4B"])}

    exposure.save_exposure_table(DERIVED_DIR / "gbm_exposure.json", decs, {
        "exposure": ex["exposure"], "visible": ex["visible"], "orbit_model": model,
        **{f"exposure_h{h}": e for h, e in variants.items()},
        **{f"weighted_{k}": w for k, w in weighted.items()},
        "per_day_min": ex["per_day"].min(0), "per_day_max": ex["per_day"].max(0)})
    exposure.save_exposure_table(DERIVED_DIR / "batse_exposure.json", bx["dec"],
                                 {"4B": bx["4B"], "1B": bx["1B"], "3B": bx["3B"]})
    return out


# ---------------------------------------------------------------------------
# 2. Isotropy
# ---------------------------------------------------------------------------


def _dec_histogram_test(dec, decs, eps, n_bins: int = 20) -> dict:
    """Observed sin(dec) histogram vs the exposure's prediction (chi^2)."""
    s = np.sin(np.radians(dec))
    edges = np.linspace(-1, 1, n_bins + 1)
    obs, _ = np.histogram(s, edges)
    # Expected per bin: exposure integrated over sin(dec) in the bin.
    fine = np.linspace(-1, 1, 20001)
    e = np.interp(np.degrees(np.arcsin(fine)), decs, eps)
    cdf = np.concatenate([[0], np.cumsum(0.5 * (e[1:] + e[:-1]) * np.diff(fine))])
    cdf /= cdf[-1]
    exp_ = len(s) * np.diff(np.interp(edges, fine, cdf))
    chi2 = float(np.sum((obs - exp_) ** 2 / exp_))
    flat = np.full(n_bins, len(s) / n_bins)
    chi2_flat = float(np.sum((obs - flat) ** 2 / flat))
    return {"n_bins": n_bins, "observed": obs.tolist(), "expected": exp_.tolist(),
            "chi2": chi2, "dof": n_bins - 1, "p_value": float(stats.chi2.sf(chi2, n_bins - 1)),
            "chi2_uniform_exposure": chi2_flat,
            "p_value_uniform_exposure": float(stats.chi2.sf(chi2_flat, n_bins - 1))}


def _isotropy_sample(name, ra, dec, mjd, decs, eps, rng, *, weighted=None, n_mc=ISOTROPY_N_MC,
                     n_scr=ISOTROPY_N_SCRAMBLE, store=None) -> dict:
    """Observed statistics against three nulls.

    'exposure': isotropic skies through the geometric exposure `eps`;
    'weighted': through an effective exposure that includes the detection
    efficiency (GBM; `weighted`); 'ra_scramble': the bursts' own
    declinations with random right ascensions (no exposure model needed).
    """
    ra, dec, mjd = (np.asarray(v, float) for v in (ra, dec, mjd))
    v = isotropy.unit_vectors(ra, dec)
    sun = isotropy.sun_unit_vectors(mjd)
    obs = isotropy.statistics(v, sun)
    res = {"n": int(len(ra)), "observed": {k: float(x) for k, x in obs.items()}}
    nulls = {}
    if eps is not None:
        nulls["exposure"] = isotropy.null_exposure(len(ra), decs, eps, n_mc, rng, sun_pool=sun)
        res["exposure_moments"] = isotropy.exposure_moments(decs, eps)
        res["dec_histogram_test"] = _dec_histogram_test(dec, decs, eps)
    if weighted is not None:
        nulls["weighted"] = isotropy.null_exposure(len(ra), decs, weighted, n_mc, rng, sun_pool=sun)
        res["weighted_moments"] = isotropy.exposure_moments(decs, weighted)
        res["dec_histogram_test_weighted"] = _dec_histogram_test(dec, decs, weighted)
    nulls["ra_scramble"] = isotropy.null_ra_scramble(ra, dec, n_scr, rng, sun_icrs=sun)
    for k, nl in nulls.items():
        res[f"vs_{k}"] = isotropy.compare(obs, nl)
    # Uniform-exposure textbook values for reference: 0 +- sqrt(1/3N) etc.
    n = len(ra)
    res["uniform_sky_sigma"] = {"cos_theta": float(np.sqrt(1 / (3 * n))),
                                "sin2b": float(np.sqrt(4 / (45 * n)))}
    if store is not None:
        store[name] = {k: {s: np.asarray(a) for s, a in nl.items()} for k, nl in nulls.items()}
    return res


def run_isotropy(exp_res: dict, rng) -> dict:
    _log("isotropy: GBM samples")
    ex = json.loads((DERIVED_DIR / "gbm_exposure.json").read_text())
    decs, eps = np.array(ex["dec_deg"]), np.array(ex["exposure"])
    g = catalogs.load_gbm()
    pf = g["flux_batse_1024"].to_numpy(float)
    samples = {
        "gbm_all": np.ones(len(g), bool),
        "gbm_bright": pf >= GBM_BRIGHT_PEAK_FLUX,
        "gbm_short": g["short_2s"].to_numpy(bool),
        "gbm_long": (g["t90"] > T90_CLASSIC_CUT_S).to_numpy(bool),
        "gbm_own_positions": g["gbm_position"].to_numpy(bool),
    }
    # Effective exposures (detection efficiency vs zenith angle) per sample;
    # bright bursts are seen out to the limb, so theirs is the geometric one.
    # The GBM-localized subset has its own efficiency curve, because who
    # supplies a position itself depends on where the burst was (see above).
    w_for = {"gbm_all": "weighted_all", "gbm_long": "weighted_long", "gbm_short": "weighted_short",
             "gbm_own_positions": "weighted_gbm_localized"}
    store: dict = {}
    out = {}
    for name, s in samples.items():
        w = np.array(ex[w_for[name]]) if name in w_for else None
        out[name] = _isotropy_sample(name, g["ra"][s], g["dec"][s], g["trigger_time"][s], decs, eps, rng,
                                     weighted=w, store=store)
    # Exposure-model systematics: the expected values at 0 and 140 km, and with
    # the limb efficiency corrected for position errors (the other bound).
    out["gbm_all"]["expected_h_variants"] = exp_res["moments_h_variants"]
    bm = exp_res["zenith_efficiency"]["blur_corrected_variant"]["moments"]
    vw = out["gbm_all"]["vs_weighted"]
    out["gbm_all"]["blur_corrected_variant"] = {
        k: {"expected": float(bm[k]),
            "deviation_sigma": float((vw[k]["observed"] - bm[k]) / vw[k]["sigma"])}
        for k in ("cos_theta", "sin2b", "sin_dec", "sin2dec")}

    _log("isotropy: BATSE")
    bx = catalogs.load_batse_exposure()
    s4 = catalogs.batse_4b_isotropy_sample()
    out["batse_4b"] = _isotropy_sample("batse_4b", s4["ra"], s4["dec"], s4["mjd"], bx["dec"], bx["4B"], rng,
                                       store=store)
    out["batse_4b"]["published_table8"] = LITERATURE["paciesas1999_table8"]
    b = catalogs.load_batse()
    out["batse_all"] = _isotropy_sample("batse_all", b["ra"], b["dec"], b["mjd"], None, None, rng, store=store)
    # Final 4B part only (1635 bursts): how much the two dropped events matter.
    fb = b[b["in_4b"]]
    out["batse_4b_final_table_only"] = {"n": int(len(fb)), "observed": {
        k: float(x) for k, x in isotropy.statistics(isotropy.unit_vectors(fb["ra"], fb["dec"])).items()}}
    h = catalogs._read_votable_gz(catalogs.BATSE4B_VOT_PATH)
    out["batse_4b_heasarc_positions"] = {"n": int(len(h)), "observed": {
        k: float(x) for k, x in isotropy.statistics(isotropy.unit_vectors(h["ra"].astype(float),
                                                                          h["dec"].astype(float))).items()}}
    np.savez_compressed(DERIVED_DIR / "isotropy_nulls.npz",
                        **{f"{s}__{n}__{k}": a for s, d in store.items() for n, nl in d.items()
                           for k, a in nl.items()})
    return out


def _bingham_axis(ra, dec) -> dict:
    """Principal axis of the orientation tensor (the direction Bingham's B responds to)."""
    v = isotropy.unit_vectors(np.asarray(ra, float), np.asarray(dec, float))
    m = v.T @ v / len(v) - np.eye(3) / 3
    w, e = np.linalg.eigh(m)
    k = int(np.argmax(np.abs(w)))
    ax = e[:, k][None, :]
    ecl = isotropy.to_frame(ax, "barycentricmeanecliptic")[0]
    gal = isotropy.to_frame(ax, "galactic")[0]
    return {"eigenvalue": float(w[k]),
            "ra_deg": float(np.degrees(np.arctan2(ax[0, 1], ax[0, 0])) % 360),
            "dec_deg": float(np.degrees(np.arcsin(np.clip(ax[0, 2], -1, 1)))),
            "abs_ecliptic_latitude_deg": float(abs(np.degrees(np.arcsin(np.clip(ecl[2], -1, 1))))),
            "abs_galactic_latitude_deg": float(abs(np.degrees(np.arcsin(np.clip(gal[2], -1, 1)))))}


def run_position_sources() -> dict:
    """Who supplies a burst's position depends on where the Sun is.

    Swift cannot point within ~46 deg of the Sun, so bursts localized by Swift
    avoid the ecliptic; the bursts left with GBM's own positions are then
    enriched there. Tested against the RA-scramble null (no exposure model).
    Also BATSE's short bursts, as an independent check of a hint in GBM's.
    Uses its own random generator so that adding it leaves the other results
    unchanged.
    """
    _log("isotropy: position sources and BATSE short bursts")
    rng = np.random.default_rng(RANDOM_SEED + 1)
    g = catalogs.load_gbm()
    src = g["localization_source"]
    gbm = g["gbm_position"].to_numpy(bool)
    swift = src.str.startswith("Swift").to_numpy(bool)
    lat = (src == "Fermi, LAT").to_numpy(bool)
    groups = {"all": np.ones(len(g), bool), "gbm_own": gbm, "swift": swift, "lat": lat,
              "other": ~(gbm | swift | lat)}
    out = {"note": "RA-scramble null; sin2beta = <sin^2 ecliptic latitude> - 1/3 (> 0: toward the "
                   "ecliptic poles); bingham axis = principal axis of the orientation tensor"}
    for name, sel in groups.items():
        r = _isotropy_sample(f"src_{name}", g["ra"][sel], g["dec"][sel], g["trigger_time"][sel], None, None,
                             rng, n_scr=2000)
        out[name] = {"n": r["n"], "sources": src[sel].value_counts().head(4).to_dict(),
                     "observed": {k: r["observed"][k] for k in ("sin2beta", "bingham", "cos_sun", "sin2b")},
                     "vs_ra_scramble": {k: r["vs_ra_scramble"][k] for k in ("sin2beta", "bingham", "cos_sun",
                                                                            "sin2b")},
                     "bingham_axis": _bingham_axis(g["ra"][sel], g["dec"][sel])}
    b = catalogs.load_batse()
    sb = b["short_2s"].to_numpy(bool) & np.isfinite(b["ra"].to_numpy(float))
    out["batse_short"] = _isotropy_sample("batse_short", b["ra"][sb], b["dec"][sb], b["mjd"][sb], None, None, rng,
                                          n_scr=2000)
    out["batse_short"]["bingham_axis"] = _bingham_axis(b["ra"][sb], b["dec"][sb])
    gs = g["short_2s"].to_numpy(bool)
    out["gbm_short_bingham_axis"] = _bingham_axis(g["ra"][gs], g["dec"][gs])
    return out


# ---------------------------------------------------------------------------
# 3. Durations
# ---------------------------------------------------------------------------


def run_durations(rng, *, quick: bool = False) -> dict:
    g = catalogs.load_gbm()
    b = catalogs.load_batse()
    sw = catalogs.load_swift()
    out = {}
    p = durations.published_gbm_mixture()
    pm = durations.published_gbm_mixture_misread()
    out["published_gbm_check"] = {
        "table": durations.VK2020_T90_FIT,
        "crossover_s_reading_sigma_column_as_variance": 10 ** durations.crossover_log10(p),
        "crossover_s_reading_sigma_column_as_width": 10 ** durations.crossover_log10(pm),
        "dip_s_published_parameters": 10 ** durations.dip_log10(p),
    }
    w = g[g["in_4th_catalog"]]
    sets = {
        "gbm_4th_catalog": (w["log_t90"], w["log_t90_err"]),
        "gbm_all": (g["log_t90"], g["log_t90_err"]),
        "batse": (b["log_t90"], b["log_t90_err"]),
        "swift_bat": (np.log10(sw["bat_t90"].where(sw["bat_t90"] > 0)), None),
    }
    models = {}
    for name, (x, e) in sets.items():
        _log(f"durations: {name}")
        r = durations.analyse_durations(x, e, label=name, rng=rng, bootstrap=not quick, skew=not quick)
        models[name] = r
        out[name] = durations.public(r)
        xx = r["_x"]
        out[name]["fraction_below_2s"] = float(np.mean(xx <= np.log10(T90_CLASSIC_CUT_S)))
    # Model curves for the figures.
    grid = np.linspace(-2.5, 3.5, 601)
    curves = {"grid_log10_t90": grid}
    for name, r in models.items():
        two = r["_fits"]["plain"][2]
        curves[f"{name}__total"] = two.pdf(grid)
        curves[f"{name}__short"] = two.component_pdf(grid, 0)
        curves[f"{name}__long"] = two.component_pdf(grid, 1)
        if "_skew_model" in r:
            curves[f"{name}__skew_total"] = r["_skew_model"].pdf(grid)
        three = r["_fits"]["plain"][3]
        curves[f"{name}__k3_total"] = three.pdf(grid)
    np.savez_compressed(DERIVED_DIR / "duration_curves.npz", **curves)
    return out


# ---------------------------------------------------------------------------
# 4. Hardness
# ---------------------------------------------------------------------------


def _hardness_summary(log_t90, log_hr, label) -> dict:
    from sklearn.mixture import GaussianMixture

    x = np.column_stack([log_t90, log_hr])
    x = x[np.all(np.isfinite(x), axis=1)]
    short = x[:, 0] <= np.log10(T90_CLASSIC_CUT_S)
    mw = stats.mannwhitneyu(x[short, 1], x[~short, 1], alternative="greater")
    res = {"label": label, "n": int(len(x)), "n_short": int(short.sum()),
           "median_hr_short": float(10 ** np.median(x[short, 1])),
           "median_hr_long": float(10 ** np.median(x[~short, 1])),
           "mannwhitney_short_harder_pvalue": float(mw.pvalue),
           "spearman_t90_hr": float(stats.spearmanr(x[:, 0], x[:, 1]).statistic)}
    fits = {}
    for k in (1, 2, 3, 4):
        gm = GaussianMixture(k, covariance_type="full", n_init=10, random_state=RANDOM_SEED).fit(x)
        fits[k] = gm
    res["bic"] = {str(k): float(m.bic(x)) for k, m in fits.items()}
    res["bic_best_k"] = int(min(fits, key=lambda k: fits[k].bic(x)))
    two = fits[2]
    o = np.argsort(two.means_[:, 0])
    res["k2"] = {"weights": two.weights_[o].tolist(),
                 "median_t90_s": (10 ** two.means_[o, 0]).tolist(),
                 "median_hr": (10 ** two.means_[o, 1]).tolist(),
                 "covariances": two.covariances_[o].tolist()}
    three = fits[3]
    o3 = np.argsort(three.means_[:, 0])
    res["k3"] = {"weights": three.weights_[o3].tolist(),
                 "median_t90_s": (10 ** three.means_[o3, 0]).tolist(),
                 "median_hr": (10 ** three.means_[o3, 1]).tolist(),
                 "covariances": three.covariances_[o3].tolist()}
    return res


def run_hardness() -> dict:
    _log("hardness")
    g = catalogs.load_gbm()
    sp = spectra.spectral_table(g)
    b = catalogs.load_batse()
    # BATSE: both channel fluences measured (positive, at least 2 sigma).
    bok = ((b["fluence_2"] > 2 * b["fluence_2_err"]) & (b["fluence_3"] > 2 * b["fluence_3_err"])
           & np.isfinite(b["log_t90"]))
    out = {
        "batse": _hardness_summary(b.loc[bok, "log_t90"], np.log10(b.loc[bok, "hr32"]), "BATSE"),
        "gbm": _hardness_summary(g["log_t90"], np.log10(sp["hr32"]), "GBM"),
    }
    out["gbm"]["n_without_spectral_fit"] = int((sp["best_model"] == "").sum())
    out["gbm"]["n_without_fit_from_2024"] = int(((sp["best_model"] == "") & (g["trigger_time"] >= 60310)).sum())
    out["spectral_model_counts"] = sp["best_model"].replace("", "none").value_counts().to_dict()
    # A power-law best fit fixes HR32 by its photon index alone (a narrow band of values),
    # so check that the 2-D structure does not hinge on which model won.
    by_model = {}
    for m in spectra.MODELS:
        s = (sp["best_model"] == m).to_numpy()
        hr = sp["hr32"].to_numpy(float)[s]
        hr = hr[np.isfinite(hr) & (hr > 0)]
        if len(hr):
            by_model[m] = {"n": int(len(hr)), "median_hr": float(np.median(hr)),
                           "hr_p10_p90": np.percentile(hr, [10, 90]).tolist()}
    out["gbm"]["hr_by_best_model"] = by_model
    comp = (sp["best_model"] == "comp").to_numpy()
    out["gbm_comp_only"] = _hardness_summary(g.loc[comp, "log_t90"], np.log10(sp.loc[comp, "hr32"]),
                                             "GBM, Comp best fits only")
    # How well our integrals reproduce the catalogue's 10-1000 keV energy flux.
    chk = {}
    for m in spectra.MODELS:
        pars = spectra.model_params(g, m)
        okm = np.all([np.isfinite(v) for v in pars.values()], axis=0) & (pars["ampl"] > 0)
        sub = {k: v[okm] for k, v in pars.items()}
        flux = spectra.energy_integral(m, sub, *spectra.GBM_FLUENCE_BAND_KEV) * spectra.KEV_TO_ERG
        ratio = flux / g[f"flnc_{m}_ergflux"].to_numpy(float)[okm]
        ratio = ratio[np.isfinite(ratio)]
        chk[m] = {"n": int(len(ratio)), "median_ratio": float(np.median(ratio)),
                  "frac_within_1pct": float(np.mean(np.abs(ratio - 1) < 0.01)),
                  "frac_within_5pct": float(np.mean(np.abs(ratio - 1) < 0.05))}
    out["energy_flux_check"] = chk
    pd.DataFrame({"name": g["name"], "log_t90": g["log_t90"], "hr32": sp["hr32"],
                  "best_model": sp["best_model"]}).to_csv(DERIVED_DIR / "gbm_hardness.csv", index=False)
    return out


# ---------------------------------------------------------------------------
# 5. Intensity
# ---------------------------------------------------------------------------


def run_intensity() -> dict:
    _log("intensity")
    b = catalogs.load_batse()
    g = catalogs.load_gbm()
    out = {"batse_vvmax": {}}
    for label, sel in (("4b", b["in_4b"]), ("all", b["trigger"] > 0)):
        d = b[sel]
        out["batse_vvmax"][label] = {ts: intensity.v_over_vmax(d, ts) for ts in ("max", "64", "256", "1024")}
        for cls, s in (("short", d["t90"] <= T90_CLASSIC_CUT_S), ("long", d["t90"] > T90_CLASSIC_CUT_S)):
            out["batse_vvmax"][label][f"{cls}_max"] = intensity.v_over_vmax(d[s], "max")
            ts = "64" if cls == "short" else "1024"
            out["batse_vvmax"][label][f"{cls}_{ts}"] = intensity.v_over_vmax(d[s], ts)
    out["batse_vvmax"]["published_4br"] = LITERATURE["paciesas1999_vvmax"]
    p_mins = [0.5, 1, 2, 3, 5, 10, 20, 50]
    out["slopes"] = {
        "gbm_long_1024ms": intensity.slope_scan(g.loc[g["t90"] > 2, "flux_batse_1024"], p_mins),
        "gbm_short_64ms": intensity.slope_scan(g.loc[g["t90"] <= 2, "flux_batse_64"], p_mins),
        "gbm_short_256ms": intensity.slope_scan(g.loc[g["t90"] <= 2, "flux_batse_256"], p_mins),
        "gbm_short_1024ms": intensity.slope_scan(g.loc[g["t90"] <= 2, "flux_batse_1024"], p_mins),
        "batse_long_1024ms": intensity.slope_scan(b.loc[b["t90"] > 2, "pflux_1024"], p_mins),
        "batse_short_64ms": intensity.slope_scan(b.loc[b["t90"] <= 2, "pflux_64"], p_mins),
    }
    return out


# ---------------------------------------------------------------------------
# 6. MODEL: the Galactic halo squeeze
# ---------------------------------------------------------------------------


def run_halo(iso: dict, inten: dict) -> dict:
    _log("halo model")
    bx = catalogs.load_batse_exposure()
    r_c = np.geomspace(1, 400, 41)
    d_max = np.geomspace(5, 3000, 81)
    pred = halo.predict(r_c, d_max, bx["dec"], bx["4B"])
    b4 = iso["batse_4b"]
    ve = b4["vs_exposure"]
    # Dipole toward M31: expected value and spread for an isotropic sky seen
    # through the same exposure (dec-only exposure: z_M31 <sin dec>).
    s4 = catalogs.batse_4b_isotropy_sample()
    v = isotropy.unit_vectors(s4["ra"], s4["dec"])
    m31_icrs = isotropy.unit_vectors(*halo.M31_LB_DEG) @ isotropy.rotation_matrix("galactic")
    cos_m31_obs = float((v @ m31_icrs).mean())
    m31_exp = float(m31_icrs[2] * b4["exposure_moments"]["sin_dec"])
    m31_sig = float(np.sqrt((1 / 3) / len(v)))
    vv = inten["batse_vvmax"]["4b"]["max"]
    observed = {
        "cos_theta": (ve["cos_theta"]["observed"] - ve["cos_theta"]["expected"], ve["cos_theta"]["sigma"]),
        "sin2b": (ve["sin2b"]["observed"] - ve["sin2b"]["expected"], ve["sin2b"]["sigma"]),
        "cos_m31": (cos_m31_obs - m31_exp, m31_sig),
        "v_vmax": (vv["mean"], vv["error"]),
    }
    masks = halo.allowed(pred, observed)
    out = {"observed_excess": {k: list(v) for k, v in observed.items()},
           "grid_points": int(masks["all"].size), "allowed_points": int(masks["all"].sum()),
           "allowed_by_each": {k: int(m.sum()) for k, m in masks.items()},
           "r0_kpc": halo.R0_KPC, "m31_kpc": halo.M31_DIST_KPC}
    if masks["all"].any():
        i, j = np.nonzero(masks["all"])
        out["allowed_r_c_kpc"] = [float(r_c[i].min()), float(r_c[i].max())]
        out["allowed_d_max_kpc"] = [float(d_max[j].min()), float(d_max[j].max())]
    np.savez_compressed(DERIVED_DIR / "halo_grid.npz", r_c=r_c, d_max=d_max,
                        **{k: pred[k] for k in ("cos_theta", "sin2b", "cos_m31", "v_vmax", "frac_m31")},
                        **{f"mask_{k}": m for k, m in masks.items()})
    return out


# ---------------------------------------------------------------------------
# 7-8. Redshifts and energetics
# ---------------------------------------------------------------------------


def run_redshifts() -> dict:
    _log("redshifts")
    zs = energetics.redshift_sample()
    out = energetics.redshift_comparison(zs)
    zs[["name", "z", "z_source", "z_quality", "class", "bat_t90", "short_flag", "swift_triggered"]] \
        .to_csv(DERIVED_DIR / "redshift_sample.csv", index=False)
    out["matching"] = {"false_matches": catalogs.false_match_rate()}
    out["lookback"] = _lookback_table(out)
    return out


def _lookback_table(zres: dict) -> dict:
    """How long ago the light left, and the age of the universe then (Planck 2018)."""
    from astropy.cosmology import Planck18

    zs = {"long_median": zres["long"]["median"], "short_median": zres["short"]["median"]}
    zs.update({nb.name: nb.z for nb in NAMED_BURSTS if nb.name in ("GRB 170817A", "GRB 221009A", "GRB 090423")})
    return {k: {"z": float(z), "lookback_gyr": float(Planck18.lookback_time(z).value),
                "age_then_gyr": float(Planck18.age(z).value),
                "luminosity_distance_mpc": float(Planck18.luminosity_distance(z).value)}
            for k, z in zs.items()}


def _amati_mask(en: pd.DataFrame) -> pd.Series:
    """Bursts that enter the Amati fits.

    A measured E_peak from a peaked best fit (no fallbacks), an E_iso, and not
    one of the named bursts: those are the oddballs the fits are compared
    against (a short collapsar, two long mergers, the record, the farthest),
    whichever rule matched their redshift.
    """
    named = {nb.gbm for nb in NAMED_BURSTS if nb.gbm}
    return (en["epeak_ok"] & np.isfinite(en["e_iso"]) & (en["peak_model_flag"] == "")
            & (en["match_rule"] != "named") & ~en["gbm_name"].isin(named))


def _amati_by_peak_model(en: pd.DataFrame) -> dict:
    """Long-burst Amati fits split by the spectral model that supplied E_peak.

    A Comptonized spectrum (power law with an exponential cutoff) has no
    high-energy tail; a Band fit does. Smoothly broken power-law fits are in
    neither: the catalogue table gives no errors for their parameters, so
    their E_peak never passes the error cut.
    """
    fits = {}
    for lab, models in (("long_band", ("band",)), ("long_comp", ("comp",))):
        s = _amati_mask(en) & (en["class"] == "long") & en["peak_model"].isin(models)
        d = en[s]
        sy = energetics.log_ep_error(d["epeak_obs"], d["epeak_err_lo"], d["epeak_err_hi"])
        fits[lab] = energetics.amati_fit(np.log10(d["e_iso"] / 1e52), np.log10(d["ep_rest"]), sy)
    return fits


def run_energetics() -> dict:
    _log("energetics")
    en = energetics.gbm_energetics()
    m = catalogs.match_gbm_redshifts()
    out = {"n_matched": int(len(m)), "match_rules": m["rule"].value_counts().to_dict(),
           "n_with_e_iso": int(np.isfinite(en["e_iso"]).sum()),
           "n_epeak_ok": int(en["epeak_ok"].sum())}
    fits = {}
    for cls in ("long", "short"):
        s = _amati_mask(en) & (en["class"] == cls)
        d = en[s]
        sy = energetics.log_ep_error(d["epeak_obs"], d["epeak_err_lo"], d["epeak_err_hi"])
        if len(d) >= 8:
            fits[cls] = energetics.amati_fit(np.log10(d["e_iso"] / 1e52), np.log10(d["ep_rest"]), sy)
    fits.update(_amati_by_peak_model(en))
    out["amati"] = fits
    out["amati_literature"] = LITERATURE["amati"]
    # The named bursts against the long-burst relation.
    named = {}
    for nb in NAMED_BURSTS:
        row = en[en["grb"] == nb.name]
        lit = LITERATURE["named"].get(nb.name, {})
        e_iso = float(row["e_iso"].iloc[0]) if len(row) and np.isfinite(row["e_iso"].iloc[0]) else None
        ep = float(row["ep_rest"].iloc[0]) if len(row) and np.isfinite(row["ep_rest"].iloc[0]) else None
        src = "GBM catalogue fit"
        if e_iso is None and lit.get("e_iso_erg"):
            e_iso, ep, src = lit["e_iso_erg"], lit.get("ep_rest_kev"), lit.get("ref", "literature")
        entry = {"z": nb.z, "e_iso_erg": e_iso, "ep_rest_kev": ep, "source": src, "literature": lit}
        if e_iso and ep and "long" in fits:
            entry["offset_from_long_relation_sigma"] = energetics.offset_sigma(fits["long"], e_iso, ep)
        named[nb.name] = entry
    out["named"] = named
    # GBM's horizon: the faintest 5% of fluences, a typical long-burst spectrum.
    g = catalogs.load_gbm()
    sp = spectra.spectral_table(g)
    flu = sp["fluence_erg_cm2"].to_numpy(float)
    f5 = float(np.nanpercentile(flu[np.isfinite(flu) & (flu > 0)], 5))
    long_ok = (en["class"] == "long") & en["epeak_ok"]
    ep_med = float(np.median(en.loc[long_ok, "ep_rest"]))
    zg = np.geomspace(0.005, 12, 200)
    out["threshold"] = {"fluence_5th_percentile": f5, "ep_rest_kev": ep_med, "alpha": -1.0}
    np.savez_compressed(DERIVED_DIR / "eiso_threshold.npz", z=zg,
                        e_iso=energetics.threshold_e_iso(zg, f5, ep_med))
    en.to_csv(DERIVED_DIR / "gbm_energetics.csv", index=False)
    out["e_iso_range_erg"] = [float(np.nanmin(en["e_iso"])), float(np.nanmax(en["e_iso"]))]
    return out


# ---------------------------------------------------------------------------
# Samples and provenance
# ---------------------------------------------------------------------------


def run_rates(exp_res: dict) -> dict:
    """How often bursts go off: the rate seen, and the all-sky rate it implies.

    The all-sky rate divides the rate seen by the sky-averaged exposure (the
    fraction of the time an average direction was in view). Dead time the
    exposure leaves out (data gaps, triggering disabled after a trigger or
    during solar flares) is not corrected for, so these are lower limits,
    each for its own instrument's sensitivity.
    """
    g = catalogs.load_gbm()
    b = catalogs.load_batse()
    gbm_days = float(CUTOFF_MJD - GBM_TRIGGER_START_MJD)
    batse_days = float(b["mjd"].max() - b["mjd"].min())
    gbm_seen, batse_seen = len(g) / gbm_days, len(b) / batse_days
    eff = exp_res["zenith_efficiency"]["weighted_sky_mean"]["all"]
    out = {"gbm": {"n": int(len(g)), "days": gbm_days, "seen_per_day": gbm_seen,
                   "sky_mean_geometric": exp_res["sky_mean"], "sky_mean_effective": eff,
                   "all_sky_per_day_geometric": gbm_seen / exp_res["sky_mean"],
                   "all_sky_per_day_effective": gbm_seen / eff},
           "batse": {"n": int(len(b)), "days": batse_days, "seen_per_day": batse_seen,
                     "sky_mean_4b": exp_res["batse_4b"]["sky_mean"],
                     "all_sky_per_day_4b_exposure": batse_seen / exp_res["batse_4b"]["sky_mean"]}}
    out["gbm"]["all_sky_per_year_effective"] = 365.25 * out["gbm"]["all_sky_per_day_effective"]
    return out


def run_samples() -> dict:
    g = catalogs.load_gbm()
    b = catalogs.load_batse()
    sw = catalogs.load_swift()
    gr = catalogs.load_greiner()
    zt = catalogs.redshift_table()
    loc = g["localization_source"].replace("", "unknown")
    return {
        "gbm": {"n_downloaded": g.attrs.get("n_downloaded"), "n": int(len(g)),
                "first": g["name"].iloc[0], "last": g["name"].iloc[-1],
                "n_4th_catalog_window": int(g["in_4th_catalog"].sum()),
                "n_with_t90": int(np.isfinite(g["log_t90"]).sum()),
                "n_short_2s": int(g["short_2s"].sum()),
                "n_gbm_positions": int(g["gbm_position"].sum()),
                "localization_sources": loc.value_counts().head(12).to_dict(),
                "gbm_position_error_deg_q05_50_95":
                    np.nanpercentile(g.loc[g["gbm_position"], "error_radius"], [5, 50, 95]).tolist(),
                "trigger_timescales_ms": g["trigger_timescale"].value_counts().sort_index().to_dict()},
        "batse": {"n": int(len(b)), "n_4b": int(b["in_4b"].sum()), "n_with_t90": int(np.isfinite(b["log_t90"]).sum()),
                  "n_with_hr32": int(np.isfinite(b["hr32"]).sum()),
                  "n_with_cmax_cmin_any": int(b[list(intensity.BATSE_CM_COLUMNS.values())].notna().any(axis=1).sum())},
        "swift": {"n": int(len(sw)), "n_with_bat_t90": int((sw["bat_t90"] > 0).sum()),
                  "z_quality": sw["z_swift_quality"].replace("", "none").value_counts().to_dict()},
        "greiner": {"n": int(len(gr)), "z_quality": gr["z_greiner_quality"].replace("", "none").value_counts().to_dict(),
                    "n_short_flag": int(gr["short_flag"].sum())},
        "redshifts": {"n_spectroscopic": int(zt["z_quality"].isin(catalogs.SPECTROSCOPIC).sum())},
    }


def run_all(*, quick: bool = False) -> dict:
    rng = np.random.default_rng(RANDOM_SEED)
    t0 = time.time()
    res = {"meta": {"cutoff_mjd": CUTOFF_MJD, "cutoff_label": CUTOFF_LABEL,
                    "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
                    "random_seed": RANDOM_SEED, "quick": quick,
                    "n_mc": ISOTROPY_N_MC, "n_scramble": ISOTROPY_N_SCRAMBLE}}
    man = json.loads(MANIFEST_PATH.read_text()) if MANIFEST_PATH.exists() else {}
    res["meta"]["data_files"] = len(man.get("files", {}))
    res["samples"] = run_samples()
    res["exposure"] = run_exposure()
    res["isotropy"] = run_isotropy(res["exposure"], rng)
    res["position_sources"] = run_position_sources()
    res["durations"] = run_durations(rng, quick=quick)
    res["hardness"] = run_hardness()
    res["intensity"] = run_intensity()
    res["halo"] = run_halo(res["isotropy"], res["intensity"])
    res["redshifts"] = run_redshifts()
    res["energetics"] = run_energetics()
    res["rates"] = run_rates(res["exposure"])
    res["meta"]["runtime_s"] = round(time.time() - t0, 1)
    RESULTS_PATH.write_text(json.dumps(_jsonable(res), indent=1))
    _log(f"wrote {RESULTS_PATH.name} ({res['meta']['runtime_s']} s)")
    return res
