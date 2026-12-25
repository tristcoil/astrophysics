"""How far away are the bursts, and how much energy do they release?

Only bursts whose afterglow (or host galaxy) was found and measured have a
redshift: about 600 since 1997, out of tens of thousands of bursts. Swift's
arcsecond positions made most of them possible.

* Redshift distributions of short and long bursts (from Greiner's and the
  Swift team's compilations).
* E_iso, the energy a burst would have emitted if it shone equally in all
  directions, from GBM's fluence and spectrum for the GBM bursts that have a
  redshift; and the Amati relation between E_iso and the rest-frame peak
  energy E_p,i = (1 + z) E_peak.
* GBM's detection threshold drawn across the E_iso - z plane: below it, a
  burst at that redshift is too faint to be seen.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import optimize, stats

import catalogs
import spectra
from config import EISO_BAND_KEV, T90_CLASSIC_CUT_S

#: Quality cut for using a burst's E_peak: inside the band GBM measures (with
#: margin) and constrained to better than a factor of two.
EPEAK_RANGE_KEV = (10.0, 1.0e4)
EPEAK_MAX_REL_ERR = 1.0


# ---------------------------------------------------------------------------
# Redshift distributions
# ---------------------------------------------------------------------------


def classify(df: pd.DataFrame, t90_col: str = "bat_t90") -> np.ndarray:
    """'short' if Greiner marks the burst short (S) or its T90 is <= 2 s, else 'long'.

    Greiner's S includes short bursts with extended emission, whose Swift T90
    can be long; mergers like GRB 211211A that look long are not marked.
    """
    t90 = pd.to_numeric(df[t90_col], errors="coerce").to_numpy(float)
    short = df["short_flag"].to_numpy(bool) | (np.isfinite(t90) & (t90 <= T90_CLASSIC_CUT_S))
    return np.where(short, "short", "long")


def redshift_sample() -> pd.DataFrame:
    zt = catalogs.redshift_table()
    zt = zt[np.isfinite(zt["z"]) & zt["z_quality"].isin(catalogs.SPECTROSCOPIC)].copy()
    zt["class"] = classify(zt)
    return zt.reset_index(drop=True)


def describe_z(z) -> dict:
    z = np.asarray(z, float)
    z = z[np.isfinite(z)]
    if not len(z):
        return {"n": 0}
    q = np.percentile(z, [10, 25, 50, 75, 90])
    return {"n": int(len(z)), "median": float(q[2]), "q10": float(q[0]), "q25": float(q[1]),
            "q75": float(q[3]), "q90": float(q[4]), "mean": float(z.mean()), "max": float(z.max()),
            "frac_above_2": float(np.mean(z > 2)), "frac_below_0p5": float(np.mean(z < 0.5))}


def redshift_comparison(zs: pd.DataFrame) -> dict:
    long_z = zs.loc[zs["class"] == "long", "z"].to_numpy()
    short_z = zs.loc[zs["class"] == "short", "z"].to_numpy()
    ks = stats.ks_2samp(short_z, long_z)
    mw = stats.mannwhitneyu(short_z, long_z, alternative="less")
    sw = zs["swift_triggered"].to_numpy(bool)
    out = {
        "long": describe_z(long_z), "short": describe_z(short_z),
        "long_swift_triggered": describe_z(zs.loc[(zs["class"] == "long") & sw, "z"]),
        "short_swift_triggered": describe_z(zs.loc[(zs["class"] == "short") & sw, "z"]),
        "ks_statistic": float(ks.statistic), "ks_pvalue": float(ks.pvalue),
        "mannwhitney_short_lower_pvalue": float(mw.pvalue),
        "n_from_greiner": int((zs["z_source"] == "Greiner").sum()),
        "n_from_swift_only": int((zs["z_source"] == "Swift").sum()),
    }
    # Where does GRB 221009A sit among long bursts?
    boat = zs[zs["name"] == "GRB 221009A"]
    if len(boat):
        zb = float(boat["z"].iloc[0])
        out["grb221009a"] = {"z": zb, "fraction_of_long_bursts_nearer": float(np.mean(long_z < zb)),
                             "n_long_nearer": int(np.sum(long_z < zb))}
    # Greiner vs Swift where both give a spectroscopic redshift.
    both = zs[zs["z_greiner_quality"].isin(catalogs.SPECTROSCOPIC)
              & zs["z_swift_quality"].isin(catalogs.SPECTROSCOPIC)]
    dz = (both["z_greiner"] - both["z_swift"]).to_numpy(float)
    big = np.abs(dz) > 0.01 * (1 + both["z_greiner"].to_numpy(float))
    out["greiner_vs_swift"] = {"n_both": int(len(both)), "n_differ_by_more_than_1pct": int(big.sum()),
                               "examples": both.loc[big, ["name", "z_greiner", "z_swift"]]
                               .head(12).to_dict("records")}
    return out


# ---------------------------------------------------------------------------
# Energies of GBM bursts with redshifts
# ---------------------------------------------------------------------------


def gbm_energetics() -> pd.DataFrame:
    """One row per GBM burst with a redshift: E_iso, E_p,i, durations, quality flags."""
    gbm = catalogs.load_gbm()
    spec = spectra.spectral_table(gbm)
    m = catalogs.match_gbm_redshifts()
    rows = gbm.iloc[m["gbm_index"].to_numpy()].reset_index(drop=True)
    sp = spec.iloc[m["gbm_index"].to_numpy()].reset_index(drop=True)
    z = m["z"].to_numpy(float)
    kc = spectra.k_correction(rows, sp, z)
    out = pd.DataFrame({
        "grb": m["grb"], "gbm_name": m["gbm_name"], "z": z, "z_source": m["z_source"],
        "match_rule": m["rule"], "t90_gbm": rows["t90"].to_numpy(float),
        "short_flag": m["short_flag"].to_numpy(bool),
        "best_model": sp["best_model"], "peak_model": sp["peak_model"],
        "peak_model_flag": sp["peak_model_flag"],
        "epeak_obs": sp["epeak_kev"], "epeak_err_lo": sp["epeak_err_lo"],
        "epeak_err_hi": sp["epeak_err_hi"], "fluence": sp["fluence_erg_cm2"],
        "fluence_err": sp["fluence_err"], "k_corr": kc,
    })
    out["class"] = np.where(out["short_flag"] | (out["t90_gbm"] <= T90_CLASSIC_CUT_S), "short", "long")
    out["e_iso"] = spectra.e_iso_erg(out["fluence"], z, kc)
    out["ep_rest"] = out["epeak_obs"] * (1 + z)
    rel = out["epeak_err_hi"] / out["epeak_obs"]
    out["epeak_ok"] = ((out["epeak_obs"] > EPEAK_RANGE_KEV[0]) & (out["epeak_obs"] < EPEAK_RANGE_KEV[1])
                       & (rel < EPEAK_MAX_REL_ERR))
    return out


def amati_fit(log_eiso52, log_ep, sig_log_ep, *, n_boot: int = 500, rng=None) -> dict:
    """log10 E_p,i = a + b log10(E_iso / 1e52 erg), with Gaussian intrinsic scatter.

    Maximum likelihood with each point's variance sigma_int^2 + sigma_y^2
    (D'Agostini 2005); E_iso errors (a few per cent) are negligible next to
    the scatter. Bootstrap over bursts for the uncertainties.
    """
    x, y, sy = (np.asarray(v, float) for v in (log_eiso52, log_ep, sig_log_ep))

    def nll(p, xx, yy, ss):
        a, b, ls = p
        v = np.exp(2 * ls) + ss ** 2
        return 0.5 * np.sum(np.log(v) + (yy - a - b * xx) ** 2 / v)

    def fit(xx, yy, ss):
        b0, a0 = np.polyfit(xx, yy, 1)
        r = optimize.minimize(nll, [a0, b0, np.log(0.2)], args=(xx, yy, ss), method="Nelder-Mead",
                              options={"xatol": 1e-9, "fatol": 1e-11, "maxiter": 20000})
        return r.x

    def symmetric(xx, yy):
        """OLS(Y|X), OLS(X|Y) and their bisector (Isobe et al. 1990)."""
        b1 = np.polyfit(xx, yy, 1)[0]
        b2 = 1.0 / np.polyfit(yy, xx, 1)[0]
        b3 = (b1 * b2 - 1 + np.sqrt((1 + b1 ** 2) * (1 + b2 ** 2))) / (b1 + b2)
        return b1, b2, b3

    best = fit(x, y, sy)
    rng = np.random.default_rng(7) if rng is None else rng
    boots, sym_boots = [], []
    for _ in range(n_boot):
        i = rng.integers(0, len(x), len(x))
        boots.append(fit(x[i], y[i], sy[i]))
        sym_boots.append(symmetric(x[i], y[i]))
    boots, sym_boots = np.array(boots), np.array(sym_boots)
    a, b, ls = best
    s_yx, s_xy, s_bis = symmetric(x, y)
    return {"n": int(len(x)), "log10_K_keV": float(a), "K_keV": float(10 ** a), "slope": float(b),
            "sigma_int_dex": float(np.exp(ls)),
            "log10_K_err": float(np.std(boots[:, 0], ddof=1)), "slope_err": float(np.std(boots[:, 1], ddof=1)),
            "sigma_int_err": float(np.std(np.exp(boots[:, 2]), ddof=1)),
            "pearson_r": float(np.corrcoef(x, y)[0, 1]), "spearman_rho": float(stats.spearmanr(x, y).statistic),
            "slope_ols_x_on_y": float(s_xy), "slope_ols_x_on_y_err": float(np.std(sym_boots[:, 1], ddof=1)),
            "slope_bisector": float(s_bis), "slope_bisector_err": float(np.std(sym_boots[:, 2], ddof=1)),
            # The bisector line passes through the sample means.
            "K_keV_bisector": float(10 ** (y.mean() - s_bis * x.mean())),
            "mean_log10_eiso52": float(x.mean()), "mean_log10_ep": float(y.mean()),
            "x_range_log10": [float(x.min()), float(x.max())]}


def offset_sigma(fit: dict, e_iso, ep_rest) -> float:
    """How far a burst sits from a fitted relation, in units of its intrinsic scatter."""
    pred = fit["log10_K_keV"] + fit["slope"] * np.log10(e_iso / 1e52)
    return float((np.log10(ep_rest) - pred) / fit["sigma_int_dex"])


def log_ep_error(ep, lo, hi) -> np.ndarray:
    """Symmetrized 1-sigma error of log10 E_peak from the catalogue's +/- errors."""
    ep, lo, hi = (np.asarray(v, float) for v in (ep, lo, hi))
    with np.errstate(invalid="ignore", divide="ignore"):
        up = np.log10((ep + hi) / ep)
        dn = np.log10(ep / np.clip(ep - lo, 1e-3, None))
    return 0.5 * (up + dn)


# ---------------------------------------------------------------------------
# GBM's horizon in the E_iso - z plane
# ---------------------------------------------------------------------------


def threshold_e_iso(z_grid, fluence_lim: float, ep_rest_kev: float, alpha: float = -1.0) -> np.ndarray:
    """E_iso of a burst at redshift z whose 10-1000 keV fluence is fluence_lim.

    The spectrum is a Comptonized shape with low-energy index alpha and rest
    peak ep_rest_kev, the typical long burst; the curve moves with that choice
    by a factor of order unity.
    """
    z = np.asarray(z_grid, float)
    n = len(z)
    params = {"ampl": np.ones(n), "epeak": ep_rest_kev / (1 + z), "index": np.full(n, alpha),
              "pivot": np.full(n, 100.0)}
    lo, hi = EISO_BAND_KEV
    num = spectra.energy_integral("comp", params, lo / (1 + z), hi / (1 + z))
    den = spectra.energy_integral("comp", params, *spectra.GBM_FLUENCE_BAND_KEV)
    return spectra.e_iso_erg(np.full(n, fluence_lim), z, num / den)
