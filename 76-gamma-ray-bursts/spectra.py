"""GBM's spectral fits, turned into hardness ratios and burst energies.

The GBM catalogue fits each burst's time-integrated ("fluence") spectrum with
four photon-spectrum shapes N(E) (photons cm^-2 s^-1 keV^-1), in the RMfit
conventions of the GBM spectral catalogues (Gruber et al. 2014, section 3;
Poolakkil et al. 2021):

* PL   power law            A (E/E_piv)^index
* COMP Comptonized          A (E/E_piv)^index exp(-(index + 2) E / E_peak)
* BAND Band et al. (1993)   two power laws joined smoothly, peak E_peak in nu F_nu
* SBPL smoothly broken power law (Kaneko et al. 2006), break scale in decades

E_peak is where E^2 N(E), the energy per logarithmic band, peaks. Every
quantity used here is an integral of E N(E): an energy flux. The amplitude A
is checked by re-deriving the catalogue's own 10-1000 keV energy fluence.

* hardness ratio HR32: energy fluence in 100-300 keV over 50-100 keV
  (BATSE's channels 3 and 2), a ratio of two integrals, independent of A.
* E_iso: the energy the burst would have emitted if it shone equally in all
  directions, 4 pi d_L^2 S_bol / (1 + z), where S_bol is the fluence moved to
  the rest-frame 1-10,000 keV band (the "k-correction").
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from config import EISO_BAND_KEV

KEV_TO_ERG = 1.602176634e-9
GBM_FLUENCE_BAND_KEV = (10.0, 1000.0)
MODELS = ("band", "comp", "plaw", "sbpl")


# ---------------------------------------------------------------------------
# Photon spectra, vectorized over bursts (parameters broadcast against E)
# ---------------------------------------------------------------------------


def band(e, ampl, epeak, alpha, beta, pivot=100.0):
    e = np.asarray(e, float)
    ec = (alpha - beta) * epeak / (alpha + 2.0)  # where the two pieces join
    low = ampl * (e / pivot) ** alpha * np.exp(-(alpha + 2.0) * e / epeak)
    with np.errstate(over="ignore", invalid="ignore"):
        high = ampl * (ec / pivot) ** (alpha - beta) * np.exp(beta - alpha) * (e / pivot) ** beta
    return np.where(e < ec, low, high)


def comp(e, ampl, epeak, index, pivot):
    e = np.asarray(e, float)
    return ampl * (e / pivot) ** index * np.exp(-(index + 2.0) * e / epeak)


def plaw(e, ampl, index, pivot):
    return ampl * (np.asarray(e, float) / pivot) ** index


def sbpl(e, ampl, indx1, indx2, brken, brksc, pivot):
    """Kaneko et al. (2006) eq. 5: log10 N rises with slope b + m tanh(q)."""
    e = np.asarray(e, float)
    b, m = (indx1 + indx2) / 2.0, (indx2 - indx1) / 2.0
    q = np.log10(e / brken) / brksc
    qp = np.log10(pivot / brken) / brksc
    a = m * brksc * _log_cosh(q)
    ap = m * brksc * _log_cosh(qp)
    return ampl * (e / pivot) ** b * 10.0 ** (a - ap)


def _log_cosh(q):
    q = np.abs(q)
    return q + np.log1p(np.exp(-2.0 * q)) - np.log(2.0)


def sbpl_epeak(indx1, indx2, brken, brksc):
    """nu F_nu peak of an SBPL: where the local index b + m tanh(q) equals -2."""
    b, m = (indx1 + indx2) / 2.0, (indx2 - indx1) / 2.0
    with np.errstate(invalid="ignore", divide="ignore"):
        t = (-2.0 - b) / m
        ok = (indx1 > -2.0) & (indx2 < -2.0)
        return np.where(ok, brken * 10.0 ** (brksc * np.arctanh(np.clip(t, -0.999999999, 0.999999999))),
                        np.nan)


# ---------------------------------------------------------------------------
# Per-burst model parameters from the catalogue
# ---------------------------------------------------------------------------


def model_params(df: pd.DataFrame, model: str) -> dict:
    p = f"flnc_{model}_"
    if model == "band":
        return dict(ampl=df[p + "ampl"].to_numpy(float), epeak=df[p + "epeak"].to_numpy(float),
                    alpha=df[p + "alpha"].to_numpy(float), beta=df[p + "beta"].to_numpy(float))
    if model == "comp":
        return dict(ampl=df[p + "ampl"].to_numpy(float), epeak=df[p + "epeak"].to_numpy(float),
                    index=df[p + "index"].to_numpy(float), pivot=df[p + "pivot"].to_numpy(float))
    if model == "plaw":
        return dict(ampl=df[p + "ampl"].to_numpy(float), index=df[p + "index"].to_numpy(float),
                    pivot=df[p + "pivot"].to_numpy(float))
    if model == "sbpl":
        return dict(ampl=df[p + "ampl"].to_numpy(float), indx1=df[p + "indx1"].to_numpy(float),
                    indx2=df[p + "indx2"].to_numpy(float), brken=df[p + "brken"].to_numpy(float),
                    brksc=df[p + "brksc"].to_numpy(float), pivot=df[p + "pivot"].to_numpy(float))
    raise ValueError(model)


_FUNCS = {"band": band, "comp": comp, "plaw": plaw, "sbpl": sbpl}


def photon_spectrum(model: str, e, params: dict):
    """N(E) for each burst (rows) at energies e (columns, or broadcast)."""
    pr = {k: np.asarray(v, float)[:, None] for k, v in params.items()}
    return _FUNCS[model](e, **pr)


def energy_integral(model: str, params: dict, lo, hi, n: int = 801) -> np.ndarray:
    """Integral of E N(E) dE (keV cm^-2 s^-1) from lo to hi for each burst.

    Simpson's rule in ln E on n points; `lo` and `hi` may differ per burst.
    """
    nb = len(next(iter(params.values())))
    lo = np.broadcast_to(np.asarray(lo, float), (nb,))
    hi = np.broadcast_to(np.asarray(hi, float), (nb,))
    out = np.empty(nb)
    t = np.linspace(0.0, 1.0, n)
    w = np.ones(n)
    w[1:-1:2], w[2:-1:2] = 4.0, 2.0  # Simpson weights (n odd)
    for s in range(0, nb, 512):
        sl = slice(s, s + 512)
        lnlo, lnhi = np.log(lo[sl])[:, None], np.log(hi[sl])[:, None]
        lne = lnlo + (lnhi - lnlo) * t[None, :]
        e = np.exp(lne)
        sub = {k: np.asarray(v, float)[sl] for k, v in params.items()}
        f = photon_spectrum(model, e, sub) * e * e  # E N(E) dE = E^2 N(E) d ln E
        h = (lnhi - lnlo)[:, 0] / (n - 1)
        out[sl] = h / 3.0 * (f * w[None, :]).sum(1)
    return out


# ---------------------------------------------------------------------------
# Catalogue-level quantities
# ---------------------------------------------------------------------------


def fluence_check(df: pd.DataFrame, model: str) -> pd.DataFrame:
    """Our 10-1000 keV energy fluence from the fit parameters vs the catalogue's."""
    pars = model_params(df, model)
    ok = np.all([np.isfinite(v) for v in pars.values()], axis=0) & (pars["ampl"] > 0)
    dur = (df["flnc_spectrum_stop"] - df["flnc_spectrum_start"]).to_numpy(float)
    ours = np.full(len(df), np.nan)
    sub = {k: v[ok] for k, v in pars.items()}
    if ok.any():
        ours[ok] = energy_integral(model, sub, *GBM_FLUENCE_BAND_KEV) * KEV_TO_ERG * dur[ok]
    cat = df[f"flnc_{model}_ergflnc"].to_numpy(float)
    return pd.DataFrame({"name": df["name"].to_numpy(), "ours": ours, "catalogue": cat,
                         "ratio": ours / cat})


def best_model(df: pd.DataFrame) -> np.ndarray:
    """'band', 'comp', 'plaw', 'sbpl' or '' for each burst."""
    return df["flnc_best_fitting_model"].str.replace("flnc_", "", regex=False).to_numpy()


def epeak_of(df: pd.DataFrame, model: str) -> np.ndarray:
    if model in ("band", "comp"):
        return df[f"flnc_{model}_epeak"].to_numpy(float)
    if model == "sbpl":
        p = model_params(df, "sbpl")
        return sbpl_epeak(p["indx1"], p["indx2"], p["brken"], p["brksc"])
    return np.full(len(df), np.nan)


def is_peaked(df: pd.DataFrame) -> dict:
    """Per model: does the fit have a maximum in nu F_nu (a real E_peak)?"""
    f = lambda c: df[c].to_numpy(float)  # noqa: E731
    with np.errstate(invalid="ignore"):
        return {"band": (f("flnc_band_alpha") > -2.0) & (f("flnc_band_beta") < -2.0),
                "comp": f("flnc_comp_index") > -2.0,
                "sbpl": (f("flnc_sbpl_indx1") > -2.0) & (f("flnc_sbpl_indx2") < -2.0)}


def spectral_table(df: pd.DataFrame) -> pd.DataFrame:
    """Hardness ratio, E_peak and observed fluence for every GBM burst with a fit.

    The spectral model is the catalogue's best one. For E_peak (and the
    k-correction) the fit must have a peak in nu F_nu: Band needs alpha > -2
    and beta < -2, Comptonized index > -2, SBPL indx1 > -2 and indx2 < -2.
    A Band or SBPL fit whose nu F_nu still rises at 10 MeV (beta >= -2) puts
    no peak in the band, and its 'E_peak' parameter is not one; integrating
    it to 10 MeV in the rest frame inflates E_iso. Those bursts, and bursts
    whose best model is the power law, fall back to their Comptonized fit
    when that fit is peaked and has a finite peak energy with a finite upper
    error (flags 'comp_for_unpeaked' and 'comp_for_plaw'); otherwise they get
    no E_peak and no E_iso.
    """
    best = best_model(df)
    n = len(df)
    out = pd.DataFrame({"name": df["name"].to_numpy(), "best_model": best})
    hr = np.full(n, np.nan)
    for m in MODELS:
        s = best == m
        if not s.any():
            continue
        p = {k: v[s] for k, v in model_params(df, m).items()}
        num = energy_integral(m, p, 100.0, 300.0)
        den = energy_integral(m, p, 50.0, 100.0)
        hr[s] = num / den
    out["hr32"] = hr
    # Peaked model for E_peak and k-corrections.
    peaked = is_peaked(df)
    best_ok = np.zeros(n, bool)
    for m, ok in peaked.items():
        best_ok |= (best == m) & ok
    peak_model = np.where(best_ok, best, "")
    comp_ep = df["flnc_comp_epeak"].to_numpy(float)
    comp_ok = peaked["comp"] & np.isfinite(comp_ep) & (comp_ep > 0) \
        & np.isfinite(df["flnc_comp_epeak_pos_err"].to_numpy(float))
    fallback = ~best_ok & np.isin(best, ("band", "sbpl", "plaw")) & comp_ok
    peak_model = np.where(fallback, "comp", peak_model)
    out["peak_model"] = peak_model
    out["peak_model_flag"] = np.where(fallback & (best == "plaw"), "comp_for_plaw",
                                      np.where(fallback, "comp_for_unpeaked", ""))
    ep = np.full(n, np.nan)
    ep_lo = np.full(n, np.nan)
    ep_hi = np.full(n, np.nan)
    flu = np.full(n, np.nan)
    flu_err = np.full(n, np.nan)
    for m in ("band", "comp", "sbpl"):
        s = peak_model == m
        if not s.any():
            continue
        ep[s] = epeak_of(df, m)[s]
        if m in ("band", "comp"):
            ep_hi[s] = df[f"flnc_{m}_epeak_pos_err"].to_numpy(float)[s]
            ep_lo[s] = df[f"flnc_{m}_epeak_neg_err"].to_numpy(float)[s]
        flu[s] = df[f"flnc_{m}_ergflnc"].to_numpy(float)[s]
        flu_err[s] = df[f"flnc_{m}_ergflnc_error"].to_numpy(float)[s]
    out["epeak_kev"] = ep
    out["epeak_err_lo"] = ep_lo
    out["epeak_err_hi"] = ep_hi
    out["fluence_erg_cm2"] = flu  # 10-1000 keV, from the peaked model
    out["fluence_err"] = flu_err
    return out


def k_correction(df: pd.DataFrame, spec: pd.DataFrame, z) -> np.ndarray:
    """Fluence in the rest-frame band EISO_BAND_KEV over the observed 10-1000 keV fluence."""
    z = np.asarray(z, float)
    kc = np.full(len(df), np.nan)
    lo, hi = EISO_BAND_KEV
    for m in ("band", "comp", "sbpl"):
        s = (spec["peak_model"].to_numpy() == m) & np.isfinite(z)
        if not s.any():
            continue
        p = {k: v[s] for k, v in model_params(df, m).items()}
        num = energy_integral(m, p, lo / (1 + z[s]), hi / (1 + z[s]))
        den = energy_integral(m, p, *GBM_FLUENCE_BAND_KEV)
        kc[s] = num / den
    return kc


def e_iso_erg(fluence_erg_cm2, z, kcorr) -> np.ndarray:
    """Isotropic-equivalent energy, Planck 2018 cosmology."""
    from astropy.cosmology import Planck18

    z = np.asarray(z, float)
    dl_cm = Planck18.luminosity_distance(z).to_value("cm")
    return 4.0 * np.pi * dl_cm ** 2 * np.asarray(fluence_erg_cm2) * np.asarray(kcorr) / (1.0 + z)
