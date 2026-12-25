"""Dark-matter halos at z > 10: how many, how clustered, how bright their galaxies can be.

Three uses in J8:

1. **Cosmic variance.** A pencil beam through GOODS-S samples one patch of the
   universe; whether it happens to be over- or under-dense changes the count.
   For galaxies of bias b the fractional scatter is sigma_cv = b sigma_DM, with
   sigma_DM the rms linear dark-matter fluctuation in the survey volume (a box:
   the field's area by the window's depth) and b the bias of the halos that host
   galaxies of that brightness (abundance matching: the n-th most massive halo
   hosts the n-th brightest galaxy).
2. **A constant-efficiency model** of the UV luminosity function. A halo of mass
   M grows at dM/dt (Fakhouri et al. 2010's mean rate); a fraction f_b =
   Omega_b / Omega_m of that is gas; a fraction epsilon of the gas becomes stars:
   SFR = epsilon f_b dM/dt, L_UV = SFR / kappa_UV, phi(M_UV) = n(M) dM / dM_UV.
   With epsilon fixed so the model matches the pre-JWST luminosity function at
   z ~ 8, the same physics extrapolated to z ~ 10-14 is the "pre-JWST
   expectation" the "too many, too bright" debate is about.
3. **The ceiling**: epsilon = 1, every accreted baryon turned into stars at once.
   No galaxy population can be brighter on average without breaking LCDM (or the
   assumed light-to-mass conversion). Scatter in M_UV at fixed halo mass
   (bursty star formation; sigma_UV) raises the bright end without raising the
   mean efficiency, one of the proposed explanations.

Halo mass function: Yung et al. (2024), calibrated on the GUREFT simulations at
z = 6-20 (colossus ``yung24``, virial masses); Reed et al. (2007) and Watson et
al. (2013) show the model spread. Halo bias: Tinker et al. (2010). Linear power
spectrum: colossus (Eisenstein & Hu 1998 transfer function) normalised to D3's
own fit, sigma_8 = 0.815 computed with CAMB from D3's A_s.
"""

from __future__ import annotations

import json
import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402
from cosmology import COSMO  # noqa: E402

HMF_MODEL, HMF_MDEF = "yung24", "vir"
HMF_ALTERNATIVES = (("reed07", "fof"), ("watson13", "fof"), ("sheth99", "fof"))
BIAS_MODEL = "tinker10"
#: kappa_UV = SFR / L_nu(1500 A), Msun/yr per erg/s/Hz: Madau & Dickinson (2014)'s
#: 1.15e-28 for a Salpeter IMF, x 0.63 for a Chabrier IMF.
KAPPA_UV = 1.15e-28 * 0.63
SIGMA8_JSON = C.DERIVED_DIR / "d3_sigma8.json"
LOGM_GRID = np.arange(7.0, 13.51, 0.02)        # log10 M_halo [Msun]


def d3_sigma8() -> dict:
    """sigma_8 of D3's fit (CAMB, with D3's A_s, n_s and tau), cached."""
    if SIGMA8_JSON.exists():
        return json.loads(SIGMA8_JSON.read_text())
    import camb
    d = json.loads(C.D3_RESULTS.read_text())["fit"]
    p = {k: v["value"] for k, v in d["parameters"].items()}
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=d["derived"]["H0"]["value"], ombh2=p["ombh2"], omch2=p["omch2"],
                       mnu=C.M_NU_EV, nnu=C.N_EFF, tau=d["tau_fixed"])
    pars.InitPower.set_params(As=np.exp(p["logA"]) * 1e-10, ns=p["ns"])
    pars.set_matter_power(redshifts=[0.0], kmax=10.0)
    res = camb.get_results(pars)
    out = {"sigma8": float(res.get_sigma8_0()), "ns": p["ns"], "As": float(np.exp(p["logA"]) * 1e-10),
           "camb_version": camb.__version__}
    SIGMA8_JSON.write_text(json.dumps(out, indent=1))
    return out


@lru_cache(maxsize=1)
def colossus_cosmo():
    from colossus.cosmology import cosmology
    s = d3_sigma8()
    h = COSMO.H0 / 100.0
    return cosmology.setCosmology("J8-D3", params=dict(
        flat=True, H0=COSMO.H0, Om0=COSMO.omega_cb, Ob0=COSMO.omega_b_h2 / h ** 2,
        sigma8=s["sigma8"], ns=s["ns"], Tcmb0=C.T_CMB, Neff=C.N_EFF))


def hmf(z: float, model: str = HMF_MODEL, mdef: str = HMF_MDEF, logm=LOGM_GRID):
    """dn/dlog10 M in Mpc^-3 dex^-1 at the halo masses 10**logm (Msun)."""
    from colossus.lss import mass_function
    c = colossus_cosmo()
    m_h = 10 ** logm * c.h
    dndlnm = mass_function.massFunction(m_h, z, mdef=mdef, model=model, q_out="dndlnM")
    return dndlnm * c.h ** 3 * np.log(10.0)


def n_above(z: float, model: str = HMF_MODEL, mdef: str = HMF_MDEF, logm=LOGM_GRID):
    """Cumulative halo number density n(>M) [Mpc^-3] on the logm grid."""
    dn = hmf(z, model, mdef, logm)
    seg = 0.5 * (dn[1:] + dn[:-1]) * np.diff(logm)           # trapezoids, low -> high mass
    return np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])


def halo_bias(logm, z: float):
    from colossus.lss import bias
    c = colossus_cosmo()
    return bias.haloBias(10 ** np.asarray(logm) * c.h, model=BIAS_MODEL, z=z, mdef="200m")


def accretion_rate(logm, z):
    """Mean halo mass accretion rate, Msun/yr (Fakhouri, Ma & Boylan-Kolchin 2010, eq. 2)."""
    m12 = 10 ** (np.asarray(logm) - 12.0)
    om = COSMO.omega_cb
    return 46.1 * m12 ** 1.1 * (1 + 1.11 * z) * np.sqrt(om * (1 + z) ** 3 + (1 - om))


def baryon_fraction() -> float:
    return (COSMO.omega_b_h2 / (COSMO.H0 / 100) ** 2) / COSMO.omega_cb


def _eps_array(eps, logm):
    return np.minimum(eps(logm) if callable(eps) else np.full_like(np.asarray(logm, float), eps),
                      1.0)


def muv_of_halo(logm, z, eps):
    """M_UV of a galaxy turning a fraction eps (a number, or a function of log10 M)
    of its accreted baryons into stars (eps is capped at 1)."""
    sfr = _eps_array(eps, logm) * baryon_fraction() * accretion_rate(logm, z)
    l_nu = sfr / KAPPA_UV
    return 51.63 - 2.5 * np.log10(l_nu)


def lf_model(muv, z, eps, sigma_uv: float = 0.0, model: str = HMF_MODEL, mdef: str = HMF_MDEF):
    """phi(M_UV) [Mpc^-3 mag^-1] of the efficiency model, with Gaussian scatter
    sigma_uv (mag) in M_UV at fixed halo mass."""
    muv = np.asarray(muv, float)
    logm = LOGM_GRID
    dn = hmf(z, model, mdef, logm)                 # per dex
    mbar = muv_of_halo(logm, z, eps)
    if sigma_uv <= 0:
        dmdl = np.abs(np.gradient(mbar, logm))    # mag per dex
        order = np.argsort(mbar)
        return np.interp(muv, mbar[order], (dn / dmdl)[order], left=0.0, right=0.0)
    w = np.exp(-0.5 * ((muv[:, None] - mbar[None, :]) / sigma_uv) ** 2) / (np.sqrt(2 * np.pi) * sigma_uv)
    return np.trapezoid(w * dn[None, :], logm, axis=1)


def calibrate_eps(z: float, muv_ref: float, phi_ref: float, sigma_uv: float = 0.0,
                  model: str = HMF_MODEL, mdef: str = HMF_MDEF) -> float:
    """Constant efficiency that reproduces phi_ref at muv_ref (log-space bisection)."""
    lo, hi = -4.0, 0.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if lf_model([muv_ref], z, 10 ** mid, sigma_uv, model, mdef)[0] < phi_ref:
            lo = mid
        else:
            hi = mid
    return 10 ** (0.5 * (lo + hi))


def schechter_mag(muv, mstar, phistar, alpha):
    """Schechter function in magnitudes, Mpc^-3 mag^-1."""
    x = 10 ** (-0.4 * (np.asarray(muv, float) - mstar))
    return 0.4 * np.log(10) * phistar * x ** (alpha + 1) * np.exp(-x)


def dpl_mag(muv, mstar, phistar, alpha, beta):
    """Double power law in magnitudes (Bowler et al. 2015 form), Mpc^-3 mag^-1."""
    d = np.asarray(muv, float) - mstar
    return phistar / (10 ** (0.4 * (alpha + 1) * d) + 10 ** (0.4 * (beta + 1) * d))


class MatchedEfficiency:
    """epsilon(M_halo) that makes the model reproduce a given LF at z_cal exactly:
    the n-th most luminous galaxy lives in the n-th most massive halo
    (abundance matching), and its SFR = L_UV kappa_UV is a fraction eps of
    f_b dM/dt. Outside the matched mass range eps continues as a power law
    (slope of the last 0.5 dex), capped at 1. Held fixed in M_halo, it is the
    "nothing changes but the halos" expectation at higher z."""

    def __init__(self, z_cal: float, lf, muv_range=(-23.0, -15.5), model: str = HMF_MODEL,
                 mdef: str = HMF_MDEF):
        self.z_cal, self.model, self.mdef = z_cal, model, mdef
        m = np.linspace(muv_range[0], muv_range[1], 1501)      # bright -> faint
        phi = lf(m)
        n_cum = np.concatenate([[0.0], np.cumsum(0.5 * (phi[1:] + phi[:-1]) * np.diff(m))])
        m, n_cum = m[1:], n_cum[1:]
        nh = n_above(z_cal, model, mdef)
        ok = nh > 0
        logm = np.interp(np.log10(n_cum), np.log10(nh[ok][::-1]), LOGM_GRID[ok][::-1])
        sfr = KAPPA_UV * 10 ** (-0.4 * (m - 51.63))
        eps = sfr / (baryon_fraction() * accretion_rate(logm, z_cal))
        order = np.argsort(logm)
        self.logm, self.log_eps, self.muv = logm[order], np.log10(eps[order]), m[order]
        lo = self.logm < self.logm[0] + 0.5
        hi = self.logm > self.logm[-1] - 0.5
        self.slope_lo = float(np.polyfit(self.logm[lo], self.log_eps[lo], 1)[0])
        self.slope_hi = float(np.polyfit(self.logm[hi], self.log_eps[hi], 1)[0])

    def __call__(self, logm):
        logm = np.asarray(logm, float)
        le = np.interp(logm, self.logm, self.log_eps)
        le = np.where(logm < self.logm[0], self.log_eps[0] + self.slope_lo * (logm - self.logm[0]), le)
        le = np.where(logm > self.logm[-1], self.log_eps[-1] + self.slope_hi * (logm - self.logm[-1]), le)
        return np.minimum(10 ** le, 1.0)


def bouwens21_lf(z_label: str = "z~8"):
    """Schechter fit of Bouwens et al. (2021) Table 5 from the literature file."""
    import pandas as pd
    f = pd.read_csv(C.PROJECT_DIR / "literature" / "lf_prejwst_fits.csv")
    f = f[(f.paper_key == "Bouwens2021") & f.z_label.str.startswith(z_label + " ") &
          (f.form == "Schechter")]
    p = dict(zip(f.parameter, f.value.astype(float)))
    zmean = float(f.z_label.iloc[0].split("=")[1].rstrip(")"))
    return (lambda m: schechter_mag(m, p["M_star"], p["phi_star"], p["alpha"])), p, zmean


def rho_uv(z: float, eps, sigma_uv: float = 0.0, mlim: float = -17.0,
           model: str = HMF_MODEL, mdef: str = HMF_MDEF) -> float:
    """UV luminosity density (erg/s/Hz/Mpc^3) of galaxies brighter than mlim."""
    m = np.linspace(-25.0, mlim, 801)
    phi = lf_model(m, z, eps, sigma_uv, model, mdef)
    lnu = 10 ** (-0.4 * (m - 51.63))
    return float(np.trapezoid(phi * lnu, m))


Z_PRED = (8.0, 9.0, 10.0, 11.0, 12.0, 12.5, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0)
MUV_PRED = np.round(np.arange(-24.0, -15.99, 0.1), 2)
SIGMA_UV_BURSTY = 1.0
PRED_JSON = C.DERIVED_DIR / "halo_models.json"


def predictions(force: bool = False) -> dict:
    """The model LFs and rho_UV(z) the figures and results compare with."""
    if PRED_JSON.exists() and not force:
        return json.loads(PRED_JSON.read_text())
    lf8, p8, z8 = bouwens21_lf("z~8")
    eps_m = MatchedEfficiency(z8, lf8)
    # a single constant eps matched at M_UV = -20 (with and without scatter)
    eps_c = calibrate_eps(z8, -20.0, float(lf8(np.array([-20.0]))[0]))
    eps_b = calibrate_eps(z8, -20.0, float(lf8(np.array([-20.0]))[0]), sigma_uv=SIGMA_UV_BURSTY)
    variants = {
        "matched": {"label": "eps(M_halo) matched to Bouwens+21 at z~8, then fixed",
                    "eps": eps_m, "sigma_uv": 0.0},
        "constant": {"label": f"constant eps = {eps_c:.3f} (matched at M_UV=-20, z~8)",
                     "eps": eps_c, "sigma_uv": 0.0},
        "bursty": {"label": f"constant eps = {eps_b:.3f} with {SIGMA_UV_BURSTY:.1f} mag scatter",
                   "eps": eps_b, "sigma_uv": SIGMA_UV_BURSTY},
        "ceiling": {"label": "eps = 1: every accreted baryon into stars at once",
                    "eps": 1.0, "sigma_uv": 0.0},
    }
    out = {"calibration": {"paper": "Bouwens et al. 2021 (Table 5)", "z": z8, "schechter": p8,
                           "eps_constant": eps_c, "eps_bursty": eps_b,
                           "sigma_uv_bursty": SIGMA_UV_BURSTY,
                           "matched_logm": eps_m.logm[::50].tolist(),
                           "matched_log_eps": eps_m.log_eps[::50].tolist(),
                           "matched_muv": eps_m.muv[::50].tolist(),
                           "slope_lo": eps_m.slope_lo, "slope_hi": eps_m.slope_hi,
                           "kappa_uv": KAPPA_UV, "f_b": baryon_fraction(),
                           "hmf": f"{HMF_MODEL} ({HMF_MDEF})"},
           "muv": MUV_PRED.tolist(), "z": list(Z_PRED), "variants": {}}
    for key, v in variants.items():
        rec = {"label": v["label"], "sigma_uv": v["sigma_uv"], "log_phi": {}, "rho_uv_m17": {}}
        for z in Z_PRED:
            phi = lf_model(MUV_PRED, z, v["eps"], v["sigma_uv"])
            rec["log_phi"][f"{z:g}"] = np.where(phi > 0, np.log10(np.maximum(phi, 1e-300)),
                                                -99.0).round(4).tolist()
            rec["rho_uv_m17"][f"{z:g}"] = rho_uv(z, v["eps"], v["sigma_uv"])
        out["variants"][key] = rec
    # halo-mass-function spread for the matched model (recalibrated on each HMF)
    spread = {}
    for model, mdef in HMF_ALTERNATIVES:
        em = MatchedEfficiency(z8, lf8, model=model, mdef=mdef)
        spread[model] = {f"{z:g}": np.log10(np.maximum(lf_model(MUV_PRED, z, em, 0.0, model, mdef),
                                                       1e-300)).round(4).tolist()
                         for z in Z_PRED}
    out["hmf_spread_matched"] = spread
    PRED_JSON.write_text(json.dumps(out))
    return out


# --- Cosmic variance ---------------------------------------------------------------------

def _fibonacci_octant(n: int = 1500):
    """Unit vectors spread over the positive octant (the box window is even in k_i)."""
    i = np.arange(n) + 0.5
    mu = i / n                                   # cos(theta) uniform in (0, 1)
    phi = (np.pi / 2) * ((i * 0.6180339887498949) % 1.0)
    s = np.sqrt(1 - mu ** 2)
    return np.stack([s * np.cos(phi), s * np.sin(phi), mu], axis=1)


def sigma_dm_box(z: float, lx: float, ly: float, lz: float) -> float:
    """rms linear matter fluctuation in a box of comoving sides (Mpc) at z."""
    c = colossus_cosmo()
    h = c.h
    k = np.logspace(-4, 1.7, 700)                # h/Mpc
    pk = c.matterPowerSpectrum(k, z)             # (Mpc/h)^3
    L = np.array([lx, ly, lz]) * h               # Mpc/h
    nhat = _fibonacci_octant()
    x = k[:, None, None] * nhat[None, :, :] * L[None, None, :] / 2.0
    w2 = np.prod(np.sinc(x / np.pi) ** 2, axis=2).mean(axis=1)    # <W^2> over directions
    integrand = k ** 3 * pk * w2 / (2 * np.pi ** 2)                # d sigma^2 / d ln k
    return float(np.sqrt(np.trapezoid(integrand, np.log(k))))


def abundance_match(muv_edges, phi, z):
    """log10 M_halo hosting galaxies brighter than each M_UV edge (cumulative match)."""
    dm = np.diff(muv_edges)
    n_cum = np.cumsum(np.nan_to_num(phi) * dm)          # brighter than the bin's faint edge
    nh = n_above(z)
    out = []
    for n in n_cum:
        if n <= 0:
            out.append(np.nan)
            continue
        out.append(float(np.interp(np.log10(n), np.log10(nh[::-1] + 1e-300), LOGM_GRID[::-1])))
    return np.array(out)


def cosmic_variance(kind: str, muv_edges, phi, z: float) -> dict:
    """Fractional cosmic variance per M_UV bin for the two JADES fields together."""
    import completeness as CM
    comp = CM.run()
    logm = abundance_match(muv_edges, phi, z)
    b = np.where(np.isfinite(logm), halo_bias(np.nan_to_num(logm, nan=10.0), z), np.nan)
    per_field, weights = {}, {}
    for field, rec in comp["fields"].items():
        w = rec["windows"][kind]
        z16, z84 = w["z_16_84_bright"]
        side = np.sqrt(rec["area_arcmin2"]) / 60 * np.pi / 180 * COSMO.comoving_mpc(z)
        depth = COSMO.comoving_mpc(z84) - COSMO.comoving_mpc(z16)
        sdm = sigma_dm_box(z, side, side, depth)
        per_field[field] = {"sigma_dm": sdm, "side_mpc": float(side), "depth_mpc": float(depth)}
        weights[field] = w["veff_mpc3_bright"]
    wsum = sum(weights.values())
    sdm_tot = np.sqrt(sum((weights[f] / wsum) ** 2 * per_field[f]["sigma_dm"] ** 2
                          for f in per_field))
    return {"log_mhalo": logm.tolist(), "bias": b.tolist(), "per_field": per_field,
            "sigma_dm_combined": float(sdm_tot), "sigma_cv_total": (b * sdm_tot).tolist()}
