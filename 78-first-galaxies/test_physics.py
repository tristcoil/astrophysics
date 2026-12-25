"""Self-checks of J8's physics and machinery against answers known independently.

    python test_physics.py      # ~1 minute; offline once data/ is filled

No test framework (the shared venv has no pytest): each check prints ok/FAIL with
the value, what it is compared with and how far off it is; the exit code is 1 if
anything failed. The references are things this project does not compute itself:
astropy's cosmology and Lupton composite, exact Poisson limits, the Lorentzian
wing of Lyman-alpha from its atomic constants, power-law K-corrections, the
measured Lyman-alpha forest opacity, and fake spectra and fake web servers with
known contents. A few checks pin down mistakes made (and fixed) while building
the project, so they cannot come back.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402

RESULTS: list[tuple[str, bool, str]] = []


def check(label: str, got: float, expected: float, tol: float, unit: str = "", *,
          absolute: bool = False) -> bool:
    """``got`` within ``tol`` of ``expected`` (fractional unless ``absolute``)."""
    got = float(got)
    err = abs(got - expected) if absolute or expected == 0 else abs(got - expected) / abs(expected)
    ok = bool(err <= tol)
    how = f"|diff| {err:.2g}" if absolute or expected == 0 else f"{err * 100:.3g}% off"
    RESULTS.append((label, ok, how))
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label:<62} {got:>11.5g} vs {expected:>10.5g} "
          f"{unit:<5} ({how})")
    return ok


def check_true(label: str, condition: bool, detail: str = "") -> bool:
    ok = bool(condition)
    RESULTS.append((label, ok, detail))
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label}" + (f"  ({detail})" if detail else ""))
    return ok


# --- 1. Cosmology ---------------------------------------------------------------------------

def test_cosmology():
    print("Cosmology: D3's Planck fit, integrated here, against astropy")
    import astropy.units as u
    from astropy.cosmology import FlatLambdaCDM
    from cosmology import COSMO
    h = COSMO.H0 / 100
    ap = FlatLambdaCDM(H0=COSMO.H0, Om0=COSMO.omega_cb, Ob0=COSMO.omega_b_h2 / h ** 2,
                       Tcmb0=COSMO.t_cmb, Neff=COSMO.n_eff,
                       m_nu=[0.0, 0.0, COSMO.m_nu_ev] * u.eV)
    check("age of the universe today", COSMO.age0_gyr, ap.age(0).to(u.Gyr).value, 1e-5, "Gyr")
    for z in (10.6, 14.18):
        check(f"age at z = {z}", COSMO.age_myr(z), ap.age(z).to(u.Myr).value, 1e-5, "Myr")
    check("comoving distance to z = 12", COSMO.comoving_mpc(12.0),
          ap.comoving_distance(12.0).to(u.Mpc).value, 1e-5, "Mpc")
    check("dV/dz/dOmega at z = 12", COSMO.dVdz_per_sr(12.0),
          ap.differential_comoving_volume(12.0).to(u.Mpc ** 3 / u.sr).value, 1e-5, "Mpc3")
    check("angular scale at z = 14.18", COSMO.arcsec_per_kpc_proper(14.18),
          ap.arcsec_per_kpc_proper(14.18).value, 1e-5, "\"/kpc")
    check("distance modulus at z = 10", COSMO.distance_modulus(10.0),
          ap.distmod(10.0).value, 1e-5, "mag", absolute=True)


# --- 2. The intergalactic medium --------------------------------------------------------------

def test_igm():
    print("\nIntergalactic medium")
    import igm
    from cosmology import COSMO
    # The damping-wing integral: I(x) must be the antiderivative of x^(9/2)/(1-x)^2.
    for x in (0.3, 0.7, 0.95):
        h = 1e-6 * x
        d = (igm._I(x + h) - igm._I(x - h)) / (2 * h)
        check(f"dI/dx = x^4.5/(1-x)^2 at x = {x} (Miralda-Escude 1998)", d,
              x ** 4.5 / (1 - x) ** 2, 1e-6)
    # Gunn-Peterson depth tau = (pi e^2 / m_e c) f lambda n_HI / H(z), evaluated with
    # astropy's constants and H(z): checks the units and constants in igm.tau_gp.
    import astropy.constants as k
    import astropy.units as u
    from astropy.cosmology import FlatLambdaCDM
    z, y_p = 6.0, 0.245
    h = COSMO.H0 / 100
    ap = FlatLambdaCDM(H0=COSMO.H0, Om0=COSMO.omega_cb, Ob0=COSMO.omega_b_h2 / h ** 2,
                       Tcmb0=COSMO.t_cmb, Neff=COSMO.n_eff, m_nu=[0.0, 0.0, COSMO.m_nu_ev] * u.eV)
    sigma = (np.pi * k.e.esu ** 2 / (k.m_e * k.c)).to(u.cm ** 2 / u.s) * 0.41641 * (1215.67 * u.AA)
    n_h = ((1 - y_p) * ap.critical_density0 * ap.Ob0 / k.m_p * (1 + z) ** 3).to(u.cm ** -3)
    ref = (sigma * n_h / ap.H(z)).decompose().value
    check("Gunn-Peterson optical depth at z = 6 (fully neutral IGM)", igm.tau_gp(z, COSMO), ref, 2e-3)
    # The Lorentzian wing of a damped absorber from the atomic constants:
    # tau = N (pi e^2/m_e c) f Gamma / (4 pi^2 dnu^2), so tau = 1 at dnu below.
    pe2 = 0.026540   # pi e^2 / (m_e c), cm^2 Hz
    f_lya, gamma, nu0 = 0.41641, 6.2649e8, 2.99792458e10 / 1215.67e-8
    for logn in (21.0, 22.0):
        dnu = np.sqrt(10 ** logn * pe2 * f_lya * gamma / (4 * np.pi ** 2))
        lam = 2.99792458e10 / (nu0 - dnu) * 1e8                   # redward, Angstrom
        check(f"DLA log N = {logn:.0f}: transmission e^-1 at {lam - 1215.67:.1f} A redward",
              igm.dla(np.array([lam]), 0.0, logn)[0], np.exp(-1), 0.01)
    # Mean Lyman-alpha forest opacity: Inoue et al. (2014) were fitted to data like
    # Becker et al. (2013), tau_eff = 0.751 ((1+z)/4.5)^2.90 - 0.132 (2.15 < z < 4.85).
    for za in (2.5, 3.0, 4.0):
        lam_obs = 1215.67 * (1 + za)
        t = igm.inoue14(np.array([lam_obs]), za + 0.5)[0]     # source beyond, only Lya absorbs
        becker = 0.751 * ((1 + za) / 4.5) ** 2.90 - 0.132
        check(f"Lya forest tau_eff at z = {za} (Becker+13 measurement)", -np.log(t), becker, 0.15)
    zs = 10.0
    lam = np.array([1100.0, 1200.0, 1230.0]) * (1 + zs)
    t = igm.inoue14(lam, zs)
    check_true("z = 10: nothing escapes blueward of Lya, all of it redward",
               t[0] < 1e-6 and t[1] < 1e-6 and t[2] == 1.0, f"T = {t[0]:.1e}, {t[1]:.1e}, {t[2]:.3f}")


# --- 3. Photometry: K-corrections and M_UV ------------------------------------------------------

def test_photometry():
    print("\nPhotometry")
    import completeness as CM
    import filters as F
    grid = CM.band_ratio_grid()
    for band, z in (("F444W", 10.0), ("F277W", 12.0), ("F200W", 9.5)):
        lam_rest = F.pivot_um(band) * 1e4 / (1 + z)
        analytic = (lam_rest / 1500.0) ** (-2.3 + 2.0)        # f_nu ~ lambda^(beta+2)
        check(f"{band} / f_nu(1500 A) for beta = -2.3 at z = {z}", CM.ratio(grid, band, z, -2.3),
              analytic, 0.005)
    check("F090W at z = 10 sees only the Lyman-continuum side: ratio", CM.ratio(grid, "F090W", 10.0, -2.3),
          0.0, 1e-6, absolute=True)
    # Absolute magnitude: m - DM + 2.5 log(1+z) with the power-law K-correction.
    from cosmology import COSMO
    z, f = 10.0, 25.0                                         # nJy in F277W
    m = 31.4 - 2.5 * np.log10(f)
    m1500 = m + 2.5 * np.log10((F.pivot_um("F277W") * 1e4 / (1 + z) / 1500.0) ** -0.3)
    m_uv = m1500 - COSMO.distance_modulus(z) + 2.5 * np.log10(1 + z)
    ours = CM.muv_from_flux(f, "F277W", z, grid=grid)
    check("M_UV of a 25 nJy F277W source at z = 10", ours, m_uv, 0.005, "mag", absolute=True)
    check("... and back: its F277W flux from that M_UV", CM.f1500_njy(ours, z) * CM.ratio(grid, "F277W", z, -2.3),
          f, 1e-9, "nJy")


def test_total_magnitudes():
    print("\nTotal magnitudes (lf.muv_total): Kron where S/N >= 8, else CIRC1 + aperture loss")
    import completeness as CM
    import lf

    class FakeCat:
        def __init__(self, d):
            self.d = d

        def flux(self, band, aper):
            return self.d[f"{band}_{aper}"]

        def err(self, band, aper):
            return self.d[f"{band}_{aper}_e"]

        def col(self, name):
            return self.d[name]

    b = "F277W"
    cat = FakeCat({f"{b}_CIRC1": np.array([60.0, 20.0]), f"{b}_CIRC1_e": np.array([2.0, 2.0]),
                   f"{b}_KRON": np.array([90.0, 30.0]), f"{b}_KRON_e": np.array([5.0, 6.0]),
                   f"{b}_KRON_S": np.array([80.0, 26.0])})
    grid = CM.band_ratio_grid()
    loss = -0.337
    at = lf.muv_total(cat, np.array([0, 1]), b, grid=grid, loss_median=loss)
    r0, r1 = at(0, 13.0), at(1, 13.0)
    check_true("Kron S/N 18 -> Kron flux", r0["muv_source"] == "KRON", r0["muv_source"])
    check("... its M_UV", r0["muv"], float(CM.muv_from_flux(90.0, b, 13.0, grid=grid)), 1e-9, "mag",
          absolute=True)
    check_true("Kron S/N 5 -> CIRC1 + median loss", r1["muv_source"].startswith("CIRC1"), r1["muv_source"])
    check("... its M_UV", r1["muv"], float(CM.muv_from_flux(20.0, b, 13.0, grid=grid)) + loss, 1e-9,
          "mag", absolute=True)


# --- 4. Selection -----------------------------------------------------------------------------

def _source(**fl):
    """One fake catalogue source: nJy fluxes, 2 nJy errors, every band covered."""
    bands = ("F090W", "F115W", "F150W", "F200W", "F277W", "F356W", "F410M", "F444W")
    flux = {b: np.array([float(fl.get(b, 0.0))]) for b in bands}
    err = {b: np.array([2.0]) for b in bands}
    cov = {b: np.array([True]) for b in bands}
    return flux, err, cov


def test_selection():
    print("\nDropout selection on fake sources (2 nJy errors, every band covered)")
    import selection as S
    z10 = dict(F090W=0.5, F115W=1.0, F150W=30, F200W=30, F277W=25, F356W=22, F410M=22, F444W=21)
    z13 = dict(F090W=-1.0, F115W=0.5, F150W=1.5, F200W=25, F277W=22, F356W=20, F410M=20, F444W=20)
    blue = dict(z10, F090W=8.0)                                  # 4 sigma in F090W
    dusty = dict(F090W=3, F115W=6, F150W=20, F200W=40, F277W=80, F356W=120, F410M=140, F444W=150)
    dwarf = dict(F090W=0.5, F115W=2.0, F150W=2.5, F200W=2.0, F277W=60, F356W=150, F410M=300, F444W=500)

    def selected(fl, kind, bn=0):
        flux, err, cov = _source(**fl)
        return S.apply_cuts(flux, err, cov, np.array([bn]), kind)

    def ok(fl, kind, bn=0):
        return bool(selected(fl, kind, bn)["criteria"]["colour_selected"][0])

    check_true("a z ~ 10 galaxy is an F115W dropout", ok(z10, "F115W"))
    check_true("... and not an F150W or F200W dropout", not ok(z10, "F150W") and not ok(z10, "F200W"))
    check_true("a z ~ 13 galaxy is an F150W dropout, not an F115W one",
               ok(z13, "F150W") and not ok(z13, "F115W"))
    r = selected(blue, "F115W")["criteria"]
    check_true("4-sigma F090W flux vetoes it (break < 3 mag)", not r["blue_veto"][0])
    r = selected(dusty, "F115W")["criteria"]
    check_true("a red dusty galaxy fails the slope/diagonal cuts",
               not r["colour_selected"][0] and not (r["slope"][0] and r["diagonal"][0]))
    r = selected(dwarf, "F150W")["criteria"]
    check_true("a brown-dwarf-like spectrum fails the red-slope cut", not r["slope"][0])
    check_true("FLAG_BN = 2 (bright neighbour) rejects a break < 3 mag",
               not ok(z10, "F115W", bn=2) and ok(z10, "F115W", bn=0))

    # Real catalogue rows behave as the results say.
    import catalog as K
    cat = K.catalog("goods-s")
    ids = np.asarray(cat["ID"])

    def row(i):
        j = int(np.searchsorted(ids, i))
        assert ids[j] == i
        bands = [b for b in ("F090W", "F115W", "F150W", "F200W", "F277W", "F356W", "F410M", "F444W")
                 if cat.has(b)]
        flux = {b: np.atleast_1d(np.asarray(cat.flux(b, C.COLOUR_APERTURE))[j]) for b in bands}
        err = {b: np.atleast_1d(np.asarray(cat.err(b, C.COLOUR_APERTURE))[j]) for b in bands}
        cov = {b: np.atleast_1d(np.asarray(cat.covered(b, C.COLOUR_APERTURE))[j]) for b in bands}
        return flux, err, cov, np.atleast_1d(np.asarray(cat.col("FLAG_BN"))[j])

    f, e, c, bn = row(190413)
    r = [S.apply_cuts(f, e, c, bn, k)["criteria"] for k in S.ORDER]
    check_true("JADES-GS-BD-5 (DR5 190413, a brown dwarf) is selected in no window",
               not any(x["colour_selected"][0] for x in r))
    f, e, c, bn = row(183348)
    x = S.apply_cuts(f, e, c, bn, "F150W")["criteria"]
    failed = sorted(k for k, v in x.items() if k != "colour_selected" and not v[0])
    check_true("JADES-GS-z14-0 (DR5 183348) fails only the blue-veto and neighbour cuts",
               failed == ["blue_veto", "neighbour"], ", ".join(failed))


def test_gehrels():
    print("\nPoisson limits (Gehrels 1986 approximations vs exact 84.13% limits)")
    from scipy.stats import chi2
    import lf
    cl = 0.8413447
    n = np.arange(0, 21)
    lo, up = lf.gehrels(n)
    up_exact = 0.5 * chi2.ppf(cl, 2 * n + 2)
    lo_exact = np.where(n > 0, 0.5 * chi2.ppf(1 - cl, np.maximum(2 * n, 1)), 0.0)
    check("worst upper limit, n = 0-20", np.max(np.abs(up / up_exact - 1)), 0.0, 0.015, absolute=True)
    check("worst lower limit, n = 1-20", np.max(np.abs(lo[1:] / lo_exact[1:] - 1)), 0.0, 0.015,
          absolute=True)
    check("exact upper limit for n = 0 (the 1.841 used for limits)", up_exact[0], 1.841, 1e-3)


# --- 5. Luminosity function ---------------------------------------------------------------------

def test_lf_bins():
    print("\nLuminosity function: one bin computed two ways")
    import json
    import lf
    res = json.loads(lf.LF_JSON.read_text())
    for kind, lo in (("F115W", -20.5), ("F150W", -20.0)):
        b = res["bins"][kind]
        i = int(np.argmin(np.abs(np.array(b["m_centres"]) - (lo + 0.25))))
        p = lf.phi_in_bin(kind, lo, lo + 0.5)
        check_true(f"{kind} [{lo}, {lo + 0.5}): same N in both", p["n"] == b["n"][i], f"N = {p['n']}")
        check(f"{kind} [{lo}, {lo + 0.5}): phi_in_bin vs binned", p["phi"], b["phi"][i], 1e-9)
    p1 = lf.phi_in_bin("F115W", -21.0, -20.0)
    pa, pb = lf.phi_in_bin("F115W", -21.0, -20.5), lf.phi_in_bin("F115W", -20.5, -20.0)
    check_true("a 1-mag bin holds the galaxies of its two halves", p1["n"] == pa["n"] + pb["n"],
               f"{p1['n']} = {pa['n']} + {pb['n']}")


# --- 6. Halo model ------------------------------------------------------------------------------

def test_halo():
    print("\nHalo model")
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    import halo as H
    lf8, _, z8 = H.bouwens21_lf("z~8")
    em = H.MatchedEfficiency(z8, lf8)
    m = np.linspace(-22.0, -17.0, 41)
    d = np.max(np.abs(np.log10(H.lf_model(m, z8, em)) - np.log10(lf8(m))))
    check("matched eps(M_h) gives back Bouwens+21 at z ~ 8 (max dex)", d, 0.0, 1e-3, "dex", absolute=True)
    c = H.colossus_cosmo()
    h = c.h
    side = (4 * np.pi / 3) ** (1 / 3) * 8.0 / h                 # cube with the 8/h Mpc sphere's volume
    check("sigma of a cube = sigma_8 of the equal-volume sphere (z = 0)",
          H.sigma_dm_box(0.0, side, side, side), c.sigma(8.0, 0.0), 0.03)
    s0, s10 = H.sigma_dm_box(0.0, 20.0, 20.0, 300.0), H.sigma_dm_box(10.0, 20.0, 20.0, 300.0)
    check("sigma(z = 10) / sigma(0) = linear growth D(10)/D(0)", s10 / s0,
          c.growthFactor(10.0) / c.growthFactor(0.0), 2e-3)


# --- 7. Spectra -------------------------------------------------------------------------------

def _prism_grid():
    import breakfit as B
    wr, rr = B.prism_resolution()
    w = [0.60]
    while w[-1] < 5.3:
        w.append(w[-1] * (1 + 1 / (2.2 * np.interp(w[-1], wr, rr))))
    return np.array(w)


def test_break_fits():
    print("\nLyman-break fits on fake prism spectra")
    import breakfit as B
    import igm
    import spectra as S
    wave = _prism_grid()
    z = 11.0
    fine = np.arange(wave.min() - 0.15, wave.max() + 0.15, 0.0005)
    L = B.lsf_matrix(wave, fine, 1.3)

    def spectrum(log_nhi=None, noise=0.0, seed=1):
        f = (fine / 2.0) ** -0.3 * igm.inoue14(fine * 1e4, z)
        if log_nhi is not None:
            f = f * igm.dla(fine * 1e4, z, log_nhi)
        data = 10.0 * (L @ f)
        err = np.full_like(wave, max(noise, 0.2))
        if noise:
            data = data + np.random.default_rng(seed).normal(0, noise, wave.size)
        return S.Spectrum(wave, data, err, "prism", "synthetic", "", {})

    r = B.fit(spectrum(noise=1.0), z, model="break", dz=0.5, step=0.005)
    check("z recovered from a noisy (S/N 10) break, no DLA", r.z_best, z, 0.02, absolute=True)
    check_true("... and the true z is inside the chi^2 + 1 interval", r.z_lo <= z <= r.z_hi,
               f"{r.z_lo:.3f}-{r.z_hi:.3f}")
    # A damped absorber moves the apparent break redward by about its 50% point:
    # tau = ln 2 at dnu = sqrt(N pe2 f Gamma / (4 pi^2 ln 2)).
    pe2, f_lya, gamma, nu0 = 0.026540, 0.41641, 6.2649e8, 2.99792458e10 / 1215.67e-8
    dnu = np.sqrt(1e22 * pe2 * f_lya * gamma / (4 * np.pi ** 2 * np.log(2)))
    dz_half = (1 + z) * (nu0 / (nu0 - dnu) - 1)
    r = B.fit(spectrum(22.0), z, model="break", dz=0.8, step=0.005)
    check("IGM-only fit of a log N = 22 DLA: z shift vs the 50% point", r.z_best - z, dz_half, 0.25)
    r = B.fit(spectrum(22.0), z, model="dla", dz=0.3, step=0.01, nhi_grid=np.arange(21.0, 23.01, 0.25),
              k_grid=(1.3,))
    check("... a DLA fit recovers z", r.z_best, z, 0.011, absolute=True)
    check("... and log N_HI", r.log_nhi, 22.0, 0.13, "dex", absolute=True)
    # Regression: Lyman-alpha must not be masked (it hid the break; fixed in this project).
    zt = 14.18
    keep = B._mask_lines(wave, zt)
    near = np.abs(wave - 0.121567 * (1 + zt)) < 0.05
    c3 = np.abs(wave - 0.19077 * (1 + zt)) < 0.01
    check_true("line mask keeps the pixels around Lyman-alpha (the break)", keep[near].all())
    check_true("... and masks C III] 1909", not keep[c3].any())


def test_line_fit():
    print("\nEmission-line fit on a fake G395M spectrum ([Ne III] 3869 at z = 10.6)")
    import lines as LN
    import spectra as S
    z_true, flux_true = 10.6013, 40.0                            # 1e-20 erg/s/cm^2
    w_A = np.arange(43500.0, 46300.0, 18.0)
    edges = np.concatenate([[w_A[0] - 9.0], 0.5 * (w_A[1:] + w_A[:-1]), [w_A[-1] + 9.0]])
    wr, rr = LN.resolution_curve("g395m")
    lam = 3869.860 * (1 + z_true)
    sig = 1.3 * lam / np.interp(lam / 1e4, wr, rr) / 2.3548
    flam = 0.5 + flux_true * LN._pixel_gauss(edges, lam, sig)
    noise = 0.05                                                 # line S/N ~ 20
    flam = flam + np.random.default_rng(3).normal(0, noise, w_A.size)
    conv = LN.fnu_njy_to_flam20(w_A / 1e4, np.ones_like(w_A))    # f_lambda per nJy
    sp = S.Spectrum(w_A / 1e4, flam / conv, noise / conv, "g395m", "synthetic", "", {})
    r = LN.fit_line(sp, "[NeIII]3869", 10.600)
    ckm = 2.99792458e5
    dv = (r.z - z_true) / (1 + z_true) * ckm
    ev = max(0.5 * (r.z_hi - r.z_lo) / (1 + z_true) * ckm, 5.0)   # chi^2+1 half-width, >= grid step
    check(f"redshift recovered, in units of its error ({ev:.0f} km/s)", dv / ev, 0.0, 3.0, absolute=True)
    check(f"flux recovered, in units of its error (S/N {r.snr:.0f})", (r.flux - flux_true) / r.flux_err,
          0.0, 3.0, absolute=True)
    check("width recovered (x instrumental)", r.sigma_kms / r.sigma_instr_kms, 1.3, 0.12)


def test_dja_vetting():
    print("\nDJA spectrum vetting rules (spectroscopy.dja_problem)")
    import spectroscopy as SP
    t = {"ra": 53.0829, "dec": -27.8556, "z_lit": 14.18}

    def row(dra_arcsec=0.0, **kw):
        r = {"ra": str(t["ra"] + dra_arcsec / 3600 / np.cos(np.radians(t["dec"]))),
             "dec": str(t["dec"]), "srcid": "1", "z": "14.17", "grade": "3", "comment": ""}
        r.update(kw)
        return r

    check_true("no DJA row: nothing to reject", SP.dja_problem(t, None) is None)
    check_true("same source, secure matching z: kept", SP.dja_problem(t, row(0.1)) is None)
    check_true("slit 0.4\" away (the z = 3.48 neighbour of GS-z14-0): rejected",
               "away" in (SP.dja_problem(t, row(0.4)) or ""))
    check_true("grade-3 redshift 3.48 for a z = 14.18 target: rejected",
               "grade 3" in (SP.dja_problem(t, row(z="3.48")) or ""))
    check_true("grade-2 (tentative) redshift alone: kept", SP.dja_problem(t, row(z="3.48", grade="2")) is None)
    check_true("comment 'merged with neighbour': rejected",
               "blended" in (SP.dja_problem(t, row(comment="merged with neighbour")) or ""))


# --- 8. Images and downloads ---------------------------------------------------------------------

def test_lupton():
    print("\nColour composites (Lupton et al. 2004, as in G1)")
    from astropy.visualization import make_lupton_rgb
    import cutouts as CU
    rng = np.random.default_rng(1)
    r, g, b = (rng.gamma(0.8, 20.0, (64, 64)) for _ in range(3))
    Q, sat = 8.0, 250.0
    ours = CU.lupton_rgb(r, g, b, softening=CU.softening_for(Q, sat), saturation=sat)
    q_a = np.sinh(0.1 * Q) / 0.1                 # astropy's curve: asinh(Q x/stretch) 0.1/asinh(0.1 Q)
    theirs = make_lupton_rgb(r, g, b, minimum=0, stretch=q_a * CU.softening_for(Q, sat), Q=q_a,
                             output_dtype=np.float64)
    check("our composite vs astropy.make_lupton_rgb (max diff)", np.abs(ours - theirs).max(), 0.0, 1e-9,
          absolute=True)
    px = np.array([[[400.0, 200.0, 100.0]]])
    out = CU.lupton_rgb(px[..., 0], px[..., 1], px[..., 2], softening=1.0, saturation=250.0)[0, 0]
    check("a saturated pixel keeps its colour: G/R", out[1] / out[0], 0.5, 1e-12)


def test_multirange():
    print("\nMulti-range HTTP reads against a fake Apache server")
    import remote as R
    rng = np.random.default_rng(7)
    buf = rng.integers(0, 256, 200_000, dtype=np.uint8).tobytes()
    calls = []

    def fake_get(url, *, headers=None, want_headers=False, max_bytes=None, **kw):
        spec = headers["Range"].split("=", 1)[1]
        rngs = [tuple(int(x) for x in p.split("-")) for p in spec.split(",")]
        calls.append(rngs)
        bad = sum(a2 <= b1 for (_, b1), (a2, _) in zip(rngs, rngs[1:]))
        if bad > 20:              # Apache's MaxRangeOverlaps/Reversals: the whole file, 200
            body, hdr, status = buf, {"Content-Type": "application/octet-stream"}, 200
        elif len(rngs) == 1:
            a, b = rngs[0]
            body, hdr, status = buf[a:b + 1], {"Content-Range": f"bytes {a}-{b}/{len(buf)}"}, 206
        else:
            bd = "3d6b6a416f9b5"
            body = b"".join(f"\r\n--{bd}\r\nContent-Type: application/fits\r\nContent-Range: bytes "
                            f"{a}-{b}/{len(buf)}\r\n\r\n".encode() + buf[a:b + 1] for a, b in rngs)
            body += f"\r\n--{bd}--\r\n".encode()
            hdr, status = {"Content-Type": f"multipart/byteranges; boundary={bd}"}, 206
        if max_bytes is not None and len(body) > max_bytes:
            raise RuntimeError("body over the cap")
        return (body, hdr, status) if want_headers else body

    real = R.http_get
    R.http_get = fake_get
    try:
        starts = rng.integers(0, 190_000, 400)
        want = [(int(a), int(a + rng.integers(1, 3000))) for a in starts]   # overlapping, unsorted
        want += want[:30]                                                  # and repeated
        got = R.get_multirange("http://fake/mosaic.fits", want, max_per_request=150)
        check_true("400 overlapping, unsorted, repeated ranges come back byte-exact",
                   all(g == buf[a:b] for g, (a, b) in zip(got, want)), f"{len(calls)} requests")
        mono = all(all(a2 > b1 for (_, b1), (a2, _) in zip(c, c[1:])) for c in calls)
        check_true("every request asks for sorted, non-overlapping ranges", mono)
        calls.clear()
        one = R.get_multirange("http://fake/mosaic.fits", [(1000, 1010)])
        check_true("a single range (plain 206 answer) works too", one[0] == buf[1000:1010])
    finally:
        R.http_get = real


def main(argv=None) -> int:
    test_cosmology()
    test_igm()
    test_photometry()
    test_total_magnitudes()
    test_selection()
    test_gehrels()
    test_lf_bins()
    test_halo()
    test_break_fits()
    test_line_fit()
    test_dja_vetting()
    test_lupton()
    test_multirange()
    n_fail = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS) - n_fail}/{len(RESULTS)} checks passed")
    for label, ok, how in RESULTS:
        if not ok:
            print(f"  FAILED: {label} ({how})")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
