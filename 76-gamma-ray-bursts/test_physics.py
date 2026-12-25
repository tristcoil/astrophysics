"""Self-tests of the physics and numerics. Run with:  python test_physics.py

Each test checks a piece of the machinery against something known exactly or
published: the spectral shapes and their peaks, the integrals against an
adaptive integrator, the luminosity distance, the mixture fits on synthetic
data with known answers, the occultation geometry, the isotropy statistics on
random skies and on BATSE's published table, <V/Vmax> for a uniform
population, the halo model's limits, and the redshift matching's false-match
rate. Tests marked [data] need the downloaded catalogues.
"""

from __future__ import annotations

import sys
import warnings

import numpy as np
from scipy.integrate import quad

warnings.filterwarnings("ignore")

import durations  # noqa: E402
import energetics  # noqa: E402
import exposure  # noqa: E402
import halo  # noqa: E402
import intensity  # noqa: E402
import isotropy  # noqa: E402
import spectra  # noqa: E402

TESTS = []


def test(f):
    TESTS.append(f)
    return f


# --- spectra ---------------------------------------------------------------


def _peak_of(model, params, lo=1.0, hi=1e5):
    e = np.geomspace(lo, hi, 200001)
    f = spectra.photon_spectrum(model, e, {k: np.array([v]) for k, v in params.items()})[0] * e * e
    return e[np.argmax(f)]


@test
def band_is_continuous_and_peaks_at_epeak():
    p = dict(ampl=0.01, epeak=300.0, alpha=-0.8, beta=-2.4)
    ec = (p["alpha"] - p["beta"]) * p["epeak"] / (p["alpha"] + 2)
    lo, hi = spectra.band(np.array([ec * (1 - 1e-9), ec * (1 + 1e-9)]), **p)
    assert abs(lo / hi - 1) < 1e-7, (lo, hi)
    assert abs(_peak_of("band", p) / 300.0 - 1) < 1e-3


@test
def comp_and_sbpl_peaks():
    p = dict(ampl=0.01, epeak=180.0, index=-1.1, pivot=100.0)
    assert abs(_peak_of("comp", p) / 180.0 - 1) < 1e-3
    q = dict(ampl=0.01, indx1=-0.9, indx2=-2.6, brken=250.0, brksc=0.3, pivot=100.0)
    ep = float(spectra.sbpl_epeak(q["indx1"], q["indx2"], q["brken"], q["brksc"]))
    assert abs(_peak_of("sbpl", q) / ep - 1) < 1e-3, (ep, _peak_of("sbpl", q))
    # the SBPL's local slope tends to its two indices far from the break
    e = np.array([1e-3, 1e-3 * 1.001, 1e7, 1e7 * 1.001])
    n = spectra.sbpl(e, **q)
    s_lo = np.log(n[1] / n[0]) / np.log(1.001)
    s_hi = np.log(n[3] / n[2]) / np.log(1.001)
    assert abs(s_lo - q["indx1"]) < 1e-6 and abs(s_hi - q["indx2"]) < 1e-6


@test
def energy_integral_matches_quad():
    cases = [("band", dict(ampl=0.02, epeak=250.0, alpha=-1.0, beta=-2.3)),
             ("comp", dict(ampl=0.02, epeak=90.0, index=-0.6, pivot=100.0)),
             ("plaw", dict(ampl=0.02, index=-1.7, pivot=100.0)),
             ("sbpl", dict(ampl=0.02, indx1=-1.1, indx2=-2.2, brken=150.0, brksc=0.3, pivot=100.0))]
    for model, p in cases:
        ours = spectra.energy_integral(model, {k: np.array([v]) for k, v in p.items()}, 10.0, 1000.0)[0]
        f = lambda e: e * spectra._FUNCS[model](np.array([e]), **p)[0]  # noqa: E731
        ref = quad(f, 10, 1000, points=[100, 150, 250], limit=200, epsrel=1e-11)[0]
        assert abs(ours / ref - 1) < 1e-6, (model, ours, ref)


@test
def luminosity_distance_and_e_iso():
    # d_L = (1 + z) (c / H0) integral dz / E(z) for flat LCDM with Planck 2018's
    # H0 and Omega_m (radiation and neutrinos neglected: ~0.05% at z = 1).
    from astropy.cosmology import Planck18

    om = Planck18.Om0
    c_h0_cm = 299792.458 / Planck18.H0.value * 3.0856775814913673e24
    dc = quad(lambda z: 1 / np.sqrt(om * (1 + z) ** 3 + 1 - om), 0, 1)[0] * c_h0_cm
    dl = Planck18.luminosity_distance(1.0).to_value("cm")
    assert abs(dl / (2 * dc) - 1) < 2e-3, dl / (2 * dc)
    e = spectra.e_iso_erg(np.array([1e-5]), np.array([1.0]), np.array([1.0]))[0]
    assert abs(e / (4 * np.pi * dl ** 2 * 1e-5 / 2) - 1) < 1e-12


@test
def k_correction_is_identity_when_bands_coincide():
    # a rest band equal to the observed band times (1 + z) gives k = 1 exactly
    p = {"ampl": np.ones(3), "epeak": np.array([100.0, 300.0, 900.0]), "index": np.full(3, -1.0),
         "pivot": np.full(3, 100.0)}
    z = np.array([0.5, 1.0, 3.0])
    num = spectra.energy_integral("comp", p, 10.0 * (1 + z) / (1 + z), 1000.0 * (1 + z) / (1 + z))
    den = spectra.energy_integral("comp", p, 10.0, 1000.0)
    assert np.allclose(num / den, 1, atol=1e-12)


@test
def catalogue_energy_flux_reproduced():  # [data]
    import catalogs

    g = catalogs.load_gbm()
    for m in ("comp", "plaw", "band", "sbpl"):
        pars = spectra.model_params(g, m)
        ok = np.all([np.isfinite(v) for v in pars.values()], axis=0) & (pars["ampl"] > 0)
        sub = {k: v[ok] for k, v in pars.items()}
        r = spectra.energy_integral(m, sub, 10, 1000) * spectra.KEV_TO_ERG / g[f"flnc_{m}_ergflux"].to_numpy(float)[ok]
        r = r[np.isfinite(r)]
        assert abs(np.median(r) - 1) < 2e-3, (m, np.median(r))
        assert np.mean(np.abs(r - 1) < 0.05) > 0.97, (m, np.mean(np.abs(r - 1) < 0.05))


# --- duration mixtures -----------------------------------------------------


@test
def mixture_recovers_known_parameters():
    rng = np.random.default_rng(3)
    n = 20000
    short = rng.random(n) < 0.25
    x = np.where(short, rng.normal(-0.1, 0.55, n), rng.normal(1.45, 0.45, n))
    m = durations.fit_mixture_1d(x, 2, rng=rng)
    assert abs(m.weights[0] - 0.25) < 0.015 and abs(m.means[0] + 0.1) < 0.04 and abs(m.means[1] - 1.45) < 0.02
    assert abs(m.sigmas[0] - 0.55) < 0.03 and abs(m.sigmas[1] - 0.45) < 0.015
    ms = {k: durations.fit_mixture_1d(x, k, rng=rng) for k in (1, 2, 3)}
    assert min(ms, key=lambda k: ms[k].bic) == 2


@test
def deconvolution_recovers_intrinsic_width():
    rng = np.random.default_rng(4)
    n = 20000
    err = rng.uniform(0.05, 0.6, n)
    x = rng.normal(1.0, 0.3, n) + rng.normal(0, err)
    plain = durations.fit_mixture_1d(x, 1, rng=rng)
    dec = durations.fit_mixture_1d(x, 1, err, rng=rng)
    assert plain.sigmas[0] > 0.4  # the blurred width
    assert abs(dec.sigmas[0] - 0.3) < 0.01, dec.sigmas[0]


@test
def crossover_symmetric_case_and_published_table():
    m = durations.Mixture1D(np.array([0.5, 0.5]), np.array([0.0, 2.0]), np.array([0.4, 0.4]), 0.0, 1, False)
    assert abs(durations.crossover_log10(m) - 1.0) < 1e-9
    # von Kienlin et al. (2020): 4.2 s only if the 'sigma' column holds variances
    assert abs(10 ** durations.crossover_log10(durations.published_gbm_mixture()) - 4.16) < 0.01
    assert abs(10 ** durations.crossover_log10(durations.published_gbm_mixture_misread()) - 7.93) < 0.01


@test
def skew_normal_density_integrates_to_one():
    x = np.linspace(-15, 15, 300001)
    for xi, om, al in ((0.0, 1.0, 0.0), (1.0, 0.7, -3.0), (-2.0, 1.4, 5.0)):
        f = np.exp(durations._skewnorm_logpdf(x, xi, om, al))
        assert abs(np.trapezoid(f, x) - 1) < 1e-6


# --- exposure --------------------------------------------------------------


@test
def occulted_fraction_geometry():
    # cap of radius 30 deg centred on the north pole: circles above dec 60 are hidden
    assert exposure.occulted_fraction(70.0, 90.0 - 1e-9, 30.0) == 1.0
    assert exposure.occulted_fraction(50.0, 90.0 - 1e-9, 30.0) == 0.0
    # averaged over the sphere (weight cos dec), a cap hides (1 - cos theta)/2 of it
    decs = exposure.dec_grid(0.05)
    for nadir, th in ((0.0, 66.0), (-25.0, 68.0), (40.0, 20.0)):
        occ = exposure.occulted_fraction(decs, nadir, th)
        frac = np.sum(occ * np.cos(np.radians(decs))) / np.sum(np.cos(np.radians(decs)))
        assert abs(frac - (1 - np.cos(np.radians(th))) / 2) < 2e-4, (nadir, th, frac)


@test
def isotropic_draws_and_exact_moments():
    rng = np.random.default_rng(5)
    decs = exposure.dec_grid()
    flat = np.ones_like(decs)
    m = isotropy.exposure_moments(decs, flat)
    assert abs(m["sin_dec"]) < 1e-12 and abs(m["sin2dec"]) < 1e-9 and abs(m["mean_exposure"] - 1) < 1e-9
    eps = 0.6 + 0.2 * np.sin(np.radians(decs)) ** 2 - 0.05 * np.sin(np.radians(decs))
    m = isotropy.exposure_moments(decs, eps)
    ra, dec = exposure.draw_isotropic(2_000_000, decs, eps, rng)
    s = np.sin(np.radians(dec))
    assert abs(s.mean() - m["sin_dec"]) < 1.5e-3 and abs((s ** 2).mean() - 1 / 3 - m["sin2dec"]) < 1.5e-3
    v = isotropy.unit_vectors(ra[:400000], dec[:400000])
    st = isotropy.statistics(v)
    assert abs(st["cos_theta"] - m["cos_theta"]) < 3e-3 and abs(st["sin2b"] - m["sin2b"]) < 2e-3


@test
def saa_polygons_parsed():
    polys = exposure.gbm_saa_polygons()
    assert len(polys) >= 10 and "GbmSaaPolygon1" in polys and "GbmSaaPolygon5" in polys
    p5 = polys["GbmSaaPolygon5"]
    inside = exposure.in_polygon(np.array([-45.0, 30.0]), np.array([-15.0, 10.0]), p5["lon"], p5["lat"])
    assert inside.tolist() == [True, False]


@test
def flat_efficiency_reproduces_geometric_exposure():  # [data]
    geo = exposure.gbm_exposure()["exposure"]
    flat = exposure.gbm_exposure_weighted(exposure.ZENITH_EDGES_DEG, np.ones(len(exposure.ZENITH_EDGES_DEG) - 1))
    assert np.max(np.abs(flat - geo)) < 2e-3


@test
def batse_published_exposure_moments():  # [data]
    import catalogs

    bx = catalogs.load_batse_exposure()
    pub = bx["published_stats"]
    for cat in ("1B", "3B", "4B"):
        m = isotropy.exposure_moments(bx["dec"], bx[cat])
        assert abs(m["mean_exposure"] - pub["mean_exposure"][cat]) < 2e-3
        for ours, theirs in (("cos_theta", "cos_theta"), ("sin2b", "sin2b_minus_third"),
                             ("sin_dec", "sin_dec"), ("sin2dec", "sin2dec_minus_third")):
            assert abs(m[ours] - pub[theirs][cat]) < 1.5e-3, (cat, ours, m[ours], pub[theirs][cat])


# --- isotropy --------------------------------------------------------------


@test
def frames_and_sun():
    for frame in ("galactic", "barycentricmeanecliptic"):
        r = isotropy.rotation_matrix(frame)
        assert np.allclose(r @ r.T, np.eye(3), atol=1e-12)
    l, b = isotropy.galactic_lb(266.40499, -28.93617)  # the Galactic centre (J2000)
    assert min(abs(l), abs(l - 360)) < 1e-3 and abs(b) < 1e-3
    # The Sun from the Astronomical Almanac's low-precision formula (0.01 deg),
    # its longitude moved from the equinox of date to J2000 (the GCRS axes).
    for mjd in (58928.1597, 60000.5, 61000.25):
        n = mjd - 51544.5
        g = np.radians(357.528 + 0.9856003 * n)
        lam = 280.460 + 0.9856474 * n + 1.915 * np.sin(g) + 0.020 * np.sin(2 * g)
        lam -= 1.3969713 * n / 36525.0  # general precession in longitude
        eps = np.radians(23.4393)
        lr = np.radians(lam)
        ra = np.degrees(np.arctan2(np.cos(eps) * np.sin(lr), np.cos(lr)))
        dec = np.degrees(np.arcsin(np.sin(eps) * np.sin(lr)))
        s = isotropy.sun_unit_vectors(np.array([mjd]))[0]
        dra = (np.degrees(np.arctan2(s[1], s[0])) - ra + 180) % 360 - 180
        assert abs(dra) < 0.02 and abs(np.degrees(np.arcsin(s[2])) - dec) < 0.02, (mjd, dra)


@test
def statistics_on_uniform_skies():
    rng = np.random.default_rng(6)
    n, m = 1000, 2000
    z = rng.uniform(-1, 1, (m, n))
    phi = rng.uniform(0, 2 * np.pi, (m, n))
    v = np.stack([np.sqrt(1 - z * z) * np.cos(phi), np.sqrt(1 - z * z) * np.sin(phi), z], -1)
    st = isotropy.statistics(v)
    assert abs(st["cos_theta"].mean()) < 1e-3 and abs(st["cos_theta"].std() - np.sqrt(1 / (3 * n))) < 1e-3
    assert abs(st["sin2b"].std() - np.sqrt(4 / (45 * n))) < 5e-4
    assert abs(st["watson"].mean() - 3) < 0.15 and abs(st["bingham"].mean() - 5) < 0.25


@test
def batse_4b_table8_reproduced():  # [data]
    import catalogs
    from config import LITERATURE

    s = catalogs.batse_4b_isotropy_sample()
    st = isotropy.statistics(isotropy.unit_vectors(s["ra"], s["dec"]))
    t8 = LITERATURE["paciesas1999_table8"]
    for k, nd in (("cos_theta", 3), ("sin2b", 3), ("sin_dec", 3), ("sin2dec", 3), ("watson", 1), ("bingham", 1)):
        assert round(float(st[k]), nd) == t8[k]["observed"], (k, float(st[k]), t8[k]["observed"])


# --- brightness, halo, energetics -------------------------------------------


@test
def v_over_vmax_of_a_uniform_population():
    import pandas as pd

    rng = np.random.default_rng(8)
    d = rng.random(50000) ** (1 / 3)  # uniform in a sphere of radius 1 (d_max)
    cm = 1.0 / d ** 2  # standard candles: Cmax/Cmin = (d_max / d)^2
    df = pd.DataFrame({"cmax_cmin_64": np.nan, "cmax_cmin_256": np.nan, "cmax_cmin_1024": cm})
    r = intensity.v_over_vmax(df, "1024")
    assert abs(r["mean"] - 0.5) < 3 * r["error"]


@test
def powerlaw_slope_estimator():
    rng = np.random.default_rng(9)
    p = (1 - rng.random(20000)) ** (-1 / 1.5)  # N(>P) ~ P^-1.5 above 1
    r = intensity.powerlaw_slope(p, 1.0)
    assert abs(r["alpha"] - 1.5) < 3 * r["error"]


@test
def halo_limits():
    bx_dec = exposure.dec_grid()
    p = halo.predict(np.array([1e5]), np.array([10.0, 100.0]), bx_dec, np.ones_like(bx_dec), nside=8,
                     n_dist=400, m31_weight=0.0)
    # a near-uniform halo sampled shallowly: no dipole and <V/Vmax> = 1/2
    assert np.all(np.abs(p["cos_theta"]) < 2e-3) and np.all(np.abs(p["v_vmax"] - 0.5) < 5e-3)
    q = halo.predict(np.array([2.0]), np.array([20.0, 2000.0]), bx_dec, np.ones_like(bx_dec), nside=8,
                     n_dist=600, m31_weight=0.0)
    assert q["cos_theta"][0, 0] > 0.2 and q["cos_theta"][0, 1] < q["cos_theta"][0, 0] / 5


@test
def amati_fit_recovers_synthetic_relation():
    rng = np.random.default_rng(10)
    x = rng.uniform(-2, 2, 400)
    sy = np.full(400, 0.05)
    y = 2.0 + 0.5 * x + rng.normal(0, 0.2, 400) + rng.normal(0, sy)
    f = energetics.amati_fit(x, y, sy, n_boot=50, rng=rng)
    assert abs(f["slope"] - 0.5) < 3 * f["slope_err"] and abs(f["sigma_int_dex"] - 0.2) < 0.03


@test
def threshold_rises_with_redshift():
    z = np.geomspace(0.01, 10, 30)
    e = energetics.threshold_e_iso(z, 1e-7, 500.0)
    assert np.all(np.diff(e) > 0)


@test
def swift_redshift_qualities():
    import catalogs

    q = lambda text, comment="": catalogs.parse_swift_redshift(text, comment)  # noqa: E731
    assert q("1.23") == (1.23, "spec")
    assert q("1.23", "NOT spectrum")[1] == "spec"          # NOT = Nordic Optical Telescope
    assert q("~1.2")[1] == q("2.1", "tentative")[1] == q("2.1?")[1] == "approx"
    assert q("0.4", "XRT absorption")[1] == "approx"
    assert q("< 3.5")[1] == q("1.5", "upper limit")[1] == "limit"
    assert q("0.9", "photometric")[1] == "phot"
    assert all(np.isnan(q(x)[0]) and q(x)[1] == "" for x in ("--", None, ""))


@test
def greiner_name_marks():
    import catalogs

    assert catalogs.split_greiner_name("090510S") == ("090510", "", "S")
    assert catalogs.split_greiner_name("050509B") == ("050509", "B", "")
    assert catalogs.split_greiner_name("050509BS") == ("050509", "B", "S")
    assert catalogs.split_greiner_name("060218X") == ("060218", "", "X")
    assert catalogs.split_greiner_name("GRB") is None


@test
def peaked_spectrum_rule():
    import pandas as pd

    df = pd.DataFrame({"flnc_band_alpha": [-1.0, -1.0, -2.1], "flnc_band_beta": [-2.5, -1.9, -2.5],
                       "flnc_comp_index": [-1.0, -2.01, np.nan],
                       "flnc_sbpl_indx1": [-1.0, -1.0, -1.0], "flnc_sbpl_indx2": [-2.3, -2.0, np.nan]})
    p = spectra.is_peaked(df)
    assert p["band"].tolist() == [True, False, False]
    assert p["comp"].tolist() == [True, False, False]
    assert p["sbpl"].tolist() == [True, False, False]


@test
def blur_check_limits():
    """No position errors: a flat efficiency stays flat. Errors: the limb bins empty."""
    rng = np.random.default_rng(11)
    z = np.degrees(np.arccos(rng.uniform(np.cos(np.radians(111.0)), 1.0, 4000)))
    b0 = exposure.blur_check(z, np.zeros(4000), 111.0, n_per=20, rng=rng)
    assert np.all(np.abs(b0["flat_efficiency_as_observed"] - 1) < 0.08), b0["flat_efficiency_as_observed"]
    assert b0["predicted_fraction_beyond_limb"] == 0.0 and b0["observed_fraction_beyond_limb"] == 0.0
    b5 = exposure.blur_check(z, np.full(4000, 5.0), 111.0, n_per=20, rng=rng)
    assert b5["flat_efficiency_as_observed"][-1] < 0.9 and b5["predicted_fraction_beyond_limb"] > 0.01


@test
def matching_false_rate_is_small():  # [data]
    import catalogs

    fm = catalogs.false_match_rate(shifts=(-5, -3, 3, 5))["mean_false_matches"]
    assert fm["time"] < 1 and fm["day"] < 1, fm


@test
def sample_sizes():  # [data]
    import catalogs

    g = catalogs.load_gbm()
    assert int((g["in_4th_catalog"] & np.isfinite(g["log_t90"])).sum()) == 2356
    assert len(catalogs.batse_4b_isotropy_sample()) == 1637


@test
def redshift_table_one_row_per_burst():  # [data]
    """Swift and Greiner name some bursts differently (Greiner drops a lone 'A');
    the same-day join must leave no burst twice among the measured redshifts."""
    import catalogs

    z = catalogs.redshift_table()
    spec = z[z["z_quality"].isin(catalogs.SPECTROSCOPIC)] if "z_quality" in z else z
    assert not z["name"].duplicated().any()
    day = spec["name"].str.slice(4, 10)
    for d in day[day.duplicated()].unique():
        rows = spec[day == d]
        ra, dec = rows["ra"].to_numpy(float), rows["dec"].to_numpy(float)
        for i in range(len(rows)):
            for j in range(i + 1, len(rows)):
                sep = catalogs.angular_sep_deg(ra[i], dec[i], ra[j], dec[j])
                assert not sep < catalogs.SAME_BURST_MAX_SEP_DEG, (d, sep)


@test
def every_peak_model_has_a_peak():  # [data]
    import catalogs

    g = catalogs.load_gbm()
    sp = spectra.spectral_table(g)
    pk = spectra.is_peaked(g)
    for m in ("band", "comp", "sbpl"):
        s = (sp["peak_model"] == m).to_numpy()
        assert pk[m][s].all(), m
    assert set(sp["peak_model_flag"]) <= {"", "comp_for_plaw", "comp_for_unpeaked"}


@test
def limb_efficiency_bright_flat_faint_falls():  # [data]
    """Bright bursts are caught out to the Earth's limb, faint ones are not.

    A wrong zenith angle (swapped latitude/longitude, a sign slip, the
    placeholder (0, 0) positions) would flatten the faint curve or put
    bursts behind the Earth.
    """
    import catalogs

    g = catalogs.load_gbm()
    assert g.attrs["n_geo_placeholder"] == 7
    assert not ((g["geo_lat"] == 0) & (g["geo_long"] == 0)).any()
    z = exposure.zenith_angles_deg(g["ra"], g["dec"], g["trigger_time"], g["geo_lat"], g["geo_long"])
    ok = np.isfinite(z)
    pf = g["flux_batse_1024"].to_numpy(float)
    # Behind the Earth (limb at ~111 deg): only poorly localized bursts, a few per cent.
    assert np.mean(z[ok] > 112) < 0.02
    bright = exposure.detection_efficiency(z[ok & (pf >= 5)])
    chi2 = np.sum(((bright["efficiency"] - 1) / bright["error"]) ** 2)
    assert chi2 < 25, chi2                         # 11 bins: consistent with flat
    faint = exposure.detection_efficiency(z[ok & (pf < 1.5)])
    last = slice(-2, None)                         # 90-110 deg
    assert np.all(faint["efficiency"][last] + 3 * faint["error"][last] < 1), faint["efficiency"]


def main() -> int:
    failed = 0
    for t in TESTS:
        try:
            t()
            print(f"  ok    {t.__name__}")
        except AssertionError as err:
            failed += 1
            print(f"  FAIL  {t.__name__}: {err}")
    print(f"{len(TESTS) - failed}/{len(TESTS)} passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
