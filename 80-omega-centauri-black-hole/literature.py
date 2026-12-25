"""Published numbers this project checks itself against, with their sources.

Everything here was transcribed from the papers' own sources (arXiv TeX and
the Extended Data PDF in the arXiv tarball), not from memory. Where a paper
contradicts itself, both values are kept and the discrepancy is noted.

H24  = Haeberle et al. 2024, Nature 631, 285 (arXiv:2405.06015v2), with the
       Author Correction, Nature 634, E1 (doi:10.1038/s41586-024-08017-4)
HB26 = Henault-Brunet, Hayduk & Thompson 2026 (arXiv:2612.05975v1)
BH25 = Banares-Hernandez et al. 2025, A&A 693, A104 (arXiv:2408.00939)
VI   = Haeberle et al. 2025, ApJ 983, 95, oMEGACat VI (arXiv:2503.04903v2)
"""

from __future__ import annotations

import re
from pathlib import Path

import config as cfg

# --- Haeberle et al. 2024, Extended Data Table 1 (EDF_1_Tables.pdf) -----------------
# a: position, projected radius from the AvdM10 centre, number of measurements used
# b: proper motions (mas/yr, *uncorrected*, cluster frame), v_2D at 5.43 kpc,
#    accelerations (mas/yr^2) from a quadratic fit
# c: F606W / F814W mean magnitudes and PSF-fit diagnostics (QFIT, radial excess,
#    neighbour flux / own flux)

H24_TABLE: dict[str, dict] = {
    "A": dict(id=532867, ra=201.6967263, dec=-47.4795835, rproj=0.265, nused=308,
              pmra=3.563, pmra_err=0.038, pmdec=2.564, pmdec_err=0.055,
              pmtot=4.390, pmtot_err=0.044, v2d=113.0, v2d_err=1.1,
              acc_ra=-0.0069, acc_ra_err=0.0083, acc_dec=0.0085, acc_dec_err=0.0098,
              f606w=23.373, f606w_err=0.009, f814w=22.134, f814w_err=0.027,
              qfit606=0.976, radx606=-0.006, fnf606=0.366,
              qfit814=0.945, radx814=-0.004, fnf814=0.363),
    "B": dict(id=475236, ra=201.6968888, dec=-47.4797138, rproj=0.537, nused=353,
              pmra=2.167, pmra_err=0.182, pmdec=1.415, pmdec_err=0.081,
              pmtot=2.588, pmtot_err=0.159, v2d=66.6, v2d_err=4.1,
              acc_ra=0.0702, acc_ra_err=0.0239, acc_dec=0.0228, acc_dec_err=0.0157,
              f606w=22.778, f606w_err=0.014, f814w=21.625, f814w_err=0.026,
              qfit606=0.940, radx606=0.082, fnf606=0.122,
              qfit814=0.956, radx814=0.072, fnf814=0.494),
    "C": dict(id=1422379, ra=201.6966378, dec=-47.4793672, rproj=0.870, nused=262,
              pmra=1.117, pmra_err=0.127, pmdec=3.514, pmdec_err=0.056,
              pmtot=3.687, pmtot_err=0.066, v2d=94.9, v2d_err=1.7,
              acc_ra=0.0028, acc_ra_err=0.0333, acc_dec=-0.0060, acc_dec_err=0.0123,
              f606w=23.630, f606w_err=0.009, f814w=22.342, f814w_err=0.034,
              qfit606=0.940, radx606=0.050, fnf606=0.147,
              qfit814=0.916, radx814=-0.014, fnf814=0.327),
    "D": dict(id=476492, ra=201.6968346, dec=-47.4793233, rproj=0.886, nused=195,
              pmra=2.559, pmra_err=0.082, pmdec=-1.617, pmdec_err=0.061,
              pmtot=3.027, pmtot_err=0.076, v2d=77.9, v2d_err=2.0,
              acc_ra=0.0357, acc_ra_err=0.0177, acc_dec=-0.0194, acc_dec_err=0.0162,
              f606w=24.108, f606w_err=0.017, f814w=22.745, f814w_err=0.037,
              qfit606=0.952, radx606=-0.008, fnf606=0.064,
              qfit814=0.952, radx814=-0.056, fnf814=0.079),
    "E": dict(id=509644, ra=201.6973080, dec=-47.4797545, rproj=1.333, nused=430,
              pmra=-2.149, pmra_err=0.025, pmdec=1.638, pmdec_err=0.037,
              pmtot=2.702, pmtot_err=0.030, v2d=69.6, v2d_err=0.8,
              acc_ra=0.0072, acc_ra_err=0.0042, acc_dec=-0.0009, acc_dec_err=0.0075,
              f606w=20.112, f606w_err=0.004, f814w=19.373, f814w_err=0.009,
              qfit606=0.996, radx606=0.014, fnf606=0.424,
              qfit814=0.995, radx814=0.018, fnf814=0.622),
    "F": dict(id=476467, ra=201.6977125, dec=-47.4792625, rproj=2.408, nused=427,
              pmra=0.436, pmra_err=0.017, pmdec=-2.584, pmdec_err=0.016,
              pmtot=2.620, pmtot_err=0.016, v2d=67.4, v2d_err=0.4,
              acc_ra=0.0052, acc_ra_err=0.0038, acc_dec=-0.0015, acc_dec_err=0.0038,
              f606w=21.348, f606w_err=0.004, f814w=20.391, f814w_err=0.004,
              qfit606=0.997, radx606=-0.002, fnf606=0.028,
              qfit814=0.998, radx814=0.004, fnf814=0.032),
    "G": dict(id=510061, ra=201.6961340, dec=-47.4790585, rproj=2.506, nused=338,
              pmra=-1.317, pmra_err=0.098, pmdec=2.207, pmdec_err=0.062,
              pmtot=2.571, pmtot_err=0.073, v2d=66.2, v2d_err=1.9,
              acc_ra=-0.0197, acc_ra_err=0.0267, acc_dec=0.0173, acc_dec_err=0.0170,
              f606w=20.888, f606w_err=0.009, f814w=20.069, f814w_err=0.014,
              qfit606=0.980, radx606=-0.003, fnf606=2.049,
              qfit814=0.983, radx814=0.007, fnf814=0.971),
}

#: MUSE line-of-sight velocities (H24 Methods), heliocentric, km/s
H24_VLOS = dict(E=(261.7, 2.7), F=(232.5, 4.0))
#: the systemic velocity H24 compare with (Nitschai et al. 2023)
H24_VSYS = (232.99, 0.06)

#: Numbers quoted in the H24 text (main text and Methods), with where they come from.
H24 = dict(
    # the fast-star search
    pm_cut_masyr=2.41,             # 62 km/s at 5.43 kpc
    n_fast_within_3=7,
    n_hq_within_90=157_320,        # "157,320 out of 241,133 (65.2%)"
    n_all_within_90=241_133,
    hq_fraction=0.652,
    median_pm_err_centre_masyr=0.0066,  # "median error of only ~6.6 uas/yr" in the centre
    # contamination (main text + Methods "Discussion of photometric errors")
    bg_density=0.0026, bg_density_err=0.0003,   # arcsec^-2, from Ext. Data Fig. 3
    n_bg_expected_3=0.074,          # expected field stars within 3"
    p_five_by_chance=1.7e-8,
    p_two_or_more=0.0026,
    besancon_density=0.0039,       # Besancon m1612, F606W 16-24, before the 65.2% factor
    besancon_density_hq=0.0025,
    bg_density_relaxed=0.0042,     # without the 3-sigma requirement
    # the empirical escape-velocity test (Ext. Data Fig. 7)
    n_3_10=2090, n_fast_3_10=1, fast_3_10_v=75.8, fast_3_10_r=9.5,
    n_maxwell_expected_3_10=17,    # 2D Maxwellian with sigma_1D = 20 km/s
    n_fg_expected_3_10=0.7,
    # ejection scenario
    density_fast_3=0.18,           # arcsec^-2 for the 5 robust stars within 3"
    ejection_rate_per_yr=0.004,
    n_ejected_expected_20_90=117,
    n_fg_expected_20_90=60,
    n_fast_20_90=61,
    # escape velocity
    vesc=62.0, vesc_nbody_range=(61.1, 64.8),
    vesc_vdma10=55.4, vesc_n08=56.9, pm_cut_vdma10=2.43, pm_cut_n08=2.48,
    vesc_zocchi=61.1, pm_cut_zocchi=2.51,
    # the minimum mass from the escape velocity (Methods + Ext. Data Fig. 5)
    mmin_5stars=8200.0,
    mmin_drop2=4100.0,
    mmin_offset_arcsec=0.3,        # "only 0.3" away from the AvdM10 centre"
    # MCMC with accelerations (Methods)
    mcmc_m99=21_100.0,
    mcmc_dx_pc=(-0.017, +0.017, -0.031),   # x increases to the west
    mcmc_dy_pc=(+0.011, +0.011, -0.025),
    mcmc_prior_sigma_pc=0.0221,
    mcmc_prior_cut_pc=0.16,
    # N-body comparison
    nbody_best=(39_000.0, 47_000.0), nbody_overpredicts=78_000.0,
    # expected acceleration for 4e4 Msun at 0.026 pc (1")
    acc_expected_kms_yr=0.25, acc_expected_masyr2=0.01,
    # internal inconsistency: the main text gives star A as 4.41 +- 0.08 mas/yr,
    # Extended Data Table 1b as 4.390 +- 0.044; v_2D = 113.0 +- 1.1 km/s fits the table
    star_a_main_text=(4.41, 0.08),
)

# --- Henault-Brunet, Hayduk & Thompson 2026 ------------------------------------------------

#: Table A1: offsets from the AvdM10 centre (", +east), cluster-frame LOS velocities
HB26_STARS = {
    "A": dict(dra=-0.260, ddec=-0.051), "B": dict(dra=+0.135, ddec=-0.520),
    "C": dict(dra=-0.476, ddec=+0.728), "D": dict(dra=+0.003, ddec=+0.886),
    "E": dict(dra=+1.155, ddec=-0.666), "F": dict(dra=+2.139, ddec=+1.105),
    "G": dict(dra=-1.702, ddec=+1.839),
}
HB26_VLOS_REL = dict(E=(28.9, 2.7), F=(-0.3, 4.0))

#: Table 4 and Section 3.1: the baseline fit (A, C, D, E, F)
HB26 = dict(
    m_med=4.5e4, m_hi=1.2e4, m_lo=0.7e4, m99=3.2e4, m95=3.4e4,
    dra=+0.05, dra_hi=0.27, dra_lo=0.44, ddec=+0.44, ddec_hi=0.26, ddec_lo=0.36,
    offset_total=0.45,
    ra_hms="13:26:47.245", dec_dms="-47:28:46.01",
    # Section 4.1: mass floors M > v2D^2 r_perp / 2G at their centre
    floor_a=2.3e4, floor_f=3.0e4,
    # H24's condition (v2D^2 - 62^2) at the HB26 centre, set by star A
    h24cond_at_hb26=1.6e4,
    # at the H24 MCMC centre: H24 condition and bound-to-IMBH condition
    h24cond_at_mcmc=2.8e4, floor_at_mcmc=4.0e4,
    # no selection conditioning
    m_med_noselect=6.2e4, m99_noselect=3.5e4,
    # Table 3: predicted |v_LOS| (km/s) for the stars without a measurement
    vlos_pred=dict(A=(24, 27, 17), C=(32, 35, 23), D=(42, 45, 29)),
    # Table 3: 3D distances from the IMBH (1e3 AU), median and 68%
    r3d_kau=dict(A=(4.8, 1.3, 0.9), C=(5.3, 2.1, 1.4), D=(5.1, 3.8, 2.2),
                 E=(11.2, 3.0, 2.0), F=(14.1, 3.4, 2.2)),
    # Table 3: eccentricities
    ecc=dict(A=(0.89, 0.08, 0.25), C=(0.64, 0.24, 0.31), D=(0.65, 0.24, 0.31),
             E=(0.90, 0.07, 0.17), F=(0.70, 0.17, 0.27)),
    grid_min_mass=2.0e4,            # "Below this range no position ... allows all five bound"
    sigma_pos_mas=0.5,
)

#: Table C1 (tab:system): (median, +, -, 99% lower) in 1e4 Msun; offsets in mas
HB26_VARIANTS = {
    "baseline":       (4.5, 1.2, 0.7, 3.2, +50, +440),
    "remove A":       (4.0, 1.4, 0.7, 2.8, +350, +590),
    "remove C":       (4.9, 1.6, 0.9, 3.2, +60, +400),
    "remove D":       (5.1, 1.7, 1.0, 3.4, -290, +400),
    "remove E":       (4.6, 1.4, 0.8, 3.2, -60, +430),
    "remove F":       (4.3, 1.5, 0.9, 2.8, -130, +330),
    "add B":          (4.2, 1.0, 0.6, 3.1, +150, +390),
    "add G":          (4.6, 1.1, 0.7, 3.3, -20, +510),
    "add B and G":    (4.4, 0.9, 0.6, 3.3, +70, +480),
    "no LOS":         (4.7, 1.4, 0.8, 3.3, +100, +470),
    "no accelerations": (4.3, 1.0, 0.6, 3.2, -30, +280),
    "rho r^-1":       (4.2, 1.1, 0.6, 3.1, +10, +390),
    "rho r^-7/4":     (4.7, 1.4, 0.8, 3.3, +70, +470),
    "beta -0.3":      (4.7, 1.3, 0.8, 3.3, 0, +410),
    "beta +0.3":      (4.2, 1.0, 0.6, 3.1, +120, +490),
    "Pmax 2.5e5":     (4.5, 1.3, 0.8, 3.2, +60, +450),
    "Pmax 1e6":       (4.4, 1.2, 0.7, 3.2, +40, +440),
    "uniform mass":   (4.7, 1.4, 0.8, 3.2, +40, +440),
}

#: Table 2 (tab:centers): offsets from AvdM10 (", +east)
HB26_CENTRES = {
    "AvdM10 kinematic": (0.0, -0.9, 1.9, 2.4),
    "Goldsbury+10": (+0.41, +0.35, 0.1, 0.1),
    "H24 MCMC": (+0.65, +0.42, None, None),
    "HB26": (+0.05, +0.44, None, None),
}

# --- Banares-Hernandez et al. 2025 ---------------------------------------------------------

BH25 = dict(
    imbh_3sigma=6.0e3,             # 3-sigma upper limit on the IMBH (Msun)
    m_cen_range=(2e5, 3e5),        # extended central dark mass, "~2-3 x 10^5"
    r_cen_3sigma=(1.5, 2.2),       # Plummer scale radius (pc), 3-sigma range
    m_bh_population=1.82e5,        # stellar-mass BHs in the central component
    m_star=2.68e6, m_star_err=0.05e6,
    distance_kpc=5.2,
    vesc_factor=1.10,              # "~10% higher" escape velocity than 62 km/s
)

# --- van der Marel & Anderson 2010 ----------------------------------------------------------

#: ApJ 710, 1063 (arXiv:0905.0638v2): spherical anisotropic Jeans models of the
#: HST proper motions, AvdM10 centre, D = 4.8 kpc
VDMA10 = dict(
    imbh_1sigma=1.2e4,            # overall end result, "~1 sigma"
    imbh_3sigma=1.8e4,            # "~3 sigma"
    core_best=4.1e3,              # flat-core models: best fit, Delta chi2 = 1.8 vs no IMBH
    core_delta_chi2=1.8,
    core_1sigma=7.4e3,
    cusp_best=(8.7e3, 2.9e3),     # gamma = 0.05 cusp models (Delta chi2 = 9.8)
    cusp_dark_cluster_max_pc=0.16,
    isotropic_best=(1.8e4, 0.3e4),  # isotropic models fit worse, "spuriously high"
    isotropic_dist_kpc=(4.81, 0.06),
    inner_point_change_kms=0.8,   # best-fit core IMBH vs none at R = 1.1"
    distance_kpc=4.8,
)

# --- oMEGACat VI ----------------------------------------------------------------------------

VI = dict(
    dist_pc=5494.0, dist_err_pc=61.0,          # r < 100", PM vs LOS
    dist_all_pc=5445.0, dist_all_err_pc=41.0,  # all bins
    dist_gaia_bv21_pc=5359.0, dist_gaia_bv21_err_pc=141.0,
    n_pm=610_846, n_los_hq=32_092, n_3d=24_928,
    dist_constant=210.51,  # pc km^-1 s yr^-1 ... d = 210.51 sigma_LOS/sigma_PM
)


def _tex_value(cell: str) -> tuple[float, float, float]:
    """'0.793$^{+0.038}_{-0.037}$' -> (0.793, 0.038, 0.037); 'a$\\pm$b' -> (a, b, b)."""
    cell = cell.strip()
    m = re.match(r"([-+]?\d+\.?\d*)\$\^\{\+?([\d.]+)\}_\{-?([\d.]+)\}\$", cell)
    if m:
        return float(m.group(1)), float(m.group(2)), float(m.group(3))
    m = re.match(r"([-+]?\d+\.?\d*)\$\\pm\$([\d.]+)", cell)
    if m:
        return float(m.group(1)), float(m.group(2)), float(m.group(2))
    return float(cell), 0.0, 0.0


def vi_tables() -> dict:
    """oMEGACat VI dispersion tables, parsed from the paper's TeX source."""
    root = cfg.EXTRACT_DIR / "arxiv" / "2503.04903v2"
    out = {}
    for key, name in (("pm", "revision1_dispersion_profile_table_pm.tex"),
                      ("los", "dispersion_profile_table_los.tex")):
        rows = []
        for line in (root / name).read_text().splitlines():
            if not re.match(r"\s*\d", line) or "&" not in line:
                continue
            cells = [c for c in line.replace("\\\\", "").split("&")]
            rows.append([_tex_value(c) for c in cells])
        out[key] = rows
    pm = out["pm"]
    out["pm"] = dict(
        r_lo=[r[0][0] for r in pm], r_med=[r[1][0] for r in pm], r_hi=[r[2][0] for r in pm],
        n=[int(r[3][0]) for r in pm],
        sig_c=[r[4] for r in pm], sig_rad=[r[5] for r in pm], sig_tan=[r[6] for r in pm],
        sig_c_kms=[r[7] for r in pm], ratio=[r[10] for r in pm])
    los = out["los"]
    out["los"] = dict(
        r_lo=[r[0][0] for r in los], r_med=[r[1][0] for r in los], r_hi=[r[2][0] for r in los],
        n=[int(r[3][0]) for r in los], vrot=[r[4] for r in los], sig=[r[5] for r in los])
    return out


# --- Baumgardt's globular cluster database ----------------------------------------------------

#: The NGC 5139 row of parameter.html as read on 2026-12-10 (version 4 of the database);
#: ``baumgardt()`` re-reads the cached page and the run reports any change.
BAUMGARDT_FROZEN = dict(ra=201.69699, dec=-47.47947, dist_kpc=5.43, dist_err=0.05,
                        mass=3.94e6, ml_v=2.80, rc_pc=4.30, rhl_pc=7.56, rhm_pc=10.42,
                        rt_pc=208.6, sigma0=18.0, vesc=62.2)


def baumgardt(path: Path | None = None) -> dict:
    """Parse the NGC 5139 row of Baumgardt's parameter table (cached HTML).

    The row reads, after the names: RA, Dec, R_sun +- err, R_GC +- err, N_RV, N_PM,
    mass +- err . 10 ^ n, V +- err, M/L_V +- err, r_c, r_h,l, r_h,m, r_t, log rho_c,
    log rho_h,m, log T_rh, log M_ini, T_diss, mass range a - b, MF slope +- err,
    sigma_0, v_esc, eta_c, eta_h, A_rot +- err, P_rot. The mass is anchored on the
    middle dot so that the column count before it does not matter.
    """
    import html

    path = path or cfg.RAW_DIR / "baumgardt" / "parameter.html"
    raw = path.read_text(errors="replace")
    for row in re.split(r"<tr[^>]*>", raw):
        tok = html.unescape(re.sub(r"<[^>]+>", " ", row)).split()
        if tok[:2] != ["NGC", "5139"]:
            continue
        i = tok.index("·")                       # the "." of "3.94 +- 0.02 . 10 6"
        j = next(k for k, t in enumerate(tok) if re.fullmatch(r"\d+\.\d+", t))
        f = lambda k: float(tok[k].replace("−", "-"))
        return dict(ra=f(j), dec=f(j + 1), dist_kpc=f(j + 2), dist_err=f(j + 4),
                    mass=f(i - 3) * 10 ** f(i + 2), ml_v=f(i + 6), rc_pc=f(i + 9),
                    rhl_pc=f(i + 10), rhm_pc=f(i + 11), rt_pc=f(i + 12),
                    sigma0=f(i + 24), vesc=f(i + 25))
    raise ValueError("NGC 5139 not found in parameter.html")
