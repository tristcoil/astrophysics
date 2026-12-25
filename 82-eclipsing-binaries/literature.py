"""Published values. Used to check our results and, where stated, as priors; never to tune.

Each entry names its source. Numbers were read from the papers' LaTeX sources
(``data/extracted/arxiv``) or from VizieR tables, not from memory.
"""

from __future__ import annotations

# --- AI Phoenicis -----------------------------------------------------------------------
# star 1 = F7 V (hotter, smaller, hidden at primary eclipse); star 2 = K0 IV

#: Maxted et al. 2020 (MNRAS 498, 332), from TESS sector 2 alone, 13 independent analyses.
MAXTED20 = dict(
    r1=(0.037686, 0.000049), r2=(0.061242, 0.000060), rsum=(0.09893, 0.00010), k=(1.6252, 0.0019),
    inc=(88.359, 0.006), ecosw=(-0.065170, 0.000014), esinw=(0.1758, 0.0001), e=(0.1875, 0.0009),
    omega=(110.34, 0.11), l3=(0.007, 0.002), fratio=(1.3212, 0.0054),
    t0=(2458362.82850, 0.00002),          # their mean after correcting the i = 90 deg approximation
    K1=(51.164, 0.007), K2=(49.106, 0.010),
    M1=(1.1938, 0.0008), M2=(1.2438, 0.0008), R1=(1.8050, 0.0022), R2=(2.9332, 0.0023),
    logg1=(4.0020, 0.0011), logg2=(3.5981, 0.0007))

#: Gallenne et al. 2019 (A&A 632, A31): 33 HARPS spectra + VLTI astrometry.
GALLENNE19 = dict(
    period=(24.59215, 0.00002), e=(0.1872, 0.0001), omega=(110.36, 0.03), K1=(51.166, 0.008),
    K2=(49.118, 0.007), gamma=(-2.111, 0.004), M1=(1.1941, 0.0007), M2=(1.2438, 0.0007),
    distance_pc=(169.35, 0.69),
    third_body="period ~109 yr, eccentricity ~0.8 (found by a manual search; no errors given)",
    companion_limit="no companion brighter than H = 10.5 within 0.1 arcsec")

#: Maxted et al. 2026 (arXiv:2607.17976).
MAXTED26 = dict(period=(24.5921766, 0.0000004), t0=(2459100.59349, 0.00001),
                teff1=(6199, 46), teff2=(5094, 36), feh1=(-0.16, 0.05), feh2=(-0.08, 0.05))

#: Helminiak et al. 2009 (MNRAS 400, 969), 2008-2009; Andersen et al. 1988 (A&A 196, 128) as
#: quoted there. Their systemic velocities have their own instrument zero points.
HELMINIAK09 = dict(gamma=(-0.750, 0.012), K1=(51.16, 0.03), K2=(49.11, 0.02))
ANDERSEN88 = dict(gamma=(-1.84, 0.04), K1=(50.95, 0.08), K2=(49.20, 0.08), epoch_jd=2444500.0)

#: Kirkby-Kent et al. 2016 (A&A 591, A124): times of primary minimum, HJD in UTC, error (days),
#: and the source. ASAS: All-Sky Automated Survey; WASP: 200-mm and 85-mm lenses.
AIPHE_MINIMA = [
    (2443410.6885, 0.0004, "Reipurth 1978"),
    (2444861.6357, 0.0005, "Hrivnak & Milone 1984"),
    (2453247.6306, 0.0027, "ASAS"),
    (2454354.2869, 0.0016, "WASP 200 mm"),
    (2455436.35626, 0.00013, "WASP 200 mm"),
    (2455805.24418, 0.00014, "WASP 200 mm"),
    (2456149.53828, 0.00012, "WASP 85 mm"),
]
KIRKBYKENT16_AGE = (4.39, 0.32)       # Gyr

#: Forty years of AI Phe: M1, M2, R1, R2 (solar units) by paper. The first three rows are Table 6
#: of Kirkby-Kent et al. 2016, who recomputed Helminiak's mass errors.
AIPHE_HISTORY = [
    ("Andersen et al. 1988", dict(M1=(1.1954, 0.0041), M2=(1.2357, 0.0045), R1=(1.816, 0.024), R2=(2.930, 0.048))),
    ("Hełminiak et al. 2009", dict(M1=(1.2095, 0.0044), M2=(1.2600, 0.0046), R1=(1.82, 0.05), R2=(2.81, 0.07))),
    ("Kirkby-Kent et al. 2016", dict(M1=(1.1973, 0.0037), M2=(1.2473, 0.0039), R1=(1.835, 0.014), R2=(2.912, 0.014))),
    ("Gallenne et al. 2019", dict(M1=GALLENNE19["M1"], M2=GALLENNE19["M2"])),
    ("Maxted et al. 2020", {k: MAXTED20[k] for k in ("M1", "M2", "R1", "R2")}),
]

#: Hrivnak & Milone 1984 (ApJ 282, 748), as quoted by Kirkby-Kent et al. 2016: e cos w and e sin w
#: from UBVRI light curves of 1977-1982. Their e sin w disagrees with every later value.
HRIVNAK84 = dict(ecosw=(-0.06410, 0.00007), esinw=(0.1603, 0.0007))

#: Sybilski et al. 2018 (MNRAS 478, 1942): angle on the sky between star 2's spin and the orbit.
SYBILSKI18 = dict(beta2=(87.0, 17.0))

# --- CM Draconis -----------------------------------------------------------------------------
# star 1 = the slightly more massive, larger one (hidden at primary eclipse)

#: Morales et al. 2009 (ApJ 691, 1400).
MORALES09 = dict(
    M1=(0.2310, 0.0009), M2=(0.2141, 0.0010), R1=(0.2534, 0.0019), R2=(0.2396, 0.0015),
    K1=(72.23, 0.13), K2=(77.95, 0.13), gamma=(-118.24, 0.07), a_rsun=(3.7634, 0.0046),
    inc=(89.769, 0.073), e=(0.0054, 0.0013), omega=(104.9, 3.7), r1=(0.0673, 0.0005),
    r2=(0.0637, 0.0004), period=(1.268389985, 0.000000005), t0=(2448042.327214, 0.000014),
    omega_dot_deg_per_cycle=(2.3e-4, 1.4e-4), omega_dot_theory=(1.91e-3, 0.04e-3), teff1=(3130, 70), teff2=(3120, 70), age=(4.1, 0.8))

#: Martin et al. 2024 (MNRAS 528, 963), 15 TESS sectors; the values DEBCat lists.
MARTIN24 = dict(
    M1=(0.22507, 0.00024), M2=(0.21017, 0.00028), R1=(0.25113, 0.00016), R2=(0.23732, 0.00014),
    a_au=(0.0173945, 0.0000064), inc=(89.5514, 0.0020), e=(0.00527, 0.00021), omega=(107.98, 0.70),
    period=(1.2683900573, 0.0000000017), sbratio=(0.98133, 0.00081))

#: Kalomeni & Yakut 2025 (arXiv:2507.17035).
KALOMENI25 = dict(M1=(0.2307, 0.0008), M2=(0.2136, 0.0008), R1=(0.2638, 0.0011), R2=(0.2458, 0.0010),
                  e=(0.0038, 0.0001), omega=(119, 3),           # light curves + velocities
                  timing_with_planet=dict(e=(0.0082, 0.0006), omega=(99, 2), turn=(3e-4, 1e-4)),
                  timing_without_planet=dict(e=(0.0022, 0.0003), omega=(129, 2), turn=(1.6e-3, 1.0e-3)))

CMDRA_FEH = (-0.30, 0.12)             # Terrien et al. 2012, as used by Morales' successors

# --- Relations -------------------------------------------------------------------------------

#: Eker et al. 2018 (MNRAS 479, 5491), Table 4: log L = alpha log M + b, for M_lo < M <= M_hi.
EKER18_MLR = (                      # M_lo, M_hi, alpha, err, b, err, scatter in log L, N stars
    (0.179, 0.45, 2.028, 0.135, -0.976, 0.070, 0.076, 22),
    (0.45, 0.72, 4.572, 0.319, -0.102, 0.076, 0.109, 35),
    (0.72, 1.05, 5.743, 0.413, -0.007, 0.026, 0.129, 53),
    (1.05, 2.40, 4.329, 0.087, 0.010, 0.019, 0.140, 275),
    (2.40, 7.0, 3.967, 0.143, 0.093, 0.083, 0.165, 80),
    (7.0, 31.0, 2.865, 0.155, 1.105, 0.176, 0.152, 44))
#: Table 5: R = 0.438 M^2 + 0.479 M + 0.075 (0.179 <= M <= 1.5); log Teff for M > 1.5.
EKER18_MRR = (0.438, 0.479, 0.075)
EKER18_MTR = (-0.170, 0.888, 3.671)

#: Eker et al. 2015 (AJ 149, 131), Table 4.
EKER15_MLR = (
    (0.38, 1.05, 4.841, 0.132, -0.026, 0.025, 0.121, 57),
    (1.05, 2.40, 4.328, 0.090, -0.002, 0.020, 0.108, 146),
    (2.40, 7.0, 3.962, 0.203, 0.120, 0.112, 0.165, 42),
    (7.0, 32.0, 2.726, 0.203, 1.237, 0.228, 0.158, 23))

#: Gaia DR4's own mass-luminosity break (arXiv:2612.03650).
GAIA_DR4_MLR_BREAK = (0.49, 0.05)
