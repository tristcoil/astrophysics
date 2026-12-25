"""Published values used for comparison in the figures and the README.

Every number was checked against the paper's own text or tables (arXiv
LaTeX sources; see literature/*.md for the page-by-page notes and the
errors found in secondary quotations). Errors are 1-sigma (68 %) unless a
note says otherwise. Masses in units of 1e12 Msun.
"""

from __future__ import annotations

#: Local escape speed, km/s: (label, value, minus, plus, data, note)
VESC = [
    ("Smith+07", 544, 46, 64, "RAVE", "90 % interval"),
    ("Piffl+14", 533, 41, 54, "RAVE DR4", "90 % interval"),
    ("Williams+17", 521, 30, 46, "SDSS", ""),
    ("Monari+18", 580, 63, 63, "Gaia DR2", "k prior 2.3-3.7"),
    ("Deason+19", 528, 25, 24, "Gaia DR2", "k prior 1-2.5"),
    ("Koppelman & Helmi 21", 497, 8, 8, "Gaia DR2 (5D)", "k free"),
    ("Necib & Lin 22", 445, 8, 25, "Gaia EDR3", "two-component tail"),
    ("Prudil+22", 512, 38, 92, "RR Lyrae", ""),
    ("Roche+24", 486, 5, 10, "Gaia DR3", "SEPL tail, 8-9 kpc"),
    ("Wu+25", 524, 13, 13, "LAMOST K giants", "interpolated to R0"),
]

#: Local dark-matter density, Msun/pc^3: (label, value, err, method)
RHO_DM = [
    ("McKee+15", 0.013, 0.003, "local (re-analysis)"),
    ("Sivertsson+18", 0.012, 0.0015, "local (SEGUE, alpha-young, tilt)"),
    ("Salomon+20 N", 0.0134, 0.0024, "local (Gaia DR2 red clump)"),
    ("Salomon+20 S", 0.0098, 0.0023, "local (Gaia DR2 red clump)"),
    ("Widmark+21", 0.0085, 0.0039, "local (phase spiral)"),
    ("Guo+24", 0.0150, 0.0031, "local (phase snail)"),
    ("Horta+24", 0.011, 0.002, "local (orbital torus imaging)"),
    ("Bienayme+24", 0.0128, 0.0008, "local (Gaia DR3 red clump)"),
    ("Soding+25", 0.0117, 0.0035, "local (Gaia DR3 K dwarfs)"),
    ("Lim+25", 0.0123, 0.0013, "local (normalizing flows, spherical average)"),
    ("Eilers+19", 0.0079, 0.0008, "global (rotation curve)"),
    ("McMillan 17", 0.0101, 0.0010, "global (mass model)"),
    ("Cautun+20", 0.0087, 0.0005, "global (rotation curve)"),
    ("Ou+24", 0.0118, 0.0001, "global (rotation curve, Einasto)"),
]

#: Total (DM + baryon) or DM-only M200 (200 rho_crit) estimates, 1e12 Msun:
#: (label, value, minus, plus, route, definition)
M200 = [
    ("Deason+19", 1.00, 0.24, 0.31, "escape speed", "total"),
    ("Grand+19 (D19 revised)", 1.29, 0.47, 0.37, "escape speed", "total"),
    ("Koppelman & Helmi 21", 0.67, 0.06, 0.06, "escape speed", "halo (1.11 with +10 % v_esc)"),
    ("Necib & Lin 22", 0.46, 0.08, 0.15, "escape speed", "total"),
    ("Roche+24", 0.64, 0.14, 0.15, "escape speed", "total"),
    ("Wu+25", 0.90, 0.07, 0.06, "escape speed", "total"),
    ("Watkins+19", 1.54, 0.44, 0.75, "globular clusters", "M_vir (Bryan & Norman)"),
    ("Eadie & Juric 19", 0.70, 0.19, 0.40, "globular clusters", "95 % interval"),
    ("Posti & Helmi 19", 1.3, 0.3, 0.3, "globular clusters", "M_vir"),
    ("Vasiliev 19", 1.2, 0.5, 1.5, "globular clusters", "M_vir (100 rho_m)"),
    ("Callingham+19", 1.17, 0.15, 0.21, "satellites", "total"),
    ("Li+20", 1.23, 0.18, 0.21, "satellites", "total"),
    ("Fritz+20", 1.51, 0.40, 0.45, "satellites", "M_vir"),
    ("Correa Magnus & Vasiliev 22", 1.3, 0.4, 0.6, "clusters + satellites + LMC", "M_vir"),
    ("Deason+21", 1.16, 0.24, 0.24, "halo stars + LMC", "M200c after LMC infall"),
    ("Shen+22", 1.08, 0.11, 0.12, "halo stars", "M200"),
    ("DESI DR2 2026", 1.19, 0.12, 0.14, "halo stars", "M200c"),
    ("Cautun+20", 1.08, 0.14, 0.20, "rotation curve + satellite prior", "total"),
    ("Eilers+19", 0.725, 0.026, 0.026, "rotation curve", "DM M_vir"),
    ("Jiao+23", 0.206, 0.013, 0.024, "rotation curve", "baryons + DM"),
    ("Ou+24", 0.181, 0.005, 0.006, "rotation curve", "DM, Einasto"),
]

#: Enclosed masses, 1e12 Msun: (label, r_kpc, value, minus, plus)
ENCLOSED = [
    ("Eadie & Juric 19", 50.0, 0.37, 0.08, 0.14),
    ("Eadie & Juric 19", 100.0, 0.53, 0.12, 0.21),
    ("Watkins+19", 39.5, 0.42, 0.06, 0.07),
    ("Posti & Helmi 19", 20.0, 0.191, 0.017, 0.018),
    ("Vasiliev 19", 50.0, 0.54, 0.08, 0.11),
    ("Vasiliev 19", 100.0, 0.85, 0.20, 0.33),
    ("Correa Magnus & Vasiliev 22", 50.0, 0.45, 0.04, 0.04),
    ("Correa Magnus & Vasiliev 22", 100.0, 0.73, 0.08, 0.09),
    ("Correa Magnus & Vasiliev 22", 200.0, 1.10, 0.22, 0.27),
    ("Li+20", 100.0, 0.72, 0.10, 0.11),
    ("Deason+21", 100.0, 0.607, 0.124, 0.124),
    ("Erkal+19", 50.0, 0.380, 0.011, 0.014),
    ("Vasiliev+21", 50.0, 0.385, 0.010, 0.010),
    ("Koposov+23", 50.0, 0.377, 0.019, 0.026),
    ("DESI DR2 2026", 80.0, 0.636, 0.048, 0.053),
]
