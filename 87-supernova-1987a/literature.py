"""Published numbers that the project is checked against, each with its paper."""

from __future__ import annotations

# Rosu et al. 2024 (arXiv:2403.14361), tables 3, 4 and 5: dereddened fluxes from WFC3.
# day: (ring 1e-15, debris 1e-16, centre 1e-18 erg/s/cm^2/A), after subtraction of the ring light scattered inward
ROSU_B = {8329: (2.418, 0.915, 6.92), 8717: (2.417, 0.958, 7.179), 9480: (2.249, 1.015, 7.665), 9974: (2.115, 1.041, 7.638), 10317: (2.026, 1.056, 7.561),
          10698: (1.922, 1.096, 8.071), 11119: (1.749, 1.093, 7.874), 11458: (1.667, 1.065, 7.679), 11837: (1.534, 1.078, 7.907), 12218: (1.411, 1.099, 7.857),
          12598: (1.282, 1.076, 7.387), 12980: (1.229, 1.075, 7.25)}
ROSU_R = {8329: (2.377, 0.611, 5.09), 8717: (2.286, 0.650, 5.372), 9480: (2.073, 0.707, 5.836), 9974: (1.942, 0.726, 5.910), 10317: (1.854, 0.743, 5.968),
          10698: (1.761, 0.770, 6.198), 11119: (1.609, 0.782, 6.102), 11458: (1.525, 0.770, 5.967), 11837: (1.393, 0.767, 5.890), 12218: (1.280, 0.785, 6.098),
          12598: (1.191, 0.779, 5.737), 12980: (1.117, 0.784, 5.73)}
# Share of the light in the debris and centre apertures that is the ring's, scattered inward (percent; table A.1 and A.2)
ROSU_SCATTER = {"B": {8329: (10.6, 11.0), 8717: (11.2, 11.9), 9480: (11.7, 11.8), 9974: (12.0, 12.1), 10317: (12.1, 12.6), 10698: (12.0, 12.0), 11119: (11.9, 11.7),
                      11458: (12.4, 12.0), 11837: (12.5, 11.6), 12218: (12.3, 11.3), 12598: (12.3, 11.6), 12980: (12.6, 11.8)},
                "R": {8329: (12.5, 9.6), 8717: (12.6, 9.8), 9480: (12.9, 9.6), 9974: (13.2, 9.7), 10317: (13.3, 9.9), 10698: (13.4, 9.6), 11119: (13.2, 9.4),
                      11458: (13.8, 9.7), 11837: (14.0, 9.7), 12218: (13.9, 9.2), 12598: (14.2, 9.7), 12980: (14.1, 9.6)}}
# Larsson et al. 2019 (arXiv:1910.09582) worked out from spectra how differently the three cameras see the same source, and
# corrected their fluxes for it. Their fluxes are totals over a filter, ours are per Angstrom; dividing their published
# fluxes (tables 5 and 6) by our raw ones, visit by visit, gives the same corrections in our units:
# (camera, band): factor that turns one of our raw fluxes into what WFC3/UVIS would have measured.
LARSSON_TO_UVIS = {"ring": {("WFPC2", "R"): 0.891, ("HRC", "R"): 0.951, ("WFPC2", "B"): 1.152, ("HRC", "B"): 1.052},
                   "debris": {("WFPC2", "R"): 0.867, ("HRC", "R"): 0.954, ("WFPC2", "B"): 1.073, ("HRC", "B"): 1.198}}
LARSSON_EXPANSION = (680.0, 50.0)                             # km/s, ring after day 7,700
PANAGIA_RING_CM = 6.23e17                                    # Panagia et al. 2003: the ring's true radius, from the light echo
E_BV, R_V = 0.19, 3.1                                         # France et al. 2011; Milky Way curve of Cardelli et al. 1989
TI44_LIFETIME_YR = 85.0                                       # mean lifetime of titanium-44 (half-life 59 years)

# Ravi et al. 2024 (arXiv:2403.07990), table 1: X-ray fluxes of the whole remnant, absorbed, 1e-13 erg/s/cm^2.
# day: (0.5-2 keV, its error, 3-8 keV, its error); 90% ranges averaged. None: not measured.
RAVI = {
    5036: (2.76, 0.05, 0.74, 0.07), 5175: (3.04, 0.10, 1.04, 0.24), 5406: (4.20, 0.09, 0.96, 0.13), 5560: (5.20, 0.10, 1.16, 0.18),
    5789: (7.37, 0.11, 1.30, 0.13), 5978: (9.42, 0.13, 1.57, 0.17), 6157: (11.57, 0.12, 1.88, 0.24), 6359: (14.78, 0.16, 1.99, 0.17),
    6530: (17.68, 0.19, 2.07, 0.19), 6713: (21.93, 0.25, 2.67, 0.36), 6913: (26.87, 0.20, 3.25, 0.24), 7094: (31.91, 0.17, 3.54, 0.21),
    7270: (38.25, 0.30, 4.02, 0.29), 7445: (43.02, 0.45, 3.66, 0.29), 7624: (47.22, 0.80, 4.09, 0.84), 7799: (52.39, 1.56, 5.02, 0.49),
    8000: (57.20, 2.04, 5.40, 0.59), 8169: (63.47, 1.87, 6.49, 1.04), 8433: (65.16, 1.99, 6.64, 0.55), 8617: (67.76, 2.22, 6.91, 0.92),
    8796: (70.97, 1.29, 8.16, 0.36), 8975: (74.36, 1.53, 8.16, 0.38), 9165: (81.48, 1.75, 8.97, 0.70), 9523: (78.73, 1.52, 10.24, 0.45),
    9713: (82.56, 1.35, 11.50, 0.33), 9885: (80.42, 1.33, 12.07, 0.34), 10071: (83.38, 1.61, 11.83, 0.71), 10246: (82.58, 3.35, None, None),
    10433: (82.52, 1.57, 12.72, 0.36), 10626: (83.03, 3.49, None, None), 10805: (85.20, 1.82, 14.52, 0.70), 10979: (82.01, 3.55, None, None),
    11168: (78.30, 2.40, 14.18, 0.61), 11351: (74.79, 0.91, 15.27, 0.24), 11527: (75.58, 2.28, 14.95, 0.55), 11716: (74.68, 3.69, None, None),
    11849: (72.43, 2.33, 16.55, 0.62), 12087: (71.70, 3.15, None, None), 12255: (70.68, 1.82, 17.92, 0.51), 12440: (69.26, 4.11, None, None),
    12666: (69.51, 1.82, 16.86, 0.53), 12995: (69.44, 1.99, 17.74, 0.55), 13197: (66.16, 5.12, None, None)}

# The answers to compare with. (value, error); velocities in km/s, distances in kpc, days since the explosion, light in erg/s.
ANSWERS = dict(
    distance_eclipsing_binaries=(49.59, 0.55),                # Pietrzynski et al. 2019: 0.09 statistical, 0.54 systematic
    distance_cepheids=(50.0, 1.5),                            # our own project B4: modulus 18.495 +- 0.067
    distance_panagia=(51.4, 1.2),                             # Panagia 1999, 2003 (astro-ph/0309416), from the same ring
    distance_gould_below=47.0,                                # Gould & Uza 1998: an upper limit, from the same ring
    ring_radius_panagia_mas=808.0,                            # Panagia et al. 1991, the radius behind the 51.4 kpc
    ring_peak_day=(8000, 8200),                               # Fransson et al. 2015; Rosu et al. 2024
    ring_speed=LARSSON_EXPANSION,                             # Larsson et al. 2019, days 7,700-11,500
    spots=26, spots_peak_day=7800,                            # Tegkelidis et al. 2024 (arXiv:2410.00625)
    debris_level_from_day=11000,                              # Rosu et al. 2024
    debris_west_brighter_from_day=7000,                       # Larsson et al. 2019
    xray_ring_speed=(1830.0, 40.0),                           # Ravi et al. 2024, after day 6,200, 0.5-8 keV
    argon2_speed=(-260.6, 0.4), argon2_light=3.3e32,          # Larsson et al. 2025 (arXiv:2508.03395), narrow component; relative to the ring
    argon6_speed=(-252.3, 1.8), argon6_light=4.2e30,
    kick=(510.0, 55.0),                                       # Larsson et al. 2025
    kick_2024=(416.0, 206.0),                                 # Fransson et al. 2024
    kick_from_debris=(472.0, 126.0),                          # Tegkelidis et al. 2025 (arXiv:2511.07394)
)
