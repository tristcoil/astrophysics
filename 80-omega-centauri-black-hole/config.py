"""Project configuration: paths, every data source, constants and analysis choices.

I13 asks whether the seven fast stars in the core of omega Centauri found by
Haeberle et al. (2024, Nature 631, 285) betray an intermediate-mass black hole,
and whether anything else could hold them in. The project combines

* oMEGACat II (Haeberle et al. 2024, ApJ 970, 192): HST positions, proper
  motions and photometry of 1.4 million stars, from Zenodo;
* oMEGACat VI (Haeberle et al. 2025, ApJ 983, 95): the same catalogue joined
  with MUSE line-of-sight velocities (Nitschai et al. 2023) and the team's own
  quality selections, also from Zenodo;
* central cut-outs of the oMEGACat II stacked HST images, read by HTTP range;
* published numbers we check against, taken from the papers' arXiv sources.

Every download is pinned to a URL and recorded with its size and SHA-256 in
``data/manifest.json``.
"""

from __future__ import annotations

import math
import os
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJECT_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
EXTRACT_DIR = DATA_DIR / "extracted"
DERIVED_DIR = DATA_DIR / "derived"
CACHE_DIR = DATA_DIR / "cache"
FIGURE_DIR = PROJECT_DIR / "figures"
LITERATURE_DIR = PROJECT_DIR / "literature"
MANIFEST_PATH = DATA_DIR / "manifest.json"
RESULTS_PATH = DATA_DIR / "results.json"
ROOT = PROJECT_DIR.parent
#: I1 (32-m-sigma-relation): its M-sigma fits and the Kormendy & Ho (2013) table, for fig. 13
MSIGMA_RESULTS = ROOT / "32-m-sigma-relation" / "data" / "results.json"
MSIGMA_KH13_CSV = ROOT / "32-m-sigma-relation" / "data" / "cache" / "kh13.csv"

for _d in (DATA_DIR, RAW_DIR, EXTRACT_DIR, DERIVED_DIR, CACHE_DIR, FIGURE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

#: A plain client name: some archives refuse a missing or browser-like UA.
USER_AGENT = "astro-atlas-client/1.0 (omega-centauri-black-hole)"

# Numerical libraries: one thread each unless a module asks for more. Pools of
# workers that each start 16 OpenBLAS threads overload this shared machine.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
#: Threads for our numba kernels (the Kepler grid).
N_THREADS = int(os.environ.get("I13_THREADS", "8"))


def zenodo(record: int, name: str) -> str:
    return f"https://zenodo.org/records/{record}/files/{name}?download=1"


def arxiv(ident: str) -> str:
    return f"https://arxiv.org/e-print/{ident}"


OMEGACAT2 = 11104046   # Zenodo record of oMEGACat II
OMEGACAT6 = 14978551   # Zenodo record of oMEGACat VI
GITHUB_BH25 = ("https://raw.githubusercontent.com/dadams42/OCenKinematics/"
               "HEAD/Stellar%20kinematic%20data/Anderson%20Center/")

# --- Downloads -------------------------------------------------------------------
#
# Each entry: local path under data/raw, URL, a provenance note and a group.
# ``python fetch_data.py --group core`` fetches one group only.

DOWNLOADS: list[dict] = [
    # oMEGACat II: astrometry (positions, proper motions, fit diagnostics)
    dict(path="omegacat2/astrometry.fits", url=zenodo(OMEGACAT2, "astrometry.fits"),
         group="core",
         note="oMEGACat II astrometric catalogue: 1,482,835 rows, 1,395,781 with proper motions"),
    # photometry in the two filters Haeberle et al. (2024) used for the fast stars' CMD
    dict(path="omegacat2/F606W_photometry.fits", url=zenodo(OMEGACAT2, "F606W_photometry.fits"),
         group="core", note="oMEGACat II WFC3/UVIS F606W photometry (row-matched to astrometry)"),
    dict(path="omegacat2/F814W_photometry.fits", url=zenodo(OMEGACAT2, "F814W_photometry.fits"),
         group="core", note="oMEGACat II WFC3/UVIS F814W photometry (row-matched to astrometry)"),
    dict(path="omegacat2/rotation_profile.dat", url=zenodo(OMEGACAT2, "rotation_profile.dat"),
         group="core", note="oMEGACat II plane-of-sky rotation profile"),
    # oMEGACat VI: the catalogue joined with MUSE velocities, the team's selections
    dict(path="omegacat6/catalog_and_selections.fits",
         url=zenodo(OMEGACAT6, "catalog_and_selections.fits"), group="core",
         note="oMEGACat VI: corrected proper motions, MUSE v_LOS, F625W/F814W and the "
              "high-quality selection flags used for the published profiles"),
    dict(path="omegacat6/proper_motion_dispersion_log_bins.fits",
         url=zenodo(OMEGACAT6, "proper_motion_dispersion_log_bins.fits"), group="core",
         note="oMEGACat VI proper-motion dispersion profile (logarithmic bins)"),
    dict(path="omegacat6/los_profile.fits", url=zenodo(OMEGACAT6, "los_profile.fits"),
         group="core", note="oMEGACat VI line-of-sight dispersion and rotation profile"),
    # Literature, as published: the papers' own sources
    dict(path="arxiv/2405.06015v2.tar.gz", url=arxiv("2405.06015v2"), group="literature",
         note="Haeberle et al. 2024 (Nature 631, 285), arXiv v2 source incl. Extended Data Table 1"),
    dict(path="arxiv/2612.05975v1.tar.gz", url=arxiv("2612.05975v1"), group="literature",
         note="Henault-Brunet, Hayduk & Thompson 2026, Keplerian orbits of the fast stars"),
    dict(path="arxiv/2408.00939v6.tar.gz", url=arxiv("2408.00939v6"), group="literature",
         note="Banares-Hernandez et al. 2025 (A&A 693, A104), Jeans + pulsar timing"),
    dict(path="arxiv/2503.04903v2.tar.gz", url=arxiv("2503.04903v2"), group="literature",
         note="Haeberle et al. 2025 (oMEGACat VI), 3D kinematics and kinematic distance"),
    dict(path="arxiv/2404.03722v2.tar.gz", url=arxiv("2404.03722v2"), group="literature",
         note="Haeberle et al. 2024 (ApJ 970, 192), oMEGACat II: catalogue columns and cuts"),
    dict(path="arxiv/0905.0627v2.tar.gz", url=arxiv("0905.0627v2"), group="literature",
         note="Anderson & van der Marel 2010 (ApJ 710, 1032): the AvdM10 centre and older centres"),
    dict(path="arxiv/0905.0638v2.tar.gz", url=arxiv("0905.0638v2"), group="literature",
         note="van der Marel & Anderson 2010 (ApJ 710, 1063): HST proper-motion dispersion "
              "profile and Jeans limits on an IMBH"),
    dict(path="arxiv/1008.2755v2.tar.gz", url=arxiv("1008.2755v2"), group="literature",
         note="Goldsbury et al. 2010 (AJ 140, 1830): ACS centres"),
    dict(path="arxiv/0801.2782v1.tar.gz", url=arxiv("0801.2782v1"), group="literature",
         note="Noyola, Gebhardt & Bergmann 2008 (ApJ 676, 1008)"),
    dict(path="arxiv/1007.4559v1.tar.gz", url=arxiv("1007.4559v1"), group="literature",
         note="Noyola et al. 2010 (ApJ 719, L60): kinematic centre"),
    dict(path="europepmc/PMC11446818.xml",
         url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11446818/fullTextXML",
         group="literature",
         note="Nature Author Correction (doi:10.1038/s41586-024-08017-4): corrected "
              "minimum-mass equation and coordinates"),
    dict(path="baumgardt/parameter.html",
         url="https://people.smp.uq.edu.au/HolgerBaumgardt/globular/parameter.html",
         group="literature", volatile=True,
         note="Baumgardt's globular cluster database (version 4): mass, radii, sigma_0, v_esc"),
    dict(path="bh25/Ocen_p0best.txt", url=GITHUB_BH25 + "Ocen_p0best.txt", group="literature",
         note="Banares-Hernandez et al. 2025: alpha-beta-gamma fit to the light profile "
              "(AvdM10 centre, 5.2 kpc)"),
]

# Central cut-outs of the 20000 x 20000 stacked images (0.04"/pixel, float32,
# the AvdM10 centre at FITS pixel 10000,10000). Rows are read by HTTP range, so
# a cut-out of 2*HALF+1 full rows costs (2*HALF+1) * 80 kB per filter.
STACK_FILTERS = ("F435W", "F625W", "F606W", "F814W")
STACK_HALF = 256          # pixels: +-10.24"
STACK_NAXIS = 20000
STACK_DATA_OFFSET = 2880  # one header block

# --- Physical constants and the cluster ----------------------------------------------

G_PC = 4.300917270e-3     #: G in pc (km/s)^2 / Msun (IAU 2015 nominal values)
AU_PC = 1.0 / 206264.80624709636
KMS_PER_MASYR_KPC = 4.740470463533348  #: v[km/s] = K * mu[mas/yr] * d[kpc]
YR_S = 365.25 * 86400.0
PC_KM = 3.0856775814913673e13

#: Baumgardt & Vasiliev (2021): the distance Haeberle et al. (2024) adopted.
DIST_KPC = 5.43
DIST_ERR_KPC = 0.05
#: oMEGACat VI kinematic distance (PM versus LOS dispersion, r < 100").
DIST_KIN_KPC = 5.494
DIST_KIN_ERR_KPC = 0.061

#: Central escape velocity without an IMBH (Baumgardt et al. 2018 N-body fits;
#: the database lists 62.2 km/s; Haeberle et al. 2024 adopt 62).
VESC_CLUSTER = 62.0

#: The AvdM10 star-count centre (Anderson & van der Marel 2010), J2000/ICRS
#: (tied to 2MASS): 13:26:47.24 -47:28:46.45. The oMEGACat II pixel frame puts
#: it at x = y = 15000 (WFC3/UVIS-sized 40 mas pixels, x to the west).
RA0 = (13 + 26 / 60 + 47.24 / 3600) * 15.0
DEC0 = -(47 + 28 / 60 + 46.45 / 3600)
PIX0 = 15000.0
PIXSCALE = 0.04            # arcsec per pixel in both catalogue and stacks

#: Proper-motion reference epoch of the catalogue (positions are at 2012.0
#: relative to the cluster's bulk motion; the frame is frozen at 2002.5).
EPOCH = 2012.0

# --- Literature centres (offsets are computed from these coordinates) ------------------
# Each: label, RA (deg), Dec (deg), 1-sigma radius (arcsec) or None, source.


def _hms(h, m, s):
    return (h + m / 60 + s / 3600) * 15.0


def _dms(d, m, s):  # d carries the sign
    sgn = -1 if d < 0 or str(d).startswith("-") else 1
    return sgn * (abs(d) + m / 60 + s / 3600)


CENTRES: list[dict] = [
    dict(key="avdm10", label="AvdM10 star counts", ra=RA0, dec=DEC0, err=1.0,
         ref="Anderson & van der Marel 2010, Table 6"),
    dict(key="goldsbury10", label="Goldsbury+10", ra=_hms(13, 26, 47.28), dec=_dms(-47, 28, 46.1),
         err=0.1, ref="Goldsbury et al. 2010, Table 1"),
    dict(key="baumgardt", label="Baumgardt database", ra=201.69699, dec=-47.47947, err=None,
         ref="Baumgardt GC database v4 (parameter.html)"),
    dict(key="noyola10", label="Noyola+10 kinematic", ra=201.69630208, dec=-47.47835389,
         err=None, ref="Noyola et al. 2010, as tabulated by Banares-Hernandez et al. 2025"),
    dict(key="ngb08", label="Noyola+08", ra=_hms(13, 26, 46.04), dec=_dms(-47, 28, 44.8),
         err=None, ref="Noyola, Gebhardt & Bergmann 2008 (as published)"),
    dict(key="ngb08_fixed", label="Noyola+08 (guide-star fixed)", ra=_hms(13, 26, 46.08),
         dec=_dms(-47, 28, 42.9), err=None,
         ref="Anderson & van der Marel 2010, Table 6 (NGB08 corrected for HST guide-star errors)"),
    dict(key="vanleeuwen00", label="van Leeuwen+00", ra=_hms(13, 26, 45.756),
         dec=_dms(-47, 28, 42.78), err=None, ref="Anderson & van der Marel 2010, Table 6"),
    dict(key="harris96", label="Harris 1996", ra=_hms(13, 26, 45.9), dec=_dms(-47, 28, 36.9),
         err=None, ref="Anderson & van der Marel 2010, Table 6"),
    # Positions derived from the fast stars themselves
    dict(key="h24_minmass", label="H24 minimum mass", ra=201.6966908, dec=-47.4795066, err=None,
         ref="Haeberle et al. 2024 Methods, as corrected (Nature 634, E1)"),
    dict(key="h24_minmass_arxiv", label="H24 minimum mass (pre-correction)", ra=201.6967370,
         dec=-47.4795066, err=None, ref="Haeberle et al. 2024 arXiv v2 / original Methods"),
    dict(key="h24_mcmc", label="H24 MCMC", ra=201.6970988, dec=-47.4794533, err=None,
         ref="Haeberle et al. 2024 Methods, as corrected (Nature 634, E1)"),
    dict(key="h24_mcmc_arxiv", label="H24 MCMC (pre-correction)", ra=201.6970128,
         dec=-47.4794533, err=None, ref="Haeberle et al. 2024 arXiv v2 / original Methods"),
    dict(key="hb26", label="HB26 Kepler", ra=_hms(13, 26, 47.245), dec=_dms(-47, 28, 46.01),
         err=None, ref="Henault-Brunet et al. 2026, Table 4 note c"),
]

# --- Fast-star selection (Haeberle et al. 2024, Methods) ------------------------------

#: The published quality cuts for the fast-star search, applied to the
#: *uncorrected* proper motions (as in the paper).
FAST_CUTS = dict(
    nused_min=20,            # at least 20 astrometric measurements
    baseline_min=20.0,       # years (the catalogue rounds; see faststars.py)
    reject_frac_max=0.15,    # (nfound - nused) / nfound < 15 %
    pm_err_max=0.194,        # mas/yr per component (~5 km/s at 5.43 kpc)
    chi2_max=10.0,           # reduced chi^2 of the linear fit, both components
    r_max_arcsec=90.0,       # cuts are met uniformly out to ~90"
)

#: Seven fast stars of Haeberle et al. (2024), Extended Data Table 1 (catalogue IDs).
H24_FAST_IDS = dict(A=532867, B=475236, C=1422379, D=476492, E=509644, F=476467, G=510061)
H24_ROBUST = ("A", "C", "D", "E", "F")

#: MUSE line-of-sight velocities of stars E and F (Haeberle et al. 2024 Methods) and
#: the systemic velocity Henault-Brunet et al. (2026) subtract (Baumgardt database).
VLOS_SYS = 232.78
VLOS_SYS_ERR = 0.21

# --- Kepler (orbit) posterior: the priors of Henault-Brunet et al. (2026) --------------

KEPLER = dict(
    p_min_yr=10.0, p_max_yr=5.0e5, e_max=0.99,
    mass_min=100.0, mass_max=1.0e5,
    sigma_pos_mas=0.5,
    parallax_mas=0.1842, parallax_err_mas=0.0017,
    vsel=62.0,               # selection: plane-of-sky speed > 62 km/s
)

SEED = 20261210
