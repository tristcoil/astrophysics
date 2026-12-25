"""Project configuration for B7, reading starlight: paths, data sources, every choice.

B7 asks what can be read directly from real SDSS spectra: a star's temperature and
composition, a galaxy's or quasar's redshift, what lights up a galaxy's gas, and how
old its stars are. It uses, all from SDSS Data Release 17 and all free:

* MaStar, the MaNGA Stellar Library (Yan et al. 2019; Abdurro'uf et al. 2022):
  10,252 combined star spectra on one resolution curve, with stellar parameters;
* eight whole spectroscopic plates of the Legacy survey, 640 fibres each, drawn at
  random: every spectrum on them is read blind and compared with SDSS's pipeline;
* the SEGUE Stellar Parameter Pipeline tables (sppParams, sppLines) and the MPA-JHU
  galaxy tables (galSpecLine, Info, Indx, Extra) from SkyServer;
* quasar spectra from BOSS/eBOSS, the sample project I3 (34-quasars) stacked.

Every download is pinned to a URL and recorded in ``data/manifest.json``.
"""

from __future__ import annotations

import os
from pathlib import Path

# One BLAS/OpenMP thread per process: the machine is shared by many sessions.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

PROJECT_DIR = Path(__file__).resolve().parent
ROOT = PROJECT_DIR.parent
DATA_DIR = PROJECT_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
DERIVED_DIR = DATA_DIR / "derived"
CACHE_DIR = DATA_DIR / "cache"
FIGURE_DIR = PROJECT_DIR / "figures"
MANIFEST_PATH = DATA_DIR / "manifest.json"
RESULTS_PATH = PROJECT_DIR / "results.json"

for _d in (DATA_DIR, RAW_DIR, DERIVED_DIR, CACHE_DIR, FIGURE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

USER_AGENT = "Mozilla/5.0 (compatible; astro-atlas-client/1.0; reading-starlight)"

SAS = "https://data.sdss.org/sas/dr17"
SKYSERVER = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"

# --- MaStar (SDSS-IV MaNGA Stellar Library, DR17) ------------------------------------------
MASTAR_BASE = f"{SAS}/manga/spectro/mastar/v3_1_1/v1_7_7"
#: Combined spectra, one per star, all brought to one line-spread function per wavelength.
#: SDSS offers four versions: the 60th, 75th, 90th and 99.5th percentile resolution curves
#: (5,106, 10,252, 18,593 and 23,893 stars; 0.5, 1.0, 1.8 and 2.3 GB). A sharper curve
#: keeps fewer stars. The 75% file is the compromise used here.
MASTAR_SPECTRA = "mastar-combspec-v3_1_1-v1_7_7-lsfpercent75.0.fits.gz"
MASTAR_SPECTRA_SHA1 = "e5a453943c41c9acf233c8172c5081bde789085a"
MASTAR_PARAMS = "vac/parameters/v2/mastar-goodstars-v3_1_1-v1_7_7-params-v2.fits"
MASTAR_PARAMS_SHA1 = "969aa44afaba9f9500b8c7e1bd6c21200df69fe1"
MASTAR_N_STARS = 10_252
MASTAR_N_PIX = 4563

# --- Legacy plates -------------------------------------------------------------------------
PLATE_BASE = f"{SAS}/sdss/spectro/redux/26"
#: Eight plates drawn with numpy's default_rng(1925) (the year of Payne's thesis) from
#: the 1,284 primary Legacy plates of "good" quality in DR17's PlateX, ordered by plate
#: and MJD. The draw is repeated and checked by ``fetch_data.py``.
PLATE_SEED = 1925
N_PLATES = 8
PLATES = ((502, 51957), (730, 52466), (841, 52375), (954, 52405), (1207, 52672),
          (1739, 53050), (1998, 53433), (2954, 54561))

# --- SkyServer catalogues ------------------------------------------------------------------
#: DR8+ specObjID = plate x 2^50 + ..., so a plate range is a contiguous index range.
SPECOBJ_PLATE_UNIT = 2**50
#: MPA-JHU tables: chunks of 100 plates (~55,000 spectra) per query.
GALSPEC_PLATE_EDGES = tuple(range(200, 3101, 100))
#: SSPP tables: chunks of 100 plates.
SSPP_PLATE_EDGES = tuple(range(200, 3601, 100))
#: Main Galaxy Sample photometry: strips of right ascension.
RA_EDGES = tuple(range(0, 361, 15))
#: legacy_target1 bits of the Main Galaxy Sample (GALAXY, GALAXY_BIG, GALAXY_BRIGHT_CORE).
MGS_TARGET_BITS = 64 | 128 | 256
SSPP_MIN_SNR = 20.0

# --- Quasars -------------------------------------------------------------------------------
#: The 4,446 BOSS/eBOSS quasars that project I3 (34-quasars) drew for its composite: up to 100
#: in each of 46 equal steps of log(1 + z) over 0.06 < z < 4.6, median S/N > 4 per pixel, broad
#: absorption unlikely. The list itself is committed (samples/quasars.csv), so B7 does not need
#: the 1.4 GB catalogue (Wu & Shen 2022) it was drawn from.
QUASAR_LIST = PROJECT_DIR / "samples" / "quasars.csv"
QUASAR_SPEC_URL = (f"{SAS.replace('dr17', 'dr16')}/eboss/spectro/redux/v5_13_0/spectra/lite/"
                   "{plate:04d}/spec-{plate:04d}-{mjd}-{fiber:04d}.fits")
#: Where I3 keeps the same files: hard-linked from there when present.
I3_SPECTRA = ROOT / "34-quasars" / "data" / "spectra"

#: Composite quasar spectrum: Vanden Berk et al. (2001, AJ 122, 549), Table 1.
COMPOSITE_URL = "https://arxiv.org/e-print/astro-ph/0105231"

# --- Stellar populations ---------------------------------------------------------------------
#: MIST v1.2 isochrones (Choi et al. 2016, ApJ 823, 102; rotating) with SDSS magnitudes: one
#: 81 MB archive, of which we keep four compositions.
MIST_URL = "https://mist.science/data/tarballs_v1.2/MIST_v1.2_vvcrit0.4_SDSSugriz.txz"
MIST_FEH = {-1.0: "m1.00", -0.5: "m0.50", 0.0: "p0.00", 0.25: "p0.25"}
#: SDSS g filter curve (Doi et al. 2010 average), from the SVO Filter Profile Service.
G_FILTER_URL = "http://svo2.cab.inta-csic.es/theory/fps/getdata.php?format=ascii&id=SLOAN/SDSS.g"

# --- Spectral types from the literature ---------------------------------------------------------
#: SIMBAD, for the published types of MaStar's hot stars: the main site, then its mirrors (the
#: Strasbourg site was offline in December 2026; IDIA's mirror holds data up to 2026-10-14).
SIMBAD_TAP = ("https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.idia.ac.za/simbad/sim-tap/sync",
              "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync")
#: VizieR and two of its mirrors (Strasbourg again last seen offline in December 2026).
VIZIER = ("https://vizier.cds.unistra.fr", "https://vizier.cfa.harvard.edu", "https://vizier.idia.ac.za")
#: The DR16 quasar catalogue (Lyke et al. 2020, ApJS 250, 8): redshifts checked by eye or measured
#: again, so an opinion on our quasars that is independent of SDSS's pipeline and of ours.
DR16Q_TABLE = "VII/289/dr16q"
#: Catalogue temperature above which a star is worth looking up.
HOT_STAR_TEFF = 14_000.0
