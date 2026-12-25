"""Project configuration for Q18, galaxies growing up: paths, data sources, choices.

Q18 measures the sizes and shapes of galaxies itself, in JWST and Hubble images of one field,
the Extended Groth Strip, and asks how fast galaxies grew, when discs settled and when bars
appeared. It uses:

* the CEERS NIRCam mosaics in six filters, in the uniform 40-mas reduction of the DAWN JWST
  Archive (DJA, grizli v7.4), and DJA's catalogue measured on them: redshifts, stellar
  masses and rest-frame colours (this is the master list);
* DJA's redshifts from public NIRSpec spectra;
* Hubble's CANDELS mosaics of the same field (F160W, F814W, F606W), read galaxy by galaxy
  with HTTP byte ranges, and the 3D-HST v4.1.5 catalogue made from them;
* the CEERS DR1 catalogue (Cox et al. 2025), for cross-checks only;
* published measurements to check against: the GALFIT fits of van der Wel et al. (2014) on
  CANDELS and of McGrath et al. (2026) on CEERS, and the bar classifications by the Galaxy
  Zoo volunteers (Geron et al. 2025); more in ``literature/``.

Every download has a fixed address (GitHub files: a fixed commit) and is recorded in
``data/manifest.json`` with its size and SHA-256.
"""

from __future__ import annotations

import os
from pathlib import Path

# One BLAS/OpenMP thread per process: the fits run in a process pool and the machine
# is shared by many sessions.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

PROJECT_DIR = Path(__file__).resolve().parent
ROOT = PROJECT_DIR.parent
DATA_DIR = PROJECT_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
DERIVED_DIR = DATA_DIR / "derived"
LOG_DIR = DATA_DIR / "logs"
FIGURE_DIR = PROJECT_DIR / "figures"
LIT_DIR = PROJECT_DIR / "literature"
MANIFEST_PATH = DATA_DIR / "manifest.json"
RESULTS_PATH = PROJECT_DIR / "results.json"

for _d in (RAW_DIR, DERIVED_DIR, LOG_DIR, FIGURE_DIR, LIT_DIR):
    _d.mkdir(parents=True, exist_ok=True)

#: A plain client name with no personal details.
USER_AGENT = "Mozilla/5.0 (compatible; astro-atlas-client/1.0; galaxies-grow-up)"

# --- CEERS mosaics (DAWN JWST Archive, grizli v7.4) ----------------------------------------
DJA_BASE = "https://s3.amazonaws.com/grizli-v2/JwstMosaics/v7"
#: Filters used, bluest first. F410M and the partial-coverage bands are left out.
CEERS_BANDS = ("F115W", "F150W", "F200W", "F277W", "F356W", "F444W")


def ceers_mosaic_url(band: str) -> str:
    return f"{DJA_BASE}/ceers-full-grizli-v7.4-{band.lower()}-clear_drc_sci.fits.gz"


# --- Catalogues ------------------------------------------------------------------------------
GZ_CEERS = "https://raw.githubusercontent.com/tobiasgeron/gz_ceers_bar_fractions/de1ac09afb07d51810457fedb1f8e10f7c29fc18"
MAST_3DHST = "https://archive.stsci.edu/missions/hlsp/3d-hst"
CATALOG_URLS = {
    # 3D-HST v4.1.5 master catalogue, all five CANDELS fields (Momcheva et al. 2016)
    "3dhst/3dhst.v4.1.5.master.fits.gz": f"{MAST_3DHST}/RELEASE_V4.1.5/3dhst.v4.1.5.master.fits.gz",
    # CEERS DR1 photometry, photometric redshifts and masses (Cox et al. 2025)
    "ceers/ceers_cat_v1.0.fits.gz":
        "https://web.corral.tacc.utexas.edu/ceersdata/DR1/Catalog/ceers_cat_v1.0.fits.gz",
    # DAWN JWST Archive: redshifts from all public NIRSpec spectra (Heintz et al. 2024;
    # de Graaff et al. 2024; Valentino et al. 2025), version of 2026-02-23
    "dja/dja_msaexp_emission_lines_v4.5.csv.gz":
        "https://s3.amazonaws.com/msaexp-nirspec/extractions/dja_msaexp_emission_lines_v4.5.csv.gz",
    # DAWN JWST Archive: photometry, EAZY redshifts, rest-frame colours and masses measured
    # on the same CEERS mosaics (Valentino et al. 2023)
    "dja/ceers-full-grizli-v7.4-fix.photoz.tar.gz": f"{DJA_BASE}/ceers-full-grizli-v7.4-fix.photoz.tar.gz",
    # GALFIT on Hubble images of all five CANDELS fields, 3D-HST IDs (van der Wel et al. 2014)
    "vdw/allfields.tar": "https://users.ugent.be/~avdrwel/data/allfields.tar",
    "vdw/README_3dhst.txt": "https://users.ugent.be/~avdrwel/data/README_3dhst.txt",
    # GALFIT on CEERS (McGrath et al. 2026)
    "ceers_galfit/ceers_v3.0_galfit.fits":
        "https://github.com/ejmcgrath/ceers-galfit/raw/7c3f86e929f63048a97e673c3439a37e1a2f5f94/ceers_v3.0_galfit.fits",
    # Galaxy Zoo CEERS bar classifications and fractions (Geron et al. 2025)
    "gz_ceers/geron25_sample.csv":
        f"{GZ_CEERS}/geron25_sample.csv",
    "gz_ceers/geron25_bar_fractions.csv":
        f"{GZ_CEERS}/geron25_bar_fractions.csv",
    "gz_ceers/README.md":
        f"{GZ_CEERS}/README.md",
}

RANDOM_SEED = 20261224
