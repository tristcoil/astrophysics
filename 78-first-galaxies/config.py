"""Project configuration for J8, the first galaxies with JWST: paths, data sources, choices.

J8 asks how far back JWST's record of galaxies goes, how we know their distances,
and whether there are "too many, too bright" galaxies at z > 10. It uses:

* the JADES Data Release 5 NIRCam photometric catalogues of GOODS-S and GOODS-N
  (Robertson et al. 2026; images by Johnson et al. 2026), 485,510 sources, read
  extension by extension with HTTP byte ranges out of the 6.2 GB and 3.1 GB files;
* cutouts of the DR5 mosaics (uncompressed 38 GB files), also by byte range;
* the JADES DR4 NIRSpec redshift catalogues and spectra (Curtis-Lake et al. 2025;
  Scholtz, Carniani et al. 2025) from MAST;
* NIRSpec spectra from the DAWN JWST Archive (DJA), one uniform reduction of
  every public spectrum, for galaxies outside the JADES fields (MoM-z14, the
  z = 4.9 impostor CEERS-93316) and as a second reduction of the JADES ones;
* filter curves from the SVO Filter Profile Service;
* the Inoue et al. (2014) IGM coefficients;
* published numbers, compiled with their sources in ``literature/``.

Every download is pinned to a URL and recorded in ``data/manifest.json`` with its
size, SHA-256 and the remote file's Last-Modified/ETag.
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
LIT_DIR = PROJECT_DIR / "literature"
MANIFEST_PATH = DATA_DIR / "manifest.json"
RESULTS_PATH = DATA_DIR / "results.json"

for _d in (DATA_DIR, RAW_DIR, DERIVED_DIR, CACHE_DIR, FIGURE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

#: A plain client name. (The UCSC server and MAST accept it; arXiv and Zenodo too.)
USER_AGENT = "Mozilla/5.0 (compatible; astro-atlas-client/1.0; first-galaxies)"

# --- JADES DR5 NIRCam catalogues and mosaics ---------------------------------------------
#
# DR5's permanent home will be MAST (DOI 10.17909/8tdj-8n28); as of Dec 2026 the
# files are still only at the team's temporary location. Its https certificate has
# expired, and the same server answers over plain http, so http is used; every
# file's SHA-256 is recorded so a later fetch from MAST can be compared.

DR5_BASE = "http://slate.ucsc.edu/~brant/jades-dr5"
FIELDS = ("goods-s", "goods-n")


def dr5_catalog_url(field: str) -> str:
    return (f"{DR5_BASE}/{field.upper()}/hlsp/catalogs/"
            f"hlsp_jades_jwst_nircam_{field}_photometry_v5.0_catalog.fits")


def dr5_mosaic_url(field: str, band: str) -> str:
    return (f"{DR5_BASE}/{field.upper()}/hlsp/images/mosaics/"
            f"hlsp_jades_jwst_nircam_{field}_{band.lower()}_v5.0_drz.fits")


#: Catalogue extensions we use (the rest -- non-convolved and locally background-
#: subtracted photometry, MIRI -- are not downloaded):
#: FILTERS (band table, aperture corrections), FLAG (positions, per-band flags,
#: weights, exposure times), SIZE (shapes), CIRC_CONV (circular-aperture fluxes on
#: images convolved to the F444W PSF: the colours), KRON_CONV (Kron fluxes: totals),
#: PHOTOZ (EAZY photometric redshifts, JADES's own).
DR5_EXTENSIONS = ("FILTERS", "FLAG", "SIZE", "CIRC_CONV", "KRON_CONV", "PHOTOZ")

#: NIRCam bands of the dropout analysis (wide + medium), bluest first.
NIRCAM_BANDS = ("F070W", "F090W", "F115W", "F150W", "F162M", "F182M", "F200W", "F210M",
                "F250M", "F277W", "F300M", "F335M", "F356W", "F410M", "F430M", "F444W",
                "F460M", "F480M")
#: HST bands carried in the catalogue (Hubble Legacy Fields), used as extra vetoes.
HST_BANDS = ("F435W", "F606W", "F775W", "F814W", "F850LP", "F105W", "F125W", "F140W",
             "F160W")

# --- Image cutouts ---------------------------------------------------------------------
#: Bands for the dropout "filmstrips" of each galaxy, bluest first.
STAMP_BANDS = ("F090W", "F115W", "F150W", "F200W", "F277W", "F356W", "F444W")
STAMP_SIZE_ARCSEC = 3.0
#: Bands for the deep-field colour composites: blue, green, red channels.
COLOUR_BANDS = {"blue": ("F090W", "F115W"), "green": ("F150W", "F200W"),
                "red": ("F277W", "F356W", "F444W")}

# --- JADES DR4 NIRSpec (MAST) ----------------------------------------------------------
DR4_BASE = "https://archive.stsci.edu/hlsps/jades/dr4"


def dr4_catalog_url(field: str) -> str:
    return (f"{DR4_BASE}/{field}/catalogs/"
            f"hlsp_jades_jwst_nirspec_{field}_clear-prism-gratings-line-fluxes_v1.2_catalog.fits")


def dr4_spectrum_url(field: str, tier: str, nirspec_id: int, disperser: str,
                     kind: str = "x1d") -> str:
    stem = f"{field}-{tier}"
    return (f"{DR4_BASE}/{field}/spectra/{disperser}/{stem}/"
            f"hlsp_jades_jwst_nirspec_{stem}-{int(nirspec_id):08d}_{disperser}_v2.0_{kind}.fits")


# --- DAWN JWST Archive (DJA) -----------------------------------------------------------
DJA_API = "https://grizli-cutout.herokuapp.com"
DJA_SPECTRA = "https://s3.amazonaws.com/msaexp-nirspec/extractions"
#: Search radius around a target position for its NIRSpec spectra, arcsec.
DJA_RADIUS_ARCSEC = 0.5

# --- Filter curves and IGM ---------------------------------------------------------------
SVO_FPS = "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID={id}"
#: Inoue et al. (2014) Lyman-series coefficients (their Table 2) as distributed with
#: eazy-py (identical to the files Inoue made public with the paper).
INOUE_COEFF_URLS = {
    "LAFcoeff.txt": "https://raw.githubusercontent.com/gbrammer/eazy-py/master/eazy/data/LAFcoeff.txt",
    "DLAcoeff.txt": "https://raw.githubusercontent.com/gbrammer/eazy-py/master/eazy/data/DLAcoeff.txt",
}

#: NIRSpec dispersion and resolving-power tables (JDox, pre-launch, uniformly
#: illuminated shutter). Real sources are sharper: Zhou et al. (2026, arXiv:2610.13492)
#: find 1.03-1.63x the pre-launch R, depending on source morphology, so the break
#: fits scale R by a free factor.
NIRSPEC_DISP_URLS = {
    "prism": "https://jwst-docs.stsci.edu/files/216455634/216455648/1/1762452062676/jwst_nirspec_prism_disp.fits",
    "g140m": "https://jwst-docs.stsci.edu/files/216455634/216455646/1/1762452062329/jwst_nirspec_g140m_disp.fits",
    "g235m": "https://jwst-docs.stsci.edu/files/216455634/216455645/1/1762452062162/jwst_nirspec_g235m_disp.fits",
    "g395m": "https://jwst-docs.stsci.edu/files/216455634/216455644/1/1762452061971/jwst_nirspec_g395m_disp.fits",
}

# --- Cosmology ---------------------------------------------------------------------------
#: D3 (09-planck-cmb) fitted its own LCDM to the Planck TT spectrum; J8 converts
#: redshift to time with that fit. Planck 2018 (TT,TE,EE+lowE+lensing+BAO) is the
#: reference everyone else uses.
D3_RESULTS = ROOT / "09-planck-cmb" / "data" / "results.json"
#: Fallback if D3 has not been run: its published numbers (root README, D3 row).
D3_FALLBACK = {"H0": 66.65839714063198, "omegam": 0.32471058009602766,
               "ombh2": 0.022210836834538488, "omch2": 0.12142427668531083,
               "age": 13.825470725496205}
PLANCK18 = {"H0": 67.66, "omegam": 0.3111, "ombh2": 0.02242, "age": 13.787}
T_CMB = 2.7255          # K (Fixsen 2009); D3's own FIRAS fit gives 2.7250
N_EFF = 3.046
M_NU_EV = 0.06          # one massive neutrino, as in Planck's base model

# --- Analysis choices (see README) ------------------------------------------------------
#: Circular aperture used for colours: CIRC1 (r = 0.10") on PSF-convolved images.
COLOUR_APERTURE = "CIRC1"
#: Detection: S/N in at least this many bands redward of the break.
SNR_DETECT = 5.0
#: A band counts as a non-detection (the dropout) if S/N below this.
SNR_VETO = 2.0

RANDOM_SEED = 20261210
