"""Project configuration: paths, the Sun's place in the Galaxy, data sources and
every selection number.

K5 weighs the Milky Way's dark halo four ways:

1. **The rotation curve** to ~25 kpc, from the motions of red giants (Jeans
   equation), on top of H2's 21-cm curve inside the Sun's orbit.
2. **The escape speed**: the fastest halo stars still bound near the Sun.
3. **Distant tracers**: globular clusters and satellite galaxies with Gaia
   proper motions.
4. **The local density**: the up-and-down motions of disc stars measure the
   total density near the Sun; subtracting stars and gas leaves the dark matter.

Then one halo model has to fit them all. Published values live in
``literature.py`` and are used only to grade results, never as inputs.
"""

from __future__ import annotations

from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent
ATLAS_DIR = PROJECT_DIR.parent
DATA_DIR = PROJECT_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
GAIA_DIR = RAW_DIR / "gaia"
CHUNK_DIR = GAIA_DIR / "chunks"
DERIVED_DIR = DATA_DIR / "derived"
LOG_DIR = DATA_DIR / "logs"
FIGURE_DIR = PROJECT_DIR / "figures"
LITERATURE_DIR = PROJECT_DIR / "literature"
RESULTS_PATH = DATA_DIR / "results.json"
MANIFEST_PATH = DATA_DIR / "manifest.json"

for _d in (DATA_DIR, RAW_DIR, GAIA_DIR, CHUNK_DIR, DERIVED_DIR, LOG_DIR, FIGURE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

USER_AGENT = "astrophysics-atlas-k5/1.0 (hobby research; python-urllib)"

# --------------------------------------------------------------------------
# The Sun's place in the Galaxy
# --------------------------------------------------------------------------
# astropy's v4.0 Galactocentric defaults, so that every transformation can be
# checked against a standard library in one line (test_physics.py does), and
# so that H3's samples (same constants) can be compared directly. Eilers et al.
# (2019), whose rotation curve we check against, used the same R0.

#: Distance from the Sun to the Galactic Centre, kpc (GRAVITY Collaboration
#: 2018, from S2's orbit; project H1 measured 7.93 +- 0.05 from Keck + NTT/VLT
#: and 8.28 at GRAVITY's precision -- R0 is a systematic we vary).
R0_KPC = 8.122
#: The Sun's height above the midplane, kpc (Bennett & Bovy 2019).
Z_SUN_KPC = 0.0208
#: The Sun's Galactocentric velocity, km/s: towards the Galactic Centre, along
#: rotation, towards the North Galactic Pole (Drimmel & Poggio 2018).
V_SUN_KMS = (12.9, 245.6, 7.78)

#: 1 mas/yr at 1 kpc, in km/s.
K_KMS = 4.740470463533348
#: Newton's constant in kpc (km/s)^2 / Msun (IAU 2015 nominal GM_sun, IAU pc).
G_KPC = 4.300917270036279e-06

# --------------------------------------------------------------------------
# Gaia DR3 access (ESA archive, synchronous TAP, one sky patch at a time)
# --------------------------------------------------------------------------

GAIA_SYNC_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
#: source_id // 2**35 is the star's HEALPix level-12 pixel (nested), so a range
#: of source_ids is a patch of sky. Level 1 = 48 patches; a patch whose query
#: times out is split into four, down to HEALPIX_MAX_LEVEL.
HEALPIX_BASE_LEVEL = 1
HEALPIX_MAX_LEVEL = 5
