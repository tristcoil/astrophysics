"""Project configuration: paths, physical constants, every download and every tunable choice.

J7 asks whether the Milky Way and Andromeda (M31) will merge. It has three parts:

* the timing argument (Kahn & Woltjer 1959): a radial Kepler orbit that starts at the Big Bang
  weighs the Local Group from M31's distance and approach speed;
* a Monte Carlo of the future: every measured input (distances, line-of-sight velocities,
  proper motions, halo masses) is sampled from its uncertainty and the Milky Way, M31, M33 and
  the Large Magellanic Cloud are integrated for 10 Gyr with dynamical friction. This is a
  **simulation** (ground rule 1) whose initial conditions all come from measurements;
* our own measurement of M31's and M33's sideways motion from Gaia DR4 (released 2026-12-02).

Every download is pinned to a URL and recorded with its SHA-256 in ``data/manifest.json``.
"""

from __future__ import annotations

import os
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJECT_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
EXTRACT_DIR = DATA_DIR / "extracted"
DERIVED_DIR = DATA_DIR / "derived"
CACHE_DIR = DATA_DIR / "cache"
FIGURE_DIR = PROJECT_DIR / "figures"
MANIFEST_PATH = DATA_DIR / "manifest.json"
RESULTS_PATH = DATA_DIR / "results.json"

for _d in (DATA_DIR, RAW_DIR, EXTRACT_DIR, DERIVED_DIR, CACHE_DIR, FIGURE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

#: A plain client name: some archives refuse a missing or browser-like UA.
USER_AGENT = "astro-atlas-client/1.0 (andromeda-collision)"

#: Other atlas projects whose results we read when they exist (never required).
D3_RESULTS = PROJECT_DIR.parent / "09-planck-cmb" / "data" / "results.json"
H2_RESULTS = PROJECT_DIR.parent / "18-milky-way-rotation" / "data" / "results.json"

# Threads for numba's parallel loops. Other atlas sessions share this machine.
N_THREADS = int(os.environ.get("J7_THREADS", "8"))

# --- Physical constants and units ---------------------------------------------------
#
# The orbit code works in kpc, km/s and 1e10 Msun, so its time unit is 1 kpc / (km/s).

KPC_KM = 3.0856775814913673e16          # km in a kpc (IAU 2012)
JULIAN_YEAR_S = 365.25 * 86400.0
#: One kpc/(km/s) in Gyr: 0.977792 Gyr. Sawala et al.'s code calls this unit "Gyr".
CODE_TIME_GYR = KPC_KM / JULIAN_YEAR_S / 1e9
#: G in kpc (km/s)^2 / (1e10 Msun), from the IAU nominal GM_sun = 1.3271244e20 m^3 s^-2.
G_TRUE = 1.3271244e20 * 1e-9 / KPC_KM * 1e10
#: The rounded value used by Sawala et al. (2025) (Gadget's 43007.1, truncated).
G_SAWALA = 43007.0
#: G in kpc^3 / (Msun Gyr^2), for the timing argument.
G_KPC_GYR = G_TRUE / 1e10 / CODE_TIME_GYR**2
MAS_YR_TO_KMS_PER_KPC = 4.740470463533348   # 1 mas/yr at 1 kpc in km/s

# Planck 2018 cosmology as in colossus' 'planck18' (used by Sawala et al. for r200c).
H0_PLANCK18 = 67.66      # km/s/Mpc
OMEGA_M_PLANCK18 = 0.3111
OMEGA_L_PLANCK18 = 1.0 - OMEGA_M_PLANCK18
#: Critical density today in 1e10 Msun / kpc^3, with the code's G.
def rho_crit(h0: float = H0_PLANCK18, g: float = G_TRUE) -> float:
    import math
    hk = h0 / 1000.0                      # km/s/kpc
    return 3.0 * hk * hk / (8.0 * math.pi * g)

# --- The Galactocentric frame -------------------------------------------------------
#
# Astropy's 'v4.0' defaults, as used by Sawala et al. (2025) and Wu et al. (2026):
# Reid & Brunthaler (2004) for the direction of Sgr A*, GRAVITY (2018) for its distance,
# Drimmel & Poggio (2018) / GRAVITY / Reid for the Sun's velocity, Bennett & Bovy (2019) z_sun.
GALCEN = dict(ra_deg=266.4051, dec_deg=-28.936175, distance_kpc=8.122,
              v_sun_kms=(12.9, 245.6, 7.78), z_sun_kpc=0.0208, roll_deg=0.0)
#: Astropy's fixed roll that puts the Galactic north pole in the x-z plane.
GALCEN_ROLL0_DEG = 58.5986320306

# --- Downloads -----------------------------------------------------------------------
#
# Each entry: path under data/raw, URL, a provenance note, a group and, where we know it, the
# SHA-256 the file must have (a changed file is refused rather than silently used):
#   core        needed for the Monte Carlo and the timing argument
#   answer_key  Sawala et al.'s own code and per-sample outputs, to check our code against
#   papers      arXiv sources (LaTeX) of every paper an input value is taken from, so that
#               literature.py can find each number in its paper's own text. arXiv serves a
#               gzipped tar, a gzipped single .tex or a PDF; fetch_data.py tells them apart.
#   gaia        the inputs of our own Gaia DR4 proper-motion measurement (gaia_dr4.py
#               fetches the Gaia rows themselves)

SAWALA_COMMIT = "e04820ec366c57a9f03ac3af14bcf62b5467eb2e"
CADC_NEARBY = "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/files/vault/PANDAS/NearbyGals/"


def arxiv(eprint: str) -> str:
    return f"https://arxiv.org/e-print/{eprint}"


#: arXiv sources: key -> (eprint incl. version, short description). Versions are pinned so
#: a later revision cannot silently change the text we check numbers against.
PAPERS: dict[str, tuple[str, str]] = {
    # the Monte Carlo of the future
    "sawala2025": ("2408.00064v1", "Sawala et al. 2025, Nat. Astron. 9, 1206: No certainty of a MW-M31 collision"),
    "wu2026": ("2603.22863v1", "Wu et al. 2026, ApJL: The fate of the MW-Andromeda system, to merge or not?"),
    "wu2026dr4": ("2612.10982v2", "Wu, Huang & Zhang 2026 (preprint): PMs of M31 and M33 from Gaia DR4"),
    "wu2025b": ("2508.01127v2", "Wu et al. 2025, A&A 701, A265: M31/M33 PMs from supergiants in Gaia DR3"),
    "jimenezarranz2026": ("2612.04025v1", "Gaia Collaboration, Jimenez-Arranz et al. 2026: DR4, Magellanic Clouds to M31 and M33"),
    "zhou2026": ("2610.38490v2", "Zhou et al. 2026, ApJ 1012, 247: Hubble expansion and the MW-M31 merger"),
    "vdm2012a": ("1205.6864v1", "van der Marel et al. 2012a, ApJ 753, 8: M31 velocity vector II, radial orbit and LG mass"),
    "vdm2012b": ("1205.6865v1", "van der Marel et al. 2012b, ApJ 753, 9: M31 velocity vector III, future orbits"),
    "sohn2012": ("1205.6863v1", "Sohn et al. 2012, ApJ 753, 7: M31 velocity vector I, HST proper motions"),
    "vdm2019": ("1805.04079v2", "van der Marel et al. 2019, ApJ 872, 24: first Gaia dynamics of the Andromeda system"),
    "salomon2021": ("2012.09204v2", "Salomon et al. 2021, MNRAS 507, 2592: PM of Andromeda from Gaia EDR3"),
    "rusterucci2024": ("2410.18180v1", "Rusterucci et al. 2024, A&A 692, A30: M31/M33 PMs with Gaia DR3"),
    "kallivayalil2013": ("1301.0832v1", "Kallivayalil et al. 2013, ApJ 764, 161: third-epoch Magellanic Cloud PMs"),
    "li2021": ("2107.08029v3", "Li et al. 2021, ApJ 920, 84: sub-2% distance to M31 from HST Cepheids"),
    "ou2023": ("2302.02901v1", "Ou et al. 2023, AJ 165, 137: distance to M33 from Mira variables"),
    "breuval2023": ("2304.00037v1", "Breuval et al. 2023, ApJ 951, 118: 1.3% distance to M33 from HST Cepheids"),
    "pietrzynski2019": ("1903.08096v1", "Pietrzynski et al. 2019, Nature 567, 200: LMC distance to 1%"),
    "graczyk2014": ("1311.2340v1", "Graczyk et al. 2014, ApJ 780, 59: SMC distance"),
    "watkins2013": ("1211.2638v1", "Watkins et al. 2013, MNRAS 430, 971: orbital properties of M31 satellites"),
    "mcconnachie2012": ("1204.1562v2", "McConnachie 2012, AJ 144, 4: properties of Local Group dwarf galaxies"),
    "brunthaler2005": ("astro-ph/0503058v1", "Brunthaler et al. 2005, Science 307, 1440: M33 geometric distance and PM"),
    "jethwa2016": ("1603.04420v1", "Jethwa et al. 2016, MNRAS 461, 2212: Coulomb logarithm calibration"),
    "zentner2003": ("astro-ph/0304292v3", "Zentner & Bullock 2003, ApJ 598, 49: NFW velocity dispersion fit"),
    # the timing argument
    "liwhite2008": ("0710.3740v2", "Li & White 2008, MNRAS 384, 1459: masses for the Local Group and the MW"),
    "sawala2023a": ("2210.07250v1", "Sawala et al. 2023, MNRAS 521, 4863: LG mass, no more than the sum of its parts"),
    "sawala2023b": ("2307.13732v2", "Sawala et al. 2023, MNRAS 526, L77: the timeless timing argument"),
    "penarrubia2016": ("1507.03594v2", "Penarrubia et al. 2016, MNRAS 456, L54: timing constraint on the LMC mass"),
    "partridge2013": ("1308.0970v1", "Partridge, Lahav & Hoffman 2013, MNRAS 436, L45: the timing argument with dark energy"),
}

DOWNLOADS: list[dict] = [
    # McConnachie (2012) catalogue, updated January 2021 (the one J6 would use)
    dict(path="mcconnachie/NearbyGalaxies_Jan2021_PUBLIC.fits",
         url=CADC_NEARBY + "NearbyGalaxies_Jan2021_PUBLIC.fits", group="core",
         note="McConnachie (2012) Local Group catalogue, January 2021 update (CADC)"),
    dict(path="mcconnachie/References.dat", url=CADC_NEARBY + "References.dat", group="core",
         note="reference codes of the catalogue"),
    dict(path="mcconnachie/Update.log", url=CADC_NEARBY + "Update.log", group="core",
         note="change log of the catalogue"),
    # Sawala et al. (2025) analysis code, pinned to the commit that made the paper's figures
    dict(path="sawala2025/galaxies.ipynb",
         url=f"https://raw.githubusercontent.com/TillSawala/MW-M31/{SAWALA_COMMIT}/galaxies.ipynb",
         group="answer_key", sha256="991589e9391b9469349ca2010f81da2e872213881c36a4846aa72fecb2263d20",
         note="Sawala et al. (2025) notebook (GitHub TillSawala/MW-M31, GPL-3.0)"),
    dict(path="sawala2025/stats_data.tar.gz",
         url="https://drive.usercontent.google.com/download?id=1RvIS6Ol8TNLssFsG18o1a-MeMDO0ZnOF"
             "&export=download&confirm=t",
         group="answer_key", sha256="21ce1cfff7bd1f2e2a963f43f14e7decd7889c92bcf5ad57df4938f7adfc4886",
         note="Sawala et al.'s per-sample observables and outcomes (Google Drive, linked from the notebook)"),
    # Kahn & Woltjer (1959), the original timing argument (ADS scan)
    dict(path="papers/kahn_woltjer_1959.pdf",
         url="https://articles.adsabs.harvard.edu/pdf/1959ApJ...130..705K", group="papers",
         note="Kahn & Woltjer 1959, ApJ 130, 705: Intergalactic matter and the Galaxy (ADS scan)"),
]
for _key, (_eprint, _note) in PAPERS.items():
    DOWNLOADS.append(dict(path=f"papers/{_key}.src", url=arxiv(_eprint), group="papers",
                          note=f"arXiv:{_eprint} source. {_note}"))

#: CDS Sesame name resolution, as astropy's SkyCoord.from_name does it (Sawala et al. used
#: the names "M31", "M33", "LMC", "SMC"). Saved verbatim; coords.py parses the %J line.
SESAME_NAMES = ("M31", "M33", "LMC", "SMC")
SESAME_URL = "https://cds.unistra.fr/cgi-bin/nph-sesame/-oI/A?{name}"
