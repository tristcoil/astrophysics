"""Project configuration: paths, every data source, constants and analysis choices.

B9 weighs stars. Two stars that eclipse each other, and whose spectral lines can
both be followed, give their masses and radii from geometry and Newton's laws
alone. The project

* fits two such systems from the raw light curves and velocities: AI Phoenicis
  (a 24.6-day pair of Sun-like stars, one already a subgiant) and CM Draconis
  (a 1.27-day pair of red dwarfs);
* uses the 388 well-measured systems of DEBCat to draw the mass-luminosity and
  mass-radius relations, compares them with stellar models, and turns them into
  main-sequence lifetimes;
* maps the 2.2-2.4 million eclipsing-binary candidates of Gaia DR3 and DR4.

Every download is pinned to a URL and recorded with its size and SHA-256 in
``data/manifest.json``.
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
ROOT = PROJECT_DIR.parent

for _d in (DATA_DIR, RAW_DIR, EXTRACT_DIR, DERIVED_DIR, CACHE_DIR, FIGURE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

#: A plain client name: some archives refuse a missing or browser-like UA.
USER_AGENT = "astro-atlas-client/1.0 (eclipsing-binaries)"

# One BLAS thread per process: this machine runs several projects at once.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
N_WORKERS = int(os.environ.get("B9_WORKERS", "6"))

# --- Constants (SI) ------------------------------------------------------------------
# IAU 2015 Resolution B3 nominal values: "solar masses" here are GM/GM_sun_nominal,
# which is what an orbit measures. G itself is not needed for the masses.
GM_SUN = 1.3271244e20       # m^3 s^-2
R_SUN = 6.957e8             # m
L_SUN = 3.828e26            # W
TEFF_SUN = 5772.0           # K
LOGG_SUN = 4.43806          # log10 of GM_SUN/R_SUN^2 in cgs
C_LIGHT = 299792458.0       # m/s
DAY = 86400.0
AU = 1.495978707e11
YEAR = 365.25 * DAY

BTJD0 = 2457000.0           # TESS times are BJD_TDB - 2457000

# --- The two binaries we fit -------------------------------------------------------------

SYSTEMS = {
    "AI Phe": dict(
        tic=102069549, gaia=4933562966514402176, ra=17.392378, dec=-46.265694,
        # star 1 = F7 V (totally eclipsed in the primary eclipse, at phase 0),
        # star 2 = K0 IV (larger, cooler, slightly more massive)
        names=("F7 V dwarf", "K0 IV subgiant"),
        period=24.5921766, t0=2459100.59349,        # Maxted et al. 2026 ephemeris
        teff=(6199.0, 5094.0), teff_err=(46.0, 36.0), logg=(4.00, 3.60), feh=(-0.16, -0.08),
        window_h=(16.0, 19.0),      # half-width of the fitted window around each eclipse
        exptime=120.0,
    ),
    "CM Dra": dict(
        tic=199574208, gaia=1431176943768690816, ra=248.575, dec=57.1662,
        names=("star A (M4.5 V)", "star B (M4.5 V)"),
        period=1.2683900573, t0=2458738.0,           # t0 is refined from the data
        teff=(3130.0, 3120.0), teff_err=(70.0, 70.0), logg=(4.99, 5.01), feh=(-0.30, -0.30),
        window_h=(2.4, 2.4),
        exptime=120.0,
    ),
}

#: SPOC two-minute light curves (every public sector as of 2026-12-24).
TESS_OBS = {
    "AI Phe": [
        "tess2018234235059-s0002-0000000102069549-0121-s",
        "tess2020238165205-s0029-0000000102069549-0193-s",
        "tess2023237165326-s0069-0000000102069549-0264-s",
        "tess2025232030459-s0096-0000000102069549-0293-s",
        "tess2026111101500-s0103-0000000102069549-0305-s",
        "tess2026137223500-s0104-0000000102069549-0306-s",
        "tess2026164183000-s0105-0000000102069549-0307-s",
        "tess2026192185000-s0106-0000000102069549-0308-s",
    ],
    "CM Dra": [
        "tess2019253231442-s0016-0000000199574208-0152-s",
        "tess2019331140908-s0019-0000000199574208-0164-s",
        "tess2020049080258-s0022-0000000199574208-0174-s",
        "tess2020078014623-s0023-0000000199574208-0177-s",
        "tess2020106103520-s0024-0000000199574208-0180-s",
        "tess2020133194932-s0025-0000000199574208-0182-s",
        "tess2020160202036-s0026-0000000199574208-0188-s",
        "tess2022057073128-s0049-0000000199574208-0221-s",
        "tess2022085151738-s0050-0000000199574208-0222-s",
        "tess2022112184951-s0051-0000000199574208-0223-s",
        "tess2022138205153-s0052-0000000199574208-0224-s",
        "tess2022244194134-s0056-0000000199574208-0243-s",
        "tess2022273165103-s0057-0000000199574208-0245-s",
        "tess2022302161335-s0058-0000000199574208-0247-s",
        "tess2022330142927-s0059-0000000199574208-0248-s",
        "tess2024058030222-s0076-0000000199574208-0271-s",
        "tess2024085201119-s0077-0000000199574208-0272-s",
        "tess2024114025118-s0078-0000000199574208-0273-s",
        "tess2024142205832-s0079-0000000199574208-0274-s",
        "tess2024170053053-s0080-0000000199574208-0275-s",
        "tess2024223182411-s0082-0000000199574208-0278-s",
        "tess2024249191853-s0083-0000000199574208-0280-s",
        "tess2024274222008-s0084-0000000199574208-0281-s",
        "tess2024300212641-s0085-0000000199574208-0282-s",
        "tess2024326142117-s0086-0000000199574208-0283-s",
    ],
}

MAST_DOWNLOAD = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/"


def tess_url(obs: str) -> str:
    return f"{MAST_DOWNLOAD}{obs}_lc.fits"


#: Public HARPS spectra of AI Phe (ESO archive, reduced 1-D products), 2011-06-09 to 2017-12-11.
#: Found with ESO's TAP service: ivoa.ObsCore, HARPS, within 1.5 arcmin of AI Phe.
HARPS_IDS = [
    "ADP.2014-09-25T15:36:30.757", "ADP.2014-09-25T15:37:21.587", "ADP.2014-09-25T15:33:00.737",
    "ADP.2014-09-25T15:36:41.123", "ADP.2014-09-25T15:34:47.070", "ADP.2014-09-25T15:36:57.770",
    "ADP.2014-09-25T15:37:12.337", "ADP.2014-09-25T15:36:10.443", "ADP.2014-09-25T15:37:04.203",
    "ADP.2014-09-25T15:33:43.400", "ADP.2014-09-25T15:36:57.150", "ADP.2014-09-26T16:53:45.817",
    "ADP.2014-09-26T16:51:17.683", "ADP.2014-09-26T16:52:39.927", "ADP.2014-09-26T16:54:32.833",
    "ADP.2014-09-26T16:55:12.347", "ADP.2014-09-26T16:54:22.250", "ADP.2014-09-26T16:54:45.690",
    "ADP.2014-09-26T16:51:29.857", "ADP.2014-10-06T10:07:51.913", "ADP.2014-10-06T10:05:44.983",
    "ADP.2014-10-07T08:34:04.177", "ADP.2014-10-07T08:35:11.553", "ADP.2014-12-14T22:55:26.717",
    "ADP.2014-12-15T22:55:22.833", "ADP.2015-02-15T23:55:25.697", "ADP.2015-02-16T23:55:31.017",
    "ADP.2015-11-07T02:00:47.457", "ADP.2016-09-07T01:01:55.859", "ADP.2016-09-12T07:26:55.192",
    "ADP.2016-11-16T01:01:50.126", "ADP.2016-11-17T01:01:44.673", "ADP.2017-06-11T01:04:35.219",
    "ADP.2017-06-12T01:03:34.222", "ADP.2017-06-14T07:30:18.279", "ADP.2017-12-12T01:02:31.499",
]
ESO_FILE = "https://dataportal.eso.org/dataPortal/file/"

#: Unmasked H-band images of AI Phe and 15 other stars by SPHERE/IRDIS at the VLT, 2018-2019 (ESO
#: programmes 0101.C-0252 and 0102.C-0367, template "OBJECT,FLUX"): (ESO file name, target). The other
#: stars serve as references for the glare. AI Phe is "A010934", after its right ascension 01 09 34.
SPHERE_FLUX = [
    ("SPHER.2018-05-30T08:12:05.583", "A224008"),
    ("SPHER.2018-06-01T08:19:58.217", "A191547"),
    ("SPHER.2018-06-28T07:57:44.831", "A010934"),
    ("SPHER.2018-07-02T09:37:47.556", "A010934"),
    ("SPHER.2018-07-02T10:18:36.299", "A030807"),
    ("SPHER.2018-07-03T05:10:06.066", "A195418"),
    ("SPHER.2018-07-05T01:03:36.882", "A120127"),
    ("SPHER.2018-07-28T08:22:16.010", "A004859"),
    ("SPHER.2018-07-29T07:07:10.142", "A004859"),
    ("SPHER.2018-08-04T10:25:48.621", "A042140"),
    ("SPHER.2018-08-05T10:01:45.303", "A012905"),
    ("SPHER.2018-08-07T08:13:43.812", "A024236"),
    ("SPHER.2018-08-08T06:54:59.801", "A202150"),
    ("SPHER.2018-08-08T07:31:49.439", "A012905"),
    ("SPHER.2018-08-14T05:46:41.962", "A185512"),
    ("SPHER.2018-08-16T05:52:21.575", "A194813"),
    ("SPHER.2018-09-02T09:28:14.411", "A004859"),
    ("SPHER.2018-09-10T07:38:42.812", "A024236"),
    ("SPHER.2018-09-20T09:05:53.046", "A071928"),
    ("SPHER.2018-09-27T09:06:43.699", "A070242"),
    ("SPHER.2018-10-08T03:30:46.654", "A010934"),
    ("SPHER.2018-10-08T04:23:49.157", "A024236"),
    ("SPHER.2018-10-08T05:13:08.671", "A042140"),
    ("SPHER.2018-10-11T01:16:44.726", "A224008"),
    ("SPHER.2018-10-28T01:23:04.401", "A195418"),
    ("SPHER.2018-10-28T02:04:11.478", "A004859"),
    ("SPHER.2018-10-28T02:41:12.677", "A030807"),
    ("SPHER.2018-11-14T00:35:19.658", "A012905"),
    ("SPHER.2018-12-22T03:08:25.370", "A070242"),
    ("SPHER.2018-12-22T03:47:43.795", "A071928"),
    ("SPHER.2019-01-16T05:26:31.658", "A120127"),
]
#: Position (deg, J2016) of the comparison star A194813, which has a faint field star 5 arcsec away.
SPHERE_NORTH_CHECK = (297.05280, 9.30871)

# --- Downloads -----------------------------------------------------------------------------

def arxiv(ident: str) -> str:
    return f"https://arxiv.org/e-print/{ident}"


#: VizieR's ASU interface, main site first. On 2026-12-24 the Strasbourg site answered 404
#: to everything, so the mirrors in South Africa and the USA served these tables.
VIZIER_HOSTS = ["https://vizier.cds.unistra.fr", "https://vizier.idia.ac.za",
                "https://vizier.cfa.harvard.edu"]

MIST_EEP = "https://mist.science/data/tarballs_v2.5/eeps/MIST_v2.5_{tag}_EEPS.txz"

DOWNLOADS: list[dict] = []
for _name, _obs in TESS_OBS.items():
    _slug = _name.lower().replace(" ", "_")
    for _o in _obs:
        DOWNLOADS.append(dict(path=f"tess/{_slug}/{_o}_lc.fits", url=tess_url(_o), group="tess",
                              note=f"TESS SPOC 120-s light curve of {_name}, sector "
                                   f"{int(_o.split('-')[1][1:])} (MAST)"))

DOWNLOADS += [
    # HARPS spectra of AI Phe
    *[dict(path=f"harps/{i.replace(':', '')}.fits", url=ESO_FILE + i, group="harps",
           note="HARPS spectrum of AI Phe, barycentric wavelengths (ESO archive)") for i in HARPS_IDS],
    # high-contrast images: is the third star there?
    *[dict(path=f"sphere/{i.replace(':', '')}.fits.Z", url=ESO_FILE + i, group="sphere",
           note=f"SPHERE/IRDIS H-band image without coronagraph of {n}, raw (ESO archive)")
      for i, n in SPHERE_FLUX],
    # stellar models
    *[dict(path=f"models/mist/MIST_v2.5_{t}_EEPS.txz", url=MIST_EEP.format(tag=t),
           group="models", note=f"MIST v2.5 evolutionary tracks, {n}")
      for t, n in [("feh_p000_afe_p0_vvcrit0.4", "[Fe/H] = 0, rotating (v/vcrit = 0.4)"),
                   ("feh_p000_afe_p0_vvcrit0.0", "[Fe/H] = 0, non-rotating"),
                   ("feh_m025_afe_p0_vvcrit0.0", "[Fe/H] = -0.25, non-rotating")]],
    dict(path="models/bhac15/BHAC15_tracks+structure",
         url="https://perso.ens-lyon.fr/isabelle.baraffe/BHAC15dir/BHAC15_tracks+structure",
         group="models", note="Baraffe et al. 2015 low-mass tracks (0.01-1.4 Msun, solar metallicity)"),
    dict(path="reference/EEM_dwarf_UBVIJHK_colors_Teff.txt",
         url="https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt",
         group="models", note="Mean colours, magnitudes and masses of dwarf stars (Pecaut & Mamajek 2013, "
                              "E. Mamajek's version 2022.04.16)"),
    # DEBCat: Keele first, then archived copies (see fetch_data.fetch_debcat)
    # Published analyses we check against, as LaTeX sources
    *[dict(path=f"arxiv/{i}.tar.gz", url=arxiv(i), group="literature", note=n) for i, n in [
        ("2003.09295v2", "Maxted et al. 2020 (MNRAS 498, 332): 13 independent analyses of AI Phe's "
                         "TESS sector 2; masses and radii"),
        ("2607.17976v1", "Maxted, Storm, Korn et al. 2026: AI Phe temperatures, [Fe/H], ephemeris"),
        ("1910.03393v1", "Gallenne et al. 2019 (A&A 632, A31): HARPS velocities of AI Phe "
                         "(table_rv_aiphe) and the VLTI orbit"),
        ("1805.00520v1", "Sybilski et al. 2018 (MNRAS 478, 1942): AI Phe velocities of 2015, "
                         "spin axis tilted by 87 +- 17 deg"),
        ("1605.07059v1", "Kirkby-Kent et al. 2016 (A&A 591, A124): AI Phe eclipse times 1977-2012"),
        ("0908.3471v1", "Helminiak et al. 2009 (MNRAS 400, 969): AI Phe velocities 2006-2008"),
        ("0810.1541v1", "Morales et al. 2009 (ApJ 691, 1400): CM Dra masses, radii, timings"),
        ("2301.10858v2", "Martin et al. 2024 (MNRAS 528, 963): CM Dra with TESS"),
        ("2507.17035v1", "Kalomeni & Yakut 2025: CM Dra eclipse timing"),
        ("1807.02568v1", "Eker et al. 2018 (MNRAS 479, 5491): mass-luminosity, mass-radius, "
                         "mass-temperature relations"),
        ("1501.06585v1", "Eker et al. 2015 (AJ 149, 131): mass-luminosity relation"),
        ("1411.1219v1", "Southworth 2015: the DEBCat catalogue"),
        ("2211.00929v1", "Mowlavi et al. 2023 (A&A 674, A16): Gaia DR3 eclipsing binaries"),
    ]],
]

#: Tables fetched through VizieR's ASU interface: (file, source, constraints, note)
VIZIER_TABLES = [
    dict(path="vizier/morales2009_table4_rv.tsv", source="J/ApJ/691/1400/table4", where={},
         note="CM Dra radial velocities (Morales et al. 2009, table 4; spectra of Metcalfe et al. 1996)"),
    dict(path="vizier/morales2009_table7_minima.tsv", source="J/ApJ/691/1400/table7", where={},
         note="CM Dra eclipse timings 1973-2008 (Morales et al. 2009, table 7)"),
    dict(path="vizier/helminiak2009_tablea1.tsv", source="J/MNRAS/400/969/tablea1", where={},
         note="AI Phe and other velocities (Helminiak et al. 2009)"),
    dict(path="vizier/hgca_aiphe.tsv", source="J/ApJS/254/42/catalog", where={"HIP": "5438"},
         note="AI Phe in the Hipparcos-Gaia Catalog of Accelerations (Brandt 2021): proper motions "
              "of 1991, 2016 and the 25-year mean"),
    dict(path="vizier/twomass_aiphe.tsv", source="II/246/out", where={"-c": "17.39233 -46.26540", "-c.rs": "5"},
         note="AI Phe in 2MASS: infrared magnitudes J, H, K (Skrutskie et al. 2006)"),
    *[dict(path=f"vizier/claret2019_{z}_{m}.tsv", source=f"J/A+A/628/A29/{z}",
           where={"Mi": m, "log(g)": "3.3..4.5"},
           note=f"Claret 2019 stellar models, {m} Msun, Z = 0.{z[1:]}: apsidal-motion constant k2 "
                "along the track")
      for z in ("z0134", "z0042") for m in ("1.20", "1.40")],
    dict(path="vizier/claret2017_table25.tsv", source="J/A+A/600/A30/table25",
         where={"Teff": "3000..7500", "xi": "2", "Z": "-1.0..0.5"},
         note="Quadratic limb-darkening coefficients for TESS (Claret 2017, ATLAS)"),
    dict(path="vizier/claret2017_tableab.tsv", source="J/A+A/600/A30/tableab",
         where={"Teff": "2300..7000", "logg": "3.5..5.5"},
         note="Quadratic limb-darkening coefficients for TESS (Claret 2017, PHOENIX, solar metallicity)"),
    dict(path="vizier/maxted2018_table1.tsv", source="J/A+A/616/A39/table1", where={"X": "TE"},
         note="Limb-darkening profiles I(mu) from 3-D STAGGER atmospheres (Maxted 2018), TESS band"),
    dict(path="vizier/maxted2018_table2.tsv", source="J/A+A/616/A39/table2", where={"X": "TE"},
         note="Power-2 limb-darkening parameters from the same atmospheres (Maxted 2018), TESS band"),
    dict(path="vizier/eker2018_table1.tsv", source="J/MNRAS/479/5491/table1", where={},
         note="Eker et al. 2018: 586 binary components"),
    dict(path="vizier/eker2015_table.tsv", source="J/AJ/149/131", where={},
         note="Eker et al. 2015: main-sequence components used for the mass-luminosity relation"),
]

DEBCAT_URL = "https://www.astro.keele.ac.uk/jkt/debcat/debs.dat"
#: Copies of the table to fall back on when Keele does not answer, newest first.
DEBCAT_FALLBACKS = [
    ("sibling", ROOT / "51-binary-census" / "data" / "raw" / "debcat_debs.dat",
     "copy of debs.dat downloaded from Keele on 2026-10-09 by project M2 (51-binary-census)"),
    ("wayback", "https://web.archive.org/web/20260520172721id_/https://www.astro.keele.ac.uk/jkt/"
                "debcat/debs.dat", "Internet Archive capture of 2026-05-20 (374 systems)"),
]

#: The Sun's spectrum (Reiners et al. 2016, A&A 587, A65), a template that gives AI Phe's
#: velocities an absolute zero point. 65 MB; project N3 already uses the same file.
SOLAR_ATLAS = dict(path="solar/spvis.dat.gz",
                   url="https://cdsarc.cds.unistra.fr/ftp/J/A+A/587/A65/spvis.dat.gz",
                   sibling=ROOT / "58-gravitational-redshift" / "data" / "raw" / "solar" / "spvis.dat.gz",
                   note="IAG solar flux atlas, 405-1065 nm (Reiners et al. 2016)")

# --- Gaia archive -------------------------------------------------------------------------

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_DATA = "https://gea.esac.esa.int/data-server/data"
HPX_LEVEL = 6                 # sky maps: 49,152 equal-area pixels of 0.84 deg^2
