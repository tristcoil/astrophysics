"""Project configuration: paths, pinned data sources, and every analysis choice.

Every number that decides which bursts enter which plot lives here, with the
reason it has the value it does. Changing a cut means changing it in exactly
one place; the figures and the numbers in the README follow.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import date
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJECT_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
POSHIST_DIR = RAW_DIR / "poshist_samples"
DERIVED_DIR = DATA_DIR / "derived"
FIGURE_DIR = PROJECT_DIR / "figures"
MANIFEST_PATH = DATA_DIR / "manifest.json"
RESULTS_PATH = DATA_DIR / "results.json"

for _d in (DATA_DIR, RAW_DIR, POSHIST_DIR, DERIVED_DIR, FIGURE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

USER_AGENT = "astrophysics-atlas-grb-project/1.0 (hobby research; python-requests)"


# ---------------------------------------------------------------------------
# Sample definition
# ---------------------------------------------------------------------------

#: The GBM and Swift tables at HEASARC and Greiner's compilation grow every
#: day. Everything after this instant is dropped, so a later re-fetch gives
#: the same sample (the manifest's SHA-256 still shows whether old rows were
#: revised). 2026-12-01 00:00 UTC.
CUTOFF_MJD = 61375.0
CUTOFF_LABEL = "2026 November 30"

#: The Fourth GBM catalogue (von Kienlin et al. 2020, ApJ 893, 46) covers the
#: ten years from trigger enabling on 2008 July 12 to 2018 July 11. Selecting
#: the same window lets us re-run their duration fit on their own sample.
GBM_4TH_CATALOG_END_MJD = 58311.0  # 2018-07-12 00:00 UTC

#: GBM's triggering was enabled on 2008 July 12 (von Kienlin et al. 2020); the
#: observed burst rate counts days from then to the cutoff.
GBM_TRIGGER_START_MJD = 54659.0  # 2008-07-12 00:00 UTC


# ---------------------------------------------------------------------------
# Data sources
# ---------------------------------------------------------------------------

#: HEASARC's Table Access Protocol service (ADQL queries, VOTable answers).
HEASARC_TAP_URL = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap"

#: The Fermi GBM Burst Catalog (von Kienlin et al. 2020 and earlier volumes;
#: continuously updated at HEASARC as `fermigbrst`). We take the burst
#: properties and the fits to the *fluence* spectrum (the whole burst); the
#: 'pflx' fits to the peak-flux interval are not used.
GBM_TABLE = "fermigbrst"
GBM_COLUMNS = [
    "name", "trigger_name", "trigger_time", "ra", "dec", "lii", "bii", "error_radius",
    "t90", "t90_error", "t90_start", "t50", "t50_error", "t50_start",
    "duration_energy_low", "duration_energy_high",
    "fluence", "fluence_error", "fluence_batse", "fluence_batse_error",
    "flux_64", "flux_64_error", "flux_256", "flux_256_error", "flux_1024", "flux_1024_error",
    "flux_batse_64", "flux_batse_64_error", "flux_batse_256", "flux_batse_256_error",
    "flux_batse_1024", "flux_batse_1024_error",
    "flu_low", "flu_high",
    "flnc_spectrum_start", "flnc_spectrum_stop",
    "flnc_best_fitting_model", "flnc_best_model_redchisq",
    # Band function: low index alpha, high index beta, peak energy of nu F_nu.
    "flnc_band_ampl", "flnc_band_epeak", "flnc_band_epeak_pos_err", "flnc_band_epeak_neg_err",
    "flnc_band_alpha", "flnc_band_alpha_pos_err", "flnc_band_alpha_neg_err",
    "flnc_band_beta", "flnc_band_beta_pos_err", "flnc_band_beta_neg_err",
    "flnc_band_ergflnc", "flnc_band_ergflnc_error", "flnc_band_ergflux", "flnc_band_dof",
    "flnc_band_statistic",
    # Comptonized: power law with an exponential cutoff, parametrised by E_peak.
    "flnc_comp_ampl", "flnc_comp_epeak", "flnc_comp_epeak_pos_err", "flnc_comp_epeak_neg_err",
    "flnc_comp_index", "flnc_comp_index_pos_err", "flnc_comp_index_neg_err", "flnc_comp_pivot",
    "flnc_comp_ergflnc", "flnc_comp_ergflnc_error", "flnc_comp_ergflux", "flnc_comp_dof",
    "flnc_comp_statistic",
    # Simple power law.
    "flnc_plaw_ampl", "flnc_plaw_index", "flnc_plaw_index_pos_err", "flnc_plaw_index_neg_err",
    "flnc_plaw_pivot", "flnc_plaw_ergflnc", "flnc_plaw_ergflnc_error", "flnc_plaw_ergflux",
    "flnc_plaw_dof", "flnc_plaw_statistic",
    # Smoothly broken power law.
    "flnc_sbpl_ampl", "flnc_sbpl_indx1", "flnc_sbpl_indx2", "flnc_sbpl_brken",
    "flnc_sbpl_brksc", "flnc_sbpl_pivot", "flnc_sbpl_ergflnc", "flnc_sbpl_ergflnc_error",
    "flnc_sbpl_ergflux", "flnc_sbpl_dof", "flnc_sbpl_statistic",
    "bcatalog", "scatalog", "last_modified",
]

#: GBM's trigger catalogue (`fermigtrig`), GRB triggers only: which instrument
#: supplied each burst's catalogue position (about a fifth come from Swift, the
#: LAT, IPN and others rather than from GBM itself), the timescale that
#: triggered, and where Fermi was at the time. (The table's descriptions of
#: geo_lat and geo_long are swapped; the values are what the names say, as
#: |geo_lat| never exceeds the orbit's 25.6-degree inclination.)
GBM_TRIGGER_TABLE = "fermigtrig"
GBM_TRIGGER_COLUMNS = [
    "trigger_name", "name", "trigger_time", "trigger_type", "localization_source", "error_radius",
    "trigger_timescale", "trigger_algorithm", "channel_low", "channel_high", "reliability",
    "geo_lat", "geo_long",
]

#: The Swift GRB Table compiled by the Swift Burst Advocates (HEASARC mirror,
#: `swiftgrbba`): every burst Swift triggered on, with BAT durations (15-150 keV)
#: and the redshifts reported in GCN circulars.
SWIFT_TABLE = "swiftgrbba"

#: HEASARC's copy of the BATSE 4B catalogue as published (1637 bursts), used to
#: re-run the 4B isotropy table (Paciesas et al. 1999, Table 8) on exactly the
#: bursts it used; the final catalogue below no longer lists two of them.
BATSE_4B_TABLE = "batse4b"

#: The BATSE team's final burst catalogue at NASA/MSFC: 2702 bursts from 1991
#: April 21 to 2000 May 26 (the 4B catalogue plus the post-4B bursts), and the
#: 4B catalogue's sky-exposure table, which is a function of declination only.
_BATSE = "https://gammaray.nsstc.nasa.gov/batse/grb/catalog"
BATSE_FILES = {
    "batse_basic_table.txt": f"{_BATSE}/current/tables/basic_table.txt",
    # The final flux/fluence table holds only the bursts after the 4B
    # catalogue; the 4B part (1292 bursts) is a separate file.
    "batse_flux_table_4b.txt": f"{_BATSE}/current/tables/flux_table_4b.txt",
    "batse_flux_table.txt": f"{_BATSE}/current/tables/flux_table.txt",
    "batse_cmaxcmin_table.txt": f"{_BATSE}/current/tables/cmaxcmin_table.txt",
    "batse_duration_table.txt": f"{_BATSE}/current/tables/duration_table.txt",
    "batse_4br_grossc.exposure": f"{_BATSE}/4b/tables/4br_grossc.exposure",
}

#: Jochen Greiner's (MPE) table of all well-localized GRBs since 1997, with
#: redshifts flagged as host-galaxy (h), photometric (ph, phh), uncertain (?)
#: or upper limits (ul), and short bursts marked with an "S" after the name.
GREINER_URL = "https://www.mpe.mpg.de/~jcg/grbgen.html"
GREINER_PATH = RAW_DIR / "greiner_grbgen.html"

#: Fermi's position history: one FITS file per day with the spacecraft
#: position (J2000 inertial frame, metres) and a flag word every second. Bit 1
#: (value 2) is set while Fermi is inside GBM's South Atlantic Anomaly
#: polygon, where GBM's detectors are switched off (GBM Data Tools reads it the
#: same way: gdt.missions.fermi.gbm.poshist, flags & 0x02).
POSHIST_DAY_URL = "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/daily/{y:04d}/{m:02d}/{d:02d}/current/"
#: We do not need all 9 MB of a day: one row a minute is plenty for the slowly
#: varying geometry. Rows are read with HTTP multi-range requests (HEASARC's
#: server accepts up to 200 ranges per request).
POSHIST_FIRST_DAY = date(2008, 7, 14)
POSHIST_LAST_DAY = date(2026, 11, 30)
#: A day every 73 days. 73 is not a multiple of the 53.4-day precession of
#: Fermi's orbit, so successive samples fall at different orbital orientations.
POSHIST_STEP_DAYS = 73
POSHIST_ROW_STEP = 60
POSHIST_MAX_RANGES = 200
POSHIST_COLUMNS = ("SCLK_UTC", "POS_X", "POS_Y", "POS_Z", "SC_LAT", "SC_LON", "FLAGS")

#: GBM Data Tools (USRA/NASA, Apache 2.0), pinned to one commit. Its saa.py lists
#: every SAA polygon GBM has used, with the times each was in force. We read the
#: coordinates as data (Python's `ast` parser; nothing is executed).
GDT_FERMI_COMMIT = "a6ef74e7278dbeb35759aadeb8d79ec8c38e6aac"  # 2026-06-03
GDT_SAA_URL = (
    f"https://raw.githubusercontent.com/USRA-STI/gdt-fermi/{GDT_FERMI_COMMIT}"
    "/src/gdt/missions/fermi/gbm/saa.py"
)
GDT_SAA_PATH = RAW_DIR / "gdt_fermi_saa.py.txt"


# ---------------------------------------------------------------------------
# Exposure: Earth occultation
# ---------------------------------------------------------------------------

#: Mean Earth radius. A burst is hidden when its direction passes within the
#: Earth's disc as seen from Fermi.
R_EARTH_KM = 6371.0
#: Gamma rays of ~50-300 keV do not get through the atmosphere below roughly
#: 70 km (GBM's Earth-occultation work uses this height for the limb;
#: Wilson-Hodge et al. 2012). We bracket it with 0 and 140 km.
H_ATMOSPHERE_KM = 70.0
H_ATMOSPHERE_RANGE_KM = (0.0, 140.0)
#: Declination grid on which exposures are tabulated.
EXPOSURE_DEC_STEP_DEG = 0.5


# ---------------------------------------------------------------------------
# Isotropy tests
# ---------------------------------------------------------------------------

#: Simulated isotropic skies drawn through the exposure, to get the expected
#: value and spread of each statistic at the observed sample size.
ISOTROPY_N_MC = 4000
#: Skies with the bursts' declinations kept and right ascensions randomized:
#: the exposure-free null (exact for any exposure that depends on declination
#: only), the same trick C3 used for CHIME.
ISOTROPY_N_SCRAMBLE = 4000
#: Peak flux (50-300 keV, 1.024 s; photons cm^-2 s^-1) above which GBM detects
#: a burst wherever it is in the unocculted sky. Used for a subsample whose
#: exposure is purely geometric.
GBM_BRIGHT_PEAK_FLUX = 5.0
RANDOM_SEED = 20261210


# ---------------------------------------------------------------------------
# Durations and hardness
# ---------------------------------------------------------------------------

#: The conventional dividing line (Kouveliotou et al. 1993).
T90_CLASSIC_CUT_S = 2.0
#: Components tried in the mixture fits; BIC picks among them.
MIXTURE_K = (1, 2, 3)
#: Random restarts per mixture fit (the best likelihood is kept).
MIXTURE_N_INIT = 12
#: Bootstrap resamples for the crossover duration's uncertainty.
CROSSOVER_N_BOOT = 300
#: Hardness ratio HR32: energy fluence in 100-300 keV over 50-100 keV
#: (BATSE's channels 3 and 2). For BATSE it is the ratio of the catalogue's
#: deconvolved channel fluences; for GBM it is integrated from each burst's
#: best-fitting fluence spectrum. Kouveliotou et al. (1993) used the ratio of
#: *counts* in the same bands, which is smaller: for a typical spectrum a
#: 100-300 keV photon carries about 2.4 times the energy of a 50-100 keV one.
HR_BANDS_KEV = ((100.0, 300.0), (50.0, 100.0))


# ---------------------------------------------------------------------------
# Redshifts and energetics
# ---------------------------------------------------------------------------

#: Rest-frame band for the isotropic-equivalent energy, the convention of
#: Amati et al. (2002) and later work.
EISO_BAND_KEV = (1.0, 1.0e4)
#: Matching GBM triggers to bursts with redshifts (catalogs.match_gbm_redshifts):
#: within MATCH_MAX_DT_S of the burst time where the Swift table gives one,
#: else on the UT day in the burst's name; in both cases within this many
#: sigma of the GBM position, with GBM's systematic error added in quadrature.
GBM_SYS_ERROR_DEG = 3.7  # Connaughton et al. 2015, core of the systematic model
MATCH_MAX_SIGMA = 3.0
MATCH_MAX_DT_S = 600.0
#: Day-only matches (no burst time known) accept only GBM triggers localized
#: to this statistical error or better: a wide error circle on the right day
#: is too often someone else's burst. Time-slides (catalogs.false_match_rate)
#: give 0.78 chance matches among 19 for a 10-degree limit, 0.17 among 18 for 5.
MATCH_DAY_MAX_ERROR_DEG = 5.0


@dataclass(frozen=True)
class NamedBurst:
    """A burst that gets a label in the figures, with its literature context."""

    name: str
    gbm: str | None
    batse_trigger: int | None
    z: float | None
    role: str
    note: str


#: Literature redshifts are quoted to the precision of the reference. They are
#: used for labels; the statistics use the catalogues' own values.
NAMED_BURSTS: list[NamedBurst] = [
    NamedBurst("GRB 170817A", "GRB170817529", None, 0.009783, "merger",
               "the gamma-ray burst from GW170817 (C4), 1.7 s after the merger; host NGC 4993"),
    NamedBurst("GRB 221009A", "GRB221009553", None, 0.151, "record",
               "the brightest burst ever recorded (the 'BOAT'); GBM saturated"),
    NamedBurst("GRB 090423", "GRB090423330", None, 8.26, "distant",
               "the most distant burst with a spectroscopic redshift (Tanvir et al. 2009)"),
    NamedBurst("GRB 211211A", "GRB211211549", None, 0.0763, "long merger",
               "a 34-s burst with a kilonova: a merger that looks 'long'"),
    NamedBurst("GRB 230307A", "GRB230307656", None, 0.065, "long merger",
               "another long burst with a kilonova (JWST saw tellurium)"),
    NamedBurst("GRB 200826A", "GRB200826187", None, 0.7481, "short collapsar",
               "a 1-s burst from a collapsing star, with a supernova bump"),
    NamedBurst("GRB 980425", None, 6707, 0.0085, "supernova",
               "BATSE burst from SN 1998bw, the first GRB-supernova"),
    NamedBurst("GRB 970508", None, 6225, 0.835, "first redshift",
               "BATSE burst whose afterglow gave the first GRB redshift (Metzger et al. 1997)"),
]


# ---------------------------------------------------------------------------
# Published numbers we compare against (each with its source)
# ---------------------------------------------------------------------------

LITERATURE: dict = {
    # Paciesas et al. (1999), ApJS 122, 465, Table 8: the 4B catalogue's
    # 1637 bursts. "expected" is the value for an isotropic sky seen through
    # BATSE's exposure; sigma is the spread for that many bursts.
    "paciesas1999_table8": {
        "n": 1637,
        "cos_theta": {"observed": -0.025, "expected": -0.009, "sigma": 0.014},
        "sin2b": {"observed": -0.001, "expected": -0.004, "sigma": 0.007},
        "watson": {"observed": 4.0, "expected": 4.5},
        "bingham": {"observed": 12.4, "expected": 15.8},
        "sin_dec": {"observed": 0.024, "expected": 0.018},
        "sin2dec": {"observed": 0.025, "expected": 0.024},
    },
    # Paciesas et al. (1999), Table 7: <V/Vmax> for the 4Br catalogue.
    "paciesas1999_vvmax": {
        "full_4br": {"mean": 0.330, "error": 0.010, "n": 911},
        "trigger_channels_2_3": {"mean": 0.324, "error": 0.011, "n": 740},
        "full_3b": {"mean": 0.329, "error": 0.011, "n": 658},
    },
    # The Amati relation, E_p,i = K (E_iso / 1e52 erg)^m, rest-frame 1-10^4 keV.
    "amati": {
        "amati2006_simple": {"m": 0.57, "m_err": 0.02, "K_keV": 81, "n": 41, "method": "simple fit (90% errors)",
                             "ref": "Amati 2006, MNRAS 372, 233, Table 3"},
        "amati2006_variance": {"m": 0.49, "m_err": 0.06, "K_keV": 95, "sigma_dex": 0.15, "n": 41,
                               "method": "fit with sample variance", "ref": "Amati 2006, Table 3 and section 4"},
        "nava2012": {"m": 0.55, "m_err": 0.02, "sigma_dex": 0.23, "n": 136, "method": "OLS bisector",
                     "ref": "Nava et al. 2012, MNRAS 421, 1256, Table 2 (Swift BAT6 'Total')"},
        "minaev2020_long": {"m": 0.43, "m_err": 0.03, "K_keV": 155, "n": 275,
                            "method": "mean of York and Deming fits",
                            "ref": "Minaev & Pozanenko 2020, MNRAS 492, 1919, Table 3 (type II; K at 1e52 erg)"},
        "minaev2020_short": {"m": 0.41, "m_err": 0.05, "K_keV": 1740, "n": 45,
                             "method": "mean of York and Deming fits",
                             "ref": "Minaev & Pozanenko 2020, Table 3 (type I; K at 1e52 erg)"},
        "gruber2011_gbm": {"m": 0.52, "m_err": 0.06, "n": 26, "ref": "Gruber et al. 2011, A&A 531, A20 (GBM only)"},
    },
    # Named bursts. E_iso in the rest-frame 1-10^4 keV band.
    "named": {
        "GRB 221009A": {"e_iso_erg": 1.2e55, "e_iso_err": 0.1e55, "ep_rest_kev": 2900.0,
                        "ref": "Frederiks et al. 2023, ApJL 949, L7 (Konus-Wind)",
                        "e_iso_gbm_erg": 1.01e55, "fluence_gbm_corrected": 0.0947,
                        "ref_gbm": "Lesage et al. 2023, ApJL 952, L42",
                        "recurrence_years": 1.0e4, "ref_recurrence": "Burns et al. 2023, ApJL 946, L31",
                        "t90_s_corrected": 289.0},
        "GRB 170817A": {"e_iso_erg": 3.1e46, "e_iso_err": 0.7e46, "ref": "Abbott et al. 2017, ApJL 848, L13",
                        "epeak_obs_kev": 215.0, "epeak_err": 54.0, "t90_s": 2.0, "t90_err": 0.5,
                        "fluence_t90": 2.8e-7, "ref_gbm": "Goldstein et al. 2017, ApJL 848, L14"},
        "GRB 090423": {"z": 8.26, "z_err": (0.07, 0.08), "ref": "Tanvir et al. 2009, Nature 461, 1254"},
    },
    # Where collapsars and mergers are equally likely, from a collapsar model
    # of the duration distribution (not a two-Gaussian fit).
    "bromberg2013_tth_s": {"swift": (0.8, 0.3, 0.3), "gbm": (1.7, 0.4, 0.6), "batse": (3.1, 0.5, 0.5)},
    # Kouveliotou et al. (1993): minimum of the 1B T90 histogram, and HR32 as
    # a ratio of counts (means, short / long).
    "kouveliotou1993": {"minimum_s": 1.2, "minimum_err_s": 0.4, "adopted_s": 2.0, "n": 222,
                        "hr32_counts_mean_short": 1.49, "hr32_counts_mean_long": 0.87},
    # von Kienlin et al. (2020), section 5.
    "vonkienlin2020": {"crossover_s": 4.2, "n_short_crossover": 532, "n_with_t90": 2353,
                       "crossover_with_mc_errors_s": 6.1, "n_short_2s": 395,
                       "long_departs_from_3_2_at_pflux": 10.0, "short_homogeneous_down_to_pflux": 1.0},
    # Median redshifts of carefully selected samples.
    "median_z": {"tough_long": {"median": 2.14, "n": 53, "ref": "Jakobsson et al. 2012, ApJ 752, 62"},
                 "short_fong2022": {"median": 0.64, "ref": "Fong et al. 2022, ApJ 940, 56"},
                 "short_berger2014": {"median": 0.48, "ref": "Berger 2014, ARA&A 52, 43"}},
}
