"""Project configuration: paths, data sources, event selection, analysis settings.

Everything this project reads is public:

* the GWOSC cumulative event list (GWTC-1 to GWTC-5.0);
* the LIGO-Virgo-KAGRA (LVK) posterior samples for every merger used here,
  read from the collaboration's Zenodo releases by HTTP byte range;
* the LVK's simulated-signal ("injection") campaigns that measure how
  detectable each kind of binary was in each observing run;
* the LVK population papers' own numbers (from their arXiv sources) and
  hyperposterior samples, used only as answer keys at the end, never as inputs;
* black holes and neutron stars weighed by light, from project I4 and from
  Paulo Freire's table of pulsar masses.

Published results live here only for comparison, labelled as such.
"""

from __future__ import annotations

from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent
ROOT_DIR = PROJECT_DIR.parent
DATA_DIR = PROJECT_DIR / "data"
RAW_DIR = DATA_DIR / "raw"                 # files exactly as downloaded
PE_DIR = DATA_DIR / "pe"                   # per-event posterior samples (selected columns)
INJ_DIR = DATA_DIR / "injections"          # LVK sensitivity (injection) campaigns
LIT_DIR = DATA_DIR / "literature"          # papers' sources, LVK release extras
CACHE_DIR = DATA_DIR / "cache"             # derived products and sampler output
FIGURE_DIR = PROJECT_DIR / "figures"
MANIFEST_PATH = DATA_DIR / "manifest.json"
RESULTS_PATH = DATA_DIR / "results.json"

for _d in (DATA_DIR, RAW_DIR, PE_DIR, INJ_DIR, LIT_DIR, CACHE_DIR, FIGURE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

USER_AGENT = "astrophysics-atlas-C5/1.0 (python urllib; educational use of LVK open data)"

# ---------------------------------------------------------------------------
# Sources
# ---------------------------------------------------------------------------

GWOSC_URL = "https://gwosc.org/eventapi/json/GWTC/"
ZENODO_API = "https://zenodo.org/api/records/"
ARXIV_EPRINT = "https://arxiv.org/e-print/"

#: Zenodo records of LVK parameter-estimation (PE) releases, by catalogue.
#: GWTC-2.1 and GWTC-3 use their v2 releases: the GWTC-5.0 population study
#: (May 2026) predates the September 2026 GWTC-3 "v3" re-release, whose
#: samples differ (checked: 17,547 vs 17,844 C01:Mixed rows for GW191204).
PE_RECORDS = {
    "GWTC-2.1": ["6513631"],             # O1, O2, O3a (v2, May 2022)
    "GWTC-3": ["8177023"],               # O3b (v2, Oct 2023)
    "GWTC-4.1": ["20275769"],            # O4a (same samples as GWTC-4.0, checked byte for byte)
    "GWTC-5.0": ["20348005", "20348006"],  # O4b, parts 1 and 2
}

#: Population and sensitivity releases.
POP5_RECORD = "20292639"     # GWTC-5.0 population (event lists, notebooks, figures, GWTC-4.0 aux)
POP4_RECORD = "16911563"     # GWTC-4.0 population (O4a event list with PE labels)
POP3_RECORD = "11254021"     # GWTC-3 population (Table 1: the 76 O1-O3 events below 1/yr)
SENS5_RECORD = "19500052"    # GWTC-5.0 cumulative sensitivity estimates (O1-O4b)
SENS4_RECORD = "16740128"    # GWTC-4.0 cumulative sensitivity estimates (O1-O4a)

INJ5_FILE = "mixture-semi_o1_o2-real_o3_o4a_o4b-polar_spins_20260410130052UTC-clipped.hdf"
INJ4_FILE = "mixture-semi_o1_o2-real_o3_o4a-polar_spins_20250503134659UTC.hdf"
PSD5_FILE = "psds-o1234ab.tar.gz"
AUX4_FILE = "GWTC-4.0-aux.tar.gz"           # inside the GWTC-5.0 population record

#: arXiv sources read for published numbers (macros) and vector figures.
ARXIV_PAPERS = {
    "gwtc5_pop": "2605.27226",   # GWTC-5.0: Population Properties of Merging Compact Binaries
    "gwtc4_pop": "2508.18083",   # GWTC-4.0: Population Properties of Merging Compact Binaries
}

FREIRE_URL = "https://www3.mpifr-bonn.mpg.de/staff/pfreire/NS_masses.html"
I4_RESULTS = ROOT_DIR / "35-x-ray-binaries" / "data" / "results.json"

#: Zenodo allows 133 requests per minute per client; stay well below.
ZENODO_MAX_PER_MIN = 100
CHUNK_BYTES = 32 << 20        # byte-range piece for big downloads
DOWNLOAD_THREADS = 4

# ---------------------------------------------------------------------------
# Event selection (follows the GWTC-4.0 and GWTC-5.0 population papers)
# ---------------------------------------------------------------------------

FAR_THRESHOLD = 1.0           # per year, in at least one search pipeline
SNR_THRESHOLD_O1O2 = 10.0     # semianalytic O1/O2 injections are "found" above this
BBH_M_MIN = 3.0               # both components above 3 Msun ...
BBH_M_MIN_QUANTILE = 0.01     # ... at 99% credibility (the papers' stated rule)
#: The O1-O3 events of GWTC-3's Table 1 (FAR < 1/yr) that are NOT in the LVK's
#: binary-black-hole sample: two binary neutron stars, four neutron-star-black-
#: hole candidates, and GW190814, whose 2.6 Msun secondary is too heavy for a
#: neutron star and too light for the BBH sample. That leaves the 69 O1-O3 BBHs
#: used by GWTC-3, GWTC-4.0 and GWTC-5.0. (Applied literally to the public
#: C01:Mixed samples, the 1%-quantile rule would also drop GW190725_174728 and
#: GW190924_021846, whose m2 1% quantiles are 2.67 and 2.77 Msun; the LVK keeps
#: them, and so do we. ``events.bbh_events`` reports this.)
O1O3_NOT_BBH = {"GW170817", "GW190425_081805", "GW190426_152155", "GW190814_211039",
                "GW190917_114630", "GW200105_162426", "GW200115_042309"}

#: Which posterior samples each catalogue's events use (first label present wins).
#: O1-O3: equal mixture of IMRPhenomXPHM and SEOBNRv4PHM. O4: NRSur7dq4 when
#: available, otherwise the Mixed (O4a) or IMRPhenomXPHM-SpinTaylor (O4b) runs,
#: as in GWTC-5.0 App. A.1 for its default model.
PE_LABEL_PRIORITY = {
    "GWTC-2.1": ["C01:Mixed"],
    "GWTC-3": ["C01:Mixed"],
    "GWTC-4.1": ["C00:NRSur7dq4", "C00:Mixed"],
    "GWTC-5.0": ["C00:NRSur7dq4", "C00:IMRPhenomXPHM-SpinTaylor"],
}
#: Per-event exceptions. GWTC-5.0 footnote 1: its default model used Mixed
#: samples for four O4b events.
PE_LABEL_OVERRIDE = {
    # GWTC-4.0's O4a list uses Mixed here although an NRSur7dq4 run exists
    "GW230811_032116": "C00:Mixed",
    # GWTC-5.0 footnote 1
    "GW241111_111552": "C00:Mixed",
    "GW241110_124123": "C00:Mixed",
    "GW240925_005809": "C00:Mixed",
    "GW240910_103535": "C00:Mixed",
}

#: Posterior columns kept per event (whichever exist).
PE_COLUMNS = [
    "mass_1_source", "mass_2_source", "mass_ratio", "redshift", "luminosity_distance",
    "mass_1", "mass_2", "chirp_mass", "chirp_mass_source", "total_mass_source",
    "a_1", "a_2", "cos_tilt_1", "cos_tilt_2", "tilt_1", "tilt_2", "chi_eff", "chi_p",
    "final_mass_source", "final_mass_source_non_evolved", "final_spin", "final_spin_non_evolved",
    "network_matched_filter_snr", "network_optimal_snr", "ra", "dec", "theta_jn", "cos_theta_jn",
    "log_likelihood", "log_prior",
]

#: Default PE prior (all LVK releases used here): uniform in detector-frame
#: component masses, spin magnitudes uniform on [0, 0.99], isotropic spin
#: directions, and distance uniform in comoving volume and source-frame time.
PE_SPIN_MAX = 0.99

# ---------------------------------------------------------------------------
# Cosmology: Planck 2015 (TT,TE,EE+lowP+lensing+ext), as LVK's population
# papers assume. The O4 PE runs used LALSuite's version of it.
# ---------------------------------------------------------------------------

H0_PLANCK15 = 67.74           # km/s/Mpc (astropy Planck15)
OM0_PLANCK15 = 0.3075
H0_PLANCK15_LAL = 67.90       # km/s/Mpc (LAL Planck15)
OM0_PLANCK15_LAL = 0.3065

# ---------------------------------------------------------------------------
# Observing runs (GPS start and end; the sensitivity release's official ranges)
# ---------------------------------------------------------------------------

RUNS = {
    "O1": (1126051217, 1137254417),
    "O2": (1164556817, 1187733618),
    "O3a": (1238166018, 1253977218),
    "O3b": (1256655618, 1269363618),
    "O4a": (1368975618, 1389456018),
    "O4b": (1396969218, 1422118818),
}

#: GWOSC "data present" segment lists: which detectors were taking data when.
#: They split the real-injection campaigns (O3, O4) by detector network; the
#: O1-O2 sensitivity estimates are semi-analytic and assume both detectors on.
GWOSC_SEGMENTS_URL = ("https://gwosc.org/timeline/segments/json/{dataset}/{ifo}_DATA/"
                      "{start}/{duration}/")
SEGMENT_DATASETS = {
    "O3a": ("O3a_4KHZ_R1", 1238166018, 1253977218, ("H1", "L1", "V1")),
    "O3b": ("O3b_4KHZ_R1", 1256655618, 1269363618, ("H1", "L1", "V1")),
    "O4a": ("O4a_16KHZ_R1", 1368195220, 1389456018, ("H1", "L1")),
    "O4b": ("O4b_16KHZ_R1", 1396417050, 1422118818, ("H1", "L1", "V1")),
}
SEGMENT_DIR = RAW_DIR / "segments"

# ---------------------------------------------------------------------------
# Analysis settings
# ---------------------------------------------------------------------------

#: Mass ranges for the gaps (labels used in figures; the physics is discussed
#: in the README): the lower gap between the heaviest neutron stars and the
#: lightest black holes, and the pair-instability gap.
LOWER_GAP = (2.5, 5.0)
PISN_GAP = (50.0, 130.0)

#: Posterior samples per event used in the hierarchical likelihood (randomly
#: chosen with a fixed seed). 2,000 reproduces the LVK's own per-event Monte
#: Carlo variances: against the 153 per-event variances stored with the
#: GWTC-4.0 hyperposterior the ratio LVK/ours is 1.03 (5,000 gives 2.5).
N_PE_PER_EVENT = 2000
#: The population's redshift range. The LVK normalises the redshift
#: distribution on 0 < z < 1.9: with that choice our detectable fraction xi
#: equals the GWTC-4.0 file's "selection" to 0.2% at every sample (with
#: z_max = 3 it differs by Z(kappa, 1.9) / Z(kappa, 3), as it should).
#: Rates and the likelihood do not depend on it.
Z_MAX = 1.9
RNG_SEED = 20261210

#: emcee runs: (walkers, steps) per catalogue, run only with ``run.py --emcee``.
#: They are a comparison, not the result: their 90% intervals come out 20-50%
#: too narrow, and longer runs do not help (refine.py's docstring). The walkers
#: start in a small box and need ~2000 steps to spread out; the first 40% of a
#: chain is discarded (infer.load_chain).
CHAINS = {"GWTC-4.0": (48, 6000), "GWTC-5.0": (48, 3500)}

#: Where refine.py's sequential Monte Carlo starts for the final samples:
#: "prior" (tempering from the prior) or "chain" (a mixture fitted to the emcee chain).
SMC_START = "prior"
