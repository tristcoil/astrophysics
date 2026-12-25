"""Project configuration: paths, the event, every analysis setting, and the
published numbers we grade ourselves against.

GW170817 was the first binary neutron star merger seen in gravitational waves.
The signal swept through the LIGO detectors' band for about a minute and a half
and ended at 12:41:04 UTC on 17 August 2017. 1.7 s later the Fermi satellite
recorded a short gamma-ray burst, GRB 170817A, from the same part of the sky,
and that evening telescopes found the glowing debris (the kilonova AT 2017gfo)
beside the galaxy NGC 4993, 40 Mpc away.

Everything in this project is derived from public data. The published values
at the bottom of this file are used only to grade our measurements at the end,
never as inputs to them. The exceptions, which are inputs by design and are
labelled as such, are the host galaxy's measured velocities (the standard-siren
measurement needs a redshift, and we take the one the LIGO/Virgo paper used),
the sky position of the kilonova (the GRB's light-travel correction and the
"known position" parameter estimation need it), and the Milky Way mass used in
the Shapiro-delay test.
"""

from __future__ import annotations

import os
from pathlib import Path

# Worker pools fork after numpy has started its BLAS thread pool; one thread
# per process keeps a 16-core machine shared with other jobs responsive.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

PROJECT_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJECT_DIR / "data"
STRAIN_DIR = DATA_DIR / "strain"          # GWOSC / DCC strain files (HDF5)
FRAME_DIR = DATA_DIR / "frames"           # the glitch-subtracted L1 frame (GWF)
PE_DIR = DATA_DIR / "pe"                  # LIGO/Virgo posterior samples and PSDs
H0_PAPER_DIR = DATA_DIR / "h0_paper"      # data behind the standard-siren paper's figures
GBM_DIR = DATA_DIR / "gbm"                # Fermi GBM trigger and position files
TEST_DIR = DATA_DIR / "test_files"        # small files used only by the self-tests
DERIVED_DIR = DATA_DIR / "derived"        # our own intermediate products (cached)
FIGURE_DIR = PROJECT_DIR / "figures"

MANIFEST_PATH = DATA_DIR / "manifest.json"
RESULTS_PATH = DATA_DIR / "results.json"
EVENT_JSON_PATH = DATA_DIR / "event_GW170817_v3.json"

for _d in (DATA_DIR, STRAIN_DIR, FRAME_DIR, PE_DIR, H0_PAPER_DIR, GBM_DIR, TEST_DIR,
           DERIVED_DIR, FIGURE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------------------------------
# The event
# --------------------------------------------------------------------------

EVENT_NAME = "GW170817"
#: GWOSC's catalogue time for the merger (GPS seconds). Used only to choose
#: which stretch of data to analyse; our own merger times come from the data.
EVENT_GPS = 1187008882.43
#: GPS - UTC on 2017-08-17 (18 leap seconds since 1980).
GPS_MINUS_UTC = 18.0

#: Sky position of the kilonova AT 2017gfo (SSS17a) from Coulter et al. 2017,
#: Science 358, 1556: RA 13h09m48.085s, Dec -23d22m53.343s (J2000). Used as the
#: "known source position" (input, as in the LIGO/Virgo analyses that fixed the
#: sky location) and for the gamma rays' light-travel correction.
SOURCE_RA_DEG = 15.0 * (13.0 + 9.0 / 60.0 + 48.085 / 3600.0)
SOURCE_DEC_DEG = -(23.0 + 22.0 / 60.0 + 53.343 / 3600.0)

DETECTORS = ("H1", "L1", "V1")

#: The three versions of the strain data this project uses. All are 4096 Hz.
#:  - "c00": the low-latency calibration the searches ran on in August 2017
#:    (LIGO DCC P1700337). Contains the Livingston glitch. Used for the search
#:    view: the detection SNRs and the paper's Figure 2.
#:  - "gwtc1": the final (C02) calibration with noise subtraction, as released
#:    with the GWTC-1 catalogue on GWOSC. Hanford's laser-pointing noise has been
#:    subtracted; Livingston still contains the glitch.
#:  - "clean": "gwtc1" for H1 and V1, and for L1 the BayesWave glitch-subtracted
#:    frame (DCC T1700406-v3), which is what GWTC-1's parameter estimation used.
STRAIN_VERSIONS = ("c00", "gwtc1", "clean")
SAMPLE_RATE = 4096
FRAME_SAMPLE_RATE = 16384  # the glitch-subtracted frame is 16 kHz; we decimate it

# --------------------------------------------------------------------------
# Data conditioning
# --------------------------------------------------------------------------

#: Noise spectrum: Welch's method with 16 s segments (0.0625 Hz resolution),
#: median-averaged over the whole stretch so neither the signal nor the glitch
#: can bias it. The signal-free part of the 4096 s gives ~500 segments.
PSD_SEGMENT_S = 16.0
PSD_AVERAGE = "median"
#: Seconds around the merger left out of every noise estimate.
PSD_EXCLUDE_S = (-200.0, 20.0)

#: The searches' window around the Livingston glitch (GWOSC event page, quoting
#: the search configuration): zero the data +/-0.1 s around GPS 1187008881.389
#: with a 0.5 s cosine roll-off on either side -- an "inverse Tukey window".
GLITCH_GPS = 1187008881.389
GATE_ZERO_HALF_S = 0.1
GATE_TAPER_S = 0.5

#: Band of the paper's Figure 2 (time series band-passed 30 Hz - 2 kHz).
FIG2_BAND_HZ = (30.0, 2000.0)

#: Matched filtering / likelihood band. The 2017 searches and first parameter
#: estimation started at 30 Hz; the 2018 re-analysis (GWTC-1) at 23 Hz. We use
#: 23 Hz for our own measurements and show 30 Hz for comparison.
F_LOW_HZ = 23.0
F_LOW_2017_HZ = 30.0
#: Upper limit of the analysis band. TaylorF2 itself stops at the innermost
#: stable circular orbit (~1.6 kHz for this system), below the 4096 Hz data's
#: anti-alias roll-off.
F_HIGH_HZ = 2000.0

#: Length of the data segment the matched filter runs on. The template from
#: 23 Hz lasts ~120 s, so 512 s leaves ample signal-free data on both sides.
FILTER_SEGMENT_S = 512.0
#: Taper (fraction of segment) applied before the FFT.
FILTER_TAPER_ALPHA = 0.02

# --------------------------------------------------------------------------
# Q-transform (time-frequency maps)
# --------------------------------------------------------------------------

Q_VALUE = 32.0              # many cycles per tile: suits a slow chirp
Q_FREQ_RANGE_HZ = (24.0, 512.0)
Q_MISMATCH = 0.2
Q_WINDOW_S = (-70.0, 8.0)   # relative to the merger (to +8 s: the gamma-ray figure needs the 1.7 s after)

# --------------------------------------------------------------------------
# Template bank and parameter estimation
# --------------------------------------------------------------------------

#: Detector-frame chirp mass range of the coarse search (Msun). Wide enough
#: that the answer is found, not assumed.
BANK_MCHIRP_RANGE = (1.0, 1.5)
#: Symmetric mass ratio range of the bank (eta = 0.25 is equal masses;
#: 0.2 corresponds to m2/m1 ~ 0.38).
BANK_ETA_RANGE = (0.20, 0.25)

#: Sampler settings for our own parameter estimation (dynesty).
PE_NLIVE = 1000
PE_DLOGZ = 0.1
PE_SEED = 170817
#: Prior ranges. Spins: |chi| < 0.05 ("low spin", the range of Galactic binary
#: pulsars), the aligned part of an isotropic spin. Each star's tidal
#: deformability flat in [0, 5000] (pe.LAMBDA_MAX), as in the papers.
PE_CHI_MAX = 0.05
PE_DISTANCE_RANGE_MPC = (1.0, 75.0)
#: Relative binning (Zackay, Dai & Venumadhav 2018): bins are chosen so that the
#: phase of any waveform within the prior differs from the fiducial one by less
#: than this many radians across a bin.
RB_EPSILON = 0.03

# --------------------------------------------------------------------------
# Fermi GBM
# --------------------------------------------------------------------------

GBM_TRIGGER = "bn170817529"
GBM_DATE = "170817"
#: The three NaI detectors the GBM team used (Goldstein et al. 2017): the ones
#: facing the source. We check that from the spacecraft attitude ourselves.
GBM_NAI = ("n1", "n2", "n5")
GBM_ALL_NAI = tuple(f"n{i}" for i in "0123456789ab")
GBM_BGO = ("b0", "b1")
#: Energy bands (keV). 50-300 keV is the standard GBM duration band.
GBM_BAND_KEV = (50.0, 300.0)
GBM_SOFT_BAND_KEV = (10.0, 50.0)
GBM_WIDE_BAND_KEV = (10.0, 300.0)
#: Pulse fit: Norris et al. (1996) pulse with peakedness nu = 2, fitted to 32 ms
#: bins; the start of the burst is where the pulse reaches 10% of its peak
#: (both choices from Goldstein et al. 2017).
GBM_PULSE_BIN_S = 0.032
GBM_PULSE_NU = 2.0
GBM_ONSET_FRACTION = 0.1
#: Window fitted (s from the GBM trigger) and the background windows either side.
GBM_FIT_WINDOW_S = (-4.5, 4.5)
GBM_BKG_WINDOWS_S = ((-40.0, -5.0), (5.0, 40.0))
GBM_BKG_ORDER = 2
#: Display binning of the light curves.
GBM_DISPLAY_BIN_S = 0.256

# --------------------------------------------------------------------------
# Standard siren inputs (from the LIGO/Virgo standard-siren paper; inputs, not
# results). Abbott et al. 2017, Nature 551, 85 (arXiv:1710.05835), Methods.
# --------------------------------------------------------------------------

#: Recession velocity of NGC 4993's galaxy group in the CMB frame, from the
#: 2MASS group catalogue (Crook et al. 2007), and its standard error.
V_RECESSION_KMS = 3327.0
V_RECESSION_ERR_KMS = 72.0
#: Peculiar velocity of the group from the 6dF velocity field (Springob et al.
#: 2014), 310 +/- 69 km/s; the paper adopted a conservative 150 km/s.
V_PECULIAR_KMS = 310.0
V_PECULIAR_ERR_KMS = 150.0
V_PECULIAR_STAT_ERR_KMS = 69.0
#: Flat prior range on the true peculiar velocity.
V_PECULIAR_PRIOR_KMS = (-1000.0, 1000.0)
#: Alternative Hubble velocity from the 2M++ reconstruction (Carrick et al.
#: 2015), quoted in the same paper as a cross-check.
V_HUBBLE_2MPP_KMS = 3047.0
V_HUBBLE_2MPP_ERR_KMS = 150.0
#: H0 grid (km/s/Mpc) and prior p(H0) ~ 1/H0 ("flat in log").
H0_GRID = (10.0, 250.0, 4801)

#: The jet's viewing angle from radio imaging (Hotokezaka et al. 2019,
#: arXiv:1806.10596): hydrodynamic jet simulations fitted to the afterglow and
#: VLBI centroid motion give 0.25 < theta_obs * (d / 41 Mpc) < 0.45 rad.
JET_THETA_D_BAND = (0.25, 0.45)
JET_D_REF_MPC = 41.0

#: TaylorF2 carries only the leading-order ("Newtonian") amplitude; models with
#: higher-order amplitude terms (IMRPhenomD/Pv2_NRTidal, used for the released
#: samples) are ~3-4% quieter at 150-400 Hz. Fitting TaylorF2 to such a signal
#: places the source this factor farther away (measured with LALSuite and our
#: noise spectra by crosscheck_lal.py, check 5; siren.py prefers that file's value).
TAYLORF2_DISTANCE_FACTOR = 1.0284

#: H0 from this atlas's own projects, for the comparison bands. The values are
#: recorded here because the sibling projects' data/ folders are not in git;
#: siren.py re-reads their results.json when present and says which it used.
SIBLING_H0 = {
    "D1": dict(label="D1: Cepheid-calibrated supernovae", value=73.55, error=1.02,
               path="05-supernova-cosmology/data/results.json",
               value_keys=("calibrated", "H0", "mean"), error_keys=("calibrated", "H0", "std")),
    "D3": dict(label="D3: Planck CMB (LCDM fit)", value=66.66, error=0.90,
               path="09-planck-cmb/data/results.json",
               value_keys=("fit", "derived", "H0", "value"), error_keys=("fit", "derived", "H0", "error")),
}

# --------------------------------------------------------------------------
# Fundamental physics
# --------------------------------------------------------------------------

#: The joint GW-GRB paper's conservative distance for the speed bound: the
#: lower end of the 90% credible interval of the GW-only distance (26 Mpc).
#: We also compute it from our own posterior.
SPEED_TEST_DISTANCE_MPC = 26.0
#: Intrinsic emission delays allowed: the gamma rays left between 0 s and 10 s
#: after the merger (Abbott et al. 2017, ApJL 848, L13, Section 4.1).
EMISSION_DELAY_RANGE_S = (0.0, 10.0)
#: Shapiro-delay test: Milky Way treated as a point mass of 2.5e11 Msun (the 95%
#: lower bound on the mass within 100 kpc, Gibbons et al. 2014 via Bland-Hawthorn
#: & Gerhard 2016) and only the path outside 100 kpc counted (input, as in L13).
SHAPIRO_MW_MASS_MSUN = 2.5e11
SHAPIRO_R_MIN_KPC = 100.0

# --------------------------------------------------------------------------
# Published values -- used only to grade our results
# --------------------------------------------------------------------------

#: Abbott et al. 2017, "GW170817: Observation of Gravitational Waves from a
#: Binary Neutron Star Inspiral", PRL 119, 161101 (arXiv:1710.05832).
PRL = {
    "citation": "Abbott et al. 2017, PRL 119, 161101",
    # "The combined SNR of GW170817 is estimated to be 32.4, with values 18.8,
    # 26.4, and 2.0 in the LIGO-Hanford, LIGO-Livingston, and Virgo data".
    "network_snr": 32.4, "snr": {"H1": 18.8, "L1": 26.4, "V1": 2.0},
    # "constrain the chirp mass in the detector frame to be 1.1977 +0.0008 -0.0003"
    "mchirp_det": 1.1977, "mchirp_det_plus": 0.0008, "mchirp_det_minus": 0.0003,
    "mchirp_src": 1.188, "mchirp_src_plus": 0.004, "mchirp_src_minus": 0.002,
    # "The luminosity distance to the source is 40 +8 -14 Mpc" (90%).
    "distance_mpc": 40.0, "distance_plus": 8.0, "distance_minus": 14.0,
    # Horizons (SNR 8, optimally oriented BNS): "218 Mpc and 107 Mpc, while for
    # Virgo the horizon was 58 Mpc"; noise subtraction raised H1's "by 26%".
    "horizon_mpc": {"L1": 218.0, "H1": 107.0, "V1": 58.0},
    "h1_cleaning_gain": 0.26,
    # "~100 s (calculated starting from 24 Hz)" and "the ~3000 cycles".
    "duration_from_24hz_s": 100.0, "cycles": 3000,
    # Sky areas (90%): 190 deg2 (BAYESTAR, H+L), 31 deg2 (BAYESTAR, H+L+V),
    # 28 deg2 (LALInference, H+L+V).
    "area_hl_deg2": 190.0, "area_hlv_deg2": 31.0, "area_lalinf_deg2": 28.0,
    # "cos theta_JN <= -0.54, and the viewing angle Theta <= 56 deg" (90%).
    "cos_theta_jn_max": -0.54, "viewing_angle_max_deg": 56.0,
    # The glitch: "1.1 s before the coalescence time", saturation "less than 5 ms".
    "glitch_before_merger_s": 1.1,
}

#: GWTC-1 (Abbott et al. 2019, PRX 9, 031040) via the GWOSC event record.
GWTC1 = {
    "citation": "GWTC-1, Abbott et al. 2019, PRX 9, 031040",
    "network_snr_gstlal": 33.0, "network_snr_pycbc": 30.9,
    "area_deg2": 16.0,
    "distance_mpc": 40.0, "distance_plus": 7.0, "distance_minus": 15.0,
}

#: Abbott et al. 2019, "Properties of the binary neutron star merger GW170817",
#: PRX 9, 011001 (arXiv:1805.11579), PhenomPNRT, sky fixed to the kilonova.
PRX = {
    "citation": "Abbott et al. 2019, PRX 9, 011001",
    "distance_high_spin": (41.0, 6.0, 12.0),   # median, +90%, -90% (Mpc)
    "distance_low_spin": (39.0, 7.0, 14.0),
    "h0": (70.0, 13.0, 7.0),                   # MAP, +68.3%, -68.3%
    "theta_jn_high_spin_deg": (152.0, 21.0, 27.0),
    # Table II (PhenomPNRT; median +95% -5%, or one-sided 90% ranges).
    "theta_jn_low_spin_deg": (146.0, 25.0, 27.0),
    "mchirp_det_low_spin": (1.1975, 0.0001, 0.0001),
    "mchirp_det_high_spin": (1.1976, 0.0004, 0.0002),
    "mchirp_src": (1.186, 0.001, 0.001),
    "m1_low_spin_range": (1.36, 1.60), "m2_low_spin_range": (1.16, 1.36),
    "q_low_spin_range": (0.73, 1.00), "q_high_spin_range": (0.53, 1.00),
    "chi_eff_low_spin": (0.00, 0.02, 0.01),
    # flat prior in Lambda-tilde: symmetric 90% and 90% HPD (low spin); 90% UL (high)
    "lambda_tilde_low_spin_symmetric": (300.0, 500.0, 190.0),
    "lambda_tilde_low_spin_hpd": (300.0, 420.0, 230.0),
    "lambda_tilde_high_spin_range": (0.0, 630.0),
    # Table IV, low spin, TaylorF2 (the model we use): Lambda-tilde with a flat
    # prior, symmetric 90% and HPD; q range; theta_JN (median +95% -5%).
    "lambda_tilde_taylorf2_low_spin_symmetric": (340.0, 580.0, 240.0),
    "lambda_tilde_taylorf2_low_spin_hpd": (340.0, 490.0, 290.0),
    "q_taylorf2_low_spin_range": (0.72, 1.00),
    "theta_jn_taylorf2_low_spin_deg": (146.0, 24.0, 28.0),
    # "NRTidal models have 90% upper limits that are about 20%-30% lower than the
    # TaylorF2 results" -- the model we use is TaylorF2.
}

#: Abbott et al. 2017, "Gravitational Waves and Gamma-Rays from a Binary
#: Neutron Star Merger: GW170817 and GRB 170817A", ApJL 848, L13
#: (arXiv:1710.05834).
GRB_PAPER = {
    "citation": "Abbott et al. 2017, ApJL 848, L13",
    "t0_gw_gps": 1187008882.430, "t0_gw_err": 0.002,
    "onset_rel_t0gbm_s": -0.310, "onset_err_s": 0.048,
    "fermi_ahead_of_geocentre_s": 0.003176,
    "delay_s": 1.74, "delay_err_s": 0.05,
    "dv_lower": -3e-15, "dv_upper": 7e-16,
    "dgamma_lower": -2.6e-7, "dgamma_upper": 1.2e-6,
}

#: Goldstein et al. 2017, "An Ordinary Short Gamma-Ray Burst with Extraordinary
#: Implications: Fermi-GBM Detection of GRB 170817A", ApJL 848, L14
#: (arXiv:1710.05446), Section 4.5 and Section 3.
GBM_PAPER = {
    "citation": "Goldstein et al. 2017, ApJL 848, L14",
    "t_peak_ms": (-114.0, 45.0), "sigma_rise_ms": (129.0, 54.0),
    "sigma_decay_ms": (306.0, 64.0), "t_start_ms": (-310.0, 48.0),
    "t90_s": (2.0, 0.5), "t90_start_s": -0.192,
}

#: Abbott et al. 2017, "A gravitational-wave standard siren measurement of the
#: Hubble constant", Nature 551, 85 (arXiv:1710.05835) and its data release
#: (LIGO-P1700296). MAP and minimal 68.3% interval unless stated.
H0_PAPER = {
    "citation": "Abbott et al. 2017, Nature 551, 85",
    "h0_map": 70.0, "h0_plus": 12.0, "h0_minus": 8.0,
    "h0_median": 74.0, "h0_median_plus": 16.0, "h0_median_minus": 8.0,
    "h0_mean": 78.0, "h0_sd": 15.0,
    "v_hubble": 3017.0, "v_hubble_err": 166.0,
    # GW-only distance with the sky fixed to the counterpart.
    "distance_map": 43.8, "distance_plus": 2.9, "distance_minus": 6.9,
    "cos_iota_map": -0.974, "cos_iota_68": (-1.00, -0.81),
    # Extended Data Table 1 (TeX macros of arXiv:1710.05835): (centre, +, -).
    "h0_map_90": (70.0, 28.0, 11.0), "h0_median_90": (74.0, 33.0, 12.0),
    "distance_median_68": (41.1, 4.0, 7.3),
    "cos_iota_map_68": (-0.974, 0.164, 0.026), "cos_iota_median_68": (-0.88, 0.18, 0.09),
    "iota_deg_median_68": (152.0, 14.0, 17.0),
    # Robustness variants: a prior flat in redshift instead of d^2, and a 250 km/s
    # peculiar-velocity uncertainty instead of 150 km/s.
    "flat_z_map_68": (71.0, 23.0, 9.0), "flat_z_median_68": (81.0, 27.0, 13.0),
    "vp250_map_68": (70.0, 14.0, 9.0), "vp250_median_68": (74.0, 16.0, 9.0),
    # "the maximum a posteriori distance ... of 43.8 Mpc corresponds to H0 = 68.9"
    "h0_at_map_distance": 68.9,
}

#: Hotokezaka et al. 2019 (arXiv:1806.10596, as posted): medians and symmetric
#: 68% intervals for H0 with the PhenomPNRT high-spin samples.
JET_PAPER = {
    "citation": "Hotokezaka et al. 2019 (arXiv:1806.10596)",
    "h0_gw_only_high_spin": (74.0, 15.0, 8.0),
    "h0_gw_only_low_spin": (78.0, 20.0, 10.0),
    "h0_hydro_jet": (68.9, 4.6, 4.5),
}

GWOSC_ACKNOWLEDGEMENT = (
    "This research has made use of data or software obtained from the "
    "Gravitational Wave Open Science Center (gwosc.org), a service of the LIGO "
    "Scientific Collaboration, the Virgo Collaboration, and KAGRA."
)
FERMI_ACKNOWLEDGEMENT = (
    "Fermi GBM data from the HEASARC, operated by NASA's Goddard Space Flight Center."
)
