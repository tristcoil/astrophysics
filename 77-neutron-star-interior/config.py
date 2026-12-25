"""Project configuration: paths, every data source, and every tunable choice.

C8 asks what is inside a neutron star. It combines four kinds of real data:

* NICER's mass-radius posterior samples for seven millisecond pulsars, from
  both analysis teams (Amsterdam X-PSI and Illinois-Maryland) where both exist;
* the heaviest radio-timed pulsar masses;
* GW170817's tidal deformability (LIGO/Virgo posterior samples);
* the Jodrell Bank Glitch Catalogue, with the ATNF catalogue for spin-down.

Equations of state come from Read et al. (2009)'s piecewise polytropes and from
the tabulated equations of state shipped with LALSuite (the tables Read et al.
fitted, plus modern unified ones). Every download is pinned to a URL and
recorded with its SHA-256 in ``data/manifest.json``.
"""

from __future__ import annotations

from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJECT_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
EXTRACT_DIR = DATA_DIR / "extracted"
DERIVED_DIR = DATA_DIR / "derived"
FIGURE_DIR = PROJECT_DIR / "figures"
MANIFEST_PATH = DATA_DIR / "manifest.json"
RESULTS_PATH = DATA_DIR / "results.json"

for _d in (DATA_DIR, RAW_DIR, EXTRACT_DIR, DERIVED_DIR, FIGURE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

#: A plain client name: some archives refuse a missing or browser-like UA.
USER_AGENT = "astro-atlas-client/1.0 (neutron-star-interior)"


def zenodo(record: int, name: str) -> str:
    return f"https://zenodo.org/records/{record}/files/{name}?download=1"


# --- Downloads -------------------------------------------------------------------
#
# Each entry: local path under data/raw, URL, and a short provenance note.
# ``optional`` files are skipped by ``fetch_data.py --core``.

DOWNLOADS: list[dict] = [
    # NICER, PSR J0030+0451
    dict(path="nicer/J0030_riley2019/A_NICER_VIEW_OF_PSR_J0030p0451.tar.gz",
         url=zenodo(7096789, "A_NICER_VIEW_OF_PSR_J0030p0451.tar.gz"),
         note="Riley et al. 2019 (X-PSI), MultiNest runs for every model (2022 re-upload)"),
    dict(path="nicer/J0030_miller2019/J0030_3spot_RM.txt",
         url=zenodo(3473466, "J0030_3spot_RM.txt"),
         note="Miller et al. 2019, three-oval model: R, M samples"),
    dict(path="nicer/J0030_miller2019/J0030_2spot_RM.txt",
         url=zenodo(3473466, "J0030_2spot_RM.txt"),
         note="Miller et al. 2019, two-oval model: R, M samples"),
    dict(path="nicer/J0030_oconnor2026/datafiles.zip",
         url=zenodo(24514665, "datafiles.zip"),
         note="O'Connor et al. 2026 reproduction package: M-R samples of every J0030 analysis "
              "(incl. Vinciguerra+2024 and the six-year update, whose own archives are 7-16 GB)"),
    dict(path="nicer/J0030_kini2026/weighted_samples_PDTU.txt",
         url=zenodo(18741942, "weighted_samples_PDTU.txt"),
         note="Kini et al. 2026 (X-PSI), six years of NICER data, PDT-U: weight, M, R"),
    dict(path="nicer/J0030_kini2026/contours_PDTU_MR_68.txt",
         url=zenodo(18741942, "contours_PDTU_MR_68.txt"),
         note="Kini et al. 2026, 68% M-R contour"),
    dict(path="nicer/J0030_kini2026/contours_PDTU_MR_95.txt",
         url=zenodo(18741942, "contours_PDTU_MR_95.txt"),
         note="Kini et al. 2026, 95% M-R contour"),
    # NICER, PSR J0740+6620
    dict(path="nicer/J0740_riley2021/STU_NICERxXMM_FIH_run11.tar.gz",
         url=zenodo(7096886, "STU_NICERxXMM_FIH_run11.tar.gz"),
         note="Riley et al. 2021 (X-PSI), headline ST-U NICER x XMM run"),
    dict(path="nicer/J0740_miller2021/NICER+XMM-relative_J0740_RM.txt",
         url=zenodo(4670689, "NICER+XMM-relative_J0740_RM.txt"),
         note="Miller et al. 2021, NICER + XMM with relative calibration freedom"),
    dict(path="nicer/J0740_miller2021/NICER+XMM_J0740_RM.txt",
         url=zenodo(4670689, "NICER+XMM_J0740_RM.txt"),
         note="Miller et al. 2021, NICER + XMM, nominal calibration"),
    dict(path="nicer/J0740_salmi2024/mr_samples_and_contours.tar.gz",
         url=zenodo(10519473, "mr_samples_and_contours.tar.gz"),
         note="Salmi et al. 2024 (X-PSI), 3.6 yr of NICER data"),
    dict(path="nicer/J0740_dittmann2024/J0740_NICERXMM_full_mr.txt",
         url=zenodo(10215109, "J0740_NICERXMM_full_mr.txt"),
         note="Dittmann et al. 2024, NICER + XMM, full data set"),
    # NICER, PSR J0437-4715
    dict(path="nicer/J0437_choudhury2024/headline_result_samples_and_contours.tar.gz",
         url=zenodo(13766753, "headline_result_samples_and_contours.tar.gz"),
         note="Choudhury et al. 2024 (X-PSI), headline run"),
    dict(path="nicer/J0437_miller2026/J0437_NICER_RM.txt",
         url=zenodo(17833896, "J0437_NICER_RM.txt"),
         note="Miller, Dittmann, Holt et al. 2026, three circular spots"),
    dict(path="nicer/J0437_stammler2026/J0437_MR_headline_samples_and_contours.tar.gz",
         url=zenodo(23041300, "J0437_MR_headline_samples_and_contours.tar.gz"),
         note="Stammler et al. 2026 (X-PSI), far-UV to hard X-ray pulse profiles"),
    # NICER, PSR J1231-1411
    dict(path="nicer/J1231_salmi2024/mr_samples_and_contours.tar.gz",
         url=zenodo(13358349, "mr_samples_and_contours.tar.gz"),
         note="Salmi et al. 2024 (X-PSI), 'a complex case'"),
    # NICER, PSR J0614-3329
    dict(path="nicer/J0614_mauviard2025/Headline_Contours_and_Samples.tar.gz",
         url=zenodo(17380576, "Headline_Contours_and_Samples.tar.gz"),
         note="Mauviard et al. 2025 (X-PSI), edge-on 1.4 Msun pulsar"),
    dict(path="nicer/J0614_miller2026/J0614_NICER_rm.txt",
         url=zenodo(22131748, "J0614_NICER_rm.txt"),
         note="Miller, Dittmann, Holt et al. 2026, three circular spots"),
    # NICER, PSR J1614-2230 and PSR J2124-3358
    dict(path="nicer/J1614_mauviard2026/MR_samples_and_contours_J1614.tar.gz",
         url=zenodo(22163155, "MR_samples_and_contours_J1614.tar.gz"),
         note="Mauviard et al. 2026 (X-PSI), massive and compact"),
    dict(path="nicer/J2124_gonzalez2026/mass_radius_contours.zip",
         url=zenodo(20640366, "mass_radius_contours.zip"),
         note="Gonzalez-Caniulef et al. 2026, helium atmosphere (contours only)"),
    # Radio timing: J0740+6620's mass
    dict(path="masses/fonseca2021/gridPDFs.J0740+6620.ModelAveraged.npz",
         url=zenodo(4773599, "gridPDFs.J0740+6620.ModelAveraged.npz"),
         note="Fonseca et al. 2021: model-averaged grid PDFs of J0740+6620's masses"),
    dict(path="masses/fonseca2021/README",
         url=zenodo(4773599, "README"),
         note="Fonseca et al. 2021: README of the PDF release"),
    # GW170817
    dict(path="gw/P1800061/low_spin_PhenomPNRT_posterior_samples.dat.gz",
         url="https://dcc.ligo.org/public/0150/P1800061/011/low_spin_PhenomPNRT_posterior_samples.dat.gz",
         note="LVK 2019 (PRX 9, 011001): low-spin PhenomPNRT posterior samples"),
    dict(path="gw/P1800061/high_spin_PhenomPNRT_posterior_samples.dat.gz",
         url="https://dcc.ligo.org/public/0150/P1800061/011/high_spin_PhenomPNRT_posterior_samples.dat.gz",
         note="LVK 2019: high-spin PhenomPNRT posterior samples"),
    dict(path="gw/P1800370/GW170817_GWTC-1.hdf5",
         url="https://dcc.ligo.org/public/0157/P1800370/005/GW170817_GWTC-1.hdf5",
         note="GWTC-1 sample release for GW170817"),
    dict(path="gw/P1800115/EoS-insensitive_posterior_samples.dat",
         url="https://dcc.ligo.org/public/0152/P1800115/012/EoS-insensitive_posterior_samples.dat",
         note="LVK 2018 (PRL 121, 161101): radii from EOS-insensitive relations"),
    dict(path="gw/P1800115/Parametrized-EoS_maxmass_EoS_samples.dat",
         url="https://dcc.ligo.org/public/0152/P1800115/012/Parametrized-EoS_maxmass_EoS_samples.dat",
         note="LVK 2018: spectral EOS parameters (with the 1.97 Msun constraint)"),
    dict(path="gw/P1800115/Parametrized-EoS_maxmass_posterior_samples.dat",
         url="https://dcc.ligo.org/public/0152/P1800115/012/Parametrized-EoS_maxmass_posterior_samples.dat",
         note="LVK 2018: masses, Lambdas and radii for the same samples"),
    dict(path="gw/P1800115/Parametrized-EoS_nomaxmass_EoS_samples.dat",
         url="https://dcc.ligo.org/public/0152/P1800115/012/Parametrized-EoS_nomaxmass_EoS_samples.dat",
         note="LVK 2018: spectral EOS parameters (no maximum-mass constraint)"),
    dict(path="gw/P1800115/Parametrized-EoS_nomaxmass_posterior_samples.dat",
         url="https://dcc.ligo.org/public/0152/P1800115/012/Parametrized-EoS_nomaxmass_posterior_samples.dat",
         note="LVK 2018: masses, Lambdas and radii (no maximum-mass constraint)"),
    dict(path="gw/P1800115/Pressure_density_credible_levels.dat",
         url="https://dcc.ligo.org/public/0152/P1800115/012/Pressure_density_credible_levels.dat",
         note="LVK 2018: pressure-density credible levels"),
    # Equations of state
    dict(path="eos/read2009/0812.2163.tar.gz",
         url="https://arxiv.org/e-print/0812.2163",
         note="Read, Lackey, Owen & Friedman 2009: TeX source (Table III parameters)"),
    # Glitches
    dict(path="glitches/jbgc_gTable.html",
         url="https://www.jb.man.ac.uk/pulsar/glitches/gTable.html",
         note="Jodrell Bank Glitch Catalogue (Basu et al. 2022 and updates)", volatile=True),
    dict(path="glitches/atnf_glitchTbl.html",
         url="https://www.atnf.csiro.au/research/pulsar/psrcat/glitchTbl.html",
         note="ATNF Pulsar Catalogue glitch table (cross-check)", volatile=True),
]

# --- LALSuite tabulated equations of state ------------------------------------------
#
# Two columns: pressure and energy density, both in geometric units (m^-2).
# The Read et al. (2009) candidates are the original tables they fitted; the
# others are modern "unified" equations of state with a consistent crust.

LALSUITE_RAW = ("https://git.ligo.org/lscsoft/lalsuite/-/raw/{commit}/lalsimulation/lib/"
                "LALSimNeutronStarEOS_{name}.dat.gz")
#: Pinned commit of lalsuite (resolved by fetch_data.py on first run and recorded).
LALSUITE_REF = "master"

#: Every candidate EOS of Read et al. (2009) Table III -> its LALSuite table.
READ2009_LAL = {
    "PAL6": "PAL6", "SLy": "SLY", "AP1": "AP1", "AP2": "AP2", "AP3": "AP3", "AP4": "AP4",
    "FPS": "FPS", "WFF1": "WFF1", "WFF2": "WFF2", "WFF3": "WFF3", "BBB2": "BBB2",
    "BPAL12": "BPAL12", "ENG": "ENG", "MPA1": "MPA1", "MS1": "MS1", "MS2": "MS2",
    "MS1b": "MS1B", "PS": "PS", "GS1": "GS1", "GS2": "GS2", "BGN1H1": "BGN1H1",
    "GNH3": "GNH3", "H1": "H1", "H2": "H2", "H3": "H3", "H4": "H4", "H5": "H5", "H6": "H6",
    "H7": "H7", "PCL2": "PCL2", "ALF1": "ALF1", "ALF2": "ALF2", "ALF3": "ALF3", "ALF4": "ALF4",
}

#: The "dozen" named equations of state, softest to stiffest-ish, with the
#: physics each represents. Keys are LALSuite names; ``read`` is the name in
#: Read et al. (2009) Table III where it exists.
NAMED_EOS = {
    "PAL6":     dict(read="PAL6", label="PAL6", kind="nucleons (schematic potential)"),
    "FPS":      dict(read="FPS", label="FPS", kind="nucleons (Skyrme-like)"),
    "WFF1":     dict(read="WFF1", label="WFF1", kind="nucleons (variational, AV14+UVII)"),
    "SLY":      dict(read="SLy", label="SLy", kind="nucleons (Skyrme, unified crust)"),
    "AP4":      dict(read="AP4", label="APR4", kind="nucleons (variational, AV18+UIX)"),
    "ENG":      dict(read="ENG", label="ENG", kind="nucleons (Dirac-Brueckner-HF)"),
    "MPA1":     dict(read="MPA1", label="MPA1", kind="nucleons (Dirac-Brueckner-HF)"),
    "MS1":      dict(read="MS1", label="MS1", kind="nucleons (relativistic mean field)"),
    "H4":       dict(read="H4", label="H4", kind="hyperons (relativistic mean field)"),
    "GNH3":     dict(read="GNH3", label="GNH3", kind="hyperons (relativistic mean field)"),
    "ALF2":     dict(read="ALF2", label="ALF2", kind="hybrid: nucleons + quark matter"),
    "BGN1H1":   dict(read="BGN1H1", label="BGN1H1", kind="hyperons"),
    "PS":       dict(read="PS", label="PS", kind="pion condensate"),
}

#: Modern unified tables (same core, different crusts; or BSk unified models).
MODERN_EOS = {
    "BSK20": dict(label="BSk20", kind="nucleons (Brussels-Montreal, unified)"),
    "BSK21": dict(label="BSk21", kind="nucleons (Brussels-Montreal, unified)"),
    "SLY4": dict(label="SLy4", kind="nucleons (Skyrme)"),
    "GPPVA_DD2_BSK24": dict(label="DD2 (BSk24 crust)", kind="nucleons (density-dependent RMF)"),
    "SKI2": dict(label="SkI2", kind="nucleons (Skyrme)"),
    "SKI2_BSK24": dict(label="SkI2 (BSk24 crust)", kind="same core, other crust"),
    "SLY230A": dict(label="SLy230a", kind="nucleons (Skyrme)"),
    "SLY230A_BSK24": dict(label="SLy230a (BSk24 crust)", kind="same core, other crust"),
    "APR": dict(label="APR", kind="nucleons (another APR table)"),
}

# --- Physical constants (CODATA 2018 / IAU 2015, as in astropy) --------------------

G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
MSUN_G = 1.98840987e33  # IAU 2015 nominal G M_sun / G (astropy's M_sun)
GM_SUN_CGS = 1.3271244e26  # IAU 2015 nominal solar mass parameter, cm^3 s^-2
MEV_FM3_TO_CGS = 1.602176634e33  # 1 MeV/fm^3 in erg/cm^3 (= dyn/cm^2)
M_NEUTRON_G = 1.67492749804e-24
M_BARYON_G = 1.66e-24  # Read et al. 2009 / LALSuite convention for rest-mass density

# --- NICER mass-radius posteriors -----------------------------------------------------
#
# One entry per published analysis. ``file`` is (raw path, archive member or None);
# ``cols`` names the columns (w = weight; Illinois-Maryland files are R, M[, w],
# X-PSI files [w,] M, R). ``published`` holds the paper's median and 68% interval
# (+/-) for the equatorial radius (km) and mass (Msun), checked against the
# paper's TeX. ``team``: "X-PSI" = the Amsterdam-led group (Riley, Watts et al.),
# "IM" = Illinois-Maryland (Miller, Lamb, Dittmann et al.).

NICER_SOURCES: list[dict] = [
    # PSR J0030+0451: isolated, mass unknown
    dict(key="J0030_riley19", psr="J0030+0451", team="X-PSI", paper="Riley+2019",
         model="ST+PST, NICER", arxiv="1912.05702",
         file=("nicer/J0030_riley2019/A_NICER_VIEW_OF_PSR_J0030p0451.tar.gz",
               "A_NICER_VIEW_OF_PSR_J0030p0451/ST_PST/ST_PST__M_R.txt"),
         cols=("w", "lnl", "m", "r"), published=dict(r=(12.71, 1.14, 1.19), m=(1.34, 0.15, 0.16))),
    dict(key="J0030_miller19", psr="J0030+0451", team="IM", paper="Miller+2019",
         model="three ovals, NICER", arxiv="1912.05705",
         file=("nicer/J0030_miller2019/J0030_3spot_RM.txt", None),
         cols=("r", "m"), published=dict(r=(13.02, 1.24, 1.06), m=(1.44, 0.15, 0.14))),
    dict(key="J0030_vinciguerra24_stpdt", psr="J0030+0451", team="X-PSI", paper="Vinciguerra+2024",
         model="ST+PDT, NICER+XMM", arxiv="2308.09469",
         file=("nicer/J0030_oconnor2026/datafiles.zip", "ST_PDT"),
         cols=("m", "r"), published=dict(r=(11.71, 0.88, 0.83), m=(1.40, 0.13, 0.12))),
    dict(key="J0030_vinciguerra24_pdtu", psr="J0030+0451", team="X-PSI", paper="Vinciguerra+2024",
         model="PDT-U, NICER+XMM", arxiv="2308.09469",
         file=("nicer/J0030_oconnor2026/datafiles.zip", "PDT_U"),
         cols=("m", "r"), published=dict(r=(14.44, 0.88, 1.05), m=(1.70, 0.18, 0.19))),
    dict(key="J0030_kini26", psr="J0030+0451", team="X-PSI", paper="Kini+2026",
         model="PDT-U, 6 yr NICER", arxiv="2602.23743",
         file=("nicer/J0030_kini2026/weighted_samples_PDTU.txt", None),
         cols=("w", "m", "r"), published=dict(r=(12.68, 1.31, 1.04), m=(1.43, 0.20, 0.17))),
    # PSR J0740+6620: 2.08 Msun, mass from radio timing (in the NICER priors)
    dict(key="J0740_riley21", psr="J0740+6620", team="X-PSI", paper="Riley+2021",
         model="ST-U, NICER x XMM (run11: 4k-live-point rerun)", arxiv="2105.06980",
         file=("nicer/J0740_riley2021/STU_NICERxXMM_FIH_run11.tar.gz",
               "STU_NICERxXMM_FIH_run11/samples/nlive4000_eff0.1_noCONST_noMM_noIS_tol-1.txt"),
         cols=("w", "lnl", "m", "r"), published=dict(r=(12.39, 1.30, 0.98), m=(2.072, 0.067, 0.066))),
    dict(key="J0740_miller21", psr="J0740+6620", team="IM", paper="Miller+2021",
         model="NICER+XMM", arxiv="2105.06979",
         file=("nicer/J0740_miller2021/NICER+XMM_J0740_RM.txt", None),
         cols=("r", "m", "w"), published=dict(r=(13.713, 2.613, 1.504), m=(2.062, 0.090, 0.091))),
    dict(key="J0740_salmi24", psr="J0740+6620", team="X-PSI", paper="Salmi+2024",
         model="ST-U, 3.6 yr NICER x XMM", arxiv="2406.14466",
         file=("nicer/J0740_salmi2024/mr_samples_and_contours.tar.gz",
               "mr_samples_and_contours/J0740_gamma_NxX_lp40k_se001_wmrsamples.dat"),
         cols=("w", "m", "r"), published=dict(r=(12.49, 1.28, 0.88), m=(2.073, 0.069, 0.069))),
    dict(key="J0740_dittmann24", psr="J0740+6620", team="IM", paper="Dittmann+2024",
         model="NICER+XMM, full data", arxiv="2406.14467",
         file=("nicer/J0740_dittmann2024/J0740_NICERXMM_full_mr.txt", None),
         cols=("r", "m", "w"), published=dict(r=(12.92, 2.09, 1.13), m=(2.066, 0.089, 0.090))),
    # PSR J0437-4715: nearest and brightest, 1.418 Msun from radio timing
    dict(key="J0437_choudhury24", psr="J0437-4715", team="X-PSI", paper="Choudhury+2024",
         model="CST+PDT, NICER", arxiv="2407.06789",
         file=("nicer/J0437_choudhury2024/headline_result_samples_and_contours.tar.gz",
               "headline_result_samples_and_contours/samples/"
               "J0437_3C50_BKG_AGN_hiMN_lowXPSI_wmrsamples.dat"),
         cols=("w", "m", "r"), published=dict(r=(11.36, 0.95, 0.63), m=(1.418, 0.037, 0.037))),
    dict(key="J0437_stammler26", psr="J0437-4715", team="X-PSI", paper="Stammler+2026",
         model="ST+PDT, NICER+XMM+NuSTAR+HST", arxiv="2610.41846",
         file=("nicer/J0437_stammler2026/J0437_MR_headline_samples_and_contours.tar.gz",
               "J0437_MR_headline_samples_and_contours/J0437_MR_post_equal_weights.dat"),
         cols=("m", "r"), published=dict(r=(11.35, 0.40, 0.39), m=(1.377, 0.038, 0.034))),
    dict(key="J0437_miller26", psr="J0437-4715", team="IM", paper="Miller+2026",
         model="three spots + power law, NICER", arxiv="2512.08790",
         file=("nicer/J0437_miller2026/J0437_NICER_RM.txt", None),
         cols=("r", "m", "w"), published=dict(r=(14.117, 1.368, 2.237), m=(1.429, 0.044, 0.044))),
    # PSR J0614-3329: 1.44 Msun
    dict(key="J0614_mauviard25", psr="J0614-3329", team="X-PSI", paper="Mauviard+2025",
         model="ST+PDT, NICER+XMM", arxiv="2506.14883",
         file=("nicer/J0614_mauviard2025/Headline_Contours_and_Samples.tar.gz",
               "Headline_Contours_and_Samples/samples/"
               "J0614_ST+PDT_Headline_MR_samples_post_equal_weights.dat"),
         cols=("m", "r"), published=dict(r=(10.29, 1.01, 0.86), m=(1.44, 0.06, 0.07))),
    dict(key="J0614_miller26", psr="J0614-3329", team="IM", paper="Miller+2026b",
         model="three spots, NICER", arxiv="2609.00965",
         file=("nicer/J0614_miller2026/J0614_NICER_rm.txt", None),
         cols=("r", "m", "w"), published=dict(r=(11.16, 1.61, 1.28), m=(1.436, 0.072, 0.070))),
    # PSR J1614-2230: 1.937 Msun (NANOGrav 15-yr)
    dict(key="J1614_mauviard26", psr="J1614-2230", team="X-PSI", paper="Mauviard+2026",
         model="ST-U, NICER+XMM+Chandra", arxiv="2609.00172",
         file=("nicer/J1614_mauviard2026/MR_samples_and_contours_J1614.tar.gz",
               "J1614_STU_40kLP_0p03SE_0p1ET_mrsamples_post_equal_weights"),
         cols=("m", "r"), published=dict(r=(10.06, 1.25, 0.87), m=(1.937, 0.012, 0.013))),
    # PSR J1231-1411: shown, never used (its headline radius prior is itself an
    # EOS posterior, and the uniform-prior run piles up against its 14 km edge)
    dict(key="J1231_salmi24", psr="J1231-1411", team="X-PSI", paper="Salmi+2024b",
         model="PDT-U, R ~ U(10, 14) km", arxiv="2409.14923",
         file=("nicer/J1231_salmi2024/mr_samples_and_contours.tar.gz",
               "mr_samples_and_contours/PDTU_H_R1014/J1231_R1014_wmrsamples.txt"),
         cols=("w", "m", "r"), published=dict(r=(13.52, 0.32, 0.50), m=(1.06, 0.06, 0.04))),
]

#: Which analyses each inference scenario combines. Radio masses are added
#: separately (never J0740's, which is already inside its NICER posteriors).
NICER_SETS = {
    "xpsi_2021": ["J0030_riley19", "J0740_riley21"],
    "im_2021": ["J0030_miller19", "J0740_miller21"],
    "xpsi_now": ["J0030_kini26", "J0740_salmi24", "J0437_choudhury24", "J0614_mauviard25",
                 "J1614_mauviard26"],
    "im_now": ["J0030_miller19", "J0740_dittmann24", "J0437_miller26", "J0614_miller26"],
}

# --- Equation-of-state parameter space (Read et al. 2009 piecewise polytropes) -------

#: Dividing densities of the three core polytropes (g/cm^3), fixed by Read et al.
RHO1_CGS = 10 ** 14.7
RHO2_CGS = 10 ** 15.0

#: Uniform priors for the Bayesian fit (log10 p1 in dyn/cm^2 at rho1).
#: The ranges enclose all 34 of Read et al.'s fits (33.94-34.86; Gamma 1.27-4.07).
PRIOR = dict(logp1=(33.6, 35.4), gamma1=(1.4, 5.0), gamma2=(1.0, 5.0), gamma3=(1.0, 5.0))

#: The speed of sound may exceed c by this fraction before an EOS is rejected
#: (0 = strict causality, up to the centre of the maximum-mass star).
CAUSALITY_TOLERANCE = 0.0

# --- Glitch analysis ------------------------------------------------------------------

VELA_JNAME = "J0835-4510"
BIG_GLITCHER_JNAME = "J0537-6910"
CRAB_JNAME = "J0534+2200"
#: Link, Epstein & Lattimer (1999) used Vela's glitches up to this date.
LEL1999_END_MJD = 51300.0

# --- Random seeds -----------------------------------------------------------------------

SEED = 20261210


# --- published equation-of-state fits to compare with ------------------------------------

#: Published EOS-inference results, each paired with the scenario of ours that uses the
#: same NICER data: (label, median, plus, minus, credible level, our scenario, note).
#: Levels as each paper quotes them (literature check, December 2026). Miller+2021's
#: R1.4 = 12.45 +/- 0.65 is a span over three EOS models, so their PP result is used.
PUBLISHED_R14 = [
    ("LIGO/Virgo 2018 (GW170817, spectral)", 11.9, 1.4, 1.4, 0.90, "gw_lvk",
     "R of the GW stars"),
    ("Raaijmakers+2021 (X-PSI 2021)", 12.33, 0.76, 0.81, 0.95, "xpsi_2021", "PP + chiral EFT"),
    ("Miller+2021 (IM 2021), PP", 12.56, 0.45, 0.40, 0.68, "im_2021", ""),
    ("Legred+2021 (IM 2021), GP", 12.56, 1.00, 1.07, 0.90, "im_2021", "90% HPD"),
    ("Mendes+2026 (X-PSI now)", 11.65, 0.93, 0.63, 0.95, "xpsi_now",
     "chiral EFT; adds J2124, X7"),
    ("Stammler+2026 (their J0437)", 11.52, 0.66, 0.50, 0.95, "xpsi_now_stammler", ""),
    ("Miller+2026 (IM now), GP", 12.44, 0.44, 0.53, 0.68, "im_now", ""),
]
PUBLISHED_MTOV = [
    ("Raaijmakers+2021 (X-PSI 2021)", 2.23, 0.14, 0.23, 0.95, "xpsi_2021"),
    ("Legred+2021 (IM 2021), GP", 2.21, 0.31, 0.21, 0.90, "im_2021"),
    ("Mendes+2026 (X-PSI now)", 2.06, 0.18, 0.11, 0.95, "xpsi_now"),
    ("Stammler+2026 (their J0437)", 2.04, 0.13, 0.10, 0.95, "xpsi_now_stammler"),
    ("Miller+2026 (IM now), GP", 2.15, 0.23, 0.13, 0.68, "im_now"),
]
