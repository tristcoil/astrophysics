"""Project configuration for Q9, a nebula's temperature: paths, data sources, every choice.

Q9 turns public spectral cubes into maps of temperature, density, dust and ionization:

* the Orion Nebula: the MUSE mosaic (Weilbacher et al. 2015), and 8,281 older fibre spectra
  (Sanchez et al. 2007), which also hold the [O III] thermometer that MUSE cannot see;
* NGC 7009, the Saturn Nebula: two MUSE cubes cut out by ESO's archive;
* NGC 6720, the Ring Nebula: JWST spectra and images (GO 1558) and Hubble WFC3 images.

All of it is free and needs no account. Every download is recorded in data/manifest.json.
"""

from __future__ import annotations

import os
from pathlib import Path

# One BLAS/OpenMP thread per process: the machine is shared by many sessions.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

PROJECT_DIR = Path(__file__).resolve().parent
ROOT = PROJECT_DIR.parent
DATA_DIR = PROJECT_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
CACHE_DIR = DATA_DIR / "cache"
FIGURE_DIR = PROJECT_DIR / "figures"
MANIFEST_PATH = DATA_DIR / "manifest.json"
RESULTS_PATH = PROJECT_DIR / "results.json"

for _d in (DATA_DIR, RAW_DIR, CACHE_DIR, FIGURE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

USER_AGENT = "Mozilla/5.0 (compatible; astro-atlas-client/1.0; nebula-temperatures)"

# --- Orion --------------------------------------------------------------------------------------
#: The PPAK fibre survey of Orion (Sanchez et al. 2007, A&A 465, 207). Its files at Calar Alto sit
#: on an FTP server that no longer answers; the Internet Archive kept copies.
ORION_PPAK_FILES = {
    "ORION_new_clean_cor.fits": ("https://web.archive.org/web/20091212204418id_/"
                                 "http://www.caha.es/sanchez/orion/ORION_new_clean_cor.fits"),
    "ORION_new_clean.txt": ("https://web.archive.org/web/20070626052019id_/"
                            "http://www.caha.es:80/sanchez/orion/ORION_new_clean.txt"),
}
ORION_PPAK_BYTES = {"ORION_new_clean_cor.fits": 140448960, "ORION_new_clean.txt": 285969}

#: The MUSE mosaic of Orion (Weilbacher et al. 2015, A&A 582, A114; two exposures of 5 s per place,
#: February 2014): 1766 x 1476 pixels of 0.2" and 3,818 channels of 1.25 A, 75 GB. We take the
#: windows below (Angstrom, air) by byte range and average 2 x 2 pixels; stars are 0.8" wide.
MUSE_ORION = "https://s3.data.aip.de:9000/data.aip.de/musesc/cubes/CUBE_M42_LR.fits"
MUSE_ORION_SHAPE, MUSE_ORION_START = (3818, 1476, 1766), 129600
MUSE_ORION_WAVE = (4595.0, 1.25)
MUSE_ORION_WINDOWS = (
    (5734, 5776), (6534, 6606), (4846, 4881), (6664, 6746), (4944, 5022), (6290, 6330),
    (9054, 9084), (9214, 9244), (9004, 9028), (5506, 5550), (5862, 5892))
#: Centre of the first averaged pixel (RA, Dec) and the step, J2000 degrees; north is up.
MUSE_ORION_WCS = {"ra": 83.780566, "dec": -5.396172, "x": 1606.5, "y": 724.5, "step": 0.2 / 3600}
#: Maps published with that paper, to compare ours with.
MUSE_ORION_MAPS = {
    "T[N II]": "tem_nii_output.fits", "T[S III]": "tem_siii_a.fits", "c": "c_Halpha_Hbeta.fits",
    "n[S II]": "den_sii_output.fits", "n[Cl III]": "den_cliii_output.fits"}
MUSE_ORION_MAPS_URL = "https://s3.data.aip.de:9000/data.aip.de/musesc/orion/orion_m42/"
#: Their maps of single lines: "flux" as observed, "fluxcorr" with the dust taken out.
MUSE_ORION_LINES = {
    "Hb": "emhbeta_flux.fits", "Ha": "emhalpha_flux.fits", "[N II] 6584": "emnii6584_flux.fits",
    "[S III] 6312": "emsiii6312_fluxcorr.fits", "[S II] 6716": "emsii6716_fluxcorr.fits",
    "[S III] 9069": "emsiii9069_fluxcorr.fits", "P9": "empa9_flux.fits"}

#: ESO's SODA service returns chosen wavelengths and a circle on the sky from any public cube.
ESO_SODA = "https://dataportal.eso.org/dataPortal/soda/sync"
#: One "proplyd", a young star in an evaporating disc, seen by MUSE with adaptive optics (0.025"
#: pixels; programme 104.C-0963(A), 963 s). Name, cube, centre (J2000 degrees), radius, windows.
PROPLYD = "177-341"
PROPLYD_CUBE = "ADP.2019-12-02T20:54:59.111"
PROPLYD_CIRCLE = (83.823900, -5.395245, 6.5 / 3600.0)
PROPLYD_WINDOWS = ((4848, 4876), (5500, 5552), (5730, 5772), (6530, 6600))

#: Rubin et al. (2003, MNRAS 340, 362) plot the temperatures along four slits of Hubble's
#: spectrograph. The source of the preprint holds the plots as vector graphics, so their points can
#: be read back. Panels in the order they are drawn: (slit, ion).
HUBBLE_SLITS_URL = "https://arxiv.org/e-print/astro-ph/0212244"
HUBBLE_SLITS_PATH = RAW_DIR / "orion_slits" / "astro-ph_0212244.tar.gz"
HUBBLE_SLITS_FIGURES = {
    "finalFigure2.eps": ((1, "O++"), (2, "O++"), (1, "N+"), (2, "N+")),
    "finalFigure3.eps": ((4, "O++"), (5, "O++"), (4, "N+"), (5, "N+"))}

# --- NGC 7009, the Saturn Nebula: cutouts made by the ESO archive ------------------------------
#: Central star (J2000 degrees) and the radius kept: the ansae lie 25" from the star.
NGC7009_CENTRE, NGC7009_RADIUS = (316.0453, -11.3634), 32.0 / 3600.0
#: Programme 097.D-0241(A), 7 July 2016: "extended" mode, from 4600 A, so the O II lines at
#: 4649 A are inside. Programme 60.A-9347(A), June and August 2014: "nominal" mode from 4750 A
#: with the blue-blocking filter, so no second-order light in the red. Walsh et al. (2018) used
#: the June nights of the latter. The short exposures are for lines that saturate.
NGC7009_CUBES = {
    "ext_deep": "ADP.2016-10-13T19:08:31.833",    # 10 x 150 s
    "ext_short": "ADP.2016-10-13T19:08:31.776",   # 10 s
    "nom_deep": "ADP.2017-03-24T10:53:58.202",    # 120 s exposures
    "nom_short": "ADP.2017-03-24T10:53:58.164",   # 10 s exposures
}
_LINES = ((5175, 5225), (5395, 5425), (5495, 5560), (5655, 5775), (5860, 5895), (6280, 6380),
          (6520, 6640), (6640, 6760), (7045, 7155), (7215, 7350), (7735, 7785),
          (8030, 8150), (8150, 8270), (8270, 8390), (8390, 8510), (8510, 8630), (8630, 8750),
          (8750, 8870), (8870, 8990), (8990, 9085), (9210, 9250))
_SHORT = ((4850, 4870), (4945, 4970), (4995, 5020), (5865, 5885), (6535, 6600), (6705, 6745),
          (7125, 7145), (9060, 9080))
#: Wavelength windows (Angstrom, air) taken from each cube.
NGC7009_WINDOWS = {
    "ext_deep": ((4600, 4720), (4720, 4840), (4840, 4950), (4950, 5060)) + _LINES,
    "nom_deep": ((4750, 4840), (4840, 4950), (4950, 5060)) + _LINES,
    "ext_short": _SHORT,
    "nom_short": _SHORT,
}

# --- Atomic data ------------------------------------------------------------------------------
#: The published tables (energies, transition probabilities, collision strengths, recombination
#: emissivities) as collected in the PyNeb package. We take the data files only, from the wheel on
#: the Python Package Index, and do the physics ourselves (atoms.py); PyNeb itself serves as an
#: independent check.
PYNEB_WHEEL_URL = ("https://files.pythonhosted.org/packages/14/c4/"
                   "0557811390e7103d151836be6ffc05af095f801760ad0347541b28a96402/"
                   "pyneb-1.1.32-py3-none-any.whl")
PYNEB_WHEEL_SHA256 = "96a63479536b4e53fdb36e1da20d72b9291cf920e042d765dd4a0c4ca3160cbe"
ATOMIC_DIR = RAW_DIR / "atomic"
#: ion: (energy levels, transition probabilities, collision strengths). PyNeb 1.1.32's defaults.
ATOMIC_DATA = {
    "N1": ("n_i_levels", "n_i_atom_KS86-WFD96", "n_i_coll_PA76-DMR76"),
    "N2": ("n_ii_levels", "n_ii_atom_FFT04", "n_ii_coll_T11"),
    "O1": ("o_i_levels", "o_i_atom_WFD96", "o_i_coll_BK95"),
    "O2": ("o_ii_levels", "o_ii_atom_Z82-WFD96", "o_ii_coll_Kal09"),
    "O3": ("o_iii_levels", "o_iii_atom_FFT04-SZ00", "o_iii_coll_SSB14"),
    "Ne2": ("ne_ii_levels", "ne_ii_atom_Bal06", "ne_ii_coll_GMB01"),
    "Ne3": ("ne_iii_levels", "ne_iii_atom_GMZ97", "ne_iii_coll_McLB00"),
    "S2": ("s_ii_levels", "s_ii_atom_RGJ19", "s_ii_coll_TZ10"),
    "S3": ("s_iii_levels", "s_iii_atom_FFTI06", "s_iii_coll_TG99"),
    "S4": ("s_iv_levels", "s_iv_atom_JKD86-DHKD82", "s_iv_coll_DHKD82"),
    "Cl3": ("cl_iii_levels", "cl_iii_atom_RGJ19", "cl_iii_coll_BZ89"),
    "Ar3": ("ar_iii_levels", "ar_iii_atom_MB09", "ar_iii_coll_MB09"),
    "Ar4": ("ar_iv_levels", "ar_iv_atom_RGJ19", "ar_iv_coll_RB97"),
    "Fe3": ("fe_iii_levels", "fe_iii_atom_BB14_144", "fe_iii_coll_BB14_144"),
}
#: Other published data for the same ions, used to see how much the choice matters.
ATOMIC_ALTERNATIVES = {
    "S3": (("s_iii_levels", "s_iii_atom_FFTI06", "s_iii_coll_GRHK14"),
           ("s_iii_levels", "s_iii_atom_FFTI06", "s_iii_coll_HRS12"),
           ("s_iii_levels", "s_iii_atom_TZS19", "s_iii_coll_TZS19")),
    "N2": (("n_ii_levels", "n_ii_atom_GMZ97-WFD96", "n_ii_coll_T11"),
           ("n_ii_levels", "n_ii_atom_FFT04", "n_ii_coll_HB04"),
           ("n_ii_levels", "n_ii_atom_FFT04", "n_ii_coll_LB94")),
    "S2": (("s_ii_levels", "s_ii_atom_FFTI06", "s_ii_coll_TZ10"),
           ("s_ii_levels", "s_ii_atom_IFF05", "s_ii_coll_RBS96")),
    "Cl3": (("cl_iii_levels", "cl_iii_atom_Fal99", "cl_iii_coll_BZ89"),),
    "O3": (("o_iii_levels", "o_iii_atom_SZ00-WFD96", "o_iii_coll_AK99"),),
}
RECOMBINATION_FILES = ("h_i_rec_SH95.hdf5", "he_i_rec_Pal12-Pal13.hdf5", "he_i_rec_DZS22.hdf5",
                       "he_ii_rec_SH95.hdf5", "o_ii_rec_SSB17-B-opt.hdf5")
RECOMBINATION_TEXT = ("n_ii_rec_FSL11.func", "n_ii_rec_P91.func", "o_ii_rec_P91.func",
                      "c_ii_rec_D00.func", "coeff_ercolano_H.txt", "coeff_ercolano_He1.txt",
                      "coeff_ercolano_He2.txt")

# --- NGC 6720, the Ring Nebula: JWST and Hubble, from MAST ---------------------------------------
MAST_FILE = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:"
#: JWST programme GO 1558 (PI Barlow), July-August 2022. Spectral cubes at two positions: 1 lies
#: on the northern part of the bright ring, 2 further in. Of each file only the first extensions
#: are fetched (the image, and its errors for the cubes).
JWST_POSITIONS = {1: ("o002_t004", "o056_t005"), 2: ("o004_t006", "o008_t007")}
MRS_BANDS = tuple(f"ch{c}-{b}" for c in (1, 2, 3, 4) for b in ("short", "medium", "long"))
NIRSPEC_BANDS = ("g140m-f070lp", "g140m-f100lp", "g235m-f170lp", "g395m-f290lp")
JWST_IMAGES = {"F212N": "o005_t001_nircam_clear-f212n", "F300M": "o005_t001_nircam_clear-f300m",
               "F1000W": "o001_t001_miri_f1000w", "F1130W": "o001_t001_miri_f1130w",
               "F1500W": "o001_t001_miri_f1500w"}
#: Hubble programme 12309 (PI O'Dell), WFC3/UVIS, September 2011. The "FQ" filters each cover one
#: quarter of the detector; F953N, F502N and the others the whole of it.
HST_IMAGES = {
    "FQ436N": "hst_12309_02_wfc3_uvis_fq436n_ibh602_drc.fits",   # [O III] 4363
    "FQ437N": "hst_12309_a2_wfc3_uvis_fq437n_ibh6a2_drc.fits",   # [O III] 4363, wider
    "FQ575N": "hst_12309_a2_wfc3_uvis_fq575n_ibh6a2_drc.fits",   # [N II] 5755
    "FQ672N": "hst_12309_02_wfc3_uvis_fq672n_ibh602_drc.fits",   # [S II] 6716
    "FQ674N": "hst_12309_02_wfc3_uvis_fq674n_ibh602_drc.fits",   # [S II] 6731
    "F487N": "hst_12309_01_wfc3_uvis_f487n_ibh601_drc.fits",     # H beta
    "F502N": "hst_12309_01_wfc3_uvis_f502n_ibh601_drc.fits",     # [O III] 5007
    "F547M": "hst_12309_01_wfc3_uvis_f547m_ibh601_drc.fits",     # continuum
    "F656N": "hst_12309_01_wfc3_uvis_f656n_ibh601_drc.fits",     # H alpha
    "F658N": "hst_12309_01_wfc3_uvis_f658n_ibh601_drc.fits",     # [N II] 6584
}
#: The single exposures behind two of them, to tell real temperature structure from noise: file
#: name and the extension number of the chip that carries the filter.
HST_SINGLE = {"FQ437N": (("ibh6a2moq", "ibh6a2msq", "ibh6a2mvq"), 2),
              "FQ575N": (("ibh6a2myq", "ibh6a2n1q", "ibh6a2n5q", "ibh6a2n7q"), 1)}
