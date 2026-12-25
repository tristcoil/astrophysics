# Pre-JWST model predictions of the UV luminosity function at z >= 10

Compiled 2026-12-10 for project J8. The numbers are in `lf_models_prejwst.csv` (434 rows).
"Pre-JWST" means the first arXiv version (v1) was posted before 2022-07-12, the date of
the first JWST science images.

**How the numbers were checked.** Every value was read by a script from the paper's TeX source
and again from `pdftotext -layout` of the arXiv PDF, and the two had to agree exactly
(column `double_checked`). Two papers were also checked against the authors' data files:
Ma+2018 and Wilkins+2023 (FLARES-V). Only the arXiv versions were used (the version is in
`where_read`); the journal typeset versions were **not** compared.

**CSV conventions.**
- `phi` is linear, in Mpc^-3 mag^-1. The value as printed in the paper is in `notes`.
- `kind=fit` rows hold one parameter each, with its uncertainty in `notes`.
- `z=formula` marks the coefficients of a fitting formula in z.
- `dust=attenuated` includes the model's dust; `intrinsic` means no dust.
- Cosmologies differ between papers (h = 0.68–0.70) and nothing was rescaled.
- The notes are kept short; the caveats behind them are below.

## Summary (ordered by v1 date)

| model_key | arXiv (v1 date) | numbers at z>=10 | dust | rows |
|---|---|---|---|---|
| Dayal2014_Delphi | 1405.4862 (2014-05-19) | faint-end slope at z=10–12 + alpha(z) formula | intrinsic | 5 |
| Feng2016_BlueTides | 1504.06619 (2015-04-24) | fits at z=10–13: Schechter (with dust) + modified Schechter (no dust) | both | 24 |
| Mason2015_MTT | 1508.01204 (2015-08-05) | Schechter fits at z~10, 12, 14, 16 + approximate d/dz rates | attenuated | 15 |
| Ceverino2017_FirstLight | 1703.02913 (2017-03-08) | Schechter fit at z=10 (M* fixed) | intrinsic | 3 |
| Wilkins2017_BlueTides | 1704.00954 (2017-04-04) | binned LF at z=10–13, with and without dust + Schechter fits | both | 86 |
| Ma2018_FIRE2 | 1706.06605 (2017-06-20) | binned LF at z=10–12 + slope alpha at z=12 | intrinsic | 20 |
| Yung2019_SCSAM | 1803.09761 (2018-03-26) | binned LF at z=10, with and without dust + Schechter fit | both | 65 |
| Tacchella2018 | 1806.03299 (2018-06-08) | Schechter fits at z=10 and 12 (M* fixed) | attenuated | 6 |
| Yung2020_SCSAM-IV | 2001.08751 (2020-01-23) | binned LF at z=11–15 | attenuated | 145 |
| Vijayan2021_FLARES-II | 2008.06057 (2020-08-13) | binned LF at z=10 + Schechter and double-power-law (DPL) fits | attenuated | 17 |
| Wilkins2023_FLARES-V | 2204.09431 (2022-04-20) | binned LF at z=10–15, tabulated against log L_FUV | not stated (probably attenuated) | 48 |

Nine more models were checked and give their z>=10 predictions as figures only (last section).

## Models with numbers

**Dayal et al. 2014, Delphi** (doi:10.1093/mnras/stu1848; v2 = accepted version)
- Table 1 gives the faint-end slope alpha_th at z=5–12, measured over -18 <= M_UV <= -12. It is a power-law slope, not a Schechter alpha.
- The formula alpha = -1.75 log z - 0.52 uses log10: it reproduces the table value -1.74 at z=5.
- The model has no dust (the paper says dust attenuation was ignored for simplicity).
- Model physics: Salpeter IMF; Omega_m = 0.2725, h = 0.7.
- The LF itself is in a figure only.

**Feng et al. 2016, BlueTides** (doi:10.1093/mnras/stv2484)
- Only arXiv v1, the submitted version, exists, so the published numbers may differ.
- Table 3 gives a Schechter fit to the LF with dust. Table 2 gives the intrinsic LF fitted with a modified Schechter function (bright-end coefficient 0.1 instead of 0.4), which cannot be compared with ordinary Schechter fits.
- Both tables cover z=8–13. The paper says a Schechter function under-fits the bright end at z>10.
- **Caution, my inferences:**
  - The column headed "log phi*" is a natural log. The paper writes its equations for ln(phi) with ln(phi*) and fits in ln(phi).
  - The numbers agree with that reading: at z=10, ln phi* = -10.27 gives log10 phi(-19.75) = -4.48, against -4.35 in the Wilkins+17 BlueTides table. A log10 reading would give phi* ≈ 5e-11 Mpc^-3.
  - The printed equations contain (1 - alpha_L). With alpha_L ≈ -2 that would make the faint end fall, so I assumed the standard (1 + alpha).
- The value is stored exactly as printed, under the parameter name `log_phi_star_printed`.

**Mason, Trenti & Treu 2015** (ApJ 813, 21; v3 = accepted version)
- Table 1 gives Schechter fits with errors at z~10, 12, 14 and 16, fitted over -22.5 < M_AB < -17.5.
- Section 3.2 gives rough evolution rates for z~8–16: d alpha/dz ~ -0.2, dM*/dz ~ 0.1, d log phi*/dz ~ -0.5. These are not formal fits.
- Model physics:
  - Dust: Meurer IRX–beta, with the Bouwens+14 beta(M_UV) relation extrapolated.
  - Salpeter IMF; Planck 2015 cosmology (h = 0.6731).
- Table 2 gives JWST/WFIRST number counts, not an LF.

**Ceverino, Glover & Klessen 2017, FirstLight** (doi:10.1093/mnras/stx1386)
- Table 3 at z=10 gives alpha = -2.65 ± 0.15 and phi* = (0.008 ± 0.005)e-3 Mpc^-3. M* = -20.92 is fixed to the Bouwens+2016a value.
- L_UV comes from the star-formation rate averaged over 300 Myr (Salpeter conversion). There is no dust.

**Wilkins et al. 2017, BlueTides** (doi:10.1093/mnras/stx841; arXiv v1, the only version, was posted after acceptance)
- Table A7 gives log phi in 0.5-mag bins at z=8–13, both intrinsic and dust-attenuated. Table 1 gives Schechter fits to the attenuated LF, without errors.
- The attenuated half of Table A7 has the sub-header "observed (dust-corrected)", but the caption says dust-attenuated. I followed the caption.
- Model physics: WMAP9 cosmology; Pegase.2 with a Chabrier IMF; the dust model is tuned to the z~8 LF.

**Ma et al. 2018, FIRE-2** (doi:10.1093/mnras/sty1024; v3)
- Tables C1/C2 give the LF at z=5–12, built from the weighted catalogue of zoom simulations (only halos above 10^7.5 Msun). It is the intrinsic 1500 Å stellar continuum, with no dust and no nebular lines.
- The text gives the UV faint-end slope as -1.85 ± 0.06 at z=6, steepening to -2.17 ± 0.10 at z=12.
  - Conclusion (vi) instead quotes -2.18 at z~12. That is the stellar-mass-function slope from the Fig. 9 caption.
  - The abstract quotes no number.
- The authors' data file http://www.tapir.caltech.edu/~xchma/data/hiz_smf_lf.zip (67 kB, online on 2026-12-10) contains, for zz = 05–12:
  - `LF_UV_sim_zz.txt`: identical to Tables C1/C2. I checked this.
  - `LF_UV_model_zz.txt`: a smooth intrinsic model LF.
  - `LF_UV_red_zz.txt`: the model LF with dust.
  - Matching files for the B and J bands and the stellar mass function, plus a README.
- The LF columns are M_AB and log10 phi in mag^-1 Mpc^-3. The `model` and `red` curves are not transcribed.
- Model physics: BPASS v2.0 binary models with a Kroupa IMF; Planck 2015 cosmology.

**Yung et al. 2019a, Santa Cruz SAM I** (doi:10.1093/mnras/sty3241; v2 = accepted version)
- Tables A1 (with dust) and A2 (without dust) give log phi at z=4–10, from M_UV = -23 to -8 in 0.5-mag steps. Only z=10 is used here.
- Table 4 gives a Schechter fit to the dusty LF, without errors.
- The faint end turns over near M_UV ~ -9 at z~10. The paper says this is the atomic-cooling limit, not a resolution effect.
- Model physics: Planck 2015 cosmology (H0 = 67.8); BC03 with a Chabrier IMF; the dust normalisation is tuned to HST LFs.

**Tacchella et al. 2018** (doi:10.3847/1538-4357/aae8e0; v2 = accepted version)
- Table 1 gives Schechter fits at z=10 and 12, with phi* in units of 1e-5 Mpc^-3.
- M* is fixed to -19.6 at z>=10 because the LF shows no clear turnover there (table note).
- The caption doesn't name the model variant. I assumed the fiducial "Z-const" model, which includes Meurer dust.
- Model physics: Salpeter IMF; WMAP-7 cosmology (h = 0.704).
- **Inconsistencies in the paper:**
  - The text says alpha steepens "to -2.1 ± 0.05 at z=12", but Table 1 gives -1.99 ± 0.24.
  - The Schechter equation (eq. 4) leaves out the (alpha+1) exponent.
- The LF up to z=14 is in a figure only.

**Yung et al. 2020b, Santa Cruz SAM IV** (doi:10.1093/mnras/staa1800; v3 = accepted version)
- Table B1 gives the LF with dust at z=11–15, from M_UV = -22 to -8. It uses the same fiducial model as 2019a, with the halo mass function refitted for z>10 (Appendix A).
- The paper gives no Schechter fits because the LF is "no longer" Schechter-like. The intrinsic LFs are shown only in Fig. 1.
- The data-repository URL given in the paper returns 404.

**Vijayan et al. 2021, FLARES-II** (doi:10.1093/mnras/staa3715; v2)
- At z=10, Table B1 gives the binned LF in 0.5-mag bins with weighted 1σ Poisson errors. The text of Appendix B says this is the dust-attenuated LF.
- Table B2 gives Schechter and DPL fits; the DPL fit has ΔBIC = 3.41.
- Model physics: EAGLE-model zoom resimulations; BPASS 2.2.1 with a Chabrier IMF; dust calibrated to the z=5 LF; Planck year-1 cosmology (h = 0.6777).
- The data page cited in the paper, flaresimulations.github.io/data.html, returns 404.

**Wilkins et al. 2023, FLARES-V "The redshift frontier"** (arXiv v1 posted 2022-04-20 and the only arXiv version; doi:10.1093/mnras/stac3280)
- The journal version appeared after JWST and was not compared.
- Table 1 gives log10 phi per dex in 0.2-dex bins of log10 L_FUV, at z=10–15. The header says "phi / Mpc^-3 dex^-1", but the values are logs.
- **Converted here (not in the paper):**
  - M_UV = 51.595 - 2.5 log10 L, with L in erg/s/Hz (AB magnitude at 10 pc).
  - phi per mag = 0.4 × 10^value.
  - The table doesn't say whether the tabulated L is a bin centre or a bin edge. I used it as given.
- The authors' file `UVLF.dat` (https://github.com/stephenmwilkins/flares_frontier_data) matches all 48 cells. It also has two extra bright bins that are not in the paper and not in the CSV: log L = 29.6 at z=11 and log L = 29.8 at z=10, both at -7.22.
- **Dust is not stated.** Fig. 6 shows both observed and intrinsic LFs. Two things point to the observed (dust-attenuated) one:
  - The populated bins stop where the solid observed curves stop.
  - At z=10, the table agrees with FLARES-II's dust-attenuated LF to within 0.13 dex in 7 of 8 bins (the eighth is a noisy bright bin, +0.9 dex).
  - This is an inference: I did not check how large the dust effect is at z=10.
- The bright end is noisy and non-monotonic.

## Figure only: no z >= 10 numbers to transcribe

- **Behroozi et al. 2020, UniverseMachine "The Universe at z>10"** (2007.04988, v1 2020-07-09; doi:10.1093/mnras/staa3164)
  - The UV LFs at z=8–15 are figures only. Table 1 lists planned JWST Cycle 1 blank-field surveys (JADES Deep and Medium, CEERS, …) with the predicted numbers of z>10 and z>12 galaxies.
  - The data page linked from the abstract is https://www.peterbehroozi.com/data.html. It has no ready-made UV-LF file. It does have:
    - Lightcones at http://halos.as.arizona.edu/UniverseMachine/DR1/JWST_Lightcones/: a `README.txt` and folders `lightcones0` (best fit) to `lightcones9` (posterior draws).
      - Files are named `survey_<FIELD>_z0.00-17.00_x<W>_y<H>_<n>.dat`, for the COSMOS, EGS, GOODS-N, GOODS-S and UDS fields, with n = 0–7.
      - They are ASCII, 0.6–1.4 GB each, and list galaxies down to M_1500 = -13.
    - The DR1 tarball `umachine-dr1.tar.gz` (213 MB).
    - Binary catalogues `VSMDPL_SFR/sfr_catalog_<scale factor>.bin`.
  - None of these was downloaded. A z>10 LF would mean binning the lightcones yourself.
  - The paper's Appendix A gives the functional form of the SFR versus v_Mpeak relation but lists no parameter values (the model is UniverseMachine DR1, Behroozi+2019). Appendix B gives the recipe the paper uses to compute "infinite-resolution" LFs from a halo mass function: the Behroozi+2013 halo mass function, the v_Mpeak(M_h, a) relation, 0.3 dex scatter, and no star formation below M_h = 1e8 Msun. So the LF can be recomputed, but no LF numbers are printed. (Added by the parent agent after reading arXiv:2007.04988 paper.tex.)
- **Behroozi & Silk 2015** (1404.5299; ApJ 799, 32): LFs in HST and JWST filters at z=9.6, 10.8, 12.5 and 15 are in Fig. 19 of v2 only. The stated systematic errors are 0.75, 0.9, 1.25 and 1.75 mag.
- **Cowley et al. 2018, GALFORM** (1702.02146; doi:10.1093/mnras/stx2897)
  - The rest-frame UV LF is a figure only, for z=7–10.
  - https://astro.dur.ac.uk/ICC/data/Cowley2017.tar.gz (98 kB) holds LFs in **observer-frame** NIRCam/MIRI bands, at z = 0 to 16.09 (including 10.05, 10.92, 12.10, 13.14, 13.96, 15.14). There is one file set for the fiducial model (`lc16.L800_<band>_lfs.dat`) and one for evolving feedback (`lc16.L800.EvolFB_…`). These are not rest-UV LFs, so they are not in the CSV.
  - Rest-frame 1500 Å LFs from the same models were published only after JWST, by Lu et al. 2024 (2406.02672): https://astro.dur.ac.uk/ICC/data/UVLFs_STD.txt and `UVLFs_EvolFB.txt`.
    - They cover z = 7, 9, 10, 12, 14 and 16, in four variants: with dust, dust-free, Kennicutt IMF, and top-heavy IMF.
    - Units are h^3 Mpc^-3 mag^-1, with magnitudes given as M_UV - 5 log h and h = 0.6777.
    - They are excluded from the CSV because they are post-JWST.
- **Vogelsberger et al. 2020, IllustrisTNG** (1904.07238; doi:10.1093/mnras/staa137)
  - Table 4 gives Schechter fits for dust models A, B and C at z=2–8 only.
  - The UV LFs up to z=10 are in Figs. 10–12. The paper says reliable Schechter fits are not possible at z=9–10, and it sets dust to zero there.
- **Kannan et al. 2022, THESAN** (2110.00584; doi:10.1093/mnras/stab3710): the UV LF at z=6–10 is in Fig. 11 only.
- **Dayal et al. 2017** (1501.02823; ApJ 836, 16): the "Dayal 2017" that Finkelstein+2023/24 cite for Delphi. It compares warm and cold dark matter and shows UV LFs at z~7–9 in figures only.
- **Dayal et al. 2019** (1810.11033; doi:10.1093/mnras/stz897): UV LFs at z~5–10 in figures only. Harikane+2023 plot Delphi curves at z~12 and 16, citing Dayal 2014/2019, but neither paper tabulates them.
- **Mashian, Oesch & Loeb 2016** (1507.00999): the z>10 LFs are figures only. The table of star-formation-rate functions covers z~4–8; rows for z~9–10 are commented out in the TeX and were never published.
- **Waters et al. 2016, BlueTides "Monsters in the Dark"** (1604.00413; MNRAS Letters, doi:10.1093/mnrasl/slw100): the intrinsic LF at z=10–12 is a figure only.

**Not checked:** Yung et al. 2022, SAM VI (arXiv 2206.13521, posted 2022-06-27, so pre-JWST).

**Excluded as post-JWST:** Mason et al. (arXiv 2207.14808, posted 2022-07-29), MillenniumTNG (Kannan et al. 2023) and Lu et al. 2024.
