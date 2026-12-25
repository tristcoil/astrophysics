# R. Replicating published research

Part of the [Astrophysics Project Atlas](../README.md). Ids such as C5 or D1 refer to projects there, R1–R55 to projects here. Like the rest of the repository, this page was written by AI and has not been reviewed by a professional astronomer.

Other sections of the atlas start from a question about the sky. This one starts from a **paper**. We take one published claim, get the public data behind it, repeat the analysis on one computer, and compare our numbers with the printed ones. Then comes the interesting part: working out why they agree or differ.

Most of these papers were chosen because someone argued with them. In many of the arguments both sides used the same data. What differed was a choice: which noise model, which prior, which cut, or how many places were searched before a pattern turned up. Making those choices ourselves, one at a time, is the best way to learn how research works.

**On this page:** [How a replication works](#how) · [The map](#map) · [Where to start](#start) · [Data notes](#datanotes) · project specs for [black holes](#g1), [neutron stars](#g2), [how galaxies rotate](#g3), [galaxy shapes and the cosmic web](#g4), [stars and binaries](#g5), [supernovae and the expansion](#g6), [cosmology](#g7), [the Milky Way](#g8), [planets](#g9) · [The reserve list](#reserve) · [Status](#status)

<a id="how"></a>
## How a replication works

1. **Write the targets down first.** Copy the paper's numbers, with their errors and table numbers, into a `targets.csv` before touching the data. Decide what will count as agreement.
2. **Test the code on fake data with a known answer.** This is the one place where simulated data belong, and they are labelled as such.
3. **Reproduce.** Their data, their method. The same data contain the same noise, so a correct repeat should land much closer than the paper's error bar. Being "within 1σ" is a weak result at this step.
4. **Stress.** Change one choice at a time: a prior, a cut, a noise model, the sample. Record what moves the answer and what does not.
5. **Extend.** Freeze the recipe, then run it once on data the authors did not have. Now the error bars do apply, and agreement means something.
6. **Explain every difference.** When our number differs, suspect our own code first. Then go through the list below.

**Where differences usually come from:** a choice the paper did not state · a newer version of the same catalogue · 68% errors compared with 90% or 95% ones · natural against base-10 logarithms · Mpc against Mpc/h, or luminosity distance against comoving distance · upper limits treated as measurements · different priors · patterns noticed first and tested afterwards (the look-elsewhere effect) · a misprint or a later erratum · a real mistake, theirs or ours.

**The scorecard.** Every finished replication opens with one table: quantity, published value, our value, the difference in units of the published error, and the reason. It ends with one verdict:

| Verdict | Meaning |
|---|---|
| Reproduced | Same data and method give the same numbers, and reasonable changes do not move them |
| Reproduced, fragile | The numbers come back, but a reasonable change of method moves the conclusion |
| Not reproduced, reason known | We get something else and can show which step makes the difference |
| Not reproduced, reason unknown | We get something else and cannot say why. That is a fact about our attempt, and may well be our error |
| Overtaken | The numbers come back, but newer data point elsewhere |

**Fairness.** The authors are real people, and most of these papers are good. A published mistake is called a mistake here only when a published source says so. Otherwise we write "we do not recover this number" and show our work.

Finished replications go into numbered folders in the root of the repository, like every other project. They are listed under [Status](#status) below.

<a id="map"></a>
## The map

One row per paper, checked in December 2026. "Where it stands" is the state of the argument in the literature, not our own finding. The number links to the full entry.

**[Black holes](#g1)**

| # | Paper on trial | Claim | Where it stands | Data and download | Compute | Level |
|---|---|---|---|---|---|---|
| [R1](#r1) | Isi et al. 2019 | GW150914's remnant rang with a main tone and an overtone; zero overtone disfavoured at 3.6σ | Disputed: reanalyses give 1.8σ or no support; the louder GW250114 does need two modes | GWOSC strain of GW150914 (16 kHz and 4 kHz) and GW250114. **~8 MB (~260 MB more with the long noise files)** | minutes | ★★☆ |
| [R2](#r2) | Abedi et al. 2017 | LIGO's first three mergers are followed by echoes, chance probability 0.011 (2.5σ) | Unconfirmed: 4096 s of noise raises the p-value to 0.02–0.18; later searches find nothing significant | GWOSC strain (4096 s, 4 kHz) and best-fit waveforms of the first events. **~0.7 GB (~1 GB with GW170104 and GW250114)** | hours | ★★☆ |
| [R3](#r3) | Graham et al. 2015 | PG 1302-102 varies every 1,884 ± 88 days, most plausibly because two black holes orbit each other | Open: flicker explains much of it, adding a wave still helps, and the period seems to lengthen | CRTS, LINEAR, ASAS-SN, ZTF and Gaia DR4 brightness measurements. **< 1 MB** | minutes | ★★☆ |
| [R4](#r4) | Merloni et al. 2003 | log L_R = 0.60 log L_X + 0.78 log M + 7.33 for all accreting black holes, scatter 0.88 dex | Plane confirmed; distance adds to the correlation, and it predicts mass only to about 1 dex | Published tables inside the arXiv sources of four papers. **~5 MB** | seconds | ★☆☆ |
| [R5](#r5) | Strohmayer 2001; Motta et al. 2014 | Three X-ray tones give GRO J1655-40 a mass of 5.31 ± 0.07 M☉ and a spin of 0.290 ± 0.003 | Mass matches the optical one; the spin conflicts with 0.65–0.75 from the X-ray spectrum; unresolved | RXTE PCA event files of GRO J1655-40 at HEASARC, no login. **~90 MB (~330 MB for all five observations)** | minutes | ★★☆ |
| [R6](#r6) | Uttley & McHardy 2001; McHardy et al. 2006 | Flicker grows with brightness (slope 0.326 ± 0.017); its bend time scales with mass and luminosity | Brightness relation and mass scaling stand; the luminosity term is weak or absent in larger samples | RXTE data of Cygnus X-1 and published bend-time tables in arXiv sources. **~23 MB** | seconds | ★☆☆ |
| [R7](#r7) | Han et al. 2025 | 9 of 16 traceable escaping stars come from the LMC, implying a black hole of about 6 × 10⁵ M☉ | No published objection or Gaia DR4 test found; the black hole has not been detected directly | 21 stars from the paper's table, Gaia DR4 proper motions, optional LMC model. **~10 MB (+547 MB optional model)** | hours | ★★☆ |

**[Neutron stars](#g2)**

| # | Paper on trial | Claim | Where it stands | Data and download | Compute | Level |
|---|---|---|---|---|---|---|
| [R8](#r8) | Hobbs et al. 2005 | Young pulsars are born with one Maxwellian of speeds, σ = 265 km/s | Contested: a 2025 paper traces 265 km/s to a missing Jacobian; one or more groups still debated | Hobbs's own tables (arXiv source) and the ATNF pulsar catalogue. **~1.5 MB** | minutes | ★★☆ |
| [R9](#r9) | Lyne et al. 2015 | Braking index 2.342(1) over 45 years, below the dipole value of 3; glitches supply part of the gap | Measurement accepted; cause open (tilting magnet, particle wind, surroundings or superfluid interior) | Jodrell Bank monthly ephemerides and glitch table; 1968–1982 from the paper's figures. **~2 MB (+110 MB optional)** | seconds | ★☆☆ |
| [R10](#r10) | Wijnands & van der Klis 1998 | SAX J1808.4−3658 spins at 401 Hz while accreting in a 2-hour orbit, the first known case | Pulsar undisputed; the orbital period swings over about 22 years and no model fits well yet | RXTE event files of April 1998 (HEASARC); NICER 2019 and 2022; NuSTAR 2025. **18 MB to ~290 MB (a few GB with NICER)** | minutes | ★★☆ |
| [R11](#r11) | Abdo et al. 2008 | CTA 1 holds a 316 ms pulsar, found in gamma rays with no radio signal as a guide | Undisputed; 294 gamma-ray pulsars by 2023; nine CTA 1 glitches now known | Fermi LAT photon files of the third pulsar catalogue; spacecraft files. **2 MB to start, 65 MB full file** | minutes | ★★☆ |
| [R12](#r12) | Demorest et al. 2010 | PSR J1614−2230 has 1.97 ± 0.04 M☉, measured with the Shapiro delay | Confirmed by MeerKAT; the value moved between 1.91 and 1.94 M☉ as data and noise models changed | NANOGrav 15-year arrival times (Zenodo); MeerKAT pulsar timing array first release. **639 MB streamed, ~30 MB kept (+120 MB ephemeris)** | minutes | ★★☆ |
| [R13](#r13) | Alsing et al. 2018 | 74 neutron-star masses show two peaks and a sharp cut-off at 2.12 (+0.09/−0.12) M☉ | Open: weaker evidence in a 2020 replication; newer cut-offs 2.05 to 2.26 M☉; one key star revised down | Mass tables in arXiv sources and on GitHub; Freire's online list. **<10 MB** | minutes | ★★☆ |
| [R14](#r14) | CHIME/FRB Collaboration 2020 | FRB 20180916B bursts in a 5-day window every 16.35 ± 0.15 days | Cycle confirmed, aliases excluded in 2021; orbit or rotation still open, wobble models disfavoured | CHIME/FRB discovery table and Catalogue 2; Apertif, LOFAR and uGMRT burst tables. **~6 MB (+20 MB for other telescopes)** | minutes | ★☆☆ |

**[How galaxies rotate](#g3)**

| # | Paper on trial | Claim | Where it stands | Data and download | Compute | Level |
|---|---|---|---|---|---|---|
| [R15](#r15) | van Dokkum et al. 2018 | NGC 1052-DF2 holds under 3.4 × 10⁸ M☉ within 7.6 kpc, about what its stars alone weigh | Low spread confirmed by others; size of error disputed; JWST (2026) moves it to 17.6 Mpc | Cluster velocities in arXiv sources; JWST star photometry on Zenodo. **~9 MB** | minutes | ★☆☆ |
| [R16](#r16) | Rodrigues et al. 2018; Li et al. 2018 | A common a₀ is rejected at over 10σ, or fits all galaxies with 0.057 dex scatter | Unsettled: joint fits support one scale; per-galaxy fits still reject it at over 5σ | SPARC rotation curves (175 galaxies); LITTLE THINGS dwarfs (VizieR J/AJ/149/180). **~0.3 MB** | hours | ★★☆ |
| [R17](#r17) | Chae et al. 2020 | Outer rotation curves bend down in strong outside fields: 11σ, 8σ, and over 4σ for 153 galaxies | Second paper by the team agrees; later analyses find weak or inconclusive evidence | SPARC rotation curves; corrected Table 2 in the arXiv source. **~5 MB** | hours | ★★☆ |
| [R18](#r18) | Sawala et al. 2023; Ibata et al. 2013 | Milky Way: 5.5% of simulated systems are as flat. Andromeda: 15 of 27 in a 12.6 kpc thin plane | Planes are real; whether they last, and how rare they are in simulations, is still argued | 202 simulated systems (GitHub); Local Volume Database; RR Lyrae distances. **~10 MB** | hours | ★★☆ |
| [R19](#r19) | Géron et al. 2023 | Of 225 barred galaxies, 62% have slow bars, 27% fast, and 11% faster than theory allows (R < 1) | Ultrafast bars traced to wrong bar lengths in one survey; tension with simulations still debated | MaNGA DR17 velocity maps; authors' inputs and results on Zenodo. **~0.5 GB** | hours | ★★☆ |
| [R20](#r20) | Emsellem et al. 2011 | 86% of 260 early-type galaxies rotate in order; so do 66% of those classed as ellipticals | Main result accepted; open whether fast and slow rotators are two families or one range | ATLAS3D tables, velocity maps and spectral cubes; MaNGA DR17 to extend. **~15 MB, +1.7 GB cubes** | minutes | ★★☆ |

**[Galaxy shapes and the cosmic web](#g4)**

| # | Paper on trial | Claim | Where it stands | Data and download | Compute | Level |
|---|---|---|---|---|---|---|
| [R21](#r21) | Padilla & Strauss 2008; van der Wel et al. 2014 | Today's discs are 21% as thick as wide; at z ≈ 1 small galaxies were as often elongated as discs | Today: depends on how spirals are chosen. Early cigars: widely seen, still argued over (2026 papers) | SDSS DR17 + Galaxy Zoo; Hubble 3D-HST/CANDELS; JWST CEERS shape catalogues. **~100 MB (+190 MB Hubble, +400 MB JWST)** | hours | ★★☆ |
| [R22](#r22) | Longo 2011 | 15,158 SDSS spirals show a handedness dipole of −0.0408 ± 0.011 (chance 7.9 × 10⁻⁴) | Independent tests find no preferred direction; Shamir still reports asymmetry, now with JWST (2025) | Longo's table, Galaxy Zoo mirror test, Shamir's catalogues, Subaru HSC spirals. **~50 MB** | minutes | ★☆☆ |
| [R23](#r23) | Wang et al. 2021 | Galaxies on the two sides of a filament differ by up to ≈100 km/s (3.3σ for cold, side-on ones) | Supported by simulations and follow-ups; no published test of the null method found | Tempel et al. 2014 filaments and SDSS galaxies (VizieR J/MNRAS/438/3465). **~40 MB** | minutes | ★★☆ |
| [R24](#r24) | Clowes et al. 2013; Lopez et al. 2022, 2024 | A 1,240 Mpc quasar group (3.81σ), a 1 Gpc arc (4.8σ) and a 400 Mpc ring (5.2σ) | Random skies and simulations give similar sizes; the authors dispute the method; ring untested | SDSS DR7 quasars, Mg II absorbers from SDSS DR7/DR12/DR16, DESI DR1 quasars. **~60 MB (~145 MB with DESI)** | minutes | ★★☆ |
| [R25](#r25) | Sylos Labini & Antal 2026 | Galaxy density falls as r^−0.8 up to ≈400 Mpc/h in DESI, with no levelling off | Others find smoothness at the expected scales; a distance-unit error is argued; sister paper retracted | DESI DR1 bright galaxies, BOSS DR12 CMASS, published sample counts. **140–340 MB (randoms 0.5–1.7 GB each)** | hours | ★★★ |
| [R26](#r26) | Kokorev et al. 2024 | 260 compact red sources at 4 < z < 9, ≈100 times more common than UV-selected quasars | Most show broad lines; black hole masses, sample completeness and later decline are disputed | Kokorev and Kocevski tables, DJA photometry and spectra of JWST fields. **2–3 GB** | minutes | ★★☆ |
| [R27](#r27) | Labbé et al. 2023; Boylan-Kolchin 2023 | Six candidates above 10¹⁰ M☉ at 7.4 < z < 9.1 need up to 99% of their gas turned into stars | Cosmology looks safe; several candidates are closer or host black holes; efficiency is still high | Labbé et al. table of 13 candidates, DJA spectra, halo counts from colossus. **~190 MB** | minutes | ★★☆ |

**[Stars and binaries](#g5)**

| # | Paper on trial | Claim | Where it stands | Data and download | Compute | Level |
|---|---|---|---|---|---|---|
| [R28](#r28) | Beuermann et al. 2013 | Two planets (7.0 and 1.7 Jupiter masses, 15.5 and 7.65 yr) shift the eclipses of NN Ser | Open: passed a first blind test, later eclipses broke the models; magnetic causes are being proposed | Published eclipse times since 1988, plus TESS, ZTF and AAVSO photometry. **~15 MB** | hours | ★★☆ |
| [R29](#r29) | Yee et al. 2020 | The 1.09-day orbit of WASP-12 b shrinks by 29 ± 2 ms per year (decay time 3.25 ± 0.23 Myr) | Confirmed for WASP-12 b; still disputed for WASP-4 b (decay or a distant companion) | Published transit and occultation times, six TESS sectors, WASP-4 times and velocities. **~15 MB** | minutes | ★☆☆ |
| [R30](#r30) | Doyle et al. 2011 | Eclipse shifts weigh Kepler-16 b at 0.333 ± 0.016 Jupiter masses; its transits should stop by 2018 | Planet undisputed; mass confirmed by velocities (0.313 ± 0.039). No published check that the transits ended | Kepler light curves, 17 TESS sectors, 143 SOPHIE velocities. **~150 MB** | overnight | ★★★ |
| [R31](#r31) | Sana et al. 2012 | 69 ± 9% of O stars have a close companion, and 71% will exchange mass with it | Widely accepted that most interact; the period law, mass ratios and effect of metals are debated | Radial velocities of O stars in the Milky Way, 30 Doradus and the SMC (VizieR). **~5 MB** | minutes | ★★☆ |
| [R32](#r32) | MacLeod et al. 2025 | Betelgeuse's 2,109 ± 9 day cycle is the orbit of a companion lighter than the Sun | Evidence has grown (6.1σ image, 2026); the mass is open and a second image is awaited | Radial velocities since 1896 (GitHub), Hipparcos and radio positions, AAVSO brightness. **~25 MB** | hours | ★★☆ |
| [R33](#r33) | Schaefer 2016 | Harvard plates show KIC 8462852 fading by 0.164 ± 0.013 magnitudes per century, 1890–1989 | Modern fading confirmed; the century-long fading is disputed, with plate archives disagreeing | DASCH plate magnitudes, Kepler full-frame images, AAVSO photometry. **~300 MB (30 MB without the Kepler images)** | minutes | ★★☆ |
| [R34](#r34) | van Leeuwen 2009 | The improved Hipparcos catalogue puts the Pleiades at 120.2 ± 1.9 pc, 10% closer than other methods | Distance settled near 135 pc by radio and Gaia; one published explanation for the error (Makarov) | Hipparcos (1997 and 2007 reductions) and Gaia DR3, from VizieR and the Gaia archive. **~40 MB** | seconds | ★☆☆ |

**[Supernovae and the expansion](#g6)**

| # | Paper on trial | Claim | Where it stands | Data and download | Compute | Level |
|---|---|---|---|---|---|---|
| [R35](#r35) | Bloom et al. 2012 | The star that exploded as SN 2011fe had a radius of at most about 0.02 R☉, so it was compact | Limit stands but rests on the explosion time; 0.5 days earlier makes it about twice as loose | Early photometry of SN 2011fe (arXiv source, Open Supernova Catalog JSON). **~27 MB** | seconds | ★☆☆ |
| [R36](#r36) | Hubble 1929 | Galaxy velocities grow with distance, with K = 465 ± 50 or 513 ± 60 km/s/Mpc from 24 galaxies | Value is about 7 times too high; the causes are known, and credit is shared with Slipher and Lemaître | Scanned 1929 tables, Cosmicflows-4 and NED-D distances. **~44 MB** | seconds | ★☆☆ |
| [R37](#r37) | Riess et al. 1998; Perlmutter et al. 1999 | Distant supernovae are too faint: acceleration at 2.8σ or 3.9σ (Riess), Λ > 0 at 99% (Perlmutter) | Widely accepted and much stronger in later data; arguments continue on statistics (R38) and age (R40) | Both 1998–99 supernova tables, from the arXiv sources (LaTeX and PostScript). **~1 MB** | seconds | ★☆☆ |
| [R38](#r38) | Nielsen et al. 2016 | 740 supernovae give at most about 3σ evidence for acceleration when analysed with a full likelihood | Same data give 4.2σ, or 11.2σ if flat (Rubin & Hayden); most accept acceleration, dispute goes on | JLA sample: 740 supernovae with full 2220 × 2220 covariance. **~145 MB** | minutes | ★★☆ |
| [R39](#r39) | Riess et al. 2022 | The local distance ladder gives H0 = 73.04 ± 1.04 km/s/Mpc, 5σ above Planck's 67.4 ± 0.5 | Unresolved: joint local methods give 73.50 ± 0.81 (7.1σ), Freedman et al. 70.4 from red giants | SH0ES data vector, design matrix and covariance; H0DN host distances. **~50 MB** | seconds | ★☆☆ |
| [R40](#r40) | Son et al. 2025 | Supernovae from younger stars are fainter by 0.030 mag/Gyr; corrected, q0 = +0.178 ± 0.061 | Open: two groups find no large age effect, the authors reply; no independent sign that expansion is slowing | Host ages (Gupta 2011, Rose 2019), Pantheon+, DES, DESI BAO, ZTF DR2 hosts. **<10 MB new (rest from D1, D5, D6)** | minutes | ★★★ |

**[Cosmology](#g7)**

| # | Paper on trial | Claim | Where it stands | Data and download | Compute | Level |
|---|---|---|---|---|---|---|
| [R41](#r41) | Lewis & Brewer 2023 | Flicker times of 190 quasars stretch as (1+z)^n, n = 1.28 (+0.28/−0.29); expansion predicts 1 | Refits give n = 1.14 ± 0.34; result assumes quasars do not evolve, and τ errors look too small | Fitted timescales of 190 quasars (Zenodo); 9,258 Stripe 82 light curves. **~20 MB (~50 MB with the larger sample)** | minutes | ★★☆ |
| [R42](#r42) | Webb et al. 2011; King et al. 2012 | α varies across the sky by 0.97 × 10⁻⁵ along one axis, at 4.06σ (293 gas clouds) | Much weakened: wavelength distortions found, and newer data disagree at 2.5–4σ | VizieR J/MNRAS/422/3370: 295 measurements of Δα/α with sky positions. **<3 MB** | seconds | ★☆☆ |
| [R43](#r43) | Risaliti & Lusso 2019; Lusso et al. 2020 | Quasar distances beyond z = 1.4 depart from standard cosmology by about 4σ (1,598 quasars) | Disputed: critics find that the X-ray/UV relation drifts with redshift; the authors find no drift in a cleaner 2026 sample | VizieR J/A+A/642/A150: UV and X-ray fluxes of 2,421 quasars. **<1 MB** | minutes | ★★☆ |
| [R44](#r44) | Jones et al. 2023 (preprint, v3 2026) | Four large-scale CMB anomalies together have a probability of at most 3 × 10⁻⁸ (over 5σ) in three of Planck's four maps | Preprint, under debate: a 2026 critique says that picking the best four of about 16 tests would leave 3σ | Planck 2018 and WMAP 9-year CMB maps; simulated skies. **0–25 MB on top of D3; up to ~6 GB for all methods** | hours | ★★☆ |
| [R45](#r45) | An et al. 2020 | Hot spots from a previous universe in Planck's map at better than 99.98% confidence | No accepted detection: 87% once ring size is searched fairly; the proponents maintain the claim | Planck SMICA and 70 GHz maps; WMAP 7-year W-band maps. **0–350 MB on top of D3** | hours | ★★☆ |
| [R46](#r46) | Amon et al. 2022; Secco et al. 2022 | DES Year 3: S8 = 0.759 (+0.025/−0.023), 2.3σ below the Planck value | KiDS-Legacy agrees with Planck (0.73σ); DES Year 6 stays 2.0–2.3σ low in S8 | Public shear correlations and covariances: DES Y3 and Y6, KiDS, HSC. **~60 MB** | overnight | ★★★ |

**[The Milky Way](#g8)**

| # | Paper on trial | Claim | Where it stands | Data and download | Compute | Level |
|---|---|---|---|---|---|---|
| [R47](#r47) | Shapley 1918 | The Sun is 13,000–15,800 parsecs from the centre of the globular clusters | Direction right, distance 1.6–1.9 times too large; modern cluster-based estimates (7.3–7.4 kpc) still fall short of 8.28 | Shapley's 69 clusters, typed from scans; Baumgardt and Harris catalogues. **<5 MB** | seconds | ★☆☆ |
| [R48](#r48) | Su, Slatyer & Finkbeiner 2010 | Two gamma-ray bubbles reach 50° from the Galactic Centre, power 4 × 10³⁷ erg/s | Bubbles accepted, cause open; a claimed 20 GeV dark matter halo may be part of them | Seven years of Fermi photons (Zenodo 48785), dust map, 2026 bubble templates. **~170 MB** | minutes | ★★☆ |
| [R49](#r49) | Daylan et al. 2016; Lee et al. 2016 | The central gamma-ray glow fits 36–51 GeV dark matter, or hundreds of faint sources (Bayes factor 10⁶) | Excess accepted, origin open: the preference for sources depends on the diffuse model | NPTFit set of Fermi counts at 2–20 GeV; Model O; 80 diffuse models. **~12 MB (+2 GB optional)** | overnight | ★★★ |

**[Planets](#g9)**

| # | Paper on trial | Claim | Where it stands | Data and download | Compute | Level |
|---|---|---|---|---|---|---|
| [R50](#r50) | Petigura et al. 2013; Foreman-Mackey et al. 2014 | 5.7 (+1.7/−2.2)% of Sun-like stars have a 1–2 R⊕ planet at 200–400 days | Still open: the same planets gave a third of that, and newer values span a wide range | 603 Kepler planets and completeness grid (GitHub), DR25 files. **~1 MB (+80 MB for DR25)** | minutes | ★★☆ |
| [R51](#r51) | Dumusque et al. 2012; Ribas et al. 2018 | Planets at 3.236 d (Alpha Cen B, 0.51 m/s) and 233 d (Barnard's star, 1.20 m/s) | Both explained without a planet; four smaller planets now reported around Barnard's star | HARPS, ESPRESSO, MAROON-X and HPF velocities (Nature, VizieR, arXiv). **~5 MB (+10 MB)** | hours | ★★☆ |
| [R52](#r52) | Madhusudhan et al. 2025 | DMS and/or DMDS in K2-18 b's mid-infrared spectrum at 3σ | Disputed: several teams find insufficient evidence; the original group still favours DMS | JWST MIRI, NIRSpec and NIRISS spectra on OSF. **<1 MB** | minutes | ★☆☆ |
| [R53](#r53) | Batygin & Brown 2016 | Six distant orbits line up, with a 0.007% probability of chance | Weakened: 1.9σ with 25 objects (2026); survey teams find no need for clustering | Minor Planet Center lists (2015 archive and today), JPL small-body database. **~3 MB** | minutes | ★★☆ |
| [R54](#r54) | Micheli et al. 2018 | A push of (4.92 ± 0.16) × 10⁻⁶ m/s² at 1 au away from the Sun, at 30σ | Push confirmed by an independent refit; its cause is still open | Authors' 216 positions (Nature spreadsheet), MPC, JPL DE440s. **~35 MB** | minutes | ★★☆ |
| [R55](#r55) | Agol et al. 2021 | Masses of all seven TRAPPIST-1 planets to 3–5% from transit times | Standard values; JWST times have drifted from the 2021 forecast, no refit found yet | 447 transit times (GitHub), 284 older and 23 JWST times (arXiv sources). **<2 MB (plus arXiv sources)** | hours | ★★★ |

<a id="start"></a>
## Where to start

- **A first afternoon (★☆☆).** [R36](#r36) (Hubble's 1929 table: one straight line, and an answer seven times too large), [R52](#r52) (K2-18 b: 29 data points), [R42](#r42) (is a constant of nature constant?), [R34](#r34) (how Hipparcos put the Pleiades too close).
- **Find it yourself in raw data.** [R11](#r11) (a pulsar from a few hundred gamma rays), [R10](#r10) (a 401 Hz pulse in X-rays), [R5](#r5) (a black hole's 450 Hz tone), [R48](#r48) (the Fermi bubbles).
- **Same data, opposite answers.** [R1](#r1), [R16](#r16), [R38](#r38), [R49](#r49), [R50](#r50).
- **Frozen forecasts, tested on newer data.** [R3](#r3) (a periodic quasar), [R28](#r28) (planets predicted from eclipses), [R30](#r30) (transits that should have stopped), [R7](#r7) (Gaia DR4 against a hidden black hole), [R53](#r53) (Planet Nine).
- **How surprised should we be?** Patterns noticed after the fact: [R18](#r18), [R22](#r22), [R24](#r24), [R44](#r44), [R45](#r45).
- **Multi-session (★★★).** [R25](#r25), [R30](#r30), [R40](#r40), [R46](#r46), [R49](#r49), [R55](#r55).

<a id="datanotes"></a>
## Data notes

Checked on 15 December 2026:

- **No accounts.** Every source below was chosen because it needs no login, proposal or e-mail form.
- **Tables hide in arXiv sources.** `arxiv.org/e-print/<id>` returns the paper's LaTeX, often the only machine-readable copy of a table and sometimes of a figure (vector plots can be read back exactly).
- **VizieR.** The CDS servers in Strasbourg were down that day. The mirror `vizier.cfa.harvard.edu` answered.
- **Gaia DR4** came out on 2 December 2026 and can be queried without login (`gaiadr4.gaia_source` at `gea.esac.esa.int/tap-server/tap`). Some source ids changed between DR3 and DR4.
- **Zenodo** refused some browser-like User-Agent strings and accepted `python-requests`.
- **X-ray and gamma-ray photon files** (RXTE, Fermi) open with `astropy` alone; NASA's HEASoft and Fermitools are not needed for what is done here.
- **Compute** in the map is the main analysis on a desktop with 16 threads and 24 GB of memory, without a graphics card. Sizes are downloads.

Before the specs were written, the key data files were opened and short feasibility tests were run for most projects. Those tests showed that a project can be done. They are not results, so their numbers are not given here.

---

<a id="g1"></a>
## Black holes

<a id="r1"></a>
### R1. Did GW150914 ring with one tone or two? ★★☆

**The paper.** Isi, Giesler, Farr, Scheel & Teukolsky 2019 (PRL 123, 111102; arXiv:1905.00869). **Claim:** the black hole left by GW150914 rang with its main tone and a first overtone; zero overtone amplitude is disfavoured at 3.6σ. Two tones test whether mass and spin alone describe a black hole.

**The argument.** Cotesta et al. (2022, arXiv:2201.00822) find no support in the same data and blame noise and the choice of start time. Isi & Farr (2023, arXiv:2310.13869) point to a short segment and a time-stamp bug in that analysis. Carullo et al. (2023, arXiv:2310.20625) correct both and still find negative evidence at almost every start time. Other groups get 1.8σ (Finch & Moore 2022, arXiv:2205.07809), Bayes factors of 10 to 26 with a fixed start time, read as support for Isi (Y.-F. Wang et al. 2025, arXiv:2310.19645), and 1.10 ± 0.03 with time and sky position free (Correia et al. 2024, arXiv:2312.14118). GW150914 remains disputed; the much louder GW250114 does need two modes (LVK 2025, arXiv:2509.08099).

**Background.** A newly merged black hole settles by emitting damped tones, whose pitch and decay depend only on its mass and spin. The main tone is called 220. Its overtone 221 fades about three times faster, in about 1.3 ms, so it matters only near the peak, when the merger may not be over.

**Data.**
- Strain, 32 s at 16 kHz: `H-H1_GWOSC_16KHZ_R1-1126259447-32.hdf5` and its `L-L1` twin in `gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/` (4.1 + 3.9 MB).
- Noise, same folder: `H-H1_GWOSC_4KHZ_R1-1126257415-4096.hdf5` and twin (130 + 126 MB).
- `GW250114_082203` on GWOSC: 4096 s at 4 kHz (41 MB per detector).

**Replicate.**
1. *Reproduce.* High-pass at 20 Hz, downsample to 2048 Hz, take the noise autocorrelation from 64 s off-source. Fit 220, then 220 + 221, to 0.5 s from GPS 1126259462.423.
2. *Stress.* Keep 16 kHz sampling and move the start in 0.1 ms steps over ±2.5 ms; cut the segment to 0.1 s; change the prior and the noise estimate. Which choice turns Isi into Cotesta?
3. *Extend.* Inject 220-only signals into off-source noise and count false overtones. Run the unchanged code on GW250114.

**Numbers to hit.** Isi (text): 3.6σ (mean overtone amplitude over its standard deviation); 68 ± 7 M☉; spin 0.63 ± 0.16; overtone frequency offset from the Kerr value −0.05 ± 0.2 (fractional). Cotesta (text): log10 B = −0.60 at Isi's start time, with 16 kHz data and a 0.1 s segment.

**Why we might differ.** The sample grid, the noise estimate and the amplitude prior each move the answer.

**Figure to keep.** Overtone significance against start time, one line per analysis choice.

**Watch out for.** Livingston sees the signal 7 ms before Hanford, nearly inverted. A prior flat in sine and cosine amplitudes is not flat in total amplitude. Masses are detector-frame. A 3σ amplitude and a Bayes factor near 1 can both be correct: they answer different questions.

**Builds on.** C1 (strain, whitening), I7 (GW250114's ringdown), N6 (Kerr geometry).

<a id="r2"></a>
### R2. Do merged black holes echo? ★★☆

**The paper.** Abedi, Dykaar & Afshordi 2017 (PRD 96, 082004; arXiv:1612.00266). **Claim:** LIGO's first three black hole mergers are followed by faint repeats at the predicted spacing, with a chance probability of 0.011 (2.5σ). Echoes would mean that something reflects waves just outside the horizon.

**The argument.** Ashton et al. (2016, arXiv:1612.05625) object to the significance estimate; the authors reply that this changes it by at most about 0.3σ (2017, arXiv:1701.03485). Westerweck et al. (2018, arXiv:1712.09966) use 4096 s of data per event and get 0.020 to 0.032, rising to 0.14–0.18 with wider parameter ranges. Later searches find nothing significant: Uchikata et al. (2019, arXiv:1906.00838), Tsang et al. (2020, arXiv:1906.11168), LVK (2021, arXiv:2112.06861), Wu et al. (2026, arXiv:2512.24730, including GW250114). Abedi (2022, arXiv:2301.00025) finds no significant signal in 47 events, with GW190521 as a possible exception.

**Background.** In general relativity nothing comes back out of a horizon. If a partly reflecting surface sits just outside it, part of the signal bounces between it and the region where light can orbit, and leaks out as weakening copies. Their spacing follows from the final mass and spin once the surface is placed about one Planck length from the horizon.

**Data.**
- Best-fit waveforms: `gwosc.org/s/events/GW150914/GW150914_4_template.hdf5`, same pattern for `GW151226` and `LVT151012` (1.06 MB each).
- Strain, 4096 s at 4 kHz, in `gwosc.org/eventapi/json/GWTC-1-confident/` under `GW150914/v3/`, `GW151226/v2/`, `GW151012/v3/` (711 MB together) and `GW170104/v2/` (255 MB).

**Replicate.**
1. *Reproduce.* Keep only the end of the waveform, from a cutoff shortly before the merger onwards, repeat it with alternating sign and damping, and run a matched filter around the predicted time. Get the p-value from the same 32 s, then from 4096 s.
2. *Stress.* Widen the ranges of damping and cutoff, change the segment length, try every combination of events.
3. *Extend.* Freeze the recipe, state what would count as support, then run it once on GW170104 (Westerweck et al. already include it) and GW250114. The first has a template file like the others. The second has none, so generate its waveform from the published masses and spins.

**Numbers to hit.** Spacings 0.2925 ± 0.0092, 0.1013 ± 0.0115 and 0.1778 ± 0.0279 s for GW150914, GW151226 and LVT151012 (Eq. 6). Signal-to-noise 4.21 for GW150914 (p = 0.11), 6.96 combined (Table I). Westerweck: 0.020 ± 0.009 with 16 s segments, 0.032 ± 0.016 with 32 s.

**Why we might differ.** Westerweck's p-values rest on 5 louder segments of 250, or 4 of 125.

**Figure to keep.** The p-value for every combination of events, with the published one marked.

**Watch out for.** LVT151012 was renamed GW151012; only the template keeps the old name. Hanford data for GW151226 start only 122 s before the event. The best fit sits on the edge of its allowed range, and Westerweck et al. show that the search prefers weak damping even in pure noise. The first arXiv version quotes 1 in 270.

**Builds on.** C1 (whitening, matched filter), R1 (ringdown), N5 (what a horizon is).

<a id="r3"></a>
### R3. Is PG 1302-102 a pair of black holes, or one that flickers? ★★☆

**The paper.** Graham et al. 2015 (Nature 518, 74; arXiv:1501.01375). **Claim:** this quasar brightens and dims with a period of 1,884 ± 88 days, most plausibly because two supermassive black holes orbit each other.

**The argument.** D'Orazio et al. (2015, arXiv:1509.04301) explain the wave as light boosted by orbital motion. Vaughan et al. (2016, arXiv:1606.02620) show that random flicker fits far better than a pure sine and sometimes fakes a few cycles (1 to 2 in 1,000 simulations). Liu et al. (2018, arXiv:1803.05448) find weaker evidence after adding ASAS-SN data. Zhu & Thrane (2020, arXiv:2004.10944) compare flicker alone with flicker plus a wave: the wave is strongly supported, with a slight preference for one that wanders. Rigamonti et al. (2025, arXiv:2504.06331) prefer a disturbed gas disc around one black hole, without excluding a pair. Basu et al. (2026, preprint, arXiv:2608.29682) see hints of the period in the radio spectrum. Fu et al. (2025, arXiv:2507.21671) note that the optical period seems to lengthen.

**Background.** Merging galaxies should bring their central black holes into a tight orbit. All quasars also flicker at random, most strongly on long timescales (red noise). The usual model is a damped random walk, pulled slowly back to the mean.

**Data.**
- `github.com/ZhuXJ1/SuperBayes`, folder `data/`: 290 CRTS, 626 LINEAR and 232 ASAS-SN points (37 kB). Files ending in `_sim` or `_noise` are simulated.
- ZTF: `irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+196.3875+-10.5554+0.0006&BANDNAME=g,r&FORMAT=CSV` (142 kB).
- Gaia DR4, 65 transits: `gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&ID=3622979843899961472&RELEASE=Gaia+DR4&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=votable_plain` (42 kB).

**Replicate.**
1. *Reproduce.* Fit the CRTS points with a sine, a damped random walk, and both. Compute the evidence for each.
2. *Stress.* Change the noise model and priors. Simulate random-walk quasars with CRTS sampling, count those that look as periodic, and scale to 247,000.
3. *Extend.* Freeze the 2015 sine, then score its prediction on the Gaia and ZTF data.

**Numbers to hit.** Graham: amplitude about 0.14 mag; only 1 of 247,000 simulated random-walk quasars passes their selection. Vaughan (text): sine period 4.65 ± 0.06 yr, χ² = 85.7 for 287 degrees of freedom, log10 B > 60 for random walk over sine. Zhu & Thrane (Table 3), gain from adding a sine: ln B = 9.1 (CRTS) and 12.7 (all data) over their red noise with a free exponent, but only 4.8 and 5.3 over a damped random walk (row 4 minus row 3). Fu (appendix): 2,296 ± 51 days.

**Why we might differ.** The evidence depends on priors and on how survey errors are rescaled.

**Figure to keep.** Twenty years of brightness with the frozen 2015 sine drawn through it.

**Watch out for.** The public CRTS points (2005 to 2013) cover only about 1.6 cycles, and their errors are 4 to 5 times too large. Surveys need offsets (0.17 mag for ASAS-SN), and G, g, r and V differ. Gaia times count from JD 2455197.5. Zhu & Thrane's all-data value uses LINEAR averaged to one-day bins (138 points, `PG1302_LINEAR_binned1.dat`). Check the SuperBayes parameter definitions against the paper.

**Builds on.** I17 (quasar flicker), I3 (quasars), I8 (gravitational waves from such pairs), D6 (ZTF data).

<a id="r4"></a>
### R4. One law for all black holes, from ten Suns to a billion? ★☆☆

**The paper.** Merloni, Heinz & Di Matteo 2003 (MNRAS 345, 1057; arXiv:astro-ph/0305261). **Claim:** one relation links radio luminosity, X-ray luminosity and mass for all accreting black holes: log L_R = 0.60 log L_X + 0.78 log M + 7.33 (luminosities in erg/s, mass in M☉), with a scatter in L_R of 0.88 dex (a factor of about 8).

**The argument.** Falcke et al. (2004, arXiv:astro-ph/0305335) found it independently. Bregman (2005, arXiv:astro-ph/0511368, later withdrawn by the author as superseded) argued that it mostly plots distance against distance, since shuffled radio fluxes give the same relation. Merloni et al. (2006, arXiv:astro-ph/0601286) shuffled a million times: distance does create a correlation, but never one as tight as the real one. Gültekin et al. (2019, arXiv:1901.02530) confirm the plane with directly measured masses, yet it predicts a mass only to about 1 dex. Radio-loud and radio-quiet quasars follow different planes (Bariuan et al. 2022, arXiv:2201.04666). A version in millimetre light, for 48 nearby galaxies, predicts mass with 0.40 dex of scatter (Ruffa et al. 2024, arXiv:2307.13872).

**Background.** Gas falling into a black hole shines in X-rays, and jets shine in radio. If the physics is the same at every mass, three numbers lie on one plane. But luminosity is flux times distance squared, so over a wide range of distances any two luminosities look correlated.

**Data.**
- Merloni's Table 1 (149 entries): `radio_x_rev.tex` in `arxiv.org/e-print/astro-ph/0305261` (238 kB).
- Gültekin: `agndata.tex`, `xrbdata.tex`, `xrbsample.tex` in `arxiv.org/e-print/1901.02530` (4.1 MB).
- 353 quasars: `Supplemental_data_table_1.txt` in `arxiv.org/e-print/2201.04666` (234 kB). Millimetre table: `IRuffa_mmFP.tex` in `arxiv.org/e-print/2307.13872` (320 kB).

**Replicate.**
1. *Reproduce.* Parse Table 1, drop the limits, and fit the plane with the paper's symmetric estimator (equal errors on all three axes).
2. *Stress.* Shuffle the radio fluxes, rebuild the luminosities and refit, many times. Try ordinary regression, and each Galactic source only once.
3. *Extend.* Fit the quasars and the millimetre plane. Compare scatters in the same variable: 0.88 dex is in radio luminosity, 0.40 dex is in mass.

**Numbers to hit.** Merloni: 0.60 ± 0.11, 0.78 (+0.11/−0.09), 7.33 (+4.05/−4.07), 0.88 dex (Eq. 5); 0.57 and 0.77 with ordinary regression; partial Kendall τ at fixed distance 0.255 (Table 2). Merloni 2006: correlation 0.979 for 117 detections (3C 273 removed), reached by none of 10⁶ shuffles (by 3 for galaxies alone). Gültekin (abstract): radio slope 1.09 ± 0.10, X-ray slope −0.59 (+0.16/−0.15).

**Why we might differ.** The paper's estimator cannot handle limits and the text does not say whether they were dropped. All points get the same assumed error.

**Figure to keep.** The real plane beside a shuffled one, on the same axes.

**Watch out for.** Some table rows span two lines. LS 5039 has five rows with an assumed mass of 10 M☉. Galactic black holes have similar masses, so the mass slope rests on the gap between two groups. Merloni predicts radio luminosity and Gültekin predicts mass, in different units; they are not inverses.

**Builds on.** I1 (black hole masses), I4 (X-ray binaries), I3 (quasars).

<a id="r5"></a>
### R5. Can three X-ray tones weigh a black hole? ★★☆

**The paper.** Strohmayer 2001 (ApJ 552, L49; arXiv:astro-ph/0104487) found a 450 Hz tone in GRO J1655-40's X-rays, beside a known one near 300 Hz. Motta et al. 2014 (MNRAS 437, 2554; arXiv:1309.3652) added a 17.3 Hz tone. **Claim:** together they give 5.31 ± 0.07 M☉, matching the optical mass (5.4 ± 0.3 M☉), and a spin of 0.290 ± 0.003.

**The argument.** The shape of the X-ray spectrum gives a higher spin, 0.65–0.75 (Shafee et al. 2006, arXiv:astro-ph/0508302). Bambi (2015, arXiv:1312.2228) notes that both could hold if the object is not a standard (Kerr) black hole. Stuchlík & Kološ (2016, arXiv:1603.07366) show that two other models also match the optical mass, with spins near 0.275. Belloni et al. (2012, arXiv:1207.2311) searched 22 black holes and, after counting trials, found such fast tones in only two. Rink et al. (2022, arXiv:2107.06828) fit pairs of tones instead; their masses centre near 6.7 M☉ but still allow Motta's value. A second set of three tones, in XTE J1859+226, again matches the optical mass (Motta et al. 2022, arXiv:2209.10376), while X-ray spectra give that black hole a far higher spin, 0.99 against 0.15 (Mall et al. 2024, arXiv:2309.05018). The spin is unsettled.

**Background.** Gas close to a black hole circles hundreds of times per second, and its X-rays sometimes flicker almost regularly (quasi-periodic oscillations). In the relativistic precession model the three tones are the orbit itself, the precession of its closest point, and the wobble of a tilted orbit, all at one radius, so they fix mass, spin and radius.

**Data.**
- RXTE raw files: `heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO1/P10255/`, no login. Start with `10255-01-10-00/pca/`: `FS3b` holds photons above about 13 keV, `FS3f` the 2–12 keV band (89 MB).
- The 450 Hz tone is also in `-06-01`, `-07-00`, `-09-00` and `-17-00` (about 330 MB for all five).

**Replicate.**
1. *Reproduce.* Average power spectra of short pieces above 13 keV and fit the peak. Then solve the three orbital equations.
2. *Stress.* Use the paper's second set, which has only two tones (18.3 and 451 Hz), so fix the mass and solve for spin and radius. Swap which tone is which. Count the trials: bands, observations, frequencies.
3. *Extend.* Repeat on XTE J1550-564, where two tones and the optical mass gave a spin of 0.34 ± 0.01 (Motta et al. 2014b, arXiv:1312.3114).

**Numbers to hit.** Strohmayer (text): 449.3 ± 5 Hz, rms 4.8 ± 0.6%, chance 2 × 10⁻⁸. Motta: 17.3 ± 0.1, 298 ± 4 and 441 ± 2 Hz (Table 2); 5.307 ± 0.066 M☉, spin 0.286 ± 0.003, radius 5.677 ± 0.035 GM/c² (Table 3).

**Why we might differ.** The 1% errors take the model as exact. Energy cuts change the rms.

**Figure to keep.** Spin against mass, one curve per tone, crossing at a point, with the optical mass as a band.

**Watch out for.** Motta's abstract gives spin 0.290, Table 3 gives 0.286. Their three tones come from an average of three observations (`-06-01`, `-07-00`, `-17-00`). Only event words with the marker bit set are photons. `FS` numbers change meaning between programmes, so read `DATAMODE`. Strohmayer gives the width as 19.6 Hz in the text and 40 Hz (FWHM) in the abstract. Folders ending in A or Z are slews.

**Builds on.** I4 (X-ray binaries), N6 (Kerr orbits).

<a id="r6"></a>
### R6. Do giant black holes flicker like Cygnus X-1? ★☆☆

**The paper.** Uttley & McHardy 2001 (MNRAS 323, L26; arXiv:astro-ph/0103367). **Claim 1:** the X-ray flicker of Cygnus X-1 grows in proportion to its brightness, with slope 0.326 ± 0.017. McHardy et al. 2006 (Nature 444, 730; arXiv:astro-ph/0612273). **Claim 2:** the flicker has a characteristic time that grows with black hole mass and shrinks with luminosity, log T = 2.10 log M − 0.98 log L − 2.32, from Cygnus X-1 to galaxies.

**The argument.** Claim 1 stands. Uttley et al. (2005, arXiv:astro-ph/0502112) argue that it implies a multiplicative process and excludes a sum of independent flares. Scaringi et al. (2012, arXiv:1201.0759) find the same relation in a white dwarf. Claim 2 is disputed in part. González-Martín & Vaughan (2012, A&A 544, A80; arXiv:1205.4255) use twice as many galaxies: the mass dependence stays, the luminosity term is consistent with zero. González-Martín (2018, arXiv:1803.05925) roughly recovers McHardy's relation in stretches free of absorbing gas. Lefkir et al. (2025, arXiv:2510.14529), with bends in 50 galaxies, again find a weak luminosity term, about −0.15.

**Background.** The rms is the typical size of the variations. If slow changes far out in the gas disc multiply faster changes further in, the rms follows the mean brightness. Below the bend time the flicker fades quickly: a fraction of a second in Cygnus X-1, 7 minutes to 62 days in galaxies.

**Data.**
- Cygnus X-1, 23 October 1996: the nine `FS3b` files in `heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO1/P10241/10241-01-01-000/pca/` (21 MB). Each 4 s row holds 2048 time bins × 8 energy bands; their sum is the paper's 2–13.1 keV band.
- Bend times: `frequencies.tex` in `arxiv.org/e-print/1205.4255` (116 kB); `tables/results.tex` and `tables/sample_table.tex` in `arxiv.org/e-print/2510.14529` (1.6 MB).

**Replicate.**
1. *Reproduce.* Measure the 0.1–10 Hz rms in 10 s segments, subtract the photon noise, average in flux bins and fit a line. Then regress bend time on mass, with and without luminosity.
2. *Stress.* Simulate red noise, plain and exponentiated; only the second should show the line. Leave out one galaxy at a time. Lower the masses of NGC 4395 and NGC 5506 to 10^4.5 and 10^6.5 M☉.
3. *Extend.* Repeat with SAX J1808.4-3658 (`AO3/P30411/30411-01-06-00`, event files `FS4f`, 39 MB). Refit the 2025 table and predict Cygnus X-1's bend (13.2 ± 6.0 Hz in the 2012 paper) from galaxies alone.

**Numbers to hit.** Cygnus X-1: 0.326 ± 0.017, offset 850 ± 130 counts/s, χ² = 28.7 for 22 degrees of freedom. González-Martín & Vaughan: mass only 1.09 ± 0.21 and −1.70 ± 0.29; with luminosity 1.34 ± 0.36, −0.24 ± 0.28 and −1.88 ± 0.36; luminosity −0.70 ± 0.30 with smaller masses for the two galaxies and NGC 6860 removed.

**Why we might differ.** Energy range and background change the offset. Mass and luminosity are correlated in about 20 galaxies, so a few adopted masses decide the result.

**Figure to keep.** Bend time against mass over seven powers of ten, Cygnus X-1 at one end.

**Watch out for.** The 2001 errors are 90%, for two parameters. Use absolute rms in counts per second. Keep times with all five detectors on. The 2012 text says 22 galaxies, but ESO 113-G10 has no mass, which leaves 21. Where a galaxy is listed twice, the fit uses the new 2012 bend, except for PKS 0558-504. The relation uses days, 10⁶ M☉ and 10⁴⁴ erg/s. The tables list bend frequencies, and the bend time is the inverse: the 2012 table gives log Hz and log M☉, the 2025 tables give bends per day, masses in 10⁷ M☉ and the 5100 Å luminosity instead of the total one.

**Builds on.** I4 (X-ray binaries), I2 (galaxy black hole masses), I17 (optical flicker), R5 (same satellite).

<a id="r7"></a>
### R7. Is a hidden black hole in the Large Magellanic Cloud throwing stars at us? ★★☆

**The paper.** Han et al. 2025 (ApJ 982, 188; arXiv:2502.00102). **Claim:** of 21 stars escaping the Milky Way, 9 trace back to the centre of the Large Magellanic Cloud (LMC) and 7 to our Galactic Centre. The LMC would then hide a black hole of about 6 × 10⁵ M☉.

**The argument.** Boubert & Evans (2016, arXiv:1606.02548) showed that such stars would pile up towards Leo, where half of these 21 had already been found. Erkal et al. (2019, arXiv:1804.10197) traced one star, HVS3, to the LMC. Boyce et al. (2017, arXiv:1612.00045) find only an upper limit, 10^7.1 M☉, from the LMC's rotation. Lucchini & Han (2025, arXiv:2510.03393) use three such stars to fix the LMC's past orbit. Chisholm et al. (2026, preprint, arXiv:2609.16177) note that there is no direct detection and predict where to look. We found no published objection and no study with Gaia DR4 yet. The replication tests the 9-to-7 split: eleven of the 16 stars fit both centres and are assigned by a log likelihood ratio that never exceeds ±0.6 (Table 1).

**Background.** A black hole can split a close binary, capturing one star and flinging out the other at 1,000 km/s or more (the Hills mechanism). From a star's position, distance and 3D velocity you can run its orbit backwards. The LMC moves at about 300 km/s, which boosts stars thrown forwards.

**Data.**
- The 21 stars: table `tab:hvs_data` in `sample631.tex`, inside `arxiv.org/e-print/2502.00102` (8.4 MB).
- Gaia DR4 proper motions: `gaiadr4.gaia_source` at `gea.esac.esa.int/tap-server/tap/sync`, no login. HVS18 is now `2872564390598394368`, HVS21 `834069905716511488`. HVS3 is `4777328613382967040`.
- Optional Milky Way + LMC model: Zenodo record 7832267 (547 MB).

**Replicate.**
1. *Reproduce.* Draw 10,000 samples per star, integrate 400 Myr back with `gala` in a moving Milky Way + LMC, and compute the p-value for each centre: treat the closest-approach points as a 3D Gaussian and use χ² with 3 degrees of freedom.
2. *Stress.* Vary both masses, the LMC's motion and the distance scale. Replace the Gaussian approximation by the samples. Count how many random stars pass p > 0.05.
3. *Extend.* Swap in DR4 and add HVS3. Redoing the black hole mass needs the paper's model of how stars are ejected and which of them the survey would see; treat that as a separate, much larger job.

**Numbers to hit.** 9 and 7, with 5 stars fitting neither centre, and the p-values per star (Table 1); 11 of 21 stars in 5% of the survey area (Section 1); mean ejection speed 487 ± 50 km/s from the LMC; log mass 5.8 (+0.2/−0.4).

**Why we might differ.** Our two-galaxy potential differs from their simulation. With DR4's smaller errors, the LMC's orbit and the distances start to dominate.

**Figure to keep.** The sky with all 21 paths run backwards, ending at one galaxy or the other.

**Watch out for.** The table appears twice in the source, once commented out; only that copy gives sky positions (l, b). Let the Milky Way's centre move too. Distances come from stellar models and may share an error. The survey covers only the SDSS area, mostly northern sky.

**Builds on.** L5 (tracing runaway stars), K5 (the halo's gravity), H1 (our central black hole), J7 (two moving galaxies).

---

<a id="g2"></a>
## Neutron stars

<a id="r8"></a>
### R8. How hard are neutron stars kicked at birth? ★★☆

**The paper.** Hobbs, Lorimer, Lyne & Kramer 2005 (MNRAS 360, 974; arXiv:astro-ph/0504584). **Claim:** the birth speeds of pulsars younger than 3 million years follow a single Maxwellian distribution with σ = 265 km/s, a mean of about 400 km/s. That number sits inside many predictions of how often neutron stars merge.

**The argument.** Verbunt, Igoshev & Cator (2017, arXiv:1708.08281) and Igoshev (2020, arXiv:2002.01367) find two populations, one slow and one fast. Disberg & Mandel (2025, arXiv:2505.22102) trace the 265 km/s to the fit itself: it compared a histogram in the logarithm of speed with a curve for speed, without the conversion factor (a Jacobian). Their corrected kicks are log-normal and peak near 150–200 km/s, and they argue that the two populations are small-number noise. A 2026 preprint adds a very slow group, about 10% of births (Shariat, El-Badry & Naoz, arXiv:2610.04005).

**Background.** A supernova is never perfectly symmetric, so the newborn neutron star recoils. We see only its motion across the sky (proper motion times distance), never the part along the line of sight, so the 3D speeds have to be inferred statistically. Distances come from parallax (accurate, few pulsars) or from the delay of radio pulses by free electrons plus a model of the Galaxy's gas (many pulsars, rougher).

**Data.**
- Hobbs's own tables: `table1.tex` (233 pulsars: proper motion, distance, speed) and `table2.tex` (ages) inside the arXiv source `arxiv.org/e-print/astro-ph/0504584` (97 kB).
- The ATNF Pulsar Catalogue: `https://www.atnf.csiro.au/research/pulsar/psrcat/downloads/psrcat_pkg.tar.gz` (1.25 MB; v2.9.0 has 4,503 pulsars). The 2025 paper used v2.6.0, `psrcat_pkg.v2.6.0.tar.gz` in the same folder.

**Replicate.**
1. *Reproduce.* Select the 46 young pulsars with a 2D speed, histogram the speeds in equal logarithmic bins, recover the 3D distribution, and fit a Maxwellian the 2005 way. Then put the Jacobian in and watch σ move.
2. *Stress.* Fit the same 46 speeds unbinned; drop the two fastest; swap model distances for parallaxes; try age cuts of 1, 3 and 10 Myr; compare one Maxwellian, two, and a log-normal. Draw small samples from a single-peaked distribution and count how often two peaks appear by chance.
3. *Extend.* Repeat with the current catalogue, which has parallaxes the 2025 paper did not.

**Numbers to hit.** Hobbs: σ = 265 km/s with reduced χ² = 0.6; mean 3D speed 431 ± 60 km/s from the 46 2D speeds, and 400 ± 40 km/s from the 1D speeds of all 73 young pulsars. Disberg & Mandel: log-normal with μ = 5.60 ± 0.12 and σ = 0.68 ± 0.10 (48 pulsars with parallaxes, younger than 10 Myr). Igoshev: 20 (+11/−10)% with σ = 56 km/s, the rest with σ = 336 km/s.

**Why we might differ.** A Maxwellian has no long tail, so a few very fast pulsars with uncertain distances control the fit. The electron-density model, the Sun's motion and Galactic rotation each shift the speeds.

**Figure to keep.** The 3D speeds recovered from the same 46 pulsars, drawn twice with the same Maxwellian over both: it seems to fit the logarithmic bins and misses the linear ones.

**Watch out for.** The log-normal's μ and σ are in natural logarithms of km/s. Hobbs's σ is the spread along one axis; the mean 3D speed is 1.6σ. Table 1 mixes ecliptic and celestial proper motions and includes recycled pulsars. Parallax distances need a prior. Characteristic age is only a rough age.

**Builds on.** C2 (pulsar catalogue), L3 (the Crab's and Cas A's kicks), H3 (the Galaxy's gravity).

<a id="r9"></a>
### R9. What is slowing the Crab pulsar down? ★☆☆

**The paper.** Lyne, Jordan, Graham-Smith, Espinoza, Stappers & Weltevrede 2015 (MNRAS 446, 857; arXiv:1410.0886). **Claim:** over 45 years the Crab pulsar's braking index averages 2.342(1), well below the 3 of a spinning magnet in empty space, and glitches account for part of the gap.

**The argument.** Nobody disputes the measured slowdown; the cause is open. The authors propose that the magnetic axis is slowly tilting away from the spin axis. Čadež et al. (2016, arXiv:1512.05606) use the same observatory's data, find the index jumping between 2.1 and 2.6 at glitches, and favour the pulsar's surroundings. Zhang et al. (2022, arXiv:2212.04674) fit a magnet plus a particle wind. Zheng et al. (2025, arXiv:2503.23678) study the 2017 glitch and favour the superfluid interior.

**Background.** A pulsar loses spin frequency ν at a rate ν̇, and ν̈ says how that rate changes. The braking index n = νν̈/ν̇² identifies the brake: 3 for a rotating magnet, 1 for a particle wind. A glitch is a sudden small spin-up. In the Crab, glitches also leave a lasting change in ν̇.

**Data.**
- Jodrell Bank monthly ephemerides: `https://www.jb.man.ac.uk/pulsar/crab/crab2.txt` (43 kB, May 1988 to now) and `crab.txt` in the same folder (7 kB, 1982–1988).
- Glitch table: `https://www.jb.man.ac.uk/pulsar/glitches/gTable.html` (1.8 MB, 32 Crab glitches).
- 1968–1982 exists only as plots: `spin.eps` and `spindown.eps` in `arxiv.org/e-print/1410.0886`. The points are separate vector shapes, so they can be read back.
- Optional: Fermi's Crab photons, `J0534+2200_3p0deg_50MeV_300000MeV_105deg_128_3.fits` in `https://heasarc.gsfc.nasa.gov/FTP/fermi/data/lat/catalogs/3PC/photon/3deg_50MeV/` (110 MB).

**Replicate.**
1. *Reproduce.* Fit ν against time with a Taylor series up to the third derivative, as the paper does, and compute n at MJD 48442.5. Then fit the paper's model: a smooth slowdown plus, at each glitch, a lasting step in ν̇, 54% of it at once and 46% building up over about 320 days.
2. *Stress.* Move the start and end dates. Leave out 0, 90 or 300 days after each glitch. Use the printed errors, then errors scaled to the scatter. Compare a constant n with steps against an n that jumps.
3. *Extend.* Predict 2014–2026 from the 2015 model, then compare. Measure the lasting step of the 2017 glitch, the Crab's largest (Shaw et al. 2018, arXiv:1805.05110).

**Numbers to hit.** n = 2.342(1) for 1968–2013 (abstract); n = 2.519(2) before the 1975 glitch; ν̇ = −3.77535(2)×10⁻¹⁰ Hz/s and ν̈ = 1.1147(5)×10⁻²⁰ Hz/s² at MJD 48442.5 (table of spin parameters); glitch steps lower ν̈ by about 6% (−0.066(4)×10⁻²⁰ Hz/s²); build-up time of the lasting step 320 ± 20 days. Zheng: −434(3)×10⁻¹⁵ Hz/s for 2017 and the three small glitches after it.

**Why we might differ.** The public tables start in 1982, and n depends on which glitches fall in the window. The authors fitted arrival times; we fit monthly summaries.

**Figure to keep.** ν̇ minus a straight line, 1968–2026, with every glitch marked, so that the lasting steps are visible.

**Watch out for.** The column layout of `crab2.txt` changes over the years, so find the frequency by its value near 30. The error on ν is in units of its last digit; ν̇ and its error are both in 10⁻¹⁵ Hz/s. Glitch months have extra rows. The formal errors ignore timing noise. The paper's text prints 2.349(1) once; its abstract and table give 2.342.

**Builds on.** C2 (period and slowdown), C8 (glitches and the interior), L3 (the Crab nebula).

<a id="r10"></a>
### R10. How fast does a neutron star spin while it pulls in gas? ★★☆

**The paper.** Wijnands & van der Klis 1998 (Nature 394, 344; arXiv:astro-ph/9804216) found the pulses; Chakrabarty & Morgan 1998 (Nature 394, 346; arXiv:astro-ph/9804248) found the orbit. **Claim:** SAX J1808.4−3658 spins 401 times a second while pulling gas from a companion that it circles every two hours. It was the first object of its kind, and supports the idea that infalling gas spins old neutron stars up to millisecond periods.

**The argument.** Nobody disputes the pulsar. The open question is the orbital period. Hartman et al. (2008, arXiv:0708.0211) found it growing by 3.5(2)×10⁻¹² s/s, and Patruno et al. (2012, arXiv:1111.6967) found the growth accelerating. Illiano et al. (2023, arXiv:2212.09778) found the first sign of a decrease. Papitto et al. (2026, arXiv:2610.09477) add the 2025 outburst and fit a swing of about 22 years plus a slow shrinkage, though the fit is still statistically poor. A changing shape of the companion is the suspected cause.

**Background.** The orbit shifts the pulse frequency up and down (the Doppler effect). Correcting photon times for the motion of the satellite and the Earth is called barycentring. Folding means stacking photons at a trial period to reveal a pulse.

**Data.**
- RXTE, April 1998, no login: `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO3/P30411/` (about 290 MB for 11–18 April).
- The discovery file there: `30411-01-01-03S/pca/SE7_80b1780-80b2362.evt.gz` (18 MB, 2.8 million events at 1/8192 s). Satellite positions are in the `orbit/` folders.
- Later outbursts: NICER 2019 and 2022 under `https://heasarc.gsfc.nasa.gov/FTP/nicer/data/obs/`; NuSTAR 2025, observations `81101346002` and `81101311002`.

**Replicate.**
1. *Reproduce.* Find the 401 Hz peak in the discovery file. Barycentre the rest, follow the frequency, and fit the orbit by pulse phase.
2. *Stress.* Skip the satellite correction. Shift the sky position by 20″. Search 50–2,000 Hz blind and count trials. Fold at half the frequency to check that 401 Hz is the true spin.
3. *Extend.* Measure when the pulsar passes the same orbital point in 2019, 2022 and 2025. Compare a parabola with a sinusoid.

**Numbers to hit.** Chakrabarty & Morgan, Table 1: ν = 400.9752106(8) Hz; orbital period 7249.119(1) s; projected orbit 62.809(1) light-ms; mass function 3.7789(2)×10⁻⁵ M☉. Wijnands & van der Klis: pulse amplitude about 4.1% rms. Papitto 2026: the orbit's timing swings either side of the trend by 12.4 ± 1.3 s.

**Why we might differ.** The 1998 orbital period was superseded. Papitto et al. (2005, arXiv:astro-ph/0505099) call it incompatible with their 7249.1569(1) s, and Hartman et al. get 7249.1553(18) s from the 1998 data alone. The sky position used in 1998 is 19″ from the later optical one, which shifts the fitted frequency. Changes in pulse shape make formal errors too small.

**Figure to keep.** Pulse frequency against time, following a sine wave every two hours.

**Watch out for.** Add the header's TIMEZERO (3.378 s) to the event times. `.evt.gz` files are decoded; raw ones need extra software. The Event column is a set of 16 flags, and the first marks a real photon. The reference time in Table 1 is when the pulsar is farthest away, so the delay follows a cosine. Subtract the background before quoting an amplitude.

**Builds on.** A3 (Doppler orbits), C2 (pulsar spins), C9 (binary pulsars), I4 (X-ray binaries).

<a id="r11"></a>
### R11. Can you find a pulsar from gamma rays alone? ★★☆

**The paper.** Abdo et al. (Fermi LAT Collaboration) 2008 (Science 322, 1218; arXiv:0810.3562). **Claim:** the supernova remnant CTA 1 contains a pulsar spinning once every 316 ms, found in gamma rays with no radio signal to guide the search. The authors expected many unidentified gamma-ray sources to be pulsars of the same kind.

**The argument.** Nobody disputes it. Two teams saw the same pulse in X-rays: Caraveo et al. (2010, arXiv:1010.4167) and Lin et al. (2010, arXiv:1010.1354). The 2023 Fermi catalogue lists 294 gamma-ray pulsars (Smith et al., arXiv:2307.11132). The replication tests how few photons are enough, and whether you can tell a real pulse from a chance one. Yu et al. (2025, arXiv:2507.18187) report nine glitches (sudden small spin-ups) in 15 years, which the extension can be checked against.

**Background.** The telescope catches about one photon from this source every 10,000 turns. A plain Fourier transform of months of data needs too many trial slowdown rates. Time differencing uses only pairs of photons that arrive close together, within about a week in the 2009 follow-up. That cuts the number of trials sharply. The best candidates are then refined with all the data.

**Data.**
- Photons within 3° of the pulsar, August 2008 to December 2019: `J0007+7303_3p0deg_50MeV_300000MeV_105deg_128_3.fits` in `https://heasarc.gsfc.nasa.gov/FTP/fermi/data/lat/catalogs/3PC/photon/3deg_50MeV/` (65 MB, 533,696 photons). The server accepts byte ranges and the file is in time order, so the first 2 MB cover the first months. Vela (428 MB), Geminga (148 MB) and the other blind-search pulsars are in the same folder.
- Satellite positions: `https://heasarc.gsfc.nasa.gov/FTP/fermi/data/lat/weekly/spacecraft/` (about 2.7 MB a week).
- Published timing models: `3PC_TimingModels_20230725.tgz` (0.7 MB) in `https://fermi.gsfc.nasa.gov/ssc/data/access/lat/3rd_PSR_catalog/`.

**Replicate.**
1. *Reproduce.* Take photons above 100 MeV within 1° of the pulsar, correct their times to the Solar System's centre of mass, search by time differences, refine, and fold.
2. *Stress.* Find the fewest days that still give a detection. Vary the energy cut, the radius and the time window. Move the assumed position by 0.1–1°. Run 1,000 searches on scrambled times to set the false-alarm level.
3. *Extend.* Search for the 15 other pulsars in Abdo et al. (2009, arXiv:1009.0748) and count how many you find. Then recover CTA 1's glitches from the full file.

**Numbers to hit.** 2008, Table 1: f = 3.165922467(9) Hz and ḟ = −3.623(4)×10⁻¹² Hz/s at MJD 54647.440938. Text: characteristic age about 14,000 years; two peaks about 0.2 of a turn apart. 2009, Table 2: f = 3.1658891845(5) Hz at MJD 54754 from 1,509 photons.

**Why we might differ.** Public data start on 4 August 2008, so the commissioning photons of June and July are missing. The photons have since been reprocessed (Pass 8), which changes the counts.

**Figure to keep.** Pulse phase against date, 2008–2019, folded with one fixed ephemeris: two tracks that bend at every glitch.

**Watch out for.** The files contain PULSE_PHASE and MODEL_WEIGHT columns, which give away the answer; do not read them until the end. Ignoring the satellite's position costs up to 23 ms, 7% of a turn. Two-peaked pulsars can show up at twice their true frequency. The catalogue's timing model has four glitches and ends in January 2018. The abstract prints the period as 316.86 ms; Table 1 gives 315.86 ms.

**Builds on.** C2 (pulsar spins), C6 (Fermi), L3 (supernova remnants).

<a id="r12"></a>
### R12. How do you weigh a two-solar-mass neutron star? ★★☆

**The paper.** Demorest, Pennucci, Ransom, Roberts & Hessels 2010 (Nature 467, 1081; arXiv:1010.5788). **Claim:** the pulsar J1614−2230 has 1.97 ± 0.04 M☉. The authors say this rules out almost all models proposed at the time with hyperons or boson condensates (exotic particles) in the core, because such stars would collapse at a lower mass. Quark matter survives only if the quarks interact strongly.

**The argument.** The result stands; its value has moved. NANOGrav published 1.928 ± 0.017 (Fonseca et al. 2016, arXiv:1603.00545), 1.908 ± 0.016 (Arzoumanian et al. 2018, arXiv:1801.01837) and 1.937 ± 0.014 M☉ (Agazie et al. 2023, arXiv:2306.16217). The last rise came when slow timing noise was added to the model. The MeerKAT telescope gave the first independent confirmation, 1.94 ± 0.03 M☉ (Shamohammadi et al. 2023, arXiv:2212.04051). The replication tests how far the noise model moves the mass.

**Background.** Pulses that pass close to the white-dwarf companion arrive late, because mass slows light in its neighbourhood. This is the Shapiro delay. Its size gives the companion's mass and its shape gives the tilt of the orbit. The orbit's period and size then fix the pulsar's mass. This orbit is seen almost edge-on, which makes the delay large enough to measure well.

**Data.**
- NANOGrav 15-year release: `NANOGrav15yr_PulsarTiming_v2.1.0.tar.gz` at `https://zenodo.org/records/16051178` (639 MB). J1614−2230 needs about 25 MB of it, 18,445 narrowband arrival times from 2008–2020, so stream the archive through `tar` and extract by name.
- MeerKAT, independent: `partim.tar.gz`, DOI `10.26185/6392814b27073` (2 MB), 779 arrival times, 2019–2021.
- A heavier pulsar, J0740+6620: `https://data.nanograv.org/static/data/J0740+6620.cfr+19.tim` (3.7 MB), and `J0740+6620.par` in the same folder.
- Software: PINT (`pint-pulsar`), which also needs the DE440 planetary ephemeris (120 MB).

**Replicate.**
1. *Reproduce.* Fit the arrival times up to 2010, with the Shapiro delay and one dispersion value per day, and compute the mass.
2. *Stress.* Stop the data at 2010, 2013, 2017 and 2020. Fit with and without slow noise. Change the dispersion model. Remove the hours around conjunction.
3. *Extend.* Weigh the star from MeerKAT data alone. Repeat for J0740+6620. This file gave 2.14 (+0.10/−0.09) M☉ (Cromartie et al. 2020, arXiv:1904.06759); later data, including the CHIME telescope's, gave 2.08 ± 0.07 (Fonseca et al. 2021, arXiv:2104.00880).

**Numbers to hit.** 2010 paper: pulsar 1.97 ± 0.04 M☉ (abstract), companion 0.500 ± 0.006 M☉, inclination 89.17 ± 0.02°, 1.1 µs rms scatter. 2023: 1.937 ± 0.014 M☉. MeerKAT: companion 0.495 ± 0.005 M☉.

**Why we might differ.** The long-term 2002–2008 arrival times of the original paper are not in the release. The 2010 observations are, reprocessed with new pulse templates. Check whether the public data before 2011 return 1.97 at all.

**Figure to keep.** Timing residuals folded on the 8.7-day orbit, with the Shapiro delay left in: a narrow spike when the companion passes in front.

**Watch out for.** The pulsar's mass is not a fit parameter. Compute it from companion mass, sin i, period and orbit size, using the full covariance. sin i is 0.99989, so plot i or cos i. PINT downloads clock files on first use. The arXiv version is the originally submitted text, with a different title and a stronger claim in its abstract.

**Builds on.** C9 (weighing binary pulsars), C8 (what the mass says about the interior), N2 (the Shapiro delay at the Sun), I8 (the same NANOGrav release).

<a id="r13"></a>
### R13. Is there a heaviest neutron star? ★★☆

**The paper.** Alsing, Silva & Berti 2018 (MNRAS 478, 1377; arXiv:1709.07889). **Claim:** the masses of 74 neutron stars show two peaks and a sharp cut-off at 2.12 (+0.09/−0.12) M☉. If the cut-off is the point where neutron stars collapse into black holes, a list of masses tests the physics of matter denser than an atomic nucleus.

**The argument.** Farr & Chatziioannou (2020, arXiv:2005.00032) replicated it with public code, adding the pulsar J0740+6620. They find somewhat weaker evidence for a sharp cut-off, with odds between 1:1 and 5:1 depending on the prior. Newer samples put the cut-off at 2.26 (+0.12/−0.05) M☉ (Shao et al. 2020, arXiv:2009.04275) or 2.05 (+0.11/−0.06, a 90% range) M☉ (Golomb et al. 2025, arXiv:2410.14597). One of the heaviest stars in the 2018 sample, J0348+0432, has been revised from 2.01(4) to 1.806(37) M☉ (Saffer et al. 2025, arXiv:2412.02850). You et al. (2025, arXiv:2412.05524) argue that birth masses have a single peak at 1.27 M☉.

**Background.** A mixture model describes the masses as a sum of bell curves. A cut-off sets the probability to zero above some mass. The Bayes factor K says how strongly the data prefer a cut-off. It depends on the range of cut-offs allowed beforehand, which is called the prior.

**Data.** Small text tables, apart from the birth masses.
- The original 74 masses: table `mass_data` in `max_mass_eos.tex`, inside `arxiv.org/e-print/1709.07889`.
- Replication code and data: `https://github.com/farr/AlsingNSMassReplication`.
- 136 masses to April 2023: `M_ToV-final.tex` in `arxiv.org/e-print/2309.12644` (Fan et al. 2024).
- Birth masses for 90 stars: `https://github.com/GW-BNUZ/NSbirthMass` (probability samples in `NSmassData`; the whole repository is about 1.8 GB, so fetch single files).
- Paulo Freire's list, updated December 2026: `https://www3.mpifr-bonn.mpg.de/staff/pfreire/NS_masses.html`.

**Replicate.**
1. *Reproduce.* Fit one to four bell curves, once with the cut-off free between 1.9 and 2.9 M☉ and once with it fixed at 2.9 M☉, by nested sampling, with the paper's priors.
2. *Stress.* Replace J0348+0432. Drop the uncertain J1748−2021B. Use radio timing only. Widen the prior. Simulate 74 stars without a cut-off and count how often one seems to appear.
3. *Extend.* Add J0740+6620 and the heavy "spider" pulsars, which are evaporating their companions, such as J0952−0607 at 2.35 ± 0.17 M☉ (Romani et al. 2022, arXiv:2207.05124). Compare two peaks, one peak and a rising power law.

**Numbers to hit.** Alsing: peaks at 1.34 (+0.03/−0.02) and 1.80 (+0.15/−0.18) M☉ with 65 (+8/−15)% in the first (parameter table); 2 ln K ≈ 3 for a cut-off with two peaks (evidence table), falling to 1.2 without J0348+0432 and J1614−2230. Farr & Chatziioannou: 1:1 to 5:1.

**Why we might differ.** The evidence rests on a few stars near 2 M☉ and on the prior. Pulsar masses also include gas gained since birth, and the masses of spider pulsars depend on models of a heated companion.

**Figure to keep.** Every star as its own narrow probability curve, sorted by mass, with the inferred cut-off as a band and J0348+0432 drawn at both values.

**Watch out for.** A second, commented-out mass table sits just below the live one. The paper tabulates 2 ln Z, twice the log evidence. Its text defines the mass ratio as companion over pulsar, while its table lists pulsar over companion. Farr & Chatziioannou note that their formula differs from the paper's, so derive it yourself. Some errors are 0.0002 M☉ and need a fine grid. J1614−2230 is listed at 1.908 M☉; the 2023 value is 1.937(14).

**Builds on.** C9 (the masses), C8 (maximum mass from theory), R12 (one of the key stars), C5 (fitting a population), I4 (the gap to black holes).

<a id="r14"></a>
### R14. Does a fast radio burst follow a 16-day cycle? ★☆☆

**The paper.** CHIME/FRB Collaboration 2020 (Nature 582, 351; arXiv:2001.10275). **Claim:** the repeating source FRB 20180916B bursts only in a window of about five days, once every 16.35 ± 0.15 days. It was the first periodic pattern found in any fast radio burst.

**The argument.** Nobody disputes the cycle. CHIME sees the source once a day, so its data alone also allow much shorter periods. Pastor-Marazuela et al. (2021, arXiv:2012.08348) excluded those with long daily observations. The cause is open: an orbit, a slow spin or a wobble of the spin axis. Bethapudi et al. (2025, arXiv:2507.07651) report polarisation angles that rule out wobble models. Espinoza-Dupouy et al. (2026, arXiv:2507.04609) compare it with FRB 20121102A, whose cycle is 159 days.

**Background.** Fast radio bursts are millisecond radio flashes from other galaxies, and a few sources repeat. To find a period, fold the burst dates at many trial periods and ask whether they pile up in one part of the cycle. When a source is seen only once a day, a fast cycle can look like a slow one. This is called aliasing.

**Data.**
- The 38 discovery bursts: `extended_data.tex` in `arxiv.org/e-print/2001.10275` (2 MB).
- CHIME/FRB Catalogue 2: `https://assets.chime-frb.ca/catalogs/catalog2/releases/20251231/data/chimefrbcat2.csv` (4 MB). Select `repeater_name` = FRB20180916B: 142 rows, 113 events, 2018 to June 2023.
- Other telescopes, as tables in arXiv sources: `2012.08348` (54 Apertif and 9 LOFAR bursts), `2012.08372` (LOFAR and uGMRT), `2409.12584` (116 uGMRT bursts). About 20 MB together.
- CHIME's daily exposure: DOI `10.11570/20.0002` (contents to check). Otherwise assume one 12-minute transit a day.

**Replicate.**
1. *Reproduce.* Fold the 38 dates at trial periods of 1.5–100 days and score each with χ² in five phase bins, counting at most one burst per day.
2. *Stress.* Count per burst, per day and per cycle. Change the number of bins. Search below two days to see the aliases, then add the Apertif bursts to remove them. Shuffle the active cycles.
3. *Extend.* Freeze the period and window of 2020, then test every later burst against them. Fit for a change in period. Compare the window at 150, 650 and 1,400 MHz.

**Numbers to hit.** Discovery: 16.35 ± 0.15 days, with half the bursts in a 0.6-day part of the window (abstract); 6.8σ with one burst per day, 10σ with all bursts, 4.5σ with one per cycle (Methods). Pastor-Marazuela: 16.29 (+0.15/−0.17) days. Sand et al. (2023, arXiv:2307.05839): 16.34 ± 0.07 days from 60 bursts, with no detected change of period.

**Why we might differ.** Bursts cluster within a cycle, so they are not independent, and the significance depends on how they are counted. Exposure matters too, and the daily values may have to be approximated.

**Figure to keep.** One row per 16.33-day cycle, 2018–2023, with a dot for each burst and grey where nobody was observing: the dots line up in a column.

**Watch out for.** Times in Catalogue 2 and in `2409.12584` are measured at the telescope, the discovery table's at the Solar System's centre; they differ by minutes. Some bursts have several rows, one per sub-burst. Daily sampling creates false peaks near 1.994 days. Three zero points are in use: MJD 58369.18, 58369.40 and 58369.9. The source also appears as FRB 180916.J0158+65 and R3. The table in `2409.12584` hides most of its rows behind `%` comment signs.

**Builds on.** C3 (fast radio bursts), C2 (pulsars).

---

<a id="g3"></a>
## How galaxies rotate

<a id="r15"></a>
### R15. Is there really a galaxy without dark matter? ★☆☆

**The paper.** van Dokkum et al. 2018 (Nature 555, 629; arXiv:1803.10237). **Claim:** ten star clusters around the galaxy NGC 1052-DF2 move so slowly (true spread 3.2 (+5.5/−3.2) km/s) that the mass within 7.6 kpc is below 3.4 × 10⁸ M☉. The stars alone are about 2 × 10⁸ M☉, so little or no dark matter is needed.

**The argument.** *Spread.* Martin et al. (2018, arXiv:1804.04136) fit the same velocities with a likelihood and allow up to 18.8 km/s (90% limit). Laporte et al. (2019, arXiv:1804.04139) show that masses from 5–10 tracers are uncertain by at least a factor of ten. Spectra of the galaxy's own stars also give low values: 10.8 km/s (Emsellem et al. 2019, arXiv:1812.07345) and 8.5 km/s (Danieli et al. 2019, arXiv:1901.03711). *Distance.* Trujillo et al. (2019, arXiv:1806.10141) argue for 13 Mpc, where the galaxy is ordinary. Hubble gave 22.1 ± 1.2 Mpc (Shen et al. 2021, arXiv:2104.03319), the clusters' internal motions 16.2 Mpc (Beasley et al. 2025, arXiv:2503.03403), JWST 17.6 ± 0.6 Mpc (Tang et al. 2026, arXiv:2606.05144). Two similar galaxies are now claimed, DF4 and DF9 (Keim et al. 2026, arXiv:2603.15860).

**Background.** In a galaxy held up by random motions, the spread of speeds (velocity dispersion) measures the total mass, once measurement noise is removed. Dynamical mass grows with distance and stellar mass with distance squared, so a nearer galaxy has more room for dark matter. The tip of the red giant branch (TRGB) gives a distance: the brightest red giants all reach nearly the same luminosity.

**Data.**
- The ten velocities: a commented-out table in `ms.tex`, source of arXiv:1804.04136 (0.2 MB).
- New velocities of the same ten: `aanda.tex`, source of arXiv:2503.03403 (2.5 MB).
- JWST star photometry: Zenodo `10.5281/zenodo.20740394` (two CSV files, 117 and 44 kB, with different column names).
- Seven clusters in DF4: `df4.tex`, source of arXiv:1901.05973 (6.3 MB).

**Replicate.**
1. *Reproduce.* Biweight dispersion corrected for errors, Martin's likelihood with two priors, then the tracer mass estimator. Find the TRGB with a Sobel edge filter.
2. *Stress.* Drop clusters GC-98 and GC-101 in turn; change the orbit assumptions. Put ten clusters in a normal halo and count how often they look this slow.
3. *Extend.* Use the 2025 velocities and DF4. Compute the dark matter fraction from 13 to 22 Mpc.

**Numbers to hit.** Van Dokkum (text): 8.4 km/s observed, 3.2 intrinsic, below 10.5 at 90%. Martin (text): 9.5 (+4.8/−3.9) km/s, or 7.4 (+4.5/−3.3) with a Jeffreys prior. Tang: tip at F090W = 26.88 ± 0.02 mag (Sobel); the 17.6 Mpc uses 26.90 (likelihood fit) less 0.03 mag of foreground dust.

**Why we might differ.** Ten tracers give a wide, skewed posterior, so prior and estimator move the answer by several km/s. The TRGB depends on smoothing, colour cut and zero point (−4.36 mag).

**Figure to keep.** Allowed dark matter fraction against distance, for the 2018 and 2025 velocities, with the published distances marked.

**Watch out for.** The errors are asymmetric: check that your rule returns Martin's 9.5. GC-98 is 1764 km/s in the first paper and 1784 in a revision (arXiv:1806.04685). GC-101 moves from 1800 to 1836 km/s in 2025, from a noisy spectrum. Peak, median and 90% limit are different numbers.

**Builds on.** D4 (dark matter from rotation), J6 (weighing dwarfs by velocity spread), Q14 (TRGB by edge detection).

<a id="r16"></a>
### R16. Do all galaxies share one acceleration scale? ★★☆

**The paper.** Rodrigues et al. 2018 (Nature Astronomy 2, 668; arXiv:1806.06803) against Li et al. 2018 (A&A 615, A3; arXiv:1803.00022). **Claim:** Rodrigues et al. reject a common acceleration scale a₀ at more than 10σ. Li et al. fit the same galaxies with one fixed scale and a scatter of only 0.057 dex (about 13%). If a₀ varies, MOND, which changes gravity instead of adding dark matter, fails as a basic law.

**The argument.** Kroupa et al. (2018, arXiv:1811.11754) blame uncertain distances and edge-on discs. With Gaussian priors Chang & Zhou (2019, arXiv:1812.05002) cut the galaxies beyond 5σ from 15 to 4, yet the formal rejection stays near 25σ. Cameron et al. (2020, doi:10.1038/s41550-019-0998-2) call such analyses overconfident. Rodrigues et al. (2020, arXiv:2002.01970) agree that the test can be made more robust, say that an exact significance was not its purpose, and keep the conclusion; a new method gives more than 5σ (Marra et al. 2020, arXiv:2002.03946). Li et al. (2021, arXiv:2101.11644) show that the same recipe would make Newton's G vary: 34 of 101 galaxies disagree at 3σ. A joint fit (Desmond 2023, arXiv:2303.11314) gives a₀ = 1.19 ± 0.04 (stat) ± 0.09 (sys) × 10⁻¹⁰ m/s². Still open: most of 12 small dwarfs lie above the relation (Júlio et al. 2025, arXiv:2510.06905).

**Background.** In disc galaxies the measured acceleration follows from the visible matter alone. The two agree when strong and part ways below about 10⁻¹⁰ m/s². This is the radial acceleration relation (RAR). In MOND, a₀ is a constant of nature.

**Data.**
- SPARC, 175 galaxies, `https://astroweb.cwru.edu/SPARC/` (plain http is refused): `MassModels_Lelli2016c.mrt` (270 kB) and `SPARC_Lelli2016c.mrt` (28 kB). D4 has both.
- LITTLE THINGS dwarfs: VizieR `J/AJ/149/180`, tables `rotdmbar` (total) and `rotdm` (dark matter only); mirror `vizier.cfa.harvard.edu`. Radii and speeds are divided by R0.3 and V0.3, which differ between the two tables: undo each with its own.

**Replicate.**
1. *Reproduce.* Fit a₀ per galaxy with the flat priors (distance ±20%, mass-to-light ratio within a factor 2, inclination fixed) and cuts of 2018. Then Li's Gaussian priors.
2. *Stress.* Swap one prior at a time; add a minimum error; replace a₀ by G. Make mock galaxies that share one a₀ and count how often the method rejects it.
3. *Extend.* Fit all galaxies together with a free spread in a₀. Test on the dwarfs.

**Numbers to hit.** Rodrigues Table 1, arXiv version (RAR function, 100 galaxies): 64%, 28% and 13% outside 1, 3 and 5σ; log₁₀ a₀ = −12.959 in km/s². Li (text): 0.057 dex, or 0.054 dex when the scale is free.

**Why we might differ.** Quoted velocity errors leave out warps and non-circular motion. The χ² cut that removes bad fits depends on the priors.

**Figure to keep.** Every galaxy's a₀ with its error bar, sorted, beside the same plot for mock galaxies that share one a₀.

**Watch out for.** 10⁻¹³ km/s² is 10⁻¹⁰ m/s². SPARC gas speeds can be negative: use V|V|. A new distance rescales radii and baryonic speeds. The arXiv text of the 2018 paper is not the journal version: it counts 13 galaxies beyond 5σ, Chang & Zhou quote 15.

**Builds on.** D4 (SPARC), M3 (MOND in wide binaries).

<a id="r17"></a>
### R17. Do galaxies feel the gravity of their neighbours? ★★☆

**The paper.** Chae et al. 2020 (ApJ 904, 51; erratum ApJ 910, 81; arXiv:2009.11525). **Claim:** rotation curves bend down in the outskirts of galaxies that sit in stronger external gravity, as MOND predicts: 11σ for NGC 5055, 8σ for NGC 5033, more than 4σ for 153 galaxies together. General relativity forbids such an effect.

**The argument.** The erratum lowers the estimated outside field of six galaxies that had wrong positions. NGC 5055 and NGC 5033 no longer sit in exceptionally strong fields (0.040 and 0.050 instead of about 0.1); the authors keep their conclusions. Chae et al. (2021, arXiv:2109.04745) find more than 4σ again and a link with large-scale structure. Paranjape & Sheth (2022, arXiv:2112.00026) argue that uncertainties weaken the claim, and that dark matter models also produce a trend with environment, with the opposite sign to MOND's. Desmond (2023, arXiv:2303.11314) finds weak evidence in a joint fit. Sargent et al. (2025, arXiv:2511.03839) repeat the fits, get large errors, and cannot confidently assess the effect.

**Background.** In Newton's and Einstein's gravity a uniform outside pull does not change motions inside a freely falling system (the strong equivalence principle). MOND strengthens gravity below an acceleration a₀, and an outside field weakens that boost. This is the external field effect (EFE).

**Data.**
- SPARC mass models and galaxy table, `https://astroweb.cwru.edu/SPARC/` (0.3 MB; D4 has them).
- The answer key: corrected Table 2 in `ms_r2.tex`, source of arXiv:2009.11525 (4.1 MB). It lists the fitted field e, the environmental field e_env, distance, inclination and mass-to-light ratios.

**Replicate.**
1. *Reproduce.* Fit NGC 5055, NGC 5033 and the isolated NGC 1090 with the paper's formula, then all 153 galaxies (inclination ≥ 30°, quality 1–2).
2. *Stress.* Drop the outermost points. Change the interpolating function and the priors. Switch the ln(2πσ²) term of the likelihood on and off. Fit a dark halo to the same curves.
3. *Extend.* Shuffle e_env among the galaxies many times. Does the real match between e and e_env beat the shuffled ones?

**Numbers to hit.** From the text (Table 2 has every galaxy). NGC 5055: e = 0.054 ± 0.005, ΔBIC = 144. NGC 5033: e = 0.104 (+0.013/−0.012), ΔBIC = 83.9. NGC 1090: 0.061 (+0.025/−0.024). Median of 113 galaxies: 0.052 ± 0.011, against e_env = 0.034 ± 0.001.

**Why we might differ.** The best fit for NGC 5033 needs 23.5 Mpc, against 15.7 ± 4.7 Mpc in SPARC, so the distance prior carries weight. The environment fields are very uncertain.

**Figure to keep.** Fitted e against e_env for all galaxies, with the shuffled cloud behind.

**Watch out for.** The formula uses the Simple interpolating function; e is in units of a₀ = 1.2 × 10⁻¹⁰ m/s². Negative e is unphysical; keep it, because cutting it biases the median. The first published Table 2 also had mismatched rows. A new inclination rescales each velocity and its error, so the ln(2πσ²) term is not constant; Sargent et al. note that it was stated only in a later paper. Check that the chains converge.

**Builds on.** R16 (same fitting code), D4 (SPARC), M3 (the EFE in wide binaries).

<a id="r18"></a>
### R18. Why do satellite galaxies line up in planes? ★★☆

**The paper.** *Milky Way:* Sawala et al. 2023 (Nature Astronomy 7, 481; arXiv:2205.02860). **Claim:** the thin plane of our eleven bright satellites is real but not rare (5.5% of simulated Milky Ways are as flat), and it is dissolving. *Andromeda:* Ibata et al. 2013 (Nature 493, 62; arXiv:1301.0446). **Claim:** 15 of 27 satellites lie in a plane 12.6 kpc thick (rms), and 13 of them orbit in the same direction. Kanehisa et al. 2025 (Nature Astronomy 9, 692; arXiv:2504.08047) add that 36 of 37 lie within 107° of the direction to us, as in fewer than 0.3% of simulated systems.

**The argument.** *Milky Way.* Pawlowski & Kroupa (2020, arXiv:1911.05081) find orbits as aligned as ours in fewer than 0.1% of simulated systems; Sawala et al. find about 2% with newer motions. Kumar et al. (2025, arXiv:2506.01459) show that measurement errors make even a stable plane seem to dissolve. Zhao et al. (2026, arXiv:2510.02518) find such planes around 1% of simulated hosts, as short-lived events. *Andromeda.* Cautun et al. (2015, arXiv:1506.04151) say the significance was overstated about 100 times, because many possible planes were searched. Better distances keep the thin arc (Savino et al. 2022, arXiv:2206.02801). With survey completeness modelled, the swarm's centre is offset by at most 1.9σ (Doliva-Dolinsky et al. 2025, arXiv:2511.05998).

**Background.** Simulations with cold dark matter usually give rounder swarms. Flatness is c/a, the shortest axis of the swarm over the longest. An orbit's pole is the direction of its axis; clustered poles mean shared orbits. A pattern found by searching many patterns looks rarer than it is (the look-elsewhere effect).

**Data.**
- 202 simulated systems: `github.com/TillSawala/plane-of-satellites`, `data/simulation_data.npz` (4.7 MB). Use `satellite_coordinates`; the `_remnants` array omits satellites that the simulation destroyed artificially.
- Observed satellites: `github.com/apace7/local_volume_database`, `data/dwarf_mw.csv` and `data/dwarf_m31.csv` (74 kB).
- Andromeda distances: table `tab:DM` in `main.tex`, source of arXiv:2206.02801 (3.8 MB). Ibata's era: VizieR `J/ApJ/758/11`, `table1` (percentiles; mirror `vizier.cfa.harvard.edu`).

**Replicate.**
1. *Reproduce.* c/a and poles for the eleven and the 202; orbits 1 Gyr back and forward. Ibata's thinnest plane of 15, against random systems inside the survey footprint. Kanehisa's cone scan.
2. *Stress.* Draw satellites within their errors. Add the Large Magellanic Cloud. Put fake satellites in a stable plane, add errors, trace them back. Let the plane hold any number of satellites.
3. *Extend.* Add newer satellites. Measure one-sidedness in the 202 systems. Shift Andromeda's distance within its error.

**Numbers to hit.** c/a = 0.183 ± 0.004; 11 of 202 as flat; spread of seven poles 23.2 (+3.5/−2.8)°. Ibata: 12.6 ± 0.6 kpc, chance 0.13%. Kanehisa: 29 of 37 on the near side; best cone 106.5°, p = 1.6 × 10⁻⁶ before the look-elsewhere correction.

**Why we might differ.** Satellite lists and distances have changed. One system in 202 can flip with the snapshot or centre chosen.

**Figure to keep.** Both swarms seen edge-on to their planes, beside the flattest simulated system.

**Watch out for.** The released code measures c/a from the mean position of the eleven, but the reduced c/a and the poles from the host; subtract the host position from the simulated coordinates. Flatness and pole tests are different tests. Sawala's text gives 0.3676 for the reduced c/a (every satellite moved to unit distance), a caption 0.364. And XXX to XXXIII are also Cas II, Lac I, Cas III and Per I. An error in Andromeda's own distance moves every satellite to one side.

**Builds on.** K5 (the Galaxy's gravity), J6 (dwarf galaxies), J7 (Andromeda).

<a id="r19"></a>
### R19. Do the bars of spiral galaxies spin too fast? ★★☆

**The paper.** Géron et al. 2023 (MNRAS 521, 1775; arXiv:2302.05464). **Claim:** of 225 barred galaxies in the MaNGA survey, 62% have slow bars, 27% fast and 11% "ultrafast", which theory says should not exist. Dark matter haloes should brake bars, so their speed tests how much dark matter sits in the inner galaxy.

**The argument.** Roshan et al. (2021, arXiv:2106.10304) find simulated bars far too slow, a 12.6σ tension with observations for TNG50. Fragkoudi et al. (2021, arXiv:2011.13942) find that bars stay fast in simulated galaxies dominated by ordinary matter. Cuomo et al. (2021, arXiv:2103.00343) re-measured the ultrafast bars of another survey: with corrected bar lengths none were left. Géron's lower ultrafast fraction eases the tension, but the median R is still lower than simulations predict. Newer work finds lower pattern speeds in massive galaxies (Géron et al. 2026, arXiv:2604.03389) and higher R in dense surroundings (Puczek et al. 2026, arXiv:2511.02054).

**Background.** A bar is a rotating pattern that stars pass through; its turning rate is the pattern speed. At the corotation radius stars circle at the bar's own rate, and a bar should end inside it. R is corotation radius over bar length: below 1 ultrafast, 1 to 1.4 fast, above 1.4 slow. The Tremaine–Weinberg method lays slits parallel to the galaxy's long axis and plots mean velocity against mean position, weighted by light. The slope is the pattern speed times sin i (i is the inclination).

**Data.**
- Code, inputs and results: Zenodo `10.5281/zenodo.7567945` (0.4 MB), `Table1.csv` and `Table3.csv`.
- MaNGA DR17 maps, no login: `data.sdss.org/sas/dr17/manga/spectro/analysis/v3_1_1/3.1.0/VOR10-MILESHC-MASTARSSP/<plate>/<ifu>/`, the `MAPS` file (2.4 MB for 11014-12705).

**Replicate.**
1. *Reproduce.* Write your own slit code, use the inputs of Table 1, and compare all 225 pattern speeds with Table 3.
2. *Stress.* Turn the position angle by a few degrees; change bar lengths by 20%. Run it on galaxies without bars, where it should find no pattern.
3. *Extend.* Compare R with the central dark matter fraction from MaNGA's dynamical models (Zenodo `17518315`, `SDSSDR17_MaNGA_JAM_v2.fits`, 21 MB). Géron et al. (2026) saw no significant link in 30 galaxies.

**Numbers to hit.** 11%, 27%, 62% (abstract). Median R: 1.53 (+0.74/−0.53) for strong bars, 1.88 (+1.08/−0.75) for weak ones. Median pattern speed: 23.4 and 25.9 km/s/kpc.

**Why we might differ.** Angle errors dominate. The paper does not name the map version (the released example loads VOR10). Kinematic position angles give lower pattern speeds than photometric ones, the authors note. Earlier studies report 1% to 67% ultrafast.

**Figure to keep.** Corotation radius against bar length for all galaxies, with the lines R = 1 and R = 1.4.

**Watch out for.** Table 1 lists the bar radius; the code wants the full length. The paper uses 0.5″ slits, the code defaults to 1″. Many bar-angle errors exceed 90°. R is blank for 15 galaxies in Table 3; check how they enter the percentages. Strong bars have both a lower pattern speed and a lower R; they are also longer. Gas gives wrong speeds (Borodina et al. 2023, arXiv:2306.17780); use stars.

**Builds on.** J1 (MaNGA maps, position angles), J2 (Galaxy Zoo bars), D4 (dark matter), Q18 (bars in the young universe).

<a id="r20"></a>
### R20. Do elliptical galaxies rotate? ★★☆

**The paper.** Emsellem et al. 2011 (MNRAS 414, 888; arXiv:1102.4444), paper III of the ATLAS3D survey. **Claim:** of 260 nearby early-type galaxies, 86% rotate in an orderly way and only 14% (36) are slow rotators. Two thirds of the galaxies classed as elliptical by eye are fast rotators, so shape on the sky is a poor guide.

**The argument.** We found no dispute about the main result. The open question is whether there are two separate families or one continuous range. Graham et al. (2018, arXiv:1802.08213) see two clear groups among 2,300 MaNGA galaxies after correcting for atmospheric blurring. Van de Sande et al. (2021, arXiv:2011.08199) find that the groups overlap in 1,800 SAMI galaxies, and that one population is enough below about 3 × 10¹⁰ M☉, with a second needed above. The replication tests the dividing line and how noise and blurring move galaxies across it.

**Background.** Early-type galaxies are the smooth ones without spiral arms: ellipticals (E) and lenticulars (S0). A disc seen face-on looks like a round ball. Spectra taken across the whole galaxy show whether its stars circle together or move at random. The number λ_R sums this up: 0 is random motion, values towards 1 are ordered rotation. The effective radius contains half the galaxy's light.

**Data.** All in `groups.physics.ox.ac.uk/atlas3d/tables/`:
- The answer key, λ_R, ellipticity and class for 260 galaxies: `Emsellem2011_Atlas3D_Paper3_TableB1.txt` (34 kB).
- Velocity and dispersion maps: `Cappellari2011a_Atlas3D_Paper1_Stellar_Kinematics.zip` (13 MB). One row per bin; the light F of a bin is `FLUX` × `BINSIZE` (mean flux times number of spectra).
- Spectral cubes, needed only to redo the kinematics: `Cappellari2011a_Atlas3D_Paper1_UnBinned_Cubes_v1.0.zip` (1.7 GB; byte ranges work, so single galaxies can be fetched).

**Replicate.**
1. *Reproduce.* λ_R = Σ F R |V| / Σ F R √(V² + σ²) inside an ellipse of one effective radius (F is flux, R the distance from the centre on the sky). Compare with Table B1, then count slow rotators.
2. *Stress.* Try the 2007 limit, λ_R = 0.1 (arXiv:astro-ph/0703531), and the later rule λ_R < 0.08 + ε/4 with ε < 0.4 (Cappellari 2016, arXiv:1602.04267). Add noise and blur. Ask whether one or two smooth populations fit better.
3. *Extend.* Repeat with MaNGA DR17 (J1's reader), matched in mass.

**Numbers to hit.** Abstract: 224 fast and 36 slow (86 ± 2%); 66% of the E galaxies are fast rotators. Dividing line: λ_R = (0.31 ± 0.01) √ε, where ε is the ellipticity; 0.265 √ε within half an effective radius.

**Why we might differ.** The maps reach one effective radius for only about 42% of the galaxies; for the rest the published value covers a smaller area. Light weights push borderline cases across the line. MaNGA galaxies are farther away, so blurring hides rotation.

**Figure to keep.** λ_R against ellipticity, with every point drawn as its own small velocity map.

**Watch out for.** Noise raises λ_R, because random velocities count as rotation. Use the ellipticity inside the aperture (column 3), not the outer one from other ATLAS3D tables. The ellipse has the same area as the effective circle. Four of the 36 slow rotators hold two discs turning in opposite directions.

**Builds on.** J1 (velocity maps from MaNGA), J2 (classification by eye).

---

<a id="g4"></a>
## Galaxy shapes and the cosmic web

<a id="r21"></a>
### R21. What shape are galaxies in 3D? ★★☆ (Hubble and JWST part ★★★)

**The paper.** Padilla & Strauss 2008 (MNRAS 388, 1321; arXiv:0802.0877). **Claim:** spiral discs today are (21 ± 2)% as thick as they are wide, and slightly oval. For the young universe: van der Wel et al. 2014 (ApJ 792, L6; arXiv:1407.4233). **Claim:** at 10⁹ M☉ and z ≈ 1, elongated (cigar-shaped) galaxies were about as common as discs.

**The argument.** Rodríguez & Padilla (2013, arXiv:1306.3264) add Galaxy Zoo votes to the spiral definition and get thicker discs, 0.267 ± 0.009; with the older definition they get 0.21. Zhang et al. (2019, arXiv:1805.12331) add sizes and see the same trend. With JWST, Pandya et al. (2024, arXiv:2310.15232) find 50–80% of dwarfs elongated at z = 3–8, and note that if these are discs, they are unusually oval. Dunn et al. (2026, arXiv:2611.16109) recover the decline towards today with Euclid. Wang et al. (2026, preprint arXiv:2603.13700) argue from stellar motions that the elongation is real. Geng et al. (2026, preprint arXiv:2610.26969) show that a badly chosen population model biases the answer.

**Background.** A galaxy is modelled as an ellipsoid with axes A ≥ B ≥ C. A disc has B ≈ A and small C; a cigar has B ≈ C. One image gives one projected axis ratio b/a. Viewing angles are random, so many galaxies together constrain the 3D shapes.

**Data.**
- SDSS DR17 through `skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch`: expAB_r, deVAB_r, fracDeV_r, petroR50_r and redshift for r < 17.77 (≈100 MB as CSV), plus table `zooVotes`.
- Hubble shapes: `users.ugent.be/~avdrwel/data/allfields.tar` (49 MB, ASCII). Their masses and redshifts: `archive.stsci.edu/missions/hlsp/3d-hst/RELEASE_V4.0/Photometry/3dhst_master.phot.v4.1.tar` (139 MB).
- JWST shapes, redshifts and masses in CEERS: `s3.amazonaws.com/aurelien-sepp/ceers-full-grizli-v7.2/catalog/ceers-full-grizli-v7.2_morpho-phot.fits.gz` (375 MB). Independent Galfit shapes without redshifts: `github.com/ejmcgrath/ceers-galfit` (22 MB).
- Pandya's results: Harvard Dataverse `doi:10.7910/DVN/SWTKVA`, `table2.txt` (9 kB).

**Replicate.**
1. *Reproduce.* Split by fracDeV at 0.8, drop galaxies fainter than M_r = −17, weight by 1/Vmax, and fit a Gaussian in C/B, a log-normal in 1 − B/A, and dust dimming.
2. *Stress.* Switch to Galaxy Zoo types; change the axis-ratio measure; drop galaxies close to the blur size.
3. *Extend.* Fit mixtures of discs, cigars and spheroids to Hubble and JWST galaxies by mass and redshift. Run the same fit on a mock of pure discs with faint face-on ones removed.

**Numbers to hit.** Padilla & Strauss (abstract, spiral table): thickness 0.21 ± 0.02, ln(1 − B/A) with mean −2.33 ± 0.13 and spread 0.79 ± 0.16, edge-on dimming 0.44 ± 0.24 mag. Rodríguez & Padilla (abstract): ellipticals 0.584 ± 0.006. Pandya (results table, log M = 9.0–9.5): elongated fraction 0.312 ± 0.055 at z = 0.5–1 and 0.796 ± 0.051 at z = 3–8.

**Why we might differ.** Going from 2D to 3D has no unique answer, so the assumed distributions matter. Edge-on dusty spirals drop below the flux limit.

**Figure to keep.** Histograms of b/a for 10⁹ M☉ galaxies from z ≈ 6 to today, with the fitted 3D shapes drawn beside them.

**Watch out for.** The 2008 text defines γ as 1 − C/B. The abstract converts it for spirals (γ = 0.79 becomes 0.21), but for ellipticals it gives the table's γ (0.41, 0.76) as C/B: check against the histograms. Isophotal axis ratios are rounder because of seeing. Failed Hubble fits carry flag 3 or −999. The 2013 paper has an erratum (MNRAS 442, 3096), contents to check.

**Builds on.** J2 (galaxy types), D2 (SDSS queries), J8 and Q18 (Hubble and JWST galaxies).

<a id="r22"></a>
### R22. Do galaxies prefer one direction of spin? ★☆☆

**The paper.** Longo 2011 (Phys. Lett. B 699, 224; arXiv:1104.2815). **Claim:** among 15,158 nearby SDSS spirals, left- and right-handed ones are unevenly spread over the sky, with a dipole of −0.0408 ± 0.011 and a chance probability of 7.9 × 10⁻⁴. A preferred axis would contradict a basic assumption of cosmology.

**The argument.** Land et al. (2008, arXiv:0803.3247) showed Galaxy Zoo volunteers mirrored images: the excess of S shapes stayed, so it came mostly from the people. Hayes et al. (2017, arXiv:1610.07060) find that it vanishes when a machine picks the spirals. Iye et al. (2021, arXiv:2011.00662) removed duplicates from a catalogue by Shamir, and its dipole fell from 4.00σ to 0.29σ; Shamir reports 2.1σ for the same cleaned list. Patel & Desmond (2024, arXiv:2404.06617) find seven data sets, Longo's included, consistent with no preferred direction. Shamir disagrees: he argues that the new statistic misses real asymmetry (2024, preprint arXiv:2404.13864) and reports about 50% more JWST spirals turning against the Milky Way than with it (2025, arXiv:2502.18781). We found no independent reanalysis of that JWST sample. Iye & Yagi (2026, preprint arXiv:2605.05570) find 49,494 Subaru spirals consistent with random.

**Background.** Spiral arms look like an S or a Z, depending on the side we see them from. A monopole is an overall surplus of one kind. A dipole is a surplus on one side of the sky balanced by a deficit opposite.

**Data.**
- Longo's table: `ars.els-cdn.com/content/image/1-s2.0-S0370269311003947-mmc1.txt` (3.4 MB); the server blocks scripts, so use a browser or the Internet Archive copy of 29 November 2026.
- SkyServer tables `zooVotes`, `zooMirrorBias` and `zooMonochromeBias` (≈18 MB joined).
- `github.com/harrydesmond/GalaxySpinAnisotropy`: code and 13,480 Subaru galaxies (0.4 MB). Shamir (2024, arXiv:2410.15269) reports a dipole in Subaru data; Stiskalek & Desmond (2024, arXiv:2410.18884) find none in this file.
- On Shamir's site, `people.cs.ksu.edu/~lshamir/data/`: `iye_et_al/galaxies.csv` (3.5 MB; the cleaned list, compiled by Iye et al.) and Shamir's own `assymdup/catalog.csv` (2.0 MB).

**Replicate.**
1. *Reproduce.* Apply Longo's cuts (z < 0.085; g < 17 below z = 0.04, g < 17.4 above; 1.6 < u − z < 3.5) and fit the dipole.
2. *Stress.* Add a monopole to the fit; remove duplicates; shuffle handedness 10,000 times; let the axis float. Measure the human bias from the mirrored votes.
3. *Extend.* Run the same code on the Subaru sample. Classify mirrored images blind yourself.

**Numbers to hit.** Longo (Table I): A = (R − L)/(R + L) = −0.0695 ± 0.0127 for right ascension 165–225° and declination −19° to 60°, from 2,890 right-handed and 3,322 left-handed galaxies. Land: mean Z and S votes 5.525% and 6.032% in monochrome, 5.646% and 5.942% mirrored. Patel & Desmond for Longo's data: D = 0.020 ± 0.006 alone, D < 0.016 (68%) with a monopole.

**Why we might differ.** The public Longo table has 25,561 rows, the paper says 25,612.

**Figure to keep.** Longo's galaxies on a sky map, beside the dipole strength with and without a monopole.

**Watch out for.** Longo's fitted dipole amplitude (0.0408) equals 2D in Patel & Desmond's convention; the A of his Table I is a plain count ratio. Mirrored votes are stored as displayed. A one-sided sky makes monopole and dipole hard to separate.

**Builds on.** J2 (Galaxy Zoo). Leads to O6 (the cosmic dipole).

<a id="r23"></a>
### R23. Do cosmic filaments spin? ★★☆

**The paper.** Wang, Libeskind, Tempel, Kang & Guo 2021 (Nature Astronomy 5, 839; arXiv:2106.05989). **Claim:** galaxies on opposite sides of a filament move in opposite directions along our line of sight, by up to ≈100 km/s about 1 Mpc from its axis. The authors call this possible evidence of rotation, on an unprecedented scale.

**The argument.** Simulated dark matter circles filaments too (Xia et al. 2021, arXiv:2006.02418). Tang et al. (2025, arXiv:2503.10841) see the signal with four filament finders, reliably only for filaments seen nearly side-on. Its size depends little on the finder and more on the correction for galaxy motions. Wang et al. (2025, arXiv:2503.10844) find a close match in a simulation. Tudorache et al. (2025, arXiv:2508.13053) report galaxies circling one nearby filament at least 15 Mpc long. We found no published criticism of the significance test. The replication asks how large a difference the method gives when nothing rotates.

**Background.** Galaxies gather in threads called filaments. A galaxy's redshift mixes the expansion of space with its own motion. If a filament seen side-on turns, one side approaches us and the other recedes, so the two sides differ slightly in mean redshift.

**Data.**
- VizieR `J/MNRAS/438/3465` (Tempel et al. 2014): `table1` (15,421 filaments), `table2` (275,599 axis points, 19.6 MB), `table3` (galaxies; ≈16 MB within 2 Mpc of an axis). The mirror `vizier.cfa.harvard.edu` works when Strasbourg is down.
- Groups: `J/A+A/602/A100` (584,449 galaxies).

**Replicate.**
1. *Reproduce.* Split each filament along its axis (galaxies within 2 Mpc, at least 3 on each side), call the side with the higher mean redshift A, and measure Δz between the sides. Compare with 10,000 shuffles of the redshifts per filament.
2. *Stress.* Apply the "cold filament" cut to the shuffled data too, and compare like with like. Split filaments across their length as a control. Remove group members.
3. *Extend.* Add redshifts from DESI DR1; repeat for Tudorache's filament.

**Numbers to hit.** Methods and Results: 17,181 filaments, 213,625 galaxies; peak ≈100 km/s near 1 Mpc, falling to zero beyond 2 Mpc; 3.3σ for cold filaments seen side-on. The public catalogue is the one Tang et al. call Sample 1; expect similar curves but other counts.

**Why we might differ.** The paper used a newer version of the catalogue (SDSS DR12) that we could not download. The paper does not say whether the cold cut was repeated on shuffled data. The authors note that shear inside a sheet of galaxies would also fit the signal.

**Figure to keep.** Speed against distance from the axis for real and shuffled filaments, both passed through the same cuts.

**Watch out for.** Side A is the higher-redshift side by definition, so Δz is positive even for noise. "Cold" means scatter/Δz below 1, which favours a large Δz. The arXiv text and the Fig. 2 caption swap the labels of two angle cuts (cos φ 0.2 and 0.5). The public catalogue gives distances in Mpc/h, the paper in Mpc. Axis points are in survey coordinates: x = −d sin λ, y = d cos λ cos η, z = d cos λ sin η.

**Builds on.** D2 (the cosmic web).

<a id="r24"></a>
### R24. Are some structures too big for the universe? ★★☆

**The paper.** Clowes et al. 2013 (MNRAS 429, 2910; arXiv:1211.6256). **Claim:** 73 quasars at z ≈ 1.27 form one group about 1,240 Mpc long, the Huge Large Quasar Group, with 3.81σ significance. Lopez, Clowes & Williger 2022 (MNRAS 516, 1557; arXiv:2201.06875) and Lopez et al. 2024 (JCAP 07, 055; arXiv:2402.07591). **Claim:** gas clouds at z ≈ 0.8 trace a Giant Arc about 1 Gpc long (up to 4.8σ) and a Big Ring about 400 Mpc across (up to 5.2σ). Such sizes would challenge the idea that the universe is smooth on large scales.

**The argument.** Nadathur (2013, arXiv:1306.1700) runs the same finder on 10,000 random skies: 8.5% hold a group this rich. Pilipenko & Malinovsky (2013, preprint arXiv:1306.3970) get 1.4%. Marinello et al. (2016, arXiv:1603.03260), with Clowes as co-author, get 0.3% for such a group, or 19% as the largest in its volume. For the arc, Sawala et al. (2025, arXiv:2502.03515) find chains of similar length in a standard simulation. Lopez & Clowes (2025, preprint arXiv:2504.14940) object that simulated points need a shorter linking length; Sawala & Teeriaho (2025, arXiv:2505.11072) reply that both must use the same one. The ring was left untested there. Lopez & Clowes (2026, preprint arXiv:2604.17534) add a "Giant Ring" in the same field.

**Background.** A friends-of-friends finder joins points closer than a chosen linking length. Random points also form chains, and the longest chain grows quickly with that length. The clouds are seen as magnesium (Mg II) absorption lines in the light of background quasars.

**Data.**
- Quasars: VizieR `VII/260/dr7qso` (105,783 rows, ≈3 MB for z = 1.0–1.8; the mirror `vizier.cfa.harvard.edu` works).
- Absorbers: `s3.us-east-2.amazonaws.com/jhu-sdss-qsoabs/Absorber/`, files `Trimmed_SDSS_DR7_107.fits` (7.9 MB), `Trimmed_BOSS_DR12_107.fits` (9.2 MB), and the two `Searched_Quasars_…` lists (5 MB).
- DR16 absorbers (Anand et al. 2021): `wwwmpa.mpa-garching.mpg.de/SDSS/MgII/fits_files/SDSS_DR16_QSO_based_MgII_Absorber_Catalog.fits` (36 MB).
- DESI DR1 quasars: `QSO_NGC_clustering.dat.fits` (83 MB) in the folder given in R25.

**Replicate.**
1. *Reproduce.* Link quasars (i ≤ 19.1, z = 1.0–1.8) at 100 Mpc, and absorbers at z = 0.802 ± 0.060 at 95 Mpc, after removing repeat spectra and absorbers listed in both DR7 and DR12.
2. *Stress.* Vary the linking length. Make random skies with the observed redshift distribution. For absorbers, shuffle redshifts among the real sight lines. Compare the largest real group with the largest random one.
3. *Extend.* Look for the quasar group in DESI, and for the arc using only DR16 quasars absent from the older lists, with every choice fixed beforehand.

**Numbers to hit.** Clowes: 73 members, overdensity 0.40. Nadathur: 18,722 quasars (right ascension 130–235°, declination 0–60°), 849 of 10,000 random skies. Lopez 2022: 44 arc members. Sawala: 19% of simulated slices, each about 3 times the observed volume, hold a chain longer than 770 Mpc. Sawala & Teeriaho: ≈20% of random samples hold a pattern of at least 742 Mpc.

**Why we might differ.** A few bridge quasars control a group's length. Results shift with a few Mpc of linking length.

**Figure to keep.** The length of the largest group against linking length, for the real sky and 1,000 random ones.

**Watch out for.** Use the papers' cosmology. Use the raw i magnitudes, uncorrected for dust: they reproduce Nadathur's count. The Big Ring was found in the DR16 catalogue, which also reuses quasars from DR7 and DR12, so it is not an independent test of either. The ring paper already finds the arc there, with 16 of its 51 absorbers missing. The arc was first spotted by eye and its statistics computed afterwards; the authors discuss how they limit that bias.

**Builds on.** D2 (the cosmic web), I3 (quasars), I15 (absorption lines).

<a id="r25"></a>
### R25. At what size does the universe become smooth? ★★★

**The paper.** Sylos Labini & Antal 2026 (A&A 707, A254; arXiv:2511.21585). **Claim:** in the first DESI data release the density of galaxies around a galaxy keeps falling as r^−0.8, with no sign of levelling off up to ≈400 Mpc/h. Standard cosmology assumes that it does level off.

**The argument.** Hogg et al. (2005, arXiv:astro-ph/0411197), Scrimgeour et al. (2012, arXiv:1205.6812) and Ntelis et al. (2017, arXiv:1702.02159) all find a smooth universe above ≈70–150 Mpc/h. Howlett et al. (2026, preprint arXiv:2610.38083) find the expected scales in the same DESI release; they suspect unmodelled selection effects in the A&A paper, but did not rerun its analysis. Sawala (2026, arXiv:2607.01172) argues that the coordinates built in the A&A paper appear to treat luminosity distances in Mpc as comoving distances in Mpc/h, which stretches everything by (1 + z)/h. A related Nature paper (Sylos Labini & Galoppo 2026, doi:10.1038/s41586-026-10702-5) was retracted on 19 November 2026 with both authors' agreement, because it compared comoving with luminosity distances; the authors put the corrected signal at 1.48–2.75σ and plan to resubmit. We found no correction to the A&A paper.

**Background.** In a smooth universe the number of neighbours within radius r grows as r³. The homogeneity scale is where the growth comes within 1% of that. Galaxies cluster more strongly than matter, so their scale is larger. A volume-limited sample contains every galaxy above one brightness out to one distance.

**Data.**
- `data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/`: `BGS_BRIGHT_NGC_clustering.dat.fits` (340 MB, 2,909,876 galaxies with redshifts and g, r fluxes); `BGS_BRIGHT-21.5_NGC_clustering.dat.fits` (26 MB); `LRG_NGC_clustering.dat.fits` (143 MB, luminous red galaxies). Random catalogues are 0.5–1.7 GB each.
- BOSS: `data.sdss.org/sas/dr12/boss/lss/galaxy_DR12v5_CMASS_North.fits.gz` (139 MB).
- Howlett's code: `github.com/cullanhowlett/homogeneity`; products: `doi:10.5281/zenodo.23027000`.

**Replicate.**
1. *Reproduce.* Build their bright-galaxy samples VL2–VL5 and the luminous red galaxies at 0.4 < z < 0.8 in the strip RA 127–225°, Dec −7° to 3° and count neighbours in spheres lying wholly inside.
2. *Stress.* Build them twice, reading the distance limits as comoving Mpc/h and as luminosity distance in Mpc, and see which matches the published counts. Repeat on a random and on a fractal point set.
3. *Extend.* Repeat the standard method with randoms on BOSS or DESI.

**Numbers to hit.** Sylos Labini & Antal (region tables, R25): 58,582, 100,209, 133,960 and 125,315 galaxies for VL2–VL5, and 206,392 luminous red galaxies. Ntelis: matter 63.3 ± 0.7 Mpc/h, 62.0 expected (abstract); galaxies 108.8–125.8 Mpc/h in the north (table). Howlett: bright galaxies 136.2 (+6.6/−6.4) Mpc/h north, 126.7 (+12.3/−14.3) south.

**Why we might differ.** The strip is only 10° high, so the largest sphere that fits has a radius of about 8% of the sample's depth (≈117 Mpc/h for VL5), and few centres remain near that limit. Counts also depend on the K-correction (how redshift changes a galaxy's brightness in a filter), for which the paper prints only an approximate formula. The A&A paper itself calls the trend beyond 200 Mpc/h uncertain.

**Figure to keep.** Density against radius for both distance readings, with the random and fractal sets behind.

**Watch out for.** 63 Mpc/h is for matter; galaxies give ≈94–147. Luminosity distance is (1 + z) times comoving distance. Randoms that copy the observed redshift distribution erase real structure along the line of sight. The 1% threshold is a convention.

**Builds on.** D2 (pair counts), D5 (DESI), D10 (BOSS masks), O2 (distances).

<a id="r26"></a>
### R26. What are JWST's little red dots? ★★☆

**The paper.** Kokorev et al. 2024 (ApJ 968, 38; arXiv:2401.09981). **Claim:** 260 compact red sources at 4 < z < 9 in ≈640 arcmin², about 100 times more common than quasars found in ultraviolet light. If they are growing black holes, the young universe had far more than expected.

**The argument.** Kocevski et al. (2025, arXiv:2404.03576) select by spectral slope, find 341, and agree on the numbers at z ≈ 5. Spectra show broad lines in most (Greene et al. 2024, arXiv:2309.05714), a sign of fast gas near a black hole. Hviding et al. (2025, arXiv:2506.05459) find that photometric searches caught only 50–62% of the dots known from spectra. De Graaff et al. (2025, arXiv:2503.16600) explain one spectrum with dense gas around the source. Pérez-González et al. (2026, arXiv:2602.20247) see a mixed population with black holes of only 1–3 million M☉. Rinaldi et al. (2026, preprint arXiv:2604.07138) argue that classic colour cuts catch at most a quarter. Whether the dots become rare later is disputed: Ma et al. (2026, preprint arXiv:2611.26685) find a 35-fold drop by z ≈ 2.3, Loiacono et al. (2026, preprint arXiv:2606.30253) see no significant change.

**Background.** Little red dots are point-like, blue in the ultraviolet and red in the visible once the redshift is undone. A colour is the magnitude difference between two filters. A number density is a count divided by the volume in which the objects could have been seen.

**Data.**
- Kokorev's table: `raw.githubusercontent.com/VasilyKokorev/lrd_phot/master/lrd_table_v1.1.fits` (210 kB).
- Kocevski's table: `raw.githubusercontent.com/dalekocevski/Kocevski24/main/Kocevski24.Table3.dat` (32 kB).
- Parent catalogues: `s3.amazonaws.com/grizli-v2/JwstMosaics/v7/`, files `<field>-grizli-v7.x-fix_phot_apcorr.fits`, names listed at `dawn-cph.github.io/dja/imaging/v7/` (GOODS-S 431 MB; 2 to 2.8 GB for four fields, depending on the version).
- Spectral lines: `s3.amazonaws.com/msaexp-nirspec/extractions/dja_msaexp_emission_lines_v4.6.csv.gz` (172 MB).

**Replicate.**
1. *Reproduce.* Recompute the number densities from the published table, then redo the selection from the parent catalogues.
2. *Stress.* Match the two published lists object by object and find which cut causes each difference. Move each cut by 0.1 mag. Use both groups' rules on one catalogue.
3. *Extend.* Match to archive spectra: what fraction has a redshift, broad lines, or is a brown dwarf?

**Numbers to hit.** Kokorev: ≈408,000 sources, 334 after the cuts, 260 final; log₁₀ density (per Mpc³ per magnitude) at ultraviolet absolute magnitude M_UV = −18 of −4.49 ± 0.11 for 4.5 < z < 6.5 (Table 2). Kocevski: −4.53 ± 0.06 in the same bin; 341 objects in 587.8 arcmin².

**Why we might differ.** The public catalogues have apertures of 0.36″ and 0.5″; the compactness cut needs 0.2″ and 0.4″, so use cutouts or a recalibrated cut. Redshifts depend on the templates.

**Figure to keep.** A poster of cutouts, sorted by redshift, with a border colour for "both lists" or "one only".

**Watch out for.** Missing fluxes are −99. Each PRIMER field (COSMOS and UDS) comes as two overlapping halves, and 22 positions appear twice in Kokorev's public table. Keep them to reproduce the 260, then remove them. Strong emission lines imitate a red slope, and brown dwarfs (cool, faint objects in our own Galaxy) imitate the dots. Luminosities and masses assume a dust-reddened quasar; compare counts first.

**Builds on.** J8 (first galaxies), I2 (broad lines), I3 (quasar counts). See also R27.

<a id="r27"></a>
### R27. Did JWST's first massive galaxies break cosmology? ★★☆

**The paper.** Labbé et al. 2023 (Nature 616, 266; arXiv:2207.12446). **Claim:** six candidate galaxies above 10¹⁰ M☉ at 7.4 < z < 9.1, one near 10¹¹ M☉, only 500–700 million years after the Big Bang. Boylan-Kolchin 2023 (Nature Astronomy 7, 731; arXiv:2208.01611) showed that they would need almost all available gas turned into stars.

**The argument.** Kocevski et al. (2023, arXiv:2302.00012) find one candidate at z = 5.62, much closer than thought, with a growing black hole. Kocevski et al. (2025, arXiv:2404.03576) count 11 of the 13 objects as little red dots (R26). Wang et al. (2024, arXiv:2405.01473) take spectra of three such galaxies, two of them Labbé's (38094 and 14924): the masses run from 10⁹ to 10¹¹ M☉ depending on how much light is stellar. Wang et al. (2025, arXiv:2403.02399) find that masses fitted without mid-infrared data are ≈0.4 dex (a factor of 2.5) too high; their heaviest galaxies at z ≈ 8 need an efficiency of ≈0.3. Chworowsky et al. (2023, arXiv:2311.14804) see no tension with cosmology. Xiao et al. (2024, arXiv:2309.02492) agree, but three of their galaxies still need ≈50%. The question left is how stars formed so efficiently.

**Background.** Dark matter collects in clumps called haloes, and cosmology predicts how many exist at each mass. Ordinary gas makes up about 16% of a halo's mass. The efficiency ε is the fraction of that gas turned into stars, so ε cannot exceed 1.

**Data.**
- The 13 objects: `raw.githubusercontent.com/ivolabbe/red-massive-candidates/main/sample_revision3_2207.12446.ecsv` (9 kB; fluxes in nJy, redshifts, masses).
- Spectra: `s3.amazonaws.com/msaexp-nirspec/extractions/dja_msaexp_emission_lines_v4.6.csv.gz` (172 MB). Match by position; trust only `grade` 3. Single spectra lie in the same folder, as `<root>/<file>`.
- Templates: `github.com/gbrammer/eazy-photoz`, folder `templates/sfhz` (17 MB). Halo counts: Python package `colossus`. Boylan-Kolchin's code: `github.com/mrbk/JWST_MstarDensity`.

**Replicate.**
1. *Reproduce.* Compute the mass density above each stellar mass and the ε it needs (Sheth–Tormen haloes, Planck 2020).
2. *Stress.* Put in the spectroscopic redshifts, then refit masses and volumes. Remove objects with broad lines. Change the stellar mass mix from Salpeter to Chabrier. Leave one object out.
3. *Extend.* Add the uncertainty from the small field. Repeat with a sample that has spectra.

**Numbers to hit.** Boylan-Kolchin (Results): ε = 0.99 at z ≈ 9, 0.84 at z ≈ 7.5, and ≥ 0.57 within 1σ. Labbé (text): mass density in galaxies above 10¹⁰ M☉ ≈20 times earlier estimates at z ≈ 8 and ≈1,000 times at z ≈ 9, from 38 arcmin². Archive redshifts (by object number in Labbé's table): 13050 moves from 8.14 to 5.62, 35300 from 9.08 to 7.76, 38094 from 7.48 to 6.98.

**Why we might differ.** Two or three objects carry most of the density. Brightness alone cannot separate old stars, dust, emission lines and a black hole.

**Figure to keep.** Stellar mass against redshift with the ε = 1 limit, and arrows from each first estimate to its value after spectroscopy.

**Watch out for.** Masses assume a Salpeter mix. Halo codes use units of h; a slip costs a factor of ≈3 in density. Object 38094 is lowered by 0.15 dex for lensing in the densities only. Calibration and masses were updated during review; use revision 3 of the table.

**Builds on.** J8 (first galaxies), D3 (cosmological parameters), J3 (stellar masses), R26.

---

<a id="g5"></a>
## Stars and binaries

<a id="r28"></a>
### R28. Are there planets around NN Serpentis? ★★☆

**The paper.** Beuermann, Dreizler & Hessman 2013 (A&A 555, A133; arXiv:1305.6494). **Claim:** the eclipses of this white dwarf and red dwarf pair run early and late because two giant planets circle it, with 7.0 and 1.7 Jupiter masses and periods of 15.47 and 7.65 years. Another eclipsing pair, HW Virginis, was given planets in the same way (Lee et al. 2009, arXiv:0811.3807).

**The argument.** Marsh et al. (2014, arXiv:1310.1391) tested the two planets as first fitted in 2010 (Beuermann et al., arXiv:1010.3608) on new eclipses, and the predicted 36 s lag was there. Özdönmez et al. (2023, arXiv:2310.05465) find strong deviations and propose one planet near 20 years. Pulley et al. (2025, arXiv:2507.06748) see newer times drift from that too, and count 46 failed predictions among 49 published models of ten such binaries. For HW Vir, Beuermann et al. (2012, arXiv:1206.3080) replaced the 2009 planets with others, and Horner et al. (2012, arXiv:1209.0608) find the 2009 orbits unstable within a thousand years. Navarrete et al. (2026, preprint, arXiv:2604.27609) propose a magnetic cause. The question is open.

**Background.** A planet pulls the pair to and fro, so the eclipse's light has a longer or shorter way to travel and arrives seconds late or early. An O−C diagram (observed minus calculated times for a constant period) shows this. Magnetic changes inside the red dwarf may also alter the orbit.

**Data.**
- NN Ser times, in arXiv sources at `arxiv.org/e-print/<id>` (3.5 MB together): `arXiv.tex` in 1010.3608 (52 rows, 1988–2010), `20510.tex` in 1305.6494 (76 rows), `marsh.tex` in 1310.1391 (27 rows).
- HW Vir: 270 times, VizieR `J/MNRAS/506/2122`, table `t0` (mirror: `vizier.cfa.harvard.edu`).
- New eclipses: TESS 120 s light curves from MAST (NN Ser: TIC 172608008, sector 51; HW Vir: TIC 156618553, sector 46; 2 MB each); ZTF for NN Ser (`irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves`, 0.5 MB); AAVSO for both (`vsx.aavso.org/index.php?view=api.object&ident=NN+Ser&data=99999`, no account, 4 MB; without `data` it returns no observations).

**Replicate.**
1. *Reproduce.* Fit a constant period plus two light-travel orbits to the first two NN Ser tables (121 different times of 120 eclipses). Repeat Marsh's test: fit up to mid-2010, predict 2011–2013. Check with REBOUND that the orbits survive.
2. *Stress.* Cut the data at each year in turn, refit, and plot how fast the prediction goes wrong. Compare one planet, two planets and a random walk. Repeat for HW Vir.
3. *Extend.* Time the TESS, ZTF and AAVSO eclipses ourselves and score every published model on them, in seconds.

**Numbers to hit.** Beuermann 2013, parameter table: periods 15.482 ± 0.027 and 7.647 ± 0.058 years; amplitudes 27.65 ± 0.12 and 4.32 ± 0.22 s; best χ² = 95.56 for 109 degrees of freedom. Marsh, abstract: 36 s lag, scatter 0.07 s. HW Vir, abstracts: 15.8 and 9.1 years (2009), 12.7 and 55 ± 15 years (2012).

**Why we might differ.** Twelve free parameters give many local minima, and error floors change χ².

**Figure to keep.** The O−C diagram from 1988 to 2026 with every published model, solid where it was fitted and dashed where it predicted.

**Watch out for.** Beuermann 2013 lists raw JD first and BJD(TDB) in the fourth column; Marsh uses BMJD, half a day different. UTC and TDB differ by 69 s since 2017, more than the signal. Cycles 60489–60774, 61219 and 61579 appear in two tables. ZTF lists detections only, and NN Ser vanishes in eclipse. It supplies a fifth of the light in its TESS aperture, so leave the eclipse depth free.

**Builds on.** M4 (eclipse timing with REBOUND), M6 (faint eclipses in ZTF), M5 (a merger predicted from a wrong eclipse time), A3 (Kepler orbits).

<a id="r29"></a>
### R29. Is WASP-12 b spiralling into its star? ★☆☆

**The paper.** Yee et al. 2020 (ApJL 888, L5; arXiv:1911.09131). **Claim:** the 1.09-day orbital period of this hot Jupiter (a giant planet very close to its star) shortens by 29 ± 2 milliseconds per year, a decay time of 3.25 ± 0.23 million years.

**The argument.** Maciejewski et al. (2016, arXiv:1602.09055) first reported the shift; Patra et al. (2017, arXiv:1703.06582) could not exclude part of a 14-year precession cycle. Since Yee et al. the rate has held: −29.81 ± 0.94 ms/yr (Wong et al. 2022, arXiv:2201.08370), −29.8 ± 1.6 (Adams et al. 2024, arXiv:2404.07339), −31.97 ± 0.80 (Biswas et al. 2025, arXiv:2510.06589, who keep precession as an option if the orbit is eccentric enough). Winn & Stefánsson (2025, arXiv:2510.05229) exclude an unseen companion as the cause. The open dispute is WASP-4 b: Baştürk et al. (2025, arXiv:2506.15022) report decay, Winn & Stefánsson a companion of about 7 Jupiter masses at 8 au.

**Background.** The planet raises tides on its star. Friction in the star makes the planet sink; the quality factor Q′ is large when friction is weak. Two effects look similar. In precession, a slightly oval orbit slowly turns and shifts transits and occultations (the planet passing behind the star) in opposite directions. A distant companion can accelerate the system towards us, so light arrives ever earlier.

**Data.**
- The paper's 139 transit and 19 occultation times, and velocities: VizieR `J/ApJ/888/L5`, tables 5 and 4 (mirror: `vizier.cfa.harvard.edu`), or `tables/timings.tex` in `arxiv.org/e-print/1911.09131` (0.7 MB).
- 391 transit times, 2008–2025: `Table8.txt` in `arxiv.org/e-print/2510.06589` (39 kB). No uncertainties; its epoch 0 is Yee's epoch −1640.
- TESS 120 s light curves from MAST: TIC 86396382, sectors 20, 43, 44, 45, 71, 72, 2 MB each.
- WASP-4 b: 122 times in VizieR `J/ApJS/259/62`, table 4; newer times and velocities in the TeX of arXiv:2510.05229. Baştürk's full tables are journal supplements.

**Replicate.**
1. *Reproduce.* Fit the 158 times with a constant period, steady decay, and precession. Compare the three with the BIC, a score that penalises extra parameters. Convert the rate into Q′.
2. *Stress.* Drop the earliest transits, then the latest, then all occultations. Find the year when the data first separated decay from precession.
3. *Extend.* Measure the TESS transits ourselves; sectors 43–45 and 71–72 came after the paper and are a blind test. Then run the same code on WASP-4 b.

**Numbers to hit.** Table 6: χ² = 380.7 (constant, 156 degrees of freedom), 167.6 (decay, 155), 179.7 (precession, 153); period change (−10.04 ± 0.69) × 10⁻¹⁰ days per orbit. Abstract: ΔBIC = 22.3 for decay over precession; Q′ = 1.8 × 10⁵.

**Why we might differ.** The published times are rounded. Sources differ in limb darkening and clock standards, and one bad early time can tilt the curve.

**Figure to keep.** Transits and occultations minus a constant period, 2008–2025: both bend the same way, where precession would split them.

**Watch out for.** The tabulated occultation times are uncorrected: subtract 22.9 s for light crossing the orbit. Yee et al. (footnote) report that most occultation times printed in Patra's Table 1 are wrong by 50.976 s; the VizieR copy, `J/AJ/154/4`, still has them. Divide change per orbit by the period to get change per time. MAST also returns multi-sector `_dvt.fits` files; take `_s_lc.fits`.

**Builds on.** A1 (transits), A3 (radial velocities), M5 (a merger predicted from a wrong eclipse time), C9 (orbital decay of pulsars, not built yet).

<a id="r30"></a>
### R30. How do you weigh a planet with two suns? ★★★

**The paper.** Doyle et al. 2011 (Science 333, 1602; arXiv:1109.3432). **Claim:** Kepler-16 b, a planet the size of Saturn, circles both stars of a 41-day binary every 229 days. Shifts of about a minute in the stars' eclipses weigh it at 0.333 ± 0.016 Jupiter masses. The paper also predicts when transits stop: in May 2014 across star B, for 35 years, and in early 2018 across star A, until about 2042.

**The argument.** Nobody disputes the planet. Triaud et al. (2022, arXiv:2112.06584) weighed it independently from star A's velocity: 0.313 ± 0.039 Jupiter masses. The stars' masses are still being revised: for star A, 0.6897 ± 0.0035 M☉ in Doyle, 0.654 ± 0.017 in Bender et al. (2012, arXiv:1205.0259), 0.704 ± 0.011 in Sebastian et al. (2025, arXiv:2505.19718). The replication tests the method and the forecast; Doyle (2019, arXiv:1908.02838) says the transits have since ended, but we found no published observation that shows it (to check).

**Background.** Star B covers part of star A (13% dimming), then passes behind it (1.6%). The planet dims the light by 1.7% when it crosses A and 0.1% when it crosses B. Its gravity shifts the stars' eclipses, more so for a heavier planet. The planet's orbit also tilts by 0.2° over about 40 years, which carries it off the line of sight.

**Data.**
- Kepler: `archive.stsci.edu/missions/kepler/lightcurves/0126/012644769/`, 18 files at 30-minute and 23 at 1-minute sampling, 103 MB.
- TESS 120 s light curves from MAST: TIC 299096355, 17 sectors, 2019–2024 (14, 15, 26, 40, 41, 53–56, 73–76, 80–83), 2 MB each.
- 143 velocities of star A with errors and flags (134 unflagged): appendix of `Kepler16RV.tex` in `arxiv.org/e-print/2112.06584` (2.2 MB).
- Starting orbits and masses: Table 1 in `preprint.tex`, `arxiv.org/e-print/1212.2545` (Leung & Lee 2013; 0.2 MB).

**Replicate.**
1. *Reproduce.* Time the eclipses and transits in the first 600 days of Kepler data. Fit a three-body REBOUND model to the times plus star A's velocities, which set the absolute masses, then, as the paper did, to the light curve within 6 hours of each event.
2. *Stress.* Set the planet's mass to zero. Use times only, then velocities only. Check how starspots shift the eclipse times.
3. *Extend.* Two blind tests: predict the later Kepler events, then the TESS years. Are the transits across star A gone?

**Numbers to hit.** Main text: 0.333 ± 0.016 Jupiter masses, 0.7538 ± 0.0025 Jupiter radii. Doyle's values as quoted in Triaud's Table 1: planet 228.776 ± 0.037 days at 0.7048 ± 0.0011 au; binary 41.079220 ± 0.000078 days, eccentricity 0.15944 ± 0.00062; star B 0.20255 ± 0.00066 M☉.

**Why we might differ.** A fit to times alone gives wider errors than the full light curve. The velocities the paper fitted are not in the arXiv version, so we use Triaud's later ones. The detailed settings are in a Science supplement that refuses scripts.

**Figure to keep.** The planet's path across the two stars, transit by transit from 2009 to 2024, sliding off their discs.

**Watch out for.** The arXiv version omits Table 1. Leung & Lee's angles refer to the system's invariable plane; rotate them to the sky first. Orbital elements change within one orbit (the planet's period by about ±5 days), so state the date. Kepler times are BJD − 2454833, TESS times BJD − 2457000. Doyle's and Triaud's velocity zero points differ by 1 km/s. Compute first which crossings fall inside a TESS sector.

**Builds on.** M4 (three-body eclipses with REBOUND), A1 (transits), A3 (velocities), A2 (the planet population).

<a id="r31"></a>
### R31. Do most massive stars exchange mass with a companion? ★★☆

**The paper.** Sana et al. 2012 (Science 337, 444; arXiv:1207.6397). **Claim:** of 71 O stars in six nearby clusters, 40 are seen as binaries. Corrected for missed pairs the fraction is 0.69 ± 0.09, and 71% of all stars born as O type will interact with a companion.

**The argument.** That most O stars interact is widely accepted; the details are debated. Sana et al. (2013, arXiv:1209.4638) find a lower fraction, 0.51 ± 0.04, in 30 Doradus. Moe & Di Stefano (2017, arXiv:1606.05347) show that period and mass ratio are linked, so separate power laws are too simple. Moe et al. (2025, arXiv:2508.20319) get a flatter period law from 415 eclipsing binaries. In the metal-poor Small Magellanic Cloud, Sana et al. (2025, arXiv:2509.12488) find at least 70 (+11/−6)% and no significant trend with metals; Villaseñor et al. (2025, arXiv:2503.21936) find 80 ± 8% for lighter B stars and suggest a possible trend.

**Background.** O stars are the hottest and most massive stars, above about 15 M☉. In a spectroscopic binary the spectral lines shift back and forth as the star orbits. Wide, tilted or very unequal pairs shift too little to notice, so the raw count is a lower limit. Stars swell with age, so pairs with periods up to about 1,500 days exchange mass.

**Data.** All from VizieR (mirror: `vizier.cfa.harvard.edu`).
- Milky Way: `J/other/Sci/337.444`, 1,856 velocities of 71 stars (0.1 MB), without errors. The 2012 fit also used 34 orbital periods and 31 mass ratios, which these tables lack.
- 30 Doradus: `J/A+A/550/A107`, 2,136 velocities of 332 stars (60 kB).
- Small Magellanic Cloud: `J/other/NatAs/9.1337`, 1,234 velocities of 139 stars (43 kB).
- Orbits as a check: `J/A+A/598/A84` (30 Doradus), `J/ApJS/213/34` (Cygnus OB2).

**Replicate.**
1. *Reproduce.* Flag stars whose velocity varies significantly and by at least 20 km/s (the criterion of the 2013 and 2025 papers). Draw synthetic stars from power laws in log period, mass ratio and eccentricity, observe them on the real dates, and find the laws whose detections match. Integrate over the orbits that lead to contact.
2. *Stress.* Vary the assumed velocity errors, the 20 km/s threshold, the longest period and the smallest mass ratio. Leave out Trumpler 16, the largest cluster. Separate the measured part of the 71% from the extrapolated part.
3. *Extend.* Run the same code on all three samples and test for a trend with metals. Predict the eclipsing fraction and compare with Moe 2025.

**Numbers to hit.** Sana 2012, main text: 40/71 = 0.56 observed; 0.69 ± 0.09 corrected; period exponent −0.55 ± 0.2, mass-ratio exponent −0.1 ± 0.6; 71% interact, 20–30% merge, 33% lose their envelope. Sana 2013, abstract: 0.35 ± 0.03 observed, exponents −0.45 ± 0.30 and −1.0 ± 0.4. Sana 2025, abstract: 45% observed.

**Why we might differ.** Details of the likelihood are in a Science supplement that refuses scripts. The 2012 velocities come from many papers, and we have to assume their errors.

**Figure to keep.** A hundred O stars as dots, sorted by fate: alone, stripped, spun up, merged, with the extrapolated part hatched.

**Watch out for.** The period law is a power of log P (P in days, log P from 0.15 to 3.5), so it is no power law in P. Pulsation and winds also move the lines, hence the 20 km/s cut. The 30 Doradus paper counts 360 stars; 28 came from another instrument and are missing from the table. In the Milky Way table 15 missing velocities are printed as −999.90.

**Builds on.** M2 (binary census with simulated detection), M5 (mergers), C5 (black hole pairs), B16 (massive-star winds, not built yet).

<a id="r32"></a>
### R32. Does Betelgeuse have a hidden companion? ★★☆

**The paper.** MacLeod et al. 2025 (ApJ 978, 50; arXiv:2409.11332). **Claim:** Betelgeuse's slow cycle in brightness and velocity, 2,109 ± 9 days long, is the orbit of a companion lighter than the Sun at just over two stellar radii. The authors expect Betelgeuse to swallow it within 10,000 years.

**The argument.** Goldberg et al. (2024, arXiv:2408.09089) reached the idea independently, with a companion of 1.17 M☉. Howell et al. (2025, arXiv:2507.15749) report a 1.5σ image; Montargès et al. (2026, A&A 711, L12) a 6.1σ image near the same place, read as a star of 2.6–3.1 M☉. Hubble saw no ultraviolet light from it, which excludes more than about 1.5 M☉ (Goldberg et al. 2025, arXiv:2505.18375). Goldberg et al. (2026, preprint, arXiv:2608.11672) argue that the image shows Betelgeuse's light reflected by the companion's dusty bow shock. Dupree et al. (2026, arXiv:2601.00470) see gas trailing like a wake. The case for a companion has grown; its mass is open, and Montargès et al. say confirmation needs a second image.

**Background.** Betelgeuse is a red supergiant. Its surface churns in huge cells and pulsates about every 400 days, so its velocity wanders by several km/s. Such wandering, called red noise, can look like a slow cycle by chance; a Gaussian process is a flexible model for it. The orbit would add a regular wave of only 1.5 km/s.

**Data.**
- Velocities since 1896 and the paper's brightness extract: `github.com/morganemacleod/BetelgeuseLittleFriend`, files `RVs/BG_rv10.csv` (795 ten-day means), `RVs/BG_rvall.csv` (6,324 rows with sources), `aavsodata_643217704ea90.txt` (3.1 MB).
- Hipparcos and radio positions: `github.com/sblunt/betelgeuse`, folder `data/` (20 kB).
- Brightness to today: `vsx.aavso.org/index.php?view=api.object&ident=Betelgeuse&data=99999&fromjd=2461300&tojd=2461400` (no account; short Julian-date ranges; without `data` it returns no observations).

**Replicate.**
1. *Reproduce.* Fit the 795 velocities with a circular orbit plus exponential-kernel noise. Hide everything after 2014, as they did, and compare predictions with and without the orbit.
2. *Stress.* Simulate thousands of Betelgeuses with red noise and no companion. How often does a cycle this strong appear? Free the noise timescale, which the paper fixes at 300 days. Fit 1896–1940 and 1980–2024 separately: an orbit must keep its phase.
3. *Extend.* Check the brightness cycle up to December 2026, and the predicted position against both images.

**Numbers to hit.** Table 1: period 2109.2 (+9.2/−9.1) days, velocity amplitude 1.48 (+0.33/−0.34) km/s, mass ratio 0.035 (+0.009/−0.008). Goldberg 2024, abstract: 2,170 days, separation 1850 ± 70 R☉. Montargès, abstract: 52.32 ± 0.18 mas at position angle 117.12 ± 0.60° on 6 December 2024.

**Why we might differ.** The noise model decides the amplitude. Goldberg's fit to recent data gives 2.62 km/s, hence the heavier companion. MacLeod's own fit to the positions gives a mass ratio of 0.12.

**Figure to keep.** 130 years of velocities folded on one period, coloured by decade.

**Watch out for.** Use the ten-day means: the many precise modern points would swamp the old data. Minimum light comes with the companion behind the star, half an orbit from where an eclipse would put it. Mask the Great Dimming of 2019–2020. Goldberg 2024 prints the mass error as ±0.7 in the abstract and ±0.07 in the table. Dupree et al. expect the companion back in view in August 2027.

**Builds on.** A3 (radial velocities), M1 (binary orbits), A6 (orbits from images), M5 (stars that merge).

<a id="r33"></a>
### R33. Has Tabby's star been fading for a century? ★★☆

**The paper.** Schaefer 2016 (ApJL 822, L34; arXiv:1601.03256). **Claim:** Harvard's photographic plates show Tabby's star (KIC 8462852) fading by 0.164 ± 0.013 magnitudes per century from 1890 to 1989. Paired with Montet & Simon 2016 (ApJL 830, L39; arXiv:1608.01316): in Kepler's images it faded by 0.341 ± 0.041% per year for about 1,000 days, then by more than 2% in about 200 days.

**The argument.** Hippke et al. (2016, arXiv:1601.07314) find trends up to about 0.2 magnitudes per century in most constant stars on the plates and call this one not significant. Schaefer answers that his 12 check stars are steady, that one of Hippke's example stars is crowded, and that his own estimates by eye on 131 plates also fade (0.324 ± 0.040 magnitudes per century). Lund et al. (2016, arXiv:1605.02760) blame the Menzel Gap, a break in the plate archive in the 1950s and 60s. Sonneberg plates show a constant star, 5σ from Schaefer (Hippke et al. 2017, arXiv:1609.09290); Maria Mitchell plates show 0.12 ± 0.02 magnitudes per century (Castelaz & Barker 2018, arXiv:1803.01943). Simon et al. (2018, arXiv:1708.07822) confirm the modern fading, with two brightenings on the way. The century-long one remains disputed.

**Background.** The star is known for irregular dips of up to 20%, which fit passing dust. Before electronic detectors, brightness was read from dark spots on glass plates, each good to about 0.13 magnitudes. Averaging a thousand plates looks precise, but only if their errors are independent. Magnitudes run backwards: a positive slope means fading.

**Data.**
- Harvard plates (DASCH, data release 7), no account: POST `{"refcat":"apass","ref_number":420061551442725,"gsc_bin_index":143663284}` to `api.starglass.cfa.harvard.edu/public/dasch/dr7/lightcurve` (5,332 rows, 1.4 MB). `querycat` in place of `lightcurve` finds comparison stars.
- Kepler brightness at 52 dates: table "FFI Data" in `main.tex`, `arxiv.org/e-print/1608.01316` (0.5 MB).
- Kepler full-frame images: 53 `*_ffi-cal.fits` files in `archive.stsci.edu/missions/kepler/ffi/`, 408 MB each; a byte range fetches the one detector channel needed (5 MB).
- AAVSO, 2015–2026: `vsx.aavso.org/index.php?view=api.object&ident=KIC+8462852&data=99999&fromjd=2460800&tojd=2461400`, in short date ranges; without `data` it returns no observations.

**Replicate.**
1. *Reproduce.* Download the star and the 12 check stars in Schaefer's Table 1, apply his cuts and 5-year bins, and fit lines. Refit the Kepler table.
2. *Stress.* Run several hundred neighbours matched in magnitude, colour and crowding. How often does a constant star reach 0.16? Fit each side of the Menzel Gap separately; allow a step in place of a slope. Swap the APASS calibration for ATLAS.
3. *Extend.* Redo the Kepler photometry with our own reference stars and join it to AAVSO data up to 2026.

**Numbers to hit.** Schaefer, text: +0.164 ± 0.013 magnitudes per century in 5-year bins, +0.150 ± 0.014 unbinned, from 1,338 plates; check-star slopes average −0.009 with a scatter of 0.043, hence 4.0σ. Montet & Simon, abstract: 0.341 ± 0.041% per year, 0.9% in 1,000 days, 3% in all.

**Why we might differ.** Data release 7 is a newer reduction than his. The check stars set the error bar.

**Figure to keep.** A histogram of century-long slopes for several hundred ordinary neighbours, with Tabby's star marked.

**Watch out for.** Schaefer rejected yellow and red plates, AFLAGS above 9000, errors above 0.33 magnitudes, and images within 0.2 magnitudes of the plate limit. The arXiv title says 0.165, the paper 0.164. Kepler's standard light curves have slow trends removed and cannot show the fading. A bound companion star sits 2″ away (Pearce et al. 2021, arXiv:2101.06313).

**Builds on.** M4 (DASCH plates), A1 (Kepler light curves), B14 (starspots, not built yet).

<a id="r34"></a>
### R34. Why did Hipparcos put the Pleiades too close? ★☆☆

**The paper.** van Leeuwen 2009 (A&A 497, 209; arXiv:0902.1039). **Claim:** the improved Hipparcos catalogue puts the Pleiades at 120.2 ± 1.9 pc, about 10% closer than other methods. At that distance its stars are fainter than standard stellar models predict. Van Leeuwen takes this as real, because the faintness goes together with a shift in a colour index, as it does among nearby field stars.

**The argument.** Melis et al. (2014, Science 345, 1029; arXiv:1408.6544) measured four members with radio telescopes, got 136.2 ± 1.2 pc, and conclude that the Hipparcos value is in error. The first Gaia data agree with Hipparcos for clusters in general, with the Pleiades "a significant exception" (Gaia Collaboration, van Leeuwen et al. 2017, arXiv:1703.01131). Makarov (2022, arXiv:2207.12975) finds the proper motions off too, by about what he had derived in 2002 from the way Hipparcos linked its two fields of view. Van Leeuwen's 2009 paper had rejected that correction and says the new reduction removes the problem. The distance is settled. For the cause, we found no later reply to Makarov (to check).

**Background.** Parallax is the yearly shift of a nearby star as the Earth goes round the Sun; distance in parsecs is 1 over the parallax in arcseconds. Hipparcos looked at two patches of sky at once and tied them together. One star at this distance was typically uncertain by about 10%, so one averages over the cluster. That average is only as good as the assumption that the stars' errors are independent.

**Data.**
- Hipparcos: VizieR `I/311/hip2` (new reduction, 15 MB in full) and `I/239/hip_main` (1997). Mirror: `vizier.cfa.harvard.edu`.
- Gaia DR3: VizieR `I/355/gaiadr3`, which has a `HIP` column. For the whole sky, the Gaia archive's `gaiadr3.hipparcos2_best_neighbour` joined to `gaia_source` (about 100,000 stars).

**Replicate.**
1. *Reproduce.* Take Hipparcos stars within 5° of RA 56.75°, Dec +24.12°, choose members by proper motion, and average their parallaxes. Do the same stars with Gaia.
2. *Stress.* Vary the membership cuts. Compare the 1997 and 2007 reductions star by star. Measure how Hipparcos minus Gaia is correlated between neighbours, then recompute the error of the mean. Draw the main sequence at both distances.
3. *Extend.* Map Hipparcos minus Gaia over the whole sky. How often does a 1 mas error appear on the scale of a cluster? Check van Leeuwen's other 19 clusters and Makarov's proper-motion error.

**Numbers to hit.** Van Leeuwen, table of clusters within 250 pc: 8.32 ± 0.13 mas, 120.2 ± 1.9 pc, 53 stars. Melis, abstract: 136.2 ± 1.2 pc. Makarov, 52 stars, Gaia minus Hipparcos: −1.00 ± 0.17 mas in parallax; (+0.39, −0.74) mas/yr in proper motion after removing the large-scale pattern. Our B3: 135.0 ± 0.2 pc.

**Why we might differ.** We average catalogue values, while van Leeuwen combined the raw scan measurements. The mean should agree; the error bar may not.

**Figure to keep.** An all-sky map of Hipparcos minus Gaia parallax, smoothed to cluster size, with the Pleiades circled.

**Watch out for.** Average parallaxes first and invert afterwards. Never choose members by parallax, because that pulls the mean towards the cut. If you match by position, allow for proper motion between 1991.25 and 2016. Gaia has a small zero-point offset of its own, and Alcyone, the brightest member, has no Gaia parallax.

**Builds on.** B3 (the Pleiades from Gaia), B4 (parallax zero points), H4 (Gaia's systematic errors).

---

<a id="g6"></a>
## Supernovae and the expansion

<a id="r35"></a>
### R35. How small was the star that exploded as SN 2011fe? ★☆☆

**The paper.** Bloom et al. 2012 (ApJL 744, L17; arXiv:1111.0966), with the explosion time from Nugent et al. 2011 (Nature 480, 344; arXiv:1110.6201). **Claim:** the star behind this nearby Type Ia supernova had a radius of at most about 0.02 R☉ and a mean density above 10⁴ g/cm³, which leaves a white dwarf or a neutron star. The evidence is an image taken 4 hours after the explosion that shows nothing.

**The argument.** Piro & Nakar (2014, arXiv:1211.6438) object to the clock. A supernova can stay dark for hours to days, so tracing the brightening back does not reliably date the explosion. If it happened 0.5 days earlier, their limit grows 1.9 times; one day earlier, to about 0.1 R☉. Bloom et al. name this caveat too. Mazzali et al. (2014, arXiv:1305.2356) infer from spectra that SN 2011fe did stay dark for about a day. Firth et al. (2015, arXiv:1411.1064) find that 18 early rises follow t^(2.44 ± 0.13) on average, but t^(2.15 ± 0.02) for this supernova; the dating assumed t². We found no later revision of the limit.

**Background.** An explosion's shock heats the star's outer layers, which glow and fade as they expand (shock cooling). A larger star glows brighter. In a Type Ia supernova, radioactive nickel soon takes over (L1). An early image without a supernova therefore caps the star's size, if its age is known.

**Data.**
- First detections: the supplementary table in `main.tex` of `arxiv.org/e-print/1110.6201` (1.4 MB).
- `SN2011fe.json` in `github.com/astrocatalogs/sne-2010-2014` (25 MB). Firth et al.'s rows add non-detections near g = 21.6 at MJD 55796.18 and 55796.22, half a day before the fitted explosion.
- The key limit exists only as a number: g > 19.0 (5σ) at 3.92 hours. Distance modulus: 29.05 ± 0.23.

**Replicate.**
1. *Reproduce.* Fit t² to the first nights. Code the Rabinak formulas printed in Bloom et al., convert to g with a blackbody, and solve for the radius that gives 19.0.
2. *Stress.* Move the explosion earlier, hour by hour, and include the two deeper limits. Vary distance, opacity and energy.
3. *Extend.* Try a big star in the same galaxy: SN 2023ixf, 410 ± 10 R☉ (Hosseinzadeh et al. 2023, arXiv:2306.06097). L1 stores its photometry from day 1.2.

**Numbers to hit.** Table 1, for 0.5 / 1.0 / 1.4 / 3.0 M☉: 0.022 / 0.020 / 0.019 / 0.017 R☉ (Rabinak) and 0.016 / 0.019 / 0.021 / 0.025 R☉ (Piro). Explosion: MJD 55796.696 ± 0.003 (Nugent et al.).

**Why we might differ.** The image was unfiltered and its limit converted to g. A blackbody only approximates the spectrum.

**Figure to keep.** Largest allowed radius against hours since explosion, with a white dwarf and the Sun as reference lines.

**Watch out for.** In the Kasen model, "radius" is the separation of two stars. The formulas fail below 0.013 R☉ at 4 hours, and that floor grows with time. Piro's formulas need the correction in Table 1's footnote. The JSON also holds copies of Nugent's first points dated half a day earlier (sources 31, 39); drop them.

**Builds on.** L1 (SN 2011fe's later light), B10 (white dwarfs).

<a id="r36"></a>
### R36. Does Hubble's own table give 500 km/s/Mpc? ★☆☆

**The paper.** Hubble 1929 (PNAS 15, 168). **Claim:** galaxies' velocities grow roughly in proportion to their distances, with K = 465 ± 50 km/s/Mpc from 24 galaxies, or 513 ± 60 from the same galaxies in 9 groups. Hubble adopts 500.

**The argument.** Today's value is near 70, so nobody defends the number. The discussion is about why it was wrong and who came first. Peacock (2013, arXiv:1301.7286) separates two faults: the Cepheid calibration, and the largest distances, too small by a further factor of about 2. Slipher measured 20 of the 24 redshifts, he adds, and even a sample twice as deep would not clearly show a linear law. Sandage (1958, ApJ 127, 513) traced part of the error to glowing gas clouds mistaken for stars. Lemaître had derived 625 or 575 km/s/Mpc in 1927, as a consequence of expansion (translation: Luminet 2013, arXiv:1305.6470).

**Background.** A redshift gives a velocity. A distance needs an object of known luminosity, such as a Cepheid, a star whose pulsation period reveals its true brightness. If the assumed brightness is too faint, distances come out too small and K too large. The Sun moves too, so Hubble fits four numbers at once: rK + X cos α cos δ + Y sin α cos δ + Z sin δ = v.

**Data.**
- A scan with a text layer: `www.hep.shef.ac.uk/roszkowski/phy306/papers/hubble1929.pdf` (566 kB); `pdftotext -layout` reads both tables. PNAS refuses scripts.
- Modern distances: Cosmicflows-4, VizieR `J/ApJ/944/94` table2 (mirror: `vizier.cfa.harvard.edu`), lacks NGC 1068, 3031 and 7331. NED-D has them: `ned.ipac.caltech.edu/Archive/Distances/NED30.5.1-D-17.1.2-20200415.csv` (41 MB).
- Hubble & Humason 1931 (ApJ 74, 43): ADS scan `1931ApJ....74...43H` (2 MB; retry on error 502).

**Replicate.**
1. *Reproduce.* Add coordinates to Table 1 and fit K, X, Y, Z. Build 9 groups. Repeat the estimate from Table 2's 22 galaxies.
2. *Stress.* Leave out single galaxies, then Virgo, then the Sun's motion. Shuffle the distances, as Peacock did. Swap in modern distances one rung at a time: Cepheids, brightest stars, Virgo.
3. *Extend.* Use Cosmicflows-4 to find how deep a sample must go before K settles. Add the 1931 clusters.

**Numbers to hit.** 24 galaxies: X = −65 ± 50, Y = +226 ± 95, Z = −195 ± 40 km/s, mean residual 150 km/s. Groups: residual 110 km/s. The 22 galaxies: K = 530 (pp. 170–172). The 1931 paper: 560. Peacock: 1 shuffle in 23,000 does as well.

**Why we might differ.** The 24-galaxy fit should match. Hubble lists neither his groups nor how he defined his errors.

**Figure to keep.** Hubble's diagram with an arrow from each galaxy's 1929 distance to its modern one.

**Watch out for.** (X, Y, Z) points opposite to the Sun's motion. The 9-group X, Y, Z combine to 266 km/s, but the table prints 247; match K instead. Modern distances for these 24 need not give 73: random motions and Virgo's pull matter this nearby. Hubble claims a velocity–distance relation and mentions the de Sitter effect; he does not claim that space expands.

**Builds on.** B4 (Cepheids), J4 (Cosmicflows-4, Virgo), D1 (the modern diagram).

<a id="r37"></a>
### R37. Did the 1998 supernovae really show acceleration? ★☆☆

**The paper.** Riess et al. 1998 (AJ 116, 1009; arXiv:astro-ph/9805201) and Perlmutter et al. 1999 (ApJ 517, 565; arXiv:astro-ph/9812133). **Claim:** distant Type Ia supernovae are too faint for a universe slowed by matter alone. Riess et al. find acceleration at 2.8σ or 3.9σ, depending on the light-curve method. Perlmutter et al. find a positive cosmological constant at 99% confidence, systematics included. The discovery won the 2011 Nobel Prize.

**The argument.** Most cosmologists consider it settled. An early rival was grey dust between galaxies (Aguirre 1999, arXiv:astro-ph/9904319). Riess et al. (2004, arXiv:astro-ph/0402512) then found supernovae beyond z = 1 that fit an earlier slowdown and disfavour simple dust or evolution. Two disputes continue: statistics (R38) and stellar age (R40). D1 finds 7.0σ in modern data with curvature left free.

**Background.** Type Ia supernovae have nearly equal peak luminosity once corrected for how fast they fade, so apparent brightness gives distance. Redshift tells how much space has stretched since. Matter (density Ωm) slows the expansion; a cosmological constant (ΩΛ) speeds it up. The deceleration parameter is q0 = Ωm/2 − ΩΛ; negative means acceleration.

**Data.**
- Perlmutter: `40sneemulate.tex` in `arxiv.org/e-print/astro-ph/9812133` (641 kB). Tables 1 (42 distant) and 2 (18 nearby) are plain LaTeX rows.
- Riess: `tables1to7_9.ps`, `table8.ps` and `table10.ps` in `arxiv.org/e-print/astro-ph/9805201` (349 kB). Use `ps2pdf`, then `pdftotext -layout`. Some minus signs vanish, so compare with the page image.

**Replicate.**
1. *Reproduce.* Compute the likelihood on a grid of Ωm and ΩΛ, integrate out the brightness offset, and draw both teams' contours.
2. *Stress.* Run all twelve Perlmutter fits, A to L. Remove one supernova at a time. Add SN 1997ck. Allow Ωm < 0. Find the steady dimming with redshift that would erase the result.
3. *Extend.* Merge the two samples into a joint 1998 analysis. Find the same supernovae in Pantheon+ and compare distances.

**Numbers to hit.** Perlmutter, Table 3, fit C: χ² = 56 for 50 degrees of freedom, flat Ωm = 0.28 (+0.09/−0.08), P(ΩΛ > 0) = 0.9979. Riess, Table 8, nine distant supernovae: q0 = −0.92 ± 0.42 (MLCS method) and −1.38 ± 0.46 (template method). With six sparsely observed ones added: −0.98 ± 0.40 and −1.34 ± 0.40, the rows behind 2.8σ and 3.9σ.

**Why we might differ.** Grid limits, priors, and the treatment of universes without a Big Bang. Riess et al. add 2,500 km/s of error where the redshift comes from the supernova's own spectrum.

**Figure to keep.** Both 1998 contours and D1's on one Ωm–ΩΛ plane.

**Watch out for.** Perlmutter's magnitude errors already include 0.17 mag of intrinsic scatter and 300 km/s of random motion. The distant redshifts are geocentric, the nearby ones in the Local Group frame. Fit C omits 1997O, 1994H, 1992bo, 1992br, 1996cg and 1996cn. The samples share 16 nearby supernovae, 1997I and 1997ap. The quoted σ are shares of probability under the prior Ωm ≥ 0.

**Builds on.** D1 (distance code, modern contours), D6 (light-curve corrections).

<a id="r38"></a>
### R38. Is the evidence for acceleration only marginal? ★★☆

**The paper.** Nielsen, Guffanti & Sarkar 2016 (Sci. Rep. 6, 35596; arXiv:1506.01354). **Claim:** the 740 supernovae of the JLA sample, analysed with a full likelihood, give at most about 3σ evidence for acceleration and still allow a constant expansion rate. Rubin & Hayden 2016 (ApJL 833, L30; arXiv:1610.08972) answer with the same data: 4.2σ, or 11.2σ if space is flat.

**The argument.** Rubin & Hayden object that the observed mix of supernovae drifts with redshift, and that ignoring this weakens the signal. Haridasu et al. (2017, arXiv:1702.08244) reproduce about 2.9σ with the Nielsen method when curvature is free, and find 4.56σ when space is flat and dark energy's equation of state is free. Colin et al. (2019, arXiv:1808.04597) argue that the acceleration is mostly directional, a dipole along our own motion (3.9σ), with a uniform part of only 1.4σ. Rubin & Heitlauf (2020, arXiv:1912.02191) find the dipole below 2σ once redshifts are corrected for our motion, or the velocity errors are put back. Colin et al. reply (arXiv:1912.04257) that uniform acceleration then reaches only 2.8σ. Sah et al. (2025, arXiv:2411.10838) claim a dipole above 5σ in Pantheon+. Most cosmologists accept acceleration, which other probes support; this dispute continues.

**Background.** Supernova brightness is corrected with two measured numbers: how slowly it fades (x1) and its colour (c). Both are noisy, so the analysis must assume how the true values are distributed. Surveys miss faint supernovae, so the mix changes with distance. The Sun moves at about 370 km/s relative to the cosmic microwave background (CMB), which shifts nearby redshifts.

**Data.**
- `covmat_v6.tgz` (121 MB, FITS matrices of 2220 × 2220) and `jla_likelihood_v6.tgz` (24 MB, holds `jla_lcparams.txt`) in `supernovae.in2p3.fr/sdss_snls_jla/`. Column meanings: `ReadMe.html` there.
- Code: Zenodo record 34487 (Nielsen et al., 280 MB); GitHub `rameez3333/Dipole_JLA` and `rubind/SimpleBayesJLA`.

**Replicate.**
1. *Reproduce.* Write the joint likelihood of magnitude, x1 and c. Minimise it for four cases: free, flat, no acceleration, empty universe.
2. *Stress.* Let the mean x1 and c drift with redshift in each survey. Change the redshift frame. Remove the velocity covariance. Fit the dipole. Judge extra parameters with both AIC and BIC; the camps disagree on the penalty.
3. *Extend.* Run both likelihoods on ZTF DR2 plus DES-SN5YR. Simulate samples with known cosmology and drifting populations; see which method recovers the truth.

**Numbers to hit.** Nielsen, Table 1: Ωm = 0.341, ΩΛ = 0.569; −2 ln L rises by 11.0 without acceleration and 11.9 for an empty universe. Rubin & Hayden: 3.1σ with fixed populations, 4.2σ with drifting ones; flat Ωm = 0.298 (+0.033/−0.031). Colin: uniform part −0.157, dipole −8.03, scale 0.0262 in redshift.

**Why we might differ.** "σ" is a convention: a rise of 11.0 is 3.3σ for one parameter and 2.9σ for two. Rubin & Hayden use a posterior.

**Figure to keep.** The significance from the same 740 supernovae, one bar per analysis choice.

**Watch out for.** The matrix runs magnitude, x1, colour for each supernova in turn. The third column of `sigma_mu.txt` is redshift. `zcmb` already includes local-flow corrections and `mb` the bias correction (`biascor`); Colin et al. undo both. Without Ωm ≥ 0, the best non-accelerating model can have negative matter density.

**Builds on.** R37, D1 (Pantheon+), D6 (ZTF DR2), D7 (DES-SN5YR), O6 (the cosmic dipole).

<a id="r39"></a>
### R39. Can we rebuild the 73 km/s/Mpc Hubble constant? ★☆☆

**The paper.** Riess et al. 2022 (ApJL 934, L7; arXiv:2112.04510), the SH0ES team. **Claim:** the local expansion rate is H0 = 73.04 ± 1.04 km/s/Mpc, 5σ above the 67.4 ± 0.5 that Planck's view of the early universe predicts. This gap is the Hubble tension.

**The argument.** Freedman et al. (2025, ApJ 985, 203; arXiv:2408.06153) find 70.39 ± 1.22 (stat) ± 1.33 (sys) ± 0.70 (supernova scatter) from red-giant distances, consistent with the standard model. Riess et al. (2024, arXiv:2408.11770) reply that the distances agree and the gap comes from which few supernovae were observed; the combined JWST samples give 72.6 ± 2.0. The H0DN Collaboration (2026, A&A 708, A166; arXiv:2510.23823) joins many local methods: 73.50 ± 0.81, 7.1σ above the CMB value. Others change the model. Perivolaropoulos & Skara (2022, arXiv:2208.11169) let supernova luminosity change at 50 Mpc and get 67.3 ± 4.6. Högås & Mörtsell (2024, arXiv:2412.07840) resample Cepheid periods and get 72.18 ± 1.76. The tension is unresolved.

**Background.** The distance ladder has three rungs. Geometry gives distances to a few anchors: the Milky Way's own Cepheids, the Large Magellanic Cloud and NGC 4258. Cepheids, stars whose pulsation period reveals their luminosity, then reach 37 galaxies that hosted Type Ia supernovae. Those supernovae calibrate 277 more distant ones that trace the expansion.

**Data.**
- `ally_…fits` (data y, 17 kB) and `alll_…fits` (design matrix L, 660 kB) in `github.com/PantheonPlusSH0ES/DataRelease`, folder `SH0ES_Data`.
- The covariance `allc_shoes_ceph_topantheonwt6.0_112221.fits` (49 MB): fetch it from `media.githubusercontent.com/media/PantheonPlusSH0ES/DataRelease/main/SH0ES_Data/`. The raw link returns a 133-byte pointer.
- `github.com/StefCas789/H0DN`: `data/host_data.dat` lists host distances by method and team.

**Replicate.**
1. *Reproduce.* Solve y = Lq by generalised least squares: 3,492 rows, 47 unknowns.
2. *Stress.* Remove each anchor, then each host. Drop the metallicity term. Let supernova luminosity change at a chosen distance. Ask how large an error, on which rung, would give 67.
3. *Extend.* Replace Cepheid distances with H0DN's red-giant or carbon-star ones. Refit with only Freedman et al.'s hosts and compare with random subsets of the same size.

**Numbers to hit.** Table 5. Fit 1: 73.04 ± 1.01 before systematics, period slope −3.299 ± 0.015, metallicity −0.217 ± 0.046, supernova magnitude −19.253, χ² per degree of freedom 1.03. Single anchors (fits 10–12): NGC 4258 72.51 ± 1.54, Milky Way 73.02 ± 1.19, LMC 73.59 ± 1.36. No metallicity term (fit 29): 73.52 ± 1.01.

**Why we might differ.** The baseline must agree exactly, because it is the same matrix. That checks the algebra; photometry, crowding corrections and outlier cuts are already built in. The paper's variants change the outlier cuts too, so ours will be close but not equal.

**Figure to keep.** H0 for every variant, sorted, with the early-universe value marked.

**Watch out for.** L is stored as 47 × 3,492. The slope is stored relative to −3.285. The last unknown is 5 log10 H0. `lstsq_results.txt` is a starting point for a sampler. The Milky Way enters as two constraint rows, the other anchors as one each. Fits 64–66 repeat the anchor test in optical light and give other values.

**Builds on.** B4 (Cepheids), Q15 and I14 (NGC 4258), D1 (the last rung).

<a id="r40"></a>
### R40. Could the ages of stars fake cosmic acceleration? ★★★

**The paper.** Son et al. 2025 (MNRAS 544, 975; arXiv:2510.13121). **Claim:** after the usual corrections for fading rate and colour, supernovae from younger stars come out fainter, by 0.030 ± 0.004 mag per billion years (Gyr). Distant supernovae come from younger stars, so this mimics dark energy. With the effect removed, BAO (galaxy clustering) + CMB (microwave background) + DES (Dark Energy Survey) supernovae give q0 = +0.178 ± 0.061 in place of −0.271 ± 0.061, an expansion that is already slowing.

**The argument.** Wiseman et al. (2026, arXiv:2601.13785, accepted by MNRAS) use the same ages and find no significant trend after the standard corrections, including one for host-galaxy mass. They put the change in progenitor age three to five times lower. Murakami et al. (2026 preprint, arXiv:2604.16597) agree, using 6,983 host galaxies. The original group replies (Chung et al. 2026, MNRAS, arXiv:2605.21586) that mixing a wide range of redshifts flattens the trend, that the mass correction absorbs part of the age signal, and that a smaller age change implies a steeper slope. Sah et al. (2026, arXiv:2606.09650) also find deceleration, but they adopt the correction. The trend itself has outside support: Zhang et al. (2021, arXiv:2012.06215) find −0.036 ± 0.007 mag/Gyr in their reanalysis of earlier ages. We found no independent confirmation of a slowing expansion; the question is open.

**Background.** The Hubble residual is a supernova's measured minus expected distance modulus; negative means too bright. The exploding star's own age is unknown. Astronomers use its host galaxy's mean age, or combine the cosmic star-formation history with the wait before explosion (the delay-time distribution). Massive galaxies are older, so mass and age are hard to separate. Positive q0 means deceleration.

**Data.**
- Published ages: VizieR `J/ApJ/740/92` table2 (Gupta et al. 2011, 206 hosts) and `J/ApJ/874/32` (Rose et al. 2019); mirror `vizier.cfa.harvard.edu`.
- The authors' revised ages (Chung et al. 2025, arXiv:2411.05299): an MNRAS supplement that refuses scripts, but also vector points in `5-eps-converted-to.pdf` of the arXiv source. Dating code: `github.com/benjaminrose/mc-age`.
- Pantheon+ (D1); DESI BAO, CMB and DES likelihoods (D5).

**Replicate.**
1. *Reproduce.* Match ages to Pantheon+ by SDSS number and fit the slope with and without the mass correction. Compute progenitor age against redshift. Apply the correction in D5's likelihood.
2. *Stress.* Switch one choice at a time: mass step, redshift range, age source, regression method, shortest delay (40 or 300 million years).
3. *Extend.* Test the trend in ZTF DR2 (D6), which lists host masses and colours. Repeat with the recalibrated DES-Dovekie sample (D5).

**Numbers to hit.** Chung et al. 2025: −0.038 ± 0.007 (Rose hosts) and −0.025 ± 0.006 mag/Gyr (Gupta hosts). Son et al.: 5.3 Gyr and 0.16 mag over 0 < z < 1; with Pantheon+, q0 moves from −0.366 to +0.065 (Table 2). Wiseman et al.: −0.022, then −0.007 (+0.012/−0.014) mag/Gyr after corrections. The reply: −0.034 for 0.06 < z < 0.20.

**Why we might differ.** Galaxy ages depend on the stellar-population model, and D5 compresses the CMB data.

**Figure to keep.** q0 after each single change of assumption, with zero marked.

**Watch out for.** The two 2025 slopes use full age posteriors; the LINMIX code gives −0.062 and −0.047 for the same hosts. The Gupta residuals were first corrected for a trend with redshift. Pantheon+'s final distances already contain a mass step. Age errors flatten a simple fit. The "> 9σ" is tension with the standard model after the correction; the age trend itself is quoted at 5.5σ.

**Builds on.** D5 (likelihoods), D1 (Pantheon+), D6 (ZTF DR2), J3 (cosmic star formation).

---

<a id="g7"></a>
## Cosmology

<a id="r41"></a>
### R41. Do distant quasars flicker in slow motion? ★★☆

**The paper.** Lewis & Brewer 2023 (Nature Astronomy 7, 1265; arXiv:2306.04053). **Claim:** the flicker times of 190 quasars stretch as (1+z)^n with n = 1.28 (+0.28/−0.29), where an expanding universe predicts n = 1. This would extend time dilation, measured with supernovae, to much larger distances.

**The argument.** Hawkins (2001, arXiv:astro-ph/0105073; 2010, arXiv:1004.1824) found no time dilation in quasar light curves and suggested microlensing as one explanation. Brewer, Lewis & Li (2025, arXiv:2501.04171) refit the sample without bins and get n = 1.14 ± 0.34, but state that "strong assumptions about the lack of evolution are necessary". Brewer et al. (2026, arXiv:2606.01496) show that the usual way of fitting the flicker time makes its errors far too small, and find signs that the quasars' variability itself changes with redshift. Supernovae establish time dilation securely (D7). How much quasars add is debated.

**Background.** Light stretched by a factor (1+z) arrives with its clock slowed by the same factor. Quasar brightness wanders at random. A damped random walk describes it with a size and a timescale τ, after which the source has forgotten its earlier state. τ also depends on luminosity and on the emitted wavelength.

**Data.**
- Timescales for 190 quasars in three bands: Zenodo `7624056`, `TotalDat.fits.gz` (19.7 MB). The 2023 paper used version 1, `5842449`; version 2 corrects the rest-frame values.
- The authors' code and input table: `github.com/eggplantbren/QuasarTimeDilation` and `QuasarTimeDilation2` (`Quasar.csv`, 132 kB).
- Larger, shorter sample: 9,258 quasars, `QSO_S82.tar.gz` (25.3 MB) and fitted values `s82drw.tar.gz` (3.3 MB) at `http://faculty.washington.edu/ivezic/macleod/qso_dr7/`.

**Replicate.**
1. *Reproduce.* Put the timescales in 12 bins of rest wavelength and luminosity, give each bin its own constant, fit n.
2. *Stress.* Add intrinsic scatter. Count each quasar once. Keep only τ below 20% of the observing span. Let τ evolve with redshift.
3. *Extend.* Refit the light curves with a free mean. Repeat on the larger sample.

**Numbers to hit.** Table 1, ln Z (natural log of the Bayesian evidence): −366.12 (n = 0), −354.53 (n = 1), −356.52 (n free). 2025 paper: n = 1.14 ± 0.34, scatter 0.288 ± 0.021 dex.

**Why we might differ.** The quoted errors on τ are lopsided, and the paper replaces them with fitted skew-normal curves. Three bands of one quasar are close to one measurement.

**Figure to keep.** Timescale against redshift for all 190 quasars, corrected for luminosity and colour, with the n = 0 and n = 1 lines.

**Watch out for.** Stone et al. (2022, arXiv:2201.02762) call τ more reliable when it is below 20% of the span; 27 of the 190 pass in every band. Within one band, redshift and rest wavelength are the same variable. Three rows of the paper's Table 2 print a luminosity range that overlaps the others; follow the code.

**Builds on.** D7 (time dilation in supernovae), I3 (quasars across cosmic time), I2 (light echoes in quasars), I17 (the same Stripe 82 light curves).

<a id="r42"></a>
### R42. Is the fine-structure constant different across the sky? ★☆☆

**The paper.** Webb et al. 2011 (PRL 107, 191101; arXiv:1008.3907), with the full data in King et al. 2012 (MNRAS 422, 3370; arXiv:1202.4758). **Claim:** 293 gas clouds in front of quasars show the fine-structure constant α slightly larger towards one side of the sky and smaller towards the other, by about 1 part in 100,000, at 4σ. If true, a constant of nature varies from place to place.

**The argument.** Whitmore & Murphy (2015, arXiv:1409.4467) find that both spectrographs had distorted wavelength scales, large enough to explain the VLT half and part of the Keck half. Dumont & Webb (2017, arXiv:1701.03176) reply that simple distortion models add errors of their own. Murphy et al. (2022, arXiv:2112.05819) combine 29 measurements with small distortions: −0.51 ± 0.48 (statistical) ± 0.42 (systematic) ppm. The 27 older ones are about 4σ from the dipole, or 2.5σ without the most precise one. Webb et al. (2025, arXiv:2401.00888) warn that assumed magnesium isotopes can shift α. The dipole is much weakened; Webb and colleagues still search for variations in α.

**Background.** α sets the strength of electromagnetism and so the spacing of spectral lines. Each line responds by a different, calculable amount. A change in α therefore shifts lines relative to one another, while redshift moves them all together.

**Data.**
- All 295 measurements: VizieR `J/MNRAS/422/3370/tablea1` (36 kB; position, redshift, Δα/α, error, sample flag, outlier flag). If Strasbourg is down, use `vizier.cfa.harvard.edu`.
- Newer measurements: Table 1 of Martins (2017, arXiv:1709.02923) and the 2022 paper.

**Replicate.**
1. *Reproduce.* Drop the two outliers, add the extra random errors, fit Δα/α = A cos Θ + m.
2. *Stress.* Fit each telescope alone. Shuffle positions to get the significance. Add a separate offset, or a trend with redshift, for each telescope and refit.
3. *Extend.* Predict the dipole's value for each newer measurement and compare, including ALMA's limit of 0.55 ppm (3σ) for one lensed quasar (Muller et al. 2025, arXiv:2512.14441).

**Numbers to hit.** King et al., combined fit: A = 0.97 (+0.22/−0.20) × 10⁻⁵, RA 17.3 ± 1.0 h, Dec −61 ± 10°, m = (−0.178 ± 0.084) × 10⁻⁵, χ² = 280.6, 4.06σ. VLT alone 2.19σ, Keck alone 0.5σ.

**Why we might differ.** The fit needs an extra random error added in quadrature: 0.905 × 10⁻⁵ for VLT, 1.630 × 10⁻⁵ for Keck's "high-contrast" clouds, none for the rest.

**Figure to keep.** A sky map of the 293 clouds coloured by Δα/α, with the dipole axis and the newer, sharper points on top.

**Watch out for.** Papers switch between 10⁻⁵ and ppm (1 ppm = 0.1 × 10⁻⁵). A different extra error, 1.743, belongs to King et al.'s plain average. The 2022 quasar lies 78° from the axis and tests the dipole only weakly.

**Builds on.** O6 (another claimed dipole), H4 (dipole fits on the sky), N7 (a scorecard of many published tests).

<a id="r43"></a>
### R43. Can quasars measure the expansion of the universe? ★★☆

**The paper.** Risaliti & Lusso 2019 (Nature Astronomy 3, 272; arXiv:1811.02590), with the public sample of Lusso et al. 2020 (A&A 642, A150; arXiv:2008.08586). **Claim:** the ratio of X-ray to ultraviolet light gives a quasar's distance, and beyond z = 1.4 those distances depart from standard cosmology by about 4σ. Supernovae reach only z ≈ 2; quasars would reach z ≈ 7.

**The argument.** Khadka & Ratra (2021, arXiv:2012.09291; 2022, arXiv:2107.07600) find that the relation itself changes with redshift and with the assumed cosmology, so the quasars are usable only to z ≈ 1.5–1.7. They trace much of the problem to one subsample. Petrosian, Singal & Mutchnick (2022, arXiv:2205.07981) call the method circular. The original team defends the method. It argues that the inconsistencies can come from the cosmological model assumed in the analysis (Lusso, Risaliti & Nardini 2025, arXiv:2504.02040), and it finds no evolution in a cleaner sample of about 2,000 quasars (Risaliti, Lusso & Nardini 2026, arXiv:2606.07730). Favale et al. (2026 preprint, arXiv:2612.07714) find evolution at 6–7σ in the 2020 sample and, once it is corrected, agreement with the standard model. Whether the relation evolves is still disputed.

**Background.** A quasar's ultraviolet light comes from the disc around its black hole, its X-rays from hot gas above the disc. The two luminosities follow log L_X = γ log L_UV + β with γ ≈ 0.6. Because γ is not 1, the two observed fluxes together fix a distance.

**Data.**
- VizieR `J/A+A/642/A150/table3` (407 kB, 2,421 quasars: redshift, both fluxes with errors, survey group, published distance modulus). If Strasbourg is down, use `vizier.cfa.harvard.edu`.
- Pantheon+ supernovae, as in D1.

**Replicate.**
1. *Reproduce.* Fit γ in narrow redshift bins, anchor to supernovae, draw the Hubble diagram, fit Ωm below z = 1.4 and the departure above.
2. *Stress.* Drop one survey group at a time. Let β drift with redshift. Give the method fake quasars with no distance information and see what cosmology it returns.
3. *Extend.* Use Pantheon+ in place of the older supernovae and compare with DESI (D5).

**Numbers to hit.** 2019: γ = 0.633 ± 0.002, scatter 0.24 dex, Ωm = 0.31 ± 0.05 for z < 1.4. 2020: mean γ in bins 0.59 ± 0.06; more than 3σ from standard cosmology when dark energy may vary (cosmology section).

**Why we might differ.** The 2019 table of 1,598 quasars was available only on request. We start from the larger 2020 sample, cleaned with different cuts.

**Figure to keep.** Quasars and supernovae on one Hubble diagram, beside the same plot with β allowed to drift.

**Watch out for.** The catalogue labels the fluxes "mW/m2"; they are log₁₀ of erg/s/cm²/Hz. Distances have an arbitrary zero point. The 2019 paper fits a third-order polynomial, the 2020 paper a fifth-order one. Below z = 0.7 many ultraviolet fluxes are extrapolated.

**Builds on.** D1 (supernova Hubble diagram), D5 (evolving dark energy), I3 (quasar luminosities), D8 (cosmic chronometers, a calibration without supernovae).

<a id="r44"></a>
### R44. How strange is the microwave sky on its largest scales? ★★☆

**The paper.** Jones, Copi, Starkman & Akrami (preprint, v3 March 2026; arXiv:2310.12859). **Claim:** four known oddities of the cosmic microwave background (CMB), taken together, have a probability of at most 3 × 10⁻⁸ in the standard model, in three of Planck's four cleaned maps. If so, the universe is not statistically the same in every direction.

**The argument.** Single anomalies have been known since WMAP (Eriksen et al. 2004, arXiv:astro-ph/0307507). Bennett et al. (2011, arXiv:1001.4758) argue that they were chosen after looking at the sky, which weakens them. Planck (2018 results VII, arXiv:1906.02552) confirms them in temperature and finds no clear counterpart in polarisation. Herold et al. (2025, arXiv:2509.03720) mask only 1% of the sky and see two of five common anomalies fall from about 3σ to 2σ. Jones et al. accept that some selection penalty is due and argue that other, uncorrelated anomalies outweigh it. Guth & Namjoo (2026 preprint, arXiv:2602.10178) disagree: they say that two of the four tests do not measure isotropy, and that picking the best four out of about 16 tests would lower the result to 3σ. The question is open.

**Background.** The CMB is light from 380,000 years after the Big Bang. The standard model predicts random spots with the same statistics everywhere. The four oddities are: almost no correlation at angles above 60° (S₁/₂), more power in odd than even multipoles (patterns of one angular size; R^TT), a smooth northern sky (σ²₁₆), and alignment of the two largest patterns, the quadrupole and octopole (S_QO).

**Data.**
- Planck 2018 maps and common mask: `irsa.ipac.caltech.edu/data/Planck/release_3/`. The SMICA half-mission files used in D3 are enough to begin. Other methods cost 1.6–2.0 GB each, or 0.6 GB per half-mission file.
- Independent check: WMAP's `wmap_ilc_9yr_v5.fits` (25 MB) at `lambda.gsfc.nasa.gov`.

**Replicate.**
1. *Reproduce.* Measure the four statistics on SMICA and on simulated skies. Simulate only the lowest multipoles, and compute the masked statistics only for skies that pass the full-sky ones.
2. *Stress.* Change the mask. Build the list of anomalies in Muir et al. (2018, arXiv:1806.02354) and ask how often a random sky has its best four this extreme.
3. *Extend.* Repeat on WMAP and on E-mode polarisation.

**Numbers to hit.** Table I, SMICA: S₁/₂ = 1257 µK⁴ (p = 0.14%), R^TT = 0.7906 (3.0%), σ²₁₆ = 631.0 µK² (0.39%), S_QO = 0.8048 (0.092%). Table III, joint: below 1 × 10⁻⁸ (NILC), 1 × 10⁻⁸ (SMICA), 3 × 10⁻⁸ (Commander), 18 × 10⁻⁸ (SEVEM).

**Why we might differ.** The authors used 10⁸ skies. With fewer, we test each p-value, each pair and the trend, and extrapolate the rest.

**Figure to keep.** A cloud of simulated skies in two of the statistics, with the real sky as one marked point.

**Watch out for.** S₁/₂ and σ²₁₆ are correlated. σ²₁₆ uses the ecliptic north. A joint tail of 10⁻⁸ differs from the fraction of skies that odd: four independent p-values multiply to 10⁻⁸ or less in 1.2 × 10⁻⁵ of cases. Versions of the preprint differ in their numbers.

**Builds on.** D3 (Planck maps and power spectrum), D10 (the Cold Spot), O6 (the cosmic dipole), P1 (inflation).

<a id="r45"></a>
### R45. Are there traces of an earlier universe in the microwave sky? ★★☆

**The paper.** An, Meissner, Nurowski & Penrose 2020 (MNRAS 495, 3403; arXiv:1808.01740), after Gurzadyan & Penrose (2010 preprint, arXiv:1011.3706). **Claim:** Planck's map contains "Hawking points", small spots hotter in the middle than chance allows, at better than 99.98% confidence. Penrose's cyclic cosmology predicts them where black holes of a previous aeon (a whole cosmic history before ours) evaporated.

**The argument.** Three groups answered the 2010 claim of concentric quiet rings within weeks: Wehus & Eriksen (arXiv:1012.1268), Moss, Scott & Zibin (arXiv:1012.1305) and Hajian (arXiv:1012.1656) find such rings in standard simulations too. Jow & Scott (2020, arXiv:1909.09672) reproduce the excess, then let every simulated sky also choose its best ring size, and the confidence falls to 87%. Bodnia et al. (2024, arXiv:2208.06021) trace apparent quiet rings to a few unusual pixels and find no significant Hawking points. Meissner & Penrose (2025 preprint, arXiv:2503.24263) maintain the claim. There is no accepted detection.

**Background.** The cosmic microwave background (CMB) has random warm and cool spots, so some spots always have a hot centre. Searching many positions and ring sizes makes a rare-looking spot likely somewhere. This is the look-elsewhere effect. The cure is to give simulated skies the same freedom.

**Data.**
- Planck SMICA map and common mask, as in D3.
- Cleaned 70 GHz map, closest to the original: `COM_CMB_IQU-070-fgsub-sevem_1024_R3.00_full.fits` (252 MB) at `irsa.ipac.caltech.edu`.
- For the 2010 rings: `wmap_da_imap_r9_7yr_W1_v4.fits` to `W4` (25 MB each) at `lambda.gsfc.nasa.gov`.

**Replicate.**
1. *Reproduce.* Fit the temperature slope across an annulus around every centre, combine all slopes into the tail statistic A⁻ (Jow & Scott, equation 3), compare with 1,000 simulated skies.
2. *Stress.* Let each simulation choose its best annulus. Remove the two strongest points. Change map and mask.
3. *Extend.* Repeat the 2010 ring search with white noise and with proper CMB simulations.

**Numbers to hit.** An et al., Table I: 1 and 2 of 10,000 simulations exceed the real sky for annuli starting at 0.01 rad, 0.02 and 0.03 rad wide. Jow & Scott: 0 of 1,000 for one size, 13% after the search over 52 sizes.

**Why we might differ.** We have to choose some details of map, mask and simulation ourselves. Jow & Scott centred annuli on a coarser grid.

**Figure to keep.** The distribution of A⁻ in simulated skies, for one ring size and for the best of all sizes, with the real sky marked on both.

**Watch out for.** Table II gives angles as colatitude and longitude in radians. Its slopes are in kelvin per radian, although the heading says T_CMB/rad. Jow & Scott's 52 sizes come out if the inner radii include 0.005 rad instead of 0.05 (our count). White-noise simulations make ordinary CMB structure look significant.

**Builds on.** D3 (Planck maps), D10 (the Cold Spot and simulated skies), P1 (inflation, the standard alternative).

<a id="r46"></a>
### R46. Is the universe smoother than it should be? ★★★

**The paper.** Amon et al. 2022 (PRD 105, 023514; arXiv:2105.13543) and Secco, Samuroff et al. 2022 (PRD 105, 023515; arXiv:2105.13544), the Dark Energy Survey (DES) Year 3 results. **Claim:** S8 = 0.759 (+0.025/−0.023), 2.3σ below the value expected from Planck. KiDS-1000 found the same 0.759 (Asgari et al. 2021, arXiv:2007.15633). Such low values are called the "S8 tension", a possible flaw in the standard model.

**The argument.** KiDS-Legacy (Wright et al. 2025, arXiv:2503.19441) now gives 0.815 (+0.016/−0.021), 0.73σ from Planck, and credits mainly better galaxy distances. DES Year 6 (2026, arXiv:2602.10065) stays lower: 0.798 or 0.783, depending on the model for galaxy alignments, and 2.0–2.3σ below the CMB in S8 alone. The newest values overlap within their errors. What remains of the tension is about 2σ, in DES.

**Background.** Matter in front of distant galaxies bends their light and aligns their shapes by about 1%. This is cosmic shear. S8 = σ8 √(Ωm/0.3) combines the clumpiness of matter (σ8) with its amount (Ωm). Galaxies also align with their neighbours, and gas blown out of galaxies smooths matter on small scales. Both can mimic or hide shear.

**Data.** All in `github.com/cosmosis-developers/cosmosis-standard-library`, folder `likelihood/`:
- DES Y3 in `des-y3/` (`2pt_NG_final_2ptunblind_02_26_21_wnz_maglim_covupdate.fits`, 28.3 MB: shear correlations, redshift distributions, covariance).
- `des-y3_and_kids-1000/` (1.9 MB), `KiDS-Legacy/` (158 kB), `des-y6/3x2pt/` (23.0 MB), `hsc_cosmic_shear/hsc_y3_real.fits` (0.45 MB).
- The official DES Y3 chain: `chain_1x2pt_lcdm_SR_maglim.txt` (8.8 MB) in `desdr-server.ncsa.illinois.edu/despublic/y3a2_files/chains/`.

**Replicate.**
1. *Reproduce.* Write our own likelihood with CAMB: shear correlations, scale cuts, calibration and redshift errors, alignments. Check its χ² point by point against the official chain (column `2PT_CHI2`; the column `like` also contains the shear ratios), then sample.
2. *Stress.* Change the alignment model, the scale cuts, the gas model and the mean redshifts, one at a time.
3. *Extend.* Run the same code on KiDS-Legacy and DES Y6.

**Numbers to hit.** Amon et al., results table: 0.759, best-fit χ² = 237.7; 0.772 (+0.018/−0.017) with optimised scale cuts; 0.788 (+0.017/−0.016) with those cuts, the simpler alignment model NLA and fixed neutrino mass. Planck in the same table: 0.827 (+0.019/−0.017).

**Why we might differ.** All these DES fits also use shear ratios, the small-scale lensing around foreground galaxies. Without them the headline becomes 0.758 (+0.035/−0.028) (same table, "SOMPZ+WZ only"). The headline also uses a five-parameter alignment model (TATT); NLA is simpler to start with.

**Figure to keep.** S8 from every survey by publication year, with Planck's band and our own points beside the published ones.

**Watch out for.** Mean, best fit and peak of S8 can differ by about 0.01. Priors and volume effects pull the mean. KiDS uses COSEBIs, which are weighted integrals of the same correlations. DES and KiDS define their scale cuts differently.

**Builds on.** D11 (S8 from cluster counts), D3 (our CMB fit), P3 (Planck likelihoods), J5 (lensing by one galaxy).

---

<a id="g8"></a>
## The Milky Way

<a id="r47"></a>
### R47. How did we learn that the Sun is not at the centre? ★☆☆

**The paper.** Shapley 1918 (ApJ 48, 154), with the distance method in his companion paper (ApJ 48, 89). **Claim:** the globular clusters are arranged around a point in Sagittarius, far from the Sun. He gives 13,000 parsecs as a provisional distance and 15,800 as the cluster average. This moved the Sun out of the middle of the Galaxy.

**The argument.** Nobody disputes the direction or the idea. The distance was about 1.6–1.9 times too large: GRAVITY (2022, arXiv:2112.07478) finds 8,277 ± 9 pc (statistical error) from stars orbiting the central black hole. De Grijs & Bono (2016, arXiv:1610.02457) collect 273 estimates made since 1918. Even with modern cluster distances, other ways of centring the cluster system give 7.4 ± 0.2 ± 0.2 and 7.3 ± 0.5 kpc (Francis & Anderson 2014, arXiv:1309.2629; Nikiforov & Agladze 2017, arXiv:1712.10257). One proposed reason is that dust hides clusters on the far side (Nikiforov & Smirnova 2013, arXiv:1311.1021).

**Background.** Globular clusters are old balls of stars that orbit the whole Galaxy, so the middle of their swarm marks its centre. Shapley used pulsating stars in some clusters as distance markers and extended the scale to the rest by brightness and apparent size. A parsec (pc) is 3.26 light-years.

**Data.**
- Scans: `articles.adsabs.harvard.edu/pdf/1918ApJ....48..154S` (1.7 MB) and `articles.adsabs.harvard.edu/pdf/1918ApJ....48...89S` (2.0 MB). Retry on error 502. Tables V (28 clusters) and VIII (41) of the first paper are printed sideways and have to be typed in by hand.
- Modern distances: Baumgardt & Vasiliev (2021, arXiv:2105.09526), `combined_table.txt` (49 kB) at `people.smp.uq.edu.au/HolgerBaumgardt/globular/`. Reddening: Harris's `mwgc.dat` at `physics.mcmaster.ca/~harris/`.

**Replicate.**
1. *Reproduce.* Type the 69 rows, redraw his plan of the Galaxy, take his average.
2. *Stress.* Try mean, median and peak. Drop his cut at 15,000 pc from the plane. Plot Shapley's distance over the modern one against dust reddening, separately for clusters measured by brightness and by size.
3. *Extend.* Repeat his averaging with modern distances and compare with 8,277 pc. If it falls short, hide clusters behind a simple dust model and test whether that explains the gap.

**Numbers to hit.** Page 176: 13,000 pc; 15.8 kpc from 60 clusters; centre at RA 17h 30m, Dec −30° (1900). NGC 7006 at 67,000 pc is the farthest.

**Why we might differ.** Errors in typing. His choice of 60 clusters has to be inferred from the cut.

**Figure to keep.** The Galaxy from above with every cluster drawn twice, an arrow from Shapley's position to the modern one, and the Sun and the true centre marked.

**Watch out for.** Distances are in units of 100 pc. Positions are for 1900. Galactic longitude uses an old zero point and a pole from Gould's catalogue, so his centre lies at 325°. He did consider absorption by dust and judged it unimportant for most of his distances. Scale and dust errors are mixed.

**Builds on.** H1 (distance from the star S2), B4 (Cepheid distances), B6 (globular clusters), I13 (ω Centauri).

<a id="r48"></a>
### R48. What are the giant bubbles above and below the Milky Way's centre? ★★☆

**The paper.** Su, Slatyer & Finkbeiner 2010 (ApJ 724, 1044; arXiv:1005.5480). **Claim:** two gamma-ray bubbles reach 50° above and below the Galactic Centre, with a spectrum near E⁻² and a power of 4 × 10³⁷ erg/s. They suggest a past outburst of the central black hole or a burst of star formation.

**The argument.** The bubbles are accepted. The Fermi team confirmed them with more data (Ackermann et al. 2014, arXiv:1407.7905), and eROSITA found larger X-ray bubbles around them (Predehl et al. 2020, arXiv:2012.05840). Their cause is open. A new dispute depends on their shape. Totani (2025, arXiv:2507.07209) reports a halo of 20 GeV gamma rays and argues that dark matter could explain it. Two 2026 preprints link it to the bubbles instead (Cholis, Hu & Zhong, arXiv:2610.10695; Foster et al., arXiv:2612.15648). Another finds that the halo's strength depends strongly on the foreground model (Abazajian, Li & Macias, arXiv:2610.23713).

**Background.** Most gamma rays from the Galaxy come from cosmic rays hitting gas and starlight. Their spectrum falls more steeply with energy than that of the bubbles, so the bubbles stand out at high energy once the Galaxy's glow is subtracted. The glow is modelled with templates: maps of fixed shape and adjustable brightness.

**Data.**
- Seven years of photons binned by energy and position: Zenodo `48785`, `7years_zmax105_4bpd.fits` (110.7 MB). Counts only, without exposure.
- Counts and exposure at 2–20 GeV: the NPTFit set of R49 (8.6 MB).
- Dust map: `lambda_sfd_ebv.fits` (25 MB) at `lambda.gsfc.nasa.gov`.
- Templates of Cholis et al. 2026: Zenodo `23199004` (26.6 MB).

**Replicate.**
1. *Reproduce.* Subtract dust and a disc, see the bubbles, fit their brightness in each energy band.
2. *Stress.* Change mask, dust map, disc and the Loop I template. Fit north and south separately. Slide the bubble template along the plane as a false-alarm test.
3. *Extend.* Look for the cutoff near 110 GeV. Test the 20 GeV halo with old and new bubble templates.

**Numbers to hit.** 2010: 50° high, about 40° wide, 4.0 × 10³⁷ erg/s at 1–100 GeV. 2014 abstract: 55°, 4.4 (+2.4/−0.9) × 10³⁷ erg/s (0.1–500 GeV, more than 10° from the plane), index 1.9 ± 0.2, cutoff 110 ± 50 GeV, edge 3.4 (+3.7/−2.6)° wide.

**Why we might differ.** The 2010 paper had 1.6 years of data and an early calibration. Power needs the exposure, which we must compute or borrow.

**Figure to keep.** The whole sky above 10 GeV after subtraction, with the two bubbles and the Galactic plane.

**Watch out for.** The Zenodo page speaks of 447 million photons, the file header of 223 million: add up the pixels before using absolute fluxes. Pixel size changes with energy and is not always a power of 2. Front and back events have different blur. Loop I, a nearby shell, overlaps the northern bubble. A template drawn by eye from the same data overstates its own significance.

**Builds on.** H5 (the Milky Way across the spectrum), C6 (Fermi's burst monitor), D3 (sky maps and masks).

<a id="r49"></a>
### R49. Dark matter or dim pulsars at the Galactic Centre? ★★★

**The paper.** Daylan et al. 2016 (Physics of the Dark Universe 12, 1; arXiv:1402.6703) against Lee et al. 2016 (PRL 116, 051103; arXiv:1506.05124). **Claim:** Daylan et al. find a round glow of GeV gamma rays around the Galactic Centre that fits dark matter particles of 36–51 GeV. Lee et al. find that the same glow is grainy, as expected from hundreds of faint sources such as pulsars.

**The argument.** Leane & Slatyer (2019, arXiv:1904.08430) add a fake dark matter signal and see the method credit it to point sources. Buschmann et al. (2020, arXiv:2002.12373) recover such a signal with a better diffuse model and still find a partial preference for sources. List et al. (2026, arXiv:2507.17804) use photon energies and find that sources must number more than 35,000 (90%) or the glow is truly smooth; background errors could lower that tenfold. Papers also disagree on its shape: Macias et al. (2018, arXiv:1611.06644) favour the stellar bulge, Zhong & Cholis (2024, arXiv:2401.02481) a sphere over all but one bulge map. Anwar et al. (2026 preprint, arXiv:2611.36862) find the excess with all 25 diffuse models they try, but which shape wins depends on the model. The excess is accepted, its origin is open.

**Background.** Dark matter particles that annihilate would shine as density squared, smoothly. Unresolved pulsars would give the same average glow with more clumping: some pixels get too many photons, others too few. A non-Poissonian template fit measures that clumping.

**Data.**
- NPTFit set: 2–20 GeV counts, exposure, mask and templates (8.6 MB), `web.archive.org/web/20240721044457id_/https://dspace.mit.edu/bitstream/handle/1721.1/105492/fermi_data.tar.gz;sequence=4`. This is an archive copy; save a checksum.
- The better diffuse model: `github.com/nickrodd/FermiDiffuse-ModelO` (two 1.6 MB files).
- Optional: 80 diffuse models, Zenodo `6423495` (2.0 GB).

**Replicate.**
1. *Reproduce.* Fit templates with ordinary Poisson statistics, then write the non-Poissonian likelihood and compare models by Bayes factor (how much better one model predicts the data).
2. *Stress.* Change diffuse model and mask. Split north and south. Inject a known smooth signal and see whether the fit returns it.
3. *Extend.* Plot the point-source fraction for every diffuse model. Compare bulge and spherical templates.

**Numbers to hit.** Daylan: inner slope γ of the dark matter density = 1.18 and 1.17, TS (twice the gain in log-likelihood) ≈ 1,100 and ≈ 300 in the two regions. Lee: sources supply 8.7 (+0.9/−0.8)% of the light within 10°, smooth dark matter below 0.44% (95%); Bayes factor about 10⁶, or 10² with known sources masked.

**Why we might differ.** Energy range, years of data and source mask differ from both papers. Bayes factors depend on the priors.

**Figure to keep.** The point-source fraction for each diffuse model, with the injection test beside it.

**Watch out for.** The older diffuse model p6v11 fits far worse than newer ones. The NPTFit and Model O templates are already multiplied by exposure; divide it out again for a point-source template. Ignoring the telescope's blur miscounts faint sources. Model O is valid only for |b| > 2° and r < 25°.

**Builds on.** R48 (bubbles), P4 (WIMP freeze-out), K5 (the halo's density), C2 (pulsars), C6 (Fermi data).

---

<a id="g9"></a>
## Planets

<a id="r50"></a>
### R50. How common are Earths around Sun-like stars? ★★☆

**The paper.** Petigura, Howard & Marcy 2013 (PNAS 110, 19273; arXiv:1311.6806). **Claim:** 5.7 (+1.7/−2.2)% of Sun-like stars have a planet of 1–2 R⊕ with a period of 200–400 days. Foreman-Mackey, Hogg & Morton 2014 (ApJ 795, 64; arXiv:1406.3020) used the same planets and got a third of that.

**The argument.** Foreman-Mackey et al. trace the gap to two choices: how the count is extrapolated to one-year orbits, and whether errors in planet radius are included. The value is still open. Hsu et al. (2019, arXiv:1902.01417) give only an upper limit: 0.27 planets per star (84% confidence) for 0.75–1.5 R⊕ and 237–500 d. Bryson et al. (2021, arXiv:2010.14812) find 0.37 (+0.48/−0.21) to 0.60 (+0.90/−0.36) rocky planets per star in the habitable zone. Bergsten et al. (2026, arXiv:2601.16031) show that unseen companion stars hide planets; correcting for them multiplies the rate by 1.18–1.46.

**Background.** Kepler watched about 150,000 stars for planets crossing in front of them. It misses most small planets on long orbits, so each detection is divided by the chance of finding it: the chance that the orbit is lined up with us, times the chance that the software sees the dip (completeness). Petigura et al. detected no 1–2 R⊕ planet at 200–400 d, so their value is extrapolated from shorter periods.

**Data.**
- Planets: `table_ekoi836.tex` (109 kB) in `github.com/dfm/exopop/tree/main/data`. Of 836 candidates, the 603 marked `P` are the planets used.
- Completeness: `completeness.h5` (26 kB), same folder. 24 period bins (6.25–400 d) by 48 radius bins (0.5–32 R⊕), with an empty border row on every side.
- Extension, Kepler's final catalogue (DR25) with Gaia-based radii: `completenessContours/out_sc0_GK_baseline.fits.gz` (80 MB) and `GKbaseline/koiCatalogs/dr25_GK_PCs.csv` (0.65 MB) in `github.com/stevepur/DR25-occurrence-public`. Fetch single files; the repository is about 5 GB.

**Replicate.**
1. *Reproduce.* Weight each planet by the inverse of its detection chance, divide by the 42,557 stars searched, extend the cumulative count along ln(period), and recover 5.7%. Then fit a binned rate with a Poisson likelihood and a smoothing (Gaussian-process) prior, include radius errors, and recover 0.019.
2. *Stress.* Ignore radius errors. Change the extrapolation rule and the bin edges. Test each method on fake catalogues with a known answer.
3. *Extend.* Repeat with DR25 and its reliability weights, then apply the companion-star factor.

**Numbers to hit.** Petigura: 5.7 (+1.7/−2.2)% (abstract). Foreman-Mackey (Results): rate at Earth's size and period 0.019 (+0.019/−0.010) per star per ln(period) per ln(radius), against 0.119 (+0.046/−0.035) for Petigura in the same units; 0.019 (+0.010/−0.008) planets per star in the 200–400 d box, against 0.057. Rate without radius errors (Comparison section): 0.040 (+0.031/−0.019).

**Why we might differ.** The planets are the same, so differences come from the smoothing, the bins and the sampling of radius errors.

**Figure to keep.** Every published rate at Earth and ours on one axis, in the same units.

**Watch out for.** Percent of stars, planets per star, and rate per ln(period) per ln(radius) are different quantities: the two papers differ by a factor of 6 in the last and 3 in the box. Petigura's often-quoted 22% is for a wider zone, 0.25–4 times Earth's sunlight. In `completeness.h5`, `ln_detect_eff` already includes the line-up chance; `ln_completeness` does not. Empty cells hold −infinity. Divide radius samples by the prior used to draw them. The `exopop` code is Python 2.

**Builds on.** A1 (transits), A2 (the planet population and its detection bias).

<a id="r51"></a>
### R51. Why did two planets next door vanish? ★★☆

**The paper.** Two discoveries. Dumusque et al. 2012 (Nature 491, 207; doi:10.1038/nature11572). **Claim:** an Earth-mass planet circles Alpha Centauri B every 3.236 days and moves the star by 0.51 m/s. Ribas et al. 2018 (Nature 563, 365; arXiv:1811.05955). **Claim:** a planet of at least 3.2 M⊕ circles Barnard's star every 233 days. Later papers explain both without a planet, and report four smaller planets around Barnard's star.

**The argument.** *Alpha Centauri B.* Hatzes (2013, arXiv:1305.4960) finds that the detection depends on how stellar activity is removed. Rajpaul, Aigrain & Roberts (2016, arXiv:1510.05598) make planet-free data at the real observing times, run the original model, and find the same planet. *Barnard's star.* Lubin et al. (2021, arXiv:2105.07005) find the signal in only one 1,000-day stretch and call it an alias of the star's rotation. Artigau et al. (2022, arXiv:2207.13524) and González Hernández et al. (2024, arXiv:2410.00569) do not see it in newer data; the latter report a planet at 3.15 d and three candidates. Basant et al. (2025, arXiv:2503.08095) confirm all four. We found no refutation up to December 2026.

**Background.** A planet pulls its star to and fro, which shifts the star's spectral lines. Starspots shift them too, often by more. Uneven observing dates create false periods, called aliases: a 145-day rotation seen once a year can also appear near 240 days. A Gaussian process is a flexible model for noise that is correlated in time, used here for the spots.

**Data.**
- Alpha Centauri B, 459 velocities with activity indicators: `static-content.springer.com/esm/art%3A10.1038%2Fnature11572/MediaObjects/41586_2012_BFnature11572_MOESM142_ESM.txt` (58 kB). `…MOESM141_ESM.pdf` (5 MB) prints the fitted model.
- The same star, 2004–2018, 18,283 exposures: `exo-restart.com/wp-content/uploads/Stellar_parameters/Ver_02/GJ559B_RVs/GJ559B_HARPS_RVBank_ver02.csv` (10 MB).
- Barnard's star, 771 velocities: `static-content.springer.com/esm/art%3A10.1038%2Fs41586-018-0677-y/MediaObjects/41586_2018_677_MOESM1_ESM.zip` (11 kB).
- Newer: ESPRESSO `J/A+A/690/A79` and HPF `J/AJ/162/61` on VizieR (mirror: `vizier.cfa.harvard.edu`); 112 MAROON-X velocities in `ms.tex`, arXiv source of 2503.08095.

**Replicate.**
1. *Reproduce.* Fit the 23-parameter model and find the 3.236 d peak; then fit planet-free synthetic data and count the ghosts. Find 233 d in the 771 velocities, add a Gaussian process, and watch the significance fall.
2. *Stress.* Make the synthetic noise white, then correlated. Put a 145-day spot signal on the real dates. Inject planets of 0.2–0.5 m/s.
3. *Extend.* Check whether 3.236 d strengthens in later nights, as a planet should. Fit ESPRESSO and MAROON-X separately and together, adding one planet at a time.

**Numbers to hit.** Dumusque: 3.2357 ± 0.0008 d, 0.51 ± 0.04 m/s (Table 1), false-alarm probability 0.02%. Rajpaul, without a planet: 3.2358 ± 0.0002 d, 0.46 ± 0.03 m/s, 0.04%. Ribas: 1.20 ± 0.12 m/s (Table 1); false-alarm probability about 10⁻¹⁵ with white noise, no better than about 10% with a Gaussian process. Lubin (Table 3, HPF data included): BIC 4022.7 for activity only, 4021.4 with the planet added, 4182.4 for the planet only (lower is better, but they accept a more complex model only for a drop above 10). Basant (Tables 2 and 3): 2.340, 3.154, 4.124 and 6.739 d; 0.43, 0.44, 0.45 and 0.22 m/s; ln(evidence) rises from −419.8 to −325.6.

**Why we might differ.** The share of ghosts depends on the spot model. Evidence values depend on prior ranges, so compare differences. RVBank uses another data reduction.

**Figure to keep.** Two velocity curves folded at 3.236 d, side by side: the real data, and synthetic data with no planet in them.

**Watch out for.** The 2012 table is in km/s; use its "realistic" errors. Each season has its own rotation period and harmonics. Ribas et al. show that a free Gaussian process also swallows an injected planet, so lost significance alone proves little. Fit separate zero points for HARPS before and after 2015, ESPRESSO before and after mid-2019, and each MAROON-X run. RVBank marks gaps with −9999999; bin its many exposures per night.

**Builds on.** A3 (radial velocities), B14 (starspots), E1 (REBOUND, to test the four planets' stability).

<a id="r52"></a>
### R52. Signs of life on K2-18 b, or a flat line? ★☆☆

**The paper.** Madhusudhan et al. 2025 (ApJL 983, L40; arXiv:2504.12267). **Claim:** JWST's mid-infrared spectrum of the planet K2-18 b shows dimethyl sulphide (DMS), dimethyl disulphide (DMDS) or both at 3σ, possible signs of life. The replication tests the reply, a research note by Taylor (2025, RNAAS 9, 118; arXiv:2504.15916): a flat line fits the same 29 points.

**The argument.** Welbanks et al. (2025, arXiv:2504.21788) find that the claim vanishes when more molecules are allowed. Luque et al. (2025, arXiv:2505.13407) find insufficient evidence in the near- and mid-infrared combined. A preprint by Hu et al. (2025, arXiv:2507.12622) adds four near-infrared transits, where DMS stays below 3σ. The original group disagrees. Pica-Ciamarra et al. (2025, arXiv:2505.10539) search 661 molecules and find only DMS favoured in every data set, though in the near-infrared this depends on detector offsets. Binet et al. (2026, arXiv:2609.05264) see hints of complex molecules in three of ten planets and argue that the absorption is real. We found no independent confirmation up to December 2026.

**Background.** When a planet crosses its star, its atmosphere filters some starlight. Each gas absorbs at its own wavelengths, where the planet looks slightly larger. The Bayes factor B compares how well two models predict the data and penalises needless freedom.

**Data.**
- Mid-infrared: `osf.io/gmhw3`, files `K2-18b_miri_lrs_jexores.txt` and `K2-18b_miri_lrs_jexopipe.txt` (3 kB, 29 rows each: wavelength, half-width, transit depth, error).
- Near-infrared, 2023: `osf.io/36djh`, the two `_native.txt` files (101 and 340 kB). The `_lowres` files are for plotting only.
- Four later near-infrared transits: `osf.io/hpu8g` (276 kB zip; the combined G395H files also average in the 2023 transit).
- Skip two: Luque et al.'s spectra (Zenodo 15304824) are restricted, and the ten-planet survey (`osf.io/a892w`, 55 MB) holds model fits, no measured spectra.

**Replicate.**
1. *Reproduce.* Fit a flat line to both reductions. Run Taylor's six tests with nested sampling: bumps, dips or both, at free wavelengths or fixed near 7 and 8.8 µm.
2. *Stress.* Change the prior widths. Simulate 1,000 flat spectra with the real errors and count how often a bump looks as good. Inject a DMS-like bump and count the transits needed to see it.
3. *Extend.* Run the same test on the near-infrared spectra, where methane should stand out.

**Numbers to hit.** Madhusudhan: featureless spectrum rejected at 3.4σ (abstract); ln B = 2.85–4.22 for DMS and/or DMDS (Table 2). Taylor (abstract): flat line at reduced χ² = 1.06; best bump model at ln B = 1.21. Binet (Table 2): flat-line χ² = 29.7 and 32.4 for the two 29-point spectra, but 53.2–71.3 for Luque's three 27-point versions. Luque (abstract): about 25 more transits for a 3σ rejection of a flat line.

**Why we might differ.** The flat-line χ² should match exactly. Bayes factors move with the prior widths. The 3σ claim compares one atmosphere model with and without the molecules; Taylor compares bumps with no features.

**Figure to keep.** The real spectrum hidden among 19 simulated flat ones, for the reader to pick out.

**Watch out for.** A flat line that fits does not prove there is no atmosphere. Both files come from one transit, so they are not independent, and other reductions of it do reject a flat line. Converting ln B to σ gives only an upper limit (preprint by Kipping & Benneke 2025, arXiv:2506.05392).

**Builds on.** A1 (transits), A4 (a planet's light as one dot), Q20 (reading a JWST spectrum).

<a id="r53"></a>
### R53. Is Planet Nine's main evidence still there? ★★☆

**The paper.** Batygin & Brown 2016 (AJ 151, 22; arXiv:1601.05438). **Claim:** the six known objects beyond Neptune with orbits larger than 250 au point the same way and share a tilt, with a 0.007% probability of chance. They propose an unseen planet of at least about 10 Earth masses.

**The argument.** Teams that model where their own surveys looked find no need for clustering: Shankman et al. (2017, arXiv:1706.05348), Bernardinelli et al. (2020, arXiv:2003.08901) and Napier et al. (2021, arXiv:2102.05601). Brown & Batygin estimate the bias of the whole catalogue and find clustering at 99.6% confidence and a planet of 6.2 (+2.2/−1.3) M⊕ near 380 au (2021, arXiv:2108.09868). Siraj, Chyba & Tremaine (2025, arXiv:2410.18170) find about 3σ and a different planet, 4.4 ± 1.1 M⊕ near 290 au. With four more objects the same authors now get 1.9σ (2026, arXiv:2604.25990). Two discoveries cause the drop: 2017 OF201 (Cheng et al. 2026, arXiv:2505.15806) and 2023 KQ14 (Chen et al. 2025, arXiv:2508.02162).

**Background.** These objects follow long, stretched orbits and are found near perihelion, the point closest to the Sun. The giant planets slowly turn each orbit at its own rate, so a shared direction should fade unless something maintains it. Surveys cover only some of the sky in some seasons, which can make the discovered orbits look lined up.

**Data.**
- The list as it stood: `Distant.txt` of the Minor Planet Center, archived on 30 December 2015 at `web.archive.org/web/20151230050337id_/http://www.minorplanetcenter.net/iau/MPCORB/Distant.txt` (273 kB). It has 191 objects with a > 50 au and perihelion beyond 30 au, and exactly six with a > 250 au.
- Today's list: the live file (1.9 MB), or `ssd-api.jpl.nasa.gov/sbdb_query.api` with `sb-cdata={"AND":["a|GT|50","q|GT|30"]}` (1,835 objects, with orbit errors).
- 51 long-term stable objects: table in `sirajapjl.tex`, arXiv source of 2410.18170. Asterisks mark Brown & Batygin's 11; the 21 have a > 160 au. The 2026 sample adds 2017 OF201, 2021 RR205, 2023 KQ14 and 2024 FX26.
- Survey simulator: `github.com/OSSOS/SurveySimulator` (Fortran).

**Replicate.**
1. *Reproduce.* From the 2015 list, draw six objects at random 100,000 times. Count how often their perihelion directions, and their orbit poles, are as tightly grouped as the real six.
2. *Stress.* Move the 250 au cut and correct for having chosen it afterwards. Leave out one object at a time. Replace the pool with a simulated survey.
3. *Extend.* Repeat year by year to today, then on the 11, 21 and 25 objects of the 2021, 2025 and 2026 samples.

**Numbers to hit.** Batygin & Brown (Sect. 2): 0.7% for perihelia, 1% for poles, 0.007% for both, about 3.8σ. Napier (abstract): 17–94% consistent with no clustering. Siraj 2026 (Table 1), for 11, 21 and 25 objects: a simple direction test gives 2.5σ, 2.8σ and 1.6σ; their full method gives 2.4σ, 2.7σ and 1.9σ.

**Why we might differ.** With six objects, the definition of "tight" matters. The paper describes its pole measure in one sentence, so try several versions and report all.

**Figure to keep.** The chance of the clustering against year, 2016 to 2026, as each new object arrives.

**Watch out for.** The 250 au cut was chosen after seeing the data. Multiplying two chances assumes they are independent. A 0.007% chance of clustering is not a 99.993% chance of a planet. The year in an object's name is not the year it was announced. JPL's Sun-centred orbit puts 2023 KQ14 at 248 au, below the cut; its discovery paper gives 252 au. Short observing arcs give poor orbits.

**Builds on.** E1 (Minor Planet Center orbits, REBOUND), E2 (drawing orbits).

<a id="r54"></a>
### R54. Was the first interstellar visitor being pushed? ★★☆

**The paper.** Micheli et al. 2018 (Nature 559, 223; doi:10.1038/s41586-018-0254-4). **Claim:** gravity alone cannot explain the path of 1I/ʻOumuamua. It needs a push away from the Sun of (4.92 ± 0.16) × 10⁻⁶ m/s² at 1 au, weakening with distance squared, detected at 30σ. No gas or dust was seen.

**The argument.** A preprint by Spada (2023, arXiv:2304.06964) refits the orbit independently and confirms the push. The cause is open. Bergner & Seligman (2023, arXiv:2303.13698) propose hydrogen escaping from irradiated water ice; Hoang & Loeb (2023, arXiv:2303.13861) argue that the escaping gas would cool the ice too much. Jackson & Desch (2021, arXiv:2103.08788) propose nitrogen ice. The third interstellar visitor, 3I/ATLAS, also needs a push (Spada, Królikowska & Dones 2026, arXiv:2603.00782), but its positions do not reveal how the push changes with distance (Królikowska, Spada & Dones 2026, arXiv:2610.38485).

**Background.** Gas leaving the sunlit side of a comet pushes it like a weak rocket. To measure this, add one term to the equations of motion and fit its size together with the six numbers that describe an orbit. If χ², the total misfit in units of the errors, drops far enough, the push is needed.

**Data.**
- The authors' own fit table: `static-content.springer.com/esm/art%3A10.1038%2Fs41586-018-0254-4/MediaObjects/41586_2018_254_MOESM2_ESM.xlsx` (72 kB). 216 positions with a used/rejected flag, adopted errors, observatory code, and the residuals of both fits (sheets `ab` and `cd`).
- Hubble's place in space at each exposure: Extended Data Table 2 in `www.eso.org/public/archives/releases/sciencepapers/eso1820/eso1820a.pdf` (0.8 MB).
- Observatories: `www.minorplanetcenter.net/iau/lists/ObsCodes.html` (150 kB). Planets: JPL's `de440s.bsp` (33 MB, already used in N7).
- 3I/ATLAS: the Minor Planet Center API, `data.minorplanetcenter.net/api/get-obs` (0.7 MB; a GET request with a JSON body).

**Replicate.**
1. *Reproduce.* Integrate the orbit with the Sun, planets and Moon. Fit it with gravity only, then with a radial push, and compare with the published residuals point by point.
2. *Stress.* Let the push fall as r⁰, r⁻¹, r⁻² and r⁻³. Fit ground positions only. Raise the error floor to 1″. Allow sideways pushes.
3. *Extend.* Fit 3I/ATLAS with the same code, before and after perihelion separately.

**Numbers to hit.** Push (4.92 ± 0.16) × 10⁻⁶ m/s² (main text); Spada gets 4.90 ± 0.15. Table 1: χ² = 1031 with gravity only; 99, 80, 81 and 98 with a push falling as r⁰ to r⁻³. Methods: 7.1σ from the ground alone, 7.0σ with a 1″ floor. For 3I (Spada et al. 2026, Table 3, model ng1: r⁻² push with sideways terms also fitted, data to 19 February 2026), radial term in 10⁻⁸ au/d²: 4.94 ± 0.07 for all data, 9.3 ± 1.2 before and 8.8 ± 1.0 after perihelion.

**Why we might differ.** The spreadsheet flags 209 positions as used and one appears twice; the text counts 207. The paper also assumes a 1 s timing error that the spreadsheet's error columns leave out, so χ² from those columns alone exceeds Table 1. For 3I, the brightest point of the coma may not be the nucleus.

**Figure to keep.** Measured minus predicted position against date, on one scale: gravity only above (up to 22″ off), with the push below.

**Watch out for.** 4.92 × 10⁻⁶ m/s² is 2.46 × 10⁻⁷ au/d². JPL's catalogue value, 2.79 × 10⁻⁷ au/d², is the paper's own Solution 7c with another distance law, so it is no independent check. Convert UTC to TDB and include light travel time. The residuals in right ascension already contain cos(declination).

**Builds on.** E2 (ʻOumuamua's path), N1 (orbit integration from JPL ephemerides), N7 (fitting lunar ranging data), Q6 (3I/ATLAS in images).

<a id="r55"></a>
### R55. Can you weigh seven planets with a stopwatch? ★★★

**The paper.** Agol et al. 2021 (PSJ 2, 1; arXiv:2010.01074). **Claim:** small shifts in the transit times of the seven TRAPPIST-1 planets give all their masses to 3–5%. With the planets' sizes, that fits one rocky composition for all seven, with less iron than Earth.

**The argument.** The method is accepted. The open question is how far to trust the small errors. An earlier fit to 284 times (Grimm et al. 2018, arXiv:1802.01377) gave planet b 1.02 (+0.15/−0.14) M⊕, against 1.38 ± 0.06 here for the same assumed star. JWST times have since drifted from the 2021 forecast, by up to tens of minutes for planet h (Agol et al. 2024, arXiv:2409.11620). That note leaves new masses for later, and we found none up to December 2026. L'Heureux et al. (2026, arXiv:2609.03006) detect the planets' pull on the star and get 1.31 ± 0.29 M⊕ for b, but take the mass ratios from the timing. Jin et al. (2026, arXiv:2604.09268) show for another star, Kepler-9, that many different masses can fit the same transit times.

**Background.** A lone planet transits like a clock. In a packed system the planets tug on each other, and transits come minutes early or late. TRAPPIST-1's planets have periods in near-simple ratios, which builds the shifts up. The pattern gives each planet's mass relative to the star, without measuring any velocity.

**Data.**
- 447 transit times: `raw.githubusercontent.com/ericagol/TRAPPIST1_Spitzer/master/data/times_obs_and_posterior.txt` (31 kB: planet, transit number, observed time, error, model time, model error). In the same folder: `sources.txt` (telescope for each row) and `optimum_values.txt` (best fit, five numbers per planet: mass ratio, period, first transit, e cos ω, e sin ω, all valid at BJD − 2,450,000 = 7257.93115525; the last two lines describe the error distribution).
- The 284 older times: tables at the end of `trappist1.tex`, arXiv source of 1802.01377.
- 23 JWST times: printed in the text of `Agol_T1_JWST_timing.tex`, arXiv source of 2409.11620.

**Replicate.**
1. *Reproduce.* Fit a straight line to each planet's times and plot the shifts. Write a fast N-body model in one plane. Start from `optimum_values.txt`, check that it returns their model times, then fit and sample the 35 orbit and mass numbers.
2. *Stress.* Compare Gaussian errors with a Student-t distribution, which tolerates outliers. Use only the 284 older times. Start from many random guesses and look for other solutions.
3. *Extend.* Predict the JWST times from the 2021 data alone. Then add them and see which masses move.

**Numbers to hit.** Table 6, in M⊕: b 1.374 ± 0.069, c 1.308 ± 0.056, d 0.388 ± 0.012, e 0.692 ± 0.022, f 1.039 ± 0.031, g 1.321 ± 0.038, h 0.326 ± 0.020. Outliers beyond 3σ: 15 of 447 (8 early, 7 late), where about 1 is expected. The 2024 note widened its forecast errors by a factor of 3.14.

**Why we might differ.** Timing gives planet-to-star mass ratios, so our masses scale with the adopted star, 0.0898 ± 0.0023 M☉. The treatment of outliers also shifts them.

**Figure to keep.** Seven stacked curves of transit shift against date, with the measured times on the model and the JWST points at the far end.

**Watch out for.** The published orbits use Jacobi coordinates: each planet is measured from the centre of mass of the star and the planets inside it. Times are BJD(TDB) − 2,450,000. The paper steps 0.06 d with its own integrator; with another, halve the step until the times stop changing. In REBOUND, do not combine `safe_mode = 0` with `exact_finish_time = 1`, which corrupts the timing.

**Builds on.** A1 (transits), M4 (a third star shifting eclipse times), E1 (REBOUND), A6 (fitting several planets at once).

---

<a id="reserve"></a>
## The reserve list

Checked in the same way but not written up in full, because they overlap with another project, have a smaller question, or only part of the data is public. Any of them can be promoted.

| Paper | Claim | Public data | Why it waits |
|---|---|---|---|
| Graham et al. 2020 (arXiv:2006.14122) | The merger GW190521 may have set off a flare in a quasar | LIGO sky maps, ZTF light curve (~2 MB) | A good lesson in coincidences: the odds of a common source come out between 1 and 12 to one, called insufficient (Ashton et al. 2020, arXiv:2009.12346), or about 400 to one (Morton et al. 2023, arXiv:2310.16025). First in line for promotion |
| Farrah et al. 2023 (arXiv:2302.07878) | Black holes grow with the universe and act as dark energy | Gaia BH1 and BH2, NGC 3201, merger catalogues (<1 MB) | The counter-tests are easy; part of the original galaxy samples could not be reached |
| Schutz et al. 2018 (arXiv:1711.03103) | No thin disc of dark matter heavier than ~6 M☉/pc² around the Sun | Gaia DR1, DR3 and DR4 (<250 MB) | Close to K5, which weighed the disc further from the plane |
| Chakrabarty et al. 2003 (arXiv:astro-ph/0307029) | Neutron stars in X-ray binaries stop short of ~760 spins per second | 29 spins in `arxiv.org/e-print/1705.07669` | Three numbers and one formula; a short companion to R10 |
| Posti et al. 2018 (arXiv:1804.04663) | One law links the spin and mass of disc galaxies, j ∝ M^0.55 | SPARC, already in D4 | Undisputed; a warm-up for R15–R20 |
| Oman et al. 2015 (arXiv:1504.01437) | Equally fast dwarf galaxies differ up to fourfold inside | SPARC, LITTLE THINGS (<1 MB) | Overlaps D4 and J1, and the simulated curves exist only as figures |
| Zehavi et al. 2011 (arXiv:1005.2413) | Red and bright galaxies crowd together more | SDSS sample from D2, DESI DR1 (340 MB) | Better as an extension of D2 |
| Hansen et al. 2025 (arXiv:2411.15307) | The microwave sky is colder around nearby spiral galaxies, 5.7σ | 2MASS Redshift Survey (2.4 MB), D3's maps | Addison (2024, arXiv:2403.10490) finds the sample behind the original claim consistent with zero at 1.7σ or less. A companion to R44 |
| Skumanich 1972 (ApJ 171, 565) | Stars spin down as the square root of age | The paper's figure, cluster rotation periods (~5 MB) | Belongs with B14 |
| Salpeter 1955 (ApJ 121, 161) | The number of stars falls with mass as M^−2.35 | His Table 2, the 20 pc census (VizieR `J/ApJS/271/55`) | A single-afternoon classic; pairs well with B1 |
| Greaves et al. 2021 (arXiv:2009.06593) | Phosphine in the clouds of Venus | JCMT spectra from the CADC archive (~20 MB) | The published spectra come with the disputed baseline already removed, and the raw ALMA data run to ~100 GB |

Considered and dropped: the missing red supergiant progenitors (Smartt 2015 against Davies & Beasor), because L2 already replicates that dispute.

<a id="status"></a>
## Status

None of the 55 has been started yet. Each finished one gets a row here.

| Project | Folder | Verdict |
|---|---|---|
| none yet | | |
