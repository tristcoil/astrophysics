# C4 — GW170817: one merger, two messengers

**On 17 August 2017 LIGO and Virgo recorded two neutron stars spiralling together for 100 seconds.
1.7 seconds after the merger, Fermi saw a burst of gamma rays from the same patch of sky. Can we
find the signal in the public strain data with our own templates and time the gamma rays ourselves?
Can we then turn the pair into the expansion rate of the Universe, and into a test of whether
gravity travels at the speed of light?**

This project downloads 1.9 GB of public data:
- 4096 s of strain from the three detectors, in two calibrations;
- the 16 kHz Livingston frame from which BayesWave's model of a loud glitch has been subtracted;
- LIGO/Virgo's posterior samples and noise spectra;
- every photon Fermi's Gamma-ray Burst Monitor recorded around the trigger.

It writes its own TaylorF2 waveform (3.5PN phasing, spins, 6PN tides, checked term by term against
LALSuite), frame-file reader, detector geometry and matched filter. It searches the data with its
own template bank. It runs nested-sampling parameter estimation with the sky fixed and free, with
and without Virgo. It fits the gamma-ray pulse photon by photon. Finally it combines the distance
with NGC 4993's velocity into H₀, and the 1.7 s delay into bounds on the speed of gravity.

**The answers:**

- **The signal.** Our template bank finds it at network SNR **33.2** (Hanford 18.6, Livingston
  27.3, Virgo 3.2) in the final, cleaned data. The PRL gives 32.4 (18.8, 26.4, 2.0). Most of the
  difference is in the noise spectra: with LIGO/Virgo's own BayesWave spectra our SNRs become 18.1,
  26.9 and 2.9, network **32.6**. In the low-latency data the 2017 searches ran on, with the
  glitch gated as they did, we get 30.2 (Hanford 15.9). So the PRL's numbers are for the
  noise-subtracted data.
- **The chirp mass** in the detector frame is 1.19743 M☉ from the search and **1.19755 ± 0.00013 M☉**
  (90%) from parameter estimation (PRX 2019: 1.1975 ± 0.0001). Lower-order templates miss it:
  Newtonian phasing gives 1.1824 M☉ at SNR 27.7, and 1PN gives 1.2175 M☉ at SNR 14.1. Only from
  1.5PN on is the SNR within 2.5% of 3.5PN's 33.0.
- **The glitch.** BayesWave's model of the Livingston glitch, 1.1 s before the merger, has an SNR
  of ~750 on its own. Left in the data, it hardly moves the chirp's SNR peak (25.6), but it wrecks
  the signal-consistency test: χ² = 505 for 30 degrees of freedom. With the 2017 searches' gate the
  χ² is 76/30; with the glitch subtracted, 38/30.
- **The two stars** (TaylorF2, spins below 0.05):

  | quantity | ours | PRX 2019 (TaylorF2) |
  |---|---|---|
  | mass ratio q | > 0.72 (90%) | > 0.72 |
  | effective spin | 0.005 ± 0.014 | — |
  | inclination θ_JN | 146 +25/−28° | 146 +24/−28° |
  | distance | 40.8 +8.0/−15.2 Mpc | — |
  | tidal deformability Λ̃ | 251 (90% HPD 0–618) | 340 (50–830) |
- **The gamma rays** began **1.73 ± 0.06 s** after the merger (paper: 1.74 ± 0.05 s). This comes
  from a Norris pulse fitted to the 50–300 keV photons of the three NaI detectors that faced NGC
  4993. The merger and the burst are both referred to the Earth's centre; Fermi was 3.18 ms ahead.
- **The speed of gravity.** We use the papers' assumptions: the gamma rays were emitted 0–10 s
  after the merger, and the source is at least 26 Mpc away. Then
  −3.1 × 10⁻¹⁵ < (v_GW − c)/c < +6.7 × 10⁻¹⁶, and the Shapiro-delay parameters of gravity and
  light differ by −2.6 × 10⁻⁷ < γ_GW − γ_EM < +1.2 × 10⁻⁶. The papers give −3 × 10⁻¹⁵ and
  +7 × 10⁻¹⁶, and −2.6 × 10⁻⁷ and +1.2 × 10⁻⁶.
- **The Hubble constant.** Our own parameter estimation gives **69.0 +18.0/−8.2 km/s/Mpc**, with
  distances corrected for TaylorF2's 2.8% amplitude offset. Adding the jet's viewing angle from
  radio imaging gives **66.9 +4.8/−4.5**. The paper's own H₀ samples, summarised our way, give
  69.7 +12.8/−7.5 (published 70 +12/−8). Our recipe on PRX's high-spin distance samples gives
  medians of 74.1 +15.6/−7.9 without the jet and 69.3 +4.9/−4.7 with it; Hotokezaka et al. (2019)
  found 74 +15/−8 and 68.9 +4.6/−4.5 from the same samples. The event alone cannot choose between
  this atlas's D1 (73.5 ± 1.0) and D3 (66.7 ± 0.9): the odds are 1.05 : 1. With the jet they lean
  to D3 at 2.3 : 1.
- **Virgo's near-silence was information.** NGC 4993 sat where Virgo's response was |F| = 0.30,
  worse than at 90% of the sky (Hanford 0.89, Livingston 0.75). The posterior predicts a Virgo SNR
  of 3.0 (2.8–3.2), and the matched filter finds 3.2. Without Virgo our 90% sky area is
  **188 deg²** (PRL: 190). With Virgo it is **24 deg²** (PRL: 28), and the kilonova AT 2017gfo sits
  at the 37% credible level.

**Found along the way:**

1. **GWOSC's 4 kHz files ripple.** We compared GWOSC's 4 kHz Livingston file with our own
   decimation of the 16 kHz frame. They are the same data (coherence 1 − 3 × 10⁻⁹, phase
   < 2 µrad), but the gain ratio ripples between 0.9886 and 1.0000 (0.1 dB) below 1.6 kHz. It has
   four minima (at DC, 645, 1178 and 1521 Hz) and four maxima, and it falls off above 1.65 kHz
   (0.78 at 1.7 kHz). That is the passband of an 8th-order Chebyshev type I anti-alias filter.
   Strain amplitudes, and so distances, from these files are off by up to 1.1%; SNRs are not
   affected.
2. **TaylorF2 overestimates the distance by 2.8%.** Where GW170817's SNR builds up, TaylorF2's
   leading-order amplitude is 2.8% louder than IMRPhenomPv2_NRTidal's (and IMRPhenomD_NRTidal's).
   So TaylorF2 puts the source 2.8% farther away (measured with LALSuite on our noise spectra; the
   waveforms otherwise match to 0.998).
3. **A full-sky run with LIGO alone misses most of the sky region.** H1 and L1 alone put the source
   on a ring of sky positions where Hanford hears the signal ~3.3 ms after Livingston. Three
   stretches of it survive:

   | stretch of the ring | share of the probability |
   |---|---|
   | a long arc through NGC 4993 | 84% |
   | an island near Dec −75° | 13% |
   | a compact mode near RA 130°, Dec +40° | 3% |

   A single nested-sampling run over the whole sky lost the arc at ln L ≈ 530, before climbing it;
   the arc reaches ln L = 544.4, as high as the compact mode's 544.3. The run ended with 99.8% of
   its samples in the 3% mode, a 76 deg² "localisation" 94° from the source. Its evidence was
   still right (ln Z = 511.40 ± 0.21 against 511.29 ± 0.15), so only the sky map gave it away.
   Sampling each hemisphere on its own and combining them by evidence fixes it.
4. **The PRL counts duration and cycles from different starting frequencies.** Its "~100 s
   (calculated starting from 24 Hz)" and "~3000 cycles in the frequency range considered" do not
   start at the same frequency. From 24 Hz our TaylorF2 gives 102 s and 3,900 cycles to the
   innermost stable orbit. From 30 Hz, where the 2017 analyses started, it gives 56 s and 2,700
   cycles.
5. **The streaks around the glitch are the glitch.** We whiten with a noise spectrum of 1/16-Hz
   resolution. That spreads a glitch this loud over seconds at 25–45 Hz, so the streaks either side
   of it in the Q-transforms (fig. 2) are the glitch itself, not noise. With a spectrum smoothed
   over 2 Hz, the mean tile energy there drops from 3.6 to 1.3.

## Results

### 1. The chirp in three detectors

![The last 30 s in Hanford, Livingston and Virgo](figures/fig1_chirp_three_detectors.png)

Each panel is a Q-transform: the whitened strain cut into tiles of time and frequency, with each
tile's energy scaled so that noise averages 1. In Hanford and Livingston the chirp climbs from
30 Hz to the top of the frame (500 Hz) in the last 30 s, and keeps rising until the merger. In
Virgo there is nothing to see, and that is what the posterior expects. The matched filter still finds Virgo's
SNR of 3.2 at the time and phase that the sky position implies. The dashed line shows where
Virgo's chirp would sit.

### 2. The glitch in Livingston

![Livingston with the glitch, after its subtraction, and the 2017 gate](figures/fig2_livingston_glitch.png)

1.1 s before the merger Livingston recorded a loud, short instrumental glitch. The 2017 searches
dealt with it by zeroing the data ±0.1 s around it, with 0.5 s cosine tapers (an "inverse Tukey"
gate). For parameter estimation, BayesWave modelled the glitch as a sum of wavelets and subtracted
it (Pankow et al. 2018). The frame T1700406-v3 holds three channels: the data, the model and the
cleaned data. We check that data − model = cleaned exactly.

The model peaks at |h| = 6.6 × 10⁻¹⁹. Measured against the noise, its own loudness (optimal SNR)
is ~750. Filtered with our best template, the glitch alone reaches SNR 12.9. Here is how each way
of handling the glitch affects the Livingston search:

| Livingston data | SNR at the merger | χ² (30 dof) | reweighted SNR |
|---|---|---|---|
| low-latency, glitch left in | 25.6 | 505 | 7.0 |
| low-latency, 2017 gate | 25.6 | 76 | 17.8 |
| final calibration, glitch subtracted | 27.3 | 38 | 25.6 |

### 3. Matched filtering, and why the template needs 3.5PN

![SNR time series and SNR against post-Newtonian order](figures/fig3_matched_filter.png)

The search runs in two stages.
- **Coarse bank.** 2,398 equal-mass, non-spinning templates, spaced in the Newtonian chirp time
  over Mc = 1.0–1.5 M☉ and filtered over 40–512 Hz (27 s), locate the signal.
- **Refinement.** A Nelder–Mead search maximises the network SNR over chirp mass, mass ratio and an
  aligned spin, from 23 Hz to the innermost stable orbit.

The best template has Mc = 1.19743 M☉ and η = 0.243. Each detector's SNR peak gives its own merger
time: Hanford's comes 3.5 ms after Livingston's (3.3 ms expected for NGC 4993's direction).

Right panel: the same refinement with the template's phase truncated at each post-Newtonian
order. The SNR is not monotonic. At these speeds the 1PN correction is largely cancelled by the
1.5PN "tail" term, so a template stopped at 1PN does worse than a Newtonian one (SNR 14.1 against
27.7). Both truncations bias the chirp mass by 1–2%, against our 1-in-10⁴ measurement.

### 4. The two stars

![Chirp mass, component masses, tidal deformability and spin](figures/fig4_source_parameters.png)

The likelihood comes from dynesty nested sampling (1000 live points, random-walk steps,
relative binning with 6,666 bins). It uses all three detectors, with the sky fixed to the
kilonova, and the "low-spin" priors of the papers. The chirp mass is measured to 1 part in 10⁴;
the individual masses are not, because the mass ratio enters only at 1PN.

| quantity | ours (median, 90%) | PRX 2019, TaylorF2 low spin |
|---|---|---|
| Mc, detector frame | 1.19755 +0.00013/−0.00013 M☉ | 1.1975 ± 0.0001 M☉ |
| mass ratio q | 0.81 +0.17/−0.11, q > 0.72 | (0.72, 1.00) |
| m₁, m₂ (detector frame) | 1.53 +0.12/−0.14, 1.24 +0.12/−0.09 M☉ | (1.36, 1.61), (1.16, 1.36) M☉, source frame |
| χ_eff | 0.005 +0.014/−0.013 | 0.00 +0.02/−0.01 |
| θ_JN | 146 +25/−28° | 146 +24/−28° |
| Λ̃, flat-Λ̃ prior | 251; HPD 0–618; 63–765 symmetric | 340; HPD 50–830; 100–920 symmetric |

Two flat priors on Λ̃ are in use:
- **Flat in Λ₁ and Λ₂.** This prior suppresses small Λ̃. Our median under it is 372.
- **Flat in Λ̃.** The papers' convention: divide by the prior that flat Λ₁, Λ₂ induce, which we
  compute analytically and check against Monte Carlo.

### 5. The gamma rays

![Livingston's chirp and Fermi GBM's light curves on one clock](figures/fig5_gamma_rays.png)

We worked out Fermi's geometry from its attitude and position.
- **Which detectors.** The three NaI detectors facing NGC 4993 are n2, n1 and n5 (15°, 39° and 42°
  from it); the GBM team used the same three.
- **No occultation.** The source was 98° from the Earth's centre, above the limb (67°).
- **Fermi's lead.** Fermi was 3.18 ms closer to the source than the Earth's centre (L13: 3.176 ms).

The fit itself:
- **Data.** Photons of 50–300 keV, in 32 ms bins.
- **Background.** A quadratic fitted 5–40 s either side.
- **Pulse.** The Norris et al. (1996) pulse, fitted by Poisson likelihood with an MCMC.

| Norris pulse (ms from the GBM trigger) | ours | Goldstein et al. 2017 |
|---|---|---|
| peak | −120 ± 48 | −114 ± 45 |
| rise width | 131 +67/−57 | 129 ± 54 |
| decay width | 302 +70/−60 | 306 ± 64 |
| start (10% of peak) | −320 +56/−66 | −310 ± 48 |

Referred to the Earth's centre, the burst started **1.728 ± 0.061 s** after the merger time
(GPS 1187008882.430; ours from parameter estimation is 882.4288 ± 0.0006). With 10–300 keV
photons it is 1.66 ± 0.07 s. In the 10–50 keV panel the soft tail that follows the spike is visible.

### 6. Distance and inclination

![Distance against viewing angle, and the jet's constraint](figures/fig6_distance_inclination.png)

The amplitude measures distance and tilt together: a face-on binary far away is as loud as a
tilted one nearby. Hanford and Livingston are nearly co-aligned, so they cannot separate the two
polarisations that would break the tie. Our 90% distance range is 25.6–48.7 Mpc (24.9–47.4 Mpc
after ÷ 1.028).

Radio observations broke it. VLBI followed the jet's centroid and the afterglow light curve was
modelled (Mooley et al. 2018). Hotokezaka et al. (2019) turned that into
0.25 < θ_obs · d / 41 Mpc < 0.45 rad. Applied to our samples (÷ 1.028), this gives
d = 44.8 ± 1.9 Mpc and a viewing angle of 19 ± 4°.

### 7. The Hubble constant

![H₀ posteriors and the published comparison](figures/fig7_hubble_constant.png)

The recipe is the canonical analysis of Abbott et al. (2017, Nature):
- the recession velocity of NGC 4993's group is v_r = 3327 ± 72 km/s;
- its peculiar velocity is 310 ± 150 km/s;
- the prior is p(H₀) ∝ 1/H₀;
- the distance samples are integrated analytically over the peculiar velocity.

Peak and minimal 68% interval, in km/s/Mpc:

| distance samples | GW + galaxy velocity | + jet viewing angle | D1 : D3 odds |
|---|---|---|---|
| Nature 2017 (published H₀ samples) | 69.7 +12.8/−7.5 | — | — |
| PRX 2019, high spin (PhenomPNRT) | 69.6 +12.9/−7.0 | 69.0 +4.9/−4.6 | 1.09 → 0.82 |
| PRX 2019, low spin | 70.2 +18.7/−7.6 | 69.0 +4.8/−4.6 | 1.20 → 0.82 |
| GWTC-1, high spin (PhenomPv2NRT) | 68.3 +12.4/−7.0 | 67.3 +4.7/−4.5 | 0.89 → 0.48 |
| GWTC-1, low spin | 68.5 +18.2/−7.7 | 67.0 +4.8/−4.5 | 0.96 → 0.45 |
| this project (TaylorF2) | 67.1 +17.5/−8.0 | 64.8 +4.6/−4.4 | 0.90 → 0.23 |
| this project, distances ÷ 1.028 | **69.0 +18.0/−8.2** | **66.9 +4.8/−4.5** | 1.05 → 0.44 |
| published | 70 +12/−8 (Nature) | 68.9 +4.6/−4.5 (median; Hotokezaka) | |

The "Watch out for" items of the plan, in numbers. The rows below use our distances ÷ 1.028; the
paper's samples, where we have them, are shown alongside.

| velocity model | ours ÷ 1.028 | paper's samples | published |
|---|---|---|---|
| canonical | 69.0 +18.0/−8.2 | 69.7 +12.8/−7.5 | 70 +12/−8 |
| peculiar velocity uncertain by 250 km/s | 69.9 +18.3/−10.4 | 69.9 +13.8/−9.2 | 70 +14/−9 |
| distance prior flat in redshift | 71.1 +29.4/−9.6 | 71.4 +24.2/−8.7 | 71 +23/−9 |
| 2M++ Hubble velocity, 3047 ± 150 km/s | 69.5 +18.1/−7.8 | — | — |
| peculiar velocity ignored | 74.4 +20.3/−6.1 | — | — |

Ignoring the 10% peculiar velocity moves H₀ up by 8%. The low-spin samples allow larger viewing
angles (θ_JN median 146° against 152°), so smaller distances: their rows have a longer tail to
high H₀. All our curves use the 1/H₀ prior and no selection effects, as the paper did.

### 8. Virgo's blind spot and the sky

![Virgo's response across the sky and the 90% regions](figures/fig8_sky_and_virgo.png)

A detector's response to a source is |F| = √(F₊² + F×²). It is 1 for a source overhead and 0 in
four blind directions in the plane of the arms. At 12:41:04 UTC NGC 4993 was close to one of
Virgo's.

| detector | \|F\| at NGC 4993 | sky worse than that | expected SNR (90%) | measured SNR |
|---|---|---|---|---|
| Hanford | 0.89 | 89% | 19.6 (18.5–20.7) | 18.6 |
| Livingston | 0.75 | 73% | 26.4 (24.8–27.8) | 27.3 |
| Virgo | 0.30 | 10% | 3.0 (2.8–3.2) | 3.2 |

The sky maps come from parameter estimation with the sky free:

| sky region | 90% area | 50% area | AT 2017gfo at credible level |
|---|---|---|---|
| H1 + L1 + V1 | 24 deg² | 7 deg² | 37% |
| H1 + L1 only | 188 deg² | 44 deg² | 47% |

Published 90% areas: 28 deg² (LALInference) and 31 deg² (BAYESTAR) with Virgo; 16 deg² in GWTC-1
with Virgo's final calibration; 190 deg² for LIGO alone. With LIGO alone the region is a long arc
through NGC 4993 plus the two islands described above. Virgo's near-silence keeps only the part of
the arc where Virgo was nearly blind.

### 9. How closely gravity keeps pace with light

| quantity | ours | Abbott et al. 2017, ApJL 848, L13 |
|---|---|---|
| merger time at the geocentre (GPS) | 1187008882.4288 ± 0.0006 | 1187008882.430 ± 0.002 |
| gamma-ray onset after the merger | 1.728 ± 0.061 s | 1.74 ± 0.05 s |
| (v_GW − c)/c, 26 Mpc, emission 0–10 s | −3.11 × 10⁻¹⁵ … +6.68 × 10⁻¹⁶ | −3 × 10⁻¹⁵ … +7 × 10⁻¹⁶ |
| … with our 5th-percentile distance, 25.6 Mpc | −3.16 × 10⁻¹⁵ … +6.78 × 10⁻¹⁶ | |
| γ_GW − γ_EM (Milky Way beyond 100 kpc, 2.5 × 10¹¹ M☉) | −2.61 × 10⁻⁷ … +1.22 × 10⁻⁶ | −2.6 × 10⁻⁷ … +1.2 × 10⁻⁶ |

**How the bounds arise.** Over 26 Mpc (85 million years of travel) a speed difference of 10⁻¹⁵
would open a gap of 2.7 s.
- **Upper bound.** If the gamma rays left at the moment of merger, the whole delay (at most
  1.73 + 0.06 s) is gravity outrunning light.
- **Lower bound.** If they left 10 s later, gravity lost 8.3 s.
- **Short emission windows.** If the window ends before 1.67 s, the bound changes sign: gravity
  must then be faster than light.

**Interactive:** [figures/merger_explorer.html](figures/merger_explorer.html) has three panels.
- **H₀.** Pick the distance samples and velocity model and add the jet, against D1 and D3.
- **Virgo.** Compare the expected and measured SNR in each detector.
- **Speed of gravity.** Set the emission window and the distance and watch the bounds move.

The page is also published as an artifact: https://claude.ai/artifact/SM3Q1ExM5N4ozWiB5AqXc4
(from `figures/merger_explorer.html`, which `explorer.py` rewrites).

## Background, in brief

**Chirp mass.** Two stars of masses m₁ and m₂ sweep up in frequency at a rate set, to leading
order, by one combination: Mc = (m₁m₂)^3/5 / (m₁ + m₂)^1/5,
with df/dt = (96/5) π^8/3 (G Mc/c³)^5/3 f^11/3. Thousands of cycles pin it down very
precisely. The masses we measure are redshifted, m_det = (1 + z) m, by about 1% at 40 Mpc.

**Post-Newtonian phasing.** TaylorF2 expands the phase in powers of v/c. Each power of (v/c)² is
one PN order. The mass ratio enters at 1PN, the "tail" of waves scattered by the curved spacetime
at 1.5PN, spins from 1.5PN, and the stars' tidal deformation at 5PN and 6PN. From 23 Hz a
template must stay in phase over ~4,200 cycles, so even small terms matter.

**Matched filter.** The SNR is the noise-weighted correlation of the data with a template,
maximised over arrival time and phase. Its square averages 2 in Gaussian noise. The χ² test splits
the template into 16 frequency bands, each carrying an equal share of the SNR, and asks whether
each band contributes its share. Glitches fail it.

**Tidal deformability.** Λ = (2/3) k₂ (Rc²/Gm)⁵ measures how much a star of mass m and radius R is
stretched by its companion's gravity (k₂ is its Love number). The phase depends mainly on a
mass-weighted mean, Λ̃. A black hole has Λ = 0; soft, large neutron stars have Λ of a few hundred
or more.

**Standard siren.** The amplitude gives the luminosity distance directly (Schutz 1986), with no
distance ladder. The host's recession velocity, minus its own peculiar motion, then gives
H₀ = v_H / d.

**Shapiro delay.** A signal passing a mass M is delayed by (1 + γ) GM/c³ × ln(distance terms).
In general relativity γ = 1 for light and gravity alike. A difference Δγ would pull the two
arrivals apart, by Δγ times the Milky Way's delay.

## Method

| Step | Module | What it does |
|---|---|---|
| Download | `fetch_data.py` | 38 files (1.9 GB) from GWOSC, the LIGO DCC and the HEASARC, resumable, checked against published md5 sums where they exist; one manifest |
| Frames | `gwf.py` | a reader for version-8 GWF frame files, written from the specification (raw and zlib vectors) |
| Strain | `strain.py` | the three data versions; decimation of the 16 kHz frame with a flat Kaiser FIR; frame arithmetic check; GWOSC transfer function; median-Welch noise spectra |
| Signal processing | `signal_processing.py` | Welch spectra from gapped data, whitening, the inverse-Tukey gate, matched filter, χ², Q-transform (adapted from C1) |
| Waveform | `waveforms.py` | TaylorF2: 3.5PN phasing with spin–orbit, spin–spin and quadrupole terms, 5PN + 6PN tides, restricted amplitude, ISCO cutoff |
| Geometry | `detectors.py` | detector tensors, antenna patterns, arrival delays, sidereal time with leap seconds (LALSuite's conventions) |
| Search | `search.py` | coarse bank → Nelder–Mead refinement on two data versions, χ², PN-order truncation |
| Parameters | `pe.py` | dynesty nested sampling, relative binning (Zackay, Dai & Venumadhav 2018), analytic phase marginalisation; sky fixed or free; LIGO-only hemispheres combined by evidence |
| Gamma rays | `gbm.py` | MET → GPS, spacecraft attitude and position → detector angles and Fermi's lead; TTE light curves; Norris-pulse fit (Poisson likelihood, emcee) |
| Siren | `siren.py` | analytic velocity likelihood, FFT log-space posterior, KDE summaries, six sample sets × five velocity models, jet band, D1/D3 odds |
| Fundamental | `fundamental.py` | speed and Shapiro bounds for each merger time, delay and distance |
| Analysis | `analysis.py` | Q-transforms, glitch series, responses, expected SNRs, sky maps (healpy), Λ̃ reweighting, noise-spectrum comparison, `data/results.json` with 25 checks |
| Outputs | `figures.py`, `explorer.py`, `run.py` | 8 figures, the interactive page, the pipeline and its summary table |
| Cross-check | `crosscheck_lal.py` | LALSuite comparison, run in a separate environment |

## Validation

| Check | Ours | Reference |
|---|---|---|
| TaylorF2 phase coefficients, 3000 random binaries, all spin and tidal orders | largest relative difference 3.8 × 10⁻¹³ | LALSimulation 7.0.1 |
| 200 whole TaylorF2 waveforms, incl. PN truncation and tidal cutoff | \|Δh\|/peak 3.4 × 10⁻¹¹, phase 2.3 × 10⁻¹⁰ rad | XLALSimInspiralTaylorF2 |
| antenna patterns, delays, sidereal time, 20,000 random skies | 2 × 10⁻⁸ (3 × 10⁻¹⁶ with LAL's tensors), 9 × 10⁻¹³ s, 1.5 × 10⁻¹¹ rad | LAL |
| frame reader: 12 channels (cleaned L1 frame, GWOSC test frames) | identical | LALFrame |
| cleaned frame: data − glitch model | = cleaned channel, exactly | DCC T1700406-v3 |
| horizons, August 2017 calibration (1.4 + 1.4 M☉, SNR 8) | H1 107.5, L1 219.4, V1 57.4 Mpc | PRL: 107, 218, 58 |
| Hanford's range gain from noise subtraction | +26.9% | PRL: 26% |
| Fermi's lead over the geocentre | 3.177 ms | L13: 3.176 ms |
| GBM pulse start | −320 +56/−66 ms | Goldstein et al.: −310 ± 48 ms |
| the paper's H₀ samples, our MAP and 68% interval | 69.7 +12.8/−7.5 | 70 +12/−8 |
| our recipe, PRX high-spin samples (median) | 74.1 +15.6/−7.9; with jet 69.3 +4.9/−4.7 | Hotokezaka et al.: 74 +15/−8; 68.9 +4.6/−4.5 |
| SNRs with LIGO/Virgo's BayesWave noise spectra | network 32.6 | PRL: 32.4 |
| speed and Shapiro bounds, page vs Python | equal to 10⁻¹⁶ | `fundamental.py` |
| all 25 checks against the papers | 25 / 25 | `data/results.json` |

`python test_waveforms.py`, `python test_siren.py` and `python test_signal.py` run 80 self-tests.
- **Waveforms.** PN coefficient identities, the tidal and 0PN closed forms, stationary phase, the
  polarisation phases.
- **Siren.** The velocity likelihood against quadrature, the FFT posterior against direct
  integration, the induced Λ̃ prior against Monte Carlo, the PE priors, and the evidence mixture
  behind the hemisphere split.
- **Signal processing.** Whitening, an injected signal's SNR, the horizon formula, the Q-transform,
  light travel times, sidereal time, the Norris pulse, and the speed and Shapiro bounds.

## Data and credits

- **Strain.** GWOSC, event GW170817-v3 (GWTC-1): 4 kHz H1, L1, V1 files, 4096 s, and their 32 s
  test frames. LIGO DCC P1700337: the August 2017 low-latency (C00) data. LIGO DCC T1700406-v3: the
  glitch-subtracted Livingston frame (Pankow et al. 2018, PRD 98, 084016). *This research has made
  use of data or software obtained from the Gravitational Wave Open Science Center (gwosc.org), a
  service of the LIGO Scientific Collaboration, the Virgo Collaboration, and KAGRA.*
- **LIGO/Virgo results.** GWTC-1 posterior samples (DCC P1800370; Abbott et al. 2019, PRX 9,
  031040). PhenomPNRT samples and BayesWave noise spectra (DCC P1800061; Abbott et al. 2019, PRX 9,
  011001). The standard-siren paper's H₀ samples (DCC P1700296).
- **Fermi GBM** (HEASARC), trigger bn170817529: time-tagged events of all 14 detectors, the trigger
  data, the catalogue files and the 17 August 2017 position history. *Fermi GBM data from the
  HEASARC, operated by NASA's Goddard Space Flight Center.*
- **Papers.**
  - Abbott et al. 2017: PRL 119, 161101; Nature 551, 85; ApJL 848, L13.
  - Goldstein et al. 2017, ApJL 848, L14.
  - Coulter et al. 2017, Science 358, 1556 (the position of AT 2017gfo).
  - Abbott et al. 2019, PRX 9, 011001 and 031040.
  - Hotokezaka et al. 2019, Nature Astronomy 3, 940.
  - Mooley et al. 2018, Nature 561, 355.
  - Norris et al. 1996, ApJ 459, 393.
  - Zackay, Dai & Venumadhav 2018 (arXiv:1806.08792).
  - Speagle 2020, MNRAS 493, 3132 (dynesty).
  - Cornish & Littenberg 2015, CQG 32, 135012 (BayesWave).
  - Flanagan & Hinderer 2008; Vines, Flanagan & Hinderer 2011 (tides).
  - Crook et al. 2007; Springob et al. 2014; Carrick et al. 2015 (velocities).
  - Schutz 1986, Nature 323, 310.
- **This atlas.** C1 ([02-gravitational-waves](../02-gravitational-waves/)) for the
  signal-processing code. D1 ([05-supernova-cosmology](../05-supernova-cosmology/)) and D3
  ([09-planck-cmb](../09-planck-cmb/)) for the H₀ bands.
- **Tools.** Python 3.14 with numpy 2.5, scipy 1.18, matplotlib 3.11, h5py, healpy, astropy,
  emcee and dynesty 3.1. LALSuite (LAL 8.0.1, LALSimulation 7.0.1) only for the cross-checks.

## Caveats and deviations from the plan

- **The download is 1.9 GB**, not ~0.5–1 GB. The glitch-subtracted Livingston frame alone is
  1.03 GB, because it is only published at 16 kHz.
- **TaylorF2, not the papers' waveforms.** Our parameter estimation uses TaylorF2, one of the four
  models in PRX 2019, with aligned spins and the low-spin prior only. Its leading-order amplitude
  puts the source 2.8% farther away than the PhenomNRT models, so H₀ comparisons use
  "distances ÷ 1.028", and we show both.
- **Λ̃ comes out ~25% below PRX's TaylorF2 value**: median 251 against 340, though well inside its
  width. It is not the noise spectra, which change the SNR above 500 Hz by only 1%. We have not
  traced it.
- **Our own noise spectra.** We use median-Welch estimates from the hour around the event, not
  BayesWave's on-source spectra. Our SNRs come out 1.5% (L1), 2.8% (H1) and 9% (V1) higher.
- **Virgo's SNR is 3.2, not the PRL's 2.0.** The posterior predicts 3.0 (2.8–3.2), and BayesWave's
  spectra would give 2.9. We have not found the source of the PRL's lower value.
- **GWOSC's Chebyshev ripple.** H1 and V1 come from GWOSC's 4 kHz files and L1 from our own
  decimation. The 1% gain difference shifts our network distance by about 0.3%.
- **LIGO-only sky** is sampled one hemisphere at a time (finding 3). The single full-sky run is
  kept, as `pe_free_sky_hl_single`, to document the failure.
- **H₀** uses the paper's canonical recipe: 1/H₀ prior, no selection effects. The jet constraint
  is applied as a top-hat band.
- **GBM:** the time-tagged events made the CTIME files the plan mentioned unnecessary.

## Running it

```bash
cd astrophysics/74-neutron-star-merger
python fetch_data.py        # ~1.9 GB from GWOSC, the LIGO DCC and the HEASARC
python run.py               # first run: one to two hours of computing on 8 cores
python run.py --offline     # afterwards, from the caches in data/ (~2 min)
python run.py --list        # the stages, and which are cached
python test_waveforms.py; python test_siren.py; python test_signal.py
```

`run.py --force siren` redoes a stage and `--procs` sets the number of cores. Each sky-free
nested-sampling run takes 13–14 min on 8 cores. The LALSuite cross-checks need their own
environment (see `crosscheck_lal.py`). `data/` holds the raw files and every intermediate product,
and is git-ignored.
