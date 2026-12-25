# C5 — The black hole population (GWTC-5.0)

**After 391 gravitational-wave candidates, what does the population of merging black holes look like,
and where are the gaps?**

Each merger that LIGO, Virgo and KAGRA hear comes with a blurry measurement of two masses, two spins
and a distance. One event says little about how black holes form. A few hundred, analysed together,
show the shape of the whole population: how common each mass is, how the black holes spin, and how
the merger rate changes with cosmic time. The catch is that the detectors see heavy, nearby binaries
much more easily than light or distant ones, so the catalogue is a heavily biased sample.

This project rebuilds the LVK's population analysis from the public data:

- the posterior samples of **265 mergers**, from GW150914 to the end of the fourth observing run's
  second part (O4b, GWTC-5.0), read straight out of the LVK's Zenodo releases;
- the LVK's own **injection campaigns** (millions of simulated signals hidden in the real data and
  searched for with the real pipelines), which say what the detectors could and could not see;
- a hierarchical Bayesian likelihood written from scratch (numba), checked against the LVK's GWTC-4.0
  result sample by sample, then run on the **259 binary black holes of GWTC-5.0**.

**The answers:**

- **The black holes heard merging look far heavier than those weighed by light, but almost all of
  that is selection.** Half of the merger components in the catalogue are above 28 M☉; half of the
  black holes weighed by light are below 8.2 M☉. Corrected for what the detectors could hear, half of
  all merging black holes are below **9.6 M☉** (90%: 9.1–10.0).
- **The catalogue is heavily biased towards heavy binaries.** 18% of detected primaries are between 8
  and 15 M☉. After the correction, **70%** of merging primaries are (90%: 61–78%). The volume the
  searches reach grows 19-fold from a chirp mass of 10 to 60 M☉, not the textbook 88-fold. The
  expansion of the universe takes it down to 39-fold, and the merger leaving the detectors' band does
  the rest.
- **This project's likelihood matches the LVK's** sample by sample on their GWTC-4.0 result: ln L to a
  scatter of 0.70, the detectable fraction ξ to 0.17%. The O1–O3 events agree to the Monte Carlo
  noise. The O4a events differ by more. GWTC-4.0 used samples from before a correction to the PE
  likelihood, which explains part of that.
- **GWTC-5.0's 259 binary black holes:**
  - a sharp peak at **9.9 M☉**, only 0.8 M☉ wide, that holds about half of all primaries;
  - a low bump near **33 M☉** with about 5% of them; above a break at 38 M☉ the rate falls as
    m₁^−5.3, and only **0.8%** of primaries are heavier than 50 M☉;
  - small spins (80% of magnitudes below 0.5), leaning only slightly towards the orbit (54%);
  - a merger rate of **31 per Gpc³ per year** at z = 0.2 (90%: 25.5–37.0), rising with redshift as
    (1 + z)^2.5, about as fast as cosmic star formation;
  - every published median of the paper's default model reproduced to within a quarter of its 90%
    half-width (paper: α₂ = 5.4, m_break = 37.5 M☉, R = 30.4).
- **Above 40 M☉ the shape depends on the model.** The default model and the paper's model-free fit
  (PixelPop) agree that the rate at 30 M☉ is about twice that at 40 M☉. From 40 to 60 M☉ the
  default model falls as m₁^−6.4, PixelPop as m₁^−3.8.
- **Neither gap is empty.** Two objects sit in the lower gap (2.5–5 M☉) with more than 90%
  probability: GW230529's primary and GW190814's companion. How many sit in the pair-instability gap
  (50–130 M☉) depends on the prior. With the LVK's default one, 48 mergers have a primary more likely
  inside it than not. With the fitted population as the prior, in which heavy black holes are rare,
  it is 23, and the surest is the most famous: GW190521 (80 + 64 M☉).
- **The heavy detections fit the steep fall.** The fitted population has only 0.8% of primaries above
  50 M☉, but heavy binaries are heard across ten to twenty times the volume of light ones. So it
  predicts 26 detected primaries above 50 M☉ (90%: 19–34). The events' own probabilities add up to 24
  with that population as the prior, and to 50 with the default one.
- **O4 reaches a third farther than O3** when both LIGO detectors are on. They were on together for
  only 38% of O4b, so averaged over the run its horizon is no better than O3a's.
- **The sampling needed more than the usual tools.** emcee gave 90% intervals 20–50% too narrow, and
  sequential Monte Carlo alone left a broad tail of the posterior over-weighted (24% instead of
  9.4%). 240 sweeps of exact moves afterwards bring it to within 0.11 half-widths of a sampler-free
  reference, and that reference turns out to carry errors of the same size.

An offline page, `figures/population_explorer.html`, shows every merger in the mass plane, against
the detection horizons and by spin, with each event's numbers on hover and the population fits side by
side.

---

## From a few hundred blurry points to a population

**What one detection gives.** Parameter estimation turns each signal into a few thousand *posterior
samples*: plausible (m₁, m₂, spins, distance, ...) combinations. They are drawn under a default prior
π_PE: uniform in the detector-frame masses, spin magnitudes uniform up to 0.99 with isotropic
directions, and distances uniform in comoving volume and source-frame time.

**The population model** p(θ | Λ) says how common each combination θ is, given a few
*hyperparameters* Λ. This project uses the LVK's default model of GWTC-4.0 and GWTC-5.0 (20
hyperparameters):

- primary mass m₁: a power law that breaks near 35 M☉ (slopes α₁ below, α₂ above), plus two Gaussian
  peaks (near 10 and 35 M☉), switched on smoothly above a minimum mass;
- mass ratio q = m₂/m₁: p(q) ∝ q^β, with the same smooth switch-on for m₂;
- spins: magnitudes from a truncated Gaussian; tilts a mixture of isotropic (fraction 1 − ζ) and
  preferentially aligned with the orbit (fraction ζ);
- redshift: a merger rate per comoving volume growing as (1 + z)^κ.

**The hierarchical likelihood.** For event i, the average of p(θ | Λ) / π_PE(θ) over its samples
measures how well the population explains that event. The prior is divided out because the samples
already contain it. Multiply over the N events and divide by the detectable fraction ξ(Λ) once per
event:

    ln L(Λ) = Σᵢ ln ⟨ p(θ | Λ) / π_PE(θ) ⟩ᵢ − N ln ξ(Λ)

The division by ξ is the selection correction. A population full of heavy, loud binaries would
predict a catalogue dominated by them, and ξ says by how much. It is measured from the injections:
the share of simulated signals, reweighted to the population Λ, that the searches found. The merger
rate follows from N and ξ (a 1/R prior on the rate makes this form exact).

**Monte Carlo noise.** Both averages are finite sums over samples. When Λ puts its weight where few
samples sit (a needle-thin peak, say), the sums become noisy and the likelihood can be fooled into
rewarding the noise. The LVK therefore rejects any Λ where the variance of the ln L estimate exceeds 1.
This project does the same. That cut, not the data, sets how narrow the 10 M☉ peak can get.

The hyperposterior is sampled by sequential Monte Carlo, starting from the prior, not from any
published fit, and finished by a long run of exact Metropolis–Hastings moves. Section 6 explains why
the more common choice, emcee, was not good enough here.

---

## Why the catalogue looks heavy

For the inspiral, the signal-to-noise ratio of a binary scales as
**ρ ∝ [(1 + z) M_c]^(5/6) / d_L**, where M_c = (m₁m₂)^(3/5) / (m₁+m₂)^(1/5) is the chirp mass and
d_L the luminosity distance. The factor (1 + z) is there because the expansion of the universe
stretches the waves: to a detector, a distant binary looks like a nearby one that is (1 + z) times
heavier.

Nearby, z ≈ 0. The *horizon*, the distance out to which a binary is seen, then grows as M_c^(5/6),
and the volume searched as **V ∝ M_c^(5/2)**. A binary with M_c = 60 M☉ should be visible in
(60/10)^2.5 ≈ 88 times the volume of one with M_c = 10 M☉. The textbook selection correction weights
every detected event by 1/V.

Real searches fall well short of that, for two reasons that weigh about the same:

| volume-time searched at M_c = 60 M☉, relative to M_c = 10 M☉ | |
|---|---|
| textbook, V ∝ M_c^(5/2) | 88 |
| the same inspiral law, in an expanding universe | 39 |
| measured from the injections | **19** |

- **The universe expands.** The heavy binaries are heard out to redshifts of 0.5 to 1. There the
  comoving volume grows more slowly than d_L³, and clocks appear to run slow, so fewer mergers reach
  us per year. The stretching of the waves makes distant binaries louder, but that only partly makes
  up for it.
- **The merger leaves the band.** A heavy binary merges at a low frequency, below the detectors' most
  sensitive band, and redshift lowers it further. Little of its inspiral is left to hear.

The middle row uses the injections too. For light binaries, whose signal is nearly all inspiral, they
give the chance of detection at each loudness; the inspiral law then carries it over to heavier ones
(`sensitivity.py`). Up to M_c = 30 M☉ this reproduces the measured volume-time to about 7%.

The horizon also depends on which detectors were taking data. A single detector, or one LIGO detector
with Virgo, sees much less far than the two LIGO detectors together. They were taking data together
for **58%** of O3a but only **53%** of O4a and **38%** of O4b (the GWTC-5.0 introduction paper; the
GWOSC segment lists used here agree to 1.3%). Averaged over the whole run, O4b therefore reaches no
farther than O3a. In the time with both LIGO detectors on, it reaches a third farther.

---

## The gaps

**The lower mass gap (2.5–5 M☉).** The heaviest neutron stars weighed by pulsar timing are just over
2 M☉, and no neutron star can exceed about 3 M☉. The lightest black holes weighed in X-ray binaries
are about 5 M☉ (project I4; GX 339-4's best value is lower, 4.1 M☉, but its 90% range runs from 2.8
to 10.2). For decades nothing was found in between. That could mean supernovae don't make such
objects, or it could be a selection effect of the X-ray samples.

**The pair-instability gap (about 50–130 M☉).** In the core of a very massive star, photons become
energetic enough to turn into electron–positron pairs. That robs the core of pressure. It contracts,
and its oxygen ignites explosively. Helium cores of about 35–65 M☉ throw off shells in pulses and
end lighter. Cores of about 65–130 M☉ are blown apart completely and leave no remnant. Stellar
collapse should therefore make no black holes from roughly 50 to roughly 130 M☉. The edges depend on
poorly known nuclear physics, above all the ¹²C(α,γ)¹⁶O reaction rate. Black holes in the gap can
still form by *hierarchical* mergers: the remnant of an earlier merger, caught in a dense star
cluster, merges again.

---

## The data

| Source | What | Size |
|---|---|---|
| GWOSC event API, cumulative GWTC | 391 candidates (GWTC-1 to GWTC-5.0); 282 with published masses | 0.7 MB |
| LVK PE releases on Zenodo: GWTC-2.1 (6513631), GWTC-3 (8177023), GWTC-4 (20275769), GWTC-5.0 (20348005, 20348006) | posterior samples of 265 mergers, read by byte range out of the HDF5 files; 5.47 million samples | ~6 GB read, 1.11 GB kept |
| LVK sensitivity estimates (Zenodo 19500052, 16740128) | the O1–O4b and O1–O4a injection campaigns: 2.5 and 1.7 million stored injections; reference PSDs | 1.79 GB |
| GWTC-5.0 population release (Zenodo 20292639) | event lists, figure notebooks, and the GWTC-4.0 default-model hyperposterior (inside GWTC-4.0-aux) | 360 MB |
| GWTC-4.0 and GWTC-3 population releases (Zenodo 16911563, 11254021) | the O4a event list with its PE labels; GWTC-3's Table 1 | 15 kB |
| arXiv sources of the GWTC-5.0 and GWTC-4.0 population papers (2605.27226, 2508.18083) | the papers' published numbers, read from their macro files | 18 MB |
| GWOSC timeline segments | when each detector was taking data, O3a–O4b | 0.6 MB |
| P. Freire, *NS masses* (MPIfR) | neutron-star masses from pulsar timing | 0.1 MB |
| Project I4's results | black holes weighed by light in X-ray binaries and by Gaia | 20 kB |

`fetch_data.py` records each file's URL, size, MD5 and retrieval time in `data/manifest.json`
(302 entries; about 8 GB transferred, 3.3 GB kept).

### What it took to rebuild the LVK's inputs

- **Reading 265 events without downloading 90 GB.** Each PE file (50 MB to 6.6 GB) holds several
  analyses plus PSDs and sky maps. h5py reads the file's metadata over HTTP. The bytes of the one
  needed table are then fetched in a single ranged request and decoded with the dataset's own dtype,
  checked against rows h5py reads itself. That is 9–50 MB per event.
- **Which samples.** Each event has several analyses with different waveform models. The papers say
  which one their default model used: an equal mix of two models (`C01:Mixed`) for O1–O3; for O4,
  `NRSur7dq4` where it exists, else `Mixed` (O4a) or `IMRPhenomXPHM-SpinTaylor` (O4b). There are
  exceptions: GWTC-4.0's list for GW230811_032116, and a footnote of the GWTC-5.0 paper naming four
  O4b events. One of them, GW240925_005809, has only a `C01:` version of the analysis the footnote
  names. Labels are therefore matched on the waveform name, taking the latest version.
- **Which release.** GWTC-2.1 and GWTC-3 were re-released in September 2026 with slightly different
  samples (GW191204_171526: 17,547 against 17,844 rows). The GWTC-5.0 study predates that, so this
  project uses the earlier v2 releases.
- **Which events.** GWOSC names GWTC-1 events without the time suffix (GW150914), while the PE files
  use full names (GW150914_095045). Matching by prefix fails for GW190521, which has two events that
  day; the catalogue's JSON keys carry the full names. Names rebuilt from GPS times disagree by one
  second for 19 events, because names use the trigger's second.
- **The BBH sample.** The papers' rule is "FAR below 1 per year in at least one search, no neutron
  star, GW190814 excluded", with "no neutron star" stated as both masses above 3 M☉ at 99%
  credibility. That gives their 153 (GWTC-4.0) and 259 (GWTC-5.0) events. Applied literally to the
  public samples, the 99% rule would also drop GW190725_174728 and GW190924_021846 (1% quantiles of
  m₂: 2.67 and 2.77 M☉). The LVK keeps both, and so does this project.
- **Conventions only in the papers' appendices and code:** 2000 posterior samples per event,
  redshifts up to 1.9, an injection counts as found at FAR < 1/yr in any search (O3, O4) or SNR > 10
  (the semi-analytic O1–O2 estimates). The observing time for rates is the injection file's own
  (3.05 yr for GWTC-5.0), not the 1.91 yr in the paper's macro file, which belongs to the
  false-alarm analysis.
- **The LVK's model code is not public** (its mass model lives in an internal package). It was
  rebuilt from the papers' equations and checked against the population curves stored with the LVK's
  hyperposterior (results, section 6).
- **The prior on the two low-mass cut-offs.** The GWTC-4.0 paper's appendix describes m₁,low and
  m₂,low as uniform over the triangle m₂,low ≤ m₁,low, which favours high values of m₁,low. The
  log-prior stored with each of the LVK's GWTC-4.0 samples shows what the analysis actually used:
  m₁,low uniform from 3 to 10 M☉ and m₂,low uniform below it. The GWTC-5.0 paper's prior table says
  the same, so this project uses that prior. The difference moves the median of m₁,low by about a
  quarter of the width of its 90% interval.
- **Which O4a samples GWTC-4.0 used.** Its population analysis used O4a samples from before a late
  correction to the PE likelihood (a window normalisation factor; Talbot et al. 2025). The public
  files hold the corrected samples, and GWTC-5.0 used those too (section 6).

---

## Results

### 1. The stellar graveyard

![The stellar graveyard](figures/fig1_graveyard.png)

Every compact object with a measured mass, side by side: 69 neutron stars weighed by radio timing
(1.17–2.08 M☉, Freire's table), 27 black holes weighed by light (project I4: X-ray binaries and
Gaia's dormant black holes; 26 masses from 4.1 to 33 M☉ and one lower limit) and the 282
gravitational-wave candidates with published masses.

The two families of black holes look very different here. Half of those weighed by light are below
**8.2 M☉**, and only two are above 20 M☉ (Cyg X-1 and Gaia BH3). Of the merger components, half are
above **28 M☉**, and 74% of the primaries are above 20 M☉.

**Almost all of that difference is selection.** Heavy mergers are louder and are heard from much
farther away (sections 4 and 5). The fit of section 7 takes that out:

| | weighed by light | mergers as detected | merging black holes after the correction |
|---|---|---|---|
| median mass (M☉) | 8.2 (7.5–9.1) | 28 | **9.6** (9.1–10.0) |
| share above 20 M☉ | 2 of 27 | 67% | 13% (10–16%) |

What is left is a small difference at most: the typical merging black hole is perhaps one or two solar
masses heavier than the typical one weighed by light, and the shares above 20 M☉ are compatible. The
first column is no fair sample either. X-ray binaries are found when a companion feeds the black hole,
and they come with a selection of their own.

The remnants (open circles) climb to **222 M☉** (GW231123), beyond the pair-instability gap. Three
merger components have their best value inside the lower gap: GW230529's 3.7 M☉ primary, GW190814's
2.6 M☉ companion, and the 2.8 M☉ companion of GW200210_092254. The last is a marginal candidate, with
a false-alarm rate of 1.2 per year, and is left out of the population study for that reason.

### 2. The mass plane

![m1-m2 plane](figures/fig2_m1_m2.png)

Each outline encloses 90% of one event's posterior. The outlines are long diagonals, because a merger
measures the chirp mass far better than either mass alone. Two crowds stand out. In the light one,
51 binaries have a primary between 8 and 15 M☉; a typical one is 12 + 8 M☉. In the heavy one, 99 have
a primary between 30 and 45 M☉.

**Most pairs could be equal, few are clearly unequal.** The mass ratio q = m₂/m₁ is poorly measured:
for 238 of the 259 binary black holes the 90% range reaches above 0.9. The best values have a median
of 0.70, and 17 are below 0.5. Only three binaries have q below 0.5 at 95% confidence: GW190412,
GW240921_201835 and GW241011_233834. The most lopsided pairs in the figure are GW190814
(23 + 2.6 M☉, q = 0.11) and the neutron-star–black-hole binaries.

**GW190521's outline (dashed) falls apart into three islands.** The main one, around 96 + 58 M☉,
holds 85% of the samples. Two small ones sit near 129 + 26 M☉ (4%, a mass ratio of 0.2) and
130 + 108 M☉ (2%). The last lies inside GW231123's outline and is easily taken for a hole in it. The
samples alone can't say which island is right; section 9 shows what the rest of the population adds.

### 3. Effective spins

![chi_eff per event](figures/fig3_chi_eff.png)

χ_eff is the mass-weighted spin component along the orbital axis (+1: both black holes spinning
maximally and aligned with the orbit; −1: anti-aligned). Most of the 259 BBHs are consistent with zero.
**40 are positive with more than 95% probability; only 2 are negative** with that confidence. The
asymmetry is why the population favours spins somewhat aligned with the orbit, as expected if the two
stars grew up together in a binary.

### 4. Distance and the detection horizon

![Chirp mass and distance](figures/fig4_horizon.png)

The lines are the distance at which half of all randomly oriented binaries were found by the real
searches, measured from the injection campaigns. In O1 a M_c = 10 M☉ binary was found to ~290 Mpc;
with both LIGO detectors on in O4b, to ~840 Mpc. From 5 to 36 M☉ the O4b line follows the law of a
pure inspiral, d_L ∝ [(1 + z) M_c]^(5/6) (dashed), to within 6%. Heavier binaries fall behind it, to
0.77 of that distance at 57 M☉ and 0.57 at 77 M☉, as their merger moves below the detectors' best
frequencies. The horizon flattens at about 4 Gpc.

Median over chirp masses 8–40 M☉, compared with O3a:

| | O1 | O2 | O3b | O4a | O4b |
|---|---|---|---|---|---|
| both LIGO detectors taking data | 0.43 | 0.57 | 0.96 | **1.37** | **1.33** |
| averaged over the whole run | 0.49 | 0.64 | 0.93 | 1.13 | **1.01** |

O4's detectors reach a third farther than O3's. But the two LIGO detectors were taking data together
for only 38% of O4b, so averaged over the run its horizon (dotted) is no better than O3a's. A first
version of this figure showed exactly that run average and looked like "no progress since O3". The
GWOSC segment lists, which record when each detector was on, resolve it. They reproduce the GWTC-5.0
paper's observing days to 1.3%.

Many events lie *beyond* the 50% line. That is expected: a binary seen face-on from overhead is
louder than average, and there is far more volume at large distances.

### 5. The textbook selection correction, and why it overshoots

![Selection correction](figures/fig5_selection.png)

Weighting each detected merger by 1/VT, the volume-time in which it could have been found, turns the
catalogue into an estimate of what nature makes:

| share of primaries | as detected | weighted by 1/VT (injections) | weighted by M_c^(−5/2) (textbook) | hierarchical fit (GWTC-5.0) |
|---|---|---|---|---|
| m₁ in 8–15 M☉ | 17.6% | 60.9% | 64.4% | 70% (61–78) |
| m₁ above 50 M☉ | 19.5% | 2.8% | 1.5% | 0.8% (0.5–1.2) |

The total, Σ 1/VT = **37 per Gpc³ per year** (bootstrap 32–43), is a rough merger rate. The detected
catalogue is dominated by heavy binaries because they are seen across a far larger volume. Weighting
by volume reverses the picture: most merging black holes are the ~10 M☉ kind. The textbook V ∝
M_c^(5/2) overweights light events relative to the real sensitivity, which grows only 19-fold from
M_c = 10 to 60 M☉ (textbook: 88-fold).

Both versions are approximate. Each event's whole m₁ posterior is stacked, but with a single weight
taken from its median chirp mass. Mass ratio, spins, the growth of the merger rate and the prior
behind the posteriors are ignored. The hierarchical fit (last column; section 7) handles all of these.

**Why the heavy tail comes out too high.** The fit puts 0.8% of primaries above 50 M☉, the injection
weights 2.8%. Changing one thing at a time shows where the excess comes from:

| share of primaries above 50 M☉, weighted by 1/VT | |
|---|---|
| as above | 2.8% |
| every event at its median mass, not spread over its posterior | 2.5% |
| VT for a merger rate that grows as (1 + z)^2.5, as the fit finds | 1.5% |
| event masses with the fitted population as the prior (section 9) | 1.2% |
| the last two together | **0.6%** |
| hierarchical fit | 0.8% (0.5–1.2) |

Heavy binaries are heard from farther away, where mergers were more common, so a VT that ignores the
growth of the rate makes each of them stand for too many. And the default prior, flat in the
detector-frame masses, lets poorly measured masses sit too high. Each takes the share down by about
half. The blur of the single measurements, the obvious suspect, matters little.

### 6. Checking the likelihood against the LVK's

The LVK's GWTC-4.0 release includes 3962 samples of their hyperposterior for this model. With each
one it stores the log-likelihood their code computed, its variance, ξ, and every event's
contribution. That allows a check sample by sample: the same 153 events and the same injections,
put through this project's code.

| check, at the LVK's own samples | result |
|---|---|
| ln L, ours minus theirs (300 samples) | a constant (2966.4: constant factors the two codes keep differently) with a scatter of **0.70**; their ln L itself varies by 2.95 across the samples |
| detectable fraction ξ | ours/theirs = **1.0017** (90%: 1.0009–1.0033) |
| variance of the ln L estimate | 0.868 against 0.890 (medians) |
| population curves stored with their samples | p(m₁) agrees to 0.02% for the median sample (1.7% at the 95th percentile, deep in the low-mass taper), p(q) to 0.015%, spin magnitudes and tilts to rounding error |

**Event by event, the difference splits by observing run.** For the 69 events from O1–O3, the
per-event differences, summed, scatter by **0.21**. Redrawing our own 2000 samples per event gives
0.22, so these events agree to the Monte Carlo noise. For the 84 O4a events the scatter is **0.83**,
against 0.20 expected, and it grows with κ and β_q.

The GWTC-4.0 paper explains this in its Dataset section. While that work was in its final stages, the
LVK found a normalisation error in the PE likelihood: it made every O4a posterior slightly too sharp
(Talbot et al. 2025). The paper used the uncorrected samples; the public files hold the corrected
ones. Sharpening each O4a likelihood by 15% on our side brings the O4a scatter from 0.83 down to
0.71. Tilting each event towards nearby sources as well, by a factor (1 + z)^−1, brings it to
0.41. That second ingredient fits but is not understood. GWTC-5.0 used the corrected samples, as
this project does, so the comparison in section 7 is like for like.

**A reference answer without a sampler.** The LVK's samples cover the posterior. Weighted by
exp(ln L_ours − ln L_LVK), they become samples of *this project's* posterior: same prior, same
events, our likelihood, and no sampler involved. The effective sample size is 2606 of 3962; 32 of
their samples fall beyond our variance cut and drop out. This predicts how our GWTC-4.0 result
should differ from theirs: β_q higher by 0.24 of its 90% half-width, δ_m₂ lower by 0.20, κ higher
by 0.15, every other parameter within 0.1, and every interval within 6% of the LVK's width.

**The sampler has to reproduce that.** The first sampler, emcee (48 walkers, 6000 steps), found the
right medians (rms shift 0.11 half-widths) but not the widths: its 90% intervals came out 19% too
narrow for the typical parameter, and half as wide as they should be for μ₁, the location of the
10 M☉ peak. The reason is a tail of the posterior towards a lower, broader peak: μ₁ below 9 M☉,
σ₁ about 1.5 instead of 0.6, a cut-off m₁,low near 6.7 M☉. It holds 9.4% of the reference posterior
(the LVK's own samples: 9.7%) but only 2.3% of the chain. Walkers that left it rarely went back,
and running longer did not help. Importance sampling from a distribution fitted to the chain
failed too: the posterior is pressed against the variance cut, so 61% of that distribution's draws
land beyond it.

What works is **sequential Monte Carlo from the prior** (`refine.py`), finished by a long run of
exact moves. A thousand particles start spread over the whole prior (inside the variance cut). The
likelihood is then switched on gradually, as L^b with b rising from 0 to 1 in small steps; after
every step the particles are resampled and moved by Metropolis–Hastings steps. Early on, the
tempered posterior is broad and the tail is joined to the main peak, so particles settle in both;
as b grows, their weights hand the mass to wherever the full posterior puts it.

**Tempering alone left the tail too heavy.** 24% of the particles ended in it, not 9.4%, although
inside each region they matched the reference in all 20 parameters. While b is small the tail is
favoured, because it has about five times the main peak's prior volume. The weights then hand that
mass back only as fast as the moves let the particles follow, and here that was about two accepted
moves per particle per step. So `refine.py` ends with **240 more sweeps of Metropolis–Hastings
moves on the full posterior**. Such moves leave the posterior exactly unchanged: particles already
distributed as the posterior stay put, and any others drift towards it.

One trap on the way. Half of these moves are jumps proposed from a mixture of Gaussians fitted to
the particles. A mixture fitted to the very particles it moves overfits them, and particles then
leave thinly populated places too easily: on a test problem, a mode holding 9% of the posterior
shrank to 4% in 30 sweeps. In `refine.py` each tenth of the particles moves with a mixture fitted
to the other nine tenths, which keeps the moves exact. `test_physics.py` checks that this brings a
wrongly weighted mode back to its weight and leaves a rightly weighted one alone.

| GWTC-4.0, against the reference | after tempering | after 240 more sweeps | 1000 exact draws |
|---|---|---|---|
| share in the tail (μ₁ < 9 M☉); reference 9.4% | 24.0% | **10.5%** | ±1.0% |
| rms shift of the 20 medians, in 90% half-widths | 0.13 | **0.046** | 0.025 |
| 90% widths over the reference's: median (range) | 0.97 (0.80–1.85) | **1.01 (0.88–1.10)** | ±0.03 |

The polishing had not quite finished. The tail's excess shrank by a factor e every ~50 sweeps at
first, but only every ~150 by the end; m₁,low, the most sluggish parameter, had its range widened
from 0.80 to 0.88 of the reference's and was still widening (by 0.03 over the last 50 sweeps).

**The reference is not exactly this posterior either.** Two things limit it. First, our posterior is
pressed against the variance cut, and our variances come out 2% below the LVK's, so their samples
stop short of our wall: 31% of our particles lie within 5% of the cut (variance above 0.95),
against 18% of the reference's weight. No reweighting can put samples where their sampler never
went. Below 0.95 the reference is complete (the LVK's own variances there stay below their cut),
and there the medians agree to rms 0.038 (exact draws: 0.030). Second, the LVK's own sampler
(nested sampling) has errors that reweighting cannot fix. Given 60 of the same exact sweeps
(`validate.py --drift`), the reference sample itself moves, and in the direction ours went: its
medians drift by rms 0.042 from where they started (0.027 before the sweeps, the noise level),
δm₂'s by +0.10 half-widths (ours sits at +0.11), and m₁,low's range narrows to 0.94 (ours: 0.88).
Its tail share wanders between 8.1% and 9.9%, within the noise for 1000 particles.

So the two samples approach one posterior from opposite sides, and it lies between them. The
sampler error left in our particles is about 0.1 of a half-width in a median at most, and up to ~10%
in a width. One parameter does worse: μ₁, whose interval ends in the thin tail. Its width is 1.10
times the reference's in our particles and 0.92 times in the moved reference. All of this is small
against the posterior widths that the sections below read.

### 7. The mass spectrum of merging black holes

![The mass spectrum](figures/fig6_mass_spectrum.png)

The blue curve is the fit to GWTC-5.0's 259 binary black holes: how many mergers happen per unit
volume, time and primary mass, after correcting for what the detectors could see. It has three
parts.

**A sharp peak at 10 M☉.** It sits at μ₁ = **9.9 M☉** (90%: 9.3–10.3) and is only σ₁ = 0.8 M☉
wide (0.5–1.3). In the model's own terms it carries about half of all primaries (λ₁ = 0.52,
0.32–0.71), and **70%** of primaries are between 8 and 15 M☉ (61–78%). With GWTC-4.0's 153 events
the peak could still have been lower and broader: that was the tail of section 6, 9.4% of that
posterior. With 259 events, 2.2% is left. Below the peak, black holes switch on above
m₁,low = 4.5 M☉ (3.3–6.0).

**A low bump near 33 M☉, then a steep fall.** The second Gaussian sits at μ₂ = 32.7 M☉ (28.0–36.0)
and carries only about 5% of primaries (λ₂ = 0.047, 0.016–0.115). Near the same mass the power law
breaks (m_break = 38 M☉, 29–48) and steepens from m₁^−1.6 to m₁^−5.3: above the break, each
doubling of mass cuts the rate about 40-fold. The model has no gap built in, yet its population runs
out early: 99% of primaries are lighter than 48 M☉ (section 9).

**Partners of similar mass.** The mass-ratio distribution grows roughly in proportion to
q = m₂/m₁ (β_q = 0.99, 0.36–1.72): for a given primary, a partner of equal mass is about twice as
likely as one of half its mass.

**Against the GWTC-5.0 paper.** The same 259 events, the same injections and the same model, with
this project's code and sampler. Every published median agrees to within a quarter of its 90%
half-width; the largest difference between interval ends is α₁'s lower one (0.45 against 0.1). The
spin and rate numbers (section 8) agree too.

| GWTC-5.0, default model (median, 90%) | this project | GWTC-5.0 paper |
|---|---|---|
| α₁, slope below the break | 1.63 (0.45–2.50) | 1.5 (0.1–2.5) |
| α₂, slope above the break | 5.34 (3.83–6.75) | 5.4 (3.9–6.8) |
| m_break (M☉) | 38.1 (29.2–48.2) | 37.5 (29.6–48.3) |
| β_q, pairing by mass ratio | 0.99 (0.36–1.72) | 1.0 (0.4–1.8) |
| primaries with m₁ in 8–15 M☉ | 70% (61–78) | 72% (63–79) |
| α₂ > α₁ (the fall steepens above the break) | 99.9% | 99.6% |

**The ~10 and ~35 M☉ features, measured as the paper measures them.** A parametric model can only
make the shapes it is built from. So the GWTC-5.0 paper also fits PixelPop, which lets the rate float
freely in small mass bins, and quotes numbers that any fit can be measured by. The same numbers for
the default model:

| | default model, this project (GWTC-5.0) | default model, LVK samples (GWTC-4.0) | PixelPop (GWTC-5.0 paper) |
|---|---|---|---|
| primaries with m₁ in 8–15 M☉ | 70% (61–78) | 75% (64–83) | 60% (51–68) |
| highest p(m₁) between 25 and 40 M☉ | 30.8 M☉ (25.0–34.6) | 31.9 M☉ (25.0–34.9) | 29.0 M☉ (25.5–34.3) |
| p(30 M☉) / p(25 M☉) | 1.02 (0.81–1.46) | 1.04 (0.75–1.80) | 0.8 (0.5–1.5) |
| p(30 M☉) / p(40 M☉) | 2.18 (1.47–3.39) | 2.65 (1.48–5.07) | 2.2 (1.3–3.8) |
| d ln p / d ln m₁ from 40 to 60 M☉ | −6.4 (−7.7 to −5.1) | −5.7 (−7.4 to −4.1) | −3.8 (−5.2 to −2.5) |

Both kinds of fit see both features; the default model makes the first one more pronounced. Its 10 M☉
peak holds 70% of primaries, PixelPop's 60%. Up to 40 M☉ the two agree on the second feature: the rate
is about flat from 25 to 30 M☉ and halves by 40 M☉.

**Is the second feature a peak?** In the default model usually yes, but a low one. In 82% of its draws
the density has a separate maximum between 22 and 45 M☉. Counting the other draws as 1, it stands 1.2
times (1.0–2.5) as high as the dip before it. In 24% of the draws nothing between 25 and 40 M☉ rises
above the density at 25 M☉. PixelPop's ratio of 0.8 (0.5–1.5) between 30 and 25 M☉ leaves room for a
bump or a mere shoulder.

**Above 40 M☉ they part.** The default model falls as m₁^−6.4 and PixelPop as m₁^−3.8, and their 90%
ranges barely touch. The LVK's own samples of the default model fall about as steeply (GWTC-4.0:
−5.7), so this is the model's doing, not this project's: there, the slope is α₂ plus the falling edge
of the 33 M☉ Gaussian, while a model-free fit is tied to neither.

![All 20 hyperparameters](figures/fig8_hyperparameters.png)

All 20 hyperparameters, each within its prior range. σ₂, δm₁, δm₂, σ_t and ζ span most of their
ranges: the data say little about the width of the 35 M☉ peak, how sharply the population switches
on at low mass, or how the tilts split between their two parts.

### 8. Spins and the merger rate

![Spins and the merger rate](figures/fig7_spins_rate.png)

| GWTC-5.0, default model (median, 90%) | this project | GWTC-5.0 paper |
|---|---|---|
| spin magnitudes below 0.5 | 80% (76–84) | 80% (75–84) |
| spins tilted towards the orbit (cos t > 0) | 54% (50–59) | 54% (50–60) |
| merger rate at z = 0.2 (per Gpc³ per year) | 31.0 (25.5–37.0) | 30.4 (25.0–36.9) |
| κ, in R(z) ∝ (1 + z)^κ | 2.50 (1.82–3.17) | 2.5 (1.8–3.2) |

**Spins are small and point almost anywhere.** Four in five spin magnitudes are below 0.5, on a
scale where 1 is the maximum. The tilts lean only slightly towards the orbital axis: 54% of spins lie
within 90° of it, where an isotropic population would put 50%. The model's "aligned" part (a share
ζ = 0.67, 0.14–0.96, of all spins) is a broad bump centred at cos t = 0.3 (−0.1 to 0.9), not a tight
cluster along the axis. So in this model the effective spin χ_eff averages only 0.016 (−0.002 to
0.036), and 45% of binaries (38–51%) have χ_eff below zero. That share depends on the model: the two
fits in the GWTC-5.0 paper that describe χ_eff itself give 39% (32–46, a skewed Gaussian) and 36%
(30–42, PixelPop). With spins this small, most binaries' χ_eff is too close to zero for its sign to be
measured. Section 3's 40 confidently positive events, against 2 negative ones, are the clearest sign
of the lean.

**The rate.** The LVK quote it at z = 0.2, where it is best measured: **31 mergers per Gpc³ per
year** (25.5–37.0). A Gpc³ is a cube 3.3 billion light years on a side. The paper's model-free
PixelPop fit gives 32.8 (25.2–43.5). Going back in time, the rate grows as (1 + z)^2.5 (1.8–3.2),
about as fast as the cosmic star-formation rate, which rises roughly as (1 + z)^2.7 at low redshift
and peaks near z ≈ 2 (Madau & Dickinson 2014). Extrapolated to today, the rate is 19.6 per Gpc³ per
year (15.6–24.4). With GWTC-4.0's events alone, κ came out at 3.3 (2.4–4.2).

### 9. Who is in the gaps

![The gaps, event by event](figures/fig9_gaps.png)

**The lower gap (2.5–5 M☉).** Two objects sit in it with better than 90% probability. GW230529's
primary (3.5 M☉, 90% range 2.4–4.4) is most likely too heavy to be a neutron star, yet below the best
value of every black hole weighed by light (the lightest is GX 339-4, 4.1 M☉). GW190814's companion
(2.59 M☉, 2.48–2.70) is either the heaviest neutron star or the lightest black hole known. GW200115's
primary (5.9 M☉, 3.4–7.9) has a 29% chance of being in the gap. These numbers use the LVK's default
prior. So the gap is not empty, but it is sparsely populated. The GWTC-5.0 paper reaches the same
conclusion for the population as a whole: a model of all compact objects in which the gap can be
anything from full to empty (FullPop) rules out an empty one. Its depth parameter A, which would be
1 for a gap with nothing in it between 3 and 5 M☉, is below 0.88 at 99% credibility.

**The pair-instability gap (50–130 M☉): the count depends on the prior.** The LVK's samples are drawn
with a default prior that is flat in the detector-frame masses. It gives a 90 M☉ black hole as much
credit beforehand as a 40 M☉ one, although the fit of section 7 makes 40 M☉ primaries about 120 times
(60–260) more common per unit mass. For a well-measured mass that hardly matters. For a poorly
measured one it does, and most heavy events are poorly measured. So here is the question with both
priors. For the second, each event's samples are reweighted to the fitted population, averaged over
its hyperposterior:

| of the 259 binary black holes | default prior | fitted population as the prior |
|---|---|---|
| primary more likely inside the gap than not | 48 | **23** |
| secondary more likely inside than not | 5 | 6 |
| a component inside with more than 90% probability | 22 | **11** |
| both components inside with more than 90% probability | 0 | 1 |
| primaries above 50 M☉, adding up the events' probabilities | 50.5 | **23.9** |

- **GW190521 becomes the surest case.** With the default prior its primary is in the gap at 94%,
  because the posterior reaches past the upper edge. The population prior removes that reach: the two
  small islands of figure 2 drop from 6% of the samples to 0.04%. The primary comes down from 98 M☉
  (77–132) to **80 M☉** (69–99), and it is the one merger with *both* black holes in the gap at more
  than 90% (the secondary: 64 M☉, 95%).
- **GW231028_153006** is next: 81 + 65 M☉, with the primary in the gap at 99.9% and the secondary at
  86%.
- **GW231123 hardly moves.** Its primary (127 M☉) is either in the gap (65%) or above it (35%), and
  its secondary (113 M☉) is in it at 98%.
- **Others move, but stay inside.** GW190602_175927's primary, the surest case with the default prior,
  goes from 72 to 61 M☉ (99.8% to 98.6%). GW241127_061008's is well measured and goes only from 58 to
  56 M☉ (98% to 93%).
- **Poorly measured ones leave.** GW241116_151753's primary goes from 70 M☉ to 40 M☉ (28–55), and its
  probability of being in the gap from 79% to 11%.

18 merger remnants exceed 100 M☉ (default prior), up to GW231123's 222 M☉.

**Do the heavy events contradict the steep fall?** The model of section 7 has no gap built in, yet its
population runs out before the gap: 99% of primaries are lighter than **48 M☉** (90%: 44–53), only
**0.8%** (0.5–1.2%) are heavier than 50 M☉, and 0.04% heavier than 100 M☉. But heavy binaries are
heard across ten to twenty times the volume of light ones, so a few of them go a long way. The
injections, weighted to the fitted population, say how far: among 259 detections, **26** (19–34)
should have a primary above 50 M☉. The events add up to 24 with the population as the prior, and to 50
with the default one. So the steep fall and the detections agree, and the default prior makes the
heavy end of the catalogue look about twice as crowded as it probably is. The same events went into
the fit, so this is a check of consistency, not an independent test.

**What the GWTC-5.0 paper finds.** No clear evidence for a pair-instability gap in the primary masses:
the rate steepens, but runs on smoothly beyond 100 M☉. The secondaries thin out faster. In the
model-free fit their density falls as m₂^−7 (−9.7 to −4.6) between 40 and 60 M☉, and 99.9% of them lie
below 58 M☉ (48–97). The paper calls that a clear suppression, not a resolved edge.

**How could black holes get into the gap?** The leading idea, mergers of earlier remnants, should show
in the spins. A remnant spins at about 0.7 of the maximum, and in a star cluster it meets its next
partner at a random angle. The paper finds that the effective spins do change at a primary mass of
42 M☉ (35–54). Above it, part of the binaries spread over a broad range of χ_eff, with a half-width of
0.47 (0.24–0.62), as expected when a remnant merges with an ordinary black hole. That mass is
suggestively close to the gap's predicted lower edge, but the authors warn that uncertain stellar
physics makes a direct link difficult. The model fitted here has the same spins at all masses, so it
cannot show this.

---

## Caveats

- **The model shapes the answer.** The broken power law with two peaks is a parametric guess. The
  GWTC-5.0 paper's non-parametric fit (PixelPop) puts 60% of primaries between 8 and 15 M☉, against
  72% for the default model. Peaks, slopes and fractions are statements about this model.
- **The variance rule decides how narrow features get.** Near the variance limit, our estimate of the
  ln L variance runs about 2% below the LVK's (0.868 against 0.890 at their samples). So our sampler
  can go slightly deeper into narrow-peak solutions than theirs.
- **Event masses depend on the prior.** Unless stated otherwise, the figures and the single-event
  numbers use the LVK's default prior, flat in the detector-frame masses. Section 9 compares it with
  the fitted population as the prior; GW190521's primary then comes down from 98 to 80 M☉. That second
  answer inherits the shape of the population model.
- **Medians hide correlated posteriors.** m₁ and m₂ trade off along a line of constant chirp mass,
  and the mass ratio trades off against χ_eff. The contours in figure 2 show this; the dots do not.
- **Source-frame masses assume a cosmology** (Planck 2015, as in the LVK analyses). A 1% change in
  H₀ moves a source at z = 0.5 by about 0.3% in mass, negligible here.
- **Waveform systematics.** For the heaviest events the waveform models disagree. GW231123's primary
  is 128 M☉ with NRSur7dq4 and 137 M☉ in GWOSC's summary.
- **The crude selection correction is crude.** It weights each event by the VT at its median chirp
  mass, ignoring mass ratio, spins and the growth of the merger rate, and is labelled approximate
  throughout. Section 5 shows what that does to the heavy tail.
- **The black holes weighed by light are no fair sample either.** Section 1 corrects the mergers for
  selection, not the X-ray binaries, whose discovery depends on outbursts and companions.
- **Horizons are statistical.** They are binned, reweighted to a reference population and normalised
  to loud nearby sources. A different normalisation choice moves them by 5–10%.
- **Sampling.** emcee gave intervals 20–50% too narrow (section 6). The final samples come from
  sequential Monte Carlo finished by 240 sweeps of exact moves, checked against a sampler-free
  reference on GWTC-4.0 only. There the medians agree to within 0.11 of a 90% half-width (rms
  0.046) and the widths to within 12% (m₁,low the worst). The reference itself is off by similar
  amounts, for μ₁'s width in the opposite direction (1.10 against 0.92). For GWTC-5.0 no such
  reference exists. The method is trusted because it passed on GWTC-4.0, and GWTC-5.0's particles
  were steadier while being polished: the μ₁ < 9 tail held 2% throughout, and over the last 60 sweeps
  the medians moved by 0.04 half-widths (rms). With 1000 particles, medians and interval edges also
  carry a sampling noise of a few per cent of the interval width.

## Corrections to the atlas spec

- "After ~218 detected mergers": GWTC-5.0 (26 May 2026) took the cumulative GWOSC list to **391
  candidates**. 267 have FAR below 1 per year, and **259** of those are the binary black holes of the
  GWTC-5.0 population study.
- "GW190521 85 + 66 M☉": those are the discovery paper's numbers. The GWTC-2.1 reanalysis used by the
  population papers gives **98 + 57 M☉** (90% ranges 77–132 and 27–84), remnant 147 M☉.
- "GW231123 ~225 M☉ total": with NRSur7dq4 the total is **237 M☉** (204–259) and the remnant
  **222 M☉** (191–244). The discovery paper gives 190–265 M☉ for the total.
- "GW230529 primary 2.5–4.5 M☉": confirmed, 3.7 M☉ (2.5–4.5) in GWOSC's summary. The high-spin
  posterior samples used in section 9 give 3.5 M☉ (2.4–4.4).
- The atlas wanted the ~10 and ~35 M☉ features checked against the LVK papers: see results, section 7.

## Reproduce

```bash
cd 75-black-hole-population
../.venv/bin/python fetch_data.py     # ~8 GB over the network, 1-2 hours; 3.3 GB kept
../.venv/bin/python run.py --offline  # validation, the samplers (hours, resumable), analysis, figures, explorer
../.venv/bin/python test_physics.py   # checks of the model, cosmology, selection, reweighting and samplers
```

`run.py` runs the sequential Monte Carlo for both catalogues and the reference-drift check of section
6 when they are not cached; an interrupted run carries on from its last checkpoint. The emcee chains
of section 6 are a comparison only: `run.py --offline --emcee` adds them (hours more).

Timings on a shared 16-core machine, under load from other jobs: downloads 1–2 hours; the samplers
5.6 hours for GWTC-4.0 (2.5 tempering, 3.1 polishing) and 7.8 hours for GWTC-5.0 (4.5 and 3.3); the
reference-drift check 32 minutes; our likelihood at the LVK's 3962 samples 3 minutes. With those
cached, `run.py --offline` takes one to two minutes, and `--refresh`, which recomputes every analysis
step, six.

## Files

| File | Role |
|---|---|
| `config.py` | paths, data sources, event selection, sampler settings |
| `remote.py` | rate-limited downloads, byte ranges, a file object that lets h5py read over HTTP |
| `fetch_data.py` | downloads with a provenance manifest |
| `pe_samples.py` | posterior samples of every merger, read out of the LVK releases |
| `events.py` | the GWOSC catalogue and the LVK's event lists |
| `catalogue.py` | per-event summaries; neutron stars and black holes weighed by light |
| `injections.py`, `sensitivity.py` | the injection campaigns; detection probability, horizons, VT, detector networks |
| `cosmology.py` | Planck 2015 distances |
| `population.py` | the population model and hierarchical likelihood (numba) |
| `inputs.py` | per-sample arrays for the likelihood |
| `validate.py` | our likelihood against the LVK's, sample by sample; the samplers against the reweighted LVK samples |
| `infer.py` | the emcee sampler (section 6's comparison; `run.py --emcee`) |
| `refine.py` | sequential Monte Carlo from the prior, then polishing sweeps: the final hyperposterior samples |
| `ppd.py` | population curves and rates from hyperposterior samples |
| `literature.py` | published LVK numbers (answer keys only) |
| `analysis.py` | everything behind the README's numbers → `data/results.json` |
| `figures.py`, `plotstyle.py` | the figures |
| `explorer.py` | the offline interactive page |
| `run.py` | end to end, with a printed summary |
| `test_physics.py` | checks against independent calculations |

## Credits

Gravitational-wave data: the LIGO Scientific Collaboration, the Virgo Collaboration and the KAGRA
Collaboration, through GWOSC and Zenodo (GWTC-2.1, GWTC-3, GWTC-4.0, GWTC-5.0 and their population and
sensitivity releases). Population model and likelihood: the GWTC-4.0 and GWTC-5.0 population papers
(arXiv:2508.18083, 2605.27226); Mandel, Farr & Gair 2019; Talbot & Golomb 2023 for the variance rule.
Neutron-star masses: P. Freire (MPIfR). Samplers: sequential Monte Carlo after Del Moral, Doucet &
Jasra 2006; emcee (Foreman-Mackey et al. 2013) for the comparison.
