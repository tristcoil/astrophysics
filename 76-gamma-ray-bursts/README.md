# C6 — Two kinds of cosmic explosion: gamma-ray bursts in Fermi GBM

**About once a day a flash of gamma rays arrives from a random direction. For a few seconds it can
outshine every other gamma-ray source in the sky. Where do these bursts come from: our own Galaxy,
or the far universe? Their durations suggest two kinds. Is that real? And how much energy does a
burst release?**

This project downloads the catalogue of every gamma-ray burst that Fermi's Gamma-ray Burst
Monitor (GBM) detected from July 2008 to 30 November 2026: 4,433 bursts. It adds the final
catalogue of GBM's predecessor BATSE (2,702 bursts, 1991–2000), the Swift team's burst table and
Jochen Greiner's table of burst redshifts. It then does six things:

- fits the distribution of burst durations in four samples and asks where the two kinds divide;
- compares their spectra;
- builds GBM's sky exposure from Fermi's recorded positions, since GBM publishes none;
- runs BATSE's isotropy tests on both instruments, reproducing BATSE's published table exactly;
- re-runs the 1990s argument from the brightness distribution, with a toy model of a giant
  Galactic halo;
- matches redshifts to 224 GBM bursts, compares the distances of short and long bursts, and
  computes their energies.

**The answers:**

- **Two kinds, in every instrument.** On a logarithmic axis, burst durations (T90) form two humps
  in all four samples, and two log-normal components fit them. The point where a burst is equally
  likely to belong to either ("equal odds") is:

  | Sample | Equal odds |
  |---|---|
  | GBM, first ten years | **4.0 s** (bootstrap range 3.5–4.7 s); von Kienlin et al. (2020) fitted the same bursts and found 4.2 s |
  | GBM, all 18 years | 3.6 s |
  | BATSE | 5.1 s |
  | Swift | 4.1 s |

  The fitted curve's lowest point, the *dip*, is at 1.9 s (GBM, ten years), 1.6 s (GBM, all) and
  3.4 s (BATSE). The traditional dividing line of 2 s is a convention near the dip, not a fitted
  crossover. Short bursts make up 23% of GBM's bursts, 33% of BATSE's and 17% of Swift's. Each
  instrument's energy band and sensitivity decide how many it catches.
- **Short bursts are harder.** A larger share of their energy comes out at high photon energies.
  HR32 is the energy a burst releases at 100–300 keV divided by the energy at 50–100 keV. Its
  median is 3.6 for short bursts and 2.1 for long ones in GBM (from each burst's fitted spectrum),
  and 5.4 and 2.6 in BATSE (from its channel fluences).
- **Spread evenly over the sky.** If bursts came from the Milky Way's disc, or from a halo the
  size of the visible Galaxy, they would crowd toward the Galactic plane or its centre. GBM's
  4,433 bursts do neither:
  - The dipole toward the Galactic centre is ⟨cos θ⟩ = +0.001. An isotropic sky seen through
    GBM's exposure is expected to give −0.008 ± 0.009.
  - The Galactic-plane quadrupole is ⟨sin² b⟩ − ⅓ = +0.001, against −0.003 ± 0.005 expected.
  - The exposure model includes GBM's lower sensitivity near the Earth's limb. With it, none of
    eight statistics is more than 1.8σ from isotropy.

  For BATSE's 1,637 bursts we reproduce the published isotropy table (Paciesas et al. 1999,
  Table 8) exactly.
- **About once a day.** GBM detected 0.66 bursts a day. It cannot see a direction while the Earth
  hides it or while GBM is switched off in the South Atlantic Anomaly. Allowing for that gives 1.1
  bursts a day over the whole sky. Including GBM's lower sensitivity near the Earth's limb, it is
  1.3 a day, about 460 a year bright enough for GBM (2% fewer if part of that loss is blurred
  positions; section 4). BATSE, with much bigger detectors, saw 0.81 a day, which is 1.7 a day
  over the whole sky.
- **Too few faint bursts.** Bursts spread uniformly through ordinary space would have a
  brightness distribution N(>P) ∝ P^−3/2. Only GBM's brightest long bursts follow it: the slope is
  1.41 ± 0.13 above 20 photons cm⁻² s⁻¹, but it falls to 0.71 above 0.5. BATSE's ⟨V/Vmax⟩ is
  0.322 ± 0.008, where ½ is expected. Together with isotropy, this meant that we sit at the centre
  of a population that has an edge. In the 1990s that left two pictures: a giant halo around the
  Milky Way, or the whole universe.
- **A giant Galactic halo only just fits.** In a toy model (labelled MODEL), the Milky Way has a
  burst-emitting halo and so does the Andromeda galaxy. Only 19 of 3,321 model halos pass all four
  BATSE tests: cores 36–77 kpc in radius, seen 346–477 kpc deep. Redshifts ruled the halo out in
  1997.
- **Short bursts are nearer.** 690 bursts have spectroscopic redshifts:
  - The 623 long bursts have a median z = 1.75. Their light left 10.1 billion years ago, when the
    universe was 3.7 billion years old.
  - The 67 short bursts have a median z = 0.55 (5.6 billion years ago). For the 61 that Swift
    triggered on it is 0.60; Fong et al. (2022) found 0.64.
  - A Kolmogorov–Smirnov test gives p = 3 × 10⁻¹⁷ that both come from the same distribution.

  GRB 221009A, the brightest burst ever recorded, was close: only 14 of the 623 long bursts
  (2.2%) are nearer. It was also one of the most energetic.
- **Several times the Sun's rest-mass energy.** If they shone equally in all directions, GBM's
  bursts with redshifts would have released between 3.2 × 10⁴⁶ erg (GRB 170817A, from the
  neutron-star merger GW170817) and 5.5 × 10⁵⁴ erg (GRB 160625B), 3.1 times the Sun's mc².
  GRB 221009A, measured by Konus-Wind because it saturated GBM, reached 1.2 × 10⁵⁵ erg: 6.7 times.
  Real bursts are narrow jets, so the true energies are 10–1000 times smaller. More energetic
  bursts peak at higher photon energies (the Amati relation). For long bursts:
  - A fit allowing for scatter gives E_peak ∝ E_iso^0.27±0.04.
  - The symmetric bisector of the two regressions gives E_iso^0.58±0.06.
  - These two bracket the published slopes of 0.43–0.57.

  GRB 170817A lies 4.4σ off the long-burst relation, as short bursts do. GRB 211211A and
  GRB 230307A were mergers that lasted tens of seconds, yet they sit on it.

**Found along the way:**

1. **A variance column read as a width.** In von Kienlin et al. (2020), the two-Gaussian fit's "σ"
   column holds *variances*. Read that way, their parameters give an equal-odds crossover of
   4.16 s, matching the 4.2 s they quote. Read as widths, they give 7.9 s.
2. **BATSE's isotropy table needs two bursts the final catalogue dropped.** Paciesas et al. (1999)
   Table 8 is reproduced exactly only with the 1,635 bursts of the final 4B list plus triggers 2463
   and 2464. Those two are still in HEASARC's copy of the 4B catalogue: 1,637 bursts in all.
3. **Placeholder spacecraft positions.** Seven triggers from June–August 2009 record Fermi's
   position as exactly (0°, 0°) in HEASARC's trigger table. They are placeholders: two of them put
   the burst behind the Earth. The table's descriptions of the latitude and longitude columns are
   swapped, but the values match the column names. Read that way, none of the 4,357 triggers with
   a Fermi position falls inside the South Atlantic Anomaly, where GBM is switched off.
4. **Who localized a burst depends on where it was.** Fermi's other instrument, the LAT, looks
   out around Fermi's zenith. Bright bursts it can see are often localized by the LAT, or then by
   Swift's X-ray telescope, and so drop out of a "GBM-localized" sample. Among the 660 bright
   bursts, 43–62% of those within 100° of the zenith have positions from other instruments,
   against 24% at 100–120°, near the Earth's limb. Measured on GBM-localized bursts only, the
   detection efficiency of bright bursts therefore appears to *rise* 1.5× toward the limb.
   Measured on all bursts, it is flat (1.07 ± 0.12 at 100–110°).
5. **Swift's Sun constraint shows up in GBM's own positions.** Swift cannot point within 46° of
   the Sun, which always lies on the ecliptic. Bursts that Swift localized therefore avoid the
   ecliptic: their ecliptic quadrupole is +2.8σ and their Bingham axis lies 71° from the ecliptic
   plane. The bursts GBM localized itself are what remains, so they are richer toward the
   ecliptic: −3.3σ, with a Bingham quadrupole of +4.2σ. The full sample shows neither (−1.7σ and
   +1.1σ).
6. **The Amati slope depends on GBM's choice of spectral model.** For 26 long bursts, GBM's best
   fit is a Band function; they give a slope of 0.70 ± 0.11 with 0.20 dex of scatter. For 107
   bursts the best fit is a Comptonized spectrum; they give 0.30 ± 0.04 with 0.30 dex. The Band
   bursts are also the brightest, so model choice and brightness are tangled together.
7. **The crossover depends on the shape assumed for each hump.** With two skew-normal components
   instead of Gaussians, the crossover moves to 2.5 s (GBM, ten years), 2.0 s (GBM, all), 5.8 s
   (BATSE) and 0.65 s (Swift). BIC prefers the Gaussians for GBM and BATSE (by 8–13), but not for
   Swift: there, Swift's apparent third component disappears, because two skewed humps fit as well
   as three Gaussians (ΔBIC −0.2).
8. **Redshift tables disagree.** 388 bursts have a spectroscopic redshift in both Greiner's and
   Swift's tables, and for 11 of them the two differ by more than 1% of (1 + z). Some differ by a
   factor of 4: GRB 060512 is listed at 2.1 and 0.4428, GRB 070521 at 2.0865 and 0.553.
9. **…and name bursts differently.** Greiner drops the letter of a burst that had its day to
   itself (GRB 050525 for Swift's GRB 050525A), and marks short bursts and X-ray flashes by
   appending S or X to the name. Joined by name alone, the two tables count 25 bursts with
   redshifts twice. Read carelessly, "090510S" becomes a burst with the letter S, and 45 short
   bursts lose their mark. Swift's table also lists tentative redshifts and limits as plain
   numbers, saying so only in the comment.

## Results

### 1. Two humps in every instrument

![Duration histograms of GBM, BATSE and Swift with two-component fits](figures/fig1_durations.png)

**T90** is the time in which a burst delivers the middle 90% of its counts, from 5% to 95%. On a
logarithmic axis, every instrument's durations show two humps: a small one around 1 s and a big
one around 30 s. Each sample is fitted by maximum likelihood with a mixture of two log-normal
components (Gaussians in log T90).

| Sample | Bursts | Short (fit) | Equal odds [16–84%] | Dip [16–84%] | Median short / long | 3rd component ΔBIC |
|---|---|---|---|---|---|---|
| GBM, first ten years (2008–2018) | 2,356 | 24% | 4.0 s [3.5–4.7] | 1.9 s [1.8–2.3] | 1.0 / 29 s | +18 |
| GBM, 2008–2026 | 4,432 | 23% | 3.6 s [3.3–4.0] | 1.6 s [1.6–1.9] | 0.94 / 27 s | +17 |
| BATSE, 1991–2000 | 2,037 | 33% | 5.1 s [4.5–5.9] | 3.4 s [3.1–3.7] | 0.81 / 35 s | +13 |
| Swift BAT, 2004–2026 | 1,638 | 17% | 4.1 s [1.9–6.0] | none | 1.7 / 46 s | −22 |

- **Equal odds and dip.** "Equal odds" is where the two weighted components cross: a burst that
  long is equally likely to belong to either. The dip is the lowest point of the fitted curve,
  between the humps.
- **Uncertainties** come from 300 bootstrap resamplings of the bursts. In 99 (GBM, ten years) and
  132 (GBM, all) of the 300 resamplings the fitted curve has no dip at all (Swift: 223), so the dip
  ranges describe only the resamples that have one.
- **ΔBIC.** BIC = −2 ln L + k ln n rewards a better fit and charges for each extra parameter.
  ΔBIC = BIC(3) − BIC(2) > 0 means a third component is not worth its parameters.

**Comparison with the published fit.** von Kienlin et al. (2020) fitted GBM's first ten years.
Read correctly, their parameters give a crossover of 4.16 s; they quote 4.2 s. They count 532
bursts below the crossover and 395 below 2 s, out of 2,353 with T90. We count 520 below our 4.0 s
and 395 below 2 s, out of 2,356. Each burst's T90 has a measurement error. Allowing for it
("extreme deconvolution") narrows the short component (from 0.61 to 0.48 dex for GBM's first ten
years) and leaves the long one as it was. It moves the crossover to 3.4 s (GBM, ten years), 3.0 s
(GBM, all) and 4.95 s (BATSE).

**Instruments differ.** Swift's BAT works at 15–150 keV. GBM measures durations at 50–300 keV,
and BATSE in all four of its energy channels, above about 20–25 keV. In a softer band, long bursts
last longer and short ones are harder to detect. Swift's short fraction is the smallest (17%), its
long hump the longest (46 s), and its fitted curve has no dip.

**A third component?** BIC favours three Gaussians for Swift (ΔBIC −22: medians 0.29, 25 and 90 s,
weights 7%, 66% and 27%) but not for GBM or BATSE. Swift's long hump is not symmetric, though.
Two *skewed* components fit Swift much better than two Gaussians (ΔBIC −22) and as well as three
(ΔBIC −0.2). For GBM and BATSE the skewed pair fits worse than two Gaussians once its extra
parameters are charged for (ΔBIC +13, +13 and +8), so there it is a test of the assumption, not a
better model. It shows how much "the crossover" depends on the shape assumed: 2.5 s and 2.0 s for
GBM, 5.8 s for BATSE and 0.65 s for Swift. Bromberg et al. (2013) modelled the duration distribution
of collapsing stars instead and found that collapsars and other bursts are equally likely at
1.7 s for GBM, 3.1 s for BATSE and 0.8 s for Swift. For GBM and BATSE those values are close to
our dips.

### 2. Short bursts are harder

![Hardness ratio against duration for GBM and BATSE](figures/fig2_hardness.png)

Kouveliotou et al. (1993) found that BATSE's short bursts are *harder*: relatively more of their
energy comes out at high photon energies. It was the main evidence that the two humps are two
kinds of burst, not one kind spread out.

- **How hardness is measured.** GBM's catalogue gives each burst's best-fitting spectrum.
  Integrating it over 100–300 keV and over 50–100 keV gives the hardness ratio HR32 as a ratio of
  energies. For BATSE, the catalogue's fluences in channel 3 (100–300 keV) and channel 2
  (50–100 keV) give the same ratio.
- **Medians, short / long:** 3.62 / 2.14 for GBM (3,970 bursts with a spectral fit), and
  5.43 / 2.63 for BATSE (1,881). Duration and hardness are anti-correlated: Spearman's ρ is −0.26
  for GBM and −0.34 for BATSE.

**A third group?** A Gaussian mixture in the (log T90, log HR32) plane prefers three groups for
GBM by a wide margin (ΔBIC −240), and for BATSE barely (−1). In both, the third group splits the
long bursts in two:

| | Shorter, softer part | Longer, harder part |
|---|---|---|
| GBM | 35% of all bursts, 13 s, HR 1.7 | 48%, 40 s, HR 2.3 |
| BATSE | 28%, 12 s, HR 2.3 | 48%, 49 s, HR 2.7 |

Faint long bursts would look like the shorter, softer part. Their tails are lost in the noise,
which shortens their T90, and faint bursts tend to be softer. So the third group may describe the
shape of the long-burst population rather than a third kind of burst. The "intermediate class" has
been argued about since the 1990s.

**Spectral models affect hardness.** GBM fits 2,676 of the 3,970 bursts with a Comptonized
spectrum (a power law with an exponential cut-off) and 825 with a plain power law. A power law is
chosen when a burst is too faint to show any curvature, and those fits give a narrow range of HR32
(10–90%: 1.8–3.0). The third group survives
with the Comptonized fits alone (ΔBIC −135).

### 3. The sky

![Sky maps of GBM and BATSE bursts in Galactic coordinates](figures/fig3_sky.png)

Each dot is a burst, in Galactic coordinates with the Galactic centre in the middle. A population
in the Milky Way's disc would crowd along the horizontal midline. A halo around the Galaxy would
crowd toward the centre, because we sit 8 kpc from it. Neither happens. The grey shading is each
instrument's exposure: how much of the time each direction was in view.

- **GBM:** ⟨cos θ⟩ = +0.001 (expected −0.008 ± 0.009 for an isotropic sky through GBM's effective
  exposure) and ⟨sin² b⟩ − ⅓ = +0.0010 (expected −0.0033 ± 0.0045).
- **BATSE 4B:** −0.025 (expected −0.008 ± 0.014) and −0.0008 (expected −0.0045 ± 0.0073).

**Position accuracy.** GBM's own positions are rough: the median statistical error is 5.2° (90%
of bursts between 1.0° and 16.7°), plus about 3.7° of systematic error. That is fine for
statistics over the whole sky and useless for finding a host galaxy. Of the 4,433 positions, 3,442
are GBM's own. The rest come from Swift (652: XRT 316, BAT 283, unspecified 53), the LAT (180),
the Interplanetary Network (78), INTEGRAL (27), MAXI (23), SVOM (11) and others.

### 4. Where GBM can see

![GBM's exposure, its sensitivity near the Earth's limb, and the declinations of the bursts](figures/fig4_exposure.png)

GBM watches the whole sky not blocked by the Earth. Two things blind it:

- **The Earth.** From 490–570 km up, the Earth and 70 km of atmosphere cover a circle about 69°
  in radius, a third of the sky.
- **The South Atlantic Anomaly (SAA).** There, trapped particles swamp the detectors and GBM is
  switched off: 13% of the time.

GBM publishes no exposure map, so we measure one. Fermi's position history records the
spacecraft's position, and whether it is in the SAA, every second. We read one record a minute for
90 days, spread 73 days apart over 18 years, and add up how long each declination circle was in
view.

The sky-averaged exposure is 0.59: each direction is in view 59% of the time. Fermi's orbit is
inclined about 26° to the equator, so the Earth hides the celestial equator more often than the
poles: the exposure is 0.54 at the equator and 0.68–0.74 at the poles. The north pole sees more
than the south because the SAA, where GBM is off, lies in the south. An idealized circular orbit
with the same inclination, altitude and SAA reproduces the measured exposure to 0.003. The
sky averages of single days range from 0.580 to 0.607.

**Sensitivity near the limb (middle panel).** A burst near the Earth's limb is seen through the
detectors' sides, so faint ones are missed. Assume the sky is isotropic; then the number of bursts
per unit solid angle at each angle from Fermi's zenith measures the relative detection efficiency
there. Bright bursts (peak flux ≥ 5 photons cm⁻² s⁻¹) are detected equally well everywhere.
Faint ones (< 1.5) are detected only half as often at 100–110° from the zenith as within 60° of
it. Folding this efficiency into the geometry gives the **effective exposure**, sky average 0.52.

**Position errors blur the limb.** A position error moves a burst's apparent angle from the
zenith. Away from the limb this averages out, but at the limb bursts are pushed past it and none
come back, so the last bins look emptier than they are. We simulate isotropic bursts, each moved
by one of the real bursts' quoted errors (GBM's own plus the 3.7° systematic). Corrected for that,
faint bursts at 100–110° are detected 0.68 as often as near the zenith, not 0.54 (dashed line).
This is an upper bound. The same simulation predicts that 2.5% of the faint bursts should appear
more than 1° behind the Earth, but only 1.6% do, so the quoted errors overstate the blur. The
truth lies between 0.54 and 0.68, each uncertain by ±0.04 from the number of bursts. With the
corrected efficiency the sky average is 0.53, and the isotropy results barely move (section 5).

**Right panel.** It compares the declinations of all bursts with the exposure:

| Exposure model | χ² for 19 degrees of freedom | p |
|---|---|---|
| Geometric | 29.2 | 0.06 |
| Effective | 21.2 | 0.32 |
| Uniform | 31.3 | 0.04 |

GBM's exposure varies by only ±15%, so even a uniform one nearly fits.

### 5. Isotropy, statistic by statistic

![Eight isotropy statistics against simulated isotropic skies](figures/fig5_isotropy.png)

These are BATSE's statistics (Briggs et al. 1996). Each one has an expected value and a spread for
an isotropic sky seen through the instrument's exposure, found from 4,000 simulated skies. The
table gives observed − expected, in units of that spread:

| Statistic | GBM, geometric exposure | GBM, effective exposure | GBM, RA scramble | BATSE 4B |
|---|---|---|---|---|
| ⟨cos θ⟩, dipole toward the Galactic centre | +0.93σ | +1.05σ | +0.78σ | −1.18σ |
| ⟨sin² b⟩ − ⅓, Galactic-plane quadrupole | +1.37σ | +0.94σ | +0.79σ | +0.51σ |
| Watson W, dipole in any direction | −0.87σ | −0.99σ | −0.64σ | −0.13σ |
| Bingham B, quadrupole about any axis | −2.09σ | −0.47σ | +1.06σ | −0.40σ |
| ⟨sin δ⟩, equatorial dipole | −0.48σ | −0.73σ | — | +0.42σ |
| ⟨sin² δ⟩ − ⅓, equatorial quadrupole | −3.11σ | −0.84σ | — | +0.15σ |
| ⟨cos φ⟩, dipole toward the Sun | −1.36σ | −1.38σ | −1.25σ | +1.34σ |
| ⟨sin² β⟩ − ⅓, ecliptic quadrupole | −3.47σ | −1.77σ | −1.70σ | +0.13σ |

**Three nulls.**

- **Geometric exposure** (Earth and SAA). The bursts are less concentrated toward the poles than it
  predicts: the equatorial and ecliptic quadrupoles are 3.1σ and 3.5σ low (top right panel).
- **Effective exposure**, which adds the measured loss of faint bursts near the limb. This removes
  most of the discrepancy, and every statistic is then within 1.8σ. With the limb efficiency
  corrected for position errors instead (section 4), the four moments ⟨cos θ⟩, ⟨sin² b⟩ − ⅓,
  ⟨sin δ⟩ and ⟨sin² δ⟩ − ⅓ are +1.0σ, +1.0σ, −0.7σ and −1.2σ.
- **RA scramble.** The right ascensions are shuffled among the bursts. This needs no exposure
  model at all, since GBM's exposure depends on declination alone, but it cannot test the
  declination moments.

**Galactic tests.** Both Galactic statistics are well inside 2σ for GBM and for BATSE. The bottom
right panel shows GBM's ⟨cos θ⟩ among the simulated skies.

**Subsamples:**

- **Long bursts** (3,686), effective null: all within 1.5σ.
- **Bright bursts** (672), geometric and RA-scramble nulls: all within 0.9σ.
- **Short bursts** (746) give the largest remaining signal: five results with p < 0.05 under the
  effective and RA-scramble nulls.
  - The Galactic-plane quadrupole is +2.3σ (effective, p = 0.03) and +2.2σ (RA scramble): an
    excess toward the Galactic *poles*, the opposite of a disc population.
  - The ecliptic quadrupole is −2.1σ and −2.2σ: an excess toward the ecliptic, the same sign as in
    GBM's own positions (item 5 of *Found along the way*). 81% of short bursts have only a GBM
    position, against 77% of long ones.
  - With the RA-scramble null, the Bingham quadrupole is +3.5σ (p = 0.007), about an axis at
    RA 332°, Dec −46°.

  BATSE's 497 short bursts show neither the Galactic-plane excess nor the Bingham quadrupole
  (+1.3σ and −0.1σ).

**How many tests?** The isotropy section of `data/results.json` holds 122 tests: eight
statistics, seven samples and up to three nulls. Of these, 17 give p < 0.05, where chance alone
would give about 6. Eleven of the 17 use the geometric null, which is known to be incomplete, or
GBM's own positions, which are biased (item 5 of *Found along the way*). The other six are the
five short-burst results above and a +2.2σ dipole toward the Sun in BATSE's full catalogue. A 3σ
result in one subsample out of 122 tests, not confirmed by the other instrument, is not evidence
of anything.

### 6. Too few faint bursts

![Brightness distributions of GBM and BATSE bursts](figures/fig6_brightness.png)

**The −3/2 law.** Suppose bursts are spread uniformly through ordinary (Euclidean, unexpanding)
space. Twice as far away, a burst is four times fainter, and there is eight times as much space.
So the number of bursts brighter than a peak flux P goes as N(>P) ∝ P^−3/2, whatever mixture of
luminosities they have. Ten times fainter means 31.6 times more bursts.

**Left and middle panels.** Faint bursts fall short of this. The slope α in N(>P) ∝ P^−α, measured
above each flux, is:

| Sample | Above 20 | Above 10 | Above 5 | Above 2 | Above 0.5 |
|---|---|---|---|---|---|
| GBM long (1.024-s peak flux) | 1.41 ± 0.13 | 1.29 ± 0.08 | 1.23 ± 0.05 | 1.01 ± 0.03 | 0.71 ± 0.01 |
| GBM short (64-ms peak flux) | 1.36 ± 0.22 | 1.36 ± 0.14 | 1.35 ± 0.08 | 1.02 ± 0.04 | 0.47 ± 0.02 |

Fluxes are in photons cm⁻² s⁻¹. GBM's trigger threshold causes part of the faint-end shortfall,
but the slope is already below 3/2 at 10 photons cm⁻² s⁻¹, where GBM detects nearly every burst.

**V/Vmax (right panel)** asks the same question one burst at a time. C_max is a burst's peak count
rate and C_min the rate that would just have triggered the detector. Then (C_max/C_min)^−3/2 is the
fraction of the volume in which the burst could have been seen that lies nearer than the burst
itself. For a uniform population it averages ½.

| BATSE sample | ⟨V/Vmax⟩ | Bursts |
|---|---|---|
| All | 0.322 ± 0.008 | 1,309 |
| Long bursts (1.024 s) | 0.300 ± 0.009 | 887 |
| Short bursts (64 ms) | 0.372 ± 0.018 | 256 |
| The 4B catalogue alone | 0.328 ± 0.010 | 899 |

Paciesas et al. (1999) found 0.330 ± 0.010 for the 4B catalogue (911 bursts). Short bursts are
closer to ½: BATSE saw less deep into their population.

**What it meant.** Isotropy plus too few faint bursts means we are at the centre of a spherical
population whose density falls off, or whose edge we can see. In the early 1990s that left two
candidates: an enormous halo around the Milky Way, or the universe itself. In the universe, the
"edge" is the redshift: distant bursts are dimmed and slowed by the expansion, and there was less
time for them to form.

### 7. MODEL: could the bursts come from a giant halo around the Milky Way?

![A toy Galactic-halo model against BATSE's numbers](figures/fig7_halo_model.png)

This is a toy model, not a fit, labelled MODEL in the figure:

- Standard-candle bursts fill a halo whose density falls as 1/(r_c² + r²) around the Galactic
  centre, 8.2 kpc from the Sun. An identical halo surrounds M31, the Andromeda galaxy, 765 kpc
  away.
- BATSE sees them through its 4B exposure, out to the depth d_max at which it stops detecting them.
- A grid of 41 core radii r_c (1–400 kpc) and 81 depths (5–3,000 kpc) is tested against four of
  BATSE's numbers, each at 2σ: the Galactic dipole, the Galactic quadrupole, the dipole toward
  M31, and ⟨V/Vmax⟩.

**How the tests constrain the halo.**

- **Shallow:** BATSE sees a small sphere around the Sun. That is isotropic, but V/Vmax is ½.
- **Deeper:** the falling density brings V/Vmax down. The Sun's 8-kpc offset then shows up as a
  dipole toward the Galactic centre, unless the core is large.
- **Deeper still, to M31's distance:** Andromeda's halo appears as a second dipole.

Each test alone allows many halos (768, 1,839, 1,060 and 451 of the 3,321). Only **19** pass all
four: cores of 36–77 kpc seen 346–477 kpc deep. A halo bigger than the visible Galaxy, but small
enough that Andromeda's halo stays hidden, survived until 1997. Then afterglow spectra put the
bursts billions of light-years away.

### 8. Short bursts are nearer

![Redshift distributions of long and short bursts](figures/fig8_redshifts.png)

In 1997, BeppoSAX caught X-ray afterglows quickly enough for optical telescopes to follow. GRB
970508's spectrum showed absorption lines at z = 0.835, and the bursts were cosmological.

**Our sample.** 690 bursts have spectroscopic redshifts, from afterglow or host-galaxy spectra:
686 from Greiner's table and 4 more from Swift's.

| Class | Bursts | Median z (middle half) | Beyond z = 2 | Highest |
|---|---|---|---|---|
| Long | 623 | 1.75 (0.99–2.69) | 44% | z = 8.26 |
| Short | 67 | 0.55 (0.37–0.91) | 4% | z = 2.61 |

The 61 short bursts that Swift triggered on have a median of 0.60; Fong et al. (2022), whose
sample is mostly Swift's, found 0.64. Long bursts that Swift triggered on have a median of 1.92
(441 bursts). The TOUGH survey (Jakobsson et al. 2012), designed to avoid the afterglow bias,
found 2.14. A Kolmogorov–Smirnov test gives p = 3 × 10⁻¹⁷, and a Mann–Whitney test
p = 3 × 10⁻¹⁸.

Two things can make short bursts nearer. They release less energy (section 9), so detectors see
them only to smaller distances. And neutron stars merge long after their stars formed, so mergers
trace a later, nearer universe than collapsing massive stars do. This project does not test how
much each contributes.

**Light-travel times** (Planck 2018 cosmology):

| | z | Light left | Age of the universe then | Distance |
|---|---|---|---|---|
| Median long burst | 1.75 | 10.1 billion years ago | 3.7 billion years | |
| Median short burst | 0.55 | 5.6 billion years ago | | |
| GRB 090423 | 8.26 | 13.2 billion years ago | 610 million years | |
| GRB 221009A | 0.151 | 2.0 billion years ago | | 742 Mpc |
| GRB 170817A | 0.0098 | 140 million years ago | | 44 Mpc |

**GRB 221009A**, "the brightest of all time", is nearer than all but 14 of the 623 long bursts
(2.2%). Its brightness comes from being both near and among the most energetic bursts known.

**Matching redshifts to GBM bursts.** Redshift tables list burst names, not GBM triggers, so we
match them:

- by time: a burst with a redshift seen within 600 s of the GBM trigger;
- or, where only the date is known, by the same date and a GBM error under 5°;
- in either case, the positions must agree.

This gives 224 GBM bursts with redshifts: 207 by time, 13 by date and 4 by name. Shifting the
redshift list by 2–10 days and repeating the matching finds 0.11 chance matches per run for each
rule.

### 9. How much energy

![Isotropic-equivalent energies and the Amati relation](figures/fig9_energetics.png)

**E_iso** is the energy a burst would have released if it shone equally in all directions:
E_iso = 4π d_L² S k / (1 + z).

- S is the fluence, the energy per cm² that reached GBM.
- d_L is the luminosity distance.
- k (the k-correction) moves the catalogue's 10–1000 keV band to a fixed 1–10,000 keV band in the
  burst's own frame, using its fitted spectrum.

**The range.** 207 GBM bursts have a redshift and a spectral fit with a peak. Their energies run
from 3.2 × 10⁴⁶ erg (GRB 170817A; Abbott et al. 2017 give 3.1 ± 0.7 × 10⁴⁶) to 5.5 × 10⁵⁴ erg
(GRB 160625B). The Sun's mass turned entirely into energy, mc², is 1.8 × 10⁵⁴ erg. GRB 221009A
saturated GBM's detectors, so its 1.2 × 10⁵⁵ erg is Konus-Wind's measurement (Frederiks et al.
2023).

**The dashed line** in the left panel is GBM's 5th-percentile fluence moved to each redshift,
for a typical long-burst spectrum: 95% of the bursts GBM fitted delivered more than this. Only 5
of the 207 lie below it, all of them short bursts, GRB 170817A among them. GBM triggers on a
burst's peak brightness, not its total fluence, so a brief burst can trigger while delivering
little energy. The line is a guide, not a hard limit, but it shows why the most distant bursts
are all energetic ones.

**The Amati relation (right panel).** More energetic bursts peak at higher photon energies.
E_peak,i is the energy at which a burst's spectrum peaks, in its own frame. Its scatter at fixed
E_iso is large, so the slope depends on the fitting method:

| Long bursts (133, E_peak known to within a factor of 2) | Slope |
|---|---|
| Fit of E_peak on E_iso with intrinsic scatter (D'Agostini 2005) | **0.27 ± 0.04**, E_peak,i = 284 keV at 10⁵² erg, scatter 0.31 dex |
| E_iso on E_peak, inverted | 0.99 ± 0.18 |
| Bisector of the two (Isobe et al. 1990) | **0.58 ± 0.06** |
| Published: Amati 2006 (with sample variance); Nava et al. 2012 (bisector); Minaev & Pozanenko 2020 | 0.49 ± 0.06; 0.55 ± 0.02; 0.43 ± 0.03 |

The fits use only bursts whose E_peak comes from their own best-fitting model, and leave out the
named bursts below.

**Short bursts** (12) sit above the long-burst relation: 1,900 keV at 10⁵² erg, with a slope of
0.51 ± 0.17.

**Named bursts**, measured from the long-burst relation:

| Burst | Offset | Note |
|---|---|---|
| GRB 170817A | +4.4σ | |
| GRB 211211A | +0.4σ | long merger |
| GRB 230307A | +1.2σ | long merger |
| GRB 200826A | −1.3σ | 1-s collapse of a massive star |
| GRB 221009A | +0.5σ | |
| GRB 090423 | +0.5σ | z = 8.26 |

The two long mergers behave like long bursts here, and the short collapsar like the collapsars it
belongs with.

## Background, in brief

**Discovery.** The Vela satellites, launched to watch for nuclear tests in space, recorded the
first gamma-ray bursts in 1967. The discovery was published in 1973 (Klebesadel, Strong & Olson).
For 24 years nobody knew how far away the bursts were. Estimates ranged from the Oort cloud to the
edge of the observable universe.

**Isotropy (BATSE, 1991–2000).** BATSE, on the Compton Gamma Ray Observatory, found the bursts
spread evenly over the sky, with no dipole and no quadrupole. It also found too few faint bursts
for a population filling space uniformly. That left two pictures (section 6), and the halo
picture needed a narrow range of sizes (section 7).

**Redshifts (1997 onward).** BeppoSAX's afterglows led to GRB 970508's redshift of 0.835. Bursts
are cosmological. Their energies, if radiated equally in all directions, reach 10⁵⁴–10⁵⁵ erg.

**Two kinds.** Kouveliotou et al. (1993) showed that BATSE's durations have two humps, with short
bursts harder.

- **Long bursts** come with broad-lined Type Ic supernovae: GRB 980425 with SN 1998bw, then GRB
  030329 with SN 2003dh. They mark the collapse of a massive star's core into a black hole.
- **Short bursts** come from neutron-star mergers. GRB 170817A proved it: it was seen 1.7 s after
  the gravitational-wave signal GW170817 (project C4).
- **Exceptions.** GRB 211211A and GRB 230307A lasted tens of seconds but were followed by
  kilonovae, the signature of a merger. GRB 200826A lasted 1 s but came from a collapsing star.

**What T90 measures.** T90 depends on the *detector* as much as on the burst:

- A softer energy band, such as Swift BAT's 15–150 keV, stretches durations.
- A less sensitive detector loses faint tails.

So the boundary between the two humps moves from instrument to instrument.

## Method

**Durations** ([durations.py](durations.py)).

- **Fitting.** Mixtures of 1, 2 and 3 Gaussians in log T90 are fitted by maximum likelihood:
  expectation–maximization from 12 random starts, then a quasi-Newton polish.
- **Extreme deconvolution** (Bovy, Hogg & Roweis 2011) uses the catalogue's T90 errors. Each
  burst's measurement error is added to each component's width, so the components describe the
  *intrinsic* spread.
- **BIC** decides how many components the data support.
- **Two durations are reported.** Equal odds is where the weighted components cross. The dip is
  the minimum of the fitted density.
- **Uncertainties** come from 300 bootstrap resamplings.
- **Shape check.** Two-component skew-normal mixtures (Tarnopolski 2016, 2019) test the
  assumption that each hump is Gaussian.

**Hardness** ([spectra.py](spectra.py)).

- **GBM's spectral models.** The catalogue gives each burst's best-fitting spectrum: Band
  function, Comptonized, smoothly broken power law or power law, in GBM's own parametrizations
  (Gruber et al. 2014).
- **HR32** is that spectrum's energy integrated over 100–300 keV, divided by the energy over
  50–100 keV.
- **Check.** Our integrals reproduce the catalogue's 10–1000 keV energy flux to a median ratio of
  1.0005.
- **For BATSE**, HR32 is the ratio of the catalogue's channel-3 and channel-2 fluences.
- **Mixtures.** Two-dimensional Gaussian mixtures come from scikit-learn.

**Exposure** ([exposure.py](exposure.py)).

- **Visibility.** A direction is in view when it is above the Earth's limb (the Earth's disc plus
  70 km of atmosphere; 0 and 140 km as variants) and Fermi is outside the SAA.
- **Sampling.** We read one row a minute from Fermi's position history for 90 days, 73 days apart,
  so the samples fall at different phases of the orbit's 53.4-day precession.
- **Declination only.** Each minute adds the visible fraction of every declination circle. Right
  ascension averages out over the mission, so the exposure depends on declination alone.
- **SAA.** The recorded SAA flag agrees with GBM's own SAA polygons (from the GBM Data Tools, each
  for the dates it was in force) in 99.85% of the minutes.
- **Spacecraft longitude** needs Greenwich sidereal time. For that we use astropy's bundled
  Earth-rotation table. A fresh one would need a download, and the difference is 0.0002°.
- **Cross-check.** The idealized orbit model uses only the inclination, the altitude and the SAA
  polygon.

**Effective exposure.**

- **Fermi's zenith.** At each trigger, the zenith direction comes from Fermi's latitude and
  longitude in the trigger catalogue, plus sidereal time. 4,357 bursts have both a position and
  Fermi's location.
- **Efficiency.** Burst counts per unit solid angle in 10° bins of zenith angle, normalized to 1
  within 60° of the zenith, give the detection efficiency. We use every burst with a position, not
  only those GBM localized (see item 4 of *Found along the way*).
- **Folding in.** Applying the efficiency to the geometry gives the effective exposure.
- **Position errors.** Isotropic bursts above the limb, 400 for each real burst, are each moved by
  that burst's error in a random direction (a two-dimensional Gaussian with the quoted radius as
  its σ). Their apparent efficiency is what a perfect detector would show. Dividing the measured
  efficiency by it gives the corrected one. The simulated share of bursts beyond the limb, weighted
  by the measured efficiency, tests the quoted errors against the real share.
- **Circularity.** Using bursts to measure the efficiency assumes the sky is isotropic. That is
  the null hypothesis being tested anyway.

**Isotropy statistics** ([isotropy.py](isotropy.py)), following Briggs et al. (1996):

- the dipole toward the Galactic centre, ⟨cos θ⟩;
- the Galactic-plane quadrupole, ⟨sin² b⟩ − ⅓;
- dipole and quadrupole moments in equatorial coordinates, which test the exposure model;
- Watson's W and Bingham's B, which look for a dipole or a quadrupole in *any* direction;
- a dipole toward the Sun and a quadrupole about the ecliptic.

Each statistic is compared with its distribution in 4,000 simulated isotropic skies of the same
size, drawn through the exposure. The RA-scramble null shuffles the right ascensions instead.

**Brightness** ([intensity.py](intensity.py)).

- **V/Vmax** = (C_max/C_min)^−3/2, computed on each burst's most sensitive timescale or on a
  fixed one.
- **Slopes** come from the maximum-likelihood (Hill) estimator above each flux.

**Halo model** ([halo.py](halo.py), labelled MODEL). See section 7.

**Redshifts** ([catalogs.py](catalogs.py), [energetics.py](energetics.py)).

- **Sources.** Spectroscopic redshifts come from Greiner's table, excluding photometric,
  uncertain and upper-limit entries. Swift's table fills in only where Greiner has no value at all,
  never where Greiner lists one and flags it.
- **Swift's comments.** Swift's redshift column often gives a bare number and says only in the
  comment that it is tentative, possible, a limit or an X-ray (XRT) estimate. Those are left out.
  ("NOT" in a comment is the Nordic Optical Telescope, not a negation.)
- **One burst, two names.** Greiner drops the letter of a burst that had its day to itself
  (GRB 050525 for Swift's GRB 050525A), and appends S for short bursts and X for X-ray flashes.
  Rows of the two tables from the same day are merged when their positions agree within 1°
  (85 pairs). A join on names alone would count 25 bursts with redshifts twice.
- **Classes.** "Short" means marked short by Greiner (including short bursts with extended
  emission) or T90 ≤ 2 s.
- **Position match.** Positions must agree within 3σ, with GBM's 3.7° systematic error added.

**Energies** ([energetics.py](energetics.py), [spectra.py](spectra.py)).

- **E_iso** uses Planck 2018 distances and each burst's own fitted spectrum for the k-correction.
- **The Amati fit** includes intrinsic scatter (D'Agostini 2005). The two ordinary least-squares
  regressions and their bisector (Isobe et al. 1990) are reported alongside.
- **Peak energies** are used only if measured to better than a factor of two. HEASARC's table
  gives no errors for the smoothly broken power-law fits, so their peak energies never pass.
- **Only spectra that peak.** A fit has a real E_peak only if its energy spectrum (νFν) turns
  over: the Band function needs α > −2 and β < −2. 45 Band and 61 smoothly broken power-law best
  fits still rise at 10 MeV, and their k-corrections would inflate E_iso. For those, and for
  bursts best fitted by a plain power law, the Comptonized fit is used if it has a peak. These
  stand-ins give an E_iso but stay out of the Amati fits.
- **The Amati fits leave out the named bursts**, since those are what the fits are compared with.

**Rates** ([analysis.py](analysis.py)). The number of bursts per day is divided by the
sky-averaged exposure. Other dead time (data gaps, triggering disabled after a trigger or during
solar flares) is not removed, so these rates are lower limits.

## Validation

| Check | Ours | Reference |
|---|---|---|
| BATSE 4B isotropy, 1,637 bursts: ⟨cos θ⟩, ⟨sin² b⟩ − ⅓, ⟨sin δ⟩, ⟨sin² δ⟩ − ⅓, W, B | −0.0250, −0.0008, 0.0236, 0.0247, 4.00, 12.43 | Paciesas et al. 1999 Table 8: −0.025, −0.001, 0.024, 0.025, 4.0, 12.4 |
| BATSE exposure moments, our code on the published 1B, 3B, 4B exposures | max difference 0.0013, 0.0005, 0.0007 | the moments printed with the exposure tables |
| BATSE 4B ⟨V/Vmax⟩ | 0.328 ± 0.010 (899 bursts) | 0.330 ± 0.010 (911; Paciesas et al. 1999 Table 7) |
| GBM duration crossover from the published parameters | 4.16 s | 4.2 s (von Kienlin et al. 2020) |
| GBM first ten years: bursts below 2 s | 395 | 395 |
| GBM energy flux from our spectral integrals | median ratio 1.0005 | the catalogue's 10–1000 keV flux |
| GBM exposure: idealized orbit vs position history | max difference 0.003 | — |
| SAA flag vs GBM's SAA polygons | 99.85% of minutes agree | GBM Data Tools |
| GBM triggers inside the SAA | 0 of 4,357 | 0 (GBM is off there) |
| Limb efficiency of bright bursts, 100–110° | 1.07 ± 0.12 | 1 (bright bursts should not be lost) |
| GRB 170817A E_iso | 3.18 × 10⁴⁶ erg | 3.1 ± 0.7 × 10⁴⁶ (Abbott et al. 2017) |
| Median redshift, short bursts Swift triggered on | 0.60 (61 bursts) | 0.64 (Fong et al. 2022) |
| Redshift matching, chance matches per run | 0.11 (time), 0.11 (date) | from 18 shifted copies of the redshift list |

`python test_physics.py` runs 32 self-tests. Synthetic inputs test the physics and the code:

- spectral shapes and integrals, and which fits count as having a peak;
- luminosity distance, E_iso and k-corrections;
- the mixture and deconvolution fits;
- the Earth-occultation geometry, and how position errors blur the limb;
- isotropy statistics and V/Vmax on simulated uniform populations;
- the slope estimator;
- the Amati fit on a synthetic relation;
- reading the redshift tables: Swift's comments and Greiner's name marks.

The data tests are the checks in the table above, plus two more: no burst appears twice among the
redshifts, and every peak energy comes from a fit that peaks.

## Data and credits

All the data are free and public, about 10 MB in total. `data/manifest.json` lists every file with
its source URL, date and SHA-256.

- **Fermi GBM Burst Catalog**, HEASARC table `fermigbrst`. It is updated continuously; we query it
  through HEASARC's TAP service (`https://heasarc.gsfc.nasa.gov/xamin/vo/tap`). The ten-year
  catalogue papers are von Kienlin et al. 2020, ApJ 893, 46 (durations, and the published
  two-Gaussian fit) and Poolakkil et al. 2021, ApJ 913, 60 (spectra). The spectral models are
  defined in Gruber et al. 2014, ApJS 211, 12.
- **Fermi GBM Trigger Catalog**, HEASARC `fermigtrig`: each burst's position source, its
  triggering timescale, and Fermi's latitude and longitude at the trigger.
- **Fermi position history**: the GBM daily `glg_poshist_all` files from the HEASARC archive
  (`https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/daily/`). 90 days were read with HTTP byte
  ranges, one row a minute.
- **GBM's SAA polygons**: `saa.py` from the Fermi GBM Data Tools (USRA/NASA, Apache 2.0,
  `https://github.com/USRA-STI/gdt-fermi`), pinned to one commit and read as data.
- **The final BATSE GRB catalogue** and the **4B exposure table**, from the BATSE team at
  NASA/MSFC (`https://gammaray.nsstc.nasa.gov/batse/grb/catalog/`). The 4B catalogue paper is
  Paciesas et al. 1999, ApJS 122, 465. HEASARC's `batse4b` holds the 4B catalogue as published.
- **The Swift GRB Table** (Swift Burst Advocates; HEASARC `swiftgrbba`): BAT T90 (15–150 keV) and
  the redshifts reported in GCN circulars.
- **Jochen Greiner's GRB table** (MPE, `https://www.mpe.mpg.de/~jcg/grbgen.html`): localized
  bursts since 1997, with quality-flagged redshifts.
- **Background:**
  - Klebesadel, Strong & Olson 1973, ApJ 182, L85
  - Kouveliotou et al. 1993, ApJ 413, L101
- **Methods:**
  - Briggs et al. 1996, ApJ 459, 40
  - Connaughton et al. 2015, ApJS 216, 32 (GBM's 3.7° systematic position error)
  - Bovy, Hogg & Roweis 2011, Ann. Appl. Stat. 5, 1657
  - D'Agostini 2005, arXiv:physics/0511182
  - Isobe et al. 1990, ApJ 364, 104
  - Kaneko et al. 2006, ApJS 166, 298
- **Comparisons:**
  - Amati 2006, MNRAS 372, 233
  - Nava et al. 2012, MNRAS 421, 1256
  - Minaev & Pozanenko 2020, MNRAS 492, 1919
  - Gruber et al. 2011, A&A 531, A20
  - Bromberg et al. 2013, ApJ 764, 179
  - Tarnopolski 2016, MNRAS 458, 2024, and 2019, ApJ 870, 105
  - Jakobsson et al. 2012, ApJ 752, 62 (TOUGH)
  - Fong et al. 2022, ApJ 940, 56
  - Berger 2014, ARA&A 52, 43
- **Named bursts:**
  - GRB 170817A: Abbott et al. 2017, ApJL 848, L13; Goldstein et al. 2017, ApJL 848, L14
  - GRB 221009A: Frederiks et al. 2023, ApJL 949, L7; Burns et al. 2023, ApJL 946, L31; Lesage et
    al. 2023, ApJL 952, L42
  - GRB 090423: Tanvir et al. 2009, Nature 461, 1254
- **Software:** NumPy, SciPy, pandas, astropy (Planck 2018 cosmology, coordinate frames, sidereal
  time), scikit-learn, healpy, matplotlib.

## What this cannot tell you

- **Whether any single burst is short or long in origin.** The two humps overlap, so a 3-s burst
  can be either. GRB 211211A and GRB 230307A (mergers lasting tens of seconds) and GRB 200826A (a
  collapse lasting a second) show that duration is only a statistical label. Only a supernova, a
  kilonova or a gravitational-wave signal settles it for one burst.
- **Whether a third class exists.** BIC asks for a third component in Swift's durations and in
  GBM's duration–hardness plane. Skewed shapes, selection effects and the instruments' response
  can all mimic one, and our skew-normal check shows that the shape assumption alone changes the
  verdict.
- **The true energy of a burst.** E_iso assumes the burst shines equally in all directions. Bursts
  are jets a few degrees wide, so their true energies are 10–1000 times smaller. Catalogue fits do
  not measure jet angles.
- **How bursts are distributed in redshift.** Redshift samples favour bright afterglows and easy
  targets. The medians describe *this* sample, not the population.
- **GBM's exact sensitivity at the Earth's limb.** Position errors blur it. We can bracket it
  (faint bursts at 100–110° are detected 0.54–0.68 as often as near the zenith), not pin it down.
- **Anything about individual GBM positions.** With a typical error of 5° plus 3.7° systematic,
  GBM positions are fine for statistics over the whole sky and useless for finding a host galaxy.
- **The true burst rate.** Our rates count what GBM and BATSE could detect, and are lower limits
  even for that (see Method).

## Caveats and deviations from the plan

- **The crossover is not 2 s.** The plan expected a short/long crossover "near ~2 s". The
  equal-odds point is 3.6–5.1 s in GBM and BATSE, and 4.2 s in von Kienlin et al.'s own fit. The
  density's dip is at 1.6–3.4 s. "2 s" is the traditional dividing line, not a fitted value.
- **We built the exposure correction.** The plan asked for isotropy statistics "corrected for
  GBM's exposure", but GBM publishes no exposure map, so we built one from Fermi's position
  history. Geometry alone leaves a 3σ equatorial-quadrupole residual, so we also measured, from the
  bursts themselves, how GBM's sensitivity falls toward the Earth's limb.
- **Redshifts from Greiner as well as Swift.** The plan named Swift's table for redshifts, but it
  covers only bursts Swift triggered on. Greiner's table covers every localized burst since 1997
  and flags photometric and uncertain redshifts. So Greiner's is the primary source, and Swift's
  fills the gaps: only 4 bursts, once Swift's tentative values and Greiner's other names for the
  same bursts are accounted for (item 9 of *Found along the way*).
- **Data access.** We query HEASARC's TAP service directly instead of going through
  `astroquery.heasarc`. Two catalogue quirks matter. The final BATSE flux table keeps its 4B part
  in a separate file. And the final 4B list is missing two bursts that the published analysis used.
- **GRB 221009A** saturated GBM and most other gamma-ray detectors. The catalogue has no spectral
  fit for it, so its energy and peak energy come from Konus-Wind (Frederiks et al. 2023).
- **Missing spectra.** 462 GBM bursts have no spectral fit yet, 292 of them from 2024–26. The
  hardness plot and the energies therefore cover 2008–2023 better than recent years.
- **Fermi's position history.** One sampled day (2009-05-02) has a malformed file and is excluded.
  Seven triggers from mid-2009 carry the (0, 0) placeholder for Fermi's position. They, and 69
  bursts without a recorded Fermi position, are left out of everything that needs it.
- **Earth rotation.** Greenwich sidereal time comes from astropy's bundled Earth-rotation table, so
  the project runs offline. The error is 0.0002° (see Method).

## Running it

```bash
cd astrophysics/76-gamma-ray-bursts
python fetch_data.py          # ~10 MB; the sampled position history takes longest
python run.py                 # everything: 15–30 minutes (bootstraps, skewed fits, simulated skies)
python run.py --quick         # no bootstraps or skewed fits, a few minutes (replaces the full results)
python run.py --figures-only  # redraw the figures from data/results.json
python test_physics.py        # 32 self-tests, 1–2 minutes
```

`run.py` first fetches anything missing. Once `data/raw/` is filled, everything runs offline.
Outputs go to three places:

- results: `data/results.json`;
- intermediate tables: `data/derived/`;
- figures, as PNG and SVG: `figures/`.

It needs the shared `.venv` with NumPy, SciPy, pandas, astropy, scikit-learn, healpy and
matplotlib. `data/` is git-ignored.

## Files

| File | What it does |
|---|---|
| [config.py](config.py) | Sources, cutoff date, sample definitions, literature values used as checks |
| [fetch_data.py](fetch_data.py) | Downloads and caches the catalogues, the position history and the SAA polygons |
| [catalogs.py](catalogs.py) | Reads GBM, BATSE, Swift and Greiner; builds the redshift list and matches it to GBM |
| [exposure.py](exposure.py) | Earth occultation, SAA, GBM's exposure, the limb efficiency, isotropic draws |
| [isotropy.py](isotropy.py) | Coordinate frames, the Sun's position, BATSE's isotropy statistics |
| [durations.py](durations.py) | Gaussian and skew-normal mixtures, extreme deconvolution, crossover and dip |
| [spectra.py](spectra.py) | GBM's spectral models, band integrals, HR32, E_peak, k-corrections |
| [intensity.py](intensity.py) | V/Vmax, N(>P) and maximum-likelihood slopes |
| [halo.py](halo.py) | MODEL: a Galactic + M31 halo seen through BATSE's exposure |
| [energetics.py](energetics.py) | Redshift samples, E_iso, the Amati fit, detection thresholds |
| [analysis.py](analysis.py) | Runs every analysis, including the rates, and writes `data/results.json` |
| [figures.py](figures.py), [plotstyle.py](plotstyle.py) | The nine figures |
| [run.py](run.py) | End to end, with a printed summary |
| [test_physics.py](test_physics.py) | Physics and code checks |
