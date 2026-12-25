# B9 — Weigh and measure stars: eclipsing binaries

**A star is a point of light. No scale reaches it, and hardly any telescope shows its disc.
But when two stars circle each other edge-on, their eclipses give their sizes and their
speeds give their masses, with little more than geometry and gravity. How well can that be
done from the raw public data? And what do hundreds of stars weighed this way say about how
brightly a star shines, how large it is and how long it lives?**

This project starts from satellite light curves and observatory spectra, not from tables of
finished results, and checks each step against the literature.

- **One pair from start to finish.** AI Phoenicis, two stars a little heavier than the Sun
  on a 24.6-day orbit. Eight months of TESS photometry are fitted with our own model of two
  spheres, and 36 HARPS spectra are taken apart into two stars by our own code. Out come
  both masses, both radii and an age.
- **Its unseen third star.** Something swung the pair around in 2012. A model of three stars
  under gravity, fitted to eclipse times, velocities, Gaia's single position measurements
  and interferometry, weighs the third star and says where in the sky it should be. Then we
  look there, in archive images from the Very Large Telescope.
- **Two red dwarfs.** CM Draconis, with 25 TESS sectors and 768 eclipses. Why do its
  published masses differ by 2.6%, and does its ellipse really turn too slowly?
- **776 weighed stars.** The DEBCat catalogue against computed stars: brightness, size,
  lifetime, and red dwarfs that are larger than they should be.
- **2.4 million candidates.** Gaia's eclipsing binaries in DR3 and in the new DR4 (December
  2026), across the sky and by period.

**The answers:**

- **AI Phe's stars have 1.1942 and 1.2445 solar masses (M☉), 1.801 and 2.933 solar radii
  (R☉).** All four numbers agree within 1σ with the best published ones (Maxted et al. 2020).
  The radii are good to 0.2% and 0.1%, the masses to about 0.01% as far as we could test
  them. Computed stars of these masses reach these sizes 4.4 and 4.5 ± 0.2 billion years
  after birth: two clocks, one age.
- **A red dwarf circles the pair, backward.** It has 0.41 ± 0.01 M☉ and takes 87 ± 3 years.
  Its orbit is so stretched (eccentricity 0.79) that it comes as close as 5.8 times the
  Earth–Sun distance (AU), last in October 2012. Earlier papers had noticed a third body; we
  found none that gives its mass, its full orbit or a picture of it.
- **Archive images show it where we said it would be.** Before opening any image we wrote
  down its place in 2018: 60 milliarcseconds south of the pair. Images from three nights
  show extra light there, 0.53 ± 0.11% of the pair's, where a red dwarf of this mass should
  give 0.58%. In 300,000 random combinations of other stars' images, none shows as much.
- **It is tipping the pair out of our view.** Every close pass tilts the pair's orbit by
  0.06°. Today the smaller star still vanishes completely once per orbit, with 0.16% of its
  diameter to spare. Around 2096 that ends, and around AD 8300 all eclipses end. They began
  around 9200 BC.
- **CM Dra's red dwarfs have 0.230 and 0.213 M☉, 0.251 and 0.240 R☉.** The published masses
  differ because of how the same old velocities were weighted. Its "slow ellipse" hangs on a
  number that the light curves barely fix, and its eclipse times need no planet.
- **Mass decides brightness, steeply, but not by one power law.** In L ∝ M^p the exponent p
  climbs from 1.8 for red dwarfs to 5.5 just below the Sun's mass and falls back to 3.1
  above 7 M☉. All six mass ranges agree with Eker et al. (2018).
- **"Life ∝ M^−2.5" is only an average.** Computed lifetimes fall as M^−3.6 just below the
  Sun's mass and only as M^−1.3 between 10 and 30 M☉. The Sun burns hydrogen in its core for
  10 billion years, a star of 10 M☉ for 23 million, one of 0.1 M☉ for 3.3 trillion.
- **Red dwarfs are too large, most of all in close pairs.** The 84 best-measured ones (0.1 to
  0.8 M☉) are typically 5% larger than computed: 9% in pairs that circle in less than 0.6 days,
  1% in pairs that take more than 12.
- **Gaia's candidates are a different crowd.** More than half of the 2.4 million circle each
  other in less than half a day; among DEBCat's well-separated pairs only 1% do.

**Interactive:** [figures/eclipsing_binaries_explorer.html](figures/eclipsing_binaries_explorer.html)
lets you weigh the stars yourself.

- **Do it yourself.** Eight sliders set two stars and their orbit; the page draws their
  eclipses and speeds over the real TESS and HARPS points and gives the masses and radii. You
  can fit by hand or let the page do it: from any start, its fit lands within 0.1% of the full
  analysis.
- **A time machine.** 24,000 years of AI Phe: how much of each star is hidden in any year,
  that year's light curve, and the third star's path from 1970 to 2100 drawn over the VLT
  signal of 2018.
- **All the stars.** Every star of DEBCat by mass, against brightness, size, temperature or
  life span, with search, a table and a "your star" slider.
- **Checked.** The page is one file, works offline, on phones and in dark mode. Its
  JavaScript agrees with the Python code to 5 × 10⁻¹¹ in 60 random binaries, and its fitter
  arrived from each of 41 starting points.
- **Private copy.** The page is published as a private artifact:
  https://claude.ai/artifact/GWpQt5BnX42TQTLT61JoPi. It is built from
  `figures/eclipsing_binaries_explorer.html`, which `explorer.py` writes.

---

## Results

### 1. AI Phoenicis, weighed and measured

![AI Phe: light curve and velocities](figures/01_weighing_ai_phe.png)

AI Phe is an 8.6-magnitude star in the southern constellation Phoenix, 550 light-years away.
It is two stars: a yellow-white F star (6,200 K) and a cooler, larger K star (5,100 K) that
has begun to swell into a giant. Every 24.59 days the F star disappears behind the K star
(primary eclipse, 43% deep, 15 hours long). Then it passes in front (secondary eclipse, 20%
deep, 21 hours long).

| What we see | What it gives | AI Phe |
|---|---|---|
| how long the eclipses last, how steeply they fall and how deep they are | the radii as fractions of the orbit's size (r₁, r₂), the tilt i and each star's share of the light | r₁ = 0.03761 ± 0.00007, r₂ = 0.06123 ± 0.00007, i = 88.361° |
| the secondary eclipse comes 11.3 days after the primary, not 12.3, and lasts longer | the shape of the ellipse (e) and which way it points (ω) | e = 0.1868, ω = 110.4° |
| the speeds of both stars along our line of sight | the masses and the true size of the orbit | 51.171 ± 0.003 and 49.101 ± 0.002 km/s, so the stars are 47.90 R☉ apart on average |

**The light curve (a–c).** TESS watched AI Phe in eight sectors (months) between 2018 and
2026 and caught seven primary and seven secondary eclipses. The model is two spheres that
get darker toward the edge, as real stars do ("limb darkening"), on a tilted ellipse, with
the time light needs to cross the system. All 14 eclipses share one shape; each has its own
middle and its own slow trend. The 11,314 two-minute points scatter around it by 435 parts
per million, and averages over 15 minutes stay within about 0.02%.

**The speeds (d, e).** Our own velocities from 36 HARPS spectra (section 2) follow the
fitted orbit within 5 m/s for the F star and 3 m/s for the K star: a runner's speed, seen
from 550 light-years away.

| | This project | Maxted et al. 2020 | Difference |
|---|---|---|---|
| mass of the F star (M☉) | **1.1942 ± 0.0001** | 1.1938 ± 0.0008 | +0.5σ |
| mass of the K star (M☉) | **1.2445 ± 0.0002** | 1.2438 ± 0.0008 | +0.9σ |
| radius of the F star (R☉) | **1.8015 ± 0.0036** | 1.8050 ± 0.0022 | −0.9σ |
| radius of the K star (R☉) | **2.9328 ± 0.0032** | 2.9332 ± 0.0023 | −0.1σ |

**How far to trust the errors.**

- **Radii.** We fitted each sector alone and changed one choice of the analysis at a time: the
  trends, the limb-darkening law, the windows, the sky background. The largest shifts are 0.18%
  (r₁) and 0.09% (r₂). The errors above include them.
- **Masses.** Changing the velocities, their weights and the data sets moves the masses by at
  most 0.0002 M☉. That is what the errors cover. A comparison with others can test them only
  to 0.07%, the errors of the best published values.
- **The third star matters.** Folding all velocities with one fixed clock, as if the pair were
  alone, leaves a scatter of 86 m/s and makes both stars 0.19% too light.

### 2. Two stars in one spectrum

![Spectral disentangling](figures/02_two_stars_in_one_spectrum.png)

No telescope separates the two stars; their light falls into one spectrum (a). Every dark
line appears twice, shifted by each star's own speed: a star receding at speed v has all its
wavelengths stretched by the fraction v/c. In orbital order (c) each line becomes a pair of
strands that cross and part.

Thirty-six spectra taken at different moments hold far more measurements than unknowns. So we
solve for the two stars' separate spectra and all 72 velocities at once, with no model of
either star ("spectral disentangling", Simon & Sturm 1994, done here with Fourier transforms
as proposed by Hadrava 1995). Panel b shows the result: two clean stellar spectra that nobody
ever observed by themselves. The K star's lines are deeper because it is cooler.

- **What stays open.** A constant added to all velocities of one star only relabels its
  spectrum. The masses need only the *changes*, so this does not matter.
- **How stable the velocities are.** Using only the blue half of the spectra changes them by
  3 m/s (F star) and 2 m/s (K star); only the red half, 9 and 3 m/s; every other piece, 5 and
  3 m/s. Their errors are 5 and 3 m/s.

### 3. Forty years of measurements, one age

![AI Phe's masses, radii and age](figures/03_masses_radii_age.png)

Panel a puts our values (in colour) below those published since 1988. (Gallenne et al. 2019
measured no radii.)

Panel b turns the sizes into an age. A star swells as it uses up the hydrogen in its core,
slowly at first, then fast. The K star is only 4% heavier than the F star, but that has put
it far enough ahead to be 63% larger. MIST models with AI Phe's composition (three quarters of
the Sun's share of heavy elements) reach the measured radii after **4.41 ± 0.20** billion years
(F star) and **4.47 ± 0.18** (K star). Two stars born together should give one age, and they do.
Kirkby-Kent et al. (2016) found 4.39 ± 0.32.

### 4. The third star

![The third star's orbit](figures/04_third_star.png)

**What gives it away.** The velocity of the pair as a whole (a) crept upward for decades, fell
by 4.4 km/s between 2008 and 2014, and is climbing again: the pair swung around something. As it
moves toward us and away, its eclipses also run early or late, by an hour in all between 1970
and 2100.

**The model.** `triple.py` follows three stars under their mutual gravity from 1977 to 2026 and
predicts everything that was observed: 21 eclipse times, 71 pairs of velocities from three
spectrographs, 110 passes of Gaia over the star, its Hipparcos position of 1991, twelve
interferometric measurements that resolve the pair itself, and the tilt in the TESS sectors. The
fit matches them all: χ² = 274 for 283 degrees of freedom.

**Which way round?** Velocities and eclipse times allow four different orbits: the third star
can circle with the pair or against it, tilted either way. Gaia decides (b). DR4 is the first
release to publish every single position measurement. We fitted each of the four orbits to
everything else and let it predict those positions. A good prediction of 112 numbers has χ² near
112; the four give 137, 3,643, 6,727 and 9,852.

| The third star | |
|---|---|
| mass | **0.412 ± 0.007 M☉**, a red dwarf |
| orbital period | **87 ± 3 years** |
| eccentricity | 0.792 ± 0.006 |
| average distance (semi-major axis) | 27.9 ± 0.7 AU, a little less than Neptune's from the Sun |
| closest approach | October 2012, at 5.80 ± 0.02 AU |
| angle between the two orbits | **139.0° ± 0.8°**. Above 90° means it goes round the other way. |

Three-body orbits are easy to fit wrongly, so each ingredient was changed or left out:

| Change | χ² | Mass (M☉) | Period (yr) | Angle |
|---|---|---|---|---|
| adopted | 274 | 0.412 | 87.2 | 139.0° |
| without any position on the sky | 166 | 0.406 | 88.3 | 138.6° |
| without the seven eclipses seen before TESS | 269 | 0.413 | 88.9 | 139.0° |
| those seven with their printed errors (10 to 230 seconds) | 727 | 0.425 | 87.0 | 136.7° |
| Gaia's errors doubled | 192 | 0.411 | 87.8 | 138.6° |
| velocities from the blue half of the spectra only | 271 | 0.412 | 87.0 | 139.1° |
| velocities from the red half only | 265 | 0.414 | 85.2 | 138.9° |
| the ellipse turns only as Einstein says, no bulges | 806 | 0.415 | 85.7 | 137.4° |

Fewer or weaker data also mean a smaller χ². The seven old eclipses were seen only in part, from
the ground. AI Phe fades by 7% an hour, so an error of 0.3% in the brightness level already shifts
such a time by 150 seconds, more than most of the printed errors. The adopted fit allows for that.

The last line is a small bonus. The pair's ellipse slowly turns in its own plane, by 7.99 ± 0.25
millionths of a radian per orbit. General relativity should give 2.11, and the bulges that the
stars raise on each other 5.62: together 7.73. Einstein's part alone does not fit.

**Is this known?** Kirkby-Kent et al. (2016) saw the eclipse times drift, Gallenne et al. (2019)
needed a third body to fit their velocities (about 109 years, eccentricity about 0.8, "manual
search", no errors), and Maxted et al. (2020) asked whether it is a white dwarf or a small star.
We found no paper that answers this. That is what our search found, not proof that none exists.

*How panel b is drawn.* Gaia measures one direction per pass, so a point on the sky needs
several passes. The points show the adopted orbit at the mean date plus the average distance of
about six passes from it. The fit uses the 110 single passes.

### 5. Is it really there?

![The third star in the images of 2018](figures/05_third_star_image.png)

The model says where the third star was at any time. In 2018 the SPHERE camera of the Very
Large Telescope photographed AI Phe on three nights. Its deep exposures hide the star behind a
mask that hides the third star too, but the short exposures taken to calibrate them show
everything. The difficulty: the third star should be 60 milliarcseconds (mas) from a star 200
times brighter, inside the first ring of light that surrounds every star image (a).

1. **Predict first.** Before any image was opened we wrote down where the third star should be:
   60.0 ± 0.6 mas from the pair on 28 June 2018, in direction 176° (south). The original note is
   [prediction_2018.txt](prediction_2018.txt).
2. **Learn the glare.** The same programmes photographed other stars the same way. From 13
   single ones, in some 490 exposures, the code learns what the glare of a star can look like.
3. **Subtract and search.** Every AI Phe exposure is described as such a glare, and at every
   place of the sky the code asks how much light of a second star would improve the description.
4. **Do the same to stars without a companion.** Each of the others takes a turn as the target.
   The recipe was chosen by how quiet it leaves *them*, not by what it does to AI Phe.

**The answer.** At the predicted place there is extra light on each night: 0.71%, 0.43% and
0.45% of the pair's, on average **0.53 ± 0.11%**. The three nights agree on the direction too
(c): their brightest directions are 170°, 180° and 185°.

- **By chance?** We averaged 300,000 random trios from 21 nights of 11 other stars, in random
  directions. None shows as much light.
- **A flaw of the camera?** At the same three spots of the detector, the other stars show nothing
  (−0.03 ± 0.18%).
- **Is anything left over?** After removing such a star, AI Phe's surroundings are as quiet as
  everyone else's.

**What kind of star.** That much light belongs to a normal red dwarf of 0.40 M☉ (0.38 to 0.43),
and the orbit says 0.412. A white dwarf of that mass, hot or cold, would be at least ten times
fainter in this light. So Maxted et al.'s question has an answer: it is a small star.

**What the images cannot say.** The *distance* from the pair is poorly measured. The map (b)
compares every place with the usual scatter there, and its strongest spot is 55 mas out, close to
the predicted 60. But a fit that may choose place and brightness freely prefers a brighter star
(0.8%) only 41 mas out. We planted 300 fake stars at 60 mas in other stars' images: most were
found 55 to 64 mas out, but one in thirty as near as 41. So this is no contradiction, and no
measurement of the distance either. Nor could the search see a companion much fainter than this
one. A dedicated observation would settle it. The third star will be 51 ± 2 mas from the pair at
the start of 2027 (direction 226°) and 85 ± 2 mas in 2040.

**A first try that told us nothing.** Before SPHERE we looked at images from an older camera, NACO,
taken on 10 November 2004, when the third star should have been 127 mas from the pair. We made only
a quick version of the same search, with 17 other stars of that night. Its noise is 0.9% of the
pair's light, more than the 0.6% to be expected. It shows nothing at that place, and could not have.
It is not part of the code.

### 6. The orbit is tipping

![Eclipses through the ages](figures/06_tipping_orbit.png)

The third star does not circle in the pair's plane, so its pull slowly turns that plane, the way
the Moon and the Sun turn the Earth's axis. Nearly all of it happens in the few years around each
close pass (c): from 2005 to 2020 the tilt dropped by 0.06°, and until 2085 it will hardly
change.

- **Today the primary eclipse is total, but only just.** The F star clears the K star's edge by
  0.16 ± 0.03% of its own diameter, so it is completely hidden for about 23 minutes of a 15-hour
  eclipse. The tilt is 88.361°; below 88.352° a sliver would stay in view.
- **The last total eclipse comes around 2096** (± 4 years), when the third star returns.
- **All eclipses are temporary.** They began around 9200 BC (± 300 years) and will end around
  AD 8300 (± 200 years). In between, around 330 BC, the orbit was seen exactly edge-on.
- **A check from the past.** The light curves of 1977–82 gave a tilt of 88.45 ± 0.05° (Andersen
  et al. 1988). The model says 88.421°.

### 7. CM Draconis: two red dwarfs and two puzzles

![CM Dra](figures/07_cm_draconis.png)

CM Dra is 48 light-years away: two stars of less than a quarter of the Sun's mass that eclipse
each other every 1.27 days. It is a benchmark for the smallest stars. We fitted 768 eclipses in
25 TESS sectors (a). The two stars are near-twins, only about 20 K apart, so they get one common
limb-darkening law. Small wiggles of up to 0.08% remain, and they look alike in the first and the
second half of the data. So something lasting causes them: a limb-darkening law that is too simple,
or spots that stay in place.

| | This project | Morales et al. 2009 | Martin et al. 2024 |
|---|---|---|---|
| mass of star A (M☉) | **0.2304 ± 0.0009** | 0.2310 ± 0.0009 | 0.22507 ± 0.00024 |
| mass of star B (M☉) | **0.2135 ± 0.0008** | 0.2141 ± 0.0010 | 0.21017 ± 0.00028 |
| radius of star A (R☉) | **0.2509 ± 0.0018** | 0.2534 ± 0.0019 | 0.25113 ± 0.00016 |
| radius of star B (R☉) | **0.2404 ± 0.0021** | 0.2396 ± 0.0015 | 0.23732 ± 0.00014 |
| average radius (R☉) | **0.2457 ± 0.0006** | 0.2465 | 0.2442 |

**Puzzle 1: two answers for the mass (b).** Morales et al. and Martin et al. used the same 233
velocities from the 1980s and got masses 2.6% and 1.9% apart. We reproduce both within 0.5%. The
printed errors of these velocities are far too small: the fit's χ² per measurement is 25 instead
of 1. Taken at face value, they let a few supposedly superb measurements rule the fit, and the
masses come out low (0.224 and 0.209 M☉). With an extra error of 0.5 km/s or more they are 0.230
and 0.213, whatever its size. Gaia DR4's own velocities are still too few and too rough to decide.

**Puzzle 2: the slow ellipse (d).** The ellipse of CM Dra should turn by 0.0019° per orbit
(general relativity and bulges). Morales et al. measured only an eighth of that. But eclipse
times do not measure the turning by itself. They measure it multiplied by e sin ω, a
number that says how unequal the two eclipses are in length. Our clock gives a product of (2.1 ±
0.2) × 10⁻⁶ degrees per orbit:

- with the published e sin ω ≈ 0.005 the ellipse turns more than four times too slowly;
- with e sin ω = 0.0011 ± 0.0001 it turns exactly as theory says.

The TESS light curves cannot tell these apart on their own. If each star may have its own limb
darkening, anything from −0.005 to +0.005 fits. With one common law, which twins should share,
they give 0.0008 ± 0.0008: consistent with theory. The velocities alone prefer 0.0036 ± 0.0013,
1.9σ above it. So this is our suggestion, not a proof: there may be no puzzle. Kalomeni & Yakut
(2025) found something similar: their fit of the eclipse times without a planet has a small
ellipse that turns at about the predicted rate.

**No planet needed (c).** The eclipses drift by about a minute over half a century, which has been
read as the pull of a planet. But CM Dra crosses the sky quickly (1.6″ a year), and that alone
changes its distance in a way that makes a steady clock seem to slow down, by 3.0 parts in 10⁹ per
year. The nearby white dwarf may add or subtract up to 1.0. We measure 1.9 ± 0.4, which leaves
nothing for a planet to do.

### 8. Mass, brightness and size

![Mass–luminosity and mass–radius relations](figures/08_mass_luminosity_radius.png)

DEBCat (Southworth 2015) lists 388 pairs, 776 stars between 0.11 and 27 M☉, with median errors
of 0.8% in both mass and radius. Dark grey stars are on the main sequence, burning hydrogen in
their cores like the Sun; light grey ones are giants, subgiants or newborn stars.

**Mass decides brightness (a).** The catalogue's star of 22 M☉ shines 37 million times as brightly
as its star of 0.21 M☉. No single power law describes the climb; it takes six (c):

| Mass range (M☉) | Exponent p in L ∝ M^p, ours | Eker et al. 2018 | Difference | Stars |
|---|---|---|---|---|
| 0.18–0.45 | 1.79 ± 0.13 | 2.03 ± 0.14 | −1.3σ | 24 |
| 0.45–0.72 | 4.98 ± 0.37 | 4.57 ± 0.32 | +0.8σ | 44 |
| 0.72–1.05 | 5.54 ± 0.33 | 5.74 ± 0.41 | −0.4σ | 80 |
| 1.05–2.4 | 4.16 ± 0.06 | 4.33 ± 0.09 | −1.6σ | 350 |
| 2.4–7 | 3.77 ± 0.10 | 3.97 ± 0.14 | −1.1σ | 46 |
| 7–31 | 3.09 ± 0.12 | 2.87 ± 0.16 | +1.2σ | 58 |

Eker et al.'s own 509 stars, run through our code, give back their six slopes within 0.03.

**Size is less strict (b).** A star's radius also depends on its age: the blue lines show computed
stars from 0.1 to 10 billion years old. Above the Sun's mass, stars swell noticeably before they
leave the main sequence.

**Composition matters too.** The 15 metal-poor main-sequence stars (green) are typically 3.2
times brighter than others of the same mass. Twelve of them belong to old globular clusters, so
two effects add up. In MIST models of 0.7–0.85 M☉, having only 56% of the Sun's heavy elements
makes a star 30–47% brighter at the same age, and ageing from 5 to 12 billion years adds 19–49%.

### 9. How long stars live

![Main-sequence lifetimes](figures/09_lifetimes.png)

A star's fuel is proportional to its mass M, and it burns it at the rate L. So it should live for
a time ∝ M/L, and with L ∝ M^3.5 that gives the textbook rule: life ∝ M^−2.5 (dashed line in a).
The grey dots apply M/L to every weighed star. The blue line is the real thing, computed star by
star with MIST.

| Mass (M☉) | Life on the main sequence | Share of the star's hydrogen burnt |
|---|---|---|
| 0.1 | 3,300 billion years | 83% |
| 0.3 | 440 billion | 29% |
| 0.5 | 90 billion | 16% |
| 0.8 | 23 billion | 19% |
| 1 | 10.3 billion | 17% |
| 1.5 | 2.4 billion | 14% |
| 2 | 1.04 billion | 15% |
| 5 | 97 million | 20% |
| 10 | 23 million | 26% |
| 30 | 5.8 million | 44% |

- **The exponent is not constant (b).** It is −3.6 for 0.65–1 M☉, −3.3 for 1–2, −2.6 for 2–5,
  −2.1 for 5–10 and −1.3 for 10–30. Over the whole range of 1–30 M☉ it averages −2.4: the
  textbook rule is a fair average and a poor local guide.
- **Why (c).** L ∝ M^3.5 is itself an average, and stars differ in how much of their fuel they
  can reach. The smallest ones are stirred from centre to surface and burn most of their
  hydrogen. The Sun burns only a sixth of it. Heavy stars have large stirred cores.
- **For star clusters.** The brightest star still on the main sequence tells a cluster's age. In
  these models its mass is 4.8 M☉ at 110 million years, 2.4 at 650 million, 1.28 at 4 billion and
  0.96 at 12 billion. For old clusters the right exponent lies between −3.3 and −3.8, not at −2.5.

*A trap in the models.* MIST stops its stars of up to 0.6 M☉ when 1% of hydrogen is left in the
centre, and heavier ones when it is gone. That last percent is another 11% of a star's life at
0.7 M☉. So the curves in b and c come in two pieces, and no slope is measured across the gap.

### 10. Red dwarfs that are too large

![Radius inflation](figures/10_swollen_red_dwarfs.png)

Models have trouble with small stars. DEBCat has 84 main-sequence stars between 0.1 and 0.8 M☉
(leaving out the metal-poor ones, which the models here do not describe). Of these, 83% are larger
than MIST computes for their mass, typically by 4.5%. A second set of models, BHAC15, gives the
same picture (89%, 5.0%).

**The closer the pair, the larger its stars (b).**

| Orbital period | Typical excess | Stars |
|---|---|---|
| 0.15–0.6 days | +8.6% | 10 |
| 0.6–1.5 days | +7.1% | 14 |
| 1.5–4 days | +3.8% | 24 |
| 4–12 days | +5.3% | 19 |
| 12–75 days | +0.8% | 17 |

A factor of 10 in period takes away 4.1 ± 0.7 percentage points. We shuffled the periods among the
58 systems 20,000 times, and no shuffle gave a link as strong. Kraus et al. (2011) had found the
same with fewer stars: +4.8 ± 1.0% below one day and +1.7 ± 0.7% above 1.5 days (12 stars each).

The usual explanation: tides make the stars of close pairs spin as fast as they orbit, fast spin
drives strong magnetic fields, and fields and starspots hold back the heat and puff the star up.
Our data show the link with the period, not the reason. But two simpler reasons do not work. Age is
one: from 5 to 10 billion years, stars below 0.7 M☉ grow by only 1–3%. Mass is the other: close
pairs have the larger stars in each of three mass ranges taken alone.

### 11. Gaia's two million

![Gaia's eclipsing-binary candidates](figures/11_gaia_eclipsing_binaries.png)

Gaia flags stars whose brightness dips like that of an eclipsing pair: 2,184,477 candidates in
DR3 and **2,392,500** in DR4. We asked the archive to count them by place and by period.

- **Where.** They follow the stars: 78% lie within 10° of the Milky Way's plane, thinned along
  the middle by dust, and the two Magellanic Clouds stand out. AI Phe and CM Dra lie far from the
  crowd.
- **How fast.** The most common period is 0.35 days, and 53% are below half a day: pairs so close
  that the stars nearly touch or do touch (project M5). That is the opposite of DEBCat, where
  1% are below half a day and the median is 5.5 days.
- **What DR4 changes.** With its longer record it has five times as many candidates with periods
  above 100 days (12,800 against 2,600), and most of DR3's suspicious spikes at long periods are
  gone. A period can still be wrong by a factor of two when the two eclipses look alike: DR4 lists
  CM Dra at 0.634 days, half of the truth.

## Watch it yourself

`next_eclipses.py` lists the coming eclipses of both systems, optionally only those that a given
place can see at night, high enough:

```bash
python next_eclipses.py --start 2027-01-10 --days 25 --site 28.30 -16.51
```

```text
UTC (middle)      star    eclipse      lasts  depth  height  Sun
2027-01-13 06:26  CM Dra  primary      1.3 h    47%     42°  -20°
2027-01-20 05:49  CM Dra  secondary    1.3 h    45%     40°  -28°
2027-01-27 05:17  CM Dra  primary      1.3 h    47%     40°  -35°
2027-02-03 04:40  CM Dra  secondary    1.3 h    45%     39°  -42°
```

- **CM Dra is the one for a small or rented telescope.** Magnitude 13 (11.5 in Gaia's broad
  band), declination +57°, an eclipse every 15 hours that lasts 76 minutes and takes away nearly
  half of the light. With one image a minute and 1% noise, one eclipse gives its middle to about
  5 seconds; with 0.3% noise, to 2 seconds. Such times, year after year, are what the clock in
  figure 7c is made of. Record the time of every image to a second or better.
- **AI Phe needs several telescopes around the globe.** It is brighter (8.6) but far south
  (declination −46°), and its primary eclipse lasts 15 hours, more than one place can follow in a
  night. The flat bottom around the middle lasts about 23 minutes; it will be gone after the 2090s.

## The physics in brief

- **Masses from speeds.** The two stars circle their common centre of mass, the lighter one
  faster. With both speed amplitudes K₁ and K₂ (km/s) and the period P, Kepler's and Newton's
  laws give `M₁ sin³i = P K₂ (K₁ + K₂)² (1 − e²)^(3/2) / (2πG)`, and the same with 1 and 2
  swapped. The eclipses give the tilt i. No distance is needed.
- **Radii from eclipses.** The time a star needs to cross the other, times their speed, is a
  length. The light curve gives the radii as fractions of the orbit, and the speeds give the
  orbit in kilometres.
- **Limb darkening.** At the edge of a star's disc we look less deep, into cooler gas, so the edge
  is fainter. That rounds the bottom of an eclipse. Tables from model atmospheres start the fit;
  the light curves refine them.
- **Third light.** TESS's pixels are 21″ wide, so neighbours leak in and make eclipses look
  shallower. The SPOC pipeline estimates how much; the fit may correct it a little, and AI Phe's
  third star adds 0.2%.
- **Light needs time.** Eclipses are seen late when the pair is on the far side of its orbit
  around the third star. That is how the clock reveals the third star.
- **Turning ellipses.** An orbit under Newton's gravity between two points is a fixed ellipse.
  Bulges and general relativity turn it slowly in its plane.

## Method

| Step | Module | What it does |
|---|---|---|
| downloads | `fetch_data.py` | 153 files with address, size, SHA-256 and date in `data/manifest.json`; resumes, falls back to mirrors |
| light curves | `tess.py` | reads the SPOC files, cuts windows around the eclipses |
| eclipse model | `eclipse.py`, `limb.py` | light lost behind a limb-darkened disc (exact ring integrals), Kepler orbits, light travel time, limb-darkening tables |
| fits | `fitting.py`, `fit_aiphe.py`, `fit_cmdra.py` | shared eclipse shape; trends, stray light and times solved exactly inside each step; variants |
| spectra | `spectra.py`, `velocities.py` | cosmic-ray removal, disentangling, velocities; published velocities and time scales |
| three stars | `triple.py`, `fit_triple.py`, `astrometry.py` | the three-body integrator, the joint fit (16 free numbers) and its sampling, Gaia/Hipparcos/VLTI positions, past and future |
| images | `sphere.py` | SPHERE exposures: centring, bad pixels, glare model, the search, planted stars |
| other stars | `relations.py`, `models.py`, `population.py` | DEBCat, MIST and BHAC15, relations, lifetimes, radius excess, Gaia counts |
| literature | `literature.py` | every published number used, with its source |
| figures, page | `figures.py`, `plotstyle.py`, `explorer.py`, `explorer_core.js`, `explorer_template.html` | the 11 figures (PNG and SVG) and the interactive page |
| calendar | `next_eclipses.py` | coming eclipses in UTC |
| checks | `test_physics.py` | the self-checks below |

## Validation

`python test_physics.py` runs 117 checks in about a minute, against answers that this project
does not compute itself:

| Check | Result |
|---|---|
| light hidden by a uniform disc against the area of two overlapping circles | 2 × 10⁻¹⁵ |
| ... by a limb-darkened disc against brute-force integration | 10⁻¹⁰ |
| Mercury's relativistic precession | 42.98″ per century |
| published velocities → published masses and radii (Maxted 2020; Morales 2009) | within 0.1% |
| made-up light curves, spectra and velocities with known answers | recovered |
| 60 made-up AI Phe light curves | average offsets below 0.06 of the error bar |
| three-body integrator against the N-body code REBOUND, 49 years | the pair's orbit to 0.1 s, the third star to 1 km |
| tipping of the pair's plane against the textbook formula | 0.0644° per turn, both |
| Gaia's parallax from our own fit of its 110 passes | 5.850 mas (Gaia DR3: 5.907) |
| SPHERE's north and scale from a pair of stars also seen by Gaia | 133.1° and 5.00″ (Gaia: 133.4°, 5.02″) |
| a 2% star planted in an image | found at 1.95% |
| Eker et al.'s 509 stars through our mass–luminosity fit | their six exponents within 0.03 |
| the calendar's light-travel correction against TESS's own | to 0.7 s (TESS itself is up to 1.3 light-seconds from Earth) |
| the page's JavaScript against the Python code | 5 × 10⁻¹¹ |

## Data and credits

Everything is public and free, without any account. Downloaded on 24 December 2026, 2.8 GB in all.

| Data | Source | Size |
|---|---|---|
| light curves: 8 sectors of AI Phe, 25 of CM Dra (SPOC, 2-minute) | TESS, NASA; from MAST | 63 MB |
| 36 HARPS spectra of AI Phe, 2011–2017 | ESO Science Archive | 190 MB |
| 31 SPHERE image files of 15 stars, 2018–19 | ESO Science Archive | 1.9 GB |
| Gaia DR4: AI Phe's single passes, both stars' velocities; counts of candidates in DR3 and DR4 | ESA/Gaia/DPAC | 1.4 MB |
| VLTI positions, CORAVEL, UCLES, CHIRON and CfA velocities, eclipse times | the papers below, from arXiv and VizieR | 62 MB |
| DEBCat, September 2026 | Southworth 2015; Keele University, via a copy (see below) | 0.1 MB |
| MIST v2.5 and BHAC15 stellar models | Dotter 2016; Choi et al. 2016; Baraffe et al. 2015 | 570 MB |
| the Sun's spectrum, as the starting template | Reiners et al. 2016 | 67 MB |
| 2MASS, Hipparcos–Gaia accelerations, limb-darkening and stellar-structure tables | VizieR | 0.6 MB |

- Based on data obtained from the ESO Science Archive Facility under programmes 087.C-0012,
  089.C-0415, 092.C-0454, 093.C-0417, 094.C-0428, 094.D-0056, 096.C-0417, 097.C-0571,
  098.C-0292, 099.D-0380 and 0100.D-0339 (HARPS), 0101.C-0252 and 0102.C-0367 (SPHERE), and
  074.C-0074 (NACO, the first try in section 5).
- This work has made use of data from the European Space Agency mission Gaia, processed by the
  Gaia Data Processing and Analysis Consortium (DPAC).
- This project includes data collected with the TESS mission, obtained from the MAST data archive at
  the Space Telescope Science Institute. Funding for the TESS mission is provided by the NASA
  Explorer Program.

**Papers used.**

- *AI Phe:* Andersen et al. 1988 (A&A 196, 128); Hełminiak et al. 2009 (MNRAS 400, 969);
  Kirkby-Kent et al. 2016 (A&A 591, A124); Sybilski et al. 2018 (MNRAS 478, 1942); Gallenne et al.
  2019 (A&A 632, A31); Maxted et al. 2020 (MNRAS 498, 332); Maxted et al. 2026 (arXiv:2607.17976,
  temperatures and composition).
- *CM Dra:* Metcalfe et al. 1996; Morales et al. 2009 (ApJ 691, 1400); Martin et al. 2024 (MNRAS
  528, 963); Kalomeni & Yakut 2025 (arXiv:2507.17035).
- *Relations:* Southworth 2015 (DEBCat); Eker et al. 2015 (AJ 149, 131) and 2018 (MNRAS 479, 5491);
  Kraus et al. 2011 (ApJ 728, 48).
- *Methods:* Simon & Sturm 1994 and Hadrava 1995 (disentangling); Maxted 2018 and Claret 2017 (limb
  darkening); Claret 2019 (stellar interiors); Brandt 2021 (Hipparcos–Gaia catalogue); Lo Curto et
  al. 2015 (HARPS's new fibre); Maire et al. 2016 (SPHERE's orientation and scale).

## Caveats

- **The image is evidence, not a portrait.** The light is where the orbit says and as bright as it
  should be, but it was dug out of a glare 200 times brighter with a recipe we wrote, and its
  distance from the pair is poorly measured. A dedicated observation should confirm it.
- **The masses' tiny errors.** They cover the effects we could vary. Nobody else's values are precise
  enough yet to test them.
- **Fourteen eclipses, five different years.** The tilt per sector scatters by 0.004°, more than the
  noise. The radius of the F star moves by 0.2% with the treatment of the sky background.
- **CM Dra's single radii lean on an assumption:** one limb-darkening law for both stars. Their average
  does not. Starspots can shift single eclipse times; the 763 we use scatter by 2 seconds.
- **DEBCat is not a fair sample.** Bright, well-separated, well-studied pairs are favoured. Stars in
  very close pairs (the swollen ones) may not stand for single stars.
- **Ages in DEBCat are unknown,** so the scatter in figure 8 mixes age, composition and error.
- **Gaia's table lists candidates.** Some are not eclipsing pairs, and faint, crowded regions are
  incomplete.
- **MIST at −0.12 dex** is interpolated between two compositions, −0.25 and 0.

## Changes to the plan

- **More data than planned.** The plan expected less than 50 MB, a TESS light curve plus published
  velocities. The HARPS spectra, SPHERE images and stellar models make it 2.8 GB.
- **AI Phe became a three-body problem.** With one fixed clock its velocities do not fit. The third
  star, its place in the images and the tipping orbit were not in the plan.
- **Gaia DR4** appeared in December 2026, just in time. The plan used DR3 only.
- **Use TESS's raw light curve for deep eclipses.** SPOC's cleaned version (PDCSAP) is thrown off by
  AI Phe's deep eclipses and waves by 3% in sector 2, where the raw one (SAP) waves by 0.2%.
- **B8 is not built yet.** The plan has this project build on it. The lifetimes and turnoff masses of
  section 9 are ready for it (`relations.turnoff_mass`).
- **DEBCat's own server** did not answer. We used the copy that project M2 had fetched in October
  2026. Without that copy the script takes the Internet Archive's of May 2026, which has 374
  systems instead of 388, so some numbers will differ slightly. VizieR was reached partly through
  its mirrors.

## Running it

```bash
cd astrophysics/82-eclipsing-binaries
python run.py               # fetch what is missing (2.8 GB the first time), every step that has no
                            # saved result, the 11 figures, the page, data/results.json, a summary
python run.py --force       # recompute everything from the raw files
python run.py --check       # also run the self-checks
python fetch_data.py        # downloads only
python figures.py 4 6       # redraw single figures
python next_eclipses.py     # when to watch
python test_physics.py      # the self-checks alone
```

You need the shared `.venv` (numpy, scipy, numba, astropy, emcee, healpy, matplotlib, requests;
REBOUND for one check), `gzip`, and Node.js for the page's check. Computing everything takes about
20 minutes with 6 processes on a busy 16-core machine (set `B9_WORKERS`); after that a rerun takes
under a minute. Once the files are there, nothing needs the network: the whole computation was
repeated with the network cut off and gave the same results. `data/` is git-ignored.
