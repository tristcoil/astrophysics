# Q18 — Galaxies grow up: sizes, shapes and bars from Hubble to JWST

**How fast did galaxies grow? When did their discs settle, and when did bars appear? And can
we measure all of this ourselves, on the original images, for thousands of galaxies?**

This project uses public JWST and Hubble images of one patch of sky, the Extended Groth Strip
(98 square arcminutes, an eighth of the full Moon's disc). It measures the galaxies with its
own code and checks each step against published results.

- **Sizes.** It fits 6,888 galaxies heavier than 10⁹ suns, at redshifts 0.5 to 9, in six
  JWST filters. 5,549 of them get a trustworthy size.
- **Shapes.** It measures how lopsided and how clumpy they are. And it works out what
  three-dimensional shapes they have, from how often they look round.
- **Bars.** A program searches 651 massive discs for a bar, the straight beam of stars that
  crosses the centre of many spirals. Galaxy Zoo's volunteers have judged many of the same
  galaxies, and that shows how often the program is wrong.
- **A control for distance.** Distance alone makes a galaxy look fainter and smoother. So we
  also move real galaxies farther away in the computer, hide them in real images and measure
  them again. Only a difference from these copies counts as a real change.
- **Two telescopes.** It compares the same galaxies as Hubble and as JWST saw them.

**The answers:**

- **Galaxies of the same mass used to be much smaller.**
  - A star-forming galaxy of 50 billion suns had half its light within 5.1 kpc at z = 0.8,
    but within 1.6 kpc at z = 5.3. The size goes as (1 + z) to the power
    **−0.97 ± 0.08**.
  - Quiescent galaxies, which have stopped making stars, were smaller still and changed
    faster: power **−1.72 ± 0.21** between z = 0.5 and 2.5.
  - Published values are −0.75 and −1.48 (Hubble, up to z = 3; van der Wel et al. 2014) and
    −1.21 ± 0.05 (JWST, star-forming galaxies at z = 2–10; Yang et al. 2025).
  - The weakest link is not the size but the mass in stars. With masses from three other
    programs our −0.98 would become −0.74 to −0.88 for the same galaxies.
- **The Milky Way's ancestors** grew from 1.6 kpc at z = 3 to 4.2 kpc at z = 0.5. In those
  6 billion years their mass in stars grew eightfold.
- **Discs settled first in heavy galaxies.** Beyond z = 3, **80 ± 5%** of the galaxies of
  1–3 billion suns are elongated, more like cigars than like round discs. At z = 0.5–1 it is
  30 ± 8%. Among galaxies of 10–30 billion suns the elongated ones are a minority at all
  times: 41 ± 7% beyond z = 3 and about 20% since z = 2.
- **Early galaxies were messier than their pictures show.** In the pictures, massive
  star-forming galaxies at z = 3–5 look no more lopsided than those at z = 1. But copies of
  z ≈ 1.25 galaxies, moved out to z = 3–7, look clearly tidier than the real galaxies there.
  The real ones are **1.3 to 1.5 times** as lopsided. At z = 2–3 the excess is 10–30% and no
  longer certain.
- **Bars are more than 10 billion years old, and long ones used to be rarer.**
  - The program calls 22% of the discs at z = 1–1.5 barred, and 9% of those beyond z = 2. If
    discs had not changed, it would still call 19% there. So long bars were about **half as
    common**. The probability of such a drop by luck is 0.0006.
  - If bars were as small as the discs of that time, the blur would hide many of them, and
    the program would call 12%. That does not differ clearly from 9%. Whether short bars were
    rarer too stays open.
- **Hubble measured sizes correctly but missed the reddest galaxies.** For 945 galaxies the
  two telescopes agree to 3% on average. Beyond z = 3, one in ten galaxies above 10 billion
  suns (26 of 253) is missing from Hubble's catalogue. Most of these are very dusty.

(Redshift z is a clock: z = 1 is 5.8 billion years after the Big Bang, z = 3 is 2.1 billion,
z = 5 is 1.2 billion. One kiloparsec, kpc, is 3,260 light-years.)

**Interactive:** [figures/galaxies_explorer.html](figures/galaxies_explorer.html) is a time
machine with portraits of all 5,549 galaxies, and a quiz: can you spot the bars better than
the computer? [More below](#see-it-yourself).

---

## Results

### 1. The Milky Way's family tree

![Five rows of seven galaxies each, from redshift 5 at the top to 0.5 at the bottom, growing from small blue blobs to large spirals](figures/01_family_tree.png)

Nobody can watch one galaxy grow. But the ranking of galaxies by mass changes slowly, so it
tells which distant galaxies may be our ancestors. A galaxy that is the N-th heaviest in its
volume today was roughly the N-th heaviest then. This is called *abundance matching*. It uses
published counts of galaxies by mass (Weaver et al. 2023; Shuntov et al. 2025) and starts
from 50 billion suns today, the mass of the Milky Way's stars.

| redshift | after the Big Bang | ancestor's mass in stars | galaxies found | half-light radius |
|---|---|---|---|---|
| 5 | 1.2 billion years | 0.5 billion suns | 423 | about 1.0 kpc (only 42 are bright enough) |
| 3 | 2.1 | 5 | 174 | 1.6 kpc |
| 2 | 3.2 | 14 | 141 | 2.5 kpc |
| 1 | 5.8 | 32 | 43 | 3.8 kpc |
| 0.5 | 8.4 | 42 | 10 | 4.2 kpc |

The seven galaxies in each row were drawn at random from the star-forming ones of that mass,
so nobody picked the pretty ones. All frames are 30 kpc wide. They all show the same colours
of light *as it left the galaxy*. For z = 5 that takes JWST's reddest filters, for z = 0.5 two
of Hubble's.

In this draw the ancestors at z = 5 are small blue blobs. At z = 3 several are chains of
clumps. At z = 2 a first spiral stands beside tails and close neighbours. At z = 1 most are
orderly discs with yellow centres and bluer arms. Seven per row are an illustration; sections
3 to 8 do the counting.

### 2. How a galaxy is measured

![Left: four galaxies, their smooth models and the differences. Right: our sizes against two published catalogues](figures/02_how_it_works.png)

Each galaxy is described by one smooth ellipse of light, the *Sérsic law*. It has three
numbers that matter here:

- **R_e**, the half-light radius: half of the light comes from inside it. We quote it along
  the long axis of the ellipse, as van der Wel et al. do.
- **n**, how strongly the light crowds into the centre: about 1 for a disc, about 4 for a
  classic elliptical.
- **q**, width divided by length.

The program blurs the model exactly as the telescope blurs, compares it with the image and
improves it until the difference is as small as possible. Close neighbours are fitted at the
same time. The blur is learned from about 100 stars per filter in the same image. What
remains (third column) is what no smooth ellipse can describe: spiral arms and clumps.

Two teams have fitted the same galaxies with other software. Against McGrath et al. (2026,
JWST) our sizes differ by +1% on average, with a typical scatter of 9%. In Hubble's images,
against van der Wel et al., it is 0% and 5%.

### 3. Heavier galaxies are larger, but not by much

![Half-light radius against mass in eight redshift slices](figures/03_size_mass.png)

Each dot is one galaxy. The lines are the fitted relations; the dashed ones are Hubble's
(van der Wel et al. 2014).

- **Star-forming galaxies (blue)** with ten times the mass are only 1.4 to 1.9 times as
  large. This holds in every slice up to z = 5; beyond it we had to fix the slope.
- **Quiescent galaxies (orange)** are smaller at the same mass: 2.2 times smaller at z = 0.8
  and 4 times smaller at z = 2.3. Their size rises more steeply with mass. Beyond z = 2.5
  there are too few of them for a relation.

Sizes at 50 billion suns:

| redshift | after the Big Bang | star-forming | galaxies | quiescent | galaxies |
|---|---|---|---|---|---|
| 0.77 | 6.8 billion years | 5.1 kpc | 296 | 2.3 kpc | 43 |
| 1.24 | 4.9 | 4.7 | 482 | 1.7 | 70 |
| 1.77 | 3.6 | 3.9 | 481 | 1.1 | 42 |
| 2.27 | 2.8 | 3.4 | 409 | 0.84 | 24 |
| 2.74 | 2.3 | 2.4 | 219 | – | 8 |
| 3.42 | 1.8 | 2.4 | 354 | – | 8 |
| 4.46 | 1.3 | 1.9 | 122 | – | 1 |
| 5.30 | 1.1 | 1.6 | 58 | – | 0 |

(Galaxies counted above 3 billion suns for star-forming and 20 billion for quiescent ones.)

### 4. The growth law

![Size at fixed mass against redshift, star-forming galaxies on the left, quiescent on the right](figures/04_growth.png)

- **Star-forming galaxies:** R_e ∝ (1 + z)^(−0.97 ± 0.08).
  - Below z = 3 alone we get −0.92 ± 0.14, above z = 2 alone −1.11 ± 0.19.
  - This fits between Hubble's −0.75 for the later time and JWST's −1.21 for the earlier.
- **Why?** The simplest idea is that a disc's size is a fixed share of its dark halo.
  Halos of one mass were smaller when the universe was denser: their radius goes as
  H^(−2/3), where H is the expansion rate. Our sizes go as H^(**−0.71 ± 0.06**).
- **Quiescent galaxies:** (1 + z)^(−1.72 ± 0.21). They grew faster although they hardly make
  stars. The usual explanations are small mergers that add stars to their outskirts, and
  newcomers: galaxies that stopped later were already larger.
- **Do not stretch the law to today.** (1 + z)^−0.97 predicts 8.1 kpc at z = 0.25, where van
  der Wel et al. measured 7.2. The version with H gives 6.9.

This is not how a single galaxy grows. It compares galaxies of the *same* mass at different
times, while every real galaxy also gains mass. The ancestors in section 1 follow both.

### 5. What the answer depends on

![Left: sizes against wavelength. Middle and right: the growth exponent under sixteen choices](figures/05_wavelength.png)

**Colour of the light.** Galaxies are smaller in red light, because their centres are older
and dustier than their outskirts. Between 0.5 and 1 micron the size of a star-forming galaxy
shrinks by 7% at 2 billion suns and by 26% at 60 billion. For quiescent galaxies it is 9 to
13% at any mass. One filter sees bluer light in more distant galaxies. So with a single filter
the growth comes out wrong: −0.58 in F200W instead of −0.97. That is why all sizes here are
taken at the same 0.5 micron in the galaxy's own frame.

**One change at a time.** The other panels repeat the whole analysis with one choice changed.

- Other cuts, class borders or only spectroscopic redshifts hardly matter for star-forming
  galaxies (−0.96 to −1.01).
- The CEERS team's sizes in our analysis give −1.16. On average theirs equal ours, but bright
  galaxies are up to 10% larger in their list and faint ones up to 10% smaller. Our sizes show
  no such trend for artificial galaxies (section 10), but those have no arms or clumps.
- **The mass in stars matters most.** It is estimated from colours, and programs disagree by
  a factor that changes with redshift. At z = 2–3 LePhare's masses are 2.6 times lower than
  ours. With masses from other programs the exponent runs from −0.74 to −0.88 for star-forming
  galaxies, and from −1.2 to −2.2 for quiescent ones. Our error bars do not contain this.

### 6. How messy were young galaxies?

![Asymmetry, roughness and share of clumpy galaxies against redshift, with the moved control galaxies](figures/06_smooth.png)

Three measures of mess in galaxies above 10 billion suns, always in the light closest to 0.5
micron in the galaxy's own frame:

- **Lopsided:** turn the picture by 180 degrees and subtract it from itself. The share of
  light left over is the *asymmetry*.
- **Rough:** the share of light that the smooth ellipse misses.
- **Clumpy or merging:** galaxies whose brightest spots are spread out (*Gini–M20*, the line
  of Lotz et al. 2008).

The blue points alone would say that nothing much changed. **The green lines show what is
missing.** They are star-forming galaxies of z ≈ 1.25, moved to higher redshift by the
computer: dimmed, blurred, hidden in the real image of the matching filter, and brightened to
what galaxies of their mass really shone with then. The dashed line keeps their size. The
solid line also shrinks them to the size discs had. Both lose much of their mess on the way,
because faint and small details drown.

Real galaxies do not follow that line down, so they really were messier. At z = 3–7:

| | real ÷ moved and shrunk | real ÷ moved only |
|---|---|---|
| asymmetry | 1.27 ± 0.11 | 1.47 ± 0.14 |
| light missed by a smooth ellipse | 1.45 ± 0.09 | 1.18 ± 0.07 |
| share called clumpy or merging | 2.8 ± 0.6 | 1.6 ± 0.3 |

At z = 2–3 the asymmetry ratios are 1.12 ± 0.09 and 1.29 ± 0.12. The extra mess was fading by
then, but these errors are too large to say exactly when it went.

Quiescent galaxies are tidy as far back as we can follow them (z ≈ 2.3): their asymmetry is
0.06 to 0.07, a third of the star-forming ones'. Their light seems less crowded into the
centre at higher redshift, but moved copies show the same drop. That one is an effect of
distance.

### 7. Discs or cigars?

![Left: how round light galaxies look, late and early. Right: share of elongated galaxies against redshift for three masses](figures/07_three_dimensions.png)

One picture cannot tell a disc seen from the side from a cigar. A whole population can,
because we see galaxies from random directions. Thin round discs would look rounder than
0.6 (width over length) in 42% of the cases. Of the galaxies of 1–3 billion suns beyond
z = 3, only 22% do. Most of them must be long in three dimensions as well.

The fit turns such counts into shares of elongated, disc-like and ball-like galaxies, with
the borders of van der Wel et al. (2014b):

| elongated (%) | z = 0.5–1 | 1–1.5 | 1.5–2 | 2–2.5 | 2.5–3 | 3–8 |
|---|---|---|---|---|---|---|
| 1–3 billion suns | 30 ± 8 | 49 ± 6 | 69 ± 6 | 74 ± 7 | 92 ± 8 | 80 ± 5 |
| 3–10 billion | 35 ± 7 | 33 ± 9 | 43 ± 6 | 53 ± 10 | 59 ± 14 | 73 ± 9 |
| 10–30 billion | 22 ± 11 | 22 ± 11 | 21 ± 10 | 30 ± 12 | 36 ± 13 | 41 ± 7 |

- **The heavier a galaxy, the earlier it became a round disc.** Among the lightest, the
  elongated ones stop being the majority around z ≈ 1.2, in the middle group around z ≈ 2. In
  the heaviest group they never are, back to z = 3–8.
- Pandya et al. (2024) found the same in the same field with other sizes and another method
  (grey symbols). All 54 shares agree within the errors.
- **Could faint round discs simply be missed?** A disc seen from the front spreads its light
  thinly. If that were the reason, the round ones should be there among bright galaxies. But
  in the brightest third of the lightest group at z = 3–8 only 26 ± 3% look round, far from
  42%. And artificial faint discs, sent through the whole analysis, are recognised as discs
  (98%).
- "Elongated" includes long, flat ovals. The data do not separate them from true cigars. For
  the heavy group the split between disc and ball is uncertain too.

### 8. Bars

![Twelve galaxies called barred by the program, and six that fooled it](figures/08_bars.png)

A bar is a straight feature inside a rounder disc. Going outwards from the centre, the
contours of equal brightness become longer and longer while their direction stays the same.
At the end of the bar they turn round again. The program looks for exactly this, after
turning the tilted disc face-on.

**It is no expert.** Tested on 500 galaxies that Galaxy Zoo's volunteers have judged, it finds
**50 ± 5%** of their bars and sees one in **12 ± 2%** of the galaxies they call unbarred.
Tilted discs and pairs of clumps fool it (bottom row). By eye, about half of the galaxies it
calls barred convince us. People disagree as well: of 31 bars that Le Conte et al. (2024)
found by eye here, the volunteers call only 19 barred.

![Left: share of discs called barred, with the moved control galaxies. Right: five published or own bar fractions](figures/09_bar_fraction.png)

Such a finder can still measure *change*, if the same finder also searches galaxies whose
bars we know. The control is again made of real galaxies: 234 discs from z ≈ 1.16, moved
farther away.

| redshift | discs | called barred | expected if discs never changed | expected if they were only smaller |
|---|---|---|---|---|
| 0.5–1 | 98 | 17 (17%) | 20% | 20% |
| 1–1.5 | 171 | 37 (22%) | 20% | 19% |
| 1.5–2 | 135 | 20 (15%) | 19% | 16% |
| 2–3 | 172 | 19 (11%) | 20% | 12% |
| 3–4 | 75 | 4 (5%) | 18% | 10% |

- **Distance alone hardly hides these bars:** 20% become 18% at z = 3.5. In the sharp F200W
  image a bar of a few kiloparsecs is still resolved.
- **So long bars really were rarer.** Beyond z = 2 the program calls 23 of 247 discs (9.3%)
  where 19.0% are expected.
- **Short ones are another matter.** If bars shrink along with their discs, 11.6% are expected,
  and 9.3% is no clear deficit (probability 0.20). A strong bar must reach about three to four
  blur widths, some 2 kpc at z = 2, before the program finds even a third of them.
- **At z = 3–4 the program has nothing to say.** It calls 4 of 75, and its false alarms alone
  would give about 6.

The right panel compares five counts. Ours is scaled to the volunteers' value at z = 1–1.5.
All of them fall with redshift, from 16–28% at z < 1 to 3–10% at z = 3–4.

**The oldest clear bar here** is in EGS-23205 (z = 2.30 in the picture above). It was one of
the first barred galaxies that JWST found (Guo et al. 2023). Its redshift comes from colours:
2.30 in our catalogue, 2.12 in others. Either way its light left more than 10 billion years
ago. A bar needs an orderly, rotating disc, so at least some discs had settled by then.

### 9. The same galaxies, two telescopes

![Top: seven galaxies seen by Hubble and by JWST. Bottom: seven massive galaxies that Hubble's catalogue lacks](figures/10_hubble_and_jwst.png)

At the same wavelength JWST is three times sharper. Hubble already showed the long bars at
z ≈ 1, only blurred. What it could not record is light beyond 1.7 micron. In EGS-23205 (top,
z = 2.30) the bar stands out only there.

![Left: Hubble's sizes relative to JWST's. Right: share of massive galaxies missing from Hubble's catalogue](figures/11_hubble_sizes.png)

- **Hubble's sizes hold.** For 945 galaxies measured by both at 1.5 micron, with the same
  code, Hubble's are 3% smaller on average, with a scatter of 8%. For the largest galaxies
  (above 0.7 arcseconds) they are 8% smaller. We have not tested why.
- **The red limit did hurt.** Below z = 2 Hubble's catalogue lacks one of 811 massive galaxies.
  At z = 3–4 it lacks 17 of 184, beyond that 9 of 69. The missing ones are dusty: 82% have more
  than two magnitudes of extinction in green light, against 25% of all massive galaxies beyond
  z = 3. 17 of the 33 have a redshift from a spectrum, so they are no ghosts.

### 10. Tests with known answers

![Left: measured against true size for artificial galaxies. Right: share of artificial bars found against their length](figures/12_tests.png)

- **Sizes.** 900 artificial galaxies per filter were hidden in the real images and measured
  like the others. On average the size is right to better than 1%. In the worst group of
  brightness it is off by 5%. The real errors are about three times what the fit itself
  claims, and we use the real ones.
- **Bars.** Strong artificial bars are found in 6% of the cases at 2–3 blur widths, 31% at 3–4
  and 57% at 4–6. Of the very longest, beyond 9 widths, it finds only 39%. In smooth discs
  without a bar the program is fooled in 0.8% of the cases. So its false alarms come from the
  clumps and arms of real galaxies, not from noise.

## See it yourself

[figures/galaxies_explorer.html](figures/galaxies_explorer.html) is one file (3.6 MB, works
offline; download it and open it in a browser).

- **Time machine.** Move cosmic time and watch the crowd climb in a chart of size against mass.
  Every galaxy can be opened as a portrait of its own.
- **Distance makes a galaxy look tidy.** Eight galaxies on their way to z = 6, in the very
  images that were measured for section 6.
- **What Hubble saw, and what JWST adds.** Seven galaxies under a movable line.
- **Bar or no bar?** 24 galaxies drawn at random. You against the volunteers and the computer.

The same page is a private artifact at https://claude.ai/artifact/Kr9s2tPaFHUCUssZsJ56HD
(others can open it once it is shared). `explorer.py` writes the file.

## The physics in brief

- **Looking back.** Light from a distant galaxy left it long ago, and the expansion of the
  universe has stretched it by 1 + z since. So redshift gives the time, and it also moves the
  light to redder filters. A galaxy's green light arrives at 1 micron from z = 1 and at 3
  micron from z = 5. That is why this work needs an infrared telescope.
- **Dimming.** The same surface looks fainter by (1 + z)⁴ in total light. A disc at z = 3 is
  256 times fainter per square arcsecond than it would be nearby. Faint outer parts vanish
  first. (D7, `37-expansion-tests`, uses this effect as a test of the expansion itself.)
- **Apparent size hardly changes.** One kiloparsec covers nearly the same angle from z = 1
  to z = 3: 0.12 to 0.13 arcseconds. Distant galaxies look small because they *are* small.
- **Star-forming and quiescent.** Young stars are blue. But dust also reddens a galaxy, so one
  colour is not enough. Two colours (U−V and V−J) separate old from dusty.
- **Bars** grow in discs that rotate in an orderly way. They pull gas to the centre and feed
  star formation there. A bar is therefore a sign of a settled disc and a cause of change.

## Method

1. **Data** (`fetch_data.py`, `remote.py`, `mosaics.py`). Six JWST mosaics of the CEERS survey
   (F115W to F444W), all in one uniform reduction with 0.04-arcsecond pixels. Hubble's mosaics
   stay on their server; only the rows with wanted galaxies are read.
2. **Catalogue** (`catalogs.py`).
   - Positions, colours, photometric redshifts and masses come from the DAWN JWST Archive.
   - Spectroscopic redshifts replace the photometric ones where they exist (1,261 galaxies).
   - Masses are moved to the scale of 3D-HST, which van der Wel et al. used. That is a shift
     of −0.19 dex at z = 0.75 to −0.08 dex beyond z = 2.5.
   - Star-forming and quiescent galaxies are separated by two colours.
3. **Blur** (`psf.py`). The mosaics' pixels are too coarse for the sharpest filters. But about
   100 stars, each placed differently on the grid, together fix the blur at half-pixel steps.
4. **Fits** (`sersic.py`, `measure.py`, `fit_all.py`). A Sérsic fitter written for this
   project. It works in Fourier space, where blurring is a multiplication, and fits up to
   four neighbours along with the target.
5. **Size at 0.5 micron** (`restframe.py`), interpolated between the two nearest filters.
6. **Size against mass** (`sizemass.py`, `growth.py`), with the method of van der Wel et al.
   (2014). It allows for size and mass errors, wrongly classed galaxies and outliers.
7. **Shapes** (`shapes.py`, `smoothness.py`) with the public code `statmorph`, and
   **3-D shapes** (`shape3d.py`) from 40,000 viewing directions per shape.
8. **Moving galaxies** (`faraway.py`). The picture is rescaled, one filter's blur is
   exchanged for the other's, the light is dimmed, noise is added, and the result is hidden
   in an empty spot of the real mosaic.
9. **Bars** (`bars.py`, `bar_profiles.py`, `calibrate_bars.py`, `bar_tests.py`,
   `bar_fraction.py`). The thresholds were tuned on the volunteers' galaxies. The quoted
   rates come from galaxies that were left out of the tuning.
10. **Hubble** (`hubble.py`, `compare_hst.py`): the same fits on Hubble's F160W image.
11. **Ancestors** (`progenitors.py`, `familytree.py`), by constant number density.
12. **Output**: `figures.py` and `plotstyle.py` draw the figures, `analysis.py` writes all
    numbers to `results.json`, `explorer.py` builds the page. `pooled.py` lets long jobs
    continue after an interruption.

The cosmology is H₀ = 70 km/s/Mpc and Ωm = 0.3, as in McGrath et al.

## Validation

| Check | Ours | Reference |
|---|---|---|
| sizes in six JWST filters, 3,891–4,506 galaxies each | median difference 0 to +1.5%, scatter 7–11% | McGrath et al. 2026 |
| sizes in Hubble's F160W, 839 galaxies | median 0%, scatter 5% | van der Wel et al. 2012, 2014 |
| their growth law, redone from their released data | −0.79 ± 0.03 and −1.63 ± 0.05 | −0.75 and −1.48 |
| growth, star-forming galaxies above z = 2 | −1.11 ± 0.19 | −1.21 ± 0.05 (Yang et al. 2025) |
| 54 shares of 3-D shapes | χ² per share 0.60–0.71 | Pandya et al. 2024 |
| bar fraction, z = 2–3, scaled to the volunteers at z = 1–1.5 | 16% (13–21%) | 16% and 8% in two halves (Géron et al. 2025), 14% and 8% (Le Conte et al. 2024, 2025), 9% (Guo et al. 2025) |
| ancestors' masses up to z = 2 | within 0.065 dex | van Dokkum et al. 2013 |
| photometric redshifts, 1,261 galaxies | median −0.002, scatter 0.019, 6% far off | spectra |
| artificial galaxies, 900 per filter | median size error below 1% | true sizes |
| rendering of a blurred galaxy | within 0.1% of its peak | brute-force calculation |
| self-checks, one of which compares this text with `results.json` | 70 of 70 pass | `test_physics.py` |

## Data and credits

- **JWST images and catalogue:** the CEERS survey (Finkelstein et al.; ERS program 1345), in
  the version 7.4 reduction of the [DAWN JWST Archive](https://dawn-cph.github.io/dja/), made
  with G. Brammer's `grizli`. Six mosaics of 0.8–0.9 GB each, the photometric catalogue
  (0.4 GB; Valentino et al. 2023) and the archive's list of NIRSpec redshifts (0.15 GB).
- **Hubble images:** the [CANDELS](https://archive.stsci.edu/hlsp/candels) mosaics of the
  field (Grogin et al. 2011; Koekemoer et al. 2011) in F160W, F814W and F606W. About 1,600
  small cutouts, 70 MB.
- **Hubble catalogue:** [3D-HST v4.1.5](https://archive.stsci.edu/prepds/3d-hst/) (Skelton et
  al. 2014; Momcheva et al. 2016), 96 MB.
- **Published sizes:** [van der Wel et al.](https://users.ugent.be/~avdrwel/data/) (2012,
  [arXiv:1211.6954](https://arxiv.org/abs/1211.6954); 2014,
  [arXiv:1404.2844](https://arxiv.org/abs/1404.2844)) and
  [McGrath et al. 2026](https://github.com/ejmcgrath/ceers-galfit)
  ([arXiv:2602.22306](https://arxiv.org/abs/2602.22306)).
- **Bar votes:** [Galaxy Zoo CEERS](https://github.com/tobiasgeron/gz_ceers_bar_fractions)
  (Géron et al. 2025, [arXiv:2505.01421](https://arxiv.org/abs/2505.01421)), the work of
  volunteers.
- **Other masses and redshifts:** the [CEERS DR1](https://ceers.github.io/dr1.html) catalogue
  (Cox et al. 2025), 0.2 GB.
- **Published numbers** (`literature/`):
  - bar fractions: Guo et al. 2025 ([arXiv:2409.06100](https://arxiv.org/abs/2409.06100)), Le
    Conte et al. 2024 ([arXiv:2309.10038](https://arxiv.org/abs/2309.10038)) and 2025
    ([arXiv:2510.07407](https://arxiv.org/abs/2510.07407));
  - 3-D shapes: Pandya et al. 2024 ([arXiv:2310.15232](https://arxiv.org/abs/2310.15232)), with
    the class borders of van der Wel et al. 2014b
    ([arXiv:1407.4233](https://arxiv.org/abs/1407.4233));
  - counts of galaxies by mass: Weaver et al. 2023
    ([arXiv:2212.02512](https://arxiv.org/abs/2212.02512)) and Shuntov et al. 2025
    ([arXiv:2410.08290](https://arxiv.org/abs/2410.08290)).
- **Also compared with:** Yang et al. 2025
  ([arXiv:2504.07185](https://arxiv.org/abs/2504.07185)), van Dokkum et al. 2013.
- **Software:** `statmorph` (Rodriguez-Gomez et al. 2019), astropy, photutils, emcee, numpy,
  scipy.

Every download is listed with its address, size and checksum in `data/manifest.json`.

## Caveats and changes to the plan

- **One small field.** Everything comes from 98 square arcminutes. Clusters and gaps along
  this one line of sight can shift the numbers. The dip in size at z = 2.7 may be one of
  these. We add 0.02 dex to each size slice for this, which is a guess.
- **Most redshifts and all masses are estimates from colours.** 82% of the galaxies have no
  spectrum. Section 5 shows what other masses do.
- **Not every galaxy has a size.** 18% of the star-forming galaxies above 3 billion suns have
  none we trust. A neighbour outshines them (a third of the cases), the fit runs into a limit
  (a quarter) or the right filter has no image there (a fifth). The CEERS team has sizes for
  half of them. Adding those would move the typical size by at most 0.01 dex (2%).
- **Black holes in disguise.** Beyond z = 4 some compact red sources ("little red dots") may be
  growing black holes. 9 of our 237 galaxies there look like it. Without them the exponent is
  −0.95 instead of −0.97.
- **The blur of F115W** comes out about 2% too narrow in a test with artificial stars, because
  the mosaic's pixels are coarsest for this filter. The artificial galaxies cannot show such an
  error: they are painted with the same blur. The comparison with the CEERS team's sizes can,
  and in F115W it finds a difference of 1%.
- **The bar program was tuned on the volunteers' answers in this same field.** The change with
  redshift does not depend on that, because the control galaxies went through the same program.
  The absolute level does.
- **Bars are searched in F200W only.** It is the sharpest filter that still sees old stars at
  all these redshifts. In F444W the program finds only 23% of the volunteers' bars.
- **The moved galaxies are what z ≈ 1.2 galaxies would look like, not what early galaxies
  were.** They carry their own arms and clumps along.
- **Changes to the plan.**
  - The atlas suggested `pysersic` and the simulated blur of `stpsf`. We wrote our own fitter
    and took the blur from stars, because that is what the mosaic really contains.
  - The JADES and COSMOS-Web fields were left out. One field in one uniform reduction was
    enough for the questions, and COSMOS-Web's published result is used for comparison.
  - The CEERS team's own redshifts (DR1) scatter twice as much against spectra as the DAWN
    archive's. So the archive's catalogue is the master list, and DR1 is used only for the
    other masses.
  - Van der Wel et al.'s catalogue came from the author's page instead of VizieR.

## Running it

```bash
cd astrophysics/85-galaxies-grow-up
python run.py               # everything: downloads (about 6 GB), fits, figures, results.json, page
python run.py --check       # the same, then the 70 self-checks (1–2 minutes)
python run.py --force       # compute every step again (nothing is downloaded twice)
python run.py --nproc 4     # fewer processes (the default is 8)
python fetch_data.py        # the downloads alone
python explorer.py          # the interactive page alone
```

- **Time:** three to four hours of computing on eight cores the first time. Nearly every long
  step continues where it stopped. After that about three minutes, without internet.
- **Disk:** 6 GB of downloads and 11 GB of unpacked mosaics in `data/scratch/mosaics/`. The
  unpacked copies can be deleted; they are made again when needed. `data/` is not part of the
  repository.
- **Software:** the atlas's shared `.venv` with numpy, scipy, pandas, astropy, photutils,
  statmorph, emcee, matplotlib and Pillow.
