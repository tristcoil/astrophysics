# B7 — Reading starlight: spectroscopy

**Spread the light of a star or a galaxy into a rainbow, and dark and bright lines
appear in it. Almost everything we know about what stars are made of, how hot they are,
how fast galaxies move and what lights their gas was read from such lines. How much of
it can we read ourselves from real SDSS spectra, without borrowing the answers?**

All spectra come from the Sloan Digital Sky Survey (SDSS, Data Release 17):

- **Stars.** 10,252 spectra of the MaStar library, from 40,000 K down to 3,000 K.
- **A blind test.** Eight whole SDSS plates, drawn by lot: 5,120 spectra. Our program
  says what each object is and how fast it recedes. Only then do we open SDSS's answers.
- **Quasars.** 4,446 spectra, with every line measured on its own.
- **Gas in galaxies.** Our own line fluxes for 3,500 galaxies, and a published catalogue
  for 639,092.

**[The interactive page](figures/starlight_explorer.html)** lets you drag through the
stars from hot to cool, switch off one cause of a line at a time, find the redshift of
twelve real spectra and walk around the diagram that tells young stars from black holes.
It is one file and works offline. GitHub shows only its source, so download it first.

**The answers:**

- **Temperature writes most of a star's spectrum.** Sorted by temperature, the stars form
  one smooth sequence: ionised helium, helium, hydrogen, metals, molecules. Temperature
  alone explains 75% of the differences between their lines, the metal content alone 3%.
- **Hydrogen's lines are strongest at 8,500–9,200 K.** Which value you get depends on
  whose temperature scale you use. The 9,500 K that the atlas gave at first is too hot for
  these stars.
- **The usual reason for that maximum is only half right.** Heat makes the line grow, as
  the books say. But it does not stop growing because hydrogen loses its electrons: a
  model star whose hydrogen never ionises shows the same line. It stops because hydrogen
  atoms also start to absorb the light *between* the lines.
- **Of 4,178 spectra read blind, we got 4,152 right (99.4%).** In 19 of the other 26 the
  mistake is ours. In four, SDSS is wrong as well; one of them is a quasar whose redshift
  SDSS gives as 2.56 and which is really at 1.84.
- **A quasar's lines disagree about its redshift.** The line of triply ionised carbon
  sits 640 km/s to the blue of the magnesium line in the same quasar. Another line only
  seems shifted, because two weaker ones lean on it.
- **In galaxies, hydrogen hides in its own shadow.** The stars swallow light exactly where
  the gas emits it. In the typical galaxy only 40% of the gas's Hβ line is left to see.
  Ignore that, and the share of galaxies that seem to host a feeding black hole jumps from
  37% to 56%.
- **What lights the gas depends on the galaxy's mass.** Below 10¹⁰ suns it is almost always
  young stars. Above 10¹¹ suns, 84% of the galaxies with gas lines lie on the
  black-hole side.
- **Old stars announce themselves** by a step in the spectrum at 4,000 Å. It works as a
  clock, but one that runs differently for stars with fewer metals.

---

## Results

### 1. What temperature does to a star's light

![Median spectra of 14 kinds of star, from O to M, with their lines labelled](figures/fig1_stellar_sequence.png)

These are 14 kinds of main-sequence star, hot at the top. The gas is much the same in all
of them. What changes is the temperature:

| Class | Temperature | What gives it away |
|---|---|---|
| O | above 31,000 K | helium that has lost an electron (He II) |
| B | 10,000–31,000 K | helium (He I); hydrogen growing |
| A | 7,300–10,000 K | hydrogen at its strongest |
| F | 6,000–7,300 K | ionised calcium (Ca II H and K) growing, hydrogen shrinking |
| G | 5,300–6,000 K | calcium, iron and the CH molecule: the Sun is a G2 star |
| K | 3,900–5,300 K | neutral metals: magnesium (Mg b), sodium (Na D) |
| M | below 3,900 K | broad bands of titanium oxide (TiO) |

The next picture stacks 420 such spectra, one per row. The hydrogen lines swell, peak and
fade on the way down, the metals take over, and at the bottom the molecules eat whole
stretches of the rainbow.

![420 spectra stacked by temperature as an image](figures/fig2_sequence_image.png)

### 2. Every line has its temperature

![Strength of six lines against temperature, measured and calculated](figures/fig3_every_line_its_temperature.png)

A line's strength is given as its **equivalent width**: how wide a completely black strip
would have to be to remove as much light as the line does.

Where are the hydrogen lines strongest? Hβ removes 17.1 Å at its maximum. The temperature of
that maximum depends on whose temperatures one trusts. MaStar's catalogue holds those of
four groups:

| Temperatures from | Hβ strongest at |
|---|---|
| the catalogue's adopted value (a median) | 8,540 K (8,500–8,630) |
| the four groups, one by one | 8,660, 8,850, 8,920 and 9,210 K |
| published model atmospheres (González Delgado & Leitherer 1999) | about 9,000 K |

Hγ, Hδ and Hα peak within about 100 K of Hβ.

One trap nearly spoiled this. At 9,000–10,000 K, 21 of 56 stars were not on the main
sequence at all. They are old stars of the Galaxy's halo that have swollen into giants,
shrunk again and now burn helium ("horizontal-branch stars"). Their spectra pass for those of
A stars, but the hydrogen lines are weaker (13.6 instead of 16.3 Å). They put a kink into the
curve. Their place in the sky gave them away: typically 46° from the plane of the Milky Way,
against 7° for the others.

### 3. Why lines come and go

![Six panels: each line with one cause switched off](figures/fig4_why_lines_come_and_go.png)

Two equations rule here. **Boltzmann's** says how many atoms sit in a higher energy level,
**Saha's** how many have lost an electron. But a line is dark only *compared with the light
beside it*. That light comes from a depth set by a third ingredient: the fog, as we call it,
the weak absorption at all wavelengths that keeps us from seeing deeper (astronomers say
continuous opacity).

We put all three into a simple model star (`saha.py`) and switched off one cause at a time:

| Line | In a star of | Model | With one cause switched off |
|---|---|---|---|
| Hβ | 5,800 K | 1.9 Å | **8.2** if hydrogen's second level were as full as at 9,000 K |
| Hβ | 11,000 K | 9.8 Å | **21** without the fog that hydrogen atoms make |
| Hβ | 20,000 K | 4.1 Å | **4.2** if hydrogen never lost its electron |
| Ca II K | 8,500 K | 2.8 Å | **7.3** with the Sun's thin fog |
| Na D | 5,800 K | 1.7 Å | **34** if sodium never lost its electron |
| Mg b | 5,800 K | 4.1 Å | **12** if magnesium never lost its electron |
| He I 4471 | 20,000 K | 0.9 Å | **5.9** if helium never lost its electron |
| He II 4542 | 40,000 K | 0.5 Å | **1.5** if helium never lost its second electron |

(Hβ, Ca II K and Mg b are measured in the same windows as the stars, the other lines whole.)

**Hydrogen: the textbook reason is half right.** The usual account goes like this. The lines
start from hydrogen's second level, so they need heat. Above about 10,000 K the heat tears
the atoms apart, so few are left to absorb (for example
[these lecture notes](https://web.njit.edu/~gary/321/Lecture5.html)).

- **The first half holds.** At the 5,777 K of the Sun's surface one hydrogen atom in 200 million
  is in the second level, at 9,000 K one in 130,000.
- **The second half does not.** Atoms do get rare. But if we keep every hydrogen atom whole, the
  line hardly changes: by nothing at the maximum and by 4% at 20,000 K. In hot stars the fog is
  made of hydrogen atoms too. When these become rare, line and fog thin out together, and the
  contrast stays.
- **What ends the rise is the fog itself.** At 9,000 K it is 12 times thicker than in the
  Sun, at 11,000 K 55 times. With the Sun's thin fog the line would go on growing to 10,600 K
  and get 2.4 times as strong.
- **And why does it fade in still hotter stars?** From 9,400 to 20,000 K the model line
  weakens by a factor of 3.0. Two causes explain nearly all of it. Heat lifts atoms from the
  second level into the higher ones, which make the fog. And in hot gas blue light changes
  less from layer to layer, so every line has less contrast. With both switched off, a factor
  of 1.1 remains.

**Calcium fades for a similar reason.** Its strongest line, Ca II K, needs no heat, and in A
stars most of the calcium is still in the right state. About 67% of its fading between the
Sun and 8,500 K (counted in the logarithm) is the thickening fog.

**Sodium, magnesium and neutral helium** do behave as the books say: they lose electrons.

This is a deliberately simple model. Its Hβ stays 27% weaker than in real stars. It is good
enough to ask *why*, not to measure stars with.

### 4. Twelve O stars filed among the B stars

![Spectra of the twelve O stars with the two helium lines marked](figures/fig5_o_stars.png)

The library's temperatures come from fits to model grids, and these end near 30,000 K. The
hottest star on its list has 30,600 K, too cool for an O star. But twelve stars show the line
that marks O stars, that of ionised helium. The catalogue gives them 15,800–30,100 K.

We typed them from the ratio of two helium lines (He I 4471 against He II 4542), which gives
O5.5 to O9.7, or 31,700–40,500 K. For the ten with a published O or B0 type, we differ by a
quarter of a subclass on average and by one at most. Two had no such type in the SIMBAD
database: BD+59 2681 is listed as "F7:" since 1935 and comes out as O9.5; BD+26 1195, listed
only as "B", as O8.5. The table is in [tables/o_stars.csv](tables/o_stars.csv).

The search is not complete. Of twelve published O stars in the library it finds nine.

### 5. Same temperature, another recipe

![Four stars of 6,050 K with different metal content, and the variance each parameter explains](figures/fig7_another_recipe.png)

In 1925 Cecilia Payne showed that the great variety of stellar spectra comes from
temperature, not from different recipes. We can repeat her point with numbers. Among 890
stars of 3,400–25,000 K, temperature explains 75% of the differences between their line
spectra. The metal content alone explains 3%, and both together with surface gravity 83%.

Composition shows once temperature is held fixed. Between 5,500 and 6,500 K it explains more
(59%) than what is left of temperature (43%). At 6,050 K, stars with fewer metals have weaker
metal lines, while hydrogen's Hδ hardly changes:

| Metals compared with the Sun | Ca II K | Mg b | Fe 5270 | Hδ |
|---|---|---|---|---|
| the same | 8.8 Å | 1.95 | 1.90 | 2.7 |
| a third | 7.8 | 1.41 | 1.27 | 2.9 |
| a tenth | 6.8 | 1.03 | 0.81 | 2.6 |
| a hundredth | 4.0 | 0.69 | 0.37 | 2.4 |

(Our Hβ seems to shrink as well, from 5.5 to 3.1 Å. That is mostly the metal lines inside the
70 Å window we measure it in. At its centre the line loses only a tenth of its depth.)

### 6. Lines that do not belong to the star

![Hot stars with interstellar lines that grow with dust and do not follow the star](figures/fig6_not_the_stars_lines.png)

Stars above 11,000 K have almost no neutral sodium left, yet most of them show the sodium lines.
That sodium floats between the stars. Two tests on 113 hot stars:

- **More dust, stronger lines.** From the least to the most dusty stars, the sodium lines grow
  from 0.35 to 1.31 Å. So do the diffuse interstellar bands, whose carriers are mostly unknown:
  the band at 4,430 Å from nothing to 1.33 Å. The sodium does not care how hot the star is
  (rank correlation −0.01).
- **The star moves, the line stays behind.** In the rest frame of a star that moves at v, the
  line of a resting cloud appears at −v. The measured slope is −0.85 (−0.90 for the 15 fastest
  stars; the clouds move a little too), the correlation −0.95. In cool stars, which make sodium
  lines of their own, the slope is −0.09.

### 7. A redshift is one shift for all lines

![How the match between a galaxy and the templates peaks at the right redshift](figures/fig8_how_a_redshift_is_found.png)

The expansion of the universe stretches every wavelength by the same factor, 1 + z. On a
logarithmic scale that slides the whole spectrum sideways by the same distance. So we slide
rest-frame templates along each spectrum and look for the best match: 47 kinds of real star, a
mix of eight star types plus gas lines for galaxies, and an average quasar.

![Galaxies and quasars sorted by redshift; their lines slant, the night sky's do not](figures/fig10_waterfall.png)

Here every row is a redshift. The slanted lines belong to the galaxies and quasars. The
upright ones do not move with them: they belong to the night sky and to the gas of our own
Galaxy. Adding up 2,984 quasars at zero redshift, the calcium of the Milky Way absorbs
0.245 ± 0.011 Å. Its sodium grows with the dust along the way (0.15 → 0.39 Å for the D2 line).

### 8. Reading 4,178 spectra without looking at the answers

![Our redshifts against SDSS's, and four of the disagreements](figures/fig9_blind_score.png)

We built the method on one plate, froze it, and then read seven others. SDSS calls 4,178 of
their redshifts safe (they carry no warning flag):

| | Compared | Right | Our redshift minus SDSS's |
|---|---|---|---|
| Galaxies | 3,204 | 3,199 | +1.6 ± 5.8 km/s |
| Stars | 621 | 610 | +0.9 ± 8.3 km/s |
| Quasars | 353 | 343 | +65 ± 106 km/s |
| **All** | **4,178** | **4,152 (99.38%)** | |

"Right" means within 1,000 km/s (quasars: 3,000 km/s). The ± is half the range that holds the
middle 68%; one pixel is 69 km/s wide. On 4,351 separate quasars from the later BOSS and eBOSS
surveys the same program gets 98.3% right.

**Who is wrong in the 26 disagreements?** We looked at each one, using SDSS's repeat
observations, the motions measured by the Gaia satellite, and catalogues:

- **We are, 19 times.** Nine are stars of kinds our templates lack (white dwarfs with helium
  or carbon, carbon stars, very cool dwarfs), and one is too faint. Nine are quasars, seven of
  them with lines cut by absorbing gas.
- **Both are, 4 times.** One is a brown dwarf that SDSS calls a galaxy rushing toward us at
  2,500 km/s; no galaxy does that. Two are stars, because they move across the sky. The fourth
  is the quasar described below.
- **Neither is, twice.** Both fibres hold two objects: a star in front of a star-forming galaxy.
- **One is open:** a faint radio galaxy.

The list is in [tables/disagreements.csv](tables/disagreements.csv).

**SDSS's own mistake.** For spectrum 1739-574, SDSS gives z = 2.559. Its bright peak would then
be Lyα, hydrogen's strongest line. But the peak is the carbon line C IV, cut in two by gas that
streams out at 5,100 km/s. A later, deeper spectrum shows the magnesium line at 7,970 Å, which
only fits z ≈ 1.84. People who looked at the spectrum for the DR16 quasar catalogue also say
1.841.

**A referee.** That catalogue lists redshifts checked outside SDSS's pipeline for 303 of our
quasars. SDSS's pipeline is right for 300 of them, we for 291. Where the two programs agree,
the checked redshift never contradicts them.

### 9. Quasars: every line gives a redshift, but not the same one

![Shifts of quasar lines against each other](figures/fig11_quasar_lines.png)

| Line against line | Shift | What it means |
|---|---|---|
| Hβ − [O III] | +6 ± 6 km/s | none |
| Mg II − [O III] | +65 ± 13 km/s | almost none: a line to trust |
| C III] − Mg II | −697 ± 23 km/s | a trick: with its two neighbours fitted as well, −69 ± 21 |
| C IV − Mg II | −637 ± 45 km/s | real |
| Lyα − Mg II | −154 ± 115 km/s | only 37 quasars show both |

A minus sign means a shift to the blue, toward us.

- **C IV** is the exception that matters. The brighter the quasar, the larger its shift:
  −641 ± 117 km/s for each factor of ten in luminosity (Shen et al. 2016: −438 ± 71). The usual
  reading is gas that streams out of the quasar toward us.
- **Lyα and C IV** drift apart with distance, from 490 km/s below redshift 2.3 to 1,470 km/s
  above 3.5. That looks like an effect of the long way through space, but more of it goes with
  brightness: the far quasars in the sample are the bright ones. Fitted together, a factor of ten
  in luminosity adds 1,130 ± 150 km/s, one unit of redshift only 260 ± 80.

### 10. Hydrogen hides in its own shadow

![A galaxy's H-beta line before and after subtracting the stars](figures/fig12_hidden_hydrogen.png)

Gas in galaxies glows in the same hydrogen lines that stars absorb. To see the gas, one must
subtract the stars. We fit each galaxy with a mix of real MaStar stars, dimmed by dust and
blurred by the stars' motions, and measure what is left over.

For 1,519 galaxies with a clear Hβ line from the gas:

- in the typical one only **40%** of the line sticks out above the stars' dark line;
- in **21%** nothing sticks out: the galaxy seems to have no Hβ glow at all.

This matters for the next diagram, which divides by Hβ. A reader who forgets the stars puts 56%
of the galaxies above the curve where black holes begin. Done properly it is 37%.

### 11. What lights the gas? Young stars, or a black hole

![The BPT diagram of 302,440 galaxies and how the classes change with mass](figures/fig13_bpt.png)

The **BPT diagram** (Baldwin, Phillips & Terlevich 1981) compares two pairs of neighbouring
lines: [N II] with Hα, and [O III] with Hβ. Gas around a feeding black hole receives harder
ultraviolet light than gas around young stars, and shines more in nitrogen and oxygen.

- **Star-forming:** below the dashed curve of Kauffmann et al. (2003).
- **Composite:** between the two curves; some of both, or simply uncertain.
- **Seyfert and LINER:** above the solid curve of Kewley et al. (2001), the most that young
  stars can do in a model. Seyferts are black holes feeding strongly. LINERs shine weakly, and
  many may not need a black hole at all: in 72% of ours the Hα line is so weak (under 3 Å) that
  the light of old stars could be enough (Cid Fernandes et al. 2011).

| | Here | Published |
|---|---|---|
| Galaxies with all four lines above 3σ | 47.3% of 639,092 | 45.4% (Kauffmann et al. 2003) |
| ... of these above the dashed curve | 37.6% | about 40% (same) |
| ... the same above 10¹¹ suns, per volume | 84% | over 80% (same) |
| Star-forming / composite / Seyfert / LINER | 62 / 23 / 6 / 8% | |
| With the stricter rules of Kewley et al. (2006): | | |
| star-forming / composite / Seyfert / LINER / ambiguous | 69 / 13 / 3 / 4 / 10% | 75 / 7 / 3 / 7 / 8% |

The last row does not match well, and we could not find the full reason. What counts as
"detected" matters: if the weak [O I] line is required too, we get 73 / 11 / 4 / 4 / 8%. A
known flaw of this catalogue's Hβ (Groves et al. 2012) does not explain it: correcting for it
moves the shares by at most one point.

**The climb with mass is real, but its size depends on what one counts.** Among galaxies with
lines, the share above the dashed curve rises from 7% at 10⁹·⁶ suns to 88% at 10¹¹·⁴. As a share
of *all* galaxies it seems to peak near 10¹⁰·⁷ and to fall again. That is an effect of distance:
heavy galaxies are seen farther away, where weak lines drown in the noise. At any one distance
the share climbs up to about 10¹¹ suns and then levels off (lower right panel).

![Median spectra of the five kinds of galaxy](figures/fig14_five_kinds_of_galaxy.png)

These are the classes from our own line fluxes on the eight plates: 889 star-forming galaxies,
321 composites, 89 Seyferts, 109 LINERs and 458 without gas lines.

### 12. The 4,000 Å break: old stars announce themselves

![The break in galaxies, in stars, as a clock, and against colour](figures/fig15_4000_break.png)

Cool stars absorb strongly just below 4,000 Å, because lines of calcium, iron and other metals
crowd there. Hot stars do so much less. The **break** is the brightness just above 4,000 Å
divided by that just below. It is 1.03 in a 20,000 K star, 1.49 in one like the Sun and 2.6 at
4,500 K.

Hot stars die first. So when stars are born together, their common break grows with age. We
calculated this from theoretical star lists (MIST), each star dressed in a real spectrum. With
the Sun's metals the break reaches 1.5 after 1.6 billion years.

But the clock also runs on metals. A population of 10 billion years shows 2.06 with the Sun's
metals and only 1.51 with a tenth of them: the same as one of 1.6 billion years with the Sun's
metals. A single number cannot tell age from composition.

In 511,855 galaxies the break follows the colour closely (rank correlation 0.91), and both fall
into two groups: galaxies that still make stars and galaxies that have stopped.

### 13. The interactive page

[figures/starlight_explorer.html](figures/starlight_explorer.html) has four parts:

1. **The stars.** Drag from 40,000 K to 3,000 K. The spectrum changes and the lines grow and
   fade beside it.
2. **Why?** Choose a line and switch off one cause.
3. **Find the redshift.** Twelve real spectra: slide the comb of lines until it fits. The last
   four misled somebody: us, or SDSS, or both.
4. **What lights the gas?** Walk around the BPT diagram and see the spectra change.

---

## How it works

| Step | File |
|---|---|
| Download, with checksums and a record of every file | `fetch_data.py`, `remote.py` |
| The star library on one grid; stellar measurements | `library.py`, `stars.py`, `spectra.py` |
| The model star: Saha, Boltzmann, fog and line shapes | `saha.py` |
| Templates and the blind redshift reader | `templates.py`, `redshift.py`, `blind.py` |
| Quasars, line by line | `quasars.py` |
| Stars and gas of galaxies taken apart | `emission.py` |
| The BPT diagram; the 4,000 Å clock | `bpt.py`, `cosmology.py`, `populations.py` |
| All numbers; figures; the page | `analysis.py`, `figures.py`, `explorer.py` |

**The model star** is a flat atmosphere in balance with its own weight. Its temperature rises
with depth as in the standard "grey" solution. Every level population follows Boltzmann, every
ionisation Saha. The fog adds up H⁻ ions, hydrogen atoms and free electrons. Hydrogen lines are
broadened by the electric fields of passing charges, metal lines by collisions. A switch must be
thrown everywhere at once: "hydrogen never ionises" has to change the line *and* the fog, or it
answers a different question.

**The redshift reader** fits every spectrum at every trial redshift with a non-negative mix of
templates plus a smooth cubic curve. Fast Fourier transforms make that quick: 640 spectra take
about ten seconds. The score is how much the fit beats the cubic curve alone, minus a price for
every free number. A reading counts as confident if it beats the best rival by 20. None of
this saw SDSS's redshifts, and no setting was changed after the first plate.

**Gas lines:** 47 stacks of real stars and one dust curve are fitted outside the lines; then all
lines together, with one velocity and two widths.

## Checks

`python test_physics.py` runs 101 checks in under half a minute. Most compare with something we
do not compute ourselves:

- **Atoms.** Wavelengths against the laboratory and Bohr's formula; Saha and Boltzmann against
  the worked examples in Carroll & Ostlie's textbook; the opacity of H⁻ against John (1988).
- **Line shapes.** The width of Hβ against simulated laboratory plasmas (Gigosos et al. 2003).
  **This check failed at first:** our lines were 30% too narrow. Counting electrons and ions
  alike as the sources of the electric field fixed it (now within 6%). The model's Hβ grew by
  about 10%; no conclusion changed.
- **Fakes.** 100 made-up galaxies and 12 quasars in noise: all redshifts right, and the errors we
  quote match the real scatter within 15%. Gas lines of known strength come back within 3%.
- **Solvers.** Our fast fit against scipy's; the Fourier shortcut against a direct fit.
- **Well-known galaxies.** M51 and NGC 1068 come out as Seyferts, NGC 1052 as a LINER, IC 10 and
  NGC 2903 as star-forming.
- **This page.** Its numbers are compared with `results.json`, passage by passage.

Against published measurements of the same objects:

| Quantity | Ours minus theirs |
|---|---|
| Hδ strength, 164 stars (SEGUE) | +0.02 ± 0.11 Å |
| 4,000 Å break, 2,960 galaxies (MPA-JHU) | −0.001 ± 0.002 |
| [N II]/Hα, 1,566 galaxies (MPA-JHU) | +0.010 ± 0.008 dex |
| [O III]/Hβ, 536 galaxies (MPA-JHU) | +0.014 ± 0.014 dex |
| Width of the lines, 1,560 galaxies (MPA-JHU) | +2.4 ± 2.7 km/s |

**Where our gas lines fall short.** Atomic physics fixes the ratios Hα : Hβ : Hγ, apart from
dust. Judged by that rule, our Hβ is 0.2–0.4 Å too weak, depending on the dust law; the
catalogue's is right to within 0.2 Å. If we add 0.35 Å, the share above the dashed curve on our
plates goes from 37% to 35%.

## Caveats and changes to the plan

- **MaStar instead of ordinary SDSS stars.** The library was observed with the same telescope and
  on the same wavelength grid. It reaches hotter and cooler stars than the SEGUE survey, and its
  spectra have less noise. SEGUE's table of 296,788 stars served as a check.
- **Star temperatures are borrowed.** We measured the lines ourselves, not the temperatures. At
  both ends of the library they fail (O stars, coldest M dwarfs), and there we used the spectral
  types that we read from the lines. A trace of dust reddening is left in the O stars.
- **62 stars are in the library twice** (0.6%). We left them in.
- **"Right" means agreeing with SDSS.** The 303 checked quasars show how far that can be trusted.
  One in 26 disagreements stays undecided.
- **Our class names are looser than our redshifts.** On the blind plates, 21 galaxies at the right
  redshift were called quasars. Our quasar recipe includes an old galaxy around the quasar, and
  in nine of these cases the fit used no quasar light at all.
- **Sky fibres.** Of 224 fibres that looked at empty sky, two gave a "confident" redshift.
- **The program lists only six candidates per object type.** In ten of the 26 disagreements a
  better-scoring redshift was not on its list. None of those was the right one either.
- **Three arcseconds.** An SDSS fibre sees only the centre of a nearby galaxy. Its class is the
  class of its middle.
- **Strong lines only.** More than half of all galaxies have no BPT class because a line is too
  weak. The errors in the catalogue are known to be too small: with corrected ones, only 31.5%
  have a class, not 47%.
- **The Earth's air absorbs too.** SDSS removes these bands with standard stars. One of them lies
  right beside the interstellar band at 6,284 Å. The least dusty stars show nothing there, so the
  correction worked.
- **The clock is a model.** It assumes that all stars of a galaxy were born together, which is never
  true.

**What we first got wrong,** and what showed it:

- *Hydrogen fades because it ionises.* We believed the textbooks until the switch showed no change.
  Our first version of the switch changed only the line and not the fog, and "confirmed" them.
- *The main sequence has a kink at 9,300 K.* It was the horizontal-branch stars.
- *SDSS is right about quasar 1739-574.* At SDSS's redshift, none of its lines sits on a bump.
- *C III] is shifted by an outflow.* It is a blend of three lines.
- *Hydrogen clouds on the way to us push Lyα away from C IV.* Fitting distance and brightness
  together showed that brightness explains more of it.

## Running it

```bash
cd astrophysics/83-reading-starlight
python run.py             # download what is missing (about 3 GB the first time), then every step
python run.py --force     # compute everything again from the downloaded files
python run.py --check     # also run the self-checks
python figures.py 4 9     # redraw single figures
python explorer.py        # rebuild the interactive page
```

You need Python with numpy, scipy, pandas, astropy, matplotlib and numba (and `extinction` for
one check). On a busy 16-core desktop, computing everything from the downloaded files took 23
minutes, and 5 to 9 when the intermediate steps were kept. Downloads go to `data/`, which git
ignores. After the first run nothing needs a network.

The quasar spectra are shared with project I3: if `34-quasars` has them on disk, they are linked,
not downloaded again.

## Data and credits

- **SDSS Data Release 17:** Abdurro'uf et al. (2022). Spectra from the Science Archive Server,
  tables from SkyServer.
- **MaStar:** Yan et al. (2019); parameters from the DR17 value-added catalogue (the median of four
  groups' fits).
- **SEGUE stellar parameters:** Lee et al. (2008).
- **MPA-JHU galaxy measurements:** Kauffmann et al. (2003), Brinchmann et al. (2004), Tremonti et al.
  (2004).
- **Checked quasar redshifts:** Lyke et al. (2020), via VizieR. **Average quasar:** Vanden Berk et al.
  (2001). **Quasar sample:** project I3 of this atlas.
- **Star lists for the clock:** MIST (Choi et al. 2016). **Types of O stars:** SIMBAD, CDS Strasbourg.
  **Motions:** Gaia Data Release 3.
- **Line ratios of the test galaxies:** Ho, Filippenko & Sargent (1997).
- **Dividing lines and definitions:** Kewley et al. (2001, 2006), Kauffmann et al. (2003), Cid Fernandes
  et al. (2011), Balogh et al. (1999), Conti & Alschuler (1971), Mathys (1988).
- **Physics:** opacities from Gray, *The Observation and Analysis of Stellar Photospheres*; abundances
  from Asplund et al. (2009); energy levels from NIST.

**Next in the atlas:** B13 fits real stars with real model atmospheres. I1 uses the widths of galaxy
lines to weigh black holes, J3 uses the gas lines to count newborn stars, and D8 uses the 4,000 Å
break as a clock for the universe.
