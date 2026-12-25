# Q9 — Take a nebula's temperature

**A nebula is glowing gas, emptier than a good laboratory vacuum and more than a thousand
light-years away. Its light still tells how hot the gas is, how dense, and what it is made of.
But the usual sums take one temperature for the whole nebula. Does a nebula have one?**

We took the temperature of three of them, place by place, from public data:

- **The Orion Nebula,** where stars are born. 640,000 spectra from MUSE, an instrument of the Very
  Large Telescope that takes a spectrum in every pixel, and 8,281 older ones from Calar Alto.
- **The Saturn Nebula (NGC 7009),** the cast-off outer layers of a dying star. MUSE spectra from 2014
  and 2016.
- **The Ring Nebula,** another dying star. Hubble images through narrow filters, and spectra and
  images from the Webb telescope.

**[The interactive page](figures/nebula_explorer.html)** lets you move over Orion and read the
spectrum under the pointer, mix gas until it glows like a real nebula, and peel the Ring layer by
layer. It is one file and works offline. GitHub shows only its source, so download it first.

**The answers:**

- **No. None of the three has a single temperature.** In Orion, ionized nitrogen gives 9,250 K, ionized
  oxygen 8,480 K. Each kind of ion fills its own layer. Nitrogen's reading also falls outwards, from
  9,800 K around the central stars to 8,700 K at the edge of our map.
- **Orion's hottest dots are not hot. They are dense.** They sit on young stars whose discs evaporate.
  Their gas is so dense that the thermometer fails. Read as density, the light of 23 discs shows gas
  that thins out with distance from the brightest star, just as if its ultraviolet light boils them
  all off at the same rate.
- **The hot core of the Saturn Nebula does not exist.** Near the star, more than half of the
  thermometer's light has another source. Without it, 16,600 K become 10,400 K.
- **Five thermometers in the Saturn Nebula read 5,900 to 10,300 K,** and two ways of counting its
  oxygen differ by a factor of 4.3. An uneven temperature alone cannot explain that. A pinch of cold gas
  rich in heavy atoms can, and other teams have found signs of it there.
- **Much of the published fine structure is noise.** Two parts of Hubble's detector saw the same patch of
  the Ring, and the finest structure reported there is not in both. In Orion we tested four cuts that another
  team made with Hubble. Most of the ups and downs in them are not shared by the next point, nor by MUSE.
- **What is left of uneven temperature hardly matters.** It hides 1–2% of the oxygen atoms, not the
  36% that some explanations need.

---

## Results

### 1. How light becomes a temperature

![Energy levels of ionized nitrogen, and the line ratios that act as thermometers and density gauges](figures/fig1_how_a_line_ratio_becomes_a_temperature.png)

Hot stars tear electrons off the atoms around them. These free electrons bump into the ions, and now and
then a bump lifts an ion to a higher energy level. When it falls back, it sends out light of an exact
colour.

Nitrogen that has lost one electron, N⁺, has two such levels (left). A gentle knock reaches the lower
one, which shines at 6584 Å. The upper one needs twice the energy and shines at 5755 Å. The hotter the
gas, the more electrons are fast enough for that. So the faint line divided by the bright one is a
**thermometer** (middle). Sulphur (S⁺⁺) and oxygen (O⁺⁺) have such pairs as well.

Another kind of pair measures **density** (right). Its two lines need the same knock, but one level waits
longer than the other before it shines. In dense gas a second electron arrives first, and that line fades.

Astronomers write such lines in brackets: [N II] is a line of N⁺, [O III] one of O⁺⁺. "Temperature" always means
that of the electrons.

### 2. Orion: a map of heat

![The Orion Nebula in the colours an eye would see, and maps of temperature, density, dust and ionization](figures/fig2_orion_the_keeper.png)

MUSE mapped the bright heart of the nebula in 2014. Its team published the result as one block of
80 GB. We fetched only the stretches of colour that hold our lines, 4.4 GB, and measured 21 lines in each
of 640,000 pixels.

| | Within 15″ of the brightest star | 130–170″ from it | Whole field |
|---|---|---|---|
| Temperature from N⁺ | 9,800 K | 8,710 K | 9,250 K |
| Temperature from S⁺⁺ | 8,590 K | 8,120 K | 8,380 K |
| Temperature from O⁺⁺ | 8,480 K | 8,300 K | 8,480 K |
| Electrons per cm³, from S⁺ | 6,400 | 1,400 | 2,350 |
| Blue-green light dimmed by dust | 6 times | 2.7 times | 3.8 times |
| Oxygen light over hydrogen light | 3.6 | 2.0 | 2.6 |

**Two layers, two temperatures.** O⁺⁺ fills the inner part of the nebula, N⁺ the outer part, and there
the gas is about 800 K hotter. Theory expects that (Osterbrock & Ferland 2006). Gas near the star takes
out the softest ultraviolet light first. What gets through is harder, and each of its photons heats
more. Besides, O⁺⁺ is the gas's best cooler, and farther out little of it is left.

**The fall outwards is not density in disguise.** The thermometer needs to know the density. We took it
from S⁺, then from Cl⁺⁺, which sits deeper in the nebula. The temperatures change by less than 40 K.

**One map is older and blurrier.** The spectra of MUSE begin beyond 4363 Å, where the O⁺⁺ thermometer
has its faint line. That map comes from fibre spectra of 2004 (Sánchez et al. 2007). Grey areas are too
faint, or too close to a bright star.

### 3. Is it right? A check line by line

![Our line strengths over published ones, against wavelength](figures/fig3_checked_line_by_line.png)

Esteban et al. (2004) measured hundreds of lines in a small slit, 27″ from the brightest star, with a far
sharper spectrograph. We added up our light in the same place. Of 19 lines, half agree with theirs within
6% (blue squares). The largest strays have reasons:

- At 6300 Å the night sky glows as well.
- The hydrogen line P10 (9015 Å) keeps 94% of its due strength in our spectra and only 67% in theirs. Water
  vapour in our air absorbs at this very colour, one night more than another.
- Light from N⁺ changes quickly in this spot. A slit 3″ to the side would give their value. The temperature
  hardly cares: in nine slits around the spot it stays between 9,590 and 10,070 K.

| In their slit | Ours | Their raw lines, our sums | As they published it |
|---|---|---|---|
| Temperature from N⁺ | 9,850 K | 9,920 K | 10,150 ± 350 K |
| Temperature from O⁺⁺ (fibres) | 8,530 K | 8,380 K | 8,300 ± 40 K |
| Temperature from S⁺⁺ | 8,630 K | 8,530 K | 10,400 (+800, −1,200) K |
| Electrons per cm³, from S⁺ | 7,730 | 6,980 | 6,500 (+2,000, −1,200) |
| Electrons per cm³, from Cl⁺⁺ | 7,280 | 6,750 | 9,400 (+1,200, −700) |

The middle column is the fairest test. It sends *their* light through *our* sums, and the temperatures
agree with ours within 2%. So both telescopes saw the same gas. Where the last column differs, the
arithmetic does. For sulphur there are two reasons. The atomic data have been computed anew since 2004:
with ours, even their finished numbers give 9,520 K. And the line at 9069 Å lies in the far red, where
their dust law, from 1970, goes too far. With it, the hydrogen line next door keeps only 77% of its due
strength, with ours 91%.

**The maps of the MUSE team** (Weilbacher et al. 2015) come from the same data as ours. Where the nebula is
bright, seven of their line maps agree with ours within 2%. Their N⁺ temperatures do not: ours are 8%
lower. The cause is the faint line at 5755 Å. Where it stands out clearly, their map asks for 7% more
light in it than we find, where it drowns in noise for 2.5 times as much. To decide, we added up the
light in 48 large boxes without fitting anything. The sum agrees with our fits within 1%. The team left
the position and width of this line free in every pixel and mentions a "slight systematic bias" of it.

**A third telescope.** Rubin et al. (2003) took both temperatures along four slits with Hubble. We read the
points back from the drawings in their paper (more in section 14). Slit by slit, their mean temperature
from N⁺ is 99–104% of ours at the same places, the one from O⁺⁺ 94–100%.

### 4. Through the Bright Bar

![Lines, density and temperature along a cut across the Bright Bar](figures/fig4_across_the_bar.png)

The Bright Bar is the edge of the ionized gas, a wall that we see almost from the side. We cut through it
in a strip 80″ wide. Coming from the star:

- **O⁺⁺ goes first.** Its light falls to 29% between 12″ before our zero line and 12″ behind it.
- **N⁺ and S⁺ take over** where it fades. They peak 3.5″ and 2.5″ before the line, S⁺ a little deeper
  in the wall.
- **The density** climbs from 3,300 to 5,200 electrons per cm³, then drops to 2,000.
- **The temperature** climbs a little too: from 8,910 to 9,180 K for N⁺ and from 8,290 to 8,730 K for S⁺⁺.
  Behind the Bar both fall.

Theory gives the rise the same cause as the two layers of section 2: only the hardest light gets as far as
the wall. The O⁺⁺ thermometer rises there as well, but its faint line is weak in this place.

### 5. The hottest dots are not hot

![Hot spots on evaporating discs, one of them seen sharper, and density against distance from the star](figures/fig5_hot_spots_that_are_dense.png)

The map from N⁺ is dotted with spots of 12,000 K and more, most of them near the central stars. What heats
them?

Hubble shows what sits there: young stars in discs of gas and dust, the stuff that planets are made of. The
ultraviolet light of the brightest star, θ¹ Orionis C, boils the discs away. We tested 76 discs of the
Hubble atlas (Ricci et al. 2008) on our map. **40 of them read hotter than 95% of random places** at the same
distance from the star. By chance it would be 4. Stars without a disc do not stand out (1 of 13).

But heat is not needed. After a knock, an N⁺ ion waits four minutes on average before it sends out its
light at 6584 Å, but only one second for 5755 Å. In thin gas it has the time. In dense gas the next
electron arrives first and takes the energy away. The bright line goes out, the faint one stays, and the
pair looks like hot gas (lower left). Mesa-Delgado et al. (2012) showed this for three discs. Our map holds
dozens.

So we turned the question round. How dense must the gas of each disc be to send its light at an ordinary
9,000 K? (Radio lines, which density does not fool, gave 17 discs 6,000 to 11,000 K: Boyden et al. 2025.)

| Disc | Electrons per cm³, ours | Published (Mesa-Delgado 2014) |
|---|---|---|
| 167-317 | 2.0 million | 2 million |
| 177-341 | 390,000 | 400,000 |
| 182-413 | 110,000 | 100,000 |

The nebula beside 177-341 has only about 3,600. The upper right picture shows this disc nine times sharper,
thanks to MUSE's adaptive optics. The bright cap faces the star, the tail points away.

**The ladder.** For 23 discs we could measure both lines (lower right). The farther from the star, the thinner
the gas. The density falls as distance to the power −1.33 ± 0.14. If all discs lose gas at the same rate,
and just enough atoms catch electrons to use up the star's light, theory says −4/3.

Boyden et al. (2025) found this trend first, with radio waves. Their densities are 6.3 times ours, for
all eight discs measured both ways, give or take 20%. They assume that all the gas sits in a thin shell, and
warn that otherwise their values are 5 to 10 times too high.

### 6. The Saturn Nebula's hot core does not exist

![The nitrogen temperature as measured, the share of recombination light, and the temperature without it](figures/fig6_the_hot_core_that_is_not.png)

In the Saturn Nebula, NGC 7009, the N⁺ thermometer climbs to 16,600 K within 4″ of the star
(left). It is tempting to believe it: the star is hot, after all.

But the faint line at 5755 Å has a second source. Farther in, most nitrogen has lost *two*
electrons. When such an N⁺⁺ ion catches one, it can land in the very level from which the 5755 Å
line starts. No hard knock is needed, so this light says nothing about heat. It makes up 57% of
the line near the star (middle).

How do we know? Recombining N⁺⁺ also glows at 5680 Å, in a line that no knock can light. We looked at
212 patches of the nebula. Everywhere the faint line is the sum of two parts, one that follows 6584 Å and
one that follows 5680 Å. The second is 0.646 ± 0.021 times as strong as the 5680 Å line. Atomic theory says
0.60 to 0.70 for ions that recombine at 2,000 to 4,000 K. With the first part alone, the patches scatter
by 58%; with both, by 7.5%.

Take that light out, and the core reads 10,400 K, much like the rest of the nebula (right).

Others had their doubts before us. Walsh et al. (2018) blamed the same light for the hot core in their map,
but their way of removing it left 14,600 K. Richer et al. (2013) told the two parts apart by their motion, in
one narrow slit, and there the excess heat vanished as well.

### 7. Five thermometers, five answers

![Temperature against distance from the star for five thermometers](figures/fig7_five_thermometers.png)

In the bright shell of the Saturn Nebula, 2.5″ to 11″ from its star, we can read four
thermometers. A fifth, O⁺⁺, needs a line that MUSE does not reach, so we borrow it.

| Thermometer | Spectra of 2016 | Spectra of 2014 | Published |
|---|---|---|---|
| O⁺⁺, lines excited by collisions | – | – | 10,340 ± 380 K |
| N⁺, the same, corrected | 10,010 K | 10,120 K | 10,780 K |
| S⁺⁺, the same | 9,000 K | 9,120 K | 8,900–10,300 K |
| Hydrogen: the step in its continuous light | 7,650 K | 8,100 K | 6,610 ± 1,010 K |
| Helium catching electrons | 6,670 K | 5,850 K | 5,400–6,200 K |

(Published: Tsamis et al. 2008, Fang & Liu 2011, and three times Walsh et al. 2018.)

Noise is not the reason. For nitrogen and sulphur the two years agree within 2%, for hydrogen within 6% and
for helium within 14%, less than the gaps between the thermometers. Nor do the ions sit in different
places: most of the gas in this shell holds O⁺⁺, helium and hydrogen side by side. There is a pattern,
though. Lines that need a knock read high, light from electrons being caught reads low.
Hot gas shines brightest in the first kind, cold gas in the second. So the gas cannot all have one
temperature.

### 8. Oxygen, counted twice

![The oxygen discrepancy as a map, and both counts against distance](figures/fig8_oxygen_counted_twice.png)

O⁺⁺ ions can be counted in two ways as well. Struck by electrons, they shine in the bright green
line at 5007 Å. Catching electrons, they shine in very faint lines near 4650 Å. Both counts should
give the same number. They do not: the second gives **4.3 times** as many ions as the first.

This "abundance discrepancy" is an old riddle. Wyse noticed it in 1942, in this very nebula among
others. The map shows where it comes from. The factor is 5.0 near the star and 2.4 beyond 10″. The
first count hardly changes on the way: 40 to 45 ions per 100,000 of hydrogen. The second falls from
203 to about 105. Whatever makes the extra light sits in the middle.

In the small field that Tsamis et al. (2008) mapped, they found 5.1. We find 4.9.

### 9. Uneven temperature, or a second gas?

![What the thermometers read, and what two explanations predict](figures/fig9_two_explanations.png)

Two ideas have been argued over for decades.

**Uneven temperature** (Peimbert 1967). If some places are hotter than others, the lines that need a
knock come mostly from the hot ones. The unevenness is given as t², the mean square of the relative
deviations. We searched for the mean temperature and t² that come closest to our readings. The best
is a spread of **28%** (t² = 0.078) around 7,910 K, and even that misses badly: it makes the oxygen
counts differ by a factor of 2.1, not 4.3.

**A second, cold gas** (Liu et al. 2000). Suppose a little gas is cold and rich in heavy atoms. It
catches electrons well and hardly shines in the bright lines. Gas of 2,000 K that makes up 0.5% of
the mass, with 190 times the metals and 30 times the helium of the rest, meets all four readings.

![The sulphur temperature in 2016 and in 2014](figures/fig10_seen_twice.png)

Can we *see* the unevenness? We have two independent maps of the sulphur temperature. Noise differs
between them, real structure does not. What they share is a spread of **1.8%**. To hide 28%, more
than 200 separate cells, hot and cold, would have to line up behind every single point and average
out.

So our readings allow the cold gas. They do not prove it. We chose its temperature and its helium, and
other choices do nearly as well (1,000 to 4,000 K, 10 to 30 times the helium). Depending on the choice, the
borrowed O⁺⁺ thermometer would read 9,000 to 9,800 K, less than the published 10,340 ± 380 K.

There are more signs of it, though:

- Fang & Liu (2013) compared faint lines of electron-catching oxygen and nitrogen with each other. That
  makes another thermometer, and it reads about 1,000 K.
- Richer et al. (2013) found that such lines move differently from the bright ones. So they come from
  a volume of their own.
- Our own factor of 0.646 in section 6 fits nitrogen that catches electrons at 2,000 to 4,000 K. At
  10,000 K theory asks for 0.87. (Starlight can make the 5680 Å line glow too, and that would mislead us.)

Where such gas would come from is an open question.

### 10. The Ring, measured from pictures

![Temperature maps of the Ring from Hubble images, and the profile against other work](figures/fig11_the_ring_from_filters.png)

A camera can do this without spectra, if it has a filter for each line. Hubble has. We divided its
images of the Ring at 4363 and 5007 Å and got a temperature for every spot.

The Ring cools outwards, from 11,200 K inside 10″ to 9,460 K at its bright rim. O'Dell et al. (2013)
did the same with these images, and we agree within 3% at every distance. New spectra from the WEAVE
instrument (Wesson et al. 2026) give 11,300 ± 100 K for O⁺⁺ in a box around the star; we get
11,150 K. For N⁺ they find 10,100 ± 100 K and we 10,930 K. Its lines are faint there.

### 11. Its finest structure is noise

![Two looks at the same patch of the Ring, and how the unevenness grows towards small patches](figures/fig12_real_or_noise.png)

O'Dell et al. (2013) also found that the Ring's temperature grows more uneven the finer one looks, down
to the smallest patch Hubble resolves, 0.08″. That matters, because unevenness is one of the two ideas
in section 9. Is it real?

Two of Hubble's filters let the faint oxygen line through. They lie over different quarters of the
detector and saw the same sky in different visits. Real structure must appear in both. Noise and
flaws of single pixels do not.

| Unevenness t² of the O⁺⁺ temperature, in thousandths | 0.64″ patches | 0.08″ patches | Growth |
|---|---|---|---|
| Published, after subtracting the expected noise | 1.2 | 5.5 | 4.3 |
| Ours, same pixels exposed twice | 0.6 | 2.2 | 1.6 ± 0.2 |
| Ours, two parts of the detector | 0.7 | 1.0 | **0.3 ± 0.04** |

The two pictures above show the same 11″ of sky. They look alike in the large patches and differ in the
small ones. As a test we added a made-up texture as strong as the published one to both looks. The
method found all of it.

The published analysis called the detector's read-out noise negligible. At these faint light levels,
about 16 electrons of the faint line per patch, we find it larger than the noise of the light itself. That is probably
where the extra structure comes from. The slow drop from the centre outwards stays real, of course.

### 12. Molecules beside gas of 9,000 K

![A Webb spectrum of the Ring and the temperature ladder of its molecules](figures/fig13_warm_molecules_beside_hot_gas.png)

The Webb telescope took spectra at two spots of the Ring. In one small circle, 2.4″ wide, they show
atoms that have lost three electrons, S³⁺ and O³⁺, next to eight lines of molecular hydrogen, H₂.

A spinning H₂ molecule has a ladder of energies. The hotter the gas, the more molecules stand on
the high rungs. In the right-hand plot, the slope gives the temperature:

| | Position 1 | Position 2 |
|---|---|---|
| Most of the H₂ | 616 ± 55 K | 591 ± 48 K |
| The rest (13% and 11%) | 1,660 K | 1,570 K |
| Ionized gas there, from S⁺⁺ | 10,960 ± 600 K | 9,100 ± 410 K |
| The same, from O⁺⁺ in Hubble's images | 9,300 K | 9,530 K |

Molecules would not last in gas of 9,000 K. So these must sit in clumps of their own, dense enough to keep
the star's ultraviolet light out.

### 13. Layers, and what a count of knots is worth

![The Ring's layers in Webb images, their profiles, and the number of peaks](figures/fig14_layers_and_knots.png)

Webb's filters peel the Ring like an onion. Going north from the star, S³⁺ peaks at 17″, Ne⁺⁺ at 26″ and H₂
at 27″. At 28″ follow warm dust and the soot-like molecules called PAH. The farther out, the less of the
star's hard light is left. Atoms have lost fewer electrons there, and in the end molecules survive. (That is
the rule, not the whole story. Making Ne⁺⁺ takes more energy than making S³⁺, and yet it lies farther out.)

How pure are these colours? The spectra tell, at the two spots of section 12. Of the Ring's light in the Ne⁺⁺
image, 88% and 84% come from Ne⁺⁺, in the H₂ image 96% and 90% from H₂. The S³⁺ image is less pure (36% and
79%). PAH make up only 30% and 40% of their image, and the rest of that one is mostly warm dust.

The H₂ image is grainy with small knots. Wesson et al. (2024) counted about 17,500. We tried to check
that number and found that it cannot be pinned down:

- **It depends on where one stops.** Above 3 times the noise we count 11,500 peaks in our field, above 6
  times 5,000, above 15 times 120.
- **Any grainy picture has peaks.** We scrambled the image so that it keeps its graininess at every
  scale but loses its knots. It has 14,600 peaks above 3 times the noise, more than the real one.

What *is* real is that the picture is lopsided. Above 10 times the noise there are 1,291 bright peaks and
only 63 dark dips. The scrambled picture has 415 peaks there. So the Ring does have bright knots by the
thousand, but nobody should quote their number to three figures.

### 14. How many atoms does all this cost?

Does the unevenness spoil a count of atoms? If hot spots lift the thermometer's reading, one thinks
that each ion shines more brightly than it does, and counts too few.

| Unevenness assumed for O⁺⁺ | t², in thousandths | Oxygen really there, per oxygen counted |
|---|---|---|
| Orion, what our fibres see on the sky | 1.4 | 1.02 |
| Orion, from Hubble images (O'Dell et al. 2003) | 7.9 | 1.12 |
| Orion, needed by Esteban et al. (2004) | 22 | 1.36 |
| The Ring, what we see on the sky | 1.0 | 1.01 |

Esteban et al. counted oxygen twice, like others in section 8, and got 1.38 times more the second time. So
what our maps show is far too small to matter. The spread that would explain the missing oxygen has to hide
along the line of sight, and a map cannot rule that out.

**But two studies of 2003 saw far more unevenness in Orion.** Both used Hubble, with a sharper eye than ours.
One of them we could test.

![Temperatures along two slits from Hubble and from MUSE, and how much of the unevenness is real](figures/fig15_uneven_or_only_noisy.png)

Rubin et al. (2003) took the temperature every half arcsecond along four slits. They estimated their noise and
judged that most of the unevenness is real, except for O⁺⁺ in slits 4 and 5. We asked what two neighbouring
points share, and what Hubble shares with MUSE. Neither pair shares noise.

| t², in thousandths | Slit 1 | Slit 2 | Slit 4 | Slit 5 |
|---|---|---|---|---|
| N⁺, as published | 7.0 | 13.0 | 9.5 | 17.5 |
| N⁺, shared by neighbouring points | 2.0 ± 0.9 | 8.5 ± 2.2 | −0.3 ± 0.9 | −0.3 ± 2.9 |
| N⁺, shared with MUSE | 1.1 ± 0.5 | 3.6 ± 1.2 | 0.1 ± 0.1 | 0.1 ± 0.5 |
| O⁺⁺, as published | 9.3 | 6.8 | 15.7 | 17.6 |
| O⁺⁺, shared by neighbouring points | 1.6 ± 1.0 | 2.1 ± 1.0 | 5.3 ± 2.7 | 2.8 ± 2.3 |

In seven of the eight cases most of the unevenness goes away, and in slits 4 and 5 nothing measurable is left
for N⁺. The exception is N⁺ in slit 2, with a cool stretch that MUSE finds too. Part of even that is density,
because these sums take one density for the whole slit: with the density of each place, MUSE's own t² there
falls from 2.9 to 1.1. For O⁺⁺ all four slits together leave 2.1 ± 0.6, close to the 1.4 of our fibres.

One thing we cannot explain: the points as drawn give the published values within 12%, but in slit 1 a quarter
to a third less. That does not change the picture.

Could the jumps from point to point be real, only finer than half an arcsecond? Three things say no:

- **MUSE.** Its blur would still let 9% of each real jump through. It shows none: the real part of the jumps
  is 1 ± 9%.
- **Brightness.** The jumps grow where the nebula is faint. Their mean square goes as its brightness to the
  power −2.0 ± 0.2 for N⁺ and −1.8 ± 0.2 for O⁺⁺. The read-out noise of a camera does just that (−2). Gas has
  no reason to.
- **The team's own repeats.** They visited slits 1 and 2 three times, and about 60% of the sky in the slit was
  the same. If the jumps were real, the readings for N⁺ should scatter by 280 and 490 K from visit to visit.
  If they are noise, by 370 and 630 K. The team found 390 and 730 K. O⁺⁺ in slit 1 says the same, in slit 2
  it cannot tell.

Why did the team judge otherwise? It also estimated the noise from the spectra alone. For N⁺ in slits 1 and 2
that gives only 60% of the scatter between visits. The team put the rest down to the sky that the visits did not
share. By the sums above that is not enough. For slits 4 and 5, seen only once, the low estimate was all it had.

The other study divided Hubble images with pixels of 0.1″ (O'Dell, Peimbert & Peimbert 2003). It found 7.9
after subtracting the noise it expected, and noted that Rubin's numbers were similar. That support is weak
now, but we have not tested the images themselves. Even if the 7.9 are real, they hide 12% of the oxygen, a third
of what is missing.

### 15. Three nebulae in the galaxy diagram

![The pixels of the three nebulae in the diagram that sorts galaxies](figures/fig16_three_nebulae_in_the_galaxy_diagram.png)

Astronomers sort galaxies by two pairs of lines (project B7 did so for 300,000 of them). Gas lit by
young stars falls below the curves, gas lit by a feeding black hole above. We put the pixels of our
nebulae into the same diagram. Orion lies where it should, below the solid curve. Practically all pixels
of the other two lie above it, in black-hole country. Their stars are two to over three times as hot as
Orion's brightest one and send out harder light. The diagram knows how hard the light is, not where it comes from.

### 16. The interactive page

[figures/nebula_explorer.html](figures/nebula_explorer.html) has five parts:

1. **Orion.** Move over the nebula, switch between its maps, and read the spectrum under the pointer.
2. **Hot, or only dense?** Mix gas of your own until it sends the light of an evaporating disc.
3. **The hot core that isn't there.** Slide the recombination light out of the Saturn Nebula.
4. **Two explanations.** Try to meet four readings at once.
5. **The Ring.** Peel it layer by layer, and compare two looks at its finest structure.

---

## How it works

| Step | File |
|---|---|
| Download, with checksums and a record of every file | `fetch_data.py`, `remote.py`, `config.py` |
| Atoms: how brightly each line shines at any temperature and density | `atoms.py` |
| Lines fitted in many spectra at once, and turned into maps | `linefit.py`, `linemaps.py`, `cubes.py` |
| From line strengths to dust, density, temperature and composition | `gas.py` |
| Orion with MUSE, with fibres, its evaporating discs, Hubble's four slits | `orion.py`, `ppak.py`, `proplyd.py`, `hubble_slits.py` |
| The Saturn Nebula; the Ring | `ngc7009.py`, `ring.py` |
| What each thermometer reads in mixed gas | `mixture.py` |
| Published values; all numbers; figures; the page | `literature.py`, `analysis.py`, `figures.py`, `explorer.py` |
| Checks, also of the numbers in this text | `test_physics.py`, `readme_numbers.py` |

**Atoms.** For each ion we solve how many sit in each energy level: electrons knock them up and down,
light lets them fall. The atomic data are those of the PyNeb package, the solver is our own.

**Every faint line is weighed against a neighbour.** A telescope's colour scale is never perfect, and
dust dims blue light more than red. So each faint line is divided by a hydrogen or helium line close to
it in colour, and theory links the neighbours. Both errors then nearly cancel.

**Smoothing only where needed.** In each spot the lines of a ratio are averaged over just as many pixels as
the faintest of them needs, and over the same pixels for all.

**Seeing through noise.** Noise makes any map look uneven. We therefore never use the spread of one map.
We multiply the deviations in two maps that share the sky but not the noise. On average, only what is
real survives. Two neighbouring points of one map serve as well, for structure wider than their distance.

**The light of one disc.** We fit a round blob on a curved background. The error is the scatter of the same
fit at 24 places beside the disc.

## Checks

`python test_physics.py` runs 106 checks in under a minute. Most compare with something we do not
compute ourselves:

- **Atoms.** 20 line ratios and brightnesses against PyNeb, the package most astronomers use: all within
  0.2%. Nine more against textbook values.
- **Fakes.** 4,000 made-up noisy lines come back at the right strength, and the errors we quote match their
  real scatter. Mixed gas of a single temperature gives back that temperature on all five thermometers.
- **Twins.** Some pairs of lines start from the same level, so nature fixes their ratio. We find it within
  2% in the MUSE spectra and 5% in Webb's.
- **Hydrogen in the Webb spectra.** Seven lines from 1.0 to 12.4 µm agree with theory within 14%. That ties
  Webb's two spectrographs together.
- **Two telescopes, two years.** Orion with MUSE against fibres, the Saturn Nebula in 2014 against 2016.
- **Points read from a drawing.** Averaged along each slit, the points of Rubin et al. (2003) give the mean
  temperatures of the paper's own table within 1.1%. The brightness along the slits follows our map.
- **This page.** Its numbers are compared with `results.json`.

Against published measurements of the same places:

| Quantity | Ours over theirs |
|---|---|
| 19 lines in Orion (Esteban et al. 2004) | 0.99 (middle two thirds: 0.95–1.19) |
| 44 lines in the Saturn Nebula (Fang & Liu 2011) | 1.08 (0.90–1.19) |
| Temperature of the Ring from O⁺⁺, by distance (O'Dell et al. 2013) | 0.97–1.00 |
| The same, in a box around the star (Wesson et al. 2026) | 0.99 |
| Oxygen counted twice, Saturn Nebula (Tsamis et al. 2008) | 0.95 |
| Density of three discs in Orion (Mesa-Delgado 2014) | 0.97–1.11 |
| Temperatures of N⁺ and O⁺⁺ along four slits in Orion (Rubin et al. 2003) | 0.96–1.06 |

## Caveats and changes to the plan

- **Temperatures hang on atomic data.** With other published data for the same ions, S⁺⁺ in the Saturn Nebula
  reads 8,490 to 9,340 K instead of 9,000 K. For N⁺ the choice hardly matters.
- **The correction for recombining nitrogen assumes that this gas has 4,000 K.** At 2,000 K, N⁺ in the bright
  shell would read 10,540 K instead of 10,010 K, at 8,000 K only 9,380 K. The core stays unremarkable: at
  most 700 K hotter than the shell, not 2,900 K as before the correction.
- **The discs' densities assume 9,000 K.** At 8,000 K they would be about 1.5 times higher, at 10,000 K a
  quarter lower. And we know only how far a disc *looks* from the star, not how far in front of it or
  behind it the disc lies.
- **The far red is 6–10% too faint** in both MUSE data sets, judged by hydrogen. We do not know why, so we
  weigh the sulphur line at 9069 Å against the hydrogen lines next to it.
- **Our own air bites.** Water vapour takes 5 to 10% off the hydrogen line at 9015 Å, more where the gas
  recedes faster. The line at 9229 Å is steady, so Orion's sulphur uses only that one.
- **The survey of 2004 has flaws** that we had to repair first: positions up to 17″ off, colours 13% off, and
  mercury light from street lamps right beside the line at 4363 Å.
- **A map cannot see along the line of sight.** All we say about unevenness is for the sum of light behind each
  point.
- **Changed from the plan.** The plan named Walsh et al. (2018) as the map of the oxygen discrepancy to compare
  with. They did not make one; Tsamis et al. (2008) did, for a small field. Webb took its spectra at two spots
  of the Ring only, so its layers come from images.

**What we first got wrong,** and what showed it:

- *The hottest spots of Orion are hot.* They sit on discs in Hubble's atlas far more often than chance allows.
- *The older Orion survey measures dust better than MUSE does.* It seemed so because its dust constant was
  closer to a published one. But that one assumes another kind of dust. The plain ratio of the two
  hydrogen lines showed that the survey is 13% too blue.
- *The survey's positions are right.* They are up to 17″ off. Its stars did not match Gaia's.
- *The oxygen line at 4363 Å is 15% weaker, then 25% stronger, than published.* First our window was too narrow,
  then we took the lines for Gaussian. The faint line stands beside a hydrogen line 40 times as bright, whose
  wings matter.
- *A cold gas cannot explain the Saturn Nebula either.* We had given it ordinary helium, without a reason.
- *Hubble confirms part of the Ring's fine structure.* Our two exposures had used the same pixels, flaws included.
- *Sulphur reads low because of stray second-order light.* The cube taken with a filter against that light reads
  the same.
- *The published sulphur temperature of Orion is too high because its far-red lines came out too weak.* The raw
  lines agree with ours. The dust law and the atomic data make the difference.
- *Nobody has seen the discs' ladder of densities before, nor signs of cold gas in the Saturn Nebula.* Both had
  been published. We found the papers only when we checked every "nobody" in this text.
- *Webb's image at 11.3 µm shows the PAH.* Its spectra say that two thirds of that light are something else,
  mostly warm dust.
- *Our maps settle how uneven Orion is.* Two papers of 2003 had published three to thirteen times as much. We
  had not looked. Then we wrote that one of them had left its noise in knowingly. Its appendix says otherwise.

## Running it

```bash
cd astrophysics/86-nebula-temperatures
python run.py             # download what is missing (about 11 GB, 7.6 of them kept), then every step
python run.py --force     # compute everything again from the downloaded files
python run.py --check     # also run the self-checks
python figures.py fig2    # redraw a single figure
python explorer.py        # rebuild the interactive page
```

You need Python with numpy, scipy, astropy, matplotlib, numba and Pillow. The archives are slow, so the first
run takes four to five hours. After that no network is needed, and computing everything again takes ten
minutes.

## Data and credits

- **Orion with MUSE:** Weilbacher et al. (2015), data from the Leibniz Institute for Astrophysics Potsdam
  (doi:10.17876/data/2023_3).
- **Orion with fibres:** Sánchez et al. (2007), based on observations at the Calar Alto Observatory. Files from
  the Internet Archive.
- **Disc 177-341 and the Saturn Nebula:** ESO Science Archive, programmes 104.C-0963, 097.D-0241 and
  60.A-9347.
- **The Ring:** Webb programme 1558 (Barlow) and Hubble programme 12309 (O'Dell), from the Mikulski Archive
  for Space Telescopes.
- **Four slits of Hubble in Orion:** Rubin et al. (2003), read from the figures in the source of their preprint
  (arXiv:astro-ph/0212244).
- **Atomic data:** the tables collected in PyNeb (Luridiana, Morisset & Shaw 2015), each from its own authors.
- **Compared with:** Esteban et al. (2004), Fang & Liu (2011, 2013), Tsamis et al. (2008), Richer et al. (2013),
  Walsh et al. (2016, 2018), O'Dell et al. (2003, 2013), Wesson et al. (2024, 2026), Mesa-Delgado et al. (2012, 2014),
  Boyden et al. (2025), Aru et al. (2024). **Discs:** Ricci et al. (2008). **Star positions:** Gaia Data
  Release 3.
- **Ideas and curves:** Peimbert (1967), Liu et al. (2000), Kewley et al. (2001), Kauffmann et al. (2003),
  Cardelli, Clayton & Mathis (1989).

**Next in the atlas:** Q10 watches planetary nebulae grow and gets their distances from it. Q8 looks at the dark
clouds that nebulae like Orion are lit out of, and Q16 maps whole galaxies of them.
