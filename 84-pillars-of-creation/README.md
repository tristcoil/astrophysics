# Q1 — The Pillars of Creation from raw exposures: 1995, 2014, 2022

**Hubble photographed the Pillars of Creation in 1995 and again in 2014, and Webb in
2022. Can we rebuild those famous pictures ourselves from the archived exposures, lay
them exactly on top of each other, and measure what changed in 27 years?**

Yes. We did it in three steps:

- **Pictures.** We took 229 exposures from the public archive, removed cosmic rays and
  detector noise, placed every exposure on the stars of the Gaia catalogue and stacked
  them into 20 mosaics, all on one grid.
- **Motions.** We compared 1995 with 2014 at every edge of the pillars and at every knot
  of gas that looked as if it had moved. Webb's picture of 2022 served as the referee.
- **Tests.** We ran the same programs on a made-up nebula whose motions we knew, and on
  places where nothing should move.

**[The interactive page](figures/pillars_explorer.html)** lets you swipe or blink any two
of the pictures, zoom in on the jet and the other moving gas, and see where each knot is
heading. It is one file and works offline. GitHub shows only its source, so download it
first.

**The answers:**

- **Our mosaics match the official ones, and lie better on the sky.** The brightness
  agrees to 1% with three of the five that we compared. The other two do not keep the
  nebula's light. On average, our stars sit 0.5–3 thousandths of an arcsecond from their
  Gaia places. The official mosaics are off by 7–48, and the celebrated Hubble mosaic of
  2014 by 1,638.
- **A thin jet shoots out of the left pillar at 100 ± 11 km/s.** That is half of what
  NASA announced in 2015. Webb's picture of 2022 agrees with us: 94 ± 14 km/s.
- **Webb shows what most likely drives the jet.** In a dark globule at its foot sits a
  small spot of light that is invisible below 4 µm and stretched along the jet. Astronomers
  suspected a star being born there in 2002, but could not see it.
- **It probably shows a second hidden protostar, too.** In 2004 radio astronomers found a
  natural water maser in the middle pillar and concluded that an unseen protostar must sit
  there. Webb shows a very red source 0.1″ from that spot. It may well drive the flow in
  which a ring of gas drifts at 15 ± 2 km/s.
- **The pillars do not visibly shrink.** Their surfaces retreat at −0.3 ± 0.6 km/s, so
  not measurably. At the fastest pace that this allows, a pillar still lasts 71,000 years.
- **The glowing skin of the pillars is layered,** as Hester's team found in 1996:
  sulfur on the surface, hydrogen just outside it, oxygen further out.
- **Most "changes" between 1995 and 2014 are traps.** Different filters fake a retreating
  surface and a glow that flares up, and a careless average fakes a wind.
- **To the eye the nebula would be a pale pink glow,** too faint to show its colour. The
  famous blue and gold are a code for oxygen, hydrogen and sulfur.

| What | Ours | Published |
|---|---|---|
| Average shift of the stars against Gaia, 2014 mosaic | 1.1 mas | 1,638 mas (Hubble Heritage Team's mosaic, 2015) |
| Brightness of the same mosaic, official ÷ ours | 1.007, scatter 0.5% | 1 if both are right |
| Speed of the jet's tip | 100 ± 11 km/s to 2014, 94 ± 14 km/s after | 201 km/s; 158 from the length quoted beside it (NASA, 2015) |
| What drives the jet | a compact source, seen at 4.4 and 4.7 µm | a hidden protostar, suspected but not seen (McCaughrean & Andersen 2002) |
| What sits at the water maser in the middle pillar | a compact, very red source, 0.1″ away | "a previously unseen protostar", predicted (Healy et al. 2004) |
| Retreat of the pillars' surfaces | −0.3 ± 0.6 km/s | 0.03 km/s or more, converted by us from a lifetime of at most 3 million years (McLeod et al. 2015) |
| Hydrogen layer above the sulfur layer | 0.05″ | 100 au, or 0.05″ (Hester et al. 1996) |
| Dust in front of the glow, A_V | 2.5 mag (90% of the field: 2.3–3.4) | 1.5–3.2 mag (McLeod et al. 2015) |
| Drift of the star cluster NGC 6611 | (0.234, −1.646) mas per year | (0.200, −1.618) (from Gaia DR3, 2025) |

*mas: milliarcsecond, a thousandth of an arcsecond. A fine hair seen from 10 km away is
about 1 mas wide.*

---

## Results

### 1. From a raw read-out to a picture

![The head of the jet at every step from the raw camera counts to the finished mosaic](figures/fig01_raw_to_image.png)

A space telescope does not send down pictures. It sends numbers: how much charge each
pixel has collected. The archive already removes the electronics' zero level and the
uneven sensitivity of the pixels. We start from there.

- **Cosmic rays.** Particles from space leave white specks and streaks. In 1995 each
  exposure of 18 minutes had some 2% of its pixels hit. A star appears in every exposure of
  the same spot, a particle hits only one. Comparing the exposures separates them.
- **Stripes.** Webb's detectors are read row by row, and their zero level flickers
  meanwhile. That leaves faint stripes. They are constant along a row, so they can be
  measured and subtracted.
- **Position.** Every star has moved since 1995. Gaia measures both position and motion,
  so we can wind the stars back to the night of each exposure. Then we shift, turn and
  scale the exposure until its stars fit. Most stars that Webb sees are too faint for Gaia.
  So we tied one of its filters to Gaia, and the other eight to the 15,019 stars of that
  mosaic.
- **Drizzling.** Every camera has pixels of its own size, and every visit its own tilt. We
  drop the light of each pixel onto one common grid without losing any. In 2014 and 2022
  the telescope moved a little between exposures, so the drops of one fill in detail that
  another missed. In 1995 it did not move. There, stacking only lowers the noise.

On a single exposure the stars scatter by 2–4 mas around their expected places, and by 12–34
in Webb's blurrier mid-infrared images. With tens to thousands of stars per filter, the
fit itself is good to 1 mas or better, except at the two longest wavelengths (1–3).

The latest Gaia release (DR4, December 2026) matters here. For stars like ours it says
where they stood in 1995 to within 1.0 mas. The release before it managed 2.2 mas.

### 2. Against the official pictures

![Positions and brightness of our mosaics compared with the official ones](figures/fig02_against_official.png)

**Position.** We measured the stars on the official mosaics just as on ours. On ours they
lie 0.5–3 mas from Gaia on average, on four of the official ones 7–48 mas. The big outlier
is the Hubble Heritage mosaic behind the anniversary picture of 2014: 1.64″. It has kept
the telescope's own pointing, which is only that good. The headers of the exposures still
list the old pointing. It is off by 1.43″ to the west and 0.55″ to the north, the mosaic by
1.54″ and 0.56″. For a picture this does not matter. For measuring motions it would be
fatal: the fastest gas in the nebula has moved by a quarter of an arcsecond.

**Brightness.** Where the official mosaics keep the nebula's light, theirs and ours agree
to within 1%, apart from a zero level that is 2–4% lower in theirs. Two official products
do not keep it:

- The archive's 1995 mosaic has lost 92% of the typical nebula's light. The pipeline
  subtracts the "empty sky", but there is no empty sky here. The nebula fills the frame.
- In the archive's Webb mosaic at 7.7 µm, neighbouring tiles differ by a fifth of the
  nebula's brightness. In ours the steps are 1.3%.

We also lined up the four released press pictures with our grid. After a shift, a turn
and a change of scale, their stars fall on ours to 0.02–0.06″. None of them is mirrored
or stretched.

### 3. Are the brightnesses right?

![Our star fluxes divided by the fluxes predicted from Gaia's spectra](figures/fig03_photometry.png)

Gaia has also taken small spectra of the brighter stars. From them we can predict how
much light each star sends through each of Hubble's filters. Our own measurements give
96 ± 2% of that in the sulfur filter, 96 ± 3% in hydrogen and 90 ± 3% in oxygen. The
1995 camera sees the same stars 7–9% fainter than the camera of 2014.

So our brightnesses are good to 5–10%. We have not found out why oxygen is 10% low.
Motions do not depend on it, because each comparison fits the brightness as well.

### 4. Three visits on one grid

![The pillars in 1995, 2014 and 2022, in visible light, near infrared and mid infrared](figures/fig04_three_epochs.png)

![The same field blinking between the visits](figures/blink_three_epochs.gif)

The colours follow the released pictures (section 13 says what they mean). Up is
north-west, towards the young stars that light the scene. The pillars are 5,600
light-years away, and we see about 3 light-years of the left one.

**Visible light** shows gas. Ultraviolet light of the young stars makes the pillars'
surfaces glow, and the dust inside is opaque.

**Near infrared light** passes through much of the dust. The pillars turn into veils, and
thousands of stars appear, most of them far behind the nebula.

**Mid infrared light** comes from the dust itself. Large carbon molecules shine where
starlight hits them, at 7.7 and 11.3 µm. The densest cores stay dark even here.

Between 1995 and 2014 you will hardly see a difference. That is a result too: in 19 years
nothing big has happened. [This film](figures/pillar_head_swipe.mp4) sweeps across
the head of the middle pillar from Hubble to Webb and back.

### 5. A glowing skin in layers

![Three lines at the tip of the middle pillar, and how each changes further out at 46 edges](figures/fig05_glowing_skin.png)

Ultraviolet light tears electrons off the atoms at a pillar's surface. The gas heats up
to thousands of degrees, glows, streams away and thins out. In 1996 Jeff Hester's team saw
in the first Hubble images that the glow has layers. We repeated their cut through the
tip of the middle pillar:

- **Sulfur** glows on the surface itself, in the thin zone where the gas is just being
  ionised.
- **Hydrogen** peaks 0.05″ further out, some 85 times the distance from the Earth to the
  Sun. Hester's team found 100, but they took the nebula to be further away. On the sky it
  is the same 0.05″.
- **Oxygen** has to lose two electrons, and that takes harder ultraviolet light. Little
  of it gets through to the dense gas at the surface. The oxygen glow peaks 0.4–0.5″ out,
  as a soft halo. Hester's team give 0.7″ in the text; in their plot we read 0.4–0.5″.

(The dark dot on a stalk, left of the tip, is one of the small globules that the team named
EGGs: evaporating gaseous globules.)

The rule holds beyond this one spot. We looked at 46 clean edges on all three pillars. At
41 of them hydrogen peaks outside sulfur. Then we went 0.4″ further out. There sulfur has
lost a third of its brightness and hydrogen a seventh, but oxygen is brighter at 40 of the
46.

### 6. What changed between 1995 and 2014?

![Difference images 1995 minus 2014 in sulfur and hydrogen](figures/fig06_what_changed.png)

To compare two cameras, we first blur the sharper image until its stars look like those
of the other. Then we subtract. Red was brighter in 1995, blue in 2014.

Almost everything you see here is not a change of the nebula:

- **Stars** leave red-and-blue rosettes. They moved, and the two cameras spread their
  light differently.
- **Hydrogen** seems to have changed along every bright edge. That is nitrogen
  (section 11).
- **A glow beside the star ES-2** in the tip of the middle pillar seems to have flared up.
  It is starlight that dust reflects; the star itself is hidden in visible light. But the
  sulfur filter of 2014 is 1.9 times wider, and so it collects 1.9 times more starlight
  for the same nebula. Corrected for that, the glow is as bright as before: the ratio
  1995 to 2014 is 0.93 ± 0.07.

What remains are small pairs of spots, one red, one blue: gas that has moved. The
strongest is a knot at the far end of the jet.

### 7. The jet

![The jet in 1995 and 2014 in two lines, and its tip in all three visits](figures/fig07_the_jet.png)

![The jet blinking between 1995 and 2014](figures/blink_moving_gas.gif)

A thin jet, 3″ long, sticks out of the left pillar. Its tip has moved by 0.24″ in 19.4
years. At the distance of the pillars that is **100 ± 11 km/s**. A knot further out
moves at 96 ± 11 km/s in nearly the same direction. The bright rim at the jet's base stands
still (3 ± 11 km/s).

**NASA's numbers.** The press release of January 2015 says 450,000 miles per hour, or
201 km/s. It also says that the jet has stretched by 60 billion miles in 19 years, and that
gives only 158 km/s. The speed does not fit the pictures. At the distance used then, the tip
would have moved by 0.41″, which is ten pixels on our grid. We see six, and no part of the
jet has moved by ten. The length comes closer: it is 0.32″ on the sky, against our
0.24 ± 0.03″. (With the larger distance of the press release our own motion would mean
117 km/s.) We do not know how NASA's numbers were made.

**Webb as the referee.** If the tip really does 100 km/s, it must have moved on by another
0.1″ until August 2022. We took Webb's picture in a sister line of the same hydrogen,
Paschen-α, and measured the step from 2014 to 2022 in the same way. The answer is
94 ± 14 km/s. Five knots can be compared well. They lie where we expected them, with
typical errors of 11 mas per axis. Had they stood still, it would be 47 mas.

The ±14 km/s come from 24 quiet places, where the same comparison of the two lines gives
false motions of that size.

### 8. What else moves

![Map of the moving gas with four enlarged places and arrows](figures/fig08_what_moves.png)

| Gas | Speed 1995–2014 (km/s) | Speed 2014–2022, with Webb | Direction |
|---|---|---|---|
| Jet, tip | 100 ± 11 | 94 ± 14 | north |
| Jet, far knot | 96 ± 11 | 99 ± 14 | north |
| Counter-shock of the jet | 55 ± 11 | 47 ± 14 | south-south-west |
| Second flow, north knot | 54 ± 11 | 27 ± 14 | west-north-west |
| Second flow, bar | 43 ± 11 | 39 ± 14 | west-north-west |
| Second flow, south knot | 37 ± 11 | 48 ± 14 (weak) | south-south-east |
| Ring in the middle pillar | 15 ± 2 | not measurable | south-south-east |
| Beside ES-2, far knot | 33 ± 11 (uncertain) | not measurable | west-north-west |
| Beside ES-2, near knot | 21 ± 11 (uncertain) | not measurable | west-south-west |

**A jet has two ends.** A small bow of gas 17″ from the jet's foot, on the other side,
runs the opposite way at about half the speed. McCaughrean and Andersen noticed the bow in
2002 and took it for the jet's other end. Its motion supports them.

**A second flow.** Below that bow, two knots and a short bar fly apart from one point on
the edge of the left pillar. What drives them we cannot say: Webb shows only ordinary
faint stars there, as everywhere in the field. In 2015 McLeod and colleagues found gas on
this edge that approaches us at one place and recedes at another, and suspected an outflow.
The receding gas lies within 1″ of our south knot, so we may see the same flow.

**Beside ES-2** the fit is poor: the two knots overlap the bright rim of the pillar. Take
their speeds as hints.

**Is it gas at all?** A star or a galaxy in the background shines at every wavelength,
glowing gas only in its lines. The two sulfur filters differ in width, so they can tell.
All the knots in the table are gas (in the ring we could test the brightest one). The glow
beside ES-2 is starlight, as it should be.

**Searching blind.** We also compared 44,555 small patches without looking at the images.
A patch counts only when it moves the same way in sulfur and in hydrogen. 43 do. If we
pair the sulfur of one place with the hydrogen of another, 0–3 do, so nearly all of the
43 are more than chance. They form 11 features. Eight belong to the jet, its counter-shock,
the second flow, the ring and the knot beside ES-2. One sits on a flaw of the 1995 image.
The last two lie on edges of the middle pillar, and we have no explanation for them. They
are also the weakest: such features come and go when we change details of the method.

The jet's tip is not among the 11. It is too small and faint for this search, so we measured
it in a box that we drew by hand.

### 9. Two hidden sources

![Two compact sources that only Webb sees, at the foot of the jet and above the ring](figures/fig09_hidden_sources.png)

**At the foot of the jet** sits a dark globule called E23. In 2002 Mark McCaughrean and
Morten Andersen searched it at 2 µm for a young star and found nothing. The jet, they
wrote, "circumstantially implies the presence of a very deeply embedded protostar". Four
years later, the paper that set out Webb's science goals showed E23 as an example of
just that.

Webb has now taken the picture. At 3.35 µm the globule is still black. At 4.4 and 4.7 µm
a compact source appears in it, at least 30 times brighter than at 2 µm. It is on all ten
single exposures at these two wavelengths, equally bright on each to within 2%. Several
things speak for it as the driver:

- **It sits in the right spot.** Hester's team marked the globules on a map in 1996. The
  pointer of number 23 ends 0.2″ from Webb's source.
- **Such red sources are rare,** though they crowd inside the pillars. We find 17 in the
  whole field, seven more of them within 20″ of this one. The chance that one lies within
  half an arcsecond of that spot by accident is 0.4%.
- **The jet points at it.** It lies 0.2″ from the line that joins the jet's far knot and
  the counter-shock. The tip and the far knot fly straight away from it: they are 3° and
  1° off, with errors of 6°. (The counter-shock is 23° off, with an error of 11°.)
- **It is stretched along the jet** (enlarged in the figure). We added 150 stars of the same
  brightness to the image around it. They come out 0.16″ wide, the source 0.26″, and its
  long side points 10–14° away from the jet's axis. So what we see is not the bare star but
  a patch of light around it, 340 times as long as the distance from the Earth to the Sun.
  That may be the root of the jet, or dust that the star lights up.
- **It does not look like a knot of shocked gas.** Shocks make hydrogen molecules glow, and
  the narrow filter at 4.7 µm catches one of their lines. We measured 14 such knots in the
  middle pillar. They are 1.8–12 times brighter there than in the broad filter at 4.4 µm.
  Ordinary stars reach 0.8 times, this source only 1.4 times.

At constant speed, the tip left this source 250 years ago, the far knot 860 years ago and
the counter-shock 2,400 years ago.

**In the middle pillar** a ring of glowing sulfur, 4″ across, slides towards the
south-south-east at 15 ± 2 km/s. It has moved by 35 mas; at 20 other places the same
measurement gives at most 18 mas. This gas was known. In 2015 McLeod and colleagues saw that
it also comes towards us, 13 km/s faster than the pillar, while other gas at the pillar's
tip recedes. They took the two for the ends of one outflow, now catalogued as HH 1176, and
suspected that something deeply buried drives it. With both motions together the ring does
about 20 km/s. We may even see the other end move: the far knot beside ES-2 (section 8) lies
1.2″ from the receding gas and flies along the outflow's axis, away from the ring. But its
speed is uncertain.

Above the ring, a curved chain of hot hydrogen molecules leads to the second hidden
source. It is almost 20 times brighter at 15 µm than at 4.4 µm, as one expects of a young
star wrapped in dust. And its place was already on record. In 2004 Healy, Hester and
Claussen found a water maser here with a radio telescope: a small cloud of water vapour that
amplifies radio waves, as often happens next to newborn stars. No star was to be seen, not
even in the near infrared. So the maser "must be excited by a previously unseen protostar",
they wrote. Webb's source lies 0.1″ from the maser. The chance that a source this red lies
within half an arcsecond of it by accident is 0.1%.

This source, too, is wider than any of the stars that we added, and it is stretched along
the outflow: its long side points 1–9° away from the axis that McLeod's team gives. So it is
probably the predicted protostar, and it may well drive HH 1176. One thing does not fit yet.
The ring does not fly straight away from it, but 35 ± 10° to the side.

We found no publication that names either source as the driver of its flow, or that connects
the second one with the maser. That does not mean that there is none. And pictures in a few
filters do not prove a protostar; its spectrum would.

### 10. Do the pillars shrink?

![Shift of every edge against the direction it faces, and the retreat from several versions of the test](figures/fig10_do_they_shrink.png)

The same ultraviolet light that makes the pillars glow also eats them. How fast?

Each edge of a pillar can only show a shift across itself, not along itself. So we plot
the shift of each edge against the direction it faces.

- If the whole nebula drifts, edges facing that way move outward and edges on the other
  side move inward. The result is a wave around zero.
- If the pillars shrink, every edge moves inward, wherever it faces. The whole wave sinks.

We see the wave, and it does not sink. From 154 edges in sulfur, the retreat is
**−0.3 ± 0.6 km/s**. The minus sign would mean growth, but the number is zero within its
error. The nearly pure hydrogen filters of 1995 and 2021 say the same: −0.1 ± 0.7 km/s.
So do the edges that face the stars, taken alone: 0.2 ± 0.8 km/s.

At most (95% confidence), the surfaces retreat at 1.1 km/s. A pillar 20″ wide, eaten from
both sides, would then last another 71,000 years. (For the sides that face the stars alone
the limit is 1.8 km/s. But then the pillar is eaten from one side only and lasts even
longer.) The true pace is probably far slower. From the mass that the pillars lose, McLeod
and colleagues give them 3 million years at most. For our pillar that means a retreat of
0.03 km/s or more, 40 times below our limit. To see so little with this precision, one would
have to wait about 800 years.

**And the gas streaming away?** Above the two highest pillars, rays of glowing gas point
away from the surface. Gas this hot flows at 11 km/s or more. Do the rays move with it? We
cannot tell. Only hydrogen gives an answer at all, 4 ± 6 km/s, and that fits rays that stand
still as well as rays that are carried along. Both can happen: the jet of a garden fountain
keeps its shape while the water races through it.

### 11. The nitrogen trap

![The three hydrogen filters, the nitrogen map and the fake change it causes](figures/fig11_nitrogen_trap.png)

Measured in hydrogen from 1995 to 2014, the same edges do retreat, at 2.2 ± 0.4 km/s.
That is five times the error, and it is wrong.

On both sides of the hydrogen line, nitrogen has lines of its own. The hydrogen filter of
1995 lets through little of them. The one of 2014 is four times wider and takes them all.
Nitrogen glows only in a thin skin on the pillars, slightly inside the hydrogen. So the
edges of 2014 lie a little further in, by 5 mas, without any motion.

A visit that the atlas did not know of settled it. In 2021 Hubble took part of the field
again, with a hydrogen filter even narrower than that of 1995. With this pair the retreat
is gone.

We also tried to subtract the nitrogen with the help of our nitrogen map. That settles
nothing. With half of it removed, the retreat is 0.35 ± 0.45 km/s. With all of it removed
it is −2.1 ± 0.7, a growth as false as the retreat.

### 12. How much dust is in front?

![Hydrogen in red and infrared light, and the dust map made from their ratio](figures/fig12_dust.png)

Hot hydrogen shines in many lines at once, and atomic physics fixes their ratios. Without
dust, the red Hα would be 8.45 times stronger than the infrared Paschen-α. We see 1.76
times. Dust dims red light more than infrared light, so the ratio tells how much of it is
in the way.

In the typical place, dust takes 86% of the red light and 31% of the infrared. In
astronomers' units that is a visual extinction A_V of 2.5 magnitudes. Only one tenth of
the green light gets through.

The map shows only the dust *in front of* the glow. The left pillar glows on the side that
faces us, so it hardly shows up, although it is full of dust as well.

McLeod and colleagues measured the dust with two visible lines. The amounts agree, the
pattern does not. They find the most dust at the tip of the left pillar and the least at the
right one. We find 2.5 mag at the left, 2.4 at the middle and 3.3 at the right tip. One
likely reason: visible lines show only the front of a pillar, while our infrared line also
shines through it from behind.

### 13. Honest colour

![The same data in the released colours, with a straight scale, in each line's own hue, and as light the eye would see](figures/fig13_honest_colour.png)

The famous colours are a code. Sulfur is shown red, hydrogen green and oxygen blue. In
truth sulfur and hydrogen are both red, and oxygen is blue-green.

- **Top left:** the released recipe. Each line gets its own brightness scale.
- **Top right:** the same colours with one honest scale for all three. Hydrogen wins, and
  everything is green.
- **Bottom left:** each line in roughly its own hue.
- **Bottom right:** the light itself, as well as we can compute it: the lines plus the
  light between them, turned into what a human eye measures. The light between the lines is
  weak at any one colour, but it is there at all of them. It makes up more than half of the
  brightness. The result is a pale pink.

You could not see even that. We had to brighten it 120,000 times for the screen. The
nebula has a surface brightness of 0.0007 candela per square metre, and below about 0.001
the eye sees no colours at all. No telescope helps, because it makes the nebula larger but
not brighter per area.

Webb's infrared pictures have no true colours. There the rule is: the longer the wave, the
redder the colour.

### 14. Can we trust the small numbers?

![Tests: made-up knots, the effect of the blur, the blind search and a motion that follows the start](figures/fig14_controls.png)

We made up a night in 1995. Its sky is our real mosaic of 2014, with every surface pushed
outward by an amount that we chose and with extra knots. We looked at it with the blur and
the noise of the old camera and measured it like the real one. *This is a simulation.*

- **Retreat:** built in 10 mas, found 9.2 ± 0.8. In a second night we built in none and
  found −0.6 ± 0.8.
- **Knots:** built in 240 mas. Of 30 made-up knots, 29 came out right, on average 6% too
  slow and with a scatter of 13%. One came out flying almost the opposite way, at twice the
  speed, and its error looked as small as that of the others. So a small error alone proves
  nothing. We rely on a knot only where two lines, or Webb, agree.
- **Blur:** the images must be blurred alike before they are compared. With a simple round
  blur the whole nebula seems to drift by 9 mas. With real star images the error is 1–2.

**The false wind.** The rays above the pillars are faint and smooth. A small patch of them
hardly tells where it has moved, so a fit stays near the value at which it starts. The whole
nebula slides 40 mas down the picture in 19 years, together with its star cluster. A patch
that is left at rest misses this and seems to rise. Average hundreds of such patches, and
you get a "wind" of 36 ± 3 mas. Start them elsewhere, and you get −24 ± 3.

The way out is to give all patches one common shift and to try every shift there is. Then
nothing depends on a start. We repeat this with random choices of the patches. In sulfur and
oxygen the best shift jumps about, so there is no answer. In hydrogen it stays in place:
10 ± 15 mas. The ring passes the same test in both lines.

## How it works

1. `fetch_data.py` downloads the 229 exposures, the official mosaics, filter curves and
   the Gaia stars. For large files it asks the server only for the parts we need.
2. `cosmics.py` compares exposures of the same spot and rejects cosmic rays.
   `exposures.py` flags bad pixels and removes Webb's stripes.
3. `align.py` finds the stars on each exposure and measures them with STScI's published
   star images (`epsf.py`; a simple round spot for the other filters). Then it fits the
   exposure to Gaia at its date, or to our own Webb mosaic that is tied to Gaia.
4. `combine.py` and `mosaics.py` match the sky levels and drizzle everything onto one
   grid: 4,000 × 4,000 pixels of 0.04″, centred on 18h 18m 50.6s, −13° 49′ 51″.
5. `motions.py` measures how far a small patch has moved. It blurs the 2014 patch to the
   sharpness of 1995, shifts it, and lets its brightness, zero level and tilt adjust, until
   the difference is smallest.
6. `drift.py` does that at every edge, `flow.py` for the rays above the pillars and
   `jets.py` for the knots and the blind search. `webb.py` carries the knots on to 2022.
7. `layers.py`, `dust.py`, `sources.py` and `colour.py` measure the layers, the dust, the
   hidden sources and the light's own colour.
8. `simulate.py` makes up the nights with known motions.

Speeds follow from the motion on the sky and the distance: 1 mas per year is 8.1 km/s at
5,600 light-years.

## Checks

- **Positions** against Gaia, and against the official mosaics (section 2).
- **Brightness** against Gaia's spectra and the official mosaics (sections 2 and 3).
- **The cluster's drift** from Gaia DR4, 232 stars, against the published value.
- **The jet** in two lines separately (88 and 108 km/s) and against Webb's image of 2022.
- **The retreat** with two ways of blurring: −0.3 ± 0.6 and 0.1 ± 0.7 km/s in sulfur. The
  hydrogen pair of 1995 and 2021 agrees, the pair of 1995 and 2014 does not (section 11).
  Oxygen, 2014 to 2021, is too weak a test: 6 ± 11 km/s.
- **The layers** agree with Hester et al. (1996). **The dust** agrees with McLeod et al.
  (2015) in its amount, but not in its pattern (section 12).
- **Known answers:** the made-up nights, and 151 checks in `test_physics.py`.
  Half of them compare the numbers quoted here with `results.json`.

## Caveats and changes to the plan

- **Only motion across the sky counts here.** Gas that flies towards us or away from us
  looks slower than it is.
- **1995 is the weak link.** There are only two exposures per filter, with pixels of 0.1″.
  Single knots have an error of 11 km/s for that reason. By the made-up night they may
  really be some 6% faster, and one in thirty may be plainly wrong.
- **All speeds scale with the distance.** We use 1,706 parsecs from Gaia (Stoop et al.
  2023). The older 2,000 parsecs would raise every speed by 17%.
- **The nebula as a whole** seems to drift 5 km/s relative to the star cluster. Our
  systematic errors may be as large, so we do not count this as a result.
- **The hidden sources are candidates.** We see them in two and four filters, and we know
  of no spectrum. An ordinary star behind a dense clump of dust would be as red, but not
  wider than other stars.
- **What drives HH 1176 is not settled.** The young star ES-2 lies closer to the line between
  the two ends of the outflow (0.9″) than our source does (1.8″).
- **The ring's growth** of 7 ± 2 km/s is only a hint.
- **The 2021 images** cover only 37% of our 1995 field.
- **Changes to the atlas's plan.** The plan had left open the program numbers (5773,
  13926 and 2739) and the distance. It did not know of the partial visit of 2021, which
  turned out to decide the question of the shrinking pillars. The edges had to be measured
  in sulfur, because the hydrogen filters differ. And Gaia DR4 arrived in time.

## Data and credits

- **Hubble 1995:** WFPC2, program 5773 (Hester). **2014:** WFC3, program 13926 (Levay).
  **2021:** WFC3, program 16359 (Guenther).
- **Webb 2022:** NIRCam and MIRI, program 2739 (Pontoppidan). All exposures from the
  [Mikulski Archive for Space Telescopes](https://archive.stsci.edu/) (MAST), operated by
  STScI for NASA. Images: NASA, ESA, CSA, STScI.
- **Hubble Heritage mosaics of M16** (2015), also from MAST.
- **Gaia DR4** (ESA/Gaia/DPAC) for the stars, and Gaia DR3 for the spectra.
- **Filter curves** from the SVO Filter Profile Service. **Star images** from the
  [library of Jay Anderson](https://www.stsci.edu/~jayander/) at STScI.
- [Hester et al. 1996](https://articles.adsabs.harvard.edu/pdf/1996AJ....111.2349H): the
  first Hubble paper on the pillars.
- [McCaughrean & Andersen 2002](https://arxiv.org/abs/astro-ph/0202025): the search for
  young stars in the globules, and the jet from E23.
- [Gardner et al. 2006](https://sci.esa.int/documents/34594/36271/1567258187281-JWST_SRD.pdf):
  Webb's science goals, with E23 in Figure 14.
- [Healy, Hester & Claussen 2004](https://arxiv.org/abs/astro-ph/0404369): the water maser
  in the middle pillar.
- [McLeod et al. 2015](https://arxiv.org/abs/1504.03323): the pillars' gas motions, outflows,
  mass loss and dust, from the MUSE spectrograph.
- [Flagey et al. 2020](https://arxiv.org/abs/2002.05313): the name HH 1176 for the outflow.
- [NASA 2015](https://science.nasa.gov/missions/hubble/hubble-goes-high-definition-to-revisit-iconic-pillars-of-creation/):
  the press release with the jet's speed.
- [Stoop et al. 2023](https://arxiv.org/abs/2207.08452): the distance.
- [Wen et al. 2026](https://arxiv.org/abs/2605.29904): 253 young-star candidates from the
  same Webb images. Neither of our two sources is among them.
- [The drift of NGC 6611 from Gaia DR3 (2025)](https://arxiv.org/abs/2508.08666).

## Running it

```bash
cd astrophysics
source .venv/bin/activate
cd 84-pillars-of-creation
python fetch_data.py      # 5.2 GB (10 GB with the mosaics); resumes when interrupted
python run.py             # mosaics, measurements, figures, page: over an hour the first time
python test_physics.py
```

Beyond the atlas's shared environment this needs `pip install drizzle`, and ffmpeg for the
film. Later runs of `run.py` reuse the stored results and take a few minutes. After the
download everything works offline.

## Files

| File | What it does |
|---|---|
| `fetch_data.py`, `exposures.csv`, `remote.py` | list and download of the exposures and catalogues |
| `config.py`, `grid.py`, `literature.py` | constants, the common grid, published values |
| `exposures.py`, `cosmics.py`, `gaia.py`, `stars.py`, `epsf.py`, `align.py` | from exposures to aligned, cleaned frames |
| `combine.py`, `mosaics.py` | drizzling and the 20 mosaics |
| `photometry.py`, `compare.py`, `released.py` | checks against Gaia, official mosaics, released pictures |
| `motions.py`, `drift.py`, `flow.py`, `jets.py`, `webb.py`, `changes.py` | everything about motion |
| `layers.py`, `dust.py`, `sources.py`, `colour.py` | layers, dust, hidden sources, colour |
| `simulate.py`, `test_physics.py` | made-up nights and tests |
| `figures.py`, `plotstyle.py`, `movie.py`, `explorer.py`, `explorer_template.html` | figures, films, the interactive page |
| `run.py`, `results.json` | runs it all; every number quoted here |

*Everything here, code, figures and text, was produced by AI (Claude) at the direction of a
hobbyist; the numbers are compared with published work throughout but have not been
reviewed by a professional astronomer.*
