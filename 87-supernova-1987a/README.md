# Q13 — Supernova 1987A: forty years of a ring, its debris and a hidden neutron star

**On 23 February 1987 a star blew up in the Large Magellanic Cloud: the nearest supernova
seen since 1604. Hubble has photographed it almost every year since 1994. Can we turn the
raw exposures into a film of a blast wave hitting a ring of old gas, follow the debris, use
the ring as a ruler for the distance, and find the neutron star that should sit in the
middle?**

Mostly yes. But the ruler gives two answers, and the neutron star itself stays hidden: we see only
the gas that it most likely lights up. We did it in three steps:

- **Pictures.** We took 441 Hubble exposures from the public archive, placed each one on the
  stars of the Gaia catalogue, removed cosmic rays and stacked them into 113 pictures from 41
  dates between 1994 and 2025. They share one grid and one brightness scale.
- **Other eyes.** X-rays from Chandra, ultraviolet spectra of 1987–1989 from the IUE satellite,
  and spectra from Webb and the Very Large Telescope add what pictures cannot tell.
- **Tests.** We compared the results with published ones, and ran our programs on made-up data
  with a known answer.

**[The interactive page](figures/sn1987a_explorer.html)** lets you move through the visits,
click on each hot spot to see its life, and tune through the speeds of the gas. It is one file
and works offline. GitHub shows only its source, so download it first. **[The
film](figures/ring_movie.mp4)** shows the thirty-one years in half a minute.

**The answers:**

- **The ring lit up bead by bead, and now it is burning out.** 26 hot spots appeared, first in
  the east, then in the west. In red light the ring was brightest in 2009, 4.4 times brighter
  than before. In August 2025 41% of that was left.
- **One blast wave shows in four kinds of light, one after the other.** Oxygen light peaked in
  2007, red light in 2009, soft X-rays in 2015. Hard X-rays have not turned down yet.
- **How fast the ring grows depends on what you call the ring.** The published 680 ± 50 km/s
  comes out if we measure as its authors did: 675 ± 33. But part of that is new light outside
  the ring. The crest of the ring moved at 408 ± 25 km/s in the same years.
- **Something new arrives in the southwest.** Since 2022 one stretch of the ring shines up
  again, in oxygen light. Spectra from the Very Large Telescope and Webb show what it is: lumps
  from deep inside the star, which have flown for 38 years at 5,000 km/s and now reach the
  ring. We found no paper on this brightening in Hubble's pictures.
- **The debris fly freely, and something heats them.** They grow in step with their age. Since
  2001 they have brightened 3.8 times, and radioactivity can supply at most a fifth of today's
  red light. The rest most likely comes from the ring's X-rays.
- **Webb sees what is most likely the work of the hidden neutron star.** Argon atoms glow in one
  spot near the centre. It comes towards us at 265 ± 5 km/s and has moved off the centre as well.
  If the neutron star moves with it, the explosion gave it a kick of 433 ± 64 km/s.
- **The ring gives two distances, not one:** 49.9 ± 1.2 kiloparsecs if its gas lit up as soon as
  the flash hit it, 44.7 ± 1.5 if the gas may take its time. Astronomers argued about just this in
  the 1990s. Double stars have settled it since: 49.59 ± 0.55.

| What | Ours | Published |
|---|---|---|
| Brightness of the ring on 12 visits, ours ÷ theirs | red 0.999–1.008, blue 1.005–1.030 | 1 if both are right (Rosu et al. 2024) |
| Ring brightest in red light | day 8,185 (8,010–8,370) | day 8,000–8,200 (Fransson et al. 2015, Rosu et al. 2024) |
| Hot spots in the ring | 26, typically brightest on day 7,760 | 26, day 7,800 (Tegkelidis et al. 2024) |
| Growth of the ring, days 7,700–11,500 | 675 ± 33 km/s their way, 408 ± 25 for its crest | 680 ± 50 km/s (Larsson et al. 2019) |
| Growth of the ring in X-rays | 1,917 ± 39 km/s | 1,830 ± 40 km/s (Ravi et al. 2024) |
| Speed of the glowing argon towards us | 265 ± 5 km/s | 260.6 ± 0.4 and 252.3 ± 1.8 km/s in two lines (Larsson et al. 2025) |
| Kick, if the neutron star moves with the argon | 433 ± 64 km/s | 510 ± 55 km/s (Larsson et al. 2025) |
| Distance from the ring's light echo | 49.9 ± 1.2 or 44.7 ± 1.5 kpc | 51.4 ± 1.2 (Panagia 1999, 2003), below 47 (Gould & Uza 1998) |
| Distance by other means | | 49.59 ± 0.55 kpc (double stars), 50.0 ± 1.5 (our Cepheids, project B4) |

*"Day 8,185" counts from the explosion; it is 22 July 2009. A kiloparsec (kpc) is 3,262
light-years. mas: milliarcsecond, a thousandth of an arcsecond (″). At the supernova 1 mas is
50 times the distance from the Earth to the Sun, and 1 mas per year is 235 km/s.*

---

## Results

### 1. Who is who

![The supernova and its neighbourhood in 2022, and the ring in 2025, with names](figures/fig01_names.png)

The star that exploded was a blue supergiant. Some 20,000 years earlier it had thrown off a
ring of gas. The flash of the explosion made the ring glow, and so we can see it. It is a
circle 1.3 light-years across. We look at it from the side, so it appears as an oval. Two
larger, fainter rings lie in front of it and behind it.

Inside the ring is what is left of the star: the debris, still flying apart. The outermost and
fastest of them reached the ring after about eight years. Since then a blast wave has been
ploughing through it.

The colours are a code: red is hydrogen light, green is oxygen light, blue is blue light, each on
its own scale. Star 2 and Star 3 are ordinary stars nearby. The pale green patch on the lower left
of the ring in 2025 is not real: cosmic rays hit three of the four exposures there. The
white-green spot on the lower right is real (section 7), but a faint star in front of the ring
adds to it.

### 2. From 441 exposures to one film

![Ten visits between 1994 and 2025, all on the same brightness scale](figures/fig02_portrait.png)

![All visits in turn](figures/ring_visits.gif)

**Position.** The ring grows by some 2–3 mas a year, a small fraction of a pixel. So the pictures
must lie on top of each other to better than that. The archive's own pointing is typically off
by 10–27 mas. We find 40–60 stars on a typical exposure and shift and turn it until they sit where
Gaia says they stood on that day. That is good to 0.7 mas for Hubble's camera of the 1990s and
0.3 mas for the present one. Our grid drifts across the sky together with the Large Magellanic
Cloud. Otherwise the film would show the motion of a whole galaxy.

**Two lost exposures.** In February 1996 the archive's pointing of two exposures is wrong by
1.45″. Our first version did not notice, and took them as they were. The ring came out 31% too
faint in that picture, and its oxygen light curve had a dip that never happened. We found the
error because one point lay off the curve. Now the program searches further, and refuses any
exposure with fewer than five stars.

**Brightness.** Three cameras took these pictures, through filters that are not quite alike. The
ring shines in a few narrow lines, so a filter that lets one more line through sees a brighter
ring. Two things tie the cameras together:

- The light curve must run smoothly through the dates on which the cameras changed.
- Stars that do not vary show how a camera ages. Radiation damaged the first one, and it lost
  2.1% of its red and 3.1% of its blue light per 1,000 days.

Rosu and colleagues published the ring's brightness for twelve visits from 2009 to 2022. Ours
agrees to 1% in red and to 3% in blue.

### 3. One blast wave, four kinds of light

![The ring's brightness in oxygen light, red light, soft and hard X-rays from 1994 to 2026](figures/fig03_light_curves.png)

Each curve is shown relative to its own maximum. The X-ray points are from Ravi et al. (2024),
the hollow ones at the end are our own, from newer Chandra data.

- **1994–2000: afterglow.** The ring still glowed from the flash of 1987, and faded.
- **Oxygen light** peaked around day 7,300, early in 2007.
- **Red light,** mostly hydrogen, followed around day 8,185, in 2009. Blue light rose tenfold and
  peaked around day 8,505. But its peak is so flat that it could be 400 days earlier or later.
- **Soft X-rays** peaked around day 10,320, in 2015. In March 2026 the smooth curve stands at 75%
  of that. The single points jump about it by more than their errors.
- **Hard X-rays** have stayed at the top since about 2020.

The order fits the usual picture. The visible light comes from slow shocks that crawl through
the densest lumps of the ring. X-rays come from faster shocks in the thinner gas around them. The
lumps burn out first. Meanwhile the blast wave has left the ring behind and heats new gas
outside.

**How well do we know the peak?** We draw a smooth curve through the points. Real light curves
may rise fast and fall slowly, and a smooth curve blunts such a lopsided top. We tried it with
made-up curves: the peak then comes out 194–249 days late. So the red peak may lie nearer to day
8,000. The order of the four kinds of light does not depend on this.

### 4. The necklace, bead by bead

![The ring unrolled: brightness against direction and time, with the days on which each spot was half lit and brightest](figures/fig04_necklace.png)

Here the ring is cut open and laid out straight. Every row is a direction, time runs to the
right. The streaks are straight: each spot has stayed in its direction for twenty years. So it is
a lump of gas that the blast wave hit, not a ripple that runs around the ring.

- **The first spot** appeared in the northeast. Others found it on a Hubble picture from
  March 1995. In our pictures it had become 1.7 times brighter in red by November 2000, and 4.2 times
  in blue. No other spot had grown as much.
- **East before west.** Half of the eastern spots were half-way up by day 6,225, half of the
  western ones only by day 6,970, two years later. Perhaps the fastest debris flew further towards
  the east, perhaps the star did not sit exactly in the middle of its ring. Our pictures cannot
  tell.
- **All 26 are fading.** Between 21% and 60% of their peak brightness was left in August 2025.

The row that glows from the very start is not a hot spot. It is the faint star in front of the
ring.

### 5. How fast does the ring grow? Ask what grows

![Radius of the ring against time, measured in three ways and in X-rays, and the ring's profile in 2009, 2017 and 2025](figures/fig05_expansion.png)

| Ring in red light | days 7,700–11,500 | days 7,700–14,100 |
|---|---|---|
| its crest, where it is brightest | 408 ± 25 km/s | 551 ± 36 km/s |
| one broad bell curve through all of its light | 675 ± 33 km/s | 843 ± 32 km/s |
| the centre of all the light | 775 ± 13 km/s | 759 ± 8 km/s |

Larsson and colleagues fitted the broad curve in 2019, over the first period, and got
680 ± 50 km/s. Done their way, we agree.

But the ring does not simply move outward. The right panel shows that it grows a shoulder. New
light appears beyond it and pulls the broad curve along. We tried this on a made-up ring that
stands still while its surroundings light up. The broad curve then "grows" by hundreds of
km/s, the crest by less than a hundred. So the crest is the better witness for the motion of
the dense lumps themselves.

The crest, too, has moved faster of late: 797 ± 73 km/s since 2017. Perhaps the blast wave now
sweeps the lumps along. Perhaps their inner sides have burnt out, and what still shines sits
further out. We cannot tell the two apart.

The X-ray ring runs ahead at 1,917 ± 39 km/s. It shows the blast wave itself, which moves faster
through the thin gas between the lumps.

### 6. New lights outside the ring

![Eight places outside the ring that were dark in 2009 and lit up later, with their light curves](figures/fig06_outside.png)

The blast wave now runs through the gas beyond the ring. Where that gas is lumpy, faint new
lights appear. Larsson and colleagues saw about a dozen in 2019. We searched blindly: a place
counts if it was dark in 2009 and 2011 and lit up later, in red and in blue. Eight do. They lit up
between 2011 and 2024. Even the brightest is 26 times fainter than a typical spot in the ring at
that time. Number 4 has gone out again, number 5 is still rising.

**Are they real?** We ran the same search backwards in time. It then looks for lights that went
out, and finds three. They may be real, too. But at worst, three of our eight are chance.

### 7. Something new in the southwest

![The ring in oxygen light in 2018, 2021, 2023 and 2025, and the growth of the southwest stretch](figures/fig07_southwest.png)

All around the ring the light fades. In the pictures through the oxygen filter one stretch does the
opposite. It is 30° wide and lies in the southwest. From August 2021 to August 2025 it
became 2.5 times brighter, while the rest of the ring lost 17%. The new light alone grows by a
factor of e = 2.7 every 595 ± 33 days.

We checked the usual suspects:

- **A reflection in the telescope** would wander as Hubble turns between visits. In February
  2024 it was turned by 180° against the visits before and after, and the spot stayed.
- **A cosmic ray** would hit one exposure. The spot is there on every single one, four per visit,
  and about equally bright on each.
- **A drifting calibration** would change the stars as well. Six stars stay the same to 3%.
- **The faint star in front of the ring** stands very near. But the new light peaks 38 ± 4 mas
  west of it.

In hydrogen light the stretch shows nothing that stands out from the noise, in red and blue light at
most a hint.

What could it be? A lump of debris that has just reached the ring would explain it. From the
place and the age one can say how fast it must be: 5,156 km/s in all, and 2,539 of them away
from us, because this side of the ring lies further away. We wrote these numbers down before we
looked at any spectrum.

### 8. What is arriving there

![Oxygen knots in the southwest, spectra of the oxygen pair, Webb's spectra before and after, the brightening of each knot, and the distance from the explosion at every speed](figures/fig08_arrival.png)

Spectra from public archives confirm it:

- **It is oxygen.** Oxygen shines in a pair of green lines. Atomic physics says that one is
  2.98 times stronger than the other. The Very Large Telescope took spectra in autumn 2024 (6.7
  hours in eight nights), and there the ratio is 2.93 ± 0.09. Hydrogen is missing, or weaker
  than a tenth of the oxygen. In the ring's own gas hydrogen is 8 times *stronger* than this
  oxygen line. So the new light comes from the inside of the star, where hydrogen had been used
  up.
- **There are at least three knots.** They fly away from us at 1,870, 2,300 and
  3,490 km/s. Together with the motion across the sky all three do about 5,000 km/s.
- **Other elements come along.** Webb looked in August 2023 and February 2024, and again in autumn
  2025. In between, ten lines of strongly ionised sulphur, calcium, argon, magnesium and silicon lit
  up at the place and speed of the third knot. The sulphur line grew 25 times, one of calcium 34
  times. Atoms that have lost three to seven electrons need a violent shock, or its X-rays.
  Hydrogen stayed dark.
- **It happens at the ring.** Debris in free flight have come as far as their speed times their
  age. So a speed along the line of sight tells the depth. At every speed the glowing gas is
  equally far from the explosion: 0.79–0.82″ in 2025. That is where the ring is.

**Hubble sees only a part.** Its oxygen filter is narrow and made for gas at rest. It passes 66%
of the light of knot 1, 31% of knot 3 and 26% of knot 2. That is why knot 2, bright in the
spectra, hardly shows in the pictures. In spring 2023 knot 1 alone accounts for 70% of the new
light.

**What is known, what is new?** That heavy elements from inside the star have begun to hit the
shock at the ring, here and in the northeast, was reported from Webb's first spectra in 2023 by
Larsson and by Jones and their colleagues; Kavanagh and colleagues followed it up in 2026.
Computer models had predicted it for about now. We found no paper on the oxygen knots, on the
brightening in Hubble's pictures or on the lines of 2025 (we last looked on 25 December 2026).
That does not mean that there is none, and those who took the data probably know.

**A forecast.** Hubble photographed the ring through the same filter on 28 August 2026. The
picture opens to the public on 28 February 2027. If the growth goes on as before, the new light
will be 1.8 times that of August 2025.

### 9. The debris fly freely

![The debris in 1994, 2001, 2006, 2014 and 2025, as seen and magnified by age, and their measured size against age](figures/fig09_debris.png)

If nothing brakes the debris, every piece keeps the speed that it got in the explosion. Then the
whole cloud keeps its shape and just grows: twice the age, twice the size. We compared all pairs of
pictures and looked for the factor that stretches one into the other.

Since 2001 the size grows as age to the power of 1.05 ± 0.01 in red and 0.94 ± 0.02 in
blue. Free flight means exactly 1. Both differ from it by more than their errors, in opposite
directions. Probably that is because the bright and dark patches change while the cloud grows, so
no picture is an exact enlargement of another. Within 6% the debris fly freely. Half of their
light lies within 1,950 km/s of the centre, measured across the sky along the longer side of the
cloud.

The hole in the middle and the ragged, keyhole-like shape show up on every picture that is sharp
enough. The star did not burst as a round ball.

### 10. What makes the debris shine?

![Brightness of the debris in red and blue light, with the radioactive glow and the X-ray recipe, and the west-to-east ratio of debris and X-rays](figures/fig10_heating.png)

In the first years radioactive atoms made the debris glow. By the mid-1990s mainly titanium-44
was left. Its glow can only fade. Until 2001 it did. Then the debris became
brighter again: 3.8 times in red and 2.5 times in blue. Since day 10,700 their brightness
has hardly changed. So something else must heat them, and the radioactive glow supplies at
most 21% of today's red and 34% of today's blue light.

In 2011 Larsson and colleagues named the suspect: the X-rays of the ring, shining on the debris
from outside. Two tests:

- **How much light?** Their recipe says how much of the X-rays the growing debris catch. Fixed on
  the years up to 2009, it predicts 1.9 times too much red and 2.1 times too much blue light for
  today. So the debris profit less from the X-rays than they used to. One possible reason: the X-rays
  now come from further out, and more of them miss the debris.
- **Which side?** In the 1990s the debris were brighter in the east. Now they are 1.29 times
  brighter in the west. The X-ray ring has switched sides, too: its west was 0.63 times as bright as
  its east around 2001, and 1.33 times since 2023. That is what one expects if one heats the other.
  It is no proof. The debris had begun to even out before the X-rays grew strong.

### 11. The neutron star

![Webb's maps of argon light near the centre, the argon lines, the seven measured positions and the kick](figures/fig11_webb.png)

The neutrinos of 1987 (project C7) said that a neutron star was born. Nobody has seen it
directly. But in 2022 Webb found argon glowing in one small spot near the centre. We
measured the published spot again, in seven data sets from 2022 to 2025.

- **It is a point,** as far as Webb can tell. Its light in one line of argon alone is 7% of
  the Sun's whole output.
- **It comes towards us** at 265 ± 5 km/s. The two argon lines agree.
- **It is not in the centre.** It has moved to the southeast, at 343 ± 81 km/s across the sky if it
  started in the middle of the ring.

Together that is 433 ± 64 km/s. Larsson and colleagues found 510 ± 55 in 2025, so we agree within
the errors. Most of our error comes from placing Webb's pictures on Hubble's: seven tries scatter by
54–90 km/s.

Argon loses five electrons only near a strong source of hard ultraviolet light or X-rays, or in a
fast shock. The discoverers favour the hot surface of the young neutron star, or a nebula driven by
its spin. We have not tested that ourselves.

**A kick** is what theory expects. The explosion is lopsided, and the star recoils. Many pulsars
fly through the Milky Way at such speeds.

### 12. The ring as a clock and as a ruler

![The light echo of the ring in three ultraviolet lines, the ring's size in four lines, and the resulting distances](figures/fig12_distance.png)

The flash ran outward and reached every part of the ring at the same moment. But the ring is
tilted. Light from its near side has a shorter way to us, light from its far side a longer
one. So we saw the ring light up from one side to the other, over most of a year. The IUE satellite
recorded this in ultraviolet lines, and we measured 122 of its spectra.

- **The clock:** the first and the last day together give the ring's true radius in light-days.
- **The ruler:** Hubble shows how large the ring looks. True size over apparent size is the
  distance.

| If the gas … | radius of the ring | distance |
|---|---|---|
| shines as soon as the flash hits it | 243 light-days | 49.9 ± 1.2 kpc |
| may take its time (best fit: 42 days) | 217 light-days | 44.7 ± 1.5 kpc |

**One light curve, two distances.** A large ring that shines at once and a small ring that
brightens slowly look almost the same. That is the dispute of the 1990s: Panagia's team found
51.4 ± 1.2 kpc, Gould and Uza less than 47.

**The better fit is the wrong one.** Our light curves prefer the slow gas. The other fit also
wants a ring tilted by 39° instead of the 43° that our pictures show. But double stars that
eclipse each other put the Cloud at 49.59 ± 0.55 kpc, and the Cepheids of our project B4 at 50.0 ±
1.5. (The supernova may stand a few hundred parsecs in front of the Cloud's middle. That is less
than the errors.) If we start from the double stars and turn the question round, the gas needed 25
days, and less than 41 at 95% confidence. Our model is one thin ring with one delay and one fading
time. Probably that is too simple, and a wrong distance makes up for it. Good to remember when a
fit looks convincing.

**The ruler has a mark for each colour.** In hydrogen and nitrogen light the ring measures 829–851
mas from its centre, in oxygen light 882 mas. Probably the thin gas on its outer side glows
longest in oxygen. Panagia used 808 mas. We find no line that small. With our 842 mas, the same
clock would have given 49.5 kpc, right on the double stars.

**A new way?** The debris in section 8 give a distance as well. If the glowing gas is equally far
from the explosion in all directions, only one distance makes depth and width fit together.
We get 47.4 kpc, with a scatter of 3.5 between the lines. That is no better than what we knew, but
it agrees.

## How it works

1. `fetch_data.py` downloads the exposures, spectra and catalogues. From large files it asks only
   for the parts we need. `exposures.csv` lists the 441 Hubble exposures.
2. `align.py` finds the stars on each exposure and fits it to Gaia. `cosmics.py` and `combine.py`
   reject cosmic rays and stack the exposures on one grid (0.02″ per pixel). `mosaics.py` does it
   for all 113 pictures.
3. `photometry.py` adds up the light of the ring, the debris and the centre. `scattered.py`
   computes how much of the ring's light the telescope smears into the middle. `lightcurves.py`
   joins the cameras.
4. `necklace.py` unrolls the ring. `beads.py`, `expansion.py`, `outside.py` and `southwest.py`
   measure on the unrolled maps.
5. `debris.py` stretches pictures of the debris onto each other, `xray.py` measures Chandra's
   spectra and pictures.
6. `webb.py` measures the central spot, `arrival.py` the knots in the southwest.
7. `uvlines.py` measures the ultraviolet lines, `ringsize.py` the ring on the early Hubble
   pictures, `distance.py` puts both together.

## Checks

- **Brightness** against Rosu et al. (2024) on twelve visits (section 2). The debris agree as
  well, to 1% in red and 3% in blue, before the ring's scattered light is taken away.
- **From scratch:** we ran the whole chain again from the raw exposures. All results came out
  the same, to better than 0.1%.
- **Known answers:** `test_physics.py` makes up stars, rings, spots, echoes, spectra and X-ray
  pictures and checks that our programs find what was put in. It also moves the pointing of a
  real exposure by 1.8″ and checks that it is found again.
- **The numbers in this text** are compared with `results.json` by the same script.

## Caveats and changes to the plan

- **The debris' brightness hangs on the ring's.** Hubble's optics smear the bright ring into the
  middle. We find that 24% of the red light at the place of the debris in 2025 is the ring's.
  On their twelve visits Rosu and colleagues take away 12–14%, we 15–19%. So our debris end up
  3–7% fainter than theirs in red.
- **Our X-ray fluxes** differ from the published ones by a factor of 1.26 in soft and 0.83 in
  hard X-rays, because our bands and method differ. We scale our four new points accordingly.
- **The central spot is brighter in the literature.** We count only light that comes from an
  unresolved point and get 12–35% less than Larsson et al. (2025), who add up a wider area.
  We looked for a sulphur line at 10.5 µm as well, but cannot see it in the spot.
- **The kick** holds only if the glowing gas moves with the neutron star and if the star started
  in the centre of the ring.
- **"Red" and "blue" are mixtures.** The red filter collects hydrogen, nitrogen and oxygen lines,
  the oxygen filter some light between the lines as well.
- **Some visits have only two exposures.** There a few cosmic rays may be left.
- **Changes to the atlas's plan.** The plan expected to join the cameras by comparing them
  directly; there is no overlap, so the light curve and the ageing of stars do it. For
  X-rays we use Chandra's spectra instead of its pictures, which suffer when two photons arrive at
  once. The newest Webb data (autumn 2025) and the southwest knots were not in the plan at all.
- **Hubble's latest pictures** from August and September 2026 are still closed to the public.

## Data and credits

- **Hubble:** WFPC2, ACS and WFC3 pictures 1994–2025, mostly from the yearly monitoring led by
  Kirshner, Fransson and Larsson, and FOC pictures 1990–1994. From the
  [Mikulski Archive for Space Telescopes](https://archive.stsci.edu/) (MAST), operated by STScI for
  NASA. Images: NASA, ESA, STScI.
- **Webb:** NIRSpec and MIRI, programs 1232, 2763, 3131 and 7806 (MAST). NASA, ESA, CSA, STScI.
- **Chandra:** ACIS and its gratings 1999–2026, from the
  [Chandra Data Archive](https://cxc.cfa.harvard.edu/cda/).
- **IUE:** ultraviolet spectra 1987–1994 (MAST). NASA, ESA, SERC.
- **Very Large Telescope:** UVES (0100.D-0705 and 114.2709) and MUSE (110.25AR), from the
  [ESO Science Archive](https://archive.eso.org/). Based on data obtained from the ESO Science
  Archive Facility.
- **Gaia DR4** (ESA/Gaia/DPAC). **Filter curves** from the SVO Filter Profile Service. **Star
  images** from the [library of Jay Anderson](https://www.stsci.edu/~jayander/) at STScI.
- Panagia et al. 1991, Panagia 1999 and [2003](https://arxiv.org/abs/astro-ph/0309416),
  [Gould & Uza 1998](https://arxiv.org/abs/astro-ph/9705051) and
  [Sonneborn et al. 1997](https://arxiv.org/abs/astro-ph/9610021): the ring's echo.
- [Pietrzyński et al. 2019](https://arxiv.org/abs/1903.08096): the distance from double stars.
- [Larsson et al. 2011](https://arxiv.org/abs/1106.2300): X-rays heat the debris.
  [Fransson et al. 2015](https://arxiv.org/abs/1505.06669): the ring begins to fade.
  [Larsson et al. 2019](https://arxiv.org/abs/1910.09582): growth of the ring, lights outside.
- [Rosu et al. 2024](https://arxiv.org/abs/2403.14361): twelve years of brightness.
  [Tegkelidis et al. 2024](https://arxiv.org/abs/2410.00625): the hot spots.
  [Ravi et al. 2024](https://arxiv.org/abs/2403.07990): X-rays.
- [Fransson et al. 2024](https://arxiv.org/abs/2403.04386) and
  [Larsson et al. 2025](https://arxiv.org/abs/2508.03395): the neutron star's work.
- [Larsson et al. 2023](https://arxiv.org/abs/2302.03576),
  [Jones et al. 2023](https://arxiv.org/abs/2307.06692) and
  [Kavanagh et al. 2026](https://arxiv.org/abs/2604.09211): the debris reach the ring.

## Running it

```bash
cd astrophysics
source .venv/bin/activate
cd 87-supernova-1987a
python fetch_data.py      # 2.9 GB; resumes when interrupted
python run.py             # pictures, measurements, figures, film, page
python test_physics.py
```

Beyond the atlas's shared environment this needs `pip install drizzle emcee`, and ffmpeg for the
film. Later runs reuse the stored results; `python run.py --refresh` computes everything anew.
After the download everything works offline.

## Files

| File | What it does |
|---|---|
| `fetch_data.py`, `remote.py`, `*.csv` | download; lists of exposures, spectra and observations |
| `config.py`, `grid.py`, `literature.py` | constants, the common grid, published values |
| `exposures.py`, `gaia.py`, `stars.py`, `epsf.py`, `align.py`, `cosmics.py`, `combine.py`, `mosaics.py` | from exposures to aligned, clean pictures |
| `photometry.py`, `scattered.py`, `lightcurves.py` | brightness, scattered light, joining the cameras |
| `necklace.py`, `beads.py`, `expansion.py`, `outside.py`, `southwest.py` | the ring and its surroundings |
| `debris.py`, `xray.py` | the debris; X-rays |
| `webb.py`, `arrival.py` | the central spot; the knots in the southwest |
| `lighttravel.py`, `uvlines.py`, `foc.py`, `ringfit.py`, `ringsize.py`, `distance.py` | the light echo, the ring's size, the distance |
| `figures.py`, `pictures.py`, `plotstyle.py`, `movie.py`, `explorer.py`, `explorer_template.html` | figures, film, the interactive page |
| `run.py`, `results.json`, `test_physics.py` | runs it all; every number quoted here; the tests |

*Everything here, code, figures and text, was produced by AI (Claude) at the direction of a
hobbyist; the numbers are compared with published work throughout but have not been
reviewed by a professional astronomer.*
