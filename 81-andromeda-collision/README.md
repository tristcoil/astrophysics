# J7 — Andromeda is coming — or is it? (a labelled simulation)

**The Andromeda galaxy, M31, is falling towards the Milky Way at about 110 km/s. Will the two
galaxies merge? In 2025 Sawala et al. (Nature Astronomy) put the odds at about 50% within the
next 10 billion years, where it had long been called a certainty. Can we reproduce those
odds from the measured motions, and what do the newest measurements say?**

Everything below is a **simulation**: the starting points are measured, the physics is a
model. The project:

- **Re-implements Sawala et al.'s model** from their public notebook and replays their 20
  stored runs. That is 145,000 simulated futures, and the Milky Way–M31 outcome agrees in
  every one of them.
- **Quotes its sources.** Every measured value is stored with the sentence of the paper it
  comes from, and the code checks all 104 quoted passages against the papers' own text.
- **Runs the timing argument first** (Kahn & Woltjer 1959): how heavy must the pair be to
  have turned round since the Big Bang? It uses the age of the Universe from D3.
- **Runs the Monte Carlo** with 10,000–50,000 futures per case. It varies:
  - which galaxies take part (with or without M33 and the LMC);
  - which measurement of M31's proper motion is used (HST 2012 to Gaia DR4 2026);
  - the modelled physics (13 changes, one at a time).
- **Checks the newer work:** Wu et al. 2026 (Gaia DR3) and Wu, Huang & Zhang 2026 (Gaia
  DR4, which came out on 2 December 2026).
- **Shows it** in eight figures, a movie of 100 futures, and an interactive page that runs
  the same model in your browser. The page's engine gives the same result as the Python
  code, realisation by realisation.

**The answers:**

- **Sawala et al.'s odds reproduce exactly. Their "10 billion years" is 9.78.**
  - **Their big run.** In their 50,000-future run 52.40% of the futures merge. We get the
    same 26,202 mergers.
  - **The paper's percentages** come from 2,500-future runs, and we reproduce those exactly
    too: 44% for the Milky Way and M31 alone, 63% with M33, 37% with the LMC, 54% with both.
  - **The time unit.** Their code counts time in kpc/(km/s) = 0.978 Gyr, so its "10 Gyr" is
    9.78 Gyr. Over a true 10 Gyr the odds are 53.5%. A coin toss, as they said.
- **With Gaia DR4 the coin lands: about 95%.**
  - **The new motion.** Gaia DR4's proper motion of M31 (Wu, Huang & Zhang 2026: μα\* =
    36.6 ± 2.2, μδ = −24.9 ± 2.3 μas/yr) leaves M31 only about 17 km/s of sideways motion
    (16–84%: 10–25). The Gaia EDR3 value that Sawala et al. used leaves about 76. M31 is
    falling almost straight at us.
  - **Wu et al.'s own inputs.** Their DR4 inputs give **94.3%**, the paper's 9,431 of
    10,000. Their DR3 inputs give **90.1%**, as their paper says.
  - **Our inputs** are theirs plus the 1.3% Cepheid distance to M33. They give **95.3%**
    within 10 Gyr, with the merger a median **4.9 Gyr** from now (16–84%: 4.4–6.6 Gyr).
  - **The first close passage** comes a median 4.8 Gyr from now, and 72% of the mergers
    happen right there.
- **The forecast has followed the proper motion.** Change only M31's proper motion, keep
  everything else as Sawala et al. had it, and the 10-Gyr odds go:

  | Proper motion of M31 | Merger within 10 Gyr |
  |---|---|
  | HST (2012) | 60% |
  | HST + satellite kinematics (2012) | 81% |
  | Gaia DR2 (2019) | 10% |
  | Gaia DR2 + HST (2019) | 48% |
  | Gaia EDR3 (2021) | 54% |
  | Gaia DR3 (2024) | 15% |
  | Gaia DR3, 5-parameter stars (2025) | 88% |
  | Gaia DR4 (2026) | 85% |

  Each of these is a drift of a few tens of micro-arcseconds a year. One hair's width
  (0.1 mm) seen from 800 km is 26 μas.
- **M31's target is not the Milky Way itself** but the centre of mass of the Milky Way and the
  Large Magellanic Cloud. That rule predicts the best-aimed proper motion to 0.2 μas/yr. It
  also explains why the LMC lowers the odds with the EDR3 and DR4 motions but raises them with
  the 2025 DR3 value.
- **The timing argument says the pair is heavier than the merger model assumes.**
  - **Today's timing mass.** A head-on orbit that starts at the Big Bang and reaches today's
    separation and speed needs **4.36 × 10¹²** M☉ (16–84%: 4.24–4.49).
  - **Corrections.** M31's sideways motion makes that 4.42, and dark energy makes it 4.93.
    Measuring from the centre of mass of the Milky Way and the LMC makes it 3.06.
  - **The merger model's haloes** add up to only 2.30 ± 0.45 × 10¹² M☉.
  - **The classics reproduce:** Kahn & Woltjer 1959 (≥ 1.8 × 10¹²), Li & White 2008 (5.32),
    van der Marel et al. 2012 (4.23) and Partridge et al. 2013's effect of dark energy
    (+12–13%).
- **Now the model decides, not the measurement.**
  - **Sawala et al.'s inputs.** The largest single lever is M31's northward proper motion:
    20% of the futures merge in its lowest third, 81% in its highest.
  - **Gaia DR4.** The proper motion barely matters any more. What matters is the modelled
    physics:
    - without dynamical friction only 60% merge;
    - with a 10 kpc merger distance instead of 20, 72% merge;
    - the Milky Way halo's concentration moves the odds between 88% and 100%.
- **We found a flaw in the model's friction.**
  - **The flaw.** Sawala et al.'s Coulomb logarithm, ln(r/ε_sat), turns negative when two
    haloes come closer than ε_sat (a median 28.5 kpc here). Chandrasekhar's "friction" then
    pushes instead of brakes.
  - **The effect.** In 1.4% of the J7 futures, a pair that comes within ε_sat but not within
    the 20 kpc merger distance gains energy and flies apart again: 10 Gyr from now they are
    farther apart than today.
  - **Keeping ln Λ ≥ 0** raises the odds from 95.3% to **98.0%** (and from 53.5% to 55.8%
    with Sawala et al.'s inputs).
  - **A second flaw** in their merger step (forces not recomputed) changes the odds by less
    than 0.1 points.
- **The "2%" in the news was about the next 5 billion years.** Durham University's press
  release and NASA's write-up both quoted about 2% for a collision within 4–5 billion years;
  the paper has no such number. With Sawala et al.'s inputs we get 1.5% within 5 Gyr.

**Interactive:**
[figures/andromeda_explorer.html](figures/andromeda_explorer.html)
lets you pick M31's proper motion on the map, the masses and the satellites. It then runs
100, 250 or 500 futures in the browser.
**Movie:** [figures/andromeda_futures.mp4](figures/andromeda_futures.mp4) shows 100 futures
with J7's inputs (19 s).

## Results

### 1. The timing argument: how heavy is the pair?

![timing argument](figures/fig1_timing_argument.png)

The Milky Way and M31 are approaching each other, although the Universe expands. If they flew
apart with the Big Bang, gravity must since have stopped them and turned them round. A
two-body Kepler orbit that starts at zero separation 13.83 Gyr ago (D3's age) has to arrive
today at the measured separation and speed. That fixes the total mass.

- **Today.** The pair is 765 kpc apart and approaching at 114.8 km/s, so a head-on orbit
  needs **4.36 × 10¹²** M☉ (16–84%: 4.24–4.49, over the measured distance, velocities and
  age).
  - **The orbit.** It reached its widest, 1,046 kpc, 8.5 Gyr after the Big Bang. Point
    masses on it would meet 3.1 Gyr from now.
  - **Corrections.**
    - Gaia DR4's 17 km/s of sideways motion makes it 4.42.
    - Dark energy's push makes it 4.93, ×1.13. Partridge, Lahav & Hoffman (2013) found
      +12–13%, and their two cases come out exactly: 5.30 → 5.95 and 4.17 → 4.73.
    - Measuring the orbit from the centre of mass of the Milky Way and the LMC makes it
      **3.06** (2.63–3.45). The Milky Way swings around that centre of mass, and at present
      32 km/s of the approach speed is this swing. Peñarrubia et al. (2016) found 2.64.
- **The classics come out exactly:**
  - Kahn & Woltjer (1959): their equations give M\* ≥ **1.816 × 10¹²** M☉, against their
    "M\* > 1.8 × 10¹²". They used the numbers of the day: 600 kpc apart, approaching at
    125 km/s, a period under 15 Gyr.
  - Li & White (2008): **5.32 × 10¹²** with the apocentre at 1,103 kpc. They had 5.32 and
    1,103.
  - van der Marel et al. (2012a): **4.23** (radial) and 4.27 (17 km/s sideways). They had
    the same.
- **The model's haloes are lighter.** Sawala et al.'s haloes for the Milky Way and M31 sum
  to **2.30 ± 0.45 × 10¹²** M☉. That is half the timing mass.
  - **The LMC** removes about two thirds of the gap.
  - **Sawala et al. (2023)** found 3.2 (+1.2/−0.9) × 10¹² from look-alike pairs in the very
    large Uchuu simulation, "significantly below the timing argument prediction".

A lighter pair falls together more slowly. That is one reason the simulated pairs reach their
first close passage later (a median 4.8 Gyr from now) than the point masses' 3.1 Gyr.

### 2. The map: which proper motions lead to a merger?

![proper-motion map](figures/fig2_proper_motion_map.png)

For each input set the map shows 120,000 futures. In each one, M31's proper motion is drawn
uniformly over the plotted square and every other input from its measured uncertainty. Each
5 × 5 μas/yr pixel holds 159–257 futures.

- **Where mergers happen.** The merging proper motions fill a disc near the "+". At the "+",
  (39, −21) μas/yr, M31 would have no sideways motion relative to the Milky Way. What we would
  see there is almost entirely the Sun's own motion in reverse.
- **The LMC moves the target.** With only the Milky Way and M31 in the model, the disc is
  centred on the "+". With the LMC it is centred on (44, −16) μas/yr. There M31 heads straight
  for the centre of mass of the Milky Way and the LMC, around which the Milky Way is swinging
  (section 1).
- **M33 widens the disc.**
  - **Sawala et al.'s inputs:** by 61% in area. M33 falls into M31 in most futures, so the two
    act as one body, and M31's own drift counts only for its 81% of their mass. That alone
    widens the disc by 51%.
  - **J7's inputs:** by 25%. Here M33 often stays free.
- **The measurements.** The ellipses are the 1σ measurements since 2012. Gaia DR4's, the
  small blue ring, sits right next to the "+".
- **Panel b** uses J7's other inputs. There the disc is 13% smaller, and M33's newer proper
  motion brings its centre back to about 3 μas/yr from the "+" (9 in panel a).

### 3. Each new measurement, and what it predicts

![measurement ladder](figures/fig3_measurement_ladder.png)

Top: one M31 proper motion at a time, everything else as Sawala et al. had it (the table in
the answers above). The forecast swings from 10% to 88% between measurements.

- **Two values give low odds, for different reasons.**
  - **Gaia DR2.** Its motion (65 ± 24, −57 ± 22 μas/yr) points away from head-on, so only 10%
    merge.
  - **Gaia DR3 (2024).** Rusterucci et al.'s value sits near EDR3's but has errors of ±52
    and ±37 μas/yr. Its futures spread over many sideways speeds and most of them miss: 15%
    merge.
- **The 2025 and 2026 values agree.** Wu et al. (2025) measured DR3 again using only stars
  with 5-parameter solutions. That gives 88%, and DR4 gives 85%.
  - **Why DR4 is not higher.** Its motion is the closer of the two to head-on, but the LMC
    moves the merging disc towards the DR3 value. With the Milky Way and M31 alone, DR4 gives
    92% and DR3 81%.

Bottom: complete input sets.

| Input set | Merger within 10 Gyr | In Sawala et al.'s units | Published |
|---|---|---|---|
| Sawala et al. | 53.5% | 52.4% | "close to 50%" (their stored run: 52.4%) |
| Wu et al. 2026, DR3 | 90.6% | 90.1% | 90.1% |
| Wu et al. 2026, DR4 | 94.5% | 94.3% | 94.3% |
| J7 | 95.3% | 95.1% | — |

### 4. A hundred futures, distance against time

![distance against time](figures/fig4_distance_vs_time.png)

Each line is one simulated future; a line that ends is a merger.

- **Top row, Sawala et al.'s inputs.**
  - **The first close passage** comes a median 6.3 Gyr from now, and half of them miss by
    50–400 kpc.
  - **Only a quarter of the mergers** happen at that first passage. In most, the pair swings
    out again and friction brings it back for a merger 6–9 Gyr from now.
- **Bottom row, J7's inputs.** The first passage, a median 4.8 Gyr from now, is so close that
  most pairs merge on the spot (72% of the mergers).
- **The fly-aways.** A few bottom-row lines climb back towards 1,000 kpc after a close
  passage. The friction formula flung those futures apart (section 9).

### 5. The odds over time, and the satellites

![probability against time](figures/fig5_probability_vs_time.png)

**a.** The fraction merged by each time. With Sawala et al.'s inputs only 1.5% of the
futures have merged within 5 Gyr; with J7's, half (49.9%) have.

**b.** Which galaxies take part (true 10 Gyr, 10,000 or 50,000 futures each):

| Galaxies | Sawala et al.'s inputs | J7 inputs |
|---|---|---|
| Milky Way and M31 only | 44.4% | 93.5% |
| with M33 | 63.4% | 92.4% |
| with the LMC | 36.5% | 88.7% |
| with M33 and the LMC | 53.5% | 95.3% |

With Sawala et al.'s inputs:

- **The LMC lowers the odds.**
  - **It merges first.** It merges with the Milky Way in 99.8% of the futures, a median
    1.25 Gyr from now (the paper: 1.3 Gyr in its units).
  - **How it lowers them.** Before that, its pull gives the Milky Way extra sideways motion,
    partly out of the Milky Way–M31 orbital plane. Sawala et al. and Wu et al. explain it
    this way. In terms of section 2, it moves the target away from M31's course.
  - **It can also raise them.** Wu et al. (2026) found this with their DR3 proper motion, and
    so do we (81% → 88%). There the moved target lies closer to M31's course.
- **M33 raises the odds.**
  - **How.** It lowers M31's sideways motion relative to the Milky Way (Sawala et al.): the two
    become one body, and M31's drift is shared out over both masses (section 2).
  - **Its fate.** It falls into M31 in 85% of the futures, a median 3.2 Gyr from now (the
    paper: ~86% and 3.3 Gyr in its units).

With Gaia DR4 the satellites matter less: the odds are 89–95% whichever galaxies take part.
M33's new proper motion (Gaia DR4 + VLBA: 54.4, 10.2 μas/yr) often leaves it free. M33's fate
in the J7 futures:

| M33's fate | Share of futures |
|---|---|
| falls into M31 first | 17% |
| joins the merged pair later | 29% |
| falls into the Milky Way | 5% |
| still free after 10 Gyr | 49% |

**A catch in the published M33 numbers.** Sawala et al.'s code, which Wu et al. (2026) ran too,
logs an "M33–M31 merger" when M33 disappears, whichever galaxy swallowed it. Counted that way
we get Wu et al.'s number: in 21% of the futures M33 merges before the two big galaxies do. But
6 of those 21 points are futures where it fell into the Milky Way, not M31. With Sawala et
al.'s inputs that is 1 point of their 86%.

### 6. How much the answer depends on the model

![physics variants](figures/fig6_physics_variants.png)

One change at a time, 10,000 futures each, all four galaxies:

| Change | Sawala et al. inputs | J7 inputs |
|---|---|---|
| none (true 10 Gyr) | 53.5% | 95.3% |
| half the time step | 53.6% | 95.2% |
| no dynamical friction | 3.5% | 60.2% |
| friction × 0.5 | 14.0% | 82.1% |
| friction × 2 | 64.0% | 96.9% |
| friction on the lighter galaxy only (no recoil on the heavier) | 54.1% | 95.9% |
| no anti-friction (ln Λ ≥ 0) | 55.8% | 98.0% |
| extended (NFW) gravity instead of softened points | 50.4% | 91.4% |
| with the cosmological constant | 52.9% | 95.5% |
| merger distance 10 kpc | 46.5% | 71.7% |
| merger distance 30 kpc | 56.9% | 99.4% |
| softening 10 kpc | 54.7% | 97.3% |
| softening 30 kpc | 52.3% | 93.2% |
| forces recomputed after each merger | 53.6% | 95.2% |

- **Friction decides most.** Without it almost nothing merges with Sawala et al.'s inputs.
  Halving it cuts their odds from 54% to 14%.
- **With Gaia DR4 the merger distance comes next.** Most mergers happen at the first close
  passage, so whether "within 20 kpc" or "within 10 kpc" counts as a merger moves the odds
  by 24 points. With Sawala et al.'s inputs it moves them by 7, and they call their results
  "not sensitive" to the choice.
- **Numerics and dark energy hardly matter.**
  - The time step and the cosmological constant change the odds by less than 1 point.
  - The softening (10 or 30 kpc instead of 20) changes them by 1–2 points.
  - Extended NFW gravity lowers them by 3–4 points.

### 7. What decides the outcome

![what decides](figures/fig7_what_decides.png)

For each input, the merger chance among the third of the 50,000 futures with that input's
lowest values and among the third with its highest.

- **Sawala et al.'s inputs.** M31's northward proper motion dominates (20% → 81%). M33's
  northward motion and the two big masses follow (39–66%).
- **J7's inputs.** The proper motions no longer matter much. The Milky Way halo's
  concentration leads (88% → 99.9%), then the masses.
- **About half of the concentration's effect is the friction formula.**
  - **Why.** The concentration sets the halo's scale radius, and with it ε_sat, the distance
    inside which the model's friction weakens and then reverses.
  - **The numbers.** The lowest-concentration third has ε_sat ≈ 43 kpc, the highest 25 kpc.
    With ln Λ ≥ 0 the spread shrinks to 94% → 99.9%.

### 8. The orbits

![orbits](figures/fig8_orbits.png)

100 futures with J7's inputs, each drawn in its own Milky Way–M31 orbital plane at the start
and centred on the centre of mass.

- **Mergers.** At a merger the lighter galaxy's track ends, and the heavier one carries on
  as the remnant.
- **Two views.** Until the first close passage the tracks stray up to about 140 kpc sideways
  (most stay within 60) and up to about 110 kpc out of the starting plane (most within 45).
  The two are alike because M31 starts with so little sideways motion: the LMC and M33 bend
  the paths about as much.
- **Tracks that leave the frame** are the fly-aways of section 9.

### 9. A flaw in the friction: when "friction" pushes

Chandrasekhar's formula slows a galaxy moving through another galaxy's dark matter. It is
proportional to the "Coulomb logarithm" ln Λ. Sawala et al. use ln Λ = ln(r/ε_sat):

- **ε_sat** comes from Jethwa et al. (2016): 2.2 r_s − 14 kpc, or 0.45 r_s for small haloes,
  where r_s is the lighter halo's scale radius.
- **The problem.** When the two centres are closer than ε_sat, the logarithm is negative and
  the formula accelerates the galaxy instead.
- **Nothing in the code prevents this.** The code clips only the distance, at 10 kpc. So the
  logarithm can fall to ln(10 kpc/ε_sat): about −1 for the median ε_sat of 28.5 kpc.

**A clean test.** Take two galaxies of 1.1 and 1.4 × 10¹² M☉, the lighter with a
low-concentration halo (c = 7, so ε_sat = 54.5 kpc). Start them 770 kpc apart, approaching
at 110 km/s with 25 km/s sideways.

- **With the model's ln Λ.** They pass 22.1 kpc apart, just outside the merger distance.
  Their orbital energy goes from −7,597 to **+5,475** (km/s)² per unit reduced mass: a bound
  pair becomes unbound. After 8.8 Gyr they are 1,165 kpc apart.
- **With ln Λ ≥ 0.** The same pass takes energy away (to −21,051).
- **Without friction** the energy is conserved to 4 × 10⁻⁹.

All three are in `test_physics.py`.

**In the Monte Carlo.**

- **Fly-aways.** Of the 50,000 J7 futures, 705 (1.4%) end with the Milky Way and M31
  farther apart than today, and 699 of those passed within ε_sat first. With ln Λ ≥ 0 only
  1 in 10,000 does.
- **The odds.** Keeping ln Λ ≥ 0 raises them from 95.3% to 98.0% (J7) and from 53.5% to
  55.8% (Sawala et al.).
- **Why the gap.** With Sawala et al.'s inputs the first passages are wider (median 74 kpc,
  against 20 kpc for J7), so the flaw matters less.

Chandrasekhar's formula assumes ln Λ is large. At a few tens of kpc between two haloes of
similar mass it is not, and the model's friction is least reliable exactly where the merger
is decided.

**A second, smaller flaw.** After a merger the code does not recompute the forces.

- **What goes wrong.** The next half-step uses forces from before the merger. They no longer
  cancel in pairs, so the merged system's momentum jumps.
- **How much.** In the test the jump is 0.03 of M × 100 km/s. Recomputing the forces
  (`refresh`) changes the odds by less than 0.1 points.

### 10. The movie

[figures/andromeda_futures.mp4](figures/andromeda_futures.mp4): 19 s, 960 × 540, 0.6 MB.

- **What it shows.** 100 futures with J7's inputs over a true 10 Gyr, each in its own
  orbital plane. The Milky Way is blue, M31 orange, M33 and the LMC green, merged pairs black.
- **The curve beside it** adds up all 50,000 futures; the dashed curve is the same with
  Sawala et al.'s inputs.
- **These 100 are unlucky.** They are simply the first 100 of the 50,000, and 88 of them
  merge, against 95% overall. Only 3 of the 500 blocks of 100 do as badly; we did not pick a
  nicer block.

### 11. The interactive page

[figures/andromeda_explorer.html](figures/andromeda_explorer.html) is one self-contained file
(65 kB) that works offline.

- **The map.** Pick M31's proper motion by clicking the map, or choose a published
  measurement.
- **Other controls.** Choose Sawala et al.'s or the newest values for everything else, set
  the two masses, and switch M33 and the LMC on or off.
- **The run.** The page runs 100, 250 or 500 futures of the same model in a background
  thread. It shows them as orbits, as merger odds over time, and as a readout of the chance,
  the median merger time and M31's sideways speed.
- **Below.** The page also shows the "what decides it" and "how much the model matters"
  panels, and the timing argument.

`explorer.py` runs the page's JavaScript engine under Node on the same 240 drawn J7 futures
as the Python code:

- the initial conditions agree to 4.7 × 10⁻¹⁶;
- every future merges, or doesn't, at the same time step;
- the central-value orbits merge at the notebook's steps (7306 and 8236).

## Background, in brief

**Proper motion.** The drift of an object across the sky, in angle per year. M31 is about
760 kpc away, so a sideways speed of 100 km/s moves it by only 28 micro-arcseconds (μas) a
year. That is about the width of a human hair seen from 800 km.

- **The directions.** μα\* is the drift towards the east (the change in right ascension
  times cos δ), μδ the drift towards the north.
- **Our own motion.** Part of what we see is the Sun's motion: it orbits the Galaxy at about
  246 km/s, which alone gives M31 an apparent drift of (39, −21) μas/yr. Only what is left is
  M31's own sideways (tangential) velocity.
- **Gaia** measures it from M31's brightest stars, averaging over a thousand or more of them:
  1,084 in DR2 (van der Marel et al. 2019), 1,713 in DR4 (Wu, Huang & Zhang 2026). A longer
  time baseline shrinks the errors: DR2 (2018) had 22 months of data, EDR3 and DR3 (2020 and
  2022) the same 34 months, DR4 (2026) 66.

**The timing argument.** Kahn & Woltjer (1959) noticed that M31 approaches us although the
Universe expands.

- **The idea.** If the two galaxies were born close together and flew apart with the Big
  Bang, gravity must since have stopped and reversed them.
- **Their numbers.** They had the two 600 kpc apart and approaching at 125 km/s. They put
  the masses of M31 and the Galaxy with their companions at "about 4 × 10¹¹ and 1 × 10¹¹
  solar masses". The orbit needed at least 1.8 × 10¹² M☉.
- **Their conclusion.** There "must be at least 1.5 × 10¹² solar masses of
  inter[galactic matter]", which they took to be hot gas. It is now read as one of the
  earliest signs of dark matter.

**Dark-matter haloes (NFW).** Each galaxy sits in a halo whose density falls as
ρ ∝ 1/[(r/r_s)(1 + r/r_s)²] (Navarro, Frenk & White).

- **Mass.** M200 is the mass inside the radius r200 where the mean density is 200 times the
  critical density: 211 kpc for 10¹² M☉.
- **Concentration.** c = r200/r_s says how centrally packed the halo is.

**Dynamical friction.** A halo moving through another one gathers a wake of dark matter
behind it, whose gravity slows it down (Chandrasekhar 1943). This turns a fly-by into a
merger: each passage drains orbital energy until the two haloes settle into one.

- **What the formula needs:** the host's density and velocity dispersion, and a "Coulomb
  logarithm" known only to within a factor of a few.
- **So** friction is the least certain physics in the model, and section 9 shows it can even
  change sign.

**What counts as a merger.** Following Sawala et al. (2025), two galaxies merge when their
centres come within 20 kpc. After that they move as one body with the combined mass. Real
galaxies need longer to settle into one: Sawala et al. call their merger time "a lower limit".

## Method

1. **Inputs.** Sawala et al. sample 26 inputs: masses, halo concentrations, distance moduli,
   line-of-sight velocities and proper motions of the Milky Way, M31, M33, the LMC and the
   SMC. The SMC's six are drawn but used only in one of their checks.
   - **Sources.** `inputs.py` takes each measured value from its paper and stores a
     verbatim quote of the paper's TeX source. `literature.py` checks all 104 quotes against
     the downloaded text.
   - **J7's set** is Wu, Huang & Zhang (2026)'s Gaia DR4 set:
     - M31 (36.57 ± 2.15, −24.93 ± 2.29) and M33 DR4 + VLBA (54.39 ± 2.36, 10.19 ±
       2.31) μas/yr;
     - c_M31 = 15 ± 2.5 from Wu et al. 2026;
     - plus M33's 1.3% Cepheid distance modulus, 24.622 ± 0.030 (Breuval et al. 2023);
     - plus McConnachie (2012)'s ±1.7 km/s on M33's velocity;
     - everything else as Sawala et al.
2. **Sampling.** We draw as Sawala et al. do. For the k-th input (k = 0 to 25), numpy's
   generator is seeded with k and draws every future's value at once, from a normal
   distribution truncated at ±2σ. Every input set therefore uses the same random numbers.
   Our draws equal the samples stored with their runs to 4 × 10⁻¹².
3. **Starting positions.**
   - **Positions** come from the CDS Sesame name resolver; distances from the distance moduli.
   - **The frame** is astropy's Galactocentric "v4.0": R₀ = 8.122 kpc, z☉ = 20.8 pc,
     v☉ = (12.9, 245.6, 7.78) km/s. `coords.py` matches astropy to 5 × 10⁻¹³.
   - **The velocities** are shifted to the centre-of-mass frame.
4. **Haloes.** NFW M200c haloes, with r_s and V_max from colossus's Planck 2018 cosmology;
   `halos.py` matches colossus to 10⁻¹⁵.
5. **Orbits.** `orbits.py` is a numba kernel with Sawala et al.'s exact semantics. We wrote
   it from their notebook; we did not copy their code.
   - **Integrator.** Kick–drift–kick leapfrog, dt = 0.001 code units (0.98 Myr). Gravity of
     softened point masses (Plummer, ε = 20 kpc).
   - **Friction.** Chandrasekhar friction on the lighter galaxy of each pair. It uses the
     heavier halo's NFW density and the Zentner & Bullock (2003) velocity dispersion.
     - **Where.** It acts only inside r200, with floors of 10 kpc on r and 5 km/s on v.
     - **Recoil.** It is shared between the pair so that momentum is conserved.
   - **Mergers** happen within 20 kpc. The kernel walks the merger list exactly as their
     Python loop does while it edits the list. That loop decides who absorbs whom when three
     haloes meet in one step.
   - **Variants** switch on:
     - true time;
     - extended NFW gravity;
     - friction strength or form, and a ln Λ floor;
     - the cosmological constant's push;
     - other merger distances and softenings;
     - recomputed forces after a merger.
6. **Time.** "Sawala time" is their 10,000 steps (9.78 Gyr); "true time" is 10,228 steps
   (10.0 Gyr). Merger times in this README are in true Gyr unless marked.
7. **Monte Carlo.**
   - **The grid:** five input sets × four galaxy sets × both time conventions, 10,000
     futures each, or 50,000 for the four-galaxy runs of Sawala et al., Wu et al. DR4 and
     J7.
   - **Also:**
     - 13 changes to the physics, one at a time, and the unchanged model × 2 input sets;
     - an 8-step proper-motion ladder, its last two steps with every galaxy set;
     - two 120,000-future maps over M31's proper motion, and six of 60,000 with fewer galaxies;
     - a "thirds" sensitivity test over all inputs.
   - **Caching.** Each run is cached on disk, keyed by a hash of its inputs, physics and code
     version.
8. **Timing argument** (`timing.py`).
   - **The forms:**
     - a radial Kepler orbit;
     - an eccentric one with the measured sideways speed;
     - one with the cosmological constant (by quadrature);
     - one seen from the centre of mass of the Milky Way and the LMC.
   - **Uncertainties:** 4,000 draws of distance, velocities and age (D3: 13.825 ± 0.033 Gyr)
     per proper-motion measurement.
9. **Figures, movie, page.**
   - `figures.py` draws the figures and `movie.py` the movie (matplotlib + ffmpeg).
   - `explorer.py` builds the page. It fills `explorer_template.html` with the data and with
     `explorer_orbits.js`, the JavaScript port of the kernel.

## Validation

| Check | Ours | Reference |
|---|---|---|
| Sawala et al.'s 20 stored runs (145,000 futures) | MW–M31 outcome identical in every future; merger step identical in all but 12, which differ by at most 3 steps (3 Myr) | their stored results |
| the same for the LMC–MW and M33–M31 pairs (15 runs, 132,500 futures) | outcome identical in every future; step identical in all but 20, which differ by 1 step | their stored results |
| their 50,000-future fiducial run | 0.52404 | 0.52404 |
| their 2,500-future runs | 44/63/37/54% (EDR3), 40/56/34/48% (HST + DR2) | the paper |
| median merger time, fiducial run | 7.55 code units (7.38 Gyr) | 7.5505 printed by their notebook; "7.6 Gyr" in the paper |
| their notebook's central-value orbits | merger steps 7306, 7704, 6485, 6580, 8709, none, 8236, 8451 | the same, 8 of 8 |
| Wu et al. 2026 (DR3), their units | 9,010 of 10,000 merge, median 6.5 Gyr | 90.1%, 6.5 (+1.3/−1.5) Gyr |
| Wu, Huang & Zhang 2026 (DR4), their units | 9,431 of the first 10,000 merge, median 5.1 Gyr | 9,431 of 10,000, 5.1 (+1.8/−0.6) Gyr |
| M33 in Wu et al. 2026 (DR3), counted their way | 20.7% merge before the Milky Way and M31 do, 5.0% after, 74.4% never | 21%, 5%, 74% |
| LMC–Milky Way merger, median | 1.25 Gyr (1.28 in their units) | 1.3 Gyr (Sawala et al.) |
| M33 into M31 (Sawala et al. inputs) | 85% first (86.4% counted their way), 1% into the merged pair later; median 3.2 Gyr (3.3 in their units) | ~86%, 3.3 Gyr; 1–2% later |
| centre of the merging disc, Milky Way and M31 alone | (38.8, −21.5) μas/yr | (38.8, −21.4), the exact head-on point |
| the same with the LMC | (44.4, −15.9) μas/yr | (44.2, −16.0), head-on for the Milky Way–LMC centre of mass |
| the same with M33 and the LMC (Sawala et al. inputs) | (45.6, −15.1) μas/yr | (47.0, −14.6), the two pairs' centres of mass head-on |
| Kahn & Woltjer 1959 | 1.816 × 10¹² | > 1.8 × 10¹² |
| Li & White 2008 | 5.322 × 10¹², apocentre 1,103.3 kpc | 5.32 × 10¹², 1,103 kpc |
| van der Marel et al. 2012a | 4.226 / 4.274 × 10¹² | 4.23 / 4.27 × 10¹² |
| Partridge et al. 2013 | 5.298 → 5.950, 4.170 → 4.733 | 5.30 → 5.95, 4.17 → 4.73 |
| Galactocentric coordinates, solar reflex | to 4.5 × 10⁻¹³ kpc, 9 × 10⁻¹³ km/s | astropy |
| NFW haloes | to 1.3 × 10⁻¹⁵ | colossus |
| page engine vs Python, 240 futures | ICs to 4.7 × 10⁻¹⁶, same outcome and step in 100% | `orbits.py` |
| self-checks | 27 of 27 pass | `test_physics.py` |

The self-checks (`python test_physics.py`, a few seconds with the cache) compare against
independent answers:

- **Inputs.**
  - All 104 quoted passages appear in the papers' own text.
  - The check can fail: the same passage with one digit changed is not found.
- **Coordinates and haloes:**
  - against astropy's Galactocentric frame and solar reflex motion;
  - against colossus's NFW parameters;
  - V_max sits where its defining equation says.
- **The engine on problems with known answers:**
  - **Kepler.** A circular orbit keeps its radius to 5 × 10⁻⁸ and closes after one period.
  - **Energy.** A softened eccentric orbit keeps its energy to 8 × 10⁻⁹.
  - **Momentum.** Gravity plus the shared friction conserve it to 10⁻¹⁴.
  - **Momentum at mergers.** With forces recomputed after each merger, 125 mergers conserve
    it too. Without recomputing, Sawala et al.'s stale half-kick shows (0.03).
  - **Extended gravity.** NFW gravity equals point masses beyond r200.
  - **Dark energy.** The Λ term pushes at Ω_Λ H₀² r.
- **Friction that pushes:** the three-way test of section 9.
- **Mergers.** 200 random four-halo pile-ups merge in the same order as a transcription of
  Sawala et al.'s list loop.
- **Timing:**
  - Kahn & Woltjer, Li & White, van der Marel et al. and Partridge et al. (two cases);
  - the Λ = 0 and v_t → 0 limits;
  - the orbit passes through today's separation.
- **Sawala et al.:**
  - the central orbits (8 cases) and the sampler (2,500 samples × 26 inputs);
  - one stored run replayed sample by sample, and the results of all 20 replays.

Also checked:

- **Offline.** `run.py --check` runs with networking disabled (`unshare -rn`) once the data
  are cached: 2–4 min, 27/27.
- **In a browser.** The page was driven in headless Chromium with Playwright at four sizes
  (desktop light and dark, 720 px, 390 px phone):
  - no console errors, no horizontal overflow, no overlapping SVG text;
  - a run of 250 futures finishes in ~6 s;
  - clicking the map far from head-on gives 0%, at a sideways speed of 159 km/s;
  - Sawala et al.'s inputs with the EDR3 preset give 57% ± 3, against 53.5% from 50,000
    futures.

## Data and credits

**Downloads.** 38 files, 129.5 MB, all fetched by `fetch_data.py`, which records each URL,
size and SHA-256 in `data/manifest.json`:

- **Sawala et al. (2025)'s code and results.**
  - The notebook `galaxies.ipynb` from [github.com/TillSawala/MW-M31](https://github.com/TillSawala/MW-M31)
    at commit e04820ec (GPL-3.0). We read it and re-implemented the model; no code is copied.
  - Their precomputed statistics, `stats_data.tar.gz` (32 MB, from the Google Drive folder
    the repository links; pinned by SHA-256). They hold the 2,500- and 50,000-sample runs
    used as the answer key.
- **McConnachie (2012)'s Local Group catalogue** (January 2021 public version, CADC),
  `NearbyGalaxies_Jan2021_PUBLIC.fits` with its references.
- **Sky positions** of M31, M33, the LMC and the SMC from the CDS Sesame name resolver.
- **29 papers.** The arXiv TeX sources of 28 papers, from which every input is quoted, and
  the ADS scan of Kahn & Woltjer (1959):
  - **The merger papers:** Sawala et al. 2025; Wu et al. 2026; Wu, Huang & Zhang 2026; Zhou
    et al. 2026.
  - **Proper motions:** Sohn et al. 2012; van der Marel et al. 2012a, 2012b and 2019; Salomon
    et al. 2021; Rusterucci et al. 2024; Wu et al. 2025; Gaia Collaboration, Jiménez-Arranz
    et al. 2026; Kallivayalil et al. 2013; Brunthaler et al. 2005.
  - **Distances:** Li et al. 2021 (M31), Breuval et al. 2023 and Ou et al. 2023 (M33),
    Pietrzyński et al. 2019 (LMC), Graczyk et al. 2014 (SMC).
  - **Line-of-sight velocities:** Watkins et al. 2013 (M31); McConnachie 2012 (M33, the LMC
    and the SMC).
  - **Friction:** Jethwa et al. 2016; Zentner & Bullock 2003.
  - **Timing argument:** Kahn & Woltjer 1959; Li & White 2008; Partridge, Lahav & Hoffman
    2013; Peñarrubia et al. 2016; Sawala et al. 2023a and 2023b.

**Software.** numpy, scipy, numba, astropy, colossus (Diemer 2018), matplotlib, requests,
ffmpeg, Node.js (to test the page's engine) and Playwright (to check the page).

**From this atlas.** The age of the Universe, 13.825 ± 0.033 Gyr, is from D3 (the Planck CMB
fit).

## Caveats and deviations from the plan

- **It is a model.**
  - **Rigid haloes.** The haloes are rigid NFW spheres that attract as softened points. Real
    haloes are stripped, deformed and share their dark matter long before the centres meet.
  - **Remnants.** A merged remnant keeps the heavier halo's r_s and V_max although its mass
    grows.
  - **Approximate friction.** Its Coulomb logarithm is a calibration, and section 9 shows it
    reverses sign at small separations.
  - **What "merger" means.** Centres within 20 kpc; with 10 kpc the DR4 odds drop to 72%.
  - **So** the odds are a property of this model and today's measurements, not a prophecy.
  - **Hubble expansion.** Zhou et al. (2026) add that it delays mergers when M31's sideways
    speed is above ~66 km/s; DR4 says it is about 17.
- **Sawala et al.'s time unit.** Their code's "10 Gyr" and "1 Myr time step" are 9.78 Gyr
  and 0.978 Myr. We report both conventions and use true time elsewhere.
- **Errors and gaps in Sawala et al.'s paper:**
  - **The SMC's eastward proper motion** is printed as 722 in Extended Data Table 1; their
    code uses 772 (Kallivayalil et al. 2013), as we do.
  - **M33's proper motion.**
    - **What it is.** The paper describes (31 ± 19, −29 ± 16) μas/yr as "combined HST and
      Gaia DR2". It is van der Marel et al. (2019)'s Gaia DR2-only value, with random errors
      alone.
    - **No HST value exists.** There is no HST + DR2 combination for M33. That paper
      preferred DR2 + VLBA, (24 ± 7, 3 ± 8).
    - **J7** uses Gaia DR4 + VLBA instead.
  - **M33's line-of-sight velocity.** The paper gives ±1.8 km/s; McConnachie's catalogue has
    1.7. Their 2,500-sample runs used ±3.0, which we found by matching their stored samples.
    We use the same values when replaying them.
  - **The friction formula.** The paper's Methods write Chandrasekhar's X as v/(2σ); the code
    uses the standard v/(√2 σ). We follow the code.
  - **Negative masses.** Their one run without the ±2σ truncation draws a few negative
    masses. That gives undefined haloes, which we reproduce as they are.
  - **Small input notes.** We keep these as Sawala et al. had them; `inputs.py` records each.
    - **The LMC's distance error** (0.026 mag) is only the systematic part of Pietrzyński
      et al.'s.
    - **M33's distance error** (0.07) is the de Grijs & Bono value that Ou et al. (24.67 ±
      0.06) say theirs equals.
    - **The SMC's distance, 18.99,** is the clump of Graczyk et al.'s four new binaries;
      their final value is 18.965.
- **Two Gaia DR4 proper motions of M31 disagree.**
  - **The Gaia Collaboration's.** Their paper (Jiménez-Arranz et al. 2026) gets (34, −25)
    μas/yr from blue stars but (19, −68) from the full sample.
  - **Wu, Huang & Zhang** trace the difference to Milky Way foreground stars left in the
    full and red samples. Their own blue and red samples agree with each other; combined, they
    give (36.6, −24.9).
  - **We use Wu, Huang & Zhang's.** It is also the input of their merger forecast.
- **The two flaws in the model** (section 9). We keep Sawala et al.'s choices for every
  headline number, and quantify each flaw as a variant.
- **The "<2% head-on" in the plan** comes from press coverage, not from the paper, which has
  neither number:
  - **Durham University's release:** "a 2% probability that the galaxies will collide in the
    next five billion years".
  - **NASA's write-up:** "2% for a head-on collision" in 4–5 billion years.
  - **Ours:** 1.5% within 5 Gyr with their inputs, in agreement.
- **The 100 futures in figures 4 and 8 and the movie** are the first 100 of the Monte Carlo.
  By chance they merge less often (88) than the whole (95%).
- **Not done:**
  - **Our own Gaia DR4 proper motion of M31.** We use Wu, Huang & Zhang (2026)'s. The DR4
    archive answers anonymous queries, so re-measuring it with their recipe is a possible
    extension.
  - **The optional restricted N-body run** (Toomre & Toomre style tidal tails).
  - **J6.** McConnachie's catalogue is used directly instead of going through J6.
- **Data size.** The plan said "<1 MB". The downloads are 129.5 MB, mostly the 29 papers'
  sources and Sawala et al.'s 32 MB of statistics. The cached runs take another 1.2 GB in
  `data/derived/` (git-ignored, rebuilt by `run.py`).

## Running it

```bash
cd astrophysics/81-andromeda-collision
python run.py               # fetch what is missing (130 MB), every analysis step, the 8 figures,
                            # the movie, the interactive page, results.json and a summary
python run.py --force       # delete the cached runs and recompute everything
                            # (~50 min on 8 cores; J7_THREADS sets the thread count)
python run.py --check       # also run the 27 self-checks
python fetch_data.py        # downloads only
python test_physics.py      # the self-checks alone (--quick skips replaying one stored run)
```

You need:

- the shared `.venv` with numpy, scipy, numba, astropy, colossus, matplotlib and requests;
- ffmpeg for the movie;
- Node.js for the page's engine check (skipped with a note if missing).

With the cache in place, `run.py` takes about 2–4 minutes. After the first run everything
works offline. `data/` (downloads, extracted text, cached runs, logs) is git-ignored.
`results.json` holds the headline numbers, the tables and the comparisons with the papers.
