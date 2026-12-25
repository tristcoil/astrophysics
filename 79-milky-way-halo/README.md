# K5 — Weigh the Milky Way's dark halo

**How heavy is our galaxy? Its stars and gas add up to about 6–7 × 10¹⁰ suns, yet everything that
moves in its gravity says there is far more: a halo of dark matter that no telescope has seen. This
project weighs the halo four independent ways with Gaia, then asks whether one halo can satisfy all
four at once, and whether the "light" Milky Way proposed in 2023 survives.**

The four routes:

1. **The rotation curve.** How fast the disc turns at each distance from the centre, from the
   motions of 37,369 red giants 5–20 kpc from the Galactic Centre (the Sun is at 8.1 kpc). The faster
   the disc turns at a given radius, the more mass lies inside that radius.
2. **The escape speed.** The fastest halo stars near the Sun are still bound to the Galaxy. Where
   their speed distribution runs out marks the escape speed, which depends on all the mass out to
   hundreds of kiloparsecs. 1,326 counter-rotating halo stars from Gaia DR3 trace it.
3. **Distant tracers.** 32 globular clusters and 38 satellite galaxies, 15–300 kpc away, all with
   Gaia proper motions. How fast they move says how much mass holds them.
4. **The local dark-matter density.** Stars bob up and down through the disc. How strongly the disc
   pulls them back measures all the matter near the Sun. Take away the stars and gas, and what
   remains is dark matter. 165,412 red giants within 1 kpc of the Sun's vertical axis measure it.

Then one model is fitted to all four at once by Markov-chain Monte Carlo. The model is the stars
and gas of McMillan (2017) plus a dark halo of one of four shapes: NFW, Einasto, cored (Burkert),
or generalised NFW.

**The answers:**

- **The Milky Way weighs M200 ≈ 0.8–1.0 × 10¹² M☉.** This counts dark matter, stars and gas inside
  r200 ≈ 200 kpc, the radius within which the Galaxy's mean density is 200 times the critical
  density of the Universe.
  - **One halo fits all four routes.** An NFW halo fitted to everything gives **M200 = 0.84
    (+0.05/−0.06) × 10¹² M☉**, with r200 = 199 kpc and concentration 12. It passes each route:
    - the rotation curve, with χ² = 26.7 for 28 rings;
    - the escape speed, 0.5σ above the measurement;
    - the distant tracers, whose log-likelihood is within 0.5 of their own best fit;
    - the local density, 1.5σ below the measurement.
  - **Other halo shapes agree.** Einasto, generalised-NFW and free-shape Einasto haloes give
    0.83–0.85. A cored halo gives 0.76, but it needs stellar discs 28% heavier than McMillan's and
    fits worse (ln L lower by 7).
  - **The biggest systematic is the shape of the escape-speed tail.** Following Deason et al. (2019),
    the tail's power k is held between 1 and 2.5, the range seen in simulated galaxies. Left free,
    the stars choose k ≈ 3.4 and the escape speed rises from 491 to 524 km/s. The all-route fit then
    gives **M200 = 1.04 (+0.13/−0.10) × 10¹² M☉**, and it too fits every route. That shift of
    0.2 × 10¹² M☉ is about three times the joint fit's statistical error.
- **Route by route:**
  - **Rotation curve:** v_c(R0) = **229.8 ± 1.0 (stat) ± 5.9 (sys) km/s**, falling by **1.68 ±
    0.42 km/s per kpc** out to 20 kpc.
    - Eilers et al. (2019) found 229.0 km/s and −1.7 km/s/kpc. Their ±0.2 km/s is the formal fit
      error; their systematics are 2–5%, like ours (±6 km/s at R0, where the Sun's own distance from
      the centre is the largest term).
    - Rebuilt from their own stars, Eilers et al.'s table comes back to within a median of
      0.23 km/s.
    - The rebuild also exposes a slip in their code: doing the slope term consistently lifts their
      curve by 0.9–1.9 km/s.
  - **Escape speed:** **491 ± 4 km/s** at the Sun with the k prior, or **524 (+15/−12) km/s** with k
    free, from the fastest counter-rotating stars within 3 kpc.
    - The quality of Gaia's radial velocities matters most. With the looser S/N ≥ 5 cut of earlier
      work, spurious 600–800 km/s stars push the escape speed to 545 km/s; with no cut at all, to
      741 km/s.
    - Deason et al.'s (2019) higher 528 (+24/−25) km/s comes mostly from their method, not their data.
      Their recipe on their own Gaia DR2 stars gives 521–574 km/s, depending on how the distances are
      drawn; our fit on the same stars gives 470–500. Their fit treats the measured speeds as exact
      and then adds the errors a second time, which stretches the tail: on mock tails it runs
      20 km/s high.
  - **Distant tracers:** M(<50 kpc) = **0.43 ± 0.05 × 10¹² M☉** and M(<100 kpc) = **0.71
    (+0.10/−0.09) × 10¹² M☉**. For an NFW halo, M200 = 1.15 (+0.24/−0.19) × 10¹² M☉.
    - The fit detects the pull of the Large Magellanic Cloud: the tracers beyond 30 kpc move north at
      58 ± 14 km/s relative to the disc. Erkal et al. (2020) predicted this for a heavy LMC.
  - **Local dark matter:** **ρ_DM = 0.0143 ± 0.0007 (stat) ± 0.0042 (sys) M☉/pc³ = 0.54 ± 0.16
    GeV/cm³**, or about half a proton's mass in every cubic centimetre.
    - North and south of the disc agree (0.0140 and 0.0145).
    - F dwarfs, a check with a different tracer, give 0.0114 ± 0.0016.
- **Can a light halo fit everything? No.** The 2023 light halo, with M200 ≈ 0.2 × 10¹² M☉, came
  from rotation curves that fall beyond 19 kpc. Refitted here to Ou et al.'s (2024) and Jiao et
  al.'s (2023) curves, it reproduces their low masses (0.21 and 0.20 × 10¹² M☉) but fails the other
  routes:
  - **The escape speed.** It predicts 406–416 km/s at the Sun, about 20σ below the measurement. 54
    of our 1,326 halo stars move faster than 416 km/s, 25 of them by more than twice their
    measurement error; in a light halo all of them would be leaving the Galaxy.
  - **The tracers.** Its mass inside 50 and 100 kpc is 4σ and 6σ below the tracers' measurement,
    and the tracers' log-likelihood drops by 58–68. 40 of the 70 clusters and satellites would be
    unbound, 22 of them by more than twice their measurement error.
  - **Where they agree.** Every model agrees on the mass inside 20 kpc, 0.19 × 10¹² M☉. The light
    halo simply stops growing there: it holds almost no mass beyond about 30 kpc.
  - **Why the curve alone cannot decide.** Our red giants run out exactly where the published curves
    fall most steeply (the last two rings hold 17 and 6 stars), so the other three routes settle it.
- **Against the plan's check values:**
  - Eilers et al.'s 229.0 km/s: ours is 229.8 ± 6.0.
  - Deason et al.'s M200 = 1.00 (+0.31/−0.24) × 10¹²: ours is 0.84–1.04.
  - Deason et al.'s escape speed, 528 (+24/−25) km/s: rebuilt from their DR2 stars with their
    method, 521–574 km/s.
  - Jiao et al.'s ~2 × 10¹¹: reproduced from their curve, then ruled out by routes 2 and 3.
  - A local density of 0.3–0.6 GeV/cm³: ours is 0.54 ± 0.16 from the vertical motions, while the
    all-route halo gives 0.30 at the Sun.

## Results

### 1. The rotation curve from red giants

![The Milky Way's rotation curve from red giants](figures/rotation_curve.png)

A star on a circular orbit at radius R moves at the **circular speed** v_c(R), and for a round
galaxy v_c² = GM(<R)/R. Real stars wander: on top of the disc's rotation each has random motions,
and those random motions hold the disc up against gravity in part, so the average star orbits
*slower* than v_c. The radial **Jeans equation** says by how much (see [Background](#background-in-brief)).

The tracers are 37,369 red giants from APOGEE DR17, with spectra for their velocities along the line
of sight, Gaia proper motions across it, and astroNN's spectro-photometric distances. They are
selected as in Eilers et al. (2019):

- within 30° of the Sun–centre line;
- within 0.5 kpc of the plane, or 6° seen from the centre;
- low in α elements (the thin disc).

The rings are 0.5 kpc wide to 16 kpc, 1 kpc to 20 kpc and 2 kpc beyond. Each point is one ring,
with a bootstrap error; the blue band holds the systematics (section 3).

- **The curve.** It rises from 225 km/s at 5 kpc to 234 km/s just inside the Sun's orbit, then falls
  steadily to 200 km/s at 19.5 kpc. A straight line fitted from 5 to 25 kpc is
  v_c = 229.8 − 1.68 (R − R0) km/s, with ±6.0 km/s at R0 and ±0.42 km/s/kpc on the slope, systematics
  included.
- **Wiggles.** The rings scatter about any straight line by much more than their bootstrap errors
  (χ² = 272 for 26 degrees of freedom with statistical errors only). That is structure a smooth
  model lacks: spiral arms, the bar, departures from equilibrium, or systematics that differ from ring
  to ring. The fit absorbs it as a 3.5 km/s intrinsic scatter.
- **Hydrogen inside the Sun's orbit.** Inside the Sun's orbit the curve sits inside the band of
  project H2's 21-cm tangent-point curve, moved to this project's R0 and solar speed.
- **The published curves.**
  - Ou et al. (2024), also from APOGEE DR17 giants but with their own distances, run 2–4 km/s above
    ours from 9 to 18 kpc.
  - Jiao et al. (2023), from Gaia alone, scatter around ours.
  - Beyond 19 kpc both fall to 175–190 km/s by 25–27 kpc. Our last two rings, with only 17 and
    6 stars, cannot test that fall.
  - Each published curve is shown as published, in its own frame: R0 = 8.122 kpc (Eilers), 8.178
    (Ou) and 8.34 (Jiao).

### 2. Rebuilding Eilers et al. (2019) from their own data release

![Eilers et al. 2019 rebuilt from their data](figures/eilers_check.png)

Hogg, Eilers & Rix (2019) published the spectro-photometric parallaxes behind Eilers et al.'s
curve. With those distances, Eilers et al.'s cuts, frame (R0 = 8.122 kpc, solar velocity (11.1,
245.8, 7.8) km/s) and recipe, 21,202 stars reproduce the published table:

- median difference +0.23 km/s;
- rms 1.22 km/s inside 20 kpc.

This validates the pipeline: differences between our curve and theirs come from the data and the
choices, not the code.

**The slip.** The Jeans equation needs the slope of the mean-square radial velocity ⟨v_R²⟩ with
radius.

- Eilers et al.'s code fits an exponential with scale length h ≈ 21 kpc to √⟨v_R²⟩, the dispersion,
  then uses h as if it were the scale length of ⟨v_R²⟩ itself.
- An exponential with scale h in √⟨v_R²⟩ has scale h/2 in ⟨v_R²⟩, so the term should be −2R/h, not
  −R/h.
- Done consistently (grey line), their curve rises by 0.9–1.9 km/s (+1.36 at R0).
- A mock disc in the self-checks predicts −1.09 km/s from the slip and measures −1.10.

This is well inside Eilers et al.'s own 2–5% systematic error, but it is a real, one-sided offset.

### 3. What each choice is worth

![Rotation-curve error budget at R0, 15 and 20 kpc](figures/rc_error_budget.png)

Each bar is the change in v_c when one choice changes. Blue bars enter the systematic budget:

- **pairs** (2 or 4 kpc; 4% shorter or longer) count as half their difference;
- **sample splits** (north and south of the plane, the two halves of the wedge) count as the scatter
  beyond their statistical errors, independently in each ring;
- **every other systematic is kept as a vector over all rings,** fully correlated from ring to ring,
  which is how the halo fits use it.

The terms that matter:

- **At R0 (±6.8 km/s):**
  - The Sun's distance from the centre is the largest term. With GRAVITY's 2021 value of 8.275 kpc
    instead of 8.122, v_c rises by 4.9 km/s, because the Sun's own orbital speed is tied to
    Sagittarius A*'s apparent motion, v☉ ∝ R0.
  - The tracer stars' density scale length is next: 2 or 4 kpc instead of 3 moves v_c by +4.7 or
    −2.4 km/s.
  - Then come the tilt term (−2.4 km/s) and the Sun's motion from Reid & Brunthaler (2020)
    (+1.1 km/s).
- **At 20 kpc (±12.8 km/s):** the distance scale dominates (±4% moves v_c by −6.5/+3.4 km/s),
  followed by the two halves of the wedge (±4 km/s).
- **For information only (grey):**
  - StarHorse's distances behave as if no Gaia parallax zero-point correction had been applied
    (they imply +1 µas, against astroNN's −23 µas), and raise v_c at 20 kpc by 13 km/s.
  - Keeping the α-rich thick disc adds a lagging population with a different density profile: −1.6
    at R0, +12 at 20 kpc.

**Why the error is ±6 and not ±0.2 km/s.** The statistical error is ±0.6 km/s at R0; a curve
quoted with ±0.2 km/s describes only the fit's precision, not its accuracy.

### 4. The escape speed

![The fastest halo stars and the escape speed](figures/escape_tail.png)

**The sample.** A star near the Sun moving faster than the escape speed v_esc = √(2|Φ|) would leave
the Galaxy for good; the fastest *bound* stars pile up just below it. The sample is:

- Gaia DR3 stars with radial velocities, parallax/error > 10, within 3 kpc and RUWE < 1.4;
- counter-rotating (v_φ < 0), so no disc star can enter;
- faster than 300 km/s in the Galaxy's rest frame;
- with the radial-velocity quality cuts of Roche et al. (2024): expected S/N ≥ 10 and at least 10
  transits.

That leaves 1,326 stars.

**The model.** Near the escape speed the speed distribution of bound stars falls as
(v_esc − v)^k (Leonard & Tremaine 1990).

- Each star's speed error is folded into the model.
- v_esc is allowed to change with each star's distance from the centre, at the local slope of any
  round potential.
- As in Deason et al. (2019), k lies between 1 and 2.5 (the range in the Auriga simulations), with a
  1/v_esc prior.

**The result.** v_esc = **491 ± 4 km/s**, but k comes out at 2.46, at the edge of its prior.

- The right panel shows why: v_esc and k trade off, because a steeper tail (larger k) needs a higher
  ceiling to put the same stars below it.
- With k free (0.5–6), the stars choose **k = 3.4 ± 0.4 and v_esc = 524 (+15/−12) km/s**.
- The information sits in the few dozen fastest stars (42 above 420 km/s), and they cannot pin
  down k and v_esc together.

**The fastest star kept,** at 511 ± 7 km/s (Gaia DR3 5523882066457427456), owes its speed to a
line-of-sight velocity of 750 km/s, the most extreme in the sample, for a fairly faint star
(G = 14.7). It may be real or a bad velocity. The next fastest move at 484, 478, 472 and
460 km/s.

**As a mass.** Deason et al.'s mass model (their baryons, an NFW halo, escape at 2 r200) converts
491 km/s to M200 = 0.76 × 10¹² M☉ with their v_c(R0) = 230 km/s, or 0.96 × 10¹² M☉ with the
Dutton & Macciò (2014) concentration. For 524 km/s the two become 1.05 and 1.24 × 10¹² M☉.

### 5. Escape speeds: our choices and published values

![Escape speed under different choices, and published values](figures/escape_compare.png)

Changing one choice at a time:

- **The k prior** is the largest lever: Piffl et al.'s 2.3–3.7 gives 520 km/s, and k free gives 524.
- **Radial-velocity quality** comes next:
  - With the S/N ≥ 5 cut of Marchetti et al. (2022), 2,295 stars give 545 km/s. The extra stars are
    faint stars whose spurious radial velocities of 600–800 km/s stretch the tail. A 1% "outlier"
    term absorbs them (479 km/s).
  - With no radial-velocity cuts, the answer is 741 km/s.
- **Smaller effects:**
  - all directions, not only counter-rotating stars: 460 km/s, as disc and halo stars mix in the
    tail;
  - no parallax zero-point correction: 502 km/s;
  - a 1% outlier term on the main sample: 475 km/s.
- **Choices that hardly matter:** a flat prior on v_esc, Bailer-Jones distances, a constant v_esc
  across the 3-kpc sphere, a 5% speed-error cut, and removing the two stars that the literature flags
  as possibly unbound (Li et al. 2023).

The published values run from 445 km/s (Necib & Lin 2022, a two-component tail) to 580 (Monari et
al. 2018). Roche et al. (2024), also from Gaia DR3, give 486 (+10/−5), close to our prior-bound
value, while Wu et al. (2025, LAMOST K giants) give 524 ± 13, our k-free value.

**Deason et al. (2019) rebuilt** (`escape_d19.py`; orange points and blue diamonds in the figure):
their recipe on their own data, Gaia DR2.

- **The sample.**
  - The cuts are the ones Deason et al. list: the five astrometric quality flags of Marchetti et
    al. (2018), RUWE < 1.4, parallaxes better than 10%, within 3 kpc, counter-rotating and faster
    than 300 km/s. That leaves 237 stars; they had "N ∼ 240".
  - The flags do most of the work, removing 622 of 859 stars. astrometric_gof_al < 3 alone removes
    526, mostly bright stars (81% of those brighter than G = 12, 12% of those fainter than 13), and
    rv_nb_transits > 5 removes 193.
  - Without the flags, spurious DR2 velocities put the escape speed at 738 km/s: the DR2 version of
    the radial-velocity lesson above.
- **The fit.**
  - Their tail f(v) ∝ (v_esc − v)^k, with k between 1 and 2.5, a radial gradient γ flat on 0–1, and
    a 1/v_esc prior.
  - The measured speeds are treated as exact. Errors enter only through 1,000 redraws of every star's
    distance, proper motions and radial velocity, each followed by a bootstrap resample, with the fit
    repeated on each.
- **Distances.**
  - Deason et al. used McMillan's (2018) Bayesian distances with a halo-only prior; McMillan's code
    adds 0.029 mas to every DR2 parallax and 0.043 mas in quadrature to its error.
  - We rebuild the geometric part of that prior (∝ s² r^−2.5) but not its luminosity term, and also
    try plain 1/parallax:

| distances | stars | their fit, no redraws | their fit with redraws | our fit, same stars |
|---|---|---|---|---|
| halo prior, like theirs | 237 | 550 (+10/−8) | **574 (+42/−35)** | **474 (+20/−18)** |
| 1/parallax, McMillan's zero point and error floor | 193 | 507 (+13/−12) | 545 (+41/−31) | 470 (+18/−17) |
| 1/parallax, zero point only | 193 | 507 (+13/−12) | 521 (+31/−28) | 478 (+19/−17) |
| 1/parallax, raw parallaxes | 239 | 543 (+11/−9) | 554 (+34/−29) | 500 (+19/−20) |
| *Deason et al. (2019)* | *~240* | | *528 (+24/−25)* | |

All speeds are in km/s.

- **Their number is reproduced, but only to about ±25 km/s.** 528 km/s lies inside the 68%
  interval of three of the four versions and 11 km/s below the fourth. How the distances are drawn
  moves the answer as much as its quoted error.
- **Their method runs high.**
  - Errors scatter some stars beyond the true edge of the tail, and a fit that takes the speeds as
    exact must put the edge beyond them. The redraws then add the errors a second time.
  - The fastest stars are the most distant and carry the largest errors. With halo-prior distances,
    the fastest moves at 531 ± 92 km/s, 2.6 kpc away. The 20 fastest have a median error of
    57 km/s, against 31 km/s for the whole sample.
  - On 20 mock tails (v_esc = 530 km/s, k = 2, 240 stars, speed errors of 10–35 km/s), their fit
    gives 544 ± 5 km/s without the redraws and 550 ± 5 km/s with them. Ours gives 523 ± 4, 7 km/s
    low.
- **So the gap between their 528 km/s and our 491 comes mostly from the method, not from DR2 versus
  DR3.**
  On their own stars our fit gives 470–500 km/s.
- **As a mass,** their model (v_c = 230 km/s) turns their recipe's 521–574 km/s into M200 =
  1.0–1.6 × 10¹² M☉, and our fit's 470–500 km/s into 0.6–0.8 × 10¹².

### 6. Weighing the disc

![Density, vertical dispersion and surface density of red giants near the Sun](figures/local_profiles.png)

**The idea.** Stars that rise above the disc are pulled back by all the matter in it, stars, gas and
dark matter alike. Watching how the density of stars falls with height (left) while their up-and-down
speeds grow (middle) measures that pull, the vertical force K_z(z). By Gauss's law the force gives
the total mass per unit area within ±z, Σ(z) (right).

**The tracers.** 165,412 red giants, mostly red-clump stars, within 1 kpc of the Sun's vertical axis
and more than 20° from the plane on the sky, where dust and crowding are mild. 163,438 of them have
Gaia radial velocities. Their numbers in each height bin are divided by the bin's effective volume.

**The fit.**

- The integrated vertical Jeans equation is fitted over 0.2–1.6 kpc with the Kuijken & Gilmore
  (1989) force law: a disc of surface density Σ_D and thickness D, plus a constant density ρ_h.
  ρ_h is kept ≥ 0, so that Σ(z) cannot turn over.
- The **tilt term** comes from the measured ⟨v_R v_z⟩: off the plane, the stars' velocity ellipsoid
  tilts towards the Galactic Centre.
- The **rotation-curve term** (−3.9 M☉/pc² at 1.1 kpc) is the radial part of Poisson's equation,
  set by the curve's slope from route 1.

**The result.**

- Within ±1.1 kpc, Σ = **74.7 ± 2.3 M☉/pc² (north) and 75.7 ± 2.2 (south)**. Kuijken & Gilmore
  (1991) found 71 ± 6 and Bovy & Rix (2013) 68 ± 4.
- McKee et al. (2015)'s census of stars, white dwarfs, brown dwarfs and gas puts 43.8 ± 3.4 M☉/pc² of
  ordinary matter in the same layer.
- The ~31 M☉/pc² left over, spread over 2.2 kpc of height, is the dark matter: 0.0143 M☉/pc³.

### 7. The local dark-matter density

![The local dark-matter density: this work and published values](figures/local_density.png)

**The result.** ρ_DM = **0.0143 ± 0.0007 (stat) ± 0.0042 (sys) M☉/pc³ = 0.54 ± 0.16 GeV/cm³.**

**The systematic error, term by term** (M☉/pc³):

| Choice | Change |
|---|---|
| top of the fit at 1.2 or 2.0 kpc instead of 1.6 | +0.0047 / −0.0006 (±0.0027) |
| F dwarfs instead of red giants | −0.0029 (counts as ±0.0023 beyond the statistical errors) |
| baryon census ±3.4 M☉/pc² | ±0.0015 |
| tilt term, scale lengths 2.5 ∓ 1 kpc | +0.0021 / −0.0009 (±0.0015) |
| cylinder 0.6 or 0.8 kpc instead of 1 kpc | +0.0014 / +0.0002 (±0.0006) |
| rotation-curve term ± its error | ±0.0004 |
| latitude cut 15° or 30° instead of 20° | +0.0000 / +0.0005 (±0.0002) |
| bottom of the fit at 0.1 or 0.3 kpc | +0.0004 / +0.0001 (±0.0001) |
| *not counted:* no tilt term | −0.0027 |
| *not counted:* McMillan (2017)'s disc (55 M☉/pc² of baryons) | −0.0051 |
| *not counted:* Gaia GSP-Phot extinctions instead of the SFD map | −0.0016 |

Pairs count as half their difference (in brackets), as for the rotation curve. Where both
alternatives move the same way (cylinder, latitude, bottom of the fit) that understates the term a
little: counting the full 0.6-kpc shift would raise the total from ±0.0042 to ±0.0044.

Two terms are left out of the budget on purpose:

- Dropping the tilt term is a known error, not an alternative.
- McMillan's disc is a dynamical model rather than a census.

**Local against global.** The local measurements of the last decade (grey, top) mostly cluster at
0.010–0.015 M☉/pc³, ours included.

- Values inferred globally, from a round halo fitted to the rotation curve, sit lower: 0.008–0.012.
- Our own all-route halo gives 0.0078 ± 0.0006 (0.30 GeV/cm³) at the Sun, 1.5σ below our local
  value.
- The grey bands are the summary ranges of de Salas & Widmark (2021): 0.4–0.6 GeV/cm³ for local
  analyses and 0.3–0.5 for global ones. The plan's "0.3–0.6" merges the two.
- A halo flattened towards the disc, or extra mass in the disc plane, would reconcile them. Our fits
  are round, so the 1.5σ is a mild tension, not a detection.

### 8. Distant tracers

![3D speeds of globular clusters and satellites with escape-speed curves](figures/tracers.png)

**The tracers.**

- **Globular clusters:** the mean proper motions of Vasiliev & Baumgardt (2021, Gaia EDR3) for
  clusters beyond 15 kpc, with Baumgardt's distances and radial velocities.
- **Satellite galaxies:** from 30 to 300 kpc, from the Local Volume Database (Pace 2024).
- **Left out:**
  - the LMC with the SMC and the seven ultra-faint dwarfs that probably fell in with it;
  - Sagittarius and seven clusters associated with it;
  - four dwarfs whose measurements or membership are doubtful.

**The model.** Each tracer's 3D velocity is compared with a spherical Jeans model: Gaussian velocity
distributions whose dispersions follow from the halo's mass profile. Each population has a constant
anisotropy: β_gc = 0.60 (+0.10/−0.14) for the clusters (mostly radial orbits) and β_sat = −0.07
(+0.26/−0.33) for the satellites (about isotropic).

**The LMC's pull.** The LMC fell in with roughly 1–2 × 10¹¹ M☉, 10–20% of the Milky Way's mass,
and is passing close by. Its pull has set the inner Galaxy moving relative to the outer halo, so
beyond 30 kpc the tracers share a mean velocity, fitted here as three free numbers:

- the result is (8 ± 15, 16 ± 15, 58 ± 14) km/s, about 60 km/s pointing 17° from north (towards the
  North Galactic Pole), so the disc is being pulled south, the LMC's side;
- Erkal et al. (2020) predicted "nearly 60 km/s" within ~18° of north for a 2.5 × 10¹¹ M☉ LMC;
- Petersen & Peñarrubia (2021) measured 55 (+22/−23) km/s from satellites and 32 ± 4 km/s from halo
  stars.

**The masses,** with and without the reflex:

| | M(<50 kpc) | M(<100 kpc) | M200 (10¹² M☉) |
|---|---|---|---|
| clusters alone (no reflex) | 0.46 (+0.11/−0.07) | 0.83 (+0.22/−0.17) | 1.50 (+0.69/−0.48) |
| satellites alone (no reflex) | 0.44 (+0.06/−0.05) | 0.76 (+0.12/−0.09) | 1.28 (+0.30/−0.22) |
| satellites, reflex fitted | 0.42 (+0.06/−0.05) | 0.73 (+0.12/−0.10) | 1.20 (+0.33/−0.23) |
| **both, reflex fitted** | **0.43 ± 0.05** | **0.71 (+0.10/−0.09)** | **1.15 (+0.24/−0.19)** |

**Against the literature.** These agree with Correa Magnus & Vasiliev (2022), 0.45 ± 0.04 inside
50 kpc and 0.73 (+0.09/−0.08) inside 100 kpc. Fitting the reflex lowers the mass, as Erkal, Belokurov
& Parkin (2020) warned, because a halo that ignores it reads the LMC-driven motions as extra
dispersion.

**Reading the figure.** The curves show the escape speed at each radius: blue for the all-route halo,
violet for the light halo of section 10. Anything above a curve would be unbound. No tracer is
significantly above the blue curve; 40 of the 70 are above the violet one, among them Leo I
(262 kpc, 187 km/s).

### 9. One halo for all four routes

Each route alone, and all together (M200 is the total mass inside r200, 200 times the critical
density, H0 = 67.66 km/s/Mpc):

| Fit | Halo | M200 (10¹² M☉) | c200 | v_esc(R0), km/s | ρ_DM(R0), M☉/pc³ |
|---|---|---|---|---|---|
| clusters + satellites, reflex | NFW | 1.15 (+0.24/−0.19) | 9.9 | 521 (+30/−26) | 0.0079 |
| escape speed + v_c(R0) | NFW | 0.87 (+0.09/−0.08) | 11.3 | 492 ± 4 | 0.0075 |
| rotation curve only | NFW | 0.63 (+0.17/−0.10) | 15.6 | 467 (+19/−15) | 0.0077 |
| rotation curve only | Einasto (α free) | 0.49 (+0.65/−0.19) | 12.4 | 456 (+56/−32) | 0.0076 |
| rotation curve only | Burkert | 0.43 (+0.05/−0.04) | 27.5 | 440 ± 10 | 0.0085 |
| Eilers et al.'s curve + systematics | Einasto (α free) | 0.48 (+0.78/−0.21) | 12.9 | 463 (+68/−33) | 0.0088 |
| **all four** | **NFW** | **0.84 (+0.05/−0.06)** | **12.1** | **491 ± 4** | **0.0078** |
| all four | Einasto (α prior 0.17 ± 0.05) | 0.85 (+0.08/−0.06) | 11.9 | 492 (+4/−3) | 0.0077 |
| all four | Einasto (α free: 0.20) | 0.84 ± 0.09 | 11.2 | 492 ± 4 | 0.0076 |
| all four | generalised NFW (inner slope 1.05) | 0.83 (+0.07/−0.06) | 11.9 | 492 ± 4 | 0.0079 |
| all four | Burkert (cored) | 0.76 (+0.05/−0.06) | 17.2 | 490 ± 4 | 0.0073 |
| **all four, escape-tail k free** | **NFW** | **1.04 (+0.13/−0.10)** | **10.3** | **513 (+9/−8)** | **0.0077** |

A rotation curve that stops at 20 kpc cannot weigh a halo reaching 200 kpc on its own. A
free-shape halo fitted to it gives 0.49 with an error bar spanning 0.3–1.1 × 10¹². The escape speed
and the tracers reach the outer halo, which is why they set the joint answer.

**How each best-fit halo does on each route.** Each row grades one fit's maximum-posterior model on
every route separately. The rotation-curve χ² includes the correlated systematics. The tracers'
log-likelihood is maximised over their anisotropies and the reflex, and quoted relative to the best
case:

| Best-fit model of | Curve χ² (28 rings) | v_esc (pull) | ρ_DM (pull) | Tracers Δ ln L | Stellar discs × McMillan |
|---|---|---|---|---|---|
| all four, NFW | 26.7 | 493 (+0.5σ) | 0.0079 (−1.5σ) | −0.5 | 1.06 |
| all four, Einasto | 24.9 | 490 (−0.2σ) | 0.0081 (−1.5σ) | −0.5 | 1.00 |
| all four, generalised NFW | 26.6 | 492 (+0.2σ) | 0.0080 (−1.5σ) | −0.6 | 1.05 |
| all four, Burkert | 26.6 | 491 (−0.1σ) | 0.0077 (−1.5σ) | −0.3 | **1.27** |
| all four, NFW, k free | 28.2 | 510 (−1.2σ vs 524) | 0.0078 (−1.5σ) | −0.1 | 1.09 |
| escape speed alone | 26.2 | 492 (+0.2σ) | 0.0076 (−1.6σ) | −0.6 | 1.07 |
| rotation curve alone | 24.9 | **466 (−6.3σ)** | 0.0078 (−1.5σ) | −3.8 | 1.02 |
| tracers alone | 30.3 | **514 (+5.8σ)** | 0.0081 (−1.4σ) | 0 | 1.06 |
| light halo, Ou et al.'s curve | 43.8 | **415 (−18.9σ)** | 0.0082 (−1.4σ) | **−58.3** | **1.40** |
| light halo, Jiao et al.'s curve | **134.5** | **405 (−21.4σ)** | 0.0110 (−0.8σ) | **−67.8** | 1.01 |

**What the table shows.**

- **The all-route haloes** pass every test.
- **The rotation curve's own best halo** is too light for the escape speed.
- **The tracers' best halo** is too heavy for the escape speed with Deason et al.'s k prior, but fits
  the k-free escape speed (524 +15/−12) within 1σ. The tracers and the k-free tail point the same way.
- **The light haloes** fail by a wide margin.

### 10. Can a light halo fit everything?

![The 2023 light halo confronted with the other routes](figures/light_halo.png)

**The 2023 claim.** In 2023 several Gaia-era rotation curves fell beyond ~19 kpc, and Jiao et al.
(2023) read the fall as a nearly Keplerian decline. An Einasto halo fitted to it gave a total mass
(stars, gas and the halo out to its virial radius, ~120 kpc) of only ~2 × 10¹¹ M☉, five times below
most earlier estimates. Ou et al. (2024) found a similar
1.8 × 10¹¹ M☉ for the dark halo from APOGEE DR17.

**The test.** We refit their published curves with their own errors and an Einasto halo of free
shape, as they did:

- M200 = 0.21 × 10¹² M☉ for Ou et al.'s curve (α = 1.6);
- M200 = 0.20 × 10¹² M☉ for Jiao et al.'s (α = 2.3).

An α that large makes a halo with a sharp outer edge. Then each light halo faces the other routes:

- **(a) Inside 25 kpc both fit.** The light halo follows Ou et al.'s points and also runs through
  ours, within our systematics, though it needs stellar discs 40% heavier than McMillan's (at the
  edge of the allowed range).
- **(b) Beyond, they part ways.** Every model holds 0.19 × 10¹² M☉ inside 20 kpc, the one number
  all the data agree on. The light halo then stops growing, while the clusters and satellites need
  twice that mass inside 50 kpc and more than three times inside 100 kpc. Grey points: published
  enclosed masses.
- **(c) The scorecard.** Each route's measurement against the model's prediction, with the
  model's own spread included in σ. The light halo fitted to Ou et al.'s curve:
  - matches the circular speed at the Sun (+0.3σ);
  - misses the escape speed by 17σ;
  - misses M(<50 kpc) by 4σ and M(<100 kpc) by 6σ;
  - has a local density 1.4σ low, like every round halo here.

  Jiao et al.'s light halo (open squares) does worse on everything but the density.

**The fast stars and satellites make it concrete.**

- **Stars.** In Ou et al.'s light halo a star near the Sun escapes beyond 210 kpc (twice the halo's
  r200) at 416 km/s. Of our 1,326 halo stars, 54 move faster than that, 25 of them by more than
  twice their measurement error; for Jiao et al.'s halo, 78 (39). A light halo would have to be
  losing dozens of stars from the solar neighbourhood right now, all on their first and last pass.
- **Satellites.** 40 of the 70 clusters and satellites move faster than the light halo's escape
  speed (to infinity) at their distance, 22 of them by more than twice their measurement error.
  Among them are Draco, Carina, Sculptor, Sextans, Boötes I and Leo I, which would all be passing
  through on their way out. In the all-route halo none is significantly unbound.

**Why the curves fall.** The 2023 curves fall where the tracer stars thin out. Koop et al. (2024)
showed that a tracer disc that is truncated, rather than exponential, can fake a decline of
10–45 km/s at 30 kpc in the Jeans equation. Departures from equilibrium can shift such curves by
5–20%.

### 11. What does the Milky Way weigh?

![M200 from this work and the literature](figures/m200_compilation.png)

M200 from every route, with published values by method. Grey labels give each paper's mass
definition where it is not the total M200; M_vir is typically 15–25% above M200.

- **Escape speeds** split by their k assumptions:
  - Koppelman & Helmi (2021), Necib & Lin (2022) and Roche et al. (2024) land at 0.5–0.7 × 10¹²;
  - Deason et al. (2019), revised by Grand et al. (2019), and Wu et al. (2025) land at 0.9–1.3.
- **Clusters and satellites** mostly give 1.2–1.5 × 10¹² (Eadie & Juric 2019: 0.7); fitting the
  LMC's reflex lowers ours from 1.28 to 1.15.
- **The 2023 rotation-curve fits** sit alone at 0.2.
- **Modern halo-star analyses** cluster at 1.1–1.2 × 10¹²: Deason et al. (2021), Shen et al. (2022)
  and DESI DR2.

Our all-route halo (blue band) sits below that group with Deason et al.'s k prior (0.84) and close
to it with k free (1.04).

### 12. Dark matter on Earth

The local density and the escape speed together give the standard picture of the dark matter
streaming through the Solar System: a Maxwellian speed distribution whose most probable speed is
v_c, cut at the escape speed, with the Earth moving through it at 246 km/s. In everyday numbers, at 0.54 GeV/cm³:

- **in the Earth:** at any moment the whole planet contains about **1 kg** of dark matter;
- **in a person:** about 40,000 proton masses, or 7 × 10⁻²³ kg;
- **its speed:** the particles move past us at 342 km/s on average;
- **through the Earth:** about **42 grams per second** stream through the planet, 1,300 tonnes a
  year. Over the Earth's 4.5-billion-year life that adds up to a billionth of its mass, nearly all of
  which flowed straight through;
- **through your hand:** if the particles weigh 100 GeV, about 190,000 cross each square centimetre
  every second.

Direct-detection experiments (project K6) use the same model, but with a conventional
0.3 GeV/cm³ (Baxter et al. 2021); our local value would raise their expected rates by a factor of
1.8. `earth_numbers.py` computes these numbers, and `run.py` writes them to `data/results.json`.

## Background, in brief

**Dark haloes.** Galaxies sit inside haloes of dark matter that reach about ten times further than
their stars.

- **Halo shapes.** In cosmological simulations the halo's density falls as r⁻¹ near the centre and
  r⁻³ far out, the NFW profile (Navarro, Frenk & White 1996). The Einasto profile bends more
  smoothly; a cored profile (Burkert 1995) is flat in the middle; the generalised NFW lets the inner
  slope float.
- **The halo's edge** is conventionally r200, the radius inside which the mean density is
  200 × ρ_crit = 200 × 3H0²/8πG, which is 25,400 M☉ per cubic kiloparsec. M200 is the mass inside it.
- **Concentration.** c200 = r200/r_s measures how centrally the halo is concentrated.
- **Why it matters.** The Milky Way's mass sets the orbits of the LMC and the satellites, the timing
  of the collision with Andromeda (project J7), and whether the Galaxy is typical for its stellar
  mass.

**The Jeans equations** (Binney & Tremaine 2008, section 4.8) are the fluid equations of a star
system. For stars in a steady state, the pressure-like term ν⟨v²⟩ (density times mean-square
velocity) balances gravity.

- **In the disc plane:** v_c² = ⟨v_φ²⟩ − ⟨v_R²⟩(1 + d ln ν/d ln R + d ln⟨v_R²⟩/d ln R) + a tilt term.
  The ⟨v_R²⟩ term is the *asymmetric drift*: a population with more random motion rotates more
  slowly.
- **Vertically:** d(ν⟨v_z²⟩)/dz = νK_z + a tilt term, and Gauss's law turns the vertical force K_z
  into the surface density Σ(z) (Oort 1932; Kuijken & Gilmore 1989).
- **For far-off tracers:** the spherical version links the radial dispersion and the anisotropy
  β = 1 − σ_t²/σ_r² to the enclosed mass. Without full 3D velocities the mass and β are degenerate;
  Gaia's proper motions break the degeneracy.

**The escape speed** at the Sun is √(2|Φ(R0)|), and |Φ(R0)| = ∫ GM(<r)/r² dr from the Sun to the
edge, so it depends on all the mass beyond the Sun as well as inside.

- **The tail shape.** For a steady population the distribution of speeds near v_esc falls as
  (v_esc − v)^k (Leonard & Tremaine 1990).
- **The shape matters.** The fitted v_esc depends strongly on the assumed shape, and Grand et al.
  (2019) found the estimator 7% low in v_esc, and 20% low in mass, in simulated galaxies whose tails
  are not filled up to the edge.
- **"Escape"** means reaching twice the halo's r200 here, as in Deason et al. (2019); escaping to
  infinity takes 30–40 km/s more.

**The light-halo debate.** Since 2023, curves from Gaia DR3 and APOGEE have shown v_c falling by
~30 km/s between 19 and 26 kpc.

- **For a light halo:** read at face value, the fall implies a light, sharply bounded halo of
  ~2 × 10¹¹ M☉ (Jiao et al. 2023; Ou et al. 2024).
- **Against it:**
  - truncated tracer discs (Koop et al. 2024);
  - departures from equilibrium (5–20% in simulations);
  - correlated errors in the fits (Oman & Riley 2024);
  - the conflict with every other mass tracer, which this project quantifies.
- **Where things stand.** A 2026 review calls the Keplerian claim "plausible but systematically
  challenged" (Melchiorri & Ruchika 2026), and DESI DR2's halo stars favour M200 ≳ 10¹² M☉.

## Method

**Frame.** R0 = 8.122 kpc (GRAVITY 2018), z☉ = 20.8 pc, and solar velocity (12.9, 245.6, 7.78) km/s,
astropy's v4.0 defaults. The coordinate code is a numpy port of astropy's transformation, checked
against astropy itself. R0 and the solar motion are varied as systematics.

**Route 1 — rotation curve** (`rotation.py`, `rotation_run.py`).

- **Stars and cuts.** APOGEE DR17 giants (log g < 2.2, [α/M] < 0.12) with astroNN distances
  (σ_d/d < 25%), in a 60° wedge, |z| < 0.5 kpc or within 6° of the plane, and |v_z| < 100 km/s.
- **Moments.** Second moments ⟨v_R²⟩, ⟨v_φ²⟩ and ⟨v_R v_z⟩ in each ring, with each star's
  measurement variance (from Monte Carlo draws of its distance, proper motions and radial velocity)
  subtracted.
- **The Jeans equation.** Solved ring by ring with the tracer density ∝ exp(−R/3 kpc) and an
  exponential ⟨v_R²⟩(R) fitted to the rings.
- **Errors.**
  - Statistical: 200 bootstrap resamples per ring.
  - Systematic: 11 terms. Nine are vectors fully correlated across rings; the two sample splits
    enter each ring independently. The covariance is the statistical errors squared, plus the
    splits on the diagonal, plus the sum of the vectors' outer products.
- **Line fit.** Generalised least squares from 5 to 25 kpc with an intrinsic scatter.

**Route 2 — escape speed** (`escape.py`, `escape_fit.py`, `escape_run.py`).

- **The likelihood.** f(v) ∝ (v_esc,i − v)^k between v_min = 300 km/s and v_esc,i, convolved with
  each star's Gaussian speed error and normalised over the observable range.
- **v_esc with radius.** v_esc,i = v_esc(R0)(r_i/R0)^(−γ/2), with γ = 2v_c²/v_esc² (0.44) iterated
  once.
- **Grid.** The posterior is computed on a grid in (v_esc, k).
- **Variants.** 15 one-change variants; the "D19" mass model is Deason et al.'s Pouliasis et al.
  (2017) Model I baryons plus NFW (`d19model.py`).
- **Deason et al. rebuilt** (`escape_d19.py`): their cuts, fit, radial gradient and
  redraw-plus-bootstrap errors on Gaia DR2, with four distance treatments run in parallel. Our
  likelihood is fitted to the same stars, with speed errors from 300 of the redraws, and both
  methods are run on mock tails.

**Route 3 — tracers** (`tracers.py`, `jeans_sph.py`).

- **Velocities.** Monte Carlo draws of distance, proper motions and line-of-sight velocity give each
  tracer's Galactocentric (v_r, v_θ, v_φ) and its 3 × 3 measurement covariance. A 0.025 mas/yr
  floor is added for Gaia's correlated systematics (Vasiliev & Baumgardt 2021).
- **The model.** σ_r(r) follows from the spherical Jeans equation for tracer densities ∝ r^−3.5
  (clusters) and r^−2.5 (satellites).
- **Free parameters.** Constant β per population, and three free reflex velocities for tracers
  beyond 30 kpc.
- **What enters.** Only velocities given positions enter, so the tracers' spatial selection does not
  matter.

**Route 4 — local density** (`local_sample.py`, `vertical.py`, `local_run.py`).

- **The sample.** Gaia DR3 stars with parallax/error > 8 within 1.2 kpc of the Sun's axis and
  |z| < 2.5 kpc.
- **Dust.** Dereddened with the SFD map, scaled for an exponential dust layer with a 125-pc scale
  height, so that a star only partly above the dust gets part of the column.
- **Tracer boxes.** Red giants with M_G from −1 to 1.6 and BP−RP from 1.0 to 1.5; F dwarfs with M_G
  from 2.0 to 2.9 and BP−RP from 0.55 to 0.85.
- **Moments.** Density in 50-pc bins with effective volumes for the |b| > 20° cut; σ_z² and σ_Rz
  from stars with radial velocities, measurement errors removed.
- **The fit.** Smooth fits, then the Kuijken–Gilmore force law fitted over 0.2–1.6 kpc, plus the
  tilt and rotation-curve terms. North and south are fitted separately and combined.
- **Errors.** 100 bootstrap resamples, plus the systematics table in section 7.

**Joint fits** (`potential.py`, `halo_fit.py`, `joint_run.py`).

- **The mass model.** McMillan (2017)'s bulge, thin and thick discs and gas, rebuilt component by
  component with galpy's SCF and DiskSCF solvers. The two stellar discs' mass is scaled by f_disc,
  with a prior N(1, 0.1) in [0.6, 1.4]. To that is added a spherical halo: NFW, Einasto (α prior
  0.17 ± 0.05, or free in 0.05–5), Burkert, or generalised NFW.
- **The likelihood** sums the four routes:
  - the rotation curve with its full covariance plus a free intrinsic scatter;
  - the escape speed's posterior, with its prior divided out, for escape to twice the halo's r200;
  - the local density as a Gaussian;
  - the tracers.
- **Sampling.** emcee (Foreman-Mackey et al. 2013), 32 walkers × 5,000 steps, the first 1,500
  discarded. Autocorrelation times are 32–293 steps, so even the slowest fit has about 380 effective
  samples and most have about 1,000.

## Validation

| Check | Ours | Reference |
|---|---|---|
| Galactocentric transform, 3,000 random stars | positions within 2.5 × 10⁻¹⁴ kpc, velocities within 2.7 × 10⁻¹² km/s | astropy |
| server-side ADQL speed cuts | speed within 0.04 km/s, v_φ within 0.6 km/s | the same in numpy |
| McMillan (2017) potential, rebuilt | v_c within 0.0035 km/s from 3 to 50 kpc; Φ(R0) within 1 (km/s)² | galpy's McMillan17 |
| McMillan (2017) disc masses | to 2 × 10⁻⁴ | 2πΣ0R_d² |
| halo profiles (5 shapes) | mass, density and potential consistent | analytic |
| Einasto with Ou et al. (2024)'s parameters | r200 119.36 kpc, r_s 3.859 kpc, M0 0.616 × 10¹¹, ρ_DM 0.4468 GeV/cm³ | their 119.35, 3.86, 0.62, 0.447 |
| Deason et al.'s mass model, v_esc = 528 | M200 = 1.278 × 10¹² M☉ | their 1.29 ± 0.22 (Dutton & Macciò c) |
| Deason et al.'s sample, rebuilt on Gaia DR2 | 237 stars (halo-prior distances), 239 (1/parallax) | their "N ∼ 240" |
| Deason et al.'s escape speed, their recipe on their data | 521–574 km/s over four distance treatments | their 528 (+24/−25) |
| escape-speed estimators, 20 mock tails | ours 523 ± 4; Deason et al.'s 550 ± 5 (544 ± 5 without redraws) | injected 530 |
| halo-prior distances of the rebuild | mean and spread within 1.6 × 10⁻⁵ | direct integration |
| escape-speed fit, 4 mock tails | pulls −0.35, +0.74, −0.61, +0.07 | injected values |
| escape-speed fit, mock with a radial gradient | 529 (+14/−11) km/s; a constant-v_esc fit gives 569 | injected 530 |
| radial Jeans, mock disc | v_c within 0.44 km/s in 11 rings; Eilers et al.'s arithmetic −1.10 km/s at R0 | truth; predicted −1.09 |
| Eilers et al. (2019) rebuilt, 21,202 stars | median +0.23 km/s, rms 1.22 km/s | their Table 1 |
| vertical Jeans, mock disc | Σ(1.1 kpc) = 73.7 (N), 73.5 (S) M☉/pc² | truth 74.3 |
| isothermal sheet | sech² profile to 2 × 10⁻¹²; Σ = 2ρ0z0 | analytic |
| McKee et al.'s baryons in the slab model | Σ(1.1 kpc) = 43.9 M☉/pc² | their 43.8 |
| tracer likelihood, mock with an exact non-Gaussian DF | v_c 200.6 ± 0.4 (20 mocks of 3,000), β 0.504 ± 0.003 | 200, 0.5 |
| correlated rotation-curve likelihood | log L matches scipy's multivariate normal | scipy |
| dark-matter speed distribution | integrates to 1; Maxwellian limit exact | analytic |
| self-checks | 18 of 18 pass | `test_physics.py` |

## Data and credits

- **Gaia** (ESA; Gaia Collaboration, Vallenari et al. 2023), queried from the ESA archive in sky
  patches (`fetch_gaia.py`; a few hours in all):
  - **fast:** 320,517 DR3 stars with radial velocities (Katz et al. 2023) moving faster than
    250–300 km/s, with Bailer-Jones et al. (2021) distances;
  - **local:** 2,522,655 DR3 stars brighter than M_G = 3.2 near the Sun's vertical axis;
  - **fast_dr2:** 13,935 DR2 stars, the DR2 equivalent of *fast* (parallaxes better than 20%,
    within 3.5 kpc), plus three DR2 astrometric quality flags for the same stars, fetched by
    source_id, to rebuild Deason et al. (2019). Their distances follow McMillan's (2018) code
    (github.com/PaulMcMillan-Astro/GaiaRVStarDistances).
  - DR3 parallaxes are corrected with the zero point of Lindegren et al. (2021).
- **APOGEE DR17** (Abdurro'uf et al. 2022): 257,503 giants with log g < 2.5 via the SDSS SkyServer
  SQL service, including the Gaia EDR3 astrometry the survey attached. VizieR's copy was unreachable
  on 2026-12-10.
- **astroNN DR17** distances (Leung & Bovy 2019), 647 MB, from the SDSS science archive.
- **StarHorse DR17** distances (Queiroz et al. 2023), 289 MB, for comparison.
- **Hogg, Eilers & Rix (2019)** spectro-photometric parallaxes (Zenodo 1468053), to rebuild Eilers
  et al.
- **Globular clusters:** Holger Baumgardt's catalogue pages (orbits table): Vasiliev & Baumgardt
  (2021) proper motions, Baumgardt & Vasiliev (2021) distances, Baumgardt et al. (2019) velocities.
- **Satellites:** the Local Volume Database (Pace 2024), release v1.1.3.
- **Dust:** Schlegel, Finkbeiner & Davis (1998), HEALPix version from NASA LAMBDA.
- **Published rotation curves** from the papers' arXiv LaTeX sources: Eilers et al. (2019) Table 1,
  Ou et al. (2024) Table 1, Jiao et al. (2023) Table 3.
- **Baryons:** McMillan (2017) via galpy (Bovy 2015); the local census of McKee, Parravano &
  Hollenbach (2015).
- **The 21-cm curve** from project H2 (`../18-milky-way-rotation`).
- **Literature values** (`literature.py`) were checked against each paper's own text; the notes,
  including errors found in secondary quotations, are in `literature/`.
- **Software:** numpy, scipy, astropy, galpy, emcee (Foreman-Mackey et al. 2013), healpy and
  matplotlib.

Every download is recorded in `data/manifest.json` with its URL, time and SHA-256.

## Caveats and deviations from the plan

- **The escape-tail prior.** The escape speed's statistical error (±4 km/s) is much smaller than its
  dependence on the assumed tail shape (491 → 524 km/s), and the joint mass inherits it
  (0.84 → 1.04 × 10¹²).
  - Deason et al.'s k range comes from the Auriga simulations, but our stars prefer k ≈ 3.4, outside
    it.
  - Grand et al.'s (2019) bias (the estimator runs ~7% low in v_esc in simulations) also points
    upward.
  - We report both and do not choose.
- **The Deason et al. rebuild** uses the geometric part of their halo distance prior but not its
  luminosity term, which needs isochrones and would pull luminous stars closer. Its halo-prior value
  (574 km/s) is therefore probably high; plain 1/parallax distances give 521–554 km/s.
- **Radial-velocity quality.** The main cut (expected S/N ≥ 10, at least 10 transits; Roche et al.
  2024) is stricter than the S/N ≥ 5 used by Marchetti et al. (2022) and others, because faint stars
  with spurious 600–800 km/s velocities dominate the tail at S/N 5–10.
- **The rotation curve ends at ~20 kpc, not 25.** Beyond 20 kpc only 23 giants pass the cuts. The
  plan's "to ~25 kpc" is not reached, and the claimed fall beyond 19 kpc cannot be tested with our
  stars.
- **Distance scale.** astroNN's distances imply a Gaia parallax zero point of −23 µas for bright
  giants. Plausible values span −13 to −33 µas (±3% at 3 kpc), and Hogg et al.'s and StarHorse's
  distances sit 3–7% further, so the distances carry ±4%, which dominates the error at 20 kpc.
  StarHorse's distances, which behave as if no zero point were applied, give a curve 13 km/s
  higher at 20 kpc.
- **The local density's systematics** are dominated by the height range of the fit and the
  difference between red giants and F dwarfs. The Kuijken–Gilmore force law is bounded to ρ_h ≥ 0.
  Without that bound the northern fit ran to an unphysical, turning-over Σ(z), though Σ(1.1 kpc)
  changed by only 0.2 M☉/pc².
- **Round haloes only.** All haloes are spherical, so the 1.5σ gap between the local density
  (0.0143) and the halo's value at the Sun (0.0078) may hint at a flattened halo or extra mass in the
  disc. We do not fit either.
- **The LMC.**
  - The LMC group is removed from the tracers, and its pull is modelled only as a uniform mean
    velocity beyond 30 kpc. That is a first-order description; the real response varies with
    position and time.
  - Masses from tracers beyond ~50 kpc may partly include the LMC's own 1–2 × 10¹¹ M☉.
  - The escape speed is measured relative to a Galaxy in equilibrium, which the LMC disturbs.
- **Data access.** VizieR (CDS and its CfA mirror) was down for the APOGEE tables on 2026-12-10, so
  APOGEE came from SkyServer SQL instead. The content is the same DR17 tables.
- **Not done.** No interactive explorer page was built.

## Running it

```bash
cd astrophysics/79-milky-way-halo
python fetch_data.py          # every input, ~2.3 GB (the Gaia queries take a few hours; resumable)
python run.py                 # every analysis step (cached steps reused), the 10 figures and a summary
python run.py --force         # recompute every step (~1 h on 8 cores, mostly the 18 joint fits)
python run.py --check         # also run the 18 self-checks (~30 s)
python figures.py             # the figures alone (or e.g. python figures.py escape)
python test_physics.py        # the self-checks alone
```

You need the shared `.venv` with numpy, scipy, astropy, matplotlib, galpy, emcee and healpy. Once
`data/` is filled, everything runs offline. `data/` (downloads, caches, chains and logs, about
3.6 GB) is git-ignored.
