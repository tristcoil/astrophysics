# I13 — An intermediate-mass black hole in ω Centauri?

**Black holes come small (5–150 M☉, from dead stars) and supermassive (a million M☉
and up, in galaxy centres), but the middle of the range is nearly empty. In 2024
Häberle et al. ("H24") found seven stars racing through the core of ω Centauri faster
than the cluster's escape speed, pointing to a black hole of at least 8,200 M☉. Are
those stars really in the public Hubble catalogue? How heavy must the black hole be?
And could something else hold the stars in?**

This project works from the public catalogues and checks each step against the
published results.

- **The catalogue.** It starts from the 1,482,835 rows of oMEGACat II: Hubble proper
  motions (motions across the sky) of 1.4 million stars, measured over 20 years. It
  searches them blind for stars faster than the escape speed, with H24's own quality
  cuts rebuilt from their papers.
- **The fast stars.** How unlikely is the central crowd of fast stars by chance, and
  does the cluster's escape speed show up where there is no black hole?
- **The least mass.** For every trial position of the black hole, the mass that keeps
  all five well-measured fast stars bound; the position where that mass is lowest.
- **Kepler orbits.** A reimplementation of the grid posterior of Hénault-Brunet, Hayduk
  & Thompson (2026, "HB26"), who put each star on a bound orbit around one point mass.
  Every variant of their Table C1 is rerun.
- **All the stars.** Velocity-dispersion profiles from 611,000 proper motions and 25,000
  line-of-sight velocities (oMEGACat VI). Jeans models fit them with and without a black
  hole, and with and without an extended cluster of dark stellar remnants.
- **Alternatives.** A binary companion, ejected stars, a deeper cluster potential and a
  compact cluster of remnants, each tested with numbers.
- **The centre.** Published centres of ω Cen differ by up to 17″; how much does the
  answer move?
- **M–σ.** Where ω Cen's black hole would sit on the galaxies' relation of I1.

**The answers:**

- **The seven stars are there, and the excess is real.**
  - **Found blind.** With H24's cuts, exactly their seven stars (A–G) lie within 3″ of
    the centre above 62 km/s. Every proper motion, error, speed and radius agrees with
    their Extended Data Table 1 to the last printed digit. The same five (A, C, D, E, F)
    are more than 3σ above the cut; star A moves at **113.0 ± 1.1 km/s**.
  - **Not chance.** The field (20–90″) has 62 such stars (H24: 61), 0.0026 per arcsec².
    Five within 3″ would happen by chance with probability **1.6 × 10⁻⁸** (H24:
    1.7 × 10⁻⁸).
  - **The escape speed is real.** In the 3–10″ ring, only 2 of 2,088 stars are fast
    (H24: 1 of 2,090), where a Maxwellian with no escape speed would give 17–23. Inside
    3″ it is 5 of 221: something deepens the potential right at the centre.
- **The least mass is 8,086 M☉** (H24, as corrected: ~8,200). The best position is
  0.011″ from H24's. Stars A and C set it; without them it halves (4,068 M☉; H24:
  4,100). If the stars must be bound to the black hole alone, without the cluster's help
  (HB26's condition), it is **27,337 M☉**.
- **Kepler orbits give 4.48 (+1.23 −0.74) × 10⁴ M☉,** with 99% above 3.17 × 10⁴ (HB26:
  4.5 (+1.2 −0.7) × 10⁴, 99% above 3.2 × 10⁴). All 18 variants of their Table C1 match
  at the printed digits, positions included. Their radial-orbit row needs β = +0.5 in
  the prior: they quote the anisotropy at the stars, which their e < 0.99 cut lowers to
  +0.3.
- **The dispersion profile tells a different story, unless the remnants are ignored.**
  - **If mass follows light** (stars only), the profile needs a central mass of
    ~38,000–50,000 M☉ (no black hole is worse by Δχ² = 132), just what HB26 find, and
    what Noyola et al. found in 2008–2010.
  - **A dark cluster of stellar remnants fits better,** with no black hole at all: 8.6 ×
    10⁴ M☉ in a Plummer sphere of scale 0.81 pc (χ² = 62 for 72 degrees of freedom,
    against 84 for a black hole alone). Mass segregation predicts such a component:
    heavy remnants sink to the centre.
  - **With it, the best black hole is 18,900 M☉** (preferred over none by Δχ² = 5.0), and
    more than **36,000 M☉ is excluded at 3σ**. HB26's 45,000 is Δχ² = 23 worse; H24's
    8,200 and 21,100 are allowed. Bañares-Hernández et al. (2025, "BH25"), adding pulsar
    accelerations, set a tighter limit of 6,000 M☉.
- **Nothing else holds the stars in.**
  - **A companion** would need 230–1,100 M☉ to keep each star's orbit longer than the
    20-year baseline, and 3,700–39,000 M☉ to stay within the measured accelerations:
    an intermediate-mass black hole itself.
  - **Ejected stars** would need 0.004 ejections a year, 117 more fast stars at 20–90″
    than are seen, and would all move outward. Four of the five move *inward*.
  - **A deeper cluster potential** would need an escape speed of 113 km/s; our mass
    models give 67–77 km/s.
  - **A compact cluster of remnants** would have to be smaller than **0.035 pc (7,300 AU)**
    and would evaporate in ~9 million years if made of 10 M☉ black holes (100 Myr for
    white dwarfs), against a 12-billion-year-old cluster.
- **The centre matters, but only within an arcsecond.** Centres within 0.6″ of the
  standard one need 8,000–21,000 M☉. The kinematic centre of Noyola et al. (2010), 4.6″
  away, would need 124,000 M☉, which the dispersion profile rules out.
- **On M–σ, ω Cen's dispersion (16.3 km/s) predicts 5,500 M☉** with I1's fit to Kormendy &
  Ho (2013), give or take a factor 2. The least mass sits 0.17 dex above it, HB26's
  median 0.91 dex (3 times the scatter).

**Interactive:** [figures/omega_cen_explorer.html](figures/omega_cen_explorer.html) lets
you weigh the black hole yourself.

- **The map.** Drag the black hole around the seven stars, or move it with the arrow keys.
  The page gives the least mass that keeps every chosen star bound from there, and each
  star's share. The colours map that mass over the inner 5″, and ★ marks the lightest
  point (8,086 M☉, where the cones of A and C meet).
- **Controls.** The cluster's escape speed (0 means bound to the hole alone), the
  distance, which stars must stay bound, and the size of the dark mass, from a point to a
  Plummer cluster of 0.1 pc.
- **What else says how heavy.** For a point mass, the page tests the number against our
  two Jeans fits, H24, HB26 and BH25. The number is a least mass, so a test passes if it
  allows some mass at or above it. For a dark cluster, the page compares the mass with
  the Jeans limit at that size. It also shows how fast such a cluster would relax and
  evaporate if made of 20 or 10 M☉ black holes, neutron stars or white dwarfs.
- **Checked.** `explorer.py` runs the page's JavaScript under Node against the Python
  modules in 33 cases. The least masses agree to 2.5 × 10⁻⁷ for a point and 3 × 10⁻¹² for
  a dark cluster, the lightest positions to 0.0002″, and the binding stars exactly.
- **Private copy.** The page is published as a private artifact:
  https://claude.ai/artifact/Uuh84q5BsutB1BqgDqDm2N. It is built from
  `figures/omega_cen_explorer.html`, which `explorer.py` writes.

---

## Results

### 1. The centre of ω Centauri

![The centre of omega Centauri](figures/fig01_core_image.png)

The left panel shows the central 20″ × 20″ of the oMEGACat II stacked Hubble images
(F435W, F606W and F814W as blue, green and red). At ω Cen's distance, 5.43 kpc, 1″ is
0.026 pc or 5,430 AU. The right panel zooms into the inner 3″, where the seven fast
stars are: arrows show where each will be in 500 years. They do not stream away from a
common point; they mill about the centre in every direction, as stars around a black
hole should.

The marks show the centre of Anderson & van der Marel (2010, "AvdM10", from star counts),
the point where the black hole can be lightest (section 5), H24's MCMC position and
HB26's Kepler position. All lie within 0.8″ of each other. Noyola et al.'s kinematic
centre (the grey cross, left) is 4.6″ away.

### 2. Which stars count

![CMD](figures/fig02_cmd.png)

Crowded cores fake fast motions: a star blended with a neighbour can appear to jump
between epochs. H24 therefore kept only stars measured cleanly in many epochs, and only
cluster main-sequence stars (foreground stars show up off the sequence). We rebuilt their
cuts:

- **Astrometry.** At least 20 measurements used over a baseline of at least 20 years;
  fewer than 15% of the measurements rejected; a fit χ² below 10. The proper-motion
  error must be below 0.194 mas/yr after scaling by the square root of the reduced χ²
  (this is how Extended Data Table 1's errors are defined; the catalogue's are the formal
  ones).
- **Photometry.** Inside the dashed envelope of H24's Fig. 2, read from the vector paths
  of the published figure, in the "method 3" magnitudes suited to faint stars in crowds.

Result: 241,133 stars with proper motions within 90″ (H24: 241,133 exactly), 163,513 pass
the astrometric cuts and **157,143** are also inside the envelope (H24: 157,320; 0.11%
fewer). The fast stars (orange) are faint main-sequence stars, 20–24 mag, slightly less
massive than the Sun.

### 3. The blind search

![Fast stars](figures/fig03_fast_stars.png)

A proper motion µ (mas/yr) at distance d (kpc) is a speed v = 4.74 µ d km/s (4.74 km/s
is 1 AU per year). At 5.43 kpc the escape speed of 62 km/s is **µ = 2.4086 mas/yr**. Of
all stars of the clean sample within 90″, those above the cut:

| Star | ID | r (″) | µ (mas/yr) | v (km/s) | σ above the cut | H24 Ext. Data Table 1 |
|---|---|---|---|---|---|---|
| A | 532867 | 0.265 | 4.390 ± 0.044 | 113.0 ± 1.1 | 44.7 | identical |
| B | 475236 | 0.537 | 2.588 ± 0.159 | 66.6 ± 4.1 | 1.1 | identical |
| C | 1422379 | 0.870 | 3.687 ± 0.066 | 94.9 ± 1.7 | 19.4 | identical |
| D | 476492 | 0.886 | 3.027 ± 0.076 | 77.9 ± 2.0 | 8.1 | identical |
| E | 509644 | 1.333 | 2.702 ± 0.030 | 69.6 ± 0.8 | 9.8 | identical |
| F | 476467 | 2.408 | 2.620 ± 0.016 | 67.4 ± 0.4 | 13.5 | identical |
| G | 510061 | 2.506 | 2.571 ± 0.073 | 66.2 ± 1.9 | 2.2 | identical |

The right panel shows the surface density of fast stars (> 3σ above the cut) against
radius. It is flat at 20–90″ (62 stars, 0.00256 ± 0.00033 per arcsec²; H24: 61 and
0.0026 ± 0.0003), the level H24's model of Milky Way foreground stars predicts (60).
At that density 0.072 fast stars are expected within 3″ (H24: 0.074), and five or more
turn up with Poisson probability **1.6 × 10⁻⁸** (H24: 1.7 × 10⁻⁸). The excess rises
steeply inside 3″.

How robust is the list? Reruns of the search with other choices:

| Change | Fast within 3″ | > 3σ | Fast > 3σ at 20–90″ |
|---|---|---|---|
| as H24 | A–G | A C D E F | 62 |
| locally corrected proper motions (oMEGACat's `_corrected` columns) | A–G | A C D | 59 |
| distance 5.494 kpc (VI's kinematic distance) | A–G | A C D E F | 64 |
| escape speed 64.8 km/s (top of H24's N-body range) | A–G | A C D E F | 61 |
| escape speed 68 km/s (≈ our Jeans models) | A C D E | A C D | 56 |
| escape speed 55.4 km/s (vdMA10) | 10 stars | 8 | 187 |
| escape speed 55.4 km/s and distance 4.8 kpc (both vdMA10's) | A–G | A C D E F | 61 |
| "method 1" magnitudes | A D E F G + one new | A D E F | 59 |

Stars A, C and D survive everything except the photometry change, which moves C just
outside the envelope. E and F are robust only with the uncorrected proper motions (as
H24 used). At 55 km/s the cut falls into the cluster's own velocity tail and the field
fills with fast stars: the method needs the escape speed to be right. (At vdMA10's own
distance as well the cut is back at 2.43 mas/yr and nothing changes.)

### 4. The escape speed shows up in the ring

![Ring test](figures/fig04_ring_test.png)

Without a black hole, the escape speed is nearly the same at 3″ and at 10″ (the cluster's
potential is flat in its core). The ring between them is the control experiment. Its
2,088 stars (H24: 2,090) have a dispersion of 20.7 km/s, and a Maxwellian distribution
with no escape speed would put 23 of them above 62 km/s (17 with H24's 20 km/s; H24: 17).
**Only 5 are that fast, 2 of them by more than 3σ** (H24: 1 by 3σ; we also find ID 474150
at 63.8 ± 0.4 km/s, 6.3″ out, just above the cut). The velocity distribution is cut off
where escape sets in, as it should be. Inside 3″ the cut-off is not there: 7 of 221 stars
are fast, 5 by more than 3σ. The chance of the two regions having the same fraction of
> 3σ fast stars is p = 1.4 × 10⁻⁴ (one-sided Fisher test).

### 5. The least mass

![Minimum mass](figures/fig05_minimum_mass.png)

A star at distance r from a point mass M is bound if its speed is below the local escape
speed, v² < 2GM/r. We see only the sky components, a 2D speed v₂D ≤ v and a projected
radius r⊥ ≤ r, so any trial position of the black hole gives a lower bound on M. Two
versions:

- **Bound to the cluster (H24's corrected condition):** M > (v₂D² − v_esc,cl²) r⊥ / 2G.
  The cluster's own potential (escape speed v_esc,cl = 62 km/s) does part of the work.
- **Bound to the black hole alone (HB26's eq. 13):** M > v₂D² r⊥ / 2G.

Each star gives a cone M_i(x, y) around itself; the black hole must sit where the highest
cone is lowest (left panel). That minimax point is the least mass:

| | Ours | Published |
|---|---|---|
| least mass, H24 condition | **8,086 M☉**, 0.34″ W and 0.23″ N of the AvdM10 centre | ~8,200 at 0.011″ from ours (H24 Author Correction) |
| the cones at H24's published position | 8,185 | ~8,200 |
| ... at H24's original (pre-correction) position, 0.33″ | 8,797 | — |
| without the two most constraining stars (A and C) | 4,068 | 4,100 (H24) |
| bound to the black hole alone | **27,337 M☉** | below 2 × 10⁴ no position binds all five (HB26) |
| at HB26's position: H24 condition; alone, star A; alone, star F | 15,867; 22,702; 30,511 | 1.6 × 10⁴; 2.3 × 10⁴; 3.0 × 10⁴ (HB26) |
| at H24's MCMC position: H24 condition; alone | 27,868; 39,872 | 2.8 × 10⁴; 4.0 × 10⁴ (HB26) |

The answer leans on two inputs (right panel):

- **The escape speed.** 10,800 M☉ at vdMA10's 55.4 km/s, 7,600 at 64.8, 7,000 at 68,
  5,500 at 76, and zero once only star A is faster than the cluster's escape speed
  (above star C's 94.9 km/s). Our Jeans models give 67–77 km/s (section 9), so
  ~5,300–7,100 M☉ is the least mass in our own mass models.
- **The distance.** Speeds and radii both scale with d, so the bound-alone mass scales as
  d³ (18,900 M☉ at 4.8 kpc). With H24's condition the fixed 62 km/s makes it steeper
  still: 4,590 M☉ at 4.8 kpc, 6,700 at 5.2 kpc, 8,500 at 5.494 kpc.

### 6. Kepler orbits: the posterior of HB26, rebuilt

![Kepler posterior](figures/fig06_kepler_posterior.png)

HB26 go further: each star is a test particle on a bound Kepler orbit around one point
mass. For a trial mass, black-hole position and parallax, a star's orbit is fixed by its
3D position and velocity. Two of the six numbers are unknown: the offset along the line
of sight z and the line-of-sight velocity u (except for stars E and F, which have MUSE
velocities). The posterior integrates over them:

- **Priors.** Periods uniform from 10 to 5 × 10⁵ yr, thermal eccentricities below 0.99,
  random orientations and phases. In phase space this prior is a closed formula
  (HB26 appendix B).
- **Accelerations.** H24 measured each star's acceleration (all consistent with zero);
  orbits that accelerate too much are penalised.
- **Selection.** Each star was *found* because it is fast. Dividing by the fraction of
  the prior population faster than 62 km/s on the sky conditions on that; without it,
  every star votes for a heavier black hole.
- **The grid.** A coarse lattice (0.1″ steps over ±3″, 32 masses) finds where the
  posterior lives, and a fine one (0.05″, 72 masses from 1.5 × 10⁴ to 10⁵ M☉, three
  parallaxes) computes it. Our (z, u) integral is semi-analytic: for each z the allowed
  velocities form an energy window (the period limits) cut by a quartic (the
  eccentricity limit).

Result: **M = 4.48 (+1.23 −0.74) × 10⁴ M☉, 99% above 3.17 × 10⁴** (HB26: 4.5 (+1.2 −0.7) ×
10⁴, 3.2 × 10⁴), at (+47, +444) mas east and north of the AvdM10 centre (HB26: +50,
+440). The prior stops at 10⁵ M☉ (HB26, following H24); the posterior density there is
1.9% of its peak (HB26: "about 2%").

### 7. Every variant of the Kepler fit

![Kepler variants](figures/fig07_kepler_variants.png)

Every row of HB26's Table C1, plus two of ours (median, 68% range and 99% lower bound in
10⁴ M☉; black-hole offsets east and north of the AvdM10 centre in mas):

| Variant | Ours | 99% > | Offset (mas) | HB26 | 99% > | Offset (mas) |
|---|---|---|---|---|---|---|
| baseline: A C D E F, ρ ∝ r⁻³ᐟ² | 4.48 (+1.23 −0.74) | 3.17 | (+47, +444) | 4.5 (+1.2 −0.7) | 3.2 | (+50, +440) |
| without A | 4.02 (+1.38 −0.70) | 2.84 | (+347, +594) | 4.0 (+1.4 −0.7) | 2.8 | (+350, +590) |
| without C | 4.88 (+1.65 −0.95) | 3.22 | (+56, +395) | 4.9 (+1.6 −0.9) | 3.2 | (+60, +400) |
| without D | 5.12 (+1.69 −0.99) | 3.36 | (−287, +400) | 5.1 (+1.7 −1.0) | 3.4 | (−290, +400) |
| without E | 4.64 (+1.45 −0.83) | 3.19 | (−59, +430) | 4.6 (+1.4 −0.8) | 3.2 | (−60, +430) |
| without F | 4.27 (+1.51 −0.88) | 2.78 | (−135, +327) | 4.3 (+1.5 −0.9) | 2.8 | (−130, +330) |
| with B | 4.22 (+1.02 −0.63) | 3.11 | (+148, +388) | 4.2 (+1.0 −0.6) | 3.1 | (+150, +390) |
| with G | 4.57 (+1.08 −0.67) | 3.34 | (−24, +509) | 4.6 (+1.1 −0.7) | 3.3 | (−20, +510) |
| with B and G | 4.37 (+0.93 −0.59) | 3.28 | (+71, +478) | 4.4 (+0.9 −0.6) | 3.3 | (+70, +480) |
| no line-of-sight velocities | 4.72 (+1.40 −0.83) | 3.25 | (+98, +471) | 4.7 (+1.4 −0.8) | 3.3 | (+100, +470) |
| no accelerations | 4.32 (+1.05 −0.65) | 3.15 | (−26, +285) | 4.3 (+1.0 −0.6) | 3.2 | (−30, +280) |
| density ρ ∝ r⁻¹ | 4.18 (+1.07 −0.64) | 3.06 | (+10, +395) | 4.2 (+1.1 −0.6) | 3.1 | (+10, +390) |
| density ρ ∝ r⁻⁷ᐟ⁴ | 4.72 (+1.37 −0.81) | 3.26 | (+70, +471) | 4.7 (+1.4 −0.8) | 3.3 | (+70, +470) |
| more circular orbits (β ≈ −0.3 at the stars) | 4.69 (+1.33 −0.80) | 3.26 | (−1, +409) | 4.7 (+1.3 −0.8) | 3.3 | (0, +410) |
| more radial orbits (β ≈ +0.3 at the stars: input +0.5) | 4.16 (+1.04 −0.63) | 3.05 | (+124, +494) | 4.2 (+1.0 −0.6) | 3.1 | (+120, +490) |
| more radial orbits, input β = +0.3 (+0.16 at the stars) | 4.28 (+1.11 −0.68) | 3.10 | (+95, +476) | – | – | – |
| periods below 2.5 × 10⁵ yr | 4.54 (+1.26 −0.75) | 3.20 | (+62, +454) | 4.5 (+1.3 −0.8) | 3.2 | (+60, +450) |
| periods below 10⁶ yr | 4.45 (+1.21 −0.73) | 3.15 | (+37, +438) | 4.4 (+1.2 −0.7) | 3.2 | (+40, +440) |
| uniform mass prior | 4.70 (+1.44 −0.84) | 3.22 | (+36, +442) | 4.7 (+1.4 −0.8) | 3.2 | (+40, +440) |
| no selection correction | 6.22 (+2.21 −1.58) | 3.54 | (−5, +434) | 6.2 | 3.5 | – |

**All 18 rows match** HB26's printed digits in median, 99% bound and position. Five
values sit within 25 M☉ or 0.5 mas of a rounding boundary: without C, north +394.6
against +400; without F, east −135.0 against −130; no line-of-sight velocities, 99%
bound 3.249 against 3.3; periods below 10⁶ yr, 4.452 against 4.4 and 3.148 against 3.2.
The 68% widths match too, except three on a rounding edge (+1.653, +1.452 and +1.051
against +1.6, +1.4 and +1.0).

**HB26 quote the anisotropy where the stars are.** To make the orbits more radial or
more circular, they weight the eccentricities by (1 − e²)^−β. Their prior also drops
orbits with e ≥ 0.99, the most radial ones, so the anisotropy that the prior population
actually has at the stars is lower than β, and that is the value they quote (their
appendix B). We measured it from 24 million prior orbits, in shells at the five stars'
distances from HB26's black hole: β = −0.3 gives −0.33, but β = +0.3 gives only +0.16,
and +0.30 takes β = +0.5. Their radial row matches with β = +0.5. With +0.3 it does not:
the median is 4.28 against 4.2 and the black hole sits 25 mas west of theirs. Even the
"isotropic" baseline is slightly tangential there (−0.07).

The fast stars alone want a heavy black hole. Every variant of Table C1 keeps the 99%
lower bound between 2.8 and 3.4 × 10⁴ M☉ (3.5 without the selection correction), 3.4
to 4.2 times the least mass of section 5. The difference is the cluster: HB26's model
asks every star to be bound to the black hole alone, and the probability is spread over
orbits, not concentrated at the minimum.

### 8. How fast all the stars move

![Dispersion profiles](figures/fig08_dispersion_profiles.png)

A black hole should make *all* the stars near the centre move faster, not only seven.
oMEGACat VI (Häberle et al. 2025, "VI") flags the clean member stars and adds 25,000
MUSE line-of-sight velocities. We measured the dispersions ourselves, in VI's bins
(611,000 proper motions in all, 105,000 inside 100″; 6,100 velocities inside 100″):

- **Proper motions** (the locally corrected ones VI used): the radial and tangential
  dispersions in 40 logarithmic bins. Our star counts equal VI's in every bin and the
  dispersions agree to a median ratio of **0.9992**.
- **Line-of-sight velocities:** 29 bins, with a rotation term; median ratio to VI
  **0.9994**.
- **The kinematic distance:** the same stars' dispersion in km/s and in mas/yr gives
  d = σ_LOS / (4.74 σ_PM) = **5,504 ± 61 pc** inside 100″ (VI: 5,494 ± 61). The 10 pc
  difference is VI's printed constant 210.51, which should be 1000/4.74047 = 210.95.

Each fitted quantity is a root-mean-square velocity, because Jeans models predict second
moments. The tangential one includes the small mean rotation (consistent with zero
inside 100″) and the line-of-sight one the rotation amplitude.

The models (lines) are fitted to the bins inside 100″. Mass following the light alone
(grey dashed) cannot reproduce the rise inside 30″. An extended dark cluster (green)
can, with no black hole. Orange lines force black holes of 8,200, 21,100 and 45,000 M☉
into the dark-cluster model; the heaviest overshoots the inner bins.

### 9. What the dispersion profile allows

![Chi-square against black-hole mass](figures/fig09_chi2_black_hole_mass.png)

**The Jeans model.** The model is spherical, with constant anisotropy β (β > 0: more
radial than tangential orbits). Jeans' equation,
d(ν σ_r²)/dr + 2β ν σ_r²/r = −ν G M(r)/r², turns a tracer density ν(r) and an enclosed
mass M(r) into σ_r(r). Projection gives the three measured profiles.

- **Mass components.** Stars that follow the light (mass free), a point mass on a grid,
  and optionally a Plummer sphere of dark remnants (mass and scale free).
- **Tracer.** BH25's fit to the light profile.
- **Distance.** Every fit also fits the distance, since proper motions and line-of-sight
  velocities only agree at the right one.

Per model family, the fit with no black hole, the best black hole and the 3σ limit
(Δχ² = 9 above the best):

| Model | χ² (no BH) / dof | d (kpc) | Best M_BH (M☉) | 3σ upper limit | Δχ² of 45,000 M☉ (HB26) |
|---|---|---|---|---|---|
| mass follows light, isotropic | 452.6 / 75 | 5.39 | 49,700 | 60,000 | +3.3 |
| mass follows light, constant β (+0.16) | 216.0 / 74 | 5.23 | 37,700 | 48,800 | +3.9 |
| same, cusp in the tracer (γ = 0.05) | 234.9 / 74 | 5.23 | 37,700 | 48,900 | +3.7 |
| **+ dark cluster (baseline)**, β = +0.06 | **62.2 / 72** | 5.33 | **18,900** (Δχ² 5.0) | **35,700** | **+23.1** |
| isotropic + dark cluster | 85.2 / 73 | 5.40 | 24,900 | 42,400 | +12.1 |
| dark cluster, distance prior 5.43 ± 0.05 | 64.0 / 72 | 5.38 | 21,700 | 36,600 | +21.7 |
| dark cluster, bins inside 50″ only | 42.0 / 54 | 5.28 | 16,500 | 43,800 | +9.7 |
| dark cluster, cusp in the tracer | 62.4 / 72 | 5.34 | 21,700 | 36,100 | +23.5 |

Without the dark cluster, a black hole of 38,000–50,000 M☉ is the only way to steepen
the profile, and the fits find one (no black hole: Δχ² = 132–337). But the baseline dark
cluster, **8.6 × 10⁴ M☉ with a Plummer scale of 0.81 pc**, fits better than the best black
hole of the mass-follows-light model (χ² 62.2 against 83.6, one more parameter). The two
are nearly degenerate at the centre; only the shape of the rise tells them apart.

BH25 found the same kind of component, heavier and larger (2–3 × 10⁵ M☉ with a scale of
1.5–2.2 pc at 5.2 kpc). Their tighter 6,000 M☉ limit comes from a different analysis:
the GravSphere Jeans code with a more flexible mass model, plus the pulsars' spatial
distribution and the line-of-sight accelerations of five pulsars near the centre (Dai et
al. 2023), which favour a heavier, more extended dark component.

The models also give the cluster's central escape speed. Without a black hole it is
67–77 km/s across the families (71.1 in the baseline; 70.0 to the tidal radius rather
than to infinity). That is 8–24% above the 62 km/s of H24's N-body models; BH25 also
found ~10% more.

### 10. Every constraint at once

![Mass constraints](figures/fig10_mass_constraints.png)

- **Lower limits from the fast stars:** 8,086 M☉ with the cluster's help, 27,337 bound to
  the black hole alone. H24's MCMC (which also used accelerations) gave 21,100 at 99%;
  the Kepler posterior gives 3.2 × 10⁴ at 99%.
- **Upper limits from the dispersion profile:** 35,700 M☉ at 3σ in our baseline;
  van der Marel & Anderson (2010, 4.8 kpc) 18,000; BH25 6,000.

The fast stars and our dispersion profile overlap at 8,000–36,000 M☉ with H24's condition
and at 27,000–36,000 with HB26's. HB26's Kepler median lies above our 3σ limit, and BH25's
limit lies below even the least mass (though only just, with the 67–77 km/s escape speed
of our mass models: 5,300–7,100 M☉). Something has to give. The candidates are the
escape speed (it sets the least mass, section 5), the remnants' distribution (it sets the
upper limits) and the assumption that every fast star is on a bound Kepler orbit.

### 11. Alternatives to one black hole

![Alternatives](figures/fig11_alternatives.png)

**A companion.** Each star could be orbiting a nearby dark object rather than the
cluster's centre. Its motion is straight over the 20-year baseline, so the orbital
period must be longer than ~20 years. At speed v that needs M = v³P/2πG ≥ 230 (F) to
1,100 M☉ (A). Staying within the measured accelerations (3σ) needs 3,700 (D) to 39,000 M☉
(A). Either way, the companion is an intermediate-mass black hole.

**Ejection.** The stars could be unbound, flung out of the centre and seen in passing.
Keeping five within 3″ needs **0.0040 ejections per year** (H24: 0.004). They would leave
**117 fast stars at 20–90″** (H24: 117) on top of the ~60 foreground stars, where 62 are
seen in all. It would empty ω Cen's 10 million stars in 2.5 Gyr (H24: 2.5).

- **Slowing down doesn't save it.** Climbing out of the cluster's potential slows them
  only slightly (A 113 → 112 km/s at 90″, F 67.4 → 65.2), so all would still count.
- **The directions are wrong (right panel).** Ejected stars move away from the centre
  (angle near 0°). From the AvdM10 centre only C does (51°); A, D, E and F move inward
  (108–173°). The same holds from H24's and HB26's positions.

**A deeper cluster potential.** With no central mass at all, the cluster's escape speed
would have to exceed 113 km/s (star A). Our mass models give 67–77 km/s.

**A compact cluster of remnants** (left panel). A Plummer sphere of mass M and scale a
deepens the potential by GM/√(r² + a²). Binding the stars then needs
M > (v₂D² − v_esc,cl²) √(r⊥² + a²) / 2G, minimised over the cluster's position. That is
8,100 M☉ for a → 0, 12,700 at 0.012 pc and 63,000 at 0.06 pc. The Jeans fits allow
about 36,000 M☉ on top of the extended dark cluster at small scales, so **a must be below
0.035 pc (7,300 AU)** at 3σ (0.031 at 2σ; 0.022 pc if the stars must be bound to the dark
cluster alone).

Such a cluster cannot last. At the largest allowed scale it holds 36,800 M☉ at a
half-mass density of 4.4 × 10⁷ M☉/pc³. Stars of equal mass exchange energy in encounters
on the relaxation time t_rh (Spitzer's formula), and the fraction of a Maxwellian above
the escape speed (twice the RMS speed) is 0.0074. So the cluster loses its members in
~135 t_rh (Binney & Tremaine 2008; Maoz 1998 used the same argument against dark
clusters in galaxy nuclei):

| Made of | Members | t_rh | Evaporates in | Core collapse (~15 t_rh) |
|---|---|---|---|---|
| black holes, 20 M☉ | 1,800 | 37,000 yr | 5 Myr | 0.6 Myr |
| black holes, 10 M☉ | 3,700 | 66,000 yr | **9 Myr** | 1.0 Myr |
| neutron stars, 1.4 M☉ | 26,000 | 0.35 Myr | 48 Myr | 5 Myr |
| white dwarfs, 0.6 M☉ | 61,000 | 0.74 Myr | 100 Myr | 11 Myr |

All are tiny fractions of the cluster's 12 billion years. A cluster compact enough to
bind the stars would long since have evaporated or collapsed, very likely into a black
hole.

### 12. The centre

![Centres](figures/fig12_centres.png)

Published centres of ω Cen range over 17″: its core is large and nearly flat, so the
centre is hard to pin down. The least mass if the black hole sits exactly at each:

- **Within 0.8″** (AvdM10's star counts, Goldsbury et al. 2010, Baumgardt's database,
  H24's and HB26's positions): 8,000–28,000 M☉ with H24's condition, 30,000–40,000 bound
  alone.
- **Noyola et al. (2010)'s kinematic centre, 4.6″ away:** 124,000 M☉. Their earlier
  centre (Noyola, Gebhardt & Bergmann 2008, 12.3″, also after AvdM10's guide-star
  correction): 330,000. Older centres (van Leeuwen et al. 2000; Harris 1996):
  420,000–450,000.

The fast stars themselves locate the black hole to within ~0.5″, and the masses the
distant centres need are ruled out by the dispersion profile. The centre was also at the
heart of the debate of 2008–2010. Noyola et al.'s isotropic models found black holes of
4.0 × 10⁴ (2008) and 4.7 × 10⁴ M☉ (2010; 3.0–5.2 × 10⁴ depending on the centre), as our
mass-follows-light models do; AvdM10's proper motions about their own centre gave only
upper limits.

### 13. ω Cen on the M–σ relation

![M-sigma](figures/fig13_m_sigma.png)

Galaxies' central black holes follow M ∝ σ^4–5, where σ is the velocity dispersion of
the stars around them (I1). ω Cen is thought to be the stripped nucleus of a dwarf galaxy
the Milky Way swallowed, so does it follow suit?

Its luminosity-weighted line-of-sight dispersion inside the half-light radius (287″ =
7.56 pc) is **σ_e = 16.3 km/s**. I1's refit of Kormendy & Ho (2013; slope 4.37, scatter
0.29 dex), extrapolated far below the galaxies' range, predicts **5,500 M☉**, give or take
a factor 2.
van den Bosch (2016)'s steeper fit predicts 320.

| Mass | M☉ | Above KH13 (dex) | In units of the scatter |
|---|---|---|---|
| least mass (H24 condition) | 8,086 | +0.17 | 0.6 |
| our Jeans best (dark cluster) | 18,900 | +0.54 | 1.8 |
| our 3σ upper limit | 35,700 | +0.81 | 2.8 |
| HB26's Kepler median | 45,000 | +0.91 | 3.1 |

A black hole at the least mass would sit on the relation; HB26's would be an outlier by 3σ.
Whether a relation fitted to galaxies should hold for a stripped nucleus is another
question.

## Background, in brief

- **The missing middle.** Stellar-mass black holes (LIGO–Virgo–KAGRA, X-ray binaries)
  reach ~150 M☉; supermassive ones (galaxy centres) start at ~10⁵ M☉. Intermediate-mass
  black holes would be the missing link: possible seeds of the supermassive ones, and
  expected in dense star clusters. Very few candidates are convincing.
- **ω Centauri** is the Milky Way's most massive globular cluster: about 4 million M☉
  (Baumgardt's database: 3.9 million; our fits 3.5 million in stars plus the dark
  component), 10 million stars, 5.4 kpc away. Its spread of ages and chemistry suggests it is the
  core of a dwarf galaxy torn apart by the Milky Way.
- **Escape speed.** A star escapes if its kinetic energy beats the potential energy:
  v² > 2|Φ|. At ω Cen's centre the stars alone give ~62–77 km/s (model-dependent). A star
  moving faster must be held by extra mass, or it will leave the central 3″ within about
  1,200 years.
- **Proper motions.** Hubble has imaged ω Cen's core repeatedly for more than 20 years.
  Tracking each star's position over that time gives motions to ~0.01 mas/yr: in a year,
  a star shifts by the width of a hair seen from 2,000 km.
- **Projection.** Hubble sees motion across the sky, not along the line of sight, and
  distance from the centre across the sky, not in depth. Both make the true speed larger
  and the true distance larger: the first raises the mass needed, the second lowers it.
  That is why the least mass is a lower limit only once it is minimised over the
  black hole's position.
- **Jeans models** treat the stars as a gas whose "pressure" (the velocity dispersion)
  balances gravity. The anisotropy β describes the shape of the velocity distribution;
  more radial orbits (β > 0) raise the dispersion seen in projection near the centre, so
  β and a central mass trade off.
- **Mass segregation.** Two-body encounters share energy, so heavy objects (white dwarfs,
  neutron stars, stellar black holes) sink to the centre. In ω Cen this builds a
  centrally concentrated dark component that imitates part of a black hole's signal.
- **Two-body relaxation** sets how fast a cluster of N stars of mass m in radius r
  forgets its initial orbits: t_rh ∝ N^½ r^3/2 / (m^½ ln N). A tiny cluster of heavy
  objects relaxes fast, evaporates as members are kicked above the escape speed, and its
  core collapses. That is why a dark cluster can't replace a black hole if it has to
  be compact.

## Method

| Step | Module | What it does |
|---|---|---|
| downloads | `fetch_data.py` | Zenodo files (MD5-checked), byte-range cut-outs of the stacked images, arXiv sources, the Author Correction, BH25's tracer file, Baumgardt's table; SHA-256 manifest |
| catalogue | `catalog.py` | oMEGACat II columns → memory-mapped arrays; pixel → sky offsets; H24's quality and CMD cuts |
| fast stars | `faststars.py` | blind search, significance above the cut, density profile, field level, Poisson and Fisher tests, robustness reruns |
| least mass | `minmass.py` | the cones of both binding conditions, minimax (grid + Nelder–Mead), every published centre, escape speed and distance scans |
| Kepler | `kepler.py` | HB26's grid posterior: closed-form orbit prior, (z, u) integral, Gauss–Hermite proper-motion and parallax nodes, selection correction, two-stage lattice, all variants, the prior's anisotropy at the stars |
| dispersions | `dispersion.py` | Pryor & Meylan (1993) likelihood fits in VI's bins, rotation, kinematic distance |
| Jeans | `jeans.py` | spherical constant-β Jeans equation, projection, per-unit-mass kernels, least-squares fits over d, M⋆, β, the dark cluster and M_BH, limits, escape speeds |
| alternatives | `alternatives.py` | companion, ejection, deeper potential, compact dark cluster and its evaporation |
| literature | `literature.py`, `literature/` | every published number used, with where it was read; H24's CMD envelope read from their figure |
| figures | `figures.py`, `plotstyle.py` | the 13 figures (PNG and SVG) |
| explorer | `explorer.py`, `explorer_core.js`, `explorer_template.html` | the interactive page: a JavaScript port of the least-mass and dark-cluster arithmetic, checked under Node against `minmass.py` and `alternatives.py` |
| checks | `run.py` → `data/results.json` | the comparisons with the literature quoted here |

Constants and choices (distance 5.43 kpc, escape speed 62 km/s, centres, cuts) are in
`config.py`.

## Validation

| Check | Ours | Published |
|---|---|---|
| stars with proper motions within 90″ | 241,133 | 241,133 (H24) |
| clean main-sequence sample within 90″ | 157,143 | 157,320 (H24) |
| the seven fast stars: µ, error, v, r | all identical | H24 Ext. Data Table 1 |
| stars > 3σ above the cut | A C D E F | A C D E F (H24) |
| field level at 20–90″ | 62 stars, 0.00256 /arcsec² | 61, 0.0026 (H24) |
| chance of the central five | 1.6 × 10⁻⁸ | 1.7 × 10⁻⁸ (H24) |
| 3–10″ ring: stars; fast | 2,088; 2 | 2,090; 1 (H24) |
| least mass and position | 8,086 M☉, 0.011″ from H24's | ~8,200 (H24, corrected) |
| ... without A and C | 4,068 | 4,100 (H24) |
| bound alone at HB26's position (A, F) | 22,702, 30,511 | 2.3, 3.0 × 10⁴ (HB26) |
| Kepler baseline | 4.48 (+1.23 −0.74) × 10⁴, 99% > 3.17 × 10⁴ | 4.5 (+1.2 −0.7), 3.2 (HB26) |
| Kepler variants: median, 99% bound, position | 18 of 18 at the printed digits (5 on a rounding edge) | HB26 Table C1 |
| no selection correction | 6.22, 3.54 × 10⁴ | 6.2, 3.5 × 10⁴ (HB26) |
| anisotropy at the stars, input β = −0.3 and +0.5 | −0.33, +0.30 | ≈ −0.3, +0.3 (HB26) |
| proper-motion dispersion profile | ratio 0.9992, same counts in all 40 bins | VI |
| line-of-sight dispersion profile | ratio 0.9994 | VI |
| kinematic distance | 5,504 ± 61 pc | 5,494 ± 61 (VI) |
| ejection rate; fast stars it implies at 20–90″ | 0.0040 /yr; 117 | 0.004; 117 (H24) |
| explorer's JavaScript, 33 cases | masses to 2.5 × 10⁻⁷, positions to 0.0002″, same binding stars | `minmass.py`, `alternatives.py` |
| self-checks | 41 of 41 pass | `test_physics.py` |

The self-checks (`python test_physics.py`, ~4 s) test against independent answers:

- **Units.** 4.74 km/s per (mas/yr · kpc), G and the pc/(km/s) time unit against astropy;
  the 62 km/s cut.
- **Jeans machinery.** A Plummer sphere's line-of-sight profile against the exact formula
  (to 0.013%); isotropic models give equal radial, tangential and line-of-sight profiles;
  a point mass with β = +0.3 and −0.4 against the Gamma-function formulae (0.007%); the
  escape speed against direct quadrature.
- **Least mass.** A two-star case solved by hand; a Plummer cluster shrinking to a point;
  H24's orbital periods below 10 years.
- **Statistics.** Poisson tails, the Maxwellian fraction 0.00738, Spitzer's t_rh with
  astropy constants, a fake-star dispersion fit, HB26's orbit prior against Monte Carlo
  for three density slopes.
- **Kepler integral.** The numerical (z, u) integral used by the non-baseline priors
  against the analytic one, for all five stars (5 × 10⁻⁹ in log I, including E and F,
  whose MUSE likelihoods are a few km/s wide); a 4× finer quadrature changes it by
  0.002.
- **Catalogue traps.** Row = ID, the 7,739 empty rows, the cut counts, the scaling of the
  errors by √χ², pixel against sky offsets.

## Data and credits

- **oMEGACat II** (Häberle et al. 2024, ApJ 970, 192; Zenodo 11104046): the astrometric
  catalogue (448 MB; 1,482,835 rows, 1,395,781 with proper motions) and the F606W and
  F814W photometry (249 MB each). Also the central ±10″ of the four stacked images, read
  by HTTP byte range (1 MB each of 1.6 GB files).
- **oMEGACat VI** (Häberle et al. 2025, ApJ 983, 95; Zenodo 14978551): corrected proper
  motions, MUSE line-of-sight velocities (from oMEGACat I, Nitschai et al. 2023) and the
  member/quality selections (261 MB), plus VI's own profiles for comparison.
- **H24:** Häberle et al. 2024, Nature 631, 285, from the arXiv v2 source (Extended Data
  tables are PDFs in the tarball), and the Author Correction (Nature 634, E1), read from
  Europe PMC's full text. The correction fixes the printed binding condition (a typo: "the
  error was in description, only") and the right ascensions of the least-mass and MCMC
  positions.
- **HB26:** Hénault-Brunet, Hayduk & Thompson 2026, arXiv:2612.05975 (December 2026).
- **BH25:** Bañares-Hernández et al. 2025, A&A 693, A104 (arXiv:2408.00939v6); the tracer
  profile from their GitHub repository (`Ocen_p0best.txt`).
- **Centres:** Anderson & van der Marel 2010 (Table 6 also lists the older ones);
  Goldsbury et al. 2010; Noyola, Gebhardt & Bergmann 2008; Noyola et al. 2010; Baumgardt's
  globular cluster database (version 4), which also gives the 62.2 km/s escape speed and
  the 7.56 pc half-light radius.
- **van der Marel & Anderson 2010** (ApJ 710, 1063): the earlier proper-motion Jeans
  limits.
- **I1** (`32-m-sigma-relation`): the M–σ fits and the Kormendy & Ho (2013) table.

Every file's URL, size, SHA-256 and retrieval time is in `data/manifest.json`. The
download is ~1.3 GB.

## Caveats and deviations from the plan

- **The Jeans models are simple.** Spherical, one constant anisotropy, no rotation in the
  dynamics (rotation enters only as a second moment), one Plummer dark component. ω Cen
  rotates and is slightly flattened. Our 36,000 M☉ limit is a model-dependent number,
  six times BH25's, which used pulsar accelerations and a more flexible mass model.
- **The tracer is the light, not our stars.** The density ν(r) is BH25's fit to the
  surface brightness, used for every velocity sample. The stars with measured velocities
  are a brightness-limited subset whose own density profile may differ slightly (mass
  segregation).
- **The outer profile is not fitted.** Beyond 100″ the tangential dispersion falls faster
  than any constant-β model allows (fig. 8): the orbits become more radial outward.
  Fitting inside 50″ only gives a 3σ limit of 43,800 M☉.
- **The inner bins are thin.** The five innermost proper-motion bins hold ~100 stars
  each and the innermost line-of-sight bins 50: the black-hole signal rests on few
  stars.
- **The escape speed is the weak point of the least mass.** H24's 62 km/s comes from
  N-body models; our Jeans models give 67–77 km/s, which would lower the least mass to
  ~5,300–7,100 M☉. A faster escape speed also lowers the significance of E and F.
- **The proper motions are relative.** oMEGACat measures motions relative to the
  cluster, so solid-body rotation across the sky cannot be measured; it does not affect
  dispersions.
- **E and F depend on the proper-motion version.** With the locally corrected proper
  motions (which VI uses for the dispersions) only A, C and D stay more than 3σ above the
  cut. H24 used the uncorrected ones for the fast stars.
- **Star A's proper motion.** H24's main text gives 4.41 ± 0.08 mas/yr; their Extended
  Data Table 1 gives 4.390 ± 0.044, which matches the catalogue and the quoted
  113.0 ± 1.1 km/s. The plan quoted the main text.
- **H24's least-mass offset.** The corrected Methods sentence still says the position is
  "only 0.3″ away" from the AvdM10 centre. The corrected coordinates are 0.41″ away (as is
  our minimax point); the original ones were 0.33″.
- **The data plan changed.** The plan listed oMEGACat I for the MUSE velocities; oMEGACat
  VI carries them matched to the proper motions, with the team's quality flags, so it
  was used instead. The download is ~1.3 GB, not 0.5–1 GB. The fast-star search covers
  90″ (to measure the field), not 20″.
- **Additions to the plan.** HB26's Kepler posterior appeared in December 2026 and was
  added in full, as were the alternatives and M–σ.
- **HB26's anisotropy inputs are inferred.** They print only the anisotropy at the
  stars. β = −0.3 and +0.5 are the inputs that give their −0.3 and +0.3 there, and with
  them both rows match; but they are our reading, not numbers HB26 state.
- **Fixed along the way.**
  - **Line-of-sight rotation in sparse bins.** Fitting a rotation amplitude in the
    innermost line-of-sight bins (a few dozen stars) inflated it to ~9 km/s. Since the
    Jeans models need only the second moment, the RMS velocity is now fitted directly.
  - **One dark component cannot test a compact cluster.** A single Plummer sphere had to
    hold both the extended remnants and any compact cluster, and the "allowed" region
    came out empty. The compact component is now added on top of the fitted extended one.
  - **Crash-safe caches.** The Kepler grids (hours) are written atomically, so an
    interrupted run never leaves a half-written file that would be reused.
  - **A narrow likelihood between quadrature nodes.** The density-slope and anisotropy
    variants integrate over the line-of-sight velocity numerically. For E and F, whose
    MUSE velocities are known to 3–4 km/s inside an allowed range of ~200 km/s, twelve
    Gauss–Legendre nodes per interval mostly missed the peak. Their log-likelihoods were
    off by up to 0.36, which moved those variants by up to 0.07 × 10⁴ M☉ and 17 mas and
    pushed two of them off HB26's printed digits. The intervals now break at the measured
    velocity every 3σ, and a self-check holds the numerical integral to the analytic one
    (5 × 10⁻⁹ in log I). Checking only the masses had let this through; the Table C1
    check now compares the positions too.
- **VI's constant.** Their kinematic distance uses 210.51 for 1000/4.74; the correct
  value is 210.95, which explains their 0.2% lower distance.

## Running it

```bash
cd astrophysics/80-omega-centauri-black-hole
python run.py               # fetch what is missing (~1.3 GB the first time), every analysis
                            # step, the 13 figures, the explorer, data/results.json and a summary
python run.py --force       # recompute the dispersion profiles, Jeans models and Kepler
                            # summary (the per-star Kepler grids are always reused)
python run.py --check       # also run the 41 self-checks (~4 s)
python fetch_data.py        # downloads only
python figures.py 5 9       # redraw single figures
python explorer.py          # rebuild the page and check its JavaScript against the Python
python test_physics.py      # the self-checks alone
```

You need the shared `.venv` with numpy, scipy, astropy, matplotlib and requests, and
Node.js for the explorer's check. The first run takes about 6 hours on 10 threads of a
busy 16-core machine, almost all of it the 56 Kepler grids (set `I13_THREADS`, default
8); the slowest are the five density and anisotropy variants of E and F, ~20 minutes
each. The dispersion profiles and the Jeans models take ~5 minutes each. After that a
rerun takes about a minute and everything runs offline. `data/` (downloads, caches,
results, logs) is git-ignored. I1's results are optional: without them fig. 13 is
skipped.
