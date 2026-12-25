# C8 — What is inside a neutron star?

**A neutron star packs one and a half Suns into a ball about 24 km across. What is the matter in
its core like? How stiff is it, how heavy can such a star get, and how big is it? And what do
pulsar glitches, sudden spin-ups, say about the superfluid thought to fill the star's crust?**

This project solves Einstein's equations for a static star (the Tolman–Oppenheimer–Volkoff, or
TOV, equations). It does this for Oppenheimer & Volkoff's 1939 free neutron gas and for 22 modern
equations of state, and tests each against three kinds of measurement:

- the heaviest pulsar weighed by radio timing;
- the tides in the gravitational waves of GW170817;
- the radii that NICER measures from X-ray hot spots, as analysed by each of the two teams that
  work on NICER's data.

It then fits a four-parameter equation of state to all the data at once by nested sampling. There
are eight data scenarios, each changing one choice, and the results are compared with seven
published fits.

The second half uses the 737 glitches of the Jodrell Bank Glitch Catalogue. It looks at the two
populations of glitch sizes, Vela's glitches every three years, the clockwork glitches of PSR
J0537−6910, and the share of the spin-down that glitches give back. Combined with the fitted
stars, that share tests whether the crust's superfluid alone can power the glitches.

**The answers:**

- **Free neutrons are not enough.** A star of free neutrons (Oppenheimer & Volkoff 1939) can
  weigh at most **0.710 M☉**, with a radius of 9.16 km. Real neutron stars weigh up to 2.1 M☉, so
  the repulsion between nucleons at short range must hold them up.
- **Two tests cut the 22 models to 11.**
  - **The heaviest pulsar.** J0740+6620 weighs 2.08 ± 0.07 M☉, which rules out 5 models that cannot
    reach that mass.
  - **The tides of GW170817.** 8 models are too stiff for them.
  - **What survives.** All 11 survivors are soft-to-medium nucleonic models with
    R1.4 = 10.4–12.6 km.
  - **Sound speed.** Read strictly, 6 of the 11 let sound move faster than light in the centre of
    their heaviest star, though barely for MPA1.
- **The radius of a 1.4 M☉ star depends on which team's NICER analyses you use.**
  - **The fit.** It uses GW170817 plus either team's latest results for 4–5 pulsars:
    - with the X-PSI team's results, R1.4 = **11.32 +0.85/−0.53 km**;
    - with the Illinois–Maryland team's results, R1.4 = **12.39 +0.96/−1.16 km** (90%).
  - **The split.** In 2021, with two pulsars each, the teams were only 0.3 km apart (12.15 and
    12.48 km). X-PSI's newer analyses of J0437, J0614 and J1614 find compact stars of 10.1–11.4 km.
    Illinois–Maryland's J0437 is 14.1 km.
  - **Against published fits.** For the same data our medians are within 0.05–0.33 km of each
    team's own published equation-of-state fits.
- **The maximum mass.** M_TOV = **2.14 +0.16/−0.15 M☉** (X-PSI) or **2.21 +0.23/−0.21 M☉**
  (Illinois–Maryland). This is 0.06–0.10 M☉ above the 2026 papers, whose low-density priors from
  nuclear theory we do not use.
- **GW170817 alone, as LIGO/Virgo did it, gives R1.4 = 11.14 +1.80/−0.82 km** (their result:
  11.9 ± 1.4 km).
  - **Why we differ.** The difference is in the prior, not the data. Drawing equations of state
    from their prior and weighting them by our likelihood gives 12.03 km (10.67–13.24).
  - **Pressure.** At twice nuclear density the pressure is 2.3 +3.0/−1.0 × 10³⁴ dyn/cm², against
    their 3.5 +2.7/−1.7.
- **Sound inside is fast.** In every one of the 4000 posterior draws of every data scenario, sound
  in the heaviest star travels faster than c/√3. That is the limit for very dense, weakly
  interacting quark matter. The median of the fastest sound is 0.95c (X-PSI fit).
- **Glitches come in two sizes.** The catalogue holds 713 sized glitches of ordinary pulsars. A
  mixture model prefers two groups, centred on Δν/ν = 3.5 × 10⁻⁹ and 9.8 × 10⁻⁷.
  - **Vela.** It has had 21 large glitches since 1969, one every **2.76 ± 1.02 yr**. Together they
    give back **1.63%** of its spin-down.
  - **J0537−6910.** Its wait until the next glitch grows with glitch size: **5.21 ± 0.23 days per
    µHz**, plus 22 d (published: 5.17 and 22.8).
  - **Across 82 pulsars.** Glitches return **1.29 ± 0.19%** of the spin-down (published: 1.2 ± 0.1%).
- **Can the crust alone power Vela's glitches?**
  - **Without entrainment, yes.** The crust superfluid must hold at least 1.60% of the star's
    moment of inertia. In our fitted 1.4 M☉ stars it holds 2.0% (X-PSI) or 2.8%
    (Illinois–Maryland), so the condition is met with probability 0.93 and 0.99.
  - **With entrainment, no.** If the crust lattice makes the free neutrons act ~5 times heavier
    ("entrainment"), the crust must hold 8.2%. Only stars lighter than about 0.55–0.68 M☉ (median)
    have crusts that big. No neutron star that light is securely known, so the core's superfluid
    must take part.

**Interactive:** [figures/neutron_star_explorer.html](figures/neutron_star_explorer.html) lets
you build a neutron star yourself.

- **Controls.** Four sliders set the equation of state: the pressure at 1.85 times nuclear
  density and the stiffness of three density ranges. You can also pick a named model or the best
  fit of any scenario.
- **What it computes.** Your browser solves the whole family of stars in about 25 ms. The page shows
  the mass–radius curve against either team's NICER regions, GW170817 and J0740. It scores the
  three tests and causality, and draws the star's layers to scale. It also compares the crust's
  share of the moment of inertia with Vela's two requirements and plots pressure against density.
- **Private copy.** The page is published as a private artifact:
  https://claude.ai/artifact/1FdEryiBV4QwfzJRhjszPv. It is built from
  `figures/neutron_star_explorer.html`, which `explorer.py` writes.

## Results

### 1. From 1939 to now: why neutron stars need nuclear forces

![Mass–radius curves from 1939 to now](figures/fig01_ov1939_to_now.png)

In 1939 Oppenheimer and Volkoff treated a neutron star as a gas of free neutrons, held up only by
the Pauli principle. Our solver gives the same maximum mass, **0.710 M☉**, at a radius of
**9.16 km**. Their Table I lists 9.5 km for that radius. A separate integration in radius (in the
self-tests) agrees with ours to 1 m, so the 0.3 km difference lies with the 1939 numbers.

Thirteen of the nuclear equations of state that Read et al. (2009) catalogued are shown, and all
are much stiffer. The
nucleons repel each other at short range, which pushes the maximum mass to 1.5–2.8 M☉. Each curve
runs from light, large stars at the bottom right to its heaviest star at the top. Stars past that
point collapse into black holes.

The grey band is J0740+6620's 2.08 ± 0.07 M☉. The wedge at top left is out of bounds for every
causal equation of state: no star is more compact than R = 2.82 GM/c² (Koranda et al. 1997).

### 2. All the constraints on one plot

![NICER regions of both teams, GW170817 and J0740](figures/fig02_all_constraints.png)

Each panel shows the latest NICER analysis of each pulsar by one team, as 68% and 95% regions. The
regions are smoothed (kernel density estimates) from the teams' released posterior samples.

| Pulsar | Mass (M☉) | X-PSI radius (km) | Illinois–Maryland radius (km) |
|---|---|---|---|
| J0030+0451 | 1.4 | 12.68 +1.31/−1.05 (Kini+2026) | 13.01 +1.26/−1.06 (Miller+2019) |
| J0740+6620 | 2.07 | 12.49 +1.28/−0.89 (Salmi+2024) | 12.92 +2.09/−1.13 (Dittmann+2024) |
| J0437−4715 | 1.42 | 11.36 +0.95/−0.63 (Choudhury+2024) | 14.12 +1.37/−2.24 (Miller+2026) |
| J0614−3329 | 1.44 | 10.29 +1.01/−0.86 (Mauviard+2025) | 11.16 +1.61/−1.27 (Miller+2026b) |
| J1614−2230 | 1.94 | 10.05 +1.26/−0.86 (Mauviard+2026) | — |

All of these are 68% intervals, read from the samples. All match the papers to within 0.01 km.

NICER measures radius from the shape of the X-ray pulse. That shape also depends on the assumed
shape of the hot spots, which is why the two teams differ most for J0437 (2.8 km). For J0030,
X-PSI's own earlier runs ranged from 11.7 to 14.4 km depending on the spot model (Vinciguerra et
al. 2024).

The box is LIGO/Virgo's 11.9 ± 1.4 km for GW170817's two stars, over their masses of
1.17–1.60 M☉. Solid curves pass both the mass test and the tidal test; dashed curves fail at
least one.

### 3. Which models survive

![Scorecard of 20 equations of state](figures/fig03_scorecard.png)

The models and their tests:

- **Mass test.** A model fails if J0740 has less than a 5% chance of being lighter than the model's
  heaviest star.
- **Tidal test.** A model fails if its Λ̃ for GW170817's chirp mass and a mass ratio of 0.87 lies
  outside LIGO/Virgo's 90% interval, 70–720.
- **Failing the mass test:** free neutrons, PAL6, FPS, GNH3, BGN1H1 and PS.
- **Failing the tidal test:** MS1, H4, GNH3, ALF2, PS, DD2, SkI2 (both crusts) and free neutrons.
- **Not shown in the figure:** SLy4, which gives the same stars as SLy, and two crust swaps that
  change R1.4 by less than 12 m.

The 11 that pass both tests, with how well each fits NICER (SLy4 and the SLy230a crust swap give
the same stars as SLy and SLy230a, so they are left out):

| Model | M_TOV (M☉) | R1.4 (km) | Λ1.4 | Fastest sound | Δln L, X-PSI | Δln L, Illinois–Maryland |
|---|---|---|---|---|---|---|
| WFF1 | 2.13 | 10.41 | 150 | ✗ 1.187c | −4.23 | −5.13 |
| APR | 2.19 | 11.35 | 248 | ✗ 1.153c | −0.04 | −1.68 |
| APR4 | 2.21 | 11.43 | 261 | ✗ 1.159c | **0** | −1.41 |
| SLy (= SLy4) | 2.05 | 11.73 | 298 | ✓ 0.987c | −1.62 | −2.14 |
| BSk20 | 2.16 | 11.74 | 319 | ✗ 1.063c | −0.85 | −1.36 |
| SLy230a | 2.10 | 11.85 | 330 | ✓ 0.949c | −1.34 | −1.54 |
| ENG | 2.24 | 12.05 | 385 | ✗ 1.085c | −1.42 | −0.77 |
| MPA1 | 2.46 | 12.47 | 485 | ✗ 1.008c | −2.75 | **0** |
| BSk21 | 2.27 | 12.59 | 520 | ✓ 0.966c | −3.19 | −0.22 |

How to read the table:

- **Δln L** is each model's log-likelihood under that team's scenario (its NICER data, GW170817
  and, for Illinois–Maryland, J1614's radio mass), relative to the best model.
- **What the gaps mean.** A gap of 2.3 means the data are 10 times less likely. X-PSI's data
  prefer the compact APR4 (11.4 km), Illinois–Maryland's the larger MPA1 (12.5 km).
- **Fastest sound** is the largest sound speed anywhere inside the heaviest star.

The ✗ marks need care, because tables are interpolated:

- **APR, APR4 and WFF1.** Their sound speed passes c only near the centres of their heaviest stars.
  Akmal, Pandharipande & Ravenhall noted this for APR in 1998.
- **MPA1.** It is over by 0.8% just below its centre. Centred differences between table rows give
  0.99c.
- **ALF2.** It also fails the tidal test, and it has a jump in its LALSuite table at the
  quark-matter transition. Between rows 95 and 96 the pressure rises 58% while the energy density
  rises 0.6%. That sends the interpolated sound speed to 1.5c, where Read et al. list 0.64c.
- **The strict reading.** We keep the strict verdict (maximum of the interpolated table) and flag
  these cases. The figures do not use causality.

### 4. A Bayesian fit: the radius of a neutron star

![Posterior bands of R(M)](figures/fig04_posterior_mr.png)

The model is Read et al.'s piecewise polytrope:

- **Crust and core.** SLy's crust, then three pieces in the core where pressure rises as density to
  a power Γ₁, Γ₂ and Γ₃. The pieces join at 5.0 × 10¹⁴ and 10¹⁵ g/cm³.
- **Free parameters.** Four numbers: log p₁, the pressure at the first joint, and Γ₁–Γ₃.
- **Priors and sampling.** The priors are flat. Every equation of state must keep sound slower than
  light up to the centre of its heaviest star. Each scenario is sampled with dynesty (nested
  sampling, 500 live points). Its 4000 posterior draws are each solved again for the full family
  of stars.

| Scenario | Data | R1.4 (km, 90%) | M_TOV (M☉, 90%) | Λ1.4 |
|---|---|---|---|---|
| gw_lvk | GW170817, M_TOV ≥ 1.97, sound up to 1.1c (as LIGO/Virgo) | 11.14 +1.80/−0.82 | 2.12 +0.31/−0.14 | 241 +320/−80 |
| gw_j0740 | GW170817 + J0740's radio mass | 11.60 +1.74/−0.99 | 2.16 +0.24/−0.15 | 299 +380/−108 |
| xpsi_2021 | X-PSI J0030 + J0740 (2021), GW170817, J0348 | 12.15 +1.16/−1.07 | 2.21 +0.23/−0.16 | 399 +274/−164 |
| im_2021 | Illinois–Maryland J0030 + J0740 (2021), GW170817, J0348 | 12.48 +1.05/−1.09 | 2.23 +0.24/−0.19 | 473 +275/−214 |
| **xpsi_now** | X-PSI, 5 pulsars, + GW170817 | **11.32 +0.85/−0.53** | **2.14 +0.16/−0.15** | 267 +151/−61 |
| **im_now** | Illinois–Maryland, 4 pulsars, + GW170817 + J1614's radio mass | **12.39 +0.96/−1.16** | **2.21 +0.23/−0.21** | 439 +261/−203 |
| xpsi_now_stammler | as xpsi_now, with Stammler+2026's J0437 (11.34 ± 0.40 km) | 11.37 +0.54/−0.48 | 2.14 +0.15/−0.14 | 274 +94/−62 |
| xpsi_now_normpop | as xpsi_now, pulsar masses spread evenly from 1 M☉ to M_TOV | 11.28 +0.83/−0.52 | 2.10 +0.17/−0.13 | 259 +136/−57 |

What the scenarios show:

- **Since 2021 the two teams have moved apart.** The X-PSI answer fell by 0.8 km, pulled by the
  compact J0437, J0614 and J1614. The Illinois–Maryland answer moved by 0.1 km.
- **Stammler's J0437 tightens the X-PSI fit.** It adds XMM-Newton, NuSTAR and Hubble data, and it
  narrows the X-PSI result to ±0.5 km without moving it.
- **The mass-spread prior.** Spreading pulsar masses evenly up to M_TOV penalises high maximum
  masses, and lowers M_TOV by 0.04 M☉.

![Published fits against ours](figures/fig06_compare_published.png)

| Published fit | Level | R1.4 published | R1.4 ours | M_TOV published | M_TOV ours |
|---|---|---|---|---|---|
| LIGO/Virgo 2018, spectral | 90% | 11.9 ± 1.4 | 11.14 +1.80/−0.82 | — | — |
| Raaijmakers+2021 (X-PSI 2021) | 95% | 12.33 +0.76/−0.81 | 12.15 +1.34/−1.20 | 2.23 +0.14/−0.23 | 2.21 +0.27/−0.18 |
| Miller+2021 (Illinois–Maryland 2021), piecewise polytrope | 68% | 12.56 +0.45/−0.40 | 12.48 +0.62/−0.61 | — | — |
| Legred+2021 (Illinois–Maryland 2021), Gaussian process | 90% | 12.56 +1.00/−1.07 | 12.48 +1.05/−1.09 | 2.21 +0.31/−0.21 | 2.23 +0.24/−0.19 |
| Mendes+2026 (X-PSI now) | 95% | 11.65 +0.93/−0.63 | 11.32 +1.01/−0.63 | 2.06 +0.18/−0.11 | 2.14 +0.20/−0.17 |
| Stammler+2026 (their J0437) | 95% | 11.52 +0.66/−0.50 | 11.37 +0.69/−0.56 | 2.04 +0.13/−0.10 | 2.14 +0.18/−0.17 |
| Miller+2026 (Illinois–Maryland now), Gaussian process | 68% | 12.44 +0.44/−0.53 | 12.39 +0.57/−0.67 | 2.15 +0.23/−0.13 | 2.21 +0.14/−0.13 |

Each of our rows uses the same NICER results at the same credible level.

- **Radii.** Ours are 0.05–0.33 km smaller than the NICER-based published fits.
- **Maximum masses.** Ours range from 0.02 M☉ lower to 0.10 M☉ higher.
- **Why the X-PSI-side fits differ.** Raaijmakers, Mendes and Stammler tie the low-density part to
  chiral effective field theory, a calculation from nuclear forces. Our flat priors allow soft
  matter at low density and stiff matter higher up, which makes small, heavy stars. Mendes et al.
  also add J2124−3358 and a quiescent X-ray binary.

**GW170817 alone: why we get 0.76 km less than LIGO/Virgo.**

- **Is it the likelihood or the prior?** To find out, `lvk_prior_check.py` scans 16 million draws
  of LIGO/Virgo's own spectral equation of state for 8000 that pass their adiabatic-index check. Of
  those, 818 also pass their causality and M_TOV ≥ 1.97 cuts. We weight these by our GW170817
  likelihood.
- **The answer is the prior.** The weighted radius is **12.03 km (10.67–13.24, 90%)**, which matches
  their 11.9 ± 1.4. So our likelihood agrees with theirs, and the 0.76 km comes from the
  piecewise-polytrope prior.
- **Rebuilding their samples.** Our rebuild of their 2396 released equation-of-state samples
  reproduces their stars to 6 m in radius and 0.6% in Λ.

### 5. Pressure inside the star

![Pressure against density](figures/fig05_pressure_density.png)

The same fits seen as pressure against density:

- **GW170817 alone.** Our band and LIGO/Virgo's overlap above nuclear density.
- **At twice nuclear density.** We find 2.3 +3.0/−1.0 × 10³⁴ dyn/cm², against their
  3.5 +2.7/−1.7 × 10³⁴ (90%).
- **Adding NICER.** X-PSI gives 2.6 +1.6/−0.9 × 10³⁴ and Illinois–Maryland 4.3 +2.3/−2.1 × 10³⁴.
- **Our wider band at low density.** It comes from where the first core polytrope meets SLy's
  crust, anywhere from 5 × 10¹² to 4 × 10¹⁴ g/cm³. LIGO/Virgo's models instead follow SLy up to
  half of nuclear density.
- **The heaviest star's centre.** It reaches **1.73 +0.22/−0.21 × 10¹⁵ g/cm³** (X-PSI), 6.2 times
  nuclear density, or 1.56 × 10¹⁵ (Illinois–Maryland).
- **Sound speed.** In every draw, sound somewhere inside travels faster than c/√3, as Bedaque &
  Steiner (2015) argued it must in stars of 2 M☉. The fastest sound has c_s² = 0.90 +0.09/−0.21 c² (X-PSI) and
  0.85 +0.14/−0.29 c² (Illinois–Maryland).

### 6. Glitches come in two sizes

![Glitch sizes](figures/fig07_glitch_sizes.png)

Pulsars slow down smoothly, but now and then one spins up abruptly: a glitch.

- **The sample.** The Jodrell Bank Glitch Catalogue lists 737 glitches in 226 pulsars. Leaving out
  magnetars and glitches with no measured size, 713 remain.
- **Two groups.** The Bayesian information criterion prefers a mixture of two Gaussians in
  log(Δν/ν). They are centred on 3.5 × 10⁻⁹ (54%) and 9.8 × 10⁻⁷ (46%). Espinoza et al. (2011)
  found the same two overlapping peaks in 315 glitches.
- **Absolute sizes.** In Δν instead of Δν/ν the criterion prefers three components, with the large
  glitches at 19 µHz (Espinoza et al.: "around 25 µHz").
- **Completeness.** Small glitches hide in the timing noise of noisy pulsars, so the left side of
  the histogram is incomplete.

### 7. Vela glitches every three years

![Vela's glitches](figures/fig08_vela.png)

Vela has had 26 glitches since 1969.

- **How often.** The 21 large ones (Δν/ν > 10⁻⁷) come every **2.76 ± 1.02 yr**, the last on 29 April
  2024. Dunn et al. (2023) wrote "approximately every 900 days".
- **What they return.** Summed, they give back a fraction **G = 1.63%** of the spin-down the star
  would otherwise have accumulated.
- **Against Link et al. (1999).** They measured the activity over 1969–1996 from 13 glitches, as
  (6.44 ± 0.19) × 10⁻⁷ per year, giving G = 1.4%. The catalogue has 14 glitches in that window,
  and a fit to them gives 7.0 × 10⁻⁷, 9% higher. We could not trace the difference.
- **Which window we use.** Our conclusions use all 26 glitches, which agree with Delsate et al.'s
  (2016) 1.62 ± 0.03%.

### 8. J0537−6910: the bigger the glitch, the longer the wait

![J0537−6910](figures/fig09_j0537.png)

The fastest-spinning young pulsar has glitched 68 times since 1999.

- **The law.** The wait until its next glitch grows with the size of the last one:
  **5.21 ± 0.23 days per µHz, plus 21.9 ± 4.6 days** (r = 0.94).
- **Published values.** Antonopoulou et al. (2018) found 5.17 and 22.8 from 45 glitches. Ho et al.
  (2026) found 5.0 and 24.
- **Both eras.** The RXTE glitches and the NICER glitches give the same slope (5.35 ± 0.28 and
  4.94 ± 0.45).
- **The picture.** A reservoir refills at a steady rate and empties part of itself at each glitch.

### 9. Glitch activity across the population

![Glitch activity against spin-down](figures/fig10_glitch_activity.png)

The data are the 95 pulsars with at least two glitches.

- **What glitches return.** Pooled over spin-down rates from 10⁻¹⁴ to 3.2 × 10⁻¹¹ Hz/s, glitches
  return **1.29 ± 0.19%** of the spin-down (82 pulsars). Fuentes et al. (2017) found 1.2 ± 0.1%.
- **Exceptions.** The Crab returns only a few times 10⁻⁵. J0537−6910 returns 0.87%.

### 10. Is the crust's superfluid enough?

![Crust share of the moment of inertia](figures/fig11_superfluid.png)

**The requirement.** If the pinned superfluid sits in the inner crust, the crust must hold enough
of the moment of inertia to supply Vela's 1.63% (Link et al. 1999). That means
I_crust/I ≥ G/(1 + G) = 1.60%.

**Entrainment raises it.** Bragg scattering off the crust's nuclei "entrains" the free neutrons,
making them act about 5.1 times heavier (Chamel 2012; Delsate et al. 2016). The requirement then
rises to 8.2%.

**How we measure the crust.** Our TOV solver gives the crust's share for every posterior draw and
every mass. We keep the draws whose crust–core pressure lies within nuclear models (≤ 0.65 MeV/fm³),
which is 94% (X-PSI) and 83% (Illinois–Maryland) of them. The reason is a quirk of piecewise
polytropes: they can make the crust too thick (see Caveats).

| | X-PSI fit | Illinois–Maryland fit |
|---|---|---|
| crust share at 1.4 M☉ (90%) | 1.96 +1.24/−0.39 % | 2.80 +2.59/−0.93 % |
| P(crust holds 1.60%) | 0.93 | 0.99 |
| P(crust holds 8.2%) | 0.000 | 0.0003 |
| heaviest star whose crust holds 8.2% (median, 90%) | 0.55 +0.30/−0.05 M☉ | 0.68 +0.45/−0.16 M☉ |

**Without entrainment, the crust can do it.** For most stars Link et al.'s 1999 picture works.

**With entrainment, only stars below about 0.6–0.7 M☉ could.** This matches Chamel's (2013) "M <
0.6 M☉ for the softest EoS" and Delsate et al.'s "at most M ≃ 0.66 M☉". The lightest securely
measured neutron stars weigh about 1.2 M☉, so either the core's superfluid takes part or entrainment is weaker than
the band-structure calculations say. Carreau et al. (2019) argue that maximal entrainment does not
fit present nuclear physics.

The right panel shows the same fits against the published analytic limits:

- Link et al.'s R ≥ 3.6 + 3.9 M;
- Chamel's entrained R ≥ 8.51 + 5.23 M.

## Background, in brief

**Equation of state.** The relation between pressure and density of the matter. A *stiff* equation
of state resists compression: its pressure rises steeply, so its stars are larger and can be
heavier. A *soft* one makes small, light stars.

**The TOV equations** are hydrostatic balance in general relativity: pressure against gravity,
where pressure itself also gravitates. Each central density gives one star. The sequence of stars
traces a mass–radius curve that ends at the maximum mass M_TOV, beyond which a star collapses.

**Nuclear density.** Nuclear saturation density, n = 0.16 nucleons/fm³ or 2.7–2.8 × 10¹⁴ g/cm³, is
the density inside heavy nuclei. The centres of the heaviest neutron stars reach 5–7 times that.
That regime cannot be made in a laboratory, which is why the stars are used to probe it.

**Tidal deformability Λ = (2/3) k₂ (Rc²/GM)⁵** measures how much a star is stretched by its
companion's gravity.

- **Typical values.** About 300 for a 1.4 M☉ star of 12 km; it scales roughly as R⁶.
- **What the waves measure.** A mass-weighted mix of the two stars' values, Λ̃, through the speed-up
  of the last orbits.
- **What is measured precisely.** The chirp mass, 1.186 M☉, is measured to better than 0.1%; the
  mass ratio only loosely. So an equation of state predicts a curve of Λ̃ against the mass ratio, not a single
  number.

**NICER radii.** Millisecond pulsars have hot spots at their magnetic poles.

- **What the pulse encodes.** As the star spins, gravity bends the spots' light (this depends on
  M/R), and the fast rotation Doppler-boosts it (this depends on R). The X-ray pulse shape
  therefore carries both mass and radius.
- **Spot shapes.** The results depend on the assumed spot shapes. Two teams analyse the same
  photons with different codes and spot models: X-PSI, led from Amsterdam, and Illinois–Maryland.

**Causality.** The speed of sound, c_s = √(dp/dε), cannot exceed the speed of light. This alone
limits compactness: no star can be smaller than R = 2.82 GM/c².

**Glitches and superfluidity.**

- **Pinned vortices.** In the inner crust, neutrons drip out of nuclei and become superfluid. A
  rotating superfluid carries its spin in quantised vortices, which pin to the crystal lattice.
- **Storing spin.** As the crust slows, the pinned superfluid keeps spinning faster and stores
  angular momentum.
- **The glitch.** When the vortices unpin, the superfluid hands that angular momentum to the crust
  within minutes.
- **The size of the reservoir.** Averaged over many glitches, the reservoir must supply the
  spin-ups we see. That fixes its minimum share of the moment of inertia.

## Method

| Step | Module | What it does |
|---|---|---|
| Download | `fetch_data.py` | 78 files (1.40 GB), each logged with URL, size, SHA-256 and time; resumable; Zenodo rate limit respected |
| Equations of state | `eos.py` | free neutron Fermi gas (exact); LALSuite tables at a pinned commit (2- and 9-column formats); piecewise polytropes built as LALSuite does, on Read et al.'s SLy crust fit; uniform density for tests |
| Read et al. 2009 | `read2009.py` | Table III repeated for all 34 models, from the tables and from their fit parameters |
| Stars | `tov.py` | TOV in Lindblom's (1992) pseudo-enthalpy, with the tidal Love number (Hinderer 2008), the moment of inertia (Hartle 1967), the crust's share of it and the baryon mass. RK4 with grid nodes on every kink of the equation of state; numba-compiled. Causality is checked just below every kink, where sound is fastest |
| NICER | `nicer.py` | 16 released posterior sample sets as weighted Gaussian kernel density estimates on a 400 × 400 grid; published medians checked |
| GW170817 | `gw170817.py`, `lvk_prior_check.py` | low-spin PhenomPNRT samples. The prior on Λ̃ implied by flat Λ₁ and Λ₂ is divided out exactly (checked against the GWTC-1 prior samples), giving a likelihood in (mass ratio, Λ̃). LIGO/Virgo's spectral equation of state is rebuilt, and their prior reweighted by our likelihood |
| Radio masses | `masses.py` | J0740 from Fonseca et al.'s grid PDF, J0348 and J1614 as Gaussians |
| Scorecard | `scorecard.py` | 22 named models + free neutrons against mass, tides, each NICER region and causality; full likelihoods |
| Fit | `inference.py`, `posterior.py` | dynesty (random walk, 500 live points, 8 processes), 9 runs (prior + 8 scenarios); 4000 draws each solved again for curves and derived quantities |
| Glitches | `glitches.py` | catalogue + ATNF spin-down; size mixture by BIC; Vela; J0537; activity per pulsar and pooled |
| Superfluid | `superfluid.py` | crust share against Vela's requirement, with and without entrainment |
| Outputs | `figures.py`, `explorer.py`, `analysis.py`, `run.py` | 11 figures, the explorer, `data/results.json` |

**The likelihood of an equation of state** is the product of the following terms:

- **Each NICER analysis.** Its M–R density integrated along the model's M–R curve, up to M_TOV.
- **GW170817.** Its (mass ratio, Λ̃) density along the model's prediction at the measured chirp
  mass. This is divided by the prior on Λ̃ at each mass ratio.
- **Each radio mass.** The probability that the pulsar is lighter than M_TOV.

**Where J0740's mass enters.** Its radio mass is already inside both teams' NICER priors, so it is
not counted twice.

**The explorer page** carries a JavaScript port of the solver. `explorer.py` checks it against
Python on 75 equations of state: Read's 34 fits, 10 posterior draws, 30 random prior draws and
the worst causality case.

## Validation

| Check | Ours | Reference |
|---|---|---|
| uniform-density star | M and R to 7 digits; I by two routes to 10⁻⁶ | Schwarzschild's exact solution (1916) |
| light free-neutron star | R = 108.2 km, M = 0.00272 M☉ | Lane–Emden n = 3/2: identical |
| free neutron gas, M_max | 0.71017 M☉ at 9.161 km | separate integration in r: 0.71018 at 9.161; OV 1939: 0.71 (9.5 km) |
| most compact causal star | R = 2.8245 GM/c² | Koranda, Stergioulas & Friedman (1997) |
| I–Love relation, 5 models, 1–2.8 M☉ | within 0.98% | Yagi & Yunes (2013) fit |
| Read et al. Table III, 34 fits | M_max within 0.072%, R1.4 within 0.093%, I(1.338 M☉) within 0.24% | Read et al. (2009) |
| Read et al. Table III, 28 tables | M_max within 0.071%, R1.4 within 0.16% | Read et al. (2009); six more (MS2, GS1, H4–H7) differ by up to 0.4% in M and 6% in R, probably because their low-density parts differ (MS2's LALSuite file has no crust; we attach SLy's) |
| GW170817 Λ̃, LIGO/Virgo's flat prior | 297, 90% HPD 80–724 | 300, 70–720 (Abbott et al. 2019) |
| chirp mass (source frame) | 1.1858 M☉ | 1.186 ± 0.001 |
| LIGO/Virgo spectral models rebuilt, 2396 samples | R within 6 m, Λ within 0.6%, M within 0.02% | their released samples |
| their prior × our likelihood | R1.4 = 12.03 (10.67–13.24) km, 178 effective samples | 11.9 ± 1.4 km |
| J0740 grid PDF | 2.079 +0.072/−0.068 M☉ | 2.08 ± 0.07 (Fonseca et al. 2021) |
| NICER medians, 16 analyses | within 0.02 km and 0.006 M☉, except Riley+2021 (see Data) | the papers |
| smoothed NICER region | 66.9% inside the published 68% contour (J0030) | 68% |
| glitch sizes | two groups, 3.5 × 10⁻⁹ and 9.8 × 10⁻⁷ | Espinoza et al. (2011): two overlapping peaks |
| Vela's G | 1.63% (26 glitches) | Delsate et al. (2016): 1.62 ± 0.03% |
| Vela 1969–1996 activity | 7.0 × 10⁻⁷/yr (14 glitches) | Link et al. (1999): 6.44 ± 0.19 × 10⁻⁷ (13 glitches) — 9% apart, unexplained |
| J0537−6910 | 5.21 ± 0.23 d/µHz + 21.9 ± 4.6 d | Antonopoulou et al. (2018): 5.17(8) + 22.8(1.1) |
| pooled glitch activity | 1.29 ± 0.19% | Fuentes et al. (2017): 1.2 ± 0.1% |
| explorer's JavaScript solver, 75 models | M_max to 1.2 × 10⁻⁹, R1.4 to 1.4 × 10⁻⁹ km, Λ to 7 × 10⁻¹⁰; same causality verdicts | `tov.py` |
| explorer's NICER test | 179 of 180 agree; WFF1 grazes J0740's (Dittmann) 95% edge, density 1.0026 × the edge level | `scorecard.py` |
| self-checks | 37 of 37 pass | `test_physics.py` |

## Data and credits

- **NICER posterior samples**, all from Zenodo:
  - **X-PSI team:**
    - Riley et al. 2019 and 2021;
    - Vinciguerra et al. 2024 (J0030, from O'Connor's 2026 collection);
    - Kini et al. 2026 (arXiv:2602.23743);
    - Salmi et al. 2024 (J0740, and J1231 in 2024b);
    - Choudhury et al. 2024 (J0437);
    - Stammler et al. 2026 (J0437, arXiv:2610.41846);
    - Mauviard et al. 2025 (J0614) and 2026 (J1614, arXiv:2609.00172).
  - **Illinois–Maryland team:**
    - Miller et al. 2019, 2021, 2026 (J0437, arXiv:2512.08790) and 2026b (J0614,
      arXiv:2609.00965);
    - Dittmann et al. 2024 (J0740).
- **GW170817:** LIGO/Virgo posterior samples from LIGO-P1800061 (Abbott et al. 2019, PRX 9,
  011001), GWTC-1 prior samples (LIGO-P1800370), and the equation-of-state release LIGO-P1800115
  (Abbott et al. 2018, PRL 121, 161101).
- **Radio masses:**
  - Fonseca et al. 2021 (ApJL 915, L12; grid PDFs on Zenodo);
  - Antoniadis et al. 2013 (J0348);
  - Agazie et al. 2023 (NANOGrav 15-yr, J1614 at 1.937 ± 0.014 M☉).
- **Equation-of-state tables:** LALSuite (LIGO Scientific Collaboration), commit 9814f709. Read,
  Lackey, Owen & Friedman 2009 (PRD 79, 124032) for the piecewise polytropes and their Table III.
- **Glitches:**
  - the Jodrell Bank Glitch Catalogue (Basu et al. 2022, MNRAS 510, 4049; read December 2026);
  - spin frequencies and spin-down rates from the ATNF Pulsar Catalogue v2.8.1 (Manchester et al.
    2005), shared with project C2.
- **Theory:**
  - Oppenheimer & Volkoff 1939 (Phys. Rev. 55, 374);
  - Lindblom 1992 (ApJ 398, 569);
  - Hinderer 2008 (ApJ 677, 1216);
  - Hartle 1967 (ApJ 150, 1005);
  - Douchin & Haensel 2001 (SLy);
  - Link, Epstein & Lattimer 1999 (PRL 83, 3362);
  - Andersson et al. 2012 (PRL 109, 241103);
  - Chamel 2012 (PRC 85, 035801) and 2013 (PRL 110, 011101);
  - Delsate et al. 2016 (PRD 94, 023008);
  - Carreau et al. 2019 (PRC 100, 055803).
- **Tools:** numpy, scipy, pandas, numba, dynesty (Speagle 2020), h5py, contourpy, matplotlib;
  Node.js to test the explorer's solver.

**Quirks found in the data:**

- **Riley et al. 2021 (J0740).** The Zenodo release used here (record 7096886) holds run11, a rerun
  with 4000 live points that includes the XMM-Newton BACKSCAL correction. The paper's headline
  12.39 +1.30/−0.98 km comes from run10, with 40,000 live points. run11 gives 12.22 +1.05/−0.86 km
  (68%), so the 2021 X-PSI scenario uses a slightly tighter J0740. The release's README gives the
  sample columns in the wrong order.
- **Vinciguerra et al. 2024, Table 7.** The ST+PST NICER+XMM radius (15.12 +0.64/−1.31 km) repeats
  the ST-U row; the samples give 15.23 +0.52/−0.84.
- **O'Connor's resampled ST_PST file for Riley 2019.** It drops the low-weight rows (14% of the
  weight) and over-selects mid-weight rows. That gives 1.29 M☉ and 12.57 km instead of 1.34 and
  12.71, so the original file is used.
- **Miller et al. 2021's R1.4 = 12.45 ± 0.65 km.** This spans three equation-of-state frameworks,
  not one interval, so their piecewise-polytrope result is compared instead.
- **J1231−1411 (Salmi et al. 2024b).** It is shown in the checks but never fitted. Its headline
  run's radius prior is itself an equation-of-state posterior, and the run with a flat prior piles
  up against the prior's 14 km edge.
- **J2124−3358 (2026).** Released as contours only, so it cannot enter the likelihood.
- **Format quirks:**
  - LIGO/Virgo's `log_central_pressure` columns are linear cgs pressures, despite the name;
  - Fonseca et al.'s npz needs pickles (read with a restricted unpickler);
  - Zenodo gzips some text files on the fly, which breaks checksums and HTTP range requests, so
    downloads ask for `Accept-Encoding: identity`;
  - the two teams order their columns differently (Illinois–Maryland R, M[, weight]; X-PSI
    [weight,] M, R).

## Caveats and deviations from the plan

**Scope**

- **More models than planned.** The plan said "a dozen" equations of state; we use 22 plus free
  neutrons. "All constraints on one plot" became one figure with a panel per NICER team, because
  overlaying both teams' regions was unreadable.
- **More NICER pulsars than planned.** The plan named the J0030 and J0740 results of 2021. Those
  are fitted (the "2021" scenarios), but J0437, J0614 and J1614 have since been measured. They
  drive the current answer.

**Inputs we chose**

- **J0348+0432's mass.** We use Antoniadis et al.'s 2.01 ± 0.04 M☉ in the 2021 scenarios. Saffer
  et al. (2025) propose 1.806 ± 0.037, which is not yet confirmed. J0952−0607 (2.35 ± 0.17 M☉, from
  optical light-curve modelling) is not used.
- **Hot spots.** For each pulsar we use each team's latest headline analysis. Other spot models give
  other radii (J0030: 11.7–14.4 km within X-PSI alone), and the smoothing widens the regions
  slightly (66.9% inside a published 68% contour).

**The equation-of-state model**

- **What piecewise polytropes cannot do.** Phase transitions, twin stars and sharp quark cores are
  outside the model.
- **The crust join.** The first core polytrope joins SLy's crust wherever the two cross, from
  5 × 10¹² to 4 × 10¹⁴ g/cm³. When it crosses below the crust–core density (n = 0.076 fm⁻³), part
  of the inner crust follows the polytrope. The crust–core pressure can then reach 1.2 MeV/fm³,
  above the 0.25–0.65 MeV/fm³ of nuclear models. Section 10 therefore keeps only draws with nuclear
  values. The p(ρ) band below nuclear density is wider than LIGO/Virgo's for the same reason.
- **No nuclear theory at low density.** There is no constraint from chiral effective field theory,
  so our intervals are wider than the published fits that use one, and radii come out
  0.05–0.33 km smaller.
- **Causality is strict.** Sound must stay at or below c up to the centre of the heaviest star. Only
  the LIGO/Virgo-style scenario allows their 10% excess.
- **Tables are interpolated** in log pressure against log energy density. The fastest-sound column
  takes the maximum of that interpolation, so jumps in a table show up (ALF2, PS, ENG). Read et
  al.'s values come from their own smoothing.
- **Moments of inertia** use slow rotation (Hartle 1967). The crust's share uses the crust–core
  boundary at n = 0.076 fm⁻³, ρ = 1.26 × 10¹⁴ g/cm³ (SLy).

**Glitches**

- **Small glitches are missed** in noisy pulsars, so the small-glitch population is undercounted.
  Activities are averaged from the first to the last glitch of each pulsar, leaving out the first
  glitch's size.
- **Entrainment is one number** (m*/m = 5.1, Delsate et al. 2016). Its real strength is debated, and
  it varies through the crust.

**Data size**

- **About 1.4 GB.** Almost all of it is NICER posterior samples. The largest file is Riley et al.
  2019's 389 MB archive.

## Running it

```bash
cd astrophysics/77-neutron-star-interior
python fetch_data.py        # 78 files, 1.4 GB, into data/raw (resumable)
python run.py               # every analysis step, the 11 figures, the explorer and a summary
python run.py --force       # recompute every cached step (~30 min with 8 worker processes)
python run.py --check       # also run the 37 self-checks (~2 min from the caches)
python explorer.py          # rebuild the page and check its JavaScript solver against Python
python test_physics.py      # the self-checks alone
```

You need:

- the shared `.venv` with numpy, scipy, pandas, numba, dynesty, h5py, contourpy, requests,
  threadpoolctl and matplotlib;
- Node.js for the explorer's check.

`data/` (raw downloads, caches, posteriors, logs) is git-ignored.
