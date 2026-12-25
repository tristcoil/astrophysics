# Local Galactic escape speed and the halo mass: literature check for K5

Compiled 2026-12-10 for K5 ("Weigh the Milky Way's dark halo"). Topic: the escape speed near the Sun from the high-velocity tail of halo stars, and how it is converted to a halo mass.

**How this was checked.** Every number below was read from the primary source, not from a search-engine summary:
- arXiv TeX sources (version noted);
- the publisher PDFs of the two Necib & Lin (2022) papers;
- for Leonard & Tremaine (1990), the ADS scan, with every equation and table quoted here compared against the page images.

**Conventions.**
- References point to the paper's own equation, table, figure or section numbers. Figure numbers for TeX-only reads follow the order of the figures in the TeX.
- **UNVERIFIED** marks anything I could not confirm in a primary source.
- **[own calc]** marks numbers I computed. They are not literature values; the method and its checks are in Q6.
- Error bars follow each paper's own convention: 68% means the 16th–84th percentile range, and [90%] is marked where a paper uses it.
- M200 = mass inside r200, where the mean density is 200 ρ_crit. "tot" = dark matter + baryons; "DM" = NFW halo only.
- "→2r200" means the speed needed to reach 2 r200; "→∞" means escape to infinity.

---

## Key points

1. **Deason et al. 2019 (D19).**
   - v_esc(r0 = 8.3 kpc) = 528 (+24/−25) km/s.
   - Sample: about 240 counter-rotating Gaia DR2 stars with v_tot > 300 km/s within 3 kpc of the Sun.
   - Prior: flat 1 < k < 2.5. Escape is defined as reaching 2 r200.
   - The quoted M200 = 1.00 (+0.31/−0.24) × 10¹² M☉ is the **total** mass: 0.91 × 10¹² of dark matter plus about 0.09 × 10¹² of fixed baryons.
   - That mass also needs the circular speed v_c(R0) = 230 ± 10 km/s. The escape speed alone gives a dark-matter mass M200 = 0.79 (+0.45/−0.17) × 10¹².
2. **The k prior largely sets the answer.**
   - With Piffl's prior 2.3 < k < 3.7, the same D19 data give 580 ± 31 km/s and M200 ≈ 1.5–1.7 × 10¹².
   - Leonard & Tremaine (1990) already showed that v_esc and k cannot be fitted together from a small sample. Their Monte Carlo tests say more than about 200 stars are needed.
3. **Estimates since 2020 are lower before any simulation correction.** All of these masses use D19-style conversions (escape to 2r200, v_c ≈ 230):

   | Study | v_esc (km/s) | M200,tot (10¹² M☉) | Note |
   |---|---|---|---|
   | Koppelman & Helmi 2021 | 497 ± 8 | — | |
   | Necib & Lin 2022 | 445 (+25/−8) | 0.46 | Gaia eDR3 |
   | Roche et al. 2024 | 486 (+10/−5) | 0.64 | Gaia DR3; 8–9 kpc bin |
   | Wu et al. 2025 | 524 ± 13 | 0.90 | LAMOST |

4. **Simulations find the method biased low.** The simulated tails do not fill all the way up to v_esc, so LT90-type fits come out low:
   - Grand et al. 2019 (Auriga): v_esc −7%, mass −20% (medians).
   - Koppelman & Helmi 2021: about −10%.
   - Necib & Lin 2022a (FIRE): about −10%.
   - Wu et al. 2026 (TNG50): −2.5%. Removing Gaia-Sausage-Enceladus-like stars (GSE, the debris of the dominant early merger) shrinks this to −0.6%.
   - A 1% error in v_esc becomes roughly a 3–5% error in mass (several papers agree, and so does [own calc]).
5. **Unbound stars matter less than the spec implies.**
   - Gaia DR3 contains no high-confidence hypervelocity star faster than 700 km/s (Marchetti et al. 2022).
   - Nearby stars flagged as "possibly unbound" are marginal cases: unbound probability P_ub ≈ 0.5–0.96, with velocity errors of 60–170 km/s.
   - The known hypervelocity stars from the LMC are tens of kpc away.
   - In practice the contaminants that matter are spurious velocities and substructure. Modern fits absorb them with an outlier term in the likelihood.
6. **[own calc] D19's model: escape speed versus mass.** Model: Pouliasis Model I baryons plus an NFW halo, R0 = 8.3 kpc. Each range spans three choices of concentration (Q6):

   | M200,tot (10¹² M☉) | v_esc→2r200 (km/s) | v_esc→∞ (km/s) |
   |---|---|---|
   | 0.5 | 419–451 | 449–475 |
   | 1.0 | 496–519 | 537–556 |
   | 1.5 | 551–577 | 600–622 |

   Read the other way: for the same measured v_esc, the →∞ definition gives about 27% less mass than →2r200.

---

## Q1. Deason et al. 2019

Deason, A. J. et al. 2019, MNRAS 485, 3514, "The local high velocity tail and the Galactic escape speed". arXiv:1901.02016, v2 TeX.

### Q1(a) Sample: cuts, counter-rotating selection, v_min, N (§4.1)

| Item | D19 choice |
|---|---|
| Parent data | Gaia DR2 stars with parallax, proper motion and radial velocity |
| Quality | "the same quality flags as" Marchetti+2018 and Monari+2018, plus RUWE < 1.4 |
| Parallax | 0 < σ(ϖ)/ϖ < 0.1 |
| Distances | McMillan 2018 method with a halo-only prior: density power law −2.5, flat age and metallicity priors |
| Volume | heliocentric D < 3 kpc: "this cut ensures our distances are dominated by the parallax information rather than the prior"; no \|z\| cut |
| Halo selection | counter-rotating only, v_φ < 0, "to avoid any contamination from disc stars" (cf. Monari+2018) |
| Speed cut | v_min = 300 km/s (§2.2), following Kochanek 1996 and Smith+2007; v_min = 250 "does not significantly affect our results" |
| N | final sample N ~ 2300, of which N ~ 240 have v_tot > 300 km/s |
| Frame | r0 = 8.3 kpc; v_c(r0) = 230 km/s (Eilers+2018); (U, V, W)⊙ = (11.1, 12.24, 7.25) km/s (Schönrich+2010). A ±10 km/s change in v_c only "mildly" affects the speeds and does not significantly change v_esc |

*My note, not D19's:* keeping only retrograde stars assumes the retrograde half of the halo has the same tail (same v_esc and k) as the whole.

### Q1(b) Likelihood: form, normalisation, errors, v_min (§2.1–2.2, §4.1)

- **Eq. (1) has a sign typo in the TeX.** It is printed as f(v | v_e, k) ∝ (v − v_e)^k for v < v_e. The conclusions (§6) and LT90 eq. (1) both have (v_esc − v)^k.
  - Grand+2019 and Prudil+2022 repeat the typo.
  - Grand+2019 also drops the minus sign in v_e ∝ (r/r0)^(−γ/2).
- **What the variables are.** v is the total speed in the Galactic rest frame. The form "only needs to be valid near v ~ v_e"; for a df that is a power law in energy it is the first term of a Taylor expansion about v_e.
- **Why not Smith's form.** D19 keeps LT90's form rather than Smith+2007's (v_e² − v²)^k, because Piffl+2014 found that LT90's form fits simulations better.
- **Likelihood and posterior.** Eq. (2): 𝓛 = ∏ f(v_i | v_e, k). Eq. (3): Bayes' theorem with priors P(v_e) P(k).
- **Prior on v_e.** P(v_e) ∝ 1/v_e, "appropriate for a variable that ranges from 0 to ∞" (Kendall & Stuart 1977, as in LT90).
- **Normalisation is not written out.**
  - A tail normalised on [v_min, v_e] must be f = (k+1)(v_e − v)^k / (v_e − v_min)^(k+1). This is LT90's ∫_{v_cut}^{v_e} f dv = 1.
  - Monari+2018 eq. (1) prints the denominator as (v_e − v_cut), a typo for (v_e − v_cut)^(k+1).
  - That D19's code uses exactly this normalisation is **UNVERIFIED**.
- **v_min.** A hard cut on the measured speed. There is no disc component and no outlier component.
- **Radial dependence.** Eq. (4): v_e = v_e,0 (r/r0)^(−γ/2), with r0 = 8.3 kpc and a flat prior γ ∈ [0, 1]. The fit gives γ ≲ 0.7 at 90% (§4.2).
- **Measurement errors are not convolved into the likelihood.**
  - Instead: 1000 Monte Carlo draws of proper motions, distances and RVs from their errors, plus bootstrap resampling with replacement (cf. Smith+2007).
  - Every draw re-applies v_tot > 300 km/s, v_φ < 0 and D < 3 kpc.
  - The likelihood is computed on a brute-force grid: k ∈ [0, 10], v_esc(r0) ∈ [400, 900] km/s, γ ∈ [0, 1].
  - How the 1000 draws are combined into the quoted posterior is not stated: **UNVERIFIED**.

### Q1(c) The k prior and the k–v_esc degeneracy (§2.3, §3.3)

- **Analytic dfs (§2.3, Fig. 1).**
  - Uses Evans (1997) power-law dfs, F(E, L) ∝ L^(−2β) f(E) (eqs 5–6), fitted with v > 300 km/s.
  - The tail is shallower (smaller k) for strong radial anisotropy (large β) and for shallow density profiles (small α).
  - D19 quotes k = 1.5 for violent relaxation (Jaffe 1987; Tremaine 1987) and says LT90 and Kochanek 1996 bracketed k ∈ [0.5, 2.5]. LT90 actually used k = 0, 1, 2; see Q2.
- **Auriga simulations (§3.1, §3.3, Figs 4–6).**
  - 30 haloes at level 4, of which 28 are used (Haloes 11 and 20 excluded as ongoing mergers). Planck cosmology, h = 0.6777; M200 = 1–2 × 10¹².
  - Tracers: accreted star particles at 4 < r < 12 kpc, rescaled so that V_c(r0) = 230 km/s.
  - With the true v_esc (→2r200) held fixed, the fitted k runs from about 1 to about 7. For example, Halo 8 has k = 6.7 and Halo 5 has k = 2.0.
  - Recent, massive accretion gives larger k (Fig. 5). The four haloes with prominent "Sausage" (radially anisotropic, GSE-like) components have k ≲ 2.5.
  - The analytic k(β) and k(α) relations, evaluated at the median halo values γ = 0.3, α = 2.5, β = 0.35, match the simulated haloes (Fig. 6).
- **Adopted prior: flat 1.0 < k < 2.5.**
  - In D19's words, it "encompasses the values we found in the Auriga simulations when β ~ 0.7, and also brackets the predicted k value from the analytical power-law dfs when β = 0.7, α = 2.5".
  - The physical argument: the local halo is dominated by an early, massive (M_star ~ 10⁹ M☉), radially anisotropic accretion event.
- **The degeneracy (§3.3.1, Fig. 7).**
  - Mock tests on Auriga: N = 240 stars with 30 km/s Gaussian speed errors. "The degeneracy between k and v_esc(r0) is clear". It gets worse with fewer stars or larger errors. Larger k goes with larger v_esc.
  - D19 calls this exercise "for illustration rather than quantification". It gives no bias number.
- **Sensitivity to the prior (§4.2, Fig. 9).**
  - Using the Piffl/Monari prior 2.3 < k < 3.7 gives v_esc = 580 (+31/−31) km/s in the text, but 580 (+32/−32) in the Fig. 9 caption (a small internal inconsistency).
  - D19 says this prior is the whole reason it differs from Monari+2018.

### Q1(d) Result and the radius it applies to (§4.2)

- **Result:** v_esc(r0 = 8.3 kpc) = 528 (+24/−25) km/s, marginalised over γ and over k ∈ [1, 2.5].
- **Credible-interval level: UNVERIFIED.** It is not stated for this number. The Fig. 9 contours are 1σ/2σ, and the Fig. 8 band is "the 90% confidence region".
- **D19's claim about line-of-sight analyses:** it argues that analyses using only line-of-sight velocities (Smith, Piffl, Williams) would underestimate v_esc because the halo is flattened, which partly offsets their larger k priors. This is D19's argument; I did not test it.

### Q1(e) Mass conversion (§5, Fig. 10)

**Escape definition.** v_esc(r0) = √(2[Φ(r0) − Φ(2 r200)]); the 2r200 boundary comes from Auriga (Q1(f)).

**Potential.**
- NFW halo with M200 and c200 free, uniform in log M200 ∈ [11.5, 12.5] and c200 ∈ [1, 30].
- Fixed baryons from Pouliasis+2017 Model I (Pouliasis Table 1, mass unit 2.32 × 10⁷ M☉):
  - Plummer bulge: 460 units = 1.067 × 10¹⁰ M☉, b = 0.3 kpc.
  - Miyamoto–Nagai thin disc: 1700 units = 3.944 × 10¹⁰ M☉, a = 5.3 kpc, b = 0.25 kpc.
  - Miyamoto–Nagai thick disc: 1700 units = 3.944 × 10¹⁰ M☉, a = 2.6 kpc, b = 0.8 kpc.
  - Total baryons: 8.96 × 10¹⁰ M☉ [own arithmetic]. This matches 1.00 − 0.91.
- Input: the v_esc posterior marginalised over γ and k, with 1 < k < 2.5.

**Results (Fig. 10 caption, §5):**

| Constraint | M200 (10¹² M☉) | c200 |
|---|---|---|
| v_esc only | 0.79 (+0.45/−0.17) (DM) | weak |
| v_esc + v_c(R0) = 230 ± 10 (Eilers+2018) | 0.91 (+0.31/−0.24) (DM) → **M200,tot = 1.00 (+0.31/−0.24)** | 10.9 (+4.4/−3.3) |
| c fixed to Dutton & Macciò 2014 | M200,tot = 1.29 (+0.22/−0.22) | D&M14 gives 8.4 at 0.9 × 10¹² |
| Piffl/Monari k prior | 1.5 (1.7 with D&M14 c–M) | — |

- **Why v_c helps.** The v_esc and v_c constraints are "perpendicular" in the M200–c200 plane: v_esc probes mass outside R0, while v_c probes mass inside.
- **Other c–M relations.** Schaller+2015 and Ludlow+2016 give "very similar results" to D&M14.
- **Agreement with satellites.** Callingham+2019 finds M200,tot = 1.17 (+0.21/−0.15) and c200 = 10.9 (+2.6/−2.0).
- **Why Piffl's mass is higher (M200,tot ~ 1.6).** D19 attributes it mainly to Piffl's Macciò+2008 c–M prior. That prior assumes WMAP5; Planck-based concentrations are about 20% higher, which lowers the mass by about 20%. Piffl's v_c = 220 km/s pushes the same way.
- **Choice of boundary.** Using 3 r200 instead of 2 r200 lowers the total mass by about 8%.
- **Other mass definitions.** M200 is "approximately 16% lower than M_vir,tot", where M_vir uses Δ = 340 Ω_M ≈ 100 times critical (D19 uses this when comparing to Watkins, Posti and Vasiliev).
- **h / ρ_crit for M200: not stated** in §5. The only h in the paper is Auriga's 0.6777. **UNVERIFIED.**
  - [own calc] The c = 8.4 check is reproduced with h = 0.6777 (8.44) and with h = 0.70 (8.41), so it does not pin down h.
  - [own calc] Changing h from 0.6777 to 0.70 moves v_esc at fixed mass by 1–3 km/s, or the mass at fixed v_esc by about 2%.

### Q1(f) Simulation checks, bias, unbound stars, substructure

- **Escape definition (§3.2, Figs 2–3).** Tested on accreted stars at 4–12 kpc in Auriga:
  - With a limiting radius of 2 r200, stellar speeds end up "approaching the escape velocity, but not passing it".
  - With r200 or 1.5 r200, some stars exceed it.
  - With escape to infinity, speeds "typically reach 90% of the escape velocity", an underestimate of about 50 km/s.
  - 2 r200 ≈ 400–500 kpc, roughly half-way to M31. Stars near v_esc reach apocentres of about 1.5–2 r200.
  - D19 notes that Piffl's 3 r340 ≈ 2.4 r200, and that Smith+2007's simulations used 3 r_vir.
- **Estimator bias is not quantified in D19.** The Auriga mocks are illustrative only. Grand+2019 later did the quantitative test (Q4) and revised D19's mass to 1.29 (+0.37/−0.47) × 10¹².
- **Systematics listed in §1:**
  - the tail may not be populated all the way to v_esc (biases low);
  - substructure "could significantly bias the results";
  - interlopers (unbound stars) or statistical outliers matter because the fit is "very sensitive to the fastest stars".
  - Against these, D19 argues the inner halo is dominated by one massive dwarf accreted 8–10 Gyr ago and is therefore largely phase-mixed.
- **Bound or unbound? (§4.2.1).**
  - The extreme-velocity candidates found in DR2 by Bromley+2018, Hattori+2018 and Marchetti+2018 are "likely bound", following Boubert+2018 and Hawkins+2018. D19's v_esc and its errors agree with this.
  - D19 expects future Gaia releases to "limit the number of statistical outliers".
  - The LMC appears only as one possible source of hypervelocity stars (Boubert+2016). There is no LMC or debris term in the fit.

---

## Q2. Leonard & Tremaine 1990

Leonard, P. J. T. & Tremaine, S. 1990, ApJ 353, 486, "The local Galactic escape speed". Read from the ADS scan 1990ApJ...353..486L.

### The model and its projections (§IIa)
- **Eq. (1):** f(v | v_e, k) ∝ (v_e − v)^k for v < v_e, and 0 for v > v_e. Here v is the rest-frame space velocity of "a sample of high-velocity stars near the Sun".
- **Validity:** the form "needs only to be valid near v_e ... the first term of a Taylor series expansion of f near v_e".
- **Radial velocities, eqs (2)–(4):** f_r ∝ (v_e − v_r)^(k_r) with **k_r = k + 1**. This "implicitly assumes that either the distribution function is isotropic ... or that the lines of sight are isotropically distributed". The sign of v_r is ignored.
- **Tangential velocities, eqs (5)–(7):** **k_t = k + 1/2**.

### Theoretical range of k (§IIa)
- "An isolated system that has undergone violent relaxation should have k = 3/2 (Jaffe 1987; Tremaine 1987). A collisionally relaxed system, such as an isolated globular cluster, will have k = 1 (Spitzer and Shapiro 1972)."
- Slow accretion leaves k unchanged if the growth time is long compared with orbital periods.
- If the Galaxy has no stars near v_e, smooth-tail methods "will always yield too low a value".
- **Selection effects** in the proper-motion-selected sample can push the observed k either way:
  - missing stars with large space velocity but small proper motion raises k;
  - volume incompleteness lowers k;
  - their Monte Carlo tests find both effects small.
- **Values used:** k = 0, 1 and 2. "If selection effects are unimportant, then values in the range k = 1 to 2 are the most plausible."

### Exact velocities (§IIb)
- **Normalisation:** ∫_{v_cut}^{v_e} f_r dv_r = 1, where v_cut is the sample's low-velocity cut.
- **Likelihood, eq. (8):** L = ∏ f_r(v_r,i | v_e, k_r).
- **Why plain maximum likelihood fails, eq. (9):** lim_{v_e→∞} L = cⁿ exp[−c Σ(v_r,i − v_cut)] = constant along the lines k_r = c v_e. So contours of constant likelihood do not close, and "two-dimensional confidence regions *cannot* be found".
- **Fixed k_r, eqs (10)–(12):** one-dimensional confidence intervals at fixed k_r, using the maximum-likelihood or median-likelihood estimate.
- **Bayesian fix, eqs (13)–(15):**
  - Plain maximum likelihood "implicitly assumes" uniform priors on both v_e and k_r.
  - LT90 adopt P(v_e) ∝ 1/v_e (uniform in log v_e; Kendall & Stuart 1977), giving L_m = L/v_e.
  - Then L_m → 0 along those lines, so two-dimensional regions exist.
  - There is no 1/k_r factor "because k_r is a dimensionless exponent".

### Uncertain velocities (§IIc)
- Eq. (16): a Gaussian error distribution.
- Eq. (17): the tail convolved with it, C(v′_t) = ∫ f_t(v_t) g(v_t − v′_t, σ_t) dv_t.
- Eq. (18): normalised over v′_t > v′_t,cut.
- Eq. (19): L_m = (1/v_e) ∏ P(v′_t,i | v_e, k_t, σ_t,i, v′_t,cut).

### Data (§IIIa)
- **Sample:** Carney & Latham (1987), more than 900 stars from the Lowell Proper Motion Survey, with radial velocities accurate to better than 1 km/s.
- About 800 stars remain after cuts; just over 700 have distances.
- **Frame:** v_c = 220 km/s; solar peculiar motion 16.5 km/s towards l = 53°, b = 25°.
- **Subsamples:** 15 stars with v_r > 250, 33 with v′_t > 300 and 26 with v′ > 350 km/s.

### Results (§IIIb–e, Table 1)
- **Lower limit from one star.** G166−37 has v_r = 430 km/s, so v_e > 430 km/s if it is bound. Alexander's minimum-space-velocity argument gives 451 km/s, but that depends on the direction of the proper motion.
- **Joint fit.** The radial-velocity maximum of L_m is at v_e = 554 km/s with k_r = 3.91, which LT90 call "extremely uncertain" (Fig. 1).
- **Sample size needed.** Monte Carlo tests with v_e = 450, k_r = 2 and v_cut = 250 show that "only samples exceeding 200 stars will yield useful two-dimensional confidence regions". Conclusion 1 says the sample is "too small (by at least a factor of 10)".
- **Table 1** (median v_e, with the 90% interval, km/s):

| Sample | k = 0 | k = 1 | k = 2 |
|---|---|---|---|
| radial, 15 stars, v_r > 250 (k_r = k + 1) | 460 (436–522) | 494 (450–587) | 535 (471–660) |
| tangential, 33 stars, σ_t = 25 (k_t = k + ½) | 423 (398–455) | 462 (428–505) | 499 (457–555) |
| tangential, σ_t = 50 | 366 (329–407) | 406 (360–461) | 446 (390–515) |
| space, 26 stars, σ = 25 | 452 (428–480) | 490 (460–530) | 526 (487–583) |
| space, σ = 50 | 397 (360–435) | 439 (391–493) | 479 (422–550) |

- **Internal inconsistency.** The text of §IIId gives the 90% interval for space velocities with k = 1 and σ = 25 as "460 to 500" km/s, while Table 1 gives 460–530.
- **Sensitivity to errors.** Raising the assumed velocity error by 25 km/s lowers v_e by about 50 km/s.
- **Headline (§IIIe and abstract).** The radial velocities alone put v_e "anywhere in the range from 450 to 650 km s⁻¹" at 90%, and "the 90% limits are consistent for k ≈ 1 to 2, which we believe is the most reasonable range".

### Unbound stars and mass (§IV)
- **One unbound star can bias the result high:** "the presence of even one unbound star in the sample could result in a significant overestimate of the escape speed". Without G166−37, the secure limit would fall to 373 km/s (G33−31).
- **Possible unbound stars** are runaways (from massive black holes in the halo, or from binary interactions in globular clusters) and Local Group interlopers. LT90 argue both are unlikely in their sample.
- **Simple mass model:**
  - Eq. (22) is a density profile that gives a flat rotation curve out to r_outer and zero density beyond.
  - Eq. (23): M(r_outer) = M(r0) exp[½(v_e/v_c)² − 1]. Example: r0 = 8.5 kpc, v_e = 450, v_c = 220 → M(r0) ≈ 10¹¹ and M(r_outer) ≈ 3 × 10¹¹ M☉.
- **Mass depends on the outer profile.** Eq. (24) varies the outer density slope; "even if we limit the extent of the Galaxy to 100 kpc, there is still almost a factor of 2 difference". Conclusion 5: the total mass "remains uncertain, since the distribution of mass outside the solar circle is unknown".
- **[own calc]** Eq. (23) with r0 = 8.3 kpc, v_c = 230 and v_e = 528 km/s gives M(r_outer) = 5.2 × 10¹¹ M☉ with r_outer = 43 kpc. D19's NFW-plus-2r200 model gives about 1 × 10¹² for the same v_esc (Q6): a factor of 2 from the model alone.

### Second-hand descriptions of LT90 that are loose
- **D19:** "LT90 and Kochanek 1996 used k ∈ [0.5, 2.5]".
  - LT90 actually used k = 0, 1, 2. The values 0.5–2.5 are the *tangential* k_t in its Table 1.
  - Kochanek 1996 not checked.
- **D19:** LT90 applied the method to "N ~ 30 stars" and found 450–650 km/s.
  - The 450–650 range comes from the 15-star radial subsample.
  - The 33-star and 26-star subsamples are the tangential and space-velocity ones.
- **Roche+2024:** LT90 "argued k ∈ [1, 2]". This is a fair paraphrase of "most plausible".
- **Smith+2007:** LT90 thought k "between 1 and 2" without selection effects. This matches LT90.

---

## Q3. Comparison of measurements

Values are as published, with each paper's own error convention (68% unless marked [90%]). Masses are in 10¹² M☉.

| Paper (data) | Sample | Tail model and k prior | v_esc at R0 (km/s) | R0 (kpc), v_c (km/s) | Escape boundary in mass conversion | Mass |
|---|---|---|---|---|---|---|
| Leonard & Tremaine 1990, ApJ 353, 486 (Carney–Latham) | 15 stars with v_r > 250 | eq. (1); k fixed at 0, 1, 2 | 450–650 [90%]; 494 (450–587) for k = 1 | 8.5, 220 | — (toy model, eq. 23) | not estimated |
| Smith+2007, MNRAS 379, 755 (RAVE + Beers 2000) | 33 (16 RAVE), v_los > 300, d < 2.5 kpc | (v_e² − v_r²)^(k+1); k ∈ [2.7, 4.7] from 4 simulations | 544 (+64/−46) [90%] (498–608) | 8.5 (data); 7.5 in mass model; 220 | infinity: Φ(R⊙) = −v_e²/2 | M_vir (Δ = 340 Ω0, H = 65) = 0.85 (+0.55/−0.29) NFW; 1.42 (+1.14/−0.54) adiabatically contracted [90%] |
| Piffl+2014, A&A 562, A91 (RAVE DR4 + Beers 2000) | 53 stars (34 RAVE), v > 300 | (v_esc − \|v∥\|)^(k+1), normalised; k ∈ [2.3, 3.7] from 8 simulations | 533 (+54/−41) [90%], plus about 4% systematic | 8.28, 220 | 3 R340 (H = 73) | M340 = 1.3 (+0.4/−0.3), M200 = 1.6 (+0.5/−0.4) (free c, Macciò08 prior); adiabatically contracted 1.2 / 1.4 |
| Williams+2017, MNRAS 468, 2359 (SDSS) | 1960 (1573 MSTO, 343 K giants, 44 BHB), v_los > 200 | LT90 line of sight (k+1); k flat [0, 10] per tracer; outliers σ = 1000; power-law v_esc(r) | 521 (+46/−30) | 8.5, 240 | infinity | M(< 50 kpc) = 0.29 (+0.07/−0.05); no M200 |
| Monari+2018, A&A 616, L9 (DR2 + StarHorse) | about 2850 counter-rotating, distance errors < 10% | LT90; k ∈ [2.3, 3.7]; 0.6 kpc bins; 100 bootstraps; errors not in likelihood | 580 ± 63 | 8.34, 240 | 3 r340 (H = 73) | M200,DM = 1.28 (+0.68/−0.50) (c = 11.1); with D&M14 c–M 1.55 (+0.64/−0.51); escape to infinity 0.97 (+0.47/−0.36) |
| Hattori+2018, ApJ 866, 121 (DR2) | 30 stars ≳ 480 km/s out of 1743 with v_tan > 300 | not a tail fit (requires the stars to be bound) | ~600 implied | MWPotential2014 scaled | — | M200 ~ 1.4 if all bound |
| **Deason+2019**, MNRAS 485, 3514 (DR2) | ~240 counter-rotating, v > 300, D < 3 kpc | LT90 on total speed; k ∈ [1, 2.5] (Auriga) | **528 (+24/−25)** | 8.3, 230 | **2 r200** | **M200,tot = 1.00 (+0.31/−0.24)** (DM 0.91, c = 10.9); v_esc alone: DM 0.79 (+0.45/−0.17); D&M14 c: 1.29 ± 0.22 |
| Grand+2019, MNRAS 487, L72 (Auriga test of D19) | 892 mock samples of 240 stars | as D19, with k = k_av ± 1 | median −7% (−0.03 dex) | 8 | 2 R200 | median −20% (−0.11 dex); D19 revised to 1.29 (+0.37/−0.47) |
| Koppelman & Helmi 2021, A&A 649, A136 (DR2 proper-motion halo sample) | 5D: the 10,000 fastest (v_cut = 317), d < 2 kpc | (v_esc − v_t)^(k_t+½) with Gaussian error convolution; k_t free (3.4) | **497 ± 8**; 6D+: 497 (+12/−8); Gaia-only 6D: 505 (+32/−16) | 8.2, 232.8 | 3 r340 (H = 73), McMillan17 potential | M200 (halo) = 0.67 ± 0.06 (c = 15.0); with +10% v_esc: 1.11 (+0.08/−0.07) (c = 11.8) |
| Necib & Lin 2022b, ApJ 926, 189 (eDR3 + DR2 RVs) | r_GC 7–9 kpc; 622 retrograde stars with v ≥ 300 | 2 power laws (halo + "Sausage") + Gaussian outliers, convolved; k ∈ [0.1, 20] | **445 (+25/−8)** | 8.122, 235 | 2 r200 (H = 70), Pouliasis I, v_c = 230 ± 10 | **M200,tot = 0.46 (+0.15/−0.08)**, c = 19 (+11/−7); with +10% (489 km/s): 0.65 |
| Prudil+2022, A&A 664, A148 (RR Lyrae) | 234 halo RR Lyrae at 4 < R_GC < 12, v_cut = 250 | LT90 on total speed with convolution; k ∈ [0.1, 10] | 512 (+94/−37) (abstract); 512 (+92/−38) (text) | 8.2, 230 | 2 r200 (MWPotential2014, NFW varied) | M200 (NFW) = 0.83 (+0.29/−0.16), c = 11.3 (fit to 3 radii + v_c); local v_esc only: 0.87 (+0.82/−0.33); with +10%: 1.26 (+0.40/−0.22) |
| Roche+2024, ApJ 972, 70 (DR3) | 12,317 stars with v ≥ 300 at 4–11 kpc; v_min = 310 | SEPL (fiducial), 2PL, 1PL, plus outliers; no convolution (σ_v/v < 1%) | **486 (+10/−5)** SEPL, 8–9 kpc bin; 539 (+69/−34) 2PL | 8.122, 230 ± 10 | 2 R200c (H = 70), Pouliasis I | **M200c,tot = 0.64 (+0.15/−0.14)** (DM 0.55, c = 13.9), from the 4–11 kpc profile + v_c |
| Wu+2025, ApJ 990, 182 (LAMOST DR8 K giants × DR3) | 2977 halo K giants (Bin 1) | LT90 + outliers (σ = 1000 fixed); k prior [0.1, 2.5] or [0.1, 3.7], chosen by AIC | 523.74 (+12.83/−13.47), interpolated to R⊙ | 8.122, 234.04 | 2 r200 (H = 70), Pouliasis I | M200,tot = 0.90 (+0.06/−0.07) (DM 0.81, c = 13.5); with +10%: 1.19 ± 0.05 |
| Wu+2026, ApJ 1011, 159 (TNG50 bias study) | 16 Milky Way analogues | adaptive v_min | recovery 97.5 (+2.1/−2.9)% with GSE stars, 99.4 (+2.1/−2.5)% without | — | r_cut ≈ 2.16 r200 | a ~2% v_esc shortfall ≈ 6% in mass |

### Extra details by paper
- **Smith+2007.**
  - Smith's eq. (3) is (v_e² − v²)^k, and eq. (7) is its radial form (v_e² − v_r²)^(k+1), normalised between v_min and v_e.
  - The peak likelihood is v_e = 616 km/s with k = 7.1. RAVE stars alone give 496–655 km/s (median 556).
  - In the simulations, truncation of the stellar tail "cannot be more than 10 per cent", and no systematic underestimate was found. Note that the simulated v_esc there is defined by reaching 3 r_vir.
  - Smith's simple isothermal model gives a truncation radius r_cut = R⊙ exp[v_e²/(2v_c²) − 1] ≈ 58 kpc.
- **Piffl+2014.**
  - With v_min = 200 and a halo selection: 543 (+67/−52) km/s from 86 stars.
  - V_LSR = 240 instead of 220 lowers v_esc by about 20 km/s.
  - Escape to 3 R340 corresponds to 430–530 kpc in their simulations.
  - Re-running Smith's mass with 3 R_vir instead of infinity raises it from 0.85 to 1.05 (+20%).
- **Williams+2017.**
  - Distance errors are integrated by Monte Carlo.
  - The outlier fraction f is free; one outlier (a galaxy) was found, f ≈ 0.001.
  - Other results: 90% interval +88/−45; α = 0.37 ± 0.09; v_esc(50 kpc) = 379 (+34/−28) km/s.
- **Monari+2018.**
  - The ±63 combines in quadrature the 16–84% half-widths and the bootstrap scatter.
  - McMillan distances instead give 593 ± 76 km/s.
  - An isothermal halo gives M200 = 1.74.
- **Koppelman & Helmi 2021.**
  - 197,449 proper-motion-selected halo stars, 18,236 of them with Gaia parallaxes.
  - Halo cut: |v − v_LSR| > 250 km/s.
  - The 2r200 and 3r340 definitions differ by about 5 km/s at the Sun.
- **Necib & Lin 2022b, other fits.**
  - All stars (3932 with v ≥ 300): one component 703 (+11/−12); two components 466 (+6/−5); three components 440 (+20/−2) in the text, 439 in their Table 2.
  - Retrograde stars, one component: 472 (+17/−12).
  - Table 2 for the retrograde sample: two components with v_min = 350 give 438 (+5/−2) → M200,tot = 0.41 (+0.08/−0.06); one component with v_min = 375 gives 438 (+4/−2) → 0.41.
  - The same pipeline on DR2 gives 485 (+18/−7), 9% higher.
  - Using Piffl's baryon model instead: M200,tot = 0.46 (+0.11/−0.06), c = 33 (+10/−9).
  - The arXiv v1 (DR2-based) result was 484.6 (+17.8/−7.4) → M200,tot = 0.70 (+0.19/−0.12). It was superseded by the published eDR3 version.
- **Roche+2024.**
  - The pipeline and data products are on Zenodo (doi:10.5281/zenodo.8088365); useful as a cross-check.
  - Velocities use x⊙ = −8.122 kpc, z⊙ = 20.8 pc, v⊙ = (12.9, 245.6, 7.78) km/s.
- **Wu+2025.**
  - 548.93 (+9.68/−11.09) km/s at 6–8 kpc and 505.06 (+10.67/−12.20) at 8–10 kpc, interpolated to R⊙.
  - r200 = 192.29 (+4.63/−5.71) kpc.
- **Not read.** La Fortune 2022 (arXiv:2210.08264) was found but not read; it is apparently not peer reviewed.

---

## Q4. Measurement errors, outliers and estimator biases

### Necib & Lin 2022a, b (Paper I: ApJ 926, 188; Paper II: ApJ 926, 189)
- **Errors.** Each star's speed error is a Gaussian convolved with the tail model (Paper I eq. 3). The normalisation over v_obs > v_min carries an erf term (eq. 6). The selection is on the *observed* speed.
- **Outlier model** (Paper I eqs 7–8; Paper II eq. 3):
  - p_out ∝ exp[−v²/2(σ_out² + σ_v²)], normalised on [v_min, ∞) with erfc.
  - It enters as a mixture, Paper II eq. (4): f p_out + (1 − f) Σ f_i p_i(v | v_esc, k_i).
  - Unlike Williams+2017 (σ fixed at 1000 km/s), σ_out is a free parameter.
- **Priors** (Paper II Table 1):
  - v_esc ∈ [v_min, 1000] with prior ∝ 1/v_esc²;
  - k ∈ [0.1, 20], flat;
  - f ∈ [10⁻⁶, 1] ∝ 1/f;
  - σ_out ∈ [3, 3000] km/s ∝ 1/σ_out;
  - k_S ∈ [0.1, k], flat; f_S ∈ [0, 1], flat.
  - Sampled with emcee: 200 walkers, 500 burn-in steps, 2000 steps.
- **Quality cut.** Paper II keeps only stars with Δv/v ≤ 5%.
- **Tests in Paper I.**
  - When the true distribution has several components, a single power law biases v_esc high.
  - On FIRE m12f (true v_esc to 2 r_vir, r_vir = 293.2 kpc, 2000 stars, 5% errors), the two-component fit at v_min = 300 comes out about 10% *below* the truth. A one-component fit at one solar position gave 970 (+22/−43) km/s.
- **Lessons from the data (Paper II §4).**
  - On all stars the outlier term must absorb "the single star with speed above 700 km s⁻¹ and potential outliers with speeds of 500–600 km s⁻¹".
  - Still on all stars, raising v_min to 350 makes the two-component result jump to 780 (+140/−150) km/s; they conclude the simple Gaussian outlier model is not a good description.
  - Keeping only retrograde stars fixes this: "Given the absence of any hypervelocity stars, in this case the outlier model does not contribute at all".

### Roche+2024 (ApJ 972, 70; arXiv:2402.00108 v2 TeX)
- **Errors.** Speeds must have σ_v/v ≤ 1%. With errors that small the convolution is dropped (their eq. 3 reduces to g). Other quality cuts:
  - RUWE ≤ 1.4;
  - rv_nb_transits ≥ 10;
  - rv_expected_sig_to_noise ≥ 10, because low-S/N DR3 RVs near the Sun are often spurious (Katz+2023);
  - zero-point-corrected positive parallax with σϖ/ϖ ≤ 10%.
- **Outliers.** A Gaussian A exp(−v²/2(σ_out² + σ_v²)), normalised above v_min with erfc. Priors: f_out log-uniform on [10⁻⁶, 1]; σ_out log-uniform on [600, 3000] km/s.
- **Tail shapes compared:**
  - 1PL: k ∈ [0.1, 20], v_esc uniform on (0, 1000);
  - 2PL: two power laws;
  - SEPL: g ∝ (v_esc − v) exp[((v_esc − v)/τ)^β] with γ = 1, β uniform on (1, 3.5), τ uniform on (80, 1000), v_esc uniform on (0, 700).
- **Model selection (AIC).** SEPL and 2PL are indistinguishable (|ΔAIC| ≲ 5); 1PL is strongly disfavoured (|ΔAIC| ≈ 10–100).
- **Why power laws behave badly.** In 1PL and 2PL fits, k is often unconverged and strongly correlated with v_esc. The 1PL "confidently overestimates" v_esc, and its v_esc rises with radius beyond about 6 kpc, which is unphysical.
- **Caveat on SEPL.**
  - γ = 1 was chosen because it "results in the lowest values of v_esc", tracking "the fastest non-outlier star".
  - SEPL is empirical and has not been calibrated on simulations; the authors say future work may test it there.
  - By construction it sits close to a fastest-star estimator, which LT90 warned is biased low.
- **Other systematics.** Bin membership, tested with 0.5 kpc offset bins, matters little. The LMC can raise a high-velocity tail during its passage (citing Kravtsov & Winney 2024, a study of *satellites*, not local stars).

### Other treatments
| Paper | Measurement errors | Outliers |
|---|---|---|
| Deason+2019 | Monte Carlo + bootstrap outside the likelihood | none |
| Monari+2018 | 100 bootstrap/Monte Carlo iterations; neglected in the likelihood | none |
| Williams+2017 | distance errors integrated by Monte Carlo | Gaussian, σ = 1000 fixed, free fraction |
| Koppelman & Helmi 2021 | Gaussian convolution, integrated from v_cut (LT90 eq. 17 integrates from 0) | none in the fit; candidate unbound stars listed separately |
| Prudil+2022 | Gaussian convolution, as Koppelman & Helmi | none |
| Wu+2025 | per-star error cuts | Gaussian, σ = 1000 fixed |

### Known biases of the LT90-type estimator
| Study | Simulation / setup | Bias in v_esc | Bias in mass |
|---|---|---|---|
| Smith+2007 | 4 KIA galaxy-formation simulations (Abadi et al.; escape = 3 r_vir) | none found; truncation ≤ 10% | — |
| Deason+2019 §3.2 | Auriga, escape to infinity | maximum speeds reach about 90% of v_esc (about −50 km/s) | — |
| Grand+2019 | 30 Auriga haloes (23 at level 4, 7 at level 3); 4 solar positions each at r0 = 8 kpc; accreted stars within 3 kpc; 892 samples of 240 stars; k = k_av ± 1; truth defined to 2 R200 | median −0.03 dex (−7%); 16–84% spread about 0.1 dex | median −0.11 dex (−20%); spread about 0.3 dex |
| Koppelman & Helmi 2021 | Aurigaia mocks (Au-06, Au-27), truth = √(2\|Φ\|) | about −10% ("our best guess") | "7% in v_esc → 21% in mass" |
| Necib & Lin 2022a | FIRE m12f | about −10% (two components, v_min = 300); a single component can be far too high | — |
| Wu+2026 | 16 TNG50 analogues | −2.5% with GSE stars, −0.6% without | about −6% |

- **More from Grand+2019.**
  - The scatter depends on position and substructure: Au 23 varies by about 70 km/s between solar positions.
  - "Sausage" haloes with local substructure show the largest spreads.
  - Given the true v_esc, the mass is recovered without bias, with about 0.1 dex scatter.
- **Mass bias scales with v_esc bias.** Across these papers the mass error is about 3–4.5 times the v_esc error: −0.03 → −0.11 dex; 7% → 21%; 2% → 6%. [own calc] In D19's model, d ln M / d ln v_esc ≈ 3.9 when c follows the D&M14 c–M relation, and ≈ 4.7 when c is tuned to keep v_c = 230.
- **Sources of high bias:**
  - unbound stars (LT90);
  - spurious RVs or astrometry: eDR3 gives 9% less than DR2 in the Necib & Lin pipeline, and Roche finds an excess of fast stars near the Sun from low-S/N RVs;
  - fitting a single power law to a multi-component tail (Necib & Lin; Roche).
- **Sources of low bias:**
  - the tail not being filled to v_esc (all the simulation studies above);
  - GSE debris (Wu+2026);
  - sharp-cutoff models such as SEPL;
  - for the mass, choosing a larger escape boundary (3 r200 or infinity).

---

## Q5. Gaia DR3 high-velocity and possibly unbound stars: watch list

**Counts in the literature:**
- **Marchetti, Evans & Rossi 2022** (MNRAS 515, 767; arXiv:2206.06962).
  - Cut flow (§2): 33,812,183 DR3 stars with RVs → full astrometry 33,653,049 → σϖ/ϖ < 0.2 (zero-point corrected) 31,129,130 → RUWE < 1.4 27,901,700 → rv_nb_transits ≥ 10 24,662,999 → rv_expected_sig_to_noise ≥ 5 19,765,578.
  - **414 stars have v_GC > 500 km/s.** This is not volume-limited; it covers any distance passing the cuts.
  - They inspected every star with v_GC > 600 km/s, with the transit and S/N cuts relaxed, and found "no unbound HVS candidate". They report no high-confidence hypervelocity star with v_GC > 700 km/s from the Galactic Centre.
  - For reference, escape to infinity in gala's MilkyWayPotential is about 560 km/s at the Sun.
- **Necib & Lin 2022b (eDR3, r_GC 7–9 kpc).** 3932 stars with v ≥ 300 and 110 with v > 400. Among retrograde stars, 622 have v ≥ 300 and 53 have v > 400. One star is above 700 km/s, plus a few at 500–600 that need the outlier term; the retrograde subsample has none.
- **Roche+2024 (DR3, 4–11 kpc).** 12,317 stars with v ≥ 300 after cuts.
- **Koppelman & Helmi 2021 (DR2).** 21 possibly unbound stars. After the +10% v_esc correction only two remain: DR2 2655054950237153664 (P = 0.82, v_t = 614 km/s) and DR2 6270738976140076928 (P = 0.54). These are DR2 source_ids; the DR3 counterparts were not checked.
- **Not available.** No paper above gives a volume-limited count (for example D < 3 kpc) of DR3 stars above 500 or 600 km/s. K5 will have to count these itself.

**Individual candidates near the Sun** (heliocentric d ≲ 5 kpc):

| Star (Gaia DR3 source_id) | d (kpc) | v_GC (km/s) | Status | Source |
|---|---|---|---|---|
| 3126801097033888768 | — | ~600 (v_r,GC = 591 ± 13, v_tan,GC = 11 (+4/−1)) | best hypervelocity candidate in Marchetti+2022; T_eff = 14,362 K from the Gaia A-star library; b ≈ −0.8°; Galactic-Centre origin poorly constrained | Marchetti+2022 §4 |
| 6023361538639059840 | — (r_GC ≈ 3 kpc, b ≈ +12°: not in the solar neighbourhood) | ~600 (v_r,GC = 506 (+34/−55), v_tan,GC = 86 (+160/−41)) | red giant, imprecise; "bound to the Galaxy in all the potential models explored", because v_esc > 600 km/s at r_GC ≈ 3 kpc | Marchetti+2022 §4 |
| 1323614710521141120 ("DESI-HVS1") | 3.77 (+0.39/−0.36) | 523.41 (+46.17/−46.79) | P_ub ~ 50%; possible Galactic-Centre origin (r_closest = 0.40 kpc); ϖ = 0.272 ± 0.051 mas (19%, so it fails a 10% parallax cut); G = 16.8, so its RV comes from DESI, not Gaia | Deng+2026, arXiv:2604.21646 v2 (journal status UNVERIFIED) |

**Li et al. 2023** (AJ 166, 12; arXiv:2207.04406). Survey RVs (RAVE DR5, SDSS DR12, LAMOST DR8, APOGEE DR16, GALAH DR2) combined with Gaia EDR3 astrometry.
- Cuts: ϖ ≥ 0.2 mas, σϖ/ϖ ≤ 20%, RUWE < 1.4.
- 12,784 stars with V_GSR ≥ 300 km/s; 547 above 0.8 v_esc.
- 52 marginal hypervelocity candidates have P_ub ≥ 0.5 under at least one of five escape curves (gala MilkyWayPotential, Monari+2018, Deason+2019, Bovy MWPotential2014, Williams+2017). 19 pass under all five. Only 6 have P_ub > 0.68 under MilkyWayPotential.
- 15 of the high-velocity stars are linked to Sgr.

Rows of their Table 2 with P_ub(D19) ≥ 0.68 or V_GSR ≥ 600 km/s (49 of the 52 rows parsed; the 3 unparsed rows were checked by hand and fall below both thresholds):

| Name | Gaia DR3 source_id | d (kpc) | V_GSR ± σ (km/s) | P_ub: MW / M18 / D19 / BMW / W17 |
|---|---|---|---|---|
| LG-HVS5 | 2503400067332349440 | 2.76 ± 0.54 | 716 ± 169 | 0.92 / 0.91 / 0.96 / 0.97 / 0.96 |
| LG-HVS46 | 1164837294370596992 | 4.50 ± 0.90 | 701 ± 159 | 0.80 / 0.79 / 0.88 / 0.91 / 0.89 |
| SG-HVS14 | 803054228887217024 | 2.85 ± 0.47 | 579 ± 93 | 0.69 / 0.67 / 0.83 / 0.88 / 0.84 |
| LG-HVS41 | 1264622956753148416 | 3.85 ± 0.80 | 643 ± 160 | 0.72 / 0.72 / 0.80 / 0.84 / 0.81 |
| SG-HVS43 | 1263758598878844288 | 3.40 ± 0.78 | 638 ± 152 | 0.71 / 0.70 / 0.80 / 0.84 / 0.80 |
| LG-HVS33 | 1503968702337282048 | 3.75 ± 0.54 | 566 ± 79 | 0.61 / 0.60 / 0.78 / 0.86 / 0.79 |
| SG-HVS10 | 897267428899789440 | 2.56 ± 0.56 | 601 ± 167 | 0.68 / 0.67 / 0.77 / 0.81 / 0.77 |
| LG-HVS27 | 1517369756214955008 | 3.59 ± 0.51 | 581 ± 106 | 0.64 / 0.62 / 0.77 / 0.82 / 0.78 |
| SG-HVS34 | 1500305198313028224 | 2.03 ± 0.28 | 559 ± 58 | 0.52 / 0.50 / 0.75 / 0.86 / 0.78 |
| SG-HVS37 | 1280443412952917632 | 2.91 ± 0.37 | 583 ± 92 | 0.61 / 0.59 / 0.74 / 0.81 / 0.75 |
| SG-HVS32 | 3726042154012422656 | 3.56 ± 0.81 | 620 ± 171 | 0.65 / 0.64 / 0.73 / 0.77 / 0.73 |
| LG-HVS18 | 3998883554967849216 | 3.10 ± 0.39 | 538 ± 58 | 0.50 / 0.48 / 0.71 / 0.81 / 0.73 |
| LG-HVS39 | 1587301410160177920 | 4.39 ± 0.91 | 580 ± 122 | 0.60 / 0.59 / 0.71 / 0.78 / 0.72 |
| LG-HVS19 | 770479307125812864 | 3.36 ± 0.74 | 577 ± 174 | 0.59 / 0.59 / 0.68 / 0.72 / 0.69 |
| LG-HVS29 | 3938867537399911680 | 1.83 ± 0.26 | 577 ± 114 | 0.56 / 0.54 / 0.68 / 0.75 / 0.69 |

**Liao et al. 2024** (AJ 167, 76; arXiv:2401.02017). Gaia DR3 astrometry with survey RVs (GALAH DR3, LAMOST DR10, RAVE DR6, APOGEE DR17, S⁵).
- Cuts: RUWE < 1.4, ϖ − ϖ_ZP > 5σ_ϖ, S/N > 10, |rv − rv_Gaia| < 3σ_Gaia; variables removed.
- 519 high-velocity stars with v_GC > 0.7 v_esc under gala MilkyWayPotential. Orbits are integrated back with the LMC included (1.38 × 10¹¹ M☉).
- **9 unbound candidates (P_ub > 0.5, Table 4), all 6.6–16 kpc from the Sun**, so none would be in a D < 3 kpc sample:

| Gaia DR3 source_id | d (kpc) | v_GC (km/s) | P_ub |
|---|---|---|---|
| 1309092223502856576 | 16.12 | 570 | 0.729 |
| 1204061267883975040 | 10.36 | 652 | 0.825 |
| 1297316350890352000 | 9.60 | 559 | 0.505 |
| 4263403134667526144 | 8.44 | 694 | 0.793 |
| 6098873935647575552 | 10.72 | 582 | 0.530 |
| 6241679678390298880 | 10.90 | 616 | 0.549 |
| 6235773131986833792 | 10.78 | 620 | 0.549 |
| 1383279090527227264 | 6.59 | 676 | 0.967 |
| 1375165725506487424 | 7.79 | 553 | 0.546 |

  The last two were already reported by Marchetti 2021 and by Li Y. 2021.

- **One star traces back to the Galactic Centre:** DR3 6236463526512162944, at d = 7.04 kpc with v_GC = 552 (+89/−68) km/s.
- **Sgr-linked stars are bound but sit in the >300 km/s tail.** Several high-velocity stars that trace back to Sgr (Table 5) lie within about 3 kpc and are tail contaminants to watch:

| Gaia DR3 source_id | d (kpc) | v_GC (km/s) | P_Sgr |
|---|---|---|---|
| 383206057417413248 | 1.48 | 443 | 1.0 |
| 1962742265496273920 | 1.72 | 452 | 0.62 |
| 3793871060689209984 | 2.30 | 419 | 1.0 |
| 564961308084113152 | 2.40 | 417 | 1.0 |
| 3702750168409332864 | 2.47 | 410 | 0.64 |
| 1282270187101294592 | 2.53 | 439 | 0.57 |
| 6716076404123420288 | 3.06 | 488 | 0.93 |

  Prudil+2022 likewise finds that 7 of its 9 high-velocity RR Lyrae overlap the Sgr stream.

**Hypervelocity stars from the LMC are far away:**
- HVS3: d = 61 ± 10 kpc; 37% chance of passing within 5 kpc of the LMC (Liao+2024 Table 3).
- Han et al. 2025 (arXiv:2502.00102): half of the unbound B stars in the HVS Survey, which lie in the outer halo, trace back to the LMC.
- Fu et al. 2025 (arXiv:2509.24010): hypervelocity RR Lyrae candidates cluster around the Magellanic Clouds.

None of these is a local-sample star. Journal status of the last two: **UNVERIFIED**.

**Other recent searches** (abstracts only, not used above):
- Carballo-Bello+2025 (A&A 700, A172): DR3 stars without Gaia RVs; 149 candidates with P_esc > 50%.
- Bhat+2026 (A&A 714, A348): DESI DR1 intermediate-mass runaway and hypervelocity candidates, mostly beyond reliable parallax range.

**Practical use for K5.**
- Cross-match the final sample against every source_id above. Report v_esc with and without them, and with an outlier term.
- An unbound star inside a D < 3 kpc, retrograde, σϖ/ϖ < 0.1 sample would be a new result. The literature candidates mostly fail one of those cuts: distance, parallax precision, or (for DESI-HVS1) the lack of a Gaia RV.

---

## Q6. The escape-speed–mass relation in D19's model [own calc]

### Model
My reconstruction of the D19 §5 model:
- Pouliasis+2017 Model I baryons (as in Q1(e)) plus an NFW halo, with r200 defined at 200 ρ_crit and ρ_crit = 3H²/8πG.
- h = 0.6777, the Auriga/Planck value, because D19's h is not stated. h = 0.70 changes v_esc by 1–3 km/s.
- Evaluated in the disc plane at R0 = 8.3 kpc.
- "M_tot" = NFW M200 + 8.955 × 10¹⁰ M☉ of baryons, the D19 convention (1.00 = 0.91 + 0.09).

```python
import numpy as np
G = 4.30091727e-6; U = 2.32e7            # kpc (km/s)^2 / Msun ; Pouliasis mass unit (Msun)
def phi_bar(R, z=0.0):                   # Pouliasis+2017 Model I: Plummer bulge + 2 Miyamoto-Nagai discs
    r = np.hypot(R, z)
    return (-G*460*U/np.sqrt(r**2 + 0.3**2)
            - G*1700*U/np.sqrt(R**2 + (5.3 + np.sqrt(z**2 + 0.25**2))**2)
            - G*1700*U/np.sqrt(R**2 + (2.6 + np.sqrt(z**2 + 0.8**2))**2))
def vc2_bar(R):
    return (G*460*U*R**2/(R**2 + 0.3**2)**1.5 + G*1700*U*R**2/(R**2 + 5.55**2)**1.5
            + G*1700*U*R**2/(R**2 + 3.4**2)**1.5)
def r200(M, h=0.6777):                   # M = NFW M200 in Msun -> kpc
    return (3*M/(800*np.pi*3*(0.1*h)**2/(8*np.pi*G)))**(1/3)
mu = lambda x: np.log1p(x) - x/(1 + x)
def phi_nfw(r, M, c, h=0.6777): return -G*M/mu(c)*np.log1p(r*c/r200(M, h))/r
def vesc(R0, M, c, h=0.6777, rlim=2.0):  # rlim in units of r200; None = escape to infinity
    p0 = phi_bar(R0) + phi_nfw(R0, M, c, h)
    pl = 0.0 if rlim is None else phi_bar(rlim*r200(M, h)) + phi_nfw(rlim*r200(M, h), M, c, h)
    return np.sqrt(2*(pl - p0))
def vcirc(R0, M, c, h=0.6777): return np.sqrt(vc2_bar(R0) + G*M*mu(R0*c/r200(M, h))/mu(c)/R0)
c_DM14 = lambda M, h=0.6777: 10**(0.905 - 0.101*np.log10(M*h/1e12))   # Dutton & Maccio 2014, z = 0
```

The D&M14 coefficients 0.905 and −0.101 (M in units of 10¹² h⁻¹ M☉) are as quoted in Monari+2018.

### Validation against published numbers
| Published | This model |
|---|---|
| D19: c(D&M14) = 8.4 at M200,DM = 0.9 × 10¹² | 8.44 |
| D19: 528 km/s with D&M14 c → M200,tot = 1.29 ± 0.22 | 1.28 |
| D19: 528 km/s + v_c = 230 → M200,tot = 1.00 (+0.31/−0.24), c = 10.9 | 1.08, with c = 11.3 tuned to give v_c = 230 at the same v_esc |
| D19: 3 r200 instead of 2 r200 lowers the mass about 8% | −8.1% |
| Necib & Lin 2022b: 445 km/s + v_c = 230, H = 70 → 0.46 (+0.15/−0.08), c = 19 (+11/−7) | 0.47, c = 18.5 (h = 0.70) |
| Koppelman & Helmi: 2 r200 vs 3 r340 differ by about 5 km/s | 2 r200 vs 2.4 r200: about 5 km/s |

Caveat: D19's quoted marginal medians (M200,DM = 0.91, c = 10.9) are not a joint best fit. Evaluated together in this model they give v_esc = 514 km/s and v_c = 227 km/s, not exactly 528 and 230.

### v_esc(R0) for given total M200 (R0 = 8.3 kpc, h = 0.6777)
| M200,tot (DM part) | c rule | c | r200 (kpc) | v_c(R0) | v_esc→∞ | v_esc→3r200 | v_esc→2r200 |
|---|---|---|---|---|---|---|---|
| 0.50 (0.41) | D&M14 | 9.14 | 156.6 | 209.2 | 449.0 | 426.8 | 419.0 |
| 0.50 (0.41) | c = 10.9 | 10.90 | 156.6 | 213.7 | 455.1 | 434.2 | 426.7 |
| 0.50 (0.41) | v_c = 230 | 18.12 | 156.6 | 230.0 | 475.2 | 457.2 | 450.5 |
| 0.75 (0.66) | D&M14 | 8.71 | 183.6 | 213.9 | 498.0 | 471.1 | 461.7 |
| 0.75 (0.66) | c = 10.9 | 10.90 | 183.6 | 221.2 | 508.5 | 483.7 | 474.9 |
| 0.75 (0.66) | v_c = 230 | 13.73 | 183.6 | 230.0 | 520.5 | 497.5 | 489.2 |
| **1.00 (0.91)** | D&M14 | 8.44 | 204.3 | 217.3 | 537.4 | 506.5 | 495.9 |
| **1.00 (0.91)** | c = 10.9 | 10.90 | 204.3 | 226.9 | 551.8 | 523.9 | 514.0 |
| **1.00 (0.91)** | v_c = 230 | 11.72 | 204.3 | 230.0 | 556.2 | 529.0 | 519.4 |
| 1.25 (1.16) | D&M14 | 8.23 | 221.5 | 220.0 | 570.8 | 536.7 | 525.0 |
| 1.25 (1.16) | c = 10.9 | 10.90 | 221.5 | 231.7 | 588.9 | 558.4 | 547.6 |
| 1.25 (1.16) | v_c = 230 | 10.51 | 221.5 | 230.0 | 586.4 | 555.4 | 544.6 |
| 1.50 (1.41) | D&M14 | 8.07 | 236.4 | 222.3 | 600.1 | 563.1 | 550.5 |
| 1.50 (1.41) | c = 10.9 | 10.90 | 236.4 | 235.8 | 621.6 | 588.8 | 577.4 |
| 1.50 (1.41) | v_c = 230 | 9.68 | 236.4 | 230.0 | 612.7 | 578.3 | 566.4 |

Masses are in 10¹² M☉ and speeds in km/s. "v_c = 230" means c is tuned so that v_c(8.3 kpc) = 230 km/s, which is the closest analogue of D19's combined v_esc + v_c fit. r200 here belongs to the DM-only M200, as in D19.

If M200 is read as the DM-only mass instead, with c tuned to v_c = 230: M200,DM = 0.5 / 1.0 / 1.5 gives v_esc→2r200 = 465.7 / 528.9 / 573.6 km/s and v_esc→∞ = 492.9 / 567.6 / 621.4 km/s.

### Inversion: total mass implied by a measured v_esc (→2r200, c tuned to v_c = 230 km/s)
| v_esc (km/s) | Measured by | M200,tot (10¹² M☉) | c |
|---|---|---|---|
| 445 | Necib & Lin 2022b | 0.47 | 19.1 |
| 486 | Roche+2024 SEPL (8–9 kpc) | 0.73 | 14.0 |
| 497 | Koppelman & Helmi 2021 | 0.81 | 13.1 |
| 503 | D19 − 1σ | 0.86 | 12.7 |
| 524 | Wu+2025 | 1.04 | 11.5 |
| 528 | D19 | 1.08 | 11.3 |
| 552 | D19 + 1σ | 1.33 | 10.2 |
| 580 | D19 with the Piffl prior; Monari+2018 | 1.67 | 9.2 |

Other conversions of v_esc = 528 km/s to M200,tot:

| Conversion | M200,tot (10¹² M☉) |
|---|---|
| D&M14 c, →2r200 | 1.28 |
| c = 10.9, →2r200 | 1.10 |
| D&M14 c, →3r200 | 1.18 |
| D&M14 c, →∞ | 0.94 |

**Rules of thumb from this model:**
- For a fixed mass, v_esc→∞ is 25–50 km/s higher than v_esc→2r200 (about 37–42 km/s at 1 × 10¹², more for heavier haloes). v_esc→3r200 is 7–13 km/s higher.
- For a fixed measured v_esc, the →∞ definition gives about 27% less mass than →2r200.
- Applying a +10% correction to v_esc raises the mass by about 45–57% in this model. The published corrected values rise by 32–66%: Wu +32%, Necib & Lin +41%, Prudil +52%, Koppelman & Helmi +66%.
- D19 shows no v_esc–M200 figure of its own; its Fig. 10 shows only M200–c200 contours.

**Note for the K5 pipeline.** The K5 potential module tabulates McMillan 2017 baryons, as Koppelman & Helmi did. D19, Necib & Lin, Roche and Wu all used Pouliasis Model I instead. Use the model above when comparing like-for-like with those numbers.

---

## Sources (primary sources read)
- **Leonard & Tremaine 1990**, ApJ 353, 486. ADS scan 1990ApJ...353..486L.
- **Smith et al. 2007**, MNRAS 379, 755. "The RAVE Survey: Constraining the Local Galactic Escape Speed". arXiv:astro-ph/0611671.
- **Piffl et al. 2014**, A&A 562, A91. "The RAVE survey: the Galactic escape speed and the mass of the Milky Way". arXiv:1309.4293.
- **Williams et al. 2017**, MNRAS 468, 2359. "On the Run: mapping the escape speed across the Galaxy with SDSS". arXiv:1701.01444.
- **Monari et al. 2018**, A&A 616, L9. "The escape speed curve of the Galaxy obtained from Gaia DR2 implies a heavy Milky Way". arXiv:1807.04565.
- **Hattori et al. 2018**, ApJ 866, 121. "Old, Metal-Poor Extreme Velocity Stars in the Solar Neighborhood". arXiv:1805.03194.
- **Deason et al. 2019**, MNRAS 485, 3514. arXiv:1901.02016 v2.
- **Grand et al. 2019**, MNRAS 487, L72. "The effects of dynamical substructure on Milky Way mass estimates from the high velocity tail of the local stellar halo". arXiv:1905.09834.
- **Pouliasis, Di Matteo & Haywood 2017.** "A Milky Way with a massive, centrally concentrated thick disc: new Galactic mass models for orbit computations". arXiv:1611.07979; Table 1, Model I.
- **Koppelman & Helmi 2021**, A&A 649, A136. arXiv:2006.16283 v2.
- **Necib & Lin 2022a**, ApJ 926, 188 (doi:10.3847/1538-4357/ac4243).
- **Necib & Lin 2022b**, ApJ 926, 189 (doi:10.3847/1538-4357/ac4244). Published PDFs; arXiv:2102.02211 v1 is the earlier DR2 version.
- **Prudil et al. 2022**, A&A 664, A148. arXiv:2206.00417.
- **Marchetti, Evans & Rossi 2022**, MNRAS 515, 767. arXiv:2206.06962.
- **Li et al. 2023**, AJ 166, 12. "On the origins of extreme velocity stars as revealed by large-scale Galactic surveys". arXiv:2207.04406.
- **Liao et al. 2024**, AJ 167, 76. "The origin of High-velocity stars considering the impact of the Large Magellanic Cloud". arXiv:2401.02017.
- **Roche et al. 2024**, ApJ 972, 70 (doi:10.3847/1538-4357/ad58d7). arXiv:2402.00108 v2.
- **Wu et al. 2025**, ApJ 990, 182. arXiv:2510.18227 (PDF).
- **Wu et al. 2026**, ApJ 1011, 159 (doi:10.3847/1538-4357/aeb00d; journal data from Crossref). arXiv:2610.36246 v1.
- **Deng et al. 2026**, "DESI-HVS1". arXiv:2604.21646 v2. Journal status UNVERIFIED.
- **Abstract or metadata only:**
  - Kravtsov & Winney 2024 (OJAp 7; arXiv:2405.06017);
  - Han et al. 2025 (arXiv:2502.00102);
  - Fu et al. 2025 (arXiv:2509.24010);
  - Carballo-Bello et al. 2025 (A&A 700, A172);
  - Bhat et al. 2026 (A&A 714, A348).

**UNVERIFIED items, collected:**
- D19's h (Q1(e)).
- D19's credible-interval level, and how its Monte Carlo draws were combined.
- That D19's normalisation is exactly the LT90 one.
- Necib & Lin 2022b's statement that Koppelman & Helmi "quote 99% confidence intervals". It contradicts Koppelman & Helmi's v2/published text, which says the ±8 is a 68% interval; it probably refers to their v1.
- Kochanek 1996's k range (not read).
- DR3 counterparts of Koppelman & Helmi's DR2 source_ids.
- Journal status of Deng+2026, Han+2025 and Fu+2025.

---

## Contradictions with the K5 spec

### 1. "The fastest stars still bound near the Sun mark v_esc ≈ 500–550 km/s, which gives M₂₀₀ ≈ 10¹² M☉ (Deason et al. 2019)"
**Partly wrong, on three counts.**

**(a) The method is not "the fastest bound stars mark v_esc".** v_esc is the cutoff of a fitted tail model, extrapolated beyond the data. LT90 warns about using the fastest star in both directions:
- "the highest velocity in any finite sample of stars will always be less than v_e";
- "if there are accidental or unrecognized systematic errors in the velocity measurement, then the highest velocities will tend to be spurious".

How far the cutoff sits above the fastest star depends on the k prior and on v_min (Q1(c), Q4).

**(b) The 500–550 range brackets D19 but understates the spread.**
- It matches D19's 528 (+24/−25) km/s to about 1σ.
- Analyses since 2020 give 445–525 km/s before simulation corrections: Necib & Lin 445, Roche 486 (8–9 kpc), Koppelman & Helmi 497, Wu 524.
- After +2–10% corrections they give about 490–550 km/s.
- Earlier analyses with steeper k priors gave 533–580 km/s (Piffl, Monari, Smith 544).

**(c) "≈ 10¹² M☉" needs three qualifiers.**
- It is a total mass (DM + baryons).
- It needs the circular speed v_c(R0) = 230 ± 10 km/s: the escape speed alone gives M200,DM = 0.79 (+0.45/−0.17) × 10¹².
- It depends on the escape boundary (2 r200), the baryon model (Pouliasis Model I) and the concentration: fixing c to the D&M14 c–M relation gives 1.29 × 10¹².

**Suggested wording.** "Fitting the high-velocity tail of local halo stars, Deason et al. (2019) find v_esc(8.3 kpc) = 528 (+24/−25) km/s for escape to 2 r200. Combined with v_c(R0) = 230 km/s this gives a total M200 = 1.00 (+0.31/−0.24) × 10¹² M☉. Gaia eDR3/DR3 analyses since then find 445–525 km/s and 0.46–0.9 × 10¹² M☉ before simulation-based corrections, which raise v_esc by 2–10%."

### 2. "Deason et al. 2019: M₂₀₀ = 1.00 (+0.31/−0.24) × 10¹² M☉"
**The numbers are right, but the label is incomplete.**
- D19 calls it **M200,tot**: dark matter plus the fixed Pouliasis Model I baryons (≈ 0.09 × 10¹²). The NFW halo alone is M200 = 0.91 (+0.31/−0.24) × 10¹², with c200 = 10.9 (+4.4/−3.3).
- The value needs the v_c = 230 ± 10 km/s constraint and the 2 r200 escape boundary.
- Grand+2019 corrected it for estimator bias to 1.29 (+0.37/−0.47) × 10¹².
- D19 does not state h; it matters at the ~2% level.

**Suggested wording.** "M200,tot = 1.00 (+0.31/−0.24) × 10¹² M☉ (dark halo 0.91; escape to 2 r200; with v_c(R0) = 230 ± 10 km/s)".

### 3. "fit the high-velocity tail of halo stars with f(v) ∝ (v_esc − v)^k (Leonard & Tremaine 1990)"
**Correct form, but it needs its conditions.**
- This is LT90 eq. (1): v is the Galactocentric space speed, and the form is valid only near v_esc.
- It must be normalised on [v_min, v_esc] to a probability density (Q2). It is not a fit to raw counts.
- Pitfalls:
  - D19's printed eq. (1), copied by Grand+2019 and Prudil+2022, has the sign reversed: (v − v_e)^k.
  - With only line-of-sight or only tangential velocities the exponent becomes k + 1 or k + ½ (LT90 eqs 4 and 7).
  - Smith+2007 used a different form, (v_esc² − v²)^k.
- LT90 showed that k and v_esc cannot both be fitted from small samples. Their plain maximum-likelihood contours do not close (eq. 9); a 1/v_esc prior and a k prior are needed.
- Modern DR3 work finds a single power law a poor description of the tail. Necib & Lin report a "Sausage" second component; Roche finds 1PL disfavoured by ΔAIC ≈ 10–100, with power-law v_esc unphysically rising with radius.

**Suggested wording.** "fit the speeds v > v_min of halo stars with the normalised tail f(v) ∝ (v_esc − v)^k on [v_min, v_esc] (Leonard & Tremaine 1990, eq. 1). The prior on k largely sets v_esc: 1 < k < 2.5 gives 528 km/s and 2.3 < k < 3.7 gives 580 km/s for the same data (Deason et al. 2019)."

### 4. "The escape-speed fit depends on the assumed shape of the tail and on unbound stars (hypervelocity stars, LMC debris)"
**Right about the tail shape. It overstates unbound stars, has no support for LMC debris, and leaves out the two largest effects.**

**Tail shape: confirmed as the dominant systematic.**
- In D19 the k prior alone moves v_esc from 528 to 580 km/s.
- In Roche's 8–9 kpc bin the model choice gives SEPL 486 km/s versus 2PL 539 km/s, and the 1PL is far higher.

**Unbound stars: matter in principle, but rare locally.**
- LT90: "even one unbound star ... could result in a significant overestimate".
- In the Gaia era, local samples contain no high-confidence hypervelocity stars (Marchetti+2022: none above 700 km/s in DR3).
- Candidates within ~5 kpc are marginal, with P_ub ≈ 0.5–0.96 and σ_V ≈ 60–170 km/s (Q5).
- Modern fits absorb outliers with a mixture term (Williams; Necib & Lin; Roche; Wu). For example, Necib & Lin's retrograde sample needs no outlier term at all.

**LMC debris: no evidence of it in local samples.**
- Hypervelocity stars of LMC origin are at tens of kpc: HVS3 at 61 kpc; Han+2025's outer-halo B stars; the RR Lyrae around the Magellanic Clouds.
- D19 does not model the LMC. Roche+2024 mentions the LMC only as a possible source of a high-velocity tail, citing Kravtsov & Winney 2024, a *satellite* study.
- If "LMC debris" is kept in the spec, label it a speculative or outer-halo concern.

**Missing effects that matter more:**
1. **The tail is not filled up to v_esc**, so the estimator comes out low: −7% in v_esc and −20% in mass (Grand+2019); about −10% (Koppelman & Helmi; Necib & Lin FIRE); −2.5% (Wu+2026). This works in the *opposite* direction to unbound stars.
2. **Substructure.**
   - The GSE "Sausage" shapes the tail; it motivates D19's prior and Necib & Lin's second component, and Wu+2026 finds it biases v_esc low.
   - Sgr debris contributes bound stars at 410–505 km/s within about 3 kpc (Liao+2024).
3. **Spurious velocities and astrometry.** DR2 gives 9% higher v_esc than eDR3 in the same pipeline (Necib & Lin). Low-S/N DR3 RVs produce an excess of fast stars near the Sun (Roche+2024, citing Katz+2023).
4. **The conversion to mass.** The escape boundary matters: for the same v_esc, →∞ gives about 27% less mass than →2r200 [own calc]. So do the concentration or c–M relation, v_c(R0) and the baryon model. LT90's conclusion 5: even a perfectly known v_esc does not fix the mass without a model for the mass beyond the Sun.

**Suggested wording.** "The escape-speed fit depends mostly on the assumed tail shape (the prior on k, or single- versus multi-component forms). It also depends on whether the tail is populated up to v_esc: simulations show the estimate is 2–10% low. Substructure (Gaia-Enceladus, Sgr debris) and spurious or unbound outliers matter as well, and are handled with an outlier component. Converting to mass further depends on the escape boundary (2 r200 versus infinity), the concentration and the baryon model."
