# K5 research note: the Milky Way's outer rotation curve and the "declining curve / light halo" debate

Written for K5 ("Weigh the Milky Way's dark halo"). Checked on **2026-12-10** (times in UTC).

**How the numbers were checked**
- Every number was read in the primary source: the arXiv TeX source, the published PDF where that is stated, the authors' code, or a live HTTP request.
- Anything I could not check is marked **UNVERIFIED**.
- **Read-back** means I took the value from the vector figure in the arXiv source. The method: `pdftocairo -svg`, extract the path coordinates, then calibrate on the axis ticks. Reading accuracy is about ±0.05 percentage points on the systematics figures.
- **Derived** means my own calculation from the quoted numbers.

The downloads are scratch copies, not part of the project, and a reboot can clear them. Paths are listed at the end.

---

## 0. Key findings

1. **The Eilers+2019 numbers in the spec are correct** (their Eq. 7: 229.0 ± 0.2 km/s and −1.7 ± 0.1 km/s/kpc). But these are formal fit errors only. The paper's own systematics are:
   - ≲3% at the Sun, i.e. about ±7 km/s (the abstract says 2–5%);
   - ±0.46 km/s/kpc on the slope.
2. **New finding: Eilers's Table 1 mixes two conventions.**
   - The 21 kpc exponential was fitted to √⟨v_R²⟩.
   - But the code puts ∂ln⟨v_R²⟩/∂lnR = −R/21 kpc into the Jeans equation. The self-consistent term is −2R/21 kpc.
   - Three independent checks confirm this:
     - the code, in both the Nov-2018 commit and master;
     - recomputing Table 1 from the Fig. 1 profiles with −R/21 reproduces it to ≤0.01 km/s;
     - Ou+2024's table is reproduced only with −2R/25, and Jiao+2026 writes −2R/h_σ explicitly.
   - Effect: Eilers's v_c is about 0.9–1.9 km/s too low at 5–21 kpc. At R☉ the correction is +1.35 km/s, giving ≈ 230.2.
3. **Jiao+2023's "~2 × 10¹¹ M☉" is M_dyn = M_bar + M_vir,DM.** That is an Einasto halo extrapolated to R_vir ≈ 121 kpc (200 ρ_cr), plus baryons.
   - Abstract: 2.06 (+0.24/−0.13) × 10¹¹ M☉.
   - Body: 1.99 × 10¹¹ from their own curve, 2.13 × 10¹¹ from Ou's curve.
   - Their "strict, unsurpassable" upper limit is 5.4 × 10¹¹ M☉.
   - Their curve is a re-reduction of Wang+2023's Gaia-DR3 Lucy-inversion data, not new data.
4. **The 2026 review exists.** arXiv:2608.10189 is Melchiorri & Ruchika, New Astronomy Reviews 103, 101758 (DOI verified).
5. **Newer work since the spec was written:**
   - **For a light halo:** Jiao+2026 (ApJ 1011, 235) re-derives the curve from Ou's APOGEE sample. It measures the tracer density, includes the cross term, and finds a Keplerian slope (γ = −0.50 ± 0.10 beyond about 16 kpc) and M_dyn = 2.01 (+0.10/−0.08) × 10¹¹ M☉.
   - **Arguing the decline may be a bias:**
     - Koop+2024: a truncated tracer disc can fake the decline; Jeans biases reach up to 15%.
     - Ou+2025: FIRE-2 simulations show 5–20% biases.
     - Oman & Riley 2024: correlated errors change the fitted halo mass.
     - DESI DR2 halo stars: M200c = 1.19 (+0.14/−0.12) × 10¹² M☉. Their enclosed mass agrees with the rotation curves at 20 kpc and departs from them only beyond.
6. **The three published curves agree to a few km/s at 15–22 kpc,** but they differ in ways that matter if combined:
   - R☉: 8.122, 8.178 and 8.34 kpc;
   - solar velocity;
   - error content: Eilers and Ou list statistical errors only, Jiao lists statistical ⊕ systematic.
   - None is on VizieR. The arXiv TeX tables are the machine-readable copies, and all are copied below.
7. **APOGEE DR17 access:**
   - VizieR III/286 works on the **CfA mirror** (the CDS main site returned 404 all evening).
   - The astroNN VAC (647 MB) has distances and Galactocentric coordinates, but in a different solar frame (R0 = 8.125 kpc, v_φ☉ = 242 km/s).
   - The Hogg+2019 parallax catalogue (2.6 MB, Zenodo) joins to III/286 on the APOGEE/2MASS ID. That is a cheap way to reproduce Eilers's curve.

---

## Q1. Eilers, Hogg, Rix & Ness 2019 (ApJ 871, 120; arXiv:1810.09466)

**Source:** arXiv v2 (4 Dec 2018, "Accepted for publication in ApJ"), file `main.tex`. Equation numbers below are as in the arXiv PDF.

### 1.1 The Jeans equation (Sect. 4)

- **Eq. (3)**, the cylindrical axisymmetric Jeans equation (Binney & Tremaine eq. 4.222a, steady state):
  ∂(ν⟨v_R²⟩)/∂R + ∂(ν⟨v_R v_z⟩)/∂z + ν[(⟨v_R²⟩ − ⟨v_φ²⟩)/R + ∂Φ/∂R] = 0
- **Eq. (4)**, with v_c² = R ∂Φ/∂R (Eq. 1):
  **v_c² = ⟨v_φ²⟩ − ⟨v_R²⟩ (1 + ∂lnν/∂lnR + ∂ln⟨v_R²⟩/∂lnR)**
- **Kept:** the second moments ⟨v_φ²⟩ and ⟨v_R²⟩ (so the asymmetric drift is built in), the tracer-density term and the dispersion-gradient term.
- **Dropped:** the second term of Eq. (3), **∂(ν⟨v_R v_z⟩)/∂z**.
  - The text right after Eq. (4) calls it "the cross-term ⟨v_R v_φ⟩". That is a typo; Sect. 5.2 names it correctly as ∂ν⟨v_R v_z⟩/∂z.
  - The stated justification: "∼2–3 orders of magnitude smaller … out to R ∼ 18 kpc and hence effects the circular velocity at the ∼1% level".
- **Eq. (5): V ← ⟨v vᵀ⟩ − C_v**, which subtracts the measurement covariance. Then ⟨v_R²⟩ ← V_RR and ⟨v_φ²⟩ ← V_φφ.
- **Binning:** annuli at least ΔR = 0.5 kpc wide, or wider to hold at least three stars (code: `dr = 0.5`, `min_stars_per_bin = 3`).
- **Errors:** bootstrap with 100 samples. R < 5 kpc is excluded because of the bar.

### 1.2 Tracer density (h_R)

- **Eq. (6): ν(R) ∝ exp(−R/R_exp), with R_exp = 3 kpc** ("in good agreement with previous studies", citing Bland-Hawthorn & Gerhard 2016).
- The reason given: "we do not know the selection function of APOGEE precisely enough to determine the profile from the data itself".
- Code: `dlnrho_dlnR = (-mean_XS_cyl_annulus[:, 0]) / rho_R_exp`, with `rho_R_exp = 3.`.

### 1.3 How ∂ln⟨v_R²⟩/∂lnR is modelled — and a convention error

**What the paper says.** Text: "We then obtain the estimate √V_RR(R) from the data itself. We subsequently model this dependency with an exponential function and find a scale length of R′_exp ≈ 21 kpc beyond the inner 5 kpc." The Fig. 1 legend reads √V_RR ∝ exp(−R/21 kpc).

**What the code does.** The repository is GitHub `aceilers/spectroscopic_parallax`, file `rotation_curve_uncertainties.py`. It is identical in commit 1d837aea6f (2018-11-23, before arXiv v2) and in master (e306952c39, 2019-03-29).
- It fits `theta[0]*np.exp(-R/theta[1])` to `np.sqrt(vtilde_annulus[idx5:, 0, 0])`, which is √V_RR for R > 5 kpc.
- It then computes:
```
dlnvR2_dlnR = (-mean_XS_cyl_annulus[:, 0]) / vrr_R_exp
HWRnumber = 1 + dlnrho_dlnR + dlnvR2_dlnR
vc_annulus = np.sqrt(vtilde_annulus[:, 1, 1] - HWRnumber * vtilde_annulus[:, 0, 0])
```

**Why this is inconsistent.** If √V_RR ∝ e^(−R/L), then ln V_RR = const − 2R/L. So ∂lnV_RR/∂lnR = −2R/L, not −R/L.

**Check (derived).**
- I read √V_RR and √V_φφ for each bin from the vector Fig. 1. The fitted scale length on the yellow curve reads 21.05 kpc.
- Evaluating Eq. (4) with −R/3 and −R/21 reproduces **every** Table 1 entry to ≤0.01 km/s.
- So Table 1 was computed with −R/21.

**Size of the effect (derived).**
- The difference is Δ(v_c²) = V_RR·R/L, so Δv_c ≈ V_RR·R / (2 L v_c).
- With the Fig. 1 profiles, the self-consistent curve is higher by **+0.9 to +1.9 km/s at 5–21 kpc**, and **+1.35 km/s at R = 8.19 kpc** (v_c(R☉) ≈ 230.2).
- In the sparse bins beyond 21 kpc it is higher by +2.2 to +5.7 km/s.
- This is mostly a shift of the whole curve. The slope barely changes. It is inside the paper's 2–3% systematic, but about 7× the quoted ±0.2 km/s.
- Ou+2024 and Jiao+2026 both use the self-consistent −2R/L (see Q3 and Q5).

### 1.4 Sample cuts and N (Sect. 2)

**Parent sample: 44,784 stars.**
- Data: APOGEE DR14 spectra; Gaia DR2 G, G_BP, G_RP; 2MASS J, H, K; WISE W1, W2.
- Selection: 0 ≤ log g ≤ 2.2 (upper red giant branch, more luminous than the red clump), plus the Hogg+2019 quality cuts.

**Rotation-curve sample: 23,129 stars.** The cuts are:
- a 60° wedge (±30°) from the Galactic centre towards the Sun;
- |z| ≤ 0.5 kpc, **or** |z|/R ≤ tan 6°;
- stars with |v_z| > 100 km/s excluded;
- [α/Fe] < 0.12;
- R < 5 kpc dropped.

**Code differences:**
- The α cut is on APOGEE `ALPHA_M` ([α/M]): `labels['ALPHA_M'] < .12`.
- The v_z cut is one-sided: `cut_vz = (XS_cart_true_n[:, 5] < 100)`.
- There is no T_eff cut in the paper or the code. The parent cuts in `parent_sample.py` are:
  - 0 < LOGG ≤ 2.2;
  - K > 0;
  - finite bp_rp, w1mpro and w2mpro;
  - unique APOGEE_ID;
  - `phot_variable_flag != 'VARIABLE'`.

### 1.5 R0, z☉ and solar velocity (end of Sect. 3)

- R☉ = **8.122 ± 0.031 kpc** (GRAVITY 2018).
- z☉ ≈ **0.025 kpc** (Jurić 2008).
- v☉ ≈ **(−11.1, 245.8, 7.8) km/s**, "derived from the proper motion of Sgr A*" (Reid & Brunthaler 2004). The paper adds: "our method does not require any knowledge of the local standard of rest".
- **Code check:**
  - `pm_gal_sgrA = [-6.379, -0.202] mas/yr`, and the solar v_Y, v_Z are computed as −R0·μ. With R0 = 8.122 this gives 245.6 and 7.78 km/s. Getting 245.8 would need R0 ≈ 8.128.
  - Zhou+2023, which follows Eilers, quotes 245.6 km/s.
  - The Galactocentric-frame call in that script is commented out, so the exact v☉ behind Table 1 is **UNVERIFIED** (245.6 or 245.8).

### 1.6 v_c(R0) and slope

- **Eq. (7):** v_c(R) = (229.0 ± 0.2) km/s − (1.7 ± 0.1) km/s/kpc · (R − R☉).
- The text calls these "a formal uncertainty of the fit".
- The fit (code `fit_rot_curve.py`): emcee with 100 walkers × 200 steps, first 100 discarded; flat priors slope ∈ [−100, 0], intercept ∈ [100, 500]; run on all bins with R ≥ 5 kpc.
- **Derived check:** a weighted least-squares line through Table 1, with σ = mean of σ⁻ and σ⁺, gives 229.02 ± 0.22 km/s and −1.737 ± 0.052 km/s/kpc. Its χ² is 93 for 36 degrees of freedom, so the straight line is only an approximation to the bootstrap errors.
- A flat curve "is excluded by our estimate with >3σ significance" (Sect. 6).

### 1.7 Systematic error budget (Sect. 5.2 and Fig. 4)

| Source | Paper text (Sect. 5.2) |
|---|---|
| Tracer scale length R_exp = 3 ± 1 kpc | "∼2% level" — called the dominant term at the Sun |
| Exponential → power law (α = −2.7, same slope at R☉) | "increases with distance … to 2–3% for R ≲ 20 kpc" |
| Neglected ∂ν⟨v_R v_z⟩/∂z | "1% level out to R ∼ 18 kpc", possibly larger beyond |
| 60° wedge split into two 30° wedges | σ_vc(R☉) ≈ **2.02 km/s** (≲1%); slope systematic ≈ **0.46 km/s/kpc** (∼27%) |
| R☉ error (31 pc) and Sgr A* proper motion (σ_μl = 0.026, σ_μb = 0.019 mas/yr) | "≲1%" |
| **Total** | **"2–5% level out to R ∼ 20 kpc"**, rising beyond; **"≲3%" at the Sun** |

Other statements in the paper:
- The abstract says "∼2–5%" and the Summary says "∼2–3%".
- A flat curve would need R_exp < 1 kpc.
- The Fig. 4 caption calls the wedge split and R☉ terms "≲1%".

**Fig. 4 read-back** (my extraction from `systematics.pdf`; Δv_sys/v_c in %). The black total equals the quadrature sum of the components: at 8.19 kpc the components give 2.05% and the curve reads 2.05%.

| R (kpc) | Total | Cross term | R_exp ±1 kpc | Power law | Wedge split | R☉ | Sgr A* proper motion |
|---|---|---|---|---|---|---|---|
| 8.19 | 2.05 | 1.26 | 1.55 | 0.05 | 0.00 | 0.26 | 0.39 |
| 10.26 | 2.14 | 1.17 | 1.47 | 0.83 | 0.10 | 0.42 | 0.41 |
| 12.25 | 1.98 | 0.05 | 1.27 | 1.16 | 0.78 | 0.45 | 0.42 |
| 15.22 | 3.87 | 2.08 | 1.96 | 2.49 | 0.28 | 0.62 | 0.40 |
| 17.75 | 6.25 | 4.39 | 2.16 | 3.20 | 2.10 | 0.57 | 0.41 |
| 19.71 | 5.82 | 3.96 | 1.68 | 2.69 | 2.72 | 0.73 | 0.47 |
| 20.27 | 8.36 | 5.63 | 2.41 | 3.96 | 4.04 | 0.28 | 0.50 |
| 20.78 | 9.27 | 3.93 | 1.74 | 2.88 | 7.34 | 2.23 | 0.51 |
| 21.24 | 10.51 | 1.16 | 2.36 | 4.00 | 9.26 | 1.26 | 0.52 |
| 24.82 | 11.30 | 1.88 | 2.85 | 5.31 | 9.35 | 0.48 | 0.50 |

- The total runs off the top of the axis (>12%) at 21.8–24.6 kpc.
- The figure's cross-term curve is larger than the text says: 2.1% at 15.2 kpc and 4.4% at 17.75 kpc, against the text's "1% out to 18 kpc".
- The 2.02 km/s wedge number in the text is the difference between the two wedges' *linear-fit* v_c(R☉), not a bin-by-bin value. That is why the bin-by-bin wedge curve is ≈0 at 8.19 kpc.

### 1.8 Table 1 (copied from `main.tex`, deluxetable `tab:measurements`)

The errors are bootstrap only. Fig. 3 caption: "The errorbars are estimated via bootstrapping and do not include any systematic uncertainties." Column order is σ⁻ then σ⁺. R is the mean R of the stars in each bin (code).

| R (kpc) | v_c (km/s) | σ⁻ | σ⁺ |
|---|---|---|---|
| 5.27 | 226.83 | 1.91 | 1.90 |
| 5.74 | 230.80 | 1.43 | 1.35 |
| 6.23 | 231.20 | 1.70 | 1.10 |
| 6.73 | 229.88 | 1.44 | 1.32 |
| 7.22 | 229.61 | 1.37 | 1.11 |
| 7.82 | 229.91 | 0.92 | 0.88 |
| 8.19 | 228.86 | 0.80 | 0.67 |
| 8.78 | 226.50 | 1.07 | 0.95 |
| 9.27 | 226.20 | 0.72 | 0.62 |
| 9.76 | 225.94 | 0.42 | 0.52 |
| 10.26 | 225.68 | 0.44 | 0.40 |
| 10.75 | 224.73 | 0.38 | 0.41 |
| 11.25 | 224.02 | 0.33 | 0.54 |
| 11.75 | 223.86 | 0.40 | 0.39 |
| 12.25 | 222.23 | 0.51 | 0.37 |
| 12.74 | 220.77 | 0.54 | 0.46 |
| 13.23 | 220.92 | 0.57 | 0.40 |
| 13.74 | 217.47 | 0.64 | 0.51 |
| 14.24 | 217.31 | 0.77 | 0.66 |
| 14.74 | 217.60 | 0.65 | 0.68 |
| 15.22 | 217.07 | 1.06 | 0.80 |
| 15.74 | 217.38 | 0.84 | 1.07 |
| 16.24 | 216.14 | 1.20 | 1.48 |
| 16.74 | 212.52 | 1.39 | 1.43 |
| 17.25 | 216.41 | 1.44 | 1.85 |
| 17.75 | 213.70 | 2.22 | 1.65 |
| 18.24 | 207.89 | 1.76 | 1.88 |
| 18.74 | 209.60 | 2.31 | 2.77 |
| 19.22 | 206.45 | 2.54 | 2.36 |
| 19.71 | 201.91 | 2.99 | 2.26 |
| 20.27 | 199.84 | 3.15 | 2.89 |
| 20.78 | 198.14 | 3.33 | 3.37 |
| 21.24 | 195.30 | 5.99 | 6.50 |
| 21.80 | 213.67 | 15.38 | 12.18 |
| 22.14 | 176.97 | 28.58 | 18.57 |
| 22.73 | 193.11 | 27.64 | 19.05 |
| 23.66 | 176.63 | 18.67 | 16.74 |
| 24.82 | 198.42 | 6.50 | 6.12 |

The TeX also holds nine commented-out inner bins (0.86–4.75 kpc) that were not published.

### 1.9 Halo fit (Sect. 5.3)

- **Baryons:** fixed, from Pouliasis+2017 model I (Miyamoto–Nagai thin and thick discs, Plummer bulge).
- **Halo:** NFW, fitted with emcee. Flat priors: M_vir ∈ [10¹⁰, 10¹⁵] M☉, c ∈ [0, 50]. Results are posterior means.
- **Results:**
  - **M_vir = (7.25 ± 0.25) × 10¹¹ M☉** in the text, but **(7.25 ± 0.26)** in the abstract — the paper is internally inconsistent.
  - c = 12.8 ± 0.3; R_vir = 189.3 ± 2.2 kpc; R_s = 14.8 ± 0.4 kpc.
  - ρ0 = (1.06 ± 0.09) × 10⁷ M☉/kpc³.
  - ρ_dm(R☉) = **0.30 ± 0.03 GeV/cm³**, assuming a spherical halo.
  - Dark matter dominates for R ≳ 14 kpc.
- The paper never states the virial overdensity (a TeX comment reads "% should this be 200 kpc?").
  - Derived: M_vir and R_vir together imply a mean density of 200.4 ρ_crit for h = 0.677, so the fit is consistent with Δ = 200 ρ_crit.

### 1.10 Data and code

- The paper says: "The complete data and code of this work is available at https://doi.org/10.5281/zenodo.1468053 and https://github.com/aceilers/spectroscopic_parallax."
- The Zenodo record holds the **parallax catalogue** (see Q2), not the rotation-curve table.
- The curve exists only as Table 1 above. It is not on VizieR: the CfA mirror reports J/ApJ/871/120 as "not found".

---

## Q2. Hogg, Eilers & Rix 2019 (AJ 158, 147; arXiv:1810.09468)

**Source:** arXiv v1 only (22 Oct 2018, "Submitted to ApJ"), file `sp.tex`. The revised text is on GitHub as `paper/sp.tex`, and its key numbers are identical. The revision adds:
- comparisons with Schultheis and with StarHorse ("scatter at the 15-percent level for stars at distances <8 kpc", no visible bias);
- a comparison with astroNN;
- a statement that cuts are made on Gaia *uncertainties* and never on parallax;
- the Zenodo link.

### 2.1 Model

- **Eq. (1): ϖ_n = exp(θ·x_n) + noise.** In words, the log parallax (equivalently the distance modulus) is linear in the features.
- **Features:** x_n = [1, G, BP, RP, J, H, K, W1, W2, ln f_1 … ln f_7405], so **D = 7414**.
  - The 7405 APOGEE pixels are those left "after cutting out pixels that rarely or never get data".
  - W1 and W2 are `w1mpro`/`w2mpro` from the Gaia-archive AllWISE crossmatch.
- **Likelihood, Eq. (2):** χ²(θ) = Σ_n [ϖ_n − exp(θ·x_n)]² / σ_n², i.e. Gaussian in parallax space.
  - σ_n is Gaia's own parallax uncertainty, treated as "known Gaussian noise".
  - The features are assumed much less noisy than the parallaxes.
  - "The model training involves no logarithms or inverses of the Gaia parallaxes, and needs no cut on the Gaia parallax signal-to-noise ratio."
  - Negative parallaxes are kept. The paper says "We never cut on parallax or parallax signal-to-noise".
- **Gaia zero-point:** ϖ0 = **+0.048 mas** is added. Gaia's recommended all-sky value was 0.029 mas; 0.048 was preferred by cross-validation, and the revision adds "not strongly preferred statistically".
- **Regularisation, Eq. (3):** θ̂ ← argmin_θ [½ χ²(θ) + λ ‖P·θ‖₁], where P keeps only the spectral-pixel coefficients.
  - λ is set by cross-validation.
  - The L1 penalty "zeros out about 75 percent of the model coefficients".
- **Optimisation:** the problem is non-convex. It is initialised on training stars with parallaxes better than 5%, then solved with L-BFGS-B.
- **Prediction:**
  - Eq. (4): ϖ_sp = exp(θ̂·x_m).
  - Eq. (5): σ_m² = ϖ_m² θ̂ᵀ C_m θ̂, where C_m is the diagonal feature covariance.
  - Two-fold A/B: the model trained on A predicts B and vice versa, so no star is predicted by a model trained on itself.
- **Sample:**
  - APOGEE DR14, 0 < log g < 2.2.
  - Colour cuts, which together remove about 2%: Eq. (6) (J − K) < 0.4 + 0.45 (BP − RP); Eq. (7) (H − W2) > −0.05.
  - This gives the **Parent Sample of 44,784**.
  - The **Training Set (28,226 stars)** also requires: Eq. (8) parallax_error < 0.1 mas; Eq. (9) visibility_periods_used ≥ 8; Eq. (10) astrometric_chi2_al / √(astrometric_n_good_obs_al − 5) ≤ 35.
- **Precision:**
  - Better than 9% for high-S/N stars.
  - Abstract: "uncertainties of a few to 15 percent, depending on data quality"; "10-percent distance estimates out to heliocentric distances of 20 kpc".
  - Derived from the catalogue: median fractional spectrophotometric-parallax error 6.8% (16th–84th percentile 4.8–9.2%).

### 2.2 Where the catalogue lives (tested 2026-12-10)

**Zenodo 1468053**, "Spectrophotometric Parallaxes" (2018-10-21, CC-BY-4.0).
- API https://zenodo.org/api/records/1468053 returned HTTP 200.
- https://doi.org/10.5281/zenodo.1468053 redirects (302) to https://zenodo.org/records/1468053 (200).
- File `data_HoggEilersRix2018.fits`: **2,649,600 B**, md5 `efc8f8f67a992a74395d2e51d242c2bd` (matched after download). Download took 1.48 s (1.79 MB/s).

**Contents: 44,784 rows × 7 columns.**

| Column | Format | Notes |
|---|---|---|
| `2MASS_ID` | 18A | |
| `Gaia_parallax` | D | mas |
| `Gaia_parallax_err` | D | mas |
| `spec_parallax` | D | mas |
| `spec_parallax_err` | D | mas |
| `training_set` | K | 28,226 ones, 16,558 zeros |
| `sample` | 1A | A = 22,349, B = 22,435 |

- 30 rows have NaN Gaia values.
- There are no coordinates and no Gaia source_id. Join on 2MASS ID, which equals the APOGEE_ID (`APOGEE` column of VizieR III/286).
- Whether `Gaia_parallax` already includes the +0.048 mas offset is **UNVERIFIED**.

**VizieR copy: J/AJ/158/147/table1.** HTTP 200 on the CfA mirror. Columns: 2MASS, Plx, e_Plx, Plxsp, e_Plxsp, Set, Sample, plus SimbadName, _RA, _DE. Dataset DOI 10.26093/cds/vizier.51580147. The CDS main site was down (see Q7).

---

## Q3. Ou, Eilers, Necib & Frebel 2024 (MNRAS 528, 693; arXiv:2303.12838)

### 3.1 Versions

- **arXiv v2** (26 May 2023; v1 22 Mar 2023): `ms.tex`, `tab01.tex`–`tab03.tex`.
- **Published version:** MNRAS 528(1), 693–710; published 2024-01-13 (Crossref); accepted 2023 Dec 28; DOI 10.1093/mnras/stae034.
  - Open PDF via NSF PAR: https://par.nsf.gov/servlets/purl/10585280 (HTTP 200, 19,568,400 B).
- **Published Tables 1 and 3 are identical to arXiv v2.**
- **Numbering in the published version:**
  - Equations: Jeans = (7), v_c² = (8), double exponential = (9), Hernquist = (10), Einasto = (12), c200 = (13).
  - Figures: Fig. 4 = dispersions, Fig. 5 = curve compared with Eilers, Fig. 6 = systematics. These are arXiv v2 Figs. 3, 4 and 5; the published version adds a histogram of parallax uncertainties as Fig. 2.
- **Text added in the published version:**
  - masking stars beyond 20 kpc changes the σ_R scale length by only about 0.5 kpc, giving ≲0.01 km/s in v_c;
  - the A/B split is stable.

### 3.2 Data, distances, N, R range

- **Data:** APOGEE DR17 giants (log g 0–2.2) with Gaia DR3, 2MASS and WISE. Two colour cuts remove 2.5%.
- **Parent sample:** 120,309 stars ("nearly tripled" from 44,784).
- **Distances:** spectrophotometric parallaxes from the Hogg+2019 model, retrained.
  - Features: 8 photometric + 7,451 spectral pixels + a constant (D = 7460).
  - Gaia DR3 parallax zero-point: +17 μas. Regularisation λ = 140 (scanned from 10 to 240).
  - Median error about 8%, against 14% for Gaia. 2.5× (10×) more precise than Gaia beyond 3 (18) kpc.
  - For parallax_over_error > 20: median |Δϖ| ≈ 0.012 mas, about 7.5%.
- **Frame:** R☉ = **8.178 kpc** (GRAVITY 2019); z☉ = **0.0208 kpc** (Bennett & Bovy 2019); v☉ = **(5.1, 247.3, 7.8) km/s**.
- **Rotation-curve cuts:**
  - [α/Fe] < 0.12;
  - |v_z| < 100 km/s;
  - |z| < 1 kpc, **or** |z|/R < tan(π/30);
  - 60° wedge;
  - R > 6 kpc.
- **N = 33,335 stars.** 20 of them are at R > 25 kpc. 244 are at R > 20 kpc, and only 3 of those are on eccentric orbits (appendix).
- **R range of the bins:** 6.27–27.31 kpc (37 bins).
- **Jeans method:** "carried out in the same way described in Eilers+2019".
  - Cross term omitted.
  - ν ∝ exp(−R/3 kpc).
  - "The radial velocity tensor (⟨v_R²⟩) profile is also modeled by an exponential function but with an estimated scale length of ∼25 kpc."
  - At least 5 stars per bin; R is the weighted mean of the stars in the bin; dispersion errors are bootstrap with 100 samples.
- **Convention check (derived):** I read √⟨v_R²⟩ and √⟨v_φ²⟩ from arXiv v2 Fig. 3 and evaluated Eq. (8) with ∂lnν/∂lnR = −R/3.
  - Table 1 is reproduced to ≲0.2 km/s for R < 17 kpc (≤1.4 km/s further out) **only with ∂ln⟨v_R²⟩/∂lnR = −2R/25 kpc**. That is the self-consistent form for σ_R ∝ e^(−R/25 kpc).
  - Using −R/25 gives values 1–4.6 km/s too low.
  - So part of Ou's "∼5 km/s offset vs Eilers at R < 15 kpc" comes from Eilers's convention (+1–2 km/s). The rest comes from the frame (v_y 247.3 vs 245.8) and the sample.

### 3.3 What changed from Eilers+2019

| Item | Eilers+2019 | Ou+2024 |
|---|---|---|
| Spectra | APOGEE DR14 | APOGEE DR17 |
| Astrometry | Gaia DR2, +0.048 mas offset | Gaia DR3, +0.017 mas offset |
| Parent sample / curve sample | 44,784 / 23,129 | 120,309 / 33,335 |
| R☉, z☉ | 8.122, 0.025 kpc | 8.178, 0.0208 kpc |
| v☉ (km/s) | (−11.1, 245.8, 7.8) | (5.1, 247.3, 7.8) |
| Vertical cut | \|z\| ≤ 0.5 kpc or ≤ 6° | \|z\| < 1 kpc or < 6° |
| Inner limit | R ≥ 5 kpc | R > 6 kpc |
| Minimum stars per bin | 3 | 5 |
| σ_R model | √V_RR ∝ e^(−R/21), applied as −R/21 | ∝ e^(−R/25), applied as −2R/25 |
| Bins | 5.27–24.82 kpc (38) | 6.27–27.31 kpc (37) |

### 3.4 Table 1 (copied from `tab01.tex`), with systematics read back from Fig. 5

**Columns.**
- The column order is **σ⁺ then σ⁻**, the reverse of Eilers.
- Table 1 does not say what its errors contain. They are presumably bootstrap-only, as in Eilers, with systematics shown separately in arXiv v2 Fig. 5 / published Fig. 6. Jiao+2023 added those systematics to Ou's points themselves.
- "sys %" is my read-back of the black total curve in arXiv v2 `fig05.pdf`, and "sys (km/s)" is that fraction times v_c (derived).
- The figure's y-axis stops at 10%, so three bins are off scale. The text says the total reaches "over 15%" beyond 22 kpc.

| R (kpc) | v_c (km/s) | σ⁺ | σ⁻ | N_star | sys % (Fig.) | sys (km/s) |
|---|---|---|---|---|---|---|
| 6.27 | 231.07 | 1.28 | 1.00 | 764 | 1.73 | 4.0 |
| 6.78 | 230.93 | 0.97 | 0.97 | 676 | 2.43 | 5.6 |
| 7.28 | 232.87 | 1.13 | 0.79 | 812 | 2.22 | 5.2 |
| 7.86 | 234.14 | 0.63 | 0.62 | 1631 | 1.61 | 3.8 |
| 8.19 | 232.83 | 0.56 | 0.55 | 2270 | 2.05 | 4.8 |
| 8.71 | 231.27 | 0.54 | 0.66 | 1445 | 1.87 | 4.3 |
| 9.23 | 230.47 | 0.44 | 0.46 | 2179 | 1.91 | 4.4 |
| 9.72 | 229.16 | 0.54 | 0.43 | 2505 | 2.04 | 4.7 |
| 10.24 | 229.37 | 0.25 | 0.50 | 2560 | 1.88 | 4.3 |
| 10.74 | 227.95 | 0.53 | 0.34 | 2528 | 2.05 | 4.7 |
| 11.23 | 227.09 | 0.44 | 0.46 | 2692 | 2.30 | 5.2 |
| 11.73 | 227.15 | 0.35 | 0.45 | 2419 | 2.02 | 4.6 |
| 12.23 | 226.90 | 0.39 | 0.41 | 2285 | 2.17 | 4.9 |
| 12.73 | 225.61 | 0.64 | 0.53 | 1994 | 2.31 | 5.2 |
| 13.22 | 224.95 | 0.66 | 0.69 | 1665 | 2.30 | 5.2 |
| 13.72 | 222.79 | 0.68 | 0.53 | 1308 | 2.28 | 5.1 |
| 14.22 | 222.13 | 1.04 | 0.64 | 938 | 2.76 | 6.1 |
| 14.73 | 220.08 | 0.65 | 0.89 | 641 | 2.39 | 5.3 |
| 15.24 | 218.25 | 1.14 | 0.79 | 449 | 2.76 | 6.0 |
| 15.72 | 221.16 | 1.06 | 1.24 | 322 | 3.02 | 6.7 |
| 16.24 | 218.30 | 2.17 | 1.88 | 243 | 3.02 | 6.6 |
| 16.77 | 217.07 | 1.39 | 1.35 | 164 | 3.34 | 7.3 |
| 17.21 | 219.56 | 1.80 | 1.69 | 150 | 3.03 | 6.7 |
| 17.77 | 215.49 | 1.98 | 2.08 | 114 | 3.00 | 6.5 |
| 18.23 | 214.62 | 2.24 | 1.59 | 102 | 3.64 | 7.8 |
| 18.73 | 210.89 | 1.42 | 1.32 | 94 | 3.61 | 7.6 |
| 19.22 | 208.48 | 2.20 | 1.65 | 71 | 3.10 | 6.5 |
| 19.71 | 205.97 | 1.20 | 1.55 | 70 | 3.47 | 7.1 |
| 20.22 | 202.97 | 1.55 | 2.25 | 65 | 2.67 | 5.4 |
| 20.72 | 195.16 | 2.60 | 1.97 | 46 | 2.35 | 4.6 |
| 21.22 | 200.20 | 2.84 | 1.45 | 38 | 2.49 | 5.0 |
| 21.72 | 201.11 | 2.72 | 3.81 | 30 | 4.05 | 8.1 |
| 22.27 | 196.79 | 4.82 | 6.25 | 14 | 5.06 | 10.0 |
| 22.71 | 218.65 | 14.93 | 17.54 | 11 | >10 (off scale) | >22 |
| 23.40 | 192.49 | 4.25 | 4.8 | 22 | 9.12 | 17.6 |
| 25.02 | 191.48 | 6.41 | 9.61 | 11 | >10 (off scale) | >19 |
| 27.31 | 172.98 | 15.82 | 17.07 | 7 | >10 (off scale) | >17 |

The N_star column sums to 33,335 (checked).

**Systematics text:**
- Individual terms are "between 1% to 5% up to R = 22 kpc, with a total systematic uncertainty between 2–4%".
- Beyond 22 kpc the total "is dominated by the neglected asymmetric drift correction term … reaching over 15%".
- The caption says the cross term is "<1% up to R = 20 kpc", but the read-back reaches 1.9%.

**Component read-back (%):**

| Component | Up to ~22 kpc | 22.27 | 22.71 | 23.40 | 25.02 | 27.31 |
|---|---|---|---|---|---|---|
| Cross term | 0.02–1.9 (to 21.7 kpc) | 2.85 | 7.79 | 5.31 | 8.75 | >10 |
| Power law | ≤2.66 (to 21 kpc) | — | 10.47 | 4.19 | 5.58 | 4.72 |
| R_exp ± 1 kpc | 1.0–2.0 | — | 5.32 | — | — | — |
| Wedge split | <1.7 | — | 6.21 | 5.69 | 3.36 | 5.35 |
| R☉ | <0.8 | — | 1.33 | — | — | — |
| Sgr A* proper motion | ≈0.4–0.5 | — | — | — | — | — |

A dash means no value was recorded for that bin.

### 3.5 Halo fits (Table 3; statistical errors only)

**Profiles:**
- gNFW: ρ = M0 / (4π r_s³) · 1 / [(r/r_s)^β (1 + r/r_s)^(3−β)].
- Einasto: ρ = M0 / (4π r_s³) · exp[−(r/r_s)^α]. Note there is no "−1" and no 2/α factor, so r_−2 = (2/α)^(1/α) r_s.

**Definitions:**
- M200 and r200 use 200 ρ_crit with Planck 2020 cosmology.
- c200 = r200 / r_−2.

**Fit:** emcee, posterior medians with 16th–84th percentiles.
- Priors: M0 ∈ [0.1, 1000] × 10¹¹ M☉ (sampled in log); r_s ∈ [0, 20] kpc; slope ∈ [0, 2].
- The paper says "the best-fit parameter uncertainties are purely statistical and thus the lower limits of any expected total uncertainties".

| Quantity | Einasto (preferred) | gNFW |
|---|---|---|
| M0 | 0.62 (+0.12/−0.11) × 10¹¹ M☉ | 3.21 ± 0.07 × 10¹¹ M☉ |
| r_s | 3.86 (+0.35/−0.38) kpc | 5.26 (+0.15/−0.11) kpc |
| Slope | α = 0.91 (+0.04/−0.05) | β = 0.0258 (+0.0416/−0.0192); the posterior piles up at the prior edge, which the authors call problematic |
| **M200** | **1.81 (+0.06/−0.05) × 10¹¹ M☉** | **6.94 (+0.12/−0.11) × 10¹¹ M☉** |
| r200 | 119.35 (+1.37/−1.21) kpc | 186.81 (+1.07/−1.04) kpc |
| c200 | 13.02 (+0.11/−0.10) | 18.02 ± 0.18 |
| ρ_DM,☉ | 0.447 ± 0.004 GeV/cm³ | 0.405 ± 0.001 GeV/cm³ |
| J(θ < 15°) | 15.8 (+1.08/−0.93) × 10²² GeV² cm⁻⁵ | 33.1 (+1.38/−1.08) × 10²² GeV² cm⁻⁵ |
| χ²_ν | 2.97 | 7.79 |

**Baryons** (fixed; de Salas+2019 model B2; Ou Table 2):

| Component | M0 (M☉) | R_d (kpc) | z_d (kpc) |
|---|---|---|---|
| Stellar disc | 3.65 × 10¹⁰ | 2.35 | 0.14 |
| Warm dust | 2.2 × 10⁵ | 3.30 | 0.09 |
| Cold dust | 7.0 × 10⁷ | 5.00 | 0.10 |
| HI | 8.2 × 10⁹ | 18.24 | 0.52 |
| H₂ | 1.3 × 10⁹ | 2.57 | 0.08 |
| Hernquist bulge | 1.55 × 10¹⁰ | r_b = 0.70 | — |

### 3.6 Is the data on Zenodo or GitHub?

- Data statement: "Spectrophotometric parallaxes of stars derived from this study are available for download as online material accompanying this work" (MNRAS supplementary data).
- No Zenodo or GitHub copy was found.
- Not on VizieR: the CfA mirror reports J/MNRAS/528/693 as "Table or Catalog not found".
- The OUP article page returned a Cloudflare challenge (HTTP 403) to curl on 2026-12-10. The supplementary file's format and size are therefore **UNVERIFIED**.
- Jiao+2026 reproduced the selection "in our catalogue": 33,352 stars, 17 more than Ou's 33,335.

---

## Q4. Jiao, Hammer, Wang, Wang, Amram, Chemin & Yang 2023 (A&A 678, A208; arXiv:2309.00048)

**Source:** arXiv v4 (22 Sep 2023, "version compliant to that of A&A"); DOI 10.1051/0004-6361/202347513. Table numbering in the TeX: Table 1 = bulge, Table 2 = disc, **Table 3 = rotation curve** (`tab:rc_z3`), Table 4 = masses.

### 4.1 Which curve they used

**Their own curve is a re-derivation of Wang+2023** (ApJ 942, 12):
- Gaia DR3 only; Lucy's inversion method, a statistical deconvolution of parallax errors, so there are no per-star distances.
- Anticentre wedge 160° < l < 200°, |z| < 3 kpc, R☉ = 8.34 kpc.
- Their changes to Wang:
  - the gradient term ∂⟨V_R²⟩/∂R is measured from a 1-kpc bin **centred on each point**;
  - the 27.5 kpc point is dropped;
  - the 24.5 kpc point comes out 8 km/s lower than in Wang (Wang 194.4 → 187.12).

**Mass fits:** run on this curve and on Ou+2024's curve. For Ou's curve, they added Ou's Fig. 5 systematics themselves; values off the top of that figure were set to 0.14 (their footnote).

**Zhou+2023:** compared but not used. Their Appendix B judges Zhou's distances overestimated beyond 10 kpc.

**Equations:**
- Eq. (1) is the Jeans equation including the ∂(ν⟨V_R⟩)/∂t term and the cross term.
- **Eq. (2): V_c² = ⟨V_φ²⟩ + (R − h_R)/h_R · ⟨V_R²⟩ − R ∂⟨V_R²⟩/∂R − R ∂⟨V_R V_z⟩/∂z.**
  - Tracer scale length **h_R = 2.5 kpc** (Jurić 2008).
  - Eq. (3): ⟨V_X²⟩ = ⟨V_X⟩² + σ².
- The cross term is **neglected** in the curve and treated as a systematic.

### 4.2 Systematics (their Sect. 2.2; Fig. 4 = `sys.pdf`)

| Source | Paper text |
|---|---|
| Cross term | "smaller than 2% below 23 kpc, and of up to ∼8% at 25.5 kpc"; <5% within 25 kpc if \|z\| < 2 kpc |
| h_R ± 1 kpc | "∼1%" |
| Power law (α = −2.25) | "less than 4%" |
| Split into 160–180° and 180–200° in l | "smaller than 2% within 22 kpc" |
| Total (Fig. 4 caption) | "at the 2% level up to R = 22.5 kpc" |

The authors suggest the systematics may be overestimated, in their paper and in Ou's.

### 4.3 Table 3 (copied), with my split into systematic and statistical parts

The text says "In our study, as well as in Ou 2023, error bars account for systematic uncertainties". The table σ is therefore statistical ⊕ systematic.

**How I split it (derived):**
- sys = (quadrature sum of the four component curves read from `sys.pdf`) × V_c;
- stat = √(σ² − sys²).

**Results of the split:**
- The implied statistical errors are close to Wang+2023's statistical errors (last column), within about 0.5 km/s in most bins. The differences come from the re-binning.
- The black "total systematic" curve in Fig. 4 is exactly σ/V_c (1.43% × 221.75 = 3.17 km/s at 9.5 kpc). So despite its caption, it **includes the statistical error**.
- The systematic-only part is about 0.9–1.9% within 22.5 kpc.

| R (kpc) | V_c (km/s) | σ (table) | sys (derived) | stat (derived) | Wang+2023 V_c ± stat |
|---|---|---|---|---|---|
| 9.5 | 221.75 | 3.17 | 1.95 | 2.50 | 221.3 ± 2.5 |
| 10.5 | 223.32 | 3.02 | 1.85 | 2.37 | 222.6 ± 2.4 |
| 11.5 | 220.72 | 3.47 | 2.30 | 2.60 | 220.5 ± 2.4 |
| 12.5 | 222.92 | 3.19 | 1.92 | 2.54 | 222.9 ± 2.4 |
| 13.5 | 224.16 | 3.48 | 2.49 | 2.43 | 224.1 ± 2.2 |
| 14.5 | 221.60 | 4.20 | 3.19 | 2.75 | 220.7 ± 2.3 |
| 15.5 | 218.79 | 4.75 | 4.05 | 2.49 | 218.1 ± 2.3 |
| 16.5 | 216.38 | 4.96 | 4.24 | 2.57 | 215.5 ± 2.4 |
| 17.5 | 213.48 | 6.13 | 5.47 | 2.77 | 213.0 ± 2.6 |
| 18.5 | 209.17 | 4.42 | 3.45 | 2.76 | 209.4 ± 2.9 |
| 19.5 | 206.25 | 4.63 | 3.53 | 3.01 | 205.4 ± 3.1 |
| 20.5 | 202.54 | 4.40 | 3.42 | 2.77 | 201.8 ± 2.7 |
| 21.5 | 197.56 | 4.62 | 3.36 | 3.19 | 198.4 ± 3.3 |
| 22.5 | 197.00 | 3.81 | 2.82 | 2.56 | 194.3 ± 3.5 |
| 23.5 | 191.62 | 12.95 | 12.80 | 2.03 | 193.7 ± 2.4 |
| 24.5 | 187.12 | 8.06 | 7.97 | 1.19 | 194.4 ± 2.1 |
| 25.5 | 181.44 | 19.58 | 17.96 | 7.79 | 178.5 ± 7.4 |
| 26.5 | 175.68 | 24.68 | 23.70 | 6.89 | 175.5 ± 5.8 |
| (27.5) | — | — | — | — | 175.3 ± 7.7 |

**Component read-back from Fig. 4 (%)**, listed for the bins 9.5 … 26.5:

| Component | Values |
|---|---|
| Cross term | 0.83, 0.38, 0.08, 0.36, 0.53, 0.43, 0.66, 0.41, 0.58, 0.55, 0.97, 1.14, 0.75, 0.82, 4.46, 3.32, 8.24, 1.96 |
| l-split | 0.28, 0.73, 1.02, 0.77, 0.96, 1.36, 1.72, 1.91, 2.49, 1.55, 1.41, 1.24, 1.52, 0.94, 4.96, 2.58, 5.25, 12.84 |
| Power law | ≤0.18 to 21.5 kpc, then 0.61, 0.22, 0.61, 1.58, 3.64 |
| h_R | ≤0.35 |
| Black curve | 1.43, 1.35, 1.57, 1.43, 1.55, 1.90, 2.17, 2.29, 2.87, 2.11, 2.25, 2.17, 2.34, 1.93, 6.76, 4.31, 10.79, 14.05 |

### 4.4 Slopes, the Keplerian test and masses

**Linear slope:**
- β = −(2.18 ± 0.23) km/s/kpc for their curve (R☉ = 8.34);
- β = −(2.22 ± 0.20) km/s/kpc for Ou's curve, with Ou's systematics added.

**Power law V ∝ R^γ beyond R > 19 kpc** (flat prior −10 to 5):
- **γ = −0.47 ± 0.15** for their curve;
- **−0.56 (+0.23/−0.22)** for Ou's curve;
- "a flat RC is rejected at a 3σ significance level".
- A Keplerian fit gives an enclosed mass of "approximately 1.95 × 10¹¹ M☉" for both curves.
- Abstract: "the decrease in velocity between 19.5 and 26.5 kpc is approximately 30 km/s … a Keplerian decline … starting at ∼19 kpc and ending at ∼26.5 kpc".
- Derived check: V(26.5)/V(19.5) = 0.852, against the Keplerian √(19.5/26.5) = 0.858.

**Mass model:**
- Einasto halo with flat priors on M0 = 4πh³ρ0 (10¹⁰–10¹⁴ M☉), h (0–20 kpc) and 1/n (0–5).
- Seven baryon models: B2, plus E/G bulges × CM/J/dJ discs, with M_bar = 0.557–0.616 × 10¹¹ M☉.
- **M_dyn = M_bar + M_vir(DM)**, where M_vir is enclosed within the radius where the mean DM density is **200 ρ_cr**, with **ρ_cr = 1.34 × 10⁻⁷ M☉/pc³** (Hinshaw 2013).
- The likelihood text says σ is "the statistical uncertainty", but the fitted error bars include systematics (their Sect. 4.1: "error bars account for systematic uncertainties").

**Table 4 (copied).** TW = this work, O23 = Ou's curve.

| Baryon model | M_bar | M_dyn TW | M_dyn O23 | M0 TW | M0 O23 | h TW | h O23 | n TW | n O23 |
|---|---|---|---|---|---|---|---|---|---|
| B2 | 0.616 | 2.05 (+0.08/−0.06) | 2.19 (+0.17/−0.12) | 3.72 (+0.45/−0.70) | 1.23 (+0.63/−0.58) | 11.41 (+1.15/−1.62) | 5.5 (+1.46/−1.56) | 0.43 (+0.12/−0.09) | 0.87 (+0.20/−0.15) |
| E dJ | 0.607 | 1.97 (+0.09/−0.06) | 2.07 (+0.15/−0.11) | 3.72 (+0.36/−0.63) | 1.82 (+0.64/−0.72) | 12.30 (+1.10/−1.63) | 7.3 (+1.46/−1.74) | 0.40 (+0.13/−0.09) | 0.73 (+0.18/−0.14) |
| E J | 0.603 | 1.97 (+0.09/−0.06) | 2.08 (+0.16/−0.11) | 3.72 (+0.36/−0.70) | 1.70 (+0.65/−0.72) | 12.21 (+1.12/−1.68) | 7.03 (+1.49/−1.79) | 0.40 (+0.13/−0.09) | 0.76 (+0.19/−0.14) |
| E CM | 0.589 | 1.97 (+0.09/−0.06) | 2.10 (+0.17/−0.12) | 3.55 (+0.43/−0.73) | 1.26 (+0.69/−0.61) | 11.63 (+1.20/−1.77) | 5.81 (+1.58/−1.71) | 0.43 (+0.14/−0.10) | 0.85 (+0.21/−0.16) |
| G dJ | 0.575 | 1.98 (+0.09/−0.07) | 2.14 (+0.17/−0.12) | 3.47 (+0.51/−0.78) | 1.02 (+0.64/−0.52) | 11.34 (+1.28/−1.86) | 4.99 (+1.52/−1.54) | 0.45 (+0.15/−0.10) | 0.94 (+0.21/−0.17) |
| G J | 0.571 | 1.98 (+0.09/−0.06) | 2.15 (+0.19/−0.13) | 3.39 (+0.50/−0.76) | 0.89 (+0.62/−0.51) | 11.29 (+1.26/−1.82) | 4.72 (+1.60/−1.64) | 0.45 (+0.14/−0.10) | 0.97 (+0.24/−0.18) |
| G CM | 0.557 | 1.99 (+0.10/−0.07) | 2.16 (+0.18/−0.13) | 3.31 (+0.58/−0.91) | 0.64 (+0.56/−0.38) | 10.63 (+1.40/−2.01) | 3.85 (+1.52/−1.35) | 0.49 (+0.16/−0.11) | 1.06 (+0.23/−0.19) |
| **Average** | | **1.99 (+0.09/−0.06)** | **2.13 (+0.17/−0.12)** | | | | | | |

Units: masses in 10¹¹ M☉, h in kpc.

**Summary figures quoted in the text:**
- 1.99 (+0.09/−0.06) × 10¹¹ M☉ at R_vir = 121.03 (+1.80/−1.23) kpc (their curve).
- 2.13 (+0.17/−0.12) × 10¹¹ M☉ at 123.80 (+3.21/−2.37) kpc (Ou's curve).
- Footnote: "the average value would be 2.06 (+0.24/−0.13) × 10¹¹ M☉" — this is the abstract's number.

**Upper limits:**
- Refitting with every point moved to its upper error bar gives 2.44–2.53 × 10¹¹ M☉ for their curve, and 3.8–5.4 × 10¹¹ M☉ for Ou's curve.
- "We consider the latter value [5.4 × 10¹¹] as an absolute upper limit"; the abstract calls it "a strict, unsurpassable limit".

**Other:**
- Local DM density: 0.011–0.012 M☉/pc³ (0.418–0.456 GeV/cm³).
- Derived: for B2 the DM part alone is 2.05 − 0.616 ≈ 1.4 × 10¹¹ M☉.

**Data availability:** none in the arXiv v4 TeX (no data-availability statement found). The curve exists only as Table 3. Not on VizieR: the CfA mirror reports J/A+A/678/A208 as "not found".

---

## Q5. Other Gaia-DR3-era curves and the 2024–2026 debate

### 5.1 Summary table

Journal references were checked with Crossref on 2026-12-10, except where an arXiv journal-ref is quoted. The v_c values are from the papers' TeX tables. "Stat" means statistical error only.

| Paper | Tracers / method | R range (kpc) | v_c near 20 kpc | v_c near 25 kpc | Slope (km/s/kpc) | Mass | Machine-readable |
|---|---|---|---|---|---|---|---|
| **Wang, Chrobáková, López-Corredoira & Sylos Labini 2023**, ApJ 942, 12 (arXiv:2211.05668) | Gaia DR3 RVS stars, Lucy inversion, 160° < l < 200°, \|Z\| < 3 kpc; R☉ 8.34, Z☉ 27 pc, (U,V,W)☉ = (11.1, 12.24, 7.25), V_LSR = 238; h_R 2.5, h_z 0.3 kpc | 9.5–27.5 | 20.5: 201.8 ± 2.7 (stat) | 24.5: 194.4 ± 2.1; 25.5: 178.5 ± 7.4 | −(2.3 ± 0.2) | none | TeX Table 1 (stat); the caption says \|Z\| < 3 kpc, the text in places says 2 |
| **Zhou, Li, Huang & Zhang 2023**, ApJ 946, 73 (arXiv:2212.10393) | 254,882 luminous RGB stars (APOGEE DR17 + LAMOST DR8), distances from gradient-boosted trees; curve sample 53,409; R0 8.122, z☉ 25 pc, v_φ☉ 245.6; h_R 2.13, R_σ 24 kpc; cut "V_Z ≤ 100" km/s as written, [Fe/H] > −1, [α/Fe] < 0.12 | 5.24–24.00 | 19.50: 210.46 ± 1.32 (162 stars); 20.41: 206.69 ± 1.71 (85) | 24.00: 200.64 ± 4.94 (10) | −1.83 ± 0.02 (stat) ± 0.07 (sys); v_c(R0) = 234.04 ± 0.08 ± 1.36 | NFW M200 = (8.05 ± 1.15) × 10¹¹, R200 = 192.37 ± 9.24 kpc, c = 11.80 ± 0.73, M_total = 8.47 ± 1.15 × 10¹¹; ρ☉ = 0.39 ± 0.03 GeV/cm³ | TeX Table 4 (bootstrap only, "systematics not included") |
| **Sylos Labini, Chrobáková, Capuzzo-Dolcetta & López-Corredoira 2023**, ApJ 945, 3 (arXiv:2302.01379) | "DR3+": Eilers+2019 merged with Wang+2023, 0.5-kpc bins | 5.25–27.25 | 19.75: 203.4 ± 3.3; 20.25: 201.2 ± 3.5 | 24.75: 193.4 ± 3.7; 25.25: 190.3 ± 10.4 | declining | NFW M_vir (10¹⁰ M☉): E19 80 ± 2, Wang 48 ± 3, DR3+ **65 ± 3** (c = 14.5 ± 0.5, H0 = 69); total 73 ± 3 × 10¹⁰ within R_vir = 183 kpc; dark-matter disc M_d = (1.6 ± 0.5) × 10¹¹ | TeX table |
| **Põder, Benito, Pata, Kipper et al. 2023**, A&A 676, A134 (arXiv:2309.02895) | 665,660 Gaia DR3 RGB stars, GSP-Phot distances, Bayesian Jeans | 5–14 only | — | — | **+0.4 ± 0.6** (flat); v_c(R0) = 233 ± 7 | log M_DM(<14 kpc) = 11.2 (+2.0/−2.3); ρ_DM = 0.41 (+0.10/−0.09) GeV/cm³ | Input sample on Zenodo 8014011 (see below); code at github.com/HEP-KBFI/gaia-tools |
| **Koop, Antoja, Helmi, Callingham & Laporte 2024**, A&A 692, A50 (arXiv:2405.19028) | 7,206,369 Gaia DR3 RVS stars (Bailer-Jones distances, \|φ\| < 30°), plus N-body and Auriga tests | robust to ∼15 | — | — | — | none | no table |
| **Beordo, Crosta, Lattanzi (& Re Fiorentin) 2024**, MNRAS 529, 4681 and JCAP 2024(12), 024 (arXiv:2407.12482) | JCAP paper: 719,143 young disc stars, \|z\| < 1 kpc | to ≈19 | — | — | — | ΛCDM-Einasto M200 = 1.80 (+0.43/−0.39) × 10¹² for the ALL sample (1.53–2.45 across samples); ρ_h,☉ = 0.0090 ± 0.0006 M☉/pc³ | MNRAS paper: content **UNVERIFIED** (no arXiv source found) |
| **Fedorov et al. 2026**, MNRAS (DOI 10.1093/mnras/stag1310; arXiv:2511.22295) | 4,547,980 Gaia DR3 RGB stars, 150° < Θ < 210° | 0–20 | **UNVERIFIED** (not extracted) | — | ∼−2.29 ± 0.05 (6–20 kpc); V_c(R0) = 229.63 ± 0.30 | — | **UNVERIFIED** |
| **Feng, Huang, Zhang & Liu 2026**, MNRAS 546, stag011 (arXiv:2512.21780) | 903 classical Cepheids | 6–18 | — | — | "slight decline", with a dip at 10–11 and a bump at 13–14 kpc; V_c(R0) = 236.8 ± 0.8 | M_DM(<18 kpc) = 1.19–1.45 × 10¹¹; ρ = 0.33–0.40 GeV/cm³ | 1 table (not checked) |
| **Jiao, Hammer, Akib, Yang & Wang 2026**, ApJ 1011, 235 (arXiv:2609.30364, v3 12 Nov 2026) | Ou+2024's APOGEE/Gaia sample re-selected (33,352; 36,543 candidates; **29,285** after kinematic clipping); Ou's frame (8.178 kpc, 20.8 pc, (5.1, 247.3, 7.8)) | 6.60–25.53 | 19.45: 203.57 ± 5.66; 20.41: 195.44 ± 5.75 | 23.41: 188.32 ± 11.89; 25.53: 175.07 ± 16.86 (stat ⊕ sys) | γ = −0.50 ± 0.10 for R ≳ 16 kpc ("flat … disfavored at the 5σ level") | M_dyn = 2.01 (+0.10/−0.08) × 10¹¹ (Einasto + B2); M_max(p = 0.01) = 5.04 × 10¹¹; forced NFW M200 = 6.65 × 10¹¹ (poor fit, p = 0.01); M_kep = 1.87 ± 0.04 × 10¹¹ | TeX deluxetable `tab:rc_values` (19 rows) |
| **DESI Collaboration 2026**, "DESI DR2 Results III: The Mass of the Milky Way" (arXiv:2611.05518, submitted to ApJ) | 10,036 RR Lyrae and BHB halo stars, 10–95 kpc, four methods, calibrated on mocks | — | M(<20 kpc) = **1.94 ± 0.12 × 10¹¹** | M(<25 kpc) = **2.30 (+0.12/−0.11) × 10¹¹** | — | M(<80 kpc) = 6.36 (+0.53/−0.48) × 10¹¹; **M200c = 1.19 (+0.14/−0.12) × 10¹²** | TeX table |

**Notes on the summary table:**
- **Jiao+2026 method:** tracer density measured with V_max-corrected counts and fitted as a double exponential, h1 = 1.19 (+0.05/−0.04) and h2 = 3.75 (+0.56/−0.50) kpc over 12.5 < R < 21 kpc.
  - h_σ = 27.35 (+1.19/−1.09) kpc, applied as ∂ln⟨v_R²⟩/∂lnR = −2R/h_σ.
  - Cross term measured: weighted mean ∂⟨v_R v_z⟩/∂z = 17.14 km²/s²/kpc for R > 10 kpc, and included.
- **DESI-implied speeds (derived):** a spherical-equivalent √(GM/r) gives **204.3 km/s at 20 kpc and 198.9 km/s at 25 kpc**. Compare Jiao 202.5 (20.5 kpc) and 187.1 (24.5 kpc), and Ou 203.0 (20.22 kpc) and 191.5 (25.02 kpc).

**Full Jiao+2026 table** (R, V_c, e_V_c; "the uncertainty includes the statistical uncertainty and the total systematic uncertainty"):

| R (kpc) | V_c (km/s) | e_V_c (km/s) |
|---|---|---|
| 6.60 | 236.43 | 2.69 |
| 7.78 | 239.82 | 3.53 |
| 8.21 | 237.20 | 6.31 |
| 9.41 | 233.16 | 2.99 |
| 10.43 | 234.61 | 4.39 |
| 11.43 | 232.00 | 3.01 |
| 12.43 | 232.80 | 4.54 |
| 13.41 | 229.43 | 4.70 |
| 14.40 | 224.20 | 3.22 |
| 15.42 | 221.68 | 2.56 |
| 16.44 | 219.74 | 4.87 |
| 17.45 | 215.42 | 5.03 |
| 18.48 | 212.79 | 8.38 |
| 19.45 | 203.57 | 5.66 |
| 20.41 | 195.44 | 5.75 |
| 21.28 | 196.68 | 6.49 |
| 22.01 | 187.96 | 9.18 |
| 23.41 | 188.32 | 11.89 |
| 25.53 | 175.07 | 16.86 |

This curve is higher than Ou's in the inner disc (≈237 km/s at R☉). The authors put that down to the measured double-exponential tracer density.

### 5.2 Papers that question the decline (verified statements)

- **Koop+2024**
  - The curve is "consistent with previous work out to ∼15 kpc".
  - The second moment of V_R flattens at R ≳ 12.5 kpc, and V_φ differs above and below the plane for R ≳ 11 kpc.
  - In simulations, "the difference between the true circular velocity curve and that inferred from Jeans equations can be as high as 15%, but … likely is of order 10% for the Milky Way".
  - Truncated tracer density: for ν_n = ν exp(−Rⁿ/R_maxⁿ) with R_max = 20 kpc, Δv_c ≈ −(n⟨v_R²⟩ / 2v_c)(R/R_max)ⁿ. An exponential assumed for a truncated disc **underestimates v_c by ∼10 km/s (n = 2) to ∼45 km/s (n = 4) at 30 kpc**, "large enough to account for the steep decline".
  - Splitting above and below the plane gives an ∼8 km/s difference.
- **Ou, Necib, Wetzel, Frebel, Bailin & Oeur 2025**, ApJ 994, 128 (arXiv:2503.05877; DOI 10.3847/1538-4357/ae0b63)
  - Uses FIRE-2 Latte mock Gaia surveys. Jeans curves "deviate from the true curve by 5–20% rather than below 5%"; "overall scatter size is 10–40 km/s, meaning ∼10–20% relative error".
  - Refitting Ou+2024 with these systematics: Einasto M200 = 1.50 (+0.31/−0.19) × 10¹¹, gNFW M200 = **7.32 (+1.98/−1.53) × 10¹¹**. The abstract quotes the gNFW mass as "consistent with other probes".
- **Oman & Riley 2024**, MNRAS Letters 532, L48 (arXiv:2404.03726; DOI 10.1093/mnrasl/slae042)
  - Refits Ou+2024 allowing for radial correlations with a Gaussian process.
  - NFW M200c = **5.6 (+1.2/−1.0) × 10¹¹** with correlations, against 8.7 ± 0.2 × 10¹¹ without. Pseudo-isothermal: 2.8 ± 0.2 against 3.4 ± 0.1.
  - M_DM(<20 kpc) ≈ 15.2 × 10¹⁰ M☉ in all cases.
- **DESI DR2 (2026)**
  - "Our joint M(<r) profile also agrees with rotation curve measurements at r = 20 kpc (Jiao 2023, Ou 2024), diverging only at larger distances".
  - "The DESI DR2 results strongly favor a scenario where the declining rotation curve is an artefact of these (or other) biases, and the true mass of the Milky Way is M200c ≳ 1 × 10¹² M☉."
- **Klačka & Šturc 2025** (arXiv:2507.23551, "to be published in A&A"): only the abstract page was read. Content **UNVERIFIED**.

### 5.3 Other 2024–2026 papers (none adds an outer curve)

| Paper | Content |
|---|---|
| Sylos Labini 2024, ApJ 976, 185 (arXiv:2410.14307) | Generalised (off-plane) curves; NFW M_vir = (6.5 ± 0.5) × 10¹¹; dark-matter disc (1.7 ± 0.2) × 10¹¹ |
| Sylos Labini & Capuzzo-Dolcetta 2026 (arXiv:2606.12548, accepted ApJ) | v_c(R, z) and a_z for 8.5–14 kpc; favour a disc-like DM distribution |
| Zavada & Píška 2026, Galaxies 14, 101 (arXiv:2611.21042) | 27,485,720 Gaia DR3 stars; V_c(R☉) = 234 ± 4; curve 3–14 kpc |
| Coquery & Blanchard 2025, A&A 703, A88 (arXiv:2407.18846) | Cosmological and MOND implications |
| Moffat, Sharron & Toth 2025, IJMPD 34 (arXiv:2409.17371) | Theory |
| Liu 2026 (arXiv:2603.14114) | Mass models |
| Kumar, Enzi & Bacon 2026 (arXiv:2612.13955) | GR-based model |
| Jiao+2023, IAU Symp. 379 proceedings (arXiv:2306.05461) | Proceedings |
| Hunt & Vasiliev 2025, New Astron. Rev. 100, 101721 (arXiv:2501.04075) | Review |

**Machine readability:** no rotation curve in this list is on VizieR (the CfA mirror reports J/ApJ/871/120, J/MNRAS/528/693 and J/A+A/678/A208 as "not found"). Every curve above is machine-readable only from its arXiv TeX table.

**Põder data (verified):** Zenodo 8014011, file `Poder_vc_DR3_input.csv`, **212,076,203 B**, CC-BY-4.0. API HTTP 200 on 2026-12-10.

---

## Q6. arXiv:2608.10189 — the 2026 review (it exists)

**Bibliographic details:**
- **Melchiorri, A. (Sapienza/INFN) & Ruchika (Salamanca)**, "The Rotation Curve of the Milky Way: State of the Art, the Keplerian Decline Debate, and Implications for Dark Matter".
- arXiv v1 10 Aug 2026; v2 12 Sep 2026 ("42 pages, 12 figures, revised version").
- **New Astronomy Reviews 103, 101758 (Dec 2026)**, DOI 10.1016/j.newar.2026.101758. Crossref confirms; the DOI resolves (302) to Elsevier pii S1387647326000126.
- Source file: `MW_RC_review_corrected_6_11.tex`.

**Conclusions (Sect. 15, quoted or closely paraphrased):**
- "Several Gaia-era analyses find a decline beyond R ≳ 15 kpc, but its magnitude and even the robustness of the outermost tail remain contested."
- Cepheids out to 18–20 kpc favour only a mild decline. RGB analyses out to 25–28 kpc find a steeper one.
- **"The Keplerian interpretation is plausible but systematically challenged."** The review cites:
  - FIRE-2 biases of "∼10–40 km/s at R > 20 kpc" (Ou+2025). In Ou+2025, 10–40 km/s is the overall scatter (∼10–20%); tying it to these radii is the review's own reading.
  - the tracer-geometry and closure concerns of Klačka & Šturc 2025.
- Rotation-curve virial masses are profile-dependent (Ou's two fits: 1.8–6.9 × 10¹¹). Streams, globular clusters and satellites favour (0.7–1.6) × 10¹² M☉.
- "The Jiao+23 spherical-equivalent total mass of 2 × 10¹¹ M☉ is in strong tension with those outer-halo constraints."
- **Three scenarios (Sect. 14):**
  1. the decline is real;
  2. a real decline beyond 15 kpc, amplified by systematics, with M_vir = (5–8) × 10¹¹ — "a plausible intermediate interpretation";
  3. pure artefact: flat at 220–230 km/s, M_vir ≈ 10¹².
- Their own phenomenological fit is V = A + B/[1 + (R/C)ⁿ], with A = 193.6 (+3.5/−4.2), B = 28.9 (+4.8/−3.9), C = 18.9 ± 0.8 kpc, n = 12 (+6/−4), χ² = 14.6 for 31 degrees of freedom. It gives M_sph(<30 kpc) = 2.62 (+0.09/−0.10) × 10¹¹ M☉.
- An equation estimates the Jiao mass as M = (215 km/s)² × 19 kpc / G ≈ 2.04 × 10¹¹ M☉ (derived check: 2.042 × 10¹¹).
- Gaia DR4 was "scheduled for 2 December 2026".

**Usable tables:**
1. **`tab:rc_data`** — 35 heterogeneous points, 6.3–49 kpc. Errors are stat ⊕ sys "as reported in the source analyses"; there are no covariances; code is "upon reasonable request".
   - **Its 9.5–26.5 kpc rows are Jiao Table 3 verbatim (rounded to 0.1).** The caption claims rescaling to R☉ = 8.178 kpc and inverse-variance merging with other curves; the radii are still Jiao's R☉ = 8.34 grid, so neither was applied to these rows.
   - The other rows are model-dependent halo-tracer estimates (R, V_c, σ):

     6.3/217.5/22.9, 7.4/215.4/26.7, 8.9/223.1/20.8, 10.9/214.1/29.5, 11.6/215.5/21.5, 16.2/205.2/19.8, 18.9/207.4/16.3, 21.0/206.7/17.4, 22.4/204.7/17.7, 26.9/204.1/16.7, 28.7/203.4/14.6, 32.3/181.3/15.3, 38.2/218.9/12.8, 39.0/196.7/14.2, 39.4/216.2/16.3, 45.5/188.6/16.3, 49.0/172.0/12.5.
2. **`tab:rc_summary`**:

| Study | Tracer | R range | Slope | Mass (10¹¹ M☉) |
|---|---|---|---|---|
| Eilers+19 | RGB (APOGEE) | 5–25 kpc | −1.7 ± 0.1 | 7.25 ± 0.26 |
| Mróz+19 | Cepheids | 4–20 kpc | −1.34 ± 0.21 | — |
| Wang+23 | All Gaia DR3 (LIM) | 9.5–27.5 kpc | −2.3 ± 0.2 | — |
| Sylos L.+23 | E19 + W23 | 5–28 kpc | declining | 6.5 ± 0.5 |
| Jiao+23 | W23 (re-derived) + O24 | 9.5–26.5 kpc | −2.18 ± 0.23 | M_tot = 2.06 (+0.24/−0.13) |
| Ou+24 | RGB (APOGEE) | 6.3–27.3 kpc | −2.22 ± 0.20 | M200 = 1.81 (Einasto) |
| Sylos L. & C.-D.+26 | Gaia DR3 6D | 8.5–14 kpc | 3D force field | DM disc 1.0; NFW 8.0 |
| Feng+26 | Cepheids (Gaia DR3) | 6–18 kpc | mild | — |

3. **`tab:mass_comp`** (10¹¹ M☉):

| Study | Mass |
|---|---|
| Eilers+19 | 7.25 ± 0.26 |
| Sylos L.+23 | 6.5 ± 0.5 |
| Ou+24 gNFW | M200 = 6.94 ± 0.12 |
| Ou+24 Einasto | M200 = 1.81 (+0.06/−0.05) |
| Jiao+23 | M_tot = 2.06 (+0.24/−0.13) |
| Koposov+23 | M(<50 kpc) = 3.77 (+0.26/−0.19) |
| Vasiliev+21 | M_vir = 9.0 ± 1.3 |
| Posti+19 | M_vir = 13 ± 3 |
| Eadie+19 | M200 = 7.0 (+1.1/−0.8) |
| Cautun+20 | 10.8 (+2.0/−1.4) |
| Hayati+25 | 16 (+7/−4) |
| Benisty+24 | M_LG = 47 ± 6 |

**Small slips in the review:**
- "Sylos L.+23: 6.5 ± 0.5". The 2023 paper gives 6.5 ± 0.3; ±0.5 is Sylos Labini 2024.
- Ou's gNFW M200 is printed as ±0.12; the paper has +0.12/−0.11.
- The "∼10–40 km/s at R ∼ 20–25 kpc" attribution to Ou+2025, as noted above.

---

## Q7. APOGEE DR17 data routes (tested 2026-12-10)

### (a) VizieR III/286 (APOGEE DR17 allStar)

**Status:**
- **The CDS main site was down:** every ASU and ReadMe URL returned **HTTP 404 "Page unavailable — CDS" (4,245 B)**, at 20:36–20:48, 21:07, 21:12 and 21:22 UTC.
- **The CfA mirror works**, but erratically. At 21:12–21:13 UTC it returned **HTTP 200 with an error body** three times ("#INFO Error=The database is not currently reachable … Postgres connect error"). At 21:22 UTC it answered properly.
- So check the body for `#INFO Error` / `QUERY_STATUS=ERROR`, not just the status code.

**Tables:**
- `III/286/catalog`: 733,901 rows, about 200 columns.
- `III/286/allvis`: 2,659,178 rows.
- ReadMe: https://vizier.cfa.harvard.edu/ftp/cats/III/286/ReadMe (49,737 B).

**Tested queries:**
- Unconstrained tiny query (20:4x UTC): HTTP 200, 51,594 B, 0.73 s.
- Constrained query, 21:22 UTC: HTTP 200, 3,483 B, 0.83 s, 3 rows:
  `https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=III/286/catalog&-out=APOGEE,GLON,GLAT,HRV,Teff,logg,%5BM%2FH%5D,%5Ba%2FM%5D,EFlag,plx,rgeo&logg=%3C2.2&-out.max=3`
- Also worked earlier: `&EFlag=0&Teff=3500..5500`.

**Exact column names** (from the CfA ReadMe; the allStar name is in parentheses):

| Quantity | VizieR column (allStar name) |
|---|---|
| ID, position | `APOGEE` (APOGEE_ID), `RAJ2000`, `DEJ2000`, `GLON`, `GLAT`, `Tel`, `Field` |
| APOGEE radial velocity | `HRV` (VHELIO_AVG), `e_HRV` (VERR), `s_HRV` (VSCATTER), `Nvis`, `SNR`, `SNREV` |
| Calibrated parameters | `Teff`, `e_Teff`, `logg`, `e_logg`, `[M/H]` (M_H), `e_[M/H]`, `[a/M]` (ALPHA_M), `e_[a/M]` |
| Spectroscopic parameters | `TeffSp`, `loggSp` |
| Iron | `[Fe/H]` (FE_H), `[Fe/H]Sp` |
| Flags (integer bitmasks) | `SFlag` (STARFLAG), `SaFlag` (ANDFLAG), `AFlag` (ASPCAPFLAG), `FlRV` (RV_FLAG), `EFlag` (EXTRATARG: 0 = main survey; bit 4 = duplicate, so keep `(EFlag & 16) == 0`), `PMm` (MEMBER), `Ap1T1`…`Ap2T3` (targeting) |
| 2MASS | `Jmag`, `Hmag`, `Ksmag` (+ errors) |
| IR and extinction | `4.5magW` (WISE 4.5 μm), `4.5magT`, `Ak` (AK_WISE), `AkT`, `E(B-V)` (SFD) |
| Gaia EDR3 | `GaiaEDR3` (source_id), `plx`, `e_plx`, `pmRA`, `e_pmRA`, `pmDE`, `e_pmDE`, `Gmag`, `BPmag`, `RPmag` |
| Gaia RV | `RV`, `e_RV` (GAIAEDR3_DR2_RADIAL_VELOCITY, i.e. Gaia DR2 RVs) |
| Distances (pc) | `rgeo`, `b_rgeo`, `B_rgeo`, `rpgeo`, `b_rpgeo`, `B_rpgeo` (Bailer-Jones 2021) |
| Selection limits | `Hmin`, `Hmax`, `J-Kmin`, `J-Kmax` |

**Missing from III/286:**
- Silently dropped when requested in `-out`: the string-flag columns `SFlags`, `AFlags`, `Flags`, `MmFlag`, `Ap2T4`.
- Absent altogether: PARAMFLAG, ELEMFLAG, WISE W1, RUWE.
- A Hogg/Ou-style parallax model needs W1 and W2 from the Gaia AllWISE crossmatch.

### (b) astroNN DR17 VAC

- **URL:** https://data.sdss.org/sas/dr17/apogee/vac/apogee-astronn/apogee_astroNN-DR17.fits
- **HEAD:** HTTP 200, **647,328,960 B**, Last-Modified 2021-07-06.
- **Shape:** 733,901 rows, row-matched to allStar. 132 columns, verified from the FITS header bytes (TFIELDS = 132, NAXIS2 = 733901).
- **Distance columns:**
  - `dist`, `dist_error`, `dist_model_error` (pc);
  - `nn_parallax`, `nn_parallax_error`, `nn_parallax_model_error` (mas);
  - `fakemag`, `fakemag_error`;
  - **`weighted_dist`, `weighted_dist_error`** — "weighted combination of astroNN distance and Gaia parallax (recommended distance)". NaN if either input is missing.
- **Also included:**
  - `galr`, `galphi`, `galz`, `galvr`, `galvt`, `galvz`, with errors and correlations;
  - orbits (`e`, `zmax`, `rperi`, `rap`), actions, frequencies, angles;
  - `age`; `VHELIO_AVG`; Gaia `source_id`, `pmra`, `pmdec`, `phot_g_mean_mag`, `bp_rp`;
  - [X/H] abundances. There is **no α/M column**; it would have to be built from Mg, Si, … .
- **Frame trap:** the Galactocentric columns assume **R0 = 8.125 kpc, z☉ = 20.8 pc, and a solar motion of (−11.1, 242, 7.25) km/s** (datamodel Notes; source `config.py`: `_R0 = 8.125`, `_v0 = 242.`). That is 3.8–5.3 km/s off the Eilers and Ou v_φ☉. Recompute the velocities rather than using `galvt`.
- **Measured speed:**
  - 2 MB range requests: 0.40–1.22 MB/s (about 20:40 UTC); a 10 MB range ran at 2.47 MB/s.
  - Recheck at 21:12 UTC: **2 MB in 14.65 s (0.137 MB/s)**.
  - So the whole file takes about 4.4 min at best and about 79 min at the slow rate (derived).

### (c) StarHorse DR17 VAC

- **URL:** https://data.sdss.org/sas/dr17/apogee/vac/apogee-starhorse/APOGEE_DR17_EDR3_STARHORSE_v2.fits
- **Size:** **289,100,160 B** (confirmed twice).
- **Rows:** 562,424, one per APOGEE ID. It is **not** row-matched to allStar.
- **Distances:** `dist05`, `dist16`, `dist50`, `dist84`, `dist95` (kpc).
- **Trap:** `EDR3_source_id` is a 30-character string, not an integer.
- **Speed:** about 0.68 MB/s, so about 7 min for the whole file.

### (d) allStarLite

- **URL:** https://data.sdss.org/sas/dr17/apogee/spectro/aspcap/dr17/synspec_rev1/allStarLite-dr17-synspec_rev1.fits
- **Size:** **1,834,963,200 B** (confirmed). 733,901 rows × 191 columns.
- **Speed:** 0.45–1.34 MB/s, i.e. about 23–68 min for the whole file.
- **Alternatives tested:**
  - Full `allStar-dr17-synspec_rev1.fits`: 3,970,621,440 B at 0.085 MB/s.
  - Mirror dr17.sdss.org: about 0.115 MB/s, slower. Use data.sdss.org.

### Practical route for K5 (suggestion)

**To reproduce Eilers's curve cheaply:**
1. Take the Zenodo parallax catalogue (2.6 MB, 44,784 stars).
2. Join on `2MASS_ID` = `APOGEE` to a column subset of III/286 (`HRV`, `[a/M]`, `logg`, `GaiaEDR3`, `pmRA`, `pmDE`, `RAJ2000`, `DEJ2000`).
3. Recompute the curve with the published cuts, then compare with Table 1.

**For an Ou-sized DR17 sample:** use III/286 or allStarLite for the selection, plus astroNN `weighted_dist` or StarHorse `dist50`. Ou's own parallaxes are only in the MNRAS supplementary material (access **UNVERIFIED**).

**Gaia DR4:** ESA's release page (fetched 2026-12-10, HTTP 200) lists "Gaia DR4 (based on 66 months of data) 2 December 2026", with DR4 "known issues" and "papers" pages. Whether DR4 tables are live in the archive is **UNVERIFIED**. Both the review and Jiao+2026 name DR4 as the decisive test.

---

## Contradictions with the K5 spec

### 1. "Eilers et al. 2019: 229.0 ± 0.2 km/s at R₀, slope −1.7 km/s/kpc" (Background and Check against)

**The numbers are correct** (Eq. 7), but they are **formal fit errors**. Comparing K5's curve to "229.0 ± 0.2" would be wrong. Use the paper's systematics:
- ≲3% at R☉ (about ±5–7 km/s; the abstract says 2–5%);
- 0.46 km/s/kpc on the slope.

**Three caveats K5 should carry:**
- **Frame:** 229.0 is for R☉ = 8.122 kpc and v_φ☉ = 245.8 (the code's arithmetic gives 245.6). With Ou's frame and data (8.178 kpc, 247.3 km/s) the same method gives 232.8 at 8.19 kpc.
- **Convention error (this note):** a self-consistent ∂ln⟨v_R²⟩/∂lnR raises Eilers's curve by about 1.35 km/s at R☉ (≈ 230.2), and by 0.9–1.9 km/s out to 21 kpc.
- **Outer bins:** the bins beyond about 21 kpc have bootstrap errors of 6–29 km/s, and Fig. 4's systematic is >10% there. "Falling slowly to ∼25 kpc" is supported only out to about 21 kpc.

### 2. "Some Gaia DR3 analyses find a near-Keplerian drop beyond ~19 kpc and a total mass of only ~2 × 10¹¹ M☉ (Jiao et al. 2023)" and "Check against: Jiao et al. 2023: ~2 × 10¹¹ M☉"

**Correct in substance.** γ = −0.47 ± 0.15 beyond 19 kpc, and a flat curve is rejected at 3σ. The spec should state four things:
- **What the mass is:** M_dyn = M_bar + M_vir,DM. That is an Einasto halo extrapolated to R_vir ≈ 121 kpc (200 ρ_cr, ρ_cr = 1.34 × 10⁻⁷ M☉/pc³), plus 0.56–0.62 × 10¹¹ M☉ of baryons. It is **not** a halo M200 comparable with Deason's M200 without care.
  - The quoted 2.06 (+0.24/−0.13) is the average of 1.99 (their curve) and 2.13 (Ou's curve).
  - The same paper gives an "absolute upper limit" of **5.4 × 10¹¹ M☉**.
- **Not independent data:** "Some Gaia DR3 analyses" was effectively **one** analysis in 2023, a re-derivation of the Wang+2023 Gaia-only curve, with systematics added to the error bars.
  - Ou+2024 and Zhou+2023 also see declines, but Ou's gNFW and Zhou's NFW give 6.9 and 8.05 × 10¹¹ M☉.
  - The claim now has a 2026 follow-up on Ou's APOGEE sample (Jiao+2026: γ = −0.50 ± 0.10, M_dyn = 2.01 × 10¹¹ M☉) — same group, same method family.
- **Agreement at 20 kpc:** the low-mass result and the heavy-halo results agree on the **enclosed mass at 20 kpc**. DESI DR2 gives M(<20 kpc) = 1.94 ± 0.12 × 10¹¹ M☉, i.e. a spherical-equivalent v_c ≈ 204 km/s (derived), matching all three curves. The disagreement is in the extrapolation beyond about 25 kpc.
- **Errors:** Jiao's v_c errors include systematics, so they cannot be mixed with Eilers's or Ou's statistical-only errors without adding systematics to those.

### 3. "Others blame disequilibrium and a lopsided disk"

- **Disequilibrium — verified:** Koop+2024 (Jeans-vs-truth biases up to 15%, likely ∼10%; north–south and azimuthal differences); Ou+2025 (FIRE-2, 5–20%).
- **"Lopsided disk" — UNVERIFIED as stated.** No paper checked here blames lopsidedness (m = 1) specifically. Koop+2024 and Jiao+2026 discuss non-axisymmetry, the warp and the flare in general.
- **Bias mechanisms the spec omits:**
  - a **truncated tracer density**: Koop+2024, up to 45 km/s at 30 kpc;
  - **correlated errors in mass fits**: Oman & Riley 2024, NFW M200c 8.7 → 5.6 × 10¹¹ M☉;
  - the **dispersion-gradient convention** found here, which is small.

### 4. "A 2026 review of the debate (arXiv:2608.10189)"

**Verified.** Melchiorri & Ruchika, arXiv v1 10 Aug 2026, v2 12 Sep 2026; New Astronomy Reviews 103, 101758; DOI 10.1016/j.newar.2026.101758. Conclusion: the Keplerian claim is "plausible but systematically challenged". For K5's use:
- its data table repeats Jiao's points unchanged (no R☉ rescaling despite the caption) and mixes in model-dependent halo-tracer points;
- it has a few attribution slips (Sect. Q6).

### 5. "published curves (Eilers et al. 2019; Jiao et al. 2023; Ou et al. 2024)"

**All three exist as tables, copied above.** They are not on VizieR. The Zenodo record linked by Eilers holds the parallaxes, not the curve. The tables are not like-for-like:

| | Eilers+2019 | Ou+2024 | Jiao+2023 |
|---|---|---|---|
| R☉ (kpc) | 8.122 | 8.178 | 8.34 |
| Errors | stat only, σ⁻/σ⁺ | stat only, σ⁺/σ⁻ (reversed order) | stat ⊕ sys |
| Bins | 38, 5.27–24.82 kpc | 37, 6.27–27.31 kpc | 18, 9.5–26.5 kpc |
| Data | APOGEE DR14 + Gaia DR2 | APOGEE DR17 + Gaia DR3 | Gaia DR3 only, re-derived from Wang+2023 |

- Ou's systematics exist only as a figure (read back in the table above).
- To compare the curves on one footing, K5 should rescale or recompute to one R☉ and v☉, and attach systematics to Eilers and Ou.
- Consider adding **Jiao+2026** (19 points, 6.6–25.5 kpc, stat ⊕ sys) as the current Keplerian-decline curve, and **Zhou+2023** (to 24 kpc, 200.6 km/s at 24 kpc), which runs flatter and higher than the others.

### 6. Smaller points

- "Gaia DR3's 33.8 million stars with radial velocities" is consistent with Koop+2024 (33,812,183).
- "Distances to faint giants beyond 20 kpc are uncertain" is consistent: spectrophotometric parallaxes are about 8–10% at 20 kpc heliocentric (Ou, Hogg). Jiao+2023 Appendix B argues that Zhou's distances are overestimated beyond 10 kpc.

---

## UNVERIFIED items (collected)

- The exact solar v_y used for Eilers's Table 1: 245.6 (code arithmetic) or 245.8 (text).
- Whether `Gaia_parallax` in the Zenodo Hogg+2019 catalogue includes the +0.048 mas offset.
- Ou+2024 supplementary parallax file: format, size and accessibility (OUP returned 403 to curl).
- Beordo+2024a (MNRAS 529, 4681): contents not read.
- Fedorov+2026: v_c values near 20 kpc and table availability.
- Klačka & Šturc 2025: content beyond the abstract.
- "Lopsided disk" as a published explanation of the decline.
- Gaia DR4 archive availability; only ESA's release page was checked.

## Files (scratch; may be cleared on reboot)

**Sources:**
- Eilers: `/tmp/claude-1000/s/556331425500/scratchpad/k5-rc/eilers2019/x/main.tex`
- Hogg: `/tmp/claude-1000/s/556331425500/scratchpad/k5-rc/hogg2019/x/sp.tex`
- Ou: `/tmp/claude-1000/s/556331425500/scratchpad/k5-rc/ou2024/x/ms.tex`, `tab01.tex`, `tab03.tex`
- Jiao: `/tmp/claude-1000/s/556331425500/scratchpad/k5-rc/jiao2023/x/AA_2023_47513.tex`
- Review: `/tmp/claude-1000/s/556331425500/scratchpad/k5-rc/review2026/x/MW_RC_review_corrected_6_11.tex`
- Other papers: `/tmp/claude-1000/s/556331425500/scratchpad/k5-rc/q5/<paper>/x/*.tex`

**Data:**
- Zenodo catalogue: `/tmp/claude-1000/s/556331425500/scratchpad/k5-rc/zenodo/data_HoggEilersRix2018.fits`
- Eilers code: `/tmp/claude-1000/s/556331425500/scratchpad/k5-rc/gh_eilers/rotation_curve_uncertainties.py`, `ruc_1d837ae.py`

**Figure read-back scripts:** `/tmp/claude-1000/s/556331425500/scratchpad/scripts/sys_curves.py` and `/tmp/claude-1000/s/556331425500/scratchpad/scripts/svgpaths.py`
