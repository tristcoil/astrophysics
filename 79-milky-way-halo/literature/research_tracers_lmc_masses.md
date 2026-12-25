# K5 literature check: distant tracers, the LMC and published Milky Way masses

Prepared 2026-12-10 for project 79 (atlas K5) by research helpers that read the papers' arXiv TeX.
The helper that was to merge these four parts stopped early (API usage limit), so they are
reproduced here as returned, one part per section. Not every number has been re-checked by hand:
the numbers used in the analysis are re-checked where they are used (see the project README).
The question on Baumgardt's catalogue files (Q1) and the satellite database (Q2) were not written up;
fetch_data.py documents those sources directly.

---

Task (Q3a only): check Eadie & Jurić 2019, the earlier Eadie papers, Watkins+2019, Vasiliev 2019 and Posti & Helmi 2019 against their own TeX/PDF and return a section ready to paste. All files stayed in /tmp/claude-1000/s/556331425500/scratchpad/k5-tracers/q3a/ (TeX only, 0.9 MB). Nothing outside it was modified.

### 3a. Eadie, Watkins, Vasiliev 2019, Posti & Helmi

Everything below was read from the arXiv TeX (the version is given for each paper) on 2026-12-10. Several numbers that other papers quote are from older preprint versions. Section 3a.6 lists them.

#### 3a.1 Eadie & Jurić 2019, ApJ 875, 159 — arXiv:1810.10036
- **Version read:** v2 (10 Apr 2019, the accepted version). DOI 10.3847/1538-4357/ab0f97.
- **Method (Sect. 2):** a hierarchical Bayesian model run with the R code "GME", developed in three earlier papers:
  - Paper 1: Eadie, Harris & Widrow 2015.
  - Paper 2: Eadie & Harris 2016.
  - Paper 3: Eadie, Springford & Harris 2017, plus its erratum.
- **How the model works:**
  - The measured r, v_los, μα cosδ and μδ are treated as Gaussian draws around true values, and the true values are model parameters.
  - Errors are independent; the PM correlation is ignored (Paper 3 Sect. 2.1). Paper 3 gave r a 5% error.
  - The prior on the true values is the distribution function f(E, L). On top of that sit hyperpriors on (Φo, γ, α, β).
  - The system is spherical and non-rotating, and all tracers are bound (E > 0).
  - Incomplete data (no PM, or no PM and no v_los) enter directly.
- **Where the DF is written out:** E&J 2019 does not print the DF. It cites Evans, Hafner & de Zeeuw 1997 and Paper 2. The block below is verbatim from Paper 2 (arXiv:1608.04757v1, Sect. 2). Equation numbers are counted in the TeX. The anisotropic DF is identical in Paper 3 (arXiv v3, Eq. 3, checked in the PDF).
```latex
% Paper 2 Eq. (1), tracer density; Eq. (2), potential (E&J 2019 Eqs. 2, 1)
\rho_t \propto \frac{1}{r^{\alpha}}
\Phi = \frac{\Phi_o}{r^{\gamma}}
% Paper 2 Eq. (3) = E&J 2019 Eq. (3)
M(r) = \frac{\gamma\Phi_o}{G}\left(\frac{r}{\text{kpc}}\right)^{1-\gamma}
% Paper 2 Eq. (9), isotropic case (requires alpha/gamma > 1)
f(\mathcal{E}) = \frac{\mathcal{E}^{\frac{\alpha}{\gamma}-\frac{3}{2}}}{\sqrt{8\pi^3}\Phi_o^{\frac{\alpha}{\gamma}}}\frac{\Gamma\left( \frac{\alpha}{\gamma} + 1\right)}{\Gamma\left( \frac{\alpha}{\gamma} -\frac{1}{2}\right)}
% Paper 2 Eq. (11)
\beta = 1 - \frac{\sigma_{\theta}^2 + \sigma_{\phi}^2}{2\sigma_r^2}
% Paper 2 Eq. (12) (Evans et al. 1997 normalisation, "in Deason's notation")
f(\mathcal{E},L) = \frac{ L^{-2\beta}\mathcal{E}^{ \frac{\beta(\gamma-2)}{\gamma} + \frac{\alpha}{\gamma}-\frac{3}{2}} } {\sqrt{ 8\pi^{3} 2^{-2\beta}} \Phi_o^{-\frac{2\beta}{\gamma} + \frac{\alpha}{\gamma}}} \frac{
	\Gamma\left( \frac{\alpha}{\gamma} - \frac{2\beta}{\gamma}+ 1\right)}
	{\Gamma\left( \frac{\beta(\gamma-2)}{\gamma} + \frac{\alpha}{\gamma} -\frac{1}{2}\right)}
% Paper 2 Eq. (13), DF non-negative
\alpha > \beta(2-\gamma) + \frac{\gamma}{2}
% Paper 2 Eq. (14): G = 1 units, M in 10^12 Msun, Phi_o in 10^4 km^2 s^-2, r in kpc
M(<r) = 2.325\times10^{-3}\gamma\Phi_o\left(\frac{r}{\text{kpc}}\right)^{1-\gamma}
```
  - Definitions: E = −v²/2 + Φ(r) is the relative energy, and L = r v_t.
  - γ = 0.5 approximates NFW at large r; γ → 0 is isothermal and γ → 1 is a point mass.
- **Priors (E&J Sect. 2, Figs. 1–2):**
  - Papers 2–3 used uniform priors: Φo ∈ (1, 200) [10⁴ km² s⁻²], γ ∈ (0.3, 0.7), β ∈ (−0.5, 1). These are tabulated in Eadie, Keller & Harris 2018, Table 1.
  - E&J 2019 replaces p(γ) with a Normal distribution, mean 0.5 and standard deviation 0.06.
  - It does not restate the Φo and β priors; by implication they are unchanged.
  - p(α) is a Gamma distribution fixed by GCs that have positions only. In E&J these are the three r > 15 kpc clusters AM 4, Ko 1 and Ko 2.
  - The recipe is in Paper 2 Eqs. 19–22: α = η + 3, with a Pareto likelihood for the positions. The resulting Gamma has shape n + c and rate n·c_o + p, where n·c_o = Σ ln(r_i/b). (The TeX writes "nco" in one place.)
  - Paper 2 used b = 0.4 kpc and c = p = 0.001 with n = 68. **E&J's own b, c, p are not stated (UNVERIFIED).**
  - The posterior values of Φo, γ, α and β are not reported.
- **Radial cut:** only GCs with r > 15 kpc are used. Eadie, Keller & Harris 2018 found that a single power law cannot fit inner and outer tracers together. Their inner cut of 7.5 disc scale radii is "akin to r_gc = 15 kpc" for the Milky Way. E&J also test a cut at r > 20 kpc.
- **Sample (Sect. 3):** both catalogues start from the Harris 2010 catalogue and contain the same 154 GCs.
  - The 154 are the 157 Harris clusters minus the Sagittarius clusters Pal 12, Ter 7 and Ter 8; Arp 2 is kept.
  - **Catalogue 1 (Gaia + HSTPROMO):**
    - Gaia DR2 values from Helmi+2018 (75 GCs). Only 57 have v_los; the rest use Harris v_los.
    - HSTPROMO PMs from Sohn+2018 (20 GCs). Gaia values are used for the 4 in common (NGC 362, 2298, 2808, 3201).
    - Older PMs fill other gaps.
    - Distances are from Harris, because the Gaia GC distances are biased.
    - Result: 102 GCs with complete data and 52 incomplete.
  - **Catalogue 2 (Vasiliev 2019):**
    - PMs from Vasiliev 2019, with v_los from Baumgardt & Hilker 2018 (MNRAS 478, 1520).
    - Crater and FSR 1716 are excluded.
    - The text says 143 complete + 9 incomplete. The Fig. 3 caption says 145 + 9, which is the version that adds to 154. This is an internal inconsistency.
  - **Clusters beyond 15 kpc:** 35 in each catalogue. AM 4, Ko 1 and Ko 2 are removed, leaving **32 fitted** (my count: 35 − 3).
    - In catalogue 1 this is 19 complete + 13 with v_los only.
    - In catalogue 2 all 32 are complete.
    - The only discrepant measurement between the catalogues is Pal 3's μδ (at 95.7 kpc).
  - **MCMC:** chains of 90,000 steps, effective sample size > 2000. The cumulative mass profile is evaluated at 100 log-spaced radii from 0.1 to 200 kpc.
  - Solar parameters are not given in E&J 2019. Papers 2–3 used R⊙ = 8.0 kpc, v_LSR = 220 km/s and (11.1, 12.24, 7.25) km/s.
- **Results (Sect. 4).** Brackets are 95% credible regions; masses in 10¹² M⊙.

  M200 variants:

  | Data and cut | Median | 95% CR | Where |
  |---|---|---|---|
  | Gaia + HSTPROMO, r > 15 kpc | 0.70 | (0.47, 1.14) | Eq. 4 |
  | Vasiliev, r > 15 kpc | 0.70 | (0.51, 1.10); 50% CR (0.62, 0.81) | Eq. 5, Table 1, abstract |
  | Vasiliev, r > 15, four Myeong GCs removed | 0.77 | (0.53, 1.23) | Table 1 |
  | Vasiliev, r > 15, four random GCs removed | 0.70 | (0.49, 1.11) | Table 1 |
  | Vasiliev, r > 20 kpc | 0.77 | (0.51, 1.40) | Table 1 |

  Enclosed masses (Vasiliev data, r > 15 kpc):

  | Radius | M(<r) | Where |
  |---|---|---|
  | 14.5 kpc | 0.20 (0.15, 0.28) | Sect. 4 |
  | 20 kpc | 0.24 (0.18, 0.32) | Sect. 4 |
  | 25 kpc | 0.26 (0.20, 0.36) | abstract |
  | 39.5 kpc | 0.33 (0.26, 0.45) | Eq. 9 |
  | 50 kpc | 0.37 (0.29, 0.51) | Sect. 4 |
  | 100 kpc | 0.53 (0.41, 0.74) | abstract |

- **Trap in the abstract:** the v2 abstract calls the M(r) brackets "50% credible regions". The published abstract (Crossref) keeps that wording. But the body calls the same M(<50) interval 95%. The v1 abstract had genuinely narrower 50% intervals: 0.26 (0.24, 0.29), 0.37 (0.34, 0.41) and 0.53 (0.49, 0.58), with M200 = 0.71 (0.63, 0.81). **Treat the v2 brackets as 95%.**
- **M200 definition:** not stated in E&J 2019 (**UNVERIFIED** for this paper). Papers 2–3 define the "virial" mass as M(<r200), with mean density 200 ρ_crit and H0 = 67.8 km/s/Mpc.
- **LMC:** not mentioned.

#### 3a.2 The earlier Eadie papers, and the "Eadie et al. 2016" check
- **"Eadie et al. 2016":**
  - E&J's "Paper 2" is **Eadie & Harris 2016** (two authors), ApJ 829, 108, arXiv:1608.04757.
  - The only "Eadie et al. 2016" is a 2-page IAU Symposium 317 proceeding (Eadie, Harris, Widrow & Springford, pp. 296–297; DOI 10.1017/S1743921315008625).
  - **No Milky Way mass journal paper titled "Eadie et al. 2016" exists.**
- **Paper 1 — Eadie, Harris & Widrow 2015, ApJ 806, 54, arXiv:1503.07176v1:**
  - Method: Bayesian, with unknown velocity components treated as parameters.
  - Sample: GCs plus dwarf galaxies; isotropic Hernquist model.
  - Results (abstract, 95% intervals):
    - M(<260 kpc) = 1.37 (1.27, 1.51)×10¹².
    - Hernquist total mass = 1.55 (+0.18, −0.13)×10¹² and scale radius a = 16.9 (+4.8, −4.1) kpc.
  - The result is sensitive to Pal 3.
- **Paper 2 — Eadie & Harris 2016, arXiv v1:**
  - Sample: 89 of 157 GCs. GCs without PMs had to satisfy |cos ξ| > 0.95. Sagittarius and highly reddened GCs were cut, and Pal 3's PM was treated as unknown.
  - Results for the preferred "Scenario XII" (50% intervals):
    - M(<125 kpc) = 5.22 (4.79, 5.63)×10¹¹.
    - M_vir (200 ρ_crit, H0 = 67.8) = 6.82 (6.06, 7.53)×10¹¹, with r_vir = 185 ± 7 kpc.
    - Using only GCs beyond 10 kpc: 9.02 (5.69, 10.86)×10¹¹, with r_vir = 198 (+19, −24) kpc.
    - β = 0.28 (0.21, 0.35).
  - No erratum found on Crossref.
- **Paper 3 — Eadie, Springford & Harris 2017, ApJ 835, 167, arXiv:1609.06304v3:**
  - Adds the hierarchical measurement model; 143 GCs, about half incomplete.
  - **Erratum: ApJ 838, 76 (2017), DOI 10.3847/1538-4357/aa64db** (PDF read).
    - The bug: Harris's 3-D R_gc was used where the projected distance was needed, so many GC space velocities were underestimated.
    - Corrected Table 1 (median, 95% CR): Φo = 31.4 (26.9, 37) [10⁴ km² s⁻²]; γ = 0.31 (0.30, 0.37); α = 3.05 (3.03, 3.08); β = 0.14 (−0.09, 0.34).
    - Corrected masses: M(<125 kpc) = 0.63 (0.52, 0.74)×10¹²; **M_vir = 0.86 (0.67, 1.09)×10¹²** (mean 0.87); r_vir = 201 (184, 217) kpc; M(<300 kpc) = 1.14 (0.92, 1.36)×10¹².
  - **The arXiv version was never corrected.** Its numbers are superseded: M(<125) = 4.8 (4.0, 5.8)×10¹¹; M(r200) = 6.2 (4.7, 7.8)×10¹¹; r200 = 179 kpc; M(<300) = 0.9×10¹².
- **Eadie, Keller & Harris 2018, ApJ 865, 72, arXiv:1810.02427v1:**
  - Blind test on 18 MUGS2 simulated galaxies, using globular-cluster analogues as tracers.
  - The true M200 fell inside the 95% credible region in 8 of 18 galaxies, and in 13 of 18 after removing disc analogues.
  - The medians tend to underestimate the mass. Posteriors piling up against the prior edges signal a poor fit.

#### 3a.3 Watkins, van der Marel, Sohn & Evans 2019, ApJ 873, 118 — arXiv:1804.11348
- **Version read:** v3 (8 Feb 2019, "updated to match accepted version"). DOI 10.3847/1538-4357/ab089f.
- **Estimator:** the full-3D tracer mass estimator, Watkins Eq. 1 = "equation 24 of Watkins, Evans & An 2010". Verbatim, with macros expanded:
```latex
M\left(<r_\mathrm{max}\right)_\mathrm{TME} = \frac{\alpha+\gamma-2\beta}{G \left( 3-2\beta \right)} r_\mathrm{max}^{1-\alpha} \left\langle v^2 r^\alpha \right\rangle .
% Watkins, Evans & An 2010 (arXiv:1002.4565), PM case:
M = \frac{C}{G} \left< v^2 r^{\alpha} \right>,\quad\quad C = \frac{\alpha + \gamma -2 \beta}{3 - 2 \beta} r_\mathrm{out}^{1- \alpha}
```
- **Notation is the reverse of Eadie's:**
  - α is the potential slope: W10 ψ(r) = (v0²/α)(a/r)^α, with −1 ≤ α ≤ 1.
  - γ is the tracer density slope: ρ ∝ r^−γ.
  - β is a constant anisotropy, β = 1 − (σθ² + σφ²)/(2σr²) (Eq. 9 by count).
  - r_max is the radius of the outermost tracer.
- **No r_in term:** Watkins, Evans & An 2010 derive the estimator for tracers between r_in and r_out. The remainder vanishes as r_in/r_out → 0 when γ > 3 (their Sect. 2).
- **Inputs:**
  - **γ = 3.53 ± 0.01** (fit error only): outer slope of a broken power law fitted to all 157 Harris GCs. A change of 0.2 in γ moves the mass by about 5%; this is not included in the errors.
  - **β:** fitted with a Gaussian velocity ellipsoid in emcee, with flat priors.
  - **α:** from a grid of NFW halos (200 ≤ r_vir ≤ 400 kpc, 8 ≤ c ≤ 20).
    - The NFW halo is added to the fixed nucleus, bulge and disc of Price-Whelan 2017: a 1.71×10⁹ M⊙ Hernquist nucleus, a 5×10⁹ Hernquist bulge, and a 6.8×10¹⁰ Miyamoto–Nagai disc.
    - Only halos with v_c(R⊙) between 220 and 250 km/s are kept.
    - The power law is fitted over the tracers' radial range.
    - For the "typical" halo (r_vir = 300 kpc, c = 16.8), α = 0.26.
  - **Calibration:** 1000 Monte Carlo mocks give the correction f = M_TME/M_true = 1.01 (+0.17, −0.16) for sample A and 1.00 (+0.14, −0.13) for sample B; the scatter is folded in.
  - **Solar parameters:** R⊙ = 8.29 ± 0.16 kpc and V⊙ = 239 ± 5 km/s (McMillan 2011); peculiar velocity (11.10 ± 1.23, 12.24 ± 2.05, 7.25 ± 0.62) km/s.
  - **Distances and velocities:** Harris distances with ΔD = 0.023 D; Harris v_los (where an error is missing, 6% of v_los is used). The Gaia 0.035 mas/yr systematic is not added.
  - Results are medians with 15.9–84.1 percentile errors.
- **Sample (Sect. 2):**
  - Sample A: the 75 Helmi+2018 Gaia GCs, cut to [Fe/H] ≤ −0.8 and apocentre ≥ 6 kpc (in at least 2 of the 3 Helmi potentials). This leaves **34 GCs, 2.0–21.1 kpc**.
  - Sample B: A plus 12 HST GCs from Sohn+2018, giving **46 GCs, 2.0–39.5 kpc**. Of Sohn's 20, four are shared with Gaia (NGC 2298, 5024, 5053, 5466; Gaia values used), NGC 2419 is dropped, and 3 of the 4 Sagittarius GCs are dropped.
- **Results (Table 3; β and velocity dispersions in Table 1).** Masses in 10¹² M⊙; v_c in km/s.

  | Sample | N | r range (kpc) | M(<r_max) | v_c(r_max) | M_vir | β |
  |---|---|---|---|---|---|---|
  | A: Gaia | 34 | 2.0–21.1 | 0.21 (+0.04, −0.03) | 206 (+19, −16) | 1.28 (+0.97, −0.48) | 0.46 (+0.15, −0.19) |
  | B: Gaia + HST | 46 | 2.0–39.5 | 0.42 (+0.07, −0.06) | 214 (+17, −15) | **1.54 (+0.75, −0.44)** (preferred) | 0.52 (+0.11, −0.14) |
  | C: A without 8 Myeong GCs | 26 | 2.0–21.1 | 0.21 | 209 | 1.34 (+1.02, −0.50) | 0.24 (+0.23, −0.31) |
  | D: B without high-v_tan GCs | 41 | 4.1–39.5 | 0.36 (+0.07, −0.06) | 199 | 1.22 (+0.63, −0.36) | 0.76 (+0.06, −0.08) |

  - For sample D, the text in Sect. 5.4 gives M_vir = 1.18 (+0.51, −0.34), which does not match the table's 1.22. This is an internal inconsistency.
- **M_vir definition:** mean density Δ_vir × ρ_crit, with Δ_vir from Bryan & Norman 1998. It is computed from the NFW grid halos, weighted by how well each halo's M(<r_max) matches the data; the power law is not extrapolated. **The cosmology used is not stated (UNVERIFIED).** The authors say this Δ is close to Bland-Hawthorn & Gerhard 2016's M100.
- **LMC:** mentioned only in the introduction and data description; not modelled.

#### 3a.4 Vasiliev 2019, MNRAS 484, 2832 — arXiv:1807.09775
- **Version read:** v2 (Jan 2019, "Revised version takes into account systematic errors in Gaia PM"). DOI 10.1093/mnras/stz171.
- **Catalogue:** mean PMs for 150 GCs, typically ±0.05 mas/yr, dominated by spatially correlated systematics (about 0.07 for compact clusters). It is in the arXiv source as `catalogue.txt`: 150 rows with columns Name, RA, DEC, Dist, Vlos, eVlos, PMRA, PMDEC, ePMRA, ePMDEC, corrPM, Rscale, Nstar.
- **Method (Sect. 4):**
  - Likelihood, verbatim:
```latex
\ln \mathcal{L} = \sum_{i=1}^{N_\mathrm{clusters}} \ln \frac{ S(\boldsymbol{w}_i)\; 
\int \mathrm{d} \boldsymbol{w}'\; E(\boldsymbol{w}_i\,|\,\boldsymbol{w}')\; 
f(\boldsymbol{I}[\boldsymbol{w}';\,\Phi] ) }
{\int \mathrm{d} \boldsymbol{w}'\; S(\boldsymbol{w}')\; 
f(\boldsymbol{I}[\boldsymbol{w}';\,\Phi] ) } .
```
  - The selection function S is set to 1. Errors are handled by convolving with 1000 Monte Carlo samples per cluster.
  - One double-power-law action DF f(J) describes all clusters. It has 9 free parameters, including rotation through tanh(κJφ/(Jr+Jz+|Jφ|)).
  - Actions are computed with the Stäckel fudge in Agama, so the halo can only be oblate or spherical.
  - Potential: the McMillan 2017 bulge, one exponential disc (3 kpc scale length, 0.3 kpc scale height), and a spherical Zhao halo:
```latex
\rho(r) = \rho_\mathrm{h}\,\left(\frac{r}{r_\mathrm{h}}\right)^{-\gamma}
\left[ 1 + \left(\frac{r}{r_\mathrm{h}}\right)^\alpha \right] ^ { (\gamma-\beta) / \alpha }.
```
    The potential has 7 free parameters.
  - Priors: M_bulge = 9×10⁹ and M_disc = 5.5×10¹⁰, each ±10%; v_c(R0) = 235 ± 10 km/s; flat in ln α over 0.3–2 and in ln β over 2.5–5; log-uniform for scale parameters. Sampled with emcee, 50 walkers.
- **Data choices:**
  - Distances from Harris 2010, with a 0.1 mag (4.6%) error.
  - v_los from Baumgardt+2019 (MNRAS 482, 5138).
  - R0 = 8.2 ± 0.1 kpc, z0 = 25 ± 5 pc, solar velocity (−10, 248, 7) km/s with errors (1, 3, 1).
  - The 6 Sagittarius-stream GCs are excluded. The number of clusters actually fitted is not stated.
  - The tracers span about 1–100 kpc.
- **Results (Sect. 4.5; 68% intervals):**
  - v_c ≈ 225 ± 15 km/s, roughly flat out to 50 kpc. The range is 210–240 km/s over 8–50 kpc (the abstract says 10–50 kpc).
  - **M(<50 kpc) = 0.54 (+0.11, −0.08)×10¹²** and **M(<100 kpc) = 0.85 (+0.33, −0.20)×10¹²**. These are totals, including 6.5×10¹⁰ M⊙ of baryons.
  - **M_vir = 1.2 (+1.5, −0.5)×10¹²** and r_vir = 280 (+80, −50) kpc. Here Δ = 100 × the cosmic matter density: r_vir = (M_vir/10¹² M⊙)^(1/3) × 260 kpc.
  - The outer halo slope is set by the prior.
  - Including the Sagittarius GCs raises masses by 10–15%.
  - Using only the 91 Gaia + HST PMs gives wider constraints with the same trends.
- **LMC:** not mentioned anywhere in the paper.

#### 3a.5 Posti & Helmi 2019, A&A 621, A56 — arXiv:1805.01408
- **Version read:** v2 (23 Dec 2018, accepted).
- **Method:**
  - Agama, with a two-component action DF: a quasi-isothermal disc component plus a cored double-power-law halo component. Verbatim, with macros expanded:
```latex
f_{\rm halo}({\bf J})=\frac{M_{\rm h}}{(2\pi J_0)^3}[1+g({\bf J})/J_0]^{-B} \exp[-(g({\bf J})/J_{\rm cut})^2] f_{\pm,\rm h},
```
  - Here g = k_R J_R + (3 − k_R)(|Jφ| + J_z)/2 and f± = 1 + χ tanh(Jφ/Jφ,0). J_cut = 10⁵ kpc km/s and Jφ,0 = 100 kpc km/s are fixed.
  - Discs and bulge are fixed to Piffl+2014 (Table 1).
  - The dark halo is NFW, truncated at r_vir. It follows the Dutton & Macciò c–M relation, log c = 1.025 − 0.097 log(M/10¹² h⁻¹ M⊙), with h = 0.68.
  - The halo's free parameters are M20 (baryons within 20 kpc fixed at 5.4×10¹⁰) and q, sampled as u = (2/π) arctan q.
  - In total there are 8 free parameters, sampled with Metropolis–Hastings (50 chains × 3000 steps).
- **Priors (Sect. 4.1):**
  - Uniform: 0 < k_R < 3, −1 ≤ χ ≤ 1, 0 < u < 1.
  - Log-uniform: log R_d ∈ [−1, 3], log σ_R,0 ∈ [0, 4], log B ∈ [0, 2], log J0 ∈ [0, 4], log M20/M⊙ ∈ [8, 13].
- **Sample:**
  - 75 Gaia DR2 GCs (with a 35 μas/yr systematic added) plus 16 more from Sohn+2018: 91 with PMs.
  - Plus 52 GCs with v_los only, for **143** in total.
  - Harris distance moduli with ±0.05 mag; R⊙ = 8.3 kpc; solar peculiar motion (11.1, 12.24, 7.25) km/s.
  - There is no radial cut.
  - A test run drops Arp 2, Pal 12, Ter 7, Ter 8 (keeping M54) and NGC 5053.
- **Results (Sect. 5.2; 16–84% intervals):**
  - Full sample: log M20 = 11.33 ± 0.05 and q = 1.43 (+0.34, −0.30). The posterior is bimodal.
  - Without the Sagittarius GCs: log M20 = 11.28 ± 0.04 and q = 1.22 ± 0.23.
  - Adopted: **M(<20 kpc) = 1.91 (+0.18, −0.17)×10¹¹**, of which dark matter = 1.37 (+0.18, −0.17)×10¹¹.
  - **M_vir = 1.3 ± 0.3×10¹²**, with r_vir = 287 (+22, −25) kpc. This uses Bryan & Norman with Δ ≈ 102.5, and is extrapolated through the c–M relation.
  - The halo GCs follow ρ ∝ r^−3.3, with β ≈ 0.15–0.2 and V_rot ≈ −14 km/s.
- **Inconsistency:** the abstract (carried over from v1) gives q = 1.30 ± 0.25, while the conclusions give 1.22 ± 0.23.
- **LMC:** not mentioned.

#### 3a.6 Superseded numbers that circulate in the literature
- **Watkins v1/v2 (May 2018):**
  - A: M(<21.1) = 0.22, v_c = 213, M_vir = 1.41 (+1.99, −0.52).
  - B: M(<39.5) = 0.44 (+0.07, −0.06), M_vir = 1.67 (+0.79, −0.50), β = 0.52 (+0.12, −0.15).
  - E&J 2019 quotes "0.44" and "M_vir = 1.41 (+1.99, −0.52)", mixing the two samples. Vasiliev 2019 also quotes 0.44.
  - Final values: 0.42 and 1.54 (sample B).
- **Vasiliev v1 (Jul 2018):** M_vir ≈ 0.8 (+0.5, −0.2)×10¹², r_vir ≈ 160 ± 20 kpc, M(<50) ≈ 0.6, M(<100) = 0.8. Watkins v3 quotes these.
- **Posti & Helmi in E&J 2019:** E&J prints M(<20) = 0.191 (+0.17, −0.15)×10¹². That is a factor-10 typo of the v1 errors, which were +0.017/−0.015 ×10¹².
- **Eadie, Springford & Harris 2017:** the arXiv numbers are pre-erratum. Vasiliev reads M(<50) = 0.34 ± 0.04 off the erratum's figure.
- **E&J 2019 as quoted by others:** Vasiliev v2 gives (0.38 ± 0.05) at 50 kpc and (0.54 ± 0.08) at 100 kpc; Watkins gives 0.26 (+0.03, −0.02) at 25 kpc and 0.37 (+0.04, −0.03) at 50 kpc. Both come from E&J v1, not the final version.

#### 3a.7 Sources fetched (2026-12-10; all HTTP 200 unless noted)
- arXiv e-prints `https://arxiv.org/e-print/<id>`:

  | ID | Size (bytes) |
  |---|---|
  | 1810.10036 | 128,816 |
  | 1804.11348 | 2,580,032 |
  | 1807.09775 | 13,466,518 |
  | 1807.09775v1 | 1,988,719 |
  | 1805.01408 | 5,330,861 |
  | 1609.06304 | 178,420 |
  | 1608.04757 | 193,790 |
  | 1503.07176 | 59,479 |
  | 1810.02427 | 6,228,651 |
  | 1002.4565 | 129,628 |

- PDF of Paper 3: `https://arxiv.org/pdf/1609.06304v3` (495,609 B).
- arXiv abstract pages for all 8 papers, plus `abs/1810.10036v1`, `1804.11348v1`, `1804.11348v2`, `1805.01408v1`.
- Erratum PDF: `https://iopscience.iop.org/article/10.3847/1538-4357/aa64db/pdf` (639,595 B, application/pdf).
- `https://api.crossref.org/works?...` (published titles, DOIs and abstracts).
- `export.arxiv.org/api/query` returned 301 and then 429 (rate-limited); not needed.
agentId: ae30cc3c4ca21a678 (use SendMessage with to: 'ae30cc3c4ca21a678', summary: '<5-10 word recap>' to continue this agent)
<usage>subagent_tokens: 286408
tool_uses: 83
duration_ms: 844118</usage>
---

Task (fork, Q4 only): LMC mass estimates, outer-halo reflex motion, the Erkal+2020 bias paper, and a check of the spec's LMC sentence, written as a ready-to-paste "## 4. The LMC" section. I wrote no files outside /tmp/claude-1000/s/556331425500/scratchpad/k5-tracers/q4/ (about 3.8 MB of .tex/.bbl only) and made no commits.

**Three errors in the brief, also flagged inside the section:**
- arXiv:2009.10726 is Vasiliev, Belokurov & Erkal 2021 ("Tango for three"). Petersen & Peñarrubia 2021 is arXiv:2011.10581.
- Erkal, Belokurov & Parkin 2020 is arXiv:2001.11030, not 2007.13780.
- The arXiv copy of Erkal+2020 is v1 only and differs from the MNRAS version. The published-only material appears below, marked as such.

---

## 4. The LMC

How the numbers were checked: arXiv TeX sources (version given for each), dated 2026-12-10. Where the published journal version differs from arXiv, I read the journal HTML through a fetch tool, asking for verbatim quotes, and marked it "journal HTML". Ratios marked *(my arithmetic)* divide medians taken from the same fit. They are not posterior ratios.

### A. LMC total (infall) mass estimates

| Study (journal; arXiv, version read) | Method | Quantity measured | Value (M☉) | MW mass in the same fit | LMC/MW | Where |
|---|---|---|---|---|---|---|
| van der Marel & Kallivayalil 2014, ApJ 781, 121 (1305.4641v1) | HST proper motions (22 fields) + 6790 line-of-sight velocities; rotation curve | Mass inside 8.7 kpc, from M = R·V²/G with V_circ = 91.7 ± 18.8 km/s | (1.7 ± 0.7) × 10¹⁰ | — | — | Abstract; Sect. 4.8. "The virial mass is larger"; tidal radius 22.3 ± 5.2 kpc if the curve stays flat. Lower limit only. |
| Peñarrubia et al. 2016, MNRAS 456, L54 (1507.03594v2) | Timing argument + local Hubble flow (35 galaxies within ~3 Mpc) + MW–M31 motion; LMC mass free | "(Total)" point mass | 0.25 (+0.09/−0.08) × 10¹² at 68% (+0.19/−0.15 at 95%); masses ≲ 0.1 × 10¹² ruled out at 95% | M_MW = 1.04 (+0.26/−0.23) × 10¹²; M_M31 = 1.33 (+0.39/−0.33) × 10¹²; M_LG = 2.64 (+0.42/−0.38) × 10¹² | Stated: M_LMC/M_G = 0.19 ± 0.05, with M_G = M_MW + M_LMC (the TeX appends a stray "× 10¹² M☉" to this ratio) | Abstract; results; conclusions |
| Erkal et al. 2019, MNRAS 487, 2685 (1812.08192v2) | Orphan stream (Gaia DR2 RR Lyrae), mLCS stream models | "Effective" total mass, held fixed in time. Sect. 5.2 argues it is close to the peak (infall) mass, since the LMC is on first approach | **1.38 (+0.27/−0.24) × 10¹¹** for the prolate MW halo that moves in response to the LMC (best likelihood). The six setups span 1.02–1.49 × 10¹¹. Sect. 4.2 prints the error bars swapped (+0.24/−0.27). | Generalised MWPotential2014: NFW halo (c = 15.3 fixed), Miyamoto–Nagai disc 6.8 × 10¹⁰, Hernquist bulge 5 × 10⁹. Best fit: M_NFW = 9.4 (+1.5/−1.0) × 10¹¹ (= mass inside c·r_s ≈ 268 kpc), r_s = 17.5 (+2.2/−1.8) kpc, q = 1.20, M(<50 kpc) = 3.80 (+0.14/−0.11) × 10¹¹ | 0.147 of the halo, 0.136 of halo+disc+bulge *(my arithmetic)* | Abstract; Table 2; Sects 4.1–4.4 |
| Erkal & Belokurov 2020, MNRAS 495, 2554 (1907.09484v1) | Orbits of ultra-faint dwarfs in MW+LMC | Lower bound, assuming Car 2, Car 3, Hor 1, Hyi 1, Phe 2, Ret 2 and the SMC belong to the LMC | > 1.24 × 10¹¹ | — | — | Abstract; conclusions: "this lower bound may be overestimated" (zoom-in simulation test) |
| Vasiliev, Belokurov & Erkal 2021, MNRAS 501, 2279 (2009.10726v2) | Sagittarius stream; N-body and restricted N-body MCMC; MW reflex included | Total mass of a truncated NFW (r_trunc = 10 r_scale, r_scale = 8.5 kpc × (M/10¹¹)^0.6) | **(1.3 ± 0.3) × 10¹¹**. The fiducial full N-body run uses 1.5 × 10¹¹. | M(<50 kpc) = (3.85 ± 0.1) × 10¹¹. M(<100 kpc) = (5.6 ± 0.4) × 10¹¹ in the abstract and Sect. 6, but (5.7 ± 0.3) in Sect. 5.2. M_vir (Δc = 102, H = 70) = (9.0 ± 1.3) × 10¹¹, r_vir = 250 ± 12 kpc. M200c = (8.0 ± 1.0) × 10¹¹, r200 = 192 ± 8 kpc. | 0.14 of M_vir; 0.16 of M200c *(my arithmetic)* | Abstract; Sect. 3.2; Sect. 5.2 |
| Shipp et al. 2021, ApJ 923, 149 (2107.13004v1; the TeX still has draft \CHECK marks, but Table 2 and Sect. 4.4 match the journal HTML) | Five southern streams (S5 + Gaia EDR3 + DES), mLCS; MW and LMC both move (Sect. 3.1) | Total mass of a Hernquist halo plus a 3 × 10⁹ disc, with the scale radius fixed to 91.7 km/s at 8.7 kpc | Per stream (10¹⁰): ATLAS 14.3 (+6.7/−3.5); Orphan–Chenab **18.8 (+3.5/−4.0)** (Sect. 5.1 prints +4.0/−3.5); Elqui 16.8 (+5.2/−3.0); Indus 15.6 (+8.6/−3.6); Phoenix 2.7 (+8.5/−0.7). Combined by multiplying the per-stream posteriors ("illustrative"; priors double-counted): **18.4 (+1.8/−1.9) × 10¹⁰** | MW held fixed at one McMillan 2017 realisation, M_v = 8.273 × 10¹¹ | Stated: "a mass of at least 15% that of the Milky Way". 0.22 *(my arithmetic, combined/M_v)* | Abstract; Table 2; Sects 4.4, 5 |
| Koposov et al. 2023, MNRAS 521, 4936 (2211.04495v2) | 6-D Orphan–Chenab track; flexible MW halo; moving truncated-NFW LMC with mass, r_s and r_max all free | Total LMC mass and enclosed profile | Oblate halo (fiducial, best likelihood): total **12.85 (+2.76/−2.34) × 10¹⁰**, M_LMC(<32.8 kpc) = **7.02 (+0.99/−0.86) × 10¹⁰**. Prolate 11.70 (+2.79/−2.60); spherical 10.28 (+3.51/−3.47). The LMC's dark halo extends to at least 53 kpc (2σ). | Oblate: M(<32.4 kpc) = 2.85 ± 0.09 × 10¹¹; M(<50 kpc) = 3.77 (+0.26/−0.19) × 10¹¹; M_vir (Bryan & Norman, Δc ≈ 103, H0 = 67.37) = 7.74 (+4.14/−1.48) × 10¹¹, flagged by the authors as an extrapolation | Oblate 0.17, prolate 0.21, spherical 0.14 *(my arithmetic)* | Abstract; Table 2; Sects 5.4–5.5 |
| Watkins, van der Marel & Bennet 2024, ApJ 963, 84 (2401.14458v1). Uses globular-cluster kinematics, not a rotation curve. | 30 LMC globular clusters with HST/Gaia proper motions + line-of-sight velocities; tracer mass estimator | M(<13.2 kpc), then an NFW extrapolation weighted by the Dutton & Macciò c–M relation | M(<13.2 kpc) = 2.66 (+0.42/−0.36) × 10¹⁰; **M_virial = 1.80 (+1.05/−0.54) × 10¹¹**, r_vir = 148 (+24/−16) kpc, c = 12.6 (+2.2/−2.3). The authors call it "an extrapolation by almost an order of magnitude in radius". | Assumed M_MW = 1.1 ± 0.2 × 10¹² (Sawala+2023 summary) | Stated: **17 (+10/−6)%** of the MW; 6 (+3/−2)% of the Local Group | Abstract; virial-mass and discussion sections |
| Kacharov et al. 2024, A&A 692, A40 (2410.05374v1) | Jeans and Schwarzschild models of Gaia DR3 LMC stars | M(<6.2 kpc), then an extrapolation | M(<6.2 kpc) ≈ 1.4 × 10¹⁰. Extrapolated M200 = 1.81 ± 0.10 × 10¹¹ with a dark-matter-only NFW (the text says ±0.01), or 4.34 ± 0.50 × 10¹¹ with a mixed potential; the authors say this shows "the dangers of extrapolating". Their quoted R200 = 75 kpc does not match 200ρ_crit for 1.8 × 10¹¹ (that gives ≈117 kpc, *my arithmetic*), so treat the extrapolation as unreliable. | — | — | Abstract; Jeans-model table |
| Ibata et al. 2024 (2311.17202v1; journal UNVERIFIED) | STREAMFINDER mass model; Orphan–Chenab refit with a moving NFW LMC (c = 12.5) | Maximum-likelihood LMC mass, no error quoted | 1.5 × 10¹¹. The authors say these models "clearly fail to reproduce faithfully the large-scale behavior of the stream". | M200 = 1.09 (+0.19/−0.14) × 10¹²; M(<50 kpc) = 0.46 ± 0.03 × 10¹² | 0.14 *(my arithmetic)*; weak constraint | Abstract; Orphan-stream section; conclusions |
| Brooks et al. 2025 (2510.04735v2; arXiv journal-ref "MNRAS (2026)") | Simulation-based inference on 128,000 rigid MW–LMC simulations; H3+SEGUE+MagE and DESI mean velocities | M_LMC(<50 kpc) | 9.2 (+1.9/−2.3) × 10¹⁰ (H3+SEGUE+MagE) | — | Stated: LMC total "at least ≈10–15%" of the MW | Abstract; conclusions |
| Brooks et al. 2026 (2603.08788v2; arXiv journal-ref "MNRAS (2026)") | Simulation-based inference on 32,000 simulations; velocity means and dispersions, tracers to 160 kpc | M(<50 kpc), plus total masses | M_LMC(<50 kpc) = **8.76 (+1.94/−1.77) × 10¹⁰** | M_MW(<50 kpc) = 3.36 ± 0.15 × 10¹¹ | Stated: LMC infall mass / MW present-day M200 ≈ **30 ± 10%** (Sect. 5.2; conclusions); the abstract says "at least ~20%" | Abstract; Sect. 5.2 |
| Warren, Newberg et al. 2025 (2508.01086v2; journal UNVERIFIED) | Tilt of the Orphan–Chenab track | **Current** mass inside 30 kpc | 4.7–5.1 × 10¹⁰ (tidal radius 16.9 kpc, so roughly the present bound mass). The total mass is unconstrained beyond 30 kpc: 4.5 × 10¹⁰ to 2.2 × 10¹¹ depending on the assumed profile. Argues earlier particle-spray fits carry a systematic error. | "Choice of MW potential has little effect" | — | Abstract |

Correa Magnus & Vasiliev 2022 (MNRAS 511, 2610; arXiv:2110.00018) also fits the LMC mass. It is covered in Q3b. A model-specific dissent (Hammer/Wang, IAU proceedings) argues for an LMC "significantly smaller than 10¹¹ M☉"; I saw this only in a search snippet (UNVERIFIED).

**Definitions matter for the ratio.**
- Stream and timing estimates give a total mass held fixed in time. The authors read it as roughly the infall (peak) mass.
- Rotation-curve, globular-cluster and Jeans estimates measure M(<6–13 kpc) and extrapolate.
- The present bound mass is smaller: about 5 × 10¹⁰ inside 30 kpc (Warren+2025), and 7.0 × 10¹⁰ inside 32.8 kpc (Koposov+2023).
- The MW denominator varies between papers: M_NFW = M(<c·r_s), M_vir (Δc ≈ 100), M200c, or a fixed model mass.
- Vasiliev 2023 (Galaxies 11, 59; 2304.09136v1) summarises: "LMC mass is in the range (1–2) × 10¹¹ M☉" (Sect. 2.2.1), "10–20% of the Milky Way mass" (abstract), and "only 5–10 times smaller than the Milky Way mass" (conclusions).

### B. Reflex motion of the outer halo

**Predictions from simulations**
- **Erkal+2019** (Sect. 5.4, Fig. 11): stars inside ~30 kpc respond adiabatically. Beyond that they should carry ~40 km/s relative to the inner Galaxy, with the outer halo moving upward because the MW's reflex is mostly downward.
- **Petersen & Peñarrubia 2020** (MNRAS 494, L11; 2001.09142v2): the MW disc "may be moving at 40 km/s relative to the barycentre prior to the LMC infall".
- **Garavito-Camargo+2019** (ApJ 884, 51; 1902.05089v2):
  - MW M_vir = 1.2 × 10¹² (M200 = 1.03 × 10¹²); LMC infall masses 0.8, 1.0, 1.8 and 2.5 × 10¹¹.
  - A "collective response" gives redshifts in the north and blueshifts in the south at > 45 kpc.
  - A "transient" wake follows the LMC's orbit at 50–200 kpc.
  - Outer-halo radial motions approach the disc's centre-of-mass motion, ~56 km/s in Sim. 3 (1.8 × 10¹¹ LMC).
- **Garavito-Camargo+2021** (ApJ 919, 109; 2010.00816v2):
  - The outer halo (> 30 kpc) is offset from the disc's centre of mass by ~15–25 kpc today.
  - "Within 30 kpc, halo tracers are expected to orbit the COM of the MW's disk, regardless of LMC infall mass."
- **Vasiliev+2021** (Sect. 5.1, Fig. 10): by today the MW has shifted ~30 kpc along y and gained "the largest impulse along z of order of −50 km/s".
- **Erkal+2020** (Fig. 3): the mean velocity beyond ~30 kpc reaches "nearly 60 km/s" for a 2.5 × 10¹¹ LMC, always within ~18° of +z.
- **Yaaqib+2025** (2508.04781v1): the reflex amplitude is "largely insensitive to the outer DM slope", so "the MW–LMC mass ratio alone does not set the dipole strength". The direction is sensitive to the outer profile.

**Measurements.** "Apex" is the direction the inner MW is travelling. My computation puts the LMC today at (l, b) ≈ (280.5°, −32.8°), i.e. l ≈ −79.5°, from RA/Dec (81.28°, −69.78°) quoted in Watkins+2024.

| Study | Tracers | Radii | Amplitude | Apex (l, b) | Where |
|---|---|---|---|---|---|
| Petersen & Peñarrubia 2021, Nat. Astron. 5, 251 (2011.10581v1) | 543 K giants + 292 BHB stars (SEGUE, Sgr removed); 33 satellites | 40 < r < 120 kpc | v_travel = **32 ± 4 km/s** (K giants + BHB); K giants 35 ± 5; BHB 26 ± 9; satellites 55 (+22/−23). ⟨v_r⟩ = −18 ± 4 km/s | **(56 ± 9°, −34 (+10/−9)°)** | Abstract; Table 1. Mock catalogues need an LMC infall mass > 10¹¹ M☉. |
| Erkal+2021, MNRAS 506, 2677 (2010.13789v1; journal table identical) | 492 stars (K giants, BHB/BS, RR Lyrae; Sgr removed) | 50 < r < 105 kpc | Mean v_GSR: south **−27.2 ± 9.1**, north **+10.7 ± 4.4 km/s** | — | Table 1. Consistent with a 1.5 × 10¹¹ LMC. A 50% heavier MW halo changes the predicted southern mean by only ~15%. Gaia DR2 proper motions not yet precise enough. |
| Conroy+2021, Nature 592, 534 (2104.09515v1) | 1301 giants | 60 < R < 100 kpc | Density wake behind the LMC plus a northern overdensity (no velocities) | — | Abstract. Both contrasts are stronger than in simulations with infall masses (0.8–2.5) × 10¹¹. |
| Yaaqib+2024, MNRAS 531, 3524 (2402.10841v2) | 2830 K giants + 1445 BHB | Bins 20–30 / 30–40 / 40–50 / 50+ kpc | 16 ± 2 / 17 ± 5 / 23 ± 7 / **40 ± 7 km/s** | (120°, 19°) / (139°, −59°) / (64°, −47°) / **(38 ± 11°, −37°)** | Table 1. The apex moves across the sky with radius; compression ⟨v_r⟩ = −27 km/s at 40–50 kpc. |
| Chandra+2025, ApJ 988, 156 (2406.01676v2) | 851 red giants (H3 + SEGUE + MagE), 40–160 kpc (abstract says 50–160) | Linear model, 40→120 kpc | 6 (+5/−4) → 47 ± 12 km/s; **37 ± 9 km/s at 100 kpc** | At 100 kpc: **(−80 ± 18°, −59 (+11/−9)°)** | Abstract; fit-summary tables. Matches N-body runs with a 1.8 × 10¹¹ LMC, giving "LMC at least 15% as massive as the MW". |
| Byström+2025, MNRAS 542, 560 (2410.09149v3) | 9,866 DESI BHB stars + SDSS; outer sample R > 50 kpc (median 55–68 kpc) | — | Dipole **−34.0 ± 10.6 km/s**; compression −23.5 ± 4.6 km/s; north and south differ by 3.7σ | **(−72.7 ± 21.2°, −52.9 ± 12.6°)**, "22 degrees away from the LMC along its orbit" | Abstract; apex-fit table |
| Brooks+2025 (2510.04735v2) | H3+SEGUE+MagE | Distance-averaged | 26.4 (+5.5/−4.4) km/s | — | Abstract |
| Brooks+2026 (2603.08788v2) | H3+SEGUE+MagE to 160 kpc | At 40 / 100 / 120 kpc | 17.0 (+21.1/−7.0) / **38.6 (+8.3/−7.8)** / 47.2 (+11.7/−11.0) km/s | At 100 kpc: (−20 (+58/−51)°, −76 (+21/−7)°) | Table 2 |
| Li, Wang et al. 2026, DESI DR2 (2604.01628v1) | 64,000 K giants; outer 50–120 kpc | All 50–120; bins 50–60 / 60–80 / 80–120 kpc | Dipole −24.0 (+3.7/−3.8); −18.1 / −20.0 / **−44.0** km/s. Compression −17.9 ± 1.9 km/s, independent of distance. | l = −34.8 ± 7.9° (the text says −30°); b ≈ −38° (the table misprints it as "−3787") | Results table and text |

**Which radii are affected.**
- Inside ~30 kpc the Galaxy moves with the disc (Erkal+2019, 2020; Garavito-Camargo+2021; Vasiliev 2023: "roughly beyond 30 kpc").
- The reflex grows from ~30 to 50 kpc (Petersen & Peñarrubia 2021 Methods) and is clearly detected beyond ~40–50 kpc.
- It reaches ~40–50 km/s at 100–120 kpc (Chandra+2025, Brooks+2026, Li+2026).

**The apex direction is not settled.**
- Petersen & Peñarrubia 2021 and Yaaqib+2024 find l ≈ +40° to +56°.
- Chandra+2025, Byström+2025 and DESI DR2 find l ≈ −30° to −80°, nearer the LMC's recent orbit. Chandra+2025 discusses this tension explicitly.
- Latitude estimates range from about −35° to −75°.

### C. Erkal, Belokurov & Parkin 2020: "Equilibrium models of the Milky Way mass are biased high by the LMC"

**Identification.**
- arXiv:2001.11030 (v1 only, Jan 2020), not 2007.13780.
- MNRAS 498, 5574, doi:10.1093/mnras/staa2840. Received 30 Jan 2020; accepted 11 Sep 2020.
- The published version adds material that is not in the arXiv v1. The published-only items below were read from the journal HTML.

**Set-up.**
- Estimator: the Watkins, Evans & An (2010) tracer mass estimator, Eq. (1): M = (α+γ−2β)/(3−2β) · r_out^(1−α)/G · ⟨v² r^α⟩, using full 3-D speeds.
- Simulations: stellar haloes from the Belokurov+2019 runs. The MW and LMC are rigid potentials that both move, so the reflex is included but neither galaxy deforms.
- MW model: MWPotential2014 with a Hernquist bulge. Erkal+2021 gives its NFW halo as 8 × 10¹¹ M☉.
- LMC: Hernquist, with masses 0, 5 × 10¹⁰, 1.5 × 10¹¹ and 2.5 × 10¹¹ M☉.
- Halo anisotropy β ≈ 0.5, plus extra runs with β ≈ 0 and −0.5 for the 1.5 × 10¹¹ LMC.
- Ten radial bins from 30 to 200 kpc, each about 19% of the radius wide.
- In these runs the LMC is 6%, 17% and 29% of the MW's total *(my arithmetic)*.

**Size of the bias (Fig. 2). It is always positive: the MW mass is overestimated.**
- The no-LMC run recovers the true mass.
- All runs converge to the true mass inside ~30 kpc.
- The bias grows with radius and with LMC mass: up to **~50% at 200 kpc** for the 2.5 × 10¹¹ LMC, and up to **~20% at ~50 kpc** for that same heaviest LMC.
- Published only: for the fiducial 1.5 × 10¹¹ LMC the bias at 200 kpc is **~25%**, falling to **~13%** if the MW halo is 1.2 × 10¹². The authors say the fiducial MW resembles the Orphan-stream fit, so it should reflect the real bias.
- The bias does not depend on tracer anisotropy (Fig. 4), "thus … estimates of the Milky Way with any tracer will be strongly affected". This includes globular clusters and dwarfs.
- Vasiliev 2023 summarises the paper as 15–20% beyond 50 kpc for a 1.5 × 10¹¹ LMC.

**Recommended correction.**
- Eq. (2): replace v² by the dispersion about the shell mean, (v − v̄)².
- Prefer the least-perturbed octants: (−,−,+) and (+,−,+), i.e. l < 0°, b > 0°; also (+,+,−) and, slightly worse, (−,+,+). These give "an unbiased estimate over a wide range of radii" (Fig. 5). No percentage is quoted.

**Leo I.** The LMC raises Leo I's speed from ~168–169 to ~197 km/s, about 15%. Redoing Boylan-Kolchin+2013 with a 1.5 × 10¹¹ LMC would give a MW mass of ~10¹² M☉.

**Data check.** The 33 globular clusters and dwarfs beyond 30 kpc have a significantly positive mean v_z (Fig. 6). The authors note this could instead come from group infall.

**Published-only additions.**
- Conclusions: substructure "can cause mass estimates to be biased low by as much as ~40 per cent", which would partly offset the LMC bias.
- Appendix A and Fig. A1 compare against the MW+LMC combined mass: "the agreement is much better although a substantial bias still remains at large radii if the LMC is sufficiently massive". Beraldo e Silva+2026 read Fig. A1 as up to ~20%.

**Later reassessments.**
- Vasiliev 2023 review:
  - Deason+2021 (MNRAS 501, 5964) found a bias of ≲10%.
  - Correa Magnus & Vasiliev 2022 found that neglecting the LMC biases the potential up by ~15% (primary paper: Q3b).
  - "The 10–20% reduction in the estimated Milky Way mass when accounting for the LMC is nearly cancelled when adding back the LMC mass itself."
- Brooks+2026 (Sect. 6.3): leaving the LMC out of the simulations raises M_MW(<50 kpc) by ~5% and M200 by ~10%.
- Beraldo e Silva, Besla, Garavito-Camargo, Valluri et al. 2026 (2611.21732v1):
  - Measured against the *total MW+LMC* mass, the 3-D estimator is within ±7% at 30–120 kpc and ≲10% beyond.
  - A radial-velocity-only estimator recovers MW+LMC within ≲5% out to 200 kpc with no reflex correction.
  - DESI DR1 BHB stars at l > 0°, b > 0°, 50–60 kpc give a total MW+LMC M(<60 kpc) ≈ 7.5 (+3.0/−2.2) × 10¹¹.
  - Separating out the LMC and the pre-infall MW needs tracers at r ≳ 100–120 kpc.

### D. Verdict on the spec sentence "The LMC holds ~10–20% of the Milky Way's mass and drags the outer halo; ignoring it biases the outer tracers"

**1. "~10–20% of the Milky Way's mass": supported, but needs rewording.**
- It holds for the LMC's total (infall) mass relative to the MW's total (virial) mass.
- Same-fit ratios are 14–22% *(my arithmetic)*: Erkal+2019 ≈ 0.14–0.15; Vasiliev+2021 0.14 (M_vir) or 0.16 (M200c); Koposov+2023 0.14–0.21; Shipp+2021 0.22.
- Stated values: Watkins+2024 17 (+10/−6)%; Shipp+2021 and Chandra+2025 "at least 15%"; Brooks+2025 "at least ≈10–15%"; Vasiliev 2023 "10–20%".
- Some recent estimates run higher: Brooks+2026 ≈ 30 ± 10% (infall LMC over present MW M200); Peñarrubia+2016 0.19 ± 0.05 of M_MW + M_LMC.
- The LMC's present bound mass is smaller: ~5 × 10¹⁰ M☉ inside 30 kpc (Warren+2025).
- Suggested wording: "The LMC fell in with roughly 1–2 × 10¹¹ M☉, about 10–20% (some estimates up to ~30%) of the Milky Way's total mass."

**2. "drags the outer halo": misleading, needs rewording.**
- The LMC accelerates the inner Galaxy (disc plus the inner ~30 kpc) towards a past point on its orbit. The outer halo cannot keep up, so outer tracers show a velocity dipole: south blueshifted, north redshifted, net upward v_z.
- That dipole is 32 ± 4 km/s beyond 40 kpc (Petersen & Peñarrubia 2021), rising to ~40–50 km/s at 100–120 kpc.
- The LMC does also raise a density wake in the halo (Conroy+2021).
- Suggested wording: "pulls the inner Galaxy ~30–50 km/s relative to the halo beyond ~40 kpc and raises a wake behind it."

**3. "ignoring it biases the outer tracers": supported; say the direction and size.**
- Equilibrium models that ignore the LMC *overestimate* the MW mass from tracers beyond ~30 kpc. Erkal+2020: up to ~50% at 200 kpc for the heaviest LMC, ~25% for a 1.5 × 10¹¹ LMC. Later full analyses: ~10–15%.
- Tracers inside ~30 kpc, which includes most globular clusters, are essentially unaffected. This follows from Erkal+2020 Fig. 2; it is my inference.
- For the K5 mass compilation, note whether each published "MW mass" includes the LMC. The bias and the LMC's own mass are of similar size (Vasiliev 2023; Beraldo e Silva+2026).

### URLs checked (2026-12-10)
- `https://arxiv.org/e-print/<id>`, all HTTP 200; version served: 1812.08192v2, 2009.10726v2, 2107.13004v1, 2211.04495v2, 2011.10581v1, 2010.13789v1, 1507.03594v2, 1305.4641v1, 2401.14458v1, 2104.09515v1, 2402.10841v2, 2406.01676v2, 2410.09149v3, 2304.09136v1, 1902.05089v2, 2010.00816v2, 2611.21732v1, 2510.04735v2, 2603.08788v2, 2508.01086v2, 2604.01628v1, 2508.04781v1, 2410.05374v1, 2001.09142v2, 2001.11030v1, 1907.09484v1, 2311.17202v1, 2401.11990v2.
- `https://arxiv.org/abs/<id>` for the first 25: all HTTP 200, used for versions and journal refs.
- Journal refs not printed on arXiv were taken from citing papers' bibliographies; anything not confirmed either way is marked UNVERIFIED.
- `https://export.arxiv.org/api/query`: HTTP 429 (rate limited).
- `https://doi.org/10.1093/mnras/staa2840`: curl got HTTP 403 (Cloudflare) at https://academic.oup.com/mnras/article/498/4/5574/5909045, which was then read through the fetch tool.
- `https://doi.org/10.1093/mnras/stab1828`: HTTP 302 to https://academic.oup.com/mnras/article/506/2/2677/6312528, read through the fetch tool; its Table 1 matches arXiv v1.
- `https://iopscience.iop.org/article/10.3847/1538-4357/ac2e93` (Shipp+2021): read through the fetch tool; Table 2 and the combined mass match arXiv v1.
- arXiv:2401.11990 (Brooks+2024) turned out to be about stream actions in deforming haloes, not an LMC mass, so I did not use it.
agentId: a86e00e39ea3271dd (use SendMessage with to: 'a86e00e39ea3271dd', summary: '<5-10 word recap>' to continue this agent)
<usage>subagent_tokens: 355454
tool_uses: 126
duration_ms: 988459</usage>
---

Task (Q3b): verify Callingham+2019, Patel+2020, Li+2020, Correa Magnus & Vasiliev 2022 (including how it handles the LMC) and Slizewski+2022, plus 2022–2026 Milky Way masses from globular clusters (GCs) and satellites. The section below is ready to paste. No files were written outside `/tmp/claude-1000/s/556331425500/scratchpad/k5-tracers/q3b/` (3.6 MB of extracted .tex/.bbl, one folder per paper: `src_<arXiv id>/`).

### 3b. Callingham, Patel, Li, Correa Magnus & Vasiliev, Slizewski, and 2023–2026

All numbers were read from the arXiv TeX sources (version given for each paper), on 2026-12-10. For Patel+2018 and Slizewski+2022 the published IOPscience HTML was also checked: abstract and results tables match arXiv. Volume and page numbers come from the Crossref API. Masses are in 10¹² M☉ unless stated.

**Errors in the brief:**
- Correa Magnus & Vasiliev 2022 is **arXiv:2110.00018**. arXiv:2110.13893 is an unrelated maths paper.
- **ApJ 893, 121 (Patel+2020, arXiv:2001.01746) gives no Milky Way mass.** The Patel satellite / angular-momentum mass is Patel, Besla, Mandel & Sohn 2018, ApJ 857, 78 (arXiv:1803.01878).
- **ApJ 894, 10 is Zhao-Zhou Li, Y.-Z. Qian, J. Han, T. S. Li, W. Wang & Y. P. Jing 2020**, not Li H., Hammer & Babusiaux. The latter (Gaia EDR3 dwarf proper motions, ApJ 916, 8, 2021) is UNVERIFIED; not fetched.
- Slizewski+2022 is **arXiv:2108.12474** and uses **dwarf galaxies** with Gaia DR2-era proper motions, not GCs and not EDR3.

#### Callingham et al. 2019, MNRAS 484, 5453–5467 (arXiv:1808.10456 v3, 23 Jan 2019; DOI 10.1093/mnras/stz365)
- **Method (Sects. 2–3).**
  - A distribution function (DF) of satellites in specific energy and angular momentum, built from EAGLE and scaled to be independent of host mass (E₀ = GM₂₀₀/R₂₀₀, L₀ = √(GM₂₀₀R₂₀₀)), with an NFW potential.
  - Three variants: L only, E only, and (E, L).
  - Calibrated on EAGLE mocks and validated on 30 Auriga haloes.
  - EAGLE hosts: M₂₀₀ = 10^11.7–10^12.5, and "relaxed" (centre-of-mass offset < 0.07 R₂₀₀, substructure mass < 10%). Satellites at 40 < r′ < 300 kpc after rescaling.
- **Mass definition:** M₂₀₀ = mass inside a sphere of mean density 200 ρ_crit (Table 2 caption).
- **Sample (Sect. 2.2, Table 1):** 10 classical satellites (LMC, SMC, Draco, UMi, Sculptor, Sextans, Carina, Fornax, Leo II, Leo I).
  - Sagittarius excluded (r < 40 kpc).
  - Proper motions from Gaia DR2 (Helmi+2018), except Leo I and Leo II, which use HST (Sohn+2013, Piatek+2016).
  - Positions, distances and line-of-sight velocities from McConnachie 2012.
  - Solar parameters: R₀ = 8.29 ± 0.16 kpc, V_c = 239 ± 5 km/s, (U, V, W) = (11.1, 12.2, 7.3).
- **Results (abstract; Table 2, 68%):**
  - **(E, L): M₂₀₀ = 1.17 (+0.21/−0.15).** E only: 1.10 (+0.21/−0.14). L only: 1.20 (+0.42/−0.27).
  - LMC alone, (E, L): 1.35 (+0.76/−0.28).
  - Concentration (Sect. 4.2): **c₂₀₀ = 10.9 (+2.6/−2.0)**, from M_DM(<20 kpc)/M_DM,200 ≈ 0.12 using the Posti & Helmi 2019 inner mass, with baryons of 6.6 × 10¹⁰ subtracted (McMillan 2017). Using Watkins+2019 instead gives ratio ≈ 0.20 and c = 11.8 (+5.1/−3.8).
- **LMC:** used as an ordinary tracer; its perturbation is not modelled (mentioned only in the introduction). Dropping the SMC "does not significantly change the median".
- **Inconsistency:** the Fig. 5 caption in v3 still says 1.04 (+0.23/−0.14), a leftover; the abstract and Table 2 give 1.17.

#### Patel et al. 2020, ApJ 893, 121 (arXiv:2001.01746 v2) — no Milky Way mass estimate
- Integrates the orbits of 13 ultra-faint dwarfs and 5 classical dwarfs in a MW+LMC+SMC potential to find Magellanic satellites.
- It *assumes* two MW models (Table 2): MW1 M_vir = 1.0 (R_vir 261 kpc, c_vir 9.86) and MW2 = 1.5 (299 kpc, 9.56). Virial mass follows Bryan & Norman with Δ_vir = 359 (Ω_m = 0.27, h = 0.7).
- LMC infall masses (Table 3): 0.8, **1.8 (fiducial)** and 2.5 × 10¹¹. SMC: 5 × 10⁹ or 3 × 10¹⁰.

#### Patel, Besla, Mandel & Sohn 2018, ApJ 857, 78 (arXiv:1803.01878 v1, the only version; published version matches)
- **Method:**
  - Bayesian importance sampling of Illustris-1-Dark satellite analogues.
  - "Momentum" likelihood uses the specific orbital angular momentum j; "instantaneous" uses (r, v_tot).
  - M_vir from the Illustris-Dark catalogues, Δ_vir = 357 (Δ_vir × Ω_m = 97.3), r_vir ≈ 260 kpc for 10¹² (Sect. 2.2).
- **Sample (Table 1):** 9 classical dwarfs plus the LMC (the LMC uses a separate prior and is not part of the ensemble); SMC not used.
  - Proper motions are **pre-Gaia DR2**: mostly HST, Casetti-Dinescu+2017 for Sextans, Kallivayalil+2013 for the LMC.
- **Results (Table 2; posterior mean and 68% interval):**

| Sample / case | Momentum method | Instantaneous method |
|---|---|---|
| Ensemble of 8 (no Sgr) | **0.96 (+0.29/−0.28)** | 1.19 (+0.19/−0.21) |
| Ensemble of 9 (with Sgr) | 0.85 (+0.23/−0.26) | — |
| LMC alone | 1.0 (+0.79/−0.56) | 1.45 (+1.75/−0.41) |

- **With and without an LMC analogue:**
  - Hosts required to have an LMC analogue: log M_vir = 11.98 (+0.11/−0.15) (Fig. 4).
  - No massive-satellite requirement: 11.99 (+0.12/−0.20) (Fig. 5).
  - Their conclusion (Sect. 5.2): "no bias associated with the presence or absence of a massive satellite analog".
- P17B's LMC-only result (1.70 × 10¹²) is only as quoted here; UNVERIFIED in the original.

#### Li Z.-Z. et al. 2020, ApJ 894, 10 (arXiv:1912.02086 v2)
- **Method:**
  - A simulation-based 6D DF of satellite kinematics (EAGLE, or a semi-analytic model on Millennium-II "SAM-MII"), fitted in a full Bayesian framework.
  - Includes a Gaia selection function (≥ 5 member stars brighter than m_V = 20.9) and measurement errors.
  - Total-mass NFW profile with a mass–concentration (M–c) prior or a flat prior on lg c.
- **Mass definition (end of Sect. 1):** M = **total mass including baryons**, mean density 200 ρ_crit, H₀ = 67.77.
- **Sample (Sect. 2.1; appendix Table 2):** 28 satellites at 40 < r < 280 kpc from the Riley+2019 compilation (Gaia DR2 "gold" proper motions). **LMC and SMC are included.**
- **Results (Table 1; recommended: EAGLE DF with the M–c prior):**
  - **M = 1.23 (+0.21/−0.18), c = 9.4 (+2.8/−2.1).**
  - Flat prior: 1.29 (+0.24/−0.20). SAM-MII: 1.55 (+0.33/−0.27). Satellites plus halo-star rotation curve: 1.26 (+0.17/−0.15).
  - Systematics (Sect. 7): halo-to-halo scatter ~7%, choice of hydro simulation ~5%, against ~17% statistical.
  - Mass profile (Table 4; valid over 40–280 kpc): M(<50) = 0.39 (+0.07/−0.06), **M(<100) = 0.72 (+0.11/−0.10)**, M(<200) = 1.15 (+0.15/−0.13), M(<260) = 1.33 (+0.18/−0.15).
- **LMC (Sect. 4.2; Appendix C):**
  - A 30 km/s velocity offset changes the result by ≲3%.
  - Removing SMC, Fornax, Carina I and Horologium I has negligible effect.
  - EAGLE test: the estimate is independent of the most massive satellite's mass up to M/20, with a "very weak overestimate" above that.
  - Footnote: Erkal+2020's bias of up to 50% "would be much smaller" when compared with MW+LMC.
  - Sect. 7 footnote: the result should be compared with the **total MW+LMC** mass.

#### Correa Magnus & Vasiliev 2022, MNRAS 511, 2610–2630 (arXiv:2110.00018 v2, 24 Feb 2022, "matches published version"; v1 of 30 Sep 2021 also read)
- **Method (Sect. 2):**
  - Joint likelihood (Eq. 3) of the MW potential and the tracer DFs, run with Agama and emcee.
  - Tracer DF: action-based double power law with 9 parameters per population (Eq. 5). A quasi-spherical (Cuddeford) DF was also tried.
  - Halo: spherical Zhao profile with 5 parameters (ρ₀, r_s, γ, β, α; outer slope β may go down to 2.1), or Einasto with 3 parameters.
  - Baryons fixed to McMillan 2017: bulge 0.9 × 10¹⁰; one exponential disc of 5.6 × 10¹⁰ with scale length 3 kpc and height 0.3 kpc.
  - Prior v_c(R₀) = 235 ± 10 km/s.
  - An "unmixed" outlier DF (log-normal infall speeds, normalised within r_out = 300 kpc) absorbs objects such as Leo I.
  - Errors: Monte Carlo samples (100 per GC, 1000 per satellite), with floors of 0.02 mas/yr on proper motions and 0.05 / 0.1 mag on distance moduli. Sun at x = −8.12 ± 0.1 kpc, v⊙ = (12.9, 245.6, 7.8) ± (1, 3, 1) km/s.
- **Sample (Sect. 4.1; Fig. 8 caption):**
  - **154 GCs:** 170 in the catalogue, minus 9 with no line-of-sight velocity, minus 7 Sgr-associated (NGC 6715, Arp 2, Ter 7, Ter 8, Pal 12, Whiting 1, NGC 2419). Distances from Baumgardt & Vasiliev 2021, proper motions from Vasiliev & Baumgardt 2021, velocities from Baumgardt+2019.
  - **36 satellites within 300 kpc:** from Battaglia+2022 Tables B1–B2. Reruns with McConnachie & Venn 2020 and Li H.+2021 proper motions gave robust results.
  - Excluded satellites: SMC; Car II, Car III, Hor I, Hor II, Hyi I, Phx II, Ret II (LMC-associated); Col I, Peg III, Psc II, Ret III (unreliable or possibly unbound).
  - Farthest tracer: Leo I at 262 ± 12 kpc.
- **Results (Table 2; median and 16/84 percentiles):**

| Fit | M(<50) | M(<100) | M(<200) | M_vir |
|---|---|---|---|---|
| GCs, no LMC | 0.51 (+0.12/−0.09) | 0.79 (+0.33/−0.20) | 1.08 (+0.69/−0.39) | 1.2 (+1.0/−0.5) |
| Satellites, no LMC | 0.50 ± 0.07 | 0.85 (+0.12/−0.10) | 1.31 (+0.29/−0.20) | 1.6 (+0.6/−0.4) |
| Both, no LMC | 0.54 (+0.07/−0.06) | 0.85 (+0.11/−0.09) | 1.17 (+0.27/−0.23) | 1.3 (+0.6/−0.3) |
| **Both, with LMC (Zhao)** | **0.45 ± 0.04** | **0.73 (+0.09/−0.08)** | **1.10 (+0.27/−0.22)** | **1.3 (+0.6/−0.4)** |
| Both, with LMC (Einasto) | 0.46 (+0.05/−0.04) | 0.74 (+0.09/−0.07) | 1.00 (+0.23/−0.17) | 1.1 (+0.4/−0.3) |

- **Headline (abstract):** M(<100 kpc) = (0.75 ± 0.1) × 10¹²; neglecting the LMC raises it by ~15%.
  - Sect. 5.1: the virial mass cannot be pinned down "to better than a factor of two".
  - Posterior LMC mass lies between 1 and 2 × 10¹¹ (Fig. 6). Including the LMC improves the fit by ΔlnL ≈ 12.
- **Mass definition:** Table 2 caption says Δ = 102 "w.r.t. the cosmological matter density". The footnote gives r_vir = 260 kpc × (M_vir/10¹²)^{1/3}. My arithmetic: that relation means a mean density of 100–107 ρ_crit (h = 0.70–0.677), or about 322–345 ρ_m. So Δ = 102 is relative to the **critical** density (Bryan–Norman), and "matter density" looks like a slip. The paper itself says Wang+2022's M₂₀₀ must be raised by ~16% to compare.
- **v1 versus published (v2):**
  - v1 abstract: **M_vir = (1.2 ± 0.4) × 10¹², r_vir = 275 ± 35 kpc**, and "neglecting the LMC increases the virial mass by 15–20%".
  - v1 table, both with LMC: 0.44 / 0.71 / 1.06 / 1.2.
  - Anyone quoting "1.2 ± 0.4" is quoting v1.
- **Small inconsistencies in v2:**
  - Text gives combined with-LMC M(<100) as 0.73 (+0.09/−0.07); the table gives (+0.09/−0.08).
  - Satellites-only without LMC: text 0.86 (+0.11/−0.09), table 0.85 (+0.12/−0.10).
- **Data release:** Zenodo concept record 5541971 resolves to record 5541972: `posterior_orbits.npz` (212,500,686 B, which is over the 200 MB budget), `integrate_orbits.py`, `readme.txt`.

**LMC treatment (Correa Magnus & Vasiliev 2022).**
- **The method "rewinds" orbits (Sect. 2.1):**
  - The MW and the LMC are modelled as two rigid potentials pulling on each other (Eq. 1). The LMC is a spherical NFW with r_s ∝ M_LMC^0.6 and also feels Chandrasekhar dynamical friction (Eq. 2), with lnΛ = ln[D_LMC(t)/ε] and ε = 2 r_scale (17–26 kpc).
  - Both orbits are integrated back for T_rewind = 2 Gyr, by which time the LMC is 200–300 kpc away.
  - Tracer orbits are then integrated back in the MW-centred, non-inertial frame. That frame includes the moving LMC plus a uniform, time-dependent acceleration −ẍ_MW(t) (the reflex pull).
  - The equilibrium DF is fitted to the rewound, unperturbed phase-space positions; only integrals of motion matter.
  - Only orbits with circular-orbit radius ≥ 10 kpc are rewound (Sect. 3.3).
- **LMC parameters:**
  - M_LMC is a free parameter with a log-flat prior. The upper limit is 3 × 10¹¹ in Sect. 4.2 but 2.5 × 10¹¹ in Sect. 3.2; v1 used 2.5 × 10¹¹ throughout, so v2 is inconsistent.
  - The present-day LMC distance, velocity and two proper motions (Luri+2021: D = 49.5 ± 0.5 kpc, v_los = 262.2 ± 3.4 km/s, μ = (1.858, 0.385) ± 0.02 mas/yr) enter as 4 nuisance parameters with Gaussian priors. This was added in v2; Sect. 6 still carries the v1 sentence "we neglect the measurement uncertainties on the LMC position and velocity".
  - Joint fit: 28 parameters with the Zhao halo, 26 with Einasto.
- **Tracer selection:** the LMC, SMC and 7 LMC-associated dwarfs are removed. **Outer tracers are not cut** (all satellites within 300 kpc are kept); outliers are handled by the unmixed DF.
- **Tests on N-body mocks (Sect. 3; MW 1.1 × 10¹², LMC 1.5 × 10¹¹):**
  - Ignoring the LMC overestimates the mass at r ≳ 30 kpc by ~20–30% ("in agreement with Erkal+2020").
  - Rewinding recovers the true profile, with a small residual bias at ≲ 10 kpc.
  - The rewinding over-predicts the MW's acceleration near its peak by ~20% (x) and ~40% (y); the dominant z reflex component (~50 km/s) is recovered to within a few km/s.
- **Effect on the real data:** about −15% at r ≳ 100 kpc (both tracer sets: 0.85 → 0.73 at 100 kpc; 0.54 → 0.45 at 50 kpc; 1.17 → 1.10 at 200 kpc; M_vir unchanged at 1.3).
  - The 36 satellites have mean v_z ≈ 60 km/s (three quarters positive); after rewinding, ≈ 20 km/s (Fig. 7).
  - Sect. 6 summary: neglecting the LMC "biases the inferred MW mass up by ~20%".

#### Slizewski et al. 2022, ApJ 924, 131 (arXiv:2108.12474 v1, the only version; published HTML checked)
- **Method:** the Galactic Mass Estimator (GME), the hierarchical Bayesian code of Eadie et al. (R; github.com/gweneadie/GME).
  - Potential Φ = Φ₀ r^−γ (Eq. 1); tracer density ∝ r^−α (Eq. 2); constant anisotropy β; DF from Evans+1997 (Eqs. 6–7); M(<r) = (γΦ₀/G)(r/kpc)^{1−γ} (Eq. 8).
  - Priors (Table 1): Φ₀ ~ Gamma(k = 32.4, rate 0.69) and γ ~ N(0.50, 0.06), both fitted to Eadie & Jurić 2019 GC posteriors; α ~ Gamma(k = 67, rate 0.0075) from FIRE-2/Ananke subhaloes; β ~ U(−3, 1).
  - The arXiv TeX Eq. 6 has energy exponent "−2/3". It should be −3/2, consistent with the Γ(…−1/2) in η. Treat as a typo; Q3a has the original equation.
- **Mass definition:** M₂₀₀ with Δ_c = 200 (critical), H₀ = 73.
- **Sample:** Riley+2019 compilation (github.com/ahriley/beta-MW-dwarfs), Gaia DR2 era. SMC, Car II, Car III, Hor I and Hyi I removed.
  - Full set = 32 dwarfs including Sgr I (Table 3). The text says "36 tracers" before cuts, and 36 − 5 ≠ 32; the gap is not explained.
- **Results (median and 95% credible region):**
  - **Full set (Table 2):** r₂₀₀ = 223.87 (202.70, 248.41) kpc; **M₂₀₀ = 1.39 (1.03, 1.90)**; M(<50) = 0.59 (0.49, 0.72); M(<100) = 0.88 (0.72, 1.08); M(<262) = 1.52 (1.18, 1.96).
  - **Recommended > 45 kpc subset, 21 dwarfs (Table 4, abstract):** r₂₀₀ = 212.80 (191.12, 238.44); **M₂₀₀ = 1.19 (0.87, 1.68)** (50% region 1.06–1.34); M(<50) = 0.52 (0.42, 0.65); M(<100) = 0.78 (0.61, 0.98); M(<262) = 1.34 (1.02, 1.78).
- **LMC sensitivity (Sect. 4.2, Table 3; median M₂₀₀):**
  - Adding back the 4 LMC satellites: 1.39 → 1.60.
  - By radius: > 30 kpc 1.40; < 45 kpc 1.30; 30–45 kpc 1.30.
  - Erkal+2020's "unbiased" octants: 1.32 (0.96, 1.84); "biased" octants: 1.19 (0.83, 1.76).
  - Jackknife: no single dwarf matters.
- **Inconsistency:** the text quotes M₂₀₀ = 1.19 (1.00, 1.42) for the > 45 kpc subset, which matches none of the credible regions in the tables. It is also in the published version.

#### Other GC- and satellite-based masses, 2020–2026
1. **Fritz et al. 2020, MNRAS 494, 5178 (arXiv:2001.02651 v2)** — pre-2023, but the key satellite + LMC case.
   - Gaia DR2 proper motions for 45 satellites; Watkins+2010 estimator (Eq. 5) with a bias correction calibrated on simulations.
   - LMC handling (Sect. 5): drop probable former LMC satellites (SMC, Hyi I, Car II, Car III, Hor I) and possible ones (Dra II, Hya II, Phe II). Alternatively work in the MW+LMC barycentric frame with an extreme LMC/MW mass ratio of 1/4, blended in with c_refl = [tanh((r − 30)/10) + 1]/2.
   - M(<273 kpc), Table 1: all satellites, MW frame 1.84 (+0.40/−0.36); without LMC satellites, barycentric 1.28 (+0.30/−0.27).
   - Adopted (average of cases 2–6): **M(<273) = 1.43 (+0.35/−0.32)**, M(<64) = 0.58 (+0.15/−0.14), **M_vir(Δ = 97) = 1.51 (+0.45/−0.40), R_vir = 308 ± 29 kpc**. My check: this M–R pair gives 97.0 ρ_crit at h = 0.677.
2. **Wang, Hammer & Yang 2022, MNRAS 510, 2242 (arXiv:2111.09324 v2)**
   - Their own EDR3 GC proper motions (Vasiliev 2019 code), plus the Eilers+2019 rotation curve and the Bovy & Rix 2013 vertical force K_z; action-based DF; 6 Sgr GCs excluded.
   - M₂₀₀ (Table 2): **Zhao halo 7.84 (+3.08/−1.97) × 10¹¹** (R₂₀₀ = 189.5 kpc); **Einasto 5.73 (+0.76/−0.58) × 10¹¹** (R₂₀₀ = 170.7 kpc).
   - The abstract's Einasto value 5.36 (+0.81/−0.68) is the run without Crater and Pyxis (App. A; Zhao in that run 6.77). Sect. 6.4 gives Einasto as 5.8 — three different Einasto values in one paper.
   - With Vasiliev & Baumgardt 2021 proper motions: 8.27 (+3.59/−2.14) × 10¹¹ (App. B).
   - LMC: in a mock with a 1.5 × 10¹¹ LMC the rotation curve is recovered within 100 kpc but ~20% high at 200 kpc. Their mass "includes" the LMC; subtracting it leaves 6.34 × 10¹¹.
   - The R₂₀₀ values imply ≈ 200 ρ_crit at h ≈ 0.7 (my check; the definition is not written out in the paper).
3. **Sun et al. 2023, RAA 23, 015013 (arXiv:2210.12336 v2)**
   - 159 GCs with EDR3 proper motions; Watkins+2010 scale-free estimator over 8–37.3 kpc; M₂₀₀ defined at 200 ρ_crit, extrapolated with a McMillan-2017-like potential with an NFW halo.
   - Table 3, "All" sample (49 GCs): β = 0.315 (+0.055/−0.049), M(<37.3) = 0.423 (+0.022/−0.021), **M₂₀₀ = 1.11 (+0.25/−0.18)**.
   - Table 3, "Halo" sample (46 GCs): β = 0.351, M(<37.3) = 0.437 ± 0.022, M₂₀₀ = 1.16 (+0.25/−0.18).
   - The abstract mixes the two samples. No LMC treatment.
4. **Kravtsov & Winney 2024, OJAp 7 (DOI 10.33232/001c.120316; arXiv:2405.06017 v2)**
   - Caterpillar simulations (32 MW-mass hosts) with the GRUMPY galaxy model. LMC analogues of M_peak = 1.16 and 1.35 × 10¹¹ give the satellite velocities a high-velocity tail; simulated reflex speeds are 44 and 38 km/s.
   - New estimator **M₂₀₀c = c r_med σ²₃D** (Eq. 1): c = (2.85 ± 0.028) × 10⁵ M☉, r_med is the median satellite distance within 300 kpc (in kpc), σ²₃D is the variance of v₃D × sign(v_r). Scatter 8%; ≈ 10% high around LMC pericentre, so a 10% correction is applied.
   - Data: Rodriguez Wimberly+2022 Table 1 and McConnachie 2020.
   - Result: **M₂₀₀c = (9.96 ± 1.45) × 10¹¹**; classical satellites only (M_V < −8): (8 ± 2.4) × 10¹¹.
5. **Li Z.-Z. et al. 2025, "emPDF", MNRAS 538, 1442 (arXiv:2408.11414 v2)**
   - Gaia DR3 era. 31 dwarfs (Pace+2022) plus 22 GCs (Vasiliev & Baumgardt 2021, from the Baumgardt pages), at 20–300 kpc.
   - Removed: 7 LMC-associated dwarfs, tracers with proper-motion error > 0.2 mas/yr or no line-of-sight velocity, and tracers fainter than M_V = −2.
   - emPDF, GCs + dwarfs (abstract): **M(<30, 50, 100, 200) = 26 ± 8, 46 ± 8, 90 ± 13, 149 ± 40 × 10¹⁰**. Table 1: M₂₀₀c = 1.68 (+0.69/−0.55), c = 9.1.
   - The Li+2020 simulation-based DF updated to DR3: **M₂₀₀c = 1.14 (+0.16/−0.14), c = 11.5**, M(<100) = 0.71 (+0.10/−0.08). Masses are total, including baryons.
   - No LMC rewinding; the paper notes the Correa Magnus & Vasiliev step could be added.
6. **Makarov et al. 2025, Universe 11, 144 (arXiv:2503.12612 v2)**
   - Line-of-sight-only v²r estimator (Bahcall–Tremaine type) with the 3D satellite distribution; isotropy assumed. Leo I excluded; optionally also 8 satellites with LMC-linked bulk motion.
   - Table 2: all 49 satellites 8.1 ± 1.5; at D < 86 kpc, 5.5–6.2 ± 1.5.
   - Adopted: **"total mass within 240 kpc" (7.9 ± 2.3) × 10¹¹**, from 20 satellites at 89–236 kpc. Not a Δ-based mass.
7. **Hayati, Behroozi, Patel et al. 2025 (arXiv:2509.25362 v2; journal UNVERIFIED, not in Crossref)**
   - Neural network trained on UniverseMachine mocks. Inputs: R, μ, v_los of the 25 most massive neighbours within 250 kpc, plus LMC v_max (91.7 km/s), distance to M31 and distance to Virgo.
   - Data: McConnachie 2020 positions and velocities, McConnachie & Venn 2020 EDR3 proper motions.
   - Result (Table 3): **log M_vir (Bryan–Norman, total) = 12.20 (+0.163/−0.138)**, which is 1.58 (+0.72/−0.43) × 10¹² (my conversion). Other simulation/catalogue combinations: 11.98–12.18; with 10 satellites: 11.70–12.07.
   - Their offset to M₂₀₀c is −0.063 dex, giving 1.37 × 10¹² (my arithmetic).
8. **Beraldo e Silva et al. 2026 (arXiv:2611.21732 v1, submitted to ApJ)** — halo stars, not GCs or satellites, but directly about the LMC.
   - N-body MW+LMC runs (MW halo 1.57 × 10¹²; LMC 0.8, 1.8 or 2.5 × 10¹¹).
   - An estimator using only radial velocities recovers the **total MW+LMC** mass to ≲ 5% over 30–200 kpc, with no reflex correction. Erkal+2020's corrected full-velocity estimator also gets within ≲ 5% of MW+LMC.
   - They argue Erkal+2020's "bias" should be read relative to MW+LMC, not the pre-infall MW. Recovering the pre-infall MW mass needs 6D tracers at ≳ 100–120 kpc.
   - DESI DR1 blue horizontal-branch (BHB) stars, ℓ > 0, b > 0, 50–60 kpc: **M(<60 kpc) = 7.58 (+2.90/−2.17) × 10¹¹ (MW + LMC)**.
9. **Marginal entries:**
   - Rodriguez Wimberly+2022, MNRAS 513, 4968: **~1–1.2 × 10¹²**, insensitive to removing LMC satellites. Abstract only; mass definition UNVERIFIED.
   - Bobylev, Bajkova & Smirnov 2025, Astron. Rep. 69, 901 (arXiv:2601.08378): rotation-curve fit that includes 16 GCs and 21 dwarfs; M(<200 kpc) = 0.47 ± 0.12 to 0.68 ± 0.18 × 10¹² depending on model.

#### URLs fetched (all checked 2026-12-10)
- `https://arxiv.org/abs/<id>`: HTTP 200 for every ID above. 2110.13893 is the wrong paper.
- `https://arxiv.org/e-print/<id>`: HTTP 200 for every ID read, including 2110.00018v1.
- `export.arxiv.org` API: 301 over http and **429 (rate-limited)** over https. The arxiv.org search pages work.
- `https://doi.org/10.3847/1538-4357/ac390b` and `.../aab78f`: 200, served by IOPscience.
- `https://zenodo.org/record/5541971`: 403 with a browser user agent; `https://zenodo.org/api/records/5541971` → 302 → `/5541972`, 200.
- `https://zenodo.org/api/records/7158669` (Pace+2022 `catalog_v2.zip`, 39,963,591 B): 200.
- `github.com/gweneadie/GME` and `github.com/ahriley/beta-MW-dwarfs`: 200.
- `api.crossref.org/works/<doi>`: 200 for all DOIs.

**Evidence for the K5 spec's LMC claim.** "Ignoring it biases the outer tracers" is supported, but the size depends on the method and on which mass you compare against:

| Paper | Effect found |
|---|---|
| Correa Magnus & Vasiliev 2022 | ~15% at ≳ 100 kpc on real data; 20–30% in mocks |
| Fritz+2020 | up to −30% from frame choice and LMC-satellite removal |
| Kravtsov & Winney 2024 | ~10% |
| Li+2020, Patel+2018 | negligible |
| Beraldo e Silva+2026 | equilibrium estimates in well-chosen sky regions measure the MW+LMC total mass |

Several papers (Li+2020, Wang+2022, Beraldo e Silva+2026) say their mass includes the LMC.
agentId: a4e3c4d61fa521754 (use SendMessage with to: 'a4e3c4d61fa521754', summary: '<5-10 word recap>' to continue this agent)
<usage>subagent_tokens: 378918
tool_uses: 115
duration_ms: 1161410</usage>
---

Task (fork Q5 only): compile and check published Milky Way total masses. This covers A, the Wang+2020 table; B, each value checked in its own paper; and C, a verdict on the "factor of five" claim. Nothing was written outside my scratch folder.

## 5. Published Milky Way masses

**Three citations in the brief are wrong:**
- **Wang et al. 2020:** the authors are Wenting Wang, Jiaxin Han, Marius Cautun, Zhaozhou Li and Miho N. Ishigaki, not "Wang, Han, Cole & Frenk".
- **Deason et al. 2021, MNRAS 501, 5964:** this is "The mass of the Milky Way out to 100 kpc using halo stars" (arXiv:2010.13801). The edge (caustic) paper is a different one: Deason et al. 2020, MNRAS 496, 3929 (arXiv:2002.09497).
- **Sylos Labini et al. 2023:** the paper is ApJ 945, 3 (arXiv:2302.01379), not A&A 669, A144. I could not identify what A&A 669, A144 is (UNVERIFIED).

Volumes and pages come from the arXiv journal-ref or Crossref. All masses are in M☉.

### 5A. Wang et al. 2020 compilation
"The mass of our Milky Way", Sci. China PMA 63, 109801, arXiv:1912.02599 v3 (12 May 2020), DOI 10.1007/s11433-019-1541-6.

- **Is there a machine-readable table?** Partly. There is no data file in the arXiv tarball. The numbers are a LaTeX table in Appendix A, "MW mass measurements", split over three `table*` blocks.
  - I parsed all 76 rows from the TeX and matched each short label to its bibliography entry.
  - The CSV is at `/tmp/claude-1000/s/556331425500/scratchpad/k5-tracers/q5/wang2020_appendix_mass_table.csv`. It sits in the session scratchpad, which can be cleared, so copy it into the project if you want to keep it.
- **Figures:**
  - Fig. 1 plots exactly the 53 rows that have an M200 with errors. I confirmed this by extracting the 53 labels from the vector PDF.
  - Fig. 2 shows enclosed masses.
  - Fig. 5 is the Gaia DR2 subset. It plots 12 labels, but its caption says "all 11 measurements".
- **How masses were normalised** (Sect. 1 and the Fig. 1 caption):
  - Every value was converted to M200 (mass within the radius where mean density is 200 × the critical density) assuming an NFW profile. They used the original paper's concentration when one was given, otherwise the Duffy et al. 2008 relation.
  - 95% and 90% intervals were converted to 1σ, assuming Gaussian errors in linear or in log space.
  - Exceptions: the Eadie 15/16/17/19 intervals were kept as published; Nesti & Salucci errors were shrunk by about 10%; errors that already included systematics were kept (Wilkinson & Evans 99, Sakamoto 03, Watkins 10).
- **What the review says about the spread:**
  - Abstract: "measurements in the last two decades show a factor of two scatters".
  - Sect. 10: "uncertain to within at least a factor of two, and … probably its value lies in the interval [0.5,2.0]×10^12 M☉". That interval itself spans ×4.
  - Also: "no less than 47 individual MW mass measurements using seven broad classes".
  - My count across the 53 plotted M200 values: lowest 0.56 (Gibbons 14), highest 2.65 (Sohn 13), a ratio of **×4.7**, median 1.11.
  - The 12 Gaia DR2 values in Fig. 5 run from 0.77 to 1.31 (×1.7), median 1.20.
- **Problems in the table:**
  - **Karukes 19** has no `\cite` and is not in the bibliography. It is arXiv:1912.04296, JCAP 05 (2020) 033. The value 0.89 +0.10 −0.08 is the v1 total mass with statistical errors only; the systematic errors (±0.25 ±0.25 dex) are dropped. The final v2 abstract instead gives a dark-matter-only M200 = 8.3 +1.2 −0.9 (stat) ×10^11.
  - **Eadie & Jurić 19:** the M200 error is a 68% interval "read from their figures". A commented-out alternative, 0.70 +0.44 −0.23, sits in the TeX.
  - **Barber 14:** a commented-out copy of the row has the errors swapped.
  - Typo "Nesti & Saucci" for Salucci.
  - Note n10 ("~260 kpc for Leo I") is attached to Gibbons 14, which looks misplaced.
  - "Cautun 19" is filed under local rotation curve but uses the Callingham+19 satellite mass as a prior.
- **Table notes:**
  - n1: escape-velocity error is a 90% region.
  - n2: original 2σ errors shrunk by 10%.
  - n3: virial radius taken as 300 kpc.
  - n4: virial radius 300 kpc; adding anisotropy systematics gives M200 = 1.17 +1.30 −0.20.
  - n5: K giants out to 160 kpc.
  - n6: 90% region.
  - n7: errors include systematics; the virial mass is the flat-rotation-model parameter.
  - n8: Eadie 15/17 are 95% regions; Eadie 16 and the Eadie & Jurić 19 enclosed masses are 50% regions; Eadie & Jurić 19 M200 is a 68% region read from figures; Eadie 15 is a Hernquist mass; Eadie 19 uses a 20 kpc inner cut.
  - n9: the M200 error includes the uncertainty in the outer halo slope.
  - n10: maximum distance about 260 kpc for Leo I.

In the table, M200 is in 10¹² M☉, enclosed mass M(<r) in 10¹¹ M☉ with r in kpc, and velocities in km/s.

| # | Class (as in table) | Label | Reference (bbl key) | M200 | M(<r) / v | Note |
|---|---|---|---|---|---|---|
| 1 | Escape Vel of HVS | Smith 07 | Smith+2007 MNRAS (2007MNRAS.379..755S) | 1.42 +0.49 −0.36 | v_esc(R0)=544 +64 −46 | n1 |
| 2 | Escape Vel of HVS | Piffl 14 | Piffl+2014 A&A (2014A&A...562A..91P) | 1.60 +0.29 −0.25 | v_esc(R0)=533 +54 −41 | n1 |
| 3 | Escape Vel of HVS | Williams 17 | 2017MNRAS.468.2359W | — | v_esc(R0)=521 +46 −30; v_esc(50)=379 +34 −28; M(50)=2.98 +0.69 −0.52 | |
| 4 | Escape Vel of HVS | Monari 18 | 2018A&A...616L...9M | 1.28 +0.68 −0.50 | v_esc(R0)=580±63 | |
| 5 | Escape Vel of HVS | Deason 19 | 2019MNRAS.485.3514D | 1.00 +0.31 −0.24 | v_esc(R0)=528 +24 −25 | |
| 6 | Escape Vel of HVS | Grand 19 | 2019MNRAS.487L..72G | 1.29 +0.37 −0.47 | | |
| 7 | Leo I | Boylan-Kolchin 13 | 2013ApJ...768..140B | 1.34 +0.41 −0.31 | | |
| 8 | LocalObs rot V | Dehnen & Binney 98 | 1998MNRAS.294..429D | — | M(100)~3.41–6.95 | |
| 9 | LocalObs rot V | Klypin 02 | 2002ApJ...573..597K | ~0.86 | | |
| 10 | LocalObs rot V | McMillan 11 | 2011MNRAS.414.2446M | 1.26±0.24 | v_circ(R0)=239±5 | |
| 11 | LocalObs rot V | Nesti & Saucci 13 BUR | Nesti & Salucci 2013 JCAP (2013JCAP...07..016N) | 1.11 +1.45 −0.55 | M(50)=4.5 +3.2 −1.8; M(100)=6.7 +6.1 −3.0 | n2 |
| 12 | LocalObs rot V | Nesti & Saucci 13 NFW | same | 1.53 +2.10 −0.70 | M(50)=4.8 +1.8 −1.4; M(100)=8.1 +5.5 −2.9 | |
| 13 | LocalObs rot V | Irrgang 13 model II | 2013A&A...549A.137I | — | M(50)=4.6±0.3; M(100)=7.9 +0.6 −0.8; M(200)=12 +1 −2 | |
| 14 | LocalObs rot V | Irrgang 13 model III | same | — | M(50)=8.1 +1.3 −1.5; M(100)=16.7±4.6; M(200)=30 +12 −11 | |
| 15 | LocalObs rot V | Bovy 15 | 2015ApJS..216...29B | ~0.7 | | |
| 16 | LocalObs rot V | Bajkova & Bobylev 16 | 2016AstL...42..567B | — | M(200)=7.5±1.9 | |
| 17 | LocalObs rot V | McMillan 17 | 2017MNRAS.465...76M | 1.3±0.3 | v_circ(R0)=232.8±3.0 | |
| 18 | LocalObs rot V | Cautun 19 | Cautun+2020 MNRAS 494, 4291 (bbl: arXiv:1911.04557) | 1.12 +0.20 −0.22 | | |
| 19 | LocalObs rot V | Karukes 19 | not in bbl; arXiv:1912.04296, JCAP 05(2020)033 | 0.89 +0.10 −0.08 | | see issues |
| 20 | SJE | Battaglia 05 | 2005MNRAS.364..433B | 0.7 +1.2 −0.2 | M(120)=5.4 +2.0 −1.4 | |
| 21 | SJE | Xue 08 | 2008ApJ...684.1143X | 0.84 +0.3 −0.2 | M(60)=4.0±0.7 | |
| 22 | SJE | Gnedin 10 | 2010ApJ...720L.108G | 1.3±0.3 | M(80)=6.9 +3.0 −1.2 | n3 |
| 23 | SJE | Watkins 10 | 2010MNRAS.406..264W | 1.17±0.3 | M(100)=6.9±1.9; M(200)=10.0±2.3; M(300)=14.1±3.1 | n4 |
| 24 | SJE | Kafle 12 | 2012ApJ...761...98K | 0.77 +0.40 −0.30 | M(25)~2.1 | |
| 25 | SJE | Deason 12 | 2012MNRAS.425.2840D | — | M(150)~5–10 | |
| 26 | SJE | Kafle 14 | 2014ApJ...794...59K | 0.71 +0.31 −0.16 | | n5 |
| 27 | SJE | Bhattacharjee 14 | 2014ApJ...785...63B | — | M(200)≥6.8±4.1 | |
| 28 | SJE | Huang 16 | 2016MNRAS.463.2623H | 0.85 +0.07 −0.08 | v_circ(98.97)=147.72±23.55 | |
| 29 | SJE | Ablimit & Zhao 17 | 2017ApJ...846...10A | — | M(50)=3.75±1.33; v_circ(50)=180.00±31.92 | |
| 30 | SJE | Zhai 18 | 2018RAA....18..113Z | 1.11 +0.24 −0.20 | | |
| 31 | SJE | Sohn 18 | 2018ApJ...862...52S | 1.71 +0.97 −0.79 | M(39.5)=6.1 +1.8 −1.2 | |
| 32 | SJE | Watkins 19 | 2019ApJ...873..118W | 1.29 +0.75 −0.44 | M(21.1)=2.1 +0.4 −0.3; M(39.5)=4.2 +0.7 −0.6 | |
| 33 | SJE | Fritz 20 | arXiv:2001.02651, DOI 10.1093/mnras/staa1040 | 1.31 +0.45 −0.40 | M(64)=5.8 +1.5 −1.4; M(273)=14.3 +3.5 −3.2 | |
| 34 | DF | Kochanek 96 w Leo I | 1996ApJ...457..228K | — | M(50)=5.1 +1.3 −1.1 | n6 |
| 35 | DF | Kochanek 96 no Leo I | same | — | M(50)=3.9 +1.6 −0.7 | n6 |
| 36 | DF | Wilkinson & Evans 99 | 1999MNRAS.310..645W | 1.9 +3.6 −1.7 | M(50)=5.4 +0.2 −3.6 | n7 |
| 37 | DF | Sakamoto 03 w Leo I | 2003A&A...397..899S | 2.5 +0.5 −1.0 | M(50)=5.5 +0.0 −0.2 | n7 |
| 38 | DF | Sakamoto 03 no Leo I | same | 1.8 +0.4 −0.7 | M(50)=5.4 +0.1 −0.4 | |
| 39 | DF | Deason 12b | 2012MNRAS.424L..44D | 0.94 +0.22 −0.20 | M(50)=4.2±0.4 | |
| 40 | DF | Eadie 15 | 2015ApJ...806...54E | 1.55 +0.18 −0.13 | M(260)=13.7 +1.4 −1.0 | n8 |
| 41 | DF | Eadie 15 no Pal 3 | same | 1.36 +0.15 −0.10 | | n8 |
| 42 | DF | Williams & Evans 15 | 2015MNRAS.454..698W | — | M(50)~4.5 | |
| 43 | DF | Eadie 16 | Eadie & Harris 2016 (2016ApJ...829..108E) | 0.68 +0.07 −0.08 | M(125)=5.22 +0.41 −0.43 | n8 |
| 44 | DF | Eadie 16 no <10 kpc GC | same | 0.90 +0.18 −0.33 | | n8 |
| 45 | DF | Eadie 17 | 2017ApJ...835..167E | 0.86 +0.23 −0.19 | M(125)=6.3±1.1 | n8 |
| 46 | DF | Posti 19 | 2019A&A...621A..56P | 1.11±0.30 | M(20,total)=1.91 +0.17 −0.15; M(20,DM)=1.37 +0.12 −0.11 | |
| 47 | DF | Eadie & Jurić 19 | 2019ApJ...875..159E | 0.77 +0.25 −0.16 | M(25)=2.6 +1.0 −0.6; M(50)=3.7 +1.4 −0.8; M(100)=5.3 +2.1 −1.2 | n8 |
| 48 | DF | Vasiliev 19 | 2019MNRAS.484.2832V | 1.0 +1.5 −0.5 | M(50)=5.4 +1.1 −0.8; M(100)=8.5 +3.3 −2.0 | n9 |
| 49 | DF | Callingham 19 | 2019MNRAS.484.5453C | 1.17 +0.21 −0.15 | | |
| 50 | DF | Li 19 | arXiv:1912.02086, DOI 10.3847/1538-4357/ab84f0 | 1.23 +0.21 −0.18 | | |
| 51 | DF | Li 19 with rotation curve | same | 1.26 +0.17 −0.15 | | |
| 52 | stream | Lin 95 | 1995ApJ...439..652L | — | M(100)~5.5±1.0 | |
| 53 | stream | Law 05 | 2005ApJ...619..807L | — | M(50)~3.8–5.6 | |
| 54 | stream | Koposov 10 | 2010ApJ...712..260K | — | v_circ(R0)=221±18 | |
| 55 | stream | Newberg 10 | 2010ApJ...711...32N | — | M(60)~2.7 | |
| 56 | stream | Gibbons 14 | 2014MNRAS.445.3788G | 0.56±0.12 | M(50)=2.9±0.5; M(100)=4.1±0.7 | n10 |
| 57 | stream | Küpper 15 | 2015ApJ...803...80K | 1.69±0.42 | M(19,Galaxy)=2.14 +0.38 −0.35; v_circ(R0)=253±16 | |
| 58 | stream | Malhan & Ibata 19 | 2019MNRAS.486.2995M | — | M(20)=2.5±0.2; v_circ(R0)=244±4 | |
| 59 | stream | Hendel 18 | 2018MNRAS.479..570H | — | M(60)<5.6 +1.2 −1.1 | |
| 60 | stream | Erkal 19 | 2019MNRAS.487.2685E | — | M(50)=3.8 +0.14 −0.11 | |
| 61 | timing & LG dyn. | Li & White 08 | 2008MNRAS.384.1459L | 2.43 +0.49 −0.53 | | |
| 62 | timing & LG dyn. | Sohn 13 | 2013ApJ...768..139S | 2.65 +1.58 −1.36 | | footnote: original M_vir ÷ 1.19 (NFW c = 9.5); errors include cosmic scatter |
| 63 | timing & LG dyn. | Diaz 14 | 2014MNRAS.443.1688D | 0.8±0.5 | | |
| 64 | timing & LG dyn. | Peñarrubia 14 | 2014MNRAS.443.2204P | 0.80 +0.40 −0.30 | v_circ(R0)=245±23 | |
| 65 | timing & LG dyn. | Peñarrubia 16 | 2016MNRAS.456L..54P | 0.87 +0.22 −0.19 | | |
| 66 | timing & LG dyn. | Zaritsky 19 | Zaritsky+2020 ApJ (2020ApJ...888..114Z) | 0.91–2.13 (range) | | n6 |
| 67 | timing & LG dyn. | Zhai 20 | 2020ApJ...890...27Z | 1.5 +1.4 −0.7 to 2.5 +2.2 −1.4 | | |
| 68 | satellite phenomenology | Busha 11 | 2011ApJ...743...40B | 1.0 +0.7 −0.4 | | |
| 69 | satellite phenomenology | González 13 | 2013ApJ...770...96G | 1.15 +0.48 −0.34 | | |
| 70 | satellite phenomenology | Patel 17 | 2017MNRAS.468.3428P | 0.83 +0.77 −0.55 | | |
| 71 | satellite phenomenology | Sales 07 | 2007MNRAS.379.1464S | 0.58 +0.24 −0.20 | | |
| 72 | satellite phenomenology | Barber 14 | 2014MNRAS.437..959B | 1.10 +0.45 −0.29 | | commented TeX copy: +0.29/−0.45 |
| 73 | satellite phenomenology | Cautun 14 | 2014MNRAS.445.2049C | 0.78 +0.57 −0.33 | | |
| 74 | satellite phenomenology | Patel 18 | 2018ApJ...857...78P | 0.68 +0.23 −0.26 | | |
| 75 | satellite phenomenology | Patel 18 no Sagittarius | same | 0.78 +0.29 −0.28 | | |
| 76 | Dynamics-free | Zaritsky & Courtois 17 | 2017MNRAS.465.3724Z | ~1.2 | | |

**Bland-Hawthorn & Gerhard 2016, Table 8** ("Total mass estimates for the Galaxy", 14 rows) is a second compilation, with columns M200, M100, M(<r), R200, R100 and r. Its M200 values run from **0.55 (Gibbons 2014) to 2.62 (Watkins 2010)**, a ratio of ×4.8.
- The Wilkinson 1999 and Sakamoto 2003 rows are identical (1.67 / 2.39 / 0.54 at r = 50). This is not a copy error: both papers give M(<50 kpc) = 0.54×10¹², so the same extrapolation gives the same M200.
- The two reviews took different numbers from the same paper. For Watkins 2010, BH&G use M(<300) = 2.70 and M200 = 2.62×10¹²; Wang+2020 use M(<300) = 1.41 and M200 = 1.17×10¹². For Smith 2007, BH&G give 1.03 and Wang 1.42. The choice of estimate alone moves one paper's entry by up to ×2.2. I did not open Watkins 2010 to see which assumptions each number corresponds to.

### 5B. Values checked in the primary papers
"TeX" means the arXiv TeX or PDF was read. "abs" means only the author-written arXiv abstract was read. ρc = critical density.

| Paper | arXiv (version read) | Method and tracers | Radial range | Mass definition | Value | Where |
|---|---|---|---|---|---|---|
| Bland-Hawthorn & Gerhard 2016, ARA&A 54, 529 | 1602.07702 v2, TeX | Review; straight average of halo-star kinematic studies | — | M200 (200ρc); M_vir with Δ_vir = 340·Ω_M ("M200 is 16% smaller than M_vir") | **M200 = 1.1 ± 0.3 ×10¹²; M_vir = 1.3 ± 0.3 ×10¹²; R_vir = 282 ± 30 kpc**. The MW+M31 timing mass 4.9 ± 1.6 ×10¹² gives an upper limit M_vir ≲ 1.6×10¹² | §6.3 "Dark halo"; Table 8 |
| Cautun et al. 2020, MNRAS 494, 4291 | 1911.04557 v2, TeX | Fit to the Eilers+19 Gaia DR2 rotation curve, plus a **Callingham+19 prior M200 = 1.17 ± 0.18**, plus K_z(1.1 kpc) and a thin/thick disc ratio | 5–25 kpc | M200 total and DM (200ρc) | Contracted NFW: **total 1.08 +0.20 −0.14 ×10¹²**, DM 0.97 +0.24 −0.19, c = 9.4 +1.9 −2.6, R200 = 218 +12 −18 kpc. Pure NFW: total 0.95 +0.10 −0.19, DM 0.82 +0.09 −0.18 | Table 2; §5.3 |
| Deason et al. 2019, MNRAS 485, 3514 | 1901.02016 v2, TeX | Escape speed from the high-velocity tail of Gaia DR2 6D halo stars (v_tot > 300 km/s, D ≲ 3 kpc); simulation-based prior on the tail shape; outer boundary 2r200; combined with v_c(R0) = 230 ± 10 | local | M200 total, DM plus baryons (200ρc) | v_esc(8.3 kpc) = 528 +24 −25 km/s; **M200,tot = 1.00 +0.31 −0.24 ×10¹²**, c200 = 10.9 +4.4 −3.3 (DM 0.91 +0.31 −0.24). With the Dutton & Macciò c(M) fixed: 1.29 ± 0.22 | Abstract; §5 |
| Deason et al. 2020, MNRAS 496, 3929 ("Edge") | 2002.09497 v3, TeX | Second caustic in the phase-space distribution of Local Group dwarf galaxies, calibrated on simulations | out to the edge | edge radius | **R_edge = 292 ± 61 kpc**. A 290 kpc boundary in the escape method gives M200c ≈ 1.1×10¹², no error quoted | Abstract; §3.3 |
| Deason et al. 2021, MNRAS 501, 5964 | 2010.13801 v2, TeX | Distribution-function fit to halo stars compiled from the literature (~98% 6D); Sgr stars removed; LMC reflex corrected with the Erkal model; 5% bias and 20% systematic from tests on simulations (Auriga) | 50–100 kpc | M(<100 kpc); M200c via the NFW c(M) relation | **M(<100) = 6.07 ± 0.29 (stat) ± 1.21 (sys) ×10¹¹; M200c = 1.01 ± 0.24 ×10¹² before LMC infall, 1.16 ± 0.24 after (rigid 1.5×10¹¹ LMC added)**. Sample: 665 stars (483 without Sgr). v1 gave 1.05 / 1.20 ± 0.25, the numbers Shen+22 quotes | Abstract; §5 |
| Shen et al. 2022, ApJ 925, 1 | 2111.09327 v1, TeX | Hierarchical Bayesian distribution function (Eadie-type model); 168 H3 + Gaia EDR3 stars; LMC not modelled | 50–142 kpc | M(<100); M200 extrapolated | **M(<100) = 0.69 +0.05 −0.04 ×10¹²; M200 = 1.08 +0.12 −0.11 ×10¹²** (r200 = 216.2 ± 7.5 kpc). NFW-fit alternative 0.94 ± 0.08; stars beyond 80 kpc only: 1.45 +0.20 −0.17 | Abstract; §6; App. D |
| Bird et al. 2022, MNRAS 516, 731 | 2207.08839 v1, TeX | Spherical Jeans equation and tracer mass estimator; LAMOST/SEGUE K giants (KG) and SEGUE BHB stars; Gaia DR2 proper motions | to ~73 kpc (KG), ~52 kpc (BHB) | M(<r) total; **DM-only NFW M200 (200ρc)** | M(<73) = 4.3 ± 0.95 (±0.6 sys) ×10¹¹ (KG); M(<52) = 4.1 ± 1.2 ×10¹¹ (BHB). M200 (DM): Jeans KG 0.55 +0.15 −0.11, Jeans BHB 1.00 +0.67 −0.33, estimator KG 0.46 +0.043 −0.040, estimator BHB 0.67 +0.21 −0.14. **Weighted mean 0.53 ± 0.05 ×10¹²**, r200 = 172 ± 5 kpc, c = 20 ± 3 | Tables 1–2; §4.6 |
| Zhou et al. 2023, ApJ 946, 73 | 2212.10393 v1, TeX | Rotation curve from ~54,000 thin-disc stars, drawn from 254,882 luminous red giants (APOGEE + LAMOST; machine-learning distances from 2MASS + Gaia, ~10% precision); then a mass model | 5–25 kpc | **DM halo M200 (200ρc)**, not M_vir | **M200 = (8.05 ± 1.15) ×10¹¹**, c = 11.80 ± 0.73, R200 = 192.37 ± 9.24 kpc. v_c(R0) = 234.04 ± 0.08 ± 1.36 km/s | Abstract; §5; Table 5 |
| Sylos Labini et al. 2023, **ApJ 945, 3** | 2302.01379 v1, TeX | NFW, dark-matter-disc (DMD) and MOND fits. "DR3+" curve = Wang+23 combined with Eilers+19 | 5–28 kpc | **M_vir at 200 × the mean cosmic density** (not ρc) | NFW (DR3+): **6.5 ± 0.3 ×10¹¹**, R_vir = 183 ± 3 kpc, c = 14.5; with stars 7.3 ± 0.3. Eilers curve alone: 8.0 ± 0.2; Wang+23 curve alone: 4.8 ± 0.3. DMD: 1.6 ± 0.5 ×10¹¹. The conclusions misprint "(6.5 ± 3)" | §4.2 Table 2; §4.3 |
| Sylos Labini et al. 2024, ApJ 976, 185 | 2410.14307 v1, abs | Off-plane ("generalized") rotation curves | 8.5–25 kpc, \|z\| ≤ 2 kpc | M_vir | NFW 6.5 ± 0.5 ×10¹¹; DMD total 1.7 ± 0.2 ×10¹¹ | Abstract |
| Jiao et al. 2023, A&A 678, A208 | 2309.00048 v4, TeX | Einasto halo plus 7 baryon models, fitted to their own Gaia DR3 curve (an update of Wang+23) and to the Ou+23 curve | 9.5–26.5 kpc | "Dynamical mass" = baryons + DM M_vir, where M_vir is set by **mean DM density = 200ρc** | 1.99 +0.09 −0.06 ×10¹¹ at R_vir = 121.0 kpc (own curve); 2.13 +0.17 −0.12 at 123.8 kpc (Ou curve). **Quoted value 2.06 +0.24 −0.13 ×10¹¹** is their "average" and spans exactly the envelope 1.93–2.30. Upper limit 5.4×10¹¹ (from the Ou curve's error bars). Flat curve rejected at 3σ | Abstract; §4.3 Table 4; §6 footnote |
| Ou et al. 2024, MNRAS 528, 693 | 2303.12838 v2 (May 2023), TeX; not compared with the journal version | Rotation curve from data-driven parallaxes for 120,309 stars (APOGEE DR17 + Gaia DR3, 2MASS, WISE) | out to ~30 kpc | **DM-profile M200 (200ρc)**, which the abstract calls the "virial mass"; statistical errors only | Einasto (preferred): **1.81 +0.06 −0.05 ×10¹¹**, r200 = 119.35 kpc. gNFW: **6.94 +0.12 −0.11 ×10¹¹**, r200 = 186.81 kpc | Abstract; Table 3; §7.4 |
| Eilers et al. 2019, ApJ (DOI 10.3847/1538-4357/aaf648) | 1810.09466 v2, abs | Jeans-model rotation curve | 5–25 kpc | DM halo M_vir | (7.25 ± 0.26) ×10¹¹ | Abstract |
| Koppelman & Helmi 2021, A&A 649, A136 | 2006.16283 v2, TeX | Power-law tail fit to Gaia DR2 halo stars that have only tangential velocities; NFW halo in the McMillan17 potential with v_c(R☉) fixed at 232.8 km/s | local | NFW halo M200 | v_esc = 497 ± 8 km/s; **M200 = 0.67 ± 0.06 ×10¹²**, or **1.11 +0.08 −0.07** with an assumed 10% bias correction (c = 11.8 ± 0.3) | Abstract |
| Necib & Lin 2022, ApJ 926, 189 | 2102.02211 v1, TeX | Three-component tail fit (disc, relaxed halo, Gaia Sausage) to **Gaia DR2** (not EDR3), plus v_c = 230 ± 10 | local | Abstract says M200; the Table 1 caption calls it the "total mass" | v_esc = 484.6 +17.8 −7.4 km/s; **M200 = 7.0 +1.9 −1.2 ×10¹¹**, c200 = 13.8 +6.0 −4.3. Two- and one-component fits: 7.7 +2.6 −1.5 and 8.8 +3.9 −2.0 | Abstract; Table 1 |
| Prudil et al. 2022, A&A 664, A148 | 2206.00417 v1, TeX | RR Lyrae escape speeds in three radial bins (centred at 8, 16, 24 kpc), plus v_c at the Sun | 4–28 kpc | NFW halo M200 in MWPotential2014 | **0.83 +0.29 −0.16 ×10¹²**, or 1.26 +0.40 −0.22 with +10% v_esc. M(<20 kpc) = 1.9 +0.2 −0.1 ×10¹¹ | Mass section |
| Roche et al. 2024, ApJ 972, 70 | 2402.00108 v2 (revised 2026-05-28), TeX | Tail of the speed distribution of Gaia DR3 6D stars, in radial bins; plus v_c at the Sun | 4–11 kpc | M200c DM and total | DM 0.55 +0.15 −0.14 ×10¹² (c = 13.9 +6.2 −4.3); **total M200c = 0.64 +0.15 −0.14 ×10¹²** | Abstract |
| Wu et al. 2025, ApJ 990, 182 | 2510.18227 v1 (PDF = published version) | Power-law tail fits to high-velocity LAMOST DR8 K giants matched to Gaia DR3, in radial bins; plus local v_c | to ~50 kpc | M200,total (NFW) | v_esc(R☉) = 523.74 +12.83 −13.47 km/s; **0.90 +0.06 −0.07 ×10¹²**; c200 = 13.47 +1.85 −1.70 | Abstract |
| Ibata et al. 2024, ApJ 967, 89 | 2311.17202 v1, TeX | 29 STREAMFINDER streams (Gaia DR3) plus rotation-curve data; prior M200 ∈ [0, 2]×10¹² | stream region | M200 (200ρc, H = 70) | Outer slope fixed at 3: **1.09 +0.19 −0.14 ×10¹²**, M(<50 kpc) = 0.458 +0.030 −0.026 ×10¹². Slope free: 1.70 +0.20 −0.49 (best fit 2.00, at the prior edge) | Results section |
| Medina et al. 2025 (DESI DR1) | 2508.19351 v1, TeX; journal not verified | Hierarchical Bayesian inference on 6D data for 330 BHB + 110 RR Lyrae stars; tested on AuriDESI mock halos | ~50–100 kpc | M(<100); M200 (200ρc) extrapolated | BHB: M(<100) = 0.57 +0.08 −0.07, **M200 = 0.85 +0.16 −0.14 ×10¹²**. RR Lyrae: 0.55 +0.12 −0.10 and **0.78 +0.19 −0.15** | Abstract |
| DESI Collaboration 2026, "DR2 Results III: The Mass of the Milky Way" | 2611.05518 v1 (3 Nov 2026 preprint), TeX | Four mock-calibrated methods (emPDF, GME, NIMBLE-A/B) on 10,036 RR Lyrae + BHB stars, combined | ~10–95 kpc | M(<80 kpc); M200c | M(<80) = 6.36 +0.53 −0.48 ×10¹¹; **joint M200c = 1.19 +0.14 −0.12 ×10¹²**. RR Lyrae only 1.20 +0.15 −0.13; BHB only 1.20 +0.16 −0.14; without GME 1.52 +0.35 −0.30. Their enclosed mass matches the Jiao and Ou curves at 20 kpc and diverges outward | §6.2; §7.2 |
| Hayati et al. 2025 | 2509.25362 v2, TeX; journal not verified | Neural network using satellite orbits, distances to larger nearby halos and the most massive satellite's peak velocity; no equilibrium or boundedness assumed | — | M_vir (Bryan & Norman 1998, DM + baryons); also M200c | log M_vir = **12.20 +0.163 −0.138** (≈1.58 +0.72 −0.43 ×10¹², my conversion); log M200c = 12.14 +0.163 −0.138 (≈1.38 ×10¹²) | Abstract; §7 |
| Beordo et al. 2024, JCAP 12(2024)024 | 2407.12482 v2, abs | Rotation-curve models fitted to 719,143 young disc stars, \|z\| < 1 kpc | R ≲ 19 kpc | M_vir, ΛCDM Einasto with cosmological priors | "1.5–2.5 ×10¹²". Other models' masses UNVERIFIED | Abstract |
| Makarov et al. 2025, Universe 11, 144 | 2503.12612 v2, abs | Bahcall–Tremaine v²r estimator, extended with the 3D distribution of Local Group satellites | satellites | total mass | (7.9 ± 2.3) ×10¹¹ | Abstract |

**Spec's "2026 review" (arXiv:2608.10189):** it exists. Melchiorri & Ruchika, "The Rotation Curve of the Milky Way: State of the Art, the Keplerian Decline Debate, and Implications for Dark Matter"; v1 10 Aug 2026, v2 12 Sep 2026 (read); journal-ref New Astron. Rev. 103 (2026).

Its compiled table (§11.4, in 10¹¹ M☉), with my checks:
- Eilers+19 7.25 ± 0.26 — correct.
- Sylos L.+23 6.5 ± 0.5 — **wrong error**: the 2023 paper gives ±0.3; ±0.5 is the 2024 paper.
- Ou+24 gNFW 6.94 ± 0.12 and Einasto 1.81 +0.06 −0.05 — correct.
- Jiao+23 2.06 +0.24 −0.13 — correct.
- Koposov+23 M(<50) = 3.77 +0.26 −0.19 — UNVERIFIED here (Q4's paper).
- Vasiliev+21 M_vir = 9.0 ± 1.3 — UNVERIFIED here (Q4).
- Posti+19 M_vir = 13 ± 3 — UNVERIFIED here (Q3a).
- Eadie+19 M200 = 7.0 +1.1 −0.8 (50% interval) — UNVERIFIED here (Q3a). This disagrees with Wang+2020's 0.77 +0.25 −0.16, so Q3a should settle it.
- Cautun+20 10.8 +2.0 −1.4, labelled "Satellites" — the value is correct, but the method is a rotation-curve fit with a satellite prior.
- Hayati+25 16 +7 −4 — correct.
- Benisty+24 M_LG = 47 ± 6 (Milky Way + M31) — UNVERIFIED.

The review's rotation-curve table (§7.7) also lists "Sylos L.&C.-D.+26" and "Feng+26"; both are UNVERIFIED.

Its statements on the spread:
- Abstract: Jiao's ~2×10¹¹ is "three to five times below pre-Gaia estimates".
- §1.2: the virial mass was known "only to within a factor of several — (0.5–3)×10¹² M☉ (Bland-Hawthorn 2016)". **BH&G 2016 does not state that range** (its Table 8 spans 0.55–2.62). The wording traces to Sylos Labini et al. 2023 §1: "(0.5−3)×10¹² (see, e.g., Bland-Hawthorn et al. 2016 and references therein)".
- §15: "stream, globular-cluster, and satellite analyses favour roughly (0.7–1.6)×10¹²".

### 5C. Verdict on "Estimates of the Milky Way's total mass span a factor of five"
- **Correct as a description of the classic compilations, if "span" means the ratio of highest to lowest central value.** Central M200 values run 0.56–2.65 ×10¹² in Wang+2020 (×4.7; extremes are the Gibbons+14 Sgr-stream model and the Sohn+13 Leo I timing argument). BH&G 2016 Table 8 runs 0.55–2.62 (×4.8).
- **Not how the reviews phrase it.** They say "a factor of two", meaning ×/÷2 around ~10¹² M☉:
  - Wang+2020 abstract and §10, [0.5, 2.0]×10¹², which is itself a ×4 span; Shen+2022 abstract; Wu+2025 §1.
  - Hunt & Vasiliev 2025 (New Astron. Rev. 100, 101721) say "converging around 10¹² M☉ with a conservative uncertainty of 20–30%".
- **An understatement if the Gaia DR3 rotation-curve extrapolations count.** Ou+24 Einasto is 0.181 ×10¹² (DM-only) and Jiao+23 is 0.206 ×10¹². Against 2.65 ×10¹² that is about ×13–15.
- **An overstatement for recent outer-halo tracers.** Gaia-era escape-speed, globular-cluster, satellite, stream and halo-star estimates run from about 0.53 (Bird+22, DM-only) or 0.64 (Roche+24) up to about 1.6–1.7 ×10¹² (Hayati+25 M_vir 1.58; Ibata+24 with free slope 1.70, at its prior edge). That is about ×3. The 2026 DESI DR2 joint value is 1.19 +0.14 −0.12 ×10¹².
- **Mass definitions differ** and must be matched before comparing values: M200c; M_vir (BH&G: M200 is 16% below M_vir); 200 × mean density (Sylos Labini); DM-only versus total (Ou, Bird, Zhou, Eilers and Karukes v2 are DM-only); Jiao's "dynamical mass"; pre- versus post-LMC (Deason+21, +0.15 ×10¹²). These alone shift values by roughly 15–25%.
- **Suggested wording:** "Published total-mass (M200) estimates span ~0.5–2.7×10¹² M☉ (about ×5) in pre-DR3 compilations (Wang et al. 2020; Bland-Hawthorn & Gerhard 2016), usually summarised as 'uncertain by a factor of two' around 10¹² M☉. The 2023 Gaia DR3 rotation-curve extrapolations reach ~2×10¹¹ M☉, widening the span to over an order of magnitude, while recent outer-halo tracer estimates cluster at ~(0.6–1.6)×10¹² M☉."

### URLs fetched (all checked 2026-12-10)
- **arXiv e-prints**, `https://arxiv.org/e-print/<id>`, all HTTP 200. Size in bytes:

  | arXiv ID | Bytes |
  |---|---|
  | 1912.02599 | 3,271,412 |
  | 2608.10189 | 443,793 |
  | 1602.07702 | 6,539,786 |
  | 1911.04557 | 730,281 |
  | 2010.13801 | 409,955 |
  | 2002.09497 | 381,860 |
  | 2111.09327 | 8,213,245 |
  | 2207.08839 | 592,254 |
  | 2309.00048 | 1,907,543 |
  | 2303.12838 | 2,860,919 |
  | 2212.10393 | 13,144,210 |
  | 2302.01379 | 69,135 |
  | 1901.02016 | 150,693 |
  | 2311.17202 | 21,749,950 |
  | 2509.25362 | 2,901,587 |
  | 2402.00108 | 3,824,442 |
  | 2510.18227 | 5,511,726 (PDF) |
  | 2508.19351 | 3,834,887 |
  | 2611.05518 | 4,086,236 |
  | 2501.04075 | 3,356,394 |
  | 2006.16283 | 446,526 |
  | 2102.02211 | 4,559,812 |
  | 2206.00417 | 1,300,198 |

- **arXiv abstract pages**, all 200: `https://arxiv.org/abs/1912.02599` (45,391 B), `https://arxiv.org/abs/2608.10189` (43,074 B), `https://arxiv.org/abs/1912.04296v1`, `https://arxiv.org/abs/2010.13801v1`.
- **arXiv API** `https://export.arxiv.org/api/query?id_list=…`: the first call returned 429 (rate-limited); later calls returned 200. These gave the abstracts for 1810.09466, 2410.14307, 2407.12482 and 2503.12612, plus journal-refs.
- **Crossref** `https://api.crossref.org/works/<doi>` and `/works?query.bibliographic=…`: 200.
- **Files** are in `/tmp/claude-1000/s/556331425500/scratchpad/k5-tracers/q5/` (~4.5 MB, TeX and metadata only, tarballs deleted). The main ones:
  - `/tmp/claude-1000/s/556331425500/scratchpad/k5-tracers/q5/wang2020_appendix_mass_table.csv` — the full table
  - `/tmp/claude-1000/s/556331425500/scratchpad/k5-tracers/q5/wang_table.md` — the markdown above

  The folder is session scratch, so copy anything you want to keep.

The /tmp volume intermittently hit its disk quota, caused by other sessions' folders (about 7 GB), not this one. A few commands had to be re-run; no data were lost.
agentId: a555a6d5ab88fdc0d (use SendMessage with to: 'a555a6d5ab88fdc0d', summary: '<5-10 word recap>' to continue this agent)
<usage>subagent_tokens: 128909
tool_uses: 155
duration_ms: 1648811</usage>