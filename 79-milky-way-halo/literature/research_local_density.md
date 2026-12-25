# K5 literature check: the local dark-matter density from vertical stellar motions

Prepared 2026-12-10 for project 79 (atlas K5, "Weigh the Milky Way's dark halo").

**How this was checked.** Every number below was copied from the authors' own TeX source on arXiv
(the latest arXiv version on 2026-12-10; the version is named where it matters), or from the primary
web page named (NIST CODATA, the IAU 2015 B3 resolution source, PyPI, the gaiaunlimited documentation).
Table and equation names are the labels in the TeX source or the numbers as printed. Numbers I worked
out myself are marked **[my arithmetic]**. Anything I could not confirm in a primary source is marked
**UNVERIFIED**. When I convert units myself I use 1 M☉ pc⁻³ = 37.97 GeV cm⁻³ (see Q5) and mark the
result **[conv]**.

Notation: ρ_DM is the local dark-matter density. Σ(z) = ∫₋z^{+z} ρ dz′ is the two-sided column
(z = 1.1 kpc unless stated). Σ_b is the baryons (stars, remnants and gas). RC means rotation curve.
"Tilt" is the term (1/Rν) ∂(R ν σ_Rz)/∂R. N and S are the Galactic north and south.

---

## 0. Short answers

* **Units.** 1 M☉ pc⁻³ = **37.965 GeV cm⁻³** [my arithmetic, from IAU nominal GM☉, CODATA G and the
  exact eV]. So "≈37.97" is right. 0.01 M☉ pc⁻³ = 0.380 GeV cm⁻³, and 0.4 GeV cm⁻³ = 0.0105 M☉ pc⁻³.
  de Salas & Widmark convert with 37.5, which is 1.2 % low.
* **de Salas & Widmark (2021).** Local analyses give 0.4–0.6 GeV cm⁻³ (0.011–0.016 M☉ pc⁻³).
  Global analyses give 0.3–0.5 GeV cm⁻³ (0.008–0.013 M☉ pc⁻³). "All values … compatible with ≳ 0.3,
  and most of them with ≲ 0.6 GeV/cm³."
* **Baryons.** McKee+15 is the current standard census: Σ_b = 47.1 ± 3.4 M☉ pc⁻² in total and
  **43.8 ± 3.4 within 1.1 kpc**, with ρ_b(0) = 0.084 ± 0.012 M☉ pc⁻³. The 12-component isothermal
  table used by Schutz+18, Buch+19, Widmark 2019 and Widmark+21 lists molecular gas at
  0.0104 M☉ pc⁻³. That is **twice McKee's value** (0.0052), because McKee's n̄_H counts H nuclei
  (Q2b; my finding, with the arithmetic shown).
* **Measurements since 2012** run from about 0.005 to 0.02 M☉ pc⁻³. Gaia DR3-era results:
  * Söding+25 (vertical Jeans, 200 000 K dwarfs): 0.0117 ± 0.0035, but 0.0053 ± 0.0028 with a
    different prior on the tilt term.
  * Bienaymé+24 (red clump to 3.5 kpc): 0.0128 ± 0.0008.
  * Horta+24: 0.011 ± 0.002.
  * Guo+24 (phase-snail intersections): 0.0150 ± 0.0031.
  * Lim+25 (normalizing flows, spherical average): 0.0123 ± 0.0013.
  * Kalda & Green 2025: 0.007 ± 0.011.
  * Guo+26 (phase-snail shapes): 0.0076 (+0.0019 −0.0021).
* **Rotation-curve term.** The vertical-only density must be corrected by
  Δρ = (B² − A²)/(2πG) = (v_c/2πGR) dv_c/dR. That is −0.0011 to −0.0034 M☉ pc⁻³ depending on which
  Oort constants or slope is used (Eilers+19 slope: −0.0018). This is 10–30 % of ρ_DM, and equals
  ΔΣ(1.1 kpc) ≈ −2.5 to −7.5 M☉ pc⁻².
* **Selection function.** `pip install gaiaunlimited` (version 0.3.4 on PyPI, 2026-11-17) provides
  `DR3RVSSelectionFunction`. It is **not** installed in the shared `.venv` (checked; I installed nothing).
* **K5 spec.** Essentially right, but:
  1. "0.3–0.6" merges the review's local (0.4–0.6) and global (0.3–0.5) ranges.
  2. Within ~1 kpc of the plane, the result is set mainly by Σ_b, the tilt term and the RC term.
  3. The McMillan17 baryons used in `potential.py` give Σ_b(|z|<1.1 kpc) ≈ 55 M☉ pc⁻²
     [my arithmetic], about 11 above McKee. Subtracting them lowers ρ_DM by ≈ 0.005 M☉ pc⁻³
     (≈ 0.19 GeV cm⁻³).

---

## Q1. de Salas & Widmark (2021) review

**Reference.** P. F. de Salas & A. Widmark, "Dark matter local density determination: recent
observations and future prospects", *Rep. Prog. Phys.* 84, 104901 (2021),
doi:10.1088/1361-6633/ac24e7, arXiv:2012.11477.

* arXiv has only v1 (21 Dec 2020); I read the v1 TeX.
* The IOP abstract is identical to v1.
* The published version was revised (the IOP page says "revised 11 August 2021") and is behind a
  paywall. Whether the published tables differ from v1 is **UNVERIFIED**.

### 1.1 Ranges and conversion factor

* **Abstract:** "The result of most local analyses coincide within a range of
  ρ ≃ 0.4–0.6 GeV/cm³ = 0.011–0.016 M☉/pc³, while a slightly lower range of
  ρ ≃ 0.3–0.5 GeV/cm³ = 0.008–0.013 M☉/pc³ is preferred by most global studies."
* **Summary section** (sec:rhoDM:summary): "all values shown in the figure are compatible with
  ρ ≳ 0.3 GeV/cm³, and most of them with ρ ≲ 0.6 GeV/cm³". Among the local analyses, the
  exceptions to 0.4–0.6 are Hagen+18 and the Galactic-south analysis of Salomon+20.
* **Conversion factor** (Sect. 1): "a conversion factor of 1 M☉/pc³ = 37.5 GeV/cm³ is applied". This
  is 1.2 % below the correct 37.97 (Q5). Every GeV value in their tables that was converted from
  M☉ pc⁻³ is therefore about 1.2 % low.

### 1.2 Table 1 (Tab:rhoDM-values-local), local and very local analyses

Values are copied from v1. ρ_DM is in GeV cm⁻³; errors are 1σ.

**Local analyses**

| Label | z range | Tracers (data) | ρ_DM [GeV cm⁻³] |
|---|---|---|---|
| McKee+15 | — | — | 0.49 ± 0.13 |
| Xia+16 | 0.2 < z < 1.5 kpc | 1427 G & K stars (LAMOST DR2) | 0.60 (+0.18 −0.21) |
| Sivertsson+18 | \|z\| ~ 0.5–1.2 (α-young, y); 0.6–2.3 (α-old, o) | SDSS/SEGUE G dwarfs | 0.46 (+0.07 −0.09) (y, tilt) |
| | | | 0.48 (+0.05 −0.06) (y, no tilt) |
| | | | 0.73 (+0.06 −0.05) (o, tilt) |
| | | | 0.46 (+0.02 −0.02) (o, no tilt) |
| | | | 0.40 (+0.03 −0.03) (y+o, tilt) |
| Hagen+18 | \|z\| ~ 0.6–1.5 | red clump (TGAS × RAVE DR5) | 0.68 ± 0.08 |
| Guo+20 | 0 < \|z\| < 1.3 | ~90 000 G & K stars (LAMOST DR5 × Gaia DR2) | 0.50 (+0.09 −0.08) (N+S, P(Σ*)) |
| | | | 0.27 (+0.22 −0.16) (N+S, P(ρ*,0)) |
| | | | 0.65 (+0.08 −0.08) (N, P(Σ*)) |
| | | | 0.19 (+0.15 −0.12) (S, P(Σ*)) |
| Salomon+20 | 0.6 < \|z\| < 3.5 | 43 589 red clump stars (Gaia DR2) | 0.51 ± 0.09 (N); 0.37 ± 0.09 (S) |

Footnotes in the table: Sivertsson+18 prefer the α-young result with tilt; Guo+20 prefer
N+S with the P(Σ*) prior.

**Very local analyses** (|z| < 0.2 kpc, heliocentric cylindrical radius ΔR′ < 0.15 kpc)

| Label | Data | ρ_DM [GeV cm⁻³] |
|---|---|---|
| Schutz+18 | TGAS: 1599 A, 16 302 F, 14 252 G stars | A 1.43 (+0.45 −0.56); F 0.71 (+0.45 −0.41); G 0.15 (+0.38 −0.15) |
| Buch+19 | Gaia DR2: 4445 A, 37 707 F, 43 332 G stars | A 0.61 ± 0.38; F 1.48 ± 0.30; G 0.42 (+0.38 −0.34) |

The review also discusses Widmark 2019 and Widmark, de Salas & Monari (arXiv:2011.02490) but quotes
no ρ_DM for them. Both find a mass excess near the mid-plane, which they attribute to
disequilibrium (a breathing mode).

### 1.3 Table 2 (Tab:rhoDM-values-rot-curve), rotation-curve fits

| Label | R range [kpc] | ρ_DM [GeV cm⁻³] | R☉ [kpc] |
|---|---|---|---|
| Pato+15 | 2.5–25 | 0.42 ± 0.03 (2σ); a wider 2σ range ≈ 0.39–0.52 is given in a footnote | 8.0 |
| Benito+19 | 2.5–22 | 0.3–0.8 (2σ) | 7.5–8.5 |
| Benito+20 | 2.5–22 | 0.4–0.8 (2σ) | 8.178 |
| Karukes+19 | 2.5–100 | 0.43 ± 0.02 (statistical; plus ±0.01 systematic) | 8.34 |
| Huang+16 | 4.6–100 | 0.32 ± 0.02 | 8.34 |
| Lin+19 | 4.6–100 (same data as Huang+16) | 0.51 ± 0.09 | 8.0 |
| deSalas+19 | 5–25 (Eilers+19 v_c) | 0.30 ± 0.03 (baryon model B1); 0.38 ± 0.04 (B2) | 8.122 ± 0.031 |
| Sofue_20 | 1–100 | 0.36 ± 0.02 (NFW best fit; wider range 0.28–0.42) | 8.0 |

### 1.4 Table 3 (Tab:rhoDM-values-global), other global methods

| Label | Cuts / inputs | ρ_DM [GeV cm⁻³] | R☉ [kpc] |
|---|---|---|---|
| Bienaymé+14 | ΔR′ < 0.5, 0.2 < −z < 2 (RAVE × 2MASS × UCAC); DF fit | 0.542 ± 0.042 | 8.5 |
| Piffl+14/15 | \|R−R☉\| < 1, \|z\| < 1.5; DF fit | 0.50–0.62 | 8.3 |
| Binney+15 | DF fit | 0.50 | 8.3 |
| Cole+17 | DF fit | 0.456–0.527 | 8.3 |
| Nitschai+20 | 3.6 < R < 12, \|z\| < 2.5; ~2 million giants; JAM | 0.437 ± 0.076 | 8.2 |
| McMillan_17 | 4 ≲ R ≲ 20; masers, terminal velocities, Sgr A*, K_z(1.1 kpc) | 0.40 ± 0.04 (**but see note**) | 8.20 ± 0.09 |
| Cautun+20 | 5 < R < 25 | 0.33 ± 0.02 | 8.12 ± 0.03 |
| Wegg+19 | 15 651 RR Lyrae (halo stars) | 0.35 ± 0.08 | 8.2 |
| Hattori+20 | 16 197 RR Lyrae | 0.342 ± 0.007 | 8.178 |

**Note on McMillan_17.** McMillan (2017, MNRAS 465, 76; arXiv:1608.00971), Table tab:mainresults,
gives ρ_h,☉ = 0.0101 ± 0.0010 M☉ pc⁻³ and writes it "as (0.38 ± 0.04) GeV/cm³". The review's 0.40
does not match the paper. Even with the review's own factor, 0.0101 × 37.5 = 0.379.

### 1.5 Systematics listed by the review

From Sect. 2 (methods) and Sect. 5 (systematics and future prospects):

1. **Local versus global estimates disagree** (local values are higher). A possible meaning is an
   oblate halo.
2. **The baryon model is fixed or assumed.** The standard 12-component isothermal model is used. The
   stellar vertical velocity distributions are not Gaussian. Gas densities depend on the CO-to-H₂
   factor and on HI optical-depth corrections, and the gas density in the Local Bubble is low.
3. **Choice of R☉ and other solar parameters.**
4. **Choice of tracer population.** Different populations give discrepant answers: Sivertsson+18
   α-young versus α-old, and thin versus thick disc.
5. **Tilt term mis-modelled or neglected.** The review quotes Read (2014): about 10 % for |z| ≲ 1 kpc.
6. **RC term neglected.** Usually a flat curve is assumed.
7. **Priors.** In Guo+20, the Σ* prior versus the ρ*,0 prior changes the answer, and a flat prior
   allows values down to 0.04 GeV cm⁻³ at 1σ.
8. **Spatial volume and N–S asymmetry.** Salomon+20 find the north more perturbed; Bienaymé+14's
   south gives a larger value.
9. **Disequilibrium.**
   * Breathing modes (Banik+17: ~25 % error).
   * Vertical number-count asymmetry and waves (Widrow+12, Yanny & Gardner 13, Bennett & Bovy 19).
   * The Gaia phase spiral (Antoja+18).
   * Perturbations from the bar, spiral arms, Sgr and the LMC.
   * The very local breathing-mode / mass-excess result of Widmark+20.
10. **Broken axisymmetry and broken mirror symmetry** (the "Ideal Galaxy" assumptions:
    steady state, axisymmetric, mirror-symmetric).
11. **Rotation-curve estimates depend on the baryon model** (for example deSalas+19 B1 versus B2).
12. **Unconventional DM** distributions (dark disc, streams such as S1).

The future methods discussed are direct acceleration measurements, stellar streams and phase-spiral
modelling (Widmark+21).

---

## Q2. The baryon budget

### 2a. McKee, Parravano & Hollenbach (2015)

**Reference.** ApJ 814, 13 (doi:10.1088/0004-637X/814/1/13), arXiv:1509.05334 v1.

**Abstract numbers (Σ in M☉ pc⁻²):**
* M dwarfs 17.3 ± 2.3
* visible stars 27.0 ± 2.7
* white dwarfs 4.9 ± 0.6
* brown dwarfs ~1.2
* stars and remnants 33.4 ± 3
* gas 13.7 ± 1.6
* Σ_b = 47.1 ± 3.4 in total, and 43.8 within 1.1 kpc
* **ρ_DM = 0.013 ± 0.003 M☉ pc⁻³ = 0.49 ± 0.13 GeV cm⁻³** (eq. rhodm2)
* total mid-plane density ρ_0 = 0.097 ± 0.013 M☉ pc⁻³

**Table 2 (tab:local), local stellar surface densities, excluding halo stars with z > 3 kpc.**
Σ*(F06) is Flynn+06's value. The other columns are McKee's: ρ*0 is the mid-plane density, and
h = Σ*/(2ρ*0) is the effective scale height.

| Component | Σ*(F06) [M☉ pc⁻²] | ρ*0 [M☉ pc⁻³] | h [pc] | Σ* [M☉ pc⁻²] | Σ*,1.1 [M☉ pc⁻²] |
|---|---|---|---|---|---|
| M_V < 3 | 1.5 | 0.0018 | 140 | 0.5 | 0.5 |
| 3 < M_V < 4 | 1.1 | 0.0018 | 236 | 0.8 | 0.8 |
| 4 < M_V < 5 | 2.2 | 0.0029 | 384 | 2.2 | 2.1 |
| 5 < M_V < 8 | 7.2 | 0.0072 | 400 | 5.8 | 5.4 |
| 8 < M_V (M dwarfs) | 13.8 | 0.0216 | 400 | 17.3 | 16.2 |
| Giants | 0.5 | 0.0006 | 344 | 0.4 | 0.4 |
| Halo (z < 3 kpc)ᶜ | 0.4 | … | … | 0 | 0 |
| **Visible stars** | 26.7 | 0.036 | … | 27.0 | 25.4 |
| Brown dwarfs | 2.3 | 0.0015 | 400 | 1.2 | 1.1 |
| White dwarfs | 6.9ᵈ | 0.0056 | 430 | 4.9 | 4.5 |
| Neutron stars | … | 0.0001 | … | 0.2 | 0.1 |
| Black holes | … | 0.0001 | 400ᵉ | 0.1 | 0.1 |
| **Total** | 35.9 | 0.043 | … | **33.4 ± 3** | **31.2 ± 3** |

Table notes:
* (b) F06's 7 M☉ pc⁻² thick disc is redistributed over the categories.
* (c) Halo stars within ~3 kpc are included in the stellar and remnant entries.
* (d) Includes neutron stars and black holes.
* (e) The black-hole scale height is assumed equal to that of the M dwarfs.

**Table 3 (tab:ism), local interstellar medium.** Σ includes He and heavier elements at 40 % of the
H mass (factor 1.4).

| Component | n̄_H(z) [cm⁻³] | N_H [10²⁰ cm⁻²] | Σ_g [M☉ pc⁻²] | Σ_g,1.1 [M☉ pc⁻²] |
|---|---|---|---|---|
| H₂ | 0.15 exp−(z/105 pc)² | 0.9 ± 0.3 | 1.0 ± 0.3 | 1.0 ± 0.3 |
| HI: CNM | 0.80 exp−(z/127 pc)² | 5.54 | 6.21 | 6.21 |
| HI: WNM₁ | 0.13 exp−(z/318 pc)² | 2.24 | 2.51 | 2.51 |
| HI: WNM₂ | 0.077 exp−(z/403 pc) | 1.91 | 2.14 | 2.00 |
| Total HI | n_HI,0 = 1.01 | 9.7 ± 1.5 | 10.9 ± 1.6 | 10.7 ± 1.6 |
| HII | 0.0154 exp−(z/1590 pc) | 1.6 ± 0.1 | 1.8 ± 0.1 | 0.9 ± 0.1 |
| **Total** | — | 12.2 ± 1.5 | **13.7 ± 1.6** | **12.6 ± 1.6** |

* The HII entry includes 0.11 M☉ pc⁻² from the Gum Nebula.
* Optically thin CNM alternative: n_CNM,0 = 0.48 cm⁻³ and Σ = 3.70 M☉ pc⁻².
* Text: total mid-plane gas n̄_H0 = 1.17 cm⁻³, giving **ρ_g0 = 0.041 M☉ pc⁻³** (±10 %), with
  h_g ≈ 170 pc.
* Molecular gas (Sect. 3.1): the 0.15 is "mean midplane density **of H nuclei**". Dame+87's
  0.2 cm⁻³ is rescaled from X_CO = 2.7 to 2.0 × 10²⁰ cm⁻²/(K km s⁻¹). The uncertainty is dominated
  by the CO-to-H₂ factor (factor 1.3).
* Baryonic mid-plane density (eq. rhobo): **ρ_b0 = 0.084 ± 0.012 M☉ pc⁻³**. For comparison:
  F06 0.091 ± 0.009; Bienaymé+14 0.077 ± 0.007; Garbari+12 0.098 (+0.006 −0.014).

**Table 4 (tab:baryon), baryonic surface densities (M☉ pc⁻²).**

| Reference | Σ* | Σ*,1.1 | Σ_g | Σ_g,1.1 | Σ_b | Σ_b,1.1 |
|---|---|---|---|---|---|---|
| Flynn+06 | 35.9 | 32.0 | 13.2 | 12.5 | 49.1 | 44.5 |
| Read 2014 | 37.2 ± 1.2 | 34.7 ± 1.1 | 17.0 ± 4.4 | 16.3 ± 4.2 | 54.2 ± 4.9 | 51.0 ± 4.6 |
| **This work** | **33.4 ± 3** | **31.2 ± 3** | **13.7 ± 1.6** | **12.6 ± 1.6** | **47.1 ± 3.4** | **43.8 ± 3.4** |
| Kuijken & Gilmore 1989b | 35 ± 5 | — | 13 ± 3 | — | 48 ± 8 | — |
| Garbari+12 | — | 33.4 (+5.5 −5.2) | — | 12 (+1.9 −2.0) | — | 45.5 (+5.6 −5.9) |
| Bovy & Rix 2013 | 38 ± 4 | — | 13 | — | 51 ± 4 | — |
| Zhang+13 | — | 42 ± 5 | — | 13 | — | 55 ± 5 |
| Bienaymé+14 | — | — | — | — | 44.4 ± 4.1 | 43.3 ± 4.0 |

**Table 5 (tab:dm), McKee's re-derivation of ρ_DM** using ρ_DM = (Σ(z) − Σ_b(z))/(2z) (eq. rhodm1)
with their own Σ_b. They converted K_z to Σ using eq. sigkz **with a flat RC (α = 0)**.

| Reference | Σ_z [M☉ pc⁻²] | Σ_b,z (original) | ρ_DM (original) [M☉ pc⁻³] | ρ_DM (McKee) [M☉ pc⁻³] |
|---|---|---|---|---|
| Kuijken & Gilmore 1991 | Σ_1.1 = 73.5 ± 6 | 48 ± 8 | 0.010 | 0.0135 ± 0.0031 |
| Bovy & Rix 2013 | Σ_1.1 = 68 ± 4 | Σ_b = 51 ± 4 | 0.008 | 0.0110 ± 0.0024 |
| Zhang+13 | Σ_1.0 = 69 ± 6 | 55 ± 5 | 0.0065 | 0.0130 ± 0.0034 |
| Bienaymé+14 | Σ_1.0 = 70.5 ± 1 | 43 ± 4 | 0.0143 | 0.0137 ± 0.0017 |

* McKee use Σ_b,1.1 = 43.8 ± 3.4 and Σ_b,1.0 = 43.1 ± 3.3.
* The final ±0.003 is "the average of the uncertainties in Table 5".
* Small inconsistency: 0.003 × 37.97 = 0.11 GeV cm⁻³, not the 0.13 printed [my arithmetic].
* McKee also give corrected values for Bovy & Rix 2013 (0.0093 ± 0.0026) and Bovy & Tremaine 2012
  (0.010 ± 0.004).

**Table 6 (tab:oort), the Oort limit ρ_0 (total mid-plane density, M☉ pc⁻³):**

| Reference | ρ_0 |
|---|---|
| Oort 1960 | 0.15 ± 10 % |
| Kuijken & Gilmore 1989c | 0.11–0.29 |
| Holmberg & Flynn 2000 | 0.102 ± 0.010 |
| Garbari+12 | 0.120 (+0.016 −0.019) |
| Bienaymé+14 | 0.091 ± 0.006 |
| McKee+15 | 0.097 ± 0.013 |

### 2b. The Bahcall-type isothermal component tables

In all of these, each component j is isothermal, ρ_j(z) = ρ_j(0) exp[−Φ(z)/σ_j²], and Φ is solved
self-consistently.

**Holmberg & Flynn (2000), Table 1** (MNRAS 313, 209; astro-ph/9812404 v2).

| i | Component | ρ_i(0) [M☉ pc⁻³] | σ_i [km s⁻¹] | Σ_i [M☉ pc⁻²] | Note |
|---|---|---|---|---|---|
| 1 | H₂ | 0.021 | 4.0 | 3.0 | C |
| 2 | HI(1) | 0.016 | 7.0 | 4.0 | C |
| 3 | HI(2) | 0.012 | 9.0 | 4.0 | C |
| 4 | warm gas | 0.001 | 40.0 | 2.0 | C |
| 5 | giants | 0.0006 | 17.0 | 0.4 | H |
| 6 | M_V < 2.5 | 0.0031 | 7.5 | 0.9 | H |
| 7 | 2.5 < M_V < 3.0 | 0.0015 | 10.5 | 0.6 | H |
| 8 | 3.0 < M_V < 4.0 | 0.0020 | 14.0 | 1.1 | H |
| 9 | 4.0 < M_V < 5.0 | 0.0024 | 19.5 | 2.0 | H |
| 10 | 5.0 < M_V < 8.0 | 0.0074 | 20.0 | 6.5 | H |
| 11 | M_V > 8.0 | 0.014 | 20.0 | 12.3 | X |
| 12 | white dwarfs | 0.005 | 20.0 | 4.4 | L |
| 13 | brown dwarfs | 0.008 | 20.0 | 6.2 | L |
| 14 | stellar halo | 0.0001 | 100.0 | 0.6 | L |

* Notes: C = constrained by column density; H = local density from Hipparcos; L = local density from
  star counts; X = column density from HST star counts.
* The column sums to 0.0941 M☉ pc⁻³ [my arithmetic].
* Text: dynamical ρ_0 = 0.102 ± 0.006 M☉ pc⁻³ (95 % limits ±0.010; the abstract quotes ±0.010),
  against 0.095 in visible disc matter.
* Their figure models use 0.103 in total, of which 0.093 is disc and 0.01 dark halo.

**Flynn+ (2006), Table 2** (MNRAS 372, 1149; astro-ph/0608193 v1).

| Component | ρ(0) [M☉ pc⁻³] | σ_W [km s⁻¹] | Σ [M☉ pc⁻²] |
|---|---|---|---|
| H₂ | 0.021 | 4.0 | 3.0 |
| HI(1) | 0.016 | 7.0 | 4.1 |
| HI(2) | 0.012 | 9.0 | 4.1 |
| warm gas | 0.0009 | 40.0 | 2.0 |
| giants | 0.0006 | 20.0 | 0.4 |
| M_V < 2.5 | 0.0031 | 7.5 | 0.9 |
| 2.5–3.0 | 0.0015 | 10.5 | 0.6 |
| 3.0–4.0 | 0.0020 | 14.0 | 1.1 |
| 4.0–5.0 | 0.0022 | 18.0 | 1.7 |
| 5.0–8.0 | 0.007 | 18.5 | 5.7 |
| M_V > 8 | 0.0135 | 18.5 | 10.9 |
| white dwarfs | 0.006 | 20.0 | 5.4 |
| brown dwarfs | 0.002 | 20.0 | 1.8 |
| thick disc | 0.0035 | 37.0 | 7.0 |
| stellar halo | 0.0001 | 100.0 | 0.6 |

* F06 text: Σ* = 35.5 and Σ_gas = 13.2 M☉ pc⁻².
* The ρ column sums to **0.0914** [my arithmetic]. This is the ρ_b = 0.0914 ± 0.009 used by
  Read 2014.
* McKee's Table 2 lists the F06 stellar total as 35.9.

**Kramer & Randall (2016b), "Updated kinematic constraints on a dark disk"** (ApJ 824, 116;
arXiv:1604.01407), Table 2 (tab:bahc2006). This is the F06 table plus a column of revised mid-plane
densities ρ_i(0)_new (M☉ pc⁻³):

* H₂ 0.014\*, HI(1) 0.015\*, HI(2) 0.005\*, warm gas 0.0011\*
* giants 0.0006\*
* M_V < 2.5: 0.0018; 2.5–3.0: 0\*; 3.0–4.0: 0.0018\*; 4.0–5.0: 0.0029; 5.0–8.0: 0.0072;
  M_V > 8: 0.0216
* WD 0.0056, BD 0.0015, thick disc 0.0035, halo 0.0001

\* marks components whose σ was also revised. The header has a typo ("km s⁻²").

The revised gas dispersions come from Kramer & Randall (2016a), "Interstellar gas and a dark disk"
(ApJ 829, 126; arXiv:1603.03058), Table tab:disp. All values are in km s⁻¹.

| Gas | σ | σ_T | σ_B | σ_cr | σ_eff (thermal) | σ_eff (equipartition) |
|---|---|---|---|---|---|---|
| H₂ | 3.7 | 0.2 | 0.3 | 0.3 | 3.7 | 6.4 |
| CNM | 6.8 | 0.8 | 1.2 | 1.3 | 7.1 | 11.8 |
| WNM | 13.1 | 6.7 | 10.3 | 10.9 | 21 | 23.7 |
| HII | 22 | 11.8 | 18.1 | 19 | 36.2 | 39.9 |

Their mid-plane n(0) comparison (cm⁻³), in the order HF06 / K&R / McKee:

| Gas | HF06 | K&R | McKee |
|---|---|---|---|
| H₂ | 0.30 | 0.19 | 0.15 |
| CNM | 0.46 | 0.56 | 0.69 |
| WNM | 0.34 | 0.15 | 0.21 |
| HII | 0.03 | 0.03 | 0.0154 |

**Schutz+ (2018), Table I** (PRL 121, 081101; arXiv:1711.03103 v2). This is identical to
**Buch, Leung & Fan (2019), Table 1** (JCAP 04 (2019) 026; arXiv:1808.05603). The same model is used
by Widmark (2019), Widmark+21 (paper II) and Widmark & Naik (2024).

| Component | ρ(0) [M☉ pc⁻³] | σ [km s⁻¹] |
|---|---|---|
| Molecular gas (H₂) | 0.0104 ± 0.00312 | 3.7 ± 0.2 |
| Cold atomic gas (HI(1)) | 0.0277 ± 0.00554 | 7.1 ± 0.5 |
| Warm atomic gas (HI(2)) | 0.0073 ± 0.0007 | 22.1 ± 2.4 |
| Hot ionized gas (HII) | 0.0005 ± 0.00003 | 39.0 ± 4.0 |
| Giant stars | 0.0006 ± 0.00006 | 15.5 ± 1.6 |
| M_V < 3 | 0.0018 ± 0.00018 | 7.5 ± 2.0 |
| 3 < M_V < 4 | 0.0018 ± 0.00018 | 12.0 ± 2.4 |
| 4 < M_V < 5 | 0.0029 ± 0.00029 | 18.0 ± 1.8 |
| 5 < M_V < 8 | 0.0072 ± 0.00072 | 18.5 ± 1.9 |
| M dwarfs | 0.0216 ± 0.0028 | 18.5 ± 4.0 |
| White dwarfs | 0.0056 ± 0.001 | 20.0 ± 5.0 |
| Brown dwarfs | 0.0015 ± 0.0005 | 20.0 ± 5.0 |
| **Total** | **0.0889 ± 0.0071** | |

* Schutz's text: the densities come "primarily [from] McKee", with "a correction factor of 1.4" for
  heavy elements. Velocity dispersions come from Kramer & Randall and Flynn/Read.
* Schutz's alternative gas set (tab:KR), K&R versus McKee: H₂ 0.014 ± 0.005 vs 0.01 ± 0.003;
  HI(1) 0.015 ± 0.003 vs 0.028 ± 0.006; HI(2) 0.005 ± 0.001 vs 0.007 ± 0.001;
  HII 0.0011 ± 0.0003 vs 0.0005 ± 0.00002.

**Other recent variants**

* **Söding, Bartel & Mertsch (2025)** (MNRAS, doi:10.1093/mnras/staf1391) **went back to the F06
  table**, following Garbari+12. They assign 50 % uncertainties to the gas densities and 20 % to the
  stars. Their σ errors: ±1.0 km s⁻¹ for each gas component; ±2.0 for giants and main-sequence bins;
  ±5.0 for white dwarfs, brown dwarfs and the thick disc; ±10.0 for the halo. They add McKee's
  Σ_g,1.1 = 12.6 ± 1.6 and Σ*,1.1 = 31.2 ± 3.0 as two extra likelihood terms.
* **Lim, Putney, Buckley & Shih (2025)** (JCAP 01 (2025) 021), Appendix A, use McKee's 15
  components directly, as Σ_0,i and h_z,i (Gaussian for H₂, CNM and WNM₁; exponential for the
  rest). This gives H₂ ρ0 = **0.00537 ± 0.00161**, CNM 0.02759, WNM₁ 0.00445, WNM₂ 0.00266,
  HII 0.00057. Gas totals 0.0406 ± 0.0058, stars 0.0373 ± 0.0030, compact objects 0.0061 ± 0.0009,
  and the total is **0.084 ± 0.0066 M☉ pc⁻³** with Σ = 47.06 ± 2.87.
* **Bienaymé+24** (A&A 689, A280) replace the census with the Besançon model fitted to Gaia DR3
  (Robin+22): Σ* = 33.1 and Σ_ISM = 11 (±2), so Σ_bar = 44.1 ± 2 M☉ pc⁻². Mid-plane densities:
  ρ*,0 = 0.0441, ρ_ISM,0 = 0.0275, ρ_bar,0 = 0.0716 M☉ pc⁻³.

#### Which version is most recent and most consistent? A discrepancy I found

* **Lineage.** HF2000 Table 1 → F06 Table 2 (adds a thick disc and revises the stars) →
  K&R 2016b Table 2 (McKee-like densities with revised gas σ) → Schutz+18 Table I. The last is the
  most recent and most widely reused version (Buch+19, Widmark 2019, Widmark+21, Widmark & Naik 2024).
  Its stellar mid-plane densities are exactly McKee's Table 2 ρ*0 values (stars and remnants sum to
  0.043, McKee's value). It omits neutron stars and black holes (0.0001 each).
* **The molecular gas is doubled.** McKee's H₂ entry is 0.15 cm⁻³ of **H nuclei** (Sect. 3.1 text;
  also N_H = 0.9 × 10²⁰ cm⁻² and Σ = 1.0 M☉ pc⁻², which agree only with that reading).
  * 1 m_H cm⁻³ = 0.024728 M☉ pc⁻³ [my arithmetic].
  * McKee's H₂ mass density is therefore 1.4 × 0.024728 × 0.15 = **0.0052 M☉ pc⁻³**.
    Check: √π × 105 pc × 0.0052 = 0.97 ≈ 1.0 M☉ pc⁻² ✓.
  * Schutz's 0.0104 is exactly 2 × 1.4 × 0.024728 × 0.15 = 0.01039, i.e. the 0.15 was treated as
    H₂ molecules.
  * The other gas rows match McKee with the factor 1.4: CNM 0.80 → 0.0277 ✓; WNM 0.21 → 0.0073 ✓;
    HII 0.0154 → 0.0005 ✓.
  * So the Schutz/Buch/Widmark total of 0.0889 is about 0.005 M☉ pc⁻³ too high relative to McKee.
    McKee's own sum is 0.084, and Lim+25 get 0.084 with H₂ = 0.00537.
  * This is my inference from the arithmetic; none of these papers discusses it.
* **Size of the effect** [my arithmetic]. In surface density it is about +1 M☉ pc⁻² (the H₂ layer is
  thin), which is negligible for 1.1 kpc analyses (Δρ_DM ≈ −0.0005). For the very local
  (|z| < 200 pc) analyses of Schutz and Buch, the mid-plane ρ_b matters directly, and 0.005 is
  comparable to ρ_DM itself.
* **F06's H₂** (0.021 M☉ pc⁻³, Σ = 3.0) is about three times McKee's Σ_H₂ = 1.0. F06-based models
  (Read 2014, Söding+25) therefore carry more cold gas.
* **Recommendation for K5.** Use McKee+15 Tables 2–3 directly, either as per-component profiles (as
  Lim+25 do) or as the Schutz table with H₂ set to 0.0052 ± 0.0016. For anything integrated to
  1.1 kpc, use Σ_b,1.1 = 43.8 ± 3.4.

**Bovy & Tremaine (2012) did not use a Flynn/Holmberg component table.** Their "VIS" model is
13 M☉ pc⁻² of ISM plus a Jurić+08 thin/thick disc and halo, normalised to Σ_disc(1.1 kpc) = 40 from
HF04. They obtain ρ_DM from the slope of Σ(Z) at 1.5–4 kpc.

---

## Q3. Measurements, 2012–2026

Column key:
* **Tilt:** "yes" means the tilt term is modelled.
* **RC:** how the rotation-curve term is treated. "flat" means neglected (flat RC assumed).
* GeV values are the paper's own unless marked [conv].
* Σ_1.1 means Σ(|z| < 1.1 kpc) in M☉ pc⁻².

### 3.1 Local vertical-dynamics measurements (Jeans, DF fits, phase spiral)

| Paper | Tracers, data, heights | Method; tilt; RC | ρ_DM [M☉ pc⁻³] | ρ_DM [GeV cm⁻³] | Σ_1.1 and notes |
|---|---|---|---|---|---|
| Holmberg & Flynn 2004 (MNRAS 352, 440) | K giants, Hipparcos + SGP cone | isothermal multi-component K_z fit; tilt and RC terms not modelled (as I read it; not re-checked: **UNVERIFIED**) | no explicit value; Read 2014 renormalises it to 0.0086 ± 0.0027 | Read: 0.324 ± 0.1 | K_z,1.1/(2πG) = 74 ± 6 (total); dynamical disc 56 ± 6; Σ(800 pc) = 65 ± 6 |
| Bovy & Tremaine 2012 (ApJ 756, 89) | 412 thick-disc stars at 1–4 kpc (Moni Bidin+12 data) | Jeans with the σ²_UW tilt term (eq. fz); flat V_c at all heights (gives a lower limit; ≤ 0.1 GeV cm⁻³ systematic); R0 = 8, V_c = 220 | 0.008 ± 0.003; h_R = 3.8 kpc → 0.007 ± 0.001; h_R = 2.0 → 0.0085 ± 0.0015 | 0.3 ± 0.1 | ρ_DM from the slope of Σ(Z) at 1.5–4 kpc |
| Zhang+13 (ApJ 772, 108) | ~9000 SEGUE K dwarfs, \|z\| ≲ 1–1.5 kpc | 1D Jeans; tilt and radial gradients neglected; flat | 0.0065 ± 0.0023; combined best 0.0075 ± 0.0021 | 0.25 ± 0.09; 0.28 ± 0.08 | Σ(\|z\|<1.0) = 67 ± 6; stars 42 ± 5 (+13 gas assumed) |
| Bovy & Rix 2013 (ApJ 779, 115) | 16 269 SEGUE G dwarfs in 43 mono-abundance populations, 4 < R < 9 | action-based DF (tilt implicit); K_Z(R) combined with RC; R0 = 8 | 0.008 ± 0.0025 | 0.30 ± 0.09 [conv] | Σ_1.1 = 68 ± 4; stars + remnants 38 ± 4; R_d = 2.15 ± 0.14 |
| Read 2014 (J. Phys. G 41, 063101) | review | — | renormalised compilation (§3.3) | "0.008 = 0.3" | Σ_b = 54.2 ± 4.9 (Σ_b,1.1 51.0 ± 4.6) |
| McKee+15 (ApJ 814, 13) | re-analysis of KG91, BR13, Zhang13, Bienaymé14 | flat (α = 0) in eq. sigkz | 0.013 ± 0.003 | 0.49 ± 0.13 | Σ_b,1.1 = 43.8 ± 3.4 |
| Xia+16 (MNRAS 458, 3839) | 1427 LAMOST DR2 G & K stars, b > 85°, 0.2–1.5 kpc (north only) | 1D Jeans; one exponential disc + razor-thin gas (13.2) + constant DM | 0.0159 (+0.0047 −0.0057) (flat RC); 0.0135 with non-flat RC (Oort term 0.0024); 0.0153 (+0.0048 −0.0057) with tilt | 0.60 (+0.18 −0.22) [conv] | Σ_tot(\|z\|<1.0) = 78.7 (+3.9 −4.7); Σ* = 40.5 (+7.1 −6.6) |
| Hagen & Helmi 2018 (A&A 615, A99) | red clump, TGAS × RAVE DR5, R 6–10, \|z\| ≤ 1.5 | Jeans; tilt yes (constant with R); RC flat | best ~0.018 ± 0.002 (Σ_b 44.8); reference disc parameters 0.007 ± 0.002 (Σ_b 51.9) | 0.68 ± 0.08 (review) | a 10 % change in the thin-disc scale height changes ρ_DM by 30 %; K_z(1.5 kpc) = −2454 ± 619 (thin), −2141 ± 774 (thick) (km/s)² kpc⁻¹ |
| Sivertsson+18 (MNRAS 478, 1677) | SEGUE G dwarfs; α-young \|z\| 0.5–1.2, α-old 0.6–2.3 | integrated Jeans (MultiNest); tilt yes/no; RC term (B²−A²)/(2πG) = 0.0002 (+0.0002 −0.0025), "quite small" and not applied | preferred (α-young, tilt) 0.012 (+0.001 −0.002) | 0.46 (+0.07 −0.09) | baryon Σ_∞ 46.85 ± 13 % (H₂ 0.95, HI 10.9, HII 1.8, stars 33.2) |
| Schutz+18 (PRL 121, 081101) | TGAS A/F/G, \|z\| < 200 pc, R < 150 pc | 1D DF fit; tilt neglected; RC: ρ_eff = ρ + (3.4 ± 0.6) × 10⁻³ (Bovy 2017 Oort constants), so the quoted ρ_DM reads as RC-corrected (not stated in words: **UNVERIFIED**) | A 0.038 (+0.012 −0.015); F 0.019 (+0.012 −0.011); G 0.004 (+0.010 −0.004) | A 1.43, F 0.71, G 0.15 (review) | main aim: thin dark-disc limits |
| Buch+19 (JCAP 04 (2019) 026) | Gaia DR2 A/F/G, same volume | as Schutz; same radial term | A 0.016 ± 0.010; F 0.039 ± 0.008; G 0.011 (+0.010 −0.009) | 0.608 ± 0.380; 1.482 ± 0.304; 0.418 (+0.380 −0.342) | uses "1 M☉/pc³ ≈ 38 GeV/cm³" |
| Widmark 2019 (A&A 623, A30) | Gaia DR2, 8 samples × ~25 000 stars, 100–200 pc | hierarchical DF fit | **no ρ_DM** (halo DM fixed at 0.01) | — | 5–9 M☉ pc⁻² surplus within \|Z\| < 60 pc; Z☉ = 4.76 ± 2.27 pc |
| Salomon+20 (A&A 643, A75) | 43 589 Gaia DR2 red clump stars, 0.6 < \|z\| < 3.5 | Jeans; tilt yes (spherically aligned); RC yes, C_R = (2/R)∫V_c ∂V_c/∂R dz with dV_c/dR = −2.18 ± 1.82, V_c = 240 ± 12, R☉ = 8.34 | N 0.0134 ± 0.0024; S 0.0098 ± 0.0023; DF fit 0.0108 ± 0.004 | N 0.5087 ± 0.0909; S 0.3736 ± 0.0871 | ρ_DM from the slope of Σ_dyn at 2 < \|z\| < 3.5; equilibrium values are upper limits if the disc is perturbed |
| Guo+20 (MNRAS 495, 4828) | 93 609 LAMOST DR5 × Gaia DR2 G/K dwarfs; \|R−R☉\| < 0.2, 0 < \|z\| < 1.3 | 1D Jeans; tilt ignored (factor ~0.03; tilt run given); RC flat (term 0–0.003, ignored) | P(Σ*) prior 0.0133 (+0.0024 −0.0022); P(ρ*,0) 0.0071 (+0.0059 −0.0043); flat prior 0.0049 (+0.0061 −0.0037); N 0.0172 ± 0.0022; S 0.0050 (+0.0039 −0.0031) | 0.50 (+0.09 −0.08) (review) | Σ_tot(\|z\|<1.0) = 74.7 ± 1.4; Σ* = 35.0 (+4.0 −4.4); with tilt N 0.0192 ± 0.0023, S 0.0056 |
| Widmark+21 II (A&A 653, A86) | Gaia EDR3 + legacy RVs; 11 samples, \|Z\| < 800 pc | phase-spiral shape (time-dependent); RC: Δρ ≈ −0.0016 ± 0.0006 included | 0.0085 ± 0.0039 | 0.32 ± 0.15 | Φ(400 pc) = 301.8 ± 6.0 km² s⁻² vs baryons + Δρ = 265.0 ± 16.0; baryons from Schutz+18 |
| Sivertsson+22 (MNRAS 511, 1977) | N-body mocks (GSE-like and Sgr-like) | tests of tilt, RC, axial tilt, 2nd Poisson and time terms | **no MW value** | — | omitting RC and tilt biases Σ(2 kpc) by up to ×1.5; with both included, unbiased at 95 % for a 20 % Σ_b error |
| **Gaia DR3 era** | | | | | |
| Guo+24 (ApJ 960, 133; arXiv:2310.10225) | Gaia DR3 RVS phase snail at R_g = 7.91 | snail-intersection potential + thin disc, razor gas (13.2), constant DM; Σ* prior 37.0 ± 5.3 | 0.0150 ± 0.0031 | 0.57 ± 0.12 [conv] | Σ* = 33.1 ± 5.2; Z_h = 0.612 ± 0.085 kpc; Σ_tot(1.1) = 63 as quoted by Bienaymé+24 (I did not find it in Guo's text) |
| Horta+24 (arXiv:2312.07664 v4; ApJ 962, 165 per Bienaymé+24's citation key) | APOGEE abundances + Gaia DR3 | Orbital Torus Imaging ([Mg/Fe] in z–v_z) | 0.011 ± 0.002 | 0.42 ± 0.08 [conv] | Σ☉(1.1) = 72 (+6 −9); ρ☉(0) = 0.081 (+0.015 −0.009); Σ_DM(1.1) = 24 ± 4 using Σ_bary = 47 ± 3 (**see §6**) |
| Bienaymé+24 (A&A 689, A280) | Gaia DR3 red clump toward the poles, 375 pc–3.5 kpc | 3D DF fit (velocity-ellipsoid tilt modelled); fitted halo flattening | 0.0128 ± 0.0008 (best fit 0.0146 before the Σ_bar step) | 0.486 ± 0.030 | q_φ,h = 0.843 ± 0.035; q_ρ,h = 0.781 ± 0.055; Σ_bar = 44.1 ± 2; ρ_tot,0 = 0.0844 |
| Söding+25 (MNRAS; arXiv:2506.02956) | 200 000 Gaia DR3 K dwarfs (M_G 6.0–7.4), R < 200 pc cylinder, \|z\| ≤ 1.8 kpc; 160 888 with RVs (Gaia + Survey-of-Surveys) | vertical Jeans with Gaussian processes; tilt yes (GP prior for R_T⁻¹); RC via Oort A = 14.79, B = −13.73 (Akhmetov+24) | **0.0117 ± 0.0035** (N 0.0149 ± 0.0045; S 0.0149 ± 0.0037); scalar tilt prior: 0.0053 ± 0.0028 | 0.44 ± 0.13; scalar: 0.20 ± 0.11 | Σ_b = 43.75 ± 3.04 (prior-dominated); F06 baryons + McKee Σ_1.1 likelihoods; z☉ = 14.5 pc, R☉ = 8.15 |
| Lim+25 (JCAP 01 (2025) 021) | Gaia DR3 6D stars within 4 kpc (5.8 million after completeness cut) | normalizing flows + collisionless Boltzmann eq.; no symmetry assumed; McKee baryons | at the Sun 0.0083 ± 0.0047; spherical average at r☉ (15 points) **0.0123 ± 0.0013** | 0.32 ± 0.18; 0.47 ± 0.05 | ρ☉,total = 0.0617 ± 0.0020; ρ_b = 0.0534 ± 0.0042 (kernel-smoothed) |
| Kalda & Green 2025 (ApJ 992, 84) | 5.6 million Gaia DR3 upper-main-sequence stars (M_G 1–4.5), 0.1–1 kpc | "Deep Potential" (normalizing flow; stationary in a rotating frame); own neural-network RVS selection function | 0.007 ± 0.011 | 0.27 ± 0.42 [conv] | ρ_tot = 0.086 ± 0.010; ρ_b = 0.079 ± 0.007; Ω_p = 28.2 ± 0.1 km s⁻¹ kpc⁻¹ |
| Putney+25 "ClearPotential" (arXiv:2512.09989 v2, preprint) | Gaia DR3 red clump within 4 kpc | neural potential from the collisionless Boltzmann eq.; MWPotential2014 baryons | at r☉ 0.0084 ± 0.0008 (point at the Sun −0.0171 ± 0.0143); NFW fit 0.0089 ± 0.0006; triaxial 0.0114 ± 0.0007 | 0.32 ± 0.03 | "tilted oblate halo" |
| Guo+26 (A&A 715, A463; arXiv:2611.13837) | Gaia DR3 phase snails, 8 ≤ R_g ≤ 11 kpc | snail shape curves, global potential model | snails only 0.0076 (+0.0019 −0.0021); snails + RC 0.0097 (+0.0002 −0.0009) | 0.29 (+0.07 −0.08) [conv]; 0.37 [conv] | M200 = 0.81 × 10¹²; their earlier local values were 0.013–0.015 |
| Widmark & Naik 2024 (A&A 686, A70) | Gaia DR3, four absolute-magnitude samples to 3 kpc | vertical Jeans maps of the thin-disc Σ | **no ρ_DM** | — | spiral-arm over-density ≈ 20 % in dynamical Σ, width ≈ 400 pc |
| Cheng+24 (MNRAS 527, 959) | APOGEE thin and thick disc (chemically split) + Gaia DR3 | Kuijken–Gilmore integral Jeans with tilt | thin and thick disc ρ_DM differ by about an order of magnitude; numbers are only in the figure legends (**UNVERIFIED**) | — | conclusion: simple analytic K_z methods may "no longer be defensible" |
| Das+26 (arXiv:2609.09011) | Gaia DR3 | symbolic-regression potential | **no ρ_DM quoted** | — | — |

### 3.2 Global and rotation-curve values requested

| Paper | Data | Method | ρ_DM [M☉ pc⁻³] | ρ_DM [GeV cm⁻³] | Notes |
|---|---|---|---|---|---|
| Eilers+19 (ApJ 871, 120) | ≳ 23 000 APOGEE/Gaia red giants, 5–25 kpc | Jeans RC + spherical NFW, baryons fixed | 0.0079 ± 0.0008 [conv] | **0.30 ± 0.03** | v_c(R☉) = 229.0 ± 0.2 km s⁻¹, slope −1.7 ± 0.1 (systematic 0.46) km s⁻¹ kpc⁻¹; R☉ = 8.122; M_vir = 7.25 ± 0.25 × 10¹¹; R_s = 14.8 ± 0.4 kpc; ρ0 = 1.06 ± 0.09 × 10⁷ M☉ kpc⁻³ (NFW gives 0.00805 = 0.306 [my arithmetic]) |
| Ou+24 (MNRAS 528, 693) | 120 309 APOGEE DR17 + Gaia DR3 stars, RC to ~30 kpc | Einasto (preferred) and gNFW fits; R☉ = 8.178 | 0.0118 [conv]; gNFW 0.0107 [conv] | **0.447 ± 0.004**; gNFW 0.405 ± 0.001 (statistical only) | Einasto M200 = 1.81 (+0.06 −0.05) × 10¹¹ |
| Nitschai+21 (ApJ 916, 112) | Gaia EDR3 + APOGEE, 5 ≤ R ≤ 19.5 | JAM (spherically aligned) | 0.00892 ± 0.00007 (stat) ± 0.00056 (syst) | 0.339 ± 0.022 | Σ(\|z\|≤1.1) = 55.5 ± 0.5 ± 1.7; ρ_tot = 0.0672; v_c = 234.7; slope −1.78; R☉ = 8.178; the abstract writes the unit as "GeV cm³" (typo) |
| McMillan 2017 (MNRAS 465, 76) | mass model | gNFW + baryon discs | 0.0101 ± 0.0010 | 0.38 ± 0.04 | K_z,1.1 = 74.8 ± 4.9 (2πG M☉ pc⁻²); v0 = 232.8 ± 3.0; R0 = 8.20 ± 0.09 |

Quoted secondhand in Bienaymé+24 (originals not read: **UNVERIFIED**):
* Binney & Vasiliev 2023: ρ_dm,0 = 0.0121, Σ_tot(1.1) = 61.2, K_z(1.1)/(2πG) = 64.1.
* Ibata+24 (streams): ρ_dm,0 = 0.0114 ± 0.0007 with q_ρ = 0.75 ± 0.03, using a
  K_1.1/(2πG) = 71 ± 6 constraint.

### 3.3 Read (2014) compilation, renormalised to Σ_b = 55 / ρ_b = 0.0914

Values in M☉ pc⁻³ (GeV cm⁻³ where Read gives it). [ ] marks the value in the original paper.

* **Local:**
  * KG91: 0.0072 ± 0.0027 (0.27 ± 0.102)
  * HF2000: 0.011 ± 0.01
  * HF04: 0.0086 ± 0.0027 (0.324 ± 0.1)
  * Moni Bidin+12: 0.00062 ± 0.001 [0 ± 0.001]
  * BT12: 0.008 ± 0.003 (0.3 ± 0.11)
  * Garbari+12: 0.022 (+0.015 −0.013) (0.85); with the alternative baryon model 0.0087 (+0.007 −0.002)
  * Smith+12: 0.005 [0.015]
  * Zhang+13: 0.0065 ± 0.0023
  * BR13: 0.006 ± 0.0018 [0.008 ± 0.0025]
* **Global:**
  * S10: 0.011 ± 0.004
  * CU10: 0.0103 ± 0.00072
  * WB10: 0.005–0.01
  * I11: 0.005–0.015
  * M11: 0.011 ± 0.0011

---

## Q4. Method details for a Gaia DR3 vertical Jeans analysis

### 4a. Equations, signs and typical sizes

**General vertical Jeans equation** (Sivertsson+22, eq. "Jeans_eq"):

```
 (1/(Rν)) ∂(Rν⟨v_R v_z⟩)/∂R  +  (1/(Rν)) ∂(ν⟨v_φ v_z⟩)/∂φ  +  (1/ν) ∂(ν⟨v_z²⟩)/∂z
   [tilt term T]                [axial tilt A]
 + (1/ν) ∂(ν⟨v_z⟩)/∂t  +  ∂Φ/∂z  =  0
   [explicit time term]
```

For an axisymmetric steady state with zero mean velocities, ⟨v_R v_z⟩ = σ_Rz. Then (Read 2014
eqn:zjeansrepeat; BT12 eq. fz):

```
 K_z ≡ −∂Φ/∂z = (1/ν) ∂(ν σ_z²)/∂z + (1/(Rν)) ∂(R ν σ_Rz)/∂R        (K_z < 0 for z > 0)
```

**Poisson equation** (Sivertsson+22 eq. "Poisson_eq"; Read eqn:poissoncylin; Widmark+21 eq:Poisson):

```
 ∂²Φ/∂z² + (1/R) ∂/∂R (R ∂Φ/∂R) + (1/R²) ∂²Φ/∂φ² = 4πGρ
 rotation-curve term:  R ≡ (1/R) ∂/∂R (R ∂Φ/∂R) = (1/R) ∂v_c²/∂R = 2(B² − A²)    [v_c² = R ∂Φ/∂R]
```

**Sign convention.** Write Δρ ≡ (1/(4πGR)) ∂v_c²/∂R = (B² − A²)/(2πG) = (v_c / (2πG R)) dv_c/dR.

* A vertical-only analysis measures ρ_eff = (1/4πG) ∂²Φ/∂z² = ρ − Δρ. Equivalently,
  ρ_eff = ρ − (1/(4πGR)) ∂v_c²/∂R (Sivertsson+18 eq. rho_eff_defn; Xia+16 eq. 6; Söding+25 eq.
  EffectiveDM).
* So **ρ_DM,true = ρ_DM,vertical-only + Δρ**.
* For a gently falling curve (B² < A²), Δρ < 0. Neglecting the term then **overestimates** ρ_DM
  (Guo+20 eq. eq_vcterm and text; Sivertsson+18; Widmark+21: "Δρ ≃ −0.0016 ± 0.0006").
* Read 2014 says the opposite ("always leads to an underestimate"). He is quoting BT12, whose point
  concerns the **z-dependence** of ∂V_c/∂R. Replacing F_R by its mid-plane value, or dropping the
  term when the curve is flat, underestimates Σ at large heights (BT12 Sect. 2).
* Both effects exist. Near the plane the mid-plane slope dominates. At 2–4 kpc the height-dependence
  (McKee's ΔΣ₂ > 0) matters.
* Schutz+18 also write the radial term as "(1/r)∂_r(r∂_rΦ) = (3.4 ± 0.6) × 10⁻³ M☉/pc³". The units
  and sign there are loose, but their equation ρ_eff = ρ − (B² − A²)/(2πG) = ρ + 0.0034 is correct.

**Integrated (surface-density) form** (McKee+15, eqs. for ΔΣ and eq. sigkz; BT12 eq. poisson):

```
 Σ(z) = |K_z(z)|/(2πG) + ΔΣ₁ + ΔΣ₂,
 ΔΣ₁ = α z v_c²/(πG R²) = −(A² − B²) z/(πG),     α ≡ d ln v_c / d ln R
 McKee numerical form (R = 8.3, h_R = 2.5, v_c0 = 220, h_z = 376 pc):
   Σ = |K_z|/(2πG) + {5.20 α_0.1 + 2.00 (z = 1.0 kpc);  5.72 α_0.1 + 2.54 (z = 1.1 kpc)} M☉ pc⁻²,
   α_0.1 ≡ α/0.1; ΔΣ₁ ∝ z and ΔΣ₂ ∝ z² (approximately)
 BT12:  Σ(R,Z) = −(1/2πG) [ ∫₀^Z (1/R) ∂(R F_R)/∂R dz + F_Z ]
```

McKee quote −5.15 < ΔΣ₁ < 1.14 and −2.6 < ΔΣ₁ + ΔΣ₂ < 3.7 M☉ pc⁻² at 1.1 kpc for their range of α.

**Size of the RC term today** [my arithmetic, G = 4.30092 × 10⁻³ pc (km/s)² M☉⁻¹, 2πG = 0.0270235]:

| Input | Δρ [M☉ pc⁻³] | Δρ [GeV cm⁻³] | ΔΣ(1.1 kpc) = 2zΔρ [M☉ pc⁻²] |
|---|---|---|---|
| Eilers+19: v_c = 229.0, dv/dR = −1.7, R = 8.122 | −0.00177 | −0.067 | −3.9 |
| Sivertsson+22: same slope, R = 8.178 (they quote \|Δρ\| = 1.8 ± 0.1 × 10⁻³) | −0.00176 | −0.067 | −3.9 |
| Nitschai+21: 234.7, −1.78, 8.178 | −0.00189 | −0.072 | −4.2 |
| Salomon+20: 240, −2.18, 8.34 | −0.00232 | −0.088 | −5.1 |
| Widmark+21: slope −1.5 ± 0.2 (they quote −0.0016 ± 0.0006) | −0.00155 to −0.00162 | −0.06 | −3.4 to −3.6 |
| Oort constants, Feast & Whitelock 97: A = 14.82, B = −12.37 | −0.00247 | −0.094 | −5.4 |
| Oort constants, Bovy 2017: A = 15.3, B = −11.9 (used by Schutz/Buch: 3.4 ± 0.6) | −0.00342 | −0.130 | −7.5 |
| Oort constants, Akhmetov+24: A = 14.79 ± 0.11, B = −13.73 ± 0.11 (used by Söding+25) | −0.00112 | −0.043 | −2.5 |

So the RC correction is 10–30 % of ρ_DM, and its value depends by a factor of 3 on which kinematic
input is chosen. Two typos in the sources: Sivertsson+22 write "∂v_c²/∂R = −1.7 km/s/kpc" where they
mean ∂v_c/∂R, and their Δρ is quoted as a positive magnitude.

**Tilt term: forms and sizes**

* **Read 2014.** Take ν ∝ exp(−R/R0) exp(−z/z0), σ_z² ∝ exp(−R/R1) and
  σ_Rz ∝ exp(−R/R2)(z/z0)ⁿ. The tilt contributes σ_Rz [1/R − 1/R0 − 1/R2] (with Read's R0 being
  the tracer scale length here). Then f_T ~ (7/40) σ_Rz/σ_z² (eqn:ft).
  * At |z| ~ 1 kpc, with σ_z ~ 20 and σ_R ~ 40 km s⁻¹ and a tilt of 2δ = 14.6 ± 3.6°,
    **f_T(1 kpc) ~ 0.12**: "for |z| ≲ 1 kpc we can reasonably ignore T at the 10 % level".
  * His printed formula tan(2δ) = 2σ_Rz²/(σ_z² σ_R²) has a typo; the standard form is
    2σ_Rz/(σ_R² − σ_z²).
* **Sivertsson+18/22.** ν(R,z) = ν(z) exp(−R/h), giving T = ∂⟨v_Rv_z⟩/∂R + (1/R − 1/h)⟨v_Rv_z⟩
  (eq. tilt_eq).
  * The 2018 paper uses ⟨v_Rv_z⟩ = A(z/kpc)ⁿ. The 2022 paper uses a cubic in z fitted separately
    for z > 0 and z < 0.
  * In the integrated form, ⟨v_z²⟩(z) = (1/ν) ∫₀^z ν (K_z − T) dz′ + C/ν (eq. 1dapproxtilt).
* **Söding+25.** (1/Rν) ∂(νR⟨v_zv_R⟩)/∂R ≈ ⟨v_zv_R⟩ (1/R + 1/R0 + 1/R_T) (eq. tiltterm), with
  R_T modelled as a Gaussian process. R_T "is not reliably" measurable from the data.
* **Spherical alignment.** If the ellipsoid points to the Galactic centre (Salomon+20 assume this),
  σ_Rz ≈ (σ_R² − σ_z²) z/R for z ≪ R [my arithmetic, from tan 2θ = 2σ_Rz/(σ_R² − σ_z²) with
  θ = arctan(z/R)].
* **Measured impact on ρ_DM:**
  * Sivertsson+18 α-young: 0.46 vs 0.48 GeV cm⁻³ with and without tilt. α-old: 0.73 vs 0.46.
  * Xia+16: 0.0153 vs 0.0159.
  * Guo+20, with tilt: N 0.0192 vs 0.0172.
  * **Söding+25, how the tilt is modelled: 0.0117 vs 0.0053, a factor of 2.**
  * Sivertsson+22 mocks: omitting the tilt and RC terms gives up to ×1.5 bias in Σ at ~2 kpc, and an
    order-unity error in ρ_DM.
  * Also from Sivertsson+22: the axial-tilt and 2nd-Poisson terms are below ~10 % of ρ_DM
    (|Δρ₂| < 0.001), and the time-dependent terms are sub-dominant for current sample sizes.

### 4b. Tracer density ν(z), the selection function and pitfalls

**Approach used by the DR3 papers**

* Build ν(z) from the astrometric (5-parameter) sample, in a colour/absolute-magnitude box that is
  volume-complete over the z range. Take velocity moments from the subset with radial velocities.
  Söding+25 does exactly this.
* Gaia completeness used by Söding+25: "approximately for apparent magnitudes … G ≥ 12 and
  G ≤ 17 mag" (citing Fabricius+21). With M_G ∈ [6.0, 7.4] (K dwarfs) this gives
  z ≈ 200–1000 pc, extended to 1.8 kpc using a parallax-quality argument.
* Söding+25 remove stars off the main sequence: unresolved binaries above it, sub-dwarfs below it.
  The parallel cut is 2.02 ≤ M_G − α(G − G_RP) ≤ 2.27, with α set by (M, colour) = (6, 0.67) and
  (7.4, 0.9).
* "With only Gaia DR3 data, radial velocity data extend only up to approximately 600 pc above and
  below the disk" for their K dwarfs. Of the 200 000, 154 217 have Gaia RVs and 160 888 have RVs
  after adding the Survey-of-Surveys compilation (Söding+25 Sect. 2). For |z| ~ 1 kpc you therefore
  need brighter tracers (red clump, F/G turn-off) or ground-based RVs (LAMOST, APOGEE, GALAH).
* Lim+25: the Gaia RVS sample is ~100 % complete for G_RVS < 14 in low-extinction regions, with a
  saturation limit at G_RVS ≈ 3. They make it volume-complete in absolute magnitude within 4 kpc
  (24.8 million → 5.8 million stars).
* Kalda & Green 2025: the 6D stars are "nearly uniformly complete between apparent magnitudes
  5 < G < 15". They fit a smooth neural-network selection function using 20 features and weight
  stars by 1/S, clipped to the range 0.1–3.

**Gaia DR3 RVS selection function: Castro-Ginard+23** (A&A 677, A37; arXiv:2303.17738)

* **Method.** S_subsample(q) = S(q | in parent) · S_parent(q) (eq. eqn:SF). The parent (full Gaia)
  selection function comes from Cantat-Gaudin+23 (A&A 669, A55).
* Per bin, the number of sub-sample stars k out of n parent stars is modelled as Binomial(n, p) with
  a Beta(1,1) prior. The posterior is Beta(k+1, n−k+1), with E(p) = (k+1)/(n+2) and
  var(p) = (k+1)(n−k+1)/[(n+2)²(n+3)].
* The bias is about 5 % for n ~ 20. For p_true < 0.5 at small n, E(p) can be "severely
  overestimated".
* **For the RVS sample:** HEALPix level 5, 0.2 mag bins in G, 0.4 mag bins in G − G_RP. S_parent = 1
  over the RVS magnitude range. The colour dependence enters because publishing an RV requires a
  G_RVS estimate and a T_eff. The RVS limit is G_RVS = 14 in DR3 (≈ 33 million sources) versus 12 in
  EDR3 (≈ 7 million).
* **Package.** `pip install gaiaunlimited` (PyPI 0.3.4, uploaded 2026-11-17; requires
  Python ≥ 3.9). Dependencies: numpy, scipy ≥ 1.6, astropy, astropy_healpix, astroquery, pandas,
  xarray, healpy, h5py, tqdm, requests, astromet. **It is not installed in the shared `.venv`**
  (Python 3.14.4); I installed nothing.
* **Classes** (from the documentation):
  * `DR3RVSSelectionFunction`: P(has RV | has G and G_RP), queried as
    `rvssf.query(coords, g=..., c=...)` with an astropy SkyCoord and arrays of G and G − G_RP. Its
    data file `dr3-rvs-nk.h5` is downloaded from Zenodo record 8300616.
  * `SubsampleSelectionFunction(subsample_query, file_name, hplevel_and_binning)` builds the same
    kind of function for your own ADQL cuts.
  * `DR3SelectionFunctionTCG` is the parent catalogue.
  * `EDR3RVSSelectionFunction` is Everall+22's version.
  * Data are cached in `GAIAUNLIMITED_DATADIR` (default `~/.gaiaunlimited`).
* **Caveat for K5.** The function gives P(RV published). Your own cuts (RUWE, parallax_over_error,
  RV error) need `SubsampleSelectionFunction` or must be shown to be harmless. Most local Jeans
  papers only need the RV subset to be **kinematically unbiased at fixed position**. That holds for a
  magnitude/colour selection, *unless* luminosity correlates with kinematics inside the bin (the
  age–velocity relation).

**Tracers and heights used**

| Tracers | Heights | Papers |
|---|---|---|
| A/F/G main sequence | \|z\| < 0.2 kpc | Schutz+18, Buch+19 |
| G/K dwarfs | 0–1.3 kpc | Guo+20; Xia+16 (0.2–1.5, north); Zhang+13 |
| K dwarfs | 0.2–1.8 kpc | Söding+25 |
| SEGUE G dwarfs | 0.5–2.3 kpc | Sivertsson+18 |
| Red clump | 0.6–3.5 kpc | Hagen+18, Salomon+20, Bienaymé+24 |
| Upper main sequence, M_G 1–4.5 | within 1 kpc | Kalda & Green 25 |
| RGB / red clump | within 4 kpc | Lim+25, Putney+25 |
| Thick-disc stars | 1–4 kpc | BT12 |

**Pitfalls, with numbers**

1. **N–S asymmetry and vertical waves** (Bennett & Bovy 2019, MNRAS 482, 1417).
   * A(z) = [n(z) − n(−z)]/[n(z) + n(−z)] shows deficits at ≈ 0.4, 0.9 and 1.5 kpc and peaks at
     ≈ 0.2, 0.7 and 1.1 kpc. It is independent of colour.
   * The mean v_z shows a N–S-symmetric dip of ≈ 2 km s⁻¹ at ≈ 0.5 kpc. The breathing-mode
     amplitude is < 1 km s⁻¹.
   * **z☉ = 20.8 ± 0.3 pc** after correcting for the asymmetry. K5's config uses 20.8 pc; other
     authors use 14.5 pc (Söding), 0, 10 and 20 pc (Widmark+21), or fit 4.8 ± 2.3 pc (Widmark 2019).
   * Their samples: 250 pc cylinders, Gaia DR2 complete for G = 7–17.
   * Consequences seen in the literature: Guo+20 N 0.0172 vs S 0.0050; Salomon+20 N 0.0134 vs
     S 0.0098; Söding+25 see a ±400 pc bump in both ν and σ_z that cancels in a symmetric potential.
2. **Phase spiral and disequilibrium.**
   * Steady-state values are upper limits if the disc is perturbed (Salomon+20).
   * Xia+16: contaminating 20 % of stars with +40 km s⁻¹ gives ~40 % overestimate.
   * Widmark 2019: 5–9 M☉ pc⁻² "surplus" within 60 pc.
   * The phase-spiral method (Widmark+21) is less sensitive to low-E_z stars.
3. **Non-axisymmetry.** Spiral-arm over-density ≈ 20 % (width ≈ 400 pc) in the dynamically measured
   Σ near the Sun (Widmark & Naik 2024). Azimuthal Σ variations of 10–20 % at 1.4–3.4 kpc distance
   (Widmark+22 III).
4. **Choice of population.** α-young vs α-old (Sivertsson+18: 0.46 vs 0.73 GeV cm⁻³ with tilt).
   Thin vs thick disc (Cheng+24: about an order of magnitude). Thin vs thick in Hagen+18.
5. **Binaries.** Unresolved binaries sit above the main sequence; Söding+25 cut them in the CMD. RV
   jitter from binaries is not quantified in any paper I read (**UNVERIFIED** size).
6. **Dust.**
   * Buch+19 include a 3 % dust term in their error budget.
   * Schutz+18 (citing Bovy 2017): a 3D dust map changes the densities by 1–2 % for a similar
     volume.
   * Lim+25: dust features dominate |z| ≲ 1 kpc in the disc, so they measure along dust-free lines.
7. **Parallax zero point** (Lindegren+21 correction).
   * Bienaymé+24: the corrected distances differ by 7 % at 3 kpc and 20 % at 4 kpc.
   * Lim+25 cut at 3σ_ϖ < ϖ.
8. **Priors and degeneracies.**
   * ρ_DM is anti-correlated with Σ_b and with the tilt scale (Söding+25).
   * Guo+20's prior choice moves ρ_DM by a factor of 2–3.

### 4c. From Σ_tot to ρ_DM, and which Σ_b(1.1 kpc) to subtract

**Formula.** ⟨ρ_DM⟩(z_max) = [Σ_z(z_max) − Σ_b(z_max)] / (2 z_max) (Read 2014 eqn:rhodmmean;
McKee eq. rhodm1; Horta+24 eq. eq_dm). It assumes ρ_DM is constant over |z| < z_max.

**Sensitivity** [my arithmetic]:
* At z = 1.1 kpc, 1 M☉ pc⁻² of Σ_b error shifts ρ_DM by 0.00045 M☉ pc⁻³ (0.017 GeV cm⁻³).
* McKee's ±3.4 alone therefore gives ±0.0015 (≈ ±0.06 GeV cm⁻³).
* At ρ_DM = 0.012, the DM column within 1.1 kpc is 26 M☉ pc⁻², only ≈ 38 % of the total.

**Σ_b values in use** (M☉ pc⁻², within |z| < 1.1 kpc unless noted):

| Source | Σ_b | Comment |
|---|---|---|
| **McKee+15** | **43.8 ± 3.4** (stars 31.2 ± 3 + gas 12.6 ± 1.6); total 47.1 ± 3.4 | the standard choice; used by Söding+25 as likelihoods; their posterior is 43.75 ± 3.04 |
| Flynn+06 | 44.5 (32.0 + 12.5); total 49.1 | McKee Table 4 |
| Read 2014 | 51.0 ± 4.6; total 54.2 ± 4.9 | his compilation is renormalised to 55 |
| Kuijken & Gilmore 89/91 | 48 ± 8 | McKee Table 5 |
| Bovy & Rix 2013 | 51 ± 4 (38 ± 4 stars + 13 gas) | total, not within 1.1 kpc (McKee note d) |
| Zhang+13 | 55 ± 5 (to 1.0 kpc) | |
| Bienaymé+14 | 43.3 ± 4.0 (to 1.0–1.1 kpc) | |
| Garbari+12 | 45.5 (+5.6 −5.9) | |
| Bienaymé+24 | 44.1 ± 2 (total; Σ* = 33.1 from the Besançon model + ISM 11) | |
| Binney & Vasiliev 2023 | 40.2 | via Horta+24 Table tab_sigma |
| Horta+24 | "47 ± 3" | this is McKee's *total*, not the 1.1 kpc value (§6) |
| **McMillan 2017 discs (the model in K5's `potential.py`)** | **55.0** at R = 8.122 (thin 33.9, thick 8.8, HI 10.2, H₂ 2.2); 53.5 at R = 8.21; totals 59.6 / 57.9 | **[my arithmetic]** from McMillan's best-fit Σ0, R_d, z_d (Table tab:bestmodel and the gas table; eqs. eq:disc, eq:gasdisc). Mid-plane ρ_b ≈ 0.107 vs McKee 0.084 |

Using McMillan17 instead of McKee lowers ρ_DM by (55.0 − 43.8)/2200 ≈ **0.0051 M☉ pc⁻³
(0.19 GeV cm⁻³)** at 1.1 kpc [my arithmetic].

---

## Q5. Units and the Standard Halo Model conventions

### 5.1 1 M☉ pc⁻³ in GeV cm⁻³

**Inputs:**
* **(GM)☉ = 1.3271244 × 10²⁰ m³ s⁻²** (IAU 2015 Resolution B3 nominal value; checked in the
  resolution's arXiv source, 1510.07674).
* **G = 6.67430(15) × 10⁻¹¹ m³ kg⁻¹ s⁻²** (NIST, "2022 CODATA recommended values", relative
  uncertainty 2.2 × 10⁻⁵).
* **1 eV/c² = 1.782 661 921… × 10⁻³⁶ kg, exact** (NIST, 2022 CODATA).
* au = 149 597 870 700 m and pc = (648 000/π) au (IAU 2012 B2 and 2015 B2 definitions; standard, not
  re-fetched).

**Result** [my arithmetic]:
* M☉ = (GM)☉/G = 1.988410 × 10³⁰ kg (±4.4 × 10²⁵ kg from G).
* pc = 3.0856775815 × 10¹⁶ m.
* 1 M☉ pc⁻³ = 6.767905 × 10⁻²⁰ kg m⁻³ = 6.7679 × 10⁻²³ g cm⁻³ = **37.965 GeV cm⁻³**.
* With M☉ = 1.989 × 10³⁰ kg the factor is 37.976. The uncertainty from G is negligible (2 × 10⁻⁵).
* 1 GeV cm⁻³ = 0.026340 M☉ pc⁻³.
* 0.3 / 0.4 / 0.5 / 0.6 GeV cm⁻³ = 0.00790 / 0.01054 / 0.01317 / 0.01580 M☉ pc⁻³.
* 0.008 / 0.010 / 0.013 M☉ pc⁻³ = 0.304 / 0.380 / 0.494 GeV cm⁻³.
* 1 m_H cm⁻³ = 0.024728 M☉ pc⁻³.

**Factors implied by the literature:**

| Paper | Factor |
|---|---|
| de Salas & Widmark | 37.5 (stated) |
| Read 2014 | "0.008 M☉/pc³ = 0.3 GeV/cm³" (37.5) |
| Buch+19 | "≈ 38" |
| McKee+15 | 0.013 → 0.49 (37.7) |
| Salomon+20 | 0.0134 → 0.5087 (37.96) |
| Bienaymé+24 | 0.0128 → 0.486 (37.97) |
| Söding+25 | 0.0117 → 0.44 (37.6) |
| Widmark+21 | 0.0085 → 0.32 (37.6) |
| Nitschai+21 | 0.00892 → 0.339 (38.0) |
| McMillan 2017 | a commented-out footnote in the source says "39.77" (wrong; not printed in the paper) |

### 5.2 Baxter+21 Standard Halo Model conventions

**Reference.** "Recommended conventions for reporting results from direct dark matter searches",
EPJC 81, 907 (2021), arXiv:2105.00599. I read v3 (June 2025) and checked it against v2, the
published version. The SHM table is identical in both. The v3 erratum concerns the power-constrained
limit statistics, not the halo model.

**Table tab:shmparams.** Vectors are (v_r, v_φ, v_θ), with r pointing radially inward and φ in the
direction of rotation.

| Parameter | Value | Reference cited |
|---|---|---|
| ρ_χ (local DM density) | **0.3 GeV/c² cm⁻³** | Lewin & Smith 1996 |
| v_esc | **544 km s⁻¹** | Smith+07 (RAVE) |
| ⟨\|v⊕\|⟩ (average Earth speed relative to the Sun) | 29.8 km s⁻¹ | McCabe 2014 |
| v☉ (solar peculiar velocity) | **(11.1, 12.2, 7.3) km s⁻¹** | Schönrich+10 |
| v0 (local standard of rest) | **(0, 238, 0) km s⁻¹** | Bland-Hawthorn & Gerhard 2016; GRAVITY 2021 |

* The speed distribution is f(v_gal) ∝ (ρ_χ/m_χ) exp(−½|v_gal|²/σ0²) Θ(v_esc − |v_gal|), with
  |v0| = √2 σ0, so σ0 = 168.3 km s⁻¹ [my arithmetic].
* v_gal = v_lab + (v0 + v☉ + v⊕(t)). For the time-averaged case, v⊕(March 9) = (29.2, −0.1, 5.9) km s⁻¹.
* **Derivation of v0:** the Sgr A* proper motion (Reid & Brunthaler 2004) gives
  (v☉ + v0)/R☉ = 30.24 ± 0.12 km s⁻¹ kpc⁻¹. With R☉ = 8275 ± 9 ± 33 pc this gives
  |v☉ + v0| = 250.2 ± 1.4, so **v0 = 238.0 ± 1.5 km s⁻¹**. This replaces the older 220.
* **ρ_χ = 0.3 is a convention, not a measurement.** "Values for ρ_χ vary significantly … typically
  in the range 0.2–0.6 GeV/c²/cm³". It is kept at 0.3 because limits simply scale with it, and it is
  "the one most commonly used in direct detection experiments".

---

## Contradictions with the K5 spec

1. **"The up-and-down motions of disk stars measure the total density near the Sun."**
   *Partly inaccurate.*
   * The vertical Jeans equation measures the **vertical force K_z(z)**, i.e. the column Σ(z) up to
     the RC and tilt corrections (Q4a).
   * The local *volume* density needs a second derivative and is noisy. Literature values for the
     total mid-plane density are 0.081–0.10 M☉ pc⁻³ (McKee 0.097 ± 0.013; HF2000 0.102; Horta+24
     0.081; Bienaymé+24 0.0844).
   * More than 85 % of that is baryons (McKee ρ_b0 = 0.084).
   * In practice ρ_DM comes from Σ(1.1 kpc) − Σ_b(1.1 kpc), or from the slope of Σ(z) at
     1.5–3.5 kpc (BT12, Salomon+20, Bienaymé+24).
2. **"Subtracting stars and gas leaves ρ_DM ≈ 0.01 M☉/pc³ ≈ 0.4 GeV/cm³."**
   *Fine as an order of magnitude, but the two numbers are not equal.*
   * 0.01 M☉ pc⁻³ = 0.380 GeV cm⁻³, and 0.4 GeV cm⁻³ = 0.0105 M☉ pc⁻³.
   * The local vertical-dynamics literature since 2012 spans about 0.005–0.019 M☉ pc⁻³. Post-2020
     values cluster at 0.0085–0.015.
   * The result depends strongly on which baryon model is subtracted (McKee versus McMillan17
     differ by ~0.005) and on the RC correction (−0.001 to −0.003). The phrase "subtracting stars and
     gas" hides the dominant systematic.
3. **"Local density ~0.3–0.6 GeV/cm³ (de Salas & Widmark 2021 review)."**
   *Imprecise attribution.*
   * The review gives **0.4–0.6 GeV cm⁻³ (0.011–0.016 M☉ pc⁻³) for local analyses** and
     **0.3–0.5 (0.008–0.013) for global ones**.
   * 0.3–0.6 matches only its overall remark ("all … compatible with ≳ 0.3 … most … ≲ 0.6").
   * K5's method is a *local* one, so the review's expectation for it is 0.4–0.6.
   * The review converts with 37.5, not 37.97.
   * Gaia DR3-era results straddle both ranges: Söding 0.44, Bienaymé 0.49, Lim 0.47 and Guo+24 0.57
     on the high side; Kalda & Green 0.27 ± 0.42, Guo+26 0.29–0.37, Widmark+21 0.32 and Putney 0.32
     on the low side.
4. **"A vertical Jeans analysis of stars within ~1 kpc of the plane → ρ_DM."**
   *Feasible, but expect a weak and systematics-dominated result.*
   * Within 1.1 kpc, DM is only ~1/3 of Σ. McKee's Σ_b error alone gives ±0.0015 M☉ pc⁻³.
   * Read 2014 estimates that neglecting the tilt costs ≲ 10 % (and the RC term a few %) at
     |z| ≲ 1 kpc. But Söding+25, with Gaia DR3 K dwarfs to 1.8 kpc, find a factor-2 change
     (0.0117 vs 0.0053) depending on how the tilt is modelled.
   * Gaia DR3 RVs for K dwarfs reach only ~600 pc (Söding+25). To reach ~1 kpc with Gaia RVs alone,
     use brighter tracers (red clump, upper main sequence, F/G) together with the RVS selection
     function.
   * N/S halves can differ by ×3 (Guo+20).
   * The RC term (−0.0011 to −0.0034) must be applied explicitly. Note that Δρ < 0 for a falling
     curve.
5. **Implied conflict with the K5 code** (not a spec sentence, but it affects the spec's numbers).
   `potential.py` carries the McMillan17 baryon discs. Their Σ_b(|z| < 1.1 kpc) at R0 = 8.122 is
   ≈ 55 M☉ pc⁻² [my arithmetic], against McKee's 43.8 ± 3.4. If K5 subtracts McMillan17 baryons, ρ_DM
   comes out ≈ 0.005 M☉ pc⁻³ lower than literature values that use McKee. State which baryon model
   is used.
6. **The 12-component baryon table**, if K5 copies it from Schutz+18 or Buch+19, double-counts H₂
   (0.0104 vs McKee 0.0052; Q2b).

---

## 6. Errors and inconsistencies found in the sources (for the record)

* **Schutz+18 Table I** (reused by Buch+19, Widmark 2019, Widmark+21, Widmark & Naik 2024): H₂ is
  0.0104 M☉ pc⁻³ where McKee's census implies 0.0052 (Q2b). [my arithmetic and inference]
* **Horta+24** (arXiv:2312.07664 v4, Table tab_sigma and Sect. 6): the "Σ_bary(z = 1.1 kpc) = 47 ± 3"
  attributed to McKee is McKee's *total* Σ_b; McKee's 1.1 kpc value is 43.8 ± 3.4. With 43.8,
  their Σ = 72 gives ρ_DM = 0.0128 instead of 0.011 [my arithmetic]. The same table subtracts
  stellar-only columns for Bovy & Rix (38 ± 4) and Zhang+13 (42 ± 5) as if they were all baryons,
  omitting ~13 M☉ pc⁻² of gas.
* **de Salas & Widmark, Table 3:** McMillan_17 is listed at 0.40 ± 0.04 GeV cm⁻³; the paper gives
  0.38 ± 0.04. They also convert with 37.5 instead of 37.97.
* **McKee+15:** ±0.003 M☉ pc⁻³ is printed as ±0.13 GeV cm⁻³ (it should be ±0.11).
* **Sivertsson+22:** "∂v_c²/∂R = −1.7 km/s/kpc" should be ∂v_c/∂R. Δρ is given as a positive
  magnitude although it is negative.
* **Read 2014:** the tan(2δ) formula is misprinted. The statement that RC neglect "always leads to an
  underestimate" applies to the z-dependence, not to the mid-plane slope (Q4a).
* **Widmark+21 II:** the baryon-model figure text says "0.011 ± 0.03 M☉ pc⁻³"; elsewhere it is
  ± 0.003.
* **Nitschai+21 abstract:** the unit is printed as "GeV cm³".
* **Kramer & Randall 2016b, Table 2:** the header unit is printed as "km s⁻²".
* **Schutz+18:** the radial term is written in density units without the 4πG and with loose sign
  (their eq. for ρ_eff is correct).

## 7. What was not verified

* The published (IOP) tables of de Salas & Widmark (v1 only).
* The amplitude of A(z) in Bennett & Bovy (it is only in their figures).
* Cheng+24's thin and thick disc ρ_DM values (figure legends only).
* Holmberg & Flynn 2004's treatment of the tilt and RC terms.
* Binney & Vasiliev 2023 and Ibata+24 (quoted via Bienaymé+24).
* Guo+24's Σ_tot(1.1) = 63 (quoted via Bienaymé+24).
* Whether Schutz/Buch's ρ_DM is explicitly the RC-corrected value (it reads so from their ρ_eff
  equation).
* Journal references for Horta+24 (from Bienaymé's citation key) and Putney+25 (preprint).
* The size of binary-induced RV jitter.
* Wang+26 (arXiv:2605.10857) was not examined beyond its abstract.

**Sources read** (arXiv TeX unless noted):

* Reviews and baryon censuses: 2012.11477, 1509.05334, astro-ph/9812404, astro-ph/0608193,
  1604.01407, 1603.03058, 1711.03103, 1808.05603.
* Pre-DR3 measurements: 1205.4033, 1309.0809, astro-ph/0405155, 1209.0256, 1404.1938, 1510.06810,
  1802.09291, 1708.07836, 1811.07911, 2009.04495, 2005.12018, 2106.05286, 2105.14030, 2201.01822.
* Rotation curves and mass models: 1810.09466, 2303.12838, 1608.00971.
* SHM conventions: 2105.00599 (v2 and v3).
* Gaia DR3 era: 1809.03507, 2303.17738, 2506.02956, 2406.08158, 2305.13358, 2512.09989,
  2507.03742, 2310.10225, 2611.13837, 2401.04571, 2309.17405, 2312.07664, 2609.09011.
* Constants: 1510.07674 (IAU 2015 B3).
* Web pages: NIST CODATA pages for G and eV–kg; PyPI JSON for gaiaunlimited; gaiaunlimited
  readthedocs (API, install and RVS tutorial pages).
* Crossref, for the journal references of Guo+24, Guo+26, Ou+24, Bienaymé+24 and Kalda & Green 2025.
