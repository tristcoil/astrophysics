# Pre-JWST observed UV luminosity functions, z ~ 6-10 (Part A)

Files: `lf_prejwst_binned.csv` (79 rows) and `lf_prejwst_fits.csv` (109 rows). Compiled 2026-12-10.

**How the numbers were checked.** A script parsed every value from the arXiv TeX source. It then found the same
numbers in `pdftotext -layout` of the arXiv PDF and, where it could be downloaded, of the journal PDF; see the
`double_checked` column. In multi-column tables the M_UV, phi and error had to appear as consecutive numbers on one
line. Asymmetric errors could sit one or two lines away (super/subscripts). All 188 rows passed.
Values are as printed: `phi` is linear Mpc^-3 mag^-1, `raw_value` is the printed form, and fits keep the paper's
own parameter (log10 phi* stays log10).

**Versions**
- Bouwens+2021: arXiv has only v1, the submitted version. The journal PDF (AJ 162:47) was compared: Tables 4 and 5
  and the Sec. 4.2 evolution formula are identical.
- Oesch+2018 (v2) and Finkelstein+2022 (v2) also match their journal PDFs.
- Bowler+2020 v2, Bouwens+2015 v4 and Bouwens+2016 v4 were posted after acceptance (their arXiv comments say so);
  their journal PDFs were not compared.
- McLeod+2016: only arXiv v1, the submitted version. The MNRAS text is behind Cloudflare and was **not** checked.
  Oesch+2018 Table 5 quotes the same z~10 fit (log phi* = -3.90 +0.13 -0.20, M* = -20.10, alpha = -2.02).

**Things to know before using the numbers**
- Bouwens+2021 Table 4 at z~10 repeats Oesch+2018, rounded, with the lower error used as a symmetric error.
  B21 Table 5 at z~10 is B21's own refit with M* = -21.19 fixed. Oesch's best fit is M* = -20.60 (fixed),
  log phi* = -4.89 +0.24 -0.30, alpha = -2.28 +/- 0.32. Use the `Oesch2018` rows for the original numbers.
- **Bin widths.** B21 says only that it "generally" uses 0.5 mag (z = 2-8) and 0.8 mag (z = 9-10); the faint
  bins are spaced more widely, so `muv_bin_width` is blank. Widths are given only where printed (Bowler+2020;
  Bouwens+2016 = 0.8 mag).
- **Finkelstein+2022** is a single z = 8.5-11 bin, "pseudo-binned": the bin size was marginalised over 0.3-1.5 mag,
  and a value is given every 0.1 mag. Neighbouring points are therefore strongly correlated; do not fit all 18 as
  independent. H0 = 67.74, Om = 0.309. Every other paper uses h = 0.7, Om = 0.3.
- **Upper limits differ:** Oesch is 90%; Bouwens+2015/2016 are 1 sigma; Finkelstein is 84% (from the figure
  caption); McLeod is a one-object limit. B21 does not restate the confidence of its z~10 limit.
- **McLeod+2016** binned points exist only in Figs 5, 7 and 8 and were not digitised. Its text puts the upper limit
  at M1500 = -20.7, but the Fig. 5 caption puts it at -21.2.
- **Oesch+2018 prints no rho_UV.** It gives log SFRD (M_UV < -17) with K_UV = 1.15e-28 M_sun/yr/(erg/s/Hz), so
  rho_UV = SFRD / K_UV. Its only fitted law is SFRD proportional to (1+z)^-4.2, fitted to z~4-8. The rho_UV(z) fits
  are McLeod's (log10 rho_UV = -0.211 z + 27.273, z >= 6, M1500 < -17.7) and Bouwens+2016's
  (d log rho_UV/dz = -0.45 +/- 0.07 at z > 8, bright galaxies with M_UV < -20 only).
- **Bowler+2020 double power law (DPL).** The paper does not write out the DPL. Bowler+2015 (arXiv:1411.2976)
  defines it as phi(M) = phi* / [10^(0.4(a+1)(M-M*)) + 10^(0.4(b+1)(M-M*))], so phi(M*) = phi*/2.
  - Bowler+2015's printed Schechter equation has a sign slip in the exponential; use exp(-10^(-0.4(M-M*))).
  - The z = 10 DPL values (M* = -19.07, phi* = 3.05e-4, alpha = -2.36, beta = -3.12) are extrapolated from the
    z = 5-9 formula, not fitted to z = 10 data.
  - The abstract quotes dM*/dz and dbeta/dz of about -0.5, with the opposite sign to the equation's (z-6) slopes.
    Use the equation.
- **Bouwens+2015 table note.** Its luminosity-density table says "to -17.0 mag (0.03 L*)" in the caption but
  "0.05 L*" in note a.
- **Not transcribed** (not requested): Bouwens+2019 (arXiv:1905.05202, updates B16), Stefanon+2019,
  Morishita+2018, Rojas-Ruiz+2020, Ishigaki+2018, McLure+2013, Oesch+2014.
