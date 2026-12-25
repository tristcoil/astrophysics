# J8 — The first galaxies with JWST

**How far back in time does JWST's record of galaxies go? How do we know how far away (and
so how early) those galaxies are? And are there "too many, too bright" galaxies at
redshifts above 10, more than the standard picture of galaxy formation expects?**

This project works from public data and checks each step against published results.

- **Photometry.** It starts from the 485,510 sources of the JADES Data Release 5 (DR5)
  catalogue of the two GOODS fields. It picks out the galaxies that vanish from JWST's
  blue filters (the *Lyman-break* or *dropout* technique) in three redshift windows:
  z ≈ 9–12, 12–16 and 16–22.5.
- **Completeness.** It finds out how many galaxies the search misses by putting 4 million
  fake galaxies through the same cuts.
- **Luminosity function.** It turns the counts into a rough ultraviolet *luminosity
  function* (how many galaxies of each brightness there are per unit volume). This is set
  against the measurements of 29 JWST papers, against the predictions of 8 pre-JWST models
  (11 papers) and against a simple halo model calibrated on Hubble data at z ≈ 8.
- **Spectra.**
  - It fits the Lyman break in 135 NIRSpec prism spectra of 67 galaxies (JADES DR4 and the
    DAWN JWST Archive).
  - It compares those *break* redshifts with redshifts from emission lines.
  - It measures GN-z11's lines, including the nitrogen lines that made it famous.
- **Time.** Redshifts become cosmic time with the cosmology this atlas fitted itself to the
  Planck CMB data (D3).
- **Images.** Colour images of the deep field around the record-holding galaxy
  JADES-GS-z14-0, and "filmstrips" of real galaxies and impostors band by band.

**The answers:**

- **How far back: about 280 million years after the Big Bang.**
  - **The record holders.** MoM-z14 is at z = 14.44, from its emission lines (Naidu et al.
    2025); light left it **281 Myr** after the Big Bang. JADES-GS-z14-0 is at z = 14.1796,
    from oxygen's 88 µm line seen by ALMA (Carniani et al. 2025); light left it **288.5 Myr**
    after the Big Bang. Both numbers use D3's cosmology; Planck 2018's gives ~2 Myr more.
  - **Beyond z ≈ 15.** JADES's photometry offers no credible galaxy there. Our six
    F200W-dropout candidates (z ≈ 16–22) all have a mundane explanation or are too weak
    to trust. Whitler et al. (2025) also kept none of theirs after inspection.
- **How the distances are known: the Lyman break, then emission lines.**
  - **The break.** Neutral hydrogen between us and a galaxy absorbs all of its light bluer
    than Lyman-α (121.6 nm). That edge, stretched by (1 + z), tells the redshift.
  - **Photometric redshifts work.** JADES's photometric redshifts are good to a
    median **+0.030** with a scatter (NMAD) of **0.027** against 59 spectroscopic
    redshifts at z > 8. Only 2% are badly off.
  - **Break redshifts in spectra run high, and we found why.** Fitting the break with
    intergalactic absorption alone gives redshifts too high by a median **Δz = +0.13**
    (55 spectra, 23 galaxies with line redshifts; 83% of galaxies high). The size of the
    offset tracks the neutral-hydrogen column the fit needs (**r = 0.75**). Dense gas in
    and around the galaxies (damped Lyman-α absorption) eats into the light just redward
    of the break.
  - **GS-z14-0 as an example.** Its break sits Δz = +0.37 too high. Our fit needs
    log N_HI ≈ 22.1, as Carniani et al. (2024) found (22.23).
- **"Too many, too bright": yes, increasingly with redshift, but not impossibly so.** The
  test uses galaxies of M_UV ≈ −20, ones forming roughly 3 M☉ of stars a year. Their
  published densities exceed a halo model fixed at z ≈ 8 ("nothing changes but the
  halos") by these median factors:

  | Redshift | Published / halo model | With bursty star formation (1 mag scatter) |
  |---|---|---|
  | z ≈ 9.5 | **1.9×** | 1.3× |
  | z ≈ 11 | **4.3×** | 2.1× |
  | z ≈ 12.5 | **14×** | 3.0× |
  | z ≈ 14.5 | **~100×** (3 points) | 13× |

  - **How much the studies agree.** At a given redshift they differ by up to a factor of
    36 (z ≈ 11.5–13.5). Even so, none needs more than **2.6%** of the absolute ceiling, where
    every accreted baryon becomes a star at once.
  - **Our own points sit at the low end:** 2.2× at z = 9.7 (49 galaxies) and 1.6× at
    z = 12.4 (2 galaxies).
- **Impostors are real, and completeness is the hard part.**
  - **Brown dwarfs.** One of them (JADES-GS-BD-5) mimics a dropout; the colour cuts reject
    it.
  - **Purity.** Every one of the 21 selected dropouts with a JADES spectrum is really at
    z > 7.
  - **Missed galaxies.** The automated cuts miss about half of the confirmed z ≈ 9–12
    galaxies: 17 of 33 brighter than M_UV = −18.5 are recovered. That includes the record
    holder GS-z14-0, which fails because a z = 3.48 galaxy 0.35″ away leaks light into
    its blue filters. The published luminosity functions use visual inspection and more
    careful photometry for exactly this reason.

---

## Results

### 1. The Lyman break

![Lyman break](figures/fig01_lyman_break.png)

A young, dust-free galaxy has a blue spectrum, f_λ ∝ λ^β with β ≈ −2.3. Between it and
us, intergalactic hydrogen absorbs everything bluer than Lyman-α (121.6 nm in the
galaxy's frame); we use Inoue et al.'s (2014) mean absorption. At z = 14 that edge lands
at 1.82 µm, inside JWST's F200W filter. The galaxy is bright in the red filters and
absent from F090W, F115W and F150W: it "drops out". The same galaxy at z = 10 drops out
one filter bluer (F115W). That is how the three redshift windows of the selection
(F115W, F150W and F200W dropouts) arise. GS-z14-0's measured fluxes (black) follow the
model; in F200W, which straddles the break, the measured flux falls below it, as the
damped absorption of section 3 predicts.

### 2. Spectra of the record holders

![record spectra](figures/fig02_record_spectra.png)

NIRSpec's prism spreads the light from 0.6 to 5.3 µm at low resolution (R ≈ 30–300),
enough to see the break directly. We fit each spectrum with the power law × intergalactic
absorption of fig. 1, blurred to the prism's resolution, with three free numbers: z, β
and a scale on the resolution. That scale is needed because the pre-launch resolution
curve is too pessimistic for small sources; Zhou et al. (2026) measure 1.03–1.63× it.

| Galaxy | Line or ALMA redshift | Our break redshift | Source of the line z |
|---|---|---|---|
| MoM-z14 | 14.44 | 14.48 | rest-UV lines (Naidu et al. 2025) |
| JADES-GS-z14-0 | 14.1796 | 14.55 (3 spectra) | ALMA [O III] 88 µm (Carniani et al. 2025) |
| JADES-GS-z12-0 | 12.482 | 13.01 (5 spectra) | C III] and a joint fit (D'Eugenio et al. 2024) |
| JADES-GS-z11-0 | 11.122 | 11.48 (4 spectra) | lines in deeper spectra (Hainline et al. 2024) |
| GN-z11 | 10.6013 (ours) | 10.63 (5 spectra) | many lines (Bunker et al. 2023; fig. 4) |

GS-z13-1-LA, the galaxy at z = 13.0 with strong Lyman-α *emission* (Witstok et al. 2025),
shows the opposite bias. Its own Lyman-α line fills in the break, and our fit lands at
z = 12.80 against the published 13.01. Lyman-α is deliberately *not* masked in the fit:
at the prism's resolution, masking it would hide the break being measured (see Caveats).

### 3. Why break redshifts run high

![break vs lines](figures/fig03_break_vs_lines.png)

The sample has 23 galaxies at z > 9.4 with a redshift from emission lines, and 55 good
prism spectra of them.

- **The offset.** The break fit puts the break a median **Δz = +0.134** too far red
  (≈ 3,760 km/s). 83% of the galaxies come out high, and the scatter (NMAD) is 0.147.
- **The cause.** Refitting with a damped Lyman-α absorber at the galaxy's redshift
  explains it. The neutral-hydrogen column the refit needs correlates with the offset
  (Pearson r = 0.75 over spectra).
- **The physics.** A column of 10²² atoms per cm² absorbs half the light out to ~25 Å
  redward of Lyman-α in the galaxy's frame. A fit without that absorption moves the break
  there: Δz ≈ 0.25 at z = 11, and 0.28 on the noiseless test spectrum (right panel, curve).

| Galaxy | Δz (break − line) | log N_HI needed |
|---|---|---|
| JADES-GS-z12-0 | +0.53 | 22.5 (D'Eugenio et al. 2024: 22.1 +0.2/−0.3) |
| JADES-GS-z14-0 | +0.37 ± 0.03 | 22.1 (Carniani et al. 2024: 22.23) |
| JADES-GS-z11-0 | +0.36 | 22.3 |
| GHZ2 | +0.20 | 21.7 |
| MoM-z14 | +0.04 | 19.8 |
| GN-z11 | +0.03 | 20.0 |

So some galaxies (GN-z11, MoM-z14) have little dense gas in front of them, while others
(GS-z14-0, GS-z11-0, GS-z12-0) are wrapped in it; brightness is no guide, since GS-z14-0
is brighter than MoM-z14. A redshift from the break alone can be wrong by 0.3–0.5. Only the
emission lines (or ALMA) give the true value.

Seven DJA spectra were set aside before this comparison (`data/derived/excluded_spectra.json`):

- **GS-z14-0's neighbour.** Three spectra listed for GS-z14-0 take in its z = 3.48
  neighbour: two have the slit centred on the neighbour (0.37″ away in DJA's positions), and
  DJA marks the third as a merged spectrum of both.
- **Off target.** One spectrum listed for Heintz et al. (2026)'s 'GS-z10' is centred 0.62″
  away, on another source.
- **Neighbour comments.** Two carry a DJA comment about a neighbour (EGS-54833, GHZ9).
- **Conflicting redshift.** One has a secure DJA redshift that contradicts the target's
  (COSMOS-107634: DJA z = 1.80; Donnan et al. 2026b give 10.10).

### 4. GN-z11's emission lines

![GN-z11 lines](figures/fig04_gnz11_lines.png)

GN-z11 was the redshift record holder before JWST. JADES observed it with NIRSpec's
gratings (R ≈ 1000). Fitting 14 line groups in the same exposures that Bunker et al.
(2023) analysed gives:

- **The redshift.** The systemic redshift is **z = 10.60127 ± 0.00035**, from [Ne III],
  [O II], Hγ, Hδ and C III]. Bunker et al. found 10.6034 ± 0.0013, 1.6σ apart.
- **The nitrogen lines.** Both are clearly there: **N III] 1750 at 10σ**
  (17.4 ± 1.8 × 10⁻¹⁹ erg s⁻¹ cm⁻²; Bunker: 14.4 ± 1.5) and **N IV] 1486 at 7σ** (11.3 ±
  1.6; Bunker: 8.8 ± 1.8).
- **Why they matter.** For a galaxy seen 430 Myr after the Big Bang these are startlingly
  strong.
  Cameron et al. (2023) infer more than four times the Sun's ratio of nitrogen to
  oxygen. That points to very dense star clusters or supermassive stars, or perhaps an
  accreting black hole.
- **The fluxes overall.** Our fluxes from DR4's reduction of the same exposures are a
  median **0.86×** Bunker's over 11 lines; the nitrogen lines come out 1.2–1.3×.
- **C IV.** It has emission plus blueshifted absorption, a P Cygni profile, so only the
  net is compared: ours −0.7 ± 1.8, theirs −0.2 ± 2.8 (× 10⁻¹⁹).
- **A second observation.** Another JADES observation of GN-z11, through a different
  shutter, gives fluxes 0.65× as large. How much light falls in the slit depends on where
  the galaxy sits in it.

### 5. The record and the clock

![records](figures/fig05_records_and_time.png)

**The record.**

- **Before JWST.** The galaxy redshift record crept from z ≈ 5 in the 1990s to GN-z11's
  11.1 (Oesch et al. 2016, from HST grism data). JWST then pushed it to 13.2 within six
  months of its first images (Curtis-Lake et al. 2023), and to 14.18 (GS-z14-0) and 14.44
  (MoM-z14) by 2025.
- **Claims that fell.** Three claims of the same era did not survive:
  - HD1 at z = 13.3 turned out to be at z = 4.0;
  - CEERS-93316's photometric z = 16.4 became a dusty z = 4.9 galaxy with strong emission
    lines;
  - F200W-dropout candidates at z ≈ 15–30 that were followed up with NIRSpec turned out
    to be lower-redshift interlopers (Castellano et al. 2025).
- **Where it stands.** As of October 2026 MoM-z14 still holds the record (Fontana et al.
  2026).

**The clock.** The right panel converts redshift to time since the Big Bang, t(z) = ∫ dz /
[(1 + z) H(z)]. It uses D3's own fit to the Planck temperature spectrum (H0 = 66.66
km/s/Mpc, Ωm = 0.325; age of the universe 13.826 Gyr). With Planck 2018's full result
(H0 = 67.66, age 13.787 Gyr) every early time is 0.7% longer:

| Galaxy | z | Age of the universe (D3) | (Planck 2018) |
|---|---|---|---|
| MoM-z14 | 14.44 | 281.2 Myr | 283.1 Myr |
| JADES-GS-z14-0 | 14.1796 | 288.5 Myr | 290.4 Myr |
| JADES-GS-z14-1 | 13.86 | 297.9 Myr | 299.9 Myr |
| JADES-GS-z13-1-LA | 13.01 | 325.5 Myr | 327.7 Myr |
| GN-z11 | 10.6013 | 432.4 Myr | 435.2 Myr |

The light of GS-z14-0 left it 13.54 billion years ago, when the universe was 2.1% of its
present age. The universe was then 15.2 times smaller (1 + z), and the light's wavelength
has been stretched by the same factor on the way.

### 6. Picking dropouts by colour

![colour-colour](figures/fig06_colour_colour.png)

We apply Whitler et al.'s (2025) selection to the DR5 catalogue unchanged. The fluxes are
measured in 0.1″-radius circles on images matched to the F444W resolution. A source must:

- **Have a break.** It must be ≥ 1.3 mag fainter in the dropout filter than in the next
  one.
- **Be blue redward of the break.** The slope must be < 1 mag, which rejects dusty
  galaxies and brown dwarfs.
- **Lie off the diagonal.** It must sit away from the diagonal where red interlopers
  crowd. The break must exceed slope + 1.3.
- **Be missing from the bluer filters.** It must be < 2σ in every filter bluer than the
  dropout one (one of them may exceed 2σ if the break is > 3 mag).
- **Be detected.** It must be detected at 5σ in several red filters, and at 2σ in all of
  them.
- **Be clear of bright neighbours.** A source with a bright neighbour (FLAG_BN = 2) needs
  a break > 3 mag.

JADES's own photometric redshifts must also put more than half the probability above the
window's lower limit (z = 8, 11 or 15).

Our cut-flow against Whitler's, both fields:

| Window | Ours, after colour cuts | Whitler, after colour cuts | Ours, final | Whitler (after their inspection) |
|---|---|---|---|---|
| F115W (z ≈ 8.5–12) | 415 | 417 | **341** | 325 → **309** |
| F150W (z ≈ 12–16) | 72 | 124 | **47** | 85 → **63** |
| F200W (z ≈ 16–22.5) | 10 | 90 | **6** | 75 → **0** |

The F115W selection matches to 0.5%. The F150W and F200W ones keep fewer sources, which is
unexplained. Whitler et al. worked from JADES's internal 2024 catalogue, with different
photometry near the detection limit, and inspected every candidate by eye. We use the
public DR5 catalogue and no visual inspection.

### 7. Photometric against spectroscopic redshifts

![photo-z](figures/fig07_photoz_vs_specz.png)

JADES's photometric redshifts come from EAZY fits of galaxy templates to the photometry.
We compare them with 59 secure DR4 NIRSpec redshifts (flags A–C) at z > 8:

- **They are good.** The median offset is +0.030, the scatter (NMAD) 0.027, and 2% are
  catastrophic outliers (off by more than 0.15 × (1 + z)).
- **They run slightly high.** This has the same cause as fig. 3: damped absorption or weak
  Lyman-α makes the break look redder than the template's.
- **Purity.** All 21 selected dropouts with a DR4 spectrum are confirmed at z > 7.

### 8. Completeness: how many galaxies does the search miss?

![completeness](figures/fig08_completeness.png)

**The simulation.** For each field, 2 million fake galaxies with random z (7.5–23),
brightness (M_UV −23 to −16) and colour (β = −2.3 ± 0.3) are each given:

- the noise of a random spot in the survey (from the catalogue's own error maps);
- the measured aperture losses, described below;
- a chance of a bright neighbour.

They then go through the same cuts as the real catalogue. The fraction recovered
(top row) times the cosmic volume behind the field gives the *effective volume* V_eff
(bottom row).

**Sizes matter.**

- **The aperture loss.** Galaxies at z > 9 are small (≈ 0.05–0.1″) but not points. The
  0.1″ aperture, corrected to total *as if* for a star, misses a median **0.34 mag** of
  their light (16–84%: 0.19–0.60 mag). This comes from the 69 selected galaxies whose
  large-aperture (Kron) flux has S/N ≥ 8.
- **Its effect.** Ignoring it (dashed curves) would overstate V_eff at M_UV = −19 by 27%
  (F115W), 39% (F150W) and 89% (F200W), and put every galaxy 0.34 mag too faint.

**Checked against confirmed galaxies.** The simulation expects 13.4 of the 33
spectroscopically confirmed z = 8.5–12 galaxies brighter than −18.5 to be selected;
**17** are. The real misses fail these cuts first:

| First cut failed | Galaxies |
|---|---|
| break too weak | 9 |
| bright neighbour | 4 |
| blue-filter signal | 2 |
| diagonal | 1 |

At z = 12–16 the simulation expects 2.7 of 5 and 2 are selected.

### 9. The ultraviolet luminosity function

![UV luminosity function](figures/fig09_uv_luminosity_function.png)

φ(M_UV) is the number of galaxies per cubic megaparsec per magnitude:

φ = N / (V_eff ΔM)

- **N** is the number of galaxies in a 0.5-mag bin.
- **M_UV** comes from each galaxy's total flux in a filter redward of the break,
  K-corrected to rest 1500 Å. Its redshift is the spectroscopic one where available,
  otherwise JADES's photometric one.
- **The errors** are Poisson (Gehrels 1986), with cosmic variance from the halo model
  added (two fields are two small patches of the universe).

**Against Whitler et al. (2025), in their own bins:**

| Window | M_UV | Ours (Mpc⁻³ mag⁻¹) | Whitler | N (expected from Whitler's φ) |
|---|---|---|---|---|
| F115W | −21.4 | 2.3 × 10⁻⁶ | 4.0 × 10⁻⁶ | 2 (3.4) |
| F115W | −20.4 | 2.2 × 10⁻⁵ | 3.6 × 10⁻⁵ | 18 (28.9; P(≤18) = 0.02) |
| F115W | −19.4 | 1.67 × 10⁻⁴ | 1.70 × 10⁻⁴ | 102 (104) |
| F150W | −20.5 | 0 | 8.4 × 10⁻⁶ | 0 (6.7; P = 0.001) |
| F150W | −19.5 | 2.8 × 10⁻⁵ | 3.4 × 10⁻⁵ | 16 (19.2) |

**The faint end agrees.** At z ≈ 10 our faint bins agree with Whitler and with Donnan et
al. (2024) to 10–35%; Finkelstein et al. (2024)'s z ≈ 9 values are 2–5× higher.

**The bright end is short of galaxies.** The section 10–11 images show why:

- **The look-alikes.** Nine F150W-window sources brighter than −19.6 have everything a z ≈
  12–16 galaxy should have except that they fail the neighbour, blue-filter or diagonal
  cut. GS-z14-0 itself is one of them (M_UV = −21.1). Five such F115W sources are brighter
  than −20.
- **What fixes it.** Whitler et al.'s inspection and photometry recover such galaxies; an
  automated cut-based search does not.
- **The point-source alternative.** Open circles show the same estimate if every galaxy
  were a point source: 0.2–0.4 dex lower at a given brightness.

### 10. The deep field around GS-z14-0

![deep field](figures/fig10_deep_field.png)

This is 2′ × 2′ of GOODS-S around GS-z14-0, in seven NIRCam filters:

- **The colours.** Blue = F090W + F115W, green = F150W + F200W, red = F277W + F356W +
  F444W, combined with the Lupton et al. (2004) arcsinh stretch used in G1, so faint
  galaxies show without saturating bright ones.
- **The pixels.** They were read straight out of the 38 GB DR5 mosaics by byte range
  (~140 MB in total).
- **The markers.** Circles mark galaxies with spectroscopic z > 9; squares mark our
  dropouts.

GS-z14-0 is the faint red dot beside a larger galaxy at z = 3.48 (zoom). That neighbour is
why our automated cuts miss it. An F150W dropout with photometric z = 13.2 lies 3″ east,
a reminder that the first galaxies may cluster.

### 11. Filmstrips: real galaxies and impostors

![filmstrips](figures/fig11_filmstrips.png)

Each row is one source in seven filters, blue to red, on a single linear grey scale, so
"absent" means absent.

- **Real galaxies (black labels).** The confirmed galaxies vanish blueward of their break.
  For GS-z14-0 the blue panels show its z = 3.48 neighbour instead.
- **What can fool a search (orange labels).**
  - **Our best F200W dropout** (photo-z 18.4) is real in the red filters but has no
    spectrum.
  - **Another F200W dropout** (photo-z 19.6) sits on an image streak.
  - **A GOODS-N F200W dropout** has a best-fit redshift of 4.2: a red, dusty galaxy can
    mimic the break.
  - **The brown dwarf JADES-GS-BD-5** is bright in F356W and F444W and nearly invisible
    bluer, like a high-z galaxy. Its red slope (F200W − F356W = 3.9 mag) gives it away.

The six F200W candidates:

| Candidate (DR5 ID) | Photometric z | Why it is not trusted |
|---|---|---|
| GOODS-S 386437 | 18.35 | best one: P(z) prefers high z by Δχ² = 14; no spectrum yet |
| GOODS-S 388545 | 22 | its medium-band fluxes (F335M, F410M ≈ 0) contradict its wide-band ones (3.7, 2.7 nJy) |
| GOODS-S 406681 | 19.6 | on an image streak; negative Kron fluxes |
| GOODS-N 1045834, 1048185, 1200210 | best fit 4.2–4.9 | high-z probability only 0.51–0.70 |

### 12. How common are bright galaxies at each redshift?

![phi vs z](figures/fig12_bright_galaxies_vs_z.png)

Every published density at M_UV ≈ −20 is set against redshift: 38 points from 18 papers,
with Donnan et al. 2024 in blue, Finkelstein et al. 2024 in orange and ours in black.

**The halo model (aqua).** It is a deliberately simple "no new physics" expectation:

- Dark-matter halos grow (mass function of Yung et al. 2024, accretion rates of Fakhouri
  et al. 2010).
- A fraction ε(M_halo) of the gas they accrete turns into stars.
- ε(M_halo) is fixed so that the model reproduces the pre-JWST luminosity function at
  z ≈ 8 (Bouwens et al. 2021).

Nothing else changes. Then:

| z | Published densities ÷ model (median, range) | Points (papers) | With 1 mag bursty scatter | Fraction of the ε = 1 ceiling (max) |
|---|---|---|---|---|
| 8.5–10.5 | 1.9× (0.6–4.1) | 18 (12) | 1.3× | 0.8% |
| 10.5–11.5 | 4.3× (1.4–9.3) | 7 (6) | 2.1× | 0.7% |
| 11.5–13.5 | 14× (1.7–62) | 10 (8) | 3.0× | 1.9% |
| 13.5–15.5 | 96× (39–284) | 3 (3) | 13× | 2.6% |

- **Real and growing.** The excess is real and grows with redshift. But the studies scatter
  by more than an order of magnitude at z ≳ 12: from 3 × 10⁻⁶ (Weibel et al. 2025,
  McLeod et al. 2026, Franco et al. 2025) to 7.8 × 10⁻⁵ (Bouwens et al. 2023a) at
  z ≈ 12.5.
- **Explanations.** Bursty star formation (the same mean efficiency, but galaxies flicker
  bright) removes most of it up to z ≈ 13. Higher efficiency at early times, little dust,
  or a top-heavy initial mass function are the other proposed explanations.
- **Not impossible.** No measurement comes close to the ceiling where every accreted
  baryon turns into stars at once. Nothing here strains ΛCDM itself. What the data
  overturned were the pre-JWST assumptions about how efficiently, and how steadily, the
  first galaxies make stars.
- **Our points.** 2.2× at z = 9.7 (49 galaxies) and 1.6× at z = 12.4 (2 galaxies; low for
  the reason given in section 9). For F200W only an upper limit:
  φ < 2.9 × 10⁻⁶ Mpc⁻³ mag⁻¹ (1σ) if none of the candidates is real.

---

## Background, in brief

- **Redshift.** The universe expands, so light from a distant galaxy arrives stretched:
  every wavelength multiplied by 1 + z. A galaxy at z = 14 is seen as it was when the
  universe was 1/15 of its present size. Its ultraviolet light now arrives in the
  infrared, which is why the first galaxies need an infrared telescope.
- **Why JWST.** Its 6.5 m mirror collects about seven times the light of Hubble's
  2.4 m, and its instruments work out to 5 µm, where Hubble stops at 1.7 µm. NIRCam takes
  images through filters; NIRSpec takes spectra through a grid of tiny shutters.
- **Absolute magnitude, M_UV.** This is how bright a galaxy would look at 1500 Å (in its own
  frame) from 10 parsecs. Lower is brighter, and 5 magnitudes is a factor of 100.
  Through the standard conversion (Madau & Dickinson 2014, Chabrier IMF):
  - M_UV = −20 corresponds to about 3 M☉ of new stars per year, if there is no dust;
  - the Milky Way today makes 1–2 M☉/yr, in a galaxy hundreds of times more massive.
- **Luminosity function.** This is the census of galaxies by brightness. It is the main
  number theories of galaxy formation predict.
- **Effective volume.** The survey covers 0.065 square degrees. At z = 9–12 that is a
  volume of ~10⁶ Mpc³, but only the part where a galaxy of a given brightness would be
  *found* counts.
- **Cosmic variance.** Galaxies cluster, so a small field can land on a crowded or an empty
  patch. For the galaxies in our bins this adds 15–25% uncertainty on top of the counting
  noise.
- **Halo model and abundance matching.** In ΛCDM galaxies form inside dark-matter halos
  whose number is known precisely from simulations. If the n-th brightest galaxy lives in
  the n-th most massive halo, a luminosity function implies an efficiency: the fraction of
  the halo's gas turned into stars.
- **Damped Lyman-α absorbers.** These are gas clouds with ≥ 2 × 10²⁰ hydrogen atoms per cm².
  The absorption line is then so strong that its wings, from the natural (Lorentzian) width
  of the transition, block light tens of Å away. Near the first galaxies such gas seems
  common (Heintz et al. 2024, 2026).

## Method

| Step | Module | What it does |
|---|---|---|
| downloads | `fetch_data.py`, `remote.py` | byte-range reads of the DR5 catalogues and mosaics; DR4 catalogues/spectra; DJA spectra; filter curves; manifest with SHA-256 |
| catalogue | `catalog.py` | six catalogue extensions → per-column arrays |
| survey | `survey.py` | footprint and depth maps from the catalogue (areas, 5σ depths) |
| selection | `selection.py` | Whitler et al. (2025) cuts + EAZY P(z), the cut-flow, matches to DR4 spectra |
| completeness | `completeness.py` | injection-recovery of 2 million fake galaxies per field, run with and without aperture losses |
| luminosity function | `lf.py` | M_UV, the 1/V_eff estimator, Gehrels errors, cosmic variance |
| halo model | `halo.py` | colossus mass functions and bias, abundance matching, cosmic variance in a box |
| IGM | `igm.py` | Inoue et al. (2014) mean absorption, Gunn–Peterson depth, damping wing, DLA Voigt profile |
| break fits | `breakfit.py`, `spectroscopy.py` | grid fits of prism spectra (bare IGM, + damping wing, + DLA), vetting of DJA spectra, break vs lines |
| lines | `lines.py`, `spectroscopy.py` | Gaussian line fits (tied multiplets, pixel-integrated), GN-z11's systemic z and fluxes |
| cosmology | `cosmology.py` | D3's ΛCDM: ages, distances, volumes (photons, massive neutrino, Λ) |
| literature | `literature.py`, `literature/` | 30 JWST and 7 pre-JWST LF papers, 11 papers of pre-JWST model predictions, records, GN-z11 lines, brown dwarfs, DR5 facts; each number with where it was read |
| images | `cutouts.py` | mosaic pieces, Lupton RGB composites |
| checks | `analysis.py` → `results.json` | every comparison with the literature quoted in this README |

The selection criteria follow Whitler et al. (2025). They and the other analysis choices
are collected in `config.py`.

## Validation

| Check | Ours | Reference |
|---|---|---|
| survey area, 8-band core | 148.2 / 84.4 arcmin² (GOODS-S/N) | 151 / 89 (Johnson et al. 2026) |
| 5σ depths, 7 bands × 2 fields | within 0.08 / 0.12 mag | Robertson et al. 2026, Table 1 |
| F115W dropouts after colour cuts | 415 | 417 (Whitler et al. 2025) |
| purity | 21/21 selected dropouts with spectra at z > 7 | — |
| photometric z at z > 8 (59 galaxies) | median +0.030, NMAD 0.027, 2% outliers | JADES DR4 spectroscopy |
| GS-z14-0's damped column | log N_HI ≈ 22.1 | 22.23 (Carniani et al. 2024) |
| GN-z11 systemic z | 10.60127 ± 0.00035 | 10.6034 ± 0.0013 (Bunker et al. 2023) |
| GN-z11 line fluxes, same exposures | median 0.86× over 11 lines | Bunker et al. 2023 (5-pixel extraction) |
| LF, F115W, M_UV = −19.4 | 1.67 × 10⁻⁴ | 1.70 × 10⁻⁴ (Whitler et al. 2025) |
| halo model at z ≈ 8 | reproduces Bouwens et al. (2021) to 0.0008 dex | by construction |
| ages, distances, volumes | within 7 × 10⁻⁶ | astropy with the same parameters |
| self-checks | 68 of 68 pass | `test_physics.py` |

The self-checks (`python test_physics.py`, ~10 s) compare against independent answers:

- **Cosmology and the IGM.**
  - The cosmology against astropy.
  - The damping-wing integral against its derivative.
  - The Gunn–Peterson depth against an evaluation with astropy's constants.
  - The DLA profile against the Lorentzian wing from the atomic constants.
  - Inoue et al.'s Lyman-α forest against the measured opacity (Becker et al. 2013:
    within 7% at z = 2.5–4).
- **Photometry and statistics.**
  - K-corrections against the power law.
  - Gehrels limits against exact Poisson limits.
- **Selection.** The cuts on fake galaxies, dusty galaxies and dwarfs, and on two real
  catalogue rows.
- **Fits.**
  - Break and DLA fits on fake spectra (redshift recovered exactly; DLA shift 10% from the
    analytic estimate).
  - Line fits on a fake grating spectrum.
- **Images and downloads.**
  - The Lupton composite against astropy's.
  - The DJA vetting rules.
  - The multi-range download code against a fake Apache server.

## Data and credits

- **JADES Data Release 5** (NIRCam photometry and mosaics of GOODS-S and GOODS-N):
  - The papers are Robertson et al. 2026 (arXiv:2601.15956; catalogue) and Johnson et al.
    2026 (arXiv:2601.15954; images).
  - As of December 2026 the files are only at the team's temporary server
    (http://slate.ucsc.edu/~brant/jades-dr5/; its https certificate has expired). They
    will move to MAST (DOI 10.17909/8tdj-8n28).
  - We read six of the twelve catalogue extensions (2.7 GB of the 9.3 GB files) and
    ~140 MB of mosaic pixels, all by HTTP byte range.
  - Each file's SHA-256 is in `data/manifest.json`, so a later copy from MAST can be
    compared.
- **JADES Data Release 4** (NIRSpec), from MAST:
  - redshifts and line fluxes (Curtis-Lake et al. 2025; Scholtz, Carniani et al. 2025);
  - 1D spectra of the named galaxies (5-pixel extraction).
- **DAWN JWST Archive** (DJA), which reduces all public NIRSpec spectra with one pipeline
  (G. Brammer's msaexp, version 4 here): prism and grating spectra of 67 high-z galaxies,
  plus the z = 4.9 impostor CEERS-93316 and 25 brown dwarfs. It is used for the galaxies
  outside the JADES fields and as a second reduction of the JADES ones.
- **Filter curves:** SVO Filter Profile Service. **IGM coefficients:** Inoue et al. (2014),
  as distributed with eazy-py. **NIRSpec resolution:** JDox dispersion tables.
- **Published numbers** (`literature/`, each with the place it was read):
  - luminosity functions from 30 JWST papers (326 binned values from 29 of them, 357 fit
    parameters from 23);
  - pre-JWST luminosity functions (mostly Hubble) from 7 papers (188 rows), including the
    Bouwens et al. (2021) one that calibrates the halo model;
  - predictions of 8 pre-JWST models (simulations, semi-analytic and empirical models) from
    11 papers (434 rows);
  - 78 spectroscopic redshifts of 70 objects above z = 9.5;
  - the redshift-record history;
  - GN-z11's lines (Bunker et al. 2023);
  - 35 brown dwarfs in JWST fields;
  - the DR5 papers' facts.

  The literature files' own READMEs list the conflicts found between papers.
- **Cosmology:** D3 (`09-planck-cmb`) for every clock and volume; Planck 2018 for
  comparison.
- **Methods borrowed from this atlas:** G1 (`13-galaxy-composites`, Lupton colour
  composites) and J3 (`24-galaxy-life-cycle`, UV luminosity ↔ star formation).

## Caveats and deviations from the plan

- **No visual inspection, so the automated selection misses real galaxies.**
  - **What the papers do.** Every published high-z luminosity function inspects its
    candidates by eye and often re-measures their photometry.
  - **What happens here.** Our cuts reject GS-z14-0 itself. Light from its z = 3.48
    neighbour, 0.35″ away, gives a 2.2σ signal in F115W. That signal and the neighbour
    flag each demand a break of more than 3 mag, and GS-z14-0's is 2.44.
  - **The bright end.** Of the nine bright F150W look-alikes of section 9, seven fail the
    same way (neighbour flag or blue-filter signal) and two fail the diagonal colour cut.
    This is the main reason our bright-end densities are below Whitler et al.'s.
  - **Why not simulated.** The completeness simulation does not model neighbour light
    (only the probability of a neighbour flag), so it cannot correct for this.
- **The F150W/F200W cut-flows differ from Whitler et al.'s** (72 vs 124 and 10 vs 90 after
  the colour cuts) for reasons we could not pin down. They used JADES's internal 2024
  catalogue, not DR5.
- **The completeness simulation leaves things out:**
  - no Lyman-α emission and no damped absorption in the fake galaxies;
  - a single colour distribution;
  - the photometric-redshift step is assumed to keep every real galaxy;
  - the size distribution comes from galaxies that were found, so large faint ones, which
    are missed more often, are under-represented.
- **The luminosity function is deliberately simple:**
  - the 1/V_eff estimator;
  - no correction for scatter in M_UV (Eddington bias);
  - no interloper subtraction beyond the cuts.

  The published luminosity functions are the result to trust; ours shows how they are
  made.
- **Literature numbers are not homogenised.** Each paper's φ is in its own cosmology
  (h = 0.67–0.71), bins and magnitude definition. The ±0.3 mag window around M_UV = −20 in
  fig. 12 takes every published bin centred there.
- **The halo model is one model.**
  - Other halo mass functions, each recalibrated at z ≈ 8, change the prediction at
    M_UV = −20 by 2–13% at z = 10 and by 21–30% at z = 14 (Reed et al. 2007; Watson et al.
    2013). Sheth & Tormen (1999), fitted to low-redshift simulations, gives 1.3–2.0× more.
  - The z ≈ 8 calibration inherits Bouwens et al. (2021)'s uncertainties.
  - "Bursty" is a single 1 mag scatter, not a physical model.
- **Lyman-α masking.** An early version of the break fit masked ±2 resolution elements
  around Lyman-α, as one does for metal lines. At the prism's resolution near 1.5 µm that
  window spans ±0.7 in redshift, so it hid the very break being measured. Lyman-α is now
  left in. The cost is a known bias for strong Lyman-α emitters (GS-z13-1-LA, section 2).
- **DJA spectra need vetting.** A 0.5″ search radius picked up spectra of GS-z14-0's
  neighbour and of neighbours of other targets. Seven spectra were excluded by position,
  DJA grade and DJA comments.
- **GHZ9 is ambiguous.** Its two remaining spectra give a break *below* its line redshift
  (Δz = −0.33). Its DJA spectrum is flagged for a neighbour, so it is left out of the
  galaxy table above.
- **Published redshifts conflict.**
  - **COSMOS-107634:** Donnan et al. (2026b) give z = 10.10; DJA's secure grade-3 redshift
    is 1.80. It is excluded.
  - **CEERS2_588:** lines give z = 11.043; DJA's (break-based) value is 11.64; ours is
    11.57.
  - **More.** The literature README lists further conflicts.
- **GN-z11's fluxes are 14% below Bunker et al.'s** (median of 11 lines in the same
  exposures). This is probably the different DR4 reduction and flux calibration. The
  redshift agrees to 1.6σ.
- **Bugs found by the self-checks, both fixed.**
  - **Galaxy ages.** The age integral first approximated the universe before z = 3000 as
    radiation-only. But z = 3000 is close to matter–radiation equality (z ≈ 3400), and
    every age came out 20,000 years too long: GS-z14-0 at 288.6 Myr instead of 288.5. The
    integral now uses the exact matter + radiation solution there and agrees with astropy
    to 6 × 10⁻⁶.
  - **GN-z11's line names.** Three of Bunker et al.'s line names (N III], O III], Mg II)
    first failed to match ours, so they were silently left out of the flux comparison.
    The lookup is now exact and fails loudly.
- **The plan said "DR5 from MAST".** DR5 was not yet at MAST in December 2026; see Data.

## Running it

```bash
cd astrophysics/78-first-galaxies
python run.py               # fetch what is missing (~3.2 GB the first time), every analysis
                            # step, the 12 figures, results.json and a summary
python run.py --force       # recompute every cached step (~10 min with 6 worker processes)
python run.py --check       # also run the 68 self-checks (~10 s)
python fetch_data.py        # downloads only (groups: catalog dr4 filters igm instrument
                            # spectra stamps deepfield)
python test_physics.py      # the self-checks alone
```

You need:

- the shared `.venv` with numpy, scipy, pandas, astropy, matplotlib and colossus;
- CAMB, used once for D3's σ8;
- D3's results (`09-planck-cmb/data/results.json`). If they are missing, the published D3
  numbers in `config.py` are used.

The first run reads the DR5 catalogues at the UCSC server's ~1–2 MB/s, so allow an hour or
more. After that everything runs offline. `data/` (raw downloads, caches, derived files,
logs) is git-ignored.
