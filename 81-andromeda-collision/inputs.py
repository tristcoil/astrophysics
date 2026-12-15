"""Every measured input, with the sentence of the paper it comes from, and the scenarios built from them.

Each value carries one or more *quotes*: exact passages of the paper's own text (LaTeX source
from arXiv, or the text layer of a PDF). ``literature.py`` checks that every quote occurs in
that paper (whitespace collapsed), so a typo here cannot go unnoticed.

Units follow Sawala et al. (2025), whose code this project re-implements: masses in 1e10 Msun,
proper motions in micro-arcseconds per year (uas/yr), velocities in km/s, distance moduli in mag.
Proper motions are heliocentric: mu_alpha* = mu_alpha cos(delta) and mu_delta. (Kallivayalil
et al. 2013 quote mu_W = -mu_alpha*, and mu_N = mu_delta.)
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class Value:
    mean: float
    sigma: float
    unit: str
    source: str                 # key of config.PAPERS, or 'kahn_woltjer_1959'
    quotes: tuple[str, ...]     # passages that must occur in the source's text
    note: str = ""


# --- the measurements --------------------------------------------------------------------
#
# Names: <galaxy>.<quantity>.<source>. Quantities: m (M200), c (concentration), dmod, pmra
# (mu_alpha*), pmdec, vr (heliocentric line-of-sight velocity).

M = {}


def _add(name, mean, sigma, unit, source, *quotes, note=""):
    assert name not in M, name
    M[name] = Value(mean, sigma, unit, source, tuple(quotes), note)


# Milky Way halo (Sawala et al.'s adopted values, from their review of mass estimates)
_add("MW.m.sawala2025", 100.0, 20.0, "1e10 Msun", "sawala2025",
     r"We adopt a value of $M_{200} = 1 \pm 0.2 \times 10^{12} \Ms$ (excluding the mass of the LMC, which we treat separately).")
_add("MW.c.sawala2025", 10.0, 2.0, "", "sawala2025",
     r"MW \ & $100 \pm 20$ & $10 \pm 2$")

# M31
_add("M31.m.sawala2025", 130.0, 40.0, "1e10 Msun", "sawala2025",
     r"For M31, we adopt $M_{200} = 1.3 \pm 0.4 \times 10^{12} \Ms$.")
_add("M31.c.sawala2025", 10.0, 2.0, "", "sawala2025",
     r"M31 \ & $130 \pm 40$ & $10 \pm 2$")
_add("M31.c.wu2026", 15.0, 2.5, "", "wu2026",
     r"we adopt $c_{\mathrm{M31}}=15\pm2.5$ rather than $10\pm2$ used in \citetalias{Sawala2025}")
_add("M31.dmod.li2021", 24.407, 0.032, "mag", "li2021",
     r"$\mu_0 = 24.407\pm 0.032$~mag ($D=761\pm 11$~kpc) for the gold+silver sample")
_add("M31.vr.watkins2013", -301.0, 1.0, "km/s", "watkins2013",
     r"M31 & 00 42 44.3 & +41 16 09.0 & $779^{+19}_{-18}$ & $-301.0 \pm 1.0$")
# M31 proper motions, oldest first
_add("M31.pmra.hst2012", 45.0, 13.0, "uas/yr", "vdm2019",
     r"{\vec \mu}_{\rm M31,HST} = ( 45 \pm 13 , -32 \pm 12 ) \uasyr",
     note="HST, three fields (Sohn et al. 2012), corrected for internal kinematics as in van der Marel "
          "et al. 2012a; as quoted by van der Marel et al. 2019")
_add("M31.pmdec.hst2012", -32.0, 12.0, "uas/yr", "vdm2019",
     r"{\vec \mu}_{\rm M31,HST} = ( 45 \pm 13 , -32 \pm 12 ) \uasyr")
_add("M31.pmra.dr2", 65.0, (18.0**2 + 16.0**2) ** 0.5, "uas/yr", "vdm2019",
     r"$(65 \pm 18 , -57 \pm 15) \uasyr$ for M31",
     r"each component has an additional residual systematic error of $16 \uasyr$",
     note="Gaia DR2; random 18 and systematic 16 uas/yr added in quadrature")
_add("M31.pmdec.dr2", -57.0, (15.0**2 + 16.0**2) ** 0.5, "uas/yr", "vdm2019",
     r"$(65 \pm 18 , -57 \pm 15) \uasyr$ for M31")
_add("M31.pmra.dr2hst", 49.0, 11.0, "uas/yr", "vdm2019",
     r"{\vec \mu}_{\rm M31,DR2+HST} = ( 49 \pm 11 , -38 \pm 11 ) \uasyr",
     note="weighted average of Gaia DR2 and HST (Sawala et al.'s 'vdM2019' variant)")
_add("M31.pmdec.dr2hst", -38.0, 11.0, "uas/yr", "vdm2019",
     r"{\vec \mu}_{\rm M31,DR2+HST} = ( 49 \pm 11 , -38 \pm 11 ) \uasyr")
_add("M31.pmra.edr3", 48.9, 10.5, "uas/yr", "salomon2021",
     r"Blue & $ 48.9 \pm 10.5 $ & $ -36.9 \pm 8.1 $",
     note="Gaia EDR3 blue supergiants (Sawala et al.'s fiducial; their text calls it DR3)")
_add("M31.pmdec.edr3", -36.9, 8.1, "uas/yr", "salomon2021",
     r"Blue & $ 48.9 \pm 10.5 $ & $ -36.9 \pm 8.1 $")
_add("M31.pmra.dr3", 46.9, (11.7**2 + 50.6**2) ** 0.5, "uas/yr", "rusterucci2024",
     r"$46.9\pm11.7(\mathrm{stat})\pm50.6(\mathrm{sys})\mmasyr$ along the right ascension direction",
     note="Gaia DR3 with a local quasar frame; systematic error (90% level) added in quadrature")
_add("M31.pmdec.dr3", -29.1, (9.4**2 + 35.6**2) ** 0.5, "uas/yr", "rusterucci2024",
     r"$-29.1\pm9.4(\mathrm{stat})\pm35.6(\mathrm{sys})\mmasyr$ along the declination direction")
_add("M31.pmra.dr3_5p", 45.9, 8.1, "uas/yr", "wu2025b",
     r"$(\mu_{\alpha}^{*}, \mu_{\delta})_{\rm M31} = (45.9 \pm 8.1,\ -20.5 \pm 6.6)\ \mu\mathrm{as}\,\mathrm{yr}^{-1}$",
     note="Gaia DR3 five-parameter solutions only (Wu et al. 2026's fiducial)")
_add("M31.pmdec.dr3_5p", -20.5, 6.6, "uas/yr", "wu2025b",
     r"$(\mu_{\alpha}^{*}, \mu_{\delta})_{\rm M31} = (45.9 \pm 8.1,\ -20.5 \pm 6.6)\ \mu\mathrm{as}\,\mathrm{yr}^{-1}$")
_add("M31.pmra.dr4_wu", 36.57, 2.15, "uas/yr", "wu2026dr4",
     r"$(\mu_{\alpha^\ast},\mu_\delta)_{\rm all,corr}^{\rm M31} = (+36.57 \pm 2.15,-24.93 \pm 2.29)\,\mu\mathrm{as\,yr}^{-1}$",
     note="Gaia DR4, 1713 supergiants, local quasar zero point")
_add("M31.pmdec.dr4_wu", -24.93, 2.29, "uas/yr", "wu2026dr4",
     r"$(\mu_{\alpha^\ast},\mu_\delta)_{\rm all,corr}^{\rm M31} = (+36.57 \pm 2.15,-24.93 \pm 2.29)\,\mu\mathrm{as\,yr}^{-1}$")
# Gaia Collaboration DR4 (asymmetric errors; shown for comparison, not sampled)
_add("M31.pmra.dr4_gaia_full", 19.0, float("nan"), "uas/yr", "jimenezarranz2026",
     r"$(\mu_{\alpha*,0},\mu_{\delta,0})=(19^{+2}_{-7}\,{}^{+1}_{-2},-68^{+2}_{-17}\,{}^{+5}_{-4})$~\micasyr",
     note="+2/-7 (stat) +1/-2 (sys)")
_add("M31.pmdec.dr4_gaia_full", -68.0, float("nan"), "uas/yr", "jimenezarranz2026",
     r"$(\mu_{\alpha*,0},\mu_{\delta,0})=(19^{+2}_{-7}\,{}^{+1}_{-2},-68^{+2}_{-17}\,{}^{+5}_{-4})$~\micasyr",
     note="+2/-17 (stat) +5/-4 (sys)")
_add("M31.pmra.dr4_gaia_blue", 34.0, float("nan"), "uas/yr", "jimenezarranz2026",
     r"$(\mu_{\alpha*,0},\mu_{\delta,0})=(34^{+7}_{-18},-25^{+1}_{-41})$~\micasyr\ for the blue sample",
     note="+7/-18")
_add("M31.pmdec.dr4_gaia_blue", -25.0, float("nan"), "uas/yr", "jimenezarranz2026",
     r"$(\mu_{\alpha*,0},\mu_{\delta,0})=(34^{+7}_{-18},-25^{+1}_{-41})$~\micasyr\ for the blue sample",
     note="+1/-41")
# van der Marel et al. (2012a) give velocities (km/s at D = 770 kpc), not proper motions
_add("M31.D.vdm2012a", 770.0, 40.0, "kpc", "vdm2012a",
     r"Throughout this paper we adopt $D = 770 \pm 40 \kpc$")
_add("M31.vW.hst_sats2012", -125.2, 30.8, "km/s", "vdm2012a",
     r"{\bf Weighted Av.} & $\ldots$ & -125.2 $\pm$ 30.8 & -73.8 $\pm$ 28.4 \\",
     note="HST proper motions averaged with satellite kinematics ('all methods combined'), "
          "the input of van der Marel et al. 2012b's certain-merger forecast")
_add("M31.vN.hst_sats2012", -73.8, 28.4, "km/s", "vdm2012a",
     r"{\bf Weighted Av.} & $\ldots$ & -125.2 $\pm$ 30.8 & -73.8 $\pm$ 28.4 \\")

# M33
_add("M33.m.sawala2025", 30.0, 10.0, "1e10 Msun", "sawala2025",
     r"For M33, we assume $M_{200} = 3 \pm 1 \times 10^{11} \Ms$")
_add("M33.dmod.ou2023", 24.67, 0.07, "mag", "ou2023",
     r"derived the distance modulus to M33 using O-rich Miras at maximum light together with our improved periods as $24.67 \pm 0.06$~mag",
     r"the same as the recommended value of $24.67\pm0.07$~mag from \citet{2014AJ....148...17D}",
     note="Ou et al. measure 24.67 +- 0.06; Sawala et al. use the +-0.07 of the de Grijs & Bono (2014) "
          "recommended value that Ou et al. say it equals")
_add("M33.dmod.breuval2023", 24.622, 0.030, "mag", "breuval2023",
     r"$\mu = 24.622 \pm 0.030 \, \rm mag$ ($d = 840 \pm 11 \, \rm kpc$)")
_add("M33.vr.mcconnachie2012", -179.2, 1.7, "km/s", "mcconnachie2012",
     r"Triangulum\tablenotemark{k} & 133.6 & -31.3 & 0.041 & 24.54 & 0.06 & 809 & 22 & -179.2 & 1.7",
     note="Sawala et al. use +-1.8 (and +-3.0 in their 2,500-sample runs)")
_add("M33.pmra.dr2", 31.0, 19.0, "uas/yr", "vdm2019",
     r"$(31 \pm 19 , -29 \pm 16) \uasyr$ for M33",
     note="Gaia DR2 alone, random error only. Sawala et al.'s input; their text calls it combined "
          "HST and Gaia DR2, but no HST proper motion of M33 exists")
_add("M33.pmdec.dr2", -29.0, 16.0, "uas/yr", "vdm2019",
     r"$(31 \pm 19 , -29 \pm 16) \uasyr$ for M33")
_add("M33.pmra.vlba", 23.0, 7.0, "uas/yr", "vdm2019",
     r"{\vec \mu}_{\rm M33,VLBA} = ( 23 \pm 7 , 8 \pm 9 ) \uasyr",
     note="water masers (Brunthaler et al. 2005), corrected for M33's rotation")
_add("M33.pmdec.vlba", 8.0, 9.0, "uas/yr", "vdm2019",
     r"{\vec \mu}_{\rm M33,VLBA} = ( 23 \pm 7 , 8 \pm 9 ) \uasyr")
_add("M33.pmra.dr2vlba", 24.0, 7.0, "uas/yr", "vdm2019",
     r"{\vec \mu}_{\rm M33,DR2+VLBA} = ( 24 \pm 7 , 3 \pm 8 ) \uasyr")
_add("M33.pmdec.dr2vlba", 3.0, 8.0, "uas/yr", "vdm2019",
     r"{\vec \mu}_{\rm M33,DR2+VLBA} = ( 24 \pm 7 , 3 \pm 8 ) \uasyr")
_add("M33.pmra.dr3_5p_vlba", 30.6, 5.7, "uas/yr", "wu2026",
     r"M33 & $3.0\pm1.0$ & $10.0\pm2.0$ & $24.670\pm0.070$ & $30.6\pm5.7$ & $19.0\pm5.7$ & $-179.2\pm1.8$",
     note="weighted mean of Gaia DR3 5p (Wu et al. 2025b) and VLBA")
_add("M33.pmdec.dr3_5p_vlba", 19.0, 5.7, "uas/yr", "wu2026",
     r"M33 & $3.0\pm1.0$ & $10.0\pm2.0$ & $24.670\pm0.070$ & $30.6\pm5.7$ & $19.0\pm5.7$ & $-179.2\pm1.8$")
_add("M33.pmra.dr4_wu", 58.41, 2.51, "uas/yr", "wu2026dr4",
     r"$(\mu_{\alpha^*},\mu_\delta)_{\rm all,corr}^{\rm M33} = (+58.41\pm2.51,+10.34\pm2.39)\,\mu\mathrm{as\,yr}^{-1}$")
_add("M33.pmdec.dr4_wu", 10.34, 2.39, "uas/yr", "wu2026dr4",
     r"$(\mu_{\alpha^*},\mu_\delta)_{\rm all,corr}^{\rm M33} = (+58.41\pm2.51,+10.34\pm2.39)\,\mu\mathrm{as\,yr}^{-1}$")
_add("M33.pmra.dr4vlba_wu", 54.39, 2.36, "uas/yr", "wu2026dr4",
     r"$(\mu_{\alpha^*},\mu_\delta)_{\rm DR4+VLBA,hel}^{\rm M33} = (+54.39\pm2.36,+10.19\pm2.31)\,\mu\mathrm{as\,yr}^{-1}$",
     note="inverse-variance mean of Gaia DR4 and VLBA, which differ by 4.8 sigma in mu_alpha*")
_add("M33.pmdec.dr4vlba_wu", 10.19, 2.31, "uas/yr", "wu2026dr4",
     r"$(\mu_{\alpha^*},\mu_\delta)_{\rm DR4+VLBA,hel}^{\rm M33} = (+54.39\pm2.36,+10.19\pm2.31)\,\mu\mathrm{as\,yr}^{-1}$")

# LMC
_add("LMC.m.sawala2025", 15.0, 5.0, "1e10 Msun", "sawala2025",
     r"for the LMC we assume $M_{200} = 1.5 \pm 0.5 \times 10^{11} \Ms$")
_add("LMC.dmod.pietrzynski2019", 18.477, 0.026, "mag", "pietrzynski2019",
     "We therefore adopt 18.477 ± 0.004 (statistical) ± 0.026 (systematic) mag",
     note="statistical 0.004 and systematic 0.026 mag; Sawala et al. sample only the systematic part")
_add("LMC.vr.mcconnachie2012", 262.2, 3.4, "km/s", "mcconnachie2012",
     r"LMC & 280.5 & -32.9 & 0.926 & 18.52 & 0.09 & 51 & 2 & 262.2\tablenotemark{d} & 3.4")
_add("LMC.pmra.kallivayalil2013", 1910.0, 20.0, "uas/yr", "kallivayalil2013",
     r"center-of-mass proper motions: $\mu_{W, {\rm LMC}} = -1.910 \pm 0.020 \masyr$, $\mu_{N, {\rm LMC}} = 0.229 \pm 0.047 \masyr$",
     note="mu_W = -mu_alpha*")
_add("LMC.pmdec.kallivayalil2013", 229.0, 47.0, "uas/yr", "kallivayalil2013",
     r"$\mu_{N, {\rm LMC}} = 0.229 \pm 0.047 \masyr$")

# SMC (a fifth body in one of Sawala et al.'s checks)
_add("SMC.m.sawala2025", 1.5, 0.5, "1e10 Msun", "sawala2025",
     r"SMC \ & $1.5 \pm 0.5$")
_add("SMC.dmod.graczyk2014", 18.99, 0.03, "mag", "graczyk2014",
     r"The four systems clump around a distance modulus of $(m\!-\!M)=18.99$ with a dispersion of only 0.05 mag.",
     r"we obtain a mean distance modulus to the SMC of 18.965 $\pm$ 0.025 (stat.) $\pm$ 0.048 (syst.) mag",
     note="Sawala et al.'s 18.99 +- 0.03 is the clump of four new binaries; Graczyk et al.'s final "
          "value is 18.965 +- 0.025 (stat) +- 0.048 (sys)")
_add("SMC.vr.mcconnachie2012", 145.6, 0.6, "km/s", "mcconnachie2012",
     r"SMC & 302.8 & -44.3 & 0.419 & 19.03 & 0.12 & 64 & 4 & 145.6\tablenotemark{f} & 0.6")
_add("SMC.pmra.kallivayalil2013", 772.0, 63.0, "uas/yr", "kallivayalil2013",
     r"$\mu_{W, {\rm SMC}} = -0.772 \pm 0.063 \masyr$, $\mu_{N, {\rm SMC}} = -1.117",
     note="Sawala et al.'s Extended Data Table 1 prints 722, a typo: their code uses 772")
_add("SMC.pmdec.kallivayalil2013", -1117.0, 61.0, "uas/yr", "kallivayalil2013",
     r"$\mu_{N, {\rm SMC}} = -1.117 \pm 0.061")

# Facts that are not sampled but are quoted in the README
FACTS = {
    "galcen": Value(0, 0, "", "sawala2025", (
        r"We assume Galactocentric coordinates of RA$_\mathrm{GC}= 266.41^{\circ}$, Dec$_\mathrm{GC}=-28.94^{\circ}$ \cite{Reid-2004}, $d_\mathrm{GC}=8.122$~kpc \cite{Gravity-2018}, and a velocity of $(12.9, 245.6, 7.78)$~kms$^{-1}$ with respect to the Sun",)),
    "sawala_truncation": Value(0, 0, "", "sawala2025", (
        r"we truncate all distributions at $\pm 2\sigma$",)),
    "sawala_samples": Value(0, 0, "", "sawala2025", (
        r"For the fiducial model, we use $50000$ MC samples while for all other variants, we use $2500$ samples",)),
    "sawala_median": Value(7.6, 0, "Gyr", "sawala2025", (
        r"For systems that merge, we find a median time of $7.6$~Gyr in the fiducial model, or $8.0$~Gyr adopting a 10~kpc threshold.",)),
    "sawala_abstract": Value(0.5, 0, "", "sawala2025", (
        r"a probability of close to 50\% that there is no Milky Way - Andromeda merger during the next 10 billion years.",)),
    "sawala_m33": Value(0.86, 0, "", "sawala2025", (
        r"with a merger threshold of 20~kpc, we find an $\sim 86\%$ chance of a merger with M31 and a median time of 3.3 Gyr",)),
    "sawala_threshold": Value(20, 0, "kpc", "sawala2025", (
        r"but we find that our results are not sensitive to this particular choice",
        r"we simply assume that any system that passes below a threshold distance will eventually merge, and identify this time as a lower limit for the time of the merger",)),
    "wu2026_fiducial": Value(0.901, 0, "", "wu2026dr4", (
        r"giving a merger probability of $94.3\%$, up from $90.1\%$ in the fiducial model of \citet{Wu2026}",)),
    "wu2026_median": Value(6.5, 0, "Gyr", "wu2026", (
        r"with a median value of $6.5_{-1.5}^{+1.3}$ Gyr",)),
    "wu2026_code": Value(0, 0, "", "wu2026", (
        r"we integrate the orbits using the public code of \citetalias{Sawala2025} with its default settings",)),
    "wu2026_m33_before": Value(0.21, 0, "", "wu2026", (
        r"M33 is less likely to merge with M31 (21\% before and 5\% after the MW–M31 merger)",)),
    "wu2026_m33_none": Value(0.74, 0, "", "wu2026", (
        r"In most realizations (74\%), M33 does not merge with M31 within the integration time",)),
    "wudr4_probability": Value(0.943, 0, "", "wu2026dr4", (
        r"the MW and M31 merge within 10~Gyr in 9431 of the 10,000 realizations",
        r"the median merger time is $5.1^{+1.8}_{-0.6}\,\mathrm{Gyr}$")),
    "wudr4_grid": Value(0, 0, "", "wu2026dr4", (
        r"this probability ranges from $90.7\%$ to $98.1\%$ across the 78 cells centered within the $2\sigma$ ellipse",)),
    "wudr4_inputs": Value(0, 0, "", "wu2026dr4", (
        r"We retain the remaining fiducial priors of \citet{Wu2026} and draw 10,000 sets of initial conditions",)),
    # how the Gaia proper motions improved: months of data and stars used in M31
    "gaia_dr2_dr3_months": Value(34, 0, "months", "rusterucci2024", (
        r"between the DR2 (22 months of data) and the DR3 (34 months of data)",)),
    "gaia_edr3_months": Value(34, 0, "months", "salomon2021", (
        r"based on a continuous observation time of 34 months",)),
    "gaia_dr4_months": Value(66, 0, "months", "wu2026dr4", (
        r"nearly doubles the observing baseline from 34 to 66 months",)),
    "m31_stars_dr2": Value(1084, 0, "", "vdm2019", (
        r"The final samples thus selected contain 1084 sources for M31, and 1518 sources for M33",)),
    "m31_stars_dr4": Value(1713, 0, "", "wu2026dr4", (
        r"we measure the systemic PMs of M31 and M33 from clean samples of 1713 and 1292 disk supergiants",)),
    # timing argument
    "kw1959_inputs": Value(125, 20, "km/s", "kahn_woltjer_1959", (
        "the centers of M31 and of our Galaxy approach each other with a speed of 125 km/sec",
        "their distance apart is 600 kpc",
        "their orbital period must be less than 15 billion years",
        "where D denotes the present distance of the Galaxy to the center of gravity (480 kpc)",
        "The masses of M31 and of the Galaxy with their companions are about 4 X 1011 and 1 X 1011 solar masses",
        "These results indicate that there must be at least 1.5 X 1012 solar masses of inter-")),
    "kw1959_mass": Value(1.8e12, 0, "Msun", "kahn_woltjer_1959", (
        "M*> 1.8X 1012wo",),
        note="OCR of 'M* > 1.8 x 10^12 Msun' (equation 3)"),
    "liwhite2008_inputs": Value(0, 0, "", "liwhite2008", (
        r"\citet{spergel07} give $13.73\pm 0.16$ Gyr",
        r"We adopt the value $784 \pm 21\kpc$",
        r"conclude that $V_{ra} = 130\pm 8\kms$")),
    "liwhite2008_mass": Value(5.32e12, 0.48e12, "Msun", "liwhite2008", (
        r"M_{LG, TA} \approx 5.32 \pm 0.48 \times 10^{12} \msun",
        r"M_{LG,true} = 5.27 \times 10^{12} \msun")),
    "vdm2012a_timing": Value(4.23e12, 0.45e12, "Msun", "vdm2012a", (
        r"$M_{\rm tot,timing} = (4.27 \pm 0.53) \times 10^{12} \Msun$",
        r"tot,timing} = (4.23 \pm 0.45) \times 10^{12} \Msun$",
        r"which should be equal to the age of the Universe $t = 13.75 \pm 0.11 \Gyr$",
        r"Milky Way of $V_{\rm rad,M31} = -109.3 \pm 4.4 \kms$")),
    "partridge2013_lambda": Value(5.95e12, 0.52e12, "Msun", "partridge2013", (
        r"the physical separation between MW and M31 is $r= 784 \pm 21$\,kpc",
        r"the radial velocity is $v=-130 \pm 8\,\textrm{km}\,\textrm{s}^{-1}$",
        r"$\Omega_{\Lambda} = 0.69 \pm 0.02$ and $H_0 = 67.4 \pm 1.4$\,km/sec/Mpc, and the age of the Universe is $13.81 \pm 0.06$\,Gyr",
        r"we derive a Timing Argument mass of $\mta = (5.30 \pm 0.47) \times 10^{12}\,\text{M}_{\sun}$",
        r"we derived $\mtade = (5.95 \pm 0.52) \times 10^{12}\,\mathrm{M_{\sun}}$",
        r"the latest infall values of $r = 770 \pm 40$\,kpc and $v=-109.3 \pm 4.4\,\textrm{km}\,\textrm{s}^{-1}$",
        r"we get $\mta = (4.17\pm0.89) \times 10^{12}\,\text{M}_{\sun}$, and $\mtade = (4.73 \pm 1.03) \times 10^{12}\,\text{M}_{\sun}$, or a mass increase of 13\%"),
        note="a paragraph with Lynden-Bell's r = 785 kpc, v = -123 km/s inputs is commented out of the TeX"),
    "penarrubia2016_mass": Value(2.64e12, 0.4e12, "Msun", "penarrubia2016", (
        r"Our analysis returns a Local Group mass $M_\lg=2.64^{+0.42}_{-0.38}\times 10^{12}M_\odot$",)),
    "sawala2023a_mass": Value(3.2e12, 1.0e12, "Msun", "sawala2023a", (
        r"we infer a total mass of $3.2^{+1.2}_{-0.9} \times 10^{12}\Ms$, significantly below the timing argument prediction",)),
}


# --- scenarios -------------------------------------------------------------------------------
#
# A scenario fixes the prior (mean, sigma) of every sampled quantity. The parameter names and
# the order in which they are drawn are Sawala et al.'s, so that a given seed gives the same
# random numbers here as in their code (common random numbers across scenarios).

GALAXIES = ("MW", "M31", "LMC", "M33", "SMC")   # the order of bodies in Sawala et al.'s arrays
SAMPLING_ORDER = (
    "m_MW", "c_MW",
    "dmod_M31", "pm_ra_cosdec_M31", "pm_dec_M31", "vr_M31", "m_M31", "c_M31",
    "dmod_LMC", "pm_ra_cosdec_LMC", "pm_dec_LMC", "vr_LMC", "m_LMC", "c_LMC",
    "dmod_M33", "pm_ra_cosdec_M33", "pm_dec_M33", "vr_M33", "m_M33", "c_M33",
    "dmod_SMC", "pm_ra_cosdec_SMC", "pm_dec_SMC", "vr_SMC", "m_SMC", "c_SMC",
)
_QUANT = {"dmod": "dmod", "pm_ra_cosdec": "pmra", "pm_dec": "pmdec", "vr": "vr", "m": "m", "c": "c"}


def _p(name: str) -> tuple[float, float]:
    v = M[name]
    return (v.mean, v.sigma)


#: Sawala et al. (2025)'s fiducial priors exactly as in their notebook (``DefineParameters``).
SAWALA_FIDUCIAL: dict[str, tuple[float, float]] = {
    "m_MW": _p("MW.m.sawala2025"), "c_MW": _p("MW.c.sawala2025"),
    "dmod_M31": _p("M31.dmod.li2021"), "pm_ra_cosdec_M31": _p("M31.pmra.edr3"),
    "pm_dec_M31": _p("M31.pmdec.edr3"), "vr_M31": _p("M31.vr.watkins2013"),
    "m_M31": _p("M31.m.sawala2025"), "c_M31": _p("M31.c.sawala2025"),
    "dmod_LMC": _p("LMC.dmod.pietrzynski2019"), "pm_ra_cosdec_LMC": _p("LMC.pmra.kallivayalil2013"),
    "pm_dec_LMC": _p("LMC.pmdec.kallivayalil2013"), "vr_LMC": _p("LMC.vr.mcconnachie2012"),
    "m_LMC": _p("LMC.m.sawala2025"), "c_LMC": (10.0, 2.0),
    "dmod_M33": _p("M33.dmod.ou2023"), "pm_ra_cosdec_M33": _p("M33.pmra.dr2"),
    "pm_dec_M33": _p("M33.pmdec.dr2"), "vr_M33": (-179.2, 1.8),
    "m_M33": _p("M33.m.sawala2025"), "c_M33": (10.0, 2.0),
    "dmod_SMC": _p("SMC.dmod.graczyk2014"), "pm_ra_cosdec_SMC": _p("SMC.pmra.kallivayalil2013"),
    "pm_dec_SMC": _p("SMC.pmdec.kallivayalil2013"), "vr_SMC": _p("SMC.vr.mcconnachie2012"),
    "m_SMC": _p("SMC.m.sawala2025"), "c_SMC": (10.0, 2.0),
}
assert tuple(SAWALA_FIDUCIAL) == tuple(sorted(SAWALA_FIDUCIAL, key=SAMPLING_ORDER.index))


@dataclass(frozen=True)
class Scenario:
    """Priors plus which galaxies take part. ``label`` is for figures and tables."""
    name: str
    label: str
    priors: dict = field(hash=False, compare=False)
    galaxies: tuple[str, ...] = ("MW", "M31", "M33", "LMC")
    clip_sigma: float = 2.0
    note: str = ""

    def with_(self, name, label, galaxies=None, note="", **overrides) -> "Scenario":
        pri = dict(self.priors)
        for k, v in overrides.items():
            assert k in pri, k
            pri[k] = v
        return Scenario(name, label, pri, galaxies or self.galaxies, self.clip_sigma, note)


def _pm(galaxy: str, key: str) -> dict:
    return {f"pm_ra_cosdec_{galaxy}": _p(f"{galaxy}.pmra.{key}"),
            f"pm_dec_{galaxy}": _p(f"{galaxy}.pmdec.{key}")}


SAWALA = Scenario("sawala", "Sawala et al. 2025 fiducial", SAWALA_FIDUCIAL,
                  note="M31 proper motion from Gaia EDR3 (Salomon et al. 2021)")
SAWALA_VDM2019 = SAWALA.with_("sawala_vdm2019", "Sawala et al. 2025, HST+DR2 M31 motion",
                              **_pm("M31", "dr2hst"))
#: Their 2,500-sample runs used vr_M33 sigma = 3.0 (found by matching their stored samples).
SAWALA_2500 = SAWALA.with_("sawala_2500", "Sawala et al. 2025 (2,500-sample runs)", vr_M33=(-179.2, 3.0))
SAWALA_VDM2019_2500 = SAWALA_VDM2019.with_("sawala_vdm2019_2500", "Sawala et al. 2025 HST+DR2 (2,500-sample runs)",
                                           vr_M33=(-179.2, 3.0))
#: Wu et al. (2026): Gaia DR3 5p proper motions, M33 averaged with VLBA, c_M31 = 15 +- 2.5.
WU2026 = SAWALA.with_("wu2026", "Wu et al. 2026 (Gaia DR3 5p)", c_M31=_p("M31.c.wu2026"),
                      **_pm("M31", "dr3_5p"), **_pm("M33", "dr3_5p_vlba"))
#: Wu, Huang & Zhang (2026): Gaia DR4 proper motions, otherwise Wu et al. (2026).
WU_DR4 = WU2026.with_("wu_dr4", "Wu et al. 2026 (Gaia DR4)", **_pm("M31", "dr4_wu"), **_pm("M33", "dr4vlba_wu"))
#: Only the proper motions updated to Gaia DR4 (M31) and DR4+VLBA (M33); every other prior as
#: Sawala et al. (in particular c_M31 = 10 +- 2), to separate the effect of the new motions from
#: Wu et al.'s change of M31's concentration.
DR4_SAWALA_REST = SAWALA.with_("dr4_sawala_rest", "Gaia DR4 motions, other inputs Sawala et al.",
                               **_pm("M31", "dr4_wu"), **_pm("M33", "dr4vlba_wu"))
#: Our preferred measured inputs: Gaia DR4 motions, the 1.3% Cepheid distance to M33
#: (Breuval et al. 2023), McConnachie's M33 velocity error, Wu et al.'s c_M31.
J7_INPUTS = WU_DR4.with_("j7", "J7: Gaia DR4 + Cepheid distance to M33", dmod_M33=_p("M33.dmod.breuval2023"),
                         vr_M33=_p("M33.vr.mcconnachie2012"))


def m31_pm_from_vdm2012a(kind: str = "hst_sats2012") -> tuple[tuple[float, float], tuple[float, float]]:
    """van der Marel et al. (2012a) give (v_W, v_N) in km/s at D = 770 kpc: convert to uas/yr."""
    import config as cfg
    d = M["M31.D.vdm2012a"].mean
    k = cfg.MAS_YR_TO_KMS_PER_KPC * d / 1000.0        # km/s per uas/yr
    vw, vn = M[f"M31.vW.{kind}"], M[f"M31.vN.{kind}"]
    return (-vw.mean / k, vw.sigma / k), (vn.mean / k, vn.sigma / k)


_ra12, _dec12 = m31_pm_from_vdm2012a()

#: The M31 proper motion ladder: each measurement with every other prior at Sawala's fiducial.
PM_LADDER = [
    ("hst_sats2012", "HST + satellites (2012)", {"pm_ra_cosdec_M31": _ra12, "pm_dec_M31": _dec12}),
    ("hst2012", "HST (2012)", _pm("M31", "hst2012")),
    ("dr2", "Gaia DR2 (2019)", _pm("M31", "dr2")),
    ("dr2hst", "DR2 + HST (2019)", _pm("M31", "dr2hst")),
    ("edr3", "Gaia EDR3 (2021)", _pm("M31", "edr3")),
    ("dr3", "Gaia DR3 (2024)", _pm("M31", "dr3")),
    ("dr3_5p", "Gaia DR3 5p (2025)", _pm("M31", "dr3_5p")),
    ("dr4_wu", "Gaia DR4 (2026)", _pm("M31", "dr4_wu")),
]


def scenario_priors_table(sc: Scenario) -> list[tuple[str, float, float]]:
    return [(k, sc.priors[k][0], sc.priors[k][1]) for k in SAMPLING_ORDER]
