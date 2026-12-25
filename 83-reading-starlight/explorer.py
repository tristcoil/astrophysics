"""Write the interactive page "Reading starlight" (one offline HTML file, no libraries).

Four things to do on it, all with the project's own data:

1. pull a cursor through the sequence of stars, 40,000 to 3,000 K, and read the spectrum;
2. switch off one cause at a time in the model atmosphere (saha.py) and see which one makes
   a line come or go, against the measured line strengths;
3. slide a comb of lines over twelve real spectra until it fits, then compare with redshift.py
   and with SDSS;
4. walk across the BPT diagram of 302,440 galaxies and see the gas lines of real ones.

    python explorer.py             # writes figures/starlight_explorer.html
    python explorer.py --force     # rebuilds its data first

Sentences that quote a number get it from the arrays built here, so the page cannot disagree
with the model or with results.json.
"""

from __future__ import annotations

import argparse
import base64
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import figures as F  # noqa: E402  (first: selects the Agg backend)
import blind as B  # noqa: E402
import config as C  # noqa: E402
import emission as G  # noqa: E402
import library as L  # noqa: E402
import plotstyle as P  # noqa: E402
import redshift as Z  # noqa: E402
import saha  # noqa: E402
import spectra as S  # noqa: E402
import stars as St  # noqa: E402
import templates as T  # noqa: E402

TEMPLATE = C.PROJECT_DIR / "explorer_template.html"
OUT = C.FIGURE_DIR / "starlight_explorer.html"
CACHE = C.CACHE_DIR / "explorer.json"


def b64(a, lo: float = 0.0, hi: float = 1.0) -> str:
    """Numbers between lo and hi as one byte each."""
    v = np.nan_to_num((np.asarray(a, float) - lo) / (hi - lo), nan=0.0)
    return base64.b64encode(np.round(np.clip(v, 0, 1) * 255).astype(np.uint8).tobytes()).decode()


def r(x, nd: int = 4):
    """Rounded floats for JSON; None where there is no number."""
    if np.ndim(x):
        return [r(v, nd) for v in np.asarray(x)]
    return round(float(x), nd) if np.isfinite(x) else None


# --- 1. The sequence of stars ---------------------------------------------------------------------------

N_ROWS, LAM_LO, LAM_HI, LAM_STEP, KNOTS, DEPTH_MAX = 96, 3800.0, 7200.0, 2.5, 48, 1.25

#: label, vacuum wavelength, coolest and hottest star in which it is that line that we see
MARKS = (("He II", 4542.9, 31_000, 5e4), ("He II", 4687.0, 31_000, 5e4), ("He II", 5413.0, 31_000, 5e4),
         ("He I", 4027.3, 12_500, 5e4), ("He I", 4472.7, 11_500, 5e4), ("He I", 5877.2, 12_500, 5e4),
         ("He I", 6680.0, 13_000, 5e4),
         ("H\u03b1", 6564.6, 4_600, 5e4), ("H\u03b2", 4862.7, 4_800, 5e4), ("H\u03b3", 4341.7, 5_900, 5e4),
         ("H\u03b4", 4102.9, 5_900, 5e4), ("Ca II K", 3934.8, 3_300, 9_300), ("Ca II H", 3969.6, 3_300, 7_300),
         ("H\u03b5", 3971.2, 8_300, 5e4), ("Ca I", 4227.9, 3_000, 5_500), ("CH", 4305.0, 4_300, 6_500),
         ("Fe I", 5270.0, 4_400, 6_600), ("Mg b", 5176.7, 4_300, 7_500), ("MgH", 5150.0, 3_500, 4_300),
         ("Na D", 5894.6, 3_000, 6_300), ("TiO", 4990.0, 3_000, 3_700), ("TiO", 6230.0, 3_000, 3_900),
         ("TiO", 6760.0, 3_000, 3_900), ("TiO", 7100.0, 3_000, 3_900),
         ("Na D, between the stars", 5894.6, 8_500, 5e4), ("between the stars", 6286.0, 19_000, 5e4))

#: What to look for: hottest temperature of each paragraph, headline, text.
NOTES = (
    (41_000, "Helium that has lost an electron",
     "Only the hottest stars show He II. Their hydrogen lines are thin, although nine out of ten atoms are hydrogen."),
    (31_400, "Helium, and hydrogen on the rise",
     "The He II lines are gone and neutral helium takes over. The sodium line does not belong to the star: it is gas "
     "that the light crossed on its way."),
    (15_000, "Hydrogen takes the stage",
     "Helium fades out while the hydrogen lines, H\u03b1 to H\u03b5, grow wider and wider."),
    (9_850, "Hydrogen at its strongest",
     "The hydrogen lines are widest between 8,500 and 9,000 K. That is how these stars got the letter A: the first catalogues "
     "sorted by the strength of hydrogen, not by temperature."),
    (7_300, "Metals appear",
     "Hydrogen weakens and calcium, the K line at the violet end, grows with every step down."),
    (5_980, "Stars like the Sun",
     "Calcium H and K are the strongest lines in sight, iron and magnesium crowd the blue, and hydrogen is one line "
     "among many."),
    (5_310, "Metals everywhere",
     "So many metal lines overlap in the violet that little light is left there. Sodium D and magnesium b deepen."),
    (3_890, "Cool enough for molecules",
     "Titanium oxide survives in these stars and takes whole bands out of the light. Not one of these M dwarfs is "
     "bright enough for the naked eye."),
)

#: Well-known stars on the temperature scale: name, effective temperature, source.
KNOWN = (("10 Lacertae", 34_550, "Aschenbrenner et al. 2023"), ("Sirius", 9_845, "Davis et al. 2011"),
         ("Procyon", 6_550, "from its angular diameter"), ("the Sun", 5_772, "IAU"),
         ("Proxima Centauri", 2_980, "Ribas et al. 2017"))


def finish_dereddening(teff, lam, flux, env):
    """The few stars above 30,000 K lie behind much dust, and the catalogue does not undo all of it.

    Stars this hot all have nearly the same colour, so the rest of the dust shows: remove it until
    the slope between 4,200 and 7,000 A is that of the 20,000-30,000 K rows. Changes ``env``.
    """
    a, b = (lam > 4180) & (lam < 4220), (lam > 6950) & (lam < 7050)
    slope = np.log(np.median(flux[:, a], axis=1) / np.median(flux[:, b], axis=1))
    want = np.median(slope[(teff > 20_000) & (teff < 30_000)])
    k = L.dust_curve(lam)
    left = np.maximum(want - slope, 0.0) / (0.4 * np.log(10) * (k[a].mean() - k[b].mean()))     # A_V
    for i in np.flatnonzero(teff > 30_000):
        env[i] = env[i] * 10 ** (0.4 * left[i] * k)
    return {round(float(teff[i])): round(float(left[i]), 2) for i in np.flatnonzero(teff > 30_000)}


def sequence() -> dict:
    lam = np.arange(LAM_LO, LAM_HI + 1e-6, LAM_STEP)
    teff, width, depth, env = F.sequence_image(N_ROWS, lam)
    finish_dereddening(teff, lam, depth * env, env)
    bright = np.percentile(depth, 80, axis=1)
    knots = np.linspace(0, len(lam) - 1, KNOTS)
    e = np.array([np.interp(knots, np.arange(len(lam)), row) for row in env])
    top = (depth * env).max(axis=1)
    # the stars behind each row (the rule of stars.temperature_image)
    t, flux = F.library()
    full = St.corrected_temperature(t)
    ok = St.clean(t, min_s2n=30.0) | t.index.isin(St.o_stars(t).index)
    x = np.sort(np.log(full[ok]))
    a, b = np.searchsorted(x, np.log(teff) - width), np.searchsorted(x, np.log(teff) + width)
    colour = []
    for d, n in zip(depth, env):
        colour.append("#" + "".join(f"{round(255 * c):02x}" for c in P.true_colour(lam, d * n)))
    kinds = sorted(St.MAIN_SEQUENCE.items(), key=lambda q: -q[1])
    return dict(n=N_ROWS, m=len(lam), lo=LAM_LO, step=LAM_STEP, knots=KNOTS, depth_max=DEPTH_MAX,
                T=[round(float(v)) for v in teff], bright=r(bright, 3), depth=b64(depth, 0, DEPTH_MAX),
                env=b64(e / top[:, None], 0, 1.6), rgb=b64(P.spectral_rgb(lam)), colour=colour,
                stars=[int(min(j - i, 40)) for i, j in zip(a, b)],
                T_range=[[round(float(np.exp(x[i]))), round(float(np.exp(x[max(j - 1, i)])))] for i, j in zip(a, b)],
                n_library=int(len(t)), n_used=int(ok.sum()), marks=[list(m) for m in MARKS],
                notes=[list(n) for n in NOTES], known=[list(k) for k in KNOWN],
                types=[[k, v] for k, v in kinds], edges=[list(c) for c in F.CLASS_EDGES])


# --- 2. Why lines come and go -----------------------------------------------------------------------------

#: name in the line table, label, whole line (or our window) in the model, temperatures to show, where the window
#: measures this line, top of the axis
LINES = (("HeII 4542", "He II 4542", True, 24_000, 41_000, 25_000, 5e4),
         ("HeI 4471", "He I 4471", True, 9_000, 41_000, 10_500, 5e4),
         ("Hbeta", "H\u03b2", False, 4_600, 41_000, 4_600, 5e4),
         ("Ca II K", "Ca II K", False, 3_600, 16_000, 3_000, 5e4),
         ("Na D", "Na D", True, 3_600, 16_000, 3_000, 5e4),
         ("Mg b", "Mg b", False, 3_900, 12_000, 3_900, 5e4))
FOG = "the Sun's fog"
CAUSES = (("ion", "never ionised"), ("exc", "no excitation"), ("fog", FOG))


def _curves(a):
    name, physics, temps, whole = a
    return F.model_curve(name, temps, physics, whole)


def lines() -> dict:
    import multiprocessing as mp
    jobs, grid = [], {}
    for name, _, whole, cool, hot, _, _ in LINES:
        grid[name] = np.geomspace(cool, hot, 60)
        jobs += [(name, ph, grid[name], whole) for ph in ("full", *(c[1] for c in CAUSES))]
    F.library()
    with mp.get_context("fork").Pool(6) as pool:
        got = pool.map(_curves, jobs, chunksize=1)
    model = {(j[0], j[1]): v for j, v in zip(jobs, got)}
    out = []
    for name, label, whole, cool, hot, a, b in LINES:
        centres = np.geomspace(cool * 1.01, min(hot, 38_000), 64)
        m = F.line_medians(name, centres)
        use = np.isfinite(m[:, 0]) & (centres > a) & (centres < b)
        out.append(dict(key=name, label=label, whole=whole, T=r(grid[name], 0), full=r(model[name, "full"], 3),
                        **{k: r(model[name, ph], 3) for k, ph in CAUSES},
                        stars_T=r(centres[use], 0), med=r(m[use, 0], 3), lo=r(m[use, 1], 3), hi=r(m[use, 2], 3),
                        n=[int(v) for v in m[use, 3]]))
    temps = np.geomspace(3_600, 41_000, 80)
    share = [saha.fog_share(float(x), float(saha.main_sequence_logg(x))) for x in temps]
    fog = dict(T=r(temps, 0), hminus=r([s["H-"] for s in share], 4), hydrogen=r([s["H I"] for s in share], 4))
    return dict(lines=out, fog=fog, words=sentences(out))


def sentences(out: list) -> dict:
    """What each switch shows, line by line. Every number comes from the curves or from results.json."""
    c = {q["key"]: q for q in out}
    results = json.loads(C.RESULTS_PATH.read_text())
    m = results["saha"]
    at = m["atoms"]

    def value(line, which, temp):
        return float(np.interp(np.log(temp), np.log(c[line]["T"]), c[line][which]))

    def ew(line, which, temp):
        """Model equivalent width, as people would write it."""
        v = value(line, which, temp)
        return f"{v:.0f}" if v >= 9.95 else f"{v:.1f}" if v >= 0.95 else f"{v:.2f}"

    def one_in(share):
        n = 1 / share
        for size, word in ((1e9, "billion"), (1e6, "million")):
            if n > 0.95 * size:
                return f"a {word}" if round(n / size) == 1 else f"{float(f'{n / size:.2g}'):.0f} {word}"
        return "a thousand" if 950 < n < 1500 else f"{float(f'{n:.2g}'):,.0f}"

    pct = lambda v: f"{100 * v:.0f}%"                                                          # noqa: E731
    over = m["fog_over_sun"]
    thick = lambda t: f"{over[str(t)]:.1f}" if over[str(t)] < 10 else f"{over[str(t)]:.0f}"     # noqa: E731
    top = m["hbeta_maximum"]

    def peak(line, which):
        """Temperature of a curve's maximum: parabola through its three highest neighbours."""
        x, y = np.log(c[line]["T"]), c[line][which]
        i = int(np.clip(np.argmax(y), 1, len(y) - 2))
        return float(np.exp(x[i] + 0.25 * (x[i + 1] - x[i - 1]) * (y[i - 1] - y[i + 1]) / (y[i - 1] - 2 * y[i] + y[i + 1])))

    k = lambda t: f"{round(t, -2 if t < 9_500 else -3 if t > 14_000 else -2):,.0f}"            # noqa: E731
    lv = {t: at[str(t)]["level_2_at_surface_temperature"] for t in (5777, 9000)}
    fade = {w: value("Ca II K", w, 5777) / value("Ca II K", w, 8500) for w in ("full", "fog")}
    grown = top[FOG]["ew"] / top["full"]["ew"]
    return {
        "HeII 4542": dict(
            none="The mark of the O stars: helium that has already lost one of its two electrons.",
            ion=f"At 40,000 K the line would be {ew('HeII 4542', 'ion', 40_000)} \u00c5 instead of {ew('HeII 4542', 'full', 40_000)}. "
                "In the very hottest stars helium loses its second electron too, and the line suffers.",
            exc="The line disappears. At 25,000 K nearly all helium has lost its first electron, and still there is hardly a line: it "
                "starts from a level 51 eV up, and only the heat of an O star fills that.",
            fog=f"Stronger ({ew('HeII 4542', 'fog', 35_000)} \u00c5 instead of {ew('HeII 4542', 'full', 35_000)} at 35,000 K), but still "
                "only in the hottest stars. The fog weakens the line; it does not decide where it lives."),
        "HeI 4471": dict(
            none="The helium of the B stars. Below about 11,000 K it is invisible, though a tenth as common as hydrogen.",
            ion=f"The line would grow all the way up. In reality {pct(at['20000']['helium_singly_ionised'])} of the helium has lost an "
                "electron at 20,000 K, so few atoms are left to absorb: that ends the rise.",
            exc="Gone from the hot stars. The line starts from a level 21 eV above the lowest one, and only heat puts "
                "electrons there. That is why cool stars hide their helium.",
            fog=f"Much stronger, yet the peak moves only from {k(peak('HeI 4471', 'full'))} to {k(peak('HeI 4471', 'fog'))} K. The fog "
                "weakens this line; it hardly decides where its maximum lies."),
        "Hbeta": dict(
            none=f"In real stars the maximum lies between 8,500 and 9,200 K, depending on whose temperature scale one trusts. The model "
                 f"peaks near {k(top['full']['teff'])} K and stays {pct(m['hbeta_too_weak_by'])} too weak: "
                 "good enough to ask why, not to measure stars with.",
            ion=f"Next to no change ({pct(value('Hbeta', 'ion', 20_000) / value('Hbeta', 'full', 20_000) - 1)} at 20,000 K). By 12,000 K "
                "nine out of ten hydrogen atoms have lost their electron, but by then the fog between the lines is "
                "made of hydrogen atoms as well. Both thin out together. The usual textbook reason is not the one that ends the rise.",
            exc=f"A star like the Sun would show {ew('Hbeta', 'exc', 5777)} \u00c5 instead of {ew('Hbeta', 'full', 5777)}. The line starts "
                f"from hydrogen's second level: at the Sun's 5,777 K one atom in {one_in(lv[5777])} is there, at 9,000 K one in "
                f"{one_in(lv[9000])}. Lack of heat, not lack of hydrogen, keeps the line weak in cool stars.",
            fog=f"The line would go on growing to {k(top[FOG]['teff'])} K and get {grown:.1f} times as strong. So this is what "
                f"ends the rise: the fog is {thick(9_000)} times thicker than the Sun's at 9,000 K and {thick(11_000)} times at 11,000 K. "
                "In still hotter stars the line fades, because heat lifts atoms from the second level to the higher ones that make the "
                "fog, and because hot gas shows less contrast between its layers."),
        "Ca II K": dict(
            none="The strongest line in sunlight. In B stars it is gone: what little is measured there is calcium between "
                 "the stars.",
            ion="Next to no change below 9,000 K. Calcium does lose its second electron in the hotter A stars, but by then the line has "
                "already faded.",
            exc="No change. The K line starts from the lowest level of its ion, so it needs no heat.",
            fog=f"The line would fade much more slowly: from the Sun to 8,500 K by a factor of {fade['fog']:.1f} instead of "
                f"{fade['full']:.1f}. The fog between the lines is {thick(8_500)} times thicker there than in the Sun, and it hides "
                "the calcium."),
        "Na D": dict(
            none="A line of cool stars. The stars above 7,000 K still show 1 \u00c5 or so, and the model has nothing there: that sodium "
                 "floats between the stars.",
            ion=f"The Sun would show {ew('Na D', 'ion', 5777)} \u00c5 instead of {ew('Na D', 'full', 5777)}. Sodium holds its outer electron "
                f"loosely: in the Sun's surface only one atom in {one_in(at['5777']['sodium_neutral'])} still has it.",
            exc="No change. The D lines start from sodium's lowest level, so they need no heat.",
            fog=f"Next to no change where the line fades ({ew('Na D', 'fog', 6_500)} \u00c5 instead of {ew('Na D', 'full', 6_500)} at "
                "6,500 K). The sodium is gone before the fog thickens."),
        "Mg b": dict(
            none="Three lines of neutral magnesium, strong in K stars. Below 4,000 K the molecule MgH joins in, so the curve stops "
                 "there.",
            ion=f"The Sun would show {ew('Mg b', 'ion', 5777)} \u00c5 instead of {ew('Mg b', 'full', 5777)}: "
                f"{pct(1 - at['5777']['magnesium_neutral'])} of its magnesium has lost an electron. That is what weakens the line toward "
                "hotter stars.",
            exc=f"Cool stars would show more: {ew('Mg b', 'exc', 4_500)} \u00c5 instead of {ew('Mg b', 'full', 4_500)} at 4,500 K. The lines "
                "start 2.7 eV above the lowest level, so they need a little heat.",
            fog=f"Little change ({ew('Mg b', 'fog', 6_500)} \u00c5 instead of {ew('Mg b', 'full', 6_500)} at 6,500 K). Ionisation has "
                "done the work before the fog thickens."),
    }


# --- 3. Find the redshift -------------------------------------------------------------------------------------

#: plate, fibre, name, what it turns out to be, the redshifts that count as solved
#: ("sdss", "ours", or "checked": the DR16 quasar catalogue's, found by eye)
OBJECTS = (
    (730, 53, "a galaxy that makes stars", "Hydrogen, oxygen, nitrogen and sulphur glow in the gas around its young stars.", ("sdss",)),
    (730, 358, "a galaxy of old stars", "No gas glows here. Calcium H and K, magnesium and sodium in its old stars give the redshift away.",
     ("sdss",)),
    (502, 566, "a star", "An A0 star of our own Galaxy. The hydrogen lines sit where they do in the laboratory, give or take 10 km/s.", (0.0,)),
    (1739, 399, "a distant old galaxy", "The step at 6,000 \u00c5 is the 4,000 \u00c5 break: calcium and other metals cut the light off to the left of it.",
     ("sdss",)),
    (1739, 167, "a quasar", "Gas that whirls around a black hole at thousands of km/s makes H\u03b2 broad. The narrow pair beside it is oxygen, farther out.",
     ("sdss",)),
    (954, 161, "a distant quasar", "The strong line in the red is Mg II. It set out in the ultraviolet, at 2,799 \u00c5.", ("sdss",)),
    (841, 533, "a more distant quasar", "Lyman alpha, the strongest line of hydrogen, has moved from the far ultraviolet into the violet.", ("sdss",)),
    (2954, 570, "a very distant quasar", "The light left of Lyman alpha is eaten away by hydrogen clouds along the line of sight.", ("sdss",)),
    (2954, 377, "two objects in one fibre", "A star of our Galaxy sits in front of a galaxy that makes stars. SDSS named the star, we named the galaxy, "
                                            "and both are right.", ("ours", "sdss")),
    (841, 304, "a quasar that fooled us", "It throws gas at us at up to 15,000 km/s, and that gas cuts the troughs left of C IV. Our program knew no such "
                                          "quasar and said galaxy. SDSS is right.", ("sdss",)),
    (1739, 574, "a quasar that fooled both", "SDSS took the deep cut for Lyman alpha. It is C IV, cut by gas that comes at us at more than 5,000 km/s. "
                                             "Astronomers who looked at the spectrum found the right redshift.", ("checked",)),
    (841, 321, "a brown dwarf that fooled both", "Cooler than any star, and in our own Galaxy. Both programs called it a galaxy. SDSS's reading gives itself "
                                                 "away: no galaxy races towards us at 2,500 km/s.", (0.0,)),
)
COMB = (("Ly\u03b1", 1215.67, 1), ("Si IV", 1396.8, 0), ("C IV", 1549.06, 1), ("C III]", 1908.73, 1), ("Mg II", 2798.75, 1), ("[O II]", 3728.8, 1),
        ("Ca K", 3934.8, 0), ("Ca H", 3969.6, 0), ("H\u03b4", 4102.9, 0), ("H\u03b3", 4341.7, 0), ("H\u03b2", 4862.7, 1), ("[O III]", 4960.3, 0),
        ("[O III]", 5008.2, 1), ("Mg b", 5176.7, 1), ("Na D", 5894.6, 1), ("H\u03b1", 6564.6, 1), ("[S II]", 6725.5, 0))
BIN, LG_LO, LG_HI = 4, np.log10(3820.0), np.log10(9200.0)
Q_LO, Q_HI, Q_STEP = -0.004, 0.7300, 4e-4


def objects() -> dict:
    out = []
    table = B.compare(B.read_all()).set_index(["plate", "fiber"])
    x = np.arange(LG_LO, LG_HI, BIN * S.DLOG)
    q = np.arange(Q_LO, Q_HI + 1e-9, Q_STEP)
    st = T.stars()
    for plate, fiber, name, words, goal in OBJECTS:
        p, _, f, iv = F._plate_spectrum(plate, fiber)
        lg = p["loglam"]
        families = Z.Fitter(T.galaxy(), lg), Z.Fitter(T.quasar(), lg)
        got = Z.classify(f, iv, lg, *families, st)
        row = table.loc[(plate, fiber)]
        assert abs(got["z"] - row.z) < 1e-6 and got["class"] == row["class"], (plate, fiber)
        sn = float(row.sn_median)
        y = S.gaussian_smooth(F.mend(f, iv), 1.0 if sn > 12 else 2.0 if sn > 5 else 4.0)
        y = np.array([y[np.abs(lg - v) <= BIN / 2 * S.DLOG + 1e-9].mean() if np.abs(lg - v).min() < 3 * S.DLOG else np.nan for v in x])
        seen = np.array([(iv[np.abs(lg - v) <= BIN / 2 * S.DLOG + 1e-9] > 0).any() for v in x])
        edge = np.flatnonzero(np.diff(np.r_[0, ~seen, 0]))
        gaps = [[int(a), int(b)] for a, b in zip(edge[::2], edge[1::2]) if b - a > 3]                # longer than 12 pixels
        good = np.isfinite(y)
        y = np.interp(x, x[good], y[good])
        lo, hi = min(0.0, np.percentile(y, 0.5)), np.percentile(y, 99.9) * 1.03
        score = np.maximum(Z.score_curve(f, iv, lg, families, st, q), 0.0)
        # classify() works the full score out only for its six best rough fits per family, so now and then a
        # redshift it never looked at scores higher (8 of the 26 disagreements; the higher peak is wrong as well)
        elsewhere = abs(Q_LO + Q_STEP * score.argmax() - np.log10(1 + got["z"])) > 2 * Q_STEP
        goals = [{"sdss": row.z_sdss, "ours": got["z"], "checked": row.z_checked}.get(g, g) for g in goal]
        out.append(dict(name=name, words=words, plate=plate, fiber=fiber, mjd=int(p["mjd"]), ra=r(row.ra, 5), dec=r(row.dec, 5),
                        y=b64(y, lo, hi), base=r((0 - lo) / (hi - lo), 4), score=b64(score / score.max()), gaps=gaps, goal=[r(g, 5) for g in goals],
                        ours=r(got["z"], 5), ours_class=got["class"], sdss=r(row.z_sdss, 5), sdss_class=str(row.class_sdss),
                        checked=r(row.z_checked, 4) if "checked" in goal else None, elsewhere=bool(elsewhere), sn=r(sn, 1)))
    return dict(list=out, comb=[list(c) for c in COMB], x0=r(x[0], 6), dx=BIN * S.DLOG, n=len(x), q0=Q_LO, dq=Q_STEP, nq=len(q))


# --- 4. What lights the gas --------------------------------------------------------------------------------------

X_EDGES, Y_EDGES = np.arange(-1.6, 0.6001, 0.02), np.arange(-1.2, 1.3501, 0.03)
MASS_BINS = ((0, 10.0), (10.0, 10.5), (10.5, 11.0), (11.0, 14.0))
WINDOWS = ((4836.0, 5030.0), (6525.0, 6750.0))


def gas_map() -> dict:
    k, det, cls, ra = F.survey()
    x, y, m = ra.nii.to_numpy(), ra.oiii.to_numpy(), k.lgm_tot_p50.to_numpy(float)
    names = list(F.BPT_COLOUR)
    hist = lambda q: np.histogram2d(x[q], y[q], (X_EDGES, Y_EDGES))[0].T                       # noqa: E731
    H = [hist(det & (m >= a) & (m < b)) for a, b in MASS_BINS]
    top = np.log10(1 + sum(H).max())
    liner = hist(det & (cls == "LINER"))
    agn = liner + hist(det & (cls == "Seyfert"))
    from scipy.ndimage import gaussian_filter
    frac = gaussian_filter(liner, 1.2) / np.maximum(gaussian_filter(agn, 1.2), 1e-9)
    shares = [[r(np.mean(cls[det & (m >= a) & (m < b)] == c), 4) for c in names] for a, b in MASS_BINS]
    # real spectra of the gas: averages of the plates' own galaxies around the nodes of a grid
    d = F._gas_table()
    rs = G.rest_spectra()
    gas = rs["flux"] - rs["stars"]
    four = d.four.to_numpy() & np.isfinite(d.x) & np.isfinite(d.y)
    lam = G.LAM
    win = [np.flatnonzero((lam >= a) & (lam <= b)) for a, b in WINDOWS]
    nodes, spec = [], []
    for u in np.arange(-1.3, 0.41, 0.1):
        for v in np.arange(-1.0, 1.21, 0.1):
            rad = np.hypot(d.x - u, d.y - v).to_numpy()
            near = four & (rad < 0.2)
            if near.sum() < 4 or rad[four].min() > 0.12:
                continue
            i = np.flatnonzero(near)[np.argsort(rad[near])][:25]
            part = []
            for w in win:
                a = gas[i][:, w]
                a = np.array([S.gaussian_smooth(np.where(np.isfinite(q), q, 0.0), 1.0) for q in a])
                a = a / a.max(axis=1, keepdims=True)
                e = np.nanmean(a, axis=0)
                part.append(e / e.max())
            nodes.append([r(u, 1), r(v, 1), len(i), r(np.median(d.x.to_numpy()[i]), 3), r(np.median(d.y.to_numpy()[i]), 3)])
            spec.append(np.concatenate(part))
    return dict(names=names, x0=r(X_EDGES[0], 2), dx=0.02, nx=len(X_EDGES) - 1, y0=r(Y_EDGES[0], 2), dy=0.03, ny=len(Y_EDGES) - 1,
                density=[b64(np.log10(1 + h) / top) for h in H], top=r(top, 4), liner=b64(frac), shares=shares,
                counts=[int((det & (m >= a) & (m < b)).sum()) for a, b in MASS_BINS], n=int(det.sum()),
                total=[r(np.mean(cls[det] == c), 4) for c in names], nodes=nodes,
                spec=b64(np.array(spec), -0.08, 1.0), win=[[r(np.log10(lam[w[0]]), 4), len(w)] for w in win], n_plate=int(four.sum()))


# --- The page ----------------------------------------------------------------------------------------------------------

def facts() -> dict:
    d = json.loads(C.RESULTS_PATH.read_text())
    b = d["blind"]["blind"]
    return dict(right=b["right"], good=b["good"], spectra=d["library"]["n_spectra"], galaxies=d["bpt"]["raw_errors"]["n_lines"])


def page_data(force: bool = False) -> dict:
    newest = max(Path(__file__).stat().st_mtime, (C.PROJECT_DIR / "saha.py").stat().st_mtime, C.RESULTS_PATH.stat().st_mtime)
    if CACHE.exists() and not force and CACHE.stat().st_mtime > newest:
        return json.loads(CACHE.read_text())
    out = {}
    for name, make in (("facts", facts), ("seq", sequence), ("why", lines), ("comb", objects), ("gas", gas_map)):
        out[name] = make()
        print(f"  {name}: {len(json.dumps(out[name])) / 1024:.0f} kB", flush=True)
    CACHE.write_text(json.dumps(out, ensure_ascii=False, separators=(",", ":")))
    return out


def write(force: bool = False) -> Path:
    html = TEMPLATE.read_text()
    assert html.count("/*DATA*/") == 1
    data = json.dumps(page_data(force), ensure_ascii=False, separators=(",", ":"))
    OUT.write_text(html.replace("/*DATA*/", data.replace("</", "<\\/")))
    print(f"  {OUT.name}: {OUT.stat().st_size / 1024:.0f} kB", flush=True)
    return OUT


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="rebuild the page's data")
    write(ap.parse_args(argv).force)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
