"""NGC 7009, the Saturn Nebula: several thermometers pointed at the same gas.

Steps, each cached in data/cache:

1. ``lines(cube)``   flux and error of ~60 emission lines in every 0.4" pixel;
2. ``physics()``     dust, densities, temperatures and abundances from their ratios.

Which exposure: the deep one for everything except H alpha and [O III] 4959/5007, which
saturate there; those come from the 10-second exposure.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import atoms as A  # noqa: E402
import config as C  # noqa: E402
import cubes  # noqa: E402
import gas as G  # noqa: E402
import linefit as L  # noqa: E402
import linemaps as M  # noqa: E402
import mixture as X  # noqa: E402
import numpy as np  # noqa: E402
from scipy.ndimage import map_coordinates  # noqa: E402

BINNING = 2                       # 0.4" pixels; the seeing was about 0.7-0.8"
SYSTEMIC = -46.0                  # km/s, heliocentric
CACHE = C.CACHE_DIR / "ngc7009_{}.npz"


def _v1(t=8000.0, dens=4000.0) -> list:
    """The eight O II lines of multiplet V1 with their shares of the total (theory)."""
    j = np.array([float(A.oxygen_ii(w, t, dens)) for w in A.O_II_V1])
    return [(float(w), s) for w, s in zip(A.O_II_V1, j / j.sum())]


#: [N II] 6584 by itself, on the far wing of H alpha (a curve) and beside a faint C II line. A
#: common fit with H alpha goes wrong where H alpha saturates.
NII = (6572.5, 6606.0, 3, "low", {"[N II] 6584": 6583.45, "C II 6578": 6578.05})
#: Windows: (low, high, polynomial terms, kinematic reference, lines). The reference says from
#: which bright line velocity and width are borrowed: "high" = H beta, "low" = [N II] 6584.
#: Lines in a list are tied: O II V1 as computed, N III, C III and N II by their line strengths.
WINDOWS = {
    "blue": (4600.0, 4681.0, 3, "high", {
        "N II 4601": 4601.48, "O II 4609": [(4609.44, 0.76), (4610.20, 0.24)], "O II 4613": 4613.6,
        "N II 4621": 4621.35, "N II 4630": [(4630.54, 0.77), (4643.09, 0.23)],
        "N III 4634": 4634.14, "N III 4641": [(4640.64, 0.9), (4641.85, 0.1)],
        "O II V1": _v1(), "C III 4650": [(4647.42, 5 / 9), (4650.25, 3 / 9), (4651.47, 1 / 9)],
        "[Fe III] 4658": 4658.15, "4667": 4667.0}),
    "heii": (4680.0, 4692.5, 2, "high", {"He II 4686": 4685.70}),
    "ariv": (4695.0, 4760.0, 3, "high", {
        "[Fe III] 4701": 4701.53, "[Ar IV] 4711": 4711.37, "He I 4713": 4713.17,
        "[Ne IV] 4725": 4724.90, "[Ar IV] 4740": 4740.17}),
    "hb": (4838.0, 4900.0, 2, "high", {"Hb": 4861.33, "4881": 4881.0}),
    "4922": (4908.0, 4937.0, 2, "high", {"He I 4922": 4921.93, "[Fe III] 4930": 4931.0}),
    "4959": (4943.0, 4975.0, 2, "high", {"[O III] 4959": 4958.91}),
    "5007": (4990.0, 5013.0, 2, "high", {"[O III] 5007": 5006.84}),
    "5192": (5178.0, 5215.0, 2, "high", {"[Ar III] 5192": 5191.82, "[N I] 5199": 5199.1}),
    "5412": (5396.0, 5424.5, 2, "high", {"He II 5411": 5411.52}),
    "cliii": (5497.0, 5558.0, 2, "high", {"[Cl III] 5518": 5517.72, "[Cl III] 5538": 5537.88}),
    "nii_rec": (5656.0, 5730.0, 3, "high", {
        "N II 5667": 5666.63, "N II 5676": 5676.02, "N II 5680": 5679.56, "N II 5686": 5686.21,
        "5702": 5702.3, "N II 5711": 5710.77}),
    "5755": (5732.0, 5774.0, 2, "low", {"[N II] 5755": 5754.64}),
    "5876": (5862.0, 5894.0, 2, "high", {"He I 5876": 5875.62}),
    "6300": (6283.0, 6305.5, 2, "low", {"[O I] 6300": 6300.30}),
    "6312": (6303.5, 6340.0, 2, "high", {"[S III] 6312": 6312.08}),
    "6364": (6341.0, 6379.0, 2, "low", {"Si II 6347": 6347.1, "[O I] 6364": 6363.78,
                                        "Si II 6371": 6371.4, "6345": 6343.0}),
    "ha": (6530.0, 6612.0, 2, "low", {"6548": 6548.05, "Ha": 6562.80, "6584": 6583.45}),
    "nii": NII,
    "6678": (6660.0, 6700.0, 2, "high", {"He I 6678": 6678.15, "He II 6683": 6683.20}),
    "sii": (6701.0, 6750.0, 2, "low", {"[S II] 6716": 6716.44, "[S II] 6731": 6730.82}),
    "7065": (7050.0, 7080.0, 2, "high", {"He I 7065": 7065.25}),
    "7136": (7108.0, 7152.0, 2, "high", {"[Ar III] 7136": 7135.79}),
    "cii": (7217.0, 7252.0, 2, "high", {"C II 7231": 7231.33, "C II 7236": 7236.42}),
    "7281": (7262.0, 7302.0, 2, "high", {"He I 7281": 7281.35}),
    "oii": (7303.0, 7348.0, 2, "low", {"[O II] 7319": [(7318.92, 0.24), (7319.99, 0.76)],
                                       "[O II] 7330": [(7329.67, 0.58), (7330.73, 0.42)]}),
    "7751": (7736.0, 7784.0, 2, "high", {"[Ar III] 7751": 7751.10, "He I 7772": 7774.0}),
    "p12": (8738.0, 8763.0, 2, "high", {"P12": 8750.47}),
    "p11": (8848.0, 8884.0, 2, "high", {"P11": 8862.78}),
    "p10": (8998.0, 9030.0, 2, "high", {"P10": 9014.91}),
    "9069": (9053.0, 9084.0, 2, "high", {"[S III] 9069": 9068.92}),
    "p9": (9212.0, 9248.0, 2, "high", {"P9": 9229.01}),
}
SHORT_WINDOWS = {
    "hb": (4850.0, 4870.0, 2, "high", {"Hb": 4861.33}),
    "4959": (4945.5, 4969.5, 2, "high", {"[O III] 4959": 4958.91}),
    "5007": (4995.5, 5019.5, 2, "high", {"[O III] 5007": 5006.84}),
    "ha": (6536.0, 6599.5, 2, "low", {"6548": 6548.05, "Ha": 6562.80, "6584": 6583.45}),
    "nii": NII[:1] + (6599.5,) + NII[2:],
}
#: H beta flux above which a line saturates in the long exposures (with a safety margin). Brighter
#: pixels must not be used to learn the line's width: a cut-off top looks like a wide line.
SATURATES = {"5007": 1.5e5, "ha": 3.0e5, "4959": 8e5}
#: Bright lines standing alone: the light above the continuum is simply added up.
SUMS = {"Hb": (4861.33, 7.0, ((4840, 4852), (4869, 4877), (4886, 4898))),
        "[O III] 4959": (4958.91, 7.0, ((4943.5, 4950), (4967, 4974.5))),
        "Ha": (6562.80, 6.6, ((6536.5, 6540.5), (6591.5, 6599.0)))}


def _stacks(cube: cubes.SaturnCube, hb: np.ndarray) -> np.ndarray:
    """Labels 0..29 (or -1): 5 rings times 6 sectors, for spectra with little noise."""
    e, n = cube.offsets()
    r, pa = np.hypot(e, n).ravel(), np.degrees(np.arctan2(e, n)).ravel() % 360
    ring = np.digitize(r, [2.0, 5.0, 8.0, 11.0, 16.0, 26.0]) - 1
    label = np.where((ring >= 0) & (ring < 5), ring * 6 + (pa // 60).astype(int), -1)
    return np.where(np.isfinite(hb), label, -1)


def lines(name: str, force: bool = False, verbose: bool = True) -> dict:
    """Line fluxes [y, x] of one cube, in 1e-20 erg/s/cm2 per 0.2" spaxel, with errors."""
    path = Path(str(CACHE).format(name))
    if path.exists() and not force:
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    cube = cubes.SaturnCube(name, BINNING)
    short = name.endswith("short")
    ref = M.reference(cube, SYSTEMIC, (4850, 4870 if short else 4872))
    w, d, _ = cube.window(4850, 4870)
    level = d[:, 3:14].sum(1) * 1.25                                  # roughly the H beta flux
    labels = _stacks(cube, level)
    out = {"east": cube.offsets()[0], "north": cube.offsets()[1],
           "velocity": cube.map(ref["high"][0]), "velocity_nii": cube.map(ref["low"][0]),
           "sigma": cube.map(ref["high"][1]), "sigma_nii": cube.map(ref["low"][1])}
    for key, window in (SHORT_WINDOWS if short else WINDOWS).items():
        if window[0] < 4750 and name.startswith("nom"):
            continue
        limit = np.inf if short else SATURATES.get(key, np.inf)
        try:
            fit, dv, ds, scale = M.fit_window(cube, window, ref, np.where(level < limit, labels, -1))
        except KeyError as e:
            if verbose:
                print("  skipped", key, e)
            continue
        if verbose:
            print(f"  {name} {key:8s} shift {dv:+5.1f} km/s, width x {ds:.3f}, errors x {scale:.2f}",
                  flush=True)
        for line in window[4]:
            out[line] = cube.map(fit["flux"][line])
            out[line + "_err"] = cube.map(fit["err"][line])
        out[key + "_cont"] = cube.map(fit["cont"])
        for line in SUMS.keys() & window[4].keys():
            if short and line != "Ha":
                continue                                      # no room for the continuum windows
            lam, half, cont = SUMS[line]
            w, d, _ = cube.window(window[0], window[1])
            v = fit["velocity"] if np.isfinite(fit["velocity"]).any() else SYSTEMIC
            out[line + "_sum"] = cube.map(L.line_sum(w, d, lam, half, cont, velocity=v))
    np.savez_compressed(path, **{k: np.asarray(v, "f4") for k, v in out.items()})
    return out


# --- From line strengths to gas properties -----------------------------------------------------

R_V = 3.1                         #: ordinary interstellar dust
T_GAS = 8000.0                    #: temperature assumed for hydrogen in the dust correction
T_RECOMB = 4000.0                 #: temperature of the gas that shines in recombining N and O
#: Temperature of O++ for the oxygen count. MUSE cannot see [O III] 4363, but three others agree:
#: Hubble's 4363/5007 map is flat with a mean of 10,139 K (Rubin et al. 2002), echelle spectra
#: give about 10,000 K (Richer et al. 2013), and so does our own [N II] (``nitrogen_split``).
T_OXYGEN = 10000.0


def onto(source: dict, target: dict, image: np.ndarray) -> np.ndarray:
    """An image of one cube resampled to the pixels of another, matched at the central star."""
    e, n = source["east"], source["north"]
    x = (target["east"] - e[0, 0]) / (e[0, 1] - e[0, 0])
    y = (target["north"] - n[0, 0]) / (n[1, 0] - n[0, 0])
    return map_coordinates(np.nan_to_num(image), [y, x], order=1, cval=np.nan)


def combined(mode: str = "ext") -> dict:
    """The deep fluxes, with the lines that saturate replaced through the short exposure.

    Their ratio to H beta is taken within the short exposure (same weather, same blur) and then
    multiplied by the deep H beta. The hydrogen lines and [S III] 6312 are cleaned of the He II
    lines beneath them, with He II 4686 as the guide. ``mode`` "nom" is the 2014 pair of cubes,
    which begin at 4750 A and borrow He II 4686 from the 2016 ones.
    """
    deep, short = lines(mode + "_deep"), lines(mode + "_short")
    out = {k: v for k, v in deep.items() if not k.endswith(("_cont", "_sum"))}
    out["Hb"] = deep["Hb_sum"].astype(float)
    if "He II 4686" not in out:
        other = lines("ext_deep")
        out["He II 4686"] = onto(other, deep, other["He II 4686"] / other["Hb_sum"]) * out["Hb"]
    exposure = {"ext": 1.0, "nom": 1.25}[mode]                    # 150 s and 120 s: see SATURATES
    for line, key, limit in (("Ha", "Ha_sum", SATURATES["ha"] * exposure),
                             ("[O III] 5007", "[O III] 5007", 1.0e5 * exposure)):
        ratio = onto(short, deep, short[key] / short["Hb"])
        err = onto(short, deep, np.hypot(short[line + "_err"] / short[line],
                                         short["Hb_err"] / short["Hb"]))
        # where the nebula is faint the deep exposure is fine, and much less noisy
        faint = deep["Hb_sum"] < limit
        out[line] = np.where(faint, deep[key], ratio * out["Hb"])
        out[line + "_err"] = np.where(faint, deep[line + "_err"], out[line] * np.abs(err))
    ratio = onto(short, deep, short["[O III] 4959"] / short["Hb"])
    out["[O III] 4959"] = np.where(deep["Hb_sum"] < 1.2e6 * exposure, deep["[O III] 4959_sum"],
                                   ratio * out["Hb"]).astype(float)
    beneath = {"Hb": "He II 4859", "Ha": "He II 6560", "[S III] 6312": "He II 6311",
               "P9": "He II 9225", "P10": "He II 9011", "P11": "He II 8859", "P12": "He II 8747"}
    guide = A.helium_ii("He II 4686", T_GAS, 4000.0)
    for line, he2 in beneath.items():
        if line in out:
            out[line] = out[line] - float(A.helium_ii(he2, T_GAS, 4000.0) / guide) * out["He II 4686"]
    return out


def physics(force: bool = False, mode: str = "ext") -> dict:
    """Maps of dust, density, temperature and abundance, each smoothed only as far as needed.
    ``mode`` "nom" (the 2014 cubes) starts at 4750 A: no O II lines and no [Ar IV]."""
    path = Path(str(CACHE).format("physics" + ("" if mode == "ext" else "_" + mode)))
    if path.exists() and not force:
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    c = combined(mode)
    r = np.hypot(c["east"], c["north"])
    ok = (c["Hb"] > 1.5e4) & (r > 1.2) & (r < 31)               # the star's own light left out
    dust = G.Dust(c, ok, T_GAS, 4000.0, R_V)
    out = {"east": c["east"], "north": c["north"], "Hb": c["Hb"], "c": dust.c}
    for name, sn in (("n[Cl III]", 25), ("n[Ar IV]", 40), ("n[S II]", 40)):
        if name != "n[Ar IV]" or "[Ar IV] 4711" in c:
            out[name], out[name + "_err"] = G.density(c, name, ok, sn)
    dens = np.where(np.isfinite(out["n[Cl III]"]), out["n[Cl III]"], 1500.0)
    out.update(G.nitrogen(c, dust, dens, ok, T_RECOMB))
    out.update(G.helium(c, dust, dens, ok))
    scale = G.paschen_scale(c, dust, ok & (c["Hb"] > 1e5) & (r > 3))
    out["far-red scale"] = np.array([scale.get(k, np.nan) for k in ("P12", "P11", "P10", "P9")])
    if "[S III] 9069" in c:
        out.update(G.sulphur(c, dust, dens, ok, float(np.nanmean(out["far-red scale"]))))
    if "O II V1" in c:
        out.update(G.oxygen(c, dust, T_OXYGEN, dens, ok))
    np.savez_compressed(path, **{k: np.asarray(v, "f4") for k, v in out.items()})
    return out


def all_lines(force: bool = False) -> None:
    for name in C.NGC7009_CUBES:
        lines(name, force)


def all_physics(force: bool = False) -> None:
    for mode in ("ext", "nom"):
        physics(force, mode)
    paschen("nom_deep", force=force)


# --- The Paschen jump ---------------------------------------------------------------------------

def quiet(wave, spectrum) -> np.ndarray:
    """Channels without a line, found on a co-added spectrum: close to its running median."""
    from scipy.ndimage import median_filter
    smooth = median_filter(spectrum, size=31, mode="nearest")
    return np.abs(spectrum / smooth - 1) < 0.02


#: Hydrogen lines on both sides of the red end of the jump: (window, wavelength).
YARDSTICK = {"P11": ((8848.0, 8884.0), 8862.78), "P12": ((8738.0, 8763.0), 8750.47),
             "P13": ((8652.0, 8682.0), 8665.02), "P14": ((8584.0, 8614.0), 8598.39),
             "P15": ((8532.0, 8560.0), 8545.38)}


def red_scale(name: str) -> dict:
    """Observed over expected strength of P11-P15 in the bright shell, from one co-added
    spectrum. One line alone is uncertain by 3%; together they show how well the red is
    calibrated."""
    m, line = physics(), lines(name)
    cube = cubes.SaturnCube(name, BINNING)
    r, hb = np.hypot(line["east"], line["north"]), line["Hb_sum"]
    ok = (hb > 2e5) & (r > 4) & (r < 11)
    c = onto(m, line, np.where(np.isfinite(m["c"]), m["c"], 0.2))
    c = np.average(c[ok], weights=hb[ok])
    f = lambda wave: 10.0 ** (c * (1 + A.reddening(wave, R_V)))                 # noqa: E731
    out = {}
    for key, ((lo, hi), wave) in YARDSTICK.items():
        w, d, _ = cube.window(lo, hi)
        fit = L.fit(w, d[ok.ravel()].sum(0, dtype=float)[None], {key: wave}, velocity=SYSTEMIC,
                    sigma=1.09, free=True, n_poly=2)
        theory = float(A.hydrogen(key, 7500.0, 4000.0) / A.hydrogen("Hb", 7500.0, 4000.0))
        out[key] = float(fit["flux"][key][0] * f(wave) / (hb[ok].sum() * f(4861.3)) / theory)
    return out


#: The flux scale may drift by this much between the two sides of the jump: that is what the fixed
#: [Ar III] pair (7136, 7751 A) and the Paschen lines suggest when joined by a straight line.
TILT = 0.016


def paschen(name: str = "nom_deep", binning: int = 4, force: bool = False) -> dict:
    """The step in the continuum at 8204 A in units of P11, and the temperature it implies.

    Only the nominal-mode cube will do: without the blue-blocking filter, stray second-order
    light fills in the red side of the step.
    """
    path = Path(str(CACHE).format(f"paschen_{name}"))
    if path.exists() and not force:
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    cube = cubes.SaturnCube(name, binning)
    e, n = cube.offsets()
    r = np.hypot(e, n)
    w, d, v = cube.window(4850.0, 4872.0)
    hb = cube.map(L.line_sum(w, d, 4861.33, 7.0, ((4850, 4852.5), (4870, 4872)),
                             velocity=SYSTEMIC))
    bright = ((hb > 0.1 * np.nanpercentile(hb, 98)) & (r > 3)).ravel()
    level, noise, used = {}, {}, {}
    for side, windows, (lo, hi) in (("blue", X.JUMP_BLUE, (8031.0, 8190.0)),
                                    ("red", X.JUMP_RED, (8511.0, 8735.0))):
        w, d, v = cube.window(lo, hi)
        inside = np.logical_or.reduce([(w >= a) & (w <= b) for a, b in windows])
        k = inside & quiet(w, np.nansum(d[bright], 0))
        used[side] = w[k]
        level[side] = cube.map(d[:, k].mean(1))
        noise[side] = cube.map(d[:, k].std(1) / np.sqrt(k.sum()))
    w, d, v = cube.window(8840.0, 8885.0)
    p11 = cube.map(L.line_sum(w, d, 8862.78, 6.5, ((8842, 8853), (8873, 8884)), velocity=SYSTEMIC))
    # P11 as the average of five lines would have it
    scale = red_scale(name)
    p11 = p11 * np.mean(list(scale.values())) / scale["P11"]
    m = physics()
    level_c = onto(m, {"east": e, "north": n}, np.where(np.isfinite(m["c"]), m["c"], 0.22))
    f = lambda wave: 10.0 ** (level_c * (1 + A.reddening(wave, R_V)))           # noqa: E731
    blue, red, line = level["blue"] * f(8100.0), level["red"] * f(8640.0), p11 * f(8862.8)
    err = np.hypot(noise["blue"], noise["red"]) / p11
    grid = A.PaschenJump(X.JUMP_BLUE, X.JUMP_RED, "P11", 3500.0, 0.105, 0.01)
    ok = (hb > 0.02 * np.nanpercentile(hb, 98)) & (r > 2.5)
    keep = lambda q: np.where(ok, q, np.nan)                                    # noqa: E731
    jump = (blue - red) / line
    t = grid.temperature(jump)
    out = {"east": e, "north": n, "Hb": hb, "jump": keep(jump), "jump_err": keep(err), "T": keep(t),
           "T_err": keep(grid.temperature(jump - err) - t),
           "T tilted": keep(grid.temperature((blue * (1 - TILT) - red) / line)),
           "P11": p11, "blue": level["blue"], "red": level["red"],
           "yardstick": np.array(list(scale.values())),
           "channels": np.array([len(used["blue"]), len(used["red"])])}
    np.savez_compressed(path, **{k: np.asarray(q, "f4") for k, q in out.items()})
    return out


def nitrogen_split(size: int = 4, faintest: float = 3e5) -> dict:
    """Let the data say how much of 5755 comes from recombination.

    In boxes of 1.6": I(5755) = a I(6584 + 6548) + b I(5680), fitted over the whole nebula. The
    slope a gives one temperature for all N+; the slope b can be compared with atomic theory.
    """
    c, m = combined(), physics()
    ok = np.hypot(c["east"], c["north"]) > 1.6
    dust = G.Dust(c, ok & (c["Hb"] > 1.5e4), T_GAS, 4000.0, R_V)
    clean = lambda line: G.boxes(np.where(ok, dust.clean(c[line], line), np.nan), size)  # noqa: E731
    y, x1, x2, hb = (clean("[N II] 5755"), clean("[N II] 6584") * (1 + G.NII_PAIR),
                     clean("N II 5680"), clean("Hb"))
    dens = float(np.nanmedian(m["n[Cl III]"][c["Hb"] > faintest]))
    good = np.isfinite(y + x1 + x2) & (hb > faintest)
    y, design = y[good] / hb[good], np.stack([x1[good], x2[good]], 1) / hb[good][:, None]
    a, b = np.linalg.lstsq(design, y, rcond=None)[0]
    rng = np.random.default_rng(9)
    draws = np.array([np.linalg.lstsq(design[i], y[i], rcond=None)[0]
                      for i in (rng.integers(0, len(y), len(y)) for _ in range(1000))])
    alone = np.sum(design[:, 0] * y) / np.sum(design[:, 0] ** 2)
    diag = A.diagnostic("T[N II]")
    t = np.array([1000.0, 2000.0, 3000.0, 4000.0, 6000.0, 8000.0, 10000.0])
    theory = A.recombination_5755(t) / A.nitrogen_ii("5679.56", t, dens)
    return {"boxes": int(good.sum()), "dens": dens, "a": a, "b": b, "b_err": draws[:, 1].std(),
            "T": float(diag.temperature(a, dens)),
            "T_err": float(np.std(diag.temperature(draws[:, 0], dens))),
            "scatter": float(np.std(y / (design @ [a, b]) - 1)),
            "scatter without": float(np.std(y / (design[:, 0] * alone) - 1)),
            "theory": {int(k): float(v) for k, v in zip(t, theory)},
            "x": design[:, 1] / design[:, 0], "y": y / design[:, 0]}


def fang_liu_slit() -> dict:
    """Line strengths (H beta = 100, without dust) in the slit of Fang & Liu (2011): 2" wide, at
    position angle 79 degrees, passing 2.5" south of the star. {line: (wavelength, strength)}"""
    c, m = combined(), physics()
    a = np.radians(79.0)
    across = -c["east"] * np.cos(a) + (c["north"] + 2.5) * np.sin(a)
    inside = (np.abs(across) < 1.0) & (c["Hb"] > 1.5e4) & np.isfinite(m["c"])
    level = float(np.average(m["c"][inside], weights=c["Hb"][inside]))
    f = lambda wave: 10.0 ** (level * (1 + A.reddening(wave, R_V)))             # noqa: E731
    waves = {}
    for window in WINDOWS.values():
        for line, w in window[4].items():
            waves[line] = float(np.average([q for q, _ in w], weights=[q for _, q in w])
                                if isinstance(w, list) else w)
    hb = np.nansum(c["Hb"][inside]) * f(4861.3)
    return {k: (waves[k], 100 * float(np.nansum(v[inside]) * f(waves[k]) / hb))
            for k, v in c.items() if k in waves}


#: The bright shell, where every thermometer works (arcsec from the star).
SHELL = (2.5, 11.0)


def readings() -> dict:
    """One number per thermometer for the bright shell, weighted by H beta: (2016, 2014)."""
    def mean(m: dict, key: str) -> float:
        r = np.hypot(m["east"], m["north"])
        k = (r > SHELL[0]) & (r < SHELL[1]) & np.isfinite(m[key])
        return float(np.sum(m[key][k] * m["Hb"][k]) / np.sum(m["Hb"][k]))

    a, b, p = physics(), physics(mode="nom"), paschen()
    out = {k: (mean(a, k), mean(b, k)) for k in
           ("c", "n[Cl III]", "n[S II]", "T[S III]", "T[N II]", "T[N II] raw", "T(He I)",
            "fed share")}
    for k in ("ADF", "O++ recombination", "O++ collisions", "n[Ar IV]"):
        out[k] = mean(a, k)
    out["T(Paschen jump)"] = (mean(p, "T"), mean(p, "T tilted"))
    return out


def structure(size: int = 4, faintest: float = 1e5) -> dict:
    """How much the temperature really varies over the sky: Peimbert's t2, plane-of-sky part.

    The spread of one temperature map is mostly noise. But the nebula was observed twice, two
    years apart, and noise does not repeat: the average product of the two maps' deviations
    leaves only what both saw. Boxes of ``size`` pixels (0.4"), weighted by H beta.
    """
    target = lines("ext_deep")
    maps = []
    for mode in ("ext", "nom"):
        c, m = combined(mode), physics(mode=mode)
        c = {k: v for k, v in c.items() if np.shape(v) == c["Hb"].shape}
        c["dens"] = np.where(np.isfinite(m["n[Cl III]"]), m["n[Cl III]"], 1500.0)
        c["c"] = np.where(np.isfinite(m["c"]), m["c"], np.nanmedian(m["c"]))
        if mode == "nom":
            c = {k: onto(c, target, v) for k, v in c.items() if k not in ("east", "north")}
        r = np.hypot(target["east"], target["north"])
        use = (r > 1.6) & np.isfinite(c["Hb"])
        box = {k: G.boxes(np.where(use, v, np.nan), size) for k, v in c.items()
               if k not in ("east", "north")}
        ok = np.isfinite(box["Hb"]) & (box["Hb"] > faintest)
        for k, usual in (("dens", 1500.0), ("c", 0.15)):
            box[k] = np.where(np.isfinite(box[k]), box[k], usual)
        dust = G.Dust(box, ok, T_GAS, 4000.0, R_V, sn=0)
        dust.level = box["c"]                                  # smoothed: far less noisy
        scale = float(np.nanmean(m["far-red scale"]))
        t = {**G.nitrogen(box, dust, box["dens"], ok, T_RECOMB, sn=0),
             **G.sulphur(box, dust, box["dens"], ok, scale, sn=0)}
        maps.append((t, box["Hb"], ok))
    (a, hb, ok1), (b, _, ok2) = maps
    out = {"box": 0.4 * size}
    for key in ("T[S III]", "T[N II]", "T[N II] raw"):
        ok = ok1 & ok2 & np.isfinite(a[key] + b[key])
        w = hb[ok] / hb[ok].sum()
        d = [q[key][ok] / np.sum(w * q[key][ok]) - 1 for q in (a, b)]
        rng = np.random.default_rng(3)
        draws = []
        for _ in range(500):                                    # bootstrap over boxes
            i = rng.integers(0, len(w), len(w))
            v = w[i] / w[i].sum()
            x, y = d[0][i], d[1][i]
            draws.append(np.sum(v * (x - np.sum(v * x)) * (y - np.sum(v * y))))
        out[key] = {"boxes": int(ok.sum()), "mean": [float(np.sum(w * q[key][ok])) for q in (a, b)],
                    "t2 one map": [float(np.sum(w * x ** 2)) for x in d],
                    "t2": float(np.sum(w * d[0] * d[1])), "t2_err": float(np.std(draws)),
                    "correlation": float(np.sum(w * d[0] * d[1])
                                         / np.sqrt(np.sum(w * d[0] ** 2) * np.sum(w * d[1] ** 2)))}
    return out


if __name__ == "__main__":
    for cube_name in sys.argv[1:] or ("ext_short", "ext_deep", "nom_short", "nom_deep"):
        lines(cube_name, force=True)
