"""Every number the README quotes, computed from the cached maps and written to results.json."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402  (first: one thread per process)
import atoms as A  # noqa: E402
import gas as G  # noqa: E402
import literature as Lit  # noqa: E402
import mixture as X  # noqa: E402
import numpy as np  # noqa: E402


def plain(q, digits: int = 4):
    """Numbers, arrays and dicts of them as JSON can hold them, to ``digits`` figures."""
    if isinstance(q, dict):
        return {str(k): plain(v, digits) for k, v in q.items()}
    if isinstance(q, np.ndarray) and q.ndim == 0:
        q = q.item()
    if isinstance(q, (list, tuple, np.ndarray)):
        return [plain(v, digits) for v in q]
    if isinstance(q, (bool, np.bool_)):
        return bool(q)
    if isinstance(q, (int, np.integer)):
        return int(q)
    if isinstance(q, (float, np.floating)):
        return float(f"{q:.{digits}g}") if math.isfinite(q) else None
    return q


def spread(ratios) -> dict:
    """Median and 16-84% range of ours/published line strengths."""
    lo, mid, hi = np.percentile(ratios, [16, 50, 84])
    return {"lines": len(ratios), "median": mid, "16%": lo, "84%": hi}


# --- Orion -----------------------------------------------------------------------------------------

def orion() -> dict:
    import figures as F
    import hubble_slits as H
    import orion as O
    import ppak as K
    import proplyd as Q
    fibres, offset, g, bad = K._measured(), K.star_offsets(), O.gas(), O.stars()
    here = (Lit.ESTEBAN_OFFSET, Lit.ESTEBAN_SIZE)
    old, new, light = K.esteban_slit(), O.slit(*here), O.esteban_light()
    keys = ("T[N II]", "T[S III]", "T[O III]", "n[S II]", "n[Cl III]", "c", "[O III]/Hb", "[N II]/Ha",
            "[S II]/Ha")
    pick = lambda q: {k: q[k] for k in keys if k in q}                          # noqa: E731
    checked = F.compared()
    bar, bar_old = O.bar(), K.bar()
    enough = bar_old["fibres"] > 4

    def part(source, key, lo, hi):
        x = source["across"]
        w = source["pixels"] if "pixels" in source else source["fibres"] * enough
        ok = (x > lo) & (x < hi)
        return float(np.average(source[key][ok], weights=w[ok]))

    zones = ((-30, -9), (-6, 6), (9, 18))
    big = {"T[O III], fibres": K.structure("T[O III]"), "T[N II], fibres": K.structure("T[N II]"),
           "T[N II], both telescopes": O.structure()}
    ok = ~bad & np.isfinite(g["T[N II]"]) & np.isfinite(g["n[S II]"]) & (g["n[S II]"] > 0)
    trend = np.corrcoef(g["T[N II]"][ok], np.log10(g["n[S II]"][ok]))[0, 1]
    ruled = float((1 + G.NII_PAIR) * A.diagnostic("T[N II]").ratio(25000.0, 5000.0))
    return {
        "spectra": {"MUSE": int(np.isfinite(O.lines()["Hb"]).sum()), "fibres": len(fibres["Hb"]),
                    "fibres left out": int(fibres["star"].sum())},
        "MUSE flux scale, 5876 over 6678 against theory": float(g["red-yellow scale"]),
        "MUSE flux scale, P9 over H alpha against theory": float(np.nanmedian(g["far-red scale"][~bad])),
        "hydrogen in the far red against the gas's velocity": O.water_in_the_air(),
        "blur of the N+ map (arcsec, 5%, 50%, 95%)": np.nanpercentile(g["T[N II] blur"], (5, 50, 95)),
        "across the field (2%, 50%, 98%)": {k: np.nanpercentile(g[k][~bad], (2, 50, 98)) for k in (
            "T[N II]", "T[S III]", "n[S II]", "n[Cl III]", "c", "[O III]/Hb")},
        "slit of Esteban et al. (2004)": {
            "MUSE": pick(new), "fibres": pick(old), "theirs": Lit.ESTEBAN_GAS,
            "their raw lines, our sums": pick(light),
            "T[S III] of their lines, their dust law, our atoms": light[
                "T[S III], their dust law, our atoms"],
            "P10 over P9 against theory: theirs, ours": [
                light["P10 over P9 against theory, theirs"], light["P10 over P9 against theory, ours"]],
            "our slit moved by 3 arcsec": O.moved_slit(*here) | {
                "[N II] 6584, theirs": Lit.ESTEBAN["[N II] 6584"][0]},
            "P9 over theory: their dust law, ours on their light, ours on MUSE": [
                light["P9 over theory, their dust law"], light["far-red scale"],
                new["far-red scale"]],
            "maps of Weilbacher et al. (2015)": O.same_place(*here),
            "H alpha over H beta as observed: theirs, MUSE, fibres": [
                Lit.ESTEBAN["Ha"][0] / 100, new["lines"]["Ha"] / new["lines"]["Hb"],
                old["lines"]["Ha"] / old["lines"]["Hb"]],
            "lines over theirs": {k: {v[0]: v[2] for v in checked[k]} for k in checked if "Orion" in k},
            "summary": {k: spread([v[2] for v in checked[k]]) for k in checked if "Orion" in k}},
        "our maps over the published ones": O.against_published(),
        "5755, plain sum of light over our fit": O.plain_sum(),
        "MUSE over fibres": O.against_fibres(),
        "stars against Gaia": {"stars": len(offset), "median offset": np.median(offset, 0),
                               "scatter": np.std(offset, 0),
                               "largest correction": max(np.hypot(e, n) for _, e, n in K.EXPOSURES)},
        "whole nebula, MUSE": pick(O.whole()), "whole nebula, fibres": pick(K.whole()),
        "rings": O.rings() | {"T[O III], fibres": K.rings()["T[O III]"]},
        "T[N II] against log density": float(trend),
        "evaporating discs": Q.discs(),
        "their own light": Q.own_light(), "their density": Q.density_trend(),
        "5755 over 6584 at 25,000 K and 5,000 per cm3": ruled,
        "disc 177-341, adaptive optics": {**Q.light(), "published": Lit.MESA_DELGADO,
                                          "header error (arcsec)": Q.maps()["header error"]},
        "real spread on the sky": big,
        "four slits of Hubble, Rubin et al. (2003)": H.summary(),
        "oxygen missed": {
            "with the spread seen on the sky": X.missed_oxygen(
                8300.0, big["T[O III], fibres"]["t2"], 6e3),
            "with the t2 of O'Dell et al. (2003)": X.missed_oxygen(
                8300.0, Lit.ODELL_ORION["t2_A O++"], 6e3),
            "with the t2 of Esteban et al.": X.missed_oxygen(8300.0, Lit.ESTEBAN_GAS["t2"][0], 6e3),
            "oxygen discrepancy of Esteban et al.": 10 ** (
                Lit.ESTEBAN_GAS["O++ recombination lines"][0]
                - Lit.ESTEBAN_GAS["O++ lines excited by collisions"][0])},
        "Bright Bar": {
            "T[N II] before, at, behind": [part(bar, "T[N II]", *q) for q in zones],
            "T[S III] before, at, behind": [part(bar, "T[S III]", *q) for q in zones],
            "T[O III] before, at, behind": [part(bar_old, "T[O III]", *q) for q in zones],
            "[O III]/Hb before, at, behind": [part(bar, "[O III]/Hb", *q) for q in zones],
            "density before, at its peak, behind": [part(bar, "n[S II]", -30, -15),
                                                    float(bar["n[S II]"].max()),
                                                    part(bar, "n[S II]", 20, 32)],
            "densest at": float(bar["across"][np.argmax(bar["n[S II]"])]),
            "brightest at, N+ and S+": [float(bar["across"][np.argmax(bar["light of " + ion])])
                                        for ion in ("N+", "S+")],
            "light of O++ 12 arcsec before and behind": [
                float(np.interp(x, bar["across"], bar["light of O++"])) for x in (-12.0, 12.0)],
            "lowest just before and highest near the front": {
                k: [float(bar[k][(bar["across"] > -20) & (bar["across"] < -5)].min()),
                    float(bar[k][np.abs(bar["across"]) < 8].max()),
                    float(bar["across"][np.abs(bar["across"]) < 8][
                        np.argmax(bar[k][np.abs(bar["across"]) < 8])])]
                for k in ("T[N II]", "T[S III]")}},
        "mercury line 4358 over 5461": float(K.lines()["mercury ratio"]),
    }


# --- NGC 7009 ----------------------------------------------------------------------------------------

def _rings(m: dict, key: str, edges) -> list:
    r = np.hypot(m["east"], m["north"])
    return [float(np.nanmedian(m[key][(r >= lo) & (r < hi)])) for lo, hi in zip(edges[:-1], edges[1:])]


def ngc7009() -> dict:
    import figures as F
    import ngc7009 as N
    a, b = N.physics(), N.physics(mode="nom")
    r = N.readings()
    split = {k: v for k, v in N.nitrogen_split().items() if k not in ("x", "y")}
    rivals, real = F.rivals(), {size * 0.4: N.structure(size) for size in (1, 2, 4, 8)}
    edges = (1.0, 2.5, 4, 6, 8, 10, 13, 17, 22, 28)
    dens = r["n[Cl III]"][0]
    asked, seen = rivals["fluctuations"]["t2"], real[0.8]["T[S III]"]["t2"]
    # the same line ratio read with other published atomic data
    ratio = A.diagnostic("T[S III]").ratio(r["T[S III]"][0], dens)
    others = [float(A.diagnostic("T[S III]", i).temperature(ratio, dens))
              for i in range(len(C.ATOMIC_ALTERNATIVES["S3"]))]
    ratio = A.diagnostic("T[N II]").ratio(r["T[N II]"][0], dens)
    others_n = [float(A.diagnostic("T[N II]", i).temperature(ratio, dens))
                for i in range(len(C.ATOMIC_ALTERNATIVES["N2"]))]
    # how the correction of T[N II] hangs on the temperature of the recombining gas
    c, dust = N.combined(), None
    ok = (c["Hb"] > 1.5e4) & (np.hypot(c["east"], c["north"]) > 1.2)
    dust = G.Dust(c, ok, N.T_GAS, 4000.0, N.R_V)
    density = np.where(np.isfinite(a["n[Cl III]"]), a["n[Cl III]"], 1500.0)
    shell = (np.hypot(a["east"], a["north"]) > N.SHELL[0]) & (
        np.hypot(a["east"], a["north"]) < N.SHELL[1])
    field = ((np.abs(a["east"]) < 5.7) & (a["north"] > -1.3) & (a["north"] < 6.0)
             & (np.hypot(a["east"], a["north"]) > 1.5))
    core = (np.hypot(a["east"], a["north"]) < 4) & (np.hypot(a["east"], a["north"]) > 1.2)
    fed = {}
    for t in (1000.0, 2000.0, 4000.0, 8000.0):
        q = G.nitrogen(c, dust, density, ok, t)
        use = shell & np.isfinite(q["T[N II]"])
        fed[int(t)] = [float(np.average(q[k][use], weights=c["Hb"][use]))
                       for k in ("T[N II]", "fed share")] + [float(np.nanmean(q["T[N II]"][core]))]
    return {
        "readings, 2016 and 2014": r,
        "published": {"Walsh et al. (2018)": Lit.WALSH, "Tsamis et al. (2008)": Lit.TSAMIS,
                      "Fang & Liu (2011)": Lit.FANG_LIU_GAS},
        "inner 4 arcsec, 2016 and 2014": {
            k: [float(np.nanmean(m[k][(np.hypot(m["east"], m["north"]) < 4)
                                      & (np.hypot(m["east"], m["north"]) > 1.2)])) for m in (a, b)]
            for k in ("T[N II] raw", "T[N II]", "fed share")},
        "nitrogen: how much of 5755 is recombination": split,
        "T[N II] and fed share in the shell, T[N II] in the inner 4 arcsec, for recombining gas at": fed,
        "rings": {"edges": edges, **{k: _rings(a, k, edges) for k in (
            "ADF", "O++ recombination", "O++ collisions", "T[S III]", "T[N II]", "c")}},
        "T[S III] with other atomic data": others, "T[N II] with other atomic data": others_n,
        "ADF in the field of Tsamis et al. (2008)": float(np.nanmean(a["ADF"][field])),
        "far-red scale, 2016 and 2014": [np.nanmean(m["far-red scale"]) for m in (a, b)],
        "two explanations": rivals,
        "real spread on the sky, by box size": real,
        "uneven temperature: asked for and seen (rms)": [math.sqrt(asked), math.sqrt(seen)],
        "cells along each line of sight needed to hide it": asked / seen,
        "lines over those of Fang & Liu (2011)": spread([v[2] for v in F.compared()["NGC 7009, MUSE"]]),
    }


# --- The Ring ------------------------------------------------------------------------------------------

def ring() -> dict:
    import ring as R
    m, q = R.hubble(), R.rings()
    ok = R.usable(m)
    slit = R.box(m, 18.0, 6.4, 72.0) & ok
    small, nitrogen, checks = R.small_scales(), R.small_scales("FQ575N"), R.small_checks()
    knots, layers = R.knot_test(), R.layers()
    spectra = {}
    for pos, (e, n) in ((1, (-7.4, 24.3)), (2, (-23.2, 4.9))):
        lines = R.jwst_lines(pos)
        h = R.h2_ladder(lines)
        near = (np.hypot(m["east"] - e, m["north"] - n) < 1.2) & ok
        hst = {k: float(np.nanmedian(m[k][near])) for k in ("T[O III]", "T[N II]", "n[S II]", "c")}
        s = R.sulphur(lines, hst["n[S II]"])
        spectra[pos] = {
            "east, north": (e, n), "H2 warm (K)": (h["T_warm"], h["T_warm_err"]),
            "H2 hot (K)": (h["T_hot"], h["T_hot_err"]), "hot share": h["hot share"],
            "H2 column (cm-2)": h["column"], "odd/even states": h["odd/even"],
            "T[S III]": (s["T"], s["T_err"]), "Hubble at the same spot": hst,
            "hydrogen lines over theory": R.hydrogen_check(lines, 9500.0, 500.0),
            "share of the named light in Webb's images": R.filter_light(pos)}
    peak = {k: float(layers["r"][np.argmax(layers[k])]) for k in R.LAYERS}
    keep = ("scale", "with noise", "same pixels", "same pixels err", "same pixels rise",
            "photon noise", "photon and read-out noise", "area", "electrons")
    more = ("other pixels", "other pixels err", "other pixels rise")
    return {
        "rings": q, "T[O III] over O'Dell et al. (2013)": q["T[O III]"][0] / R.odell(q["r"]),
        "slit of the WEAVE spectra": {
            "ours": {k: np.nanmedian(m[k][slit]) for k in ("T[O III]", "T[N II]", "n[S II]", "c")},
            "theirs": Lit.WEAVE},
        "JWST spectra": spectra, "layers peak at (arcsec)": peak,
        "knots": {k: knots[k] for k in ("threshold", "peaks", "dips", "scrambled", "noise", "area",
                                        "skewness", "stars")} | {
            "published count": Lit.WESSON_GLOBULES},
        "fine structure, O++": {k: small[k] for k in keep + more},
        "two looks at the same sky agree by": R.agreement(),
        "fine structure, N+": {k: nitrogen[k] for k in keep},
        "fine structure, published": Lit.ODELL_FINE,
        "checks of the fine structure": checks,
        "oxygen missed": X.missed_oxygen(9800.0, float(small["other pixels"][0]), 450.0),
    }


def galaxies() -> dict:
    """Share of each nebula's pixels above the two curves of the galaxy diagram."""
    import figures as F
    return {name: {curve: F.above(x, y, curve) for curve in F.CURVES}
            for name, (x, y) in F.galaxy_diagram().items()}


def run() -> dict:
    out = plain({"orion": orion(), "ngc7009": ngc7009(), "ring": ring(), "galaxy diagram": galaxies()})
    C.RESULTS_PATH.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    return out


def summary() -> str:
    q = json.loads(C.RESULTS_PATH.read_text())
    o, n, r = q["orion"], q["ngc7009"], q["ring"]
    whole, old = o["whole nebula, MUSE"], o["whole nebula, fibres"]
    bar, slit = o["Bright Bar"], o["slit of Esteban et al. (2004)"]
    trend = o["their density"]
    asked, seen = n["uneven temperature: asked for and seen (rms)"]
    read = n["readings, 2016 and 2014"]
    fine = r["fine structure, O++"]
    k = lambda v: f"{v:,.0f}"                                                  # noqa: E731
    return "\n".join((
        "Orion",
        f"  whole nebula: {k(whole['T[N II]'])} K from N+, {k(whole['T[S III]'])} K from S++, "
        f"{k(old['T[O III]'])} K from O++, {k(whole['n[S II]'])} electrons per cm3",
        f"  slit of Esteban et al.: {k(slit['fibres']['T[O III]'])} K from O++ (published 8,300), "
        f"{k(slit['MUSE']['T[N II]'])} K from N+ (published 10,150)",
        f"  across the Bright Bar: {', '.join(k(v) for v in bar['T[N II] before, at, behind'])} K",
        f"  {trend['discs']} evaporating discs: density at 30 arcsec {k(trend['density at 30 arcsec'])}"
        f" per cm3, falling as distance^{trend['slope']:.2f} (+-{trend['slope error']:.2f})",
        "NGC 7009, bright shell",
        *(f"  {name}: {k(read[key][0])} K (2016), {k(read[key][1])} K (2014)" for name, key in (
            ("[N II] as measured", "T[N II] raw"), ("[N II] corrected", "T[N II]"),
            ("[S III]", "T[S III]"), ("Paschen jump", "T(Paschen jump)"), ("He I", "T(He I)"))),
        f"  oxygen counted by recombination over collisions: {read['ADF']:.1f}",
        f"  uneven temperature asked for: {100 * asked:.0f}%, seen on the sky: {100 * seen:.1f}%",
        "The Ring",
        f"  T[O III] by ring: {', '.join(k(v) for v in r['rings']['T[O III]'][0][:9])} K",
        f"  fine structure (t2 x 1000): {1e3 * fine['same pixels'][0]:.1f} with the same pixels, "
        f"{1e3 * fine['other pixels'][0]:.1f} with other pixels, published 5.5",
        *(f"  H2 at position {p}: {k(v['H2 warm (K)'][0])} K beside gas of "
          f"{k(v['T[S III]'][0])} K" for p, v in r["JWST spectra"].items())))


if __name__ == "__main__":
    run()
    print(summary())
