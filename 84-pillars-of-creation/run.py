"""Run the whole project end to end.

    python run.py

Downloads whatever is not cached (5.2 GB), builds 20 mosaics of the Pillars from the archived exposures of 1995,
2014, 2021 and 2022 on one grid tied to Gaia, checks positions and brightness against Gaia, the official mosaics
and the released pictures, maps the dust and the glowing layers, measures how far every edge and every knot moved,
checks the knots on Webb's image, looks for what drives them, tests the tools on a made-up night, and writes the
figures, animations, the explorer page and results.json. Once the data are cached it runs offline.

    python run.py --refresh       # recompute every intermediate product (about 1.5 hours)
    python run.py --no-figures    # numbers only
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402

import config as C  # noqa: E402
import literature as L  # noqa: E402

T0 = time.time()


def say(text: str) -> None:
    print(text, flush=True)


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def step(title: str, output: str, work, refresh: bool) -> None:
    """One stage, skipped when its result file exists."""
    if (C.WORK / output).exists() and not refresh:
        say(f"[{time.time() - T0:5.0f} s] {title}: cached")
        return
    say(f"[{time.time() - T0:5.0f} s] {title}")
    work(lambda s: say("        " + str(s)))


def compute(refresh: bool) -> None:
    import changes
    import colour
    import compare
    import drift
    import dust
    import flow
    import jets
    import layers
    import mosaics
    import photometry
    import released
    import simulate
    import sources
    import webb
    if refresh:
        stars = C.WORK / "align" / "f187n_stars.npz"
        stars.unlink(missing_ok=True)
    say(f"[{time.time() - T0:5.0f} s] mosaics")
    mosaics.run(force=refresh, log=lambda s: say("        " + str(s)))
    step("brightness against Gaia", "photometry.json", photometry.run, refresh)
    step("against the official mosaics", "compare.json", compare.run, refresh)
    step("against the released pictures", "released.json", released.run, refresh)
    step("dust and nitrogen", "dust.json", dust.run, refresh)
    step("the pillars' edges", "drift.json", lambda log: drift.run(log=log), refresh)
    step("the layers of the glowing skin", "layers.json", lambda log: layers.run(log=log), refresh)
    step("the gas above the heads", "flow.json", lambda log: flow.run(log=log), refresh)
    step("a made-up night", "simulate.json", lambda log: simulate.run(log=log), refresh)
    step("moving knots", "jets.json", lambda log: jets.run(log=log), refresh)
    step("the knots on Webb's image", "webb.json", lambda log: webb.run(log=log), refresh)
    step("two hidden sources", "sources.json", lambda log: sources.run(log=log), refresh)
    step("difference images", "changes.json", lambda log: changes.run(log=log), refresh)
    step("the light's own colour", "colour.json", colour.facts, refresh)


def load(name: str) -> dict:
    return json.loads((C.WORK / f"{name}.json").read_text())


def collect() -> dict:
    """Everything worth quoting, in one file."""
    import align
    import drift
    import gaia
    cmp, jet, sim, dr = load("compare"), load("jets"), load("simulate"), load("drift")
    counts: dict[str, int] = {}
    for e in C.exposures():
        k = f"{e.epoch} {e.instrument}"
        counts[k] = counts.get(k, 0) + 1
    frames = {}
    for p in sorted((C.WORK / "align").glob("*.json")):
        f = json.loads(p.read_text())["frames"].values()
        frames[p.stem.replace("_", " ")] = dict(frames=len(f), stars=int(sum(q["stars"] for q in f)), rms_mas=round(float(np.median([q["rms_mas"] for q in f])), 2),
                                               shift_error_mas=round(float(np.median([q["err_mas"] for q in f])), 2))
    pairs = {n: {k: {q: v[q] for q in ("V", "V_err", "r", "r_err", "edges", "years", "cluster", "excess_kms", "r_kms", "r_err_kms", "starlit")} for k, v in p.items()} for n, p in dr["pairs"].items()}
    search = {k: v for k, v in jet["search"].items() if k != "features"} | dict(features=[{k: v for k, v in f.items() if k != "members"} for f in jet["search"]["features"]])
    ring = {k: v for k, v in jet["ring"].items() if k != "elsewhere"}
    rest = jet["ring"]["elsewhere"]
    ring |= dict(places_compared=len(rest), fastest_elsewhere=max(q["speed"] for q in rest), most_growth_elsewhere=max(abs(q["growth"]) for q in rest))
    back = {}
    for release in ("dr3", "dr4"):                  # how well Gaia knows where its stars were in 1995
        g = gaia.load(release)
        back[release] = round(float(np.median(align.star_positions(g, 1995.25)[2][(g.g > 14) & (g.g < 18.5) & (g.ruwe < 1.4)])), 2)
    glow = load("flow")
    glow["lines"] = {n: {h: {k: v for k, v in q.items() if k not in ("tried", "misfit")} for h, q in p.items()} for n, p in glow["lines"].items()}
    press = L.jet_from_press()
    skin = load("layers")
    skin = dict(tip={e: {k: v for k, v in q.items() if k not in ("arcsec", "profiles")} for e, q in skin["tip"].items()}, edges={k: v for k, v in skin["everywhere"].items() if k != "each"})
    return dict(
        exposures=counts, distance_pc=C.DISTANCE_PC, gaia_error_in_1995_mas=back, alignment=frames, against_official=cmp, against_released=load("released"), photometry={k: v for k, v in load("photometry").items() if k != "stars"},
        dust=load("dust"), layers=skin, cluster=dr["cluster"], edges=pairs,
        retreat_limit=drift.limit(dr["pairs"]["[S II] 1995-2014"]["library"]) | dict(expected_kms=round(L.expected_retreat_kms(), 4)), flow=glow,
        simulation=dict(truth=sim["truth"], response=sim["response"], kernels={k: {q: v[q] for q in ("V", "r", "r_err", "drift_error") if q in v} for k, v in sim["kernels"].items()},
                        knots={k: v for k, v in sim["knots"].items() if k != "each"}),
        knots=jet["features"], gas_or_starlight=jet["nature"], ring=ring, search=search, webb=load("webb"), hidden_sources=load("sources"), changes=load("changes"),
        colour=load("colour"),
        published=dict(jet_nasa_kms=press["kms_quoted"], jet_nasa_kms_from_length=press["kms_from_length"], mcleod2015=L.MCLEOD2015, stoop2023=L.STOOP2023, m16_kinematics=L.M16_KINEMATICS_2025,
                       outflows=L.MCLEOD2015_FLOWS, water_maser=L.HEALY2004, wen2026=L.WEN2026))


def summary(r: dict) -> None:
    k, c = r["knots"], r["against_official"]
    say("\n================ Q1: the Pillars of Creation, 1995 -> 2014 -> 2022 ================")
    say(f"\nExposures: {r['exposures']}")
    say("\nPositions: median offset of the stars from Gaia, ours / official (mas)")
    for n, v in c.items():
        say(f"  {n:22s} {np.hypot(*v['ours']['offset']):7.1f} / {np.hypot(*v['theirs']['offset']):7.1f}    brightness: official = {v['brightness']['slope']:.3f} x ours, scatter {v['brightness']['scatter_percent']:.1f} %")
    say("\nBrightness against Gaia's spectra:")
    for n, v in r["photometry"]["summary"].items():
        say(f"  {n}: {v['ratio']:.3f} +- {v['err']:.3f} ({v['stars']} stars)")
    d = r["dust"]["av_percentiles"]
    say(f"\nDust: A_V {d['50']} (90% of the field between {d['5']} and {d['95']});   McLeod et al. 2015: {L.MCLEOD2015['av'][0]}-{L.MCLEOD2015['av'][1]}")
    y = r["layers"]
    say(f"Glowing skin: hydrogen peaks {y['tip']['2014']['hydrogen']}\" outside sulfur at the tip of the middle pillar (Hester et al. 1996: {L.HESTER1996['hydrogen_arcsec']}\"), {y['edges']['hydrogen']}\" at {y['edges']['edges']} edges")
    m = r["cluster"]
    say(f"Cluster drift: {m['pmra']:.3f}, {m['pmdec']:.3f} mas/yr;   published (Gaia DR3): {L.M16_KINEMATICS_2025['pmra']}, {L.M16_KINEMATICS_2025['pmdec']}")
    say("\nDo the pillars' surfaces retreat? (km/s)")
    for n, p in r["edges"].items():
        for kind, v in p.items():
            say(f"  {n + ' (' + kind + ')':62s} {v['r_kms']:+.2f} +- {v['r_err_kms']:.2f}   {v['edges']} edges;   those facing the stars: {v['starlit']['r_kms']:+.2f} +- {v['starlit']['r_err_kms']:.2f}")
    t = r["retreat_limit"]
    say(f"  -> slower than {t['kms']} km/s (2 sigma): a pillar lasts at least {t['pillar_lasts_at_least_yr']:,.0f} years at that pace; expected from McLeod's mass loss: at least {t['expected_kms']} km/s")
    s = r["simulation"]
    say(f"  made-up night with a retreat of {s['truth']['retreat']} mas: found {s['kernels']['library']['r']} +- {s['kernels']['library']['r_err']}")
    w = r["flow"]
    say(f"  the glow streaming off the two highest heads: {w['up_kms']:+.1f} +- {w['up_err_kms']:.1f} km/s from the {w['used']} of {w['of']} cases with one clear answer; carried along with the gas it would do {w['sound_kms']:.0f} or more")
    q = s["knots"]
    say(f"  made-up fast knots: {q['right']} of {q['tried']} come out right, at {q['speed'] * 100:.0f} % of the true speed (scatter {q['speed_scatter'] * 100:.0f} %)")
    say("\nGas that moved by itself (km/s across the sky):")
    for n, v in k.items():
        say(f"  {n:20s} {v['kms']:6.1f} +- {v['kms_err']:.0f}   toward position angle {v['pa']:.0f}")
    p = r["published"]
    say(f"  jet, NASA 2015: {p['jet_nasa_kms']:.0f} km/s quoted, {p['jet_nasa_kms_from_length']:.0f} km/s from the length quoted beside it")
    g = r["ring"]
    say(f"  the ring as a whole: {g['speed_kms']} +- {g['speed_err_kms']} km/s, growth {g['growth_kms']} +- {g['growth_err_kms']} km/s; "
        f"moved {g['speed']} mas, at {g['places_compared']} other places at most {g['fastest_elsewhere']}")
    q = r["search"]
    say(f"  blind search: {q['hits']} of {q['patches']:,} patches move in both lines; with wrongly paired lines: {q['control_hits']}")
    w = r["webb"]
    say(f"  Webb 2022: {w['good']} knots compare well and lie {w['off_mas']} mas from where 1995-2014 puts them ({w['off_if_still_mas']} if they had stood still); the jet's tip: {w['knots']['jet, tip']['kms']} +- {w['knots']['jet, tip']['kms_err']} km/s")
    for n, h in r["hidden_sources"]["sources"].items():
        say(f"\nHidden source ({n}) at {h['ra']}, {h['dec']}: " + ", ".join(f"{f} {v['flux']}+-{v['err']}" for f, v in h["flux"].items()) + " uJy")
        say("  wider than a star of that brightness there: " + "; ".join(f"{f} {q['wide']}\" (95% of such stars: below {q['stars_wide_95']}\"), long axis toward PA {q['pa']:.0f}" for f, q in h["width"].items()))
    g, q = r["hidden_sources"]["jet"], r["hidden_sources"]["middle pillar"]
    say(f"  the first one lies {g['from_e23_arcsec']}\" from the mark of globule 23 on the map of Hester et al. (1996); by accident within 0.5\": {g['chance']:.1%}. The line through the jet's outer knots runs toward PA {g['axis_pa']:.0f}")
    say(f"  the second one lies {q['maser_mean_arcsec']}\" from the water maser that Healy et al. found in 2000-2002; by accident within 0.5\": {q['chance']:.1%}. The outflow HH 1176 runs toward PA {r['published']['outflows']['axis_pa']}")
    say(f"\nLight of the nebula: {r['colour']['luminance_cd_m2']} cd/m2, screen colour {r['colour']['screen_colour']}")


def main() -> int:
    ap = argparse.ArgumentParser(description="Q1: the Pillars of Creation from raw exposures")
    ap.add_argument("--refresh", action="store_true", help="recompute every intermediate product")
    ap.add_argument("--no-figures", action="store_true", help="numbers only")
    a = ap.parse_args()
    import fetch_data
    missing = [e.path for e in C.exposures() if not e.path.exists()]
    if missing or not C.MANIFEST.exists():
        fetch_data.run()
    C.WORK.mkdir(parents=True, exist_ok=True)
    compute(a.refresh)
    r = _jsonable(collect())
    C.RESULTS.write_text(json.dumps(r, indent=1, ensure_ascii=False) + "\n")
    if not a.no_figures:
        import explorer
        import figures
        import movie
        say(f"[{time.time() - T0:5.0f} s] figures")
        figures.run(log=lambda s: say("        " + s))
        movie.run(log=lambda s: say("        " + s))
        explorer.build(log=lambda s: say("        " + s))
    summary(r)
    say(f"\ndone in {(time.time() - T0) / 60:.0f} minutes; results.json written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
