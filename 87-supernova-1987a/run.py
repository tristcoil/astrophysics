"""Run the whole project end to end.

    python run.py

Downloads whatever is not cached (2.9 GB), builds 113 pictures of Supernova 1987A from 441 Hubble exposures of 1994-2025 on
one grid tied to Gaia, follows the ring, its 26 hot spots, the lights outside it and the debris inside it through all of
them, adds the X-rays (Chandra), the ultraviolet echo of 1987 (IUE), the spectra of the centre and of the southwest
(Webb, Very Large Telescope), and writes the figures, the movie, the explorer page and results.json. Once the data are
cached it runs offline.

    python run.py --refresh       # recompute every intermediate product (hours)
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
import literature as T  # noqa: E402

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
        return None if not np.isfinite(o) else float(f"{float(o):.6g}")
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
    import arrival
    import beads
    import debris
    import distance
    import expansion
    import lightcurves
    import mosaics
    import outside
    import ringsize
    import scattered
    import southwest
    import webb
    import xray
    if refresh:
        (C.WORK / "necklace.npz").unlink(missing_ok=True)
    say(f"[{time.time() - T0:5.0f} s] mosaics")
    mosaics.run(force=refresh, log=lambda s: say("        " + str(s)))
    step("brightness in three apertures", "photometry.json", lambda log: lightcurves.table(log=log, force=refresh), refresh)
    step("how well do we know the day of greatest light?", "rehearsal.json", lambda log: lightcurves.rehearsal(log=log), refresh)
    step("the ring's light scattered inward", "scattered.json", lambda log: scattered.run(log=log, force=refresh), refresh)
    step("X-rays", "xray.json", xray.run, refresh)
    step("the hot spots", "beads.json", beads.run, refresh)
    step("how fast the ring grows", "expansion.json", expansion.run, refresh)
    step("lights outside the ring", "outside.json", outside.run, refresh)
    step("the debris", "debris.json", debris.run, refresh)
    step("the ring's size before the blast wave", "ringsize.json", ringsize.run, refresh)
    step("the distance", "distance.json", lambda log: distance.run(log=log), refresh)
    step("Webb: the centre", "webb.json", lambda log: webb.run(log=log, force=refresh), refresh)
    step("the southwest", "southwest.json", southwest.run, refresh)
    step("what arrived in the southwest", "arrival.json", arrival.run, refresh)


def load(name: str) -> dict:
    return json.loads((C.WORK / f"{name}.json").read_text())


def against_rosu(band: str, ring: dict, debris: dict) -> dict:
    """Our brightness over that of Rosu et al. (2024) at their twelve visits: lowest and highest ratio. The debris twice: as
    measured, and after each has taken away the ring's scattered light as they see fit."""
    theirs, share = (T.ROSU_R, T.ROSU_B)[band == "B"], T.ROSU_SCATTER[band]
    phot = load("photometry")
    out = {k: [] for k in ("ring", "debris_as_measured", "debris")}
    for day, (r, d, _) in theirs.items():
        i, j = (int(np.argmin(np.abs(np.array(s["day"]) - day))) for s in (ring, debris))
        out["ring"].append(ring["flux"][i] / (r * 1e-15))
        out["debris"].append(debris["flux"][j] / (d * 1e-16))
        out["debris_as_measured"].append(phot[debris["keys"][j]]["debris"] * debris["red"] / (d * 1e-16 / (1 - share[day][0] / 100)))
    return dict(visits=len(theirs), **{k: [min(v), max(v)] for k, v in out.items()})


def collect() -> dict:
    """Everything worth quoting, in one file."""
    import debris as D
    import distance
    import lightcurves as L
    import lighttravel as LT
    import photometry as P
    info = load("frames")
    phot, scat, beads, xr, web, arr, sw, dist = (load(k) for k in ("photometry", "scattered", "beads", "xray", "webb", "arrival", "southwest", "distance"))
    exposures: dict[str, int] = {}
    for e in C.exposures():
        exposures[f"{e.camera} {e.filter}"] = exposures.get(f"{e.camera} {e.filter}", 0) + 1
    frames = [f for v in info.values() for f in v["frames"].values()]
    align = {c: dict(frames=len(q), stars=int(np.median([f["stars"] for f in q])), star_scatter_mas=float(np.median([f["rms_mas"] for f in q])), error_mas=float(np.median([f["err_mas"] for f in q])))
             for c in ("WFPC2", "HRC", "UVIS") for q in [[f for f in frames if f["camera"] == c]]}

    ring, rosu = {}, {}
    for band, name in (("R", "red"), ("B", "blue"), ("O", "oxygen")):
        s = L.series(band, "ring")
        p, early = L.peak(s, 6000, 11000), s["day"] < 7000
        i = int(np.argmin(np.where(early, s["flux"], np.inf)))
        ring[name] = dict(visits=len(s["day"]), darkest_day=s["day"][i], rise=p["flux"] / s["flux"][i], peak_day=p["day"], peak_between=[p["low"], p["high"]], last_day=s["day"][-1], left=s["flux"][-1] / p["flux"], lowest_since=float(s["flux"][s["day"] > 9000].min() / p["flux"]),
                          rehearsal=load("rehearsal")[band], scatter=s["noise"], camera_factors={c: float(np.exp(-v[0])) for c, v in s["offsets"].items()}, wfpc2_fades_per_1000_days=s["ageing"]["per_1000_days"], stars_for_that=s["ageing"]["stars"])
        if band in "RB":
            rosu[name] = against_rosu(band, s, D.light(band))
    keep = ("peak_day", "peak_from", "peak_to", "factor", "factor_scatter")
    rows = xr["pictures"]["rows"]
    d, w, e = (np.array([q[c] for q in rows]) for c in ("day", "ratio", "err"))
    mean = lambda lo, hi: [float(np.average(w[m], weights=1 / e[m] ** 2)) for m in [(d > lo) & (d < hi)]][0]  # noqa: E731
    xrays = {k: {q: xr[k][q] for q in keep} | dict(last_day=xr[k]["day"][-1], left=xr[k]["last"] / xr[k]["peak_flux"]) for k in ("soft", "hard")}
    xrays |= dict(pictures=len(rows), west_east={f"{a}-{b}": mean(a, b) for a, b in ((4900, 6000), (6000, 7700), (7700, 8700), (9000, 11300), (13200, 14400))},
                  radius_arcsec=[float(np.mean([q["radius"] for q in rows if q["day"] < 5300])), float(np.mean([q["radius"] for q in rows if q["day"] > 14000]))], speed=xr["pictures"]["growth"]["speed"], e_speed=xr["pictures"]["growth"]["e_speed"])

    spots = {}
    phi = np.array(beads["spots"]["phi"])
    for band, name in (("R", "red"), ("B", "blue")):
        q = beads[band]["beads"]
        half, top, last = (np.array([b[k] for b in q]) for k in ("half_day", "peak_day", "last_share"))
        f, day = np.array(beads[band]["flux"]), np.array(beads[band]["day"])
        i2000 = int(np.argmin(np.abs(day - 5000)))
        spots[name] = dict(number=len(q), half_lit=[half.min(), half.max()], half_lit_east=np.median(half[phi < 180]), half_lit_west=np.median(half[phi >= 180]), peak=[top.min(), top.max()], peak_median=np.median(top),
                           left=[last.min(), last.max()], growth_by_2000=dict(day=day[i2000], most=float((f[i2000] / f[:6].min(0)).max()), at_phi=float(phi[np.argmax(f[i2000] / f[:6].min(0))])))

    deb = load("debris")
    out_d = {}
    for band, name in (("R", "red"), ("B", "blue")):
        q, h = deb[band], deb[band]["heating"]
        k = sorted(k for k in scat if k.endswith(band))
        share = [scat[a]["debris"] / phot[a]["debris"] for a in (k[0], k[-1])]
        i = [int(np.argmin(np.abs(np.array(q["day"]) - t))) for t in (0, 5000, 8328, 14100)]
        out_d[name] = dict(size=q["fits"]["since 2001"] | dict(pairs_used=q["used"], pairs=q["pairs"], scatter=q["scatter"]), half_of_light_within_kms=float(np.median([v for v, a in zip(q["half_light"], q["keys"]) if info[a]["camera"] == "UVIS"])),
                           scattered_ring_light=share, west_east=[q["west_east"][a] for a in i], darkest_day=h["minimum_day"], rise=h["rise"], xray_recipe_over_measured=h["too_bright"], best_power=h["best_power"], radioactive_share=h["radioactive_share"])
        y, day = np.array(h["flux"]), np.array(h["day"])
        out_d[name]["level_since_10700"] = [float(y[day > 10650].min()), float(y[day > 10650].max())]

    # the share of the debris' light that is the ring's, on the visits that Rosu et al. analysed: ours, theirs (percent)
    shared = {}
    for band, name in (("R", "red"), ("B", "blue")):
        days, keys = list(T.ROSU_SCATTER[band]), [k for k in scat if k.endswith(band)]
        near = [min(keys, key=lambda k: abs(info[k]["day"] - d)) for d in days]
        shared[name] = [[100 * scat[k]["debris"] / phot[k]["debris"] for k in near], [T.ROSU_SCATTER[band][d][0] for d in days]]

    cubes = {k: dict(day=v["day"], core=v["lines"][0]["v"], e_core=v["lines"][0]["e_v"], light=v["total"], significance=v["significance"]) | (dict(east_mas=v["place"]["e"] * 1e3, north_mas=v["place"]["n"] * 1e3) if "place" in v else {}) for k, v in web["cubes"].items()}
    centre = dict(cubes=cubes, across=[web["sky"], web["e_sky"]], east=web["across"]["east"], north=web["across"]["north"], scatter=web["across"]["scatter"], towards_us=[-web["radial"], web["e_radial"]], kick=[web["kick"], web["e_kick"]])

    where = sw["front_star"]
    southwest = dict(sector=[203, 233], days=sw["O"]["day"][-6:], new_light=sw["O"]["excess"][-6:], error=sw["O"]["wander"][-6:], stretch_growth=sw["stretch_growth"], rest_change=sw["rest_change"], efold_days=[sw["efold_days"], sw["e_efold_days"]],
                     others_2025=[min(q[-1] for q in sw["O"]["other_ratios"]), max(q[-1] for q in sw["O"]["other_ratios"])], ratio_2025=sw["O"]["ratio"][-1], flux=[sw["lines"]["O"]["flux"], sw["lines"]["O"]["error"]], predicted_flight=sw["flight"], forecast=sw["forecast"], lines=sw["lines"], oxygen_to_hydrogen=sw["oxygen_to_hydrogen"],
                     star_offset_mas=where["offset"], e_star_offset_mas=where["e_offset"], calibration_stars=[min(sw["stars"]["change"]), max(sw["stars"]["change"])], single_exposures=sum(len(v) for v in sw["singles"].values()))
    lines = [{k: q[k] for k in ("ion", "wave", "ev", "speed", "e_speed", "growth", "growth_floor") if k in q} | dict(before=[q["early"]["day"], q["early"]["flux"], q["early"]["err"]], after=[q["late"]["day"], q["late"]["flux"], q["late"]["err"]]) for q in arr["infrared"]["lines"]]
    tw = arr["twins"]
    knots = {k: {a: v[a] for a in ("e", "n", "v", "spread", "flux", "share", "depth", "radius", "height", "speed") if a in v} for k, v in (*arr["muse"]["knots"].items(), ("3", arr["knot3"]))}
    arrived = dict(uves={k: tw[k] for k in ("day", "nights", "hours", "ratio", "e_ratio", "theory", "peaks", "hydrogen", "e_hydrogen", "ring_oxygen_to_hydrogen")}, muse_day=arr["muse"]["day"], knots=knots, share_explained=arr["explained"], lines=lines,
                   speed=arr["infrared"]["speed"], scatter=arr["infrared"]["scatter"], high=arr["infrared"]["n_high"], shell={k: v for k, v in arr["shell"].items() if k != "rows"} | dict(lines=len(arr["shell"]["rows"])),
                   hubble={k: arr["hubble"]["excess"][k][-6:] for k in "123"}, hubble_elsewhere=arr["hubble"]["wander"][-6:])

    out = load("outside")
    lights = [{k: q[k] for k in ("phi", "rho", "e", "n", "change", "sigma", "on")} for q in out["spots"]]
    q = beads["R"]                                                  # a typical spot in the ring in July 2019, as observed (with the dust)
    typical = float(np.median(np.array(q["flux"])[int(np.argmin(np.abs(np.array(q["day"]) - 11837)))])) / P.deredden("F625W")
    sizes = {k: v for k, v in dist["ruler"].items()}
    clocks = {k: dict(distance=v["distance"][2], error=(v["distance"][3] - v["distance"][1]) / 2, radius_light_days=v["median"][0], delay_days=v["median"][2], tilt=v["median"][1], lnp=v["lnp"]) for k, v in dist["fits"].items()}
    for v in clocks.values():
        s = np.sin(np.radians(v["tilt"]))
        v["near_side_day"], v["far_side_day"] = v["radius_light_days"] * (1 - s), v["radius_light_days"] * (1 + s)
    return dict(exposures=exposures, pictures=len(info), visits=len({k[:10] for k in info}), alignment=align, ring=ring, against_rosu=rosu, xrays=xrays, spots=spots,
                expansion={n: load("expansion")[b]["speed"] for b, n in (("R", "red"), ("B", "blue"))}, outside=dict(lights=lights, control=len(out["control"]), spot_over_brightest=typical / lights[0]["change"]), southwest=southwest, arrival=arrived,
                debris=out_d, scattered_on_shared_visits=shared, centre=centre, published=T.ANSWERS,
                distance=dict(ring_radius_mas=sizes, spectra=len(dist["data"]["N III] 1750"]["day"]), fits=clocks, tilt_from_images=distance.TILT[0], known=dist["known"], panagia_with_our_radius=LT.distance_kpc(T.PANAGIA_RING_CM / C.LIGHT_DAY_CM, sizes["adopted"]["size"] / 1e3)))


def summary(r: dict) -> None:
    p = r["published"]
    pm = lambda v, d=0: f"{v[0]:.{d}f} +- {v[1]:.{d}f}"  # noqa: E731
    say("\n================ Q13: Supernova 1987A, 1987 -> 2026 ================")
    say(f"\nHubble: {sum(r['exposures'].values())} exposures, {r['visits']} visits, {r['pictures']} pictures; typical alignment error " + ", ".join(f"{k} {v['error_mas']:.2f} mas" for k, v in r["alignment"].items()))
    say("\nThe ring's light:")
    for n, v in r["ring"].items():
        say(f"  {n:7s} darkest on day {v['darkest_day']:.0f}, x{v['rise']:.1f}, brightest on day {v['peak_day']:.0f} ({v['peak_between'][0]:.0f}-{v['peak_between'][1]:.0f}), {v['left'] * 100:.0f}% left on day {v['last_day']:.0f}")
    say(f"          published peak: day {p['ring_peak_day'][0]}-{p['ring_peak_day'][1]}; made-up curves with a lopsided top are placed " + ", ".join(f"{v['rehearsal']['lopsided']['late_by']:.0f}" for v in r["ring"].values()) + " days too late (red, blue, oxygen)")
    for n in ("soft", "hard"):
        v = r["xrays"][n]
        say(f"  {n + ' X-rays':13s} brightest on day {v['peak_day']:.0f} ({v['peak_from']:.0f}-{v['peak_to']:.0f}), {v['left'] * 100:.0f}% on day {v['last_day']:.0f}")
    for n, v in r["against_rosu"].items():
        say(f"  {n}: ours over Rosu et al. 2024, {v['visits']} visits: ring {v['ring'][0]:.3f}-{v['ring'][1]:.3f}, debris as measured {v['debris_as_measured'][0]:.3f}-{v['debris_as_measured'][1]:.3f}, without scattered light {v['debris'][0]:.3f}-{v['debris'][1]:.3f}")
    s = r["spots"]["red"]
    say(f"\n{s['number']} hot spots: half lit on days {s['half_lit'][0]:.0f}-{s['half_lit'][1]:.0f} (east {s['half_lit_east']:.0f}, west {s['half_lit_west']:.0f}), brightest around day {s['peak_median']:.0f} (published: {p['spots_peak_day']}), {s['left'][0] * 100:.0f}-{s['left'][1] * 100:.0f}% left in 2025")
    x = r["expansion"]["red"]
    say(f"Ring's growth, days 7,700-11,500: crest {pm(x['ridge']['7700-11500'])}, wide Gaussian {pm(x['gauss']['7700-11500'])}, centre of light {pm(x['centroid']['7700-11500'])} km/s; published {pm(p['ring_speed'])}")
    say(f"X-ray ring: {r['xrays']['speed']:.0f} +- {r['xrays']['e_speed']:.0f} km/s; published {pm(p['xray_ring_speed'])};   west : east {', '.join(f'{v:.2f}' for v in r['xrays']['west_east'].values())}")
    say(f"Outside the ring: {len(r['outside']['lights'])} new lights; the search run backwards in time finds {r['outside']['control']}")
    for n, v in r["debris"].items():
        q = v["size"]
        say(f"Debris, {n}: size grows as age^{q['exponent']:.2f} +- {q['e_exponent']:.2f}, half of the light within {v['half_of_light_within_kms']:.0f} km/s; darkest on day {v['darkest_day']:.0f}, then x{v['rise']:.1f}; radioactive glow at most {v['radioactive_share'] * 100:.0f}% today; X-ray recipe of 2011 gives {v['xray_recipe_over_measured']:.1f} x too much; west : east {', '.join(f'{a:.2f}' for a in v['west_east'])}")
    c = r["centre"]
    say(f"\nThe glow near the centre: {c['towards_us'][0]:.0f} +- {c['towards_us'][1]:.0f} km/s towards us, {pm(c['across'])} across the sky, together {pm(c['kick'])};  published {pm(p['kick'])}, {pm(p['kick_2024'])}")
    w, a = r["southwest"], r["arrival"]
    say(f"\nSouthwest, oxygen light: x{w['stretch_growth']:.2f} from 2021 to 2025 while the rest went x{w['rest_change']:.2f}; e-folding time {pm(w['efold_days'])} days")
    say(f"  the two oxygen lines, autumn 2024: ratio {a['uves']['ratio']:.2f} +- {a['uves']['e_ratio']:.2f} (atomic physics: {a['uves']['theory']})")
    for n, v in a["knots"].items():
        say(f"  knot {n}: {v['v']:.0f} km/s away from us, {v['radius']:.2f}\" from the explosion, {v['speed']:.0f} km/s in all; the filter passes {v['share'] * 100:.0f}%")
    say(f"  {a['high']} highly ionised lines at {a['speed']:.0f} km/s (scatter {a['scatter']:.0f}); growth since 2023/24: " + ", ".join(f"{q['ion']} x{q['growth']:.0f}" if q["growth"] else f"{q['ion']} >x{q['growth_floor']:.0f}" for q in a["lines"] if q["ev"] > 30))
    say(f"  distance if that shell is round: {a['shell']['distance']:.1f} kpc (scatter between lines {a['shell']['spread']:.1f})")
    say("\nDistance from the ring's light echo (kpc):")
    for n, v in r["distance"]["fits"].items():
        say(f"  {n:42s} {v['distance']:.1f} +- {v['error']:.1f}   ring {v['radius_light_days']:.0f} light-days")
    say(f"  eclipsing binaries {pm(p['distance_eclipsing_binaries'], 2)}, our Cepheids {pm(p['distance_cepheids'], 1)}, Panagia {pm(p['distance_panagia'], 1)}, Gould & Uza < {p['distance_gould_below']:.0f}")


def main() -> int:
    ap = argparse.ArgumentParser(description="Q13: forty years of Supernova 1987A")
    ap.add_argument("--refresh", action="store_true", help="recompute every intermediate product")
    ap.add_argument("--no-figures", action="store_true", help="numbers only")
    a = ap.parse_args()
    import fetch_data
    if not C.MANIFEST.exists() or any(not j[0].exists() for j in fetch_data.jobs(None)):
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
