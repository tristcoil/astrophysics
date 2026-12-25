"""Write the interactive page "Weigh two stars" (one offline HTML file).

Three parts:

1. AI Phe's real TESS and HARPS measurements with a model whose eight numbers the reader moves (or
   lets the page fit); masses and radii follow live.
2. A time machine: how the third star tips the pair's orbit, and where it stands on the sky.
3. The 776 weighed stars of DEBCat with the computed main sequence, and the life of a star of any mass.

The arithmetic is explorer_core.js, a port of eclipse.py. ``verify()`` runs it under node against
the Python functions, and starts its fitter from many wrong places.

    python explorer.py      # writes figures/eclipsing_binaries_explorer.html, then verifies
"""

from __future__ import annotations

import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np

TEMPLATE = cfg.PROJECT_DIR / "explorer_template.html"
CORE = cfg.PROJECT_DIR / "explorer_core.js"
OUT = cfg.FIGURE_DIR / "eclipsing_binaries_explorer.html"
#: Where the reader starts: a plausible but wrong guess.
START = dict(r1=0.0420, r2=0.0550, inc=89.2, light2=0.50, K1=46.0, K2=54.0, e=0.10, w=80.0)
MASSES = [0.1, 0.12, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.05, 1.1,
          1.15, 1.2, 1.3, 1.4, 1.5, 1.6, 1.8, 2.0, 2.25, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0]


def _r(x, digits: int = 5):
    """A number, or a list of them, with a few significant digits (None for missing ones)."""
    if isinstance(x, (list, tuple, np.ndarray)):
        return [_r(v, digits) for v in x]
    x = float(x)
    return None if not math.isfinite(x) else float(f"{x:.{digits}g}")


def _measurements(res: dict) -> dict:
    """AI Phe's stacked eclipses and HARPS velocities, the latter without the pair's own motion."""
    import fit_aiphe
    import fit_triple as ft
    import triple as tr

    best = res["_lc"]["subset"]["all"]
    ecl = {e["label"]: e["t"] for e in best["eclipses"]}
    gap = np.mean([ecl["S" + k[1:]] - ecl[k] for k in ecl if k[0] == "P" and "S" + k[1:] in ecl])
    P1 = tr.P_REF
    d = ft.load_data()
    p = ft.posterior()[2]
    q = ft.Fit(d).parts(p)
    rv, z, r = q["model"]["rv"][:d.rv["HARPS"].n], dict(zip(d.lin, q["zero"])), d.rv["HARPS"]
    assert d.inst[0] == "HARPS"
    f2 = p["M2"] / (p["M1"] + p["M2"])
    pair = (1 - f2) * rv[:, 0] + f2 * rv[:, 1]
    fib = z["HARPS new fibre"] * (r.t > ft.FIBRE_CHANGE) + z["HARPS EGGS"] * ((r.t > ft.EGGS[0] - 1) & (r.t < ft.EGGS[1] + 1))
    v = [x - z["system"] - fib - s * z["HARPS stars"] - pair for x, s in ((r.v1, -0.5), (r.v2, 0.5))]
    # phases count from the last primary eclipse before each spectrum: the third star makes the clock run
    # minutes early or late, and one fixed clock for all years would bend the velocity curves
    c = np.floor((r.t - tr.T_REF) / P1)
    last = tr.simulate(p, tr.T_REF + c * P1, np.ones(c.size, int), [])[0]
    s = best["stack"]
    keep = {k: np.abs(np.array(s[k]["h"])) < h for k, h in (("1", 12.0), ("2", 14.0))}
    out = dict(P=P1, gap=float(gap), ld=[_r(x, 9) for x in _law(best)], ef=3e-4, ev=0.03,
               when=[f"{2000 + (x - 2451545.0) / 365.25:.1f}" for x in r.t],
               phase=_r(((r.t - last) / P1) % 1.0, 7), v1=_r(v[0], 6), v2=_r(v[1], 6),
               eclipses=[s["1"]["eclipses"], s["2"]["eclipses"]])
    for k in ("1", "2"):
        out["h" + k] = _r(np.array(s[k]["h"])[keep[k]], 6)
        out["f" + k] = _r(np.array(s[k]["flux"])[keep[k]], 6)
    return out


def _law(best: dict) -> tuple:
    import eclipse as ec
    import fitting as F

    return F.ld_coeffs(dict(zip(best["names"], best["theta"])), ec.POWER2)


def _third_star(res: dict) -> dict:
    """The third star's place, the pair's tilt and the delay of its eclipses, 1970-2100."""
    import astrometry as ast
    import fit_triple as ft
    import triple as tr

    p = ft.posterior()[2]
    yr = np.arange(1970, 2100.1, 0.25)
    c = np.arange(-760, 1200)
    t = tr.T_REF + c * tr.P_REF
    ecl, _, st = tr.simulate(p, t, np.ones(c.size, int), [], ast.jd_of(yr))
    ok = np.isfinite(ecl)
    late = (ecl - np.polyval(np.polyfit(c[ok], ecl[ok] - t[ok], 1), c) - t) * 1440
    e, n = ft.to_sky(st[:, 3], st[:, 4], p["node1"])
    el = tr.elements(st, p)
    ev = res["future"]["events"]
    m = res["image"]["map"]
    e2 = el[:, 1] ** 2 + el[:, 2] ** 2
    return dict(year=_r(yr, 6), east=_r(-e * ft.PARALLAX, 5), north=_r(-n * ft.PARALLAX, 5),
                au=_r(np.linalg.norm(st[:, 3:6], axis=1), 5), inc=_r(np.degrees(el[:, 0]), 7), e=_r(np.sqrt(e2), 6),
                w=_r(np.arctan2(el[:, 2], el[:, 1]), 6), late=_r(np.interp(ast.jd_of(yr), t[ok], late[ok]), 5), events=ev,
                map=dict(axis=m["axis"], signal=[[None if v is None else round(v, 1) for v in row] for row in m["signal"]]),
                image=[res["image"]["contrast"], res["image"]["light"]["expected"]], closest=_r(res["ai_phe"]["fit"]["T3"][0], 7))


def _catalogue() -> dict:
    """DEBCat's stars and the computed main sequence."""
    import models
    import relations as rel

    s = rel.debcat()
    L = rel.luminosity(s)[0]
    ms = rel.main_sequence(s)
    names, inv = np.unique(s.system, return_inverse=True)
    order = [int(np.flatnonzero(inv == i)[0]) for i in range(names.size)]
    m = models.mist("solar")
    life = rel.lifetimes()
    q = lambda e, c: 10 ** np.interp(np.log(MASSES), np.log(m.mass), m.at_phase(e, c))
    return dict(systems=[[str(names[i]), _r(s.period[j], 5), _r(s.feh[j], 3)] for i, j in enumerate(order)],
                stars=[[int(inv[i]), int(s.comp[i]), str(s.sp[i]) if s.sp[i] not in ("none", "None", "-") else "",
                        _r(10 ** s.logM[i], 4), _r(s.logMe[i] * 230.26, 2), _r(10 ** s.logR[i], 4), _r(s.logRe[i] * 230.26, 2),
                        round(10 ** s.logT[i]) if math.isfinite(s.logT[i]) else None, _r(10 ** L[i], 3),
                        int(ms[i]) + 2 * int(s.feh[i] < rel.METAL_POOR)] for i in range(s.n)],
                model=dict(mass=MASSES, life=_r(np.exp(np.interp(np.log(MASSES), np.log(life["mass"]), np.log(life["life"]))) / 1e9, 4),
                           L0=_r(q(models.ZAMS, "log_L"), 4), L1=_r(q(models.TAMS, "log_L"), 4), R0=_r(q(models.ZAMS, "log_R"), 4),
                           R1=_r(q(models.TAMS, "log_R"), 4), T0=_r(q(models.ZAMS, "log_Teff"), 4), T1=_r(q(models.TAMS, "log_Teff"), 4)))


def page_data(res: dict) -> dict:
    a, f, c = res["ai_phe"], res["future"], res["cm_dra"]
    best = res["_lc"]["subset"]["all"]
    yr = np.array(f["years"])
    k = (yr > -12000) & (yr < 12000)
    k &= np.arange(yr.size) % 2 == 0
    es, ec = np.array(f["esinw"])[k], np.array(f["ecosw"])[k]
    w0 = {i: _r(a[i], 6) for i in ("M1", "M2", "R1", "R2")}
    return dict(measured=_measurements(res), start=START,
                best=dict(r1=_r(a["r1"][0], 6), r2=_r(a["r2"][0], 6), inc=_r(best["inc"], 7), light2=_r(best["theta"][5], 5),
                          K1=_r(a["fit"]["K1"][0], 6), K2=_r(a["fit"]["K2"][0], 6), e=_r(best["e"], 6), w=_r(best["omega"], 6)),
                adopted=w0, m3=_r(a["m3"], 4), P3=_r(a["fit"]["P3"], 4),
                ages=dict(year=yr[k].astype(int).tolist(), inc=_r(np.array(f["inc"])[k], 6), e=_r(np.hypot(es, ec), 5),
                          w=_r(np.arctan2(es, ec), 5)),
                third=_third_star(res), catalogue=_catalogue(),
                own=[["AI Phe", *[_r(a[i][0], 5) for i in ("M1", "M2", "R1", "R2")]],
                     ["CM Dra", *[_r(c[i][0], 4) for i in ("M1", "M2", "R1", "R2")]]])


def build(res: dict) -> Path:
    """Write the page and check its arithmetic."""
    html = TEMPLATE.read_text()
    assert html.count("/*CORE*/") == 1 and html.count("/*DATA*/") == 1
    data = page_data(res)
    text = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    html = html.replace("/*CORE*/", CORE.read_text()).replace("/*DATA*/", text)
    OUT.write_text(html)
    print(f"  wrote {OUT.relative_to(cfg.PROJECT_DIR)} ({OUT.stat().st_size / 1e3:.0f} kB)")
    if not verify(data):
        raise RuntimeError("the page's arithmetic disagrees with Python")
    return OUT


# --- the page's arithmetic against the Python functions ----------------------------------------------

NODE = r"""
const C = require(process.argv[2]);
const inp = JSON.parse(require("fs").readFileSync(process.argv[3], "utf8"));
const out = { cases: [], fits: [] };
for (const c of inp.cases) {
  const p = { ...c.p, ltt: C.lightTime(c.p.K1, c.p.K2, c.p.e, c.p.inc) };
  const w = C.weigh(c.P, p.K1, p.K2, p.e, p.inc, p.r1, p.r2);
  out.cases.push({ f1: C.eclipse(c.t, c.P, p, 1), f2: C.eclipse(c.t, c.P, p, 2), gap: C.interval(c.P, p.e, p.w, p.inc, p.ltt),
                   v: C.pattern(c.phase, p.e, p.w, p.inc), w: [w.M1, w.M2, w.R1, w.R2], total: C.totality(c.P, p, 1),
                   pos: c.phase.map(x => C.position(x, p.e, p.w, p.inc)) });
}
for (const s of inp.starts) {
  const t0 = Date.now(), r = C.fit(s, inp.d), p = C.fromVector(r.x, s.ld), w = C.weigh(inp.d.P, p.K1, p.K2, p.e, p.inc, p.r1, p.r2);
  out.fits.push({ chi2: r.chi2, w: [w.M1, w.M2, w.R1, w.R2], x: r.x, steps: r.path.length, ms: Date.now() - t0 });
}
console.log(JSON.stringify(out));
"""


def verify(data: dict, n: int = 60, starts: int = 40, verbose: bool = True) -> bool:
    import eclipse as ec
    import triple as tr

    node = shutil.which("node")
    if node is None:
        print("  node not found: the page's arithmetic was not checked")
        return True
    rng = np.random.default_rng(12)
    ld = data["measured"]["ld"]
    cases, ref = [], []
    for _ in range(n):
        p = dict(r1=rng.uniform(.03, .05), r2=rng.uniform(.045, .08), inc=math.radians(rng.uniform(87, 90)), light2=rng.uniform(.3, .7),
                 K1=rng.uniform(40, 60), K2=rng.uniform(40, 60), e=rng.uniform(0, .5), w=rng.uniform(0, 2 * math.pi), ld=ld)
        P, t, x = data["measured"]["P"], np.linspace(-0.6, 0.6, 41), np.linspace(0, 1, 17)
        ltt = ec.light_time_angle(p["K1"], p["K2"], p["e"], p["inc"])
        flux = [ec.eclipse_flux(t, P, p["r1"], p["r2"], p["inc"], p["e"], p["w"], p["light2"], ec.POWER2, *ld, k, ltt) for k in (1, 2)]
        tp = ec.time_of_periastron(0.0, P, p["e"], p["w"], p["inc"])
        v = ec.radial_velocity(x * P, tp, P, p["e"], p["w"], 1.0, 1.0, 0.0, 0.0)[0]
        m = ec.masses_radii(P, p["K1"], p["K2"], p["e"], p["inc"], p["r1"], p["r2"])
        pos = [tr._kepler_state(1.0, p["e"], p["inc"], 0.0, p["w"], 2 * math.pi * (q - tp / P), 1.0)[0].tolist() for q in x]
        fine = np.linspace(-0.6, 0.6, 200001)
        sep, behind = ec.separation(fine, P, p["e"], p["w"], p["inc"], 1, 0.0)
        cases.append(dict(p=p, P=P, t=t.tolist(), phase=x.tolist()))
        ref.append(dict(f1=flux[0], f2=flux[1], v=v, gap=ec.eclipse_interval(P, p["e"], p["w"], p["inc"], ltt),
                        w=[m[k] for k in ("M1", "M2", "R1", "R2")], pos=np.array(pos),
                        total=float(np.sum(sep < p["r2"] - p["r1"]) * (fine[1] - fine[0]) * 1440)))
    guess = [START] + [dict(r1=rng.uniform(.030, .046), r2=rng.uniform(.048, .072), inc=rng.uniform(87.2, 89.9), light2=rng.uniform(.40, .72),
                            K1=rng.uniform(42, 60), K2=rng.uniform(40, 58), e=rng.uniform(0, .4), w=rng.uniform(30, 170)) for _ in range(starts)]
    guess = [{**g, "inc": math.radians(g["inc"]), "w": math.radians(g["w"]), "ld": ld} for g in guess]
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "in.json").write_text(json.dumps(dict(cases=cases, starts=guess, d=data["measured"])))
        (tmp / "run.js").write_text(NODE)
        run = subprocess.run([node, str(tmp / "run.js"), str(CORE), str(tmp / "in.json")], capture_output=True, text=True, check=True,
                             timeout=600)
    js = json.loads(run.stdout)
    worst = {k: max(float(np.max(np.abs(np.array(j[k]) - np.array(r[k])))) for j, r in zip(js["cases"], ref))
             for k in ("f1", "f2", "gap", "v", "w", "pos", "total")}
    fits = js["fits"]
    best = min(f["chi2"] for f in fits)
    good = sum(f["chi2"] < 1.01 * best for f in fits)
    a = data["adopted"]
    off = [f"{100 * (fits[0]['w'][i] / a[k][0] - 1):+.2f}%" for i, k in enumerate(("M1", "M2", "R1", "R2"))]
    lost = [{k: round(v, 3) for k, v in g.items() if k != "ld"} for g, f in zip(guess, fits) if f["chi2"] >= 1.01 * best]
    ok = all(v < (0.02 if k == "total" else 1e-9) for k, v in worst.items()) and not lost
    if verbose:
        print(f"  page against Python over {n} random binaries, largest differences: " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
        print(f"  its fitter reaches the best fit from {good} of {len(fits)} starting points "
              f"({np.median([f['steps'] for f in fits]):.0f} steps, {np.median([f['ms'] for f in fits]):.0f} ms); "
              f"masses and radii against the full analysis: {', '.join(off)}" + (f"; FAILED from {lost}" if lost else ""))
    return ok


if __name__ == "__main__":
    import run

    print(build(run.analyse()))
