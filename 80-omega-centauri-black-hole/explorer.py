"""Write the interactive "weigh the black hole" page (one offline HTML file).

The page puts the seven fast stars of Haeberle et al. (2024) on a map of the inner
arcseconds of omega Centauri. The reader drags a black hole among them and sees
the least mass that keeps every chosen star bound from there (minmass.py's cones),
with the escape speed, the distance, the set of stars and the size of a dark
cluster of remnants (alternatives.py) as controls. The verdicts compare that mass
with H24, HB26, BH25 and this project's Jeans fits (jeans.py).

The arithmetic is explorer_core.js, a port of the Python functions. ``verify()``
runs it under node against minmass.cones / minmass.minimum, alternatives.required_mass,
relaxation_time and maxwell_tail, and the page's interpolations against their tables.

    python explorer.py      # writes figures/omega_cen_explorer.html, then verifies
"""

from __future__ import annotations

import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

import config as cfg
import literature as lit

TEMPLATE = cfg.PROJECT_DIR / "explorer_template.html"
CORE = cfg.PROJECT_DIR / "explorer_core.js"
OUT = cfg.FIGURE_DIR / "omega_cen_explorer.html"
ARROW_YEARS = 300
AGE_GYR = 12
REMNANTS = [("black holes, 20 M☉", 20.0), ("black holes, 10 M☉", 10.0),
            ("neutron stars, 1.4 M☉", 1.4), ("white dwarfs, 0.6 M☉", 0.6)]


def _r(x, nd=6):
    return round(float(x), nd)


def page_data(res: dict, jn: dict) -> dict:
    fs, mm = res["faststars"], res["minmass"]
    stars = [dict(name=s["name"], xi=_r(s["xi"]), eta=_r(s["eta"]), pmra=_r(s["pmra"]), pmdec=_r(s["pmdec"]),
                  mu=_r(s["mu"], 7), smu=_r(s["smu"], 5), r=_r(s["r"], 4), robust=bool(s["robust"]))
             for s in sorted(fs["inner_fast"], key=lambda s: s["name"])]
    cen = {k: dict(xi=_r(mm["centres"][k]["xi"]), eta=_r(mm["centres"][k]["eta"]))
           for k in ("avdm10", "h24_minmass", "h24_mcmc", "hb26")}

    def family(name):
        fam = jn["families"][name]
        rows, lim = fam["rows"], fam["limits"]
        c0 = min(r["chi2"] for r in rows)
        return dict(m_bh=[_r(r["m_bh"], 2) for r in rows], dchi2=[_r(r["chi2"] - c0, 4) for r in rows],
                    best=_r(lim["best"], 2), lo3=_r(lim["3sigma_lower"], 2), hi3=_r(lim["3sigma"], 2))

    cp = jn["compact_plane"]
    lim = sorted(((float(k), v["3sigma"]) for k, v in cp["limits"].items()), key=lambda t: t[0])
    hb = lit.HB26
    return dict(
        stars=stars, robust=[s["name"] for s in stars if s["robust"]],
        vesc=cfg.VESC_CLUSTER, dist=cfg.DIST_KPC, arrow_years=ARROW_YEARS, age_gyr=AGE_GYR,
        centres=cen,
        compare=dict(h24_mcmc99=lit.H24["mcmc_m99"], hb26_med=hb["m_med"], hb26_lo=hb["m_med"] - hb["m_lo"],
                     hb26_hi=hb["m_med"] + hb["m_hi"], hb26_99=hb["m99"], bh25_3sigma=lit.BH25["imbh_3sigma"]),
        jeans_baseline=family("constant beta + dark cluster"), jeans_mfl=family("constant beta"),
        compact=dict(a_pc=[_r(a, 8) for a, _ in lim], limit=[_r(m, 2) for _, m in lim]),
        remnants=[[n, m] for n, m in REMNANTS],
    )


def write(res: dict | None = None, jn: dict | None = None) -> Path:
    res = res if res is not None else json.loads(cfg.RESULTS_PATH.read_text())
    jn = jn if jn is not None else json.loads((cfg.CACHE_DIR / "jeans.json").read_text())
    html = TEMPLATE.read_text()
    assert html.count("/*CORE*/") == 1 and html.count("/*DATA*/") == 1
    data = json.dumps(page_data(res, jn), ensure_ascii=False, separators=(",", ":"))
    html = html.replace("/*CORE*/", CORE.read_text()).replace("/*DATA*/", data)
    OUT.write_text(html)
    return OUT


# --- verification against the Python modules ------------------------------------------------

def _cases(data: dict) -> dict:
    """Inputs for the node run, and the Python answers to compare with."""
    import alternatives
    import minmass
    allstars = {s["name"]: dict(xi=s["xi"], eta=s["eta"], mu=s["mu"]) for s in data["stars"]}
    sets = {"ACDEF": "ACDEF", "ABCDEFG": "ABCDEFG", "ACD": "ACD", "AC": "AC", "CDEF": "CDEF"}
    cases = []
    for label, names in sets.items():
        st = {k: allstars[k] for k in names}
        for vesc, dist in ((62.0, 5.43), (0.0, 5.43), (55.4, 4.8), (71.1, 5.494), (90.0, 5.2)):
            ref = minmass.minimum(st, vesc=vesc, dist_kpc=dist)
            probes = [(0.0, 0.0), (0.5, -0.3), (-1.2, 1.4), (2.0, 2.0)]
            cones = [[float(v) for v in minmass.cones(st, *map(float, p), vesc=vesc, dist_kpc=dist).values()]
                     for p in probes]
            top = max(ref["per_star"].values())
            binders = sorted(k for k, v in ref["per_star"].items() if v >= top * (1 - 1e-3) and v > 0)
            cases.append(dict(kind="point", names=names, vesc=vesc, dist=dist, a=0.0, probes=probes,
                              cones=cones, mass=ref["mass"], x=ref["xi"], y=ref["eta"], binders=binders))
    st = {k: allstars[k] for k in "ACDEF"}
    for a in (0.002, 0.0117, 0.0355, 0.08):
        for vesc in (62.0, 0.0):
            ref = alternatives.required_mass(st, a, vesc=vesc)
            cases.append(dict(kind="plummer", names="ACDEF", vesc=vesc, dist=cfg.DIST_KPC, a=a, probes=[], cones=[],
                              mass=ref["mass"], x=ref["xi"], y=ref["eta"]))
    life = [dict(m=m, a=a, me=me, ref=dict(t_rh_yr=alternatives.relaxation_time(m, me, alternatives.PLUMMER_RH * a)))
            for m, a, me in ((36815.76, 0.0354856, 10.0), (36815.76, 0.0354856, 0.6), (1e5, 0.1, 1.4))]
    # least-mass verdicts: the smallest Delta chi^2 at or above m (log-interpolated profile)
    masses = [0.0, 150.0, 5000.0, 13700.0, 18898.82, 25000.0, 36000.0, 52000.0, 2e5]
    above = {}
    for fam in ("jeans_baseline", "jeans_mfl"):
        f = data[fam]
        ms, cs_ = np.array(f["m_bh"]), np.array(f["dchi2"])

        def dchi2(m):
            if m <= ms[1]:
                return float(np.interp(m, ms[:2], cs_[:2]))
            return float(np.interp(math.log(m), np.log(ms[1:]), cs_[1:]))
        above[fam] = [0.0 if m <= f["best"] else dchi2(m) for m in masses]
    return dict(cases=cases, life=life, maxwell=alternatives.maxwell_tail(), masses=masses, above=above)


NODE_SCRIPT = r"""
const C = require(process.argv[2]);
const inp = JSON.parse(require("fs").readFileSync(process.argv[3], "utf8"));
const stars = inp.stars;
const out = { cases: [], life: [], maxwell: C.maxwellTail() };
for (const c of inp.cases) {
  const st = stars.filter(s => c.names.includes(s.name));
  const cones = c.probes.map(p => C.cones(st, p[0], p[1], c.vesc, c.dist, c.a));
  const best = C.lightest(st, c.vesc, c.dist, c.a);
  out.cases.push({ cones, mass: best.mass, x: best.x, y: best.y, binders: best.binders.slice().sort() });
}
for (const l of inp.life) out.life.push(C.lifetimes(l.m, l.a, l.me));
out.jeans_nodes = inp.compact.a_pc.map(a => C.jeansLimit(a, inp.compact));
out.chi_nodes = inp.jeans.m_bh.map(m => C.deltaChi2(m, inp.jeans));
out.above = {};
for (const fam of ["jeans_baseline", "jeans_mfl"]) out.above[fam] = inp.masses.map(m => C.deltaChi2Above(m, inp[fam]));
out.names = [C.listNames(["A"]), C.listNames(["A", "C"]), C.listNames(["A", "C", "F"])];
console.log(JSON.stringify(out));
"""


def verify(data: dict | None = None, verbose: bool = True) -> dict:
    node = shutil.which("node")
    if node is None:
        print("  node not found: explorer arithmetic not verified")
        return dict(verified=False)
    if data is None:
        res = json.loads(cfg.RESULTS_PATH.read_text())
        data = page_data(res, json.loads((cfg.CACHE_DIR / "jeans.json").read_text()))
    cs = _cases(data)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "in.json").write_text(json.dumps(dict(stars=data["stars"], cases=cs["cases"], life=cs["life"],
                                                     compact=data["compact"], jeans=data["jeans_baseline"],
                                                     jeans_baseline=data["jeans_baseline"],
                                                     jeans_mfl=data["jeans_mfl"], masses=cs["masses"])))
        (tmp / "run.js").write_text(NODE_SCRIPT)
        out = subprocess.run([node, str(tmp / "run.js"), str(CORE), str(tmp / "in.json")],
                             capture_output=True, text=True, check=True, timeout=300)
    js = json.loads(out.stdout)
    worst = dict(cone=0.0, mass_point=0.0, mass_plummer=0.0, position=0.0, t_rh=0.0, maxwell=0.0, above=0.0)
    ties_ok = True
    for c, j in zip(cs["cases"], js["cases"]):
        for pc, jc in zip(c["cones"], j["cones"]):
            for a, b in zip(pc, jc):
                worst["cone"] = max(worst["cone"], abs(a - b) / max(abs(a), 1.0))
        key = "mass_point" if c["kind"] == "point" else "mass_plummer"
        # relative, or absolute in Msun where the minimum is (near) zero
        worst[key] = max(worst[key], abs(j["mass"] - c["mass"]) / max(c["mass"], 1e3))
        if c["mass"] > 1.0:     # a zero minimum has no unique position
            worst["position"] = max(worst["position"], math.hypot(j["x"] - c["x"], j["y"] - c["y"]))
            if c["kind"] == "point" and j["binders"] != c["binders"]:
                ties_ok = False
    for l, j in zip(cs["life"], js["life"]):
        worst["t_rh"] = max(worst["t_rh"], abs(j["t_rh_yr"] / l["ref"]["t_rh_yr"] - 1))
    worst["maxwell"] = abs(js["maxwell"] / cs["maxwell"] - 1)
    worst["above"] = max(abs(a - b) for fam in cs["above"] for a, b in zip(cs["above"][fam], js["above"][fam]))
    names_ok = js["names"] == ["A", "A and C", "A, C and F"]
    nodes_ok = (max(abs(a - b) for a, b in zip(js["jeans_nodes"], data["compact"]["limit"])) < 1e-6
                and max(abs(a - b) for a, b in zip(js["chi_nodes"], data["jeans_baseline"]["dchi2"])) < 1e-9)
    ok = (worst["cone"] < 1e-12 and worst["mass_point"] < 1e-6 and worst["mass_plummer"] < 1e-4
          and worst["position"] < 2e-3 and worst["t_rh"] < 1e-12 and worst["maxwell"] < 1e-9
          and worst["above"] < 1e-9 and nodes_ok and ties_ok and names_ok)
    out = dict(verified=bool(ok), n_cases=len(cs["cases"]), worst=worst, table_nodes_exact=nodes_ok,
               ties_match=ties_ok)
    if verbose:
        print(f"  explorer arithmetic vs Python: {'OK' if ok else 'MISMATCH'} over {len(cs['cases'])} cases; "
              + ", ".join(f"{k} {v:.1e}" for k, v in worst.items())
              + f"; tied stars {'match' if ties_ok else 'DIFFER'}")
    return out


def main() -> int:
    path = write()
    print(f"  wrote {path.relative_to(cfg.PROJECT_DIR)} ({path.stat().st_size / 1e3:.0f} kB)")
    return 0 if verify()["verified"] else 1


if __name__ == "__main__":
    sys.exit(main())
