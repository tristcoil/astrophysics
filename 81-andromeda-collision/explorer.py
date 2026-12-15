"""Write the interactive page (one offline HTML file) and check its orbit engine.

    python explorer.py          # writes figures/andromeda_explorer.html, then verifies

The page shows the merger probability over M31's proper-motion plane (the 120,000-run maps of
analysis.py) with every measurement since 2012 on it. Clicking the map, or moving the sliders,
runs fresh futures in the browser: explorer_orbits.js is a port of the Python engine (orbits.py,
halos.py and the Galactocentric step of coords.py), and ``verify()`` runs it under node on the
same initial conditions as Python, realisation by realisation.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402

import analysis  # noqa: E402
import config as cfg  # noqa: E402
import coords  # noqa: E402
import inputs  # noqa: E402
import montecarlo as mc  # noqa: E402
import orbits  # noqa: E402

TEMPLATE = cfg.PROJECT_DIR / "explorer_template.html"
ENGINE = cfg.PROJECT_DIR / "explorer_orbits.js"
OUT = cfg.FIGURE_DIR / "andromeda_explorer.html"
BODIES = ["MW", "M31", "LMC", "M33"]           # inputs.GALAXIES order, without the SMC
SCENARIOS = {"sawala": inputs.SAWALA, "j7": inputs.J7_INPUTS}


def _r(x, nd=4):
    return [_r(v, nd) for v in x] if isinstance(x, (list, tuple, np.ndarray)) else round(float(x), nd)


def frame() -> dict:
    a, off, vsun = coords.galactocentric_matrix()
    return dict(A=a.tolist(), offset=off.tolist(), vsun=vsun.tolist(), masyr_kms=cfg.MAS_YR_TO_KMS_PER_KPC)


def physics(p: orbits.Physics) -> dict:
    return dict(G=p.G, dt=p.dt, nt=p.nt, softening=p.softening, merge_r=p.merge_r, df=p.df,
                df_scale=p.df_scale, lnl_floor=p.lnl_floor, r_clip=p.r_clip, v_clip=p.v_clip,
                refresh=p.refresh, code_time_gyr=cfg.CODE_TIME_GYR)


def page_data() -> dict:
    res = json.loads(analysis.OUT_PATH.read_text())
    with np.load(analysis.CURVES_PATH, allow_pickle=False) as z:
        curves = {k.replace("__", "|"): z[k] for k in z.files}
    with np.load(cfg.DERIVED_DIR / "pm_maps.npz", allow_pickle=False) as z:
        maps = {k: z[k] for k in z.files}
    g = res["grid"]
    labels = {ph.name: ph.label for ph in analysis.PHYSICS_VARIANTS}
    labels["true_time"] = "Sawala et al.'s model, true 10 Gyr"
    out = dict(
        frame=frame(), sky={b: list(coords.sky_position(b)) for b in BODIES if b != "MW"}, bodies=BODIES,
        order=[k for k in inputs.SAMPLING_ORDER if not k.endswith("_SMC")],
        priors={k: {n: list(map(float, sc.priors[n])) for n in inputs.SAMPLING_ORDER if not n.endswith("_SMC")}
                for k, sc in SCENARIOS.items()},
        clip=inputs.SAWALA.clip_sigma, physics=physics(orbits.TRUE_TIME),
        t_grid=_r(res["t_grid"], 3),
        curves={k: _r(curves[f"{k}|MW-M31-M33-LMC|true_time"], 4)
                for k in ("sawala", "wu2026", "dr4_sawala_rest", "wu_dr4", "j7")},
        headline={k: dict(p=_r(g[f"{k}|MW-M31-M33-LMC|true_time"]["p"]), n=g[f"{k}|MW-M31-M33-LMC|true_time"]["n"],
                          t50=_r(g[f"{k}|MW-M31-M33-LMC|true_time"]["t50"], 2))
                  for k in ("sawala", "wu2026", "dr4_sawala_rest", "wu_dr4", "j7")},
        sawala_code_units=_r(g["sawala|MW-M31-M33-LMC|sawala"]["p"]),
        ladder=[dict(key=k, label=v["label"], ra=_r(v["pmra"], 2), dec=_r(v["pmdec"], 2), p=_r(v["p"]))
                for k, v in res["ladder"].items()],
        variants=[dict(key=k.split("|")[1], label=labels.get(k.split("|")[1], v["label"]), p=_r(v["p"]),
                       t50=_r(v["t50"], 2))
                  for k, v in res["variants"].items() if k.startswith("j7|")],
        tornado=[dict(name=r["name"], lo=_r(r["p_low"]), hi=_r(r["p_high"]), prior=_r(r["prior"], 3))
                 for r in res["tornado"]["j7"]][:8],
        timing=dict(mass=_r(res["timing"]["monte_carlo"]["dr4_wu"]["mass_radial"][1] / 1e12, 2),
                    mass_lambda=_r(res["timing"]["monte_carlo"]["dr4_wu"]["mass_lambda"][1] / 1e12, 2),
                    mass_lmc=_r(res["timing"]["monte_carlo"]["dr4_wu"]["mass_lmc_barycentre"][1] / 1e12, 2),
                    halo_sum=_r(res["timing"]["halo_sum"]["mean"] / 1e12, 2)),
    )
    m = {}
    for k in SCENARIOS:
        num, den = maps[f"{k}_merged"], maps[f"{k}_total"]
        p = np.where(den > 0, num / np.maximum(den, 1), np.nan)
        m[k] = dict(ra=_r(maps[f"{k}_edges_ra"], 2), dec=_r(maps[f"{k}_edges_dec"], 2),
                    p=[[None if not np.isfinite(v) else round(float(v), 3) for v in row] for row in p],
                    n=int(maps[f"{k}_n"]))
    out["maps"] = m
    return out


def build() -> Path:
    data = page_data()
    html = TEMPLATE.read_text()
    engine = ENGINE.read_text()
    if "</script" in engine:
        raise ValueError("the engine must not contain a closing script tag")
    html = html.replace("/*DATA*/null", json.dumps(data, separators=(",", ":")))
    html = html.replace("/*ENGINE*/", engine)
    OUT.write_text(html)
    print(f"  wrote {OUT} ({OUT.stat().st_size / 1e3:.0f} kB)")
    return OUT


# --- the check --------------------------------------------------------------------------------

_NODE = r"""
const E = require(process.argv[1]);
let buf = ''; process.stdin.on('data', d => buf += d); process.stdin.on('end', () => {
  const q = JSON.parse(buf), out = [];
  for (const s of q.samples) {
    const ic = E.initialConditions(q.frame, q.sky, q.bodies, s);
    const r = E.integrate(ic, q.physics, 0);
    out.push({ic: {pos: ic.pos, vel: ic.vel, rs: ic.rs, r200: ic.r200, vmax: ic.vmax},
              rmStep: r.rmStep, rmInto: r.rmInto, mw_m31: E.mergerStep(r.rmStep, r.rmInto, 0, 1)});
  }
  process.stdout.write(JSON.stringify(out));
});
"""


def _node(samples: list[dict], phys: orbits.Physics, bodies) -> list[dict]:
    q = dict(frame=frame(), sky={b: list(coords.sky_position(b)) for b in bodies if b != "MW"}, bodies=list(bodies),
             physics=physics(phys), samples=samples)
    p = subprocess.run(["node", "-e", _NODE, str(ENGINE)], input=json.dumps(q), capture_output=True,
                       text=True, check=True)
    return json.loads(p.stdout)


def verify(n: int = 240) -> dict:
    """The page's engine against the Python one, on the same sampled inputs."""
    if shutil.which("node") is None:
        print("  node not found: skipping the check of the page's engine")
        return {}
    bodies = BODIES
    smp = mc.draw(inputs.J7_INPUTS, n)
    ic = mc.initial_conditions(smp, bodies)
    py = orbits.run(ic["pos"], ic["vel"], ic["mass"], ic["conc"], ic["rs"], ic["r200"], ic["vmax"], orbits.TRUE_TIME)
    samples = [{k: float(v[s]) for k, v in smp.items()} for s in range(n)]
    js = _node(samples, orbits.TRUE_TIME, bodies)
    d_ic = max(max(np.abs(np.array(j["ic"]["pos"]) - ic["pos"][s]).max() / 800,
                   np.abs(np.array(j["ic"]["vel"]) - ic["vel"][s]).max() / 300,
                   np.abs(np.array(j["ic"]["vmax"]) / ic["vmax"][s] - 1).max(),
                   np.abs(np.array(j["ic"]["rs"]) / ic["rs"][s] - 1).max()) for s, j in enumerate(js))
    step_py = np.array([mc_step for mc_step in _py_steps(py, bodies)])
    step_js = np.array([j["mw_m31"] for j in js])
    same_flag = np.mean((step_py >= 0) == (step_js >= 0))
    same_step = np.mean(step_py == step_js)
    # Sawala et al.'s central orbits (their own time units and G), merger step by step
    cen = []
    for gal, sc in ((("MW", "M31"), inputs.SAWALA), (("MW", "M31", "LMC", "M33"), inputs.SAWALA)):
        s1 = mc.draw(sc, 1, clip=1e-6)
        b = [g for g in inputs.GALAXIES if g in gal]
        js1 = _node([{k: float(v[0]) for k, v in s1.items()}], orbits.SAWALA_PHYSICS, b)[0]
        cen.append(js1["mw_m31"])
    out = dict(n=n, max_ic_reldiff=float(d_ic), merger_flag_agree=float(same_flag), merger_step_equal=float(same_step),
               p_python=float(np.mean(step_py >= 0)), p_js=float(np.mean(step_js >= 0)), central_steps=cen,
               central_expected=[7306, 8236])
    print(f"  page engine vs Python on {n} J7 realisations: initial conditions to {d_ic:.1e}; MW-M31 outcome "
          f"agrees in {100 * same_flag:.1f}%, same step in {100 * same_step:.1f}% "
          f"(P = {out['p_js']:.3f} vs {out['p_python']:.3f}); central orbits {cen} (expected [7306, 8236])")
    return out


def _py_steps(py, bodies):
    for s in range(py["rm_step"].shape[0]):
        rm, into = py["rm_step"][s], py["rm_into"][s]

        def chain(i):
            seq = [(i, -1)]
            while rm[i] >= 0:
                seq.append((into[i], rm[i]))
                i = into[i]
            return seq
        best = -1
        for na, sa in chain(0):
            for nb, sb in chain(1):
                if na == nb:
                    st = max(sa, sb)
                    if st >= 0 and (best < 0 or st < best):
                        best = st
        yield best


if __name__ == "__main__":
    if "--verify-only" not in sys.argv:
        build()
    verify()
