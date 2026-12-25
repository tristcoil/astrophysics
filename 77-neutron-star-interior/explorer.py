"""Write the interactive neutron-star builder (one offline HTML page).

The page solves the TOV equations in the browser whenever a slider moves.
Four numbers (Read et al. 2009's piecewise polytrope: the pressure at
rho1 = 10^14.7 g/cm^3 and three adiabatic indices) give a whole family of
stars. The page draws them over the NICER mass-radius regions of both analysis
teams, the mass of PSR J0740+6620 and the GW170817 box, and judges them by the
scorecard's own rules (scorecard.py):

* heaviest pulsar: the probability that J0740 is lighter than M_TOV is at least 5%;
* GW170817: Lambda_tilde at q = 0.87 is inside the 90% interval 70-720;
* NICER: the M-R curve crosses each analysis's 95.4% region;
* causality: sound never outruns light inside the heaviest star.

The solver is explorer_tov.js, a line-by-line port of eos.py and tov.py.
``verify()`` runs it under node against Python, star by star, and checks the
page's NICER test (curve through the 95.4% contour) against the scorecard's
KDE test for every named equation of state.

    python explorer.py      # writes figures/neutron_star_explorer.html, then verifies
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys

import numpy as np

import config as cfg
import eos as E
import figures as F
import gw170817
import masses
import nicer
import posterior as P
import superfluid
import tov

TEMPLATE = cfg.PROJECT_DIR / "explorer_template.html"
SOLVER = cfg.PROJECT_DIR / "explorer_tov.js"
OUT = cfg.FIGURE_DIR / "neutron_star_explorer.html"
#: posterior bands the page can show, by inference scenario (inference.py)
BANDS = {"xpsi_now": "X-PSI team NICER + radio + GW170817",
         "im_now": "Illinois-Maryland team NICER + radio + GW170817",
         "gw_j0740": "GW170817 + heaviest pulsars only"}
#: named EOS drawn as reference curves (figures.EOS_SHOWN plus the 1939 free neutron gas)
NAMED = ["Free neutrons (OV 1939)"] + F.EOS_SHOWN
Q_GW = 0.87
LT_INTERVAL = (70.0, 720.0)


def _r(a, nd=3) -> list:
    return [round(float(x), nd) for x in np.asarray(a).ravel()]


def _thin(xy: np.ndarray, n_max: int) -> np.ndarray:
    """Every k-th point of a closed line, keeping it closed."""
    if len(xy) <= n_max:
        return xy
    k = int(np.ceil(len(xy) / n_max))
    out = xy[::k]
    return np.vstack([out, xy[:1]]) if np.allclose(xy[0], xy[-1]) else np.vstack([out, xy[-1:]])


def nicer_data() -> list[dict]:
    import contourpy
    out = []
    for team, keys in F.NICER_SHOWN.items():
        for key in keys:
            post = nicer.posterior(key)
            kde = post.kde
            l95, l68 = kde.hpd_levels((0.954, 0.683))
            gen = contourpy.contour_generator(x=kde.r_axis, y=kde.m_axis, z=kde.pdf_grid)
            lines = {}
            for name, lvl in (("c95", l95), ("c68", l68)):
                segs = [np.asarray(s) for s in gen.lines(lvl) if len(s) > 3]
                for s in segs:  # the grid is padded, so every region must close
                    assert np.allclose(s[0], s[-1]), f"{key}: open {name} contour"
                lines[name] = [[_r(p, 3) for p in _thin(s, 140)] for s in segs]
            j = np.unravel_index(np.argmax(kde.pdf_grid), kde.pdf_grid.shape)
            out.append(dict(key=key, psr=post.src["psr"], team=team, paper=post.src["paper"],
                            peak=[round(float(kde.r_axis[j[1]]), 3), round(float(kde.m_axis[j[0]]), 3)],
                            **lines))
    return out


def named_data() -> list[dict]:
    import pandas as pd
    import scorecard
    curves = F.named_curves()
    sc = pd.read_csv(cfg.DERIVED_DIR / "scorecard.csv").set_index("label")
    read = E.read2009_table()
    by_label = {d["label"]: d.get("read") for d in cfg.NAMED_EOS.values()}
    eos_by_label = {label: (kind, eos) for _, label, kind, eos in scorecard.named_eos()}
    out = []
    for label in NAMED:
        c = curves[label]
        kind, eos = eos_by_label[label]
        keep = (c["m"] >= 0.1) & (c["r"] <= 18.0)
        idx = np.unique(np.r_[np.linspace(0, keep.sum() - 1, 90).astype(int)])
        m, r = c["m"][keep][idx], c["r"][keep][idx]
        # p(rho) up to the centre of the heaviest star (densities a star can reach)
        fam = tov.family(eos, n=60)
        hh = np.geomspace(1e-3, fam.hc_mmax, 500)
        vals = np.array([E.eos_eval(h, eos.kind, eos.par) for h in hh])
        rho = vals[:, 3] / E.RHO_CGS_TO_KM
        p = vals[:, 0] / E.P_CGS_TO_KM
        sel = (rho >= 8e13) & (p > 0)
        lr = np.log10(rho[sel])
        grid = np.linspace(lr[0], lr[-1], 70)
        lp = np.interp(grid, lr, np.log10(p[sel]))
        rk = by_label.get(label)
        row = sc.loc[label]
        out.append(dict(label=label, kind=kind, m=_r(m), r=_r(r), m_max=round(float(c["m_max"]), 4),
                        logrho=_r(grid, 4), logp=_r(lp, 4),
                        theta=([read[rk][k] for k in ("logp1", "g1", "g2", "g3")]
                               if rk in read else None),
                        r14=round(float(row["r14"]), 3), lam14=round(float(row["lam14"]), 1)))
    return out


def presets() -> list[dict]:
    """Read et al.'s four-number fits of every named model they tabulated (SLy
    first, the page's starting point), then the best-fitting draw of each fit."""
    read = E.read2009_table()
    models = sorted(cfg.NAMED_EOS.values(), key=lambda d: d["label"] != "SLy")
    out = [dict(label=f"{d['label']} (Read et al. 2009 fit)", short=d["label"], kind="model",
                theta=[read[d["read"]][k] for k in ("logp1", "g1", "g2", "g3")])
           for d in models if d.get("read") in read]
    for sc, text in BANDS.items():
        path = cfg.DERIVED_DIR / f"dynesty_{sc}.npz"
        if not path.exists():
            continue
        d = np.load(path, allow_pickle=False)
        best = d["samples"][int(np.argmax(d["logl"]))]
        out.append(dict(label=f"Best fit to {text}", short=f"best fit ({sc})",
                        theta=_r(best, 4), kind="fit", scenario=sc))
    return out


def band_data() -> dict:
    out = {}
    for sc, text in BANDS.items():
        try:
            post = P.load(sc)
        except FileNotFoundError:
            continue
        rb = F._band(post, "r_curve")
        pb = F._band(post, "logp_curve", cut_rho=True)
        ok = np.isfinite(rb[0])
        okp = np.isfinite(pb[0])
        r14 = P.interval(post["r14"], 0.9)
        out[sc] = dict(label=text, m=_r(P.M_GRID[ok], 3), r5=_r(rb[0, ok]), r50=_r(rb[1, ok]),
                       r95=_r(rb[2, ok]), logrho=_r(np.log10(P.RHO_GRID[okp]), 4),
                       lp5=_r(pb[0, okp], 4), lp50=_r(pb[1, okp], 4), lp95=_r(pb[2, okp], 4),
                       r14=r14)
    return out


def scorecard_rows() -> list[dict]:
    import pandas as pd
    import scorecard
    sc = pd.read_csv(cfg.DERIVED_DIR / "scorecard.csv")
    keys = [k for keys in F.NICER_SHOWN.values() for k in keys]
    rows = []
    for _, row in sc.iterrows():
        if row["label"] in F.SCORE_SKIP:
            continue
        nic = {k: bool(row[f"in95_{k}"]) for k in keys if f"in95_{k}" in row}
        rows.append(dict(label=row["label"], kind=row["kind"], m_max=round(float(row["m_max"]), 3),
                         r14=None if not np.isfinite(row["r14"]) else round(float(row["r14"]), 2),
                         lam14=None if not np.isfinite(row["lam14"]) else round(float(row["lam14"])),
                         lt=None if not np.isfinite(row["lt_q087"]) else round(float(row["lt_q087"])),
                         crust14=None if not np.isfinite(row["crust14"]) else round(float(row["crust14"]), 4),
                         cs_max=round(float(row["cs_max"]), 3), causal=bool(row["causal"]),
                         pass_mass=bool(row["pass_mass"]), pass_gw=bool(row["pass_gw"]),
                         nicer=nic))
    assert len(scorecard.NICER_CHECK) >= len(keys)
    return rows


def j0740_cdf() -> dict:
    like = masses.MassLikelihood(["J0740_fonseca21"])
    m, cdf = like.grid
    sel = (cdf > 1e-5) & (cdf < 1 - 1e-5)
    i0, i1 = max(np.argmax(sel) - 1, 0), len(cdf) - np.argmax(sel[::-1])
    return dict(m=_r(m[i0:i1 + 1], 4), cdf=_r(cdf[i0:i1 + 1], 5))


def data() -> dict:
    gw = gw170817.GWLikelihood()
    req = superfluid.requirement()
    named = named_data()
    return dict(
        constants=dict(rho_t=float(E.crust_core_rho_cgs()), rho_sat=float(E.RHO_SAT_CGS),
                       rho_nuc_lvk=float(P.RHO_NUC_LVK), mc=round(float(gw.mc), 5), q=Q_GW,
                       lt=list(LT_INTERVAL), r_causal_gm=F.RCAUSAL_GM,
                       lvk_p2nuc=[3.5e34, 1.7e34, 2.7e34],
                       need_plain=round(float(req["need_plain"]), 5),
                       need_entrained=round(float(req["need_entrained"]), 5),
                       g_vela=round(float(req["g_vela"]), 5)),
        j0740=j0740_cdf(), nicer=nicer_data(), named=named, presets=presets(),
        bands=band_data(), scorecard=scorecard_rows())


def build() -> dict:
    d = data()
    tpl = TEMPLATE.read_text()
    page = (tpl.replace("/*__DATA__*/", "const DATA = " + json.dumps(d, separators=(",", ":")) + ";")
               .replace("/*__SOLVER__*/", SOLVER.read_text()))
    assert "/*__DATA__*/" not in page and "/*__SOLVER__*/" not in page
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(page)
    return d


def _node(prog: str) -> dict:
    r = subprocess.run(["node", "-"], input=prog, capture_output=True, text=True, timeout=600,
                       cwd=cfg.PROJECT_DIR)
    if r.returncode != 0:
        raise RuntimeError(r.stderr)
    return json.loads(r.stdout)


def _python_star_at(eos, fam, m):
    from scipy.optimize import brentq
    if not fam.m[0] <= m <= fam.m_max:
        return None
    x = brentq(lambda lx: tov.one_star(eos, np.exp(lx))[0] / E.MSUN_KM - m,
               np.log(fam.hc[0]), np.log(fam.hc_mmax), xtol=1e-13)
    return tov.one_star(eos, np.exp(x))


def verify(n_random: int = 30) -> dict:
    """The JavaScript solver against Python: Read fits, posterior draws and random
    prior draws; and the page's NICER test against the scorecard's."""
    if shutil.which("node") is None:
        return {"skipped": "node not installed"}
    read = E.read2009_table()
    thetas = [[read[k][c] for c in ("logp1", "g1", "g2", "g3")] for k in read]
    rng = np.random.default_rng(cfg.SEED)
    for sc in ("xpsi_now", "im_now"):
        th = P.load(sc)["theta"]
        thetas += th[rng.choice(len(th), 5, replace=False)].tolist()
    lo, hi = np.array([33.6, 1.4, 1.0, 1.0]), np.array([35.4, 5.0, 5.0, 5.0])
    thetas += (lo + (hi - lo) * rng.random((n_random, 4))).tolist()
    thetas.append([34.22291298, 4.00332694, 4.24702017, 2.11451054])  # acausal at a kink
    mc = round(float(gw170817.GWLikelihood().mc), 5)
    prog = SOLVER.read_text() + f"""
const TH = {json.dumps(thetas)};
TOV.settings.rhoT = {float(E.crust_core_rho_cgs())};
const out = TH.map(th => {{
  const f = TOV.family(TOV.makePP(...th));
  const s = TOV.atMass(f, 1.4), lt = TOV.lambdaTilde(f, {mc}, {Q_GW});
  return {{mMax: f.mMax, causal: f.causal, cs2: f.cs2Max, r14: s ? s.r : null,
          lam14: s ? s.lam : null, crust14: s ? s.crust : null, lt: lt.lt}};
}});
console.log(JSON.stringify(out));
"""
    js = _node(prog)
    worst = dict(m_max=0.0, r14=0.0, lam14=0.0, crust14=0.0, lt=0.0, cs2=0.0)
    causal_mismatch = 0
    for th, j in zip(thetas, js):
        eos = E.make_pp(*th)
        fam = tov.family(eos)
        causal_mismatch += int(bool(fam.causal) != bool(j["causal"]))
        worst["m_max"] = max(worst["m_max"], abs(j["mMax"] / fam.m_max - 1))
        worst["cs2"] = max(worst["cs2"], abs(j["cs2"] - tov.cs2_peak(eos, fam.hc_mmax)))
        s = _python_star_at(eos, fam, 1.4)
        if (s is None) != (j["r14"] is None):
            raise AssertionError(f"1.4 Msun star exists in one solver only: {th}")
        if s is not None:
            worst["r14"] = max(worst["r14"], abs(j["r14"] - s[1]))
            worst["lam14"] = max(worst["lam14"], abs(j["lam14"] / s[2] - 1))
            worst["crust14"] = max(worst["crust14"], abs(j["crust14"] - s[7]))
        m1, m2 = gw170817.masses_from_mc_q(mc, Q_GW)
        s1, s2 = _python_star_at(eos, fam, m1), _python_star_at(eos, fam, m2)
        if s1 is not None and s2 is not None and j["lt"] is not None:
            lt = gw170817.lambda_tilde(m1, m2, s1[2], s2[2])
            worst["lt"] = max(worst["lt"], abs(j["lt"] / lt - 1))
    return dict(n_eos=len(thetas), causal_mismatch=causal_mismatch,
                worst_rel_m_max=worst["m_max"], worst_abs_r14_km=worst["r14"],
                worst_rel_lam14=worst["lam14"], worst_abs_crust14=worst["crust14"],
                worst_rel_lt=worst["lt"], worst_abs_cs2=worst["cs2"], **verify_nicer())


def verify_nicer() -> dict:
    """The page tests 'curve crosses the 95.4% region' with the exported contour
    polygons; the scorecard evaluates the KDE itself. Count disagreements."""
    d = json.loads(OUT.read_text().split("const DATA = ", 1)[1].split(";\n", 1)[0])
    curves = F.named_curves()
    sc = {r["label"]: r for r in d["scorecard"]}
    tpl = TEMPLATE.read_text()
    fn = tpl[tpl.index("/*__INREGION__*/"):tpl.index("/*__END_INREGION__*/")]
    tests = [dict(label=lab, m=_r(c["m"], 5), r=_r(c["r"], 5), m_max=float(c["m_max"]))
             for lab, c in curves.items() if lab in sc]
    prog = fn + f"""
const NIC = {json.dumps(d['nicer'])};
const TESTS = {json.dumps(tests)};
console.log(JSON.stringify(TESTS.map(t => NIC.map(n => inRegion(n.c95, t.m, t.r, t.m_max)))));
"""
    js = _node(prog)
    bad = []
    for t, res in zip(tests, js):
        for n, ok in zip(d["nicer"], res):
            if bool(sc[t["label"]]["nicer"][n["key"]]) != bool(ok):
                # how far inside (>1) or outside (<1) the 95.4% level the curve gets
                kde = nicer.posterior(n["key"]).kde
                mg = np.linspace(max(kde.m_axis[0], t["m"][0]), min(kde.m_axis[-1], t["m_max"]), 4000)
                peak = float(np.max(kde.pdf(mg, np.interp(mg, t["m"], t["r"]))) / kde.hpd_levels((0.954,))[0])
                bad.append(f"{t['label']} / {n['key']} (max density / 95.4% level = {peak:.4f})")
    return dict(nicer_checks=len(tests) * len(d["nicer"]), nicer_mismatch=bad)


if __name__ == "__main__":
    d = build()
    print("wrote", OUT, f"({OUT.stat().st_size / 1e3:.0f} kB)")
    if "--no-verify" not in sys.argv:
        print("verify:", json.dumps(verify(), indent=1))
