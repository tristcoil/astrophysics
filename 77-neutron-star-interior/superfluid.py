"""Can the crust's superfluid alone power Vela's glitches?

Vela's glitches give back G = 1.6% of its spin-down (glitches.py). If the
reservoir is the superfluid in the inner crust, the crust must hold at least
I_res/I_c >= G of the moment of inertia, i.e. I_crust/I >= G/(1+G) ~ 1.6%
(Link, Epstein & Lattimer 1999). Bragg scattering off the crust's nuclei
"entrains" the free neutrons, making them effectively ~5 times heavier
(Chamel 2012; Delsate+2016: m*/m ~ 5.1), so the crust then needs ~5 times
more: ~8% (Andersson+2012; Chamel 2013).

For every equation of state drawn from each posterior we know the crust's
share of I as a function of mass (posterior.py). Here we ask, per scenario,

* how likely a 1.4 Msun star's crust is to hold 1.6% and 8%;
* how heavy a star can be and still hold them (the "maximum glitching mass").

Piecewise polytropes have a quirk: when the first core polytrope is soft it
joins the SLy crust below the crust-core density (n = 0.076 fm^-3), so part of
the inner crust follows the polytrope and its pressure at the transition, P_t,
can reach 1.2 MeV/fm^3 -- above the 0.25-0.65 MeV/fm^3 of nuclear models that
Link et al. used. Those crusts are too thick, so we also quote results for
draws with P_t <= 0.65 MeV/fm^3 only.
"""

from __future__ import annotations

import json

import numpy as np

import config as cfg
import eos as E
import glitches as G
import posterior as P

MEV_FM3_CGS = 1.602176634e33  # 1 MeV/fm^3 in dyn/cm^2
PT_MAX_NUCLEAR = 0.65  # MeV/fm^3, the upper end of Link et al.'s range
SCENARIOS = ("gw_lvk", "gw_j0740", "xpsi_2021", "im_2021", "xpsi_now", "im_now",
             "xpsi_now_stammler", "xpsi_now_normpop")
OUT = cfg.DERIVED_DIR / "superfluid.json"


def transition_pressure(theta: np.ndarray) -> np.ndarray:
    """P_t (MeV/fm^3) at the crust-core density for each piecewise-polytrope draw."""
    out = np.empty(len(theta))
    for i, t in enumerate(theta):
        eos = E.make_pp(*t)
        p = E.eos_eval(eos.h_crust, eos.kind, eos.par)[0]
        out[i] = p / E.P_CGS_TO_KM / MEV_FM3_CGS
    return out


def requirement() -> dict:
    v = G.vela()
    need = G.required_crust_fraction(v["g_all"])
    return dict(g_vela=v["g_all"], need_plain=need["no_entrainment"],
                need_entrained=need["entrainment"], mstar=G.ENTRAINMENT_MSTAR)


def analyse(scenario: str, req: dict) -> dict:
    post = P.load(scenario)
    pt = transition_pressure(post["theta"])
    nuclear = pt <= PT_MAX_NUCLEAR
    i14 = int(np.argmin(np.abs(P.M_GRID - 1.4)))
    out = dict(n=int(len(pt)), pt_median=float(np.median(pt)),
               frac_nuclear_crust=float(nuclear.mean()))
    for tag, sel in (("all", np.ones_like(nuclear)), ("nuclear", nuclear)):
        c14 = post["crust14"][sel]
        c14 = c14[np.isfinite(c14)]
        block = dict(n=int(sel.sum()),
                     crust14=P.interval(c14, 0.9),
                     p_plain_14=float(np.mean(c14 >= req["need_plain"])),
                     p_entrained_14=float(np.mean(c14 >= req["need_entrained"])))
        for key, need in (("plain", req["need_plain"]), ("entrained", req["need_entrained"])):
            mg = G.max_glitching_mass(P.M_GRID, post["crust_curve"][sel], need)
            # a star lighter than the lightest tabulated mass (0.5) is still a "pass"
            block[f"m_glitch_{key}"] = P.interval(mg, 0.9)
            block[f"m_glitch_{key}_below_grid"] = float(np.mean(
                post["crust_curve"][sel][:, 0] < need))
        out[tag] = block
    assert abs(P.M_GRID[i14] - 1.4) < 1e-9
    return out


def run() -> dict:
    req = requirement()
    res = dict(requirement=req, pt_max_nuclear=PT_MAX_NUCLEAR,
               scenarios={s: analyse(s, req) for s in SCENARIOS})
    OUT.write_text(json.dumps(res, indent=1))
    return res


def load() -> dict:
    return json.loads(OUT.read_text())


if __name__ == "__main__":
    res = run()
    r = res["requirement"]
    print(f"Vela G = {100*r['g_vela']:.2f}%: crust must hold {100*r['need_plain']:.2f}% of I, "
          f"or {100*r['need_entrained']:.1f}% with entrainment (m*/m = {r['mstar']})")
    for s, d in res["scenarios"].items():
        a, n = d["all"], d["nuclear"]
        print(f"{s:18s} P_t median {d['pt_median']:.3f}, nuclear crusts {100*d['frac_nuclear_crust']:.0f}% | "
              f"crust14 {100*a['crust14']['median']:.2f}% (nuclear {100*n['crust14']['median']:.2f}%) | "
              f"P(>=plain) {a['p_plain_14']:.3f}/{n['p_plain_14']:.3f} | "
              f"P(>=entr) {a['p_entrained_14']:.3f}/{n['p_entrained_14']:.3f} | "
              f"M_glitch plain {n['m_glitch_plain']['median']:.2f}, entr {n['m_glitch_entrained']['median']:.2f} "
              f"(+{n['m_glitch_entrained']['plus']:.2f} -{n['m_glitch_entrained']['minus']:.2f}); "
              f"below grid {n['m_glitch_entrained_below_grid']:.2f}")
