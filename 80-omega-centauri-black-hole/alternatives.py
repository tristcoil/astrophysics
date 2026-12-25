"""Could something other than one black hole explain the fast stars?

H24 (Methods, "Discussion of other scenarios") rule out four alternatives; this
module redoes each with numbers, and adds the one that needs the most care:

1. **A close companion.** A fast star could be orbiting a stellar-mass black
   hole. Its motion is linear over the ~20-year HST baseline, so the orbit's
   period must be longer than that, and the accelerations H24 measured are
   small. Both need a companion of >~1000 Msun: itself an intermediate-mass
   black hole.
2. **Ejection.** The stars could be unbound, flung out of the centre. Keeping
   five within 3" needs 0.004 ejections a year, which would put ~117 more fast
   stars at 20-90" than the ~60 foreground stars seen there. Here we also let
   them slow down in the cluster potential on the way out, and check whether
   their motions point away from the centre as ejected stars' would.
3. **A deeper cluster potential.** Without any central mass, the cluster's own
   escape speed would have to exceed 113 km/s (star A). The Jeans models of
   jeans.py say what the escape speed actually is.
4. **A dark cluster of stellar remnants** (Zocchi et al. 2019; BH25). A Plummer
   sphere of mass M and scale a deepens the potential by G M / sqrt(r^2 + a^2),
   so binding the stars needs

       M > (v_2D^2 - v_esc,cl^2) sqrt(r_perp^2 + a^2) / 2G,

   minimised over where the cluster sits, as for the point mass (minmass.py).
   The needed mass rises steeply with a; the Jeans models limit how much
   mass can hide at each a. A cluster small enough to work must also survive:
   its two-body relaxation time t_rh would be tiny, and such a cluster
   evaporates in ~136 t_rh (Binney & Tremaine 2008, sec. 7.5.2: the fraction
   of a Maxwellian above twice the RMS speed is 0.0074) or core-collapses
   in ~15 t_rh -- the argument Maoz (1998) used against dark clusters in
   galactic nuclei.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.optimize import minimize
from scipy.special import erfc

import config as cfg
import literature as lit
import minmass

G = cfg.G_PC
K = cfg.KMS_PER_MASYR_KPC
T_UNIT_YR = cfg.PC_KM / cfg.YR_S                 # 1 pc / (km/s) in years
PC_PER_ARCSEC = cfg.DIST_KPC * 1e3 / 206264.80624709636
AGE_YR = 12e9
BASELINE_YR = 20.0                               # H24: linear motion over ~20 years


# --- 1. a close companion --------------------------------------------------------------------

def companion(stars: dict) -> dict:
    """Minimum companion mass for each star on a circular orbit of speed >= v_2D.

    * period longer than the baseline: M = v^3 P / (2 pi G) for P = 20 yr
    * the acceleration limit: a = v^2/r <= a_max gives M = v^4 / (G a_max), for
      a face-on orbit; a_max is the measured |a| plus 3 sigma (H24 Ext. Data
      Table 1b, mas/yr^2 converted with 4.74 d)
    """
    out = {}
    for k in stars:
        s = lit.H24_TABLE[k]
        v = s["v2d"]
        p_t = BASELINE_YR / T_UNIT_YR                       # years -> pc/(km/s)
        m_period = v ** 3 * p_t / (2 * math.pi * G)
        a_obs = math.hypot(s["acc_ra"], s["acc_dec"])
        a_sig = math.sqrt((s["acc_ra_err"] ** 2 + s["acc_dec_err"] ** 2) / 2)
        a_max = (a_obs + 3 * a_sig) * K * cfg.DIST_KPC       # km/s per yr
        a_max_unit = a_max * T_UNIT_YR                       # (km/s) per pc/(km/s) = (km/s)^2/pc
        m_acc = v ** 4 / (G * a_max_unit)
        # the period at the H24 limit of 100 Msun
        p100 = 2 * math.pi * G * 100 / v ** 3 * T_UNIT_YR
        out[k] = dict(v2d=v, m_period_20yr=m_period, a_max_masyr2=a_obs + 3 * a_sig,
                      m_acceleration=m_acc, period_100msun_yr=p100)
    return out


# --- 2. ejection -------------------------------------------------------------------------------

def ejection(stars: dict, potential=None, r_in=3.0, ring=(20.0, 90.0), n_inner=5,
             vesc=cfg.VESC_CLUSTER) -> dict:
    """H24's rate argument, plus slowing down and the direction of motion.

    ``potential(r_pc)`` (km/s)^2, optional: a cluster potential (no black hole)
    used to follow each star outward in the plane of the sky.
    """
    mu_cut = vesc / (K * cfg.DIST_KPC)                      # mas/yr
    t_cross = r_in / (mu_cut * 1e-3)                        # yr to cross 3" at the cut
    rate = n_inner / t_cross
    n_ring = rate * (ring[1] - ring[0]) / (mu_cut * 1e-3)
    depletion_yr = 1e7 / rate
    out = dict(mu_cut=mu_cut, crossing_yr=t_cross, rate_per_yr=rate, n_ring_expected=n_ring,
               depletion_gyr=depletion_yr / 1e9,
               h24=dict(rate=lit.H24["ejection_rate_per_yr"], n_ring=lit.H24["n_ejected_expected_20_90"]))
    # each star's speed when it reaches the ring, moving outward in the sky plane
    if potential is not None:
        slow = {}
        for k, s in stars.items():
            v0 = K * s["mu"] * cfg.DIST_KPC
            r0 = math.hypot(s["xi"], s["eta"]) * PC_PER_ARCSEC
            row = {}
            for R in (ring[0], 0.5 * sum(ring), ring[1]):
                dphi = potential(R * PC_PER_ARCSEC) - potential(r0)
                v2 = v0 * v0 - 2 * dphi
                row[f"{R:g}"] = math.sqrt(v2) if v2 > 0 else 0.0
            slow[k] = dict(v0=v0, **row)
        out["speed_at_ring"] = slow
        out["n_still_fast_at_outer_edge"] = int(sum(r[f"{ring[1]:g}"] > vesc for r in slow.values()))
    return out


def directions(cat, stars: dict, centres=("avdm10", "h24_minmass", "hb26")) -> dict:
    """Angle between each star's motion and its position vector from a centre.

    Stars ejected from the centre move straight outward (angle ~ 0); bound
    orbits point anywhere. For random directions, P(all n within theta) =
    (theta/180)^n.
    """
    import catalog

    out = {}
    for c in centres:
        xi0, eta0 = catalog.centre_offset(c)
        ang = {}
        for k, s in stars.items():
            i = lit.H24_TABLE[k]["id"]
            pa, pd = float(cat["pmra"][i]), float(cat["pmdec"][i])
            dx, dy = s["xi"] - xi0, s["eta"] - eta0
            cosang = (pa * dx + pd * dy) / (math.hypot(pa, pd) * math.hypot(dx, dy))
            ang[k] = math.degrees(math.acos(max(-1.0, min(1.0, cosang))))
        th = max(ang.values())
        out[c] = dict(angles=ang, max_angle=th, p_all_within=(th / 180.0) ** len(ang),
                      n_outward=int(sum(a < 90 for a in ang.values())))
    return out


# --- 4. a dark cluster --------------------------------------------------------------------------

def _required(stars, x, y, a_pc, vesc, dist_kpc=cfg.DIST_KPC):
    pc = dist_kpc * 1e3 / 206264.80624709636
    m = []
    for s in stars.values():
        v = K * s["mu"] * dist_kpc
        r = math.hypot(x - s["xi"], y - s["eta"]) * pc
        m.append(max(v * v - vesc * vesc, 0.0) * math.sqrt(r * r + a_pc * a_pc) / (2 * G))
    return max(m)


def required_mass(stars: dict, a_pc: float, vesc=cfg.VESC_CLUSTER) -> dict:
    """Least Plummer mass of scale a_pc that binds every star, over its position."""
    xs = [s["xi"] for s in stars.values()]
    ys = [s["eta"] for s in stars.values()]
    gx = np.linspace(min(xs) - 1, max(xs) + 1, 81)
    gy = np.linspace(min(ys) - 1, max(ys) + 1, 81)
    best = min(((_required(stars, x, y, a_pc, vesc), x, y) for x in gx for y in gy))
    res = minimize(lambda p: _required(stars, p[0], p[1], a_pc, vesc), best[1:],
                   method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-3, maxiter=4000))
    return dict(a_pc=a_pc, mass=float(res.fun), xi=float(res.x[0]), eta=float(res.x[1]))


def maxwell_tail(x=2.0 * math.sqrt(3.0)):
    """Fraction of a Maxwellian (1D dispersion 1) faster than x: 0.0074 at twice the RMS speed."""
    return float(erfc(x / math.sqrt(2)) + math.sqrt(2 / math.pi) * x * math.exp(-x * x / 2))


def relaxation_time(m_total, m_each, r_half_pc, gamma=0.11):
    """Spitzer's half-mass relaxation time (yr) of N = m_total/m_each equal masses.

    gamma = 0.11 in the Coulomb logarithm suits equal masses (Giersz & Heggie 1994).
    """
    n = m_total / m_each
    t = 0.138 * math.sqrt(n) * r_half_pc ** 1.5 / (math.sqrt(m_each * G) * math.log(gamma * n))
    return t * T_UNIT_YR


PLUMMER_RH = 1.0 / math.sqrt(2 ** (2 / 3) - 1)       # half-mass radius / a = 1.305
A_GRID_PC = np.geomspace(1e-3, 3.0, 40)
REMNANTS = {"white dwarfs (0.6 Msun)": 0.6, "neutron stars (1.4)": 1.4,
            "black holes (10)": 10.0, "black holes (20)": 20.0}


def _largest_scale(a, need, allow):
    """Largest Plummer scale where the needed mass is within the allowed one.

    Interpolates log(need/allow) in log a between grid scales; a = 0 (a point)
    counts as the first point. None if not even a point mass is allowed.
    """
    allow = [np.inf if x is None else x for x in allow]
    ok = [n <= m for n, m in zip(need, allow)]
    if not ok[0]:
        return None
    for i in range(1, len(a)):
        if not ok[i]:
            if a[i - 1] == 0:
                return float(a[i])            # somewhere below the first finite scale
            x0, x1 = math.log(a[i - 1]), math.log(a[i])
            y0 = math.log(need[i - 1] / allow[i - 1])
            y1 = math.log(need[i] / allow[i])
            return float(math.exp(x0 + (0 - y0) * (x1 - x0) / (y1 - y0)))
    return float(a[-1])


def dark_cluster(stars: dict, jeans: dict | None = None) -> dict:
    """The binding curve M_req(a), the Jeans-allowed M(a), and lifetimes."""
    rows = []
    for a in A_GRID_PC:
        h = required_mass(stars, a)
        f = required_mass(stars, a, vesc=0.0)
        rows.append(dict(a_pc=float(a), m_h24=h["mass"], m_floor=f["mass"]))
    out = dict(curve=rows)
    tail = maxwell_tail()
    out["maxwell_tail"] = tail
    out["evap_factor"] = 1 / tail
    if jeans is not None:
        # how much compact mass the dispersion profile allows at each scale, on top
        # of the extended dark cluster it needs anyway (jeans.compact_plane)
        cp = jeans["compact_plane"]
        a_c = [float(a) for a in cp["a_pc"]]
        allowed = {lab: [cp["limits"][f"{a:g}"][lab] for a in a_c] for lab in ("1sigma", "2sigma", "3sigma")}
        need = [required_mass(stars, max(a, 1e-7))["mass"] for a in a_c]
        need_f = [required_mass(stars, max(a, 1e-7), vesc=0.0)["mass"] for a in a_c]
        out["jeans_allowed"] = dict(a_pc=a_c, needed_h24=need, needed_floor=need_f, **allowed)
        for lab in ("2sigma", "3sigma"):
            out[f"a_max_pc_{lab}"] = _largest_scale(a_c, need, allowed[lab])
            out[f"a_max_pc_{lab}_floor"] = _largest_scale(a_c, need_f, allowed[lab])
        # the most favourable dark cluster: the largest one allowed, holding just the needed mass
        a_max = out["a_max_pc_3sigma"]
        if a_max:
            m_need = required_mass(stars, a_max)["mass"]
            best = {}
            for lab, m in REMNANTS.items():
                trh = relaxation_time(m_need, m, PLUMMER_RH * a_max)
                best[lab] = dict(n=m_need / m, t_rh_yr=trh, t_cc_yr=15 * trh, t_evap_yr=trh / tail)
            out["at_a_max"] = dict(a_pc=a_max, a_au=a_max * 206264.80624709636, mass=m_need,
                                   density_msun_pc3=m_need / 2 / (4 / 3 * math.pi * (PLUMMER_RH * a_max) ** 3),
                                   lifetimes=best)
    # lifetimes of the clusters that would bind the stars
    life = {}
    for lab, m in REMNANTS.items():
        rr = []
        for r in rows:
            if r["m_h24"] / m < 3:
                rr.append(None)
                continue
            trh = relaxation_time(r["m_h24"], m, PLUMMER_RH * r["a_pc"])
            rr.append(dict(t_rh_yr=trh, t_cc_yr=15 * trh, t_evap_yr=trh / tail))
        life[lab] = rr
    out["lifetimes"] = life
    return out


def run(cat=None, jeans: dict | None = None, verbose=True) -> dict:
    import catalog

    cat = catalog.load() if cat is None else cat
    stars = minmass.star_inputs(cat)
    out = dict(companion=companion(stars))
    potential = None
    vesc_models = None
    if jeans is not None:
        import jeans as J
        fam = jeans["families"]["constant beta"]["no_bh"]
        pc = fam["d"] * 1e3 / 206264.80624709636
        rpc = J.R_GRID * pc
        M = fam["m_star"] * J.light_fraction()
        f = G * M / rpc
        phi = -J._cumulative_from_outside(f) - G * M[-1] / rpc[-1]
        potential = lambda r: float(np.interp(math.log(r), np.log(rpc), phi))
        vesc_models = {k: dict(inf=v["vesc0_inf"], rt=v["vesc0_rt"])
                       for k, v in jeans["families"].items()}
    out["ejection"] = ejection(stars, potential)
    out["directions"] = directions(cat, stars)
    out["vesc_needed_no_mass"] = max(K * s["mu"] * cfg.DIST_KPC for s in stars.values())
    out["vesc_models"] = vesc_models
    out["dark_cluster"] = dark_cluster(stars, jeans)

    if verbose:
        print("1. companion: minimum mass for P > 20 yr / for the acceleration limit")
        for k, c in out["companion"].items():
            print(f"   {k}: v {c['v2d']:.1f} km/s -> {c['m_period_20yr']:.0f} / {c['m_acceleration']:.0f} Msun "
                  f"(|a| < {c['a_max_masyr2']:.4f} mas/yr^2); P at 100 Msun {c['period_100msun_yr']:.1f} yr")
        e = out["ejection"]
        print(f"2. ejection: crossing {e['crossing_yr']:.0f} yr, rate {e['rate_per_yr']:.4f}/yr (H24 0.004), "
              f"{e['n_ring_expected']:.0f} expected at 20-90\" (H24 117), depletes 1e7 stars in "
              f"{e['depletion_gyr']:.1f} Gyr")
        if "speed_at_ring" in e:
            print("   speeds on reaching 20/55/90\": " + "; ".join(
                f"{k} {r['v0']:.0f}->{r['20']:.0f}/{r['55']:.0f}/{r['90']:.0f}" for k, r in e["speed_at_ring"].items()))
        for c, d in out["directions"].items():
            print(f"   directions from {c}: " + ", ".join(f"{k} {v:.0f} deg" for k, v in d["angles"].items())
                  + f"; {d['n_outward']} of 5 outward")
        print(f"3. escape speed needed with no central mass: {out['vesc_needed_no_mass']:.1f} km/s")
        if vesc_models:
            print("   Jeans models: " + "; ".join(f"{k}: {v['inf']:.1f} ({v['rt']:.1f} to r_t)"
                                                 for k, v in vesc_models.items()))
        dc = out["dark_cluster"]
        print(f"4. dark cluster: 1/tail = {dc['evap_factor']:.0f} (B&T 136)")
        for r in dc["curve"][::6]:
            print(f"   a {r['a_pc']:.4f} pc: needs {r['m_h24']:.3g} Msun (floor {r['m_floor']:.3g})")
        if jeans is not None:
            ja = dc["jeans_allowed"]
            for i, a in enumerate(ja["a_pc"]):
                print(f"   a {a:.4f} pc: needs {ja['needed_h24'][i]:.3g} (floor {ja['needed_floor'][i]:.3g}); "
                      f"Jeans allows < {ja['3sigma'][i]} (3 sigma), < {ja['2sigma'][i]} (2 sigma)")
            if dc.get("at_a_max"):
                am = dc["at_a_max"]
                print(f"   at that scale ({am['a_au']:.0f} AU) it holds {am['mass']:.3g} Msun, half-mass density "
                      f"{am['density_msun_pc3']:.2g} Msun/pc^3; " + "; ".join(
                          f"{k}: t_rh {v['t_rh_yr']:.2g} yr, evaporates in {v['t_evap_yr']:.2g} yr"
                          for k, v in am["lifetimes"].items()))
            print(f"   largest dark cluster that binds the stars and fits the profile: "
                  f"{dc['a_max_pc_3sigma']} pc (3 sigma), {dc['a_max_pc_2sigma']} pc (2 sigma); "
                  f"bound to it alone: {dc['a_max_pc_3sigma_floor']} / {dc['a_max_pc_2sigma_floor']} pc")
    return out


if __name__ == "__main__":
    import json

    path = cfg.CACHE_DIR / "jeans.json"
    jeans = json.loads(path.read_text()) if path.exists() else None
    run(jeans=jeans)
