"""How heavy must the black hole be to hold the fast stars?

A star at distance r from a point mass M moves slower than the local escape
speed only if v^2 < 2GM/r. We see only the sky components, v_2D <= v and
r_perp <= r, which still gives a hard lower bound on M for any trial position
of the black hole:

    bound to the black hole alone     M > v_2D^2 r_perp / 2G            (HB26, eq. 13)
    bound to the cluster (H24)        M > (v_2D^2 - v_esc,cl^2) r_perp / 2G

The second form (the Nature Author Correction's equation) lets the cluster's
own potential, with escape speed v_esc,cl = 62 km/s, do part of the work. Every
star gives a cone M_i(x, y); the black hole must sit where the highest cone is
lowest. That minimax point is the minimum-mass location.
"""

from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.optimize import minimize

import catalog
import config as cfg
import literature as lit

G = cfg.G_PC


def star_inputs(cat=None, names=cfg.H24_ROBUST, source: str = "catalog") -> dict:
    """Sky offsets (arcsec, +east/+north) and v_2D (km/s, at 5.43 kpc) of the stars."""
    out = {}
    for k in names:
        s = lit.H24_TABLE[k]
        if source == "catalog":
            i = s["id"]
            xi, eta = float(cat["xi"][i]), float(cat["eta"][i])
            mu = math.hypot(float(cat["pmra"][i]), float(cat["pmdec"][i]))
        else:   # Extended Data Table 1 as printed
            xi, eta = catalog.tangent_offsets(s["ra"], s["dec"], cfg.RA0, cfg.DEC0)
            mu = s["pmtot"]
        out[k] = dict(xi=float(xi), eta=float(eta), mu=mu)
    return out


def cones(stars: dict, X, Y, *, vesc=cfg.VESC_CLUSTER, dist_kpc=cfg.DIST_KPC):
    """Per-star minimum masses on a grid of trial positions (X, Y in arcsec)."""
    pc = dist_kpc * 1e3 / 206264.80624709636
    out = {}
    for k, s in stars.items():
        v = cfg.KMS_PER_MASYR_KPC * s["mu"] * dist_kpc
        r = np.hypot(X - s["xi"], Y - s["eta"]) * pc
        out[k] = np.maximum(v * v - vesc * vesc, 0.0) * r / (2 * G)
    return out


def minimum(stars: dict, *, vesc=cfg.VESC_CLUSTER, dist_kpc=cfg.DIST_KPC, start=None) -> dict:
    """The minimax position and mass, found on a grid and polished with Nelder-Mead."""
    xs = np.array([s["xi"] for s in stars.values()])
    ys = np.array([s["eta"] for s in stars.values()])
    lo_x, hi_x = xs.min() - 1, xs.max() + 1
    lo_y, hi_y = ys.min() - 1, ys.max() + 1
    gx = np.linspace(lo_x, hi_x, 401)
    gy = np.linspace(lo_y, hi_y, 401)
    X, Y = np.meshgrid(gx, gy)
    M = np.max(np.stack(list(cones(stars, X, Y, vesc=vesc, dist_kpc=dist_kpc).values())), 0)
    j = np.unravel_index(np.argmin(M), M.shape)
    x0 = (X[j], Y[j]) if start is None else start

    def f(p):
        c = cones(stars, np.array(p[0]), np.array(p[1]), vesc=vesc, dist_kpc=dist_kpc)
        return max(float(v) for v in c.values())

    res = minimize(f, x0, method="Nelder-Mead",
                   options=dict(xatol=1e-6, fatol=1e-6, maxiter=20000))
    c = cones(stars, np.array(res.x[0]), np.array(res.x[1]), vesc=vesc, dist_kpc=dist_kpc)
    active = sorted(c, key=lambda k: -float(c[k]))
    return dict(mass=float(res.fun), xi=float(res.x[0]), eta=float(res.x[1]),
                offset=float(math.hypot(*res.x)),
                per_star={k: float(v) for k, v in c.items()}, binding=active[:3])


def at(stars: dict, xi: float, eta: float, **kw) -> dict:
    c = cones(stars, np.array(xi), np.array(eta), **kw)
    k = max(c, key=lambda k: float(c[k]))
    return dict(mass=float(c[k]), star=k, per_star={k: float(v) for k, v in c.items()})


def offset_to_radec(xi: float, eta: float) -> tuple[float, float]:
    """Inverse gnomonic projection about the AvdM10 centre."""
    x, y = np.radians(xi / 3600), np.radians(eta / 3600)
    a0, d0 = np.radians(cfg.RA0), np.radians(cfg.DEC0)
    rho = math.hypot(x, y)
    c = math.atan(rho)
    if rho == 0:
        return cfg.RA0, cfg.DEC0
    dec = math.asin(math.cos(c) * math.sin(d0) + y * math.sin(c) * math.cos(d0) / rho)
    ra = a0 + math.atan2(x * math.sin(c), rho * math.cos(d0) * math.cos(c)
                         - y * math.sin(d0) * math.sin(c))
    return math.degrees(ra), math.degrees(dec)


def run(cat=None, verbose=True) -> dict:
    cat = catalog.load() if cat is None else cat
    st = star_inputs(cat)
    out = {}

    # 1. the H24 condition and the bound-to-IMBH floor, minimised over position ------
    h24 = minimum(st)
    floor = minimum(st, vesc=0.0)
    ra, dec = offset_to_radec(h24["xi"], h24["eta"])
    h24.update(ra=ra, dec=dec)
    ra_f, dec_f = offset_to_radec(floor["xi"], floor["eta"])
    floor.update(ra=ra_f, dec=dec_f)
    out["h24_condition"] = h24
    out["floor_condition"] = floor
    # the published location (corrected and original coordinates)
    for key in ("h24_minmass", "h24_minmass_arxiv"):
        xi, eta = catalog.centre_offset(key)
        out[key] = dict(xi=xi, eta=eta, offset=math.hypot(xi, eta),
                        mass_h24=at(st, xi, eta)["mass"],
                        distance_from_ours=math.hypot(xi - h24["xi"], eta - h24["eta"]))
    # same, from the table's own numbers rather than the catalogue
    out["h24_condition_table_inputs"] = minimum(star_inputs(cat, source="table"))

    # 2. drop stars --------------------------------------------------------------------
    drops = {}
    for n in (1, 2):
        for gone in itertools.combinations(cfg.H24_ROBUST, n):
            sub = {k: v for k, v in st.items() if k not in gone}
            drops["-" + "".join(gone)] = minimum(sub)["mass"]
    best_pair = min((k for k in drops if len(k) == 3), key=lambda k: drops[k])
    out["drop"] = drops
    out["drop_two_most_constraining"] = dict(pair=best_pair[1:], mass=drops[best_pair])
    # adding B and G
    out["with_BG"] = minimum(star_inputs(cat, names="ABCDEFG"))["mass"]

    # 3. the literature centres ---------------------------------------------------------------
    cen = {}
    for c in cfg.CENTRES:
        xi, eta = catalog.centre_offset(c["key"])
        a = at(st, xi, eta)
        b = at(st, xi, eta, vesc=0.0)
        cen[c["key"]] = dict(label=c["label"], xi=xi, eta=eta, offset=math.hypot(xi, eta),
                             mass_h24=a["mass"], star_h24=a["star"],
                             mass_floor=b["mass"], star_floor=b["star"],
                             floor_per_star=b["per_star"])
    out["centres"] = cen

    # 4. how the answer moves with the cluster escape speed and the distance -----------------
    out["vs_vesc"] = [dict(vesc=v, mass=minimum(st, vesc=v)["mass"])
                      for v in (0, 10, 20, 30, 40, 50, 55.4, 60, 62, 64.8, 68, 72, 76, 80, 84, 88, 90, 92, 93,
                                94, 94.5, 95, 105, 110)]
    out["vesc_no_imbh"] = max(cfg.KMS_PER_MASYR_KPC * s["mu"] * cfg.DIST_KPC for s in st.values())
    out["vs_distance"] = [dict(dist=d, mass_h24=minimum(st, dist_kpc=d)["mass"],
                               mass_floor=minimum(st, vesc=0.0, dist_kpc=d)["mass"])
                          for d in (4.8, 5.2, 5.43, 5.494)]

    if verbose:
        print(f"H24 condition: M_min = {h24['mass']:.0f} Msun at ({h24['xi']:+.3f}, "
              f"{h24['eta']:+.3f})\" = {h24['offset']:.3f}\" from AvdM10 "
              f"(RA {ra:.7f}, Dec {dec:.7f}); binding stars {h24['binding']}")
        print(f"   H24: ~{lit.H24['mmin_5stars']:.0f} Msun, {lit.H24['mmin_offset_arcsec']}\" away")
        for key in ("h24_minmass", "h24_minmass_arxiv"):
            o = out[key]
            print(f"   published location {key}: {o['offset']:.3f}\" from AvdM10, "
                  f"{o['distance_from_ours']:.3f}\" from ours; M there {o['mass_h24']:.0f}")
        print(f"   from the table's printed numbers: "
              f"{out['h24_condition_table_inputs']['mass']:.0f} Msun")
        print(f"bound-to-IMBH floor: M_min = {floor['mass']:.0f} Msun at "
              f"({floor['xi']:+.3f}, {floor['eta']:+.3f})\"; binding {floor['binding']}")
        print(f"drop the two most constraining ({best_pair[1:]}): {drops[best_pair]:.0f} "
              f"(H24 ~{lit.H24['mmin_drop2']:.0f}); single drops "
              + ", ".join(f"{k} {v:.0f}" for k, v in drops.items() if len(k) == 2))
        print(f"with B and G: {out['with_BG']:.0f}")
        for k, c in cen.items():
            print(f"   centre {c['label']:32s} {c['offset']:6.2f}\": H24 cond {c['mass_h24']:9.0f} "
                  f"({c['star_h24']}), floor {c['mass_floor']:9.0f} ({c['star_floor']})")
        print("HB26 check at their centre: floor A %.0f F %.0f (HB26 2.3e4, 3.0e4); H24 cond %.0f (1.6e4)"
              % (cen['hb26']['floor_per_star']['A'], cen['hb26']['floor_per_star']['F'],
                 cen['hb26']['mass_h24']))
        print("   at the H24 MCMC centre: H24 cond %.0f, floor %.0f (HB26 2.8e4, 4.0e4)"
              % (cen['h24_mcmc']['mass_h24'], cen['h24_mcmc']['mass_floor']))
        print("vs v_esc,cl: " + ", ".join(f"{x['vesc']}: {x['mass']:.0f}" for x in out["vs_vesc"]))
        print("vs distance: " + ", ".join(f"{x['dist']}: {x['mass_h24']:.0f}/{x['mass_floor']:.0f}"
                                          for x in out["vs_distance"]))
    return out


if __name__ == "__main__":
    run()
