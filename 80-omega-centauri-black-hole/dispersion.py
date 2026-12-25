"""Velocity-dispersion profiles from the whole catalogue, and the kinematic distance.

The dispersion profile is what Jeans models fit: an intermediate-mass black
hole should make the stars near the centre move faster. We measure it from
the oMEGACat VI selections (the team's own high-quality, member-star flags):

* proper motions (``pmra_c``/``pmdec_c``, the locally corrected ones that VI
  used) in VI's logarithmic radial bins about the AvdM10 centre: the
  dispersion of both components together (sigma_PM,c) and of the radial and
  tangential components;
* MUSE line-of-sight velocities in VI's LOS bins, with a rotation term
  v_sys + v_rot sin(theta - theta_0) as in Kamann et al. (2018);
* the kinematic distance: the ratio of the LOS dispersion (km/s) to the PM
  dispersion (mas/yr) of the same stars, d = sigma_LOS / (4.74 sigma_PM).

Every fit maximises the likelihood of Pryor & Meylan (1993): each star's
velocity is Gaussian with the intrinsic dispersion and its own error added in
quadrature. Uncertainties are the 16th-84th percentiles of the (flat-prior)
likelihood in sigma, with the means profiled out.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.optimize import minimize

import catalog
import config as cfg

K = cfg.KMS_PER_MASYR_KPC


def _sigma_posterior(vals, errs, sig_grid):
    """Flat-prior posterior of sigma for one or more groups of velocities.

    ``vals``/``errs`` are lists of arrays (one per group, each with its own free
    mean); all groups share sigma. The means are profiled at each sigma.
    """
    ll = np.zeros(sig_grid.size)
    for v, e in zip(vals, errs):
        s2 = sig_grid[:, None] ** 2 + e[None, :] ** 2
        w = 1 / s2
        mean = np.sum(w * v[None, :], axis=1) / np.sum(w, axis=1)
        ll += -0.5 * np.sum((v[None, :] - mean[:, None]) ** 2 * w + np.log(s2), axis=1)
    p = np.exp(ll - ll.max())
    c = np.cumsum(p)
    c /= c[-1]
    q = lambda f: float(np.interp(f, c, sig_grid))
    return q(0.5), q(0.16), q(0.84)


def pm_profile(cat, edges, sel, *, corrected=True, centre=(0.0, 0.0)) -> dict:
    xi = cat["xi"] - centre[0]
    eta = cat["eta"] - centre[1]
    r = np.hypot(xi, eta)
    if corrected:
        pa, pd = np.asarray(cat["pmra_c"]), np.asarray(cat["pmdec_c"])
        ea, ed = np.asarray(cat["pmra_c_err"]), np.asarray(cat["pmdec_c_err"])
    else:
        pa, pd = np.asarray(cat["pmra"]), np.asarray(cat["pmdec"])
        ea, ed = np.asarray(cat["pmra_err"]), np.asarray(cat["pmdec_err"])
    out = {k: [] for k in ("r_lo", "r_hi", "r_med", "n", "sig_c", "sig_rad", "sig_tan",
                           "mean_rad", "mean_tan")}
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = sel & (r >= lo) & (r < hi)
        if m.sum() < 10:
            continue
        x, y, rr = xi[m], eta[m], r[m]
        ux, uy = x / rr, y / rr
        mur = pa[m] * ux + pd[m] * uy                 # outward
        mut = -pa[m] * uy + pd[m] * ux                # counter-clockwise on the sky
        er = np.sqrt((ea[m] * ux) ** 2 + (ed[m] * uy) ** 2)
        et = np.sqrt((ea[m] * uy) ** 2 + (ed[m] * ux) ** 2)
        smax = 3 * max(np.std(mur), np.std(mut)) + 0.1
        grid = np.linspace(0.2 * smax / 3, smax, 1500)
        out["r_lo"].append(float(lo))
        out["r_hi"].append(float(hi))
        out["r_med"].append(float(np.median(rr)))
        out["n"].append(int(m.sum()))
        out["sig_c"].append(_sigma_posterior([mur, mut], [er, et], grid))
        for key, v, e in (("rad", mur, er), ("tan", mut, et)):
            s = _sigma_posterior([v], [e], grid)
            out[f"sig_{key}"].append(s)
            # the mean motion (rotation on the sky for the tangential component),
            # weighted as in the likelihood at the median sigma
            w = 1 / (s[0] ** 2 + e ** 2)
            out[f"mean_{key}"].append((float(np.sum(w * v) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))))
    return out


def los_fit(v, e, theta):
    """MLE of (v0, v_rot, theta_0, sigma) with the Pryor-Meylan likelihood."""
    def nll(p):
        v0, a, t0, ls = p
        s2 = math.exp(2 * ls) + e * e
        mu = v0 + a * np.sin(theta - t0)
        return 0.5 * np.sum((v - mu) ** 2 / s2 + np.log(s2))
    best = None
    for t0 in np.linspace(-np.pi, np.pi, 6, endpoint=False):
        r = minimize(nll, [np.median(v), 3.0, t0, math.log(np.std(v))], method="Nelder-Mead",
                     options=dict(xatol=1e-6, fatol=1e-8, maxiter=4000))
        if best is None or r.fun < best.fun:
            best = r
    return best.x, nll


def _los_mcmc(v, e, theta, p0, seed):
    """Posterior medians/percentiles of sigma with emcee and flat priors (as oMEGACat VI)."""
    import emcee

    def lnp(p):
        v0, a, t0, s = p
        if s <= 0 or s > 100 or a < 0 or a > 50 or not (-math.pi < t0 <= math.pi):
            return -np.inf
        s2 = s * s + e * e
        mu = v0 + a * np.sin(theta - t0)
        return -0.5 * np.sum((v - mu) ** 2 / s2 + np.log(s2))
    nw, nd = 16, 4
    rs = np.random.RandomState(seed)
    start = np.array([p0[0], abs(p0[1]), (p0[2] + math.pi) % (2 * math.pi) - math.pi, math.exp(p0[3])])
    if p0[1] < 0:      # a sin(x - t0) with a < 0 is |a| sin(x - t0 - pi)
        start[2] = (start[2] + 2 * math.pi) % (2 * math.pi) - math.pi
    walkers = start + 1e-3 * rs.randn(nw, nd) * np.array([1, 1, 0.1, 1])
    walkers[:, 1] = np.abs(walkers[:, 1])
    walkers[:, 2] = (walkers[:, 2] + math.pi) % (2 * math.pi) - math.pi
    sampler = emcee.EnsembleSampler(nw, nd, lnp)
    sampler.random_state = rs.get_state()     # emcee copies the global RNG otherwise
    sampler.run_mcmc(walkers, 2500, progress=False)
    ch = sampler.get_chain(discard=800, flat=True)
    q = np.percentile(ch[:, 3], [50, 16, 84])
    return (float(q[0]), float(q[1]), float(q[2])), float(np.median(ch[:, 1]))


def los_profile(cat, edges, sel, centre=(0.0, 0.0)) -> dict:
    xi = cat["xi"] - centre[0]
    eta = cat["eta"] - centre[1]
    r = np.hypot(xi, eta)
    theta = np.arctan2(eta, xi)
    v_all = np.asarray(cat["vlos"])
    e_all = np.asarray(cat["vlos_err"])
    out = {k: [] for k in ("r_lo", "r_hi", "r_med", "n", "sig", "vrot", "rms")}
    for b, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        m = sel & (r >= lo) & (r < hi) & np.isfinite(v_all)
        if m.sum() < 10:
            continue
        v, e, th = v_all[m], e_all[m], theta[m]
        p, _ = los_fit(v, e, th)
        sig, vrot = _los_mcmc(v, e, th, p, cfg.SEED + b)
        out["r_lo"].append(float(lo))
        out["r_hi"].append(float(hi))
        out["r_med"].append(float(np.median(r[m])))
        out["n"].append(int(m.sum()))
        out["sig"].append(sig)
        out["vrot"].append(vrot)
        # the second moment about the bin mean, rotation included: what a
        # non-rotating Jeans model predicts, without the upward bias of a
        # fitted rotation amplitude in sparse bins
        grid = np.linspace(0.3 * np.std(v), 2.5 * np.std(v) + 1.0, 1500)
        out["rms"].append(_sigma_posterior([v], [e], grid))
    return out


def kinematic_distance(cat, edges, sel3d, r_max=100.0) -> dict:
    """d from sigma_LOS / sigma_PM of the same stars in each LOS bin (oMEGACat VI method)."""
    pm = pm_profile(cat, edges, sel3d)
    los = los_profile(cat, edges, sel3d)
    d, e, rr = [], [], []
    for i in range(len(los["r_med"])):
        s_l, l_lo, l_hi = los["sig"][i]
        s_p, p_lo, p_hi = pm["sig_c"][i]
        di = 1000 * s_l / (K * s_p)                    # pc
        rel = math.hypot((l_hi - l_lo) / 2 / s_l, (p_hi - p_lo) / 2 / s_p)
        d.append(di)
        e.append(di * rel)
        rr.append(los["r_med"][i])
    d, e, rr = map(np.array, (d, e, rr))
    m = rr < r_max
    w = 1 / e ** 2
    return dict(r=rr.tolist(), d=d.tolist(), e=e.tolist(),
                d_inner=float(np.sum(w[m] * d[m]) / np.sum(w[m])),
                e_inner=float(1 / math.sqrt(np.sum(w[m]))),
                d_all=float(np.sum(w * d) / np.sum(w)), e_all=float(1 / math.sqrt(np.sum(w))),
                n_bins_inner=int(m.sum()))


def run(cat=None, verbose=True) -> dict:
    from astropy.io import fits

    import literature as lit

    cat = catalog.load() if cat is None else cat
    vi_pm = fits.getdata(cfg.RAW_DIR / "omegacat6" / "proper_motion_dispersion_log_bins.fits", 1)
    vi_los = fits.getdata(cfg.RAW_DIR / "omegacat6" / "los_profile.fits", 1)
    edges_pm = np.append(np.asarray(vi_pm["r_lower"]), np.asarray(vi_pm["r_upper"])[-1])
    edges_los = np.append(np.asarray(vi_los["r_lower"]), np.asarray(vi_los["r_upper"])[-1])
    sel_pm = np.asarray(cat["vi_hq_pm_member"]) == 1
    sel_los = np.asarray(cat["vi_hq_los"]) == 1
    sel_3d = np.asarray(cat["vi_hq_3d"]) == 1
    pm = pm_profile(cat, edges_pm, sel_pm)
    # VI's LOS profile uses the stars with both a good LOS velocity and a good PM
    # (their 24,928-star "3D" sample): that reproduces their bin counts exactly
    los = los_profile(cat, edges_los, sel_3d)
    los_all = los_profile(cat, edges_los[edges_los <= 30.0], sel_los)
    kd = kinematic_distance(cat, edges_los, sel_3d)
    # comparison with the published profiles
    pub_c = np.asarray(vi_pm["sigma_pm_c"])
    ours_c = np.array([s[0] for s in pm["sig_c"]])
    pub_l = np.asarray(vi_los["sigma_los"])
    ours_l = np.array([s[0] for s in los["sig"]])
    out = dict(pm=pm, los=los, los_all_inner=los_all, kin_dist=kd,
               vi_pm=dict(r=np.asarray(vi_pm["r_median"]).tolist(), sig_c=pub_c.tolist(),
                          lo=np.asarray(vi_pm["e_lower_sigma_pm_c"]).tolist(),
                          hi=np.asarray(vi_pm["e_upper_sigma_pm_c"]).tolist(),
                          n=np.asarray(vi_pm["nstars"]).tolist()),
               vi_los=dict(r=np.asarray(vi_los["r_median"]).tolist(), sig=pub_l.tolist(),
                           lo=np.asarray(vi_los["e_lower_sigma_los"]).tolist(),
                           hi=np.asarray(vi_los["e_upper_sigma_los"]).tolist()),
               pm_ratio_median=float(np.median(ours_c / pub_c)),
               pm_ratio_maxdev=float(np.max(np.abs(ours_c / pub_c - 1))),
               los_ratio_median=float(np.median(ours_l / pub_l)),
               los_ratio_maxdev=float(np.max(np.abs(ours_l / pub_l - 1))),
               n_counts_match=bool(np.array_equal(pm["n"], np.asarray(vi_pm["nstars"]))),
               los_counts_match=bool(np.array_equal(los["n"], np.asarray(vi_los["nstars"]))))
    # the constant in VI's distance formula: 1000/K = 210.95, they print 210.51
    out["vi_constant_printed"] = lit.VI["dist_constant"]
    out["vi_constant_exact"] = 1000 / K
    if verbose:
        print(f"PM profile: {len(pm['n'])} bins; star counts equal to VI's: {out['n_counts_match']}; "
              f"sigma_c ours/VI median {out['pm_ratio_median']:.4f}, max dev {out['pm_ratio_maxdev']:.3f}")
        print(f"   inner bin: ours {pm['sig_c'][0][0]:.3f} mas/yr from {pm['n'][0]} stars "
              f"(VI {pub_c[0]:.3f} from {int(vi_pm['nstars'][0])})")
        print(f"LOS profile: {len(los['n'])} bins; counts equal to VI's: {out['los_counts_match']}; "
              f"sigma ours/VI median {out['los_ratio_median']:.4f}, max dev {out['los_ratio_maxdev']:.3f}")
        print(f"kinematic distance: {kd['d_inner']:.0f} +- {kd['e_inner']:.0f} pc (r < 100\", "
              f"{kd['n_bins_inner']} bins; VI 5494 +- 61), all bins {kd['d_all']:.0f} +- "
              f"{kd['e_all']:.0f} (VI 5445 +- 41)")
    return out


if __name__ == "__main__":
    import json

    res = run()
    cfg.CACHE_DIR.mkdir(parents=True, exist_ok=True)
    (cfg.CACHE_DIR / "dispersion.json").write_text(json.dumps(res))
