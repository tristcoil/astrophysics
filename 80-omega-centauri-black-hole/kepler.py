"""Keplerian orbits of the fast stars: a grid posterior for the black hole.

This reimplements the method of Henault-Brunet, Hayduk & Thompson (2026,
HB26), who treat each fast star as a test particle on a bound Kepler orbit
about one point mass and compute the posterior of the mass M, the parallax and
the position (dx, dy) of the black hole on a grid.

For fixed (M, parallax, dx, dy) each star's orbit is set by its 3D position
and velocity. The sky position and proper motion are measured; the unknowns
are the line-of-sight offset z and velocity u. Each star contributes

    I = J * sum_PM-nodes  int dz int du  L_acc(z) L_LOS(u) pi(x, v | M) / P_F(M, plx)

* pi(x, v | M): the orbit prior (P uniform in 10-5e5 yr, thermal e < 0.99,
  isotropic orientations, uniform phase) written as a density in phase space;
  for this prior it is a constant over all allowed orbits (HB26 appendix B):
  pi = 3 p(P) p(e) / (8 pi^2 (GM)^2 e);
* L_acc: the measured proper-motion accelerations against -GM r_vec / r^3;
* L_LOS: the MUSE velocities of stars E and F;
* P_F: the fraction of the prior population moving faster than 62 km/s on the
  sky. Dividing by it conditions each star's prior on having been selected
  for its speed (otherwise every star votes for a heavier black hole);
* J: the Jacobians from the measured units (mas, mas/yr) to pc and km/s.

The sky position is held at its measured value (0.5 mas errors), and the
proper motion is integrated with 3 x 3 Gauss-Hermite nodes, as in HB26. The
(z, u) integral is ours: for each z (Gauss-Legendre in asinh(z / R_perp)) we
find the set of u that gives an allowed orbit -- an energy window from the
period limits and a quartic inequality for e < 0.99 -- and integrate over it
analytically (baseline) or with Gauss-Legendre (other priors). For E and F the
Gauss-Legendre pieces also break at the MUSE velocity every 3 sigma, because
that likelihood is only a few km/s wide.
"""

from __future__ import annotations

import math
import os
import time

import numba as nb
import numpy as np

import config as cfg
import literature as lit

G = cfg.G_PC
T_UNIT_YR = cfg.PC_KM / cfg.YR_S          # one pc/(km/s) in years (977,792 yr)
K = cfg.KMS_PER_MASYR_KPC
MAS_RAD = math.pi / 180 / 3600 / 1000
SQRT2 = math.sqrt(2.0)

nb.set_num_threads(min(cfg.N_THREADS, nb.config.NUMBA_NUM_THREADS))


# --- star data ---------------------------------------------------------------------------

def star_data(names=cfg.H24_ROBUST, use_acc=True, use_los=True) -> dict:
    """HB26 Table A1 (positions from H24's coordinates; PMs/accelerations from H24 ED Table 1)."""
    rows = []
    for k in names:
        s, p = lit.H24_TABLE[k], lit.HB26_STARS[k]
        los = lit.HB26_VLOS_REL.get(k) if use_los else None
        rows.append([p["dra"], p["ddec"], s["pmra"], s["pmdec"], s["pmra_err"], s["pmdec_err"],
                     s["acc_ra"], s["acc_dec"], s["acc_ra_err"], s["acc_dec_err"],
                     1.0 if use_acc else 0.0,
                     los[0] if los else 0.0,
                     math.hypot(los[1], cfg.VLOS_SYS_ERR) if los else 1.0,
                     1.0 if los else 0.0])
    return dict(names="".join(names), arr=np.array(rows, dtype=np.float64))


# --- priors ---------------------------------------------------------------------------------

def prior_setup(n_pow=0.0, beta=0.0, p_min=cfg.KEPLER["p_min_yr"], p_max=cfg.KEPLER["p_max_yr"],
                e_max=cfg.KEPLER["e_max"]) -> np.ndarray:
    """Packed prior parameters: p(P) ~ P^n_pow, p(e) ~ e (1-e^2)^-beta, period limits in yr.

    A density slope rho ~ r^-gamma corresponds to n_pow = (3 - 2 gamma) / 3
    (HB26 appendix B): gamma = 3/2 is the uniform-period baseline.
    """
    pmin_t, pmax_t = p_min / T_UNIT_YR, p_max / T_UNIT_YR
    norm_p = (n_pow + 1) / (pmax_t ** (n_pow + 1) - pmin_t ** (n_pow + 1))
    w_lo = 1 - e_max ** 2
    z_e = (1 - w_lo ** (1 - beta)) / (2 * (1 - beta))
    return np.array([n_pow, beta, pmin_t, pmax_t, e_max, norm_p, z_e])


def gamma_to_npow(gamma: float) -> float:
    return (3.0 - 2.0 * gamma) / 3.0


# --- the per-star integral -------------------------------------------------------------------

@nb.njit(cache=True, fastmath=False)
def _q(u, B, al, be, ga, eps):
    return (B - u * u) * (al + be * u + ga * u * u) - eps


@nb.njit(cache=True)
def _bisect(f_lo, lo, hi, B, al, be, ga, eps):
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        fm = _q(mid, B, al, be, ga, eps)
        if (fm > 0) == (f_lo > 0):
            lo, f_lo = mid, fm
        else:
            hi = mid
    return 0.5 * (lo + hi)


@nb.njit(cache=True)
def _norm_cdf(x):
    return 0.5 * math.erfc(-x / SQRT2)


@nb.njit(cache=True)
def _inner(B, Umax, Umin, al, be, ga, eps, GM, has_los, vobs, vsig, prior, n_samp,
           gl_x, gl_w):
    """Integral over u of the allowed set, weighted by the LOS likelihood and the prior.

    Returns int [L(u) + L(-u)] pi(u) du / pi_const over the allowed set at this z
    (the + L(-u) term accounts for the mirror point -z, see ``star_integral``).
    For the baseline prior pi(u) / pi_const = 1.
    """
    um = math.sqrt(Umax)
    n_pow, beta = prior[0], prior[1]
    baseline = n_pow == 0.0 and beta == 0.0
    # candidate break points: +-um, +-sqrt(Umin), roots of the quartic q(u)
    pts = np.empty(n_samp + 24)
    npts = 0
    pts[npts] = -um
    npts += 1
    pts[npts] = um
    npts += 1
    if Umin > 0 and Umin < Umax:
        s = math.sqrt(Umin)
        pts[npts] = -s
        npts += 1
        pts[npts] = s
        npts += 1
    if has_los and not baseline:
        # the LOS likelihood is a Gaussian a few km/s wide in an allowed range of
        # ~100 km/s: break at its two centres (u and -u) every 3 sigma out to 9 sigma,
        # so that Gauss-Legendre never has to span more than 3 sigma of it
        for c in (vobs, -vobs):
            for kk in range(-3, 4):
                uu = c + 3.0 * kk * vsig
                if -um < uu < um:
                    pts[npts] = uu
                    npts += 1
    # sample q on a grid that includes the minimum of h^2 (where e > 0.99 bites)
    ustar = -be / (2 * ga) if ga > 0 else 0.0
    samp = np.empty(n_samp + 1)
    ns = 0
    for k in range(n_samp):
        samp[ns] = -um + 2 * um * k / (n_samp - 1)
        ns += 1
    if -um < ustar < um:
        samp[ns] = ustar
        ns += 1
    samp_s = np.sort(samp[:ns])
    q_prev = _q(samp_s[0], B, al, be, ga, eps)
    for k in range(1, ns):
        qk = _q(samp_s[k], B, al, be, ga, eps)
        if (qk > 0) != (q_prev > 0):
            if npts < pts.size:
                pts[npts] = _bisect(q_prev, samp_s[k - 1], samp_s[k], B, al, be, ga, eps)
                npts += 1
        q_prev = qk
    p = np.sort(pts[:npts])
    total = 0.0
    for k in range(npts - 1):
        lo, hi = p[k], p[k + 1]
        if hi <= lo:
            continue
        mid = 0.5 * (lo + hi)
        if mid * mid >= Umax or (Umin > 0 and mid * mid <= Umin):
            continue
        if _q(mid, B, al, be, ga, eps) <= 0:
            continue
        if baseline:
            if has_los:
                total += (_norm_cdf((hi - vobs) / vsig) - _norm_cdf((lo - vobs) / vsig)
                          + _norm_cdf((-lo - vobs) / vsig) - _norm_cdf((-hi - vobs) / vsig))
            else:
                total += 2.0 * (hi - lo)
        else:
            half = 0.5 * (hi - lo)
            for g in range(gl_x.size):
                u = mid + half * gl_x[g]
                m2E = B - u * u                       # -2E
                a = GM / m2E
                P = 2 * math.pi * math.sqrt(a * a * a / GM)
                h2 = al + be * u + ga * u * u
                one_m_e2 = h2 * m2E / (GM * GM)
                w = P ** n_pow * one_m_e2 ** (-beta)
                if has_los:
                    L = (math.exp(-0.5 * ((u - vobs) / vsig) ** 2)
                         + math.exp(-0.5 * ((-u - vobs) / vsig) ** 2)) / (vsig * math.sqrt(2 * math.pi))
                else:
                    L = 2.0
                total += half * gl_w[g] * w * L
    return total


@nb.njit(cache=True)
def star_integral(M, plx, dx, dy, st, prior, gh_t, gh_w, zx, zw, n_samp, gl_x, gl_w):
    """The star's integral at one grid point, without 1/P_F. dx, dy in arcsec."""
    GM = G_NB * M
    d_pc = 1000.0 / plx
    s_arc = d_pc * MAS_RAD * 1000.0          # pc per arcsec
    x = (st[0] - dx) * s_arc
    y = (st[1] - dy) * s_arc
    Rp2 = x * x + y * y
    Rp = math.sqrt(Rp2)
    kv = K_NB / plx                          # km/s per mas/yr
    pmin_t, pmax_t, e_max = prior[2], prior[3], prior[4]
    a_max = (GM * (pmax_t / (2 * math.pi)) ** 2) ** (1.0 / 3.0)
    a_min = (GM * (pmin_t / (2 * math.pi)) ** 2) ** (1.0 / 3.0)
    eps = (1 - e_max * e_max) * GM * GM
    has_acc = st[10] > 0
    has_los = st[13] > 0
    total = 0.0
    for j in range(gh_t.size):
        vx = kv * (st[2] + SQRT2 * st[4] * gh_t[j])
        for k in range(gh_t.size):
            vy = kv * (st[3] + SQRT2 * st[5] * gh_t[k])
            w = gh_w[j] * gh_w[k] / math.pi
            vs2 = vx * vx + vy * vy
            c = x * vx + y * vy
            r_lim = 2 * GM / (vs2 + GM / a_max)
            if Rp >= r_lim:
                continue
            zmax = math.sqrt(r_lim * r_lim - Rp2)
            T = math.asinh(zmax / Rp)
            acc = 0.0
            for n in range(zx.size):
                t = 0.5 * T * (zx[n] + 1.0)
                z = Rp * math.sinh(t)
                dz = Rp * math.cosh(t) * 0.5 * T * zw[n]
                r2 = Rp2 + z * z
                r = math.sqrt(r2)
                B = 2 * GM / r - vs2
                Umax = B - GM / a_max
                if Umax <= 0:
                    continue
                Umin = B - GM / a_min
                al = r2 * vs2 - c * c
                be = -2.0 * c * z
                inner = _inner(B, Umax, Umin, al, be, Rp2, eps, GM, has_los, st[11], st[12],
                               prior, n_samp, gl_x, gl_w)
                if inner <= 0:
                    continue
                if has_acc:
                    f = GM / (r2 * r) / T_UNIT_NB / kv          # mas/yr^2 per pc
                    ax, ay = -f * x, -f * y
                    la = (math.exp(-0.5 * ((ax - st[6]) / st[8]) ** 2
                                   - 0.5 * ((ay - st[7]) / st[9]) ** 2)
                          / (2 * math.pi * st[8] * st[9]))
                else:
                    la = 1.0
                acc += dz * la * inner
            total += w * acc
    if total <= 0:
        return -np.inf
    # prior constant 3 p_P p_e/e / (8 pi^2 (GM)^2) (P-power and beta terms inside _inner)
    if prior[0] == 0.0 and prior[1] == 0.0:
        const = 3.0 * prior[5] / prior[6] / (8 * math.pi ** 2 * GM * GM)
    else:
        const = 3.0 * prior[5] / prior[6] / (8 * math.pi ** 2 * GM * GM)
    s_mas = s_arc / 1000.0
    return math.log(total) + math.log(const) + 2 * math.log(s_mas) + 2 * math.log(kv)


G_NB = cfg.G_PC
K_NB = cfg.KMS_PER_MASYR_KPC
T_UNIT_NB = T_UNIT_YR


@nb.njit(parallel=True, cache=True)
def grid_loglike(masses, plxs, px, py, stars, prior, gh_t, gh_w, zx, zw, n_samp,
                 gl_x, gl_w, order, stop_early):
    """log I for every star and grid point: shape (n_star, n_M, n_plx, n_pos).

    (px, py) is a list of trial positions in arcsec. Stars are evaluated in
    ``order``; once one is zero (unbound everywhere) the rest are skipped.
    """
    ns = stars.shape[0]
    npos = px.size
    out = np.full((ns, masses.size, plxs.size, npos), -np.inf)
    for p in nb.prange(npos * masses.size * plxs.size):
        ip = p % npos
        rest = p // npos
        im = rest % masses.size
        il = rest // masses.size
        for oi in range(ns):
            s = order[oi]
            v = star_integral(masses[im], plxs[il], px[ip], py[ip], stars[s], prior,
                              gh_t, gh_w, zx, zw, n_samp, gl_x, gl_w)
            out[s, im, il, ip] = v
            if stop_early and v == -np.inf:
                break
    return out


# --- the selection: fraction of the prior population above 62 km/s on the sky ----------------

def prior_draws(prior: np.ndarray, n: int, rng: np.random.Generator, m_ref: float = 1e4,
                with_positions: bool = False):
    """Sky speeds (km/s) of n orbits drawn from the prior at mass m_ref."""
    n_pow, beta, pmin_t, pmax_t, e_max = prior[:5]
    u = rng.random(n)
    P = (pmin_t ** (n_pow + 1) + u * (pmax_t ** (n_pow + 1) - pmin_t ** (n_pow + 1))) ** (1 / (n_pow + 1))
    w_lo = 1 - e_max ** 2
    w = (w_lo ** (1 - beta) + rng.random(n) * (1 - w_lo ** (1 - beta))) ** (1 / (1 - beta))
    e = np.sqrt(1 - w)
    cosi = rng.uniform(-1, 1, n)
    om = rng.uniform(0, 2 * np.pi, n)
    Mm = rng.uniform(0, 2 * np.pi, n)
    E = Mm + 0.85 * e * np.sign(np.sin(Mm))
    for _ in range(60):
        dE = (E - e * np.sin(E) - Mm) / (1 - e * np.cos(E))
        E -= dE
        if np.max(np.abs(dE)) < 1e-12:
            break
    GM = G * m_ref
    a = (GM * (P / (2 * np.pi)) ** 2) ** (1 / 3)
    r = a * (1 - e * np.cos(E))
    vfac = np.sqrt(GM * a) / r
    vxp = -vfac * np.sin(E)
    vyp = vfac * np.sqrt(1 - e * e) * np.cos(E)
    sini = np.sqrt(1 - cosi ** 2)
    vz = sini * (vxp * np.sin(om) + vyp * np.cos(om))
    v2 = vxp ** 2 + vyp ** 2
    vsky = np.sqrt(np.maximum(v2 - vz ** 2, 0))
    if not with_positions:
        return vsky
    vr = np.sqrt(GM * a) * e * np.sin(E) / r
    vt = np.sqrt(GM * a * (1 - e * e)) / r
    return dict(vsky=vsky, r=r, vr=vr, vt=vt, a=a, e=e, P=P)


def effective_beta(prior: np.ndarray, m=4.5e4, n=24_000_000, seed=cfg.SEED) -> dict:
    """Anisotropy 1 - <v_t^2> / 2<v_r^2> of the prior population at the radii of the stars.

    HB26 (appendix B) quote these effective values: the cut e < 0.99 removes the most
    radial orbits, so the anisotropy there is lower than the beta of p(e). "The radii of
    the stars" are taken as shells from 1 to 1.5 times each robust star's projected
    distance from HB26's black-hole position, at their median mass.
    """
    s = cfg.DIST_KPC * 1e3 * MAS_RAD * 1e3            # pc per arcsec
    names = cfg.H24_ROBUST
    R = np.array([s * math.hypot(lit.HB26_STARS[k]["dra"] - lit.HB26["dra"],
                                 lit.HB26_STARS[k]["ddec"] - lit.HB26["ddec"]) for k in names])
    rng = np.random.default_rng(seed)
    sums = np.zeros((R.size, 2))
    for _ in range(n // 4_000_000):
        d = prior_draws(prior, 4_000_000, rng, m, with_positions=True)
        for i, Ri in enumerate(R):
            sel = (d["r"] >= Ri) & (d["r"] < 1.5 * Ri)
            sums[i] += (np.sum(d["vr"][sel] ** 2), np.sum(d["vt"][sel] ** 2))
    b = 1 - sums[:, 1] / (2 * sums[:, 0])
    return dict(per_star=dict(zip(names, b.tolist())), mean=float(b.mean()),
                radii_pc=dict(zip(names, R.tolist())))


class Selection:
    """P_F(M, plx) from one set of prior draws, using the M^(1/3) scaling of speeds."""

    def __init__(self, prior, n=20_000_000, seed=cfg.SEED, m_ref=1e4, mu_sel=None):
        rng = np.random.default_rng(seed)
        chunks = [prior_draws(prior, n // 10, rng, m_ref).astype(np.float32) for _ in range(10)]
        self.v = np.sort(np.concatenate(chunks))
        self.n = self.v.size
        self.m_ref = m_ref
        # the selection is on proper motion: 62 km/s at 5.43 kpc
        self.mu_sel = mu_sel if mu_sel is not None else cfg.VESC_CLUSTER / (K * cfg.DIST_KPC)

    def pf(self, M, plx):
        vsel = K * self.mu_sel / plx                     # km/s at this parallax
        thr = vsel * (self.m_ref / np.asarray(M)) ** (1 / 3)
        return (self.n - np.searchsorted(self.v, thr)) / self.n


# --- posterior on a grid ----------------------------------------------------------------------

def quadrature(n_z=48, n_samp=40, n_gl=12, n_pm=3):
    gh_t, gh_w = np.polynomial.hermite.hermgauss(n_pm)
    zx, zw = np.polynomial.legendre.leggauss(n_z)
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    return dict(gh_t=gh_t, gh_w=gh_w, zx=zx, zw=zw, n_samp=n_samp, gl_x=gl_x, gl_w=gl_w)


def evaluate(masses, plxs, px, py, stars, prior, q, stop_early=True):
    """log I on a list of positions (px, py), arcsec."""
    arr = stars["arr"]
    order = np.argsort([-abs(r[2]) - abs(r[3]) for r in arr])   # fastest (most selective) first
    return grid_loglike(np.asarray(masses, float), np.asarray(plxs, float),
                        np.asarray(px, float), np.asarray(py, float), arr, prior,
                        q["gh_t"], q["gh_w"], q["zx"], q["zw"], q["n_samp"],
                        q["gl_x"], q["gl_w"], order.astype(np.int64), stop_early)


def evaluate_grid(masses, plxs, dxs, dys, stars, prior, q):
    """log I on the product grid dxs x dys: shape (n_star, n_M, n_plx, n_dx, n_dy)."""
    X, Y = np.meshgrid(dxs, dys, indexing="ij")
    out = evaluate(masses, plxs, X.ravel(), Y.ravel(), stars, prior, q)
    return out.reshape(out.shape[:3] + X.shape)


def log_posterior(logI, masses, plxs, sel: Selection | None, mass_prior="log",
                  plx_weights=None):
    """Combine stars, selection and priors: log p on the (M, plx, dx, dy) grid.

    The masses are log-spaced, so the cell measure is d ln M: a log-uniform prior
    is flat per cell, a uniform prior gets a factor M.
    """
    lp = np.sum(logI, axis=0)
    if sel is not None:
        pf = np.array([[sel.pf(m, p) for p in plxs] for m in masses])
        lp = lp - logI.shape[0] * np.log(pf)[:, :, None, None]
    if mass_prior == "uniform":
        lp = lp + np.log(masses)[:, None, None, None]
    if plx_weights is not None:
        lp = lp + np.log(plx_weights)[None, :, None, None]
    return lp


def summarize(lp, masses, dxs, dys) -> dict:
    p = np.exp(lp - np.max(lp))
    p /= p.sum()
    pm = p.sum(axis=(1, 2, 3))
    lnm = np.log(masses)

    # piecewise-linear CDF in ln M through the cell centres
    cdf = np.cumsum(pm) - 0.5 * pm

    def q(f):
        return float(np.exp(np.interp(f, cdf, lnm)))
    px = p.sum(axis=(0, 1, 3))
    py = p.sum(axis=(0, 1, 2))
    cx = np.cumsum(px) - 0.5 * px
    cy = np.cumsum(py) - 0.5 * py
    qx = lambda f: float(np.interp(f, cx, dxs))
    qy = lambda f: float(np.interp(f, cy, dys))
    return dict(m_med=q(0.5), m_lo=q(0.16), m_hi=q(0.84), m99=q(0.01), m95=q(0.05),
                dx_med=qx(0.5), dx_lo=qx(0.16), dx_hi=qx(0.84),
                dy_med=qy(0.5), dy_lo=qy(0.16), dy_hi=qy(0.84),
                p_lowest_mass=float(pm[0]), pm=pm.tolist(),
                p_edge=float(p[:, :, [0, -1], :].sum() + p[:, :, :, [0, -1]].sum()))




# --- cached per-star grids and the variants of HB26 Table C1 -----------------------------------

CACHE = cfg.CACHE_DIR / "kepler"
#: 2: the non-baseline u integral breaks at the LOS Gaussian (version 1 missed it by up to
#: 0.36 in log I for stars E and F)
LOS_QUAD_VERSION = 2

PRIORS = {
    "baseline": dict(),
    "gamma1": dict(n_pow=gamma_to_npow(1.0)),        # rho ~ r^-1
    "gamma7/4": dict(n_pow=gamma_to_npow(1.75)),     # rho ~ r^-7/4 (Bahcall-Wolf single mass)
    "beta-0.3": dict(beta=-0.3),                     # tangential: -0.33 at the stars
    "beta+0.3": dict(beta=+0.3),                     # radial input +0.3: only +0.16 at the stars
    "beta+0.5": dict(beta=+0.5),                     # radial: +0.30 at the stars (HB26's row)
    "pmax2.5e5": dict(p_max=2.5e5),
    "pmax1e6": dict(p_max=1.0e6),
}

#: (label as in HB26 Table C1, stars, prior, options)
VARIANTS = [
    ("baseline", "ACDEF", "baseline", {}),
    ("remove A", "CDEF", "baseline", {}),
    ("remove C", "ADEF", "baseline", {}),
    ("remove D", "ACEF", "baseline", {}),
    ("remove E", "ACDF", "baseline", {}),
    ("remove F", "ACDE", "baseline", {}),
    ("add B", "ABCDEF", "baseline", {}),
    ("add G", "ACDEFG", "baseline", {}),
    ("add B and G", "ABCDEFG", "baseline", {}),
    ("no LOS", "ACDEF", "baseline", dict(los=False)),
    ("no accelerations", "ACDEF", "baseline", dict(acc=False)),
    ("rho r^-1", "ACDEF", "gamma1", {}),
    ("rho r^-7/4", "ACDEF", "gamma7/4", {}),
    # HB26 quote the anisotropy the prior has at the radii of the stars, which the cut
    # e < 0.99 lowers (their appendix B); see effective_beta. Input -0.3 gives -0.33 there,
    # but input +0.3 only +0.16: their "+0.3 (radial)" row needs input +0.5.
    ("beta -0.3", "ACDEF", "beta-0.3", {}),
    ("beta +0.3", "ACDEF", "beta+0.5", {}),
    ("beta +0.3 input", "ACDEF", "beta+0.3", {}),
    ("Pmax 2.5e5", "ACDEF", "pmax2.5e5", {}),
    ("Pmax 1e6", "ACDEF", "pmax1e6", {}),
    ("uniform mass", "ACDEF", "baseline", dict(mass_prior="uniform")),
    ("no selection", "ACDEF", "baseline", dict(select=False)),
]

STAGE1 = dict(step=0.1, half=3.0, masses=np.geomspace(1e4, 1e5, 32))
STAGE2 = dict(step=0.05, masses=np.geomspace(1.5e4, 1e5, 72), mass_tol=1e-6)


def _plx_nodes():
    t, w = np.polynomial.hermite.hermgauss(3)
    return (cfg.KEPLER["parallax_mas"] + SQRT2 * cfg.KEPLER["parallax_err_mas"] * t,
            w / math.sqrt(math.pi))


def _fingerprint(*arrays) -> str:
    import hashlib
    h = hashlib.sha1()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a, float)).tobytes())
    return h.hexdigest()[:12]


def star_grid(name, prior_key, masses, plxs, px, py, *, acc=True, los=True, q=None,
              verbose=True) -> np.ndarray:
    """log I of one star on (masses, plxs, positions), cached on disk."""
    q = q or quadrature()
    los = los and name in lit.HB26_VLOS_REL        # only E and F have LOS velocities
    pr = prior_setup(**PRIORS[prior_key])
    quad = [q["n_samp"], q["zx"].size, q["gl_x"].size]
    if los and not (pr[0] == 0.0 and pr[1] == 0.0):
        quad.append(LOS_QUAD_VERSION)              # grids made before the LOS break points are stale
    fp = _fingerprint(masses, plxs, px, py, pr, quad)
    tag = prior_key.replace("/", "_")
    path = CACHE / f"{name}_{tag}_{'acc' if acc else 'noacc'}_{'los' if los else 'nolos'}_{fp}.npy"
    if path.exists():
        return np.load(path)
    t0 = time.time()
    st = star_data(name, use_acc=acc, use_los=los)
    out = evaluate(masses, plxs, px, py, st, pr, q, stop_early=False)[0]
    CACHE.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")     # atomic: an interrupted run leaves no half file
    with open(tmp, "wb") as fh:
        np.save(fh, out)
    os.replace(tmp, path)
    if verbose:
        print(f"    star {name} prior {prior_key} acc={acc} los={los}: {out.size} points in "
              f"{time.time() - t0:.0f} s", flush=True)
    return out


_SEL: dict = {}


def selection(prior_key) -> Selection:
    if prior_key not in _SEL:
        _SEL[prior_key] = Selection(prior_setup(**PRIORS[prior_key]))
    return _SEL[prior_key]


def combine(grids: list, masses, plxs, sel, *, mass_prior="log", plx_w=None):
    """Sum the stars' log I, divide each by P_F, add the priors: log p (M, plx, pos)."""
    lp = np.sum(grids, axis=0)
    if sel is not None:
        pf = np.array([[sel.pf(m, p) for p in plxs] for m in masses])
        lp = lp - len(grids) * np.log(pf)[:, :, None]
    if mass_prior == "uniform":
        lp = lp + np.log(masses)[:, None, None]
    if plx_w is not None:
        lp = lp + np.log(plx_w)[None, :, None]
    return lp


def stage2_positions(verbose=True):
    """The 50 mas lattice covering every star-subset variant's posterior (from stage 1)."""
    from scipy.ndimage import binary_dilation

    d1 = np.round(np.arange(-STAGE1["half"], STAGE1["half"] + 1e-9, STAGE1["step"]), 6)
    X, Y = np.meshgrid(d1, d1, indexing="ij")
    m1 = STAGE1["masses"]
    plx0 = np.array([cfg.KEPLER["parallax_mas"]])
    grids1 = {k: star_grid(k, "baseline", m1, plx0, X.ravel(), Y.ravel(), verbose=verbose)
              for k in "ABCDEFG"}
    sel = selection("baseline")
    keep = np.zeros(X.shape, bool)
    for label, names, prior_key, opt in VARIANTS:
        if prior_key != "baseline" or opt:
            continue
        lp = combine([grids1[k] for k in names], m1, plx0, sel)
        p = np.exp(lp - lp.max()).sum(axis=(0, 1)).reshape(X.shape)
        p /= p.sum()
        order = np.argsort(p.ravel())[::-1]
        c = np.cumsum(p.ravel()[order])
        n = np.searchsorted(c, 1 - STAGE2["mass_tol"]) + 1
        k = np.zeros(p.size, bool)
        k[order[:n]] = True
        keep |= k.reshape(X.shape)
    keep = binary_dilation(keep, np.ones((3, 3), bool))
    r = int(round(STAGE1["step"] / STAGE2["step"]))
    sub = (np.arange(r) - (r - 1) / 2) * STAGE2["step"]
    cx, cy = X[keep], Y[keep]
    px = np.round((cx[:, None, None] + sub[None, :, None] + 0 * sub[None, None, :]).ravel(), 6)
    py = np.round((cy[:, None, None] + 0 * sub[None, :, None] + sub[None, None, :]).ravel(), 6)
    return px, py, dict(n_cells=int(keep.sum()), grids1=grids1, d1=d1)


def lattice(px, py, lp):
    """Put log p on positions back onto the regular lattice (missing cells: -inf)."""
    gx, gy = np.unique(px), np.unique(py)
    full = np.full(lp.shape[:-1] + (gx.size, gy.size), -np.inf)
    full[..., np.searchsorted(gx, px), np.searchsorted(gy, py)] = lp
    return gx, gy, full


def edge_fraction(px, py, lp):
    from scipy.ndimage import binary_erosion
    gx, gy, full = lattice(px, py, lp)
    ev = np.zeros((gx.size, gy.size), bool)
    ev[np.searchsorted(gx, px), np.searchsorted(gy, py)] = True
    edge = ev & ~binary_erosion(ev, np.ones((3, 3), bool), border_value=0)
    pp = np.exp(full - np.max(lp)).sum(axis=tuple(range(full.ndim - 2)))
    return float(pp[edge].sum() / pp.sum())


def run_variants(verbose=True, labels=None) -> dict:
    """Every variant of HB26 Table C1 on one shared stage-2 lattice."""
    t0 = time.time()
    px, py, info = stage2_positions(verbose)
    m2 = STAGE2["masses"]
    plx, plx_w = _plx_nodes()
    if verbose:
        print(f"  stage-2 lattice: {px.size} positions ({info['n_cells']} stage-1 cells), "
              f"{m2.size} masses, 3 parallaxes", flush=True)
    out = {}
    for label, names, prior_key, opt in VARIANTS:
        if labels and label not in labels:
            continue
        grids = [star_grid(k, prior_key, m2, plx, px, py, acc=opt.get("acc", True),
                           los=opt.get("los", True), verbose=verbose) for k in names]
        sel = selection(prior_key) if opt.get("select", True) else None
        lp = combine(grids, m2, plx, sel, mass_prior=opt.get("mass_prior", "log"), plx_w=plx_w)
        gx, gy, full = lattice(px, py, lp)
        res = summarize(full, m2, gx, gy)
        res["p_edge"] = edge_fraction(px, py, lp)
        res.update(stars=names, prior=prior_key, options=opt)
        out[label] = res
        if verbose:
            hb = lit.HB26_VARIANTS.get(label)
            ref = (f"   HB26 {hb[0]} (+{hb[1]} -{hb[2]}), 99% {hb[3]}, ({hb[4]:+d}, {hb[5]:+d})"
                   if hb else "")
            print(f"  {label:18s} M = {res['m_med'] / 1e4:.2f} (+{(res['m_hi'] - res['m_med']) / 1e4:.2f}"
                  f" -{(res['m_med'] - res['m_lo']) / 1e4:.2f}), 99% > {res['m99'] / 1e4:.2f}; "
                  f"({res['dx_med'] * 1e3:+.0f}, {res['dy_med'] * 1e3:+.0f}) mas; "
                  f"edge {res['p_edge']:.0e}, lowest-M cell {res['p_lowest_mass']:.0e}" + ref,
                  flush=True)
    out["_beta_eff"] = {k: effective_beta(prior_setup(**PRIORS[k]))
                        for k in ("baseline", "beta-0.3", "beta+0.3", "beta+0.5")}
    if verbose:
        print("  anisotropy at the radii of the stars: " + ", ".join(
            f"{k} {v['mean']:+.3f}" for k, v in out["_beta_eff"].items()), flush=True)
    out["_grid"] = dict(px=px.tolist(), py=py.tolist(), masses=m2.tolist(), plx=plx.tolist(),
                        t=time.time() - t0)
    return out


def baseline_posterior():
    """The baseline log posterior on the stage-2 lattice (for figures and sampling)."""
    px, py, _ = stage2_positions(verbose=False)
    m2 = STAGE2["masses"]
    plx, plx_w = _plx_nodes()
    grids = [star_grid(k, "baseline", m2, plx, px, py, verbose=False) for k in "ACDEF"]
    lp = combine(grids, m2, plx, selection("baseline"), plx_w=plx_w)
    return dict(px=px, py=py, masses=m2, plx=plx, lp=lp,
                grids=dict(zip("ACDEF", grids)))


if __name__ == "__main__":
    import json
    import sys

    if "--check" in sys.argv:
        q = quadrature()
        st = star_data()
        pr = prior_setup()
        for nz, ns in ((48, 40), (96, 80), (192, 160)):
            qq = quadrature(n_z=nz, n_samp=ns)
            t0 = time.time()
            v = evaluate_grid([4.5e4, 3e4, 8e4], [0.1842], [0.05, -0.3], [0.44, 0.2], st, pr, qq)
            print(nz, ns, "%.3f s" % (time.time() - t0), np.round(v[:, :, 0, 0, 0], 5).tolist())
    else:
        res = run_variants()
        path = CACHE / "variants.json"
        path.write_text(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ("pm",)}
                                    for k, v in res.items()}, default=float))
        print("wrote", path)
