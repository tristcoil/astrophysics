"""Spherical Jeans models: what the velocity-dispersion profile says about a black hole.

The fast stars test a black hole directly; the dispersion profile tests it
statistically, through how fast *all* the stars move near the centre. Jeans'
equation for a spherical system with constant anisotropy beta,

    d(nu sigma_r^2)/dr + 2 beta nu sigma_r^2 / r = -nu G M(r) / r^2,

turns a tracer density nu(r) and an enclosed mass M(r) into the radial velocity
dispersion sigma_r(r); projecting along the line of sight gives what is
measured: the line-of-sight (LOS) dispersion and the radial and tangential
proper-motion (PM) dispersions on the sky.

Mass model: stars that follow the light (total mass M_star, free); a point mass
M_BH (on a grid); optionally an extended dark component, a Plummer sphere of
stellar remnants (mass and scale free), as Banares-Hernandez et al. (2025,
"BH25") fitted. The tracer is BH25's alpha-beta-gamma fit to the light profile
(their GitHub repository, file Ocen_p0best.txt). Every fit also fits the
distance, because PMs (mas/yr) and LOS velocities (km/s) only agree at the
right distance: the dynamical version of the kinematic distance.

sigma^2 is linear in the mass of each component, so each component is
projected once per unit mass ("kernels"), on a grid of beta; a change of
distance only rescales them (sigma^2 ~ GM/r and r ~ d at fixed angle). The
fits then cost microseconds.

Jeans models predict second moments, so the data are root-mean-square
velocities: the LOS dispersion with the rotation amplitude added
(sigma^2 + v_rot^2/2 around a ring), the tangential PM dispersion with the mean
tangential motion added, and the radial PM dispersion as measured.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

import config as cfg
import literature as lit

G = cfg.G_PC
K = cfg.KMS_PER_MASYR_KPC
RAD_ARCSEC = 206264.80624709636
D_REF = cfg.DIST_KPC
PC_PER_ARCSEC_REF = D_REF * 1e3 / RAD_ARCSEC          # pc per arcsec at D_REF

# Banares-Hernandez et al. (2025), Ocen_p0best.txt: nu ~ x^-g (1 + x^a)^((g - b)/a), x = r/rs
BH25_PROFILE = dict(rs_kpc=0.012909, alpha=1.217155, beta=7.008931, gamma=0.000160, dist_kpc=5.2)
RS_ARCSEC = BH25_PROFILE["rs_kpc"] / BH25_PROFILE["dist_kpc"] * RAD_ARCSEC

R_GRID = np.geomspace(1e-4, 3e4, 3000)                 # arcsec
LR = np.log(R_GRID)
BETAS = np.round(np.linspace(-0.6, 0.6, 25), 4)
#: dark-cluster Plummer scales to try, in pc at D_REF
DARK_A_PC = np.geomspace(0.01, 6.0, 30)
#: tracer variants: BH25's flat core, and the shallow cusp of vdMA10 (gamma = 0.05)
TRACERS = {"core": BH25_PROFILE["gamma"], "cusp": 0.05}


def nu(r_arcsec, gamma=BH25_PROFILE["gamma"]):
    p = BH25_PROFILE
    x = np.asarray(r_arcsec, float) / RS_ARCSEC
    return x ** (-gamma) * (1 + x ** p["alpha"]) ** ((gamma - p["beta"]) / p["alpha"])


def _cumulative_from_inside(f, gamma):
    """int_0^r f d ln r on R_GRID, with the inner power-law piece below R_GRID[0]."""
    seg = 0.5 * (f[1:] + f[:-1]) * np.diff(LR)
    return np.concatenate([[0.0], np.cumsum(seg)]) + f[0] / (3 - gamma)


def _cumulative_from_outside(f):
    seg = 0.5 * (f[1:] + f[:-1]) * np.diff(LR)
    return np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])


def light_fraction(gamma=BH25_PROFILE["gamma"]):
    """L(<r)/L_total on R_GRID."""
    n = nu(R_GRID, gamma)
    L = _cumulative_from_inside(4 * np.pi * R_GRID ** 3 * n, gamma)
    return L / L[-1]


def plummer_fraction(a_arcsec):
    return R_GRID ** 3 / (R_GRID ** 2 + a_arcsec ** 2) ** 1.5


def nu_sigma_r2(m_frac, beta, nu_r):
    """nu sigma_r^2 per Msun of a component with enclosed-mass fraction m_frac, at D_REF.

    nu sigma_r^2 (r) = r^(-2 beta) int_r^inf nu G M r'^(2 beta - 2) dr', with
    radii in arcsec turned into pc at the reference distance.
    """
    f = nu_r * G * m_frac * R_GRID ** (2 * beta - 1) / PC_PER_ARCSEC_REF
    return _cumulative_from_outside(f) * R_GRID ** (-2 * beta)


# line-of-sight quadrature: r = R cosh t, so r dr / sqrt(r^2 - R^2) = r dt; the
# integrand is even in t, so the trapezoid rule converges very fast
_NT = 1200


def project(R, P, beta, nu_r):
    """Sigma(R) and Sigma sigma^2 for (LOS, PM-radial, PM-tangential) per component.

    ``P`` is a list of nu sigma_r^2 arrays on R_GRID. Returns (Sigma [nR],
    S [n_comp, 3, nR]).
    """
    R = np.atleast_1d(np.asarray(R, float))
    tmax = np.arccosh(R_GRID[-1] / R)
    u = np.linspace(0, 1, _NT)
    w = np.full(_NT, 1.0 / (_NT - 1))
    w[0] = w[-1] = 0.5 / (_NT - 1)
    T = tmax[:, None] * u[None, :]
    W = tmax[:, None] * w[None, :]
    r = R[:, None] * np.cosh(T)
    x = np.log(r)
    i = np.clip(np.searchsorted(LR, x) - 1, 0, LR.size - 2)
    f = (x - LR[i]) / (LR[i + 1] - LR[i])
    lognu = np.log(nu_r)
    nur = np.exp(lognu[i] * (1 - f) + lognu[i + 1] * f)
    sigma = 2 * np.sum(nur * r * W, axis=1)
    c2 = 1.0 / np.cosh(T) ** 2                             # R^2 / r^2
    geo = (1 - beta * c2, 1 - beta + beta * c2, np.full_like(c2, 1 - beta))
    out = np.empty((len(P), 3, R.size))
    for k, p in enumerate(P):
        lp = np.log(np.maximum(p, 1e-300))
        pr = np.exp(lp[i] * (1 - f) + lp[i + 1] * f)
        base = 2 * pr * r * W
        for j in range(3):
            out[k, j] = np.sum(base * geo[j], axis=1)
    return sigma, out


_GL_X, _GL_W = np.polynomial.legendre.leggauss(16)


def binned(lo, hi, P, beta, nu_r):
    """Number-weighted mean sigma^2 per Msun in annuli [lo, hi) (arcsec): [n_comp, 3, n_bins].

    The nodes are spaced uniformly in R^2 (area), which also handles bins
    that start at the centre.
    """
    lo = np.asarray(lo, float)
    hi = np.asarray(hi, float)
    s_lo, s_hi = lo ** 2, hi ** 2
    s = 0.5 * (s_hi + s_lo)[:, None] + 0.5 * (s_hi - s_lo)[:, None] * _GL_X[None, :]
    R = np.sqrt(s).ravel()
    sig, S = project(R, P, beta, nu_r)
    sig = sig.reshape(lo.size, -1)
    S = S.reshape(len(P), 3, lo.size, -1)
    norm = np.sum(sig * _GL_W, axis=1)
    return np.sum(S * _GL_W, axis=-1) / norm


# --- the data ------------------------------------------------------------------------------

def data_from_dispersion(disp: dict) -> dict:
    """RMS velocities per bin from dispersion.run(): PM radial/tangential (mas/yr), LOS (km/s).

    The LOS RMS is the dispersion about the bin mean with the rotation left
    in (sigma^2 + v_rot^2/2 on average round a ring).
    """
    pm, los = disp["pm"], disp["los"]
    med = lambda arr: np.array([a[0] for a in arr])
    err = lambda arr: np.array([(a[2] - a[1]) / 2 for a in arr])
    s_r, e_r = med(pm["sig_rad"]), err(pm["sig_rad"])
    s_t, e_t = med(pm["sig_tan"]), err(pm["sig_tan"])
    m_t = np.array([m[0] for m in pm["mean_tan"]])
    # relative HST proper motions cannot measure solid-body rotation on the sky
    # (the frame transformations absorb it) and the measured mean tangential
    # motion is < 0.02 mas/yr inside 100", so the tangential RMS is sigma_T
    rms_t, erms_t = s_t, e_t
    s_l = med(los["sig"])
    vrot = np.array(los["vrot"])
    rms_l, erms_l = med(los["rms"]), err(los["rms"])
    lo = np.concatenate([pm["r_lo"], pm["r_lo"], los["r_lo"]])
    hi = np.concatenate([pm["r_hi"], pm["r_hi"], los["r_hi"]])
    rmed = np.concatenate([pm["r_med"], pm["r_med"], los["r_med"]])
    kind = np.array([1] * len(s_r) + [2] * len(s_t) + [0] * len(s_l))   # 0 LOS, 1 rad, 2 tan
    val = np.concatenate([s_r, rms_t, rms_l])
    e = np.concatenate([e_r, erms_t, erms_l])
    return dict(lo=lo, hi=hi, r_med=rmed, kind=kind, val=val, err=e,
                sig_tan=s_t, mean_tan=m_t, sig_los=s_l, vrot=vrot)


# --- kernels and fits ----------------------------------------------------------------------

class Bank:
    """sigma^2 kernels per Msun (km/s)^2 at D_REF for every data bin, on a grid of beta.

    Components: 0 = stars (mass follows light), 1 = point mass, 2.. = dark
    Plummer spheres with the scales DARK_A_PC.
    """

    def __init__(self, data: dict, tracer: str = "core"):
        self.data = data
        self.tracer = tracer
        self.gamma = TRACERS[tracer]
        self.nu_r = nu(R_GRID, self.gamma)
        self.lfrac = light_fraction(self.gamma)
        self.dark_a_arcsec = DARK_A_PC / PC_PER_ARCSEC_REF
        comps = [self.lfrac, np.ones_like(R_GRID)] + [plummer_fraction(a) for a in self.dark_a_arcsec]
        kind = data["kind"]
        k = np.empty((BETAS.size, len(comps), kind.size))
        for ib, b in enumerate(BETAS):
            P = [nu_sigma_r2(m, b, self.nu_r) for m in comps]
            B = binned(data["lo"], data["hi"], P, b, self.nu_r)   # [comp, 3, bins]
            k[ib] = B[:, kind, np.arange(kind.size)]
        self.k = k
        self._spline = CubicSpline(BETAS, k, axis=0)

    def kernels(self, beta):
        return self._spline(beta)


class Fit:
    """chi^2 fits of one Bank to the data in r_hi <= r_max."""

    def __init__(self, bank: Bank, r_max: float = 100.0, d_prior=None):
        self.bank = bank
        d = bank.data
        self.use = d["hi"] <= r_max + 1e-9
        self.val = d["val"][self.use]
        self.err = d["err"][self.use]
        self.d_prior = d_prior
        self.r_max = r_max

    def model(self, d, m_star, m_bh, beta=0.0, m_dark=0.0, ia=None, use=None, extra=()):
        """RMS velocities; ``extra`` adds fixed components as (kernel index, mass) pairs."""
        k = self.bank.kernels(beta)
        use = self.use if use is None else use
        s2 = m_star * k[0] + m_bh * k[1]
        if ia is not None and m_dark > 0:
            s2 = s2 + m_dark * k[2 + ia]
        for ic, mc in extra:
            s2 = s2 + mc * k[ic]
        v = np.sqrt(np.maximum(s2 * D_REF / d, 0.0))
        pm = self.bank.data["kind"] > 0
        v = np.where(pm, v / (K * d), v)
        return v[use]

    def _resid(self, p, m_bh, beta, ia, extra=()):
        d, ms = p[0], p[1] * 1e6
        b = p[2] if beta is None else beta
        md = p[-1] * 1e5 if ia is not None else 0.0
        r = (self.model(d, ms, m_bh, b, md, ia, extra=extra) - self.val) / self.err
        if self.d_prior is not None:
            r = np.append(r, (d - self.d_prior[0]) / self.d_prior[1])
        return r

    def best(self, m_bh, beta=None, ia=None, extra=()):
        """Minimise chi^2 over distance, M_star, beta (if None) and the dark mass (if ia)."""
        x0 = [5.45, 3.5] + ([0.0] if beta is None else []) + ([1.0] if ia is not None else [])
        lb = [3.0, 0.1] + ([BETAS[0]] if beta is None else []) + ([0.0] if ia is not None else [])
        ub = [8.0, 20.0] + ([BETAS[-1]] if beta is None else []) + ([50.0] if ia is not None else [])
        best = None
        starts = [x0]
        if ia is not None:
            starts = [x0[:-1] + [v] for v in (0.0, 1.0, 5.0)]
        for s in starts:
            r = least_squares(self._resid, s, bounds=(lb, ub), args=(m_bh, beta, ia, extra),
                              x_scale="jac", xtol=1e-10, ftol=1e-10)
            if best is None or r.cost < best.cost:
                best = r
        p = best.x
        out = dict(chi2=float(2 * best.cost), d=float(p[0]), m_star=float(p[1] * 1e6), m_bh=float(m_bh),
                   beta=float(p[2]) if beta is None else float(beta),
                   m_dark=float(p[-1] * 1e5) if ia is not None else 0.0,
                   a_dark_pc=float(DARK_A_PC[ia] * p[0] / D_REF) if ia is not None else None,
                   ia=ia)
        out["beta_at_bound"] = bool(beta is None and min(abs(out["beta"] - BETAS[0]),
                                                         abs(out["beta"] - BETAS[-1])) < 1e-6)
        return out

    def best_dark(self, m_bh, beta=None, extra=(), a_min_pc=0.0):
        """Best fit with a dark Plummer sphere, its scale profiled over DARK_A_PC (> a_min_pc)."""
        rows = [self.best(m_bh, beta, ia, extra) for ia in range(DARK_A_PC.size)
                if DARK_A_PC[ia] > a_min_pc]
        return min(rows, key=lambda r: r["chi2"]), rows

    @property
    def n_data(self):
        return int(self.use.sum())


def limits(mbh, chi2):
    """Best M_BH and where chi^2 rises by 1, 4, 9 above the minimum, on both sides."""
    mbh, chi2 = np.asarray(mbh, float), np.asarray(chi2, float)
    i0 = int(np.argmin(chi2))
    dchi = chi2 - chi2[i0]
    out = dict(best=float(mbh[i0]), chi2_min=float(chi2[i0]),
               delta_chi2_zero=float(dchi[0]))
    for lab, dc in (("1sigma", 1.0), ("2sigma", 4.0), ("3sigma", 9.0)):
        up = np.nonzero((np.arange(mbh.size) > i0) & (dchi >= dc))[0]
        if up.size:
            j = up[0]
            out[lab] = float(np.interp(dc, [dchi[j - 1], dchi[j]], [mbh[j - 1], mbh[j]]))
        else:
            out[lab] = None
        down = np.nonzero((np.arange(mbh.size) < i0) & (dchi >= dc))[0]
        if down.size:
            j = down[-1]
            out[lab + "_lower"] = float(np.interp(dc, [dchi[j + 1], dchi[j]], [mbh[j + 1], mbh[j]]))
        else:
            out[lab + "_lower"] = 0.0
    return out


MBH_GRID = np.concatenate([[0.0], np.geomspace(300, 1.5e5, 46)])
#: masses discussed in the text: H24's lower limit, H24's MCMC 99% bound, HB26's median
MBH_MARKS = {"none": 0.0, "H24 lower limit": 8.2e3, "H24 MCMC 99%": 2.11e4, "HB26 median": 4.5e4}


def escape_velocity(d, m_star, m_dark=0.0, a_dark_pc=None, gamma=BH25_PROFILE["gamma"],
                    r_t_pc=None):
    """Central escape speed of the cluster without the black hole (km/s).

    To infinity, or to the tidal radius r_t if given: v^2 = 2 (Phi(r_t) - Phi(0)).
    """
    pc = d * 1e3 / RAD_ARCSEC
    rpc = R_GRID * pc
    M = m_star * light_fraction(gamma)
    if m_dark > 0:
        M = M + m_dark * plummer_fraction(a_dark_pc / pc)
    f = G * M / rpc                                  # dPhi/d ln r
    phi = -_cumulative_from_outside(f) - G * M[-1] / rpc[-1]
    if r_t_pc is None:
        return math.sqrt(-2 * phi[0])
    return math.sqrt(2 * (np.interp(math.log(r_t_pc), np.log(rpc), phi) - phi[0]))


def curves(bank: Bank, fit: dict, R):
    """Continuous model RMS curves (LOS km/s, PM rad/tan mas/yr) for a best-fit dict."""
    b = fit["beta"]
    comps = [bank.lfrac, np.ones_like(R_GRID)]
    masses = [fit["m_star"], fit["m_bh"]]
    if fit.get("ia") is not None and fit["m_dark"] > 0:
        comps.append(plummer_fraction(bank.dark_a_arcsec[fit["ia"]]))
        masses.append(fit["m_dark"])
    P = [nu_sigma_r2(m, b, bank.nu_r) for m in comps]
    sig, S = project(R, P, b, bank.nu_r)
    s2 = np.tensordot(np.array(masses), S, axes=1) / sig * D_REF / fit["d"]
    v = np.sqrt(s2)
    return dict(R=np.asarray(R).tolist(), los=v[0].tolist(),
                rad=(v[1] / (K * fit["d"])).tolist(), tan=(v[2] / (K * fit["d"])).tolist())


def scan(fit: Fit, beta=None, dark=False):
    rows = [fit.best_dark(m, beta)[0] if dark else fit.best(m, beta) for m in MBH_GRID]
    return rows, limits(MBH_GRID, [r["chi2"] for r in rows])


#: compact dark masses: 0 = a point (the black hole), else Plummer scales from DARK_A_PC
COMPACT_IA = (None, 0, 3, 6, 9, 12, 15, 18)
COMPACT_M = np.concatenate([[0.0], np.geomspace(2e3, 4e5, 36)])


def compact_plane(fit: Fit, beta=None) -> dict:
    """chi^2 of a compact dark mass (scale a_c, mass M_c) on top of a free extended cluster.

    The extended dark cluster (BH25's component) is profiled over scales at
    least 4 a_c, with beta, distance and M_star free. For a_c = 0 the compact
    mass is the point mass of the black-hole scans.
    """
    a_c, chi, ext = [], [], []
    for ia in COMPACT_IA:
        a = 0.0 if ia is None else float(DARK_A_PC[ia])
        row, erow = [], []
        for mc in COMPACT_M:
            if ia is None:
                b, _ = fit.best_dark(mc, beta)
            else:
                b, _ = fit.best_dark(0.0, beta, extra=((2 + ia, mc),), a_min_pc=4 * a)
            row.append(b["chi2"])
            erow.append((b["m_dark"], b["a_dark_pc"]))
        a_c.append(a)
        chi.append(row)
        ext.append(erow)
    chi = np.array(chi)
    lim = {}
    for i, a in enumerate(a_c):
        lim[f"{a:g}"] = limits(COMPACT_M, chi[i])
    return dict(a_pc=a_c, m=COMPACT_M.tolist(), chi2=chi.tolist(), extended=ext, limits=lim)


def _fixed_dark(fit: Fit, ia: int, m_dark: float) -> float:
    """chi^2 at fixed dark mass and scale, M_BH = 0, other parameters free."""
    def resid(p):
        return (fit.model(p[0], p[1] * 1e6, 0.0, p[2], m_dark, ia) - fit.val) / fit.err
    r = least_squares(resid, [5.45, 3.5, 0.0], bounds=([3, 0.1, BETAS[0]], [8, 20, BETAS[-1]]),
                      x_scale="jac", xtol=1e-10, ftol=1e-10)
    return float(2 * r.cost)


FAMILIES = {
    # mass follows light: the black hole is the only way to change the profile's shape
    "isotropic": dict(tracer="core", beta=0.0),
    "constant beta": dict(tracer="core", beta=None),
    "constant beta, cusp tracer (gamma 0.05)": dict(tracer="cusp", beta=None),
    # with an extended dark cluster of remnants (as BH25): the baseline and its variants
    "constant beta + dark cluster": dict(tracer="core", beta=None, dark=True),
    "isotropic + dark cluster": dict(tracer="core", beta=0.0, dark=True),
    "dark cluster, d = 5.43 +- 0.05": dict(tracer="core", beta=None, dark=True, d_prior=(5.43, 0.05)),
    "dark cluster, r < 50\"": dict(tracer="core", beta=None, dark=True, r_max=50.0),
    "dark cluster, cusp tracer": dict(tracer="cusp", beta=None, dark=True),
}
BASELINE = "constant beta + dark cluster"


def run(disp: dict, verbose=True) -> dict:
    data = data_from_dispersion(disp)
    banks = {t: Bank(data, t) for t in TRACERS}
    baum = lit.BAUMGARDT_FROZEN
    out = dict(rs_arcsec=RS_ARCSEC, betas=BETAS.tolist(), dark_a_pc=DARK_A_PC.tolist(),
               mbh_grid=MBH_GRID.tolist(), data={k: np.asarray(v).tolist() for k, v in data.items()},
               families={})
    for name, kw in FAMILIES.items():
        bank = banks[kw["tracer"]]
        fit = Fit(bank, r_max=kw.get("r_max", 100.0), d_prior=kw.get("d_prior"))
        dark = kw.get("dark", False)
        rows, lim = scan(fit, kw["beta"], dark)
        b0 = rows[0]
        n_par = 2 + (kw["beta"] is None) + 2 * dark
        fam = dict(kw=dict(kw), rows=rows, limits=lim, no_bh=b0,
                   n_data=fit.n_data, dof=fit.n_data - n_par,
                   vesc0_inf=escape_velocity(b0["d"], b0["m_star"], b0["m_dark"], b0["a_dark_pc"],
                                             bank.gamma),
                   vesc0_rt=escape_velocity(b0["d"], b0["m_star"], b0["m_dark"], b0["a_dark_pc"],
                                            bank.gamma, r_t_pc=baum["rt_pc"]))
        marks = {}
        for lab, m in MBH_MARKS.items():
            r = fit.best_dark(m, kw["beta"])[0] if dark else fit.best(m, kw["beta"])
            marks[lab] = dict(fit=r, delta_chi2=r["chi2"] - lim["chi2_min"])
        fam["marks"] = marks
        out["families"][name] = fam
        if verbose:
            print(f"{name}: chi2(no BH) {b0['chi2']:.1f} for {fam['dof']} dof; d {b0['d']:.3f} kpc, "
                  f"M_star {b0['m_star']:.3e}, beta {b0['beta']:+.3f}"
                  + (f", M_dark {b0['m_dark']:.2e} at a {b0['a_dark_pc']:.2f} pc" if dark else "")
                  + f"; v_esc(0) {fam['vesc0_inf']:.1f} (to r_t {fam['vesc0_rt']:.1f}) km/s", flush=True)
            print(f"    best M_BH {lim['best']:.0f} (Delta chi2 vs none {lim['delta_chi2_zero']:.2f}); "
                  f"upper limits 1s {lim['1sigma']}, 2s {lim['2sigma']}, 3s {lim['3sigma']}; "
                  + ", ".join(f"{k}: +{v['delta_chi2']:.1f}" for k, v in marks.items() if k != "none"),
                  flush=True)
    # the dark-cluster plane at M_BH = 0: chi^2 over (a, M_dark), beta free
    fit = Fit(banks["core"])
    m_grid = np.concatenate([[0.0], np.geomspace(1e3, 2e6, 45)])
    chi = np.array([[_fixed_dark(fit, ia, md) for md in m_grid] for ia in range(DARK_A_PC.size)])
    out["dark_plane"] = dict(a_pc=DARK_A_PC.tolist(), m=m_grid.tolist(), chi2=chi.tolist(),
                             chi2_min=float(chi.min()))
    out["compact_plane"] = compact_plane(Fit(banks["core"]))
    if verbose:
        print("compact dark mass on top of the extended cluster, 3-sigma upper limits: "
              + ", ".join(f"a {k} pc: {v['3sigma']:.3g}" if v["3sigma"] else f"a {k} pc: none"
                          for k, v in out["compact_plane"]["limits"].items()), flush=True)
    # model curves for the figure (constant-beta family, core tracer)
    R = np.geomspace(0.3, 320, 120)
    out["curves"] = {
        "mass follows light": {lab: curves(banks["core"], v["fit"], R)
                               for lab, v in out["families"]["constant beta"]["marks"].items()},
        "with dark cluster": {lab: curves(banks["core"], v["fit"], R)
                              for lab, v in out["families"][BASELINE]["marks"].items()},
    }
    return out


if __name__ == "__main__":
    import json

    disp = json.loads((cfg.CACHE_DIR / "dispersion.json").read_text())
    res = run(disp)
    (cfg.CACHE_DIR / "jeans.json").write_text(json.dumps(res))
