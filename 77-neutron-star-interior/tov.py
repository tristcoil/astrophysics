"""The Tolman-Oppenheimer-Volkoff equations: from an equation of state to stars.

A non-rotating star in general relativity obeys (G = c = 1)

    dp/dr = -(epsilon + p)(m + 4 pi r^3 p) / [r (r - 2m)],   dm/dr = 4 pi r^2 epsilon.

We integrate in the pseudo-enthalpy h instead of r (Lindblom 1992): dh =
dp/(epsilon + p), so h runs from its central value h_c down to exactly 0 at the
surface and no surface-finding is needed. Alongside the star itself we carry

* the tidal perturbation y = r H'/H (Hinderer 2008; Postnikov, Prakash &
  Lattimer 2010), which gives the Love number k2 and the tidal
  deformability Lambda = (2/3) k2 (R/M)^5 that GW170817 measured;
* Hartle's (1967) frame-dragging equation, which gives the moment of inertia I
  of a slowly rotating star, and the share of I that sits in the crust
  (what glitches need);
* the baryon (rest) mass, so the binding energy M_b - M can be quoted.

Regularised variables keep every right-hand side finite at the centre:
u = r^2, w = m/r^3, psi = phi/r^5 with phi = r^4 j domega/dr, and
wb = M_b/r^3. A fixed grid of RK4 steps puts nodes exactly on every kink of
the EOS (polytrope boundaries) and on the crust-core boundary, uniform in h in
the core and cubically refined towards the surface in the crust.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numba import njit
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

from eos import EOS, MSUN_KM, eos_eval

PI = np.pi
NSTATE = 7
#: Default resolution: RK4 steps per unit of h in the core, and steps in the crust.
CORE_STEPS_PER_H = 400
CRUST_STEPS = 60
#: The integration starts this fraction of h_c below the centre (series start).
START_FRACTION = 1e-7


@njit(cache=True)
def _rhs(h, s, kind, par, ds):
    p, e, cs2, rho = eos_eval(h, kind, par)
    u = s[0]
    w = s[1]
    y = s[2]
    om = s[3]
    psi = s[4]
    wb = s[6]
    one_m = 1.0 - 2.0 * w * u  # 1 - 2m/r
    elam = 1.0 / one_m
    jt = np.exp(h) * np.sqrt(one_m)  # j up to a constant factor
    du = -2.0 * one_m / (w + 4.0 * PI * p)
    ds[0] = du
    ds[1] = du * (2.0 * PI * e - 1.5 * w) / u
    f = (1.0 - 4.0 * PI * u * (e - p)) * elam
    tid = (e + p) / cs2 if cs2 > 0.0 else 0.0
    r2q = (4.0 * PI * u * elam * (5.0 * e + 9.0 * p + tid) - 6.0 * elam
           - 4.0 * elam * elam * u * u * (w + 4.0 * PI * p) ** 2)
    ds[2] = -(y * y + y * f + r2q) * du / (2.0 * u)
    ds[3] = 0.5 * psi / jt * du
    ds[4] = du / u * (8.0 * PI * (e + p) * elam * jt * om - 2.5 * psi)
    ds[5] = 0.5 * u ** 1.5 * (e + p) * elam * jt * om * du
    ds[6] = du * (2.0 * PI * rho * np.sqrt(elam) - 1.5 * wb) / u


@njit(cache=True)
def _grid(h0, h_crust, breaks, core_per_h, ncrust):
    """Descending nodes from h0 to 0: uniform in the core, cubically refined in
    the crust, plus a node exactly on every EOS kink and on the crust-core
    boundary. Returns (nodes, index of the crust-core node; 0 if none)."""
    hc_lo = h_crust if h_crust < h0 else h0
    ncore = 0
    if h0 > hc_lo:
        ncore = max(40, int(core_per_h * (h0 - hc_lo)) + 1)
    buf = np.empty(ncore + 1 + ncrust + breaks.size + 1)
    m = 0
    for i in range(ncore + 1):
        buf[m] = h0 - (h0 - hc_lo) * i / max(ncore, 1)
        m += 1
    for i in range(ncrust):
        sfrac = (i + 1) / ncrust
        buf[m] = hc_lo * (1.0 - sfrac) ** 3
        m += 1
    for b in breaks:
        if 0.0 < b < h0:
            buf[m] = b
            m += 1
    nodes = np.sort(buf[:m])[::-1]
    keep = np.ones(nodes.size, dtype=np.bool_)
    for i in range(1, nodes.size):
        if nodes[i - 1] - nodes[i] < 1e-12 * h0:
            keep[i] = False
    nodes = nodes[keep]
    icrust = 0
    if h0 > hc_lo:
        best = 1e300
        for i in range(nodes.size):
            d = abs(nodes[i] - hc_lo)
            if d < best:
                best = d
                icrust = i
    return nodes, icrust


@njit(cache=True)
def star(hc, kind, par, h_crust, breaks, core_per_h, ncrust):
    """Integrate one star. Returns an array of
    [M, R, Lambda, k2, I, I_check, M_b, crust I fraction, r_crust, m_crust, y_R]
    with M, R, r, m in km and I in km^3 (geometric)."""
    pc, ec, cs2c, rhoc = eos_eval(hc, kind, par)
    dlt = START_FRACTION * hc
    h0 = hc - dlt
    s = np.zeros(NSTATE)
    s[0] = 3.0 * dlt / (2.0 * PI * (ec + 3.0 * pc))
    s[1] = 4.0 * PI * ec / 3.0
    s[2] = 2.0
    s[3] = 1.0
    s[4] = 16.0 * PI / 5.0 * (ec + pc) * np.exp(hc)
    s[5] = 0.0
    s[6] = 4.0 * PI * rhoc / 3.0
    nodes, icrust = _grid(h0, h_crust, breaks, core_per_h, ncrust)
    k1 = np.empty(NSTATE)
    k2 = np.empty(NSTATE)
    k3 = np.empty(NSTATE)
    k4 = np.empty(NSTATE)
    tmp = np.empty(NSTATE)
    st_crust = s.copy()
    if icrust == 0 and nodes[0] <= h_crust:
        st_crust[:] = s
    for i in range(nodes.size - 1):
        ha = nodes[i]
        hb = nodes[i + 1]
        dh = hb - ha
        _rhs(ha, s, kind, par, k1)
        for j in range(NSTATE):
            tmp[j] = s[j] + 0.5 * dh * k1[j]
        _rhs(ha + 0.5 * dh, tmp, kind, par, k2)
        for j in range(NSTATE):
            tmp[j] = s[j] + 0.5 * dh * k2[j]
        _rhs(ha + 0.5 * dh, tmp, kind, par, k3)
        for j in range(NSTATE):
            tmp[j] = s[j] + dh * k3[j]
        # evaluate k4 a hair inside the step: if hb is a kink (or the surface),
        # the EOS lookup at hb itself would use the next piece's c_s^2
        _rhs(hb - 1e-9 * dh, tmp, kind, par, k4)
        for j in range(NSTATE):
            s[j] += dh / 6.0 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j])
        if i + 1 == icrust:
            st_crust[:] = s
    u, w, y, om, psi, iint, wb = s[0], s[1], s[2], s[3], s[4], s[5], s[6]
    rr = np.sqrt(u)
    mm = w * rr ** 3
    c = mm / rr
    # a density jump at the surface (incompressible fluid) adds -4 pi R^3 e_s / M
    es = eos_eval(1e-12, kind, par)[1]
    yr = y - 4.0 * PI * rr ** 3 * es / mm
    num = 8.0 * c ** 5 / 5.0 * (1.0 - 2.0 * c) ** 2 * (2.0 + 2.0 * c * (yr - 1.0) - yr)
    den = (2.0 * c * (6.0 - 3.0 * yr + 3.0 * c * (5.0 * yr - 8.0))
           + 4.0 * c ** 3 * (13.0 - 11.0 * yr + c * (3.0 * yr - 2.0) + 2.0 * c * c * (1.0 + yr))
           + 3.0 * (1.0 - 2.0 * c) ** 2 * (2.0 - yr + 2.0 * c * (yr - 1.0))
           * np.log(1.0 - 2.0 * c))
    love = num / den
    lam = 2.0 / 3.0 * love / c ** 5
    kappa = np.sqrt(1.0 - 2.0 * c)
    jj = psi * rr ** 5 / (6.0 * kappa)
    omega = om + 2.0 * jj / rr ** 3
    inertia = jj / omega
    inertia_check = 8.0 * PI / 3.0 * iint / (kappa * omega)
    mb = wb * rr ** 3
    if icrust > 0:
        frac = (iint - st_crust[5]) / iint
        rt = np.sqrt(st_crust[0])
        mt = st_crust[1] * rt ** 3
    else:
        frac = 1.0
        rt = 0.0
        mt = 0.0
    out = np.empty(11)
    out[0] = mm
    out[1] = rr
    out[2] = lam
    out[3] = love
    out[4] = inertia
    out[5] = inertia_check
    out[6] = mb
    out[7] = frac
    out[8] = rt
    out[9] = mt
    out[10] = yr
    return out


def one_star(eos: EOS, hc: float, core_per_h: int = CORE_STEPS_PER_H,
             ncrust: int | None = None) -> np.ndarray:
    """``star`` for an EOS object, with its own crust resolution."""
    return star(hc, eos.kind, eos.par, eos.h_crust, eos.breaks, core_per_h,
                ncrust or eos.crust_steps)


@njit(cache=True)
def max_causal_h(kind, par, h_hi, cs2_max, breaks):
    """Largest h <= h_hi below which c_s^2 <= cs2_max everywhere (scan + bisection).

    Inside each piece of a piecewise polytrope c_s^2 rises with h, so its local
    maxima sit just below the kinks: those are tested too (a uniform scan alone
    can step over a sliver where c_s > c next to a kink)."""
    n = 400
    nb = 0
    for b in breaks:
        if 0.0 < b < h_hi:
            nb += 1
    pts = np.empty(n + nb)
    for i in range(n):
        pts[i] = h_hi * (i + 1) / n
    k = n
    for b in breaks:
        if 0.0 < b < h_hi:
            pts[k] = b * (1.0 - 1e-9)
            k += 1
    pts = np.sort(pts)
    prev = 1e-6
    for h in pts:
        if eos_eval(h, kind, par)[2] > cs2_max:
            lo, hi = prev, h
            for _ in range(50):
                mid = 0.5 * (lo + hi)
                if eos_eval(mid, kind, par)[2] > cs2_max:
                    hi = mid
                else:
                    lo = mid
            return lo
        prev = h
    return h_hi


def cs2_peak(eos, h_hi: float, n: int = 600) -> float:
    """Largest c_s^2 for 0 < h <= h_hi: a uniform scan plus a point just below every
    kink, where c_s^2 peaks inside each polytropic piece (see max_causal_h)."""
    b = eos.breaks[(eos.breaks > 0) & (eos.breaks < h_hi)] * (1.0 - 1e-9)
    hs = np.concatenate([np.linspace(1e-4, h_hi, n), b])
    return float(max(eos_eval(h, eos.kind, eos.par)[2] for h in hs))


# --- families of stars ----------------------------------------------------------------------

@dataclass
class Family:
    """The stable branch of an EOS, from h_c_min up to the maximum mass."""

    name: str
    hc: np.ndarray
    m: np.ndarray  # Msun
    r: np.ndarray  # km
    lam: np.ndarray
    k2: np.ndarray
    i45: np.ndarray  # 1e45 g cm^2
    mb: np.ndarray  # Msun
    crust_frac: np.ndarray
    r_crust: np.ndarray  # km (radius of the crust-core boundary)
    m_max: float
    r_at_mmax: float
    hc_mmax: float
    causal: bool  # c_s <= c up to the centre of the maximum-mass star
    hc_acausal: float

    def at_mass(self, m: float, what: str = "r") -> float:
        arr = getattr(self, what)
        if not (self.m[0] <= m <= self.m_max):
            return np.nan
        return float(np.interp(m, self.m, arr))


#: geometric km^3 -> 1e45 g cm^2 (I [g cm^2] = I [km^3] * 1e15 * c^2/G)
def _i_to_45(i_km3):
    from config import C_CGS, G_CGS
    return i_km3 * 1e15 * C_CGS**2 / G_CGS / 1e45


def family(eos: EOS, hc_min: float = 0.03, hc_max: float | None = None, n: int = 60,
           core_per_h: int = CORE_STEPS_PER_H, ncrust: int | None = None,
           refine: bool = True, extrapolate: float = 1.0, cs2_max: float = 1.0) -> Family:
    """Stars along the stable branch, the maximum mass found to ~1e-6 Msun.

    ``extrapolate`` > 1 lets central enthalpies run past the top of a table
    (continuing its last power law), as Read et al. (2009) did for the three
    tables that stop below the maximum-mass density."""
    ncrust = ncrust or eos.crust_steps
    top_h = eos.h_max * extrapolate
    hc_max = min(hc_max or top_h, top_h)
    hcs = np.geomspace(hc_min, hc_max, n)
    rows = []
    m_prev = -1.0
    imax = None
    start = 0  # first point of the stable branch
    rising = False
    for k, hc in enumerate(hcs):
        out = star(hc, eos.kind, eos.par, eos.h_crust, eos.breaks, core_per_h, ncrust)
        if not np.isfinite(out[0]):
            break
        rows.append(out)
        if k > 0:
            if out[0] > m_prev:
                rising = True
            elif rising:  # the first turnover: the end of the stable branch
                imax = k - 1
                break
            else:  # still below the minimum-mass neutron star (M falling with h_c)
                start = k
        m_prev = out[0]
    rows = np.array(rows)
    if imax is None:  # no turnover inside the EOS range: maximum at the edge
        imax = len(rows) - 1
        hc_best = hcs[imax]
    elif refine:
        lo = hcs[max(imax - 1, 0)]
        hi = hcs[min(imax + 1, len(hcs) - 1)]
        res = minimize_scalar(
            lambda x: -star(x, eos.kind, eos.par, eos.h_crust, eos.breaks,
                            core_per_h, ncrust)[0],
            bounds=(lo, hi), method="bounded", options=dict(xatol=1e-7 * hi))
        hc_best = float(res.x)
    else:
        hc_best = hcs[imax]
    top = star(hc_best, eos.kind, eos.par, eos.h_crust, eos.breaks, core_per_h, ncrust)
    keep = rows[start: imax + 1]
    hc_keep = hcs[start: imax + 1]
    if hc_best > hc_keep[-1]:
        keep = np.vstack([keep, top])
        hc_keep = np.append(hc_keep, hc_best)
    h_ac = max_causal_h(eos.kind, eos.par, max(hc_best, 1e-3) * 1.0000001, cs2_max,
                        eos.breaks)
    causal = h_ac >= hc_best
    return Family(
        name=eos.name, hc=hc_keep, m=keep[:, 0] / MSUN_KM, r=keep[:, 1], lam=keep[:, 2],
        k2=keep[:, 3], i45=_i_to_45(keep[:, 4]), mb=keep[:, 6] / MSUN_KM,
        crust_frac=keep[:, 7], r_crust=keep[:, 8], m_max=top[0] / MSUN_KM,
        r_at_mmax=top[1], hc_mmax=hc_best, causal=bool(causal), hc_acausal=float(h_ac))


def dense(fam: Family, n: int = 300) -> Family:
    """Resample a family on a dense grid of h_c with cubic splines (smooth plots,
    accurate interpolation in mass)."""
    good = np.isfinite(fam.lam) & (fam.lam > 0) & np.isfinite(fam.r)
    if good.sum() < 4:
        return fam
    if not good.all():
        fam = Family(**{k: (v[good] if isinstance(v, np.ndarray) else v)
                        for k, v in fam.__dict__.items()})
    x = np.log(fam.hc)
    xs = np.linspace(x[0], x[-1], n)
    def sp(a):
        return CubicSpline(x, a)(xs)
    m = sp(fam.m)
    # enforce monotonic mass (spline overshoot near the maximum)
    m = np.minimum(np.maximum.accumulate(m), fam.m_max)
    return Family(name=fam.name, hc=np.exp(xs), m=m, r=sp(fam.r), lam=np.exp(sp(np.log(fam.lam))),
                  k2=sp(fam.k2), i45=sp(fam.i45), mb=sp(fam.mb), crust_frac=sp(fam.crust_frac),
                  r_crust=sp(fam.r_crust), m_max=fam.m_max, r_at_mmax=fam.r_at_mmax,
                  hc_mmax=fam.hc_mmax, causal=fam.causal, hc_acausal=fam.hc_acausal)


def mass_radius_at(eos: EOS, m_target: float, **kw) -> dict:
    """Radius, Lambda, I, crust fraction of a star of given mass (Msun)."""
    fam = dense(family(eos, **kw))
    if m_target > fam.m_max:
        return dict(r=np.nan, lam=np.nan, i45=np.nan, crust_frac=np.nan)
    return {k: fam.at_mass(m_target, k) for k in ("r", "lam", "i45", "crust_frac", "r_crust",
                                                   "mb", "k2")}
