"""The LVK's default population model and its hierarchical likelihood, in numba.

Model ("BrokenPowerLaw + 2 Peaks", the default of the GWTC-4.0 and GWTC-5.0
population papers; App. B.3 of arXiv:2508.18083, App. A.3 of 2605.27226):

* primary mass:  [lambda_0 * broken power law + lambda_1 * Gaussian 1 + lambda_2 *
  Gaussian 2] x S(m1 | m1_low, delta_m1), normalised numerically. The power
  law runs from m1_low to m_high = 300 Msun with slopes alpha_1 below and
  alpha_2 above m_break; the Gaussians are left-truncated at m1_low; S is the
  "Planck taper" that switches the distribution on smoothly over delta_m1.
* mass ratio:    q^beta_q x S(m1 q | m2_low, delta_m2), normalised for each m1.
* spin magnitudes: identical, independent normals truncated to [0, 1].
* spin tilts:    zeta x (two truncated normals in cos(tilt), shared mu_t,
  sigma_t) + (1 - zeta) x isotropic.
* redshift:      merger rate per comoving volume ~ (1 + z)^kappa, so
                 p(z) = dVc/dz (1 + z)^(kappa - 1) / Z(kappa).

Likelihood (Mandel, Farr & Gair 2019, with the rate marginalised under a
1/R prior), estimated by Monte Carlo exactly as the papers describe:

    ln L = sum_i ln( mean_j  p_pop(theta_ij) / pi_PE(theta_ij) ) - N ln xi,
    xi   = (1 / N_generated) sum_found  weight_k p_pop(theta_k) / p_draw(theta_k),

with the papers' convergence rule: points where the variance of the ln L
estimator exceeds 1 are rejected (Eqs. B4-B7 of arXiv:2508.18083). The
variance estimators follow the gwpopulation package the LVK uses.

Everything the hyperparameters do not touch (ln m1, ln q, ln(1+z), the PE
prior, the draw density, Jacobians, dVc/dz) is precomputed once per sample
in ``inputs.py``; ``log_p_pop`` evaluates the rest. The normalisation Z(kappa)
cancels between the events and xi, so the choice of z_max only matters for
converting xi into a merger rate.
"""

from __future__ import annotations

import math

import numba as nb
import numpy as np

from cosmology import PLANCK15

M_HIGH = 300.0
LN_M_HIGH = math.log(M_HIGH)
SQRT2 = math.sqrt(2.0)
LOG_SQRT_2PI = 0.5 * math.log(2 * math.pi)
N_TAPER = 401            # Simpson grid across the m1 taper (odd)
N_CUM = 2001             # cumulative-integral table across the m2 taper
#: Safe fast-math: no 'nnan'/'ninf', because -inf is a legitimate log density here.
FM = {"nsz", "arcp", "contract", "afn", "reassoc"}

#: name, prior (kind, a, b), label.
PARAMS = [
    ("alpha_1", ("uniform", -4.0, 12.0), r"$\alpha_1$"),
    ("alpha_2", ("uniform", -4.0, 12.0), r"$\alpha_2$"),
    ("m_break", ("uniform", 20.0, 50.0), r"$m_{\rm break}$"),
    ("mu_1", ("uniform", 5.0, 20.0), r"$\mu_1$"),
    ("sigma_1", ("uniform", 0.0, 10.0), r"$\sigma_1$"),
    ("mu_2", ("uniform", 25.0, 60.0), r"$\mu_2$"),
    ("sigma_2", ("uniform", 0.0, 10.0), r"$\sigma_2$"),
    ("m1_low", ("triangle", 3.0, 10.0), r"$m_{1,\rm low}$"),
    ("delta_m1", ("uniform", 0.0, 10.0), r"$\delta_{m,1}$"),
    ("lambda_0", ("dirichlet", 0, 0), r"$\lambda_0$"),
    ("lambda_1", ("dirichlet", 1, 0), r"$\lambda_1$"),
    ("beta_q", ("uniform", -2.0, 7.0), r"$\beta_q$"),
    ("m2_low", ("below_m1_low", 3.0, 0.0), r"$m_{2,\rm low}$"),
    ("delta_m2", ("uniform", 0.0, 10.0), r"$\delta_{m,2}$"),
    ("mu_chi", ("uniform", 0.0, 1.0), r"$\mu_\chi$"),
    ("sigma_chi", ("uniform", 0.005, 1.0), r"$\sigma_\chi$"),
    ("mu_t", ("uniform", -1.0, 1.0), r"$\mu_t$"),
    ("sigma_t", ("uniform", 0.01, 4.0), r"$\sigma_t$"),
    ("zeta", ("uniform", 0.0, 1.0), r"$\zeta$"),
    ("kappa", ("uniform", -10.0, 10.0), r"$\kappa$"),
]
NAMES = [p[0] for p in PARAMS]
LABELS = [p[2] for p in PARAMS]
NDIM = len(PARAMS)
IDX = {n: i for i, n in enumerate(NAMES)}


def prior_transform(u: np.ndarray) -> np.ndarray:
    """Unit cube -> hyperparameters, reproducing the papers' priors exactly.

    * m1_low has density 2 (m - 3) / 49 on [3, 10] and m2_low is uniform on
      [3, m1_low]: together uniform over the triangle 3 <= m2_low <= m1_low <= 10.
    * (lambda_0, lambda_1, lambda_2) ~ Dirichlet(1, 1, 1), uniform on the simplex.
    """
    u = np.asarray(u, float)
    x = np.empty(NDIM)
    for i, (_name, (kind, a, b), _lab) in enumerate(PARAMS):
        if kind == "uniform":
            x[i] = a + (b - a) * u[i]
    i1 = IDX["m1_low"]
    x[i1] = 3.0 + 7.0 * math.sqrt(u[i1])
    x[IDX["m2_low"]] = 3.0 + (x[i1] - 3.0) * u[IDX["m2_low"]]
    l0 = 1.0 - math.sqrt(u[IDX["lambda_0"]])
    x[IDX["lambda_0"]] = l0
    x[IDX["lambda_1"]] = (1.0 - l0) * u[IDX["lambda_1"]]
    return x


def inverse_prior_transform(x: np.ndarray) -> np.ndarray:
    """Hyperparameters -> unit cube (for starting samplers at given points)."""
    x = np.asarray(x, float)
    u = np.empty(NDIM)
    for i, (_name, (kind, a, b), _lab) in enumerate(PARAMS):
        if kind == "uniform":
            u[i] = (x[i] - a) / (b - a)
    m1l = x[IDX["m1_low"]]
    u[IDX["m1_low"]] = ((m1l - 3.0) / 7.0) ** 2
    u[IDX["m2_low"]] = (x[IDX["m2_low"]] - 3.0) / max(m1l - 3.0, 1e-12)
    l0, l1 = x[IDX["lambda_0"]], x[IDX["lambda_1"]]
    u[IDX["lambda_0"]] = (1.0 - l0) ** 2
    u[IDX["lambda_1"]] = l1 / max(1.0 - l0, 1e-12)
    return u


def ln_prior_correction(x: np.ndarray) -> np.ndarray:
    """ln(published prior / prior_transform's prior), up to a constant (x: (..., NDIM)).

    prior_transform makes (m1_low, m2_low) uniform over the triangle
    3 <= m2_low <= m1_low <= 10, as the GWTC-4.0 paper's appendix on parametric
    models describes. The analyses themselves used m1_low ~ U(3, 10) and
    m2_low ~ U(3, m1_low): the GWTC-5.0 paper's prior table for this model says
    so, and the log_prior stored with every GWTC-4.0 hyperposterior sample is
    exactly const - ln(m1_low - 3). The ratio of the two densities is
    1 / (m1_low - 3); refine.py applies it.
    """
    return -np.log(np.asarray(x)[..., IDX["m1_low"]] - 3.0)


def in_prior(x: np.ndarray) -> bool:
    """Is a hyperparameter vector inside the prior's support? (The prior is flat there.)"""
    for i, (_name, (kind, a, b), _lab) in enumerate(PARAMS):
        if kind == "uniform" and not (a <= x[i] <= b):
            return False
    m1l, m2l = x[IDX["m1_low"]], x[IDX["m2_low"]]
    l0, l1 = x[IDX["lambda_0"]], x[IDX["lambda_1"]]
    return bool(3.0 <= m2l <= m1l <= 10.0 and l0 >= 0 and l1 >= 0 and l0 + l1 <= 1)


# ---------------------------------------------------------------------------
# Scalar building blocks
# ---------------------------------------------------------------------------


@nb.njit(cache=True, fastmath=FM)
def taper(m, mlow, delta):
    """Planck taper S(m | m_low, delta): 0 below m_low, 1 above m_low + delta."""
    if m <= mlow:
        return 0.0
    if delta <= 0.0 or m >= mlow + delta:
        return 1.0
    mp = m - mlow
    ex = delta / mp + delta / (mp - delta)
    if ex > 700.0:
        return 0.0
    return 1.0 / (1.0 + math.exp(ex))


@nb.njit(cache=True)
def norm_cdf(x):
    return 0.5 * math.erfc(-x / SQRT2)


@nb.njit(cache=True)
def bp_norm(a1, a2, mbreak, mlow):
    """Normalisation of the broken power law on [m_low, m_high] (paper's N)."""
    r_lo = mlow / mbreak
    r_hi = M_HIGH / mbreak
    if abs(1.0 - a1) < 1e-10:
        t1 = -math.log(r_lo)
    else:
        t1 = (1.0 - r_lo ** (1.0 - a1)) / (1.0 - a1)
    if abs(1.0 - a2) < 1e-10:
        t2 = math.log(r_hi)
    else:
        t2 = (r_hi ** (1.0 - a2) - 1.0) / (1.0 - a2)
    return mbreak * (t1 + t2)


@nb.njit(cache=True, fastmath=FM)
def mixture_m1(m, lnm, a1, a2, lnmb, mu1, s1, mu2, s2, mlow, l0, l1, lnbp, g1n, g2n):
    """lambda-weighted mixture of the three components, each normalised on [m_low, inf)."""
    if m < mlow:
        return 0.0
    bp = 0.0
    if lnm < LN_M_HIGH:
        if lnm < lnmb:
            bp = math.exp(-a1 * (lnm - lnmb) - lnbp)
        else:
            bp = math.exp(-a2 * (lnm - lnmb) - lnbp)
    g = 0.0
    u = (m - mu1) / s1
    if u * u < 1400.0:
        g += l1 * g1n * math.exp(-0.5 * u * u)
    u = (m - mu2) / s2
    if u * u < 1400.0:
        g += (1.0 - l0 - l1) * g2n * math.exp(-0.5 * u * u)
    return l0 * bp + g


@nb.njit(cache=True)
def setup(theta, zgrid_l1z, zgrid_dvdz_w):
    """Per-call constants: normalisations of m1, q, spins, tilts and z."""
    a1, a2, mbreak = theta[0], theta[1], theta[2]
    mu1, s1, mu2, s2 = theta[3], max(theta[4], 1e-3), theta[5], max(theta[6], 1e-3)
    mlow, dm1, l0, l1 = theta[7], theta[8], theta[9], theta[10]
    beta, m2low, dm2 = theta[11], theta[12], theta[13]
    muc, sc, mut, st, zeta, kappa = theta[14], theta[15], theta[16], theta[17], theta[18], theta[19]
    lnmb = math.log(mbreak)
    lnbp = math.log(bp_norm(a1, a2, mbreak, mlow))
    g1n = 1.0 / (s1 * math.sqrt(2 * math.pi) * (1.0 - norm_cdf((mlow - mu1) / s1)))
    g2n = 1.0 / (s2 * math.sqrt(2 * math.pi) * (1.0 - norm_cdf((mlow - mu2) / s2)))
    # Z_m1 = 1 - integral over the taper region of (1 - S) x mixture
    # (Simpson's rule; the integrand is smooth and vanishes at both ends)
    zdef = 0.0
    if dm1 > 0.0:
        h = dm1 / (N_TAPER - 1)
        for k in range(N_TAPER):
            m = mlow + k * h
            if m <= 0.0:
                continue
            f = (1.0 - taper(m, mlow, dm1)) * mixture_m1(m, math.log(m), a1, a2, lnmb, mu1, s1,
                                                          mu2, s2, mlow, l0, l1, lnbp, g1n, g2n)
            w = 1.0 if (k == 0 or k == N_TAPER - 1) else (4.0 if k % 2 == 1 else 2.0)
            zdef += w * f * h / 3.0
    lzm1 = math.log(max(1.0 - zdef, 1e-300))
    # q normalisation: C(x) = int_{m2low}^{x} m2^beta S(m2) dm2 tabulated over the
    # m2 taper (trapezoid on N_CUM points); its log is interpolated linearly,
    # which follows the taper's near-exponential rise
    cgrid = np.zeros(N_CUM)
    lncgrid = np.full(N_CUM, -np.inf)
    if dm2 > 0.0:
        h = dm2 / (N_CUM - 1)
        prev = 0.0
        fa = 0.0
        for k in range(1, N_CUM):
            m_b = m2low + k * h
            fb = math.exp(beta * math.log(m_b)) * taper(m_b, m2low, dm2)
            prev += 0.5 * (fa + fb) * h
            cgrid[k] = prev
            if prev > 0.0:
                lncgrid[k] = math.log(prev)
            fa = fb
    # spin magnitudes: normal truncated to [0, 1]
    lnorm_chi = -math.log(sc) - LOG_SQRT_2PI - math.log(
        norm_cdf((1.0 - muc) / sc) - norm_cdf(-muc / sc))
    # tilts: normal truncated to [-1, 1]
    norm_t = 1.0 / (st * math.sqrt(2 * math.pi) * (norm_cdf((1.0 - mut) / st)
                                                     - norm_cdf((-1.0 - mut) / st)))
    # redshift: Z(kappa) = int dVc/dz (1+z)^(kappa-1) dz  (weights include dz, Gpc^3)
    zk = 0.0
    for k in range(zgrid_l1z.size):
        zk += zgrid_dvdz_w[k] * math.exp((kappa - 1.0) * zgrid_l1z[k])
    # fast mass-ratio normalisation for m1 above the m2 taper (see log_p_pop):
    # norm(m1) = rb * qn_a + 1 / (beta + 1),  rb = (top / m1)^(beta + 1)
    bp1 = beta + 1.0
    top = m2low + dm2
    ln_top = math.log(top)
    c_top = cgrid[N_CUM - 1] if dm2 > 0.0 else 0.0
    inv_bp1 = 1.0 / bp1 if abs(bp1) >= 1e-4 else 0.0
    qn_a = c_top * math.exp(-bp1 * ln_top) - inv_bp1
    return (a1, a2, lnmb, mu1, s1, mu2, s2, mlow, dm1, l0, l1, lnbp, g1n, g2n, lzm1,
            beta, m2low, dm2, cgrid, muc, sc, lnorm_chi, mut, st, zeta, norm_t, kappa,
            math.log(zk), bp1, top, ln_top, c_top, inv_bp1, qn_a,
            zeta * norm_t * norm_t, 0.25 * (1.0 - zeta),
            2.0 * lnorm_chi - lzm1 - math.log(zk), lncgrid)


@nb.njit(cache=True, fastmath=FM)
def _q_norm(m1, lnm1, c):
    """norm(m1) = int_0^1 q^beta S(m1 q | m2_low, delta_m2) dq."""
    beta, m2low, dm2, cgrid = c[15], c[16], c[17], c[18]
    bp1, top, ln_top, c_top, inv_bp1, qn_a = c[28], c[29], c[30], c[31], c[32], c[33]
    if m1 > top:
        if inv_bp1 != 0.0:                      # the usual case: one exp
            return math.exp(bp1 * (ln_top - lnm1)) * qn_a + inv_bp1
        # beta + 1 ~ 0: m1^-(beta+1) C(top) + (1 - (top/m1)^(beta+1)) / (beta+1)
        lr = ln_top - lnm1
        tail = -lr if abs(bp1) < 1e-12 else -math.expm1(bp1 * lr) / bp1
        return c_top * math.exp(-bp1 * lnm1) + tail
    # m1 inside the m2 taper: m1^-(beta+1) C(m1)
    if dm2 <= 0.0:
        return 0.0
    lncgrid = c[37]
    t = (m1 - m2low) / dm2 * (N_CUM - 1)
    k = int(t)
    if k < 0:
        return 0.0
    if k >= N_CUM - 1:
        return cgrid[N_CUM - 1] * math.exp(-bp1 * lnm1)
    fr = t - k
    if cgrid[k] > 0.0:
        return math.exp(lncgrid[k] * (1.0 - fr) + lncgrid[k + 1] * fr - bp1 * lnm1)
    return cgrid[k + 1] * fr * math.exp(-bp1 * lnm1)


@nb.njit(cache=True, fastmath=FM)
def _pop_parts(m1, lnm1, q, lnq, a_1, a_2, ct1, ct2, l1z, c):
    """(product, log_rest): ln p = ln(product) + log_rest, with product <= 0 meaning p = 0.

    Splitting this way costs one log (for ln p) or one exp (for p) per sample.
    """
    mlow, dm1 = c[7], c[8]
    if q > 1.0 or m1 <= mlow:
        return 0.0, 0.0
    m2 = q * m1
    m2low, dm2 = c[16], c[17]
    if m2 <= m2low:
        return 0.0, 0.0
    f = mixture_m1(m1, lnm1, c[0], c[1], c[2], c[3], c[4], c[5], c[6], mlow, c[9], c[10],
                   c[11], c[12], c[13])
    s = taper(m1, mlow, dm1)
    s2 = taper(m2, m2low, dm2)
    qn = _q_norm(m1, lnm1, c)
    if qn <= 0.0:
        return 0.0, 0.0
    muc, sc, mut, st = c[19], c[20], c[22], c[23]
    u = (ct1 - mut) / st
    v = (ct2 - mut) / st
    tilt = c[34] * math.exp(-0.5 * (u * u + v * v)) + c[35]
    u = (a_1 - muc) / sc
    v = (a_2 - muc) / sc
    rest = c[15] * lnq - 0.5 * (u * u + v * v) + c[26] * l1z + c[36]
    return f * s * s2 * tilt / qn, rest


@nb.njit(cache=True, fastmath=FM)
def log_p_pop(m1, lnm1, q, lnq, a_1, a_2, ct1, ct2, l1z, c):
    """ln p(m1) + ln p(q|m1) + ln p(spins) + kappa ln(1+z) - ln Z(kappa).

    The remaining redshift factors, dVc/dz (1+z)^-1, depend on no
    hyperparameter and are added by the caller (see ``inputs.py``).
    """
    prod, rest = _pop_parts(m1, lnm1, q, lnq, a_1, a_2, ct1, ct2, l1z, c)
    if prod <= 0.0:
        return -np.inf
    return math.log(prod) + rest


@nb.njit(parallel=True, cache=True, fastmath=FM)
def event_sums(m1, lnm1, q, lnq, a_1, a_2, ct1, ct2, l1z, base, offsets, c):
    """Per event: max ln w, sum exp(ln w - max), sum exp(2 (ln w - max))."""
    n_ev = offsets.size - 1
    out = np.empty((n_ev, 3))
    for i in nb.prange(n_ev):
        a, b = offsets[i], offsets[i + 1]
        lw = np.empty(b - a)
        mx = -np.inf
        for j in range(a, b):
            v = log_p_pop(m1[j], lnm1[j], q[j], lnq[j], a_1[j], a_2[j], ct1[j], ct2[j],
                          l1z[j], c) + base[j]
            lw[j - a] = v
            if v > mx:
                mx = v
        s1 = 0.0
        s2 = 0.0
        if mx > -np.inf:
            for k in range(b - a):
                if lw[k] > -np.inf:
                    e = math.exp(lw[k] - mx)
                    s1 += e
                    s2 += e * e
        out[i, 0] = mx
        out[i, 1] = s1
        out[i, 2] = s2
    return out


@nb.njit(parallel=True, cache=True, fastmath=FM)
def add_event_weights(m1, lnm1, q, lnq, a_1, a_2, ct1, ct2, l1z, base, offsets, c, out):
    """Add each sample's weight p_pop / pi_PE, normalised within its event, to ``out``.

    Averaged over the hyperposterior these are the weights that replace the default
    prior of an event's samples by the fitted population (analysis.population_informed)."""
    for i in nb.prange(offsets.size - 1):
        a, b = offsets[i], offsets[i + 1]
        lw = np.empty(b - a)
        mx = -np.inf
        for j in range(a, b):
            v = log_p_pop(m1[j], lnm1[j], q[j], lnq[j], a_1[j], a_2[j], ct1[j], ct2[j],
                          l1z[j], c) + base[j]
            lw[j - a] = v
            if v > mx:
                mx = v
        if mx == -np.inf:
            continue
        s = 0.0
        for k in range(b - a):
            if lw[k] > -np.inf:
                s += math.exp(lw[k] - mx)
        for k in range(b - a):
            if lw[k] > -np.inf:
                out[a + k] += math.exp(lw[k] - mx) / s


@nb.njit(cache=True, fastmath=FM)
def _block_sums(m1, lnm1, q, lnq, a_1, a_2, ct1, ct2, l1z, base, c, a, b):
    t1 = 0.0
    t2 = 0.0
    for j in range(a, b):
        prod, rest = _pop_parts(m1[j], lnm1[j], q[j], lnq[j], a_1[j], a_2[j], ct1[j], ct2[j],
                                l1z[j], c)
        if prod > 0.0:
            e = prod * math.exp(rest + base[j])
            t1 += e
            t2 += e * e
    return t1, t2


@nb.njit(parallel=True, cache=True)
def injection_sums(m1, lnm1, q, lnq, a_1, a_2, ct1, ct2, l1z, base, c, nblk):
    """Sums of w and w^2 over found injections (w = p_pop / p_draw x weight)."""
    n = m1.size
    out = np.zeros((nblk, 2))
    step = (n + nblk - 1) // nblk
    for blk in nb.prange(nblk):
        t1, t2 = _block_sums(m1, lnm1, q, lnq, a_1, a_2, ct1, ct2, l1z, base, c,
                             blk * step, min(n, blk * step + step))
        out[blk, 0] = t1
        out[blk, 1] = t2
    return out[:, 0].sum(), out[:, 1].sum()


@nb.njit(parallel=True, cache=True, fastmath=FM)
def log_p_pop_many(m1, lnm1, q, lnq, a_1, a_2, ct1, ct2, l1z, base, c):
    """log_p_pop + base for every sample (used for reweighting and checks)."""
    out = np.empty(m1.size)
    for j in nb.prange(m1.size):
        out[j] = log_p_pop(m1[j], lnm1[j], q[j], lnq[j], a_1[j], a_2[j], ct1[j], ct2[j],
                           l1z[j], c) + base[j]
    return out


# ---------------------------------------------------------------------------
# Densities on grids (for plots and population summaries)
# ---------------------------------------------------------------------------


@nb.njit(cache=True)
def p_m1_grid(m, c):
    """p(m1 | Lambda), normalised, on an array of masses."""
    mlow, dm1, lzm1 = c[7], c[8], c[14]
    out = np.zeros(m.size)
    for k in range(m.size):
        s = taper(m[k], mlow, dm1)
        if s > 0.0:
            out[k] = s * mixture_m1(m[k], math.log(m[k]), c[0], c[1], c[2], c[3], c[4], c[5],
                                    c[6], mlow, c[9], c[10], c[11], c[12], c[13]) * math.exp(-lzm1)
    return out


@nb.njit(cache=True)
def log_p_q_given_m1(q, m1, c):
    """ln p(q | m1, Lambda) = beta ln q + ln S(m1 q) - ln norm(m1), on an array of q."""
    beta, m2low, dm2 = c[15], c[16], c[17]
    lnm1 = math.log(m1)
    lnorm = _ln_qnorm(m1, lnm1, c)
    out = np.full(q.size, -np.inf)
    for k in range(q.size):
        if 0.0 < q[k] <= 1.0:
            s = taper(q[k] * m1, m2low, dm2)
            if s > 0.0:
                out[k] = beta * math.log(q[k]) + math.log(s) - lnorm
    return out


@nb.njit(cache=True)
def _ln_qnorm(m1, lnm1, c):
    qn = _q_norm(m1, lnm1, c)
    return math.log(qn) if qn > 0 else -np.inf


def spin_magnitude_pdf(a: np.ndarray, theta: np.ndarray) -> np.ndarray:
    from scipy.stats import truncnorm
    mu, sig = theta[IDX["mu_chi"]], theta[IDX["sigma_chi"]]
    return truncnorm.pdf(a, (0 - mu) / sig, (1 - mu) / sig, loc=mu, scale=sig)


def tilt_pdf(ct: np.ndarray, theta: np.ndarray) -> np.ndarray:
    """Marginal p(cos t) of one component."""
    from scipy.stats import truncnorm
    mu, sig, zeta = theta[IDX["mu_t"]], theta[IDX["sigma_t"]], theta[IDX["zeta"]]
    return zeta * truncnorm.pdf(ct, (-1 - mu) / sig, (1 - mu) / sig, loc=mu, scale=sig) \
        + (1 - zeta) / 2


# ---------------------------------------------------------------------------
# Data containers and the likelihood
# ---------------------------------------------------------------------------


class Samples:
    """Flattened per-sample arrays the kernels need (see ``inputs.py``)."""

    FIELDS = ("m1", "lnm1", "q", "lnq", "a1", "a2", "ct1", "ct2", "l1z", "base")

    def __init__(self, offsets=None, **arrs):
        for f in self.FIELDS:
            setattr(self, f, np.ascontiguousarray(arrs[f], dtype=np.float64))
        self.n = self.m1.size
        self.offsets = np.ascontiguousarray(
            offsets if offsets is not None else np.array([0, self.n]), dtype=np.int64)

    def args(self):
        return tuple(getattr(self, f) for f in self.FIELDS)


class ZGrid:
    """Quadrature for Z(kappa) = int_0^zmax dVc/dz (1+z)^(kappa-1) dz, in Gpc^3."""

    def __init__(self, z_max: float, n: int = 2001):
        z = np.linspace(0.0, z_max, n)
        w = np.full(n, z[1] - z[0])
        w[0] = w[-1] = 0.5 * (z[1] - z[0])
        self.z_max = z_max
        self.z = z
        self.l1z = np.log1p(z)
        self.dvdz_w = PLANCK15.dvc_dz(z) * 1e-9 * w

    def norm(self, kappa: float) -> float:
        return float(np.sum(self.dvdz_w * np.exp((kappa - 1.0) * self.l1z)))


class HierarchicalLikelihood:
    """ln L(Lambda) and the variance of its Monte Carlo estimate.

    ``pe`` and ``inj`` are ``Samples`` whose ``base`` already holds every
    hyperparameter-independent factor of ln(p_pop / pi_PE) and
    ln(weight p_pop / p_draw) respectively.
    """

    def __init__(self, pe: Samples, inj: Samples, n_draw: float, zgrid: ZGrid,
                 analysis_time_yr: float, max_variance: float = 1.0, nblk: int = 512):
        self.pe, self.inj, self.n_draw, self.zgrid = pe, inj, float(n_draw), zgrid
        self.time_yr = analysis_time_yr
        self.n_events = pe.offsets.size - 1
        self.n_per_event = np.diff(pe.offsets).astype(float)
        self.max_variance = max_variance
        self.nblk = nblk
        self.calls = 0

    def constants(self, theta):
        return setup(np.asarray(theta, float), self.zgrid.l1z, self.zgrid.dvdz_w)

    def terms(self, theta: np.ndarray) -> dict:
        c = self.constants(theta)
        ev = event_sums(*self.pe.args(), self.pe.offsets, c)
        s1, s2 = injection_sums(*self.inj.args(), c, self.nblk)
        self.calls += 1
        n = self.n_per_event
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            mean_w = ev[:, 1] / n
            ln_li = ev[:, 0] + np.log(mean_w)
            var_ev = (ev[:, 2] / n / mean_w ** 2 - 1.0) / n
            neff_ev = ev[:, 1] ** 2 / ev[:, 2]
            nd = self.n_draw
            # numpy floats: an extreme population overflows to inf (then fails the variance
            # rule) instead of raising OverflowError as Python floats do
            xi = np.float64(s1) / nd
            var_xi = (np.float64(s2) / nd ** 2 - xi ** 2 / nd) / xi ** 2
            neff_inj = 1.0 / var_xi
            nobs = self.n_events
            lnl = float(np.sum(ln_li) - nobs * np.log(xi))
            variance = float(np.sum(var_ev) + nobs ** 2 * var_xi)
        return {"lnl": lnl, "variance": variance, "ln_li": ln_li, "var_ev": var_ev,
                "neff_ev": neff_ev, "xi": float(xi), "var_xi": float(var_xi),
                "neff_inj": float(neff_inj), "ln_z": float(c[27])}

    def __call__(self, theta: np.ndarray) -> float:
        t = self.terms(theta)
        if not np.isfinite(t["lnl"]) or not (t["variance"] < self.max_variance):
            return -1e300
        return t["lnl"]

    def rate_samples(self, theta: np.ndarray, rng: np.random.Generator, n: int = 1,
                     z_ref: float = 0.2) -> np.ndarray:
        """Merger-rate density at z_ref (Gpc^-3 yr^-1), drawn given Lambda.

        With a 1/R prior the expected number of mergers N_exp (out to z_max,
        during the analysis time) has posterior Gamma(N_obs, 1) / xi.
        """
        t = self.terms(theta)
        kappa = theta[IDX["kappa"]]
        n_exp = rng.gamma(self.n_events, 1.0, size=n) / t["xi"]
        r0 = n_exp / (self.time_yr * self.zgrid.norm(kappa))
        return r0 * (1.0 + z_ref) ** kappa
