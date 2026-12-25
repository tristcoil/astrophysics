"""GW170817: what the tidal signal says about neutron-star matter.

As two neutron stars spiral together each raises a tide on the other. Tides
take energy out of the orbit, so the last few hundred cycles before merger
speed up slightly compared with two black holes. The gravitational waves
measure one combination of the two stars' tidal deformabilities very well,

    Lambda_tilde = (16/13) [(m1 + 12 m2) m1^4 Lambda1 + (m2 + 12 m1) m2^4 Lambda2] / (m1 + m2)^5,

where Lambda = (2/3) k2 (R c^2 / G M)^5 is large for big, fluffy stars and small
for compact ones. The chirp mass Mc = (m1 m2)^(3/5) / (m1 + m2)^(1/5) is measured
to 1e-4, but the mass ratio q = m2/m1 only loosely, so at fixed Mc an
equation of state predicts a curve Lambda_tilde(q), and the data give a
density in (q, Lambda_tilde).

LIGO/Virgo sampled with priors uniform in Lambda1 and Lambda2 (0-5000) and in
the component masses. A uniform prior on two Lambdas is *not* uniform in
Lambda_tilde: it disfavours small values. We divide it out exactly, which is
also how LIGO/Virgo obtained their flat-prior result Lambda_tilde <= 720.

Data: the low-spin (|chi| <= 0.05) IMRPhenomPv2_NRTidal posterior samples of
the GW170817 properties paper (LIGO-P1800061; Abbott et al. 2019, PRX 9,
011001), with their GWTC-1 counterparts (LIGO-P1800370), whose *prior*
samples let us check the prior we divide out.
"""

from __future__ import annotations

import gzip

import h5py
import numpy as np
import pandas as pd
from numba import njit
from scipy.signal import fftconvolve

import config as cfg

GW_DIR = cfg.RAW_DIR / "gw"
LAMBDA_PRIOR_MAX = 5000.0
#: Geocentric redshift of NGC 4993 that LIGO/Virgo used for source-frame masses
#: (MUSE heliocentric 0.0098 -> geocentric 0.0099; Abbott et al. 2019, Sec. II).
Z_NGC4993 = 0.0099
#: KDE grid in (q, Lambda_tilde).
Q_MIN, LT_MAX = 0.4, 3000.0
GRID_NQ, GRID_NL = 241, 601


# --- formulae -------------------------------------------------------------------------------

def chirp_mass(m1, m2):
    return (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2


def masses_from_mc_q(mc, q):
    m1 = mc * (1.0 + q) ** 0.2 * q ** -0.6
    return m1, q * m1


def lambda_tilde(m1, m2, l1, l2):
    mt = m1 + m2
    return 16.0 / 13.0 * ((m1 + 12 * m2) * m1**4 * l1 + (m2 + 12 * m1) * m2**4 * l2) / mt**5


def lt_coefficients(q):
    """Lambda_tilde = a(q) Lambda1 + b(q) Lambda2 (independent of the total mass)."""
    m1, m2 = 1.0, np.asarray(q, dtype=float)
    mt = m1 + m2
    return (16.0 / 13.0 * (m1 + 12 * m2) * m1**4 / mt**5,
            16.0 / 13.0 * (m2 + 12 * m1) * m2**4 / mt**5)


def trapezoid_prior(lt, q, lmax: float = LAMBDA_PRIOR_MAX):
    """Density of Lambda_tilde at fixed q when Lambda1, Lambda2 ~ U(0, lmax):
    the distribution of a X + b Y for two uniform variables, a trapezoid."""
    a, b = lt_coefficients(q)
    lt = np.asarray(lt, dtype=float)
    width = np.minimum(a * lmax, lt) - np.maximum(0.0, lt - b * lmax)
    return np.clip(width, 0.0, None) / (a * b * lmax**2)


# --- samples --------------------------------------------------------------------------------

def load_pe(spin: str = "low") -> pd.DataFrame:
    path = GW_DIR / "P1800061" / f"{spin}_spin_PhenomPNRT_posterior_samples.dat.gz"
    with gzip.open(path, "rt") as f:
        df = pd.read_csv(f, sep=r"\s+")
    return _derived(df)


def load_gwtc1(kind: str = "posterior", spin: str = "low") -> pd.DataFrame:
    with h5py.File(GW_DIR / "P1800370" / "GW170817_GWTC-1.hdf5", "r") as f:
        arr = f[f"IMRPhenomPv2NRT_{spin}Spin_{kind}"][()]
    return _derived(pd.DataFrame({k: arr[k] for k in arr.dtype.names}))


def _derived(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["z"] = Z_NGC4993
    df["m1"] = df["m1_detector_frame_Msun"] / (1 + df["z"])
    df["m2"] = df["m2_detector_frame_Msun"] / (1 + df["z"])
    df["mc_det"] = chirp_mass(df["m1_detector_frame_Msun"], df["m2_detector_frame_Msun"])
    df["mc"] = chirp_mass(df["m1"], df["m2"])
    df["q"] = df["m2"] / df["m1"]
    df["lam_tilde"] = lambda_tilde(df["m1"], df["m2"], df["lambda1"], df["lambda2"])
    df["prior_lam_tilde"] = trapezoid_prior(df["lam_tilde"].to_numpy(), df["q"].to_numpy())
    return df


def hpd_interval(x, w, prob=0.9):
    """Shortest interval holding `prob` of the weighted sample."""
    order = np.argsort(x)
    x, w = x[order], w[order] / w.sum()
    cw = np.cumsum(w)
    best = (x[0], x[-1])
    j = 0
    for i in range(len(x)):
        while j < len(x) and cw[j] - (cw[i] - w[i]) < prob:
            j += 1
        if j >= len(x):
            break
        if x[j] - x[i] < best[1] - best[0]:
            best = (x[i], x[j])
    return best


def marginal_prior(lt, q_prior):
    """The Lambda_tilde prior marginalised over the sampling prior's mass ratios
    (what dividing 'a histogram of the posterior by a histogram of the prior',
    as LIGO/Virgo did, amounts to)."""
    lt = np.atleast_1d(lt)
    return np.array([trapezoid_prior(np.full(q_prior.size, x), q_prior).mean() for x in lt])


def lambda_tilde_summary(df: pd.DataFrame, q_prior: np.ndarray | None = None) -> dict:
    """Lambda_tilde three ways: as sampled (uniform Lambda1, Lambda2), flat in
    Lambda_tilde the LIGO/Virgo way (prior marginalised over all mass ratios),
    and flat in Lambda_tilde at each mass ratio (what our 2-D likelihood does)."""
    if q_prior is None:
        q_prior = load_gwtc1("prior", "low")["q"].to_numpy()
    lt = df["lam_tilde"].to_numpy()
    out = {}
    for name, w in (("uniform_lambdas", np.ones(len(lt))),
                    ("flat_marginal_lvk", 1.0 / marginal_prior(lt, q_prior)),
                    ("flat_given_q", 1.0 / df["prior_lam_tilde"].to_numpy())):
        w = w / w.sum()
        order = np.argsort(lt)
        cw = np.cumsum(w[order])
        q05, med, q95 = (float(np.interp(p, cw, lt[order])) for p in (0.05, 0.5, 0.95))
        up90 = float(np.interp(0.9, cw, lt[order]))
        lo, hi = hpd_interval(lt, w, 0.9)
        out[name] = dict(median=med, upper90=up90, sym90=(q05, q95), hpd90=(float(lo), float(hi)),
                         n_eff=float(1 / np.sum(w**2)))
    return out


# --- likelihood ------------------------------------------------------------------------------

@njit(cache=True)
def _bilinear(x, y, x0, dx, y0, dy, grid):
    nx, ny = grid.shape
    out = np.zeros(x.size)
    for k in range(x.size):
        fx = (x[k] - x0) / dx
        fy = (y[k] - y0) / dy
        if fx < 0.0 or fy < 0.0 or fx > nx - 1 or fy > ny - 1:
            continue
        i = min(int(fx), nx - 2)
        j = min(int(fy), ny - 2)
        ax = fx - i
        ay = fy - j
        out[k] = ((1 - ax) * (1 - ay) * grid[i, j] + ax * (1 - ay) * grid[i + 1, j]
                  + (1 - ax) * ay * grid[i, j + 1] + ax * ay * grid[i + 1, j + 1])
    return out


class GWLikelihood:
    """Posterior density in (q, Lambda_tilde) divided by the sampling prior.

    The density is a Gaussian KDE (Scott bandwidth, full covariance) with the
    samples reflected at q = 1 and Lambda_tilde = 0 so the edges are not
    under-weighted. Dividing by the trapezoid prior turns the posterior into
    the likelihood (up to a constant); the component-mass prior is the same
    shape as our population prior (uniform masses) and cancels.
    """

    def __init__(self, df: pd.DataFrame | None = None, bw_factor: float = 1.0):
        df = load_pe("low") if df is None else df
        self.mc = float(np.median(df["mc"]))
        q = df["q"].to_numpy()
        lt = df["lam_tilde"].to_numpy()
        cov = np.cov(np.vstack([q, lt]))
        n = len(q)
        bw = cov * (n ** (-1.0 / 6.0) * bw_factor) ** 2
        self.bandwidth = bw
        # reflect at q = 1 and at Lambda_tilde = 0
        qs = np.concatenate([q, 2 - q, q, 2 - q])
        ls = np.concatenate([lt, lt, -lt, -lt])
        self.q_axis = np.linspace(Q_MIN, 1.0, GRID_NQ)
        self.l_axis = np.linspace(0.0, LT_MAX, GRID_NL)
        dq = self.q_axis[1] - self.q_axis[0]
        dl = self.l_axis[1] - self.l_axis[0]
        # bin on an extended grid, convolve, then cut back
        sq, sl = np.sqrt(np.diag(bw))
        kq, kl = int(np.ceil(5 * sq / dq)), int(np.ceil(5 * sl / dl))
        qe = np.arange(-kq, GRID_NQ + kq) * dq + Q_MIN
        le = np.arange(-kl, GRID_NL + kl) * dl
        hist, _, _ = np.histogram2d(qs, ls, bins=[np.append(qe - dq / 2, qe[-1] + dq / 2),
                                                  np.append(le - dl / 2, le[-1] + dl / 2)])
        gx = np.arange(-kq, kq + 1) * dq
        gy = np.arange(-kl, kl + 1) * dl
        X, Y = np.meshgrid(gx, gy, indexing="ij")
        inv = np.linalg.inv(bw)
        ker = np.exp(-0.5 * (inv[0, 0] * X**2 + 2 * inv[0, 1] * X * Y + inv[1, 1] * Y**2))
        dens = fftconvolve(hist, ker / ker.sum(), mode="same")[kq:kq + GRID_NQ, kl:kl + GRID_NL]
        dens = np.clip(dens, 0, None) / (n * dq * dl)
        self.post_grid = dens
        # likelihood grid: divide by the trapezoid prior (floored where it vanishes)
        Q, L = np.meshgrid(self.q_axis, self.l_axis, indexing="ij")
        prior = trapezoid_prior(L, Q)
        floor = trapezoid_prior(np.full_like(Q, 5.0), Q)  # Lambda_tilde = 5
        self.like_grid = dens / np.maximum(prior, floor)
        self.q_eval = np.linspace(Q_MIN, 1.0, 301)

    def like(self, q, lt):
        q = np.asarray(q, dtype=float).ravel()
        lt = np.asarray(lt, dtype=float).ravel()
        return _bilinear(q, lt, self.q_axis[0], self.q_axis[1] - self.q_axis[0],
                         self.l_axis[0], self.l_axis[1] - self.l_axis[0], self.like_grid)

    def curve(self, m_arr, lam_arr, m_max):
        """Lambda_tilde(q) along our q grid for a family (arrays ascending in M)."""
        m1, m2 = masses_from_mc_q(self.mc, self.q_eval)
        ok = (m1 <= m_max) & (m2 >= m_arr[0])
        ll = np.log(lam_arr)
        l1 = np.exp(np.interp(m1, m_arr, ll))
        l2 = np.exp(np.interp(m2, m_arr, ll))
        return self.q_eval, lambda_tilde(m1, m2, l1, l2), ok

    def loglike(self, m_arr, lam_arr, m_max) -> float:
        q, lt, ok = self.curve(m_arr, lam_arr, m_max)
        if not ok.any():
            return -np.inf
        f = np.where(ok, self.like(q, lt), 0.0)
        val = np.trapezoid(f, q)
        return float(np.log(val)) if val > 0 else -np.inf


# --- LIGO/Virgo's own EOS inference, rebuilt ----------------------------------------------------

def lvk_parametrized(maxmass: bool = True) -> pd.DataFrame:
    tag = "maxmass" if maxmass else "nomaxmass"
    d = GW_DIR / "P1800115"
    eos = pd.read_csv(d / f"Parametrized-EoS_{tag}_EoS_samples.dat", sep=r"\s+", comment=None)
    post = pd.read_csv(d / f"Parametrized-EoS_{tag}_posterior_samples.dat", sep=r"\s+")
    eos.columns = [c.lstrip("#").strip() for c in eos.columns]
    post.columns = [c.lstrip("#").strip() for c in post.columns]
    # header lines start with '# ' so pandas reads '#' as a column name: drop it
    eos = _fix_hash(eos)
    post = _fix_hash(post)
    return pd.concat([eos, post], axis=1)


def _fix_hash(df: pd.DataFrame) -> pd.DataFrame:
    if df.columns[0] == "":
        names = list(df.columns[1:])
        df = df.iloc[:, :-1]
        df.columns = names
    return df


if __name__ == "__main__":
    for spin in ("low", "high"):
        df = load_pe(spin)
        s = lambda_tilde_summary(df)
        print(f"{spin} spin: {len(df)} samples, Mc_det {df['mc_det'].median():.5f}, "
              f"Mc_src {df['mc'].median():.5f}, z {df['z'].median():.4f}")
        for k, v in s.items():
            print(f"   {k:18s} median {v['median']:5.0f}  90% upper {v['upper90']:5.0f}  "
                  f"5-95% {v['sym90'][0]:4.0f}-{v['sym90'][1]:4.0f}  "
                  f"90% HPD {v['hpd90'][0]:4.0f}-{v['hpd90'][1]:4.0f}  n_eff {v['n_eff']:.0f}")


def lvk_eos_check(maxmass: bool = True, n: int | None = None, seed: int = cfg.SEED) -> pd.DataFrame:
    """Rebuild LIGO/Virgo's spectral EOS samples (Abbott et al. 2018, PRL 121,
    161101) with our spectral EOS and TOV solver: each row's four gamma
    coefficients and two central pressures must give back its masses, radii
    and tidal deformabilities."""
    import eos as E
    import tov

    df = lvk_parametrized(maxmass)
    if n is not None and n < len(df):
        df = df.sample(n=n, random_state=seed).reset_index(drop=True)
    rows = []
    for _, row in df.iterrows():
        gam = [row["gamma0"], row["gamma1"], row["gamma2"], row["gamma3"]]
        e = E.make_spectral(gam)
        lp = np.log(e.meta["p"])
        lh = np.log(e.meta["h"])
        out = {}
        for k in (1, 2):
            pc = row[f"log_central_pressure{k}_cgs"] * E.P_CGS_TO_KM  # linear, despite the name
            hc = float(np.exp(np.interp(np.log(pc), lp, lh)))
            s = tov.one_star(e, hc)
            out[f"m{k}"] = s[0] / E.MSUN_KM
            out[f"r{k}"] = s[1]
            out[f"lam{k}"] = s[2]
        rows.append(out)
    ours = pd.DataFrame(rows)
    res = pd.concat([df.reset_index(drop=True), ours], axis=1)
    for k in (1, 2):
        res[f"dm{k}_pct"] = 100 * (res[f"m{k}"] / res[f"m{k}_source_frame_Msun"] - 1)
        res[f"dr{k}_km"] = res[f"r{k}"] - res[f"Radius{k}_km"]
        res[f"dlam{k}_pct"] = 100 * (res[f"lam{k}"] / res[f"Lambda{k}"] - 1)
    return res
