"""Parameter estimation: what the waveform says about the binary.

Bayes' theorem with the standard gravitational-wave likelihood. If the noise
is stationary and Gaussian with PSD S(f), the probability of the data d given
a signal model h(theta) is::

    ln L(theta) = sum_detectors [ <d, h> - <h, h> / 2 ] + const

The posterior is that likelihood times a prior, explored with dynesty's nested
sampler. Model: TaylorF2 with aligned spins and 5PN + 6PN tides, the "TaylorF2"
of the GW170817 papers (Abbott et al. 2019, PRX 9, 011001), 23 Hz to f_ISCO.

Priors, as in those papers' "low-spin" analyses:
- component masses uniform (detector frame), chirp mass 1.18-1.22 Msun;
- aligned spin components |chi| <= 0.05 distributed as the projection of an
  isotropic spin with uniform magnitude, p(chi_z) = -ln(|chi_z|/0.05)/0.1;
- tidal deformabilities Lambda1, Lambda2 uniform in [0, 5000];
- distance uniform in volume (p ~ d^2), 1-75 Mpc;
- orientation isotropic (uniform in cos iota) and polarization uniform;
- sky position either fixed to the kilonova AT 2017gfo ("known position") or
  isotropic (to see what the three detectors alone can localize).

LIGO alone (H1+L1) puts the source on a ring of sky positions where Hanford
hears the signal ~3.3 ms after Livingston. Three stretches of it survive: a
long arc through NGC 4993 (Dec -27 to +24 deg, ~84% of the probability), an
island near Dec -75 deg (~13%) and a compact mode near Dec +40 deg (~3%).
A single full-sky run (tag free_sky_hl_single) lost the arc at ln L ~ 530,
before climbing it, and ended with 99.8% of its samples in the 3% mode:
nested sampling can lose a mode it starts out with. So each hemisphere is
sampled on its own (prior restricted to it) and the two posteriors are
combined in proportion to their evidences (combine_hemispheres). The split
needs no knowledge of where the modes are; each half only has to be sampled
well, and the arc crosses the equator without harm.
The orbital phase is marginalised analytically (it multiplies every detector's
signal by the same e^{2 i phi}): ln L -> ln I0(|<d, h>|) - <h, h>/2.

Speed: a TaylorF2 waveform on the full 256 s frequency grid has ~400 000
points. Relative binning (Zackay, Dai & Venumadhav 2018) instead uses the fact
that every waveform the posterior cares about is a smooth multiple of one good
"fiducial" waveform: h(f) = r(f) h0(f) with r varying slowly. Precomputing sums
of d h0* / S and |h0|^2 / S over ~2000 frequency bins lets the likelihood be
evaluated from r at the bin edges alone. The result is checked against the
exact likelihood.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import sys
import time
import warnings
from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize
from scipy.special import i0e

import config
import detectors as dets
import search
import signal_processing as sp
import waveforms as wf

PARAMS_FIXED_SKY = ("mchirp", "q", "chi1", "chi2", "lambda1", "lambda2", "distance", "cos_iota",
                    "psi", "t_l1")
PARAMS_FREE_SKY = PARAMS_FIXED_SKY + ("ra", "sin_dec")

MCHIRP_RANGE = (1.18, 1.22)
Q_RANGE = (0.125, 1.0)
LAMBDA_MAX = 5000.0
T_L1_HALF_WIDTH = 0.005           # prior on Livingston's arrival time: +/- 5 ms of the fiducial
F_LOW = config.F_LOW_HZ
TIDAL_ORDER = 12

RA0 = np.radians(config.SOURCE_RA_DEG)
DEC0 = np.radians(config.SOURCE_DEC_DEG)


# --------------------------------------------------------------------------- priors

def spin_zprior_inverse_cdf(chi_max=config.PE_CHI_MAX, n=20001):
    """Inverse CDF of p(chi_z) = -ln(|chi_z|/chi_max) / (2 chi_max)."""
    x = np.linspace(-chi_max, chi_max, n)
    with np.errstate(divide="ignore"):
        ax = np.abs(x) / chi_max
        cdf = 0.5 + x / (2 * chi_max) * (1.0 - np.where(ax > 0, np.log(np.where(ax > 0, ax, 1)), 0))
    return lambda u: np.interp(u, cdf, x)


_CHI_ICDF = spin_zprior_inverse_cdf()


def masses(mc, q):
    m1 = mc * (1.0 + q) ** 0.2 / q ** 0.6
    return m1, q * m1


def prior_transform(u, free_sky=False, hemisphere=0):
    """Unit cube -> parameters (uniform-in-(Mc, q); the mass Jacobian is a weight).
    hemisphere = +1 or -1 restricts the sky to the north or south (sin dec >= 0 or <= 0)."""
    d_lo, d_hi = config.PE_DISTANCE_RANGE_MPC
    p = [
        MCHIRP_RANGE[0] + u[0] * (MCHIRP_RANGE[1] - MCHIRP_RANGE[0]),
        Q_RANGE[0] + u[1] * (Q_RANGE[1] - Q_RANGE[0]),
        float(_CHI_ICDF(u[2])),
        float(_CHI_ICDF(u[3])),
        u[4] * LAMBDA_MAX,
        u[5] * LAMBDA_MAX,
        (d_lo ** 3 + u[6] * (d_hi ** 3 - d_lo ** 3)) ** (1.0 / 3.0),
        2.0 * u[7] - 1.0,
        np.pi * u[8],
        (2.0 * u[9] - 1.0) * T_L1_HALF_WIDTH,      # offset from the fiducial L1 time
    ]
    if free_sky:
        p += [2.0 * np.pi * u[10], hemisphere * u[11] if hemisphere else 2.0 * u[11] - 1.0]
    return np.array(p)


def log_mass_jacobian(mc, q):
    """ln |d(m1, m2)/d(Mc, q)|: turns uniform (Mc, q) into uniform (m1, m2)."""
    m1, _ = masses(mc, q)
    return np.log(m1 ** 2 / mc)


# --------------------------------------------------------------------------- model

@dataclass
class Detector:
    ifo: str
    fd: sp.FilterData
    t_ref: float      # fiducial arrival time, s into the segment


def project(ifo, hp, hc, f, ra, dec, psi, t_geo_seg, gmst):
    """Detector strain (frequency domain) for a source at (ra, dec), arriving at
    the geocentre at t_geo_seg seconds into the segment."""
    fp, fc = dets.antenna_pattern(ifo, ra, dec, psi, gmst)
    dt = dets.time_delay_from_geocenter(ifo, ra, dec, gmst)
    return (fp * hp + fc * hc) * np.exp(-2j * np.pi * f * (t_geo_seg + dt))


class Model:
    """Waveform model + detectors + fiducial: everything the likelihood needs."""

    def __init__(self, version="clean", fiducial=None, ifos=config.DETECTORS):
        self.fds = {ifo: search.filter_data(version, ifo) for ifo in ifos}
        any_fd = self.fds["L1"]
        self.df = any_fd.df
        self.freqs = any_fd.freqs
        self.gmst = dets.gmst(config.EVENT_GPS)
        self.fiducial = fiducial

    # -- parameters -> polarizations
    @staticmethod
    def intrinsic(theta):
        mc, q, chi1, chi2, lam1, lam2 = theta[:6]
        m1, m2 = masses(mc, q)
        return m1, m2, chi1, chi2, lam1, lam2

    def extrinsic(self, theta, free_sky):
        d, cos_i, psi, t_l1 = theta[6:10]
        ra, dec = (theta[10], np.arcsin(theta[11])) if free_sky else (RA0, DEC0)
        # Livingston's arrival time sets the geocentre time for this sky position
        t_l1_seg = self.fiducial["t_l1_seg"] + t_l1
        t_geo = t_l1_seg - dets.time_delay_from_geocenter("L1", ra, dec, self.gmst)
        return d, cos_i, psi, ra, dec, t_geo

    def strains(self, theta, f, free_sky=False, f_max=None):
        m1, m2, chi1, chi2, lam1, lam2 = self.intrinsic(theta)
        d, cos_i, psi, ra, dec, t_geo = self.extrinsic(theta, free_sky)
        hp, hc = wf.polarizations(f, m1, m2, chi1, chi2, lam1, lam2, distance_mpc=d,
                                  cos_iota=cos_i, f_min=F_LOW, f_max=f_max,
                                  tidal_order=TIDAL_ORDER)
        return {ifo: project(ifo, hp, hc, f, ra, dec, psi, t_geo, self.gmst) for ifo in self.fds}

    # -- exact likelihood on the full grid (slow; for checks and the fiducial)
    def exact_loglike(self, theta, free_sky=False, *, marginalize_phase=True):
        hs = self.strains(theta, self.freqs, free_sky)
        z = 0j
        hh = 0.0
        for ifo, fd in self.fds.items():
            h = hs[ifo]
            z += 4.0 * fd.df * np.sum(fd.data_fd * np.conj(h) * fd.inv_psd)
            hh += 4.0 * fd.df * np.sum((h.real ** 2 + h.imag ** 2) * fd.inv_psd)
        if marginalize_phase:
            return float(np.log(i0e(abs(z))) + abs(z) - 0.5 * hh)
        return float(z.real - 0.5 * hh)


# --------------------------------------------------------------------------- relative binning

def rb_bin_edges(f_lo, f_hi, epsilon, dt_max):
    """Bin edges such that no plausible waveform's phase relative to the fiducial
    changes by more than ``epsilon`` across a bin (Zackay, Dai & Venumadhav 2018,
    eq. 10, plus a linear term for arrival-time offsets up to dt_max)."""
    f = np.geomspace(f_lo, f_hi, 200000)
    gammas = np.array([-5.0 / 3.0, -2.0 / 3.0, 1.0, 5.0 / 3.0, 7.0 / 3.0])
    fstar = np.where(gammas > 0, f_hi, f_lo)
    dpsi = 2 * np.pi * np.sum([np.sign(g) * (f / fs) ** g for g, fs in zip(gammas, fstar)], axis=0)
    dpsi += 2 * np.pi * f * dt_max
    # phase accumulates monotonically? use cumulative absolute variation
    var = np.concatenate([[0.0], np.cumsum(np.abs(np.diff(dpsi)))])
    n_bins = int(np.ceil(var[-1] / epsilon))
    targets = np.linspace(0.0, var[-1], n_bins + 1)
    edges = np.interp(targets, var, f)
    return edges


class RelativeBinning:
    def __init__(self, model: Model, fiducial_theta, free_sky, epsilon=0.05, dt_max=0.03):
        self.model = model
        self.free_sky = free_sky
        f_hi_wave = float(wf.f_isco(sum(masses(*fiducial_theta[:2]))))
        # waveforms in the prior end at their own ISCO; cover the largest one
        m_tot_min = sum(masses(MCHIRP_RANGE[0], 1.0))
        f_hi = min(config.F_HIGH_HZ, float(wf.f_isco(m_tot_min)) + 5.0)
        self.f_hi_fid = f_hi_wave
        df = model.df
        edges = rb_bin_edges(F_LOW, f_hi, epsilon, dt_max)
        k = np.unique(np.round(edges / df).astype(int))
        self.k_edges = k
        self.f_edges = k * df
        # the fiducial is continued past its own ISCO to the top of the band, so the
        # ratio h/h0 stays defined for lighter binaries whose waveforms end later
        fid = model.strains(fiducial_theta, model.freqs, free_sky, f_max=f_hi)
        self.summary = {}
        for ifo, fd in model.fds.items():
            h0 = fid[ifo]
            w = fd.inv_psd
            a0, a1, b0, b1, b2 = (np.zeros(len(k) - 1, complex), np.zeros(len(k) - 1, complex),
                                  np.zeros(len(k) - 1), np.zeros(len(k) - 1), np.zeros(len(k) - 1))
            for b in range(len(k) - 1):
                sl = slice(k[b], k[b + 1])
                fb = fd.freqs[sl]
                x = (fb - self.f_edges[b]) / (self.f_edges[b + 1] - self.f_edges[b])
                dh = fd.data_fd[sl] * np.conj(h0[sl]) * w[sl]
                hh = (h0[sl].real ** 2 + h0[sl].imag ** 2) * w[sl]
                a0[b] = 4 * df * dh.sum()
                a1[b] = 4 * df * (dh * x).sum()
                b0[b] = 4 * df * hh.sum()
                b1[b] = 4 * df * (hh * x).sum()
                b2[b] = 4 * df * (hh * x * x).sum()
            h0_edges = h0[k]
            self.summary[ifo] = (a0, a1, b0, b1, b2, h0_edges)
        self.n_bins = len(k) - 1

    def loglike(self, theta):
        hs = self.model.strains(theta, self.f_edges, self.free_sky)
        z = 0j
        hh = 0.0
        for ifo, (a0, a1, b0, b1, b2, h0e) in self.summary.items():
            with np.errstate(invalid="ignore", divide="ignore"):
                r = np.where(h0e != 0, hs[ifo] / h0e, 0.0)
            r0 = r[:-1]
            dr = r[1:] - r0
            z += np.sum(a0 * np.conj(r0) + a1 * np.conj(dr))
            hh += np.sum(b0 * (r0.real ** 2 + r0.imag ** 2)
                         + 2 * b1 * (r0.real * dr.real + r0.imag * dr.imag)
                         + b2 * (dr.real ** 2 + dr.imag ** 2))
        az = abs(z)
        return float(np.log(i0e(az)) + az - 0.5 * hh)


# --------------------------------------------------------------------------- fiducial

def find_fiducial(model: Model, search_result: dict) -> tuple[np.ndarray, dict]:
    """Maximum-likelihood point (sky fixed, Lambda = 200) from the search's template."""
    best = search_result["best_template"]
    m1, m2 = wf.masses_from_mchirp_eta(best["mchirp"], best["eta"])
    q = float(m2 / m1)
    t_l1_gps = search_result["detectors"]["L1"]["gps"]
    model.fiducial = {"t_l1_seg": t_l1_gps - search.SEGMENT_GPS}
    theta0 = np.array([best["mchirp"], q, best["chi"], best["chi"], 200.0, 200.0, 40.0, -0.9,
                       1.0, 0.0])

    def cost(p):
        th = theta0.copy()
        th[[0, 1, 2, 3, 6, 7, 8, 9]] = p
        if not (0.2 < th[1] <= 1.0 and -1 <= th[7] <= 1 and 1 < th[6] < 100
                and abs(th[2]) < 0.05 and abs(th[3]) < 0.05):
            return 1e10
        return -model.exact_loglike(th)

    p0 = theta0[[0, 1, 2, 3, 6, 7, 8, 9]]
    best_r = None
    for psi0 in (0.3, 1.0, 2.0, 2.8):
        p_start = p0.copy()
        p_start[6] = psi0
        steps = np.array([5e-5, 0.03, 0.01, 0.01, 5.0, 0.1, 0.3, 2e-4])
        simplex = np.vstack([p_start] + [p_start + np.eye(len(p_start))[i] * steps[i]
                                         for i in range(len(p_start))])
        r = minimize(cost, p_start, method="Nelder-Mead",
                     options=dict(initial_simplex=simplex, maxfev=900, xatol=1e-7, fatol=1e-3))
        if best_r is None or r.fun < best_r.fun:
            best_r = r
    theta = theta0.copy()
    theta[[0, 1, 2, 3, 6, 7, 8, 9]] = best_r.x
    # recentre the L1 time on the fiducial's best fit
    model.fiducial["t_l1_seg"] += theta[9]
    theta[9] = 0.0
    return theta, dict(loglike=float(-best_r.fun), n_eval=int(best_r.nfev))


# --------------------------------------------------------------------------- sampling

_STATE = {}


def _loglike(theta):
    rb = _STATE["rb"]
    return rb.loglike(theta) + log_mass_jacobian(theta[0], theta[1])


def _ptform(u):
    return prior_transform(u, _STATE["free_sky"], _STATE.get("hemisphere", 0))


def validate_rb(model, rb, theta_fid, free_sky, n=60, seed=1):
    """Exact vs relative-binning log likelihood near the posterior bulk."""
    rng = np.random.default_rng(seed)
    diffs = []
    for _ in range(n):
        th = theta_fid.copy()
        th[0] += rng.normal(0, 3e-4)
        th[1] = np.clip(th[1] + rng.normal(0, 0.08), 0.5, 1.0)
        th[2:4] = rng.uniform(-0.05, 0.05, 2)
        th[4:6] = rng.uniform(0, 1500, 2)
        th[6] = rng.uniform(15, 60)
        th[7] = rng.uniform(-1, -0.6)
        th[8] = rng.uniform(0, np.pi)
        th[9] = rng.normal(0, 3e-4)
        if free_sky:
            th = np.concatenate([th[:10], [RA0 + rng.normal(0, 0.05),
                                           np.sin(DEC0) + rng.normal(0, 0.05)]])
        exact = model.exact_loglike(th, free_sky)
        approx = rb.loglike(th)
        diffs.append((exact, approx))
    diffs = np.array(diffs)
    d = diffs[:, 1] - diffs[:, 0]
    good = diffs[:, 0] > diffs[:, 0].max() - 50
    return dict(n=n, max_abs_dlnl=float(np.max(np.abs(d))),
                max_abs_dlnl_within_50=float(np.max(np.abs(d[good]))) if good.any() else None,
                median_abs_dlnl=float(np.median(np.abs(d))))


#: The runs: sky fixed to the kilonova (the default, as in the papers), and
#: free sky with all three detectors or with the two LIGO detectors only.
RUNS = {
    "fixed_sky": dict(free_sky=False, ifos=config.DETECTORS),
    "free_sky": dict(free_sky=True, ifos=config.DETECTORS),
    # LIGO alone: one full-sky run (which lost the main arc; see the docstring),
    # and the two hemispheres sampled separately, combined into "free_sky_hl"
    "free_sky_hl_single": dict(free_sky=True, ifos=("H1", "L1")),
    "free_sky_hl_north": dict(free_sky=True, ifos=("H1", "L1"), hemisphere=+1),
    "free_sky_hl_south": dict(free_sky=True, ifos=("H1", "L1"), hemisphere=-1),
}
#: runs made by combining others with their evidences
COMBINED = {"free_sky_hl": ("free_sky_hl_north", "free_sky_hl_south")}


def _restore_names():
    """A checkpoint pickles the likelihood by reference: as __main__._loglike when
    pe.py ran as a script. Make those names resolvable however pe is run now."""
    import __main__
    for name in ("_loglike", "_ptform"):
        if not hasattr(__main__, name):
            setattr(__main__, name, globals()[name])


def run(tag="fixed_sky", n_proc=8, nlive=config.PE_NLIVE):
    """Sample one of RUNS (resuming from its checkpoint if there is one) and
    save equal-weight posterior samples."""
    import dynesty

    free_sky, ifos = RUNS[tag]["free_sky"], RUNS[tag]["ifos"]
    hemisphere = RUNS[tag].get("hemisphere", 0)
    out_npz = config.DERIVED_DIR / f"pe_{tag}.npz"
    out_json = config.DERIVED_DIR / f"pe_{tag}.json"
    ckpt = config.DERIVED_DIR / f"pe_{tag}.dynesty.save"
    search_res = json.loads((config.DERIVED_DIR / "search.json").read_text())["clean"]
    model = Model("clean", ifos=ifos)
    t0 = time.time()
    fid_path = config.DERIVED_DIR / "pe_fiducial.json"
    if fid_path.exists():
        fj = json.loads(fid_path.read_text())
        theta_fid = np.array(fj["theta"])
        model.fiducial = {"t_l1_seg": fj["t_l1_seg"]}
        fid_info = fj["info"]
    else:
        theta_fid, fid_info = find_fiducial(model, search_res)
        fid_path.write_text(json.dumps({"theta": theta_fid.tolist(),
                                        "t_l1_seg": model.fiducial["t_l1_seg"],
                                        "params": list(PARAMS_FIXED_SKY), "info": fid_info},
                                       indent=1))
    print(f"  fiducial: lnL {fid_info['loglike']:.2f}"
          f" ({fid_info['n_eval']} evaluations; {time.time() - t0:.0f} s)", flush=True)
    theta_fid_run = theta_fid if not free_sky else np.concatenate([theta_fid, [RA0, np.sin(DEC0)]])
    rb = RelativeBinning(model, theta_fid_run, free_sky)
    check = validate_rb(model, rb, theta_fid, free_sky)
    print(f"  relative binning: {rb.n_bins} bins; |dlnL| median {check['median_abs_dlnl']:.1e},"
          f" max {check['max_abs_dlnl']:.1e}", flush=True)
    _STATE.update(rb=rb, free_sky=free_sky, hemisphere=hemisphere)
    ndim = len(PARAMS_FREE_SKY if free_sky else PARAMS_FIXED_SKY)
    t0 = time.time()
    ctx = mp.get_context("fork")
    resumed = ckpt.exists()
    with ctx.Pool(n_proc) as pool:
        if resumed:
            _restore_names()
            sampler = dynesty.NestedSampler.restore(str(ckpt), pool=pool)
            print(f"  resuming from {ckpt.name} (iteration {sampler.it})", flush=True)
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message="You are resuming a finished")
                sampler.run_nested(dlogz=config.PE_DLOGZ, print_progress=False,
                                   checkpoint_file=str(ckpt), resume=True)
        else:
            sampler = dynesty.NestedSampler(_loglike, _ptform, ndim, nlive=nlive, bound="multi",
                                            sample="rwalk", pool=pool, queue_size=n_proc,
                                            rstate=np.random.default_rng(config.PE_SEED))
            sampler.run_nested(dlogz=config.PE_DLOGZ, print_progress=False,
                               checkpoint_file=str(ckpt))
    res = sampler.results
    elapsed = time.time() - t0
    weights = np.exp(res.logwt - res.logz[-1])
    weights /= weights.sum()
    samples = dynesty.utils.resample_equal(res.samples, weights,
                                           rstate=np.random.default_rng(config.PE_SEED))
    names = PARAMS_FREE_SKY if free_sky else PARAMS_FIXED_SKY
    post = {n: samples[:, i] for i, n in enumerate(names)}
    post["t_l1_gps"] = search.SEGMENT_GPS + model.fiducial["t_l1_seg"] + post["t_l1"]
    if free_sky:
        ra, dec = post["ra"], np.arcsin(post["sin_dec"])
    else:
        ra, dec = np.full(len(samples), RA0), np.full(len(samples), DEC0)
    post["ra"], post["dec"] = ra, dec
    gmst = dets.gmst(config.EVENT_GPS)
    post["t_geocentre_gps"] = post["t_l1_gps"] - np.array(
        [dets.time_delay_from_geocenter("L1", a, b, gmst) for a, b in zip(ra, dec)])
    m1, m2 = masses(post["mchirp"], post["q"])
    post["m1_det"], post["m2_det"] = m1, m2
    post["lambda_tilde"] = wf.lambda_tilde(m1, m2, post["lambda1"], post["lambda2"])
    post["chi_eff"] = wf.chi_eff(m1, m2, post["chi1"], post["chi2"])
    np.savez_compressed(out_npz, **post)
    info = dict(tag=tag, free_sky=free_sky, hemisphere=hemisphere, detectors=list(ifos), nlive=nlive,
                n_samples=len(samples),
                logz=float(res.logz[-1]), logz_err=float(res.logzerr[-1]),
                n_likelihood_calls=int(np.sum(res.ncall)), seconds_this_session=round(elapsed, 1),
                resumed_from_checkpoint=resumed,
                rb_bins=rb.n_bins, rb_check=check, fiducial=dict(theta=theta_fid.tolist(),
                                                                **fid_info))
    out_json.write_text(json.dumps(info, indent=1))
    print(f"  {tag}: {len(samples)} posterior samples, {info['n_likelihood_calls']} likelihood calls,"
          f" {elapsed / 60:.1f} min", flush=True)
    return post, info


def combine_hemispheres(out_tag="free_sky_hl", seed=config.PE_SEED):
    """Evidence-weighted mixture of runs whose priors are the full prior
    restricted to complementary halves of the sky. With pi = (pi_N + pi_S) / 2,
    Z = (Z_N + Z_S) / 2 and the posterior is p_N Z_N / (Z_N + Z_S) + p_S Z_S / (Z_N + Z_S)."""
    tags = COMBINED[out_tag]
    infos = [json.loads((config.DERIVED_DIR / f"pe_{t}.json").read_text()) for t in tags]
    posts = [np.load(config.DERIVED_DIR / f"pe_{t}.npz") for t in tags]
    logz = np.array([i["logz"] for i in infos])
    logz_err = np.array([i["logz_err"] for i in infos])
    w = np.exp(logz - logz.max())
    w /= w.sum()
    n_total = min(len(p["ra"]) for p in posts)
    counts = np.round(w * n_total).astype(int)
    counts[-1] = n_total - counts[:-1].sum()
    rng = np.random.default_rng(seed)
    picks = [rng.choice(len(p["ra"]), size=c, replace=False) for p, c in zip(posts, counts)]
    out = {k: np.concatenate([p[k][i] for p, i in zip(posts, picks)]) for k in posts[0].files}
    perm = rng.permutation(n_total)
    out = {k: v[perm] for k, v in out.items()}
    np.savez_compressed(config.DERIVED_DIR / f"pe_{out_tag}.npz", **out)
    # weight of the first run, with the evidences' sampling errors propagated
    dlz = logz[0] - logz[1]
    dlz_err = float(np.hypot(*logz_err))
    info = dict(tag=out_tag, combined_from=list(tags), detectors=infos[0]["detectors"],
                # d lnZ / d lnZ_i = w_i, so the sampling errors add as sqrt(sum (w_i sigma_i)^2)
                logz=float(np.logaddexp(*logz) - np.log(2.0)), logz_err=float(np.sqrt(np.sum((w * logz_err) ** 2))),
                n_samples=int(n_total),
                components={t: dict(logz=i["logz"], logz_err=i["logz_err"], weight=float(wi),
                                    n_samples_used=int(c), n_likelihood_calls=i["n_likelihood_calls"])
                            for t, i, wi, c in zip(tags, infos, w, counts)},
                ln_bayes_factor_first_vs_second=[float(dlz), dlz_err],
                weight_first_68=[float(1 / (1 + np.exp(-(dlz - dlz_err)))), float(1 / (1 + np.exp(-(dlz + dlz_err))))])
    (config.DERIVED_DIR / f"pe_{out_tag}.json").write_text(json.dumps(info, indent=1))
    print(f"  {out_tag}: " + ", ".join(f"{t} weight {wi:.3f}" for t, wi in zip(tags, w))
          + f" (ln B = {dlz:.2f} +/- {dlz_err:.2f})", flush=True)
    return out, info


if __name__ == "__main__":
    for w in sys.argv[1:] or ["fixed_sky"]:
        if w in COMBINED:
            for part in COMBINED[w]:
                if not (config.DERIVED_DIR / f"pe_{part}.npz").exists():
                    run(part)
            combine_hemispheres(w)
        else:
            run(w)
