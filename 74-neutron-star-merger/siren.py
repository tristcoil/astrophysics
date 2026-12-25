"""Standard siren: the Hubble constant from GW170817 and its host galaxy.

A gravitational wave states its own distance. The chirp (how fast the
frequency sweeps up) fixes the chirp mass, which fixes how loud the source is;
the measured amplitude then gives the luminosity distance, with no distance
ladder. NGC 4993's galaxy group recedes at v_r = 3327 +/- 72 km/s in the CMB
frame. If that were pure Hubble flow, H0 = v / d. Two things complicate it:

1. The group has its own peculiar velocity, <v_p> = 310 +/- 150 km/s, about
   10% of v_r, so the Hubble-flow velocity is only ~3017 km/s.
2. The amplitude depends on distance *and* inclination: a face-on binary
   farther away looks like a more inclined one nearby. The two LIGO detectors
   are almost co-aligned, so they barely measure the polarization content
   that would tell the two apart. The distance posterior is broad and
   skewed, and H0 inherits that.

Statistical model -- the "canonical analysis" of Abbott et al. 2017, Nature
551, 85 (Methods):

    p(H0 | data) ∝ p(H0) ∫ dd dv_p dcos(iota)  p(x_GW | d, cos iota)
                   N(v_r; v_p + H0 d, σ_vr) N(<v_p>; v_p, σ_vp) p(d) p(v_p) p(cos iota)

with p(H0) ∝ 1/H0, p(d) ∝ d^2, p(v_p) flat on [-1000, 1000] km/s, isotropic
inclination, and no H0-dependent selection term. The gravitational-wave
analyses used the same d^2 prior, so the GW factor is simply an average over
posterior samples of d:

    p(H0 | data) ∝ (1/H0) mean_i V(H0 d_i),
    V(u) = ∫_{-1000}^{1000} N(v_r; v_p + u, σ_vr) N(<v_p>; v_p, σ_vp) dv_p,

and V is analytic (a Gaussian times a difference of normal CDFs).

The jet. VLBI imaging of the radio afterglow saw the jet's image move
superluminally; with hydrodynamic jet simulations this gives
0.25 < theta_obs (d / 41 Mpc) < 0.45 rad (Hotokezaka et al. 2019, Nature
Astronomy 3, 940). Applied as a top-hat to the GW samples of (d, theta_obs),
it cuts through the distance-inclination degeneracy.

Run: python siren.py  (writes data/derived/siren.json and siren_curves.npz)
"""

from __future__ import annotations

import gzip
import json
from functools import partial

import numpy as np
from scipy.special import ndtr

import config

ROOT = config.PROJECT_DIR.parent
OUT_JSON = config.DERIVED_DIR / "siren.json"
OUT_NPZ = config.DERIVED_DIR / "siren_curves.npz"

LEVEL = 0.683          # "1 sigma" credible level used by the papers
LEVEL_90 = 0.90


# --------------------------------------------------------------------------- velocity model

def velocity_likelihood(u, *, v_r=config.V_RECESSION_KMS, sigma_vr=config.V_RECESSION_ERR_KMS,
                        vp_mean=config.V_PECULIAR_KMS, sigma_vp=config.V_PECULIAR_ERR_KMS,
                        vp_range=config.V_PECULIAR_PRIOR_KMS):
    """V(u) = ∫ N(v_r; v_p + u, σ_vr) N(<v_p>; v_p, σ_vp) dv_p over the flat v_p range,
    for a Hubble-flow velocity u = H0 d (km/s).

    As functions of v_p the two Gaussians are N(v_p; v_r - u, σ_vr) and
    N(v_p; <v_p>, σ_vp); their product is N(v_r - u - <v_p>; 0, σ) times a
    Gaussian in v_p of mean m and width s, whose integral over the prior range
    is a difference of normal CDFs."""
    a = v_r - np.asarray(u, float)                 # the peculiar velocity u would require
    s2 = sigma_vr ** 2 + sigma_vp ** 2
    m = (a * sigma_vp ** 2 + vp_mean * sigma_vr ** 2) / s2
    s = sigma_vr * sigma_vp / np.sqrt(s2)
    gauss = np.exp(-0.5 * (a - vp_mean) ** 2 / s2) / np.sqrt(2.0 * np.pi * s2)
    lo, hi = vp_range
    return gauss * (ndtr((hi - m) / s) - ndtr((lo - m) / s))


def hubble_velocity_likelihood(u, *, v_h, sigma):
    """A Hubble-flow velocity measured directly (e.g. from a reconstructed
    velocity field): N(u; v_h, σ)."""
    return np.exp(-0.5 * ((np.asarray(u, float) - v_h) / sigma) ** 2) / (np.sqrt(2.0 * np.pi) * sigma)


# --------------------------------------------------------------------------- posterior on a grid

def h0_grid():
    lo, hi, n = config.H0_GRID
    return np.linspace(lo, hi, int(n))


def _apply_prior(grid, like, prior):
    if prior == "1/H0":
        post = like / grid
    elif prior == "flat":
        post = like.copy()
    else:
        raise ValueError(prior)
    return post / np.trapezoid(post, grid)


def _weights(d, weights):
    w = np.ones_like(d) if weights is None else np.asarray(weights, float)
    if not np.any(w > 0):
        raise ValueError("no samples with positive weight")
    return w / w.sum()


def h0_posterior_direct(d, *, weights=None, velocity=velocity_likelihood, grid=None, prior="1/H0"):
    """p(H0) by brute force: prior(H0) * sum_i w_i V(H0 d_i) at every grid point.
    Slow for many samples; kept as the reference for h0_posterior."""
    grid = h0_grid() if grid is None else np.asarray(grid, float)
    d = np.asarray(d, float)
    w = _weights(d, weights)
    like = np.empty(len(grid))
    chunk = max(1, int(2_000_000 // len(d)))
    for i in range(0, len(grid), chunk):
        g = grid[i:i + chunk]
        like[i:i + chunk] = velocity(g[:, None] * d[None, :]) @ w
    return grid, _apply_prior(grid, like, prior)


def h0_posterior(d, *, weights=None, velocity=velocity_likelihood, grid=None, prior="1/H0",
                 dlog=2e-4):
    """Normalised p(H0) on a grid from luminosity-distance samples d (Mpc)
    drawn with a d^2 prior: p(H0) ∝ prior(H0) * sum_i w_i V(H0 d_i).

    Since ln(H0 d) = ln H0 + ln d, the sum over samples is a correlation of the
    samples' ln d histogram with V(e^x): one FFT instead of N_samples x N_grid
    evaluations. Samples are spread linearly over bins of width ``dlog`` in
    ln d (2e-4: 0.02%, against V's ~5% width), so the result matches the
    direct sum to high accuracy (checked in test_siren.py)."""
    from scipy.signal import fftconvolve

    grid = h0_grid() if grid is None else np.asarray(grid, float)
    d = np.asarray(d, float)
    w = _weights(d, weights)
    keep = w > 0
    x = np.log(d[keep])
    w = w[keep]
    lo = x.min()
    pos = (x - lo) / dlog
    i0 = np.floor(pos).astype(int)
    frac = pos - i0
    n_d = int(i0.max()) + 2
    hist = (np.bincount(i0, weights=w * (1 - frac), minlength=n_d)
            + np.bincount(i0 + 1, weights=w * frac, minlength=n_d))
    lh_lo = np.log(grid[0]) - dlog
    n_h = int(np.ceil((np.log(grid[-1]) + dlog - lh_lo) / dlog)) + 1
    ln_h = lh_lo + dlog * np.arange(n_h)
    ln_u = lh_lo + lo + dlog * np.arange(n_h + n_d - 1)
    v = velocity(np.exp(ln_u))
    like_log = fftconvolve(v, hist[::-1], mode="valid")       # sum_k hist[k] V[j + k]
    like = np.interp(np.log(grid), ln_h, np.clip(like_log, 0.0, None))
    return grid, _apply_prior(grid, like, prior)


# --------------------------------------------------------------------------- summaries

def _interval_hpd(x, p, level):
    """Highest-density (minimal-width) interval of a gridded density."""
    dx = np.gradient(x)
    order = np.argsort(p)[::-1]
    mass = np.cumsum(p[order] * dx[order])
    k = int(np.searchsorted(mass, level * mass[-1]))
    inside = order[:k + 1]
    return float(x[inside].min()), float(x[inside].max())


def _map(x, p):
    """Peak of a gridded density, refined with a parabola through the top three points."""
    i = int(np.argmax(p))
    if 0 < i < len(x) - 1:
        y0, y1, y2 = p[i - 1], p[i], p[i + 1]
        den = y0 - 2 * y1 + y2
        if den < 0:
            return float(x[i] + 0.5 * (y0 - y2) / den * (x[i + 1] - x[i]))
    return float(x[i])


def summarize(x, p):
    """MAP with the minimal 68.3% and 90% intervals (the H0 paper's convention),
    median with equal-tail intervals (Hotokezaka et al.'s), mean and SD."""
    p = np.asarray(p, float)
    p = p / np.trapezoid(p, x)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (p[1:] + p[:-1]) * np.diff(x))])
    cdf /= cdf[-1]
    mode = _map(x, p)
    mean = float(np.trapezoid(x * p, x))
    sd = float(np.sqrt(np.trapezoid((x - mean) ** 2 * p, x)))
    out = dict(map=mode, mean=mean, sd=sd, median=float(np.interp(0.5, cdf, x)))
    for tag, level in (("68", LEVEL), ("90", LEVEL_90)):
        lo, hi = _interval_hpd(x, p, level)
        out[f"map_minus_{tag}"] = mode - lo
        out[f"map_plus_{tag}"] = hi - mode
        q_lo, q_hi = np.interp([(1 - level) / 2, (1 + level) / 2], cdf, x)
        out[f"median_minus_{tag}"] = out["median"] - float(q_lo)
        out[f"median_plus_{tag}"] = float(q_hi) - out["median"]
    return out


def kde(samples, grid, *, weights=None, bandwidth=None, bounds=(None, None)):
    """Gaussian kernel density on a uniform grid: a fine histogram convolved with
    the kernel. Scott's bandwidth by default. Hard bounds (e.g. cos iota = -1)
    are handled by reflecting the samples about them."""
    x = np.asarray(samples, float)
    w = np.ones_like(x) if weights is None else np.asarray(weights, float)
    keep = w > 0
    x, w = x[keep], w[keep]
    n_eff = w.sum() ** 2 / np.sum(w ** 2)
    mu = np.average(x, weights=w)
    sd = np.sqrt(np.average((x - mu) ** 2, weights=w))
    bw = float(bandwidth) if bandwidth else float(sd * n_eff ** (-0.2))
    dx = grid[1] - grid[0]
    pad = int(np.ceil(6 * bw / dx))
    ext = grid[0] + dx * np.arange(-pad, len(grid) + pad)
    xs, ws = [x], [w]
    lo, hi = bounds
    if lo is not None:
        xs.append(2 * lo - x)
        ws.append(w)
    if hi is not None:
        xs.append(2 * hi - x)
        ws.append(w)
    edges = np.concatenate([ext - dx / 2, [ext[-1] + dx / 2]])
    h, _ = np.histogram(np.concatenate(xs), bins=edges, weights=np.concatenate(ws))
    kx = dx * np.arange(-pad, pad + 1)
    kern = np.exp(-0.5 * (kx / bw) ** 2)
    dens = np.convolve(h, kern, mode="same")[pad:pad + len(grid)]
    if lo is not None:
        dens[grid < lo] = 0.0
    if hi is not None:
        dens[grid > hi] = 0.0
    return dens / np.trapezoid(dens, grid), bw


def summarize_samples(samples, grid, **kw):
    dens, bw = kde(samples, grid, **kw)
    s = summarize(grid, dens)
    x = np.asarray(samples, float)
    w = kw.get("weights")
    s["sample_mean"] = float(np.average(x, weights=w))
    s["kde_bandwidth"] = bw
    return s


# --------------------------------------------------------------------------- inputs

def sibling_h0():
    """D1 and D3 values: live from the sibling projects when present, else recorded."""
    out = {}
    for key, spec in config.SIBLING_H0.items():
        rec = dict(label=spec["label"], value=spec["value"], error=spec["error"],
                   source="recorded in config.py")
        path = ROOT / spec["path"]
        if path.exists():
            try:
                j = json.loads(path.read_text())
                v, e = j, j
                for k in spec["value_keys"]:
                    v = v[k]
                for k in spec["error_keys"]:
                    e = e[k]
                rec.update(value=float(v), error=float(e), source=spec["path"])
            except (KeyError, TypeError, ValueError) as exc:
                rec["source"] += f" (could not read {spec['path']}: {exc})"
        out[key] = rec
    return out


SAMPLE_SETS = {
    "ours": "This project: TaylorF2 + tides, |chi| < 0.05, H1+L1+V1, sky fixed",
    "ours_amp": "This project, distances / TaylorF2 amplitude factor (vs PhenomPv2/D_NRTidal)",
    "prx_high_spin": "PRX 9, 011001 (P1800061): PhenomPNRT, high spin",
    "prx_low_spin": "PRX 9, 011001 (P1800061): PhenomPNRT, low spin",
    "gwtc1_high_spin": "GWTC-1: IMRPhenomPv2NRT, high spin",
    "gwtc1_low_spin": "GWTC-1: IMRPhenomPv2NRT, low spin",
}


def taylorf2_distance_factor():
    """How much farther TaylorF2's leading-order amplitude places the source than
    the NRTidal models of the released samples (crosscheck_lal.py, check 5)."""
    path = config.DERIVED_DIR / "crosscheck_lal.json"
    if path.exists():
        j = json.loads(path.read_text()).get("amplitude_model")
        if j:
            return float(j["models"]["IMRPhenomPv2_NRTidal"]["taylorf2_distance_factor"]), path.name
    return config.TAYLORF2_DISTANCE_FACTOR, "config.py (recorded)"


def load_samples(key):
    """Distance (Mpc) and cos(theta_JN) posterior samples, or None if not available.
    All sets fixed the sky position to AT 2017gfo and used a d^2 prior."""
    if key in ("ours", "ours_amp"):
        path = config.DERIVED_DIR / "pe_fixed_sky.npz"
        if not path.exists():
            return None
        z = np.load(path)
        d = z["distance"]
        if key == "ours_amp":
            # a constant amplitude factor maps d -> d / k exactly (the d^2 prior
            # only rescales); the factor's frequency dependence is second order
            d = d / taylorf2_distance_factor()[0]
        # aligned spins: J is along L, so theta_JN is the orbital inclination
        return dict(d=d, cos_theta_jn=z["cos_iota"])
    if key.startswith("prx_"):
        spin = key.split("_")[1]
        path = config.PE_DIR / f"{spin}_spin_PhenomPNRT_posterior_samples.dat.gz"
        with gzip.open(path, "rt") as fh:
            a = np.genfromtxt(fh, names=True)
        return dict(d=a["luminosity_distance_Mpc"], cos_theta_jn=a["costheta_jn"])
    if key.startswith("gwtc1_"):
        import h5py
        spin = "highSpin" if "high" in key else "lowSpin"
        with h5py.File(config.PE_DIR / "GW170817_GWTC-1.hdf5", "r") as h:
            a = h[f"IMRPhenomPv2NRT_{spin}_posterior"][()]
        return dict(d=a["luminosity_distance_Mpc"], cos_theta_jn=a["costheta_jn"])
    raise KeyError(key)


def viewing_angle(cos_theta_jn):
    """Angle between the line of sight and the nearer jet (the jets point along
    +/-J): theta_obs = arccos |cos theta_JN|, in radians."""
    return np.arccos(np.abs(np.asarray(cos_theta_jn, float)))


def jet_weights(d, cos_theta_jn, band=config.JET_THETA_D_BAND, d_ref=config.JET_D_REF_MPC):
    """Top-hat from the VLBI + light-curve jet modelling: 1 inside the band of
    theta_obs * d / 41 Mpc, 0 outside."""
    x = viewing_angle(cos_theta_jn) * np.asarray(d, float) / d_ref
    return ((x > band[0]) & (x < band[1])).astype(float)


def published_h0_samples():
    """The H0 paper's own posterior samples (data behind Fig. 1 and Extended Data Fig. 2)."""
    out = {}
    a = np.genfromtxt(config.H0_PAPER_DIR / "Figure1.csv", delimiter=",", names=True)
    out["canonical"] = a["H0_samples"]
    b = np.genfromtxt(config.H0_PAPER_DIR / "ExtendedDataFigure2.csv", delimiter=",", names=True)
    names = b.dtype.names            # H0_samples, flat_z_H0_samples, 250kms_uncert_H0_samples
    out["flat_z"] = b[names[1]]
    out["vp250"] = b[names[2]]
    out["canonical_edf2_identical"] = bool(np.array_equal(b[names[0]], out["canonical"]))
    return out


# --------------------------------------------------------------------------- variants

VELOCITY_MODELS = {
    "canonical": ("v_r 3327 +/- 72, <v_p> 310 +/- 150, v_p flat in +/-1000 km/s",
                  velocity_likelihood),
    "vp250": ("as canonical, but <v_p> uncertain by 250 km/s",
              partial(velocity_likelihood, sigma_vp=250.0)),
    "carrick_2mpp": ("Hubble velocity 3047 +/- 150 km/s from the 2M++ velocity field",
                     partial(hubble_velocity_likelihood, v_h=config.V_HUBBLE_2MPP_KMS,
                             sigma=config.V_HUBBLE_2MPP_ERR_KMS)),
    "no_peculiar": ("peculiar velocity ignored: all of v_r = 3327 km/s taken as Hubble flow",
                    partial(hubble_velocity_likelihood, v_h=config.V_RECESSION_KMS,
                            sigma=config.V_RECESSION_ERR_KMS)),
}


def band_preference(grid, post, bands, prior="1/H0"):
    """How much the measurement prefers one comparison value over another:
    ratio of the likelihood (posterior / prior) averaged over each band's
    Gaussian. Also the posterior probability beyond each band's centre."""
    like = post * grid if prior == "1/H0" else post
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (post[1:] + post[:-1]) * np.diff(grid))])
    cdf /= cdf[-1]
    res = {}
    for key, b in bands.items():
        g = np.exp(-0.5 * ((grid - b["value"]) / b["error"]) ** 2)
        res[key] = dict(mean_likelihood=float(np.trapezoid(like * g, grid) / np.trapezoid(g, grid)),
                        prob_below=float(np.interp(b["value"], grid, cdf)))
    keys = list(bands)
    if len(keys) == 2:
        a, b = keys
        res[f"bayes_factor_{a}_over_{b}"] = res[a]["mean_likelihood"] / res[b]["mean_likelihood"]
    return res


def _compact(s):
    """A summary dict rounded for the JSON."""
    return {k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items()}


def analyse():
    grid = h0_grid()
    d_grid = np.linspace(0.0, 100.0, 20001)
    c_grid = np.linspace(-1.0, 1.0, 8001)
    bands = sibling_h0()
    res = dict(inputs=dict(v_recession=config.V_RECESSION_KMS, sigma_v_recession=config.V_RECESSION_ERR_KMS,
                           v_peculiar=config.V_PECULIAR_KMS, sigma_v_peculiar=config.V_PECULIAR_ERR_KMS,
                           v_peculiar_prior=list(config.V_PECULIAR_PRIOR_KMS),
                           jet_band=list(config.JET_THETA_D_BAND), jet_d_ref=config.JET_D_REF_MPC,
                           h0_grid=list(config.H0_GRID)),
               comparison_bands=bands)
    k, src = taylorf2_distance_factor()
    res["taylorf2_distance_factor"] = dict(value=k, source=src)
    curves = dict(h0_grid=grid)

    # 1. the paper's own posterior samples
    pub = published_h0_samples()
    res["paper_samples"] = {k: _compact(summarize_samples(v, grid)) for k, v in pub.items()
                            if isinstance(v, np.ndarray)}
    res["paper_samples"]["edf2_canonical_column_identical_to_fig1"] = pub["canonical_edf2_identical"]
    for k, v in pub.items():
        if isinstance(v, np.ndarray):
            curves[f"paper_{k}"] = kde(v, grid)[0]

    # 2. our recipe on each set of GW posterior samples
    res["sets"] = {}
    for key, label in SAMPLE_SETS.items():
        s = load_samples(key)
        if s is None:
            print(f"  {key}: no samples yet (run pe.py)")
            continue
        d, c = s["d"], s["cos_theta_jn"]
        jw = jet_weights(d, c)
        entry = dict(label=label, n_samples=int(len(d)),
                     distance=_compact(summarize_samples(d, d_grid)),
                     cos_theta_jn=_compact(summarize_samples(c, c_grid, bounds=(-1.0, 1.0))),
                     jet_band_fraction=float(jw.mean()))
        dist_map = entry["distance"]["map"]
        entry["h0_at_map_distance"] = (config.V_RECESSION_KMS - config.V_PECULIAR_KMS) / dist_map
        h0 = {}
        for vk, (desc, vel) in VELOCITY_MODELS.items():
            _, p = h0_posterior(d, velocity=vel, grid=grid)
            h0[vk] = dict(description=desc, **_compact(summarize(grid, p)))
            curves[f"{key}_{vk}"] = p
        _, p = h0_posterior(d, weights=1.0 / d ** 2, grid=grid)
        h0["flat_z"] = dict(description="prior flat in redshift (samples reweighted by 1/d^2)",
                            **_compact(summarize(grid, p)))
        curves[f"{key}_flat_z"] = p
        _, p = h0_posterior(d, weights=jw, grid=grid)
        h0["jet"] = dict(description="canonical + jet viewing angle 0.25 < theta_obs d/41 Mpc < 0.45",
                         **_compact(summarize(grid, p)))
        curves[f"{key}_jet"] = p
        dj = summarize_samples(d, d_grid, weights=jw)
        entry["distance_jet"] = _compact(dj)
        entry["theta_obs_jet_deg"] = _compact(summarize_samples(np.degrees(viewing_angle(c)), np.linspace(0, 90, 9001),
                                                                weights=jw))
        entry["h0"] = h0
        entry["band_preference"] = {k: band_preference(grid, curves[f"{key}_{k}"], bands)
                                    for k in ("canonical", "jet")}
        res["sets"][key] = entry
        c0, cj = h0["canonical"], h0["jet"]
        print(f"  {key:16s} n={len(d):5d}  d MAP {dist_map:5.1f} Mpc   H0 {c0['map']:5.1f}"
              f" +{c0['map_plus_68']:4.1f} -{c0['map_minus_68']:4.1f} (MAP) |"
              f" {c0['median']:5.1f} +{c0['median_plus_68']:4.1f} -{c0['median_minus_68']:4.1f} (median)"
              f"   jet: {cj['median']:5.1f} +{cj['median_plus_68']:3.1f} -{cj['median_minus_68']:3.1f}"
              f" ({jw.mean():.0%} of samples)")
    OUT_JSON.write_text(json.dumps(res, indent=1))
    np.savez_compressed(OUT_NPZ, **curves)
    return res


if __name__ == "__main__":
    r = analyse()
    ps = r["paper_samples"]["canonical"]
    print(f"  paper samples: H0 {ps['map']:.1f} +{ps['map_plus_68']:.1f} -{ps['map_minus_68']:.1f} (MAP),"
          f" median {ps['median']:.1f} +{ps['median_plus_68']:.1f} -{ps['median_minus_68']:.1f},"
          f" mean {ps['mean']:.1f} sd {ps['sd']:.1f}  [paper: 70.0 +12.0 -8.0; 74.0 +16.0 -8.0; 78 / 15]")
    for k in ("flat_z", "vp250"):
        s = r["paper_samples"][k]
        print(f"  paper samples {k}: MAP {s['map']:.1f} +{s['map_plus_68']:.1f} -{s['map_minus_68']:.1f},"
              f" median {s['median']:.1f} +{s['median_plus_68']:.1f} -{s['median_minus_68']:.1f}")
