"""Deason et al. (2019)'s escape-speed fit, reproduced on their own data
(Gaia DR2) with their own recipe:

* sample: Gaia DR2 stars with a radial velocity and
  - the quality flags of Marchetti et al. (2018), which Monari et al. (2018)
    and D19 adopted "to make sure our sample is free from spurious objects":
    astrometric_gof_al < 3, astrometric_excess_noise_sig <= 2,
    -0.23 <= mean_varpi_factor_al <= 0.32, visibility_periods_used > 8 and
    rv_nb_transits > 5;
  - RUWE < 1.4 and 0 < sigma_parallax/parallax < 0.1 (Gaia's own values);
  - within 3 kpc of the Sun, counter-rotating (v_phi < 0) and faster than
    v_min = 300 km/s in the Galactic rest frame. Only these last three are
    re-applied in every Monte Carlo draw, as D19 state;
* distances: McMillan (2018)'s method, which D19 adapted to a halo-only
  prior (see below);
* frame: R0 = 8.3 kpc, v_c(R0) = 230 km/s, solar peculiar motion (11.1,
  12.24, 7.25) km/s (Schoenrich et al. 2010);
* model: f(v | v_e, k) = (k+1) (v_e - v)^k / (v_e - v_min)^(k+1) on
  [v_min, v_e], with v_e(r) = v_e0 (r / r0)^(-gamma/2) for a star at
  Galactocentric radius r (their eq. 4);
* priors: P(v_e0) ~ 1/v_e0; k flat on [1, 2.5]; gamma flat on [0, 1];
* errors: not in the likelihood -- 1000 Monte Carlo redraws of every star's
  distance, proper motions and radial velocity combined with a bootstrap
  resample of the stars. How D19 combined the draws is not stated: we
  average the normalised posteriors.

The flags matter: astrometric_gof_al < 3 alone removes about 60% of the fast
stars (DR2's fit statistic is inflated for bright stars), and the sample then
has D19's size ("N ~ 2300, of which N ~ 240 have v_tot > 300 km/s").
Without the flags, spurious DR2 radial velocities drive v_esc above
700 km/s; the run records that and one other one-change variant.

**Distances.** McMillan's code (github.com/PaulMcMillan-Astro/
GaiaRVStarDistances) adds 0.029 mas to every DR2 parallax (the quasar zero
point of Lindegren et al. 2018), adds 0.043 mas in quadrature to its error,
and reports the mean and standard deviation of the distance posterior. D19
replaced its prior by a halo alone (density ~ r^-2.5, flat age and
metallicity priors) and drew distances from those errors. We do the same
with the geometric part of that prior, P(s) ~ s^2 r^-2.5; the luminosity
and selection terms, which need isochrones, are left out (weak for parallaxes
better than 10%). Inverse-parallax distances are kept as variants: they
bracket the answer, because 1/parallax draws are skewed to large distances.

**Their method on their data, then ours.** Each recipe is also fitted with
this project's likelihood (escape_fit.py), which folds each star's speed
error into the tail instead of redrawing the speeds: same stars, same k
prior, same 1/v_esc prior. The speed errors come from the first 300 Monte
Carlo draws. mock_bias() runs both treatments on mock tails with a known
escape speed.

The download (fetch_gaia.py, fast_dr2) keeps stars within 3.5 kpc that are
faster than 250 km/s and not rotating with the disc, so a draw can only miss
a star that its errors would move up from below 250 km/s: a 2-3 sigma event
for these parallaxes.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor

import numpy as np
from astropy.table import Table

import coords as C
from config import GAIA_DIR

R0 = 8.3
V_SUN = (11.1, 230.0 + 12.24, 7.25)
Z_SUN = 0.0
VMIN = 300.0
DMAX = 3.0

#: McMillan (2018)'s corrections to DR2 parallaxes (mas), from Lindegren et al. (2018).
PARALLAX_ZP = -0.029
PARALLAX_SYS = 0.043
#: D19's halo-only distance prior: density ~ r^HALO_SLOPE.
HALO_SLOPE = -2.5

#: Draws used for each star's speed error in convolved_fit().
N_ERR_DRAWS = 300

VE_GRID = np.arange(400.0, 900.01, 2.0)
K_GRID = np.arange(1.0, 2.5001, 0.05)
GAMMA_GRID = np.linspace(0.0, 1.0, 11)

#: The five flags of Marchetti et al. (2018), by the names used in the cut flow.
MARCHETTI_FLAGS = ("astrometric_gof_al < 3", "astrometric_excess_noise_sig <= 2",
                   "-0.23 <= mean_varpi_factor_al <= 0.32", "visibility_periods_used > 8",
                   "rv_nb_transits > 5")

#: The recipes run by run_and_save: (key, label, keyword arguments of run()).
RECIPES = (
    ("main", "halo-prior distances (D19's method, without its luminosity term)",
     {"distances": "halo_prior"}),
    ("plx_mcmillan", "1/parallax, with McMillan's zero point and error floor",
     {"distances": "inverse_parallax"}),
    ("plx_zp", "1/parallax, zero point only",
     {"distances": "inverse_parallax", "parallax_sys": 0.0}),
    ("plx_raw", "1/parallax, Gaia's raw parallaxes",
     {"distances": "inverse_parallax", "parallax_zp": 0.0, "parallax_sys": 0.0}),
)


def _speeds(t, dist, pmra, pmdec, rv):
    return C.to_galactocentric(np.asarray(t["ra"], float), np.asarray(t["dec"], float), dist,
                               pmra, pmdec, rv, r0=R0, z_sun=Z_SUN, v_sun=V_SUN)


def load() -> tuple[Table, Table]:
    """fast_dr2 and its quality flags (row-aligned, checked)."""
    t = Table.read(GAIA_DIR / "fast_dr2.fits")
    f = Table.read(GAIA_DIR / "fast_dr2_flags.fits")
    if not np.array_equal(np.asarray(t["source_id"]), np.asarray(f["source_id"])):
        raise RuntimeError("fast_dr2_flags.fits is not row-aligned with fast_dr2.fits")
    return t, f


def quality_cuts(t, f) -> dict:
    """D19's catalogue-level cuts, one boolean mask each."""
    plx = np.asarray(t["parallax"], float)
    e_plx = np.asarray(t["parallax_error"], float)
    mvf = np.asarray(f["mean_varpi_factor_al"], float)
    with np.errstate(divide="ignore", invalid="ignore"):
        good_plx = (plx > 0) & (e_plx / plx < 0.1)
    return {
        "0 < parallax_error/parallax < 0.1": good_plx,
        "RUWE < 1.4": np.asarray(t["ruwe"], float) < 1.4,
        "astrometric_gof_al < 3": np.asarray(f["astrometric_gof_al"], float) < 3,
        "astrometric_excess_noise_sig <= 2": np.asarray(f["astrometric_excess_noise_sig"], float) <= 2,
        "-0.23 <= mean_varpi_factor_al <= 0.32": (mvf >= -0.23) & (mvf <= 0.32),
        "visibility_periods_used > 8": np.asarray(t["visibility_periods_used"], float) > 8,
        "rv_nb_transits > 5": np.asarray(t["rv_nb_transits"], float) > 5,
    }


def halo_prior_distance(t, *, parallax_zp=PARALLAX_ZP, parallax_sys=PARALLAX_SYS,
                        n_grid: int = 512, chunk: int = 2000) -> tuple[np.ndarray, np.ndarray]:
    """Mean and standard deviation (kpc) of each star's distance posterior,
    P(s | parallax) ~ s^2 r(s)^HALO_SLOPE N(parallax | 1/s, error), with
    McMillan's corrected parallax and error, integrated like his code over
    parallax +- 5 errors (distances capped at 100 kpc)."""
    plx_all = np.asarray(t["parallax"], float) - parallax_zp
    err_all = np.hypot(np.asarray(t["parallax_error"], float), parallax_sys)
    cl_all = np.cos(np.radians(np.asarray(t["l"], float)))
    cb_all = np.cos(np.radians(np.asarray(t["b"], float)))
    mean = np.full(plx_all.size, np.nan)
    sd = np.full(plx_all.size, np.nan)
    u = np.linspace(0.0, 1.0, n_grid)
    for i in range(0, plx_all.size, chunk):
        sl = slice(i, i + chunk)
        plx, err = plx_all[sl], err_all[sl]
        ok = plx + 5 * err > 0.01
        p_hi = np.where(ok, plx + 5 * err, 1.0)
        p_lo = np.clip(plx - 5 * err, 0.01, None)
        p_lo = np.where(ok, np.minimum(p_lo, p_hi * 0.999), 0.5)
        ls = -np.log(p_hi)[:, None] + u[None, :] * np.log(p_hi / p_lo)[:, None]
        s = np.exp(ls)
        r2 = R0**2 - 2 * R0 * s * (cb_all[sl] * cl_all[sl])[:, None] + s**2 + Z_SUN**2
        # ds = s dln(s): s^2 ds -> s^3 on a grid uniform in ln(s)
        logp = (3 * ls + 0.5 * HALO_SLOPE * np.log(r2)
                - 0.5 * ((plx[:, None] - 1.0 / s) / err[:, None]) ** 2)
        w = np.exp(logp - logp.max(axis=1, keepdims=True))
        norm = w.sum(axis=1)
        m1 = (w * s).sum(axis=1) / norm
        m2 = (w * s * s).sum(axis=1) / norm
        mean[sl] = np.where(ok, m1, np.nan)
        sd[sl] = np.where(ok, np.sqrt(np.maximum(m2 - m1**2, 0.0)), np.nan)
    return mean, sd


def select(g, dist):
    """The cuts D19 re-applied in every Monte Carlo draw: D < 3 kpc, v_phi < 0, v > v_min."""
    return (dist > 0) & (dist < DMAX) & (g["vphi"] < 0.0) & (g["speed"] > VMIN)


def log_post(v, r, *, ve_grid=VE_GRID, k_grid=K_GRID, gamma_grid=GAMMA_GRID):
    """log posterior on (v_e0, k, gamma), v and r arrays of the selected stars."""
    ve = ve_grid[:, None, None, None]
    k = k_grid[None, :, None, None]
    gam = gamma_grid[None, None, :, None]
    vei = ve * (r[None, None, None, :] / R0) ** (-gam / 2.0)
    gap = vei - v[None, None, None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        lf = np.where(gap > 0, np.log(k + 1) + k * np.log(np.where(gap > 0, gap, 1.0))
                      - (k + 1) * np.log(vei - VMIN), -np.inf)
    ll = lf.sum(axis=-1)
    return ll - np.log(ve_grid)[:, None, None]


def marginal_ve(lp):
    p = np.exp(lp - lp.max()).sum(axis=(1, 2))
    return p / p.sum()


def summarise(p) -> dict:
    c = np.cumsum(p)
    q = np.interp([0.16, 0.5, 0.84], c, VE_GRID)
    return {"median": float(q[1]), "minus": float(q[1] - q[0]), "plus": float(q[2] - q[1])}


def convolved_fit(v, e, r, *, vc: float = 230.0) -> dict:
    """This project's escape-speed likelihood on the same stars: Gaussian
    speed errors folded into the tail (escape_fit.py), k flat on [1, 2.5],
    P(v_esc) ~ 1/v_esc, gamma = 2 v_c^2 / v_esc^2 iterated once (as escape.py)."""
    import escape_fit as EF

    vesc_grid = np.arange(400.0, 900.0, 1.0)
    gam = 2 * vc**2 / 530.0**2
    for _ in range(2):
        ll = EF.log_likelihood_grid(v, e, VMIN, vesc_grid, K_GRID, scale=(r / R0) ** (-gam / 2.0))
        summ = EF.posterior_summary(vesc_grid, ll - np.log(vesc_grid)[:, None], 1)
        gam_used, gam = gam, 2 * vc**2 / summ["median"] ** 2
    return {"median": float(summ["median"]), "minus": float(summ["minus"]),
            "plus": float(summ["plus"]), "gamma": float(gam_used),
            "median_speed_error": float(np.median(e))}


def run(n_draws: int = 1000, seed: int = 19, tables: tuple | None = None, *,
        distances: str = "halo_prior", parallax_zp: float = PARALLAX_ZP,
        parallax_sys: float = PARALLAX_SYS) -> dict:
    """One recipe: the central fit, the flag cut flow and two one-change
    variants (central fits), and the Monte Carlo + bootstrap posterior."""
    t, f = load() if tables is None else tables
    cuts = quality_cuts(t, f)
    q = np.all(list(cuts.values()), axis=0)
    plx = np.asarray(t["parallax"], float)
    if distances == "halo_prior":
        d0, d_sd = halo_prior_distance(t, parallax_zp=parallax_zp, parallax_sys=parallax_sys)
    elif distances == "inverse_parallax":
        with np.errstate(divide="ignore", invalid="ignore"):
            d0 = np.where(plx - parallax_zp > 0, 1.0 / (plx - parallax_zp), np.nan)
        d_sd = None
    else:
        raise ValueError(distances)
    with np.errstate(invalid="ignore"):
        g0 = _speeds(t, d0, np.asarray(t["pmra"], float), np.asarray(t["pmdec"], float),
                     np.asarray(t["radial_velocity"], float))
        kin0 = select(g0, d0)
    m0 = q & kin0
    p_central = marginal_ve(log_post(g0["speed"][m0], g0["r"][m0]))

    # How much the Marchetti flags matter (central fits, no draws).
    base = kin0 & cuts["0 < parallax_error/parallax < 0.1"] & cuts["RUWE < 1.4"]
    cut_flow = {"before the flags": int(base.sum())}
    cut_flow.update({f"fail {name}": int((base & ~cuts[name]).sum()) for name in MARCHETTI_FLAGS})
    cut_flow["after all cuts"] = int(m0.sum())
    no_gof = base & np.all([cuts[n] for n in MARCHETTI_FLAGS if n != "astrometric_gof_al < 3"],
                           axis=0)
    variants = {}
    for name, mm in (("no Marchetti flags (RUWE and parallax cuts only)", base),
                     ("all flags except astrometric_gof_al < 3", no_gof)):
        variants[name] = {"n": int(mm.sum()),
                          **summarise(marginal_ve(log_post(g0["speed"][mm], g0["r"][mm]))),
                          "fastest": float(g0["speed"][mm].max())}

    # Monte Carlo + bootstrap. The catalogue cuts are fixed; the draws only move
    # stars across D < 3 kpc, v_phi < 0 and v > v_min.
    rng = np.random.default_rng(seed)
    tt = t[q]
    if distances == "inverse_parallax":
        tt["parallax"] = np.asarray(tt["parallax"], float) - parallax_zp
        tt["parallax_error"] = np.hypot(np.asarray(tt["parallax_error"], float), parallax_sys)
    else:
        dq, sq = d0[q], d_sd[q]
    acc = np.zeros_like(VE_GRID)
    n_sel = []
    speed_draws = []
    for i in range(n_draws):
        p, pa, pd, rv = (a[0] for a in C.sample_astrometry(tt, 1, rng))
        if distances == "inverse_parallax":
            with np.errstate(divide="ignore"):
                d = np.where(p > 0, 1.0 / p, -1.0)
        else:  # Gaussian in distance, independent of the proper motions (D19)
            d = dq + sq * rng.standard_normal(dq.size)
        g = _speeds(tt, d, pa, pd, rv)
        if i < N_ERR_DRAWS:
            speed_draws.append(np.where(d > 0, g["speed"], np.nan))
        idx = np.flatnonzero(select(g, d))
        idx = rng.choice(idx, size=idx.size, replace=True)  # bootstrap
        n_sel.append(int(idx.size))
        acc += marginal_ve(log_post(g["speed"][idx], g["r"][idx]))
    p_mc = acc / acc.sum()

    # This project's likelihood on the central sample, with speed errors from the draws.
    err = np.nanstd(np.array(speed_draws), axis=0)
    mq = kin0[q]
    ours = convolved_fit(g0["speed"][q][mq], err[mq], g0["r"][q][mq])

    return {"distances": distances, "parallax_zp": parallax_zp, "parallax_sys": parallax_sys,
            "n_central": int(m0.sum()), "n_draws_median": float(np.median(n_sel)),
            "central": summarise(p_central), "mc_bootstrap": summarise(p_mc),
            "our_likelihood": ours, "cut_flow": cut_flow, "variants_central": variants,
            "pdf_central": p_central, "pdf_mc": p_mc, "ve_grid": VE_GRID,
            "speeds": g0["speed"][m0], "speed_err": err[mq], "dist": d0[m0],
            "source_id": np.asarray(t["source_id"])[m0]}


def mock_bias(n_mocks: int = 20, n_draws: int = 200, *, vesc: float = 530.0, k: float = 2.0,
              n: int = 240, err_range=(10.0, 35.0), seed: int = 1000) -> dict:
    """Both error treatments on mock tails with a known escape speed: n stars
    observed above v_min, true speeds from (vesc - v)^k down to 150 km/s,
    Gaussian speed errors uniform in err_range (km/s), all at r = R0. Returns
    the mean and spread over the mocks of D19's central fit, D19's Monte Carlo
    + bootstrap, and this project's convolved likelihood."""
    import escape_fit as EF

    g1 = np.array([0.0])
    vgrid = np.arange(400.0, 900.0, 1.0)
    out = {"central": [], "mc_bootstrap": [], "our_likelihood": []}
    for m in range(n_mocks):
        rng = np.random.default_rng(seed + m)
        v_obs, sig = np.empty(0), np.empty(0)
        while v_obs.size < n:
            u = rng.random(4000)
            vt = vesc - (vesc - 150.0) * u ** (1.0 / (k + 1))
            e = rng.uniform(*err_range, vt.size)
            vo = vt + e * rng.standard_normal(vt.size)
            keep = vo > VMIN
            v_obs, sig = np.concatenate([v_obs, vo[keep]]), np.concatenate([sig, e[keep]])
        v, e, r = v_obs[:n], sig[:n], np.full(n, R0)
        out["central"].append(summarise(marginal_ve(log_post(v, r, gamma_grid=g1)))["median"])
        acc = np.zeros_like(VE_GRID)
        for _ in range(n_draws):
            vv = v + e * rng.standard_normal(n)
            idx = np.flatnonzero(vv > VMIN)
            idx = rng.choice(idx, idx.size, replace=True)
            acc += marginal_ve(log_post(vv[idx], r[idx], gamma_grid=g1))
        out["mc_bootstrap"].append(summarise(acc / acc.sum())["median"])
        ll = EF.log_likelihood_grid(v, e, VMIN, vgrid, K_GRID)
        out["our_likelihood"].append(float(EF.posterior_summary(vgrid, ll - np.log(vgrid)[:, None], 1)["median"]))
    res = {"truth": vesc, "k": k, "n_stars": n, "n_mocks": n_mocks, "n_draws": n_draws,
           "speed_errors": list(err_range)}
    for key, x in out.items():
        x = np.asarray(x)
        res[key] = {"mean": float(x.mean()), "sd": float(x.std(ddof=1)),
                    "mean_err": float(x.std(ddof=1) / np.sqrt(x.size))}
    return res


def _run_recipe(args):
    key, kwargs, n_draws, seed = args
    return key, run(n_draws=n_draws, seed=seed, **kwargs)


def run_and_save(n_draws: int = 1000, seed: int = 19, verbose: bool = True,
                 workers: int = 5) -> dict:
    """Run the reproduction (all RECIPES, in parallel) and cache it:
    data/derived/escape_d19.json (+ .npz, the main recipe's posteriors)."""
    import json

    import escape_run as ER
    from config import DERIVED_DIR

    jobs = [(key, kw, n_draws, seed) for key, _, kw in RECIPES]
    with ProcessPoolExecutor(max_workers=min(workers, len(jobs) + 1)) as pool:
        mock = pool.submit(mock_bias)
        res = dict(pool.map(_run_recipe, jobs))
        mock = mock.result()
    r = res["main"]
    out = {k: r[k] for k in ("distances", "parallax_zp", "parallax_sys", "n_central",
                             "n_draws_median", "central", "mc_bootstrap", "our_likelihood",
                             "cut_flow", "variants_central")}
    out["recipes"] = {key: {"label": label, "n_central": res[key]["n_central"],
                            "n_draws_median": res[key]["n_draws_median"],
                            "central": res[key]["central"], "mc_bootstrap": res[key]["mc_bootstrap"],
                            "our_likelihood": res[key]["our_likelihood"]}
                      for key, label, _ in RECIPES}
    out["mock_check"] = mock
    out["published"] = {"median": 528.0, "minus": 25.0, "plus": 24.0, "n_approx": 240,
                        "note": ("Deason et al. (2019): 528 +24 -25 km/s (k prior 1-2.5) from N ~ 240 "
                                 "counter-rotating stars faster than 300 km/s")}
    out["mass_d19"] = ER.masses(out["mc_bootstrap"])
    order = np.argsort(r["speeds"])[::-1]
    out["fastest"] = [{"source_id": int(r["source_id"][i]), "speed": float(r["speeds"][i]),
                       "speed_err": float(r["speed_err"][i]), "dist_kpc": float(r["dist"][i])}
                      for i in order[:8]]
    out["median_speed_error"] = {"all": float(np.median(r["speed_err"])),
                                 "fastest_20": float(np.median(r["speed_err"][order[:20]]))}
    (DERIVED_DIR / "escape_d19.json").write_text(json.dumps(out, indent=1))
    np.savez(DERIVED_DIR / "escape_d19.npz", ve_grid=r["ve_grid"], pdf_central=r["pdf_central"],
             pdf_mc=r["pdf_mc"], speeds=r["speeds"], speed_err=r["speed_err"], dist=r["dist"],
             source_id=r["source_id"])
    if verbose:
        print("  Deason et al. (2019) rebuilt on Gaia DR2 (published 528 +24 -25 km/s from ~240 stars):")
        for key, label, _ in RECIPES:
            x = out["recipes"][key]
            c, m = x["central"], x["mc_bootstrap"]
            o = x["our_likelihood"]
            print(f"    {label}: {x['n_central']} stars; v_esc = {c['median']:.0f} +{c['plus']:.0f} "
                  f"-{c['minus']:.0f} (central), {m['median']:.0f} +{m['plus']:.0f} "
                  f"-{m['minus']:.0f} km/s (errors + bootstrap); our likelihood {o['median']:.0f} "
                  f"+{o['plus']:.0f} -{o['minus']:.0f}")
        print(f"    mock tails (v_esc = {mock['truth']:.0f}, {mock['n_mocks']} mocks of {mock['n_stars']} stars): "
              + ", ".join(f"{k} {mock[k]['mean']:.1f} +- {mock[k]['mean_err']:.1f}"
                          for k in ("central", "mc_bootstrap", "our_likelihood")))
    return out


if __name__ == "__main__":
    run_and_save()
