"""All Monte Carlo experiments of the project, and their summaries.

    python analysis.py          # runs what is not cached yet, writes data/derived/analysis.json

Every experiment is a *simulation* (ground rule 1) whose initial conditions are measurements.
The summaries count, for each experiment, the fraction of realisations in which the Milky Way and
M31 merge within 10 Gyr (true Gyr unless the physics says otherwise), with a 68% Wilson
interval, and the median merger time.
"""

from __future__ import annotations

import json
import time
from dataclasses import replace

import numpy as np

import config as cfg
import inputs
import montecarlo as mc
import orbits
import timing

OUT_PATH = cfg.DERIVED_DIR / "analysis.json"
CURVES_PATH = cfg.DERIVED_DIR / "curves.npz"

GALAXY_SETS = {
    "MW-M31": ("MW", "M31"),
    "MW-M31-M33": ("MW", "M31", "M33"),
    "MW-M31-LMC": ("MW", "M31", "LMC"),
    "MW-M31-M33-LMC": ("MW", "M31", "M33", "LMC"),
}
INPUT_SETS = [inputs.SAWALA, inputs.WU2026, inputs.WU_DR4, inputs.DR4_SAWALA_REST, inputs.J7_INPUTS]
N_MAIN = 10000
N_BIG = 50000
N_MAP = 120000
T_GRID = np.round(np.arange(0.0, 10.0001, 0.05), 4)

P_SAWALA = orbits.SAWALA_PHYSICS
P_TRUE = orbits.TRUE_TIME

#: Physics variants, each a change to the true-time model.
PHYSICS_VARIANTS = [
    P_TRUE,
    replace(P_TRUE, name="dt_half", dt=0.0005, label="half the time step"),
    replace(P_TRUE, name="no_df", df="none", label="no dynamical friction"),
    replace(P_TRUE, name="df_half", df_scale=0.5, label="friction × 0.5"),
    replace(P_TRUE, name="df_double", df_scale=2.0, label="friction × 2"),
    replace(P_TRUE, name="df_hier", df="hierarchical", label="friction on the satellite only"),
    replace(P_TRUE, name="lnl_floor", lnl_floor=True, label="no anti-friction (ln Λ ≥ 0)"),
    replace(P_TRUE, name="nfw_gravity", gravity="nfw", label="extended NFW gravity"),
    replace(P_TRUE, name="lambda", lam=orbits.LAMBDA_COEFF, label="with the cosmological constant"),
    replace(P_TRUE, name="merge10", merge_r=10.0, label="merger radius 10 kpc"),
    replace(P_TRUE, name="merge30", merge_r=30.0, label="merger radius 30 kpc"),
    replace(P_TRUE, name="soft10", softening=10.0, label="softening 10 kpc"),
    replace(P_TRUE, name="soft30", softening=30.0, label="softening 30 kpc"),
    replace(P_TRUE, name="refresh", refresh=True, label="forces recomputed after each merger"),
]


# --- summarising one run -------------------------------------------------------------------

def _chain(rm, into, s, i):
    seq = [(i, -1)]
    while rm[s, i] >= 0:
        seq.append((into[s, i], rm[s, i]))
        i = into[s, i]
    return seq


def m33_fates(res: dict, t_end_gyr: float) -> dict:
    """What happens to M33 within the run: absorbed by M31 before the MW-M31 merger, by the
    merged remnant after it, by the Milky Way first, or still free at the end."""
    bodies = list(res["bodies"])
    if "M33" not in bodies:
        return {}
    i33, i31, imw = bodies.index("M33"), bodies.index("M31"), bodies.index("MW")
    rm, into = res["rm_step"], res["rm_into"]
    t_mw31 = mc.merger_times_gyr(res, "MW", "M31")
    counts = dict(into_m31_first=0, into_remnant_after=0, into_mw_first=0, other=0, free=0)
    times = []
    dt = float(res["dt"]) * cfg.CODE_TIME_GYR
    for s in range(rm.shape[0]):
        if rm[s, i33] < 0 or (rm[s, i33] + 1) * dt > t_end_gyr + 1e-9:
            counts["free"] += 1
            continue
        t33 = (rm[s, i33] + 1) * dt
        times.append(t33)
        host = into[s, i33]
        if np.isfinite(t_mw31[s]) and t33 >= t_mw31[s] - 1e-9:
            counts["into_remnant_after"] += 1      # the MW and M31 had already merged
        elif host == i31:
            counts["into_m31_first"] += 1
        elif host == imw:
            counts["into_mw_first"] += 1
        else:
            counts["other"] += 1                   # e.g. a light M33 swallowed by a heavy LMC
    n = rm.shape[0]
    out = {k: v / n for k, v in counts.items()}
    out["median_t_any"] = float(np.median(times)) if times else float("nan")
    return out


def summarize(res: dict, t_end_gyr: float) -> dict:
    t = mc.merger_times_gyr(res, "MW", "M31")
    merged = np.isfinite(t) & (t <= t_end_gyr + 1e-9)
    n, k = len(t), int(merged.sum())
    p, lo, hi = mc.fraction_ci(k, n)
    q = np.percentile(t[merged], [16, 50, 84]) if k else [np.nan] * 3
    dt_gyr = float(res["dt"]) * cfg.CODE_TIME_GYR
    bodies = list(res["bodies"])
    dmin = res["dmin"][:, orbits.pair_index(0, 1, len(bodies))]
    peri_ok = res["peri_step"] >= 0
    out = dict(n=n, k=k, p=p, p_lo=lo, p_hi=hi, t16=float(q[0]), t50=float(q[1]), t84=float(q[2]),
               t_end_gyr=t_end_gyr,
               peri_t50=float(np.median(res["peri_step"][peri_ok] * dt_gyr)) if peri_ok.any() else None,
               peri_d50=float(np.nanmedian(res["peri_d"][peri_ok])) if peri_ok.any() else None,
               dmin_lt_200=float(np.mean(dmin < 200)))
    if "LMC" in bodies:
        tl = mc.merger_times_gyr(res, "LMC", "MW")
        ml = np.isfinite(tl)
        out["lmc_p"] = float(np.mean(ml))
        out["lmc_t50"] = float(np.median(tl[ml])) if ml.any() else None
    if "M33" in bodies:
        out["m33"] = m33_fates(res, t_end_gyr)
    return out


def curve(res: dict) -> np.ndarray:
    t = mc.merger_times_gyr(res, "MW", "M31")
    return np.array([np.mean(np.isfinite(t) & (t <= tg + 1e-9)) for tg in T_GRID])


# --- the experiments -----------------------------------------------------------------------------

def main_grid(curves: dict) -> dict:
    """Every input set x every galaxy set, in Sawala et al.'s time units and in true Gyr."""
    out = {}
    for sc in INPUT_SETS:
        for gname, gal in GALAXY_SETS.items():
            for ph in (P_SAWALA, P_TRUE):
                n = N_BIG if (gname == "MW-M31-M33-LMC" and sc.name in ("sawala", "wu_dr4", "j7")) else N_MAIN
                res = mc.simulate(sc, ph, n, galaxies=gal)
                key = f"{sc.name}|{gname}|{ph.name}"
                out[key] = summarize(res, ph.t_end_gyr)
                curves[key] = curve(res)
    return out


def variants(curves: dict) -> dict:
    out = {}
    for sc in (inputs.SAWALA, inputs.J7_INPUTS):
        for ph in PHYSICS_VARIANTS:
            res = mc.simulate(sc, ph, N_MAIN, galaxies=GALAXY_SETS["MW-M31-M33-LMC"])
            key = f"{sc.name}|{ph.name}"
            out[key] = dict(label=ph.label, **summarize(res, 10.0))
            curves["variant|" + key] = curve(res)
    return out


def pm_ladder() -> dict:
    """Each M31 proper-motion measurement, every other input as Sawala et al., 4 bodies, 10 Gyr."""
    out = {}
    for key, label, pm in PM_LADDER():
        sc = inputs.SAWALA.with_(f"ladder_{key}", label, **pm)
        res = mc.simulate(sc, P_TRUE, N_MAIN)
        out[key] = dict(label=label, pmra=pm["pm_ra_cosdec_M31"], pmdec=pm["pm_dec_M31"],
                        **summarize(res, 10.0))
    return out


def PM_LADDER():
    return inputs.PM_LADDER


PM_BOX = dict(ra=(-10.0, 110.0), dec=(-100.0, 20.0))


def pm_map(base: inputs.Scenario, n: int = N_MAP, bins: float = 5.0, galaxies=None) -> dict:
    """Merger probability over M31's proper motion (uniform box), every other input sampled."""
    samples = mc.uniform_box(mc.draw(base, n), "M31", PM_BOX["ra"], PM_BOX["dec"])
    res = mc.simulate(base, P_TRUE, n, samples=samples, tag=f"pmbox{PM_BOX}", galaxies=galaxies)
    merged = mc.merged_within(res, 10.0)
    ra, dec = samples["pm_ra_cosdec_M31"], samples["pm_dec_M31"]
    ex = np.arange(PM_BOX["ra"][0], PM_BOX["ra"][1] + 1e-9, bins)
    ey = np.arange(PM_BOX["dec"][0], PM_BOX["dec"][1] + 1e-9, bins)
    num, _, _ = np.histogram2d(ra, dec, [ex, ey], weights=merged.astype(float))
    den, _, _ = np.histogram2d(ra, dec, [ex, ey])
    return dict(edges_ra=ex, edges_dec=ey, merged=num, total=den, n=n,
                tvt=_tangential_velocity_grid(base, ex, ey))


def _tangential_velocity_grid(base, ex, ey):
    """M31's tangential velocity relative to the MW (km/s) at the cell centres, other inputs central."""
    import coords
    cx, cy = 0.5 * (ex[1:] + ex[:-1]), 0.5 * (ey[1:] + ey[:-1])
    X, Y = np.meshgrid(cx, cy, indexing="ij")
    ra, dec = coords.sky_position("M31")
    pr = base.priors
    x, v = coords.to_galactocentric(ra, dec, pr["dmod_M31"][0], X, Y, pr["vr_M31"][0])
    return coords.radial_tangential(x, v)[2]


def head_on_pm(base: inputs.Scenario, galaxies=("MW", "M31")) -> tuple[float, float]:
    """The proper motion (uas/yr) with which M31 comes straight at the Milky Way, every other input at
    its central value. If M33 is among ``galaxies``, it is the centre of mass of M31 and M33 that has
    to do so; if the LMC is, the target is the centre of mass of the Milky Way and the LMC.
    Velocity is linear in proper motion, so this is exact."""
    import coords
    pr = base.priors

    def centre_of_mass(names, pm_m31):
        m = np.array([pr[f"m_{g}"][0] for g in names])
        x, v = np.zeros((len(names), 3)), np.zeros((len(names), 3))      # the Milky Way stays at the origin
        for i, g in enumerate(names):
            if g != "MW":
                pm = pm_m31 if g == "M31" else (pr[f"pm_ra_cosdec_{g}"][0], pr[f"pm_dec_{g}"][0])
                x[i], v[i] = coords.to_galactocentric(*coords.sky_position(g), pr[f"dmod_{g}"][0], *pm, pr[f"vr_{g}"][0])
        return m @ x / m.sum(), m @ v / m.sum()

    def sideways(pm_m31):
        x, v = centre_of_mass([g for g in ("M31", "M33") if g in galaxies], pm_m31)
        x0, v0 = centre_of_mass([g for g in ("MW", "LMC") if g in galaxies], pm_m31)
        e = (x - x0) / np.linalg.norm(x - x0)
        return (v - v0) - ((v - v0) @ e) * e

    s0 = sideways((0.0, 0.0))
    jac = np.stack([sideways((1.0, 0.0)) - s0, sideways((0.0, 1.0)) - s0], axis=1)
    q = np.linalg.lstsq(jac, -s0, rcond=None)[0]
    return float(q[0]), float(q[1])


def merging_discs(maps: dict) -> dict:
    """Centre and area of the merging region in M31's proper-motion plane, for each galaxy set.

    Every pixel counts with its merger probability. With the Milky Way and M31 alone the region has
    to be centred on the head-on point. The LMC moves that point, and so does M33 as long as it stays
    with M31 (it does with Sawala et al.'s inputs, mostly not with Gaia DR4's). M33 also widens the
    region: M31's own drift then counts only for its share of the pair's mass."""
    out = {}
    for sc in (inputs.SAWALA, inputs.J7_INPUTS):
        out[sc.name] = dict(head_on=head_on_pm(sc), sets={})
        for gname, gal in GALAXY_SETS.items():
            m = maps[sc.name] if gname == "MW-M31-M33-LMC" else pm_map(sc, n=N_MAP // 2, galaxies=gal)
            ex, ey = m["edges_ra"], m["edges_dec"]
            X, Y = np.meshgrid(0.5 * (ex[1:] + ex[:-1]), 0.5 * (ey[1:] + ey[:-1]), indexing="ij")
            p = m["merged"] / np.maximum(m["total"], 1)
            out[sc.name]["sets"][gname] = dict(
                centre=[float((p * X).sum() / p.sum()), float((p * Y).sum() / p.sum())],
                head_on=head_on_pm(sc, gal), area=float(p.sum() * (ex[1] - ex[0]) * (ey[1] - ey[0])), n=int(m["n"]))
    return out


def newest_pms_by_galaxies() -> dict:
    """The two newest M31 proper motions with each galaxy set, other inputs as Sawala et al.: DR4's is
    nearer to head-on, but the LMC moves the merging region towards DR3's."""
    out = {}
    for key, label, pm in inputs.PM_LADDER:
        if key not in ("dr3_5p", "dr4_wu"):
            continue
        sc = inputs.SAWALA.with_(f"ladder_{key}", label, **pm)
        out[key] = {g: summarize(mc.simulate(sc, P_TRUE, N_MAIN, galaxies=gal), 10.0)["p"]
                    for g, gal in GALAXY_SETS.items()}
    return out


def wu_counts() -> dict:
    """The counts of Wu et al. (2026) and Wu, Huang & Zhang (2026), who ran Sawala et al.'s code.

    M33's fate is counted as that code counts it: its "M33-M31 merger" is the step at which either of
    the two was absorbed by anything, so M33 falling into the Milky Way is included in 'before'."""
    dr4 = mc.simulate(inputs.WU_DR4, P_SAWALA, N_BIG, galaxies=GALAXY_SETS["MW-M31-M33-LMC"])
    out = dict(dr4_first_10000=int(mc.merged_within(dr4, 10.0)[:10000].sum()))
    for name, sc, n in (("dr3", inputs.WU2026, N_MAIN), ("sawala", inputs.SAWALA, N_BIG)):
        res = mc.simulate(sc, P_SAWALA, n, galaxies=GALAXY_SETS["MW-M31-M33-LMC"])
        s = mc.sawala_summary(res)
        a, b = s["idx_merger_M33_M31"], s["idx_merger_M31_MW"]
        before, after = (a >= 0) & ((b < 0) | (a < b)), (a >= 0) & (b >= 0) & (a > b)
        out[name] = dict(n=n, merged=int(mc.merged_within(res, 10.0).sum()),
                         m33_before=float(before.mean()), m33_after=float(after.mean()),
                         m33_none=float((~before & ~after).mean()),
                         m33_before_into_mw=float((before & (m33_host(res) == "MW")).mean()))
    return out


def m33_host(res: dict) -> np.ndarray:
    """The galaxy that absorbed M33 in each realisation ('' if none did)."""
    bodies = list(res["bodies"])
    into = res["rm_into"][:, bodies.index("M33")]
    return np.array([bodies[i] if i >= 0 else "" for i in into])


def tornado(sc: inputs.Scenario, n: int = N_BIG) -> list[dict]:
    """How strongly each input decides the outcome: merger probability among the realisations
    in the lowest and highest third of that input (4 bodies, 10 Gyr)."""
    res = mc.simulate(sc, P_TRUE, n)
    merged = mc.merged_within(res, 10.0)
    rows = []
    for name in inputs.SAMPLING_ORDER:
        if name.endswith("_SMC"):
            continue
        x = res[f"in_{name}"]
        lo, hi = np.quantile(x, [1 / 3, 2 / 3])
        rows.append(dict(name=name, p_low=float(merged[x <= lo].mean()), p_high=float(merged[x >= hi].mean()),
                         prior=list(sc.priors[name])))
    rows.sort(key=lambda r: -abs(r["p_high"] - r["p_low"]))
    return rows


def timing_experiments(n: int = 4000, seed: int = 7) -> dict:
    """The timing argument: historical reproductions and a Monte Carlo over today's inputs."""
    import coords
    out = dict(kahn_woltjer_1959=timing.kahn_woltjer_1959(),
               li_white_2008=timing.radial_timing(784.0, -130.0, 13.73),
               vdm2012a_radial=timing.radial_timing(774.0, -109.3, 13.75),
               vdm2012a_tangential=timing.kepler_timing(774.0, -109.3, 17.0, 13.75))
    # Partridge, Lahav & Hoffman (2013): the same with Omega_L = 0.69, H0 = 67.4, t = 13.81 Gyr
    h0 = 67.4 / 1000.0 * timing.KMS
    out["partridge2013"] = [
        dict(r=r, v=v, published=pub,
             ours=[timing.radial_timing(r, v, 13.81)["mass"] / 1e12,
                   timing.lambda_timing(r, v, 13.81, lam_gyr2=0.69 * h0 * h0)["mass"] / 1e12])
        for r, v, pub in ((784.0, -130.0, [5.30, 5.95]), (770.0, -109.3, [4.17, 4.73]))]
    age, age_err = _cosmic_age()
    out["age"] = dict(t=age, err=age_err)
    rng = np.random.default_rng(seed)
    ra, dec = coords.sky_position("M31")
    ral, decl = coords.sky_position("LMC")
    res = {}
    ladder = {k: (lab, pm) for k, lab, pm in inputs.PM_LADDER}
    for key in ("hst2012", "edr3", "dr3_5p", "dr4_wu"):
        label, pm = ladder[key]
        pr = dict(inputs.SAWALA.priors)
        pr.update(pm)
        dm = rng.normal(*pr["dmod_M31"], n)
        vr = rng.normal(*pr["vr_M31"], n)
        pa = rng.normal(*pr["pm_ra_cosdec_M31"], n)
        pd = rng.normal(*pr["pm_dec_M31"], n)
        t = rng.normal(age, age_err, n)
        x, v = coords.to_galactocentric(ra, dec, dm, pa, pd, vr)
        r, vrad, vt = coords.radial_tangential(x, v)
        m_rad = np.array([timing.radial_timing(r[i], vrad[i], t[i])["mass"] for i in range(n)])
        m_tan = np.array([timing.kepler_timing(r[i], vrad[i], vt[i], t[i])["mass"] for i in range(n)])
        # LMC reflex: M31 relative to the MW+LMC barycentre (LMC inputs as Sawala et al.)
        xl, vl = coords.to_galactocentric(ral, decl, rng.normal(*pr["dmod_LMC"], n),
                                          rng.normal(*pr["pm_ra_cosdec_LMC"], n),
                                          rng.normal(*pr["pm_dec_LMC"], n), rng.normal(*pr["vr_LMC"], n))
        m_mw = np.clip(rng.normal(*pr["m_MW"], n), 40, None)
        m_lmc = np.clip(rng.normal(*pr["m_LMC"], n), 1, None)
        xb, vb = timing.barycentre_relative(x, v, xl, vl, m_mw, m_lmc)
        rb, vrb, vtb = coords.radial_tangential(xb, vb)
        m_lmc_rad = np.array([timing.radial_timing(rb[i], vrb[i], t[i])["mass"] for i in range(n)])
        sub = slice(0, min(n, 600))
        m_lam = np.array([timing.lambda_timing(r[i], vrad[i], t[i])["mass"] for i in range(n)[sub]])
        q = lambda a: [float(v) for v in np.percentile(a, [16, 50, 84])]
        res[key] = dict(label=label, r=q(r), v_rad=q(vrad), v_tan=q(vt), mass_radial=q(m_rad),
                        mass_tangential=q(m_tan), mass_lmc_barycentre=q(m_lmc_rad),
                        v_rad_barycentre=q(vrb), mass_lambda=q(m_lam),
                        lambda_ratio=float(np.median(m_lam / m_rad[sub])))
    out["monte_carlo"] = res
    pr = inputs.SAWALA.priors
    out["halo_sum"] = dict(mean=(pr["m_MW"][0] + pr["m_M31"][0]) * 1e10,
                           sigma=float(np.hypot(pr["m_MW"][1], pr["m_M31"][1])) * 1e10)
    # the radial orbit of central values, Big Bang to head-on collision
    pm4 = ladder["dr4_wu"][1]
    x, v = coords.to_galactocentric(ra, dec, pr["dmod_M31"][0], pm4["pm_ra_cosdec_M31"][0],
                                    pm4["pm_dec_M31"][0], pr["vr_M31"][0])
    r0, vr0, vt0 = coords.radial_tangential(x, v)
    out["central_orbit"] = dict(r=float(r0), v_rad=float(vr0), v_tan=float(vt0),
                                **timing.radial_timing(float(r0), float(vr0), age))
    return out


def _cosmic_age() -> tuple[float, float]:
    """The age of the Universe from D3 (our Planck fit) if it has been run, else Planck 2018."""
    try:
        d3 = json.loads(cfg.D3_RESULTS.read_text())
        a = d3["fit"]["derived"]["age"]
        return float(a["value"]), float(a["error"])
    except Exception:
        return 13.797, 0.023


def run_all() -> dict:
    t0 = time.time()
    curves = {}
    results = dict(t_grid=T_GRID.tolist())
    print("Timing argument", flush=True)
    results["timing"] = timing_experiments()
    print("Main grid: input sets x galaxy sets", flush=True)
    results["grid"] = main_grid(curves)
    print("Physics variants", flush=True)
    results["variants"] = variants(curves)
    print("Proper-motion ladder", flush=True)
    results["ladder"] = pm_ladder()
    print("Sensitivity", flush=True)
    results["tornado"] = {sc.name: tornado(sc) for sc in (inputs.SAWALA, inputs.J7_INPUTS)}
    print("Proper-motion maps", flush=True)
    maps = {sc.name: pm_map(sc) for sc in (inputs.SAWALA, inputs.J7_INPUTS)}
    np.savez_compressed(cfg.DERIVED_DIR / "pm_maps.npz",
                        **{f"{k}_{f}": v for k, m in maps.items() for f, v in m.items()})
    print("Merging region with and without the satellites", flush=True)
    results["merging_disc"] = merging_discs(maps)
    results["newest_pms"] = newest_pms_by_galaxies()
    results["wu_counts"] = wu_counts()
    np.savez_compressed(CURVES_PATH, t_grid=T_GRID, **{k.replace("|", "__"): v for k, v in curves.items()})
    results["runtime_s"] = time.time() - t0
    OUT_PATH.write_text(json.dumps(results, indent=1, default=float))
    return results


if __name__ == "__main__":
    run_all()
