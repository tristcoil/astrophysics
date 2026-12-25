"""Joint halo fits: which halo is consistent with all four measurements?

Cases (each sampled with emcee, see halo_fit.py):

* each measurement alone (where it constrains a halo at all), and
* everything together, for NFW, Einasto, Burkert (cored) and gNFW haloes;
* the 'light halo' test: Einasto haloes with a free shape fitted to the
  rotation curve alone -- the kind of fit that gave ~2e11 Msun in 2023 --
  are then confronted with the escape speed and the distant tracers.
"""

from __future__ import annotations

import os

# one BLAS thread per worker process: the fits run in parallel processes
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json  # noqa: E402
import math  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402

import halo_fit as H  # noqa: E402
import tracers as T  # noqa: E402
from config import DERIVED_DIR, RAW_DIR  # noqa: E402


def our_curve() -> H.RotationCurve:
    """This project's curve (rotation_run.py): statistical errors, the
    covariance of the correlated systematics, and a fitted intrinsic scatter."""
    z = np.load(DERIVED_DIR / "rotation_curve.npz")
    stat = 0.5 * (z["stat_minus"] + z["stat_plus"])
    return H.RotationCurve(z["R"], z["vc"], stat, "this work (APOGEE DR17 + Gaia DR3)",
                           sys_cov=z["sys_cov"], jitter="free")


def our_vc_r0() -> tuple[float, float]:
    """v_c at R0 from the straight-line fit to our curve, total error."""
    f = json.loads((DERIVED_DIR / "rotation_results.json").read_text())["linear_fits"]["with_systematics"]
    return f["v0"], float(np.hypot(f["v0_stat"], f["v0_sys"]))


def eilers_curve(r_min: float = 5.0) -> H.RotationCurve:
    """Eilers et al. (2019) as published: their bootstrap errors, their
    systematic budget as a diagonal term (Fig. 4: about 2-3 % inside 15 kpc
    rising to ~10 % at 25 kpc, approximated as 2 % + 0.5 %/kpc beyond 15
    kpc) and a fitted intrinsic scatter."""
    a = np.loadtxt(RAW_DIR / "published" / "eilers19_vc.txt")
    m = a[:, 0] > r_min
    frac = 0.02 + 0.005 * np.clip(a[m, 0] - 15.0, 0, None)
    return H.RotationCurve(a[m, 0], a[m, 1], 0.5 * (a[m, 2] + a[m, 3]), "Eilers et al. 2019",
                           sys_cov=np.diag((frac * a[m, 1]) ** 2), jitter="free")


def published_curve(name: str, label: str, r_min: float = 5.0) -> H.RotationCurve:
    """A published curve with the errors its authors fitted: Ou et al. (2024)
    bootstrap errors only, Jiao et al. (2023) errors including systematics;
    no extra scatter -- as in the papers' own halo fits."""
    a = np.loadtxt(RAW_DIR / "published" / f"{name}_vc.txt")
    m = a[:, 0] > r_min
    err = a[m, 2] if name == "jiao23" else 0.5 * (a[m, 2] + a[m, 3])
    return H.RotationCurve(a[m, 0], a[m, 1], err, label)


def escape_constraint(wide_k: bool = False) -> H.EscapeSpeed:
    """The escape-speed likelihood: the tail fit's posterior with its 1/v_esc
    prior divided out. wide_k: the tail's power k free over 0.5-6 instead
    of Deason et al. (2019)'s [1, 2.5] (the largest systematic of route 2)."""
    if wide_k:
        z = np.load(DERIVED_DIR / "escape_main.npz")
        grid, lp = z["vesc_grid"], z["logpost_wide"]
        pdf = np.exp(lp - lp.max()).sum(axis=1)  # marginalised over k (flat prior)
    else:
        d = json.loads((DERIVED_DIR / "escape_results.json").read_text())
        grid, pdf = np.array(d["pdf_vesc"]["grid"]), np.array(d["pdf_vesc"]["pdf"])
    return H.EscapeSpeed(grid, pdf * grid)


def density_constraint() -> H.LocalDensity | None:
    path = DERIVED_DIR / "local_summary.json"
    if not path.exists():
        return None
    d = json.loads(path.read_text())
    return H.LocalDensity(d["rho_dm"], d["rho_dm_err"])


def tracer_set(which: str = "both") -> H.TracerSet:
    t = T.default_sample()
    if which == "gc":
        t = t.subset(t.kind == "gc")
    elif which == "sat":
        t = t.subset(t.kind == "sat")
    return H.TracerSet(t)


def _run_case(case: dict) -> dict:
    import warnings

    warnings.filterwarnings("ignore")
    fit = H.JointFit(case["profile"], rc=case.get("rc"), vesc=case.get("vesc"), rho=case.get("rho"),
                     tracers=case.get("tracers"), reflex=case.get("reflex", False),
                     c_prior=case.get("c_prior", "flat"), alpha_prior=case.get("alpha_prior", (0.17, 0.05)))
    r = H.run_mcmc(fit, n_walkers=case.get("walkers", 32), n_steps=case.get("steps", 5000),
                   burn=case.get("burn", 1500), seed=case.get("seed", 1))
    d = H.derived(fit, r["chain"])
    out = {"label": case["label"], "profile": case["profile"], "names": r["names"],
           "max_log_prob": r["max_log_prob"], "acceptance": r["acceptance"],
           "tau": [float(x) for x in r["tau"]],
           "params": {n: H.summarise(r["chain"][:, i]) for i, n in enumerate(r["names"])},
           "derived": {k: H.summarise(v) for k, v in d.items()}}
    np.savez(DERIVED_DIR / f"chain_{case['key']}.npz", chain=r["chain"][::10], log_prob=r["log_prob"][::10],
             names=np.array(r["names"]), **{f"d_{k}": v for k, v in d.items()})
    return out


def cases(rc, rc_eilers, rc_ou, rc_jiao, vc_r0, vesc, rho, tr_both, tr_gc, tr_sat, vesc_wide=None) -> list:
    out = []
    add = lambda key, label, profile, **kw: out.append({"key": key, "label": label, "profile": profile, **kw})
    add("gc", "globular clusters (r > 15 kpc)", "nfw", tracers=tr_gc, c_prior="dutton_maccio")
    add("sat", "satellites (30-300 kpc)", "nfw", tracers=tr_sat, c_prior="dutton_maccio")
    add("sat_reflex", "satellites, LMC reflex fitted", "nfw", tracers=tr_sat, reflex=True,
        c_prior="dutton_maccio")
    add("tr_reflex", "clusters + satellites, LMC reflex fitted", "nfw", tracers=tr_both, reflex=True,
        c_prior="dutton_maccio")
    v0, ev0 = vc_r0
    add("vesc", f"escape speed + v_c(R0) = {v0:.0f} +- {ev0:.0f}", "nfw", vesc=vesc,
        rc=H.RotationCurve(np.array([8.122]), np.array([v0]), np.array([ev0]), "v_c(R0)"),
        c_prior="dutton_maccio")
    for prof in ("nfw", "einasto", "burkert"):
        add(f"rc_{prof}", f"rotation curve only ({prof})", prof, rc=rc)
    # the 'light halo': Einasto with a free shape, as in Ou et al. 2024 / Jiao et al. 2023
    add("rc_einasto_free", "rotation curve only (Einasto, free shape)", "einasto", rc=rc, alpha_prior=None)
    add("eilers_einasto_free", "Eilers et al. curve only (Einasto, free shape)", "einasto", rc=rc_eilers,
        alpha_prior=None)
    add("ou_einasto_free", "Ou et al. curve, their errors (Einasto, free shape)", "einasto", rc=rc_ou,
        alpha_prior=None)
    add("jiao_einasto_free", "Jiao et al. curve, their errors (Einasto, free shape)", "einasto", rc=rc_jiao,
        alpha_prior=None)
    for prof in H.PROFILES:
        add(f"all_{prof}", f"all four routes ({prof})", prof, rc=rc, vesc=vesc, rho=rho, tracers=tr_both,
            reflex=True)
    add("all_einasto_free", "all four routes (Einasto, free shape)", "einasto", rc=rc, vesc=vesc, rho=rho,
        tracers=tr_both, reflex=True, alpha_prior=None)
    if vesc_wide is not None:
        add("all_nfw_widek", "all four routes (nfw), tail power k free", "nfw", rc=rc, vesc=vesc_wide, rho=rho,
            tracers=tr_both, reflex=True)
    return out


def run(verbose=True, workers=8, only=None) -> dict:
    """Sample every case (or only the keys in `only`, merged into the
    existing joint_results.json)."""
    rc, rc_eilers = our_curve(), eilers_curve()
    vesc, vesc_wide = escape_constraint(), escape_constraint(wide_k=True)
    rho = density_constraint()
    tr_both, tr_gc, tr_sat = tracer_set("both"), tracer_set("gc"), tracer_set("sat")
    rc_ou = published_curve("ou24", "Ou et al. 2024")
    rc_jiao = published_curve("jiao23", "Jiao et al. 2023")
    cs = cases(rc, rc_eilers, rc_ou, rc_jiao, our_vc_r0(), vesc, rho, tr_both, tr_gc, tr_sat, vesc_wide=vesc_wide)
    path = DERIVED_DIR / "joint_results.json"
    if only:
        cs = [c for c in cs if c["key"] in only]
    with ProcessPoolExecutor(max_workers=min(workers, len(cs))) as ex:
        results = list(ex.map(_run_case, cs))
    res = json.loads(path.read_text()) if only and path.exists() else {}
    res.update({c["key"]: r for c, r in zip(cs, results)})
    path.write_text(json.dumps(res, indent=1))
    if verbose:
        for k, r in res.items():
            d = r["derived"]
            f = lambda q, s=1e12: f"{d[q]['median'] / s:.2f} (+{d[q]['plus'] / s:.2f}/-{d[q]['minus'] / s:.2f})"
            print(f"  {r['label']:45s} M200,tot = {f('m200_tot')}e12  M(<100) = {f('m100')}e12  "
                  f"c = {d['c200']['median']:.1f}  vesc = {d['vesc_2r200']['median']:.0f}  "
                  f"vc = {d['vc_r0']['median']:.0f}  rho = {d['rho_dm_r0']['median']:.4f}")
    return res


def _best(key: str) -> dict:
    z = np.load(DERIVED_DIR / f"chain_{key}.npz")
    names = [str(x) for x in z["names"]]
    return dict(zip(names, z["chain"][int(np.argmax(z["log_prob"]))]))


def route_checks(keys=("all_nfw", "all_einasto", "all_burkert", "all_gnfw", "all_nfw_widek", "rc_nfw", "vesc",
                       "tr_reflex", "ou_einasto_free", "jiao_einasto_free"), verbose=True) -> dict:
    """How well does one best-fit model do on each route separately? For the
    maximum-posterior model of each case: chi^2 of this project's rotation
    curve (with its correlated systematics), the escape speed and local
    density in sigmas, and the tracers' log-likelihood maximised over their
    anisotropies and the LMC reflex (so that no case is handicapped by
    nuisance parameters fitted elsewhere)."""
    from scipy.linalg import solve_triangular
    from scipy.optimize import minimize

    from config import R0_KPC

    jr = json.loads((DERIVED_DIR / "joint_results.json").read_text())
    rc, tr = our_curve(), tracer_set("both")
    er = json.loads((DERIVED_DIR / "escape_results.json").read_text())
    loc = json.loads((DERIVED_DIR / "local_summary.json").read_text())
    out = {}
    for key in keys:
        if key not in jr:
            continue
        p = _best(key)
        p.setdefault("f_disc", 1.0)
        m = H.build_model(jr[key]["profile"], p)
        jit = math.exp(p["ln_rc_jitter"]) if "ln_rc_jitter" in p else 0.3
        x = solve_triangular(rc._chol(jit), rc.vc - m.vc(rc.R), lower=True)
        ve = float(m.escape_speed(R0_KPC, to="2R200"))
        rho = float(m.rho_dm(R0_KPC)) / 1e9
        # each case is graded against the escape speed it was fitted to
        esc = er["variants"]["k prior 0.5-6 (wide)" if key.endswith("_widek") else "main"]["vesc"]

        def nll(q):
            if not (-1 < q[0] < 0.95 and -1 < q[1] < 0.95):
                return 1e9
            return -tr.loglike(m, {"beta_gc": q[0], "beta_sat": q[1], "vx_off": q[2], "vy_off": q[3], "vz_off": q[4]})

        fits = [minimize(nll, q0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-3, "fatol": 1e-3})
                for q0 in ([0.5, 0.0, 8, 17, 57], [0.0, 0.5, 0, 0, 30], [0.8, 0.8, 0, 0, 0])]
        b = min(fits, key=lambda r: r.fun)
        out[key] = {"rc_chi2": float(x @ x), "rc_n": int(rc.R.size), "vesc": ve,
                    "vesc_pull": (ve - esc["median"]) / (esc["plus"] if ve > esc["median"] else esc["minus"]),
                    "rho_dm": rho, "rho_pull": (rho - loc["rho_dm"]) / loc["rho_dm_err"],
                    "tracer_lnl_max": float(-b.fun), "tracer_betas": b.x[:2].tolist(), "tracer_reflex": b.x[2:].tolist(),
                    "f_disc": float(p["f_disc"])}
    best_tr = max(v["tracer_lnl_max"] for v in out.values())
    for v in out.values():
        v["tracer_dlnl"] = v["tracer_lnl_max"] - best_tr
    (DERIVED_DIR / "route_checks.json").write_text(json.dumps(out, indent=1))
    if verbose:
        for k, v in out.items():
            print(f"  {k:18s} curve chi2 {v['rc_chi2']:6.1f}/{v['rc_n']}  v_esc {v['vesc']:4.0f} ({v['vesc_pull']:+5.1f} sigma)  "
                  f"rho {v['rho_dm']:.4f} ({v['rho_pull']:+.1f} sigma)  tracers d lnL {v['tracer_dlnl']:+6.1f}  "
                  f"f_disc {v['f_disc']:.2f}")
    return out


if __name__ == "__main__":
    run()
    route_checks()
