"""Route 1 driver: the rotation curve from red giants, and its error budget.

1. Reproduce Eilers et al. (2019) from the same distances (Hogg, Eilers &
   Rix 2019 spectrophotometric parallaxes), their frame and their cuts,
   with DR17 radial velocities and Gaia EDR3 proper motions. Two versions:
   with their arithmetic (an exponential fitted to sqrt<v_R^2>, whose log
   slope -R/h was then used for <v_R^2> itself) and with the consistent
   slope -2R/h.
2. Our curve: APOGEE DR17 giants + Gaia DR3 + astroNN distances, this
   project's frame, Eilers' cuts with |v_z| < 100, measurement-error
   variances subtracted, 200 bootstrap resamples per ring.
3. A ladder of alternative choices. Each correlated systematic is kept as a
   vector over radius (a shift of the whole curve); the split-sample tests
   (two halves of the wedge, north/south) enter only with the scatter in
   excess of what their statistics explain, on the diagonal.

Outputs: data/derived/rotation_results.json, data/derived/rotation_curve.npz.
"""

from __future__ import annotations

import json

import numpy as np

import apogee as A
import rotation as RC
from config import DERIVED_DIR, RAW_DIR

N_MC = 64
N_BOOT = 200
#: 0.5-kpc rings as Eilers et al. and Ou et al. to 16 kpc; wider beyond,
#: where APOGEE has few disc giants inside the wedge.
EDGES = np.concatenate([np.arange(5.0, 16.0, 0.5), np.arange(16.0, 20.0, 1.0), np.arange(20.0, 26.01, 2.0)])
EILERS_EDGES = np.arange(5.0, 26.01, 0.5)
#: Sgr A*'s proper motion along the Galactic plane: 6.379 mas/yr (Reid &
#: Brunthaler 2004; behind astropy's 245.6 km/s at 8.122 kpc) and 6.411
#: mas/yr (Reid & Brunthaler 2020).
K_MASYR = 4.740470446


def eilers_table() -> dict:
    t = np.loadtxt(RAW_DIR / "published" / "eilers19_vc.txt")
    return {"R": t[:, 0], "vc": t[:, 1], "minus": t[:, 2], "plus": t[:, 3]}


def eilers_reproduction() -> dict:
    """Eilers et al.'s curve rebuilt from their own distances."""
    g = A.load_giants("hogg")
    k = RC.kinematics(g, RC.EILERS_FRAME)
    sel = RC.Selection(rel_dist_err_max=10.0, vz_one_sided=True)  # no extra distance cut in the paper
    m = sel.mask(g, k)
    RC.add_error_variances(k, g, RC.EILERS_FRAME, m, n_mc=N_MC)
    rg = RC.rings(k, m, edges=EILERS_EDGES, min_stars=3, deconvolve=True, n_boot=N_BOOT)
    slip = RC.jeans_with_errors(rg, RC.JeansChoice(eilers_convention=True))
    fixed = RC.jeans_with_errors(rg, RC.JeansChoice())
    pub = eilers_table()
    # match rings by radius (published R are ring means, as ours)
    rows = []
    for i, R in enumerate(pub["R"]):
        j = int(np.nanargmin(np.abs(slip["R"] - R)))
        if abs(slip["R"][j] - R) > 0.25:
            continue
        rows.append({"R_pub": float(R), "vc_pub": float(pub["vc"][i]), "R": float(slip["R"][j]),
                     "n": int(rg.n[j]), "vc_their_slope": float(slip["vc"][j]),
                     "vc_consistent_slope": float(fixed["vc"][j]),
                     "stat": float(0.5 * (slip["minus"][j] + slip["plus"][j]))})
    d = np.array([r["vc_their_slope"] - r["vc_pub"] for r in rows])
    inner = np.array([r["R_pub"] < 20 for r in rows])
    lift = np.array([r["vc_consistent_slope"] - r["vc_their_slope"] for r in rows])
    _, h_sqrt = RC.fit_dispersion_gradient(rg.R[np.isfinite(rg.R)], np.sqrt(rg.vR2[np.isfinite(rg.R)]),
                                           rg.gradient_weights[np.isfinite(rg.R)])
    return {"n_stars": int(m.sum()), "rows": rows,
            "median_diff_R_lt_20": float(np.median(d[inner])),
            "rms_diff_R_lt_20": float(np.sqrt(np.mean(d[inner] ** 2))),
            "h_sqrt_vR2_kpc": h_sqrt,
            "lift_at_R0": float(np.interp(8.122, [r["R"] for r in rows], lift)),
            "lift_range_R_lt_21": [float(lift[np.array([r["R"] < 21 for r in rows])].min()),
                                   float(lift[np.array([r["R"] < 21 for r in rows])].max())]}


def linear_with_systematics(R, vc, stat, vectors: dict, diag, r0: float) -> dict:
    """Straight line v0 + slope (R - R0) over 5-25 kpc, with an intrinsic
    scatter that brings chi^2/dof to 1 (the curve has real wiggles), and
    each correlated systematic propagated by refitting the shifted curve
    (the 'offset method': a generalised least-squares fit with the full
    covariance would instead slide along the systematic directions to absorb
    the wiggles and land below the data)."""
    ok = np.isfinite(vc)
    base = RC.linear_fit(R, vc, stat, r0=r0)
    s = RC.intrinsic_scatter(R[ok], vc[ok], stat[ok], base["v0"] + base["slope"] * (R[ok] - r0))
    err = np.sqrt(stat**2 + s**2 + diag)
    fit = RC.linear_fit(R, vc, err, r0=r0)
    shifts = {}
    for name, vec in vectors.items():
        f = RC.linear_fit(R, vc + np.where(np.isfinite(vec), vec, 0.0), err, r0=r0)
        shifts[name] = (f["v0"] - fit["v0"], f["slope"] - fit["slope"])
    v0_sys = float(np.sqrt(sum(a**2 for a, _ in shifts.values())))
    sl_sys = float(np.sqrt(sum(b**2 for _, b in shifts.values())))
    return {"v0": fit["v0"], "v0_stat": fit["v0_err"], "v0_sys": v0_sys, "slope": fit["slope"],
            "slope_stat": fit["slope_err"], "slope_sys": sl_sys, "jitter": s, "chi2": fit["chi2"], "dof": fit["dof"],
            "shifts": {k: {"v0": float(a), "slope": float(b)} for k, (a, b) in shifts.items()}}


def frame_with(r0=None, mu_sgra=6.379) -> dict:
    """Our frame with another R0 and/or Sgr A* proper motion: the Sun's total
    azimuthal velocity is K mu R0 (the Sgr A* motion is the Sun's reflex)."""
    f = dict(RC.OUR_FRAME)
    r0 = f["r0"] if r0 is None else r0
    vx, _, vz = f["v_sun"]
    return {"r0": r0, "z_sun": f["z_sun"], "v_sun": (vx, K_MASYR * mu_sgra * r0, vz)}


def curve(g, frame, sel, choice, *, dist_scale=1.0, deconvolve=True, seed=7):
    k = RC.kinematics(g, frame, dist_scale=dist_scale)
    m = sel.mask(g, k)
    RC.add_error_variances(k, g, frame, m, dist_scale=dist_scale, n_mc=N_MC, seed=seed)
    rg = RC.rings(k, m, edges=EDGES, min_stars=5, deconvolve=deconvolve, n_boot=N_BOOT)
    res = RC.jeans_with_errors(rg, choice)
    res["n_stars"] = int(m.sum())
    res["rings"] = rg
    return res


def run(verbose: bool = True) -> dict:
    out = {"eilers_reproduction": eilers_reproduction()}
    if verbose:
        e = out["eilers_reproduction"]
        print(f"  Eilers et al. rebuilt from {e['n_stars']:,} stars: median offset (R < 20 kpc) "
              f"{e['median_diff_R_lt_20']:+.2f} km/s, rms {e['rms_diff_R_lt_20']:.2f}; "
              f"sqrt<v_R^2> scale {e['h_sqrt_vR2_kpc']:.1f} kpc; consistent slope lifts v_c(R0) by "
              f"{e['lift_at_R0']:+.2f} km/s")

    g = A.load_giants("astronn")
    g_nn = A.load_giants("astronn_nn")
    base_sel, base_ch, base_frame = RC.Selection(), RC.JeansChoice(), RC.OUR_FRAME
    main = curve(g, base_frame, base_sel, base_ch)
    vc0 = main["vc"]
    stat = 0.5 * (main["minus"] + main["plus"])

    def alt(**kw):
        return curve(kw.pop("g", g), kw.pop("frame", base_frame), kw.pop("sel", base_sel),
                     kw.pop("choice", base_ch), **kw)

    ladder = {}  # label -> (vc vector, kind); kind: 'pair+', 'pair-', 'one', 'split', 'info'
    ladder["tracer scale length 2 kpc"] = (alt(choice=RC.JeansChoice(h_nu=2.0))["vc"], "pairA-")
    ladder["tracer scale length 4 kpc"] = (alt(choice=RC.JeansChoice(h_nu=4.0))["vc"], "pairA+")
    ladder["power-law <v_R^2>(R)"] = (alt(choice=RC.JeansChoice(vr2_model="power"))["vc"], "one")
    ladder["cross term R d<v_R v_z>/dz (measured)"] = (alt(choice=RC.JeansChoice(cross_term=True))["vc"], "one")
    ladder["R0 = 8.275 kpc (GRAVITY 2021)"] = (alt(frame=frame_with(r0=8.275))["vc"], "one")
    ladder["Sgr A* motion 6.411 mas/yr (Reid & Brunthaler 2020)"] = (alt(frame=frame_with(mu_sgra=6.411))["vc"], "one")
    # distance scale: astroNN's distances imply a Gaia EDR3 parallax zero point
    # of -23 uas for bright giants; plausible values span about -13 to -33 uas,
    # i.e. +-3 % at 3 kpc; Hogg et al. and StarHorse sit 3 % and 3-7 % further
    ladder["distances 4% shorter"] = (alt(dist_scale=0.96)["vc"], "pairB-")
    ladder["distances 4% longer"] = (alt(dist_scale=1.04)["vc"], "pairB+")
    ladder["astroNN network-only distances"] = (alt(g=g_nn)["vc"], "one")
    ladder["StarHorse distances (no parallax zero point)"] = (alt(g=A.load_giants("starhorse"))["vc"], "info")
    ladder["|z| < 1 kpc (Ou et al. 2024)"] = (alt(sel=RC.Selection(z_max=1.0))["vc"], "one")
    # adding the high-alpha (thick-disc) stars changes the tracer, whose density
    # profile then is not the assumed one: reported, not counted as a systematic
    ladder["no [alpha/M] cut"] = (alt(sel=RC.Selection(alpha_max=None))["vc"], "info")
    ladder["sigma_d/d < 10 %"] = (alt(sel=RC.Selection(rel_dist_err_max=0.10))["vc"], "one")
    a, b = alt(sel=RC.Selection(phi_side=+1)), alt(sel=RC.Selection(phi_side=-1))
    ladder["wedge halves (phi > 0 vs < 0)"] = ((a["vc"], b["vc"], a["minus"] + a["plus"], b["minus"] + b["plus"]), "split")
    a, b = alt(sel=RC.Selection(z_side=+1)), alt(sel=RC.Selection(z_side=-1))
    ladder["north vs south of the plane"] = ((a["vc"], b["vc"], a["minus"] + a["plus"], b["minus"] + b["plus"]), "split")
    ladder["no error deconvolution"] = (alt(deconvolve=False)["vc"], "info")
    ladder["Eilers et al.'s slope arithmetic"] = (alt(choice=RC.JeansChoice(eilers_convention=True))["vc"], "info")

    nb = len(vc0)
    corr_vectors, diag = {}, np.zeros(nb)
    pairs = {}
    for label, (val, kind) in ladder.items():
        if kind.startswith("pair"):
            pairs.setdefault(kind[:-1], {})[kind[-1]] = (label, val)
        elif kind == "one":
            corr_vectors[label] = val - vc0
        elif kind == "split":
            va, vb, wa, wb = val
            half = 0.5 * (va - vb)
            # statistical spread of the half difference: (sigma_a^2 + sigma_b^2)/4, sigma = width/2
            noise2 = ((0.5 * wa) ** 2 + (0.5 * wb) ** 2) / 4.0
            excess = np.where(np.isfinite(half), np.maximum(half**2 - noise2, 0.0), 0.0)
            corr_vectors[label + " (excess scatter, diagonal)"] = np.sqrt(excess)
            diag += excess
    for key, pr in pairs.items():
        (lab_m, v_m), (lab_p, v_p) = pr["-"], pr["+"]
        corr_vectors[f"{lab_m} / {lab_p} (half difference)"] = 0.5 * (v_p - v_m)
    sys_corr = {k: v for k, v in corr_vectors.items() if "diagonal" not in k}
    ok = np.isfinite(vc0)
    S = np.zeros((nb, nb))
    for v in sys_corr.values():
        vv = np.where(np.isfinite(v), v, 0.0)
        S += np.outer(vv, vv)
    S += np.diag(diag)
    sys_tot = np.sqrt(np.diag(S))
    cov = S + np.diag(np.where(ok, stat, 0.0) ** 2)

    fits = {"stat_only": RC.linear_fit(main["R"], vc0, stat, r0=base_frame["r0"]),
            "with_systematics": linear_with_systematics(main["R"], vc0, stat, sys_corr, diag, base_frame["r0"])}
    vc_r0 = float(np.interp(base_frame["r0"], main["R"][ok], vc0[ok]))
    i0 = int(np.nanargmin(np.abs(main["R"] - base_frame["r0"])))

    table = []
    for i in range(nb):
        if not ok[i]:
            continue
        table.append({"R": float(main["R"][i]), "vc": float(vc0[i]), "stat_minus": float(main["minus"][i]),
                      "stat_plus": float(main["plus"][i]), "sys": float(sys_tot[i]), "n": int(main["n"][i])})
    ladder_out = {}
    for label, (val, kind) in ladder.items():
        if kind == "split":
            va, vb = val[0], val[1]
            ladder_out[label] = {"kind": kind, "at_R0": float(0.5 * (va[i0] - vb[i0])),
                                 "at_15": float(0.5 * (va - vb)[np.nanargmin(np.abs(main["R"] - 15))]),
                                 "at_20": float(0.5 * (va - vb)[np.nanargmin(np.abs(main["R"] - 20))])}
        else:
            dv = val - vc0
            ladder_out[label] = {"kind": kind, "at_R0": float(dv[i0]),
                                 "at_15": float(dv[np.nanargmin(np.abs(main["R"] - 15))]),
                                 "at_20": float(dv[np.nanargmin(np.abs(main["R"] - 20))])}
    out.update({"n_stars": main["n_stars"], "frame": base_frame, "curve": table, "ladder": ladder_out,
                "vc_R0": vc_r0, "vc_R0_stat": float(stat[i0]), "vc_R0_sys": float(sys_tot[i0]),
                "linear_fits": fits,
                "systematic_vectors": {k: np.where(np.isfinite(v), v, 0.0)[ok].tolist() for k, v in corr_vectors.items()}})
    np.savez(DERIVED_DIR / "rotation_curve.npz", R=main["R"][ok], vc=vc0[ok], stat_minus=main["minus"][ok],
             stat_plus=main["plus"][ok], sys=sys_tot[ok], cov=cov[np.ix_(ok, ok)], sys_cov=S[np.ix_(ok, ok)],
             n=main["n"][ok],
             boot=main["boot"][:, ok], vR2=main["rings"].vR2[ok], vphi2=main["rings"].vphi2[ok],
             vz2=main["rings"].vz2[ok])
    (DERIVED_DIR / "rotation_results.json").write_text(json.dumps(out, indent=1))
    if verbose:
        print(f"  our curve: {main['n_stars']:,} giants, v_c(R0) = {vc_r0:.1f} +- {stat[i0]:.1f} (stat) "
              f"+- {sys_tot[i0]:.1f} (sys) km/s")
        f = fits["stat_only"]
        print(f"  linear fit, statistical errors only: v0 = {f['v0']:.1f} +- {f['v0_err']:.1f}, slope = "
              f"{f['slope']:.2f} +- {f['slope_err']:.2f} km/s/kpc, chi2 {f['chi2']:.1f}/{f['dof']}")
        f = fits["with_systematics"]
        print(f"  linear fit with scatter {f['jitter']:.1f} km/s: v0 = {f['v0']:.1f} +- {f['v0_stat']:.1f} (stat) "
              f"+- {f['v0_sys']:.1f} (sys), slope = {f['slope']:.2f} +- {f['slope_stat']:.2f} +- {f['slope_sys']:.2f}")
        for label, r in ladder_out.items():
            print(f"  {label:52s} {r['kind']:6s} dv(R0) {r['at_R0']:+6.2f}  dv(15) {r['at_15']:+6.2f}  dv(20) {r['at_20']:+6.2f}")
    return out


if __name__ == "__main__":
    run()
