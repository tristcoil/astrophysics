"""Route 4: the local dark-matter density from vertical stellar motions.

For two tracer populations in a cylinder around the Sun's vertical axis
(radius 1 kpc, |b| > 20 deg to avoid the dusty, crowded plane):

1. count stars in height bins and divide by each bin's effective volume
   -> the density profile nu(z) (north and south separately);
2. take the velocity moments sigma_z^2(z) and sigma_Rz(z) of the stars with
   Gaia radial velocities (measurement errors removed);
3. fit the integrated vertical Jeans equation (vertical.py) for the force
   K_z(z), with the tilt term, and read off the column Sigma(<1.1 kpc);
4. correct for the rotation-curve term and subtract the baryons (McKee et
   al. 2015: 43.8 +- 3.4 Msun/pc^2 inside 1.1 kpc) -> rho_DM.

Errors: bootstrap of the stars (statistical), plus a systematic ladder
(baryon census, tilt term, rotation-curve term, cylinder size, latitude cut,
fit range, hemisphere, population).
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass

import numpy as np

import local_sample as LS
import potential as P
import vertical as V
from config import DERIVED_DIR, R0_KPC

GEV = P.msun_pc3_to_gev_cm3()
Z_EDGES = np.round(np.arange(0.0, 2.001, 0.05), 3)


@dataclass
class Population:
    name: str
    mg_lo: float
    mg_hi: float
    c_lo: float
    c_hi: float


#: Tracer boxes in dereddened absolute magnitude and colour (set after
#: looking at the colour-magnitude diagram; see README).
POPULATIONS = {
    "giants": Population("red giants (mostly red clump)", -1.0, 1.6, 1.0, 1.5),
    "fstars": Population("F-type dwarfs and turn-off stars", 2.0, 2.9, 0.55, 0.85),
}


def select(s: LS.LocalSample, pop: Population, *, r_cyl=1.0, b_min=20.0):
    g = s.gc
    t = s.t
    b = np.asarray(t["b"], float)
    rh = np.hypot(g["x"] + R0_KPC, g["y"])  # horizontal distance from the Sun's axis
    m = (rh < r_cyl) & (np.abs(b) > b_min) & (np.abs(g["z"]) < Z_EDGES[-1])
    m &= (s.mg0 > pop.mg_lo) & (s.mg0 < pop.mg_hi) & (s.bprp0 > pop.c_lo) & (s.bprp0 < pop.c_hi)
    m &= np.asarray(t["ruwe"], float) < 1.4
    return m


def volumes(r_cyl, b_min):
    vn = LS.effective_volume(Z_EDGES, r_cyl=r_cyl, b_min_deg=b_min)
    vs = LS.effective_volume(-Z_EDGES[::-1], r_cyl=r_cyl, b_min_deg=b_min)[::-1]
    return vn, vs


def measure(s, m, vol_n, vol_s, *, zlo=0.2, zhi=1.6, tilt=None, rng=None, boot=False):
    g = s.gc
    idx = np.flatnonzero(m)
    if boot:
        idx = rng.choice(idx, size=idx.size, replace=True)
    z, vR, vz = g["z"][idx], g["vR"][idx], g["vz"][idx]
    ez, eR = np.nan_to_num(s.err["vz"][idx]), np.nan_to_num(s.err["vR"][idx])
    has = s.has_rv[idx] & np.isfinite(ez)
    out = {}
    for hem, sign, vol in (("N", +1, vol_n), ("S", -1, vol_s)):
        mo = V.moments(z, vR, vz, ez, eR, has, Z_EDGES, vol, n_boot=0, sign=sign)
        f = V.fit_integrated(mo, zlo=zlo, zhi=zhi, tilt=tilt)
        out[hem] = (mo, f)
    return out


def rc_term() -> tuple[float, float]:
    """Delta rho = (v_c / 2 pi G R) dv_c/dR from this project's rotation curve
    (straight-line fit 5-25 kpc), and its error."""
    path = DERIVED_DIR / "rotation_results.json"
    if path.exists():
        f = json.loads(path.read_text())["linear_fits"]["with_systematics"]
        v0, slope, e_slope = f["v0"], f["slope"], math.hypot(f["slope_stat"], f["slope_sys"])
    else:  # Eilers et al. (2019)
        v0, slope, e_slope = 229.0, -1.7, 0.46
    dr = V.delta_rho_rc(v0, slope, R0_KPC)
    return dr, abs(V.delta_rho_rc(v0, slope + e_slope, R0_KPC) - dr)


def combine(n, s, en=None, es=None) -> float:
    """North and south combined (inverse-variance weights if errors given)."""
    if en is None:
        return 0.5 * (n + s)
    w = np.array([1 / en**2, 1 / es**2])
    return float((w[0] * n + w[1] * s) / w.sum())


def rho_from_sigma(sig, sigma_b=None) -> float:
    sb = V.MCKEE15_SIGMA_B_11[0] if sigma_b is None else sigma_b
    return (sig - sb) / 2200.0


def save_profiles(key: str, main: dict, delta_rho: float) -> None:
    """The measured profiles and the fitted model, for the figures."""
    out = {}
    zz = np.linspace(0.0, 2.0, 201)
    for hem in ("N", "S"):
        mo, f = main[hem]
        for name in ("z_mid", "counts", "nu", "nu_err", "n_rv", "s2z", "s2z_err", "sRz", "sRz_err"):
            out[f"{hem}_{name}"] = np.asarray(getattr(mo, name), float)
        out[f"{hem}_z_fit"] = f.z_fit
        out[f"{hem}_s2_model"] = f.s2_model
        out[f"{hem}_params"] = f.params
        out[f"{hem}_lognu_model"] = f.lognu(np.clip(zz, f.z_fit.min() - 0.1, None))
        out[f"{hem}_sigma_model"] = f.sigma(zz, delta_rho)
    out["z_grid"] = zz
    out["sigma_baryons"] = V.mckee15_sigma_b(zz)
    np.savez(DERIVED_DIR / f"local_profiles_{key}.npz", **out)


def run(verbose=True, n_boot=100) -> dict:
    s = LS.load()
    rng = np.random.default_rng(17)
    dr, e_dr = rc_term()
    sb, esb = V.MCKEE15_SIGMA_B_11
    vn, vs = volumes(1.0, 20.0)
    res = {"rc_term": {"delta_rho": dr, "err": e_dr}, "populations": {}}
    for key, pop in POPULATIONS.items():
        m = select(s, pop)
        main = measure(s, m, vn, vs)
        boots = [measure(s, m, vn, vs, rng=rng, boot=True) for _ in range(n_boot)]
        entry = {"n_stars": int(m.sum()), "n_rv": int((m & s.has_rv).sum())}
        for hem in ("N", "S"):
            sig = float(main[hem][1].sigma(1.1, dr))
            sig_b = np.array([b[hem][1].sigma(1.1, dr) for b in boots])
            entry[hem] = {"Sigma_1.1": sig, "Sigma_1.1_err": float(np.std(sig_b)), "rho_dm": rho_from_sigma(sig),
                          "rho_dm_stat": float(np.std(sig_b) / 2200.0), "chi2": main[hem][1].chi2,
                          "ndof": main[hem][1].ndof, "params": main[hem][1].params.tolist()}
        entry["rho_dm"] = combine(entry["N"]["rho_dm"], entry["S"]["rho_dm"], entry["N"]["rho_dm_stat"],
                                  entry["S"]["rho_dm_stat"])
        entry["rho_dm_stat"] = float(1 / math.sqrt(1 / entry["N"]["rho_dm_stat"] ** 2 + 1 / entry["S"]["rho_dm_stat"] ** 2))
        res["populations"][key] = entry
        save_profiles(key, main, dr)
        if verbose:
            print(f"  {pop.name}: {entry['n_stars']:,} stars ({entry['n_rv']:,} with RVs)")
            for hem in ("N", "S"):
                e = entry[hem]
                print(f"    {hem}: Sigma(1.1) = {e['Sigma_1.1']:.1f} +- {e['Sigma_1.1_err']:.1f}; "
                      f"rho_DM = {e['rho_dm']:.4f} +- {e['rho_dm_stat']:.4f} (stat); chi2/dof {e['chi2']:.0f}/{e['ndof']}")
    # ---- systematic ladder on the main tracer (red giants, N and S combined) ----
    g = res["populations"]["giants"]
    wn, ws = g["N"]["rho_dm_stat"], g["S"]["rho_dm_stat"]
    base = g["rho_dm"]

    def variant(*, r_cyl=1.0, b_min=20.0, zlo=0.2, zhi=1.6, tilt=None, dust=None, pop="giants", sigma_b=None,
                delta_rho=None):
        ss = LS.load(dust=dust) if dust else s
        mm = select(ss, POPULATIONS[pop], r_cyl=r_cyl, b_min=b_min)
        v_n, v_s = volumes(r_cyl, b_min)
        out = measure(ss, mm, v_n, v_s, zlo=zlo, zhi=zhi, tilt=tilt)
        d = dr if delta_rho is None else delta_rho
        rn = rho_from_sigma(float(out["N"][1].sigma(1.1, d)), sigma_b)
        rs = rho_from_sigma(float(out["S"][1].sigma(1.1, d)), sigma_b)
        return combine(rn, rs, wn, ws), rn, rs

    ladder = {}  # label -> (delta, kind)
    tf = V.tilt_factor()
    pairs = [
        ("baryons: McKee et al. 2015 +- 3.4 Msun/pc^2", None, None, "pair",
         lambda: variant(sigma_b=sb - esb)[0], lambda: variant(sigma_b=sb + esb)[0]),
        ("rotation-curve term +- its error", None, None, "pair",
         lambda: variant(delta_rho=dr - e_dr)[0], lambda: variant(delta_rho=dr + e_dr)[0]),
        ("tilt term: scale lengths 2.5 -+ 1 kpc", None, None, "pair",
         lambda: variant(tilt=V.tilt_factor(h_nu=1.5, h_rz=1.5))[0],
         lambda: variant(tilt=V.tilt_factor(h_nu=3.5, h_rz=3.5))[0]),
        ("top of the fit 1.2 / 2.0 kpc", None, None, "pair",
         lambda: variant(zhi=1.2)[0], lambda: variant(zhi=1.99)[0]),
        ("bottom of the fit 0.1 / 0.3 kpc", None, None, "pair",
         lambda: variant(zlo=0.1)[0], lambda: variant(zlo=0.3)[0]),
        ("cylinder radius 0.6 / 0.8 kpc", None, None, "pair",
         lambda: variant(r_cyl=0.6)[0], lambda: variant(r_cyl=0.8)[0]),
        ("latitude cut |b| > 15 / 30 deg", None, None, "pair",
         lambda: variant(b_min=15.0)[0], lambda: variant(b_min=30.0)[0]),
    ]
    for label, _, _, kind, lo_f, hi_f in pairs:
        lo, hi = lo_f(), hi_f()
        ladder[label] = {"kind": kind, "low": lo - base, "high": hi - base, "sys": 0.5 * abs(hi - lo)}
    # one-sided and informational entries
    v = variant(tilt=0.0)[0]
    ladder["no tilt term"] = {"kind": "info", "delta": v - base}
    v = variant(sigma_b=55.0)[0]
    ladder["baryons: McMillan 2017 disc model (55 Msun/pc^2)"] = {"kind": "info", "delta": v - base}
    v = variant(dust="gspphot")[0]
    ladder["GSP-Phot extinctions instead of SFD"] = {"kind": "info", "delta": v - base}
    # hemispheres and populations: the scatter beyond the statistics
    half = 0.5 * (g["N"]["rho_dm"] - g["S"]["rho_dm"])
    ex = max(half**2 - 0.25 * (wn**2 + ws**2), 0.0)
    ladder["north vs south"] = {"kind": "split", "half_difference": half, "sys": math.sqrt(ex)}
    f = res["populations"]["fstars"]
    d = f["rho_dm"] - base
    ex = max(d**2 - (f["rho_dm_stat"] ** 2 + g["rho_dm_stat"] ** 2), 0.0)
    ladder["F dwarfs instead of red giants"] = {"kind": "split", "difference": d, "sys": math.sqrt(ex)}
    sys_tot = math.sqrt(sum(e["sys"] ** 2 for e in ladder.values() if "sys" in e))
    stat = g["rho_dm_stat"]
    res["ladder"] = ladder
    res["rho_dm"] = base
    res["rho_dm_stat"] = stat
    res["rho_dm_sys"] = sys_tot
    res["rho_dm_err"] = math.hypot(stat, sys_tot)
    res["gev_per_msun_pc3"] = GEV
    (DERIVED_DIR / "local_results.json").write_text(json.dumps(res, indent=1))
    (DERIVED_DIR / "local_summary.json").write_text(json.dumps(
        {"rho_dm": base, "rho_dm_err": res["rho_dm_err"], "rho_dm_stat": stat, "rho_dm_sys": sys_tot,
         "rho_dm_gev": base * GEV, "rho_dm_err_gev": res["rho_dm_err"] * GEV,
         "tracer": "red giants, north and south combined"}, indent=1))
    if verbose:
        print(f"  rho_DM = {base:.4f} +- {stat:.4f} (stat) +- {sys_tot:.4f} (sys) Msun/pc^3 = "
              f"{base * GEV:.3f} +- {res['rho_dm_err'] * GEV:.3f} GeV/cm^3")
        for label, e in ladder.items():
            if e["kind"] == "pair":
                print(f"    {label:52s} {e['low']:+.4f} / {e['high']:+.4f}  -> +-{e['sys']:.4f}")
            elif e["kind"] == "split":
                print(f"    {label:52s} sys {e['sys']:.4f}")
            else:
                print(f"    {label:52s} {e['delta']:+.4f} (not in the budget)")
    return res


if __name__ == "__main__":
    run()
