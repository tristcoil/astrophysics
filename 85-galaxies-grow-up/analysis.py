"""Every number the README quotes, computed from the cached tables and written to results.json."""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import catalogs as K  # noqa: E402
import mosaics as M  # noqa: E402
import restframe as F  # noqa: E402

MAG_BINS = ((18, 21), (21, 22), (22, 23), (23, 24), (24, 25), (25, 26), (26, 26.5))


def spread(v) -> dict:
    """Median, scatter (1.48 x median absolute deviation) and number."""
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    m = float(np.median(v))
    return {"median": m, "scatter": float(1.4826 * np.median(np.abs(v - m))), "n": int(v.size)}


def percent(dex: float) -> float:
    return float(100 * (10 ** dex - 1))


# --- What was measured ------------------------------------------------------------------------------------------------

def sample() -> dict:
    d, s = K.ceers(), K.sample(9.0)
    edges = (0.5, 1, 1.5, 2, 3, 4, 5, 7, 9)
    mo = M.mosaic("F200W")
    seen = float(np.mean(np.asarray(mo.data[::16, ::16]) != 0)) * mo.data.size * (M.PIXEL / 60) ** 2
    return {"catalogue": len(d), "sample": len(s), "massive": int((s.logm >= 10).sum()), "with_spectra": int((s.z_type != "phot").sum()),
            "quiescent": int(s.quiescent.sum()), "area_arcmin2": seen,
            "by_z": {f"{a}-{b}": int(((s.z >= a) & (s.z < b)).sum()) for a, b in zip(edges[:-1], edges[1:])}}


def redshifts() -> dict:
    """Photometric redshifts against spectra, for galaxies that have both."""
    d = K.sample(9.0)
    k = (d.z_type != "phot") & (d.z_phot > 0) if "z_phot" in d else np.zeros(len(d), bool)
    if not np.any(k):
        return {}
    e = (d.z_phot[k] - d.z[k]) / (1 + d.z[k])
    return {**spread(e), "outliers": float((e.abs() > 0.15).mean())}


def masses() -> dict:
    """Three other codes' stellar masses and redshifts for the same galaxies (CEERS DR1)."""
    s = K.sample(9.0)
    o = K.other_masses(s)
    k = (s.z_type != "phot") & (o.z_dr1 > 0)
    e = (o.z_dr1[k] - s.z[k]) / (1 + s.z[k])
    out = {"dr1_redshifts": {**spread(e), "outliers": float((e.abs() > 0.15).mean())}, "same_redshift": int(o.LePhare.notna().sum())}
    for name in K.OTHER_CODES:
        d = o[name] - s.logm
        out[name] = {**spread(d), "by_z": {f"{a}-{b}": spread(d[(s.z >= a) & (s.z < b)]) for a, b in ((0.5, 1), (1, 2), (2, 3), (3, 5), (5, 9))}}
    return out


def fits() -> dict:
    """Fits per band, and the comparison with the CEERS team's GALFIT sizes galaxy by galaxy."""
    s = K.sample(9.0, calibrate=False)
    out = {}
    for b in F.BANDS:
        d = pd.read_csv(C.DERIVED_DIR / f"fits_{b}.csv")
        o, g = F.ours(b).reindex(s.id), F.galfit(b, s)
        both = (o.good.fillna(False).to_numpy(bool) & g.good.to_numpy())
        e = (o.lre.to_numpy() - g.lre.to_numpy())[both]
        m = g.mag.to_numpy()[both]
        out[b] = {"tried": len(d), "fitted": int((d.status == "ok").sum()), "good": int(o.good.fillna(False).sum()), "vs_mcgrath": spread(e),
                  "outliers": float((np.abs(e) > 0.15).mean()),
                  "by_mag": {f"{a}-{c}": spread(e[(m >= a) & (m < c)]) for a, c in MAG_BINS if ((m >= a) & (m < c)).sum() > 10}}
    return out


def injections() -> dict:
    """Artificial galaxies of known size put through the same code."""
    import simulate as I
    out = {}
    for b in F.BANDS:
        d = pd.read_csv(C.DERIVED_DIR / f"injections_{b}.csv")
        ok = d[(d.status == "ok") & ((d.flag.fillna(99).astype(int) & F.BAD) == 0) & (d.touch < F.TOUCH_MAX) & (d.in_mag < F.MAG_LIMIT[b])]
        e = np.log10(ok.re / ok.in_re)
        pull = e / (ok.re_err / ok.re / np.log(10))
        out[b] = {"n": len(d), "used": len(ok), "size": spread(e), "worst_bias_by_mag": float(I.summary(d).query("mag < 26.6").dlogre.abs().max()),
                  "error_scale": float((np.percentile(pull, 84) - np.percentile(pull, 16)) / 2), "table": I.summary(d).round(4).to_dict("records")}
    return out


def hubble() -> dict:
    """Hubble's images through the same code: against van der Wel et al., against JWST, and
    the galaxies that Hubble's catalogue lacks."""
    import compare_hst as X
    import figures as G
    s = K.sample(9.0).set_index("id")
    v = G._hubble_against_vdw(s)
    p = X.pairs()
    e = np.log10(p.re_hst / p.re_jwst)
    lost, t = X.missed()
    far = K.sample(10.0, 3.0, 8.0)
    return {"vs_vdw": spread(v.lre - v.lre_vdw), "vs_jwst": spread(e), "vs_jwst_large": spread(e[p.re_jwst > 0.7]),
            "outliers": float((e.abs() > 0.15).mean()), "missed": t.to_dict("records"),
            "missed_mag_f150w": spread(lost.mag_f150w), "missed_mag_f444w": spread(lost.mag_f444w), "missed_av": spread(lost.av),
            "missed_with_spectra": int((lost.z_type != "phot").sum()),
            "dusty": {"missed": float((lost.av > 2).mean()), "all_massive_beyond_z3": float((far.av > 2).mean())}}


# --- What it means ----------------------------------------------------------------------------------------------------

def growth() -> dict:
    import growth as G
    t = G.main()
    out = {"slices": t.drop(columns=["fixed"]).to_dict("records"), "SF": G.exponent(t, "SF"), "Q": G.exponent(t, "Q"), "SF_hubble_rate": G.hubble_rate(t),
           "SF_below_3": G.exponent(t, "SF", zmax=3.0), "SF_above_2": G.exponent(t, "SF", zmin=2.0),
           "variants": G.variants().to_dict("records"), "unmeasured": G.unmeasured(), "red_dots": G.dots()}
    s, r, c = G.tables("galfit")
    u = G.relation(s, r, n_boot=0)
    out["with_mcgrath_sizes"] = {"SF": G.exponent(u, "SF"), "Q": G.exponent(u, "Q"), "SF_hubble_rate": G.hubble_rate(u)}
    return out


def gradient() -> dict:
    """How much smaller galaxies are at longer wavelengths."""
    s = K.sample(9.0)
    c = F.cube(s)
    _, t = F.mean_gradient(s, c)
    rows = t.to_dict("records")
    for r in rows:
        r["change_0.5_to_1um_percent"] = percent(r["slope"] * np.log10(2))
    return {"slopes": rows}


def ancestors() -> list:
    import familytree as T
    return T.ancestor_sizes().to_dict("records")


def smoothness() -> dict:
    import smoothness as Q
    a, b = Q.tables()
    return {"real": a.to_dict("records"), "control": b.to_dict("records"), "z2_to_3": Q.together(2, 3).to_dict("records"),
            "z3_to_7": Q.together(3, 7).to_dict("records")}


def shapes3d() -> dict:
    import shape3d as H
    t, p = H.main(), H.published()
    m = t.merge(p, on=["z_lo", "z_hi", "logm_lo", "logm_hi"], suffixes=("", "_pub"))
    chi = {a: float((((m[a] - m[b]) / np.hypot(m[a + "_err"], m[b + "_err"])) ** 2).mean())
           for a, b in (("f_elongated", "f_prolate"), ("f_disc", "f_oblate"), ("f_ball", "f_spheroidal"))}
    return {"bins": t.to_dict("records"), "chi2_per_point_vs_pandya": chi, "control": H.control().to_dict("records"),
            "round_ones": H.round_ones().to_dict("records")}


def bars() -> dict:
    import bar_fraction as D
    import bar_tests as T
    import calibrate_bars as Cb
    return {**D.main(), "calibration": {b: Cb.calibrate(b) for b in ("F200W", "F444W")}, "leconte24": Cb.leconte(),
            "models": T.completeness().to_dict("records")}


PARTS = {"sample": sample, "redshifts": redshifts, "masses": masses, "fits": fits, "injections": injections, "hubble": hubble, "growth": growth, "gradient": gradient,
         "ancestors": ancestors, "smoothness": smoothness, "shapes3d": shapes3d, "bars": bars}


def _tidy(v):
    """Plain, rounded numbers that JSON can hold (NaN becomes null)."""
    if isinstance(v, dict):
        return {str(k): _tidy(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_tidy(x) for x in v]
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return float(f"{v:.5g}") if np.isfinite(v) else None
    return v


def run(only: list[str] | None = None) -> dict:
    res = json.loads(C.RESULTS_PATH.read_text()) if only and C.RESULTS_PATH.exists() else {}
    for name, f in PARTS.items():
        if not only or name in only:
            res[name] = _tidy(f())
    C.RESULTS_PATH.write_text(json.dumps(res, indent=1) + "\n")
    return res


def summary(r: dict) -> str:
    g, b = r["growth"], r["bars"]
    rows = [f"{r['sample']['sample']} galaxies above 10^9 Msun between z = 0.5 and 9, {r['sample']['massive']} above 10^10",
            f"star-forming galaxies: R_e ~ (1+z)^{g['SF']['beta']:.2f} +- {g['SF']['dbeta']:.2f}",
            f"quiescent galaxies:    R_e ~ (1+z)^{g['Q']['beta']:.2f} +- {g['Q']['dbeta']:.2f}",
            "called barred: " + ", ".join(f"{100 * k['raw']:.0f}% at z = {k['z_lo']:g}-{k['z_hi']:g}" for k in b["bins"]),
            f"bars beyond z = 2: {100 * b['beyond_z2']['observed']:.1f}% seen, {100 * b['beyond_z2_same_size']['expected']:.1f}% expected for z ~ 1 discs, "
            f"{100 * b['beyond_z2']['expected']:.1f}% if they were as small as discs then"]
    return "\n".join(rows)


if __name__ == "__main__":
    print(summary(run(sys.argv[1:] or None)))
