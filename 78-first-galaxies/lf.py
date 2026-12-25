"""A rough rest-UV luminosity function from J8's own dropout samples.

phi(M_UV) dM is the number of galaxies per comoving Mpc^3 with absolute
magnitude between M_UV and M_UV + dM. Here, for each redshift window,

    phi(M) = N(M) / (V_eff(M) dM),

with N the selected galaxies in a 0.5-mag bin (both fields together) and V_eff
the effective volume of both fields from ``completeness``. Each galaxy's M_UV
comes from its *total* flux in a band redward of the break (F200W for the
F115W dropouts, F277W for the F150W dropouts, F356W for the F200W dropouts)
at its redshift (JADES DR4 spectroscopic if there is one, otherwise JADES's
EAZY z_a), K-corrected to rest-frame 1500 A with the beta = -2.3 model.
"Total" is the Kron flux (k = 2.5) where it has S/N >= 8, otherwise the
r = 0.1" aperture flux brightened by the candidates' median aperture loss
(``completeness.aperture_loss_sample``; 0.34 mag): these galaxies are small
but resolved, and the point-source aperture correction misses part of their
light. The completeness simulation applies the same losses to its mocks.

Uncertainties: Poisson (Gehrels 1986 one-sided 84% limits, good for small
counts) and cosmic variance from ``halo`` (galaxy bias x the dark-matter
fluctuation in each field's volume), added in quadrature.

This is deliberately the simple estimator: no correction for M_UV scatter
(Eddington bias), no interloper subtraction beyond the P(z) cut, sizes only
through the aperture-loss distribution. The published luminosity functions are the result to trust;
this one shows how they are made and where the numbers come from.

``run(point_source=True)`` repeats it the naive way, for comparison: M_UV from the
CIRC1 flux with its point-source correction only, and V_eff from the completeness
simulation without aperture losses (``lf_pointsource.json``).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402

UV_BAND = {"F115W": "F200W", "F150W": "F277W", "F200W": "F356W"}
M_EDGES = np.round(np.arange(-22.5, -16.49, 0.5), 2)
#: Bins are used down to where the volume-weighted completeness is this fraction
#: of its bright-end value.
MIN_REL_COMPLETENESS = 0.3
LF_JSON = C.DERIVED_DIR / "lf.json"
LF_PS_JSON = C.DERIVED_DIR / "lf_pointsource.json"


def gehrels(n):
    """One-sided 84.13% Poisson confidence limits (Gehrels 1986, eqs. 7 and 12)."""
    n = np.asarray(n, float)
    up = n + np.sqrt(n + 0.75) + 1.0
    with np.errstate(invalid="ignore", divide="ignore"):
        lo = np.where(n > 0, n * (1 - 1 / (9 * n) - 1 / (3 * np.sqrt(np.maximum(n, 1e-9)))) ** 3,
                      0.0)
    return lo, up


def sample(kind: str, point_source: bool = False) -> list[dict]:
    """The selected galaxies of one window, both fields, with z and M_UV (with
    ``point_source``, M_UV from the point-source-corrected CIRC1 flux)."""
    import catalog as K
    import completeness as CM
    import selection as S
    sel = S.run()
    grid = CM.band_ratio_grid()
    loss_median = float(np.median(CM.aperture_loss_sample()))
    band = UV_BAND[kind]
    z_lim = S.DROPOUTS[kind]["z_lim"]
    out = []
    for field, fr in sel["fields"].items():
        cat = K.catalog(field)
        ids = np.asarray(cat["ID"])
        objs = fr["objects"][kind]
        want = np.array([o["id"] for o in objs], dtype=ids.dtype)
        idx = np.searchsorted(ids, want)
        assert np.all(ids[idx] == want)
        tot = muv_total(cat, idx, band, z_of=None, grid=grid, loss_median=loss_median)
        for j, o in enumerate(objs):
            # Redshift for M_UV: spectroscopic if any, else EAZY z_a if it is the
            # high-z solution, else the median of the P(z) above the window's z_lim.
            if "spec" in o:
                z, zsrc = o["spec"]["z_spec"], "spec"
            elif o["z_a"] >= z_lim:
                z, zsrc = o["z_a"], "z_a"
            else:
                z, zsrc = o["z_highz_median"], "P(z>z_lim) median"
            m = tot(j, z)
            if point_source:
                m["muv"], m["muv_source"] = m["muv_circ1"], "CIRC1 (point-source correction)"
            out.append({"field": field, "id": o["id"], "z": float(z), "z_source": zsrc,
                        "z_is_spec": "spec" in o, **m})
    return out


def muv_total(cat, idx, band: str, z_of=None, grid=None, loss_median: float | None = None):
    """Total absolute UV magnitude of catalogue rows ``idx``, the way the LF uses it.

    The Kron flux (k = 2.5) where its S/N >= ``completeness.KRON_SNR_MIN``, else the
    0.1"-radius CIRC1 flux plus the median aperture loss of the candidates (the CIRC1
    flux is corrected to total only for a point source, and these galaxies are
    resolved). Returns a function (j, z) -> dict for row ``idx[j]`` at redshift z."""
    import completeness as CM
    if grid is None:
        grid = CM.band_ratio_grid()
    if loss_median is None:
        loss_median = float(np.median(CM.aperture_loss_sample()))
    idx = np.atleast_1d(idx)
    c1 = np.asarray(cat.flux(band, "CIRC1"))[idx]
    e1 = np.asarray(cat.err(band, "CIRC1"))[idx]
    kr = np.asarray(cat.col(f"{band}_KRON"), float)[idx]
    ke = np.asarray(cat.col(f"{band}_KRON_e"), float)[idx]
    ks = np.asarray(cat.col(f"{band}_KRON_S"), float)[idx]

    def at(j: int, z: float) -> dict:
        def muv(f):
            return float(CM.muv_from_flux(f, band, z, grid=grid)) if f > 0 else float("nan")
        m_c1 = muv(c1[j])
        if kr[j] > 0 and ke[j] > 0 and kr[j] / ke[j] >= CM.KRON_SNR_MIN:
            m_tot, tsrc = muv(kr[j]), "KRON"
        else:
            m_tot, tsrc = m_c1 + loss_median, "CIRC1 + median aperture loss"
        return {"muv": m_tot, "muv_source": tsrc, "muv_circ1": m_c1, "muv_kron_s": muv(ks[j]),
                "snr_uv": float(c1[j] / e1[j]) if e1[j] > 0 else float("nan")}
    return at


def phi_in_bin(kind: str, m_lo: float, m_hi: float, objs: list[dict] | None = None) -> dict:
    """phi in one M_UV bin [m_lo, m_hi) of any width, both fields: N / (V_eff dM), with
    V_eff at the bin centre (as ``binned`` does) and Gehrels 1-sigma limits."""
    import completeness as CM
    if objs is None:
        objs = json.loads(LF_JSON.read_text())["samples"][kind]
    mu = np.array([o["muv"] for o in objs])
    zz = np.array([o["z"] for o in objs])
    sel = (mu >= m_lo) & (mu < m_hi)
    n = int(sel.sum())
    mc_t = 0.5 * (m_lo + m_hi)
    v = ref = 0.0
    for field in C.FIELDS:
        g = CM.load(field)
        mc = 0.5 * (g["m_edges"][1:] + g["m_edges"][:-1])
        v += float(np.interp(mc_t, mc, g[f"{kind}_veff"]))
        ref += float(g[f"{kind}_veff"][mc < -21].mean())
    dm = m_hi - m_lo
    lo, up = gehrels(n)
    return {"m_lo": m_lo, "m_hi": m_hi, "n": n, "veff_mpc3": v, "relative_completeness": v / ref,
            "reliable": v / ref >= MIN_REL_COMPLETENESS, "phi": n / (v * dm),
            "phi_lo": float(lo) / (v * dm), "phi_up": float(up) / (v * dm),
            "z_median": float(np.median(zz[sel])) if n else float("nan")}


def binned(kind: str, objs: list[dict], point_source: bool = False) -> dict:
    import completeness as CM
    import halo
    veff = None
    m_edges_c = None
    for field in C.FIELDS:
        g = CM.load(field, point_source)
        v = g[f"{kind}_veff"]
        veff = v if veff is None else veff + v
        m_edges_c = g["m_edges"]
    mc_c = 0.5 * (m_edges_c[1:] + m_edges_c[:-1])
    ref = veff[mc_c < -21].mean()
    mcen = 0.5 * (M_EDGES[1:] + M_EDGES[:-1])
    dm = np.diff(M_EDGES)
    v_bin = np.interp(mcen, mc_c, veff)
    rel = v_bin / ref
    muv = np.array([o["muv"] for o in objs])
    n, _ = np.histogram(muv[np.isfinite(muv)], M_EDGES)
    lo, up = gehrels(n)
    with np.errstate(divide="ignore", invalid="ignore"):
        phi = n / (v_bin * dm)
        phi_lo = lo / (v_bin * dm)
        phi_up = up / (v_bin * dm)
    use = rel >= MIN_REL_COMPLETENESS
    z_mean = float(np.median([o["z"] for o in objs])) if objs else float("nan")
    cv = (halo.cosmic_variance(kind, M_EDGES, np.where(use, phi, 0.0), z_mean)
          if n.sum() else {})
    sig_cv = np.nan_to_num(np.asarray(cv.get("sigma_cv_total", np.zeros_like(mcen)), float))
    err_up = np.sqrt((phi_up - phi) ** 2 + (sig_cv * phi) ** 2)
    err_lo = np.sqrt((phi - phi_lo) ** 2 + (sig_cv * phi) ** 2)
    return {"kind": kind, "z_median": z_mean, "m_centres": mcen.tolist(), "n": n.tolist(),
            "veff_mpc3": v_bin.tolist(), "relative_completeness": rel.tolist(),
            "used": use.tolist(), "phi": phi.tolist(), "phi_err_lo": err_lo.tolist(),
            "phi_err_up": err_up.tolist(), "phi_poisson_lo": phi_lo.tolist(),
            "phi_poisson_up": phi_up.tolist(), "sigma_cv": sig_cv.tolist(),
            "cosmic_variance": cv,
            "upper_limit_1obj": np.where(v_bin > 0, 1.0 / np.maximum(v_bin * dm, 1e-300),
                                         np.nan).tolist()}


def run(force: bool = False, point_source: bool = False) -> dict:
    import selection as S
    path = LF_PS_JSON if point_source else LF_JSON
    if path.exists() and not force:
        return json.loads(path.read_text())
    out = {"point_source": point_source, "bins": {}, "samples": {}}
    for kind in S.ORDER:
        objs = sample(kind, point_source)
        out["samples"][kind] = objs
        out["bins"][kind] = binned(kind, objs, point_source)
        dt = np.array([o["muv"] - o["muv_circ1"] for o in objs
                       if np.isfinite(o["muv_circ1"]) and np.isfinite(o["muv"])])
        out["bins"][kind]["median_total_minus_circ1_mag"] = (float(np.median(dt)) if dt.size
                                                             else float("nan"))
        out["bins"][kind]["n_muv_from_kron"] = int(sum(o["muv_source"] == "KRON" for o in objs))
    path.write_text(json.dumps(out, indent=1, default=float))
    return out


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--point-source", action="store_true",
                    help="M_UV from CIRC1 alone, V_eff without aperture losses")
    a = ap.parse_args()
    r = run(a.force, a.point_source)
    for kind, b in r["bins"].items():
        print(f"== {kind}: z_median {b['z_median']:.2f}, N = {sum(b['n'])}, "
              f"total - CIRC1 = {b['median_total_minus_circ1_mag']:+.2f} mag")
        for m, n, v, rel, p, lo, up, u in zip(b["m_centres"], b["n"], b["veff_mpc3"],
                                              b["relative_completeness"], b["phi"],
                                              b["phi_err_lo"], b["phi_err_up"], b["used"]):
            print(f"   M={m:6.2f} N={n:4d} Veff={v:9.3g} rel={rel:5.2f} phi={p:9.3g} "
                  f"-{lo:8.2g} +{up:8.2g} {'' if u else '(incomplete)'}")
