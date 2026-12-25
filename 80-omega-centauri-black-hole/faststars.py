"""The blind search for stars moving faster than the cluster's escape speed.

Haeberle et al. (2024) looked for stars whose speed on the sky exceeds the
central escape velocity of omega Cen without a black hole, 62 km/s, i.e. a
total proper motion above 2.41 mas/yr at 5.43 kpc. We repeat the search on
the full catalogue with their cuts (``catalog.h24_quality`` + ``h24_cmd``):

* list every fast star within 90" and see whether the seven within 3" are
  theirs, and which of them are "robust" (more than 3 sigma above the cut);
* measure the surface density of fast stars against radius, and the field
  level at 20-90" that foreground/background stars produce;
* the Poisson probability of the central excess, and the comparison of the
  inner 3" with the 3-10" ring, where the escape speed is the same if there
  is no black hole.
"""

from __future__ import annotations

import math

import numpy as np
from scipy import stats

import catalog
import config as cfg
import literature as lit


def mu_cut(vesc: float = cfg.VESC_CLUSTER, dist_kpc: float = cfg.DIST_KPC) -> float:
    """Proper motion (mas/yr) of a star moving at ``vesc`` km/s on the sky."""
    return vesc / (cfg.KMS_PER_MASYR_KPC * dist_kpc)


def sample(cat, r_max: float = 90.0, mags: str = "m3", cuts: dict | None = None) -> np.ndarray:
    """Haeberle-style high-quality sample: astrometric cuts + CMD envelope, r < r_max."""
    return (catalog.h24_quality(cat, cuts) & catalog.h24_cmd(cat, mags)
            & (cat["r"] < r_max))


def search(cat, *, centre=(0.0, 0.0), vesc=cfg.VESC_CLUSTER, dist_kpc=cfg.DIST_KPC,
           corrected=False, r_max=90.0, mags="m3", hq=None) -> dict:
    """Fast stars relative to a centre given as an offset (xi, eta) in arcsec from AvdM10."""
    hq = sample(cat, r_max + math.hypot(*centre) + 1.0, mags) if hq is None else hq
    xi = cat["xi"] - centre[0]
    eta = cat["eta"] - centre[1]
    r = np.hypot(xi, eta)
    mu, smu, sa, sd = catalog.pm_total(cat, corrected=corrected)
    cut = mu_cut(vesc, dist_kpc)
    with np.errstate(invalid="ignore", divide="ignore"):
        fast = hq & (r < r_max) & (mu > cut)
        robust = fast & ((mu - cut) / smu > 3.0)
    return dict(hq=hq & (r < r_max), fast=fast, robust=robust, r=r, mu=mu, smu=smu,
                v=catalog.pm_to_kms(mu, dist_kpc), sv=catalog.pm_to_kms(smu, dist_kpc),
                cut=cut, vesc=vesc, dist=dist_kpc)


def poisson_tail(k: int, lam: float) -> float:
    """P(N >= k) for a Poisson mean lam."""
    return float(stats.poisson.sf(k - 1, lam))


def density_profile(s: dict, edges, which: str = "robust") -> dict:
    sel = s[which]
    n = np.histogram(s["r"][sel], edges)[0]
    nall = np.histogram(s["r"][s["hq"]], edges)[0]
    area = np.pi * (edges[1:] ** 2 - edges[:-1] ** 2)
    lo, hi = stats.poisson.interval(0.6827, n)  # central 68% interval of the counts
    lo = np.where(n == 0, 0.0, lo)
    # for n = 0, quote the 84% one-sided upper limit (Gehrels 1986: 1.841)
    hi = np.where(n == 0, 1.841, stats.chi2.ppf(0.8413, 2 * (n + 1)) / 2)
    lo = np.where(n == 0, 0.0, stats.chi2.ppf(0.1587, 2 * n) / 2)
    return dict(edges=edges, n=n, n_all=nall, area=area, density=n / area,
                lo=lo / area, hi=hi / area, frac=np.where(nall > 0, n / np.maximum(nall, 1), 0))


def maxwell_tail(v: float, sigma: float) -> float:
    """Fraction of a 2D Maxwellian (1D dispersion sigma) with speed above v."""
    return math.exp(-v * v / (2 * sigma * sigma))


def sigma_1d(vx, vy, ex, ey) -> tuple[float, float]:
    """Maximum-likelihood 1D dispersion of two components with known errors."""
    from scipy.optimize import minimize_scalar

    def nll(s):
        tx, ty = s * s + ex * ex, s * s + ey * ey
        return 0.5 * np.sum(np.log(tx) + (vx - vx.mean()) ** 2 / tx
                            + np.log(ty) + (vy - vy.mean()) ** 2 / ty)
    res = minimize_scalar(nll, bounds=(1.0, 60.0), method="bounded")
    s = res.x
    h = 1e-3 * s
    d2 = (nll(s + h) - 2 * nll(s) + nll(s - h)) / h ** 2
    return float(s), float(1 / math.sqrt(d2))


def run(cat=None, verbose=True) -> dict:
    cat = catalog.load() if cat is None else cat
    hq = sample(cat, 100.0)
    s = search(cat, hq=hq)
    out = dict(mu_cut=s["cut"], n_with_pm_90=int(np.sum(np.isfinite(np.asarray(cat["pmra"]))
                                                        & (cat["r"] < 90))),
               n_quality_90=int(np.sum(catalog.h24_quality(cat) & (cat["r"] < 90))),
               n_hq_90=int(np.sum(s["hq"])))

    # 1. the stars within 3" -------------------------------------------------------
    inner = np.nonzero(s["fast"] & (s["r"] < 3.0))[0]
    names = {v: k for k, v in lit.H24_TABLE.items() for v in [v["id"]]}
    stars = []
    for i in inner[np.argsort(s["r"][inner])]:
        stars.append(dict(id=int(i), name=names.get(int(i), "?"), r=float(s["r"][i]),
                          xi=float(cat["xi"][i]), eta=float(cat["eta"][i]),
                          pmra=float(cat["pmra"][i]), pmdec=float(cat["pmdec"][i]),
                          mu=float(s["mu"][i]), smu=float(s["smu"][i]),
                          v=float(s["v"][i]), sv=float(s["sv"][i]),
                          nsig=float((s["mu"][i] - s["cut"]) / s["smu"][i]),
                          robust=bool(s["robust"][i]),
                          m606=float(cat["m606_m3"][i]), m814=float(cat["m814_m3"][i])))
    out["inner_fast"] = stars
    out["inner_names"] = "".join(sorted(x["name"] for x in stars))
    out["inner_robust_names"] = "".join(sorted(x["name"] for x in stars if x["robust"]))

    # 2. surface-density profile and the field level ----------------------------------
    edges = np.array([0, 1, 2, 3, 5, 10, 15, 20, 30, 40, 50, 60, 70, 80, 90.0])
    prof = density_profile(s, edges)
    prof_all = density_profile(s, edges, "fast")
    out["profile"] = {k: np.asarray(v).tolist() for k, v in prof.items()}
    out["profile_nonrobust"] = {k: np.asarray(v).tolist() for k, v in prof_all.items()}
    outer = (s["r"] >= 20) & (s["r"] < 90)
    area_out = np.pi * (90 ** 2 - 20 ** 2)
    n_bg = int(np.sum(s["robust"] & outer))
    n_bg_all = int(np.sum(s["fast"] & outer))
    bg = n_bg / area_out
    out.update(n_fast_20_90=n_bg, bg_density=bg, bg_density_err=math.sqrt(n_bg) / area_out,
               n_fast_nonrobust_20_90=n_bg_all, bg_density_nonrobust=n_bg_all / area_out)
    lam3 = bg * np.pi * 9.0
    n_rob3 = sum(x["robust"] for x in stars)
    out.update(lam_3=lam3, n_robust_3=n_rob3, n_fast_3=len(stars),
               p_robust_by_chance=poisson_tail(n_rob3, lam3),
               p_two_or_more=poisson_tail(2, lam3),
               p_h24_lam=poisson_tail(5, lit.H24["n_bg_expected_3"]))

    # 3. the inner 3" against the 3-10" ring ------------------------------------------------
    rin = s["hq"] & (s["r"] < 3)
    ring = s["hq"] & (s["r"] >= 3) & (s["r"] < 10)
    n_in, n_ring = int(rin.sum()), int(ring.sum())
    k_in = int(np.sum(s["robust"] & rin))
    k_ring = int(np.sum(s["robust"] & ring))
    k_ring_all = int(np.sum(s["fast"] & ring))
    ring_fast = [dict(id=int(i), r=float(s["r"][i]), v=float(s["v"][i]), sv=float(s["sv"][i]),
                      robust=bool(s["robust"][i]), m606=float(cat["m606_m3"][i]))
                 for i in np.nonzero(s["fast"] & ring)[0]]
    # dispersion in each region (km/s), from the HQ stars below the cut
    kv = cfg.KMS_PER_MASYR_KPC * cfg.DIST_KPC
    _, _, sa, sd = catalog.pm_total(cat)
    sig = {}
    for lab, m in (("inner", rin & ~s["fast"]), ("ring", ring & ~s["fast"])):
        sig[lab] = sigma_1d(np.asarray(cat["pmra"])[m] * kv, np.asarray(cat["pmdec"])[m] * kv,
                            sa[m] * kv, sd[m] * kv)
    sig_ring = sig["ring"][0]
    expected_ring = n_ring * maxwell_tail(cfg.VESC_CLUSTER, 20.0)
    expected_ring_own = n_ring * maxwell_tail(cfg.VESC_CLUSTER, sig_ring)
    fg_ring = bg * np.pi * (10 ** 2 - 3 ** 2)
    # if both regions shared one fast fraction, how surprising is the split?
    # (one-sided Fisher exact test: fewer fast stars in the ring than in the centre)
    table = [[k_in, n_in - k_in], [k_ring, n_ring - k_ring]]
    _, p_fisher = stats.fisher_exact(table, alternative="greater")
    # expected ring count if it had the inner fraction (after removing the field)
    frac_in = (k_in - lam3) / n_in
    out.update(n_inner=n_in, n_ring=n_ring, k_inner=k_in, k_ring=k_ring, k_ring_all=k_ring_all,
               ring_fast=ring_fast, sigma_inner=sig["inner"], sigma_ring=sig["ring"],
               maxwell_expected_ring=expected_ring, maxwell_expected_ring_own=expected_ring_own,
               fg_expected_ring=fg_ring, p_fisher=float(p_fisher),
               ring_expected_at_inner_fraction=frac_in * n_ring)

    # 4. robustness: corrected proper motions, distance, escape speed ----------------------
    var = {}
    for lab, kw in (("corrected_pms", dict(corrected=True)),
                    ("vesc_55.4", dict(vesc=55.4)), ("vesc_64.8", dict(vesc=64.8)),
                    ("vesc_68", dict(vesc=68.0)),
                    ("dist_5.494", dict(dist_kpc=cfg.DIST_KIN_KPC)),
                    ("dist_4.8_vesc_55.4", dict(dist_kpc=4.8, vesc=55.4)),
                    ("m1_photometry", dict(mags="m1"))):
        hq_v = sample(cat, 100.0, kw.pop("mags")) if "mags" in kw else hq
        sv_ = search(cat, hq=hq_v, **kw)
        m3 = sv_["fast"] & (sv_["r"] < 3)
        var[lab] = dict(
            mu_cut=sv_["cut"],
            fast=sorted(names.get(int(i), str(int(i))) for i in np.nonzero(m3)[0]),
            robust=sorted(names.get(int(i), str(int(i)))
                          for i in np.nonzero(m3 & sv_["robust"])[0]),
            n_robust_20_90=int(np.sum(sv_["robust"] & (sv_["r"] >= 20) & (sv_["r"] < 90))))
    out["variants"] = var

    if verbose:
        print(f"HQ sample within 90\": {out['n_hq_90']}  (quality only {out['n_quality_90']}; "
              f"H24: {lit.H24['n_hq_within_90']} of {lit.H24['n_all_within_90']}, we have "
              f"{out['n_with_pm_90']} with PMs)")
        print(f"cut {s['cut']:.4f} mas/yr; fast stars within 3\": {out['inner_names']} "
              f"(robust {out['inner_robust_names']})")
        for x in stars:
            print(f"   {x['name']} id {x['id']:7d} r={x['r']:.3f}\" v={x['v']:.1f}+-{x['sv']:.1f} "
                  f"({x['nsig']:.1f} sigma) F606W(m3)={x['m606']:.3f}")
        print(f"field: {n_bg} robust fast stars at 20-90\" -> {bg:.5f} +- "
              f"{out['bg_density_err']:.5f} /arcsec^2 (H24 61 and 0.0026+-0.0003); "
              f"non-robust {n_bg_all} -> {n_bg_all / area_out:.4f} (H24 0.0042)")
        print(f"expected field stars within 3\": {lam3:.3f} (H24 0.074); P(>={n_rob3}) = "
              f"{out['p_robust_by_chance']:.2e} (H24 1.7e-8); P(>=2) = {out['p_two_or_more']:.4f}")
        print(f"inner 3\": {k_in}/{n_in} robust fast; 3-10\" ring: {k_ring}/{n_ring} "
              f"(H24 1 of 2090); ring fast stars {ring_fast}")
        print(f"sigma_1D inner {sig['inner'][0]:.2f}+-{sig['inner'][1]:.2f}, ring "
              f"{sig_ring:.2f}+-{sig['ring'][1]:.2f} km/s; Maxwellian expectation in ring "
              f"{expected_ring:.1f} (sigma 20) / {expected_ring_own:.1f} (own sigma); "
              f"field {fg_ring:.2f}; Fisher p = {p_fisher:.2e}")
        for k, v in var.items():
            print(f"   {k:20s} cut {v['mu_cut']:.3f}: fast {''.join(v['fast'])} robust "
                  f"{''.join(v['robust'])}; robust at 20-90\": {v['n_robust_20_90']}")
    return out


if __name__ == "__main__":
    run()
