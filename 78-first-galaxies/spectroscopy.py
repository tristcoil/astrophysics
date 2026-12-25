"""The spectroscopic half of J8: Lyman-break redshifts and GN-z11's emission lines.

* ``break_fits``: every prism spectrum of a robust z > 9.4 galaxy (JADES DR4, plus
  the DJA reductions of the record holders) is fitted with the four absorption
  models of ``breakfit`` -- the bare IGM ("break"), a fully neutral IGM's damping
  wing ("wing"), and local damped absorbers ("dla", "wing+dla") -- once with the
  redshift free and once fixed at the published spectroscopic redshift.
  Comparing the free break redshift with the emission-line one shows how much
  neutral gas pushes the break redward.
* ``gnz11_lines``: GN-z11's grating spectra (two JADES tiers, G140M/G235M/G395M)
  through ``lines.measure``: systemic redshift, Lyman-alpha velocity offset, and
  the nitrogen lines (N IV] 1486, N III] 1750) that made GN-z11 famous.

Results go to ``data/derived/break_fits.json`` (+ model curves in an .npz) and
``data/derived/gnz11_lines.json``.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one BLAS thread per worker (set before numpy loads)

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402

BREAK_JSON = C.DERIVED_DIR / "break_fits.json"
BREAK_NPZ = C.DERIVED_DIR / "break_fits_models.npz"
GNZ11_JSON = C.DERIVED_DIR / "gnz11_lines.json"
C_KMS = 299792.458

EXCLUDED_JSON = C.DERIVED_DIR / "excluded_spectra.json"
#: A DJA spectrum found near a target stands for it only if its slit is centred within
#: this distance (genuine matches: <= 0.22", older JADES IDs included; the z = 3.48
#: neighbour of GS-z14-0 is at 0.37"), DJA's own secure redshift agrees, and DJA's
#: comment does not report a blend.
DJA_MAX_SEP_ARCSEC = 0.3
BLEND_WORDS = ("merged", "neighbo", "blend", "contamin")

#: z grid half-width and step of the free fits; N_HI grid of the DLA profiles.
FREE_DZ, FREE_STEP = 1.0, 0.005
NHI_GRID = np.round(np.arange(19.0, 23.61, 0.1), 2)


def _slug(name: str) -> str:
    import re
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_").lower()


def _dja_rows(key: str) -> dict[str, dict]:
    """DJA's table rows (slit position, z, grade, comment) of one target's query, by file."""
    import csv
    import io
    import targets as T
    q = T.SPEC_DIR / "dja" / "queries" / f"{key}.csv"
    text = q.read_text() if q.exists() else ""
    if not text.startswith("root"):
        return {}
    return {r["file"]: r for r in csv.DictReader(io.StringIO(text))}


def dja_problem(t: dict, row: dict | None) -> str | None:
    """Why a DJA spectrum must not stand for target ``t`` (None if it may)."""
    if row is None:
        return None
    sep = _sep_arcsec(t["ra"], t["dec"], float(row["ra"]), float(row["dec"]))
    if sep > DJA_MAX_SEP_ARCSEC:
        return f"slit centred {sep:.2f}\" away, on DJA source {row['srcid']}"
    try:
        z_dja = float(row.get("z") or "nan")
    except ValueError:
        z_dja = float("nan")
    if row.get("grade") == "3" and abs(z_dja - t["z_lit"]) > 1.0:
        return f"DJA's secure (grade 3) redshift is {z_dja:.2f}"
    comment = (row.get("comment") or "").strip()
    if any(w in comment.lower() for w in BLEND_WORDS):
        return f"blended with a neighbour (DJA comment: '{comment}')"
    return None


def prism_entries(excluded: list | None = None) -> list[dict]:
    """One entry per prism spectrum to fit (DR4 + DJA). DJA spectra that ``dja_problem``
    rejects go to ``excluded`` instead."""
    import targets as T
    out = []
    for r in T.dr4_highz(9.4):
        tier = r["TIER"].replace(f"{r['field']}-", "")
        url = C.dr4_spectrum_url(r["field"], tier, r["NIRSpec_ID"], "clear-prism")
        path = T.SPEC_DIR / "dr4" / Path(url).name
        if not path.exists():
            continue
        name = r["z_paper_name"] or f"JADES-{r['Unique_ID']}"   # as targets.load_targets names it
        out.append({"name": name, "key": _slug(name), "source": "JADES DR4",
                    "spectrum": r["Unique_ID"], "path": str(path), "z_spec": float(r["z_Spec"]),
                    "z_flag": r["z_Spec_flag"], "texp_s": float(r["tExp_PRISM"]),
                    "muv_dr4": float(r["MUV"]), "field": r["field"],
                    "dr5_id": int(r["NIRCam_DR5_ID"])})
    # DJA prism spectra of the named targets (fetched by fetch_data.py spectra).
    tj = C.DERIVED_DIR / "targets.json"
    dja_files: dict[str, list[Path]] = {}
    for p in sorted((T.SPEC_DIR / "dja").glob("*prism*.spec.fits")):
        dja_files.setdefault(_dja_target(p), []).append(p)
    if tj.exists():
        for t in json.loads(tj.read_text()):
            if t.get("kind") != "galaxy" or not np.isfinite(t.get("z_lit", np.nan)):
                continue
            if t["z_lit"] < 9.4:
                continue
            rows = _dja_rows(t["key"])
            for p in dja_files.get(t["name"], []):
                why = dja_problem(t, rows.get(p.name))
                if why:
                    if excluded is not None:
                        excluded.append({"name": t["name"], "spectrum": p.name, "reason": why})
                    continue
                out.append({"name": t["name"], "key": t["key"], "source": "DJA v4",
                            "spectrum": p.name, "path": str(p), "z_spec": float(t["z_lit"]),
                            "z_flag": "lit", "texp_s": float("nan"),
                            "muv_dr4": float("nan"), "field": t.get("field", ""),
                            "dr5_id": -1})
    return out


def _dja_target(path: Path) -> str | None:
    """Target name recorded for a DJA file in the download manifest."""
    import remote as R
    man = R.load_manifest()
    rel = str(Path(path).resolve().relative_to(C.DATA_DIR))
    return man.get(rel, {}).get("target")


def fit_entry(e: dict) -> tuple[dict, dict]:
    """All break fits of one spectrum. Returns (summary, model curves)."""
    import breakfit as B
    import spectra as S
    sp = S.read_any(Path(e["path"]))
    zs = e["z_spec"]
    out = dict(e)
    curves = {}
    for model in ("break", "wing"):
        r = B.fit(sp, zs, model=model, dz=FREE_DZ, step=FREE_STEP)
        out[f"{model}_z"] = r.z_best
        out[f"{model}_z_lo"] = r.z_lo
        out[f"{model}_z_hi"] = r.z_hi
        out[f"{model}_beta"] = r.beta
        out[f"{model}_k"] = r.k
        out[f"{model}_chi2"] = r.chi2_min
        out["n_pix"] = r.n_pix
        curves[f"{model}_zgrid"] = r.z_grid
        curves[f"{model}_chi2z"] = r.chi2_z
        curves[f"{model}_wave"] = r.wave
        curves[f"{model}_model"] = r.best_model
        edge = min(r.z_best - r.z_grid[0], r.z_grid[-1] - r.z_best) < 2 * FREE_STEP
        out[f"{model}_at_grid_edge"] = bool(edge)
    for model in ("break", "wing"):
        r = B.fit(sp, zs, model=model, z_fixed=zs)
        out[f"{model}_chi2_at_zspec"] = r.chi2_min
    for wing in (False, True):
        grid, chi2, nb, nlo, nhi = B.nhi_profile(sp, zs, wing=wing, nhi_grid=NHI_GRID)
        tag = "wingdla" if wing else "dla"
        out[f"{tag}_lognhi"] = nb
        out[f"{tag}_lognhi_lo"] = nlo
        out[f"{tag}_lognhi_hi"] = nhi
        out[f"{tag}_chi2"] = float(chi2.min())
        curves[f"{tag}_nhi_grid"] = grid
        curves[f"{tag}_nhi_chi2"] = chi2
        r = B.fit(sp, zs, model="wing+dla" if wing else "dla", z_fixed=zs, nhi_grid=[nb])
        curves[f"{tag}_wave"] = r.wave
        curves[f"{tag}_model"] = r.best_model
    # Data in the fit window, for plots.
    s = sp.cleaned()
    lo, hi = B.fit_window(zs)
    m = (s.wave_um > 0.6) & (s.wave_um < 5.5)
    curves["data_wave"], curves["data_fnu"], curves["data_err"] = (s.wave_um[m], s.fnu_njy[m],
                                                                   s.err_njy[m])
    curves["fit_window"] = np.array([lo, hi])
    out["dz_break"] = out["break_z"] - zs
    out["dv_break_kms"] = (out["break_z"] - zs) / (1 + zs) * C_KMS
    return out, curves


def _init_worker():
    from threadpoolctl import threadpool_limits
    threadpool_limits(1)                    # in case numpy was loaded before the env was set


def _worker(item):
    i, e = item
    t0 = time.time()
    try:
        out = fit_entry(e)
    except Exception as err:  # noqa: BLE001 - reported, the rest continue
        out = ({**e, "error": repr(err)}, {})
    return i, out, time.time() - t0


def break_fits(n_proc: int = 6, force: bool = False) -> list[dict]:
    if BREAK_JSON.exists() and not force:
        return json.loads(BREAK_JSON.read_text())
    excluded: list = []
    entries = prism_entries(excluded)
    EXCLUDED_JSON.write_text(json.dumps(excluded, indent=1))
    for e in excluded:
        print(f"  excluded {e['name']}: {e['spectrum']} -- {e['reason']}", flush=True)
    ctx = mp.get_context("fork")
    res = [None] * len(entries)
    t0 = time.time()
    with ctx.Pool(min(n_proc, len(entries)), initializer=_init_worker) as pool:
        for k, (i, out, dt) in enumerate(pool.imap_unordered(_worker, list(enumerate(entries)))):
            res[i] = out
            print(f"  [{k + 1}/{len(entries)}] {entries[i]['name']} ({entries[i]['source']}): "
                  f"{dt:.0f} s, elapsed {time.time() - t0:.0f} s", flush=True)
    summaries, arrays = [], {}
    for i, (s, c) in enumerate(res):
        s["index"] = i
        summaries.append(s)
        for k, v in c.items():
            arrays[f"{i}:{k}"] = np.asarray(v)
    BREAK_JSON.write_text(json.dumps(summaries, indent=1, default=float))
    np.savez(BREAK_NPZ, **arrays)
    return summaries


def gnz11_lines(force: bool = False) -> dict:
    if GNZ11_JSON.exists() and not force:
        return json.loads(GNZ11_JSON.read_text())
    import lines as L
    import spectra as S
    import targets as T
    out = {"tiers": {}}
    curves = {}
    for tier in ("mediumhst-00003991", "mediumjwst-00005591"):
        files = sorted((T.SPEC_DIR / "dr4").glob(f"*goods-n-{tier}_*"))
        sps = [S.read_dr4(p) for p in files
               if "prism" not in p.name and "g395h" not in p.name]
        m = L.measure(sps, 10.603)
        comb = L.combine(m["fits"])
        lya = [r for r in m["fits"] if r.line == "Lya"]
        rec = {"z_sys": m["z_sys"], "z_sys_err": m["z_sys_err"],
               "z_sys_lines": m["z_sys_lines"],
               "files": [p.name for p in files],
               "fits": [{k: getattr(r, k) for k in ("line", "disperser", "z", "z_lo", "z_hi",
                                                    "flux", "flux_err", "snr", "components",
                                                    "sigma_kms", "sigma_instr_kms", "chi2",
                                                    "n_pix")} for r in m["fits"]],
               "combined": comb}
        if lya:
            r = lya[0]
            rec["lya_dv_kms"] = (r.z - m["z_sys"]) / (1 + m["z_sys"]) * C_KMS
            rec["lya_dv_err_kms"] = (np.hypot(0.5 * (r.z_hi - r.z_lo), m["z_sys_err"])
                                     / (1 + m["z_sys"]) * C_KMS)
        out["tiers"][tier] = rec
        for i, r in enumerate(m["fits"]):
            for k in ("wave", "data", "err", "model"):
                curves[f"{tier}:{r.line}:{r.disperser}:{k}"] = getattr(r, k)
    # Both tiers together: one flux per line over every grating of both.
    allfits = []
    for tier in out["tiers"]:
        for f in out["tiers"][tier]["fits"]:
            allfits.append(f)
    both = {}
    for line in L.LINES:
        rs = [f for f in allfits if f["line"] == line and f["flux_err"] > 0]
        if not rs:
            continue
        w = np.array([1 / f["flux_err"] ** 2 for f in rs])
        fl = np.array([f["flux"] for f in rs])
        mean = float(np.sum(w * fl) / np.sum(w))
        err = float(1 / np.sqrt(np.sum(w)))
        chi2 = float(np.sum(w * (fl - mean) ** 2))
        both[line] = {"flux": mean, "flux_err": err, "snr": mean / err, "n": len(rs),
                      "chi2_between": chi2,
                      "flux_err_scaled": err * max(1.0, np.sqrt(chi2 / max(len(rs) - 1, 1)))}
    out["both_tiers"] = both
    zs = [out["tiers"][t]["z_sys"] for t in out["tiers"]]
    ze = [out["tiers"][t]["z_sys_err"] for t in out["tiers"]]
    w = 1 / np.square(ze)
    out["z_sys"] = float(np.sum(w * zs) / np.sum(w))
    out["z_sys_err"] = float(1 / np.sqrt(np.sum(w)))
    GNZ11_JSON.write_text(json.dumps(out, indent=1, default=float))
    np.savez(C.DERIVED_DIR / "gnz11_line_models.npz", **curves)
    return out


# --- Break redshifts against line redshifts --------------------------------------------

BVL_JSON = C.DERIVED_DIR / "break_vs_lines.json"
#: z_method texts that mean "measured from emission lines" (incl. ALMA [OIII] 88 um).
LINE_METHOD = r"emission line|lines|\[OIII\]|CIII\]|CIV|NIV|H-alpha|H-beta|Hbeta"
#: A spectrum enters the comparison if its free break fit is well inside the z grid,
#: covers enough pixels, fits acceptably and has a usable break.
QUALITY = {"min_pix": 40, "max_chi2_per_pix": 3.0, "max_half_width": 0.5}


def _sep_arcsec(ra1, de1, ra2, de2):
    d = np.radians
    c = (np.sin(d(de1)) * np.sin(d(de2)) + np.cos(d(de1)) * np.cos(d(de2)) * np.cos(d(ra1 - ra2)))
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600


def line_redshifts() -> list[dict]:
    """Systemic redshifts from emission lines: this project's GN-z11 value, the
    literature's line (and ALMA [OIII] 88 um) redshifts, and JADES DR4 flag-A/B
    redshifts (several lines). Each has a position for matching."""
    import re
    import pandas as pd
    import targets as T
    out = []
    g = gnz11_lines()
    lit = pd.read_csv(C.PROJECT_DIR / "literature" / "spectroscopic_z_gt_9p5.csv")
    for _, r in lit.iterrows():
        meth = str(r["z_method"])
        if not re.search(LINE_METHOD, meth, re.I) or not np.isfinite(r["ra_deg"]):
            continue
        if "Lyman-alpha emission" in meth and "DLA" in meth:       # model-dependent systemic z
            continue
        if re.search(r"no lines|EAZY", meth, re.I):                # "EAZY fit ... (no lines)"
            continue
        nums = [abs(float(x)) for x in re.findall(r"[0-9]*\.?[0-9]+(?:e-?[0-9]+)?", str(r["z_err"]))]
        err = max(nums) if nums and max(nums) > 0 else 0.01
        out.append({"name": r["name"], "ra": float(r["ra_deg"]), "dec": float(r["dec_deg"]),
                    "z_line": float(r["z_spec"]), "z_line_err": err, "method": meth,
                    "source": str(r["reference"])})
    for r in T.dr4_rows():
        if r["z_Spec"] > 9.4 and r["z_Spec_flag"] in ("A", "B"):
            out.append({"name": r["z_paper_name"] or f"JADES-{r['Unique_ID']}",
                        "ra": float(r["RA_TARG"]), "dec": float(r["DEC_TARG"]),
                        "z_line": float(r["z_Spec"]), "z_line_err": 0.005,
                        "method": f"JADES DR4 flag {r['z_Spec_flag']} (emission lines)",
                        "source": "JADES DR4 (Curtis-Lake et al. 2025; Scholtz et al. 2025)"})
    gn = next(t for t in out if t["name"] in ("GN-z11",))  # position from DR4
    out.append({"name": "GN-z11", "ra": gn["ra"], "dec": gn["dec"], "z_line": g["z_sys"],
                "z_line_err": g["z_sys_err"], "method": "this project: 12 lines in the gratings",
                "source": "J8 (lines.py)"})
    return out


def _bvl_worker(item):
    import breakfit as B
    import spectra as S
    i, e, z_line = item
    sp = S.read_any(Path(e["path"]))
    res = {}
    for wing in (False, True):
        grid, chi2, nb, nlo, nhi = B.nhi_profile(sp, z_line, wing=wing, nhi_grid=NHI_GRID)
        tag = "wingdla" if wing else "dla"
        res[f"{tag}_lognhi"], res[f"{tag}_lognhi_lo"], res[f"{tag}_lognhi_hi"] = nb, nlo, nhi
        res[f"{tag}_chi2"] = float(chi2.min())
    for model in ("break", "wing"):
        res[f"{model}_chi2_at_zline"] = B.fit(sp, z_line, model=model, z_fixed=z_line).chi2_min
    return i, res


def break_vs_lines(force: bool = False, n_proc: int = 6) -> dict:
    """How far the Lyman-break redshift of each prism spectrum lies from the
    systemic (line) redshift, and the DLA column that reconciles them."""
    if BVL_JSON.exists() and not force:
        return json.loads(BVL_JSON.read_text())
    tj = {t["name"]: t for t in json.loads((C.DERIVED_DIR / "targets.json").read_text())}
    refs = line_redshifts()
    fits = break_fits()
    rows = []
    for f in fits:
        if "error" in f or f["name"] not in tj:
            continue
        t = tj[f["name"]]
        cand = [r for r in refs if _sep_arcsec(t["ra"], t["dec"], r["ra"], r["dec"]) < 0.6]
        if not cand:
            continue
        own = [r for r in cand if r["source"].startswith("J8")]
        best = own[0] if own else min(cand, key=lambda r: r["z_line_err"])
        half = 0.5 * (f["break_z_hi"] - f["break_z_lo"])
        q = {"grid_edge": bool(f["break_at_grid_edge"]),
             "few_pixels": f["n_pix"] < QUALITY["min_pix"],
             "bad_fit": f["break_chi2"] / max(f["n_pix"], 1) > QUALITY["max_chi2_per_pix"],
             "broad": half > QUALITY["max_half_width"]}
        rows.append({"name": f["name"], "spectrum": f["spectrum"], "source": f["source"],
                     "index": f["index"], "z_line": best["z_line"], "z_line_err": best["z_line_err"],
                     "z_line_method": best["method"], "z_line_ref": best["source"],
                     "break_z": f["break_z"], "break_z_lo": f["break_z_lo"],
                     "break_z_hi": f["break_z_hi"], "wing_z": f["wing_z"],
                     "dz_break": f["break_z"] - best["z_line"],
                     "dz_wing": f["wing_z"] - best["z_line"],
                     "n_pix": f["n_pix"], "break_chi2": f["break_chi2"],
                     "quality_flags": [k for k, v in q.items() if v], "good": not any(q.values()),
                     "_path": f["path"]})
    ctx = mp.get_context("fork")
    work = [(i, {"path": r["_path"]}, r["z_line"]) for i, r in enumerate(rows) if r["good"]]
    with ctx.Pool(n_proc, initializer=_init_worker) as pool:
        for i, res in pool.imap_unordered(_bvl_worker, work):
            rows[i].update(res)
            rows[i]["dchi2_dla"] = rows[i]["break_chi2_at_zline"] - rows[i]["dla_chi2"]
    for r in rows:
        r.pop("_path")
    good = [r for r in rows if r["good"]]
    # one value per galaxy: inverse-variance mean of its spectra
    per_obj = {}
    for r in good:
        w = 1.0 / max(0.5 * (r["break_z_hi"] - r["break_z_lo"]), 0.01) ** 2
        o = per_obj.setdefault(r["name"], {"w": 0.0, "wdz": 0.0, "z_line": r["z_line"], "n": 0,
                                           "lognhi": []})
        o["w"] += w
        o["wdz"] += w * r["dz_break"]
        o["n"] += 1
        o["lognhi"].append(r["dla_lognhi"])
    objs = [{"name": k, "z_line": v["z_line"], "n_spectra": v["n"],
             "dz_break": v["wdz"] / v["w"], "dz_break_err": 1 / np.sqrt(v["w"]),
             "lognhi_median": float(np.median(v["lognhi"]))} for k, v in per_obj.items()]
    dz = np.array([o["dz_break"] for o in objs])
    dv = dz / (1 + np.array([o["z_line"] for o in objs])) * C_KMS
    out = {"quality_cuts": QUALITY, "n_spectra_matched": len(rows), "n_spectra_good": len(good),
           "n_objects": len(objs),
           "dz_break_median": float(np.median(dz)) if dz.size else float("nan"),
           "dz_break_mean": float(np.mean(dz)) if dz.size else float("nan"),
           "dz_break_nmad": float(1.4826 * np.median(np.abs(dz - np.median(dz)))) if dz.size else float("nan"),
           "dv_break_median_kms": float(np.median(dv)) if dv.size else float("nan"),
           "frac_positive": float(np.mean(dz > 0)) if dz.size else float("nan"),
           "objects": sorted(objs, key=lambda o: -o["z_line"]), "spectra": rows}
    BVL_JSON.write_text(json.dumps(out, indent=1, default=float))
    return out


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--nproc", type=int, default=6)
    ap.add_argument("--bvl-only", action="store_true", help="only the break-vs-line comparison")
    a = ap.parse_args()
    if a.bvl_only:
        b = break_vs_lines(a.force, a.nproc)
        print(json.dumps({k: v for k, v in b.items() if k not in ("spectra", "objects")}, indent=1))
        for o in b["objects"]:
            print(f"  {o['name']:>34s} z_line={o['z_line']:.4f} n={o['n_spectra']} "
                  f"dz={o['dz_break']:+.3f}+-{o['dz_break_err']:.3f} logN_HI~{o['lognhi_median']:.1f}")
        raise SystemExit(0)
    res = break_fits(a.nproc, a.force)
    for r in res:
        if "error" in r:
            print(r["name"], r["spectrum"], "ERROR", r["error"])
            continue
        print(f"{r['name']:>18s} {r['source']:9s} {r['spectrum'][:26]:26s} z_spec={r['z_spec']:.4f} "
              f"break={r['break_z']:.3f} [{r['break_z_lo']:.3f},{r['break_z_hi']:.3f}] "
              f"wing={r['wing_z']:.3f} chi2 b/w/dla={r['break_chi2_at_zspec']:.1f}/"
              f"{r['wing_chi2_at_zspec']:.1f}/{r['dla_chi2']:.1f} logN={r['dla_lognhi']:.1f}"
              f" [{r['dla_lognhi_lo']:.1f},{r['dla_lognhi_hi']:.1f}] npix={r['n_pix']}")
    g = gnz11_lines(a.force)
    print("GN-z11 z_sys", g["z_sys"], "+-", g["z_sys_err"])
