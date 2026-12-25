"""Every analysis step in order, each cached in data/derived/, and data/results.json.

Slow steps and their cost on 8 cores (a loaded 16-core machine):
  LIGO/Virgo spectral-EOS rebuild (2,396 stars x 2)      ~1 min
  LIGO/Virgo's spectral prior, 8,000 draws, our likelihood ~2 min
  dynesty, 9 scenarios                                    ~15 min
  posterior post-processing, 9 x 4,000 draws               ~15 min
  scorecard of the named equations of state               ~2 min
Everything else takes seconds. ``run(force=True)`` recomputes all of it.
"""

from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd

import config as cfg

RESULTS = cfg.DATA_DIR / "results.json"
SCENARIOS = ("prior", "gw_lvk", "gw_j0740", "xpsi_2021", "im_2021", "xpsi_now", "im_now",
             "xpsi_now_stammler", "xpsi_now_normpop")


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return [_jsonable(v) for v in x.tolist()]
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    return x


def _cached_csv(name: str, make, force: bool) -> pd.DataFrame:
    path = cfg.DERIVED_DIR / name
    if path.exists() and not force:
        return pd.read_csv(path, float_precision="round_trip")
    t = time.time()
    df = make()
    df.to_csv(path, index=False, float_format="%.6g")
    print(f"   {name}: {time.time() - t:.0f} s")
    return pd.read_csv(path, float_precision="round_trip")


def step_read2009(force: bool) -> dict:
    import read2009
    df = _cached_csv("read2009_table3_check.csv", read2009.replicate, force)
    special = {"MS2", "GS1", "H4", "H5", "H6", "H7"}
    clean = df[~df["eos"].isin(special)]
    out = dict(n_eos=int(len(df)), summary_all=read2009.summary(df),
               summary_clean=read2009.summary(clean.reset_index(drop=True)),
               excluded=sorted(special))
    out["rows"] = df[["eos", "mmax_tab", "mmax_ours", "mmax_dtab_pct", "r14_tab", "r14_ours",
                      "r14_dtab_pct", "mmax_dfit_pct", "r14_dfit_pct", "i1338_dfit_pct",
                      "crust_attached", "extrapolated"]].to_dict("records")
    return out


def step_nicer(force: bool) -> dict:
    import nicer
    df = _cached_csv("nicer_published_check.csv", nicer.published_check, force)
    out = dict(sources=df.to_dict("records"))
    inside = {}
    for key in nicer.PUBLISHED_CONTOURS:
        c = nicer.load_contour(key)
        post = nicer.posterior(key)
        from matplotlib.path import Path as MPath
        raw = float(np.sum(post.w[MPath(c).contains_points(np.column_stack([post.r, post.m]))]))
        inside[key] = dict(kde=post.kde.mass_inside(c[:, 0], c[:, 1]), samples=raw)
    out["mass_inside_published_68"] = inside
    return out


def step_gw(force: bool) -> dict:
    import gw170817 as gw
    out = {}
    q_prior = gw.load_gwtc1("prior", "low")["q"].to_numpy()
    for spin in ("low", "high"):
        df = gw.load_pe(spin)
        out[spin] = dict(n=int(len(df)), mc_det=float(df["mc_det"].median()),
                         mc_src=float(df["mc"].median()), z=float(df["z"].median()),
                         lambda_tilde=gw.lambda_tilde_summary(df, q_prior))
    chk = _cached_csv("lvk_spectral_eos_check.csv", gw.lvk_eos_check, force)
    stats = {}
    for col in ("dm1_pct", "dr1_km", "dlam1_pct", "dm2_pct", "dr2_km", "dlam2_pct"):
        x = chk[col].to_numpy()
        stats[col] = dict(median=float(np.median(x)), worst=float(x[np.argmax(np.abs(x))]))
    out["lvk_rebuild"] = dict(n=int(len(chk)), **stats)
    import lvk_prior_check
    out["lvk_prior_reweight"] = lvk_prior_check.run(force)
    lvk = gw.lvk_parametrized(True)
    r1 = np.percentile(lvk["Radius1_km"], [5, 50, 95])
    out["lvk_r1_from_their_samples"] = dict(median=float(r1[1]), plus=float(r1[2] - r1[1]),
                                            minus=float(r1[1] - r1[0]))
    return out


def step_masses() -> dict:
    import masses
    f = masses.fonseca_j0740()
    cdf = np.cumsum(f["pdf"]) * np.gradient(f["m"])
    cdf /= cdf[-1]
    q = [float(np.interp(p, cdf, f["m"])) for p in (0.16, 0.5, 0.84)]
    return dict(j0740_grid=dict(median=q[1], plus=q[2] - q[1], minus=q[1] - q[0]),
                radio=masses.RADIO_MASSES)


def step_scorecard(force: bool) -> dict:
    import scorecard
    df = _cached_csv("scorecard.csv", scorecard.evaluate, force)
    cols = ["label", "kind", "m_max", "r_max", "r14", "lam14", "lt_q087", "i1338", "crust14",
            "cs_max", "causal", "pass_mass", "pass_gw", "dlogl_gw_j0740", "dlogl_xpsi_now",
            "dlogl_im_now"]
    return dict(rows=df[cols].to_dict("records"),
                fails_mass=df.loc[~df["pass_mass"], "label"].tolist(),
                fails_gw=df.loc[~df["pass_gw"], "label"].tolist(),
                passes_both=df.loc[df["pass_mass"] & df["pass_gw"], "label"].tolist())


def step_inference(force: bool) -> dict:
    import inference
    import posterior as P
    out = {}
    for sc in SCENARIOS:
        path = cfg.DERIVED_DIR / f"dynesty_{sc}.npz"
        if force or not path.exists():
            t = time.time()
            inference.run(sc)
            print(f"   dynesty {sc}: {time.time() - t:.0f} s")
        run = inference.load_run(sc)
        ppath = cfg.DERIVED_DIR / f"posterior_{sc}.npz"
        if force or not ppath.exists() or ppath.stat().st_mtime < path.stat().st_mtime:
            t = time.time()
            P.compute(sc)
            print(f"   posterior {sc}: {time.time() - t:.0f} s")
        post = P.load(sc)
        s = P.summary(post)
        for q in ("r14", "m_max"):
            s[q]["95"] = P.interval(post[q], 0.95)
        out[sc] = dict(label=inference.SCENARIOS[sc]["label"], logz=run["logz"],
                       logzerr=run["logzerr"], ncall=run["ncall"], runtime_s=run["runtime_s"],
                       n_draws=int(len(post["r14"])), summary=s)
    return out


def step_compare(inf: dict) -> dict:
    """Our intervals at each published result's own credible level."""
    import posterior as P
    rows = []
    for q, table in (("r14", cfg.PUBLISHED_R14), ("m_max", cfg.PUBLISHED_MTOV)):
        for row in table:
            name, v, up, dn, lev, sc = row[:6]
            iv = P.interval(P.load(sc)[q], lev)
            rows.append(dict(quantity=q, published=name, level=lev, value=v, plus=up, minus=dn,
                             scenario=sc, ours=iv["median"], ours_plus=iv["plus"],
                             ours_minus=iv["minus"], shift=iv["median"] - v))
    return dict(rows=rows)


def step_glitches() -> dict:
    import glitches as G
    df = G.catalogue()
    sd = G.size_distribution(df)
    v = G.vela(df)
    v.pop("table", None)
    j = G.j0537(df)
    for k in ("size_uhz", "wait_d", "year", "used"):
        j.pop(k, None)
    pa = G.population_activity(df)
    return dict(n_glitches=int(len(df)), n_pulsars=int(df["jname"].nunique()),
                sizes=sd, vela=v, j0537=j, pooled=G.pooled_ratio(pa),
                pooled_without_vela_j0537=G.pooled_ratio(
                    pa, exclude=(cfg.VELA_JNAME, cfg.BIG_GLITCHER_JNAME)),
                n_pulsars_two_plus=int(len(pa)))


def step_superfluid() -> dict:
    import superfluid
    return superfluid.run()


def step_ov() -> dict:
    import eos as E
    import tov
    fam = tov.family(E.make_fermi_gas(), n=80)
    return dict(m_max=fam.m_max, r_at_mmax=fam.r_at_mmax,
                note="Oppenheimer & Volkoff 1939, Table I: 0.71 Msun (their radius 9.5 km)")


def run(force: bool = False) -> dict:
    t0 = time.time()
    res = dict(project="C8: What is inside a neutron star?",
               generated_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    steps = [("ov1939", lambda: step_ov()),
             ("read2009", lambda: step_read2009(force)),
             ("nicer", lambda: step_nicer(force)),
             ("gw170817", lambda: step_gw(force)),
             ("radio_masses", lambda: step_masses()),
             ("scorecard", lambda: step_scorecard(force)),
             ("inference", lambda: step_inference(force)),
             ("glitches", lambda: step_glitches()),
             ("superfluid", lambda: step_superfluid())]
    for name, fn in steps:
        t = time.time()
        print(f"{name} ...", flush=True)
        res[name] = fn()
        print(f"   done in {time.time() - t:.0f} s", flush=True)
    res["compare_published"] = step_compare(res["inference"])
    res["runtime_s"] = time.time() - t0
    RESULTS.write_text(json.dumps(_jsonable(res), indent=1))
    return res


def load() -> dict:
    return json.loads(RESULTS.read_text())


if __name__ == "__main__":
    import sys
    run(force="--force" in sys.argv)
    print("wrote", RESULTS)
