"""Every number of the README, computed once and written to results.json.

Each function below answers one question and returns plain numbers; figures.py and the
README take theirs from here. Heavy intermediate products live in data/derived/.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import blind as B  # noqa: E402
import bpt  # noqa: E402
import config as C  # noqa: E402
import emission as G  # noqa: E402
import library as L  # noqa: E402
import populations as Pop  # noqa: E402
import quasars as Q  # noqa: E402
import redshift as Z  # noqa: E402
import saha  # noqa: E402
import spectra as S  # noqa: E402
import stars as St  # noqa: E402

TABLES = C.PROJECT_DIR / "tables"


def spread(x) -> tuple:
    """(median, half of the 16-84% range, number) of the finite values."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    a, b = np.percentile(x, [16, 84])
    return float(np.median(x)), float((b - a) / 2), int(len(x))


# --- 1. Stars ------------------------------------------------------------------------------------

def balmer(t: pd.DataFrame) -> dict:
    """Where the hydrogen lines peak, with every knob turned."""
    out = {"lines": {n: St.balmer_peak(t, n) for n in ("Halpha", "Hbeta", "Hgamma", "Hdelta")}}
    out["methods"] = {m: St.balmer_peak(t, "Hbeta", teff=t[f"teff_{m}"]) for m in ("ji", "dl", "lh", "yc")}
    by_g = {}
    for a, b in ((3.3, 4.0), (4.0, 4.3), (4.3, 4.7)):
        q = t.copy()
        q.loc[(t.logg < a) | (t.logg >= b), "n_methods"] = 0          # clean() then drops them
        by_g[f"{a}-{b}"] = St.balmer_peak(q, "Hbeta")
    out["gravity"] = by_g
    out["kernel"] = {str(h): St.balmer_peak(t, "Hbeta", h=h, n_boot=50)["teff"] for h in (0.03, 0.05, 0.08)}
    # old stars of the halo that pass for A stars: who they are between 9,000 and 10,000 K
    from astropy.coordinates import SkyCoord
    latitude = np.abs(SkyCoord(t.ra.to_numpy(), t.dec.to_numpy(), unit="deg").galactic.b.deg)
    hot = St.clean(t, halo=True) & t.teff.between(9000, 10_000).to_numpy()
    old = St.horizontal_branch(t)
    out["look_alikes"] = {"n": int(hot.sum()), "horizontal_branch": int((hot & old).sum())}
    for who, k in (("horizontal_branch", hot & old), ("main_sequence", hot & ~old)):
        out["look_alikes"].update({f"Hbeta_{who}": float(t.Hbeta[k].median()), f"latitude_{who}": float(np.median(latitude[k]))})
    return out


def payne_model() -> dict:
    """What Saha and Boltzmann say, separately and together."""
    out = {"n2_peak_fixed_pe": {str(p): saha.level_population_peak(p) for p in (20.0, 200.0, 2000.0)}}
    out["hbeta_peak"] = {str(g): saha.strength_peak("Hbeta", g, 7500, 11_500) for g in (3.5, 4.0, 4.2, 4.5)}
    out["heI_4471_peak"] = saha.strength_peak("He I 4471", 4.1, 13_000, 26_000)
    # one ingredient switched off at a time, along the main sequence
    tt = (3500, 4000, 4500, 5000, 5777, 6500, 7500, 8500, 9500, 11_000, 13_000, 16_000, 20_000, 25_000, 30_000,
          35_000, 40_000)
    out["switches"] = {"teff": list(tt)}
    for n in ("Hbeta", "Ca II K", "Na D", "Mg b", "He I 4471", "He II 4542"):
        for ph in saha.PHYSICS:
            out["switches"][f"{n} | {ph}"] = [saha.strength(n, float(x), float(saha.main_sequence_logg(x)), ph)
                                              for x in tt]
    # where H-beta peaks on the main sequence, and how strong it is there
    out["hbeta_maximum"] = {}
    for ph in ("full", "never ionised", "no hydrogen fog", "the Sun's fog"):
        x = saha.strength_peak("Hbeta", None, 7500, 14_000, ph)
        out["hbeta_maximum"][ph] = {"teff": x, "ew": saha.strength("Hbeta", x, float(saha.main_sequence_logg(x)), ph)}
    out["hbeta_fall_to_20000"] = saha.why_hbeta_falls(20_000.0)
    out["fog"] = {str(x): saha.fog_share(float(x), 4.2) for x in (6000, 8000, 9000, 10_000, 20_000)}
    # how much of the K line's fading from the Sun to 8,500 K is the fog's doing (in logarithm)
    ew = {ph: [saha.strength("Ca II K", x, float(saha.main_sequence_logg(x)), ph) for x in (5777.0, 8500.0)]
          for ph in ("full", "the Sun's fog")}
    fade = {ph: float(np.log(a / b)) for ph, (a, b) in ew.items()}
    out["calcium_fade"] = {"factor": float(np.exp(fade["full"])), "factor_suns_fog": float(np.exp(fade["the Sun's fog"])),
                           "share_of_the_fog": 1.0 - fade["the Sun's fog"] / fade["full"]}
    # what the atoms are doing where the continuum forms (optical depth 0.3)
    out["atoms"] = {}
    for x in (5777, 9000, 15_000, 20_000, 25_000, 30_000, 35_000, 40_000):
        a = saha.atmosphere(float(x), float(saha.main_sequence_logg(x)))
        i = int(np.argmin(np.abs(a["tau"] - 0.3)))
        f = {el: [float(v[i]) for v in saha.ion_fractions(el, a["T"], a["ne"])] for el in ("H", "He", "Na", "Mg", "Ca")}
        out["atoms"][str(x)] = {"T": float(a["T"][i]), "hydrogen_neutral": f["H"][0], "helium_singly_ionised": f["He"][1],
                                "helium_doubly_ionised": f["He"][2], "sodium_neutral": f["Na"][0], "magnesium_neutral": f["Mg"][0],
                                "calcium_singly_ionised": f["Ca"][1],
                                # Boltzmann alone, at the temperature of the star's surface
                                "level_2_at_surface_temperature": float(4 * np.exp(-10.1988 / (saha.K_EV * x)))}
    # how much thicker the fog is than the Sun's, per gram of gas, at the same depth
    k = int(np.argmin(np.abs(saha.LOG_TAU - np.log10(0.3))))
    fog = {x: float(saha.atmosphere(float(x), float(saha.main_sequence_logg(x)))["k5000"][k])
           for x in (7000, 8000, 8500, 9000, 10_000, 11_000, 12_000, 15_000, 20_000)}
    sun = float(saha.atmosphere(*saha.SUN)["k5000"][k])
    out["fog_over_sun"] = {str(x): v / sun for x, v in fog.items()}
    out["sun"] = {n: saha.strength(n, 5772.0, 4.44) for n in ("Hbeta", "Ca II K", "Na D", "Mg b")}
    tt = np.arange(3400.0, 4500.0, 50.0)
    f = []
    for x in tt:
        a = saha.atmosphere(float(x), float(saha.main_sequence_logg(x)))
        i = int(np.argmin(np.abs(a["tau"] - 0.1)))
        f.append(float(saha.tio_fraction(a["T"], a["p"])[i]))
    out["tio_half_locked_at"] = float(np.interp(0.5, f[::-1], tt[::-1]))
    return out


def o_star_table(t: pd.DataFrame) -> tuple:
    """Our helium types against the published ones."""
    o = St.o_stars(t)
    lit = pd.read_csv(C.RAW_DIR / "reference" / "simbad_hot_stars.csv")
    m = o[["mangaid", "ra", "dec", "s2n", "teff", "teff_err", "HeI 4471", "HeII 4542", "log_ratio",
           "log_ratio_err", "subtype", "teff_type", "qual"]].merge(lit, on="mangaid", how="left")
    num = m.sp_type.astype(str).str.extract(r"^([OB])(\d(?:\.\d)?)")
    m["published"] = np.where(num[0] == "O", num[1].astype(float),
                              np.where(num[0] == "B", 10 + num[1].astype(float), np.nan))
    m["ours"] = m.subtype.str[1:].astype(float)
    # published O stars among the spectra we have (SIMBAD was asked about the whole catalogue)
    known = lit[lit.sp_type.astype(str).str.match(r"^O\d") & lit.mangaid.isin(t.mangaid)]
    d = (m.ours - m.published).where(m.published < 11)
    out = {"n": len(m), "n_published": int(d.notna().sum()), "mean_abs_diff": float(d.abs().mean()),
           "max_abs_diff": float(d.abs().max()), "known_o_in_library": len(known),
           "recovered": int(known.mangaid.isin(m.mangaid).sum()),
           "missed": known[~known.mangaid.isin(m.mangaid)][["main_id", "sp_type"]].values.tolist(),
           "catalogue_teff": [float(m.teff.min()), float(m.teff.max())],
           "type_teff": [float(m.teff_type.min()), float(m.teff_type.max())]}
    return out, m


def sodium(t: pd.DataFrame, flux) -> dict:
    """Na D and the diffuse bands of hot stars: follow the dust; Na D stands still while the star moves."""
    from scipy.stats import theilslopes
    out = St.interstellar_lines(t)
    out.pop("index")
    v = St.sodium_velocity(t, flux)
    r = theilslopes(v.v_line, v.v_star)
    fast = v[np.abs(v.v_star) > 70]
    out.update({"n_velocity": len(v), "slope": float(np.polyfit(v.v_star, v.v_line, 1)[0]),
                "slope_robust": [float(r[0]), float(r[2]), float(r[3])],
                "corr": float(np.corrcoef(v.v_star, v.v_line)[0, 1]), "n_fast": len(fast),
                "slope_fast": float(np.polyfit(fast.v_star, fast.v_line, 1)[0])})
    c = St.sodium_velocity(t, flux, control=True)
    r = theilslopes(c.v_line, c.v_star)
    out["control"] = {"n": len(c), "slope": float(np.polyfit(c.v_star, c.v_line, 1)[0]),
                      "slope_robust": [float(r[0]), float(r[2]), float(r[3])]}
    return out


#: Four recipes at one temperature: [Fe/H] ranges of the stacks of figure 7.
RECIPES = ((-0.1, 0.15), (-0.6, -0.4), (-1.15, -0.85), (-2.2, -1.8))


def recipe(t: pd.DataFrame, flux) -> dict:
    """Dwarfs of 5,900-6,200 K with different metal content: which lines notice?

    Hydrogen's strengths are measured in windows up to 70 A wide, and in Sun-like stars those are
    full of metal lines. So also: how deep the two lines are at their centres.
    """
    ok = St.clean(t) & ((t.teff > 5900) & (t.teff < 6200) & np.isfinite(t.feh)).to_numpy()
    lam = St.LAM
    out = {}
    for a, b in RECIPES:
        k = ok & ((t.feh > a) & (t.feh < b)).to_numpy()
        y = np.asarray(flux[np.flatnonzero(k)], float)
        depth = {}
        for n in ("Hdelta", "Hbeta"):
            left, _, right = S.INDEX[n]
            c1, c2 = (np.nanmedian(y[:, (lam > lo) & (lam < hi)], axis=1) for lo, hi in (left, right))
            x = (S.EMISSION[n] - np.mean(left)) / (np.mean(right) - np.mean(left))
            depth[f"{n}_depth"] = float(np.nanmedian(1 - y[:, np.argmin(np.abs(lam - S.EMISSION[n]))] / (c1 + (c2 - c1) * x)))
        out[f"{a}..{b}"] = {"n": int(k.sum()), "feh": float(t.feh[k].median()), "teff": float(t.teff[k].median()),
                            **{n: float(t[n][k].median()) for n in ("Ca II K", "Mg b", "Fe 5270", "Hdelta", "Hbeta")}, **depth}
    return out


def sspp_check() -> dict:
    """Our H-delta equivalent width against SEGUE's, on the same spectra."""
    s = St.sspp().rename(columns={"PLATE": "plate", "MJD": "mjd", "FIBERID": "fiber"})
    b = B.read_all()
    win = lambda c, w, rc, rw, bc, bw: S._vac((bc - bw / 2, bc + bw / 2), (c - w / 2, c + w / 2),   # noqa: E731
                                              (rc - rw / 2, rc + rw / 2))
    S.INDEX["Hdelta24"] = win(4101.8, 24, 4154, 20, 4010, 20)                 # Lee et al. 2008, Table 2
    rows = []
    for pl, mjd in C.PLATES:
        k = s[(s.plate == pl) & (s.mjd == mjd)].merge(b[(b.plate == pl) & (b["class"] == "STAR")][["fiber", "z"]],
                                                      on="fiber")
        if not len(k):
            continue
        p = S.read_plate(pl, mjd)
        for r in k.itertuples():
            lg = np.round(p["loglam"] - np.log10(1 + r.z), 7)
            ew = S.equivalent_width(lg, p["flux"][r.fiber - 1].astype(float), "Hdelta24",
                                    p["ivar"][r.fiber - 1].astype(float))[0]
            rows.append((r.Hdelta24side, ew))
    a = np.array(rows, float)
    a = a[np.isfinite(a).all(axis=1)]
    med, half, n = spread(a[:, 1] - a[:, 0])
    return {"n": n, "median_diff": med, "half_width": half, "slope": float(np.polyfit(a[:, 0], a[:, 1], 1)[0]),
            "n_sspp": len(s)}


# --- 2. Redshifts ------------------------------------------------------------------------------------

#: Who was wrong, and why, on the seven blind plates. Judged AFTER the blind run from the
#: spectra themselves, SIMBAD (mirror, 2026-10-14), the DR16 quasar catalogue, Gaia DR3 proper
#: motions and BOSS's repeat spectra, so it is a commentary, not part of the score.
#: "we" = redshift.py.
VERDICTS = {
    (730, 295): ("we", "M2 dwarf, too faint for us"),
    (730, 317): ("both", "a star: it moves (Gaia, 5 sigma); our second choice"),
    (730, 380): ("we", "helium white dwarf (DB): no such template"),
    (730, 467): ("neither", "two objects: an M dwarf in front of a star-forming galaxy"),
    (841, 83): ("we", "carbon star: no such template"),
    (841, 279): ("we", "quasar with its C IV line absorbed"),
    (841, 304): ("we", "broad-absorption-line quasar"),
    (841, 321): ("both", "L7.5 brown dwarf 2MASS J11555389+0559577"),
    (841, 451): ("we", "quasar with its Ly-alpha line absorbed; we miss by 4,700 km/s"),
    (841, 565): ("we", "broad-absorption-line quasar"),
    (954, 362): ("we", "carbon dwarf: no such template"),
    (954, 523): ("we", "L0 dwarf: no such template"),
    (954, 603): ("we", "M9 dwarf: no such template"),
    (1207, 126): ("we", "absorbed quasar; DR16Q's checked redshift lies between SDSS's (-1,100 km/s) and ours (+2,100)"),
    (1207, 348): ("both", "white-dwarf candidate without lines: it moves (Gaia, 24 sigma)"),
    (1207, 638): ("we", "broad-absorption-line quasar"),
    (1739, 454): ("we", "M9 dwarf: no such template"),
    (1739, 574): ("both", "quasar at z = 1.84 (DR16Q, by eye); SDSS took the deep cut in its C IV line for Ly-alpha"),
    (1739, 592): ("we", "carbon white dwarf PG 0913+104: no such template"),
    (1998, 343): ("we", "bright quasar; the right redshift was our second choice"),
    (1998, 429): ("we", "M8 dwarf: no such template"),
    (1998, 467): ("we", "helium white dwarf (DB): no such template"),
    (1998, 563): ("open", "faint radio galaxy; we put the 4000 A break at 6,900 A, SDSS at 7,900 A"),
    (2954, 73): ("we", "quasar with Ly-alpha and C IV absorbed"),
    (2954, 377): ("neither", "two objects: a star in front of a star-forming galaxy"),
    (2954, 568): ("we", "quasar with a narrow Ly-alpha line, which we took for [O II]"),
}


def blind_scores() -> tuple:
    d = B.compare(B.read_all())
    lim = np.where((d.class_sdss == "QSO") | (d["class"] == "QSO"), 3000.0, 1000.0)
    d["right"] = np.abs(d.dv) < lim
    d["confident"] = d.confidence > Z.CONFIDENT
    out = {}
    for name, part in (("development", d.plate == C.PLATES[0][0]), ("blind", d.plate != C.PLATES[0][0])):
        obj, sky = part & ~d.sky, part & d.sky
        good = obj & (d.zWarning == 0)
        warned = obj & (d.zWarning != 0)
        o = {"fibres": int(part.sum()), "sky": int(sky.sum()), "sky_confident": int((sky & d.confident).sum()),
             "sky_max": float(d.confidence[sky].max()), "good": int(good.sum()),
             "right": int((good & d.right).sum()), "confident": int((good & d.confident).sum()),
             "confident_right": int((good & d.confident & d.right).sum()), "warned": int(warned.sum()),
             "warned_confident": int((warned & d.confident).sum()),
             "warned_agree": int((warned & d.confident & d.right).sum()),
             "class_agree": int((good & (d["class"] == d.class_sdss)).sum())}
        o["right_fraction"] = o["right"] / o["good"]
        for c in ("GALAXY", "STAR", "QSO"):
            k = good & (d.class_sdss == c)
            m, h, n = spread(d.dv[k & d.right])
            o[c] = {"n": int(k.sum()), "wrong": int((k & ~d.right).sum()), "dv_median": m, "dv_half_width": h}
        out[name] = o
    bad = d[(d.plate != C.PLATES[0][0]) & ~d.sky & (d.zWarning == 0) & ~d.right].copy()
    v = [VERDICTS.get((p, f), ("?", "")) for p, f in zip(bad.plate, bad.fiber)]
    bad["who_is_wrong"], bad["comment"] = [x[0] for x in v], [x[1] for x in v]
    out["verdicts"] = {str(k): int(n) for k, n in bad.who_is_wrong.value_counts().items()}
    return out, d, bad


def third_opinion(d) -> tuple:
    """SDSS's pipeline and ours, both against the checked redshifts of the DR16 quasar catalogue."""
    m = d[d.z_checked.notna() & (d.plate != C.PLATES[0][0]) & (d.zWarning == 0)].copy()
    m["dv_sdss"] = S.C_KMS * np.log((1 + m.z_sdss) / (1 + m.z_checked))
    m["dv_ours"] = S.C_KMS * np.log((1 + m.z) / (1 + m.z_checked))
    count = lambda k: {"n": len(k), "sdss_right": int((k.dv_sdss.abs() < 3000).sum()),                     # noqa: E731
                       "ours_right": int((k.dv_ours.abs() < 3000).sum()),
                       "sdss_far_off": int((k.dv_sdss.abs() > 10_000).sum()), "ours_far_off": int((k.dv_ours.abs() > 10_000).sum())}
    eye = m.checked_by.isin(("VI", "DR7QV_SCH"))
    return {"all": count(m), "by_eye": count(m[eye]), "measured_again": count(m[~eye]),
            "agree_but_far_off": int((m.right & (m.dv_sdss.abs() > 10_000)).sum())}, m


def hollow_quasars(d) -> dict:
    """Galaxies that our machine named quasars though their redshift is right. How much quasar
    light did the fit really use? (Our quasar recipe also holds an old host galaxy, so an old
    galaxy can pass for a quasar without the quasar, with fewer free numbers.)"""
    import templates as T
    k = d[(d.plate != C.PLATES[0][0]) & ~d.sky & (d.zWarning == 0) & (d.class_sdss == "GALAXY") & (d["class"] == "QSO") & d.right]
    share = []
    for (plate, mjd), part in k.groupby(["plate", "mjd"]):
        p = S.read_plate(plate, mjd)
        fit_g, fit_q = Z.Fitter(T.galaxy(), p["loglam"]), Z.Fitter(T.quasar(), p["loglam"])
        for fiber in part.fiber:
            i = int(np.flatnonzero(p["fiber"] == fiber)[0])
            r = Z.classify(p["flux"][i], p["ivar"][i], p["loglam"], fit_g, fit_q, T.stars(), keep=True)
            at = fit_q.shift[r["index"]] + np.arange(len(p["loglam"]))
            light = r["amp"][0] * T.quasar().T[0, at[(at >= 0) & (at < T.quasar().T.shape[1])]].mean()
            share.append(light / np.median(p["flux"][i][p["ivar"][i] > 0]))
    share = np.array(share)
    return {"n": len(share), "no_quasar_light": int((share < 0.005).sum()), "below_a_tenth": int((share < 0.1).sum())}


def off_the_list(bad) -> dict:
    """``classify`` lists only the six best fits of each kind before it scores them. How often did a
    better-scoring redshift stay off the list among the disagreements, and was it right?"""
    import templates as T
    q = np.arange(-0.006, 0.8, 1e-4)                                   # log10(1 + z)
    n = right = 0
    for (plate, mjd), part in bad.groupby(["plate", "mjd"]):
        p = S.read_plate(plate, mjd)
        fits = Z.Fitter(T.galaxy(), p["loglam"]), Z.Fitter(T.quasar(), p["loglam"])
        for r in part.itertuples():
            i = int(np.flatnonzero(p["fiber"] == r.fiber)[0])
            s = Z.score_curve(p["flux"][i], p["ivar"][i], p["loglam"], fits, T.stars(), q)
            top = q[int(np.argmax(s))]
            if abs(top - np.log10(1 + r.z)) > 8e-4:                    # 550 km/s
                n += 1
                truth = r.z_checked if np.isfinite(r.z_checked) else r.z_sdss
                right += abs(top - np.log10(1 + truth)) < 4.3e-3       # 3,000 km/s
    return {"n": len(bad), "better_elsewhere": int(n), "of_these_right": int(right)}


def quasar_scores() -> dict:
    b = Q.read_blind()
    dv = S.C_KMS * np.log((1 + b.z) / (1 + b.z_pipe))
    ok = b.zwarning == 0
    r = np.abs(dv) < 3000
    m, h, n = spread(dv[ok & r])
    return {"n": int(ok.sum()), "right": int((ok & r).sum()), "right_fraction": float(r[ok].mean()),
            "dv_median": m, "dv_half_width": h, "called_galaxy": int((ok & (b["class"] == "GALAXY")).sum())}


def quasar_lines() -> dict:
    q = Q.measure()
    out = {"n": len(q), "measured": {n: int((q[f"{n}_sn"] > 8).sum()) for n in Q.LINES}}

    def shift(a, b):
        k = (q[f"{a}_sn"] > 8) & (q[f"{b}_sn"] > 8) & (q[f"{a}_err"] < 600) & (q[f"{b}_err"] < 600)
        v = S.C_KMS * np.log((1 + q[f"{a}_z"]) / (1 + q[f"{b}_z"]))
        v = v[k]
        med, half, _ = spread(v)
        k2 = np.abs(v - med) < 4 * half
        med, half, n = spread(v[k2])
        return {"median": med, "half_width": half, "n": n, "err": 1.25 * half / np.sqrt(n)}, v[k2]

    pairs = (("Mg II", "[O III]"), ("Hbeta", "[O III]"), ("C III]", "Mg II"), ("C IV", "Mg II"), ("Lya", "Mg II"),
             ("Lya", "C IV"))
    out["shifts"] = {f"{a} - {b}": shift(a, b)[0] for a, b in pairs}
    u = Q.unblended_ciii()
    med, half, n = spread(u.v_ciii_mgii)
    out["ciii_unblended"] = {"median": med, "half_width": half, "n": n, "err": 1.25 * half / np.sqrt(n),
                             "siiii_over_ciii": float(u.siiii_over_ciii.median())}
    _, v = shift("C IV", "Mg II")
    ll = q.logL1700[v.index]
    k = np.isfinite(ll)
    rng = np.random.default_rng(5)
    fit = np.polyfit(ll[k] - 45, v[k], 1)
    bs = []
    for _ in range(500):
        j = rng.integers(0, k.sum(), k.sum())
        bs.append(np.polyfit((ll[k] - 45).to_numpy()[j], v[k].to_numpy()[j], 1))
    e = np.std(bs, axis=0)
    out["civ_trend"] = {"slope": float(fit[0]), "slope_err": float(e[0]), "at_45": float(fit[1]),
                        "at_45_err": float(e[1]), "logL": [float(x) for x in np.percentile(ll[k], [5, 50, 95])]}
    # Ly-alpha against C IV drifts apart toward high redshift: is it the distance, or the luminosity?
    from scipy.optimize import least_squares
    _, v = shift("Lya", "C IV")
    v = v[np.isfinite(q.logL1700[v.index])]
    zz, ll = q["C IV_z"][v.index], q.logL1700[v.index]
    near, far = (zz < 2.3), (zz > 3.5)
    X, y = np.column_stack([np.ones(len(v)), zz - 2.8, ll - 45.6]), v.to_numpy()
    solve = lambda j: least_squares(lambda b: (y[j] - X[j] @ b) / 800, [800.0, 0.0, 0.0], loss="soft_l1").x     # noqa: E731
    best, bs = solve(np.arange(len(y))), np.array([solve(rng.integers(0, len(y), len(y))) for _ in range(200)])
    out["lya_civ_trend"] = {"n": len(y), "below_z_2.3": float(v[near].median()), "above_z_3.5": float(v[far].median()),
                            "logL_below_z_2.3": float(ll[near].median()), "logL_above_z_3.5": float(ll[far].median()),
                            "per_unit_z": float(best[1]), "per_unit_z_err": float(bs[:, 1].std()),
                            "per_dex_L": float(best[2]), "per_dex_L_err": float(bs[:, 2].std())}
    m, h, n = spread(S.C_KMS * np.log((1 + q["[O III]_z"]) / (1 + q.z_pipe))[(q["[O III]_sn"] > 8)])
    out["oiii_vs_pipeline"] = {"median": m, "half_width": h, "n": n}
    return out


#: Lines that stand still while everything else is redshifted: gas of our own Galaxy, and empty controls.
UPRIGHT = (("Ca II K", 3934.78), ("Ca II H", 3969.59), ("Na D2", 5891.58), ("Na D1", 5897.56),
           ("control 4030", 4030.0), ("control 5830", 5830.0))


def milky_way_gas(n_boot: int = 60) -> dict:
    """Absorption at zero redshift in thousands of quasar spectra: median profile and its width.

    Each spectrum is divided by a straight line through +-1200-3500 km/s; the equivalent width is
    read within 250 km/s from the median of all spectra with S/N > 4 per pixel. Low and high dust:
    the outer thirds in E(B-V) of the Milky Way.
    """
    d, flux, ivar = Q.load()
    ebv = d.ebv.to_numpy()
    out = {}
    for name, w in UPRIGHT:
        v = S.C_KMS * np.log(Q.LAM / w)
        m, side = np.abs(v) < 3500, np.abs(v) > 1200
        y = np.where(ivar[:, m] > 0, flux[:, m], np.nan).astype(float)
        sn = np.nanmedian(y * np.sqrt(ivar[:, m]), axis=1)
        c = side[m]
        rows, keep = [], []
        for i in np.flatnonzero(sn > 4):
            ok = c & np.isfinite(y[i])
            if ok.sum() < 0.8 * c.sum():
                continue
            cont = np.polyval(np.polyfit(v[m][ok], y[i][ok], 1), v[m])
            if (cont > 0).all():
                rows.append(y[i] / cont), keep.append(i)
        rows, keep = np.array(rows), np.array(keep)
        core = np.abs(v[m]) < 250
        dl = Q.LAM[m] * np.log(10) * S.DLOG
        ew = lambda k: float(np.sum((1 - np.nanmedian(rows[k][:, core], axis=0)) * dl[core]))      # noqa: E731
        rng = np.random.default_rng(11)
        err = lambda k: float(np.std([ew(rng.choice(k, len(k))) for _ in range(n_boot)]))           # noqa: E731
        a = np.arange(len(keep))
        lo, hi = a[ebv[keep] < np.percentile(ebv[keep], 33.3)], a[ebv[keep] > np.percentile(ebv[keep], 66.7)]
        out[name] = {"n": len(a), "ew": ew(a), "err": err(a), "ew_low_dust": ew(lo), "err_low_dust": err(lo),
                     "ew_high_dust": ew(hi), "err_high_dust": err(hi), "ebv_low": float(np.median(ebv[keep][lo])),
                     "ebv_high": float(np.median(ebv[keep][hi]))}
    return out


# --- 3. Gas -------------------------------------------------------------------------------------------

def plate_gas() -> tuple:
    """Our line fluxes on the eight plates against MPA-JHU's, and the hidden H-beta."""
    import fetch_data as F
    d = G.measure_plates(B.read_all()).rename(columns={"sigma_balmer": "s_balmer", "sigma_forbidden": "s_forbidden"})
    d = d.merge(B.pipeline()[["plate", "mjd", "fiber", "specObjID", "snMedian"]], on=["plate", "mjd", "fiber"])
    for tab in ("galSpecLine", "galSpecIndx"):
        x = pd.concat([F.read_sky(f"{tab}-{lo:04d}") for lo in sorted({p // 100 * 100 for p, _ in C.PLATES})])
        d = d.merge(x, on="specObjID", how="left")
    d = d.merge(pd.concat([F.read_sky(f"spectofiber-{p:04d}") for p, _ in C.PLATES]), on="specObjID", how="left")
    strong = lambda a, b: (d[b + "_flux"] / d[b + "_flux_err"] > 10) & (d[a] / d[a + "_err"] > 10)      # noqa: E731
    lg = lambda a: np.log10(a.where(a > 0))                                                           # noqa: E731
    k = strong("Halpha", "h_alpha")
    out = {"n": len(d)}
    names = ("median", "half_width", "n")
    out["halpha_raw"] = dict(zip(names, spread(lg(d.Halpha / d.h_alpha_flux)[k])))
    out["halpha_scaled"] = dict(zip(names, spread(lg(d.Halpha * d.spectofiber / d.h_alpha_flux)[k])))
    k = strong("Halpha", "h_alpha") & strong("[N II] 6584", "nii_6584")
    out["nii_halpha"] = dict(zip(names, spread(lg(d["[N II] 6584"] / d.Halpha)[k] - lg(d.nii_6584_flux / d.h_alpha_flux)[k])))
    k = strong("Hbeta", "h_beta") & strong("[O III] 5007", "oiii_5007")
    out["oiii_hbeta"] = dict(zip(names, spread(lg(d["[O III] 5007"] / d.Hbeta)[k] - lg(d.oiii_5007_flux / d.h_beta_flux)[k])))
    k = (d.Halpha / d.Halpha_err > 20) & (d.sigma_balmer > 0)
    out["sigma"] = dict(zip(names, spread((d.s_balmer - d.sigma_balmer)[k])))
    k = d.snMedian > 8
    out["d4000"] = dict(zip(names, spread((d.D4000n - d.d4000_n)[k])))
    # the hydrogen lines against atomic physics, ours and the catalogue's (its scale: x spectofiber)
    lines = list(G.RECOMBINATION)
    f, c, e = (d[[n + x for n in lines]].to_numpy(float) * d.spectofiber.to_numpy(float)[:, None] for x in ("", "_cont", "_err"))
    k = ((d.Halpha / d.Halpha_err > 20) & d.z_used.between(0.02, 0.2) & (d["[N II] 6584"] / d.Halpha < 0.5) & (d.h_beta_flux > 0)
         & (d.h_alpha_flux > 0) & (d.Hgamma / d.Hgamma_err > 3)).to_numpy() & np.isfinite(f + c + e).all(axis=1)
    theirs = np.column_stack([d.h_alpha_flux, d.h_beta_flux, f[:, 2]]).astype(float)
    out["recombination"] = {f"{who}, {law}": G.recombination_check(y[k], c[k], e[k], fn) for who, y in (("ours", f), ("MPA-JHU", theirs))
                            for law, fn in (("Milky Way dust", L.dust_curve), ("Calzetti dust", G.calzetti))}
    names, counts = np.unique(bpt.plate_classes(d).astype(str), return_counts=True)
    out["classes"] = {n or "unclassified": int(c) for n, c in zip(names, counts)}
    k = (d.Hbeta / d.Hbeta_err > 5) & np.isfinite(d.Hbeta_naive)
    f = (d.Hbeta_naive / d.Hbeta)[k]
    out["hidden_hbeta"] = {"n": int(k.sum()), "median_fraction_seen": float(f.median()),
                           "looks_like_absorption": float((f < 0).mean()), "below_half": float((f < 0.5).mean())}
    # what the mistake would do to the BPT diagram
    four = np.ones(len(d), bool)
    for n in ("Halpha", "Hbeta", "[O III] 5007", "[N II] 6584"):
        four &= (d[n] / d[f"{n}_err"] > 3).to_numpy()
    four &= np.isfinite(d.Hbeta_naive).to_numpy()
    x = lg(d["[N II] 6584"] / d.Halpha)
    y = lg(d["[O III] 5007"] / d.Hbeta)
    with np.errstate(invalid="ignore", divide="ignore"):
        yn = np.where(d.Hbeta_naive > 0, lg(d["[O III] 5007"] / d.Hbeta_naive.where(d.Hbeta_naive > 0)), np.inf)
    above = (y > bpt.kauffmann03(x)).to_numpy()
    more = lg(d["[O III] 5007"] / (d.Hbeta + 0.35 * d.Hbeta_cont))                       # if we miss 0.35 A of H-beta
    out["bpt_shift"] = {"n": int(four.sum()), "above_correct": float(above[four].mean()),
                        "above_hbeta_plus_0.35": float((more > bpt.kauffmann03(x))[four].mean()),
                        "above_naive": float((yn > bpt.kauffmann03(x))[four].mean()),
                        "median_shift": float(np.median((yn - y)[four & np.isfinite(yn)]))}
    return out, d


def bpt_results(d: pd.DataFrame) -> tuple:
    """The whole Main Galaxy Sample, with the published class shares as answer key."""
    k = bpt.add_vmax(bpt.mgs(d))
    out = {"n_catalogue": len(d), "n_sample": len(k)}
    keep = None
    for tag, sc in (("raw_errors", False), ("scaled_errors", True)):
        det = bpt.detected(k, scaled=sc)
        cls = bpt.classify(k, det)
        n = det.sum()
        r = bpt.ratios(k)
        x, y = r.nii.to_numpy(), r.oiii.to_numpy()
        agn = det & (y > bpt.kauffmann03(x))
        o = {"n_lines": int(n), "lines_fraction": float(n / len(k)), "agn_side": float(agn.sum() / n)}
        o.update({c: float((cls == c).sum() / n) for c in ("star-forming", "composite", "Seyfert", "LINER")})
        hi, right = y > np.log10(3), x > np.log10(0.6)
        o["k03_seyfert"] = float((agn & hi & right).sum() / agn.sum())
        o["k03_liner"] = float((agn & ~hi & right).sum() / agn.sum())
        ew = -k.h_alpha_eqw.to_numpy(float)
        o["liner_weak"] = float((ew[cls == "LINER"] < 3).mean())
        o["seyfert_weak"] = float((ew[cls == "Seyfert"] < 3).mean())
        out[tag] = o
        if not sc:
            keep = (det, cls)
    # Kewley et al. (2006): their sample, their scheme; then what two choices do to the shares
    six = (*bpt.FOUR, "sii_6717", "sii_6731")
    m6 = bpt.mgs(d, z=(0.04, 0.1))
    fixed = m6.copy()                                    # Groves et al. (2012): 0.35 A of H-beta missing in DR7's fluxes
    fixed["h_beta_flux"] += 0.35 * (m6.h_beta_flux / (-m6.h_beta_eqw).where(m6.h_beta_eqw < -0.05)).fillna(0.0)
    for tag, x, need in (("kewley06_scheme", m6, six), ("kewley06_with_oi", m6, (*six, "oi_6300")), ("kewley06_hbeta_plus", fixed, six)):
        det6 = bpt.detected(x, need)
        c6 = bpt.kewley06(x, det6)
        out[tag] = {"n": int(det6.sum()), **{c: float((c6 == c).sum() / det6.sum()) for c in
                    ("star-forming", "composite", "Seyfert", "LINER", "ambiguous")}}
    det, cls = keep
    mass = bpt.agn_by_mass(k, det, cls, np.arange(8.5, 12.01, 0.25))
    mass.to_csv(C.DERIVED_DIR / "agn_by_mass.csv", index=False)
    ok = (k.vmax > 0) & np.isfinite(k.lgm_tot_p50)
    w = 1 / k.vmax.where(ok)
    agn = np.isin(cls, ("composite", "Seyfert", "LINER"))
    hi, lo = (k.lgm_tot_p50 > 11) & ok, (k.lgm_tot_p50 < 10) & (k.lgm_tot_p50 > 8.5) & ok
    out["mass"] = {"agn_of_lines_above_11": float((w * agn)[hi].sum() / (w * det)[hi].sum()),
                   "lines_below_10": float((w * det)[lo].sum() / w[lo].sum()),
                   "agn_below_10": float((w * agn)[lo].sum() / w[lo].sum())}
    # is the trend with mass a distance effect? split the 10.5-11 bin by redshift
    mid = (k.lgm_tot_p50 > 10.5) & (k.lgm_tot_p50 < 11)
    zz = {}
    for a, b in ((0.02, 0.06), (0.06, 0.09), (0.09, 0.13), (0.13, 0.2)):
        s = (mid & (k.z > a) & (k.z < b)).to_numpy()
        zz[f"{a}-{b}"] = {"n": int(s.sum()), "lines": float(det[s].mean()),
                          "agn_of_lines": float(agn[s].sum() / det[s].sum())}
    out["mass_10.5_11_by_redshift"] = zz
    # ... and the climb with mass inside narrow slices of distance, where distance cannot fake it
    m = k.lgm_tot_p50.to_numpy(float)
    climb = {}
    for a, b in ((0.03, 0.05), (0.05, 0.07), (0.07, 0.10), (0.10, 0.14)):
        s = (k.z > a).to_numpy() & (k.z < b).to_numpy()
        row = {}
        for lo in np.arange(9.0, 11.51, 0.5):
            q = s & (m >= lo) & (m < lo + 0.5)
            if (q & det).sum() >= 50:
                row[f"{lo:.1f}"] = {"n": int(q.sum()), "lines": float(det[q].mean()),
                                    "agn_of_lines": float((agn & q).sum() / (det & q).sum()),
                                    "agn": float((agn & q).sum() / q.sum())}
        climb[f"{a}-{b}"] = row
    out["climb_in_slices"] = climb
    return out, k, det, cls


# --- 4. The 4000 A break ---------------------------------------------------------------------------------

def ageing_tracks(force: bool = False) -> dict:
    """D4000n and H-delta of a population against its age, four compositions (4 minutes; cached)."""
    path = C.DERIVED_DIR / "ageing.json"
    if path.exists() and not force:
        return json.loads(path.read_text())
    ages = np.round(np.arange(7.0, 10.16, 0.05), 3)
    rows = {}
    for feh in C.MIST_FEH:
        p = Pop.ageing(feh, ages)
        rows[str(feh)] = {"log_age": [x["log_age"] for x in p], "D4000n": [x["D4000n"] for x in p],
                          "Hdelta": [x["Hdelta_A"] for x in p]}
    path.write_text(json.dumps(rows))
    return rows


def break_results(k: pd.DataFrame, t: pd.DataFrame, force: bool = False) -> dict:
    from scipy.stats import spearmanr
    good = (k.d4000_n > 0.8) & (k.d4000_n < 2.6) & (k.d4000_n_err < 0.05) & np.isfinite(k.gr_rest) & \
           (k.gr_rest > 0) & (k.gr_rest < 1.2)
    out = {"n": int(good.sum()), "rho_colour": float(spearmanr(k.d4000_n[good], k.gr_rest[good])[0])}
    rows = ageing_tracks(force)
    a, d4 = np.array(rows["0.0"]["log_age"]), np.array(rows["0.0"]["D4000n"])
    late = a > 8.3
    out["age_at_1.5_Gyr"] = float(10 ** np.interp(1.5, d4[late], a[late]) / 1e9)
    out["d4000_at_10_Gyr"] = {f: float(np.interp(10.0, r["log_age"], r["D4000n"])) for f, r in rows.items()}
    out["d4000_at_1_Gyr"] = {f: float(np.interp(9.0, r["log_age"], r["D4000n"])) for f, r in rows.items()}
    ok = St.clean(t)
    teff = St.corrected_temperature(t)
    med = lambda lo, hi: float(np.nanmedian(t.D4000n[ok & (teff > lo) & (teff < hi)]))      # noqa: E731
    out["stars"] = {"20000": med(17_000, 24_000), "9500": med(9000, 10_000), "6500": med(6350, 6650),
                    "5800": med(5700, 5900), "4500": med(4350, 4650)}
    return out


def _stars(force: bool) -> dict:
    t = St.line_table(force)
    _, flux, _ = L.load()
    res = {"library": {"n_spectra": int(len(t)), "n_with_teff": int(np.isfinite(t.teff).sum()),
                       "n_clean": int(St.clean(t, dwarfs=False).sum())}}
    res["balmer"] = balmer(t)
    res["saha"] = payne_model()
    res["saha"]["hbeta_too_weak_by"] = 1 - res["saha"]["hbeta_maximum"]["full"]["ew"] / res["balmer"]["lines"]["Hbeta"]["ew"]
    res["o_stars"], o = o_star_table(t)
    o.drop(columns=["ours", "published"]).round(4).to_csv(TABLES / "o_stars.csv", index=False)
    res["interstellar"] = sodium(t, flux)
    res["payne"] = {"all": St.variance_explained(t, flux, t_min=3400, t_max=25_000),
                    "FG": St.variance_explained(t, flux, t_min=5500, t_max=6500, n_bins=6, per_bin=200)}
    res["recipe"] = recipe(t, flux)
    res["ew_check"] = sspp_check()
    return res


def _redshifts(force: bool) -> dict:
    res = {}
    res["blind"], d, bad = blind_scores()
    res["third_opinion"], _ = third_opinion(d)
    res["blind"]["galaxies_named_quasar"] = hollow_quasars(d)
    res["blind"]["off_the_list"] = off_the_list(bad)
    cols = ["plate", "mjd", "fiber", "ra", "dec", "class", "z", "class_2", "z_2", "confidence", "class_sdss",
            "subClass", "z_sdss", "rChi2Diff", "sn_median", "z_checked", "checked_by", "who_is_wrong", "comment"]
    bad[cols].round(5).to_csv(TABLES / "disagreements.csv", index=False)
    res["blind_quasars"] = quasar_scores()
    res["quasar_lines"] = quasar_lines()
    res["milky_way_gas"] = milky_way_gas()
    return res


def _galaxies(force: bool) -> dict:
    res = {}
    res["gas"], _ = plate_gas()
    res["bpt"], k, _, _ = bpt_results(bpt.load())
    res["break"] = break_results(k, St.line_table(), force)
    return res


SECTIONS = {"stars": _stars, "redshifts": _redshifts, "galaxies": _galaxies}


def run(force: bool = False, only=()) -> dict:
    """Compute every section (or those named) and write results.json; cached steps are reused."""
    TABLES.mkdir(exist_ok=True)
    res = json.loads(C.RESULTS_PATH.read_text()) if only and C.RESULTS_PATH.exists() else {}
    for name in only or SECTIONS:
        res.update(SECTIONS[name](force))
        print(f"  {name} done", flush=True)
    C.RESULTS_PATH.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    return res


def summary() -> str:
    """The main numbers of results.json beside published ones."""
    r = json.loads(C.RESULTS_PATH.read_text())
    pct = lambda v: f"{100 * v:.1f}%"                                                            # noqa: E731
    pm = lambda q: f"{q['median']:+.0f} +- {q['err']:.0f} km/s"                                  # noqa: E731
    scales = [r["balmer"]["lines"]["Hbeta"]["teff"]] + [m["teff"] for m in r["balmer"]["methods"].values()]
    b, q, third, o, gas = r["blind"]["blind"], r["quasar_lines"], r["third_opinion"]["all"], r["o_stars"], r["gas"]
    raw, k06 = r["bpt"]["raw_errors"], r["bpt"]["kewley06_scheme"]
    rows = [
        ("STARS", "", ""),
        ("H-beta is strongest at", f"{min(scales):,.0f}-{max(scales):,.0f} K, by temperature scale",
         "about 9,000 K (models: Gonzalez Delgado & Leitherer 1999)"),
        ("O stars, our type against published ones", f"{o['mean_abs_diff']:.2f} subclasses apart ({o['n_published']} stars)", "the grid has steps of 0.5"),
        ("H-delta width against SEGUE's, same stars", f"{r['ew_check']['median_diff']:+.3f} +- {r['ew_check']['half_width']:.3f} A", "0"),
        ("REDSHIFTS, read blind", "", ""),
        ("seven plates: same redshift as SDSS", f"{b['right']:,} of {b['good']:,} ({100 * b['right_fraction']:.2f}%)", "SDSS's own reading as the reference"),
        ("quasars checked for DR16Q: ours / SDSS's right", f"{third['ours_right']} / {third['sdss_right']} of {third['n']}", "Lyke et al. (2020) as the reference"),
        (f"{r['blind_quasars']['n']:,} BOSS quasars: same redshift", pct(r["blind_quasars"]["right_fraction"]), "SDSS's own reading as the reference"),
        ("QUASAR LINES", "", ""),
        ("C IV against Mg II at log L(1700 A) = 45", f"{q['civ_trend']['at_45']:.0f} +- {q['civ_trend']['at_45_err']:.0f} km/s", "-242 +- 31 (Shen et al. 2016)"),
        ("... change per factor 10 in luminosity", f"{q['civ_trend']['slope']:.0f} +- {q['civ_trend']['slope_err']:.0f} km/s", "-438 +- 71 (Shen et al. 2016)"),
        ("Mg II against [O III]", pm(q["shifts"]["Mg II - [O III]"]), ""),
        ("GAS IN GALAXIES", "", ""),
        ("[N II]/H-alpha, ours minus MPA-JHU's", f"{gas['nii_halpha']['median']:+.3f} dex", "0"),
        ("four lines above 3 sigma", pct(raw["lines_fraction"]), "45.4% (Kauffmann et al. 2003)"),
        ("... of these above Kauffmann's curve", pct(raw["agn_side"]), "about 40% (Kauffmann et al. 2003)"),
        ("Kewley (2006) scheme: star-forming / composite", f"{pct(k06['star-forming'])} / {pct(k06['composite'])}", "75% / 7% (Kewley et al. 2006)"),
        ("... Seyfert / LINER / ambiguous", f"{pct(k06['Seyfert'])} / {pct(k06['LINER'])} / {pct(k06['ambiguous'])}", "3% / 7% / 8% (Kewley et al. 2006)"),
        ("above 1e11 suns, AGN among galaxies with four lines", pct(r["bpt"]["mass"]["agn_of_lines_above_11"]), "over 80% (Kauffmann et al. 2003)"),
        ("4000 A break against colour, rank correlation", f"{r['break']['rho_colour']:.2f}", ""),
    ]
    out = [f"{'':<56}{'here':<40}published or reference"]
    out += [f"\n{a}" if not x else f"  {a:<54}{x:<40}{y}" for a, x, y in rows]
    return "\n".join(out)


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore")
    run("--force" in sys.argv, [a for a in sys.argv[1:] if a in SECTIONS])
