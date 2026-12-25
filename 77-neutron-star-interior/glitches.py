"""Pulsar glitches: what sudden spin-ups say about the superfluid inside neutron stars.

A pulsar slows down smoothly as it radiates, but now and then it abruptly
spins *up*, by a fractional step dnu/nu between ~1e-11 and ~1e-5: a glitch.
The favoured explanation: in the inner crust, neutrons are superfluid and
rotate by means of quantised vortices pinned to the crystal lattice. While
the crust slows, the pinned superfluid cannot, so it stores angular momentum;
when the vortices unpin, the excess is handed to the crust in minutes.

That picture makes a testable prediction (Link, Epstein & Lattimer 1999): the
reservoir must hold enough moment of inertia to supply the spin-ups we see.
Averaged over many glitches, a pulsar reverses a fraction
G = (nu / |nudot|) * A of its spin-down, with the activity A = sum(dnu/nu) / T;
the reservoir's share of the moment of inertia must be at least G. For Vela
G ~ 1.6%. Whether the crust can hold that much depends on the EOS (via
I_crust / I from our TOV solver) and on *entrainment*: Bragg scattering off
the lattice makes the crust's free neutrons effectively ~5 times heavier, so
they carry less angular momentum, and the crust would need ~5 times more.

Data: the Jodrell Bank Glitch Catalogue (Basu et al. 2022, updated to
November 2026), with spin frequencies and spin-down rates from the ATNF
pulsar catalogue v2.8.1 (shared with project C2).
"""

from __future__ import annotations

import io
import re

import numpy as np
import pandas as pd

import config as cfg

GLITCH_DIR = cfg.RAW_DIR / "glitches"
PSRCAT_DB = cfg.RAW_DIR / "psrcat" / "psrcat_v2.8.1.db"
YEAR_S = 365.25 * 86400.0
MJD_J2000 = 51544.5

# --- loading --------------------------------------------------------------------------------


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def load_jbgc() -> pd.DataFrame:
    """The Jodrell Bank Glitch Catalogue table (one row per glitch)."""
    raw = (GLITCH_DIR / "jbgc_gTable.html").read_text(encoding="utf-8", errors="replace")
    t = pd.read_html(io.StringIO(raw))[0]
    t = t[pd.to_numeric(t[0], errors="coerce").notna()].copy()
    df = pd.DataFrame({
        "name": t[1].astype(str).str.strip(),
        "jname": "J" + t[2].astype(str).str.strip(),
        "n": t[3].map(_num).astype(int),
        "mjd": t[4].map(_num),
        "mjd_err": t[5].map(_num),
        "dnu_nu": t[6].map(_num) * 1e-9,
        "dnu_nu_err": t[7].map(_num) * 1e-9,
        "dnudot_nudot": t[8].map(_num) * 1e-3,
        "refs": t[10].astype(str),
    })
    header = re.search(r"(\d+)\s*glitches.*?(\d+)\s*pulsars", " ".join(
        pd.read_html(io.StringIO(raw))[0].iloc[1].astype(str)))
    df.attrs["header_counts"] = tuple(map(int, header.groups())) if header else None
    m = re.search(r"Last modified:\s*</?[^>]*>?\s*([^<]+?)\s+by", raw)
    df.attrs["last_modified"] = m.group(1).strip() if m else None
    return df.reset_index(drop=True)


def load_atnf_glitches() -> pd.DataFrame:
    raw = (GLITCH_DIR / "atnf_glitchTbl.html").read_text(encoding="utf-8", errors="replace")
    t = pd.read_html(io.StringIO(raw))[0]
    t = t.iloc[1:].copy()
    t.columns = ["psr", "jname", "mjd", "dnu_nu", "dnudot_nudot", "q", "td", "ref"]
    for c in ("mjd", "dnu_nu", "dnudot_nudot"):
        t[c] = t[c].astype(str).str.replace(r"\(.*?\)", "", regex=True).map(_num)
    t["dnu_nu"] *= 1e-9
    return t[t["jname"].astype(str).str.startswith("J")].reset_index(drop=True)


def load_psrcat() -> pd.DataFrame:
    """F0, F1, BNAME and TYPE for every pulsar in the ATNF database file."""
    rows, cur = [], {}
    for line in PSRCAT_DB.read_text(errors="replace").splitlines():
        if line.startswith("@"):
            if cur:
                rows.append(cur)
            cur = {}
            continue
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) >= 2:
            cur.setdefault(parts[0], parts[1])
    if cur:
        rows.append(cur)
    cat = pd.DataFrame(rows)
    f0 = pd.to_numeric(cat.get("F0"), errors="coerce")
    f1 = pd.to_numeric(cat.get("F1"), errors="coerce")
    p0 = pd.to_numeric(cat.get("P0"), errors="coerce")
    p1 = pd.to_numeric(cat.get("P1"), errors="coerce")
    f0 = f0.fillna(1.0 / p0)
    f1 = f1.fillna(-p1 / p0**2)
    return pd.DataFrame({"jname": cat["PSRJ"], "bname": cat.get("PSRB"), "f0": f0, "f1": f1,
                         "type": cat.get("TYPE", pd.Series(index=cat.index, dtype=str))})


def catalogue() -> pd.DataFrame:
    """JBGC glitches joined with ATNF spin parameters."""
    g = load_jbgc()
    cat = load_psrcat()
    df = g.merge(cat, on="jname", how="left")
    df["magnetar"] = df["type"].fillna("").str.contains("AXP") | \
        ~df["name"].str.match(r"^[JB]\d")
    df["dnu_uhz"] = df["dnu_nu"] * df["f0"] * 1e6
    df["year"] = 2000.0 + (df["mjd"] - MJD_J2000) / 365.25
    return df


# --- the size distribution ----------------------------------------------------------------

def size_mixture(x: np.ndarray, kmax: int = 4, seed: int = cfg.SEED) -> dict:
    """Gaussian mixtures in log10(size) with 1..kmax components; BIC picks one."""
    from sklearn.mixture import GaussianMixture
    x = np.asarray(x).reshape(-1, 1)
    fits = {}
    for k in range(1, kmax + 1):
        gm = GaussianMixture(k, n_init=20, random_state=seed).fit(x)
        order = np.argsort(gm.means_.ravel())
        fits[k] = dict(bic=float(gm.bic(x)), means=gm.means_.ravel()[order].tolist(),
                       sigmas=np.sqrt(gm.covariances_.ravel()[order]).tolist(),
                       weights=gm.weights_[order].tolist())
    best = min(fits, key=lambda k: fits[k]["bic"])
    return dict(fits=fits, best=best, n=int(len(x)))


def size_distribution(df: pd.DataFrame | None = None) -> dict:
    df = catalogue() if df is None else df
    ok = df[(df["dnu_nu"] > 0) & ~df["magnetar"]]
    out = dict(frac=size_mixture(np.log10(ok["dnu_nu"])))
    okd = ok[ok["dnu_uhz"] > 0]
    out["abs"] = size_mixture(np.log10(okd["dnu_uhz"]))
    out["n_glitches"] = int(len(ok))
    out["n_pulsars"] = int(ok["jname"].nunique())
    out["n_magnetar_glitches"] = int(df["magnetar"].sum())
    return out


# --- activity: Link, Epstein & Lattimer (1999) ------------------------------------------------

def activity_lel(mjd: np.ndarray, size: np.ndarray) -> dict:
    """LEL's activity: the slope of a least-squares line through the cumulative
    sum of dnu/nu at each glitch epoch, with its formal error."""
    order = np.argsort(mjd)
    t = (np.asarray(mjd)[order] - MJD_J2000) / 365.25
    cum = np.cumsum(np.asarray(size)[order])
    coef, cov = np.polyfit(t, cum, 1, cov=True)
    return dict(a_per_yr=float(coef[0]), a_err=float(np.sqrt(cov[0, 0])), n=int(len(t)),
                t0=float(t[0] + 2000), t1=float(t[-1] + 2000))


def activity_renewal(mjd: np.ndarray, size: np.ndarray) -> dict:
    """Mean spin-up rate between the first and last glitch, leaving out the
    first glitch (the span starts on it), so a regular glitcher is unbiased."""
    order = np.argsort(mjd)
    t = np.asarray(mjd)[order]
    s = np.asarray(size)[order]
    span = (t[-1] - t[0]) / 365.25
    return dict(a_per_yr=float(s[1:].sum() / span), n=int(len(t)), span_yr=float(span))


def vela(df: pd.DataFrame | None = None) -> dict:
    df = catalogue() if df is None else df
    v = df[df["jname"] == cfg.VELA_JNAME].sort_values("mjd")
    f0, f1 = float(v["f0"].iloc[0]), float(v["f1"].iloc[0])
    spin_time_yr = f0 / abs(f1) / YEAR_S
    lel = v[v["mjd"] <= cfg.LEL1999_END_MJD]
    a_lel = activity_lel(lel["mjd"].to_numpy(), lel["dnu_nu"].to_numpy())
    a_all = activity_lel(v["mjd"].to_numpy(), v["dnu_nu"].to_numpy())
    a_ren = activity_renewal(v["mjd"].to_numpy(), v["dnu_nu"].to_numpy())
    out = dict(n=int(len(v)), spin_down_time_kyr=spin_time_yr / 1e3,
               lel_window=a_lel, all=a_all, renewal=a_ren,
               g_lel_window=a_lel["a_per_yr"] * spin_time_yr,
               g_lel_window_err=a_lel["a_err"] * spin_time_yr,
               g_all=a_all["a_per_yr"] * spin_time_yr,
               g_renewal=a_ren["a_per_yr"] * spin_time_yr)
    for thr in (1e-7, 1e-6):
        big = v[v["dnu_nu"] >= thr]
        dt = np.diff(big["mjd"].to_numpy()) / 365.25
        out[f"big_{thr:.0e}"] = dict(n=int(len(big)), mean_interval_yr=float(dt.mean()),
                                     std_interval_yr=float(dt.std(ddof=1)),
                                     last_mjd=float(big["mjd"].iloc[-1]),
                                     last_year=float(big["year"].iloc[-1]))
    out["largest"] = dict(mjd=float(v.loc[v["dnu_nu"].idxmax(), "mjd"]),
                          dnu_nu=float(v["dnu_nu"].max()))
    out["table"] = v[["mjd", "year", "dnu_nu", "dnu_nu_err", "dnudot_nudot"]].to_dict("list")
    return out


#: Longer waits than this span a gap in monitoring (RXTE ended 2011, NICER began 2017).
J0537_MAX_WAIT_D = 400.0


def j0537(df: pd.DataFrame | None = None) -> dict:
    """PSR J0537-6910: the bigger the glitch, the longer the wait for the next."""
    df = catalogue() if df is None else df
    g = df[df["jname"] == cfg.BIG_GLITCHER_JNAME].sort_values("mjd").reset_index(drop=True)
    wait = np.diff(g["mjd"].to_numpy())
    size = g["dnu_uhz"].to_numpy()[:-1]
    year = g["year"].to_numpy()[:-1]
    # RXTE monitored it until late 2011, NICER from 2017: a wait spanning the
    # gap is not a wait between consecutive glitches
    ok = np.isfinite(size) & (size > 0) & (wait < J0537_MAX_WAIT_D)
    out = dict(n=int(len(g)), n_pairs=int(ok.sum()), gap_waits_d=wait[~ok].tolist(),
               size_uhz=size.tolist(), wait_d=wait.tolist(), year=year.tolist(),
               used=ok.tolist())
    for era, sel in (("all", ok), ("rxte", ok & (year < 2012)), ("nicer", ok & (year > 2016))):
        coef, cov = np.polyfit(size[sel], wait[sel], 1, cov=True)
        out[era] = dict(n=int(sel.sum()), slope_d_per_uhz=float(coef[0]),
                        slope_err=float(np.sqrt(cov[0, 0])), intercept_d=float(coef[1]),
                        intercept_err=float(np.sqrt(cov[1, 1])),
                        slope_through_origin=float(np.sum(size[sel] * wait[sel])
                                                   / np.sum(size[sel] ** 2)),
                        r=float(np.corrcoef(size[sel], wait[sel])[0, 1]))
    f0, f1 = float(g["f0"].iloc[0]), float(g["f1"].iloc[0])
    # activity: total spin-up over the two monitored eras only
    spans = []
    for lo, hi in ((0, 2012), (2016, 3000)):
        e = g[(g["year"] > lo) & (g["year"] < hi)]
        if len(e) > 1:
            spans.append((e["dnu_nu"].iloc[1:].sum(), (e["mjd"].iloc[-1] - e["mjd"].iloc[0]) / 365.25))
    a = sum(x for x, _ in spans) / sum(y for _, y in spans)
    out["g"] = a * f0 / abs(f1) / YEAR_S
    return out


def population_activity(df: pd.DataFrame | None = None, min_glitches: int = 2) -> pd.DataFrame:
    """Per pulsar: spin-up rate from glitches vs spin-down rate."""
    df = catalogue() if df is None else df
    rows = []
    for jname, g in df[~df["magnetar"]].groupby("jname"):
        g = g.dropna(subset=["dnu_nu", "mjd"])
        if len(g) < min_glitches or not np.isfinite(g["f1"].iloc[0]):
            continue
        a = activity_renewal(g["mjd"].to_numpy(), g["dnu_nu"].to_numpy())
        f0, f1 = float(g["f0"].iloc[0]), float(g["f1"].iloc[0])
        nudot_g = a["a_per_yr"] * f0 / YEAR_S  # Hz/s
        rows.append(dict(jname=jname, name=g["name"].iloc[0], n=len(g), span_yr=a["span_yr"],
                         f0=f0, f1=f1, nudot_g=nudot_g, ratio=nudot_g / abs(f1)))
    return pd.DataFrame(rows)


def pooled_ratio(pa: pd.DataFrame, lo: float = 1e-14, hi: float = 3.2e-11,
                 n_boot: int = 2000, seed: int = cfg.SEED, exclude: tuple = ()) -> dict:
    """Total glitch spin-up over total spin-down, for |nudot| in [lo, hi]
    (the range where Espinoza et al. 2011 found ~1%), bootstrapped over pulsars."""
    sel = pa[(pa["f1"].abs() >= lo) & (pa["f1"].abs() <= hi) & ~pa["jname"].isin(exclude)]
    num = (sel["nudot_g"] * sel["span_yr"]).to_numpy()
    den = (sel["f1"].abs() * sel["span_yr"]).to_numpy()
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        i = rng.integers(0, len(sel), len(sel))
        boots.append(num[i].sum() / den[i].sum())
    return dict(ratio=float(num.sum() / den.sum()), err=float(np.std(boots)), n=int(len(sel)))


#: What the glitch reservoir must hold (fraction of the star's moment of inertia).
#: LEL 1999: G >= 1.4% for Vela; Andersson+2012 and Chamel 2013: ~1.6% times the
#: effective neutron mass in the crust, <m*/m> ~ 5.1 (Delsate+2016), i.e. ~8%.
ENTRAINMENT_MSTAR = 5.1


def required_crust_fraction(g: float) -> dict:
    """I_res/I_c >= G becomes I_res/I >= G/(1+G); entrainment multiplies it."""
    plain = g / (1.0 + g)
    return dict(no_entrainment=plain, entrainment=ENTRAINMENT_MSTAR * plain)


def max_glitching_mass(m_grid: np.ndarray, crust_curve: np.ndarray, need: float) -> np.ndarray:
    """Per EOS draw: the largest mass whose crust holds at least `need` of I.
    (The crust's share falls with mass, so lighter stars glitch more easily.)"""
    out = np.full(crust_curve.shape[0], np.nan)
    for i, row in enumerate(crust_curve):
        ok = np.isfinite(row)
        if not ok.any():
            continue
        m, f = m_grid[ok], row[ok]
        above = f >= need
        if above.all():
            out[i] = m[-1]
        elif above.any():
            j = np.where(~above)[0][0]  # first mass that fails
            if j == 0:
                out[i] = m[0]
            else:
                out[i] = np.interp(need, [f[j], f[j - 1]], [m[j], m[j - 1]])
        else:
            out[i] = m[0]
    return out


if __name__ == "__main__":
    df = catalogue()
    print("JBGC:", len(df), "glitches in", df["jname"].nunique(), "pulsars; header",
          load_jbgc().attrs)
    sd = size_distribution(df)
    for kind in ("frac", "abs"):
        b = sd[kind]
        f = b["fits"][b["best"]]
        print(kind, "best k =", b["best"], "BIC", {k: round(v["bic"], 1) for k, v in b["fits"].items()})
        print("   peaks 10^", np.round(f["means"], 2), "sigmas", np.round(f["sigmas"], 2),
              "weights", np.round(f["weights"], 2))
    v = vela(df)
    print("Vela:", v["n"], "glitches; spin-down time", round(v["spin_down_time_kyr"], 2), "kyr")
    print("  LEL window:", v["lel_window"], "G =", round(100 * v["g_lel_window"], 3), "%")
    print("  all:", v["all"], "G =", round(100 * v["g_all"], 3), "%; renewal G =",
          round(100 * v["g_renewal"], 3), "%")
    for thr in ("1e-07", "1e-06"):
        print("  big >=", thr, v[f"big_{thr}"])
    j = j0537(df)
    print("J0537:", j["n"], "glitches; gap waits", j["gap_waits_d"], "G =", round(100 * j["g"], 3), "%")
    for era in ("all", "rxte", "nicer"):
        print("  ", era, {k: round(v_, 3) for k, v_ in j[era].items()})
    pa = population_activity(df)
    print("pooled ratio:", pooled_ratio(pa), "without Vela & J0537:",
          pooled_ratio(pa, exclude=(cfg.VELA_JNAME, cfg.BIG_GLITCHER_JNAME)))
