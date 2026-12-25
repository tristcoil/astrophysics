"""Load the cached catalogues into tidy pandas tables.

* ``load_gbm()``      Fermi GBM bursts (one row per burst, cut at CUTOFF_MJD)
* ``load_batse()``    BATSE's final catalogue: positions, fluences, peak fluxes,
                      Cmax/Cmin and durations joined on trigger number
* ``load_batse_exposure()``  the 4B sky exposure vs declination, with the
                      moments the BATSE team printed under the table
* ``load_swift()``    Swift bursts with BAT durations and GCN redshifts
* ``load_greiner()``  Greiner's localized bursts with flagged redshifts
* ``redshift_table()``  Swift and Greiner merged, one redshift per burst
* ``match_gbm_redshifts()``  GBM bursts that have a redshift
"""

from __future__ import annotations

import gzip
import html
import io
import re
import warnings
from functools import lru_cache

import numpy as np
import pandas as pd

from config import (
    CUTOFF_MJD,
    GBM_4TH_CATALOG_END_MJD,
    GBM_SYS_ERROR_DEG,
    GREINER_PATH,
    MATCH_DAY_MAX_ERROR_DEG,
    MATCH_MAX_DT_S,
    MATCH_MAX_SIGMA,
    RAW_DIR,
    T90_CLASSIC_CUT_S,
)

GBM_VOT_PATH = RAW_DIR / "fermigbrst.vot.gz"
SWIFT_VOT_PATH = RAW_DIR / "swiftgrbba.vot.gz"
GBM_TRIGGER_VOT_PATH = RAW_DIR / "fermigtrig_grb.vot.gz"
BATSE4B_VOT_PATH = RAW_DIR / "batse4b.vot.gz"
LN10 = np.log(10.0)
#: BATSE's 4B catalogue ends with trigger 5586 (1996 August 29).
BATSE_4B_LAST_TRIGGER = 5586


def _read_votable_gz(path) -> pd.DataFrame:
    from astropy.io.votable import parse

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # unit-string chatter from the parser
        with gzip.open(path, "rb") as fh:
            vot = parse(io.BytesIO(fh.read()))
        t = vot.get_first_table().to_table(use_names_over_ids=True)
    df = t.to_pandas()
    for c in df.columns:  # bytes -> str in object columns
        if df[c].dtype == object:
            df[c] = df[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)
    return df


def angular_sep_deg(ra1, dec1, ra2, dec2):
    """Great-circle separation (degrees) by the haversine formula."""
    r1, d1, r2, d2 = (np.radians(np.asarray(x, dtype=float)) for x in (ra1, dec1, ra2, dec2))
    h = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1))))


# ---------------------------------------------------------------------------
# Fermi GBM
# ---------------------------------------------------------------------------


@lru_cache(maxsize=1)
def load_gbm() -> pd.DataFrame:
    df = _read_votable_gz(GBM_VOT_PATH)
    n_all = len(df)
    df = df[df["trigger_time"] < CUTOFF_MJD].sort_values("trigger_time").reset_index(drop=True)
    for c in df.columns:
        if c not in ("name", "trigger_name", "flnc_best_fitting_model") and df[c].dtype == object:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    df["flnc_best_fitting_model"] = df["flnc_best_fitting_model"].fillna("").astype(str).str.strip()
    t90 = df["t90"].astype(float)
    ok = np.isfinite(t90) & (t90 > 0)
    df["log_t90"] = np.log10(t90.where(ok))
    # 1-sigma error on log10(T90), from the catalogue's T90 error.
    df["log_t90_err"] = df["t90_error"].astype(float) / (t90.where(ok) * LN10)
    df["short_2s"] = t90 <= T90_CLASSIC_CUT_S
    df["in_4th_catalog"] = df["trigger_time"] < GBM_4TH_CATALOG_END_MJD
    # From the trigger catalogue: who supplied the position, the timescale
    # that triggered, and where Fermi was.
    trig = _read_votable_gz(GBM_TRIGGER_VOT_PATH)
    trig = trig[["trigger_name", "localization_source", "trigger_timescale", "geo_lat", "geo_long",
                 "reliability"]].copy()
    trig["localization_source"] = trig["localization_source"].fillna("").astype(str).str.strip()
    # Seven triggers from June-August 2009 carry Fermi's position as exactly
    # (0, 0): a placeholder for 'not recorded', not a real position.
    placeholder = (trig["geo_lat"] == 0) & (trig["geo_long"] == 0)
    trig.loc[placeholder, ["geo_lat", "geo_long"]] = np.nan
    df = df.merge(trig, on="trigger_name", how="left")
    df["gbm_position"] = df["localization_source"].str.upper().str.contains("GBM")
    df.attrs["n_downloaded"] = n_all
    df.attrs["n_geo_placeholder"] = int(df["trigger_name"].isin(trig.loc[placeholder, "trigger_name"]).sum())
    return df


# ---------------------------------------------------------------------------
# BATSE
# ---------------------------------------------------------------------------


def _parse_batse_flux(path) -> pd.DataFrame:
    """Five lines per burst: fluences in 4 channels, then peak flux on 64/256/1024 ms."""
    lines = [ln for ln in path.read_text().splitlines() if ln.strip()]
    if len(lines) % 5:
        raise ValueError(f"{path.name}: {len(lines)} lines is not a multiple of 5")
    rows = []
    for i in range(0, len(lines), 5):
        a = lines[i].split()
        b, p64, p256, p1024 = (lines[i + k].split() for k in range(1, 5))
        if len(a) != 5 or len(b) != 4 or not (len(p64) == len(p256) == len(p1024) == 3):
            raise ValueError(f"{path.name}: malformed record at line {i + 1}")
        rows.append(dict(
            trigger=int(a[0]),
            fluence_1=float(a[1]), fluence_1_err=float(a[2]),
            fluence_2=float(a[3]), fluence_2_err=float(a[4]),
            fluence_3=float(b[0]), fluence_3_err=float(b[1]),
            fluence_4=float(b[2]), fluence_4_err=float(b[3]),
            pflux_64=float(p64[0]), pflux_64_err=float(p64[1]),
            pflux_256=float(p256[0]), pflux_256_err=float(p256[1]),
            pflux_1024=float(p1024[0]), pflux_1024_err=float(p1024[1]),
        ))
    return pd.DataFrame(rows)


@lru_cache(maxsize=1)
def load_batse() -> pd.DataFrame:
    basic_rows = []
    for ln in (RAW_DIR / "batse_basic_table.txt").read_text().splitlines():
        f = ln.split()
        if not f:
            continue
        if len(f) != 13:
            raise ValueError(f"BATSE basic table: unexpected line {ln!r}")
        basic_rows.append(dict(
            trigger=int(f[0]), name=f"{f[1]} {f[2]}", tjd=int(f[3]), sod=float(f[4]),
            ra=float(f[5]), dec=float(f[6]), lii=float(f[7]), bii=float(f[8]),
            error_radius=float(f[9]), geocenter_angle=float(f[10]),
            overwrite=f[11] == "Y", overwritten=f[12] == "Y",
        ))
    basic = pd.DataFrame(basic_rows)
    # Truncated Julian Date = JD - 2440000.5 = MJD - 40000.
    basic["mjd"] = basic["tjd"] + 40000.0 + basic["sod"] / 86400.0

    flux = pd.concat([_parse_batse_flux(RAW_DIR / "batse_flux_table_4b.txt"),
                      _parse_batse_flux(RAW_DIR / "batse_flux_table.txt")], ignore_index=True)
    if flux["trigger"].duplicated().any():
        raise ValueError("BATSE flux tables overlap")

    cm = pd.read_csv(RAW_DIR / "batse_cmaxcmin_table.txt", sep=r"\s+", header=None,
                     names=["trigger", "cmax_cmin_64", "cmin_64", "cmax_cmin_256", "cmin_256",
                            "cmax_cmin_1024", "cmin_1024"])
    cm = cm.replace(-999.0, np.nan)
    dur = pd.read_csv(RAW_DIR / "batse_duration_table.txt", sep=r"\s+", header=None,
                      names=["trigger", "t50", "t50_error", "t50_start", "t90", "t90_error",
                             "t90_start"])

    df = basic.merge(flux, on="trigger", how="left").merge(cm, on="trigger", how="left")
    df = df.merge(dur, on="trigger", how="left")
    t90 = df["t90"]
    ok = np.isfinite(t90) & (t90 > 0)
    df["log_t90"] = np.log10(t90.where(ok))
    df["log_t90_err"] = df["t90_error"] / (t90.where(ok) * LN10)
    df["short_2s"] = t90 <= T90_CLASSIC_CUT_S
    df["in_4b"] = df["trigger"] <= BATSE_4B_LAST_TRIGGER
    # Kouveliotou et al. (1993) hardness: fluence 100-300 keV over 50-100 keV.
    hr_ok = (df["fluence_2"] > 0) & (df["fluence_3"] > 0)
    df["hr32"] = (df["fluence_3"] / df["fluence_2"]).where(hr_ok)
    df["hr32_err"] = df["hr32"] * np.sqrt((df["fluence_3_err"] / df["fluence_3"]) ** 2
                                          + (df["fluence_2_err"] / df["fluence_2"]) ** 2)
    return df


#: In the 4B catalogue (and its isotropy table) but not in the final one: two
#: very short events on 1993 July 25 without fluences.
BATSE_4B_DROPPED = (2463, 2464)


def batse_4b_isotropy_sample() -> pd.DataFrame:
    """The 1637 bursts behind the 4B isotropy table (Paciesas et al. 1999, Table 8).

    The final MSFC table carries the 4B catalogue's revised positions for
    1635 of them; triggers 2463 and 2464 were dropped from it later and come
    from HEASARC's copy of the 4B catalogue. With both, Table 8 is reproduced
    to every printed digit.
    """
    b = load_batse()
    fin = b.loc[b["in_4b"], ["trigger", "name", "ra", "dec", "mjd"]]
    h = _read_votable_gz(BATSE4B_VOT_PATH)
    add = h[h["trigger_num"].isin(BATSE_4B_DROPPED)]
    add = pd.DataFrame({"trigger": add["trigger_num"].astype(int), "name": add["name"].astype(str),
                        "ra": add["ra"].astype(float), "dec": add["dec"].astype(float),
                        "mjd": add["time"].astype(float)})
    out = pd.concat([fin, add], ignore_index=True).sort_values("trigger").reset_index(drop=True)
    if len(out) != 1637:
        raise ValueError(f"4B isotropy sample has {len(out)} bursts, expected 1637")
    return out


@lru_cache(maxsize=1)
def load_batse_exposure() -> dict:
    """The BATSE 4B exposure table: exposure fraction vs declination.

    Returns the 4B and 3B columns plus the statistics the BATSE team listed
    under the table (average exposure and the exposure's own moments), which
    serve as a check of our moment code.
    """
    text = (RAW_DIR / "batse_4br_grossc.exposure").read_text()
    rows = []
    for ln in text.splitlines():
        if ln.lstrip().startswith("#") or not ln.strip():
            continue
        f = ln.split()
        if len(f) == 7:
            rows.append([float(x) for x in f])
    arr = np.array(rows)
    labels = ["1B", "2B-1B", "3B-2B", "4B-3B", "3B", "4B"]
    out = {"dec": arr[:, 0], **{lab: arr[:, i + 1] for i, lab in enumerate(labels)}}
    # The footer: one statistic per label, six columns, sometimes with the
    # label split over two lines ("Average Exposure / factor", "... - / 1/3").
    keys = {
        "Average Exposure": "mean_exposure", "No. of bursts": "n_bursts",
        "< cos(theta) >": "cos_theta", "< sin^2(b) > -": "sin2b_minus_third",
        "< sin(dec) >": "sin_dec", "< sin^2(dec) > -": "sin2dec_minus_third",
    }
    num = re.compile(r"-?\d*\.\d+|-?\d+")
    lines = [ln.lstrip("#").strip() for ln in text.splitlines()]
    stats = {}
    for i, s in enumerate(lines):
        for label, key in keys.items():
            if not s.startswith(label):
                continue
            vals = num.findall(s[len(label):])
            if len(vals) < 6:
                nxt = lines[i + 1].replace("1/3", "").replace("factor", "")
                vals = num.findall(nxt)
            if len(vals) != 6:
                raise ValueError(f"BATSE exposure footer: cannot read {label!r}")
            stats[key] = dict(zip(labels, (float(v) for v in vals)))
    if len(stats) != len(keys):
        raise ValueError(f"BATSE exposure footer: found {sorted(stats)}")
    out["published_stats"] = stats
    return out


# ---------------------------------------------------------------------------
# Redshifts: Swift table and Greiner's table
# ---------------------------------------------------------------------------

_Z_NUM = re.compile(r"^\s*([<>~]?)\s*([0-9]*\.?[0-9]+)")
#: Comment words that make a Swift-table redshift tentative. ('NOT' in these
#: comments is the Nordic Optical Telescope, not a negation.)
_Z_UNSURE = re.compile(r"\b(tentative|possible|possibly|probable|probably|likely|candidate|estimated?"
                       r"|inferred|putative|uncertain)\b", re.I)
_Z_LIMIT = re.compile(r"\b(upper|lower) limit\b", re.I)
#: An X-ray (XRT) absorption redshift is not an optical spectrum.
_Z_XRAY = re.compile(r"\bXRT\b")


def parse_swift_redshift(text, comment) -> tuple[float, str]:
    """Swift-table redshift string -> (value, quality).

    quality: 'spec' (a measured line redshift), 'phot' (photometric),
    'limit' (< or >, or a comment saying upper/lower limit), 'approx' (~ or ?,
    a comment calling it tentative, possible, probable, likely, a candidate,
    an estimate, inferred or putative, or an XRT redshift), '' (none).
    """
    if text is None or (isinstance(text, float) and np.isnan(text)):
        return np.nan, ""
    s = str(text).strip()
    if not s or s in ("--", "None"):
        return np.nan, ""
    m = _Z_NUM.match(s)
    if not m:
        return np.nan, ""
    z = float(m.group(2))
    c = f"{s} {comment or ''}".lower()
    full = f"{s} {comment or ''}"
    if (m.group(1) in "<>" and m.group(1)) or _Z_LIMIT.search(full):
        return z, "limit"
    if "phot" in c:
        return z, "phot"
    if m.group(1) == "~" or "?" in s or _Z_UNSURE.search(full) or _Z_XRAY.search(full):
        return z, "approx"
    return z, "spec"


@lru_cache(maxsize=1)
def load_swift() -> pd.DataFrame:
    df = _read_votable_gz(SWIFT_VOT_PATH)
    df = df[df["time"] < CUTOFF_MJD].copy()
    df["name"] = df["name"].astype(str).str.strip()
    for c in ("bat_t90", "bat_fluence", "ra", "dec", "xrt_ra", "xrt_dec", "uvot_ra", "uvot_dec"):
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    zq = [parse_swift_redshift(z, c) for z, c in zip(df["redshift"], df["redshift_comment"])]
    df["z_swift"] = [v for v, _ in zq]
    df["z_swift_quality"] = [q for _, q in zq]
    # Best position: UVOT, else XRT, else BAT.
    for out, cols in (("ra_best", ("uvot_ra", "xrt_ra", "ra")), ("dec_best", ("uvot_dec", "xrt_dec", "dec"))):
        v = df[cols[0]].copy()
        for c in cols[1:]:
            v = v.fillna(df[c])
        df[out] = v
    return df.sort_values("time").reset_index(drop=True)


def _sexagesimal(pos: str) -> tuple[float, float]:
    """Greiner's '17h48m25s +11° 39'' -> (ra, dec) in degrees."""
    m = re.search(r"(\d+)h\s*(\d+)m\s*([\d.]+)s\s*([+-−])\s*(\d+)°\s*([\d.]+)?", pos)
    if not m:
        return np.nan, np.nan
    ra = 15 * (int(m.group(1)) + int(m.group(2)) / 60 + float(m.group(3)) / 3600)
    sign = -1 if m.group(4) in "-−" else 1
    dec = sign * (int(m.group(5)) + float(m.group(6) or 0) / 60)
    return ra, dec


_GZ = re.compile(r"^([<>]?)([0-9]*\.?[0-9]+)(h|ph|phh|ul|\?)?$")


def parse_greiner_redshift(s: str) -> tuple[float, str]:
    """Greiner's z column -> (value, quality).

    quality: 'spec' (afterglow lines), 'host' (spectroscopic host redshift),
    'phot' (photometric, of afterglow or host), 'limit', 'approx', '' (none).
    """
    s = (s or "").strip().replace("\n", "")
    if not s or s.startswith("<!--") or s == "-->":
        return np.nan, ""
    m = _GZ.match(s)
    if not m:
        return np.nan, "unparsed"
    z = float(m.group(2))
    flag = m.group(3) or ""
    if m.group(1) or flag == "ul":
        return z, "limit"
    return z, {"": "spec", "h": "host", "ph": "phot", "phh": "phot", "?": "approx"}[flag]


def split_greiner_name(raw: str):
    """'090510S' -> ('090510', '', 'S'); '050509B' -> ('050509', 'B', ''); None if not a name.

    Greiner appends S (short) and X (X-ray flash) to the name. The letter is
    matched non-greedily so that in '090510S' the S is the mark, not the
    burst's letter (no day has had 19 bursts with names).
    """
    m = re.fullmatch(r"(\d{6})([A-Z]??)([SX]*)", (raw or "").replace("\n", "").strip())
    return None if m is None else m.groups()


@lru_cache(maxsize=1)
def load_greiner() -> pd.DataFrame:
    text = GREINER_PATH.read_text(encoding="latin-1")
    body = text.split("<TR VALIGN=\"TOP\">")
    rows = []
    for chunk in body[1:]:
        cells = re.findall(r"<TD[^>]*>(.*?)(?=<TD|<TR|</TABLE|\Z)", chunk, flags=re.S)
        cells = [html.unescape(re.sub(r"<[^>]+>", "", c)).strip() for c in cells]
        if len(cells) < 10:
            continue
        parts = split_greiner_name(cells[0])
        if parts is None:
            continue  # header row or commented-out entry
        yymmdd, letter, marks = parts
        yy = int(yymmdd[:2])
        year = 1900 + yy if yy >= 90 else 2000 + yy
        z, q = parse_greiner_redshift(cells[9])
        ra, dec = _sexagesimal(cells[1])
        try:
            err = float(cells[2])
        except ValueError:
            err = np.nan
        rows.append(dict(
            name=f"GRB {yymmdd}{letter}", date=f"{year}-{yymmdd[2:4]}-{yymmdd[4:6]}",
            short_flag="S" in marks, xrf_flag="X" in marks, instrument=cells[3],
            ra=ra, dec=dec, err_arcmin=err, z_greiner=z, z_greiner_quality=q,
            z_greiner_raw=cells[9].replace("\n", " ").strip(),
        ))
    df = pd.DataFrame(rows)
    df["mjd_day"] = pd.to_datetime(df["date"]).map(lambda d: d.to_julian_date() - 2400000.5)
    df = df[df["mjd_day"] < CUTOFF_MJD].reset_index(drop=True)
    return df


#: Redshift qualities we accept as a measurement for statistics.
SPECTROSCOPIC = ("spec", "host")


#: Rows of the two compilations from the same UT day are one burst if their
#: positions agree this well.
SAME_BURST_MAX_SEP_DEG = 1.0

_SWIFT_COLS = ["time", "trigger_obs", "bat_t90", "bat_fluence", "ra_best", "dec_best",
               "z_swift", "z_swift_quality", "redshift_comment"]
_GREINER_COLS = ["date", "mjd_day", "short_flag", "instrument", "ra", "dec",
                 "z_greiner", "z_greiner_quality", "z_greiner_raw"]


def _join_same_day(df: pd.DataFrame) -> pd.DataFrame:
    """Join Swift-only and Greiner-only rows that are one burst under two names.

    Greiner leaves out the letter of a burst that had its day to itself
    ('GRB 050525' where Swift's table has 'GRB 050525A'), so a join on names
    keeps such bursts twice. Rows of the same UT day whose positions agree
    within SAME_BURST_MAX_SEP_DEG are joined, closest pairs first, under the
    Swift name.
    """
    day = df["name"].str.extract(r"(\d{6})", expand=False)
    left = df.index[df["_merge"] == "left_only"]     # Swift only
    right = df.index[df["_merge"] == "right_only"]   # Greiner only
    pairs = []
    for d in sorted(set(day[left]) & set(day[right])):
        li = [i for i in left if day[i] == d]
        ri = [i for i in right if day[i] == d]
        sep = angular_sep_deg(df.loc[li, "ra_best"].to_numpy(float)[:, None],
                              df.loc[li, "dec_best"].to_numpy(float)[:, None],
                              df.loc[ri, "ra"].to_numpy(float)[None, :],
                              df.loc[ri, "dec"].to_numpy(float)[None, :])
        sep = np.where(np.isfinite(sep), sep, np.inf)
        while np.isfinite(sep).any() and sep.min() <= SAME_BURST_MAX_SEP_DEG:
            a, b = np.unravel_index(np.argmin(sep), sep.shape)
            pairs.append((li[a], ri[b]))
            sep[a, :] = np.inf
            sep[:, b] = np.inf
    if pairs:
        keep, drop = [a for a, _ in pairs], [b for _, b in pairs]
        for c in _GREINER_COLS:
            df[c] = df[c].astype(object)
            df.loc[keep, c] = df.loc[drop, c].to_numpy()
        df.loc[keep, "_merge"] = "both"
        df = df.drop(index=drop)
    df.attrs["n_joined_same_day"] = len(pairs)
    return df.reset_index(drop=True)


@lru_cache(maxsize=1)
def redshift_table() -> pd.DataFrame:
    """One row per burst in either compilation, with the adopted redshift.

    The adopted redshift is Greiner's when it is spectroscopic (afterglow or
    host): his list is curated and refined after the first GCN reports. Swift's
    is used only where Greiner has no redshift at all; where Greiner lists a
    photometric, uncertain or limit value, that verdict stands. Both values
    are kept for comparison.
    """
    sw = load_swift()
    gr = load_greiner()
    df = sw[["name", *_SWIFT_COLS]].merge(gr[["name", *_GREINER_COLS]], on="name", how="outer",
                                          indicator=True)
    df["_merge"] = df["_merge"].astype(str)
    df = _join_same_day(df)
    for c in ("z_greiner", "z_swift", "ra", "dec", "ra_best", "dec_best", "mjd_day", "time",
              "bat_t90", "bat_fluence"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    for c in ("z_greiner_quality", "z_swift_quality"):
        df[c] = df[c].fillna("").astype(str)
    has_g = df["z_greiner_quality"].isin(SPECTROSCOPIC)
    greiner_says_no = df["z_greiner_quality"] != ""
    has_s = df["z_swift_quality"].isin(SPECTROSCOPIC) & ~greiner_says_no
    df["z"] = np.where(has_g, df["z_greiner"], np.where(has_s, df["z_swift"], np.nan))
    df["z_source"] = np.where(has_g, "Greiner", np.where(has_s, "Swift", ""))
    df["z_quality"] = np.where(has_g, df["z_greiner_quality"],
                               np.where(has_s, df["z_swift_quality"], ""))
    df["ra"] = df["ra_best"].fillna(df["ra"])
    df["dec"] = df["dec_best"].fillna(df["dec"])
    df["short_flag"] = df["short_flag"].astype("boolean").fillna(False).astype(bool)
    df["swift_triggered"] = df["time"].notna() & (df["trigger_obs"].astype(str) == "Swift")
    return df


# ---------------------------------------------------------------------------
# Matching GBM triggers to bursts with redshifts
# ---------------------------------------------------------------------------


def _name_mjd(name: str) -> float:
    """UT date in a burst name ('GRB 090423', 'GRB 221009A') as an MJD (start of day)."""
    m = re.search(r"(\d{2})(\d{2})(\d{2})", name)
    if not m:
        return np.nan
    yy, mm, dd = (int(g) for g in m.groups())
    year = 1900 + yy if yy >= 90 else 2000 + yy
    return pd.Timestamp(year=year, month=mm, day=dd).to_julian_date() - 2400000.5


def match_gbm_redshifts(shift_days: int = 0, *, day_max_error_deg: float = MATCH_DAY_MAX_ERROR_DEG,
                        max_sigma: float = MATCH_MAX_SIGMA, named: bool = True) -> pd.DataFrame:
    """Attach a redshift to each GBM trigger that has one.

    One of two rules per burst with a redshift:

    * 'time': the Swift table gives the burst's time; a GBM trigger must lie
      within MATCH_MAX_DT_S of it;
    * 'day': no time is known (bursts found by other missions); a GBM
      trigger on the UT day in the burst's name, localized by GBM to
      `day_max_error_deg` or better.

    Either way the positions must agree within `max_sigma`, with GBM's
    systematic error added in quadrature to its statistical one. Ties go to
    the nearest trigger in time ('time') or in sigma ('day'); a trigger
    claimed by two bursts keeps the nearer.

    `named` adds the bursts of config.NAMED_BURSTS that the rules miss
    (rule 'named'), with the literature redshift where the compilations have
    none: GRB 221009A (Swift's BAT triggered 53 minutes after GBM), GRB
    170817A (GBM error circle 11 degrees) and the two long mergers.

    `shift_days` moves every burst's time and day by that many days. Matches
    that survive a shift are chance coincidences, so shifted runs measure the
    false-match rate (named bursts are then left out).
    """
    from config import NAMED_BURSTS

    gbm = load_gbm()
    zt = redshift_table()
    zt = zt[np.isfinite(zt["z"])].copy()
    g_t = gbm["trigger_time"].to_numpy()
    g_day = np.floor(g_t)
    g_ra, g_dec = gbm["ra"].to_numpy(float), gbm["dec"].to_numpy(float)
    g_err = np.nan_to_num(gbm["error_radius"].to_numpy(float), nan=99.0)
    g_sig = np.sqrt(g_err ** 2 + GBM_SYS_ERROR_DEG ** 2)
    out = []
    for _, r in zt.iterrows():
        if not np.isfinite(r["ra"]):
            continue
        if np.isfinite(r["time"]):
            t_ref = r["time"] + shift_days
            cand = np.flatnonzero(np.abs(g_t - t_ref) * 86400.0 <= MATCH_MAX_DT_S)
            rule = "time"
        else:
            t_ref = np.nan
            day0 = _name_mjd(r["name"]) + shift_days
            cand = np.flatnonzero((g_day == day0) & (g_err <= day_max_error_deg))
            rule = "day"
        if not len(cand):
            continue
        sep = angular_sep_deg(g_ra[cand], g_dec[cand], r["ra"], r["dec"])
        nsig = sep / g_sig[cand]
        good = nsig <= max_sigma
        if not good.any():
            continue
        cand, sep, nsig = cand[good], sep[good], nsig[good]
        k = np.argmin(np.abs(g_t[cand] - t_ref)) if rule == "time" else np.argmin(nsig)
        i = cand[k]
        out.append(dict(gbm_index=int(i), gbm_name=gbm.at[i, "name"], grb=r["name"], z=r["z"],
                        z_source=r["z_source"], z_quality=r["z_quality"], rule=rule,
                        sep_deg=float(sep[k]), n_sigma=float(nsig[k]),
                        dt_s=float((g_t[i] - t_ref) * 86400.0) if np.isfinite(t_ref) else np.nan,
                        short_flag=bool(r["short_flag"]), bat_t90=r["bat_t90"]))
    cols = ["gbm_index", "gbm_name", "grb", "z", "z_source", "z_quality", "rule", "sep_deg",
            "n_sigma", "dt_s", "short_flag", "bat_t90"]
    m = pd.DataFrame(out, columns=cols)
    m = m.sort_values("n_sigma").drop_duplicates("gbm_index")
    if named and shift_days == 0:
        extra = []
        for nb in NAMED_BURSTS:
            if nb.gbm is None or nb.name in set(m["grb"]) or nb.gbm not in set(gbm["name"]):
                continue
            i = int(np.flatnonzero(gbm["name"].to_numpy() == nb.gbm)[0])
            row = zt[zt["name"] == nb.name]
            z, src, q = ((float(row["z"].iloc[0]), row["z_source"].iloc[0], row["z_quality"].iloc[0])
                         if len(row) else (nb.z, "literature", "spec"))
            extra.append(dict(gbm_index=i, gbm_name=nb.gbm, grb=nb.name, z=z, z_source=src,
                              z_quality=q, rule="named", sep_deg=np.nan, n_sigma=np.nan, dt_s=np.nan,
                              short_flag=bool(row["short_flag"].iloc[0]) if len(row) else False,
                              bat_t90=float(row["bat_t90"].iloc[0]) if len(row) else np.nan))
        if extra:
            m = pd.concat([m, pd.DataFrame(extra, columns=cols)], ignore_index=True)
            m = m.drop_duplicates("gbm_index", keep="first")
    return m.sort_values("gbm_index").reset_index(drop=True)


def false_match_rate(shifts=tuple(range(-10, -1)) + tuple(range(2, 11)), **kw) -> dict:
    """Matches found with every burst moved by +-2..10 days: chance coincidences."""
    counts = {s: match_gbm_redshifts(s, named=False, **kw)["rule"].value_counts().to_dict()
              for s in shifts}
    per_rule = {rule: float(np.mean([c.get(rule, 0) for c in counts.values()])) for rule in ("time", "day")}
    return {"shifts_days": list(shifts), "mean_false_matches": per_rule,
            "per_shift": {str(s): c for s, c in counts.items()}}
