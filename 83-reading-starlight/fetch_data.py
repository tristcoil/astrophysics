"""Download and cache every input of B7. Nothing cached is fetched twice.

Groups (run all with no arguments, or name some):

  mastar    MaStar, SDSS's stellar library: 10,252 combined star spectra (1.0 GB) and the
            stellar-parameter table (8 MB), from the DR17 Science Archive Server (SAS).
  plates    eight whole Legacy plates (spPlate files, 640 spectra each, 0.5 GB) from the
            SAS, and what SDSS's pipeline said about every fibre (SkyServer).
  galaxies  the Main Galaxy Sample's photometry and the MPA-JHU line fluxes, spectral
            indices and stellar masses (SkyServer; ~0.4 GB of CSV, kept gzipped).
  stars     SEGUE Stellar Parameter Pipeline: temperature, gravity, metallicity and line
            strengths of every SDSS star with S/N > 20 (SkyServer; ~70 MB).
  quasars   4,446 BOSS/eBOSS quasar spectra (0.97 GB from the SAS; hard-linked from
            project I3's cache when it is there).
  composite the composite quasar spectrum of Vanden Berk et al. (2001), from the paper's
            source files on arXiv (2 MB).
  isochrones  MIST stellar isochrones with SDSS magnitudes (81 MB, 4 of 15 compositions kept;
            for the 4000 A break of a stellar population of known age).
  types     the published spectral types of the library's hottest stars, from SIMBAD.
  dr16q     the DR16 quasar catalogue around the eight plates, from VizieR: a third opinion on
            the redshifts of the quasars (0.2 MB).

    python fetch_data.py                # everything
    python fetch_data.py plates stars   # just those
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import gzip
import io
import os
import sys
import time
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import config as C  # noqa: E402
import remote as R  # noqa: E402

SKY_DIR = C.RAW_DIR / "skyserver"
MASTAR_DIR = C.RAW_DIR / "mastar"
PLATE_DIR = C.RAW_DIR / "plates"
QUASAR_DIR = C.RAW_DIR / "quasars"


# --- SkyServer ------------------------------------------------------------------------------

def skyserver(sql: str) -> str:
    """One SQL query, answered as CSV text (SkyServer reports SQL errors in the body)."""
    sql = " ".join(sql.split())
    url = f"{C.SKYSERVER}?{urllib.parse.urlencode({'cmd': sql, 'format': 'csv'})}"
    for attempt in range(5):
        try:
            text = R.http_get(url, timeout=600.0, retries=3).decode("utf-8")
        except Exception as err:  # noqa: BLE001 - an HTTP 500 carries the SQL error
            body = getattr(err, "read", lambda: b"")()
            if b"Invalid column" in body or b"Incorrect syntax" in body or b"Invalid object" in body:
                raise RuntimeError(f"SkyServer rejected the query: {body[:300]!r}") from err
            text = ""
        if text.startswith("#Table1"):
            return text
        time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"SkyServer query failed five times: {sql[:200]}")


def sky_table(name: str, sql: str) -> Path:
    """Run a query once and keep its answer as gzipped CSV under data/raw/skyserver/."""
    dest = SKY_DIR / f"{name}.csv.gz"
    if dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    text = skyserver(sql)
    tmp = dest.with_suffix(".part")
    with gzip.open(tmp, "wt", compresslevel=6) as f:
        f.write(text)
    tmp.replace(dest)
    R.record(dest, C.SKYSERVER, query=" ".join(sql.split()))
    print(f"  {name}: {text.count(chr(10)) - 2:,} rows in {time.time() - t0:.0f} s", flush=True)
    time.sleep(0.5)
    return dest


def read_sky(name: str) -> pd.DataFrame:
    """A cached SkyServer table. 64-bit ids stay exact integers."""
    path = SKY_DIR / f"{name}.csv.gz"
    if not path.exists():
        raise FileNotFoundError(f"{path} missing -- run fetch_data.py")
    return pd.read_csv(path, skiprows=1, float_precision="round_trip")


# --- MaStar ---------------------------------------------------------------------------------

def fetch_mastar() -> None:
    R.download(f"{C.MASTAR_BASE}/{C.MASTAR_PARAMS}", MASTAR_DIR / Path(C.MASTAR_PARAMS).name,
               sha1=C.MASTAR_PARAMS_SHA1)
    R.download(f"{C.MASTAR_BASE}/{C.MASTAR_SPECTRA}", MASTAR_DIR / C.MASTAR_SPECTRA,
               sha1=C.MASTAR_SPECTRA_SHA1)


# --- Plates ---------------------------------------------------------------------------------

PLATE_LIST_QUERY = """
SELECT plate, mjd, run2d, plateSN2, nGalaxy, nQSO, nStar, nSky, nUnknown, ra, dec, expTime
FROM PlateX
WHERE programName = 'legacy' AND survey = 'sdss' AND plateQuality = 'good' AND isPrimary = 1
ORDER BY plate, mjd
"""

#: What the pipeline concluded for every fibre. rChi2Diff is how much better the best
#: template was than the next; zWarning = 0 is a confident redshift.
FIBRE_QUERY = """
SELECT specObjID, plate, mjd, fiberID, class, subClass, z, zErr, zWarning, rChi2, rChi2Diff,
       velDisp, velDispErr, sourceType, legacy_target1, legacy_target2, sciencePrimary,
       ra, dec, snMedian, snMedian_r, spectroFlux_g, spectroFlux_r, spectroFlux_i,
       z_noqso, class_noqso, zWarning_noqso, elodieSpType, elodieTEff, elodieLogG, elodieFeH
FROM SpecObjAll
WHERE plate = {plate} AND mjd = {mjd} AND run2d = '26'
ORDER BY fiberID
"""


def plate_draw() -> tuple:
    """Repeat the random draw of config.PLATES from SkyServer's list of plates."""
    d = read_sky("plates").sort_values(["plate", "mjd"]).reset_index(drop=True)
    rng = np.random.default_rng(C.PLATE_SEED)
    k = np.sort(rng.choice(len(d), C.N_PLATES, replace=False))
    return tuple((int(p), int(m)) for p, m in zip(d.plate[k], d.mjd[k]))


def fetch_plates() -> None:
    sky_table("plates", PLATE_LIST_QUERY)
    draw = plate_draw()
    if draw != C.PLATES:
        raise SystemExit(f"the random draw gives {draw}, not config.PLATES: SDSS's list changed")
    for plate, mjd in C.PLATES:
        sky_table(f"fibres-{plate:04d}-{mjd}",
                  FIBRE_QUERY.format(plate=plate, mjd=mjd))
        # MPA-JHU's factor from spectrum to fibre magnitude, to compare absolute line fluxes
        lo = plate * C.SPECOBJ_PLATE_UNIT
        sky_table(f"spectofiber-{plate:04d}",
                  f"SELECT specObjID, spectofiber FROM galSpecLine WHERE specObjID >= {lo} "
                  f"AND specObjID < {lo + C.SPECOBJ_PLATE_UNIT}")
        name = f"spPlate-{plate:04d}-{mjd}.fits"
        if (PLATE_DIR / name).exists():
            continue
        sums = R.http_get(f"{C.PLATE_BASE}/{plate:04d}/2d_26_{plate:04d}.sha1sum").decode()
        sha1 = {ln.split()[1]: ln.split()[0] for ln in sums.splitlines() if ln.strip()}[name]
        R.download(f"{C.PLATE_BASE}/{plate:04d}/{name}", PLATE_DIR / name, sha1=sha1)


# --- Galaxies -------------------------------------------------------------------------------

GALAXY_QUERY = """
SELECT s.specObjID, s.z, s.petroMag_r, s.extinction_r,
       s.dered_u, s.dered_g, s.dered_r, s.dered_i, s.dered_z
FROM SpecPhoto s
WHERE (s.legacy_target1 & {bits}) != 0 AND s.class = 'GALAXY' AND s.sciencePrimary = 1
  AND s.mode = 1 AND s.zWarning = 0 AND s.petroMag_r - s.extinction_r < 17.77
  AND s.ra >= {lo} AND s.ra < {hi}
"""

GALSPEC_COLUMNS = {
    "galSpecLine": ("h_alpha_flux", "h_alpha_flux_err", "h_alpha_eqw", "h_alpha_eqw_err",
                    "h_beta_flux", "h_beta_flux_err", "h_beta_eqw",
                    "oiii_5007_flux", "oiii_5007_flux_err", "oiii_5007_eqw",
                    "nii_6584_flux", "nii_6584_flux_err",
                    "sii_6717_flux", "sii_6717_flux_err", "sii_6731_flux", "sii_6731_flux_err",
                    "oi_6300_flux", "oi_6300_flux_err", "sigma_balmer"),
    "galSpecIndx": ("d4000_n", "d4000_n_err", "d4000_n_sub", "lick_hd_a", "lick_hd_a_sub"),
    "galSpecExtra": ("lgm_tot_p50", "sfr_tot_p50", "specsfr_tot_p50", "bptclass", "oh_p50"),
    "galSpecInfo": ("z", "v_disp", "sn_median", "e_bv_sfd", "release", "reliable"),
}


def fetch_galaxies() -> None:
    for lo, hi in zip(C.RA_EDGES[:-1], C.RA_EDGES[1:]):
        sky_table(f"mgs-ra{lo:03d}", GALAXY_QUERY.format(bits=C.MGS_TARGET_BITS, lo=lo, hi=hi))
    for table, cols in GALSPEC_COLUMNS.items():
        for lo, hi in zip(C.GALSPEC_PLATE_EDGES[:-1], C.GALSPEC_PLATE_EDGES[1:]):
            sky_table(f"{table}-{lo:04d}",
                      f"SELECT specObjID, {', '.join(cols)} FROM {table} "
                      f"WHERE specObjID >= {lo * C.SPECOBJ_PLATE_UNIT} "
                      f"AND specObjID < {hi * C.SPECOBJ_PLATE_UNIT}")


# --- Stars: SEGUE Stellar Parameter Pipeline --------------------------------------------------

#: Line strengths are equivalent widths in Angstrom. "cont" = against the SSPP's fitted
#: global continuum, "side" = against a local continuum drawn between two side bands.
SSPP_QUERY = """
SELECT p.SPECOBJID, p.PLATE, p.MJD, p.FIBERID, p.TEFFADOP, p.TEFFADOPUNC, p.LOGGADOP, p.FEHADOP,
       p.SNR, p.FLAG, p.SPECTYPEHAMMER,
       l.Hdelta24side, l.Hdelta24cont, l.Hdelta24err, l.Hgamma24cont, l.Hbeta24cont,
       l.Halpha24cont, l.KP12cont, l.KP18cont, l.MgI24cont, l.Na24cont, l.Gcont, l.CaI6cont
FROM sppParams p JOIN sppLines l ON l.SPECOBJID = p.SPECOBJID
WHERE p.PLATE >= {lo} AND p.PLATE < {hi} AND p.TEFFADOP > 0 AND p.sciencePrimary = 1
  AND p.SNR > {snr}
"""


def fetch_stars() -> None:
    for lo, hi in zip(C.SSPP_PLATE_EDGES[:-1], C.SSPP_PLATE_EDGES[1:]):
        sky_table(f"sspp-{lo:04d}", SSPP_QUERY.format(lo=lo, hi=hi, snr=C.SSPP_MIN_SNR))


# --- Quasars --------------------------------------------------------------------------------

def quasar_path(plate: int, mjd: int, fiber: int) -> Path:
    return QUASAR_DIR / f"{plate:04d}" / f"spec-{plate:04d}-{mjd}-{fiber:04d}.fits"


def _one_quasar(row) -> str:
    plate, mjd, fiber = int(row.plate), int(row.mjd), int(row.fiber)
    dest = quasar_path(plate, mjd, fiber)
    if dest.exists():
        return "cached"
    dest.parent.mkdir(parents=True, exist_ok=True)
    sibling = C.I3_SPECTRA / f"{plate:04d}" / dest.name
    if sibling.exists():
        try:
            os.link(sibling, dest)
        except OSError:                      # another file system: copy instead
            dest.write_bytes(sibling.read_bytes())
        return "from I3"
    body = R.http_get(C.QUASAR_SPEC_URL.format(plate=plate, mjd=mjd, fiber=fiber))
    if body[:6] != b"SIMPLE":
        raise RuntimeError(f"{dest.name}: not a FITS file")
    tmp = dest.with_suffix(".part")
    tmp.write_bytes(body)
    tmp.replace(dest)
    return "downloaded"


def fetch_quasars() -> None:
    d = pd.read_csv(C.QUASAR_LIST)
    count: dict = {}
    with cf.ThreadPoolExecutor(max_workers=10) as pool:
        for k, how in enumerate(pool.map(_one_quasar, d.itertuples()), 1):
            count[how] = count.get(how, 0) + 1
            if k % 1000 == 0:
                print(f"  quasars: {k:,} of {len(d):,}", flush=True)
    if set(count) != {"cached"}:
        print("  quasar spectra:", ", ".join(f"{v:,} {k}" for k, v in count.items()), flush=True)


# --- The composite quasar ---------------------------------------------------------------------

def fetch_composite() -> None:
    """Table 1 of Vanden Berk et al. (2001): wavelength, flux density, its error."""
    import tarfile
    dest = C.RAW_DIR / "reference" / "vandenberk2001_table1.dat"
    if dest.exists():
        return
    body = R.http_get(C.COMPOSITE_URL)
    with tarfile.open(fileobj=io.BytesIO(body)) as tar:
        member = next(m for m in tar.getmembers() if m.name.endswith("VandenBerk.tab1.dat"))
        text = tar.extractfile(member).read()
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(text)
    R.record(dest, C.COMPOSITE_URL, member="VandenBerk.tab1.dat")
    print(f"  composite quasar: {len(text.splitlines()):,} lines", flush=True)


# --- Published spectral types -------------------------------------------------------------------

def _simbad(adql: str) -> tuple[str, str]:
    """(CSV answer, server) from the first SIMBAD server that responds."""
    for base in C.SIMBAD_TAP:
        url = f"{base}?{urllib.parse.urlencode({'request': 'doQuery', 'lang': 'adql', 'format': 'csv', 'query': adql})}"
        try:
            text = R.http_get(url, timeout=300.0, retries=2).decode("utf-8")
        except Exception:  # noqa: BLE001 - try the next mirror
            continue
        if not text.lstrip().startswith("<") and "main_id" in text[:200]:      # CSV, not an error page
            return text, base
    raise RuntimeError("no SIMBAD server answered")


def fetch_types() -> None:
    """What the literature calls the hottest stars of the library (Gaia DR2 id, or 3 arcsec)."""
    dest = C.RAW_DIR / "reference" / "simbad_hot_stars.csv"
    if dest.exists():
        return
    from astropy.io import fits
    with fits.open(MASTAR_DIR / Path(C.MASTAR_PARAMS).name) as h:
        p = h[1].data
        hot = p["TEFF_MED"] > C.HOT_STAR_TEFF
        ids = np.char.strip(p["MANGAID"][hot].astype(str))
        ra, dec = p["RA"][hot].astype(float), p["DEC"][hot].astype(float)
    gaia = {f"Gaia DR2 {i[3:]}": i for i in ids if i.startswith("60-")}
    rows = []
    keys, server = list(gaia), ""
    cols = "b.main_id, b.sp_type, b.sp_bibcode, b.otype"
    for k in range(0, len(keys), 100):
        quoted = ",".join(f"'{q}'" for q in keys[k:k + 100])
        text, server = _simbad(f"SELECT i.id, {cols} FROM ident i JOIN basic b ON b.oid = i.oidref WHERE i.id IN ({quoted})")
        t = pd.read_csv(io.StringIO(text))
        t.insert(0, "mangaid", [gaia[q] for q in t.pop("id")])
        rows.append(t)
    other = [k for k, i in enumerate(ids) if not i.startswith("60-")]
    for a in range(0, len(other), 40):
        q = other[a:a + 40]
        dr = 3 / 3600
        cond = " OR ".join(f"(ra BETWEEN {ra[k] - dr / np.cos(np.radians(dec[k])):.6f} AND "
                           f"{ra[k] + dr / np.cos(np.radians(dec[k])):.6f} AND dec BETWEEN {dec[k] - dr:.6f} "
                           f"AND {dec[k] + dr:.6f})" for k in q)
        text, server = _simbad(f"SELECT b.ra, b.dec, {cols} FROM basic b WHERE {cond}")
        t = pd.read_csv(io.StringIO(text))
        for k in q:
            sep = np.hypot((t.ra - ra[k]) * np.cos(np.radians(dec[k])), t.dec - dec[k]) * 3600
            if len(sep) and sep.min() < 3:
                row = t.iloc[[int(sep.argmin())]].drop(columns=["ra", "dec"]).copy()
                row.insert(0, "mangaid", ids[k])
                rows.append(row)
    d = pd.concat(rows, ignore_index=True)
    dest.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(dest, index=False)
    R.record(dest, server, note=f"SIMBAD types of MaStar stars with TEFF_MED > {C.HOT_STAR_TEFF:.0f} K")
    print(f"  spectral types: {d.sp_type.notna().sum()} of {len(ids)} hot stars have one in SIMBAD", flush=True)


# --- A third opinion on the quasars ---------------------------------------------------------------

def dr16q_path() -> Path:
    return C.RAW_DIR / "reference" / "dr16q_around_plates.csv"


def _vizier(query: str, must_hold: str) -> tuple[str, str]:
    """(tab-separated answer, server) from the first VizieR server that responds."""
    for base in C.VIZIER:
        try:
            text = R.http_get(f"{base}/viz-bin/asu-tsv?{query}", timeout=180.0, retries=2).decode("utf-8")
        except Exception:  # noqa: BLE001 - try the next mirror
            continue
        if must_hold in text and not text.lstrip().startswith("<"):       # a table, not an error page
            return text, base
    raise RuntimeError("no VizieR server answered")


def fetch_dr16q() -> None:
    """The quasars of Lyke et al. (2020) within 1.55 degrees of each plate's centre."""
    dest = dr16q_path()
    if dest.exists():
        return
    columns = ("SDSS", "RAJ2000", "DEJ2000", "z", "r_z", "QSO")
    rows, server = [], ""
    for plate, mjd in C.PLATES:
        f = read_sky(f"fibres-{plate:04d}-{mjd}")
        ra, dec = (f.ra.min() + f.ra.max()) / 2, (f.dec.min() + f.dec.max()) / 2
        query = "&".join([f"-source={C.DR16Q_TABLE}", f"-c={ra:.5f}%20{'%2b' if dec >= 0 else '-'}{abs(dec):.5f}", "-c.rm=93",
                          *(f"-out={c}" for c in columns), "-out.max=unlimited"])
        text, server = _vizier(query, "VII_289_dr16q")
        lines = [q.split("\t") for q in text.splitlines() if q.strip() and not q.startswith("#")]
        k = next(i for i, q in enumerate(lines) if set("".join(q)) == {"-"})        # the rule under the header
        t = pd.DataFrame(lines[k + 1:], columns=[c.strip() for c in lines[0]])
        if not set(columns) <= set(t.columns) or len(t) < 50:
            raise RuntimeError(f"plate {plate}: unexpected answer from {server} ({len(t)} rows)")
        t.insert(0, "near_plate", plate)
        rows.append(t.map(lambda v: v.strip() if isinstance(v, str) else v))
    d = pd.concat(rows, ignore_index=True)
    dest.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(dest, index=False)
    R.record(dest, server, note=f"{C.DR16Q_TABLE} within 93 arcmin of the eight plate centres")
    print(f"  DR16 quasar catalogue: {len(d):,} quasars around the plates ({server})", flush=True)


# --- Isochrones ----------------------------------------------------------------------------------

def isochrone_path(feh: float) -> Path:
    return C.RAW_DIR / "reference" / f"MIST_v1.2_feh_{C.MIST_FEH[feh]}_vvcrit0.4_SDSSugriz.iso.cmd.gz"


def fetch_isochrones() -> None:
    """MIST isochrones: keep four of the archive's fifteen compositions, gzipped."""
    import tarfile
    g = C.RAW_DIR / "reference" / "sdss_g_filter.dat"
    if not g.exists():
        g.parent.mkdir(parents=True, exist_ok=True)
        g.write_bytes(R.http_get(C.G_FILTER_URL))
        R.record(g, C.G_FILTER_URL)
    if all(isochrone_path(z).exists() for z in C.MIST_FEH):
        return
    archive = C.RAW_DIR / "reference" / Path(C.MIST_URL).name
    R.download(C.MIST_URL, archive)
    with tarfile.open(archive, "r:xz") as tar:
        for m in tar:
            for feh, tag in C.MIST_FEH.items():
                if m.isfile() and f"feh_{tag}_" in m.name and m.name.endswith(".iso.cmd"):
                    dest = isochrone_path(feh)
                    with gzip.open(dest.with_suffix(".part"), "wb", compresslevel=6) as f:
                        f.write(tar.extractfile(m).read())
                    dest.with_suffix(".part").replace(dest)
                    R.record(dest, C.MIST_URL, member=Path(m.name).name)
                    print(f"  isochrones [Fe/H] = {feh:+.2f}", flush=True)
    R.discard(archive)                                     # 81 MB; its four members are kept


GROUPS = {"mastar": fetch_mastar, "plates": fetch_plates, "galaxies": fetch_galaxies,
          "stars": fetch_stars, "quasars": fetch_quasars, "composite": fetch_composite,
          "isochrones": fetch_isochrones, "types": fetch_types, "dr16q": fetch_dr16q}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("groups", nargs="*", choices=[[], *GROUPS], default=[])
    args = ap.parse_args(argv)
    for name in args.groups or GROUPS:
        print(f"-- {name}", flush=True)
        GROUPS[name]()
    return 0


if __name__ == "__main__":
    sys.exit(main())
