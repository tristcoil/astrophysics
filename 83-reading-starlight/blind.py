"""Read every fibre of the eight plates blind, and only then open SDSS's own answers.

`read_all()` runs redshift.py on 5,120 spectra (~2 minutes on 6 cores) and caches the result;
`compare()` joins it with the pipeline's classes and redshifts, and with the redshifts that
people checked for the DR16 quasar catalogue.
"""

from __future__ import annotations

import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import config as C  # noqa: E402
import redshift as Z  # noqa: E402
import spectra as S  # noqa: E402
import templates as T  # noqa: E402

_W: dict = {}


def _init(plate, mjd):
    p = S.read_plate(plate, mjd)
    _W.update(p=p, gal=Z.Fitter(T.galaxy(), p["loglam"]), qso=Z.Fitter(T.quasar(), p["loglam"]), stars=T.stars())


def _one(i):
    p = _W["p"]
    r = Z.classify(p["flux"][i], p["ivar"][i], p["loglam"], _W["gal"], _W["qso"], _W["stars"])
    if r["class"] == "STAR":
        r["template"] = _W["stars"].labels[r["index"]]
    good = p["ivar"][i] > 0
    r["sn_median"] = float(np.median(p["flux"][i][good] * np.sqrt(p["ivar"][i][good]))) if good.any() else 0.0
    r.update(plate=p["plate"], mjd=p["mjd"], fiber=int(p["fiber"][i]), objtype=str(p["objtype"][i]))
    return r


def read_plate_blind(plate: int, mjd: int, workers: int = 6) -> pd.DataFrame:
    T.build(), T.quasar(), T.galaxy(), T.stars()        # fail here, not inside the workers
    with mp.get_context("fork").Pool(workers, initializer=_init, initargs=(plate, mjd)) as pool:
        rows = pool.map(_one, range(640), chunksize=8)
    return pd.DataFrame(rows).drop(columns="index")


def read_all(force: bool = False, workers: int | None = None, plates=C.PLATES) -> pd.DataFrame:
    """Blind readings of all plates; each plate is cached separately so that a run can resume."""
    workers = workers or max(1, min(6, (os.cpu_count() or 2) - 1))
    parts = []
    for plate, mjd in plates:
        path = C.DERIVED_DIR / f"blind-{plate:04d}.csv"
        if force or not path.exists():
            t0 = time.time()
            d = read_plate_blind(plate, mjd, workers)
            path.parent.mkdir(parents=True, exist_ok=True)
            d.to_csv(path.with_suffix(".tmp"), index=False)
            path.with_suffix(".tmp").replace(path)
            print(f"  plate {plate}: 640 spectra read in {time.time() - t0:.0f} s", flush=True)
        parts.append(pd.read_csv(path, float_precision="round_trip"))
    return pd.concat(parts, ignore_index=True)


def pipeline(plates=C.PLATES) -> pd.DataFrame:
    """SDSS's answers for the same fibres (SkyServer, SpecObjAll)."""
    import fetch_data as F
    d = pd.concat([F.read_sky(f"fibres-{p:04d}-{m}") for p, m in plates], ignore_index=True)
    return d.rename(columns={"fiberID": "fiber", "class": "class_sdss", "z": "z_sdss", "zErr": "z_sdss_err"})


def checked_redshifts(d: pd.DataFrame) -> pd.DataFrame:
    """z_checked, checked_by: what the DR16 quasar catalogue (Lyke et al. 2020) says of our quasars.

    Only redshifts that somebody checked count: by eye ("VI", "DR7QV_SCH") or measured again with
    better templates (Hewett & Wild 2010, "DR6Q_HW"). Entries copied from a pipeline do not.
    """
    import fetch_data as F
    c = pd.read_csv(F.dr16q_path(), float_precision="round_trip")
    c = c[(c.r_z != "PIPE") & (c.QSO == 1)]
    out = pd.DataFrame({"z_checked": np.nan, "checked_by": ""}, index=d.index)
    for plate, k in d[~d.sky].groupby("plate"):
        q = c[c.near_plate == plate]
        dec = k.dec.to_numpy()[:, None]
        sep = 3600 * np.hypot((k.ra.to_numpy()[:, None] - q.RAJ2000.to_numpy()) * np.cos(np.radians(dec)), dec - q.DEJ2000.to_numpy())
        j = sep.argmin(1)
        ok = sep[np.arange(len(k)), j] < 2.0                                       # arcsec
        out.loc[k.index[ok], "z_checked"] = q.z.to_numpy()[j[ok]]
        out.loc[k.index[ok], "checked_by"] = q.r_z.to_numpy()[j[ok]]
    return out


def compare(d: pd.DataFrame, plates=C.PLATES) -> pd.DataFrame:
    m = d.merge(pipeline(plates), on=["plate", "mjd", "fiber"], validate="one_to_one")
    m["dv"] = S.C_KMS * np.log((1 + m.z) / (1 + m.z_sdss))
    m["sky"] = m.sourceType.astype(str).str.strip() == "SKY"
    return m.join(checked_redshifts(m))


if __name__ == "__main__":
    t = compare(read_all(force="--force" in sys.argv))
    print(t[(t.zWarning == 0) & ~t.sky].groupby("class_sdss").dv.describe().round(1).to_string())
