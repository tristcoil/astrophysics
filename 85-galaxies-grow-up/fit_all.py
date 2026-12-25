"""Fit every sample galaxy in every band; one CSV per band, resumable.

    python fit_all.py                     # all bands that are on disk
    python fit_all.py F200W F277W
"""

from __future__ import annotations

import sys
import time
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import catalogs as K  # noqa: E402
import measure as Me  # noqa: E402
import mosaics as M  # noqa: E402
import psf as P  # noqa: E402
import sersic as S  # noqa: E402

_G: dict = {}


def _init(band):
    d = K.ceers()
    _G.update(band=band, x=d.x.to_numpy(), y=d.y.to_numpy(), psf=P.load(band),
              gain=Me.electrons_per_unit(band))


def _one(job):
    i, x, y = job
    try:
        r = Me.measure(_G["band"], x, y, _G["x"], _G["y"], _G["psf"], _G["gain"])
    except (np.linalg.LinAlgError, ValueError, FloatingPointError) as err:
        r = {"status": f"error {type(err).__name__}"}
    r["id"] = i
    return r


def run(band: str, workers: int = 8) -> pd.DataFrame:
    path = C.DERIVED_DIR / f"fits_{band}.csv"
    part = C.DATA_DIR / "scratch" / f"fits_{band}.part.csv"
    if path.exists():
        return pd.read_csv(path, float_precision="round_trip")
    if not (C.DERIVED_DIR / f"psf_{band}.npz").exists():
        print(P.build_ceers(band, verbose=False)[2], flush=True)
    s = K.sample(9.0, calibrate=False)
    done = pd.read_csv(part, float_precision="round_trip") if part.exists() else None
    rows = done.to_dict("records") if done is not None else []
    have = {int(r["id"]) for r in rows}
    jobs = [(int(i), float(x), float(y)) for i, x, y in zip(s.id, s.x, s.y) if int(i) not in have]
    S.table()
    t0 = time.time()
    with Pool(workers, initializer=_init, initargs=(band,)) as pool:
        for k, r in enumerate(pool.imap_unordered(_one, jobs, chunksize=8)):
            rows.append(r)
            if (k + 1) % 500 == 0:
                pd.DataFrame(rows).to_csv(part, index=False)
                print(f"    {band}: {len(rows)}/{len(jobs) + len(have)}  {time.time() - t0:.0f} s", flush=True)
    d = pd.DataFrame(rows).sort_values("id")
    d.to_csv(path, index=False)
    part.unlink(missing_ok=True)
    return d


if __name__ == "__main__":
    for b in sys.argv[1:] or [b for b in C.CEERS_BANDS if M.available(b)]:
        d = run(b)
        ok = d.status == "ok"
        print(f"{b}: {ok.sum()} of {len(d)} fitted, {(ok & ((d.flag.fillna(99).astype(int) & 7) == 0)).sum()} good; "
              + str(d.status[~ok].value_counts().to_dict()), flush=True)
