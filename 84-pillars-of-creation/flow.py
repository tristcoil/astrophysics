"""Does the gas that streams off the pillars visibly move? The glow above the two highest heads, in three lines.

The ultraviolet light of the cluster boils gas off the pillars. It streams away at about the speed of sound in gas
of 10,000 degrees, 11 km/s, or faster. If the streaks in it were carried along, they would have moved at least
26 mas outward between 1995 and 2014.

These patches are faint and smooth, and the obvious method fails. The average motion of single patches is a
confident outflow of 15 km/s, but start every fit somewhere else and the answer follows the start: in a weak patch
noise gives chi-squared many small dips, and the fit settles in the nearest one. So here all patches above a head
share one shift, and every shift within reach is tried (motions.joint_scan). Resampling the patches then shows whether
the best one is an answer or an accident: only cases with one clear dip count.

    python flow.py
"""

from __future__ import annotations

import json
import multiprocessing as mp
import os
import time
import warnings

import numpy as np
from scipy import ndimage as ndi

import combine as M
import config as C
import drift
import jets
import mosaics
import motions as V

LINES = ("[S II] 1995-2014", "H-alpha 1995-2014", "[O III] 1995-2014")
HEADS = {"left pillar": (2, 500, 1700, 3150, 3950), "middle pillar": (1, 2150, 2850, 2550, 2960)}     # 1995 chip, x0, x1, y0, y1
OPEN = 0.12                     # [N II]/H-alpha below this: open nebula, not pillar
SOUND_KMS = 11.0                # sqrt(k T / m) at 10^4 K for ionised hydrogen and helium
CLEAR = 1 / 3                   # one clear dip: 95% of the resampled answers span less than this part of the range searched
OUT = C.WORK / "flow.json"
_S: dict = {}


def single_patches(c: V.Chip, P: list[tuple], start, edges: np.ndarray) -> list[float]:
    """The obvious method, to show how it fails: weighted mean of the upward motions of the single patches, mas,
    relative to the quiet edges."""
    r = [q for p in P if (q := V.solve_patch(c, p, m0=tuple(np.array(start) / V.MAS), plane=True))]
    m, cov = np.array([q["m"] for q in r]) * V.MAS, np.array([q["cov"] for q in r]) * V.MAS**2
    k = (np.sqrt(np.linalg.eigvalsh(cov)[:, 0]) < 60) & (np.abs(m).max(1) < 200)
    t = dict(m=m[k] - edges, cov=cov[k])
    N = np.tile([0.0, -1.0], (k.sum(), 1))
    G = np.concatenate([np.tile(np.eye(2), (k.sum(), 1, 1)), -N[:, :, None]], 2)[:, :, 2:]      # only the upward part is fitted
    s = 60.0
    W = np.linalg.inv(t["cov"] + s**2 * np.eye(2))
    S = np.einsum("nia,nij,njb->ab", G, W, G)[0, 0]
    return [round(float(np.einsum("nia,nij,nj->a", G, W, t["m"])[0] / S), 1), round(float(1 / np.sqrt(S)), 1)]


def _task(a) -> tuple[str, str, dict]:
    name, head = a
    s = drift.setup_1995(name, _S["solved"])
    chip, x0, x1, y0, y1 = HEADS[head]
    f = next(q for q in s["pairs"][s["f95"]] if q.chip == chip)
    pm = M.pixmap(f, s["al"][s["f95"], chip])
    c = V.prepare(f, s["al"][s["f95"], chip], s["template"], s["mask"], pm=pm, star_kernel=V.library_kernel(f, pm, s["late_frame"]))
    P = V.patches_in(c, c.good & (c.X > x0) & (c.X < x1) & (c.Y > y0) & (c.Y < y1) & (ndi.map_coordinates(_S["ratio"], [c.Y, c.X], order=1) < OPEN), 30.0)
    edges = jets.surroundings(chip) * V.MAS
    r = V.joint_scan(c, P)
    span = (r["high"] - r["low"])[1]
    out = dict(patches=len(P), up=round(float(r["best"][1] - edges[1]), 1), up_err=round(float(r["err"][1]), 1), right=round(float(r["best"][0] - edges[0]), 1),
               low=round(float(r["low"][1] - edges[1]), 1), high=round(float(r["high"][1] - edges[1]), 1), clear=bool(span < CLEAR * np.ptp(r["up"])),
               tried=(r["up"] - edges[1]).round(1).tolist(), misfit=r["misfit"].round(1).tolist())
    if head == "left pillar" and name != LINES[2]:
        out["single_patches"] = {"start at rest": single_patches(c, P, (0, 0), edges), "start with the edges": single_patches(c, P, edges, edges),
                                 "start at twice their motion": single_patches(c, P, 2 * edges, edges)}
    return name, head, out


def run(log=print, procs: int = 3) -> dict:
    t0 = time.time()
    _S.update(solved=mosaics.solve_1995("dr4"), ratio=drift.surface_map())
    res: dict = {n: {} for n in LINES}
    with mp.get_context("fork").Pool(procs) as pool:
        for n, h, q in pool.imap(_task, [(n, h) for h in HEADS for n in LINES], chunksize=1):
            res[n][h] = q
    _S.clear()
    good = [q for r in res.values() for q in r.values() if q["clear"]]
    v, w = np.array([q["up"] for q in good]), 1 / np.array([q["up_err"] for q in good]) ** 2
    up, err = float((v * w).sum() / w.sum()), float(1 / np.sqrt(w.sum()))
    years = 19.43
    kms = lambda x: round(float(drift.kms(x, years)), 1)  # noqa: E731
    out = dict(lines=res, used=len(good), of=sum(map(len, res.values())), up=round(up, 1), up_err=round(err, 1), up_kms=kms(up), up_err_kms=kms(err),
               carried_along_mas=round(SOUND_KMS / float(drift.kms(1, years)), 1), sound_kms=SOUND_KMS)
    for n, r in res.items():
        for h, q in r.items():
            log(f"{n}, above the {h}: {q['patches']} patches, best shift {q['up']:+.0f} mas upward, 95% of the resampled answers {q['low']:+.0f} to {q['high']:+.0f}: " + ("one clear dip" if q["clear"] else "no answer") +
                (f"; single patches instead: {q['single_patches']}" if "single_patches" in q else ""))
    log(f"the glow above the heads moved upward by {out['up']} +- {out['up_err']} mas = {out['up_kms']} +- {out['up_err_kms']} km/s relative to the quiet edges "
        f"({out['used']} of {out['of']} cases have an answer); carried along at {SOUND_KMS} km/s: {out['carried_along_mas']} mas  [{time.time() - t0:.0f} s]")
    OUT.write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
    run(lambda s: print(s, flush=True))
