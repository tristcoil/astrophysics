"""Long jobs on several cores that survive an interruption.

Every finished piece is written to ``data/scratch/<name>.partial`` at once. Starting the same
job again skips the pieces that are already there; pieces are recognised by a fingerprint of
their input, so a changed input is computed anew.
"""

from __future__ import annotations

import hashlib
import json
import time
from multiprocessing import Pool
from pathlib import Path

import config as C


def _key(job) -> str:
    return hashlib.sha1(repr(job).encode()).hexdigest()[:16]


def _call(args):
    func, key, job = args
    return key, func(job)


def _plain(v):
    """numpy numbers as Python numbers."""
    return v.item()


def run(func, jobs: list, name: str, workers: int, init, initargs: tuple = (), *, every: int = 200, chunk: int = 2) -> list[dict]:
    """``func(job)`` returns a list of dicts; all of them come back in the order of the jobs."""
    part = C.DATA_DIR / "scratch" / f"{name}.partial"
    part.parent.mkdir(parents=True, exist_ok=True)
    keys, done = [_key(j) for j in jobs], {}
    if part.exists():
        for line in part.read_text().splitlines():
            try:
                k, rows = json.loads(line)
            except ValueError:                      # the line that was being written when it stopped
                continue
            done[k] = rows
    todo = [(func, k, j) for k, j in zip(keys, jobs) if k not in done]
    if len(todo) < len(jobs):
        print(f"    {name}: {len(jobs) - len(todo)} of {len(jobs)} already done", flush=True)
    t0 = time.time()
    if todo:
        with Pool(workers, initializer=init, initargs=initargs) as pool, open(part, "a") as f:
            for n, (k, rows) in enumerate(pool.imap_unordered(_call, todo, chunksize=chunk), 1):
                line = json.dumps([k, rows], default=_plain)
                f.write(line + "\n")
                f.flush()
                done[k] = json.loads(line)[1]
                if n % every == 0:
                    print(f"    {name}: {n}/{len(todo)}  {time.time() - t0:.0f} s", flush=True)
    return [r for k in keys for r in done[k]]


def finish(name: str) -> None:
    """The result is safely stored elsewhere: remove the partial file."""
    Path(C.DATA_DIR / "scratch" / f"{name}.partial").unlink(missing_ok=True)
