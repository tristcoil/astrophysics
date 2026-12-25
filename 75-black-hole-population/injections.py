"""How detectable is each kind of binary? The LVK's injection campaigns.

To correct a catalogue for selection effects one needs the probability that a
binary with given masses, spins and redshift would have been detected. The
LVK measured this by adding millions of simulated signals ("injections") to
real detector data in O3, O4a and O4b and running the real search pipelines
over them; for O1 and O2 a calibrated semianalytic model stands in
(Essick 2023, 2025). Each file lists every injection that could conceivably
have been found, with

* its source parameters (source-frame masses, redshift, spin magnitudes and
  polar/azimuthal angles),
* ``lnpdraw_...``: the log density the injection was drawn from, in exactly
  those parameters (so tilt *angles*, not their cosines),
* ``weights``: mixture weights that stitch the runs together,
* the false-alarm rate each search assigned it (inf if none did), and for
  O1/O2 a simulated observed network SNR.

An injection counts as found if some search gave FAR < 1/yr, or (O1/O2) its
simulated SNR exceeds 10: the same rule that selected the real events. Then,
for any population density p_pop, the detectable fraction is

    xi = (1 / N_generated) sum_found  weight * p_pop / p_draw.

``load()`` keeps only the found injections with both masses above 3 Msun
(the population model is zero below that) and caches the columns the
likelihood needs as a compact ``.npz``.
"""

from __future__ import annotations

import json
import math

import numpy as np

import config as cfg
from cosmology import PLANCK15

LNPDRAW = ("lnpdraw_mass1_source_mass2_source_redshift_spin1_magnitude_spin1_polar_angle"
           "_spin1_azimuthal_angle_spin2_magnitude_spin2_polar_angle_spin2_azimuthal_angle")

FILES = {"GWTC-5.0": cfg.INJ5_FILE, "GWTC-4.0": cfg.INJ4_FILE}


def run_index(gps: np.ndarray) -> np.ndarray:
    """0..5 for O1, O2, O3a, O3b, O4a, O4b (by the release's official ranges), -1 else."""
    out = np.full(gps.shape, -1, dtype=np.int8)
    for k, (a, b) in enumerate(cfg.RUNS.values()):
        out[(gps >= a) & (gps <= b)] = k
    return out


def _read(catalog: str) -> tuple[dict, dict]:
    import h5py

    path = cfg.INJ_DIR / FILES[catalog]
    with h5py.File(path, "r") as f:
        attrs = {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in f.attrs.items()}
        ds = f["events"]
        names = ds.dtype.names
        searches = [s.decode() if isinstance(s, bytes) else str(s) for s in attrs["searches"]]
        cols = {}
        for c in ("mass1_source", "mass2_source", "redshift", "spin1_magnitude",
                  "spin1_polar_angle", "spin2_magnitude", "spin2_polar_angle", LNPDRAW, "weights",
                  "semianalytic_observed_phase_maximized_snr_net", "time_geocenter",
                  "luminosity_distance", "estimated_optimal_snr_net"):
            if c in names:
                cols[c] = ds[c].astype(np.float64)
        far = np.full(ds.shape[0], np.inf)
        for s in searches:
            far = np.minimum(far, np.nan_to_num(ds[f"{s}_far"].astype(np.float64), nan=np.inf))
        cols["far_min"] = far
    attrs["searches"] = searches
    attrs["n_rows"] = int(len(cols["mass1_source"]))
    return cols, attrs


def load(catalog: str = "GWTC-5.0", force: bool = False) -> dict:
    """Found injections (m1, m2 >= 3 Msun) as arrays, plus the campaign's totals."""
    cache = cfg.CACHE_DIR / f"injections_{catalog}.npz"
    meta_path = cache.with_suffix(".json")
    if cache.exists() and meta_path.exists() and not force:
        with np.load(cache) as z:
            out = {k: z[k] for k in z.files}
        if "t" in out:                       # caches from before injection times were kept
            out.update(json.loads(meta_path.read_text()))
            return out
    cols, attrs = _read(catalog)
    snr = np.nan_to_num(cols["semianalytic_observed_phase_maximized_snr_net"], nan=0.0)
    found = (cols["far_min"] < cfg.FAR_THRESHOLD) | (snr > cfg.SNR_THRESHOLD_O1O2)
    run = run_index(cols["time_geocenter"])
    m1, m2 = cols["mass1_source"], cols["mass2_source"]
    keep = found & (m2 >= cfg.BBH_M_MIN) & np.isfinite(cols[LNPDRAW]) & (cols["weights"] > 0)
    z = cols["redshift"][keep]
    t1, t2 = cols["spin1_polar_angle"][keep], cols["spin2_polar_angle"][keep]
    out = {
        "m1": m1[keep], "m2": m2[keep], "q": m2[keep] / m1[keep], "z": z,
        "a1": cols["spin1_magnitude"][keep], "a2": cols["spin2_magnitude"][keep],
        "ct1": np.cos(t1), "ct2": np.cos(t2),
        "ln_weight": np.log(cols["weights"][keep]), "lnpdraw": cols[LNPDRAW][keep],
        # ln of the Jacobians between the model's variables and the draw's:
        # (m1, q) -> (m1, m2): 1/m1;  cos(tilt) -> tilt: sin(tilt);  azimuths: 1/(2 pi) each
        "ln_jac": (-np.log(m1[keep]) + np.log(np.abs(np.sin(t1))) + np.log(np.abs(np.sin(t2)))
                   - 2.0 * math.log(2.0 * math.pi)),
        "ln_dvdz": np.log(PLANCK15.dvc_dz(z) * 1e-9),          # Gpc^3 per unit z
        "run": run[keep], "t": cols["time_geocenter"][keep],
        "dl": cols["luminosity_distance"][keep],
        "snr_opt": cols.get("estimated_optimal_snr_net", np.full(m1.size, np.nan))[keep],
    }
    meta = {
        "catalog": catalog, "file": FILES[catalog],
        "total_generated": float(attrs["total_generated"]),
        "total_analysis_time_s": float(attrs["total_analysis_time"]),
        "total_analysis_time_yr": float(attrs["total_analysis_time"]) / (365.25 * 86400),
        "searches": attrs["searches"], "n_rows": attrs["n_rows"],
        "n_found": int(found.sum()), "n_found_bbh": int(keep.sum()),
        "n_found_by_run": {r: int(((run == k) & found).sum())
                           for k, r in enumerate(cfg.RUNS)},
        "z_max_found": float(z.max()), "z_max_all": float(np.nanmax(cols["redshift"])),
        "m1_max_found": float(m1[keep].max()),
    }
    np.savez(cache, **out)
    meta_path.write_text(json.dumps(meta, indent=1))
    out.update(meta)
    return out


if __name__ == "__main__":
    import sys

    for cat in sys.argv[1:] or ["GWTC-5.0"]:
        d = load(cat, force=True)
        print(json.dumps({k: v for k, v in d.items() if not isinstance(v, np.ndarray)}, indent=1))
