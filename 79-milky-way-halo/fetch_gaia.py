"""Download K5's two Gaia DR3 samples from ESA's archive, patch by patch.

1. **fast** -- every star with a Gaia radial velocity, a parallax measured to
   better than 25%, and a Galactic rest-frame speed above 300 km/s (any
   direction) or above 250 km/s if it is not rotating with the disc
   (v_phi < 150 km/s). The escape-speed analysis cuts much harder (e.g.
   counter-rotating stars faster than 300 km/s, the selection of Deason et al.
   2019) with better distances; the server-side cut, made with distance =
   1/parallax, is deliberately loose. Bailer-Jones et al. (2021) distances are
   joined.
2. **local** -- every star with a parallax better than 1/8 inside a cylinder
   of radius 1.2 kpc around the Sun's vertical axis, up to 2.5 kpc above and
   below the plane, brighter than absolute magnitude M_G = 3.2 (no extinction
   correction on the server). Radial velocities where Gaia has them (for ~91%),
   so the same stars give both the density profile (all of them: complete at
   these magnitudes) and the velocities (those with a radial velocity: a
   subsample chosen by brightness, not by motion). GSP-Phot extinctions and
   GSP-Spec metallicities joined.

Each sample is checked row for row against a server-side COUNT(*) of the same
WHERE clause, and saved as FITS with a JSON sidecar (ADQL, counts, date).

3. **fast_dr2** -- the *fast* selection run on Gaia DR2 (parallax better than
   20%, within 3.5 kpc), to rebuild Deason et al. (2019); and
   **fast_dr2_flags**, three DR2 astrometric quality flags for the same stars
   (Marchetti et al. 2018), fetched afterwards by source_id.
"""

from __future__ import annotations

import argparse
import time

import numpy as np

import adql as A
import gaia_archive as ga
from config import GAIA_DIR

COMMON_COLUMNS = [
    "source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmra_error",
    "pmdec", "pmdec_error", "parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr",
    "radial_velocity", "radial_velocity_error", "rv_method_used", "rv_nb_transits",
    "rv_expected_sig_to_noise", "rv_renormalised_gof", "rv_chisq_pvalue", "rv_amplitude_robust",
    "rv_template_teff", "grvs_mag", "phot_g_mean_mag", "bp_rp", "phot_bp_rp_excess_factor",
    "ruwe", "astrometric_excess_noise", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude",
    "visibility_periods_used", "nu_eff_used_in_astrometry", "pseudocolour", "ecl_lat",
    "astrometric_params_solved", "duplicated_source", "non_single_star",
]

#: Server-side cuts. Speeds in (km/s)^2 to avoid square roots in ADQL.
FAST_MIN_SPEED_ANY = 300.0
FAST_MIN_SPEED_SLOW_ROTATORS = 250.0
FAST_VPHI_MAX = 150.0
FAST_PARALLAX_OVER_ERROR = 4.0

LOCAL_PARALLAX_MIN_MAS = 0.35
LOCAL_PARALLAX_OVER_ERROR = 8.0
LOCAL_RADIUS_KPC = 1.2
LOCAL_ZMAX_KPC = 2.5
LOCAL_MG_MAX = 3.2


def fast_where(p: str = "g.") -> str:
    sp2, vphi = A.speed_squared(p), A.v_phi(p)
    return (f"{p}radial_velocity IS NOT NULL AND {p}parallax > 0 "
            f"AND {p}parallax_over_error > {A.f(FAST_PARALLAX_OVER_ERROR)} "
            f"AND (({sp2} > {A.f(FAST_MIN_SPEED_SLOW_ROTATORS**2)} AND {vphi} < {A.f(FAST_VPHI_MAX)}) "
            f"OR {sp2} > {A.f(FAST_MIN_SPEED_ANY**2)})")


def local_where(p: str = "g.") -> str:
    return (f"{p}parallax > {A.f(LOCAL_PARALLAX_MIN_MAS)} "
            f"AND {p}parallax_over_error > {A.f(LOCAL_PARALLAX_OVER_ERROR)} "
            f"AND {A.horizontal_distance(p)} < {A.f(LOCAL_RADIUS_KPC)} "
            f"AND ABS({A.height(p)}) < {A.f(LOCAL_ZMAX_KPC)} "
            f"AND {A.absolute_g(p)} < {A.f(LOCAL_MG_MAX)}")


def _range(p: str = "g.") -> str:
    return f"{p}source_id >= {{lo}} AND {p}source_id < {{hi}}"


#: Gaia DR2 columns for the reproduction of Deason et al. (2019), who used
#: DR2. DR2's RUWE lives in a separate table (gaiadr2.ruwe).
DR2_COLUMNS = [
    "source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmra_error",
    "pmdec", "pmdec_error", "parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr",
    "radial_velocity", "radial_velocity_error", "rv_nb_transits", "phot_g_mean_mag", "bp_rp",
    "astrometric_excess_noise", "visibility_periods_used",
]
#: D19 kept stars within 3 kpc with parallaxes better than 10%; the server
#: keeps everything within 3.5 kpc and better than 20%.
FAST_DR2_PARALLAX_MIN_MAS = 1 / 3.5
FAST_DR2_PARALLAX_OVER_ERROR = 5.0


def fast_dr2_where(p: str = "g.") -> str:
    sp2, vphi = A.speed_squared(p), A.v_phi(p)
    return (f"{p}radial_velocity IS NOT NULL AND {p}parallax > {A.f(FAST_DR2_PARALLAX_MIN_MAS)} "
            f"AND {p}parallax_over_error > {A.f(FAST_DR2_PARALLAX_OVER_ERROR)} "
            f"AND (({sp2} > {A.f(FAST_MIN_SPEED_SLOW_ROTATORS**2)} AND {vphi} < {A.f(FAST_VPHI_MAX)}) "
            f"OR {sp2} > {A.f(FAST_MIN_SPEED_ANY**2)})")


SAMPLES = {
    "fast_dr2": {
        "select": ", ".join([f"g.{c}" for c in DR2_COLUMNS] + ["r.ruwe"]),
        "from": ("gaiadr2.gaia_source AS g LEFT OUTER JOIN gaiadr2.ruwe AS r "
                 "ON r.source_id = g.source_id"),
        "where": fast_dr2_where,
        "count_from": "gaiadr2.gaia_source AS g",
        "start_level": 2,
    },
    "fast": {
        "select": ", ".join([f"g.{c}" for c in COMMON_COLUMNS] + [
            "d.r_med_geo", "d.r_lo_geo", "d.r_hi_geo", "d.r_med_photogeo", "d.r_lo_photogeo",
            "d.r_hi_photogeo"]),
        "from": ("gaiadr3.gaia_source AS g LEFT OUTER JOIN external.gaiaedr3_distance AS d "
                 "ON d.source_id = g.source_id"),
        "where": fast_where,
        "count_from": "gaiadr3.gaia_source AS g",
        "start_level": 2,
    },
    "local": {
        "select": ", ".join([f"g.{c}" for c in COMMON_COLUMNS] + [
            "ap.ag_gspphot", "ap.ebpminrp_gspphot", "ap.teff_gspphot", "ap.logg_gspphot",
            "ap.mh_gspphot", "ap.distance_gspphot", "ap.mh_gspspec", "ap.alphafe_gspspec",
            "ap.flags_gspspec"]),
        "from": ("gaiadr3.gaia_source AS g LEFT OUTER JOIN gaiadr3.astrophysical_parameters AS ap "
                 "ON ap.source_id = g.source_id"),
        "where": local_where,
        "count_from": "gaiadr3.gaia_source AS g",
        "start_level": 2,
    },
}


def template(key: str) -> str:
    s = SAMPLES[key]
    return f"SELECT {s['select']} FROM {s['from']} WHERE {_range()} AND {s['where']()}"


def count_template(key: str) -> str:
    s = SAMPLES[key]
    return f"SELECT COUNT(*) FROM {s['count_from']} WHERE {_range()} AND {s['where']()}"


def fetch_sample(key: str, *, workers: int = 4, refresh: bool = False, verify: bool = True) -> None:
    out = GAIA_DIR / f"{key}.fits"
    if out.exists() and not refresh:
        print(f"  gaia/{key}.fits exists - skipped")
        return
    t0 = time.time()
    s = SAMPLES[key]
    print(f"  Gaia {'DR2' if key.endswith('dr2') else 'DR3'} sample '{key}' ...", flush=True)
    table, log = ga.fetch_all_sky(key, template(key), start_level=s["start_level"],
                                  workers=workers, quiet=True)
    n_rows = len(table)
    ids = np.asarray(table["source_id"], dtype=np.int64)
    if np.unique(ids).size != n_rows:
        raise RuntimeError(f"{key}: duplicated source_ids in the download")
    print(f"    {n_rows:,} rows in {time.time() - t0:.0f} s", flush=True)
    prov = {"adql_template": template(key), "chunks": len(log),
            "retrieved_from": ga.GAIA_SYNC_URL}
    if verify:
        n_server = ga.count_all_sky(count_template(key), start_level=s["start_level"],
                                    workers=workers)["all"]
        prov["server_count"] = n_server
        if n_server != n_rows:
            raise RuntimeError(f"{key}: downloaded {n_rows:,} rows but the archive counts "
                               f"{n_server:,}")
        print(f"    server count agrees: {n_server:,}", flush=True)
    ga.write_with_provenance(table, out, prov)


#: The astrometric quality flags of Marchetti et al. (2018), which Monari et
#: al. (2018) and Deason et al. (2019) adopted for Gaia DR2. Two of the five
#: (visibility_periods_used, rv_nb_transits) are already in fast_dr2; these
#: three are fetched afterwards for the same stars, by source_id.
DR2_FLAG_COLUMNS = ["astrometric_gof_al", "astrometric_excess_noise_sig", "mean_varpi_factor_al"]


def fetch_dr2_flags(*, refresh: bool = False, batch: int = 1000) -> None:
    """gaia/fast_dr2_flags.fits: DR2_FLAG_COLUMNS for every fast_dr2 star,
    in fast_dr2's row order; every source_id must come back exactly once."""
    from astropy.table import Table, vstack

    out = GAIA_DIR / "fast_dr2_flags.fits"
    if out.exists() and not refresh:
        print("  gaia/fast_dr2_flags.fits exists - skipped")
        return
    ids = np.asarray(Table.read(GAIA_DIR / "fast_dr2.fits")["source_id"], dtype=np.int64)
    t0 = time.time()
    print(f"  Gaia DR2 quality flags for {ids.size:,} fast_dr2 stars ...", flush=True)
    cols = ", ".join(["source_id"] + DR2_FLAG_COLUMNS)
    parts = []
    for i in range(0, ids.size, batch):
        chunk = ", ".join(str(int(x)) for x in ids[i:i + batch])
        parts.append(ga.sync_query(f"SELECT {cols} FROM gaiadr2.gaia_source "
                                   f"WHERE source_id IN ({chunk})"))
    table = vstack(parts)
    got = np.asarray(table["source_id"], dtype=np.int64)
    if got.size != ids.size or np.unique(got).size != got.size or not np.array_equal(
            np.sort(got), np.sort(ids)):
        raise RuntimeError(f"fast_dr2 flags: asked for {ids.size:,} stars, got {got.size:,} rows")
    pos = {int(s): k for k, s in enumerate(got)}
    table = table[[pos[int(s)] for s in ids]]
    print(f"    {len(table):,} rows in {time.time() - t0:.0f} s", flush=True)
    ga.write_with_provenance(table, out, {
        "adql_template": (f"SELECT {cols} FROM gaiadr2.gaia_source WHERE source_id IN "
                          f"(<up to {batch} source_ids of gaia/fast_dr2.fits>)"),
        "batches": len(parts), "rows_match_fast_dr2": True,
        "retrieved_from": ga.GAIA_SYNC_URL})


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("samples", nargs="*", default=list(SAMPLES) + ["fast_dr2_flags"])
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--no-verify", action="store_true")
    args = ap.parse_args(argv)
    for key in args.samples:
        if key == "fast_dr2_flags":
            fetch_dr2_flags(refresh=args.refresh)
        else:
            fetch_sample(key, workers=args.workers, refresh=args.refresh,
                         verify=not args.no_verify)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
