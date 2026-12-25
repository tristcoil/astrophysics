"""Self-checks of Q9's physics and machinery against answers known independently.

    python test_physics.py      # under a minute; offline once data/ is filled

No test framework (the shared venv has no pytest): each check prints ok/FAIL with the value,
what it is compared with and how far off it is; the exit code is 1 if anything failed. The
references are things this project does not compute itself: numbers from the PyNeb package,
textbook values, made-up spectra whose answer we know, and line strengths that other telescopes
measured in the same spots. The last group pins down mistakes made (and mended) while building
the project, so that they cannot come back.
"""

from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402  (first: one thread per process)
import atoms as A  # noqa: E402
import gas as G  # noqa: E402
import linefit as L  # noqa: E402
import linemaps as M  # noqa: E402
import literature as Lit  # noqa: E402
import mixture as X  # noqa: E402
import numpy as np  # noqa: E402
import readme_numbers  # noqa: E402

RESULTS: list[tuple[str, bool, str]] = []


def check(label: str, got: float, expected: float, tol: float, unit: str = "", *,
          absolute: bool = False) -> bool:
    """``got`` within ``tol`` of ``expected`` (fractional unless ``absolute``)."""
    got = float(got)
    err = abs(got - expected) if absolute else abs(got - expected) / abs(expected)
    ok = bool(err <= tol)
    how = f"|diff| {err:.2g}" if absolute else f"{err * 100:.3g}% off"
    RESULTS.append((label, ok, how))
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label:<66} {got:>11.6g} vs {expected:>10.6g} "
          f"{unit:<5} ({how})")
    return ok


def check_true(label: str, condition: bool, detail: str = "") -> bool:
    ok = bool(condition)
    RESULTS.append((label, ok, detail))
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label}" + (f"  ({detail})" if detail else ""))
    return ok


# --- 1. Atoms ----------------------------------------------------------------------------------------

def test_against_pyneb() -> None:
    """Our own solution of the level equations against PyNeb 1.1.32 with the same atomic data."""
    print("Atoms, against PyNeb 1.1.32")
    d = A.diagnostic
    pair = 1 + G.NII_PAIR
    check("T[N II], 5755/6584 = 0.0170, 5,000 cm-3", d("T[N II]").temperature(0.0170 / pair, 5e3),
          10007.18, 0.01, "K")
    check("T[S III], 6312/9069 = 0.060, 5,000 cm-3", d("T[S III]").temperature(0.060, 5e3),
          9467.33, 0.01, "K")
    check("T[O III], 4363/5007 = 0.0050, 3,000 cm-3",
          d("T[O III]").temperature(0.0050 / (1 + 1 / 2.984), 3e3), 9222.59, 0.01, "K")
    check("n[S II], 6731/6716 = 1.60, 9,000 K", d("n[S II]").density(1.60, 9e3), 3756.0, 0.02,
          "cm-3")
    check("n[Cl III], 5538/5518 = 1.20, 9,000 K", d("n[Cl III]").density(1.20, 9e3), 3638.7, 0.02,
          "cm-3")
    check("n[Ar IV], 4740/4711 = 1.10, 10,000 K", d("n[Ar IV]").density(1.10, 1e4), 4557.2, 0.02,
          "cm-3")
    for line, value in (("[N II] 5755", 3.236834e-23), ("[N II] 6584", 3.772934e-21),
                        ("[S III] 6312", 2.406184e-22), ("[S III] 9069", 6.312453e-21),
                        ("[O III] 5007", 1.864077e-21), ("[O III] 4363", 5.404407e-24),
                        ("[S II] 6716", 8.740959e-21), ("[S IV] 10.5um", 4.248626e-20)):
        check(f"light of {line} at 8,000 K, 3,000 cm-3", A.forbidden(line, 8e3, 3e3) / value, 1.0,
              0.035)
    for line, value in (("Ha", 4.347637e-25), ("Hb", 1.498613e-25), ("P9", 3.893361e-27),
                        ("P11", 2.112180e-27)):
        check(f"light of {line} at 8,000 K", A.hydrogen(line, 8e3, 3e3) / value, 1.0, 0.01)
    check("light of O II 4649 at 5,000 K", A.oxygen_ii("4649.13", 5e3, 3e3) / 7.866602e-25, 1.0,
          0.02)
    check("light of N II 5680 at 8,000 K", A.nitrogen_ii("5679.56", 8e3, 3e3) / 5.191857e-25, 1.0,
          0.03)


def test_textbook() -> None:
    print("Atoms, against textbook values")
    check("H alpha / H beta at 10,000 K, 100 cm-3 (Osterbrock & Ferland)",
          A.hydrogen("Ha", 1e4, 1e2) / A.hydrogen("Hb", 1e4, 1e2), 2.863, 0.005)
    check("[O III] 5007/4959 (Storey & Zeippen 2000)",
          A.forbidden("[O III] 5007", 1e4, 1e3) / A.forbidden("[O III] 4959", 1e4, 1e3), 2.98,
          0.01)
    check("[N II] 6584/6548 (Storey & Zeippen 2000)",
          A.forbidden("[N II] 6584", 1e4, 1e3) / A.forbidden("[N II] 6548", 1e4, 1e3), 3.05, 0.05)
    check("[S II] 6716/6731 in very thin gas (Osterbrock & Ferland)",
          1 / A.diagnostic("n[S II]").ratio(1e4, 1.0), 1.45, 0.02)
    check("[S II] 6716/6731 in very dense gas (Osterbrock & Ferland)",
          1 / A.diagnostic("n[S II]").ratio(1e4, 1e7), 0.44, 0.05)
    check("[O III] 5007 in very thin gas: critical density of its level (O & F)",
          np.log10(A.ion("O3").critical_density(1e4, 4)), np.log10(6.8e5), 0.03)
    check("dust: A(5500 A)/A(V)", A.ccm89(5500.0, 3.1), 1.0, 0.01)
    check("dust: H alpha dimmed less than H beta, f(Ha) for R_V = 3.1",
          A.reddening(6562.8, 3.1), -0.297, 0.03)
    check("c(H beta) of undisturbed hydrogen", A.c_hbeta(2.86, 2.86, 3.1), 0.0, 1e-9,
          absolute=True)


# --- 2. Machinery on spectra whose answer we know -----------------------------------------------------

def _fake(rng, n: int, lines: dict, sigma: float, noise: float):
    wave = np.arange(5735.0, 5775.0, 1.25)
    data = np.zeros((n, len(wave)))
    for lam, flux in lines.items():
        x = np.linspace(-0.5, 0.5, 21)[:, None] * 1.25 + wave[None, :] - lam
        data += flux * np.exp(-0.5 * (x / sigma) ** 2).mean(0) / (np.sqrt(2 * np.pi) * sigma)
    return wave, data + 100.0 + 0.4 * (wave - 5755.0) + noise * rng.standard_normal(data.shape)


def test_line_fitting() -> None:
    print("Line fitting, on made-up spectra")
    rng = np.random.default_rng(1)
    wave, data = _fake(rng, 4000, {5754.64: 50.0, 5747.0: 20.0}, 1.1, 4.0)
    r = L.fit(wave, data, {"a": 5754.64, "b": 5747.0}, velocity=0.0, sigma=1.1, n_poly=2)
    check("mean flux of 4,000 noisy lines", r["flux"]["a"].mean(), 50.0, 0.01)
    check("and of their faint neighbours", r["flux"]["b"].mean(), 20.0, 0.02)
    check("scatter equals the stated error", r["flux"]["a"].std() / r["err"]["a"].mean(), 1.0, 0.06)
    total = L.line_sum(wave, data, 5754.64, 5.0, ((5738, 5743), (5761, 5773)), velocity=0.0)
    wave, data = _fake(rng, 4000, {5754.64: 50.0}, 1.4, 4.0)
    total = L.line_sum(wave, data, 5754.64, 6.0, ((5738, 5747), (5762, 5773)), velocity=0.0)
    check("the direct sum does not care about the width", total.mean(), 50.0, 0.02)

    # smoothing must not change a ratio of two maps
    y, x = np.mgrid[0:60, 0:60]
    bright = 100 * np.exp(-((x - 30) ** 2 + (y - 30) ** 2) / 300.0)
    maps = {"a": 0.02 * bright + 0.05 * rng.standard_normal(bright.shape), "b": bright}
    m, e, width = M.adaptive(maps, {"a": np.full(bright.shape, 0.05), "b": 0.01 * bright},
                             {"a": 20.0})
    ok = np.isfinite(m["a"])
    check("a ratio survives the smoothing", np.median(m["a"][ok] / m["b"][ok]), 0.02, 0.01)
    check_true("smoothed no more than needed", np.nanmin(m["a"] / e["a"]) >= 20.0
               and width[30, 30] < np.nanmax(width), f"widths {np.nanmin(width)}-{np.nanmax(width)}")


def test_mixtures() -> None:
    print("Mixed gas")
    r = X.read(9000.0, 1.0, 4000.0)
    for key in ("T[O III]", "T[S III]", "T[N II]", "T(He I)", "T(Paschen jump)"):
        check(f"uniform gas of 9,000 K: {key}", r[key], 9000.0, 0.005, "K")
    check("uniform gas has no oxygen discrepancy", r["ADF"], 1.0, 0.005)
    r = X.read(*X.fluctuating(9000.0, 0.04), 3000.0)
    # Peimbert (1967): T(4363/5007) = T0 [1 + (90800/T0 - 3) t2/2]
    check("small spread of temperature: Peimbert's formula for [O III]", r["T[O III]"],
          9000 * (1 + 0.5 * (90800 / 9000 - 3) * 0.04), 0.03, "K")
    two = X.two_gases(10000.0, 1500.0, 0.10, 100.0, 1.0, 4000.0)
    check_true("a little cold rich gas: oxygen discrepancy, but hot [O III]",
               two["ADF"] > 5 and abs(two["T[O III]"] / 1e4 - 1) < 0.01,
               f"ADF {two['ADF']:.1f}, T[O III] {two['T[O III]']:.0f} K")


# --- 3. Real spectra against other telescopes ---------------------------------------------------------

def test_ngc7009() -> None:
    print("NGC 7009")
    import ngc7009 as N
    c, m = N.combined(), N.physics()
    r = np.hypot(c["east"], c["north"])
    bright = (c["Hb"] > 1e5) & (r > 3)
    check("[O III] 5007/4959", np.nanmedian((c["[O III] 5007"] / c["[O III] 4959"])[bright]), 2.98,
          0.02)
    faint = (c["Hb"] < 8e4) & (c["Hb"] > 3e4)
    check("the same where the long exposure is used", np.nanmedian(
        (c["[O III] 5007"] / c["[O III] 4959"])[faint]), 2.98, 0.02)
    check("dust in the outer parts = dust on the way (Walsh et al. 2016)",
          np.nanmedian(m["c"][(r > 20) & (r < 28)]), 0.13, 0.03, absolute=True)
    field = (np.abs(c["east"]) < 5.7) & (c["north"] > -1.3) & (c["north"] < 6.0) & (r > 1.5)
    check("oxygen discrepancy in the field of Tsamis et al. (2008)", np.nanmean(m["ADF"][field]),
          Lit.TSAMIS["ADF 4649"], 0.15)
    check("density in their field, from [Ar IV]", np.nanmean(m["n[Ar IV]"][field]),
          Lit.TSAMIS["n[Ar IV]"][0], 0.15, "cm-3")


def test_two_years() -> None:
    print("NGC 7009, spectra of 2014 against those of 2016")
    import ngc7009 as N
    a, b = N.physics(mode="nom"), N.physics()
    for key, tol in (("T[N II]", 0.03), ("T[S III]", 0.03), ("n[Cl III]", 0.05), ("c", 0.15)):
        r = [np.hypot(q["east"], q["north"]) for q in (a, b)]
        got, want = (float(np.nanmedian(q[key][(d > N.SHELL[0]) & (d < N.SHELL[1])]))
                     for q, d in zip((a, b), r))
        check(f"{key} in the bright shell", got, want, tol)


def test_orion_muse() -> None:
    print("Orion with MUSE")
    import orion as O
    m, g, bad = O.lines(), O.gas(), O.stars()
    ok = ~bad & (m["Hb"] > np.nanmedian(m["Hb"]))
    ratio = lambda a, b: float(np.nanmedian((m[a] / m[b])[ok]))                 # noqa: E731
    check("[O III] 5007/4959", ratio("[O III] 5007", "[O III] 4959"), 2.98, 0.03)
    check("[N II] 6584/6548", ratio("[N II] 6584", "[N II] 6548"), 3.05, 0.05)
    check("dust: our map minus that of Weilbacher et al. (2015)",
          np.nanmedian((g["c"] - O.published("c"))[~bad]), 0.0, 0.02, absolute=True)
    q = O.water_in_the_air()["P9"]
    check("water vapour leaves P9 alone: slowest over fastest gas", q[0] / q[-1], 1.0, 0.015)
    q = O.slit(Lit.ESTEBAN_OFFSET, Lit.ESTEBAN_SIZE)
    check("H alpha / H beta as observed in the slit of Esteban et al. (2004)",
          q["lines"]["Ha"] / q["lines"]["Hb"], Lit.ESTEBAN["Ha"][0] / 100, 0.05)
    value, error, _ = Lit.ESTEBAN_GAS["T[N II]"]
    check("T[N II] there, as published", q["T[N II]"], value, 2 * error / value, "K")
    light = O.esteban_light()
    for key in ("T[N II]", "T[S III]"):
        check(f"{key} there, from their raw lines and our sums", q[key], light[key], 0.03, "K")
    q = O.whole()
    check_true("the whole field adds up", all(np.isfinite(q[k]) for k in ("T[N II]", "T[S III]", "c")),
               f"T[N II] {q['T[N II]']:.0f} K, {q['pixels']:,} pixels")


def test_orion_fibres() -> None:
    print("Orion with fibres")
    import ppak as K
    q = K.slit(Lit.ESTEBAN_OFFSET, Lit.ESTEBAN_SIZE)
    check("T[O III] in the slit of Esteban et al. (2004)", q["T[O III]"],
          Lit.ESTEBAN_GAS["T[O III]"][0], 0.03, "K")
    import orion as O
    check("T[O III] there, from their raw lines and our sums", q["T[O III]"],
          O.esteban_light()["T[O III]"], 0.03, "K")
    check("positions: median offset of the stars from Gaia (arcsec)",
          np.hypot(*np.median(K.star_offsets(), 0)), 0.0, 0.6, absolute=True)
    # The fibres' colours are off (see COLOUR), but the same line ratio next door must agree
    m, f = O.lines(), K._measured()
    seen = {k: O._in_fibres(m[k], f["east"], f["north"]) for k in ("Ha", "[N II] 6584", "Hb")}
    ok = ~f["star"] & np.isfinite(seen["Hb"])
    check("[N II] 6584 / H alpha, fibres against MUSE", np.median(
        (f["[N II] 6584"] / f["Ha"])[ok]) / np.median((seen["[N II] 6584"] / seen["Ha"])[ok]), 1.0,
        0.06)
    check("H alpha / H beta, MUSE over fibres: the factor in ppak.COLOUR", np.median(
        (seen["Ha"] / seen["Hb"] * f["Hb"] / f["Ha"])[ok]), K.COLOUR, 0.01)


def test_hubble_slits() -> None:
    print("Orion, four slits of Hubble")
    import hubble_slits as H
    off = [q["mean"] / q["published"][0] for q in H.unevenness().values()]
    check("points read from the drawings: worst mean temperature over the paper's",
          max(off, key=lambda v: abs(v - 1)), 1.0, 0.015)
    r, *moved = zip(*(q["brightness: correlation, moved along and across (arcsec)"]
                      for q in H.against_muse().values()))
    check_true("the brightness along the slits follows our map",
               min(r) > 0.9 and np.abs(moved).max() < 0.6,
               f"correlation above {min(r):.2f}, moved by up to {np.abs(moved).max():.1f} arcsec")
    power = {ion: q["power"] for ion, q in H.jumps().items()}
    check_true("their jumps grow where the nebula is faint, like read-out noise (power -2)",
               all(abs(v + 2) < 2 * e and v < -4 * e for v, e in power.values()),
               ", ".join(f"{ion}: {v:.2f} +- {e:.2f}" for ion, (v, e) in power.items()))
    part, error = H.summary()["real part of the jumps, all slits"]
    check_true("MUSE sees nothing of those jumps", error < 0.12 and abs(part) < 2 * error,
               f"real part {part:.2f} +- {error:.2f}")
    # Three made-up visits that share 60% of the sky: structure of 600 K under noise of 450 K
    rng = np.random.default_rng(3)
    trio = (np.sqrt(0.6) * rng.normal(size=20000) + np.sqrt(0.4) * rng.normal(size=(3, 20000))) * 600
    trio += rng.normal(0, 450, trio.shape)
    check("typical scatter of three made-up visits (K)", H.between_visits(450, 600),
          np.median(np.std(trio, axis=0, ddof=1)), 0.03)
    # A made-up slit: waves of 6 arcsec with t2 = 0.004 under noise of t2 = 0.012
    rng, x = np.random.default_rng(4), np.arange(4000) * H.TILE
    real = np.sqrt(2 * 0.004) * np.sin(2 * np.pi * x / 6.0)
    seen = real + rng.normal(0, np.sqrt(0.012), len(x))
    check("neighbours share what is real: t2 of a made-up slit",
          H._shared(x, seen, seen, np.ones(len(x)), 1)[0], 0.004 * np.cos(2 * np.pi * 0.5 / 6), 0.15)


def test_discs() -> None:
    print("Evaporating discs in Orion")
    import proplyd as Q
    p = Q.light()
    check("density of proplyd 177-341 at 9,000 K (Mesa-Delgado et al. 2012)",
          np.log10(p["density for 8,000, 9,000, 10,000 K"][1]),
          np.log10(Lit.MESA_DELGADO["density of proplyd 177-341"]), 0.2, absolute=True)
    q = Q.density_trend()
    for name, (ours, published) in q["ours and published"].items():
        check(f"density of disc {name} from its own light in the mosaic", np.log10(ours),
              np.log10(published), 0.2, absolute=True)
    check("densities from radio waves over ours: scatter of the factor (dex)",
          q["radio over ours"]["scatter (dex)"], 0.0, 0.15, absolute=True)
    q = Q.discs()["stars without a disc"]
    check_true("stars without a disc do not look hot", q["hotter than 95% of random places"] <= 2,
               f"{q['hotter than 95% of random places']} of {q['tested']}")


def test_ring() -> None:
    print("The Ring")
    import ring as R
    for pos in (1, 2):
        lines = R.jwst_lines(pos)
        got = lines["[S III] 0.953"][0] / lines["[S III] 0.907"][0]
        check(f"[S III] 9531/9069 at position {pos}", got, 2.47, 0.06)
        h = R.hydrogen_check(lines, 9500.0, 500.0)
        check(f"seven hydrogen lines, 1.0-12.4 micron, position {pos}: the worst over theory",
              max(h.values(), key=lambda v: abs(np.log(v))), 1.0, 0.15)
    q = R.rings()
    ok = (q["r"] > 4) & (q["r"] < 28)
    check("T[O III] by distance from the star over O'Dell et al. (2013)",
          np.median(q["T[O III]"][0][ok] / R.odell(q["r"][ok])), 1.0, 0.03)


# --- 4. Mistakes made once ------------------------------------------------------------------------------

def test_old_mistakes() -> None:
    print("Mistakes made once")
    # The reddening formula for H alpha was applied to Paschen lines
    f = float(A.reddening(9229.0, 3.1))
    check_true("P9 is dimmed far less than H alpha", f < float(A.reddening(6562.8, 3.1)) - 0.2,
               f"f = {f:.3f}")
    # Sulphur's fine-structure levels were read in the wrong order for odd J
    s3 = A.ion("S3")
    check("the [S III] line of 18.7 micron", s3.wavelength(3, 2, air=False) / 1e4, 18.71, 0.001,
          "um")
    check("[S III] 9069 in air", s3.wavelength(4, 2), 9068.6, 1e-4, "A")
    # A width learned from cut-off lines makes faint lines too strong
    import ngc7009 as N
    check_true("line widths are not learned where the line saturates",
               N.SATURATES["5007"] < N.SATURATES["ha"] < N.SATURATES["4959"])
    # The lamps' mercury line under [O III] 4363 has to look like mercury
    import ppak as K
    check("mercury lamps: 4358 over 5461", float(K.lines()["mercury ratio"]), 1.2, 0.25)
    # A line that falls into a gap of the spectrum must not get a wild value
    wave = np.arange(5735.0, 5775.0, 1.25)
    data = np.random.default_rng(2).normal(100.0, 1.0, (1, len(wave)))
    data[0, 8:20] = np.nan
    gone = L.fit(wave, data, {"a": 5754.64, "b": 5747.0}, velocity=0.0, sigma=1.1)["flux"]["a"][0]
    check_true("no value for a line inside a gap", bool(np.isnan(gone)))
    # Names of discs were decoded with the wrong right ascension once
    e, n = Lit.IONIZED_DISCS["177-341W"]
    check("disc 177-341: right ascension from its name (seconds)",
          16.46 + e / 15.0 / np.cos(np.radians(5.39)), 17.7, 0.05, "s", absolute=True)


# --- 5. The page people read ----------------------------------------------------------------------------

def test_readme() -> None:
    page = Path(__file__).resolve().parent / "README.md"
    if not (C.RESULTS_PATH.exists() and page.exists()):
        return
    print("README.md against results.json")
    said, results = " ".join(page.read_text(encoding="utf-8").split()), json.loads(C.RESULTS_PATH.read_text())
    for place, part in readme_numbers.PARTS.items():
        passages = part(results)
        lost = [p for p in passages if p not in said]
        check_true(f"numbers of {place}: {len(passages)} passages", not lost,
                   "not in README.md: " + " / ".join(lost) if lost else "")
    check_true("the number of checks", f"runs {len(RESULTS) + 1} checks" in said,
               f"{len(RESULTS) + 1} in all")


def main(argv=None) -> int:
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    for name, test in list(globals().items()):
        if name.startswith("test_") and callable(test):
            test()
    failed = [label for label, ok, _ in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(failed)} of {len(RESULTS)} checks passed.")
    for label in failed:
        print("  FAILED:", label)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
