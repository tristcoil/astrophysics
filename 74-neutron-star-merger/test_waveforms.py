"""Self-checks for the TaylorF2 waveform, against formulas with known answers.

Run with ``python test_waveforms.py``. No data and no LALSuite: every check
compares the code with a textbook expression (Newtonian chirp, the 1PN and
tail coefficients, the leading tidal term, the restricted amplitude) or with
an identity the code must satisfy (stationary phase, mass round trips). The
term-by-term comparison with LALSimulation itself is crosscheck_lal.py, which
needs a separate LALSuite install; these checks run anywhere.

What they guard against: a wrong power of pi or eta in a coefficient, a sign
slip in the tidal term, Lambda-tilde weights that do not match the phase they
are meant to summarise, an amplitude off by sqrt(2). Each would still give a
plausible-looking chirp.
"""

from __future__ import annotations

import sys

import numpy as np

import waveforms as wf

FAILURES: list[str] = []
RNG = np.random.default_rng(170817)


def check(label: str, got: float, expected: float, tol: float, unit: str = "",
          absolute: bool = False) -> None:
    """Assert ``got`` is within ``tol`` of ``expected`` (fractional unless ``absolute``)."""
    err = abs(got - expected) if absolute else (
        abs(got - expected) / abs(expected) if expected else abs(got))
    ok = err <= tol
    if not ok:
        FAILURES.append(label)
    how = f"+/-{tol:g} {unit}" if absolute else f"tol {tol * 100:g}%"
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label:<56} {got:>12.6g} vs {expected:>12.6g} {unit:<4} ({how})")


def truth(label: str, condition: bool) -> None:
    if not condition:
        FAILURES.append(label)
    print(f"  [{'ok  ' if condition else 'FAIL'}] {label}")


def main() -> int:
    m1, m2 = 1.46, 1.27                      # a GW170817-like pair (detector frame, Msun)
    mc, eta = wf.mchirp_eta(m1, m2)
    m = m1 + m2
    print("Masses")
    a, b = wf.masses_from_mchirp_eta(mc, eta)
    check("m1 back from (Mc, eta)", float(a), m1, 1e-12)
    check("m2 back from (Mc, eta)", float(b), m2, 1e-12)
    a, b = wf.masses_from_mchirp_q(mc, m2 / m1)
    check("m1 back from (Mc, q)", float(a), m1, 1e-12)
    check("chirp mass = eta^(3/5) M", float(mc), float(eta ** 0.6 * m), 1e-14)
    check("f_ISCO = 4397 Hz x (Msun / M), for 2.8 Msun", float(wf.f_isco(2.8)), 4397.0 / 2.8, 1e-4, "Hz")

    print("Phase coefficients (Psi = 3/(128 eta v^5) sum a_k v^k)")
    pfa = 3.0 / (128.0 * eta)
    ca, cb = wf.phasing_coefficients(m1, m2, tidal_order=0)
    check("Newtonian term a_0", ca[0], pfa, 1e-14)
    check("1PN term a_2 = 3715/756 + 55 eta / 9", ca[2] / pfa, 3715 / 756 + 55 * eta / 9, 1e-14)
    check("1.5PN tail term a_3 = -16 pi", ca[3] / pfa, -16 * np.pi, 1e-14)
    check("no 0.5PN term", ca[1], 0.0, 1e-30, absolute=True)
    truth("log terms only at 2.5PN and 3PN (k = 5, 6)", set(np.nonzero(cb)[0]) <= {5, 6})

    print("Tides: the 5PN term is -(39/2) Lambda-tilde, whatever the masses")
    for _ in range(3):
        q1, q2 = RNG.uniform(1.0, 2.0, 2)
        l1, l2 = RNG.uniform(0, 2000, 2)
        e_ = q1 * q2 / (q1 + q2) ** 2
        a5, _b = wf.phasing_coefficients(q1, q2, lam1=l1, lam2=l2, pn_order=0, tidal_order=10)
        lt = wf.lambda_tilde(q1, q2, l1, l2)
        check(f"a_10 / pfa, m = ({q1:.2f}, {q2:.2f})", a5[10] / (3 / (128 * e_)), -19.5 * float(lt), 1e-12)
    check("Lambda-tilde = Lambda for equal masses and Lambdas", float(wf.lambda_tilde(1.4, 1.4, 400, 400)), 400.0,
          1e-14)
    lt_a = wf.lambda_tilde(m1, m2, 300, 0) + wf.lambda_tilde(m1, m2, 0, 500)
    check("Lambda-tilde is linear in (Lambda1, Lambda2)", float(wf.lambda_tilde(m1, m2, 300, 500)), float(lt_a),
          1e-14)

    print("Newtonian chirp")
    f = np.geomspace(20, 1000, 50)
    tmc = float(mc) * wf.MTSUN_SI
    psi0 = wf.phase(np.array([100.0]), m1, m2, pn_order=0, tidal_order=0)[0]
    check("Psi_0(f) = (3/128) (pi G Mc f / c^3)^(-5/3), at 100 Hz",
          float(psi0), 3 / 128 * (np.pi * tmc * 100) ** (-5 / 3), 1e-12)
    tau0 = wf.time_to_merger(f, m1, m2, pn_order=0, tidal_order=0)
    tau_formula = 5 / 256 * tmc ** (-5 / 3) * (np.pi * f) ** (-8 / 3)
    check("time to merger, 0PN, worst over 20 Hz-1 kHz", float(np.max(np.abs(tau0 / tau_formula - 1))), 0.0,
          1e-12, absolute=True)
    t24 = float(wf.time_to_merger(24.0, m1, m2))
    check("full TaylorF2 time from 24 Hz to merger (~100 s, PRL)", t24, 100.0, 0.08, "s")

    print("Stationary phase: t(f) = -(1/2 pi) dPsi/df")
    fs = np.geomspace(30, 800, 7)
    h = 1e-4 * fs
    dpsi = (wf.phase(fs + h, m1, m2, 0.02, -0.01, 300, 500)
            - wf.phase(fs - h, m1, m2, 0.02, -0.01, 300, 500)) / (2 * h)
    tt = wf.time_to_merger(fs, m1, m2, 0.02, -0.01, 300, 500)
    check("analytic vs numerical derivative, worst of 7", float(np.max(np.abs(-dpsi / (2 * np.pi) / tt - 1))), 0.0,
          1e-6, absolute=True)

    print("Amplitude and polarizations")
    d = 40.0
    amp = wf.amplitude(100.0, m1, m2, d)
    textbook = (np.sqrt(5 / 24) * np.pi ** (-2 / 3) * tmc ** (5 / 6) * 100.0 ** (-7 / 6)
                * wf.C_SI / (d * wf.MPC_SI))
    check("|h(f)| = sqrt(5/24) pi^(-2/3) Mc^(5/6) f^(-7/6) c / D", float(amp), float(textbook), 1e-12)
    cos_i = -0.8
    ff = np.array([50.0, 200.0, 2000.0])
    hp, hc = wf.polarizations(ff, m1, m2, distance_mpc=d, cos_iota=cos_i)
    check("|h+| = (1 + cos^2 i) / 2 x amplitude", abs(hp[0]), (1 + cos_i ** 2) / 2 * float(wf.amplitude(50.0, m1, m2, d)),
          1e-12)
    check("hx / h+ = -i cos(i) / ((1 + cos^2 i) / 2): phase", float(np.angle(hc[1] / hp[1])),
          -np.pi / 2 * np.sign(cos_i), 1e-12, "rad", absolute=True)
    check("hx / h+: magnitude", abs(hc[1] / hp[1]), abs(cos_i) / ((1 + cos_i ** 2) / 2), 1e-12)
    truth("waveform is zero above f_ISCO (2 kHz here)", hp[2] == 0 and hc[2] == 0)

    print("Cycles in band")
    f_hi = float(wf.f_isco(m))
    n0 = wf.gw_cycles(24.0, f_hi, m1, m2, pn_order=0, tidal_order=0)
    newton = lambda f_: (tmc * np.pi * f_) ** (-5 / 3) / (32 * np.pi)
    check("Newtonian cycles 24 Hz-ISCO = [(pi Mc f)^(-5/3) / 32 pi] difference", n0, newton(24.0) - newton(f_hi),
          1e-9)
    n = wf.gw_cycles(24.0, f_hi, m1, m2)
    truth(f"full TaylorF2: {n:.0f} cycles from 24 Hz to ISCO, within 5% of Newtonian ({n0:.0f})",
          abs(n / n0 - 1) < 0.05)

    print()
    if FAILURES:
        print(f"{len(FAILURES)} CHECK(S) FAILED: {', '.join(FAILURES)}")
        return 1
    print("All waveform checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
