// The physics of the I13 explorer page: a line-by-line port of minmass.cones and
// minmass.minimum, of alternatives._required / relaxation_time / maxwell_tail, and of
// the interpolations the page needs. explorer.py runs this file under node and checks
// every function against the Python modules; the page inlines it unchanged.
(function (root) {
  "use strict";

  const G = 4.300917270e-3;                 // pc (km/s)^2 / Msun (config.G_PC)
  const K = 4.740470463533348;              // km/s per (mas/yr x kpc) (config.KMS_PER_MASYR_KPC)
  const ARCSEC_PER_RAD = 206264.80624709636;
  const T_UNIT_YR = 3.0856775814913673e13 / (365.25 * 86400.0);   // 1 pc/(km/s) in years
  const PLUMMER_RH = 1.0 / Math.sqrt(Math.pow(2.0, 2.0 / 3.0) - 1.0);  // half-mass radius / a

  /** Speed on the sky (km/s) of a star with total proper motion mu (mas/yr) at dist (kpc). */
  function speed(mu, dist) { return K * mu * dist; }

  /**
   * The least mass each star asks for, if the black hole (or a Plummer sphere of scale
   * a pc; a = 0 is a point) sits at (x, y) arcsec east/north of the AvdM10 centre:
   *   M_i > (v_i^2 - vesc^2) sqrt(r_i^2 + a^2) / 2G      (H24's condition; vesc = 0: bound alone)
   */
  function cones(stars, x, y, vesc, dist, a) {
    const pc = dist * 1e3 / ARCSEC_PER_RAD;
    const out = new Array(stars.length);
    for (let i = 0; i < stars.length; i++) {
      const s = stars[i];
      const v = K * s.mu * dist;
      const r = Math.hypot(x - s.xi, y - s.eta) * pc;
      const reff = a > 0 ? Math.sqrt(r * r + a * a) : r;
      out[i] = Math.max(v * v - vesc * vesc, 0.0) * reff / (2 * G);
    }
    return out;
  }

  /** The highest cone at (x, y): the mass that binds every star from there. */
  function need(stars, x, y, vesc, dist, a) {
    const c = cones(stars, x, y, vesc, dist, a);
    let m = 0;
    for (const v of c) if (v > m) m = v;
    return m;
  }

  /** Nelder-Mead in 2D (scipy's defaults: reflection 1, expansion 2, contraction 0.5, shrink 0.5). */
  function nelderMead(f, x0, step, tol, maxIter) {
    let simplex = [x0.slice(), [x0[0] + step, x0[1]], [x0[0], x0[1] + step]];
    let vals = simplex.map(f);
    for (let it = 0; it < maxIter; it++) {
      const order = [0, 1, 2].sort((i, j) => vals[i] - vals[j]);
      simplex = order.map(i => simplex[i]);
      vals = order.map(i => vals[i]);
      const spread = Math.max(Math.abs(simplex[1][0] - simplex[0][0]), Math.abs(simplex[2][0] - simplex[0][0]),
                              Math.abs(simplex[1][1] - simplex[0][1]), Math.abs(simplex[2][1] - simplex[0][1]));
      if (spread < tol && Math.abs(vals[2] - vals[0]) < Math.max(1e-9, 1e-9 * Math.abs(vals[0]))) break;
      const c = [(simplex[0][0] + simplex[1][0]) / 2, (simplex[0][1] + simplex[1][1]) / 2];
      const xr = [c[0] + (c[0] - simplex[2][0]), c[1] + (c[1] - simplex[2][1])];
      const fr = f(xr);
      if (fr < vals[0]) {
        const xe = [c[0] + 2 * (c[0] - simplex[2][0]), c[1] + 2 * (c[1] - simplex[2][1])];
        const fe = f(xe);
        if (fe < fr) { simplex[2] = xe; vals[2] = fe; } else { simplex[2] = xr; vals[2] = fr; }
      } else if (fr < vals[1]) {
        simplex[2] = xr; vals[2] = fr;
      } else {
        const outside = fr < vals[2];
        const xc = outside ? [c[0] + 0.5 * (xr[0] - c[0]), c[1] + 0.5 * (xr[1] - c[1])]
                           : [c[0] + 0.5 * (simplex[2][0] - c[0]), c[1] + 0.5 * (simplex[2][1] - c[1])];
        const fc = f(xc);
        if (fc < (outside ? fr : vals[2])) { simplex[2] = xc; vals[2] = fc; }
        else {
          for (let k = 1; k < 3; k++) {
            simplex[k] = [simplex[0][0] + 0.5 * (simplex[k][0] - simplex[0][0]),
                          simplex[0][1] + 0.5 * (simplex[k][1] - simplex[0][1])];
            vals[k] = f(simplex[k]);
          }
        }
      }
    }
    const i = vals[0] <= vals[1] && vals[0] <= vals[2] ? 0 : (vals[1] <= vals[2] ? 1 : 2);
    return { x: simplex[i], f: vals[i] };
  }

  /**
   * The minimax point: where the highest cone is lowest. A 161 x 161 grid over the
   * stars' box +-1", then Nelder-Mead from the best node (as minmass.minimum).
   */
  function lightest(stars, vesc, dist, a) {
    if (!stars.length) return { mass: 0, x: 0, y: 0, binding: null };
    const xs = stars.map(s => s.xi), ys = stars.map(s => s.eta);
    const x0 = Math.min(...xs) - 1, x1 = Math.max(...xs) + 1;
    const y0 = Math.min(...ys) - 1, y1 = Math.max(...ys) + 1;
    const n = 161;
    let best = [Infinity, 0, 0];
    for (let i = 0; i < n; i++) {
      const x = x0 + (x1 - x0) * i / (n - 1);
      for (let j = 0; j < n; j++) {
        const y = y0 + (y1 - y0) * j / (n - 1);
        const m = need(stars, x, y, vesc, dist, a);
        if (m < best[0]) best = [m, x, y];
      }
    }
    const f = p => need(stars, p[0], p[1], vesc, dist, a);
    // the minimum sits on a kink where two cones meet; a simplex can stall in that
    // V-shaped valley, so restart it with shrinking steps from the best point so far
    let res = { x: [best[1], best[2]], f: best[0] };
    for (const step of [0.05, 0.01, 0.002, 4e-4, 1e-4]) {
      const r = nelderMead(f, res.x, step, 1e-8, 4000);
      if (r.f <= res.f) res = r;
    }
    const c = cones(stars, res.x[0], res.x[1], vesc, dist, a);
    let k = 0;
    for (let i = 1; i < c.length; i++) if (c[i] > c[k]) k = i;
    // the minimum is where two or three cones meet: name every star within 0.1% of the top
    const binders = stars.filter((s, i) => c[i] >= c[k] * (1 - 1e-3) && c[i] > 0).map(s => s.name);
    return { mass: res.f, x: res.x[0], y: res.x[1], binding: stars[k].name,
             binders: binders.length ? binders : [stars[k].name] };
  }

  /** "A", "A and C", "A, C and F". */
  function listNames(names) {
    return names.length < 2 ? names.join("") : names.slice(0, -1).join(", ") + " and " + names[names.length - 1];
  }

  /** Fraction of a Maxwellian (1D dispersion 1) faster than x (twice the RMS speed: 0.0074). */
  function maxwellTail(x) {
    if (x === undefined) x = 2 * Math.sqrt(3);
    return erfc(x / Math.SQRT2) + Math.sqrt(2 / Math.PI) * x * Math.exp(-x * x / 2);
  }

  /** erfc to ~1e-15 (continued fraction for large x, series for small). */
  function erfc(x) {
    if (x < 0) return 2 - erfc(-x);
    if (x < 2.5) {           // erf series
      let sum = x, term = x, n = 0;
      while (Math.abs(term) > 1e-17 * Math.abs(sum)) {
        n += 1;
        term *= -x * x / n;
        sum += term / (2 * n + 1);
      }
      return 1 - 2 / Math.sqrt(Math.PI) * sum;
    }
    // Lentz continued fraction for erfc
    let f = x, C = x, D = 0, tiny = 1e-300;
    for (let i = 1; i < 300; i++) {
      const an = i / 2;
      D = x + an * D; if (Math.abs(D) < tiny) D = tiny; D = 1 / D;
      C = x + an / C; if (Math.abs(C) < tiny) C = tiny;
      const delta = C * D; f *= delta;
      if (Math.abs(delta - 1) < 1e-16) break;
    }
    return Math.exp(-x * x) / (f * Math.sqrt(Math.PI));
  }

  /** Spitzer's half-mass relaxation time (yr) of N = mTotal/mEach equal masses (gamma = 0.11). */
  function relaxationTime(mTotal, mEach, rHalfPc, gamma) {
    if (gamma === undefined) gamma = 0.11;
    const n = mTotal / mEach;
    const t = 0.138 * Math.sqrt(n) * Math.pow(rHalfPc, 1.5) / (Math.sqrt(mEach * G) * Math.log(gamma * n));
    return t * T_UNIT_YR;
  }

  /** Lifetimes of a Plummer cluster of mass m (Msun), scale a (pc), made of remnants of mass mEach. */
  function lifetimes(m, a, mEach) {
    const trh = relaxationTime(m, mEach, PLUMMER_RH * a);
    return { n: m / mEach, t_rh_yr: trh, t_cc_yr: 15 * trh, t_evap_yr: trh / maxwellTail() };
  }

  /** Linear interpolation of y(x) on a sorted grid, clamped at the ends. */
  function interp(x, xs, ys) {
    if (x <= xs[0]) return ys[0];
    if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
    let i = 1;
    while (xs[i] < x) i++;
    const t = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
    return ys[i - 1] + t * (ys[i] - ys[i - 1]);
  }

  /**
   * The Jeans 3-sigma limit on a compact component of scale a pc (jeans.compact_plane):
   * interpolated in log a between the tabulated scales (a = 0 is the point mass).
   */
  function jeansLimit(a, table) {
    const aa = table.a_pc, lim = table.limit;
    if (a <= aa[1]) {            // between the point and the first finite scale: linear in a
      return interp(a, [0, aa[1]], [lim[0], lim[1]]);
    }
    const la = aa.slice(1).map(Math.log), ll = lim.slice(1).map(Math.log);
    return Math.exp(interp(Math.log(a), la, ll));
  }

  /** Delta chi^2 of a black hole of mass m in a Jeans family (rows of m_bh, chi2), log-interpolated. */
  function deltaChi2(m, fam) {
    const ms = fam.m_bh, cs = fam.dchi2;
    if (m <= 0) return cs[0];
    if (m <= ms[1]) return interp(m, [0, ms[1]], [cs[0], cs[1]]);
    return interp(Math.log(m), ms.slice(1).map(Math.log), cs.slice(1));
  }

  /**
   * A least mass m is a lower limit: any heavier hole holds the stars too. The smallest
   * Delta chi^2 a Jeans family gives to a mass at or above m (its minimum is at fam.best).
   */
  function deltaChi2Above(m, fam) {
    return m <= fam.best ? 0 : deltaChi2(m, fam);
  }

  const api = { G, K, T_UNIT_YR, PLUMMER_RH, speed, cones, need, lightest, listNames, nelderMead, maxwellTail,
                erfc, relaxationTime, lifetimes, interp, jeansLimit, deltaChi2, deltaChi2Above };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.Core = api;
})(typeof window !== "undefined" ? window : globalThis);
