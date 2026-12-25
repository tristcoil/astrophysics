// The arithmetic of the B9 explorer page: a port of eclipse.py (two limb-darkened spheres on a Kepler
// orbit) and a small least-squares fitter. No page code here; explorer.py runs this file under node
// against the Python functions.
(function (root) {
  "use strict";
  const PI = Math.PI, TAU = 2 * PI;
  const GM_SUN = 1.3271244e20, R_SUN = 6.957e8, C = 299792458, DAY = 86400;

  // Gauss-Legendre nodes, moved to theta in [0, pi]
  const N = 48, CT = new Float64Array(N), ST = new Float64Array(N), WT = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    let x = Math.cos(PI * (i + 0.75) / (N + 0.5)), dp = 1;
    for (let it = 0; it < 100; it++) {
      let p0 = 1, p1 = x;
      for (let k = 2; k <= N; k++) { const p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; }
      dp = N * (x * p1 - p0) / (x * x - 1);
      const d = p1 / dp;
      x -= d;
      if (Math.abs(d) < 1e-15) break;
    }
    const th = 0.5 * PI * (x + 1);
    CT[i] = Math.cos(th); ST[i] = Math.sin(th); WT[i] = 0.5 * PI * 2 / ((1 - x * x) * dp * dp);
  }

  // --- one star behind another; limb darkening I = 1 - c (1 - mu^al) ---------------------------------
  function fluxWithin(r, c, al) {
    const m2 = Math.max(0, 1 - r * r), m = Math.sqrt(m2);
    return TAU * ((1 - c) * (1 - m2) / 2 + c * (1 - m2 * Math.pow(m, al)) / (al + 2));
  }
  /** Share of a star's light (radius 1) hidden by a dark disc of radius p at distance z. */
  function lost(z, p, c, al) {
    if (z >= 1 + p) return 0;
    const total = fluxWithin(1, c, al);
    let full = 0;
    if (z < p) {
      const rIn = p - z;
      if (rIn >= 1) return 1;
      full = fluxWithin(rIn, c, al);
    }
    const lo = Math.abs(z - p), hi = Math.min(1, z + p);
    if (hi <= lo) return full / total;
    const m = 0.5 * (hi + lo), h = 0.5 * (hi - lo), zz = z * z - p * p;
    let part = 0;
    for (let k = 0; k < N; k++) {
      const r = m - h * CT[k], q = (r * r + zz) / (2 * r * z);
      const kap = q >= 1 ? 0 : q <= -1 ? PI : Math.acos(q);
      const mu = Math.sqrt(Math.max(0, 1 - r * r));
      part += WT[k] * h * ST[k] * 2 * kap * r * (1 - c * (1 - Math.pow(mu, al)));
    }
    return (full + part) / total;
  }
  /** Share of a disc's area (radius rBack) covered by a disc of radius rFront at distance d. */
  function hidden(d, rFront, rBack) { return lost(d / rBack, rFront / rBack, 0, 1); }

  // --- orbit -------------------------------------------------------------------------------------------
  function kepler(M, e) {
    M = (((M + PI) % TAU) + TAU) % TAU - PI;
    let E = e < 0.8 ? M + e * Math.sin(M) : (M > 0 ? PI : -PI);
    for (let i = 0; i < 60; i++) {
      const d = (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E));
      E -= d;
      if (Math.abs(d) < 1e-14) break;
    }
    return E;
  }
  /** [squared distance on the sky, sin(nu + omega), true distance], in units of a. */
  function place(M, e, w, si2) {
    const E = kepler(M, e), cE = Math.cos(E), sE = Math.sin(E), d = 1 - e * cE;
    const cnu = (cE - e) / d, snu = Math.sqrt(1 - e * e) * sE / d;
    const s = snu * Math.cos(w) + cnu * Math.sin(w);
    return [d * d * (1 - si2 * s * s), s, d, cnu * Math.cos(w) - snu * Math.sin(w)];
  }
  /** Mean anomaly of the smallest distance on the sky: which = 1 primary, 2 secondary eclipse. */
  function midM(e, w, inc, which) {
    const nu = (which === 1 ? 0.5 * PI : 1.5 * PI) - w;
    const E = 2 * Math.atan2(Math.sqrt(1 - e) * Math.sin(nu / 2), Math.sqrt(1 + e) * Math.cos(nu / 2));
    let M = E - e * Math.sin(E);
    const s2 = Math.sin(inc) ** 2, h = 1e-4;
    for (let i = 0; i < 12; i++) {
      const f0 = place(M - h, e, w, s2)[0], f1 = place(M, e, w, s2)[0], f2 = place(M + h, e, w, s2)[0];
      const curv = (f0 - 2 * f1 + f2) / (h * h);
      if (curv <= 0) break;
      const step = (f2 - f0) / (2 * h) / curv;
      M -= step;
      if (Math.abs(step) < 1e-12) break;
    }
    return M;
  }
  function lightTime(K1, K2, e, inc) { return (K2 - K1) * 1e3 * Math.sqrt(1 - e * e) / Math.sin(inc) / C; }
  /** Days from a primary to the next secondary mid-eclipse. */
  function interval(P, e, w, inc, ltt) {
    const s2 = Math.sin(inc) ** 2, m = [1, 2].map(k => {
      const M = midM(e, w, inc, k), q = place(M, e, w, s2);
      return M - ltt * q[2] * q[1] * Math.sin(inc);
    });
    return ((((m[1] - m[0]) % TAU) + TAU) % TAU) / TAU * P;
  }
  /** Brightness (1 outside eclipse) at times dt (days) from mid-eclipse. p: r1, r2, inc, e, w, light2,
   *  ld = [c1, al1, c2, al2], ltt; P in days. */
  function eclipse(dt, P, p, which) {
    const n = TAU / P, si = Math.sin(p.inc), s2 = si * si, ltt = p.ltt || 0;
    const M0 = midM(p.e, p.w, p.inc, which), q0 = place(M0, p.e, p.w, s2), Mt = M0 - ltt * q0[2] * q0[1] * si;
    return dt.map(t => {
      let M = Mt + n * t;
      if (ltt) { const q = place(M, p.e, p.w, s2); M += ltt * q[2] * q[1] * si; }
      const q = place(M, p.e, p.w, s2), z = Math.sqrt(Math.max(q[0], 0));
      return q[1] > 0 ? 1 - (1 - p.light2) * lost(z / p.r1, p.r2 / p.r1, p.ld[0], p.ld[1])
                      : 1 - p.light2 * lost(z / p.r2, p.r1 / p.r2, p.ld[2], p.ld[3]);
    });
  }
  /** Speed pattern at phases (0 = primary mid-eclipse): V1 = K1 f, V2 = -K2 f. */
  function pattern(phase, e, w, inc) {
    const M0 = midM(e, w, inc, 1);
    return phase.map(x => { const q = place(M0 + TAU * x, e, w, 1); return q[3] + e * Math.cos(w); });
  }
  /** Star 1 as seen from star 2, in units of a: right, up, away from us. */
  function position(phase, e, w, inc) {
    const q = place(midM(e, w, inc, 1) + TAU * phase, e, w, 1);
    return [q[2] * q[3], q[2] * q[1] * Math.cos(inc), q[2] * q[1] * Math.sin(inc)];
  }
  /** Minutes for which the back star is completely hidden (0 if never). */
  function totality(P, p, which) {
    const back = which === 1 ? p.r1 : p.r2, front = which === 1 ? p.r2 : p.r1;
    if (front <= back) return 0;
    const M0 = midM(p.e, p.w, p.inc, which), s2 = Math.sin(p.inc) ** 2, gap = (front - back) ** 2;
    const inside = x => place(M0 + x, p.e, p.w, s2)[0] < gap;
    if (!inside(0)) return 0;
    let sum = 0;
    for (const sgn of [-1, 1]) {
      let lo = 0, hi = 0.3;
      for (let i = 0; i < 50; i++) { const m = 0.5 * (lo + hi); if (inside(sgn * m)) lo = m; else hi = m; }
      sum += lo;
    }
    return sum / TAU * P * 1440;
  }

  // --- masses and radii ----------------------------------------------------------------------------------
  function weigh(P, K1, K2, e, inc, r1, r2) {
    const T = P * DAY, k1 = K1 * 1e3, k2 = K2 * 1e3, q = 1 - e * e, si = Math.sin(inc);
    const a = T * (k1 + k2) * Math.sqrt(q) / (TAU * si);
    const f = T * (k1 + k2) ** 2 * Math.pow(q, 1.5) / (TAU * si ** 3) / GM_SUN;
    return { M1: f * k2, M2: f * k1, a: a / R_SUN, R1: r1 * a / R_SUN, R2: r2 * a / R_SUN };
  }

  // --- least squares ------------------------------------------------------------------------------------------
  // The eight numbers the reader can move. x = [r1 + r2, r2/r1, cos i, e cos w, e sin w, light2, K1, K2]
  const NAMES = ["rsum", "k", "cosi", "ecosw", "esinw", "light2", "K1", "K2"];
  const SIZE = [1e-3, 2e-2, 1e-3, 2e-3, 2e-3, 5e-3, 0.1, 0.1];
  function toVector(p) {
    return [p.r1 + p.r2, p.r2 / p.r1, Math.cos(p.inc), p.e * Math.cos(p.w), p.e * Math.sin(p.w), p.light2, p.K1, p.K2];
  }
  function fromVector(x, ld) {
    const r1 = x[0] / (1 + x[1]), e = Math.hypot(x[3], x[4]);
    const p = { r1, r2: x[0] - r1, inc: Math.acos(Math.min(1, Math.abs(x[2]))), e, w: Math.atan2(x[4], x[3]), light2: x[5],
                K1: x[6], K2: x[7], ld };
    p.ltt = lightTime(p.K1, p.K2, p.e, p.inc);
    return p;
  }
  function allowed(x) {
    return x[0] > 0.02 && x[0] < 0.3 && x[1] > 0.3 && x[1] < 5 && Math.hypot(x[3], x[4]) < 0.8 && x[5] > 0.02 && x[5] < 0.98
      && Math.abs(x[2]) < 0.2 && x[6] > 5 && x[7] > 5;
  }
  /** Differences measured - model, in units of the errors. The eclipses are where they are seen:
   *  hours count from the primary; the secondary's place tests e cos w. */
  function residuals(p, d) {
    const out = [], gap = (interval(d.P, p.e, p.w, p.inc, p.ltt) - d.gap) * 24;
    const a = eclipse(d.h1.map(h => h / 24), d.P, p, 1), b = eclipse(d.h2.map(h => (h - gap) / 24), d.P, p, 2);
    for (let i = 0; i < a.length; i++) out.push((d.f1[i] - a[i]) / d.ef);
    for (let i = 0; i < b.length; i++) out.push((d.f2[i] - b[i]) / d.ef);
    const f = pattern(d.phase, p.e, p.w, p.inc);
    for (let i = 0; i < f.length; i++) { out.push((d.v1[i] - p.K1 * f[i]) / d.ev); out.push((d.v2[i] + p.K2 * f[i]) / d.ev); }
    return out;
  }
  const norm2 = r => { let s = 0; for (const v of r) s += v * v; return s; };
  function solve(A, b) {                               // Gaussian elimination with pivoting
    const n = b.length, M = A.map((r, i) => r.concat(b[i]));
    for (let i = 0; i < n; i++) {
      let k = i;
      for (let j = i + 1; j < n; j++) if (Math.abs(M[j][i]) > Math.abs(M[k][i])) k = j;
      [M[i], M[k]] = [M[k], M[i]];
      for (let j = i + 1; j < n; j++) { const f = M[j][i] / M[i][i]; for (let l = i; l <= n; l++) M[j][l] -= f * M[i][l]; }
    }
    const x = new Array(n);
    for (let i = n - 1; i >= 0; i--) { let s = M[i][n]; for (let l = i + 1; l < n; l++) s -= M[i][l] * x[l]; x[i] = s / M[i][i]; }
    return x;
  }
  /** One Levenberg-Marquardt step. state: {x, lam, chi2}; returns the next state (done = converged). */
  function fitStep(state, d, ld) {
    const f = x => residuals(fromVector(x, ld), d), x = state.x, r0 = f(x), c0 = norm2(r0), J = [];
    for (let i = 0; i < x.length; i++) {
      const h = 0.02 * SIZE[i], a = x.slice(), b = x.slice();
      a[i] += h; b[i] -= h;
      const ra = f(a), rb = f(b);
      J.push(ra.map((v, k) => (v - rb[k]) / (2 * h) * SIZE[i]));
    }
    const A = J.map(p => J.map(q => { let s = 0; for (let k = 0; k < p.length; k++) s += p[k] * q[k]; return s; }));
    const g = J.map(p => { let s = 0; for (let k = 0; k < p.length; k++) s -= p[k] * r0[k]; return s; });
    let lam = state.lam;
    for (let t = 0; t < 14; t++) {
      const B = A.map((row, i) => row.map((v, j) => i === j ? v * (1 + lam) + 1e-9 : v));
      const s = solve(B, g), y = x.map((v, i) => v + s[i] * SIZE[i]);
      if (allowed(y)) {
        const c = norm2(f(y));
        if (c < c0) return { x: y, lam: Math.max(lam / 6, 1e-9), chi2: c, done: c0 - c < 1e-6 * c0 };
      }
      lam *= 5;
    }
    return { x, lam, chi2: c0, done: true };
  }
  /** The whole fit: first the speeds alone settle the orbit, then everything together. Returns the path. */
  function fit(p, d, limit) {
    const ld = p.ld, path = [];
    // the shape of the velocity curves fixes e, w, K1, K2 whatever the light curve says
    let v = { x: toVector(p), lam: 1e-2 };
    const only = { ...d, ef: 1e9 };
    for (let i = 0; i < 25; i++) {
      v = fitStep(v, only, ld);
      path.push(v.x);
      if (v.done) break;
    }
    // sizes and tilt: start from whichever of a few guesses fits best
    let best = null;
    for (const rs of [v.x[0], 0.085, 0.1, 0.115]) for (const k of [v.x[1], 1.3, 1.7, 2.1]) for (const ci of [v.x[2], 0.01, 0.028]) {
      const x = v.x.slice();
      x[0] = rs; x[1] = k; x[2] = ci;
      for (const l2 of [v.x[5], 0.57]) { x[5] = l2; const c = norm2(residuals(fromVector(x, ld), d)); if (!best || c < best.chi2) best = { x: x.slice(), chi2: c, lam: 1e-2 }; }
    }
    const descend = s => {
      const way = [s.x];
      for (let i = 0; i < (limit || 60); i++) { s = fitStep(s, d, ld); way.push(s.x); if (s.done) break; }
      return { way, x: s.x, chi2: s.chi2 };
    };
    let r = descend(best);
    if (r.chi2 > 10 * d.phase.length * 6) {            // stuck in a wrong valley (the wrong star larger): try the other one
      const x = v.x.slice();
      x[0] = 0.1; x[1] = 1.7; x[2] = 0.02; x[5] = 0.57;
      const q = descend({ x, lam: 1e-2 });
      if (q.chi2 < r.chi2) r = q;
    }
    return { path: path.concat(r.way), x: r.x, chi2: r.chi2 };
  }

  // --- tables ----------------------------------------------------------------------------------------------------
  function interp(xs, ys, x) {
    if (x <= xs[0]) return ys[0];
    let lo = 0, hi = xs.length - 1;
    if (x >= xs[hi]) return ys[hi];
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (xs[m] <= x) lo = m; else hi = m; }
    return ys[lo] + (ys[hi] - ys[lo]) * (x - xs[lo]) / (xs[hi] - xs[lo]);
  }
  /** Interpolation in the logarithms of both columns. */
  function interpLog(xs, ys, x) { return Math.exp(interp(xs.map(Math.log), ys.map(Math.log), Math.log(x))); }

  const Core = { lost, hidden, kepler, midM, lightTime, interval, eclipse, pattern, position, totality, weigh, NAMES, toVector,
                 fromVector, residuals, norm2, fitStep, fit, interp, interpLog };
  if (typeof module !== "undefined" && module.exports) module.exports = Core;
  root.Core = Core;
})(typeof window !== "undefined" ? window : globalThis);
