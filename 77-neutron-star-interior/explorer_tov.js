/* TOV solver for the explorer page: a line-by-line port of eos.py (the
   four-parameter piecewise polytrope of Read et al. 2009 on the SLy crust fit)
   and tov.py (Lindblom's pseudo-enthalpy form of the TOV equations, carrying the
   tidal perturbation, Hartle's frame dragging and the baryon mass).
   explorer.py inlines this file into the page and checks it against Python
   with node (explorer.verify), so the page computes the same stars the
   analysis does. Units: G = c = 1 with lengths in km. */
"use strict";
const TOV = (() => {
  const PI = Math.PI;
  const G_CGS = 6.6743e-8, C_CGS = 2.99792458e10, GM_SUN_CGS = 1.3271244e26;
  const RHO_TO_KM = G_CGS / C_CGS ** 2 * 1e10;  // g/cm^3 -> km^-2
  const P_TO_KM = G_CGS / C_CGS ** 4 * 1e10;    // dyn/cm^2 -> km^-2
  const MSUN_KM = GM_SUN_CGS / C_CGS ** 2 / 1e5;
  const RHO1 = 10 ** 14.7, RHO2 = 10 ** 15.0;   // dividing densities, g/cm^3
  // SLy crust fit (Read et al. Table II with LALSuite's digits), cgs
  const CRUST_RHO = [0.0, 2.44033979e7, 3.78358138e11, 2.62780487e12];
  const CRUST_K = [6.11252036792443e12, 9.54352947022931e14, 4.787640050002652e22,
                   3.593885515256112e13];
  const CRUST_G = [1.58424999, 1.28732904, 0.62223344, 1.35692395];
  const NSTATE = 7, START_FRACTION = 1e-7;
  const settings = { rhoT: 1.2616e14, corePerH: 400, ncrust: 60 };

  // --- the equation of state --------------------------------------------------------
  function pieces(logp1, g1, g2, g3) {
    const p1 = 10 ** logp1;
    const k1 = p1 / RHO1 ** g1, k2 = p1 / RHO1 ** g2, k3 = k2 * RHO2 ** (g2 - g3);
    const rho0 = (CRUST_K[3] / k1) ** (1 / (g1 - CRUST_G[3]));
    const rho = CRUST_RHO.slice(), k = CRUST_K.slice(), gam = CRUST_G.slice();
    let joined = false;
    if (CRUST_RHO[3] < rho0 && rho0 < RHO1) {
      rho.push(rho0, RHO1, RHO2); k.push(k1, k2, k3); gam.push(g1, g2, g3);
    } else {  // core polytrope misses the crust: bridge 5e12 -> 1e13 g/cm^3
      const rj1 = 5.0e12, rj2 = 1.0e13;
      const pj1 = CRUST_K[3] * rj1 ** CRUST_G[3], pj2 = k1 * rj2 ** g1;
      const gj = Math.log(pj2 / pj1) / Math.log(rj2 / rj1), kj = pj1 / rj1 ** gj;
      rho.push(rj1, rj2, RHO1, RHO2); k.push(kj, k1, k2, k3); gam.push(gj, g1, g2, g3);
      joined = true;
    }
    return { rho, k, gam, joined };
  }

  function makePP(logp1, g1, g2, g3) {
    const pc = pieces(logp1, g1, g2, g3);
    const npc = pc.gam.length, h = [], K = [], n = [], a = [], rhoKm = [];
    let aPrev = 0, nPrev = 0;
    for (let i = 0; i < npc; i++) {
      const rho = pc.rho[i] * RHO_TO_KM;
      const kk = pc.k[i] * P_TO_KM / RHO_TO_KM ** pc.gam[i];
      const ni = 1 / (pc.gam[i] - 1);
      const pi = kk * rho ** pc.gam[i];
      let ai = 0, enth = 1;
      if (i > 0) { ai = aPrev + (nPrev - ni) * pi / rho; enth = 1 + ai + (ni + 1) * pi / rho; }
      h.push(Math.log(enth)); K.push(kk); n.push(ni); a.push(ai); rhoKm.push(rho);
      aPrev = ai; nPrev = ni;
    }
    const eos = { theta: [logp1, g1, g2, g3], joined: pc.joined, rhoCgs: pc.rho, gam: pc.gam,
                  K_cgs: pc.k, h, K, n, a, rhoKm, npc, hMax: 3.0 };
    eos.breaks = h.slice(1).sort((x, y) => y - x);
    eos.hCrust = hOfRho(eos, settings.rhoT);
    return eos;
  }

  function hOfRho(eos, rhoCgs) {
    const rk = rhoCgs * RHO_TO_KM;
    let i = 0;
    for (let j = 0; j < eos.npc; j++) if (eos.rhoKm[j] <= rk) i = j;
    return Math.log(1 + eos.a[i] + (eos.n[i] + 1) * eos.K[i] * rk ** (1 / eos.n[i]));
  }

  // pressure (dyn/cm^2) at rest-mass density rho (g/cm^3), straight from the pieces
  function pOfRho(eos, rhoCgs) {
    let i = 0;
    for (let j = 0; j < eos.npc; j++) if (eos.rhoCgs[j] <= rhoCgs) i = j;
    return eos.K_cgs[i] * rhoCgs ** eos.gam[i];
  }

  // (p, epsilon, c_s^2, rho) at pseudo-enthalpy h, km^-2, written into out
  function evalEOS(eos, h, out) {
    out[0] = out[1] = out[2] = out[3] = 0;
    if (h <= 0) return out;
    let i = eos.npc - 1;
    while (i > 0 && h <= eos.h[i]) i--;
    const k = eos.K[i], n = eos.n[i], a = eos.a[i];
    const eh = Math.exp(h), num = eh - 1 - a;
    const x = num / ((n + 1) * k);
    if (x <= 0) return out;
    const rho = x ** n;
    out[0] = k * x ** (n + 1);
    out[1] = rho * (1 + a + n * eh) / (n + 1);
    out[2] = num / (n * eh);
    out[3] = rho;
    return out;
  }

  // --- one star -----------------------------------------------------------------------
  const ev = new Float64Array(4);
  function rhs(h, s, eos, ds) {
    evalEOS(eos, h, ev);
    const p = ev[0], e = ev[1], cs2 = ev[2], rho = ev[3];
    const u = s[0], w = s[1], y = s[2], om = s[3], psi = s[4], wb = s[6];
    const oneM = 1 - 2 * w * u, elam = 1 / oneM;
    const jt = Math.exp(h) * Math.sqrt(oneM);
    const du = -2 * oneM / (w + 4 * PI * p);
    ds[0] = du;
    ds[1] = du * (2 * PI * e - 1.5 * w) / u;
    const f = (1 - 4 * PI * u * (e - p)) * elam;
    const tid = cs2 > 0 ? (e + p) / cs2 : 0;
    const r2q = 4 * PI * u * elam * (5 * e + 9 * p + tid) - 6 * elam
      - 4 * elam * elam * u * u * (w + 4 * PI * p) ** 2;
    ds[2] = -(y * y + y * f + r2q) * du / (2 * u);
    ds[3] = 0.5 * psi / jt * du;
    ds[4] = du / u * (8 * PI * (e + p) * elam * jt * om - 2.5 * psi);
    ds[5] = 0.5 * u ** 1.5 * (e + p) * elam * jt * om * du;
    ds[6] = du * (2 * PI * rho * Math.sqrt(elam) - 1.5 * wb) / u;
  }

  function grid(h0, hCrust, breaks, corePerH, ncrust) {
    const hcLo = hCrust < h0 ? hCrust : h0;
    let ncore = 0;
    if (h0 > hcLo) ncore = Math.max(40, Math.floor(corePerH * (h0 - hcLo)) + 1);
    const buf = [];
    for (let i = 0; i <= ncore; i++) buf.push(h0 - (h0 - hcLo) * i / Math.max(ncore, 1));
    for (let i = 0; i < ncrust; i++) buf.push(hcLo * (1 - (i + 1) / ncrust) ** 3);
    for (const b of breaks) if (b > 0 && b < h0) buf.push(b);
    buf.sort((x, y) => y - x);
    const nodes = [buf[0]];
    for (let i = 1; i < buf.length; i++) if (!(buf[i - 1] - buf[i] < 1e-12 * h0)) nodes.push(buf[i]);
    let icrust = 0;
    if (h0 > hcLo) {
      let best = Infinity;
      nodes.forEach((v, i) => { const d = Math.abs(v - hcLo); if (d < best) { best = d; icrust = i; } });
    }
    return { nodes, icrust };
  }

  const K1 = new Float64Array(NSTATE), K2 = new Float64Array(NSTATE), K3 = new Float64Array(NSTATE),
    K4 = new Float64Array(NSTATE), TMP = new Float64Array(NSTATE);

  // M (Msun), R (km), Lambda, k2, I (km^3), M_b (Msun), crust share of I, r and m at the
  // crust-core boundary; with track, the profile r(h), m(h) at every node
  function star(eos, hc, track = false) {
    evalEOS(eos, hc, ev);
    const pc = ev[0], ec = ev[1], rhoc = ev[3];
    const dlt = START_FRACTION * hc, h0 = hc - dlt;
    const s = new Float64Array(NSTATE);
    s[0] = 3 * dlt / (2 * PI * (ec + 3 * pc));
    s[1] = 4 * PI * ec / 3;
    s[2] = 2; s[3] = 1;
    s[4] = 16 * PI / 5 * (ec + pc) * Math.exp(hc);
    s[6] = 4 * PI * rhoc / 3;
    const { nodes, icrust } = grid(h0, eos.hCrust, eos.breaks, settings.corePerH, settings.ncrust);
    let stCrust = s.slice();
    const prof = track ? { h: [nodes[0]], r: [Math.sqrt(s[0])], m: [s[1] * s[0] ** 1.5 / MSUN_KM] } : null;
    for (let i = 0; i < nodes.length - 1; i++) {
      const ha = nodes[i], hb = nodes[i + 1], dh = hb - ha;
      rhs(ha, s, eos, K1);
      for (let j = 0; j < NSTATE; j++) TMP[j] = s[j] + 0.5 * dh * K1[j];
      rhs(ha + 0.5 * dh, TMP, eos, K2);
      for (let j = 0; j < NSTATE; j++) TMP[j] = s[j] + 0.5 * dh * K2[j];
      rhs(ha + 0.5 * dh, TMP, eos, K3);
      for (let j = 0; j < NSTATE; j++) TMP[j] = s[j] + dh * K3[j];
      // k4 a hair inside the step: at a kink the lookup at hb would use the next piece
      rhs(hb - 1e-9 * dh, TMP, eos, K4);
      for (let j = 0; j < NSTATE; j++) s[j] += dh / 6 * (K1[j] + 2 * K2[j] + 2 * K3[j] + K4[j]);
      if (i + 1 === icrust) stCrust = s.slice();
      if (prof) { prof.h.push(hb); prof.r.push(Math.sqrt(s[0])); prof.m.push(s[1] * s[0] ** 1.5 / MSUN_KM); }
    }
    const [u, w, y, om, psi, iint, wb] = s;
    const rr = Math.sqrt(u), mm = w * rr ** 3, c = mm / rr;
    const es = evalEOS(eos, 1e-12, ev)[1];
    const yr = y - 4 * PI * rr ** 3 * es / mm;
    const num = 8 * c ** 5 / 5 * (1 - 2 * c) ** 2 * (2 + 2 * c * (yr - 1) - yr);
    const den = 2 * c * (6 - 3 * yr + 3 * c * (5 * yr - 8))
      + 4 * c ** 3 * (13 - 11 * yr + c * (3 * yr - 2) + 2 * c * c * (1 + yr))
      + 3 * (1 - 2 * c) ** 2 * (2 - yr + 2 * c * (yr - 1)) * Math.log(1 - 2 * c);
    const love = num / den, lam = 2 / 3 * love / c ** 5;
    const kappa = Math.sqrt(1 - 2 * c);
    const jj = psi * rr ** 5 / (6 * kappa), omega = om + 2 * jj / rr ** 3;
    let frac = 1, rt = 0, mt = 0;
    if (icrust > 0) {
      frac = (iint - stCrust[5]) / iint;
      rt = Math.sqrt(stCrust[0]);
      mt = stCrust[1] * rt ** 3;
    }
    return { hc, m: mm / MSUN_KM, r: rr, lam, k2: love, I: jj / omega, mb: wb * rr ** 3 / MSUN_KM,
             crust: frac, rt, mt: mt / MSUN_KM, prof };
  }

  // --- causality ------------------------------------------------------------------------
  // Largest h <= hHi below which c_s^2 <= cs2max everywhere: a uniform scan plus a point
  // just below every kink, where c_s^2 peaks inside each polytropic piece; then bisection.
  function maxCausalH(eos, hHi, cs2max) {
    const n = 400, pts = [];
    for (let i = 0; i < n; i++) pts.push(hHi * (i + 1) / n);
    for (const b of eos.breaks) if (b > 0 && b < hHi) pts.push(b * (1 - 1e-9));
    pts.sort((x, y) => x - y);
    let prev = 1e-6;
    for (const h of pts) {
      if (evalEOS(eos, h, ev)[2] > cs2max) {
        let lo = prev, hi = h;
        for (let k = 0; k < 50; k++) {
          const mid = 0.5 * (lo + hi);
          if (evalEOS(eos, mid, ev)[2] > cs2max) hi = mid; else lo = mid;
        }
        return lo;
      }
      prev = h;
    }
    return hHi;
  }

  function cs2Peak(eos, hHi, n = 600) {
    let best = 0;
    for (let i = 0; i < n; i++) best = Math.max(best, evalEOS(eos, 1e-4 + (hHi - 1e-4) * i / (n - 1), ev)[2]);
    for (const b of eos.breaks) if (b > 0 && b < hHi) best = Math.max(best, evalEOS(eos, b * (1 - 1e-9), ev)[2]);
    return best;
  }

  // --- a family of stars ----------------------------------------------------------------
  function geomspace(a, b, n) {
    const la = Math.log10(a), lb = Math.log10(b), step = (lb - la) / (n - 1), out = [];
    for (let i = 0; i < n; i++) out.push(10 ** (la + i * step));
    out[0] = a; out[n - 1] = b;
    return out;
  }

  // golden-section search for the maximum of f on [lo, hi]
  function maximise(f, lo, hi, tol) {
    const gr = (Math.sqrt(5) - 1) / 2;
    let a = lo, b = hi, c = b - gr * (b - a), d = a + gr * (b - a), fc = f(c), fd = f(d);
    while (b - a > tol) {
      if (fc > fd) { b = d; d = c; fd = fc; c = b - gr * (b - a); fc = f(c); }
      else { a = c; c = d; fc = fd; d = a + gr * (b - a); fd = f(d); }
    }
    return fc > fd ? c : d;
  }

  function family(eos, opts = {}) {
    const n = opts.n || 60, cs2max = opts.cs2max || 1.0;
    const hcs = geomspace(opts.hcMin || 0.03, eos.hMax, n);
    const rows = [];
    let mPrev = -1, imax = null, start = 0, rising = false;
    for (let k = 0; k < n; k++) {
      const out = star(eos, hcs[k]);
      if (!Number.isFinite(out.m)) break;
      rows.push(out);
      if (k > 0) {
        if (out.m > mPrev) rising = true;
        else if (rising) { imax = k - 1; break; }
        else start = k;
      }
      mPrev = out.m;
    }
    let hcBest;
    if (imax === null) { imax = rows.length - 1; hcBest = hcs[imax]; }
    else {
      const lo = hcs[Math.max(imax - 1, 0)], hi = hcs[Math.min(imax + 1, hcs.length - 1)];
      hcBest = maximise(x => star(eos, x).m, lo, hi, 1e-7 * hi);
    }
    const top = star(eos, hcBest);
    const keep = rows.slice(start, imax + 1);
    if (hcBest > keep[keep.length - 1].hc) keep.push(top);
    const hAc = maxCausalH(eos, Math.max(hcBest, 1e-3) * 1.0000001, cs2max);
    return { eos, stars: keep, top, mMax: top.m, hcMax: hcBest, causal: hAc >= hcBest, hAcausal: hAc,
             cs2Max: cs2Peak(eos, hcBest) };
  }

  // the star of a given mass on the stable branch (root-find in ln h_c), or null
  function atMass(fam, m, track = false) {
    const st = fam.stars;
    if (!(m >= st[0].m && m <= fam.mMax)) return null;
    let i = 0;
    while (i < st.length - 2 && st[i + 1].m < m) i++;
    let a = Math.log(st[i].hc), b = Math.log(st[i + 1].hc), fa = st[i].m - m, fb = st[i + 1].m - m;
    if (fb === 0) return track ? star(fam.eos, st[i + 1].hc, true) : st[i + 1];
    let side = 0, best = null;
    for (let it = 0; it < 60; it++) {  // Illinois regula falsi
      const x = (a * fb - b * fa) / (fb - fa);
      best = star(fam.eos, Math.exp(x), track);
      const fx = best.m - m;
      if (Math.abs(fx) < 1e-10) break;
      if (fx * fb > 0) { b = x; fb = fx; if (side === -1) fa /= 2; side = -1; }
      else { a = x; fa = fx; if (side === 1) fb /= 2; side = 1; }
    }
    return best;
  }

  // GW170817: the two masses at chirp mass mc and ratio q, and the binary's Lambda_tilde
  function lambdaTilde(fam, mc, q) {
    const m1 = mc * (1 + q) ** 0.2 * q ** -0.6, m2 = q * m1;
    const s1 = atMass(fam, m1), s2 = atMass(fam, m2);
    if (!s1 || !s2) return { m1, m2, lt: NaN };
    const mt = m1 + m2;
    const lt = 16 / 13 * ((m1 + 12 * m2) * m1 ** 4 * s1.lam + (m2 + 12 * m1) * m2 ** 4 * s2.lam) / mt ** 5;
    return { m1, m2, lt, l1: s1.lam, l2: s2.lam };
  }

  return { makePP, evalEOS, hOfRho, pOfRho, star, family, atMass, lambdaTilde, maxCausalH, cs2Peak,
           settings, MSUN_KM, RHO_TO_KM, P_TO_KM, RHO1, RHO2 };
})();
if (typeof module !== "undefined") module.exports = TOV;
