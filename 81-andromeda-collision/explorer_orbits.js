// The orbit engine of the interactive page: a line-by-line port of halos.py (NFW parameters),
// the Galactocentric step of coords.py and the integrator of orbits.py (Sawala et al. 2025's
// model: Plummer-softened point masses, Chandrasekhar dynamical friction shared between the two
// haloes of a pair, a merger when two centres come within 20 kpc). explorer.py checks it under
// node against the Python engine on identical initial conditions.
//
// Runs three ways: as a Web Worker (the page), as a node module (the check), or plain script.

const ENGINE = (() => {
  "use strict";
  // halos.py, colossus' Planck 2018 cosmology
  const RHO_CRIT0_H2 = 2.77536627245708e2, G_COLOSSUS = 4.300917270038e-6, H = 0.6766, XMAX = 2.16258;
  const mu = (x) => Math.log(1 + x) - x / (1 + x);

  function nfw(m1e10, c) {
    const m = m1e10 * 1.0e10 * H;
    const r200h = Math.pow(m * 3.0 / 4.0 / Math.PI / (200.0 * RHO_CRIT0_H2), 1.0 / 3.0);
    const rsh = r200h / c;
    const rhos = m / (4.0 * Math.PI * rsh ** 3 * mu(c));
    const rmaxh = XMAX * rsh;
    const mmax = 4.0 * Math.PI * rhos * rsh ** 3 * mu(XMAX);
    return { rs: rsh / H, r200: r200h / H, vmax: Math.sqrt(G_COLOSSUS * mmax / rmaxh) };
  }

  // coords.py: x_gc = A x_icrs + offset, v_gc = A v_icrs + v_sun (A, offset, v_sun from Python)
  function toGalactocentric(frame, ra, dec, dmod, pmra, pmdec, vr) {
    const D = Math.PI / 180, d = Math.pow(10, dmod / 5 + 1) / 1000;
    const ca = Math.cos(ra * D), sa = Math.sin(ra * D), cd = Math.cos(dec * D), sd = Math.sin(dec * D);
    const rh = [cd * ca, cd * sa, sd], er = [-sa, ca, 0], ed = [-sd * ca, -sd * sa, cd];
    const k = frame.masyr_kms * 1e-3 * d;
    const x = [0, 1, 2].map((i) => d * rh[i]);
    const v = [0, 1, 2].map((i) => vr * rh[i] + k * pmra * er[i] + k * pmdec * ed[i]);
    const A = frame.A;
    const xg = [0, 1, 2].map((i) => A[i][0] * x[0] + A[i][1] * x[1] + A[i][2] * x[2] + frame.offset[i]);
    const vg = [0, 1, 2].map((i) => A[i][0] * v[0] + A[i][1] * v[1] + A[i][2] * v[2] + frame.vsun[i]);
    return [xg, vg];
  }

  // truncated normal at +-clip sigma from a seeded generator (mulberry32 + Box-Muller)
  function rng(seed) {
    let a = seed >>> 0, spare = null;
    const u = () => {
      a = (a + 0x6D2B79F5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
    const normal = () => {
      if (spare !== null) { const s = spare; spare = null; return s; }
      let x, y, r;
      do { x = 2 * u() - 1; y = 2 * u() - 1; r = x * x + y * y; } while (r >= 1 || r === 0);
      const f = Math.sqrt(-2 * Math.log(r) / r);
      spare = y * f;
      return x * f;
    };
    return { u, trunc: (clip) => { let z; do { z = normal(); } while (Math.abs(z) > clip); return z; } };
  }

  // one realisation's initial conditions from sampled observables (inputs.py names)
  function initialConditions(frame, sky, bodies, s) {
    const n = bodies.length, pos = [], vel = [], mass = [], conc = [], rs = [], r200 = [], vmax = [];
    for (const g of bodies) {
      if (g === "MW") { pos.push([0, 0, 0]); vel.push([0, 0, 0]); }
      else {
        const [x, v] = toGalactocentric(frame, sky[g][0], sky[g][1], s["dmod_" + g], s["pm_ra_cosdec_" + g],
          s["pm_dec_" + g], s["vr_" + g]);
        pos.push(x); vel.push(v);
      }
      const h = nfw(s["m_" + g], s["c_" + g]);
      mass.push(s["m_" + g]); conc.push(s["c_" + g]); rs.push(h.rs); r200.push(h.r200); vmax.push(h.vmax);
    }
    return { n, pos, vel, mass, conc, rs, r200, vmax };
  }

  function sample(priors, order, n, seed, clip) {
    // one stream per parameter, as Sawala et al. seed numpy per parameter
    const out = [];
    for (let i = 0; i < n; i++) out.push({});
    order.forEach((name, k) => {
      const r = rng(seed * 1000 + k + 1), [m, sg] = priors[name];
      for (let i = 0; i < n; i++) out[i][name] = m + sg * r.trunc(clip);
    });
    return out;
  }

  // orbits.py _gravity (Plummer) and _friction (proportional), same operation order
  function gravity(pos, mass, n, G, eps2, acc) {
    for (let i = 0; i < n; i++) {
      let ax = 0, ay = 0, az = 0;
      for (let j = 0; j < n; j++) {
        const dx = pos[j][0] - pos[i][0], dy = pos[j][1] - pos[i][1], dz = pos[j][2] - pos[i][2];
        const inv = (dx * dx + dy * dy + dz * dz + eps2) ** (-1.5);
        ax += (G * (dx * inv)) * mass[j];
        ay += (G * (dy * inv)) * mass[j];
        az += (G * (dz * inv)) * mass[j];
      }
      acc[i][0] = ax; acc[i][1] = ay; acc[i][2] = az;
    }
  }

  function friction(ic, pos, vel, mass, n, G, P, fric) {
    for (let i = 0; i < n; i++) { fric[i][0] = 0; fric[i][1] = 0; fric[i][2] = 0; }
    if (P.df === "none") return;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        if (i === j || !(mass[i] > 0 && mass[j] > 0 && mass[j] > mass[i])) continue;
        const drx = pos[i][0] - pos[j][0], dry = pos[i][1] - pos[j][1], drz = pos[i][2] - pos[j][2];
        const r = Math.max(P.r_clip, Math.sqrt(drx * drx + dry * dry + drz * drz));
        if (!(r < ic.r200[j])) continue;
        const dvx = vel[i][0] - vel[j][0], dvy = vel[i][1] - vel[j][1], dvz = vel[i][2] - vel[j][2];
        const v = Math.sqrt(dvx * dvx + dvy * dvy + dvz * dvz);
        const rsj = ic.rs[j];
        const rho = mass[j] / (4.0 * Math.PI * mu(ic.conc[j]) * r * (r + rsj) * (r + rsj));
        const x = r / rsj;
        const sig = ic.vmax[j] * 1.4393 * x ** 0.354 / (1.0 + 1.1756 * x ** 0.725);
        const y = v / (Math.sqrt(2.0) * sig);
        const integral = erf(y) - 2.0 * y / Math.sqrt(Math.PI) * Math.exp(-y * y);
        const epsSat = ic.rs[i] > 8.0 ? 2.2 * ic.rs[i] - 14 : 0.45 * ic.rs[i];
        let lnl = Math.log(r / epsSat);
        if (P.lnl_floor && lnl < 0) lnl = 0;
        const fm = 4.0 * Math.PI * G ** 2 * lnl * mass[i] * rho * integral / Math.max(v, P.v_clip) ** 3 * P.df_scale;
        const mij = mass[i] + mass[j];
        fric[i][0] -= dvx * fm * mass[j] / mij; fric[i][1] -= dvy * fm * mass[j] / mij; fric[i][2] -= dvz * fm * mass[j] / mij;
        fric[j][0] += dvx * fm * mass[i] / mij; fric[j][1] += dvy * fm * mass[i] / mij; fric[j][2] += dvz * fm * mass[i] / mij;
      }
    }
  }

  // erf: a port of fdlibm's s_erf.c (as in glibc), so friction matches the Python engine
  const erx = 8.45062911510467529297e-01, efx8 = 1.02703333676410069053e+00,
    pp = [1.28379167095512558561e-01, -3.25042107247001499370e-01, -2.84817495755985104766e-02, -5.77027029648944159157e-03, -2.37630166566501626084e-05],
    qq = [3.97917223959155352819e-01, 6.50222499887672944485e-02, 5.08130628187576562776e-03, 1.32494738004321644526e-04, -3.96022827877536812320e-06],
    pa = [-2.36211856075265944077e-03, 4.14856118683748331666e-01, -3.72207876035701323847e-01, 3.18346619901161753674e-01, -1.10894694282396677476e-01, 3.54783043256182359371e-02, -2.16637559486879084300e-03],
    qa = [1.06420880400844228286e-01, 5.40397917702171048937e-01, 7.18286544141962662868e-02, 1.26171219808761642112e-01, 1.36370839120290507362e-02, 1.19844998467991074170e-02],
    ra = [-9.86494403484714822705e-03, -6.93858572707181764372e-01, -1.05586262253232909814e+01, -6.23753324503260060396e+01, -1.62396669462573470355e+02, -1.84605092906711035994e+02, -8.12874355063065934246e+01, -9.81432934416914548592e+00],
    sa = [1.96512716674392571292e+01, 1.37657754143519042600e+02, 4.34565877475229228821e+02, 6.45387271733267880336e+02, 4.29008140027567833386e+02, 1.08635005541779435134e+02, 6.57024977031928170135e+00, -6.04244152148580987438e-02],
    rb = [-9.86494292470009928597e-03, -7.99283237680523006574e-01, -1.77579549177547519889e+01, -1.60636384855821916062e+02, -6.37566443368389627722e+02, -1.02509513161107724954e+03, -4.83519191608651397019e+02],
    sb = [3.03380607434824582924e+01, 3.25792512996573918826e+02, 1.53672958608443695994e+03, 3.19985821950859553908e+03, 2.55305040643316442583e+03, 4.74528541206955367215e+02, -2.24409524465858183362e+01];
  const f64 = new Float64Array(1), u32 = new Uint32Array(f64.buffer);
  function erf(x) {
    if (!isFinite(x)) return isNaN(x) ? x : (x > 0 ? 1 : -1);
    const sign = x < 0 ? -1 : 1, ax = Math.abs(x);
    if (ax < 0.84375) {
      if (ax < 3.7252902984e-09) return x + efx8 / 8 * x;   // 2^-28
      const z = x * x;
      const r = pp[0] + z * (pp[1] + z * (pp[2] + z * (pp[3] + z * pp[4])));
      const s = 1 + z * (qq[0] + z * (qq[1] + z * (qq[2] + z * (qq[3] + z * qq[4]))));
      return x + x * (r / s);
    }
    if (ax < 1.25) {
      const s = ax - 1;
      const P = pa[0] + s * (pa[1] + s * (pa[2] + s * (pa[3] + s * (pa[4] + s * (pa[5] + s * pa[6])))));
      const Q = 1 + s * (qa[0] + s * (qa[1] + s * (qa[2] + s * (qa[3] + s * (qa[4] + s * qa[5])))));
      return sign * (erx + P / Q);
    }
    if (ax >= 6) return sign * (1 - 1e-300);
    const s = 1 / (ax * ax);
    let R, S;
    if (ax < 1 / 0.35) {
      R = ra[0] + s * (ra[1] + s * (ra[2] + s * (ra[3] + s * (ra[4] + s * (ra[5] + s * (ra[6] + s * ra[7]))))));
      S = 1 + s * (sa[0] + s * (sa[1] + s * (sa[2] + s * (sa[3] + s * (sa[4] + s * (sa[5] + s * (sa[6] + s * sa[7])))))));
    } else {
      R = rb[0] + s * (rb[1] + s * (rb[2] + s * (rb[3] + s * (rb[4] + s * (rb[5] + s * rb[6])))));
      S = 1 + s * (sb[0] + s * (sb[1] + s * (sb[2] + s * (sb[3] + s * (sb[4] + s * (sb[5] + s * sb[6]))))));
    }
    f64[0] = ax; u32[0] = 0;                                    // z = ax with the low word cleared
    const z = f64[0];
    const r = Math.exp(-z * z - 0.5625) * Math.exp((z - ax) * (z + ax) + R / S);
    return sign * (1 - r / ax);
  }

  // orbits.py integrate_many for one realisation; returns who absorbed whom and when, plus
  // the positions every `every` steps (NaN once absorbed)
  function integrate(ic, P, every) {
    const n = ic.n, G = P.G, dt = P.dt, nt = P.nt, eps2 = P.softening * P.softening;
    const pos = ic.pos.map((p) => p.slice()), vel = ic.vel.map((v) => v.slice()), mass = ic.mass.slice();
    const acc = pos.map(() => [0, 0, 0]), fric = pos.map(() => [0, 0, 0]);
    const rmStep = new Array(n).fill(-1), rmInto = new Array(n).fill(-1);
    const nf = every > 0 ? Math.floor(nt / every) + 1 : 0, traj = every > 0 ? new Float64Array(nf * n * 3) : null;
    gravity(pos, mass, n, G, eps2, acc);
    friction(ic, pos, vel, mass, n, G, P, fric);
    let msum = 0;
    for (let a = 0; a < n; a++) msum += mass[a];
    for (let k = 0; k < 3; k++) {
      let pv = 0;
      for (let a = 0; a < n; a++) pv += mass[a] * vel[a][k];
      const vc = (pv / n) / (msum / n);
      for (let a = 0; a < n; a++) vel[a][k] -= vc;
    }
    const save = (f) => { for (let a = 0; a < n; a++) for (let k = 0; k < 3; k++) traj[(f * n + a) * 3 + k] = mass[a] > 0 ? pos[a][k] : NaN; };
    if (traj) save(0);
    const ex = [];
    for (let a = 0; a < n; a++) ex.push(a);
    for (let i = 0; i < nt; i++) {
      for (let a = 0; a < n; a++) {
        for (let k = 0; k < 3; k++) vel[a][k] += (acc[a][k] + fric[a][k]) * dt / 2.0;
        for (let k = 0; k < 3; k++) pos[a][k] += vel[a][k] * dt;
      }
      gravity(pos, mass, n, G, eps2, acc);
      friction(ic, pos, vel, mass, n, G, P, fric);
      for (let a = 0; a < n; a++) for (let k = 0; k < 3; k++) vel[a][k] += (acc[a][k] + fric[a][k]) * dt / 2.0;
      // the merger check walks the list while it shrinks, as Python's list iterator does
      let oi = 0, merged = false;
      while (oi < ex.length) {
        const l = ex[oi++];
        let ii = 0;
        while (ii < ex.length) {
          const m = ex[ii++];
          if (l > m) {
            const dd = Math.sqrt((pos[l][0] - pos[m][0]) ** 2 + (pos[l][1] - pos[m][1]) ** 2 + (pos[l][2] - pos[m][2]) ** 2);
            if (dd < P.merge_r) {
              const [remove, keep] = mass[l] > mass[m] ? [m, l] : [l, m];
              const q = ex.indexOf(remove);
              if (q >= 0) {
                ex.splice(q, 1);
                const mk = mass[keep], mr = mass[remove];
                for (let k = 0; k < 3; k++) {
                  pos[keep][k] = (mk * pos[keep][k] + mr * pos[remove][k]) / (mk + mr);
                  vel[keep][k] = (mk * vel[keep][k] + mr * vel[remove][k]) / (mk + mr);
                }
                mass[keep] = mk + mr; mass[remove] = 0;
                rmStep[remove] = i; rmInto[remove] = keep; merged = true;
              }
            }
          }
        }
      }
      if (P.refresh && merged) { gravity(pos, mass, n, G, eps2, acc); friction(ic, pos, vel, mass, n, G, P, fric); }
      if (traj && (i + 1) % every === 0) save((i + 1) / every);
    }
    return { rmStep, rmInto, traj, nf };
  }

  // the step at which galaxies a and b (or what absorbed them) became one; -1 if never
  function mergerStep(rmStep, rmInto, a, b) {
    const chain = (i) => { const seq = [[i, -1]]; while (rmStep[i] >= 0) { seq.push([rmInto[i], rmStep[i]]); i = rmInto[i]; } return seq; };
    let best = -1;
    for (const [na, sa_] of chain(a)) for (const [nb, sb_] of chain(b)) if (na === nb) {
      const st = Math.max(sa_, sb_);
      if (st >= 0 && (best < 0 || st < best)) best = st;
    }
    return best;
  }

  return { nfw, toGalactocentric, rng, sample, initialConditions, integrate, mergerStep, erf };
})();

if (typeof module !== "undefined" && module.exports) module.exports = ENGINE;

// as a Web Worker: run a batch and stream each realisation back
if (typeof self !== "undefined" && typeof importScripts === "function") {
  self.onmessage = (e) => {
    const { job, frame, sky, bodies, priors, order, n, seed, clip, physics, every } = e.data;
    const samples = ENGINE.sample(priors, order, n, seed, clip);
    const iMW = bodies.indexOf("MW"), i31 = bodies.indexOf("M31");
    for (let s = 0; s < n; s++) {
      const ic = ENGINE.initialConditions(frame, sky, bodies, samples[s]);
      const out = ENGINE.integrate(ic, physics, every);
      const step = ENGINE.mergerStep(out.rmStep, out.rmInto, iMW, i31);
      self.postMessage({ job, s, step, traj: out.traj, nf: out.nf, ic: { pos: ic.pos, vel: ic.vel, mass: ic.mass } },
        [out.traj.buffer]);
    }
    self.postMessage({ job, done: true });
  };
}
