"""Write figures/population_explorer.html: the merger population as an offline, interactive page.

One self-contained file (no external scripts or fonts). Three views of the 265
mergers with posterior samples (m1-m2 plane, chirp mass vs distance with the
detection horizons, effective spin vs primary mass), run filters and search,
hover or tap for an event's numbers, the population fits (merger rate per unit
primary mass) with a readout, and a sortable table of every event.

Colours follow the static figures: binary black holes blue, mergers with a
component below 3 Msun orange, our GWTC-4.0 fit aqua (named in words), the LVK's
results ink. Blue, orange and aqua pass the dataviz checks in both themes.
"""

from __future__ import annotations

import json
import math

import numpy as np

import analysis
import catalogue
import config as cfg

OUT = cfg.FIGURE_DIR / "population_explorer.html"


def _r(x, nd=3):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return None
    return round(float(x), nd)


def build_data() -> dict:
    s = catalogue.pe_summary()
    informed = analysis._load("informed_GWTC-5.0")      # the fitted population as the prior
    by_name = {}
    if informed:
        c = informed[1]
        by_name = {n: ([_r(v, 2) for v in m], _r(p, 2))
                   for n, m, p in zip(c["names"], c["m1"], c["p_m1_gap"])}
    events = []
    for _, r in s.iterrows():
        m1_pop, gap_pop = by_name.get(r["name"], (None, None))
        events.append({
            "n": r["gwosc_name"], "full": r["name"], "run": r["run"], "cat": r["catalog"],
            "label": r["label"], "bbh": bool(r["in_gwtc5_bbh"]),
            "m1": [_r(r["m1"], 2), _r(r["m1_p05"], 2), _r(r["m1_p95"], 2)],
            "m2": [_r(r["m2"], 2), _r(r["m2_p05"], 2), _r(r["m2_p95"], 2)],
            "mc": [_r(r["mc"], 2), _r(r["mc_p05"], 2), _r(r["mc_p95"], 2)],
            "q": [_r(r["q"]), _r(r["q_p05"]), _r(r["q_p95"])],
            "chi": [_r(r["chi_eff"]), _r(r["chi_eff_p05"]), _r(r["chi_eff_p95"])],
            "dl": [_r(r["dl"], 0), _r(r["dl_p05"], 0), _r(r["dl_p95"], 0)],
            "z": [_r(r["z"]), _r(r["z_p05"]), _r(r["z_p95"])],
            "mf": [_r(r["mf"], 1), _r(r["mf_p05"], 1), _r(r["mf_p95"], 1)],
            "gapLo": _r(max(r["p_m1_lower_gap"], r["p_m2_lower_gap"]), 2),
            "gapHi": _r(r["p_m1_pisn_gap"], 2), "m1p": m1_pop, "gapHiP": gap_pop,
        })
    pop = {"sets": []}
    keep = None
    for key, label, colour in (("ours_GWTC-5.0", "This project, GWTC-5.0 (259 BBHs)", "gw"),
                               ("lvk_GWTC-4.0", "LVK samples, GWTC-4.0 (153 BBHs)", "lvk"),
                               ("ours_GWTC-4.0", "This project, GWTC-4.0 (same 153)", "alt")):
        got = analysis._load(key)
        if not got:
            continue
        c = got[1]
        m = c["m_grid"]
        if keep is None:
            keep = np.unique(np.round(np.linspace(0, m.size - 1, 180)).astype(int))
            pop["m"] = [_r(v, 3) for v in m[keep]]
        pop["sets"].append({"key": colour, "label": label,
                            "med": [_r(v, 6) for v in c["dRdm1_median"][keep]],
                            "lo": [_r(v, 6) for v in c["dRdm1_p05"][keep]],
                            "hi": [_r(v, 6) for v in c["dRdm1_p95"][keep]]})
    hz = analysis._load("horizons_GWTC-5.0")
    horizons = {}
    if hz:
        c = hz[1]
        mc = c["mc_mid"]
        for key, curve in (("O1", "horizon_HL_O1"), ("O3a", "horizon_HL_O3a"),
                           ("O4b", "horizon_HL_O4b"), ("O4b, whole run", "horizon_O4b")):
            h = c.get(curve)
            if h is None:
                continue
            ok = np.isfinite(h) & (mc < 80)
            horizons[key] = [[_r(a, 2), _r(b, 0)] for a, b in zip(mc[ok], h[ok])]
    pops = {k: got[0] for k in ("ours_GWTC-5.0", "lvk_GWTC-4.0")
            if (got := analysis._load(k))}
    pub = analysis.gwtc5_published()

    def ci(v, scale=1.0, nd=1):
        if not v:
            return None
        return [round(v["median"] * scale, nd), round(v["p05"] * scale, nd),
                round(v["p95"] * scale, nd)]

    keys = []
    for name, src in (("This project, GWTC-5.0", pops.get("ours_GWTC-5.0")),
                      ("LVK, GWTC-5.0 (published)", pub or None),
                      ("LVK samples, GWTC-4.0", pops.get("lvk_GWTC-4.0"))):
        if not src:
            continue
        hyper = src.get("hyper", src)
        keys.append({"who": name, "rate": ci(src.get("rate_z02")),
                     "frac": ci(src.get("frac_m1_8_15"), 100, 0),
                     "alpha2": ci(hyper.get("alpha_2"), 1, 1),
                     "kappa": ci(hyper.get("kappa"), 1, 1)})
    return {"events": events, "pop": pop, "horizons": horizons, "keys": keys,
            "gaps": {"lower": list(cfg.LOWER_GAP), "pisn": list(cfg.PISN_GAP)}}


TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Merging black holes after GWTC-5.0</title>
<meta name="claude:search" content="An interactive chart of the 265 black-hole and neutron-star mergers heard by LIGO, Virgo and KAGRA up to GWTC-5.0, with each merger's masses, distance and spin. Switch between the mass plane, a distance plot with detection horizons and a spin plot, filter by observing run, search for an event, and compare population fits of the black-hole mass spectrum. Also called a stellar graveyard or gravitational-wave catalogue explorer.">
<style>
/* VOICE: a careful catalogue page, calm and exact, like an observatory's data release.
   IDEA: the catalogue plate: one big plot of every merger you can point at, its numbers beside it.
   PICTURE: the scatter of 265 mergers in the m1-m2 plane with the two mass gaps as washes.
   COLOUR and TYPE: the atlas palette (blue black holes, orange neutron-star masses, ink for
   the LVK), system sans-serif, tabular numbers.
   LAYOUT: title band, controls row, plot with a detail panel, population chart, table. */
:root{color-scheme:light dark;
 --page:light-dark(#f9f9f7,#0d0d0d);--surface:light-dark(#fcfcfb,#1a1a19);--ink:light-dark(#0b0b0b,#f0efec);
 --ink2:light-dark(#52514e,#c3c2b7);--muted:light-dark(#6f6e69,#9a9890);--grid:light-dark(#e8e7e1,#2a2a28);
 --axis:light-dark(#b9b8ad,#4a4945);--wash:light-dark(#ecebe6,#262624);--gw:light-dark(#2a78d6,#3987e5);
 --gwl:light-dark(#b7d3f6,#1f4a80);--ns:light-dark(#eb6834,#d95926);--alt:light-dark(#1baf7a,#199e70);
 --lvk:light-dark(#0b0b0b,#f0efec);--sel:light-dark(#0b0b0b,#ffffff)}
:root[data-theme=light]{color-scheme:light}:root[data-theme=dark]{color-scheme:dark}
*{box-sizing:border-box;min-width:0}
body{margin:0;background:var(--page);color:var(--ink);font:16px/1.55 system-ui,-apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;overflow-x:clip}
.band{padding:clamp(20px,3.5vw,48px) max(4vw,16px)}
.wrap{max-width:1240px;margin:0 auto}
h1{font-size:clamp(30px,4.2vw,44px);line-height:1.05;margin:0 0 10px;text-wrap:balance;letter-spacing:-0.01em}
h2{font-size:22px;line-height:1.2;margin:0 0 6px}
.lede{max-width:70ch;color:var(--ink2);margin:0}
.num{font-variant-numeric:tabular-nums;white-space:nowrap}
.controls{display:flex;flex-wrap:wrap;gap:10px 18px;align-items:center;margin:18px 0 12px}
.seg{display:inline-flex;border:1px solid var(--axis);border-radius:10px;overflow:hidden}
.seg button{all:unset;cursor:pointer;padding:10px 14px;min-height:44px;box-sizing:border-box;font-size:15px;color:var(--ink2)}
.seg button[aria-pressed=true]{background:var(--ink);color:var(--surface)}
.chips{display:flex;flex-wrap:wrap;gap:6px}
.chip{all:unset;cursor:pointer;border:1px solid var(--axis);border-radius:999px;padding:8px 13px;min-height:40px;box-sizing:border-box;font-size:14px;color:var(--ink2)}
.chip[aria-pressed=true]{border-color:var(--ink);color:var(--ink);font-weight:600}
button:focus-visible,input:focus-visible,th:focus-visible{outline:2px solid var(--gw);outline-offset:2px}
input[type=search]{font:inherit;font-size:16px;padding:9px 12px;min-height:44px;border:1px solid var(--axis);border-radius:10px;background:var(--surface);color:var(--ink);width:min(260px,100%)}
.main{display:grid;grid-template-columns:minmax(0,1fr) 320px;gap:18px;align-items:start}
.card{background:var(--surface);border:1px solid var(--grid);border-radius:14px;padding:14px}
.fig{position:relative;height:clamp(380px,56vw,600px)}
.fig>svg{position:absolute;inset:0;width:100%;height:100%;touch-action:pan-y}
.legend{display:flex;flex-wrap:wrap;gap:4px 16px;font-size:14px;color:var(--ink2);margin-top:8px}
.legend i{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:6px;vertical-align:baseline}
.legend i.line{border-radius:0;height:3px;width:18px;vertical-align:middle}
#detail h3{margin:0 0 4px;font-size:20px}
#detail dl{display:grid;grid-template-columns:8.5em 1fr;gap:4px 12px;margin:10px 0 0;font-size:15px}
#detail dt{color:var(--muted)}#detail dd{margin:0;overflow-wrap:anywhere}
#detail h4{margin:14px 0 0;font-size:15px;font-weight:600}
#detail h4+dl{margin-top:6px}
.hint{color:var(--muted);font-size:14px}
.tip{position:absolute;pointer-events:none;background:var(--surface);border:1px solid var(--axis);border-radius:8px;padding:6px 9px;font-size:13px;line-height:1.35;box-shadow:0 4px 14px rgba(0,0,0,.12);display:none;max-width:240px;z-index:2}
.cmpwrap{overflow-x:auto;margin:12px 0 4px}
table.cmp{width:auto;font-size:14px}
table.cmp th,table.cmp td{text-align:right;padding:7px 14px}
table.cmp th{cursor:default;font-weight:500;color:var(--muted);white-space:normal;vertical-align:bottom;min-width:9em;max-width:13em}
table.cmp th:first-child,table.cmp td:first-child{text-align:left;padding-left:0;color:var(--ink2);white-space:normal;min-width:14em}
.scroll{overflow:auto;max-height:min(560px,70vh);border-top:1px solid var(--grid)}
thead th{position:sticky;top:0;background:var(--surface);z-index:1}
table{border-collapse:collapse;width:100%;font-size:14px}
th,td{padding:7px 9px;border-bottom:1px solid var(--grid);text-align:right;white-space:nowrap}
th:first-child,td:first-child,th:nth-child(2),td:nth-child(2){text-align:left}
th{cursor:pointer;color:var(--ink2);font-weight:600;user-select:none}
tr.pinned td{background:var(--wash)}
footer{color:var(--muted);font-size:14px}
footer p{max-width:90ch}
@media(max-width:900px){.main{grid-template-columns:minmax(0,1fr)}}
@media(max-width:360px){#detail dl{font-size:14px;column-gap:8px}}
@media(max-width:600px){table{font-size:13px}.seg button{padding:10px 10px;font-size:14px}}
</style>
</head>
<body>
<section class="band"><div class="wrap">
<h1>Merging black holes after GWTC-5.0</h1>
<p class="lede" id="lede">Every merger with published posterior samples, from GW150914 to the end of the fourth observing run's second part. Pick a view, hover or tap a merger for its numbers, filter by observing run, or search for an event.</p>
<div class="controls">
 <div class="seg" role="group" aria-label="View">
  <button type="button" data-view="mass" aria-pressed="true">Masses</button>
  <button type="button" data-view="dist" aria-pressed="false">Distance</button>
  <button type="button" data-view="spin" aria-pressed="false">Spin</button>
 </div>
 <div class="chips" role="group" aria-label="Observing runs" id="chips"></div>
 <input type="search" id="q" placeholder="Search, e.g. GW190521" aria-label="Search events">
</div>
<div class="main">
 <div class="card"><div class="fig" id="fig"><svg id="plot" role="img" aria-label="Scatter plot of the mergers"></svg><div class="tip" id="tip"></div></div>
  <div class="legend" id="legend"></div></div>
 <aside class="card" id="detail" aria-live="polite"><h3>Pick a merger</h3><p class="hint">Hover or tap a point. Its 90% intervals appear as a cross on the plot and its numbers here. Tap empty space to clear.</p></aside>
</div>
</div></section>

<section class="band" style="padding-top:0"><div class="wrap">
<div class="card">
<h2>What the population fits say</h2>
<p class="hint" style="margin:0">Merger rate per unit primary mass at redshift 0.2, from the broken power law with two peaks used by the LVK. Lines are medians, bands 90% intervals. Move along the curve for values.</p>
<div class="cmpwrap" id="keys"></div>
<div class="chips" id="popchips" role="group" aria-label="Population fits" style="margin:8px 0"></div>
<div class="fig" id="pfig" style="height:clamp(300px,40vw,420px)"><svg id="pplot" role="img" aria-label="Merger rate per unit primary mass"></svg><div class="tip" id="ptip"></div></div>
</div>
</div></section>

<section class="band" style="padding-top:0"><div class="wrap">
<div class="card">
<h2>Every event</h2>
<p class="hint" style="margin:0 0 8px" id="tcount"></p>
<div class="scroll"><table id="tbl"><thead><tr></tr></thead><tbody></tbody></table></div>
</div>
<footer>
<p>Masses are source-frame medians and 90% intervals from the posterior samples this project uses (Planck 2015 cosmology), and can differ a little from catalogue summaries. The gaps are theoretical expectations, not data: a lower gap between the heaviest neutron stars and the lightest black holes (2.5 to 5 solar masses) and a pair-instability gap (about 50 to 130). Population prior: the same samples reweighted so that this project's GWTC-5.0 fit is the prior; heavy black holes are rare in it, so a heavy primary that is poorly measured moves down (binary black holes only). Horizons: the distance at which half of randomly oriented binaries were found, from the LVK injection campaigns. Data: GWOSC and the LVK's Zenodo releases (GWTC-2.1, GWTC-3, GWTC-4, GWTC-5.0). Project C5 of the astrophysics atlas.</p>
</footer>
</div></section>

<script>
{
const D = __DATA__;
const NS = "http://www.w3.org/2000/svg";
const RUNS = [["O1-O2", ["O1", "O2"]], ["O3", ["O3a", "O3b"]], ["O4a", ["O4a"]], ["O4b", ["O4b"]]];
const state = {view: "mass", runs: new Set(RUNS.map(r => r[0])), q: "", pin: null, sort: ["m1", -1],
               pops: new Set(D.pop.sets.map(s => s.key))};
const esc = s => String(s).replace(/[&<>"']/g, c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"}[c]));
const fmt = (v, nd) => v === null || v === undefined ? "–" : Number(v).toFixed(nd);
const ci = (a, nd) => a && a[0] !== null ? `${fmt(a[0], nd)} (${fmt(a[1], nd)}–${fmt(a[2], nd)})` : "–";
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const groupOf = e => (RUNS.find(r => r[1].includes(e.run)) || ["?"])[0];
const light = e => e.m2[0] < 3;
function visible(e) {
  if (!state.runs.has(groupOf(e))) return false;
  if (state.q && !(e.n.toLowerCase().includes(state.q) || e.full.toLowerCase().includes(state.q))) return false;
  return true;
}
const VIEWS = {
  mass: {x: e => e.m1, y: e => e.m2, xl: "primary mass m1 (solar masses)", yl: "secondary mass m2 (solar masses)",
         xr: [1, 250], yr: [1, 250], xlog: true, ylog: true, xt: [1, 2, 3, 5, 10, 20, 50, 100, 200], yt: [1, 2, 3, 5, 10, 20, 50, 100, 200]},
  dist: {x: e => e.mc, y: e => e.dl, xl: "chirp mass, source frame (solar masses)", yl: "luminosity distance (Mpc)",
         xr: [1, 130], yr: [30, 15000], xlog: true, ylog: true, xt: [1, 2, 5, 10, 20, 50, 100], yt: [30, 100, 300, 1000, 3000, 10000]},
  spin: {x: e => e.m1, y: e => e.chi, xl: "primary mass m1 (solar masses)", yl: "effective inspiral spin chi_eff",
         xr: [1, 250], yr: [-0.8, 0.9], xlog: true, ylog: false, xt: [1, 2, 5, 10, 20, 50, 100, 200], yt: [-0.6, -0.3, 0, 0.3, 0.6, 0.9]}
};
function scale(r, a, b, log) {
  const f = log ? Math.log : (v => v);
  const lo = f(r[0]), hi = f(r[1]);
  return v => a + (f(Math.max(v, log ? 1e-9 : -1e9)) - lo) / (hi - lo) * (b - a);
}
function el(tag, attrs, parent) {
  const n = document.createElementNS(NS, tag);
  for (const k in attrs) n.setAttribute(k, attrs[k]);
  if (parent) parent.appendChild(n);
  return n;
}
function txt(parent, x, y, s, attrs) {
  const t = el("text", Object.assign({x, y, "font-size": 12, fill: css("--muted")}, attrs || {}), parent);
  t.textContent = s;
  return t;
}
let pts = [];
function drawMain() {
  const svg = document.getElementById("plot");
  const W = svg.clientWidth, H = svg.clientHeight;
  if (W < 120 || H < 120) return;  // not laid out yet
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  svg.innerHTML = "";
  const small = W < 520;
  const m = {l: (small ? 46 : 58) + (state.view === "dist" ? 10 : 0), r: 14, t: 14, b: small ? 40 : 46};
  const v = VIEWS[state.view];
  const X = scale(v.xr, m.l, W - m.r, v.xlog), Y = scale(v.yr, H - m.b, m.t, v.ylog);
  const g = el("g", {}, svg);
  const wash = css("--wash");
  if (state.view !== "dist") {
    for (const [a, b] of [D.gaps.lower, D.gaps.pisn]) {
      el("rect", {x: X(a), y: m.t, width: X(b) - X(a), height: H - m.b - m.t, fill: wash}, g);
      if (state.view === "mass")
        el("rect", {x: m.l, y: Y(b), width: W - m.r - m.l, height: Y(a) - Y(b), fill: wash}, g);
    }
    txt(g, (X(D.gaps.pisn[0]) + X(D.gaps.pisn[1])) / 2, m.t + 14, small ? "PISN gap" : "pair-instability gap", {"text-anchor": "middle"});
    txt(g, (X(D.gaps.lower[0]) + X(D.gaps.lower[1])) / 2, m.t + 14, small ? "gap" : "lower gap", {"text-anchor": "middle"});
  }
  const xt = small ? v.xt.filter((_, i) => i % 2 === 0) : v.xt;
  for (const t of xt) { el("line", {x1: X(t), x2: X(t), y1: m.t, y2: H - m.b, stroke: css("--grid")}, g); txt(g, X(t), H - m.b + 16, t, {"text-anchor": "middle"}); }
  for (const t of v.yt) { el("line", {x1: m.l, x2: W - m.r, y1: Y(t), y2: Y(t), stroke: css("--grid")}, g); txt(g, m.l - 6, Y(t) + 4, t, {"text-anchor": "end"}); }
  if (state.view === "spin") el("line", {x1: m.l, x2: W - m.r, y1: Y(0), y2: Y(0), stroke: css("--axis"), "stroke-width": 1.2}, g);
  txt(g, (m.l + W - m.r) / 2, H - 6, v.xl, {"text-anchor": "middle", fill: css("--ink2"), "font-size": 13});
  const yl = txt(g, 0, 0, v.yl, {"text-anchor": "middle", fill: css("--ink2"), "font-size": 13});
  yl.setAttribute("transform", `translate(${15},${(m.t + H - m.b) / 2}) rotate(-90)`);
  if (state.view === "mass") {
    const d = [1, 250].map(t => `${X(t)},${Y(t)}`).join(" ");
    el("polyline", {points: d, fill: "none", stroke: css("--axis"), "stroke-dasharray": "3 4"}, g);
    txt(g, X(1.4), Y(150), small ? "m2 > m1: empty" : "m2 > m1: empty by definition", {});
  }
  if (state.view === "dist") {
    // neutral lines, darker for later runs, named at their right-hand ends
    const look = {"O1": ["--axis", ""], "O3a": ["--muted", ""], "O4b": ["--ink2", ""], "O4b, whole run": ["--ink2", "2 4"]};
    const ends = [];
    for (const run in D.horizons) {
      const h = D.horizons[run];
      if (!h.length) continue;
      const p = h.map(([a, b]) => `${X(a)},${Y(b)}`).join(" ");
      el("polyline", {points: p, fill: "none", stroke: css(look[run][0]), "stroke-width": 2, "stroke-dasharray": look[run][1]}, g);
      const [ea, eb] = h[h.length - 1];
      ends.push({run, x: X(ea) + 5, y: Y(eb) + 4});
    }
    // stack the end labels at least 17 px apart (later runs reach farther, so sit higher)
    ends.sort((a, b) => b.y - a.y);
    for (let i = 1; i < ends.length; i++) ends[i].y = Math.min(ends[i].y, ends[i - 1].y - 17);
    for (const e of ends) {
      const t = txt(g, e.x, e.y, small && e.run.includes("whole") ? "O4b avg." : e.run, {fill: css("--ink2")});
      const over = e.x + t.getComputedTextLength() - (W - 2);
      if (over > 0) { t.setAttribute("x", e.x - over); t.setAttribute("y", e.y + 15); }   // inside the plot, under its line
      e.node = t;
    }
    // a label moved under its line can land on the next one down: push that one lower
    const placed = ends.map(e => e.node).sort((a, b) => a.getBBox().y - b.getBBox().y);
    for (let i = 1; i < placed.length; i++) {
      const a = placed[i - 1].getBBox(), b = placed[i].getBBox();
      const ox = Math.min(a.x + a.width, b.x + b.width) - Math.max(a.x, b.x);
      const gap = a.y + a.height + 1 - b.y;
      if (ox > 0 && gap > 0) placed[i].setAttribute("y", +placed[i].getAttribute("y") + gap);
    }
  }
  const clip = el("clipPath", {id: "c"}, svg);
  el("rect", {x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b}, clip);
  const pg = el("g", {"clip-path": "url(#c)"}, svg);
  pts = [];
  const r = small ? 3.2 : 3.8;
  for (const e of D.events) {
    if (!visible(e)) continue;
    const xv = v.x(e), yv = v.y(e);
    if (!xv || xv[0] === null || yv[0] === null) continue;
    const px = X(xv[0]), py = Y(yv[0]);
    pts.push({e, px, py});
    el("circle", {cx: px, cy: py, r, fill: light(e) ? css("--ns") : css("--gw"), stroke: css("--surface"), "stroke-width": 0.8}, pg);
  }
  if (state.pin) {
    const e = state.pin, xv = v.x(e), yv = v.y(e);
    if (xv[0] !== null && yv[0] !== null) {
      const c = css("--sel");
      el("line", {x1: X(xv[1]), x2: X(xv[2]), y1: Y(yv[0]), y2: Y(yv[0]), stroke: c, "stroke-width": 1.6}, pg);
      el("line", {x1: X(xv[0]), x2: X(xv[0]), y1: Y(yv[1]), y2: Y(yv[2]), stroke: c, "stroke-width": 1.6}, pg);
      el("circle", {cx: X(xv[0]), cy: Y(yv[0]), r: r + 3, fill: "none", stroke: c, "stroke-width": 2}, pg);
    }
  }
  const lg = document.getElementById("legend");
  const n = pts.length, nl = pts.filter(p => light(p.e)).length;
  let h = `<span><i style="background:var(--gw)"></i>both masses above 3 solar masses: two black holes (${n - nl})</span><span><i style="background:var(--ns)"></i>lighter mass below 3: a neutron star or a very light black hole (${nl})</span>`;
  if (state.view === "dist") h += `<span>Grey lines: the distance at which half of all binaries of that chirp mass were found while both LIGO detectors were taking data, in O1, O3a and O4b. Dotted: O4b averaged over the whole run. Both LIGO detectors were on together for only 38% of O4b, so on average it reached no farther than O3a.</span>`;
  lg.innerHTML = h;
}
function nearest(list, x, y, maxd) {
  let best = null, bd = maxd * maxd;
  for (const p of list) { const d = (p.px - x) ** 2 + (p.py - y) ** 2; if (d < bd) { bd = d; best = p; } }
  return best;
}
function showDetail(e) {
  const box = document.getElementById("detail");
  if (!e) { box.innerHTML = `<h3>Pick a merger</h3><p class="hint">Hover or tap a point. Its 90% intervals appear as a cross on the plot and its numbers here. Tap empty space to clear.</p>`; return; }
  const rows = [["observing run", esc(e.run)], ["primary m1", ci(e.m1, 1)], ["secondary m2", ci(e.m2, 1)], ["mass ratio q", ci(e.q, 2)],
    ["chirp mass", ci(e.mc, 1)], ["remnant", ci(e.mf, 0)], ["chi_eff", ci(e.chi, 2)], ["distance (Mpc)", ci(e.dl, 0)], ["redshift", ci(e.z, 2)],
    ["P(m1 in 50–130)", fmt(e.gapHi, 2)], ["P(a mass in 2.5–5)", fmt(e.gapLo, 2)],
    ["in the BBH set", e.bbh ? "yes" : "no"], ["samples", esc(e.label), "text"]];
  const list = r => `<dl>${r.map(([a, b, kind]) => `<dt>${a}</dt><dd${kind === "text" ? "" : ' class="num"'}>${b}</dd>`).join("")}</dl>`;
  const prior = e.m1p ? `<h4>With the fitted population as the prior</h4>${list([["primary m1", ci(e.m1p, 1)], ["P(m1 in 50–130)", fmt(e.gapHiP, 2)]])}` : "";
  box.innerHTML = `<h3>${esc(e.n)}</h3><div class="hint">${esc(e.full)} · ${esc(e.cat)}</div>${list(rows)}${prior}`;
}
const tip = document.getElementById("tip"), fig = document.getElementById("fig"), svgm = document.getElementById("plot");
function pointer(ev, click) {
  const b = svgm.getBoundingClientRect();
  const p = nearest(pts, ev.clientX - b.left, ev.clientY - b.top, 22);
  if (click) { state.pin = p ? p.e : null; showDetail(state.pin); drawMain(); renderTable(); }
  if (p) {
    tip.style.display = "block";
    tip.innerHTML = `<b>${esc(p.e.n)}</b><br><span class="num">${fmt(p.e.m1[0], 1)} + ${fmt(p.e.m2[0], 1)} solar masses</span>`;
    const tw = tip.offsetWidth;
    tip.style.left = Math.min(p.px + 12, b.width - tw - 4) + "px";
    tip.style.top = Math.max(p.py - 40, 0) + "px";
    if (!click && !state.pin) showDetail(p.e);
  } else tip.style.display = "none";
}
svgm.addEventListener("pointermove", ev => { if (ev.pointerType === "mouse") pointer(ev, false); });
svgm.addEventListener("pointerdown", ev => pointer(ev, true));
svgm.addEventListener("pointerleave", () => { tip.style.display = "none"; if (!state.pin) showDetail(null); });
window.addEventListener("scroll", () => { tip.style.display = "none"; document.getElementById("ptip").style.display = "none"; }, {passive: true});
document.querySelectorAll(".seg button").forEach(b => b.addEventListener("click", () => {
  state.view = b.dataset.view;
  document.querySelectorAll(".seg button").forEach(o => o.setAttribute("aria-pressed", String(o === b)));
  drawMain();
}));
const chips = document.getElementById("chips");
chips.innerHTML = RUNS.map(([g]) => `<button type="button" class="chip" aria-pressed="true" data-g="${g}">${g}</button>`).join("");
chips.querySelectorAll("button").forEach(b => b.addEventListener("click", () => {
  const g = b.dataset.g;
  if (state.runs.has(g) && state.runs.size > 1) state.runs.delete(g); else state.runs.add(g);
  chips.querySelectorAll("button").forEach(o => o.setAttribute("aria-pressed", String(state.runs.has(o.dataset.g))));
  drawMain(); renderTable();
}));
document.getElementById("q").addEventListener("input", ev => {
  state.q = ev.target.value.trim().toLowerCase();
  const hits = D.events.filter(visible);
  const exact = hits.find(e => e.n.toLowerCase() === state.q || e.full.toLowerCase() === state.q);
  state.pin = exact || (hits.length === 1 ? hits[0] : (state.pin && visible(state.pin) ? state.pin : null));
  showDetail(state.pin); drawMain(); renderTable();
});
// population chart
const PCOL = {gw: "--gw", lvk: "--lvk", alt: "--alt"};
const pchips = document.getElementById("popchips");
pchips.innerHTML = D.pop.sets.map(s => `<button type="button" class="chip" aria-pressed="true" data-k="${s.key}"><i style="display:inline-block;width:14px;height:3px;margin-right:6px;vertical-align:middle;background:var(${PCOL[s.key]})"></i>${esc(s.label)}</button>`).join("");
pchips.querySelectorAll("button").forEach(b => b.addEventListener("click", () => {
  const k = b.dataset.k;
  if (state.pops.has(k) && state.pops.size > 1) state.pops.delete(k); else state.pops.add(k);
  pchips.querySelectorAll("button").forEach(o => o.setAttribute("aria-pressed", String(state.pops.has(o.dataset.k))));
  drawPop();
}));
let pscale = null;
function drawPop() {
  const svg = document.getElementById("pplot");
  const W = svg.clientWidth, H = svg.clientHeight;
  if (W < 120 || H < 120 || !D.pop.sets.length) return;
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  svg.innerHTML = "";
  const small = W < 520;
  const m = {l: small ? 46 : 54, r: 14, t: 30, b: small ? 40 : 46};
  const X = scale([3, 250], m.l, W - m.r, true), Y = scale([3e-4, 30], H - m.b, m.t, true);
  pscale = {X, m, W, H};
  const g = el("g", {}, svg);
  el("rect", {x: X(D.gaps.pisn[0]), y: m.t, width: X(D.gaps.pisn[1]) - X(D.gaps.pisn[0]), height: H - m.t - m.b, fill: css("--wash")}, g);
  const xt = small ? [3, 10, 30, 100] : [3, 5, 10, 20, 50, 100, 200];
  for (const t of xt) { el("line", {x1: X(t), x2: X(t), y1: m.t, y2: H - m.b, stroke: css("--grid")}, g); txt(g, X(t), H - m.b + 16, t, {"text-anchor": "middle"}); }
  for (const t of [1e-3, 1e-2, 1e-1, 1, 10]) { el("line", {x1: m.l, x2: W - m.r, y1: Y(t), y2: Y(t), stroke: css("--grid")}, g); txt(g, m.l - 6, Y(t) + 4, String(t), {"text-anchor": "end"}); }
  txt(g, (m.l + W - m.r) / 2, H - 6, "primary mass m1 (solar masses)", {"text-anchor": "middle", fill: css("--ink2"), "font-size": 13});
  txt(g, 2, 14, small ? "mergers per Gpc³ per year per solar mass" : "merger rate: mergers per Gpc³ per year per solar mass of m1", {fill: css("--ink2"), "font-size": 13});
  txt(g, (X(D.gaps.pisn[0]) + X(D.gaps.pisn[1])) / 2, m.t + 14, small ? "PISN gap" : "pair-instability gap", {"text-anchor": "middle"});
  const clip = el("clipPath", {id: "pc"}, svg);
  el("rect", {x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b}, clip);
  const pg = el("g", {"clip-path": "url(#pc)"}, svg);
  const M = D.pop.m;
  const line = arr => M.map((mm, i) => `${X(mm)},${Y(Math.max(arr[i], 1e-6))}`).join(" ");
  for (const s of D.pop.sets) {
    if (!state.pops.has(s.key)) continue;
    const c = css(PCOL[s.key]);
    if (s.key === "gw") {
      const up = M.map((mm, i) => `${X(mm)},${Y(Math.max(s.hi[i], 1e-6))}`), dn = M.map((mm, i) => `${X(mm)},${Y(Math.max(s.lo[i], 1e-6))}`).reverse();
      el("polygon", {points: up.concat(dn).join(" "), fill: css("--gwl"), opacity: 0.8}, pg);
    } else {
      for (const a of [s.lo, s.hi]) el("polyline", {points: line(a), fill: "none", stroke: c, "stroke-width": 0.9, "stroke-dasharray": s.key === "lvk" ? "4 3" : ""}, pg);
    }
    el("polyline", {points: line(s.med), fill: "none", stroke: c, "stroke-width": 2, "stroke-dasharray": s.key === "lvk" ? "6 4" : ""}, pg);
  }
  el("line", {id: "cross", x1: -10, x2: -10, y1: m.t, y2: H - m.b, stroke: css("--axis")}, svg);
}
const psvg = document.getElementById("pplot"), ptip = document.getElementById("ptip");
psvg.addEventListener("pointermove", ev => {
  if (!pscale) return;
  const b = psvg.getBoundingClientRect(), x = ev.clientX - b.left;
  const {m, W} = pscale;
  if (x < m.l || x > W - m.r) { ptip.style.display = "none"; return; }
  const lm = Math.log(3) + (x - m.l) / (W - m.r - m.l) * (Math.log(250) - Math.log(3));
  const mm = Math.exp(lm), M = D.pop.m;
  let i = 0; while (i < M.length - 1 && M[i + 1] < mm) i++;
  const cross = document.getElementById("cross"); cross.setAttribute("x1", x); cross.setAttribute("x2", x);
  let h = `<b>m1 = ${mm.toFixed(1)}</b>`;
  for (const s of D.pop.sets) if (state.pops.has(s.key)) h += `<br>${esc(s.label.split(" (")[0])}: <span class="num">${s.med[i].toPrecision(2)} (${s.lo[i].toPrecision(2)}–${s.hi[i].toPrecision(2)})</span>`;
  ptip.innerHTML = h; ptip.style.display = "block";
  ptip.style.left = Math.min(x + 12, W - ptip.offsetWidth - 4) + "px"; ptip.style.top = "14px";
});
psvg.addEventListener("pointerleave", () => { ptip.style.display = "none"; });
{
  const rows = [["merger rate at z = 0.2 (per Gpc³ per year)", "rate", 1], ["share of primaries with m1 in 8–15 (%)", "frac", 0],
                ["alpha_2, slope above the break near 35 solar masses", "alpha2", 1], ["kappa, rate grows as (1 + z)^kappa", "kappa", 1]];
  document.getElementById("keys").innerHTML = `<table class="cmp"><thead><tr><th></th>${D.keys.map(k => `<th>${esc(k.who)}</th>`).join("")}</tr></thead><tbody>` +
    rows.map(([label, key, nd]) => `<tr><td>${label}</td>${D.keys.map(k => `<td class="num">${ci(k[key], nd)}</td>`).join("")}</tr>`).join("") +
    `</tbody></table>`;
}
// table
const COLS = [["n", "event"], ["run", "run"], ["m1", "m1"], ["m2", "m2"], ["chi", "chi_eff"], ["dl", "distance (Mpc)"], ["mf", "remnant"], ["gapHi", "P(m1 in 50–130)"], ["gapHiP", "same, population prior"]];
const thead = document.querySelector("#tbl thead tr");
thead.innerHTML = COLS.map(([k, l]) => `<th tabindex="0" data-k="${k}" aria-sort="none">${l}</th>`).join("");
thead.querySelectorAll("th").forEach(th => {
  const go = () => { const k = th.dataset.k; state.sort = [k, state.sort[0] === k ? -state.sort[1] : (k === "n" || k === "run" ? 1 : -1)]; renderTable(); };
  th.addEventListener("click", go); th.addEventListener("keydown", ev => { if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); go(); } });
});
const val = (e, k) => Array.isArray(e[k]) ? e[k][0] : e[k];
function renderTable() {
  const [k, dir] = state.sort;
  const rows = D.events.filter(visible).sort((a, b) => { const x = val(a, k), y = val(b, k); if (x === y) return 0; if (x === null) return 1; if (y === null) return -1; return (x > y ? 1 : -1) * dir; });
  thead.querySelectorAll("th").forEach(th => th.setAttribute("aria-sort", th.dataset.k === k ? (dir > 0 ? "ascending" : "descending") : "none"));
  document.getElementById("tcount").textContent = `${rows.length} of ${D.events.length} events shown (medians; click a heading to sort, a row to pick the event).`;
  const tb = document.querySelector("#tbl tbody");
  tb.innerHTML = rows.map(e => `<tr data-n="${esc(e.full)}"${state.pin === e ? ' class="pinned"' : ""}><td>${esc(e.n)}</td><td>${esc(e.run)}</td><td class="num">${fmt(e.m1[0], 1)}</td><td class="num">${fmt(e.m2[0], 1)}</td><td class="num">${fmt(e.chi[0], 2)}</td><td class="num">${fmt(e.dl[0], 0)}</td><td class="num">${fmt(e.mf[0], 0)}</td><td class="num">${fmt(e.gapHi, 2)}</td><td class="num">${fmt(e.gapHiP, 2)}</td></tr>`).join("");
}
document.querySelector("#tbl tbody").addEventListener("click", ev => {
  const tr = ev.target.closest("tr"); if (!tr) return;
  state.pin = D.events.find(e => e.full === tr.dataset.n) || null;
  showDetail(state.pin); drawMain(); renderTable();
  document.getElementById("fig").scrollIntoView({behavior: matchMedia("(prefers-reduced-motion: reduce)").matches ? "auto" : "smooth", block: "center"});
});
document.getElementById("lede").textContent = `${D.events.length} mergers with published posterior samples, from GW150914 to the end of the fourth observing run's second part (GWTC-5.0). Pick a view, hover or tap a merger for its numbers, filter by observing run, or search for an event.`;
const roMain = new ResizeObserver(() => drawMain()); roMain.observe(document.getElementById("fig"));
const roPop = new ResizeObserver(() => drawPop()); roPop.observe(document.getElementById("pfig"));
new MutationObserver(() => { drawMain(); drawPop(); }).observe(document.documentElement, {attributes: true, attributeFilter: ["data-theme"]});
matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => { drawMain(); drawPop(); });
renderTable();
}
</script>
</body>
</html>
"""


def write() -> str:
    """Build the page from the cached analysis products (run analysis.py first)."""
    data = build_data()
    blob = json.dumps(data, separators=(",", ":"), allow_nan=False).replace("</", "<\\/")
    OUT.write_text(TEMPLATE.replace("__DATA__", blob), encoding="utf-8")
    return str(OUT)


if __name__ == "__main__":
    print(write())
