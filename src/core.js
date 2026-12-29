// Dose-finding and two-stage trial simulation. Pure logic: no page access. Rates are 0 to 1.
export function rng(seed) { let s = seed | 0; return () => { s = (s + 0x6d2b79f5) | 0; let t = Math.imul(s ^ (s >>> 15), 1 | s); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
export function Phi(x) { const z = Math.abs(x); let c = 0; if (z <= 37) { const e = Math.exp(-z * z / 2), h = (k) => k.reduce((s, v) => s * z + v, 0);
  c = z < 7.07106781186547 ? e * h([3.52624965998911e-2, 0.700383064443688, 6.37396220353165, 33.912866078383, 112.079291497871, 221.213596169931, 220.206867912376]) / h([8.83883476483184e-2, 1.75566716318264, 16.064177579207, 86.7807322029461, 296.564248779674, 637.333633378831, 793.826512519948, 440.413735824752]) : e / (z + 1 / (z + 2 / (z + 3 / (z + 4 / (z + 0.65))))) / 2.506628274631; } return x > 0 ? 1 - c : c; }
const lg = []; const lfact = (n) => { while (lg.length <= n) lg.push(lg.length < 2 ? 0 : lg.at(-1) + Math.log(lg.length)); return lg[n]; };
// Chance that the true rate is above t after y events in n people, starting from a flat Beta(1,1) prior.
export function above(t, y, n) { let s = 0; for (let k = 0; k <= y; k++) s += Math.exp(lfact(n + 1) - lfact(k) - lfact(n + 1 - k) + k * Math.log(t) + (n + 1 - k) * Math.log(1 - t)); return Math.min(1, s); }

// ---------- BOIN ----------
export function boinLimits(phi, lo = 0.6 * phi, hi = 1.4 * phi) { return { e: Math.log((1 - lo) / (1 - phi)) / Math.log(phi * (1 - lo) / (lo * (1 - phi))), d: Math.log((1 - phi) / (1 - hi)) / Math.log(hi * (1 - phi) / (phi * (1 - hi))) }; }
export function boinTable(phi, max, cut = 0.95) { const L = boinLimits(phi), out = []; for (let n = 1; n <= max; n++) { const up = Math.floor(n * L.e + 1e-9), down = Math.ceil(n * L.d - 1e-9); let drop = null; if (n >= 3) for (let y = 1; y <= n; y++) if (above(phi, y, n) > cut) { drop = y; break; } out.push({ n, up, down, drop }); } return out; }
export function isotonic(y, n) {   // tried doses only, as in the BOIN package
  const b = []; y.forEach((v, i) => { const p = (v + 0.05) / (n[i] + 0.1), w = (n[i] + 0.1) ** 2 * (n[i] + 1.1) / ((v + 0.05) * (n[i] - v + 0.05)); b.push({ p, w, c: 1 }); while (b.length > 1 && b.at(-2).p > b.at(-1).p) { const z = b.pop(), a = b.pop(); b.push({ p: (a.p * a.w + z.p * z.w) / (a.w + z.w), w: a.w + z.w, c: a.c + z.c }); } });
  return b.flatMap((x) => Array(x.c).fill(x.p)).map((p, i) => p + (i + 1) * 1e-10);
}
const closest = (p, phi) => { let k = 0; p.forEach((v, i) => { if (Math.abs(v - phi) < Math.abs(p[k] - phi)) k = i; }); return k; };

// ---------- CRM: one-parameter power model, normal prior with variance 1.34 ----------
export function skeleton(phi, k, mid = Math.ceil(k / 2), half = phi * 0.2) {   // Lee and Cheung 2009
  const s = Array(k); s[mid - 1] = phi; for (let i = mid - 1; i > 0; i--) s[i - 1] = Math.exp(Math.log(phi - half) / (Math.log(phi + half) / Math.log(s[i]))); for (let i = mid - 1; i < k - 1; i++) s[i + 1] = Math.exp(Math.log(phi + half) / (Math.log(phi - half) / Math.log(s[i]))); return s;
}
const G = 121, SD = Math.sqrt(1.34), A = Array.from({ length: G }, (_, i) => (i / (G - 1) - 0.5) * 12 * SD), W0 = A.map((a) => -a * a / (2 * 1.34));
export function crmModel(phi, sk) { const lp = sk.map((s) => A.map((a) => Math.log(s) * Math.exp(a))); return { phi, sk, lp, lq: lp.map((r) => r.map((v) => Math.log(Math.max(1e-300, -Math.expm1(v))))), p1: lp[0].map(Math.exp) }; }
export function crmFit(m, y, n) { let mx = -Infinity; const l = W0.map((w, g) => { let s = w; for (let d = 0; d < y.length; d++) if (n[d]) s += y[d] * m.lp[d][g] + (n[d] - y[d]) * m.lq[d][g]; if (s > mx) mx = s; return s; }); let t = 0, a = 0, hot = 0; for (let g = 0; g < G; g++) { const w = Math.exp(l[g] - mx); t += w; a += w * A[g]; if (m.p1[g] > m.phi) hot += w; } a /= t; return { p: m.sk.map((s) => s ** Math.exp(a)), hot: hot / t }; }

// ---------- one dose-finding trial ----------
// o: { truth, phi, max, size, stop, sk }. pick is the dose index chosen, or -1 for none. steps are kept only when asked for.
export function threePlus(o, r, log) {
  const K = o.truth.length, n = Array(K).fill(0), y = Array(K).fill(0), steps = []; let d = 0, falling = false, pick = null;
  for (;;) {
    let c = 0; for (let i = 0; i < 3; i++) if (r() < o.truth[d]) c++; n[d] += 3; y[d] += c; const at = d; let say;
    if (y[d] >= 2) { if (d === 0) { pick = -1; say = "none"; } else { falling = true; d--; if (n[d] === 6) { pick = d; say = "end"; } else say = "down"; } }
    else if (n[d] === 3 && (y[d] === 1 || falling || d === K - 1)) say = "stay"; else if (falling || d === K - 1) { pick = d; say = "end"; } else { d++; say = "up"; }
    if (log) steps.push({ d: at, tox: c, size: 3, n: n[at], y: y[at], say }); if (pick !== null) return { pick, n, y, steps };
  }
}
export function boin(o, r, log, cache) {
  const K = o.truth.length, n = Array(K).fill(0), y = Array(K).fill(0), tab = cache || boinTable(o.phi, o.max + o.size), steps = []; let d = 0, top = K - 1, tot = 0, dead = false;
  while (tot < o.max) {
    const size = Math.min(o.size, o.max - tot); let c = 0; for (let i = 0; i < size; i++) if (r() < o.truth[d]) c++; n[d] += size; y[d] += c; tot += size; const t = tab[n[d] - 1], at = d; let say = "stay";
    if (t.drop !== null && y[d] >= t.drop) { top = d - 1; say = "drop"; if (d === 0) { dead = true; say = "none"; } else d--; } else if (y[d] >= t.down) { if (d > 0) { d--; say = "down"; } } else if (y[d] <= t.up && d < top) { d++; say = "up"; }
    if (log) steps.push({ d: at, tox: c, size, n: n[at], y: y[at], say }); if (dead || say === "stay" && n[d] >= o.stop) break;   // enough people here, and the rule says to stay
  }
  if (dead) return { pick: -1, n, y, steps }; const ix = n.map((v, i) => i).filter((i) => n[i] && i <= top); return { pick: ix.length ? ix[closest(isotonic(ix.map((i) => y[i]), ix.map((i) => n[i])), o.phi)] : -1, n, y, steps };
}
export function crm(o, r, log, cache) {
  const K = o.truth.length, n = Array(K).fill(0), y = Array(K).fill(0), m = cache || crmModel(o.phi, o.sk), steps = []; let d = 0, tot = 0, f, dead = false;
  while (tot < o.max) {
    const size = Math.min(o.size, o.max - tot); let c = 0; for (let i = 0; i < size; i++) if (r() < o.truth[d]) c++; n[d] += size; y[d] += c; tot += size; f = crmFit(m, y, n); const at = d; let say = "stay", to = closest(f.p, o.phi);
    if (f.hot > 0.95 && n[0] >= 3) { dead = true; say = "none"; } else { if (to > d) to = c / size >= o.phi ? d : d + 1; say = to > d ? "up" : to < d ? "down" : "stay"; d = to; }
    if (log) steps.push({ d: at, tox: c, size, n: n[at], y: y[at], say, p: f.p }); if (dead || say === "stay" && n[d] >= o.stop) break;
  }
  if (dead) return { pick: -1, n, y, steps }; const p = f.p.map((v, i) => n[i] ? v : 9); return { pick: closest(p, o.phi), n, y, steps };
}
export const DESIGNS = { three: threePlus, boin, crm };
export function rightDose(truth, phi) { return truth[0] > 1.4 * phi ? -1 : closest(truth, phi); }
export function tally(o, key, sims, seed, acc) {   // adds sims trials to acc, so long runs can be split up
  const K = o.truth.length, best = rightDose(o.truth, o.phi), r = rng(seed), cache = key === "boin" ? boinTable(o.phi, o.max + o.size) : key === "crm" ? crmModel(o.phi, o.sk) : null; acc ||= { t: 0, pick: Array(K).fill(0), none: 0, n: Array(K).fill(0), tox: 0, people: 0, over: 0, high: 0, low: 0 };
  for (let s = 0; s < sims; s++) { const x = DESIGNS[key](o, r, false, cache); acc.t++; if (x.pick < 0) acc.none++; else { acc.pick[x.pick]++; if (x.pick > best) acc.high++; else if (x.pick < best) acc.low++; } if (x.pick < 0 && best >= 0) acc.low++; x.n.forEach((v, i) => { acc.n[i] += v; acc.people += v; if (i > best) acc.over += v; }); acc.tox += x.y.reduce((a, b) => a + b); } return acc;
}
export function summary(a, best) { const t = a.t; return { pick: a.pick.map((v) => v / t), none: a.none / t, n: a.n.map((v) => v / t), people: a.people / t, tox: a.tox / t, over: a.over / a.people, right: (best < 0 ? a.none : a.pick[best]) / t, high: a.high / t, low: a.low / t }; }

// ---------- a two-group trial with one early look ----------
const simpson = (f, a, b, n = 400) => { const h = (b - a) / n; let s = 0; for (let i = 0; i <= n; i++) s += (i === 0 || i === n ? 1 : i % 2 ? 4 : 2) * f(a + i * h); return s * h / 3; }, dens = (z) => Math.exp(-z * z / 2) / Math.sqrt(2 * Math.PI);
export const crossing = (c1, c2, t) => 1 - Phi(c1) + simpson((z) => dens(z) * (1 - Phi((c2 - Math.sqrt(t) * z) / Math.sqrt(1 - t))), -9, Math.min(9, c1));
export function bounds(kind, t, alpha) {   // one-sided alpha, split over the two looks
  const at = (c) => kind === "obf" ? [c / Math.sqrt(t), c] : kind === "pocock" ? [c, c] : kind === "hp" ? [3, c] : [99, c]; let lo = 0.5, hi = 6; for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2, [a, b] = at(m); if (crossing(a, b, t) > alpha) lo = m; else hi = m; } return at(hi);
}
const Q = 400, GRID = Array.from({ length: Q }, (_, i) => (i + 0.5) / Q);
function betas(n) { const memo = []; return (x) => memo[x] ||= (() => { const c = lfact(n + 1) - lfact(x) - lfact(n - x), pdf = GRID.map((g) => Math.exp(c + x * Math.log(g) + (n - x) * Math.log(1 - g)) / Q), s = pdf.reduce((a, b) => a + b); let k = 0; const cdf = pdf.map((v) => { k += v / s; return k - v / s / 2; }); return { pdf: pdf.map((v) => v / s), cdf }; })(); }
export function better(B, xt, xc) { const t = B(xt), c = B(xc); let s = 0; for (let i = 0; i < Q; i++) s += t.pdf[i] * c.cdf[i]; return s; }
export const zstat = (xt, xc, n) => { const p = (xt + xc) / (2 * n); return p <= 0 || p >= 1 ? 0 : (xt - xc) / n / Math.sqrt(2 * p * (1 - p) / n); };
export function twoStage(p, sims, seed) {   // p: { pc, pt, n (per group), look (0-1), way: "freq"|"bayes", kind, alpha, fut, early, final, dull }
  const n1 = Math.max(2, Math.min(p.n - 1, Math.round(p.n * p.look))), t = n1 / p.n, r = rng(seed), c = p.way === "freq" ? bounds(p.kind, t, p.alpha) : null, B1 = betas(n1), B2 = betas(p.n), out = { win1: 0, lose1: 0, win2: 0, lose2: 0, fixed: 0, n1, t, c }, seen = new Map();
  const draw = (k, q) => { let x = 0; for (let i = 0; i < k; i++) if (r() < q) x++; return x; }, memo = (B, a, b, k) => { const id = k + (a * 5003 + b) * 2; let v = seen.get(id); if (v === undefined) { v = better(B, a, b); seen.set(id, v); } return v; }, fixZ = p.way === "freq" ? bounds("none", 0.5, p.alpha)[1] : 0;
  for (let s = 0; s < sims; s++) {
    const a = draw(n1, p.pt), b = draw(n1, p.pc), a2 = a + draw(p.n - n1, p.pt), b2 = b + draw(p.n - n1, p.pc); let one = 0, win, fix;   // the rest is drawn anyway, to show what no early look would give
    if (p.way === "freq") { const z = zstat(a, b, n1), z2 = zstat(a2, b2, p.n), cp = 1 - Phi((c[1] - z / Math.sqrt(t)) / Math.sqrt(1 - t)); one = z >= c[0] ? 1 : cp < p.fut ? -1 : 0; win = z2 >= c[1]; fix = z2 >= fixZ; }
    else { const v = memo(B1, a, b, 0), v2 = memo(B2, a2, b2, 1); one = v >= p.early ? 1 : v < p.dull ? -1 : 0; win = v2 >= p.final; fix = win; }
    if (one > 0) out.win1++; else if (one < 0) out.lose1++; else if (win) out.win2++; else out.lose2++; if (fix) out.fixed++;
  }
  for (const k of ["win1", "lose1", "win2", "lose2", "fixed"]) out[k] /= sims; out.win = out.win1 + out.win2; out.people = 2 * (n1 * (out.win1 + out.lose1) + p.n * (out.win2 + out.lose2)); return out;
}
