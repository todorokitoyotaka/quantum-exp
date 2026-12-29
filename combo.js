// XY8 とその変形を、周期 / フィボナッチ / ランダム順に並べる。node combo.js resid|grow|split|noise
const { mul, rx, rz, run, rng, mean, NOISE } = require('./sim.js');
const P = 'ABABBABA', M = 'BABAABAB', p = P.toLowerCase(), m = M.toLowerCase();
let f = 'A', g = 'B'; while (f.length < 4000) [f, g] = [f+g, f];
const tm = Array.from({length: 4000}, (_, i) => i.toString(2).replace(/0/g, '').length%2 ? 'B' : 'A').join('');
const shuf = (s, r) => { const a = [...s]; for (let i = a.length-1; i > 0; i--) { const j = Math.floor(r()*(i+1)); [a[i], a[j]] = [a[j], a[i]]; } return a.join(''); };
const blk = (w, x, y) => [...w].map(c => c === 'A' ? x : y).join('');
// 各関数: (試行 o, ブロック数 n) → 並び。必ずブロックの頭から始め、非周期のものは並び順の開始位置を o だけずらす
const Q = {
  fib: (o, n) => f.slice(o, o+8*n), ab: (o, n) => 'AB'.repeat(4*n), xy8: (o, n) => P.repeat(n),
  alt: (o, n) => blk('AB'.repeat(n).slice(0, n), P, M), fibM: (o, n) => blk(f.slice(o, o+n), P, M),
  tmM: (o, n) => blk(tm.slice(o, o+n), P, M), randM: (o, n) => blk(shuf(f.slice(o, o+n), rng(o+77)), P, M),
  xy16: (o, n) => blk('AB'.repeat(n).slice(0, n), P, p), fibBar: (o, n) => blk(f.slice(o, o+n), P, p),
};
const part = process.argv[2], out = {}, T = 60, Ns = [18, 48, 76, 200, 320];
// 終点は n 〜 n+12 ブロックの全周で平均 (all) と、ブロックの切れ目だけの平均 (end)
const score = (q, n, ...a) => { const r = run(q, ...a).map(x => 1-x).slice(8*n-1); return [mean(r), mean(r.filter((_, i) => i%8 === 0))]; };
if (part === 'resid') for (const e of [.05, .1]) for (const [k, w] of Object.entries({ ABAB: 'ABABABAB', P, M, p, PM: P+M, Pp: P+p })) {
  let u = [1,0,0,0]; for (const c of w) u = mul((c.toUpperCase() === 'A' ? rx : rz)((c < 'a' ? 1 : -1)*Math.PI*(1+e)), u);
  if (u[0] < 0) u = u.map(x => -x); out[`e${e} ${k}`] = { x: 2*u[1], y: 2*u[2], z: 2*u[3] }; }
if (part === 'grow') for (const e of [.02, .05, .1]) for (const n of Ns) { const r = out[`e${e} L${8*n}`] = {};
  for (const k in Q) { const v = Array.from({length: T}, (_, o) => score(Q[k](o, n+12), n, null, e)); r[k] = mean(v.map(x => x[0])); r[k+'_end'] = mean(v.map(x => x[1])); r[k+'_max'] = Math.max(...v.map(x => x[0])); } }
if (part === 'split') for (const [ex, ez] of [[.05, 0], [0, .05], [.05, .02], [.02, .05], [.05, -.05]]) { const r = out[`A${ex} B${ez} L608`] = {};
  for (const k in Q) r[k] = mean(Array.from({length: T}, (_, o) => score(Q[k](o, 88), 76, null, ex, ez)[0])); }
if (part === 'noise') for (const [t, s, e, j] of [['jitter', 0, 0, .05], ['e.05+jitter', 0, .05, .02], ['e.05+pink', .02, .05, 0]]) { const r = out[`${t} L144`] = {};
  for (const k in Q) r[k] = mean(Array.from({length: 1000}, (_, i) => { const q = rng(5000+i), z = NOISE.pink(q, s), J = Array.from({length: 144}, () => j*q.g()); return 1-run(Q[k](i%T, 18), z, e, e, J)[143]; })); }
for (const k in out) console.log(k.padEnd(18), Object.entries(out[k]).filter(([n]) => !n.endsWith('_max')).map(([n, v]) => `${n} ${v.toFixed(5)}`).join('  '));
require('fs').writeFileSync(`${__dirname}/combo-${part}.json`, JSON.stringify(out, (k, v) => typeof v === 'number' ? +v.toPrecision(4) : v));
