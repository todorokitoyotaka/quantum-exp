// 実験 9: 一番通りそうな道をふさぐと、他の出口は増えるか。node block.js [--test]
// 1 個の光子 → 回路 U1 → 壁 (1 本の道だけ完全に吸収) → 回路 U2 → 出口。壁に当たる確率を p とする
// 上限: 増えた出口の増分の合計は λ(p) = (-p + √(4p-3p²))/2 以下。p = 1/3 で最大の 1/3
const { rng, mean, sem } = require('./sim.js'), assert = require('assert');
const lim = p => (-p+Math.sqrt(4*p-3*p*p))/2, n2 = c => c[0]**2+c[1]**2, cm = (a, b) => [a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]];
function haar(M, r) { const Q = []; for (let i = 0; i < M; i++) { let v = Array.from({ length: M }, () => [r.g(), r.g()]);
  for (let rep = 0; rep < 2; rep++) for (const q of Q) { let x = 0, y = 0; for (let k = 0; k < M; k++) { x += q[k][0]*v[k][0]+q[k][1]*v[k][1]; y += q[k][0]*v[k][1]-q[k][1]*v[k][0]; } v = v.map((c, k) => [c[0]-x*q[k][0]+y*q[k][1], c[1]-x*q[k][1]-y*q[k][0]]); }
  const n = Math.sqrt(v.reduce((s, c) => s+n2(c), 0)); Q.push(v.map(c => [c[0]/n, c[1]/n])); } return Q; }
const top = p => p.indexOf(Math.max(...p));
// 出口の確率。q = 干渉あり, c = 道の間の位相を完全に乱した場合 (確率の足し算)
function exits(a, U, w) { return U.map(u => { let x = 0, y = 0, c = 0; a.forEach((s, k) => { if (k === w) return; const t = cm(s, u[k]); x += t[0]; y += t[1]; c += n2(t); }); return { q: x*x+y*y, c }; }); }
function trial(M, r) { const a = haar(M, r)[0], U = haar(M, r), p = a.map(n2), w = top(p), A = exits(a, U, -1), B = exits(a, U, w), dq = B.map((b, j) => b.q-A[j].q), dc = B.map((b, j) => b.c-A[j].c);
  const tot = V => dq.reduce((s, d, j) => s+Math.max(0, V*d+(1-V)*dc[j]), 0); return { p: p[w], up: dq.filter(d => d > 1e-12).length/M, sum: tot(1), one: Math.max(0, ...dq), cUp: dc.filter(d => d > 1e-12).length, vis: VIS.map(tot) }; }
const VIS = [0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1];
// 絵にする例: 半透明の鏡を格子に並べた回路 (量子ウォーク)。half 段目の一番濃い場所に壁
function walk(T, half, quantum) { const W = 2*T+3, o = T+1; let s = Array.from({ length: W }, () => [[0, 0], [0, 0]]); const go = wall => { let v = s.map(c => c.map(x => [...x])); const rows = []; v[o] = quantum ? [[Math.SQRT1_2, 0], [0, Math.SQRT1_2]] : [[.5, 0], [.5, 0]]; let hit = null, abs = 0; const P = () => v.map(c => quantum ? n2(c[0])+n2(c[1]) : c[0][0]+c[1][0]); rows.push(P());
    for (let t = 1; t <= T; t++) { const z = Array.from({ length: W }, () => [[0, 0], [0, 0]]), h = Math.SQRT1_2; for (let i = 1; i < W-1; i++) { const [l, r] = v[i]; if (quantum) { z[i-1][0] = [h*(l[0]+r[0]), h*(l[1]+r[1])]; z[i+1][1] = [h*(l[0]-r[0]), h*(l[1]-r[1])]; } else { const m = (l[0]+r[0])/2; z[i-1][0] = [m, 0]; z[i+1][1] = [m, 0]; } }
      v = z; if (t === half && wall) { const q = P(); hit = top(q); abs = q[hit]; v[hit] = [[0, 0], [0, 0]]; } rows.push(P()); } return { rows, hit: hit === null ? null : hit-o, abs }; };
  const free = go(false), wall = go(true), d = wall.rows[T].map((x, i) => x-free.rows[T][i]); return { x: free.rows[T].map((_, i) => i-o), free: free.rows[T], wall: wall.rows[T], hit: wall.hit, abs: wall.abs, gain: d.reduce((s, x) => s+Math.max(0, x), 0), lim: lim(wall.abs) }; }
// 上限に届く回路: 出口 1 本を固有ベクトルに合わせる
function best(p) { let b = 0; for (let i = 0; i <= 20000; i++) { const q = i/20000; b = Math.max(b, 2*Math.sqrt(p*q*(1-p)*(1-q))-p*q); } return b; }
if (process.argv[2] === '--test') { const near = (a, b, t, m) => assert(Math.abs(a-b) < t, `${m}: ${a} ${b}`);
  for (let i = 0; i < 300; i++) for (const M of [2, 3, 5, 9]) { const r = rng(i*10+M), a = haar(M, r)[0], U = haar(M, r); near(exits(a, U, -1).reduce((s, x) => s+x.q, 0), 1, 1e-10, '和'); const w = i%M, B = exits(a, U, w); near(B.reduce((s, x) => s+x.q, 0), 1-n2(a[w]), 1e-10, '吸収');
    const A = exits(a, U, -1); assert(B.reduce((s, x, j) => s+Math.max(0, x.q-A[j].q), 0) <= lim(n2(a[w]))+1e-10, '上限'); assert(B.every((x, j) => x.c <= A[j].c+1e-12), '干渉なし'); }
  for (const p of [.1, 1/3, .5, .8]) near(best(p), lim(p), 1e-6, '1 出口でも届く'); near(lim(1/3), 1/3, 1e-12, '最大');
  { const h = Math.SQRT1_2, U = [[[h, 0], [h, 0]], [[h, 0], [-h, 0]]], B = exits([[h, 0], [h, 0]], U, 0); near(B[1].q, .25, 1e-12, '暗い出口が 25%'); }
  for (const q of [true, false]) { const g = walk(30, 15, q); near(g.free.reduce((a, b) => a+b), 1, 1e-9, 'ウォーク'); near(g.wall.reduce((a, b) => a+b), 1-g.abs, 1e-9, 'ウォーク吸収'); assert(g.gain <= g.lim+1e-12); if (!q) near(g.gain, 0, 1e-12, '古典'); }
  console.log('ok'); process.exit(); }
const N = 5000, out = { N, vis: VIS, stat: [], curve: [], dots: [] };
for (const M of [2, 3, 4, 8, 16]) { const v = Array.from({ length: N }, (_, t) => trial(M, rng(t*100+M))); out.stat.push({ M, p: mean(v.map(x => x.p)), up: mean(v.map(x => x.up)), sum: mean(v.map(x => x.sum)), sem: sem(v.map(x => x.sum)), one: Math.max(...v.map(x => x.one)), max: Math.max(...v.map(x => x.sum)), ratio: mean(v.map(x => x.sum/lim(x.p))), cUp: Math.max(...v.map(x => x.cUp)), vis: VIS.map((_, i) => mean(v.map(x => x.vis[i]))) }); for (const x of v.slice(0, 120)) out.dots.push([M, x.p, x.sum]); }
for (let i = 0; i <= 100; i++) out.curve.push([i/100, lim(i/100)]);
out.walk = { quantum: walk(40, 20, true), classical: walk(40, 20, false) };
require('fs').writeFileSync(__dirname+'/block.json', JSON.stringify(out, (k, v) => typeof v === 'number' ? +v.toPrecision(5) : v));
console.table(out.stat.map(({ vis, ...s }) => s)); for (const s of out.stat) console.log(s.M, s.vis.map(x => x.toFixed(4)).join(' ')); for (const k in out.walk) { const { x, free, wall, ...o } = out.walk[k]; console.log(k, o); }
