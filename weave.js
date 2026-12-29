// 実験 12: 「壁がないのにある」誤判定を逆に使う。node weave.js [--test]
// 実験 10 と同じ鎖: 1 周 = 角度 h = π/2N の鏡 → b に壁 (透過率 t) → b に位相 φ_k。最後に a にいれば「ある」、b なら「ない」
// 鍵: アリスも b に位相を足せる。鏡 R と位相反転 Z は Z R Z = R⁻¹ を満たすので、π の位相だけの列は「1 回の回転 R(h·S)」にまとまる
const assert = require('assert'), { rng, mean } = require('./sim.js');
function chain(N, ph, { t = 1, h = Math.PI/2/N, pre = 0 } = {}) { let a = [Math.cos(pre), 0], b = [Math.sin(pre), 0], abs = 0; const c = Math.cos(h), s = Math.sin(h), q = Math.sqrt(t);
  for (let k = 0; k < N; k++) { const x = a, y = b; a = [c*x[0]-s*y[0], c*x[1]-s*y[1]]; b = [s*x[0]+c*y[0], s*x[1]+c*y[1]];
    abs += (1-t)*(b[0]**2+b[1]**2); b = [q*b[0], q*b[1]]; const f = ph(k), C = Math.cos(f), S = Math.sin(f); b = [C*b[0]-S*b[1], S*b[0]+C*b[1]]; }
  return { yes: a[0]**2+a[1]**2, no: b[0]**2+b[1]**2, abs }; }
const P = Math.PI, flip = x => x ? P : 0;
// 差分で書く: k 周目のあとに x_k ⊕ x_{k+1} だけ反転。先頭に両者共通の 0 を 1 つ置く
const diff = (x) => { const y = [false, ...x]; return k => flip(k+1 < y.length && y[k] !== y[k+1]); };
const both = (b, c) => { const fb = diff(b), fc = diff(c); return k => fb(k)+fc(k); };
const dist = (b, c) => b.filter((x, i) => x !== c[i]).length, bits = (n, r) => Array.from({ length: n }, () => r() < .5);
function withDist(n, d, r) { const b = bits(n, r), c = [...b], idx = [...Array(n).keys()].sort(() => r()-.5).slice(0, d); for (const i of idx) c[i] = !c[i]; return [b, c]; }
const ham = (b, c, mono = false) => { const N = b.length+1; return mono ? chain(N, both(b, c), { h: P/4/N, pre: P/4 }) : chain(N, both(b, c)); };
// 位相 φ を毎周かけたときの「ない」の割合が半分になる幅
const width = N => { let lo = 0, hi = P; for (let i = 0; i < 50; i++) { const m = (lo+hi)/2; if (chain(N, () => m).no > .5) lo = m; else hi = m; } return lo; };
if (process.argv[2] === '--test') { const near = (a, b, e, m) => assert(Math.abs(a-b) < e, `${m}: ${a} ${b}`), r = rng(5);
  for (const N of [2, 8, 30]) { near(chain(N, () => 0).no, 1, 1e-12, 'なにもない'); if (N%2 === 0) near(chain(N, () => P).yes, 1, 1e-12, 'π は壁と同じ判定'); near(chain(N, () => P).abs, 0, 1e-15, 'π は吸収しない'); }
  near(chain(10, () => 0, { t: 0 }).yes, .7805, 1e-4, '実験 10 と一致');
  { const n = 63, z = Array(n).fill(false), bal = z.map((_, i) => i < 32); near(ham(bal, z).no, 0, 1e-12, '釣り合いなら必ず「ある」'); near(ham(z, z).no, 1, 1e-12, '同じなら必ず「ない」'); }
  for (let i = 0; i < 200; i++) { const n = 1+Math.floor(r()*40), b = bits(n, r), c = bits(n, r), d = dist(b, c), N = n+1;
    near(ham(b, c).no, Math.sin(P/2/N*(N-2*d))**2, 1e-10, 'cos² の式'); near(ham(b, c, true).no, Math.sin(P/4+P/4/N*(N-2*d))**2, 1e-10, '単調な式');
    const o = bits(n, r); let p = false, S = 0; for (let k = 0; k < n; k++) { S += p ? -1 : 1; p = p !== o[k]; } near(chain(n, k => flip(o[k])).no, Math.sin(P/2/n*S)**2, 1e-10, 'R(hS) にまとまる'); }
  console.log('ok'); process.exit(); }
const out = { objects: [], filter: {}, width: [], ham: [], noise: [], cost: [], dj: [], three: [] };
// A. 壁の代わりに何を置くと「ある」になるか
for (const N of [16, 160]) for (const [name, o] of [['なにもない', {}], ['壁', { t: 0 }], ['半透明の壁 (50%)', { t: .5 }], ['毎周 π の位相', { ph: P }], ['毎周 0.1 rad の位相', { ph: .1 }], ['毎周 π/N の位相', { ph: P/N }], ['揺らぐ位相 (0.1 rad)', { sd: .1 }], ['揺らぐ位相 (0.3 rad)', { sd: .3 }]]) {
  const v = Array.from({ length: o.sd ? 2000 : 1 }, (_, i) => { const g = rng(i+1); return chain(N, o.sd ? () => o.sd*g.g() : () => o.ph || 0, { t: o.t ?? 1 }); });
  out.objects.push({ N, name, yes: mean(v.map(x => x.yes)), no: mean(v.map(x => x.no)), abs: mean(v.map(x => x.abs)) }); }
for (const N of [16, 160]) out.filter[N] = Array.from({ length: 121 }, (_, i) => { const f = i/120*P*(N === 16 ? 1 : .2); return [f, chain(N, () => f).no]; });
for (const N of [4, 8, 16, 32, 64, 128, 256, 512]) out.width.push({ N, w: width(N), wN: width(N)*N });
// B. 鍵と照らし合わせる: 「ない」の割合 = cos²(π d / N)
{ const r = rng(11), n = 63; for (let d = 0; d <= n; d++) { const [b, c] = withDist(n, d, r); out.ham.push({ d, cos: ham(b, c).no, mono: ham(b, c, true).no }); } }
// 誤判定の元だった揺らぐ位相が、鍵の照合をどれだけ乱すか
{ const n = 63, N = 64; for (const sd of [0, .05, .1, .2]) for (const d of [0, 8, 16, 32]) { const v = Array.from({ length: 1000 }, (_, i) => { const r = rng(100+i), [b, c] = withDist(n, d, r), f = both(b, c); return chain(N, k => f(k)+sd*r.g()).no; }); out.noise.push({ sd, d, no: mean(v) }); } }
// C. 同じ形の問題を解く費用
// ハミング距離が N/2 - g か N/2 + g かを見分ける。必要な試行数 ∝ p(1-p)/Δp²。古典は無作為に 1 か所ずつ比べる (1 試行 = 1 回の照会)、量子は 1 光子 = N 周 = N 回の照会
for (const n of [63, 255, 1023]) { const N = n+1, g = Math.round(Math.sqrt(n)), q = d => Math.sin(P/4+P/4/N*(N-2*d))**2, dq = Math.abs(q(n/2-g)-q(n/2+g)), pq = q(n/2), dc = 2*g/n, need = (p, dp) => p*(1-p)/dp**2;
  const nq = need(pq, dq), nc = need(.5, dc); out.cost.push({ n, g, photons: nq, queriesQ: nq*N, queriesC: nc, ratio: nq*N/nc }); }
// 一定か釣り合いか (ドイチュ・ジョザの約束問題): 一定なら d = 0 か n で必ず「ない」、釣り合いなら d = n/2 で必ず「ある」
// 先頭に共通の 0 を置くので N = n+1。釣り合いは d = N/2
for (const n of [3, 15, 63]) { const r = rng(n), z = Array(n).fill(false), one = Array(n).fill(true), bal = z.map((_, i) => i < (n+1)/2); out.dj.push({ n, same: ham(z, z).no, opposite: ham(one, z).no, balanced: ham(bal, z).no }); }
// D. 3 つを見分ける: なにもない / 壁 / π の位相。鍵なしと、鍵 (毎周 π) ありの 2 回
for (const N of [16, 160]) for (const [name, o] of [['なにもない', { ph: 0 }], ['壁', { t: 0, ph: 0 }], ['π の位相', { ph: P }]]) { const k0 = chain(N, () => o.ph, { t: o.t ?? 1 }), k1 = chain(N, () => o.ph+P, { t: o.t ?? 1 }); out.three.push({ N, name, no0: k0.no, abs0: k0.abs, no1: k1.no, abs1: k1.abs }); }
require('fs').writeFileSync(__dirname+'/weave.json', JSON.stringify(out, (k, v) => typeof v === 'number' ? +v.toPrecision(5) : v));
for (const k of ['objects', 'width', 'noise', 'cost', 'dj', 'three']) { console.log(k); console.table(out[k]); } console.log(out.ham.filter(x => x.d%8 === 0));
