// 実験 10: 損失があるとき、何回に分けて漏らすのがよいか。node zeno.js [--test]
// 道 a (手元) と道 b (壁のある側)。1 周 = 角度 π/2N の鏡 → b に壁 → 両方に同じ損失 e。N 周後に a にいれば「壁あり」、b なら「壁なし」と答える
const { rng, mean, sem } = require('./sim.js'), assert = require('assert');
// t = 壁の透過率 (0 完全な壁, 1 壁なし), over = 鏡の回しすぎの割合, rot = 1 周ごとの鏡の乱れ (角度に対する割合), ph = 1 周ごとの位相の乱れ (rad)
function run(N, { e = 0, t = 0, over = 0, rot = 0, ph = 0, r = null } = {}) { let a = [1, 0], b = [0, 0], abs = 0, left = 1; const h = Math.PI/2/N, q = Math.sqrt(t);
  for (let k = 0; k < N; k++) { const g = h*(1+over+(rot ? rot*r.g() : 0)), c = Math.cos(g), s = Math.sin(g), x = a, y = b; a = [c*x[0]-s*y[0], c*x[1]-s*y[1]]; b = [s*x[0]+c*y[0], s*x[1]+c*y[1]];
    abs += left*(1-t)*(b[0]**2+b[1]**2); b = [q*b[0], q*b[1]]; if (ph) { const f = ph*r.g(), C = Math.cos(f), S = Math.sin(f); b = [C*b[0]-S*b[1], S*b[0]+C*b[1]]; } left *= 1-e; }
  return { stay: left*(a[0]**2+a[1]**2), move: left*(b[0]**2+b[1]**2), abs }; }
const dose = (z, eta = 1) => z.abs/(z.abs+eta*z.stay); // 「壁あり」と分かるか壁に当たるまでやり直したとき、壁に当てて終わる割合
function argbest(f, lo, hi) { let b = null; for (let N = lo; N <= hi; N++) { const v = f(N); if (!b || v > b.v) b = { N, v }; } return b; }
let X = 1.5; for (let i = 0; i < 200; i++) X = 2*(1-Math.exp(-X)); // x = 2(1-e^-x) の解。当たりにくさの最適は N = X/e
const D = Math.PI**2/4*(Math.exp(X)-1)/X**2; // 近似: 当てて終わる見込みの比 = D e
module.exports = { run, dose };
if (require.main !== module) return;
if (process.argv[2] === '--test') { const near = (a, b, t, m) => assert(Math.abs(a-b) < t, `${m}: ${a} ${b}`);
  near(run(10).stay, .7805, 1e-4, '10 回で 78%'); near(run(100).stay, .9756, 1e-4, '100 回で 98%'); near(run(1).abs, 1, 1e-12, '1 回なら必ず当たる'); near(run(2).stay, .25, 1e-12, '2 回');
  for (const N of [1, 7, 50]) { near(run(N, { t: 1 }).move, 1, 1e-12, '壁なしなら必ず移る'); const z = run(N, { t: .3 }); near(z.stay+z.move+z.abs, 1, 1e-12, '合計'); near(run(N, { t: 1, over: .05 }).stay, Math.sin(Math.PI*.025)**2, 1e-12, '回しすぎは N によらない'); }
  for (const e of [.001, .003]) { near(argbest(N => run(N, { e }).stay, 2, 300).N*Math.sqrt(e)/(Math.PI/2), 1, .02, '√ の式'); const b = argbest(N => -dose(run(N, { e })), 2, 4000); near(b.N*e/X, 1, .01, '1.59/e'); near(-b.v/(1+b.v)/(D*e), 1, .02, '3.8e'); }
  console.log('ok', 'X', X.toFixed(4), 'D', D.toFixed(4)); process.exit(); }
const out = { X, D, opt: [], curves: {}, semi: [], over: [], noise: [], eta: [] };
for (const e of [.0003, .001, .003, .01, .03, .05, .1]) { const H = Math.ceil(4/e), one = argbest(N => run(N, { e }).stay, 2, Math.min(H, 400)), ds = argbest(N => -dose(run(N, { e })), 2, H), a = run(one.N, { e }), b = run(ds.N, { e });
  out.opt.push({ e, N1: one.N, S1: a.stay, dose1: dose(a), laps1: one.N/a.stay, N2: ds.N, S2: b.stay, dose2: dose(b), laps2: ds.N/b.stay }); }
for (const e of [0, .001, .01, .05]) out.curves[e] = [...new Set(Array.from({ length: 80 }, (_, i) => Math.round(2*10**(i*3/79))))].map(N => { const z = run(N, { e }); return [N, z.stay, dose(z)]; });
// 半透明の壁: 1 周の損失 1%。壁あり → 「あり」と答える割合 (届いた光のうち)
for (const e of [0, .01]) for (const t of [0, .1, .3, .5, .7, .9]) { const ok = N => { const z = run(N, { e, t }); return z.stay; }, b = argbest(ok, 2, 1500), z = run(b.N, { e, t }), z16 = run(16, { e, t }); out.semi.push({ e, t, N: b.N, stay: z.stay, wrong: z.move, abs: z.abs, stay16: z16.stay, wrong16: z16.move, abs16: z16.abs }); }
for (const over of [0, .01, .02, .05, .1]) out.over.push({ over, absent: run(16, { t: 1, over }).stay, wall: run(16, { over }).stay });
for (const [name, k] of [['rot', .1], ['rot', .3], ['ph', .05], ['ph', .1], ['ph', .2]]) for (const N of [16, 160]) { const f = t => Array.from({ length: 2000 }, (_, i) => run(N, { t, [k && name]: k, r: rng(i+1) }).stay), a = f(1), w = f(0); out.noise.push({ name, k, N, absent: mean(a), sem: sem(a), wall: mean(w) }); }
for (const eta of [1, .9, .7, .5]) { const b = argbest(N => -dose(run(N, { e: .01 }), eta), 2, 400), s = argbest(N => eta*run(N, { e: .01 }).stay, 2, 400); out.eta.push({ eta, N1: s.N, S1: s.v, N2: b.N, dose: -b.v }); }
require('fs').writeFileSync(__dirname+'/zeno.json', JSON.stringify(out, (k, v) => typeof v === 'number' ? +v.toPrecision(5) : v));
for (const k of ['opt', 'semi', 'over', 'noise', 'eta']) { console.log(k); console.table(out[k]); }
