// 実験 16: 光に弱い物を調べるとき、普通に光を当てる方法に比べて、吸収される光を何分の 1 にできるか。node gain.js [--test]
// 物の透過率 T (0 = 完全な壁), 1 周の損失 e, 残った位相のずれ p (rad/周, ずっと同じ), 検出器の効率 eta。「ある」と「ない」を見分ける
// 物差し: 見分ける力 (チェルノフ情報量 C) ÷ 「ある」ときに物が吸収する光子数。間違いを同じだけ減らすのに必要な吸収量は、この逆数に比例する (何度も測るときの極限)
const assert = require('assert'), fs = require('fs'), Z = require('./zeno.js'), PI = Math.PI;
function lap(N, T, e, p) { const c = Math.cos(PI/2/N), s = Math.sin(PI/2/N), q = Math.sqrt(T), C = q*Math.cos(p), S = q*Math.sin(p); let a = 1, ai = 0, b = 0, bi = 0, abs = 0, left = 1; for (let k = 0; k < N; k++) { [a, b, ai, bi] = [c*a-s*b, s*a+c*b, c*ai-s*bi, s*ai+c*bi]; abs += left*(1-T)*(b*b+bi*bi); [b, bi] = [C*b-S*bi, S*b+C*bi]; left *= 1-e; } return { a: left*(a*a+ai*ai), b: left*(b*b+bi*bi), abs }; }
function chernoff(P, Q) { const f = s => { let t = 0; P.forEach((x, i) => { if (x > 0 && Q[i] > 0) t += x**s*Q[i]**(1-s); }); return t; }; let lo = 0, hi = 1; for (let i = 0; i < 60; i++) { const x = lo+(hi-lo)/3, y = hi-(hi-lo)/3; if (f(x) < f(y)) hi = y; else lo = x; } return -Math.log(f((lo+hi)/2)); } // f は s について凸
const three = (z, eta) => { const x = eta*z.a, y = eta*z.b; return [x, y, 1-x-y]; };
const loop = (N, T, e, p, eta) => { const w = lap(N, T, e, p); return chernoff(three(w, eta), three(lap(N, 1, e, p), eta))/w.abs; };
const direct = (T, e, eta) => chernoff([eta*(1-e)*T, 1-eta*(1-e)*T], [eta*(1-e), 1-eta*(1-e)])/(1-T); // 1 回だけ通す
const Ns = [...new Set(Array.from({ length: 70 }, (_, i) => Math.round(2*1500**(i/69))))];
function best(T, e, p, eta) { let b = { v: 0 }; for (const N of Ns) { const v = loop(N, T, e, p, eta); if (v > b.v) b = { N, v }; } return { N: b.N, gain: b.v/direct(T, e, eta) }; } // gain = 何分の 1 か
if (process.argv[2] === '--test') { const near = (a, b, t, m) => assert(Math.abs(a-b) < t, `${m}: ${a} ${b}`);
  for (const [N, T, e, p] of [[16, 0, .01, 0], [30, .5, .003, .02], [50, 1, 0, .1]]) { const a = lap(N, T, e, p), b = Z.run(N, { t: T, e, ph: p, r: { g: () => 1 } }); near(a.a, b.stay, 1e-12, '実験 10 と一致'); near(a.b, b.move, 1e-12, '同じ'); near(a.abs, b.abs, 1e-12, '吸収も'); }
  near(chernoff([.5, .5], [.5, .5]), 0, 1e-12, '区別なし'); near(chernoff([0, 1], [.9, .1]), Math.log(10), 1e-6, '片側だけの間違い'); near(chernoff([.2, .8], [.8, .2]), -Math.log(2*Math.sqrt(.16)), 1e-9, '対称');
  { // 総当たり: n 個の二項分布で、最良の判定の間違いが e^{-nC} の速さで減る
    const er = n => { let t = 0, l = 0; for (let k = 0; k <= n; k++) { if (k) l += Math.log((n-k+1)/k); t += Math.min(Math.exp(l+k*Math.log(.45)+(n-k)*Math.log(.55)), Math.exp(l+k*Math.log(.9)+(n-k)*Math.log(.1)))/2; } return t; }; near(Math.log(er(400)/er(800))/400, chernoff([.45, .55], [.9, .1]), .003, '減る速さ'); }
  console.log('ok'); process.exit(); }
const out = []; for (const T of [0, .1, .5, .9]) for (const e of [.001, .01, .05]) for (const p of [0, .003, .01, .03, .1]) out.push({ T, e, p, ...best(T, e, p, .9) });
const eta = [.5, .9, .99].map(h => ({ eta: h, ...best(0, .01, .01, h) }));
fs.writeFileSync(__dirname+'/gain.json', JSON.stringify({ out, eta }, (k, v) => typeof v === 'number' ? +v.toPrecision(4) : v));
for (const T of [0, .1, .5, .9]) { console.log('T', T); console.table(Object.fromEntries([.001, .01, .05].map(e => ['e '+e, Object.fromEntries(out.filter(q => q.T === T && q.e === e).map(q => ['p '+q.p, q.gain.toFixed(2)+' (N '+q.N+')']))]))); } console.table(eta);
