// GKP 符号 (1 量子ビット) を何段ごとに直すか。node interval.js [--test]
// 真空の分散 = 1。1 段の損失 ε を直前の増幅で補うと、両方の振幅に分散 n = 2ε の雑音が入る。
// 訂正 1 回 = x を測って直す → p を測って直す。測定の雑音は s = 10^(-dB/10)、測った反対側にも s が入る。
// gain 'full' = 測定値どおりに直す, 'kalman' = 事前分散 P から P/(P+s) 倍だけ直す
const assert = require('assert'), { rng, mean } = require('./sim.js');
const STEP = Math.sqrt(2*Math.PI), M = 100, sOf = dB => 10**(-dB/10);
const segs = (k, m = M) => { const a = Array(Math.floor(m/k)).fill(k); if (m%k) a.push(m%k); return a; };
// ずれの分布を 2 格子ぶんの円周 (G 点) の上で追う。独立の仮定は使わない
const G = 240, h = 2*STEP/G, wrap = i => ((i%G)+G)%G;
const gauss = V => { const w = new Float64Array(G), c = Math.ceil(8*Math.sqrt(V)/h); let t = 0; for (let i = -c; i <= c; i++) { const g = Math.exp(-((i*h)**2)/2/V); w[wrap(i)] += g; t += g; } return w.map(x => x/t); };
const memo = new Map(), once = (k, f) => { if (!memo.has(k)) memo.set(k, f()); return memo.get(k); };
const blur = (d, V) => { const w = once('g'+V.toPrecision(8), () => gauss(V)), o = new Float64Array(G); for (let i = 0; i < G; i++) if (d[i] > 1e-18) for (let j = 0; j < G; j++) o[(i+j)%G] += d[i]*w[j]; return o; };
const fixK = (s, g) => once(`k${s} ${g.toFixed(4)}`, () => { const w = gauss(s), K = new Float64Array(G*G); // K[e][e'] : 測って c = (e+a を格子へ丸めた余り) の g 倍を引く
  for (let e = 0; e < G; e++) for (let a = 0; a < G; a++) { if (w[a] < 1e-18) continue; let c = (e+a)%(G/2); const put = (c, q) => { const t = e-g*c, f = Math.floor(t), r = t-f; K[e*G+wrap(f)] += q*(1-r); K[e*G+wrap(f+1)] += q*r; };
    if (c === G/4) { put(c, w[a]/2); put(-c, w[a]/2); } else put(c > G/4 ? c-G/2 : c, w[a]); } return K; });
const apply = (d, K) => { const o = new Float64Array(G); for (let i = 0; i < G; i++) { const x = d[i]; if (x > 1e-18) for (let j = 0; j < G; j++) o[j] += x*K[i*G+j]; } return o; };
const flipped = d => { let p = (d[G/4]+d[3*G/4])/2; for (let i = G/4+1; i < 3*G/4; i++) p += d[i]; return p; };
function fail(k, eps, dB, gain, m = M) { // x か p のどちらかが反転する確率
  const n = 2*eps, s = sOf(dB), g = segs(k, m); let x = gauss(s), p = x, X = s, P = s;
  g.forEach((L, i) => { x = blur(x, L*n); p = blur(p, L*n); X += L*n; P += L*n; if (i === g.length-1) return; // 最後は理想的に読む
    const gn = V => gain === 'full' ? 1 : V/(V+s), post = V => gain === 'full' ? s : V*s/(V+s);
    x = blur(apply(x, fixK(s, gn(X))), s); X = post(X)+s; P += s; p = apply(blur(p, s), fixK(s, gn(P))); P = post(P); });
  return 1-(1-flipped(x))*(1-flipped(p)); }
function mc(k, eps, dB, gain, N, seed) { const r = rng(seed), n = 2*eps, s = sOf(dB), q = Math.sqrt(s), g = segs(k); let bad = 0;
  for (let t = 0; t < N; t++) { let x = q*r.g(), p = q*r.g(), X = s, P = s; // x, p = 正しい格子点からのずれ (丸めずに追う)
    g.forEach((L, i) => { const w = Math.sqrt(L*n); x += w*r.g(); p += w*r.g(); X += L*n; P += L*n; if (i === g.length-1) return;
      const fix = (e, V) => { const y = e+q*r.g(), c = y-STEP*Math.round(y/STEP); return e-(gain === 'full' ? 1 : V/(V+s))*c; }, post = V => gain === 'full' ? s : V*s/(V+s);
      x = fix(x, X)+q*r.g(); X = post(X)+s; P += s; p = fix(p+q*r.g(), P); P = post(P); });
    if (Math.round(x/STEP)%2 || Math.round(p/STEP)%2) bad++; } return bad/N; }
const KS = [1, 2, 3, 4, 5, 6, 8, 10, 13, 17, 20, 25, 34, 50, 100];
const best = (eps, dB, gain) => { let b = { f: 2 }; for (const k of KS) { const f = fail(k, eps, dB, gain); if (f < b.f*(1-1e-9)) b = { k, f }; } return b; };
if (process.argv[2] === '--test') {
  for (const [k, e, dB, i] of [[1, .01, 11, 1], [5, .01, 10, 2], [10, .01, 12, 3], [25, .003, 10, 4], [100, .01, 12, 5], [3, .03, 12, 6]]) for (const g of ['full', 'kalman']) { const N = 60000, a = fail(k, e, dB, g), b = mc(k, e, dB, g, N, i), se = Math.sqrt(a*(1-a)/N); console.log(`k${k} loss${e} ${dB}dB ${g}: 分布 ${a.toFixed(4)} 乱数 ${b.toFixed(4)} (±${se.toFixed(4)})`); assert(Math.abs(a-b) < 4*se+.01*a); }
  console.log('ok'); process.exit();
}
const DB = [8, 10, 12, 14, 16], EPS = [.001, .003, .01, .03], out = { KS, curve: {}, best: [], dBneed: [] };
for (const e of [.003, .01]) for (const dB of DB) out.curve[`${e} ${dB} kalman`] = KS.map(k => fail(k, e, dB, 'kalman'));
for (const eps of EPS) for (const dB of DB) { const f = best(eps, dB, 'full'), k = best(eps, dB, 'kalman'); out.best.push({ eps, dB, full: f, kalman: k, none: fail(M, eps, dB, 'full'), each: fail(1, eps, dB, 'kalman') }); }
for (const eps of EPS) for (const g of ['full', 'kalman']) { let a = 10, b = 22; for (let i = 0; i < 10; i++) { const c = (a+b)/2; if (best(eps, c, g).f > .01) a = c; else b = c; } out.dBneed.push({ eps, g, dB: b, k: best(eps, b, g).k }); }
require('fs').writeFileSync(__dirname+'/interval.json', JSON.stringify(out, (k, v) => typeof v === 'number' ? +v.toPrecision(5) : v));
for (const r of out.best) console.log(`loss ${r.eps} GKP ${r.dB}dB  full k${r.full.k} ${r.full.f.toExponential(2)}  kalman k${r.kalman.k} ${r.kalman.f.toExponential(2)}  each ${r.each.toExponential(2)} none ${r.none.toExponential(2)}`);
console.log(out.dBneed.map(r => `${r.eps} ${r.g} ${r.dB.toFixed(2)}dB k${r.k}`).join('\n'));
