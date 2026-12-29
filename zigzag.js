// ジグザグ等式 (テレポーテーション) を m 段つなぐ。node zigzag.js [--test]
// 真空の分散 = 1。もつれの源は r の 2 モードスクイーズ (λ = tanh r)。
//  決定的: 測って補正する。1 段ごとに両方の振幅へ分散 n = 2(T e^{-2r} + 1-T) の雑音が足される (T = 源の両側の透過率)
//  選別:   もつれへの射影 (cup のダガー) に当たったときだけ残す。1 段 = (1-λ²) λ^{2n̂}
const assert = require('assert'), { rng, mean } = require('./sim.js');
const rOf = dB => dB*Math.LN10/20, lam = r => Math.tanh(r), noise = (dB, T = 1) => 2*(T*10**(-dB/10)+1-T);
// 半分だけを m 段送った 2 モードスクイーズ (入力 dBi) の対数ネガティビティ
function enDet(dBi, n) { const c = Math.cosh(2*rOf(dBi)), s = Math.sinh(2*rOf(dBi)), a = c, b = c+n, D = a*a+b*b+2*s*s, det = (a*b-s*s)**2; return Math.max(0, -Math.log2(Math.sqrt((D-Math.sqrt(D*D-4*det))/2))); }
const post = (dBi, dB, m) => { const li = lam(rOf(dBi)), l = lam(rOf(dB)), k = li*l**(2*m); return { E: Math.log2((1+k)/(1-k)), P: (1-l*l)**(2*m)*(1-li*li)/(1-k*k) }; };

// --- グレイコード: 8 段階 (3 ビット) の理想的な GKP 符号。ずれは最寄りの段へ丸める ---
const d = 8, LAB = { bin: j => j, gray: j => j^(j>>1) }, pop = x => x.toString(2).replace(/0/g, '').length;
const step = Math.sqrt(2*Math.PI/d)*Math.SQRT2; // 段の間隔 (真空の分散 = 1 の単位)。x も p も同じ
const Phi = z => { const N = 2000, h = z/N; let s = 0; for (let i = 0; i <= N; i++) s += (i === 0 || i === N ? 1 : i%2 ? 4 : 2)*Math.exp(-((i*h)**2)/2); return .5+s*h/3/Math.sqrt(2*Math.PI); };
function shifts(v) { const p = Array(d).fill(0), s = Math.sqrt(v); for (let k = -40; k <= 40; k++) { const c = z => z > 12 ? 1 : z < -12 ? 0 : Phi(z); p[((k%d)+d)%d] += c((k+.5)*step/s)-c((k-.5)*step/s); } return p; }
const conv = (a, b) => a.map((_, i) => a.reduce((s, x, j) => s+x*b[(i-j+d)%d], 0));
const flipX = (L, k) => mean(Array.from({length: d}, (_, j) => pop(LAB[L](j)^LAB[L]((j+k)%d))));
// p のずれ k は位相 ω^{kj}。ビットの言葉では Z の積の重ね合わせ。|係数|² で平均した、巻き込まれるビット数
function flipP(L, k) { let w = 0; for (let S = 0; S < d; S++) { let x = 0, y = 0; for (let j = 0; j < d; j++) { const s = pop(LAB[L](j)&S)%2 ? -1 : 1, t = 2*Math.PI*k*j/d; x += s*Math.cos(t)/d; y += s*Math.sin(t)/d; } w += pop(S)*(x*x+y*y); } return w; }

if (process.argv[2] === '--test') {
  const near = (a, b, t, m) => assert(Math.abs(a-b) < t, `${m}: ${a} vs ${b}`), g = rng(7);
  near(noise(0), 2, 1e-12, 'もつれなし = 古典限界'); near(enDet(10, 0), 2*rOf(10)/Math.LN2, 1e-9, '雑音なし');
  near(enDet(10, 1.99) > 0, 1, .1, '限界の手前'); near(enDet(10, 2), 0, 1e-9, '限界');
  // 決定的: 3 段を実際に測って補正する
  { const r = rOf(10), T = .9, a = Math.exp(r), b = Math.exp(-r), N = 2e5, o = []; for (let i = 0; i < N; i++) { let x = 0; for (let m = 0; m < 3; m++) { const u = a*g.g(), v = b*g.g(), q = Math.sqrt(T), w = Math.sqrt(1-T), xA = q*(u+v)/Math.SQRT2+w*g.g(), xB = q*(u-v)/Math.SQRT2+w*g.g(); x = xB+(x-xA); } o.push(x*x); } near(mean(o), 3*noise(10, T), .02, '3 段の雑音'); }
  // 選別: 光子数で cup と cap を直接つなぐ
  { const l = lam(rOf(10)), li = lam(rOf(10)), N = 200; let v = Array.from({length: N}, (_, n) => Math.sqrt(1-li*li)*li**n); for (let m = 0; m < 2; m++) { const cup = n => Math.sqrt(1-l*l)*l**n; v = v.map((x, n) => x*cup(n)*cup(n)); }
    const P = v.reduce((s, x) => s+x*x, 0), E = 2*Math.log2(v.reduce((s, x) => s+x, 0)/Math.sqrt(P)), q = post(10, 10, 2); near(P, q.P, 1e-9, '確率'); near(E, q.E, 1e-6, 'もつれ'); }
  { const p = shifts(.3), N = 4e5, c = Array(d).fill(0); near(p.reduce((a, b) => a+b), 1, 1e-6, '和'); for (let i = 0; i < N; i++) c[((Math.round(Math.sqrt(.3)*g.g()/step)%d)+d)%d]++; p.forEach((x, k) => near(c[k]/N, x, .003, 'ずれ '+k)); }
  near(flipX('gray', 1), 1, 1e-12, 'グレイ'); near(flipX('bin', 1), 1.75, 1e-12, '2 進'); near(flipP('bin', 1), [1, 2, 4].reduce((s, k) => s+Math.sin(Math.PI*k/8)**2, 0), 1e-9, '2 進の位相');
  // ABAB はグレイコードの一周: 各操作の後の (Aの偶奇, Bの偶奇) は 1 ビットずつ変わり、4 通りを 1 回ずつ通る
  { let a = 0, b = 0; const s = [...'ABAB'].map(c => (c === 'A' ? a ^= 1 : b ^= 1, a+2*b)); assert.deepEqual(s, [1, 3, 2, 0]); }
  console.log('ok'); process.exit();
}
const out = { chain: {}, limit: [], gkp: [], weight: {} };
for (const dB of [10, 15]) out.chain[dB] = Array.from({length: 41}, (_, m) => ({ m, det: enDet(10, m*noise(dB)), F: 1/(1+m*noise(dB)/2), ...post(10, dB, m) }));
for (const dB of [6, 10, 12, 15, 20]) out.limit.push({ dB, m: [1, .99, .95, .9].map(T => 2/noise(dB, T)) });
for (const L in LAB) out.weight[L] = { x: [1, 2, 3, 4].map(k => flipX(L, k)), p: [1, 2, 3, 4].map(k => flipP(L, k)) };
for (const dB of [12, 15, 18]) for (const m of [1, 5, 10, 20]) for (const mode of ['end', 'each']) {
  let p; if (mode === 'end') p = shifts(m*noise(dB)); else { const q = shifts(noise(dB)); p = q; for (let i = 1; i < m; i++) p = conv(p, q); }
  const r = { dB, m, mode, sym: 1-p[0] }; for (const L in LAB) { r[L+'X'] = p.reduce((s, x, k) => s+x*flipX(L, k), 0)/3; r[L+'P'] = p.reduce((s, x, k) => s+x*flipP(L, k), 0)/3; } out.gkp.push(r); }
require('fs').writeFileSync(__dirname+'/zigzag.json', JSON.stringify(out, (k, v) => typeof v === 'number' ? +v.toPrecision(5) : v));
for (const dB in out.chain) console.log(dB+'dB', out.chain[dB].filter(r => [1,2,5,9,10,20,31,32].includes(r.m)).map(r => `m${r.m} det ${r.det.toFixed(3)} F ${r.F.toFixed(3)} post ${r.E.toFixed(3)} P ${r.P.toExponential(1)}`).join('\n     '));
console.log(out.limit.map(r => r.dB+'dB '+r.m.map(x => x.toFixed(1)).join(' ')).join('\n')); console.log(JSON.stringify(out.weight));
for (const r of out.gkp) console.log(Object.entries(r).map(([k, v]) => k+' '+(typeof v === 'number' ? +v.toFixed(5) : v)).join('  '));
