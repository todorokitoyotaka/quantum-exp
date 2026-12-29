// ループ回路の鏡を、周期 / フィボナッチ / ランダムの順で切り替える実験 (prompt.txt の案 A)
// 1 個の光子を「前のパルス」「後のパルス」に分けた 2 モード。1 周ごとに 位相の揺らぎ → 鏡の操作。
//   A = 全部入れ替える鏡 (X, π 回転)   B = 片方の位相を反転 (Z, π 回転)
// 損失はどちらのモードにも同じだけかかるとし、順番の比較からは外す (残る光は 0.99^周 など)。
// 状態は単位四元数 [w,x,y,z] = w - i(xX+yY+zZ)。実行: node sim.js  検証: node sim.js --test
const fs = require('fs'), path = require('path');
const N = 144; // 周回数 (フィボナッチ数)

const mul = (a, b) => [
  a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
  a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]];
const rx = t => [Math.cos(t/2), Math.sin(t/2), 0, 0], rz = t => [Math.cos(t/2), 0, 0, Math.sin(t/2)];
// 全入力状態で平均した忠実度。w = 理想との重なり
const fid = (u, v) => { const w = u[0]*v[0]+u[1]*v[1]+u[2]*v[2]+u[3]*v[3]; return (2*w*w+1)/3; };

function rng(seed) { // mulberry32
  let s = seed >>> 0;
  const u = () => { s = s + 0x6D2B79F5 >>> 0; let t = Math.imul(s ^ s>>>15, 1|s); t = t + Math.imul(t ^ t>>>7, 61|t) ^ t; return ((t ^ t>>>14)>>>0)/4294967296; };
  u.g = () => Math.sqrt(-2*Math.log(1-u()))*Math.cos(2*Math.PI*u());
  return u;
}
let fib = 'A', prev = 'B'; while (fib.length < N) [fib, prev] = [fib+prev, fib]; fib = fib.slice(0, N);
const shuffle = r => { const a = [...fib]; for (let i = a.length-1; i > 0; i--) { const j = Math.floor(r()*(i+1)); [a[i], a[j]] = [a[j], a[i]]; } return a.join(''); };
const SEQ = {
  keep: () => '-'.repeat(N),
  ab: () => 'AB'.repeat(N/2),
  p5: () => 'ABAAB'.repeat(N).slice(0, N), // フィボナッチとほぼ同じ比率 (3:2) の周期
  fib: () => fib,
  rand: shuffle,                            // フィボナッチと同じ個数を並べ替え
};
// noise[k] = k 周目の位相のずれ (rad), ex, ez = A, B の π 回転の過不足の割合。毎周の忠実度を返す
function run(seq, noise, ex = 0, ez = ex, jit = null) { // jit[k] = k 周目だけの回しすぎ
  let u = [1,0,0,0], v = u; const out = [];
  for (let k = 0; k < seq.length; k++) {
    if (noise) u = mul(rz(noise[k]), u);
    const c = seq[k];
    if (c !== '-') { const isA = c === 'A' || c === 'a', R = isA ? rx : rz, g = c < 'a' ? Math.PI : -Math.PI, e = (isA ? ex : ez)+(jit ? jit[k] : 0); // 小文字 = 逆回転
      u = mul(R(g*(1+e)), u); v = mul(R(g), v); }
    out.push(fid(u, v));
  }
  return out;
}
const mean = a => a.reduce((x, y) => x+y, 0)/a.length;
const sem = a => { const m = mean(a); return Math.sqrt(a.reduce((s, x) => s+(x-m)**2, 0)/(a.length-1)/a.length); };

// 雑音の種類。強さはどれも 1 周あたりの実効値 rms (rad) にそろえる
const NOISE = {
  slow: (r, s) => { const d = s*r.g(); return Array(N).fill(d); },
  white: (r, s) => Array.from({length: N}, () => s*r.g()),
  pink: (r, s) => { // 1/f: 周波数ごとに振幅 ∝ f^-1/2 の波を足す
    const M = N*8, w = []; let p = 0;
    for (let m = 1; m <= M/2; m++) { const a = m**-0.5; w.push([a*r.g(), a*r.g(), 2*Math.PI*m/M]); p += a*a; }
    return Array.from({length: N}, (_, k) => s*w.reduce((t, [a, b, o]) => t+a*Math.cos(o*k)+b*Math.sin(o*k), 0)/Math.sqrt(p)); },
};
const memo = new Map(), once = (k, f) => { if (!memo.has(k)) memo.set(k, f()); return memo.get(k); }; // 同じ雑音は 1 回だけ作る
function trials(name, gen, n, eps = 0) { // 全順番に同じ雑音を当てる
  const all = []; for (let i = 0; i < n; i++) { const noise = once(gen.id+':'+i, () => gen(rng(1000+i))); all.push(run(SEQ[name](rng(9e6+i)), noise, eps)); }
  return { curve: Array.from({length: N}, (_, k) => mean(all.map(a => a[k]))), end: mean(all.map(a => a[N-1])), sem: sem(all.map(a => a[N-1])) };
}
const tone = (f, a, ph) => once(['t', f, a, ph].join(), () => Array.from({length: N}, (_, k) => a*Math.SQRT2*Math.cos(2*Math.PI*f*k+ph)));
function sweepAt(name, f, a, nSeq) { const x = []; const S = name === 'rand' ? nSeq : 1;
  for (let i = 0; i < S; i++) { const q = SEQ[name](rng(9e6+i)); for (let p = 0; p < 8; p++) x.push(1-run(q, tone(f, a, Math.PI*p/8))[N-1]); }
  return mean(x); }

module.exports = { mul, rx, rz, run, rng, mean, sem, NOISE, SEQ };
if (require.main !== module) return;
if (process.argv.includes('--test')) {
  const assert = require('assert');
  assert(fib.startsWith('ABAABABAABAAB')); assert.equal([...fib].filter(c => c === 'A').length, 89);
  for (const n in SEQ) assert(Math.abs(run(SEQ[n](rng(1)), null)[N-1]-1) < 1e-12, n+': 雑音なしなら 1');
  // 位相だけの雑音は厳密に解ける: F = (2cos²(Σ s_k δ_k /2)+1)/3, s は A のたびに反転
  for (const n in SEQ) for (let i = 0; i < 20; i++) { const r = rng(i), q = SEQ[n](r), d = NOISE.white(r, 0.1);
    let s = 1, t = 0; for (let k = 0; k < N; k++) { t += s*d[k]; if (q[k] === 'A') s = -s; }
    assert(Math.abs(run(q, d)[N-1]-(2*Math.cos(t/2)**2+1)/3) < 1e-10, n); }
  // 白色雑音の期待値: F = 2/3 + exp(-Nσ²/2)/3 (順番によらない)
  const w = trials('fib', Object.assign(r => NOISE.white(r, 0.1), {id: 'test'}), 4000); assert(Math.abs(w.end-(2/3+Math.exp(-N*0.01/2)/3)) < 4*w.sem);
  console.log('ok'); process.exit();
}

const names = Object.keys(SEQ), T = 2000, S = 0.05, out = { N, T, S, noise: {}, sweep: { f: [] }, eps: { x: [] }, amp: {} };
for (const k in NOISE) { out.noise[k] = {}; for (const n of names) out.noise[k][n] = trials(n, Object.assign(r => NOISE[k](r, S), {id: k}), T); }
for (const n of names) { out.sweep[n] = []; out.eps[n] = []; }
for (let i = 0; i <= 250; i++) { const f = i/500; out.sweep.f.push(f); for (const n of names) out.sweep[n].push(sweepAt(n, f, S, 200)); }
for (let i = -20; i <= 20; i++) { const e = i/200; out.eps.x.push(e); for (const n of names) out.eps[n].push(n === 'rand' ? mean(Array.from({length: 400}, (_, j) => 1-run(SEQ.rand(rng(9e6+j)), null, e)[N-1])) : 1-run(SEQ[n](), null, e)[N-1]); }
const rd = (k, v) => typeof v === 'number' && !Number.isInteger(v) ? +v.toPrecision(5) : v;
fs.writeFileSync(path.join(__dirname, 'results.json'), JSON.stringify(out, rd));
for (const k in NOISE) console.log(k, names.map(n => `${n} ${(1-out.noise[k][n].end).toFixed(4)}±${out.noise[k][n].sem.toFixed(4)}`).join('  '));
for (const n of names) { const a = out.sweep[n], m = Math.max(...a); console.log('sweep', n, 'mean', mean(a).toFixed(4), 'worst', m.toFixed(4), 'at', out.sweep.f[a.indexOf(m)], 'frac>0.05', (a.filter(x => x > .05).length/a.length).toFixed(3)); }
for (const e of [.01, .02, .05, .1]) console.log('eps', e, names.map(n => `${n} ${out.eps[n][out.eps.x.indexOf(e)].toFixed(4)}`).join('  '));
