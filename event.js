// 怪しいときだけ測り直す訂正。node event.js --test | <条件番号 0..3>
// 模型は interval.js と同じ。ここでは実際に動かさず、ずれの推定だけを更新する (同じことになる)。
// 測定で分かるのは STEP で割った余りだけ → 推定は「平均の違う同じ幅の山」の混合になる
const fs = require('fs'), assert = require('assert'), { rng, mean } = require('./sim.js');
const STEP = Math.sqrt(2*Math.PI), M = 100, sOf = dB => 10**(-dB/10), near = d => d-STEP*Math.round(d/STEP), par = m => ((Math.round(m/STEP)%2)+2)%2;
const CASES = [[.003, 12], [.003, 14], [.01, 14], [.01, 16]];
class Q { static cap = 10; // 片方の振幅。cap は残す候補の数
  constructor(r, s) { this.r = r; this.s = s; this.q = Math.sqrt(s); this.e = this.q*r.g(); this.P = s; this.c = [[0, 1]]; }
  add(v) { this.e += Math.sqrt(v)*this.r.g(); this.P += v; }
  measure(single) { const { s, P } = this, y = near(this.e+this.q*this.r.g()), V = P+s, g = P/V, o = [];
    for (const [m, w] of this.c) { const n0 = near(y-m); for (let j = -1; j <= 1; j++) { const n = n0+j*STEP, l = w*Math.exp(-n*n/2/V); if (l > 0) o.push([m+g*n, l]); } }
    o.sort((a, b) => b[1]-a[1]); this.P = P*s/V;
    const k = []; for (const [m, w] of o) { if (w < 1e-6*o[0][1]) break; const z = k.find(c => { const d = (m-c[0])/(2*STEP); return Math.abs(d-Math.round(d))*2*STEP < 1e-3; }); if (z) z[1] += w; else if (k.length < Q.cap) k.push([m, w]); }
    if (single) k.length = 1; const t = k.reduce((a, c) => a+c[1], 0); for (const c of k) c[1] /= t; this.c = k; }
  doubt() { const m = this.c[0][0], lim = Math.sqrt(this.P+this.s); let w = 0; for (const c of this.c) if (Math.abs(near(c[0]-m)) > lim) w += c[1]; return w; } // もう一度測れば区別できる候補の重み
  wrong() { // 最後は余りを正確に読み、推定と合わせて偶奇を決める
    const y = near(this.e), v = [0, 0], a = this.c.map(([m]) => Math.min(...[-1, 0, 1].map(j => (near(y-m)+j*STEP)**2))), lo = Math.min(...a);
    this.c.forEach(([m, w]) => { const n0 = near(y-m); for (let j = -2; j <= 2; j++) { const z = m+n0+j*STEP; v[par(z)] += w*Math.exp((lo-(n0+j*STEP)**2)/2/this.P); } });
    return (v[1] > v[0] ? 1 : 0) !== par(this.e); }
}
// inj: 測らずに雑音だけを足す確率 (測り直しの費用を測るため)。one は片側だけの失敗確率
// k 段ごとに x, p を測る。th: 怪しさの閾値 (null = 測り直さない)。pr: 怪しさを見ずに確率 pr で測り直す対照。1 回の訂正で各 max 回まで
function sim({ k, th = null, pr = 0, single = false, max = 3, inj = 0 }, eps, dB, N, seed) { const r = rng(seed), h = rng(seed+7e6), s = sOf(dB); let one = 0, bad = 0, cnt = 0, slots = 0, extra = 0;
  for (let t = 0; t < N; t++) { const x = new Q(r, s), p = new Q(r, s);
    for (let i = 1; i <= M; i++) { x.add(2*eps); p.add(2*eps); if (i%k || i === M) continue;
      for (const [a, b] of [[x, p], [p, x]]) { slots++; a.measure(single); b.add(s); cnt++; if (inj && h() < inj) { b.e += b.q*h.g(); b.P += s; }
        for (let j = 0; j < max && (th !== null ? a.doubt() > th : r() < pr); j++) { a.measure(single); b.add(s); cnt++; extra++; } } }
    const u = x.wrong(), v = p.wrong(); one += (u+v)/2; if (u || v) bad++; }
  const f = bad/N; return { f, se: Math.sqrt(f*(1-f)/N), n: cnt/N, extra: extra/slots, one: one/N }; }
module.exports = { Q, sim, CASES, M, sOf, rng }; if (require.main !== module) return;
if (process.argv[2] === '--test') { // 1 山だけの推定は interval.js (分布を追う計算) に一致するはず
  const I = JSON.parse(fs.readFileSync(__dirname+'/interval.json'));
  for (const [e, d, k] of [[.003, 12, 10], [.01, 14, 1], [.003, 14, 2]]) { const a = I.curve[`${e} ${d} kalman`][I.KS.indexOf(k)], b = sim({ k, single: true }, e, d, 20000, 3); console.log(e, d, k, a.toFixed(4), b.f.toFixed(4), '±', b.se.toFixed(4)); assert(Math.abs(a-b.f) < 4*b.se+.02*a); }
  console.log('ok'); process.exit(); }
const i = +process.argv[2], [eps, dB] = CASES[i], N = +process.argv[3] || 20000, out = [];
for (const k of [1, 2, 3, 5, 10]) { const go = (name, o) => { const r = { eps, dB, k, name, ...sim({ k, ...o }, eps, dB, N, 100*i+k) }; out.push(r); console.log(`${eps} ${dB}dB k${k} ${name.padEnd(7)} 失敗 ${(r.f*100).toFixed(2)}±${(r.se*100).toFixed(2)}%  測定 ${r.n.toFixed(1)}  追加率 ${r.extra.toFixed(3)}`); return r; };
  go('single', { single: true }); go('bayes', {}); const e = go('event', { th: .02 }); go('random', { pr: e.extra/(1+e.extra) }); }
fs.writeFileSync(`${__dirname}/event-${i}.json`, JSON.stringify(out, (k, v) => typeof v === 'number' ? +v.toPrecision(5) : v));
