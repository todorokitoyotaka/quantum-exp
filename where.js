// 潰した情報はどこへ行くか。node where.js [--test]
// 秘密の量子ビットと最大にもつれた「控え」R を置き、R との相互情報量 I(R:A) で「A にどれだけ情報があるか」を測る (0〜2)。全体は純粋状態なので I(R:手元)+I(R:それ以外) = 2
const fs = require('fs'), assert = require('assert');
class S { // 実数の状態ベクトル。使うゲートはすべて実数
  constructor(n) { this.n = n; this.v = new Float64Array(1<<n); this.v[0] = 1; }
  h(a) { const b = 1<<a, q = Math.SQRT1_2, v = this.v; for (let i = 0; i < v.length; i++) if (!(i&b)) { const x = v[i], y = v[i|b]; v[i] = q*(x+y); v[i|b] = q*(x-y); } return this; }
  cx(c, a) { const b = 1<<a, k = 1<<c, v = this.v; for (let i = 0; i < v.length; i++) if (i&k && !(i&b)) { const x = v[i]; v[i] = v[i|b]; v[i|b] = x; } return this; }
  cz(c, a) { const m = 1<<a|1<<c, v = this.v; for (let i = 0; i < v.length; i++) if ((i&m) === m) v[i] = -v[i]; return this; }
  z(a) { const v = this.v; for (let i = 0; i < v.length; i++) if (i>>a&1) v[i] = -v[i]; return this; }
  ry(a, t) { const b = 1<<a, c = Math.cos(t), s = Math.sin(t), v = this.v; for (let i = 0; i < v.length; i++) if (!(i&b)) { const x = v[i], y = v[i|b]; v[i] = c*x-s*y; v[i|b] = s*x+c*y; } return this; }
  bs(a, e, t) { const A = 1<<a, B = 1<<e, c = Math.cos(t), s = Math.sin(t), v = this.v; for (let i = 0; i < v.length; i++) if (i&A && !(i&B)) { const j = i^A^B, x = v[i], y = v[j]; v[i] = c*x-s*y; v[j] = s*x+c*y; } return this; } // 半透明の鏡。1 = 光子あり
  ent(A) { let q = A; if (q.length > this.n/2) q = [...Array(this.n).keys()].filter(i => !A.includes(i)); const o = [...Array(this.n).keys()].filter(i => !q.includes(i)), d = 1<<q.length, D = 1<<o.length, pos = (l, k) => l.reduce((s, b, j) => s|(k>>j&1)<<b, 0), P = Array.from({ length: d }, (_, k) => pos(q, k)), O = Array.from({ length: D }, (_, k) => pos(o, k));
    const m = Array.from({ length: d }, () => new Float64Array(d)); for (let i = 0; i < d; i++) for (let j = 0; j <= i; j++) { let s = 0; for (const x of O) s += this.v[P[i]|x]*this.v[P[j]|x]; m[i][j] = m[j][i] = s; } return -eig(m).reduce((s, p) => s+(p > 1e-14 ? p*Math.log2(p) : 0), 0); }
  I(A) { return A.length ? 1+this.ent(A)-this.ent([0, ...A]) : 0; } // R は 0 番で、エントロピーは常に 1
  bell(a) { let s = 0; const b = 1<<a, r = this.v.length, acc = new Float64Array(r); for (let i = 0; i < r; i++) if (!(i&1) === !(i&b)) acc[i&~1&~b] += this.v[i]*Math.SQRT1_2; for (const x of acc) s += x*x; return s; } // 初めの状態に戻った割合
}
function eig(m) { const n = m.length; for (let sw = 0; sw < 60; sw++) { let off = 0; for (let i = 0; i < n; i++) for (let j = 0; j < i; j++) off += m[i][j]**2; if (off < 1e-24) break;
  for (let p = 0; p < n; p++) for (let q = p+1; q < n; q++) { if (Math.abs(m[p][q]) < 1e-15) continue; const h = (m[q][q]-m[p][p])/2/m[p][q], t = (h < 0 ? -1 : 1)/(Math.abs(h)+Math.sqrt(h*h+1)), c = 1/Math.sqrt(t*t+1), s = t*c;
    for (let k = 0; k < n; k++) { const x = m[k][p], y = m[k][q]; m[k][p] = c*x-s*y; m[k][q] = s*x+c*y; } for (let k = 0; k < n; k++) { const x = m[p][k], y = m[q][k]; m[p][k] = c*x-s*y; m[q][k] = s*x+c*y; } } } return m.map((r, i) => r[i]); }
const B = [1, 2, 3, 4, 5], E = [6, 7, 8, 9, 10], H = [11, 12, 13, 14, 15];
// 秘密を 5 個に広げる手順。最後は 5 量子ビット符号 (どの 2 個を失っても全部残る)
const ENC = [...[2, 3, 4, 5].map(a => [`1 番から ${a} 番へ写す`, s => s.cx(1, a)]), ['全部を重ね合わせに変える', s => B.forEach(a => s.h(a))], ...B.map(a => [`${a} 番と ${a%5+1} 番を絡める`, s => s.cz(a, a%5+1)])];
const start = n => new S(n).h(0).cx(0, 1), encode = s => { for (const g of ENC) g[1](s); return s; }, ang = t => Math.acos(Math.sqrt(t)); // t は透過率
function film(heat) { const s = start(16), out = [], T = 20, snap = (phase, label, t) => out.push({ phase, label, t, in: s.I(B), out: s.I(E), b: B.map(a => s.I([a])), e: E.map(a => s.I([a])) });
  snap('はじめ', '秘密は 1 番だけにある', 1); for (const [l, g] of ENC) { g(s); snap('広げる', l, 1); }
  const leak = (k, dir, ph) => { const d = dir*(ang(1-k/T)-ang(1-(k-1)/T)); B.forEach((a, j) => s.bs(a, E[j], d)); const t = dir > 0 ? 1-k/T : 1-(k-1)/T; snap(ph, `透過率 ${Math.round(t*100)}%`, t); };
  for (let k = 1; k <= T; k++) leak(k, 1, '漏らす');
  for (let j = 0; j < 5; j++) { if (heat) s.cx(E[j], H[j]); snap(heat ? '壁に当たる' : '外で待つ', heat ? `漏れた ${j+1} 番の痕跡が周りに残る` : '外の光はそのまま', 0); }
  for (let k = T; k >= 1; k--) leak(k, -1, '逆回しで戻す'); for (const [l, g] of [...ENC].reverse()) { g(s); snap('まとめ直す', l+'（逆）', 1); }
  return { steps: out, back: s.bell(1) }; }
function curve(spread) { return Array.from({ length: 41 }, (_, i) => { const t = i/40, s = spread ? encode(start(11)) : start(11); (spread ? B : [1]).forEach(a => s.bs(a, a+5, ang(t))); return { t, in: s.I(B), out: s.I(E) }; }); }
// 1 個ずつ完全に失う。全部の順番の平均
function drop() { const s = encode(start(6)); return [0, 1, 2, 3, 4, 5].map(k => { const v = []; for (let m = 0; m < 32; m++) { const q = B.filter((_, j) => m>>j&1); if (q.length === 5-k) v.push(s.I(q)); } return { k, min: Math.min(...v), max: Math.max(...v) }; }); }
// 符号を入れ子にして 5, 25, 125, 625 個に広げる。各光が確率 p でまるごと消えるとき、手元に残る割合
const f = p => 10*p**3*(1-p)**2+5*p**4*(1-p)+p**5, nest = [0, 1, 2, 3, 4].map(l => ({ n: 5**l, y: Array.from({ length: 101 }, (_, i) => { let p = 1-i/100; for (let k = 0; k < l; k++) p = f(p); return 2*(1-p); }) }));
function ways() { const o = []; let s = start(2).z(1); o.push({ way: '振幅を負にする（位相反転）', parts: [['手元', s.I([1])]] });
  s = start(6); for (const [i, a] of [.3, 1.1, 2.0, .7, 1.7].entries()) { B.forEach((b, j) => s.ry(b, a*(j+1))); s.cz(i+1, (i+1)%5+1).cz((i+2)%5+1, (i+3)%5+1); } o.push({ way: 'めちゃくちゃに混ぜる（設定は分かっている）', parts: [['手元の 1 番だけ', s.I([1])], ['手元の 5 個全部', s.I(B)]] });
  s = start(6).h(2).h(3).cx(2, 4).cx(3, 5).cx(2, 1).cz(3, 1); o.push({ way: 'めちゃくちゃに混ぜる（設定は記録だけにある）', parts: [['手元', s.I([1])], ['設定の記録', s.I([2, 3])], ['手元 + 記録', s.I([1, 2, 3])]] });
  s = start(3).bs(1, 2, Math.PI/2); o.push({ way: '透過率を 0 にする', parts: [['手元', s.I([1])], ['外へ出た光', s.I([2])]] });
  s = start(5).cx(1, 2).cx(1, 3).cx(1, 4); o.push({ way: '途中で測る（3 か所に結果が残る）', parts: [['手元', s.I([1])], ['結果の写し 1 つ', s.I([2])], ['写し 3 つ全部', s.I([2, 3, 4])], ['手元 + 写し 3 つ全部', s.I([1, 2, 3, 4])]] }); return o; }
const t0 = Date.now(), R = { catch: film(false), heat: film(true), plain: curve(false), spread: curve(true), drop: drop(), nest, ways: ways() };
if (process.argv[2] === '--test') { const eq = (a, b, m) => assert(Math.abs(a-b) < 1e-6, `${m}: ${a} ≠ ${b}`);
  for (const c of [R.plain, R.spread]) c.forEach((q, i) => { eq(q.in+q.out, 2, '合計'); eq(q.in, c[40-i].out, '対称'); }); eq(R.spread[20].in, 1, '半分');
  const h = p => p <= 0 || p >= 1 ? 0 : -p*Math.log2(p)-(1-p)*Math.log2(1-p); for (const q of R.plain) eq(q.in, 1+h(q.t/2)-h((1-q.t)/2), '1 個だけなら既知の式'); // 振幅減衰
  R.drop.forEach(q => { eq(q.min, q.k <= 2 ? 2 : 0, '失う'); eq(q.max, q.min, '順番によらない'); }); eq(R.catch.back, 1, '戻る');
  for (const q of R.catch.steps) eq(q.in+q.out, 2, '合計'); console.log('ok', Date.now()-t0+'ms'); process.exit(); }
fs.writeFileSync(__dirname+'/where.json', JSON.stringify(R, (k, v) => typeof v === 'number' ? Math.abs(v) < 1e-9 ? 0 : +v.toFixed(5) : v));
console.log('戻った割合: 受け止める', R.catch.back.toFixed(4), ' 壁に当たる', R.heat.back.toFixed(4)); console.log(R.drop); for (const w of R.ways) console.log(w.way, w.parts.map(p => p[0]+' '+p[1].toFixed(3)).join(', '));
for (const n of ['catch', 'heat']) console.log(n, R[n].steps.filter((_, i) => i < 12 || i%4 === 0 || i > 54).map(q => `${q.phase}/${q.label}: ${q.in.toFixed(2)} ${q.out.toFixed(2)} [${q.b.map(x => x.toFixed(2))}] [${q.e.map(x => x.toFixed(2))}]`).join('\n'));
for (const i of [40, 36, 32, 28, 24, 20]) console.log(R.plain[i].t, '1個', R.plain[i].in.toFixed(3), '5個', R.spread[i].in.toFixed(3));
