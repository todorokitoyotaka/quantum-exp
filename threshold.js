// 測り直す閾値を計算で決める。node threshold.js predict|cap <条件 0..3> <N> | point <条件> <N> <しきい値の番号 0..8> | sweep <条件> < point の出力
// 考え方: 測り直すと反対側に雑音 s が入り、失敗が c 増える (費用)。疑いの重みが w のとき、測り直すと失敗が r*w 減る (効果)。得になる境目は w = c/r
const fs = require('fs'), { Q, sim, CASES, M, sOf, rng } = require('./event.js'), K = [5, 1, 1, 1];
const [, , mode, ci, nn] = process.argv, i = +ci, [eps, dB] = CASES[i], k = K[i], s = sOf(dB), save = o => fs.writeFileSync(`${__dirname}/threshold-${mode}-${i}.json`, JSON.stringify(o, (a, v) => typeof v === 'number' ? +v.toPrecision(5) : v)), N = +nn;
const TH = [1, .3, .1, .02, .005, .0015, .0005, .0001], pred = () => { const q = JSON.parse(fs.readFileSync(`${__dirname}/threshold-predict-${i}.json`)); return Math.sqrt(q[1].next*q[2].next); }; // 予測は後の 2 回の平均
if (mode === 'point') { const j = +process.argv[5], th = j < TH.length ? TH[j] : pred(), q = { i, j, th, k, eps, dB, N, ...sim({ k, th }, eps, dB, N, 50000+100*i+j) }; console.log(JSON.stringify(q)); } // 1 点ずつ別に計算し、sweep でまとめる
if (mode === 'sweep') save(fs.readFileSync(0, 'utf8').trim().split('\n').map(JSON.parse).filter(q => q.i === i).sort((a, b) => b.th-a.th));
const copy = (a, r) => Object.assign(Object.create(Q.prototype), a, { r, c: a.c.map(c => [...c]) });
// 片側だけを最後まで進める。i0 段目の訂正で、測り直しを j0 回済ませたところから。返すのは [失敗, 以後の測り直しの回数]
function rest(a, i0, j0, th, e, r) { let n = 0; const more = j => { for (; j < 3 && a.doubt() > th; j++) { a.measure(); n++; } }, other = () => { a.add(s); while (r() < e) a.add(s); };
  if (j0) more(j0); other(); for (let t = i0+1; t <= M; t++) { a.add(2*eps); if (t%k || t === M) continue; a.measure(); more(0); other(); } return [a.wrong() ? 1 : 0, n]; }
if (mode === 'predict') { const out = [], B = [.005, .01, .03, .1, .3, 1]; let th = .02;
  for (let it = 0; it < 3; it++) { const inj = k === 1 ? .1 : .3, a = sim({ k, th }, eps, dB, N, 9000+10*i+it), b = sim({ k, th, inj }, eps, dB, N, 9000+10*i+it), times = inj*a.n/2, c = (b.one-a.one)/times, e = a.extra/(1+a.extra);
    const r = rng(777+10*i+it), z = B.slice(1).map(() => ({ n: 0, w: 0, g: 0, g2: 0 })), want = N/10; let runs = 0;
    while (z.some(q => q.n < want) && runs++ < N) { const x = new Q(r, s); for (let t = 1; t <= M; t++) { x.add(2*eps); if (t%k || t === M) continue; x.measure();
        const w = x.doubt(), y = z[B.findIndex(v => w < v)-1]; if (y && y.n < want) for (let m = 0; m < 4; m++) { const [f0, n0] = rest(copy(x, r), t, 0, th, e, r), g = copy(x, r); g.measure(); const [f1, n1] = rest(g, t, 1, th, e, r), d = f0-f1-c*(n1-n0); y.n++; y.w += w; y.g += d; y.g2 += d*d; }
        for (let j = 0; j < 3 && x.doubt() > th; j++) x.measure(); x.add(s); while (r() < e) x.add(s); } }
    const bins = z.map((q, j) => ({ lo: B[j], hi: B[j+1], n: q.n, w: q.w/q.n, gain: q.g/q.n, se: Math.sqrt(q.g2/q.n)/Math.sqrt(q.n) })), u = bins.filter(q => q.n > 50 && q.hi <= .3), R = u.reduce((a, q) => a+q.n*q.gain, 0)/u.reduce((a, q) => a+q.n*q.w, 0);
    const o = { th, f: a.f, c, r: R, next: c/R, bins }; out.push(o); console.log(i, `th ${th.toPrecision(3)} 費用 c ${c.toExponential(2)} 効果 r ${R.toFixed(3)} → 境目 ${(c/R).toPrecision(3)}`, bins.map(q => `${q.w.toFixed(3)}:${(q.gain/q.w).toFixed(2)}±${(q.se/q.w).toFixed(2)}(${q.n})`).join(' ')); th = Math.max(1e-4, Math.min(.3, c/R)); }
  save(out); }
if (mode === 'cap') save([1, 2, 3, 5, 10, 40].map(cap => { Q.cap = cap; const q = { cap, ...sim({ k }, eps, dB, N, 6000+i) }; console.log(i, 'cap', cap, (q.f*100).toFixed(3), '±', (q.se*100).toFixed(3)); return q; }));
