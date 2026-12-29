// (1) しきい値を状況で変える (2) 測定に使う補助の GKP の形を変える
// node adaptive.js --test | pair <条件> <N> | run <条件> <N> <ra> <re> <番号> [free|never|<しきい値の倍率>]
const fs = require('fs'), assert = require('assert'), { Q, sim, CASES, M, sOf, rng } = require('./event.js'), K = [5, 1, 1, 1];
const J = f => JSON.parse(fs.readFileSync(`${__dirname}/${f}.json`)), save = (f, o) => fs.writeFileSync(`${__dirname}/${f}.json`, JSON.stringify(o, (a, v) => typeof v === 'number' ? +v.toPrecision(5) : v));
const thOf = i => { const q = J(`threshold-predict-${i}`); return Math.sqrt(q[1].next*q[2].next); };
// 補助の形: 読み取りの雑音を s*ra にすると、反対側へ入る雑音は s/(2-1/ra)。平均光子数 (≒ 1/読み取り + 1/反対側) を一定にした交換条件。ra = 1 が正方形
const back = (s, ra) => s/(2-1/ra);
// lim(a, b, i): このとき使うしきい値。free: 測り直しても反対側に雑音が入らない (現実にはない、上限を知るため)
function play({ k, lim, max = 3, free = false, ra = 1, re = 1, pair = false }, eps, dB, N, seed) { let r = rng(seed); const s = sOf(dB), ba = back(s, ra), be = free ? 0 : back(s, re), fails = []; let bad = 0, cnt = 0, both = 0, extra = 0;
  const set = (a, v) => { a.s = s*v; a.q = Math.sqrt(a.s); };
  for (let t = 0; t < N; t++) { if (pair) r = rng(Math.imul(seed+t, 2654435761)>>>0); const x = new Q(r, s), p = new Q(r, s);
    for (let i = 1; i <= M; i++) { x.add(2*eps); p.add(2*eps); if (i%k || i === M) continue;
      for (const [a, b] of [[x, p], [p, x]]) { set(a, ra); a.measure(); b.add(ba); cnt++; set(a, re);
        for (let j = 0; j < max && a.doubt() > lim(a, b, i); j++) { if (!j && b.doubt() > 1e-2) both++; a.measure(); if (!free) b.add(be); cnt++; extra++; } } }
    const f = x.wrong() | p.wrong(); if (f) bad++; if (pair) fails.push(f); }
  const f = bad/N; return { f, se: Math.sqrt(f*(1-f)/N), n: cnt/N, extra: extra/N, both: both/N, N, fails }; }
const [, , mode, ci, nn, ...A] = process.argv, i = +ci, N = +nn;
if (mode === '--test') { const [e, d] = CASES[1], a = sim({ k: 1, th: .02 }, e, d, 5000, 4), b = play({ k: 1, lim: () => .02 }, e, d, 5000, 4); assert.equal(a.f, b.f); assert.equal(a.n, b.n); assert(Math.abs(back(2, 1)-2) < 1e-12); console.log('ok 固定しきい値・正方形なら event.js と同じ'); }
else { const [eps, dB] = CASES[i], k = K[i], th = thOf(i), base = { eps, dB, k, th };
  if (mode === 'pair') { const last = M-5*k, V = { fixed: () => th, 反対側も怪しければ測り直さない: (a, b) => b.doubt() > 1e-2 ? 1 : th, 反対側も怪しければ3倍厳しく: (a, b) => b.doubt() > 1e-2 ? 3*th : th, 最後の5回は3倍厳しく: (a, b, i) => i >= last ? 3*th : th, 最後の5回は3倍ゆるく: (a, b, i) => i >= last ? th/3 : th };
    const o = {}; let z; for (const n in V) { const q = play({ k, lim: V[n], pair: true }, eps, dB, N, 7e5+i*1e7); z ??= q.fails; let up = 0, dn = 0; q.fails.forEach((f, t) => { if (f > z[t]) up++; if (f < z[t]) dn++; }); delete q.fails; o[n] = { ...q, up, dn, d: (up-dn)/N, dse: Math.sqrt(up+dn)/N }; console.log(i, n, (q.f*100).toFixed(3)+'%', '差', ((up-dn)/N*100).toFixed(4), '±', (Math.sqrt(up+dn)/N*100).toFixed(4), 'both', q.both.toFixed(4)); }
    save('adaptive-pair-'+i, { ...base, o }); }
  if (mode === 'run') { const [ra, re, id, opt] = [+A[0], +A[1], +A[2], A[3]], m = opt === 'free' ? 0 : opt === 'never' ? 1/th : (opt ? +opt : 1)*back(1, re), q = play({ k, lim: () => th*m, ra, re, free: opt === 'free' }, eps, dB, N, 2e6+1e5*i+id); delete q.fails; console.log(JSON.stringify({ i, ...base, ra, re, opt, id, ...q })); } }
