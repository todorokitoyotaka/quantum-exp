// 実験 11: 壁を「ある」と「ない」の重ね合わせにして、量子状態を送る。node carry.js [--test]
// ボブの量子ビット 1 = 壁あり, 0 = 壁なし。アリスの光子の行き先が 壁なし→0, 壁あり→1 になればよい。最後にボブが X で測り、結果 1 ビットを古典で伝えて位相を直す
// 一重 (chain): 道 a (手元) と b (ボブ側) を N 回混ぜる。壁なしの光子は b を通って届く
// 二重 (nest): 外側 M 回 (H は手元, V は内側へ)。内側は a と b を N 回混ぜ、終わりに b へ出た分は捨てる。どちらの場合も、b を通った光子は届かない
// どの道も内側の 1 周ごとに損失 e。捨てた・吸収された・失われた分は「届かない」と数える
const assert = require('assert'), { rng } = require('./sim.js');
const rot = (x, y, t) => [Math.cos(t)*x-Math.sin(t)*y, Math.sin(t)*x+Math.cos(t)*y];
// 途中のどこで失われたか (lost[場所] = 振幅) と、b を通るたびの状態を記録する
// cut = n: n 回目の通過で b の成分だけを残す (弱い痕跡の計算用)
function go(kind, M, N, e, wall, cut = -1, log = null) { const q = Math.sqrt(1-e), p = Math.sqrt(e); let H = kind === 'nest' ? 1 : 0, V = 0, n = 0, pass = 0; const inner = a => { let b = 0; for (let k = 0; k < N; k++) { [a, b] = rot(a, b, Math.PI/2/N); pass += b*b;
      if (n === cut) { a = 0; H = 0; } else if (cut >= 0 && n < cut) { /* そのまま */ } n++;
      if (wall) { if (log) log.push(b); b = 0; } else if (log) log.push(0); if (log) log.push(p*a, p*b, p*H); a *= q; b *= q; H *= q; } return [a, b]; };
  if (kind === 'chain') { const [a, b] = inner(1); return { out: [b, a], pass, n }; } // [壁なしの出口, 壁ありの出口]
  for (let m = 0; m < M; m++) { [H, V] = rot(H, V, Math.PI/2/M); const [a, b] = inner(V); if (log) log.push(b); V = a; } return { out: [H, V], pass, n }; }
const h2 = p => p <= 1e-15 || p >= 1-1e-15 ? 0 : -p*Math.log2(p)-(1-p)*Math.log2(1-p), eta = p => p <= 1e-15 ? 0 : -p*Math.log2(p);
function score(kind, M, N, e) { const A = go(kind, M, N, e, false).out, B = go(kind, M, N, e, true).out; // 送った状態 (c0,c1) は [[A0,B0],[A1,B1]](c0,c1) で届く
  const tr = A[0]+B[1], sq = A[0]**2+A[1]**2+B[0]**2+B[1]**2, F = (tr*tr+sq)/6, P = sq/2; return { M, N, F, P, Fc: F/P }; } // F = 全入力の平均忠実度 (届かなければ 0), P = 届く割合, Fc = 届いたものだけの忠実度
// 届いた光子が b に残す弱い痕跡。b を通る k 回目の弱い値 w_k = (そこで b の成分だけ残した最終振幅) / (最終振幅)。weak = Σ w_k² (b を確かに 1 回だけ通った光子なら 1), coh = Σ w_k
// どの道も損失が同じなので比には効かない。壁ありなら b の成分は必ず吸収され、0
function trace(kind, M, N, wall) { const T = Math.PI/2/N; let weak = 0, coh = 0; if (!wall) { const add = (V, back, amp) => { for (let k = 1; k <= N; k++) { const w = V*Math.sin(k*T)*back((N-k)*T)/amp; weak += w*w; coh += w; } };
    if (kind === 'chain') add(1, Math.cos, 1); // 出口は b
    else { const t = Math.PI/2/M, c = Math.cos(t), s = Math.sin(t); let H = 1; for (let m = 1; m <= M; m++) { const V = s*H; H *= c; if (m < M) add(V, x => -Math.sin(x)*-s*c**(M-m-1), c**M); } } } // b から a に戻った分が、次の外側の鏡で H に混ざる
  return { weak, coh }; }
function leak(kind, M, N, e) { const L = [[], []], ps = [0, 1].map(w => { const o = go(kind, M, N, e, !!w, -1, L[w]).out; return o[0]**2+o[1]**2; }); // 外 (壁・捨てた光・損失) がボブの 0/1 について知る量 (0〜1 ビット)
  const dot = (a, b) => a.reduce((s, x, i) => s+x*b[i], 0), a = dot(L[0], L[0])/2, b = dot(L[1], L[1])/2, c = dot(L[0], L[1])/2, r = Math.sqrt((a-b)**2+4*c*c); return { norm: [ps[0]+2*a, ps[1]+2*b], bits: eta((ps[0]+ps[1])/2)+eta((a+b+r)/2)+eta((a+b-r)/2)-(h2(ps[0])+h2(ps[1]))/2 }; }
const grid = (lo, hi, n) => [...new Set(Array.from({ length: n }, (_, i) => Math.round(lo*(hi/lo)**(i/(n-1)))))];
function best(kind, e, cap = 20000) { let b = null; const Ms = kind === 'chain' ? [1] : grid(2, 60, 60), Ns = grid(2, kind === 'chain' ? 2000 : 3000, 90); for (const M of Ms) for (const N of Ns) { if (M*N > cap) continue; const s = score(kind, M, N, e); if (!b || s.F > b.F) b = s; } return b; }
if (process.argv[2] === '--test') { const near = (a, b, t, m) => assert(Math.abs(a-b) < t, `${m}: ${a} ${b}`);
  near(go('chain', 1, 10, 0, true).out[1]**2, .7805, 1e-4, '実験 10 と一致'); near(go('chain', 1, 10, 0, false).out[0], 1, 1e-12, '壁なし');
  for (const M of [2, 5, 9]) near(go('nest', M, 7, 0, false).out[0], Math.cos(Math.PI/2/M)**M, 1e-12, '二重の壁なし = 外側のゼノン');
  for (const k of ['chain', 'nest']) for (const e of [0, .01]) leak(k, 4, 9, e).norm.forEach(x => near(x, 1, 1e-10, '合計 1'));
  { const s = score('nest', 40, 4000, 0); assert(s.F > .93, '理想では 1 へ'); }
  { const N = 40, t = trace('chain', 1, N, false); let w = 0, c = 0; for (let k = 1; k <= N; k++) { const x = Math.sin(k*Math.PI/2/N)**2; w += x*x; c += x; } near(t.weak, w, 1e-9, '一重の痕跡'); near(t.coh, c, 1e-9, '一重の弱い値の和'); }
  { const M = 20, N = 400, t = trace('nest', M, N, false); console.log('痕跡', t.weak, '近似 π⁴N/128M³', Math.PI**4*N/128/M**3); }
  for (const [k, M, N] of [['chain', 1, 12], ['nest', 6, 25]]) { const f = go(k, M, N, 0, false); let w = 0, c = 0; for (let i = 0; i < f.n; i++) { const x = go(k, M, N, 0, false, i).out[0]/f.out[0]; w += x*x; c += x; } const t = trace(k, M, N, false); near(t.weak, w, 1e-9, '総当たりと一致'); near(t.coh, c, 1e-9, '和も一致'); }
  // 平均忠実度の式を無作為な入力で確かめる
  { const A = go('nest', 6, 30, .001, false).out, B = go('nest', 6, 30, .001, true).out, r = rng(3); let s = 0; const K = 4e5; for (let i = 0; i < K; i++) { const v = [r.g(), r.g(), r.g(), r.g()], n = v.reduce((x, y) => x+y*y, 0), [a, b, c, d] = v; const z = [A[0]*a+B[0]*c, A[0]*b+B[0]*d, A[1]*a+B[1]*c, A[1]*b+B[1]*d]; s += ((a*z[0]+b*z[1]+c*z[2]+d*z[3])**2+(a*z[1]-b*z[0]+c*z[3]-d*z[2])**2)/n/n; } near(s/K, score('nest', 6, 30, .001).F, .003, '平均忠実度'); }
  console.log('ok'); process.exit(); }
const out = { best: [], trace: [], map: [], fixed: [] };
for (const e of [0, 1e-5, 1e-4, 1e-3, 3e-3, .01, .03]) for (const kind of ['chain', 'nest']) { const s = best(kind, e); out.best.push({ kind, e, ...s, laps: s.M*s.N, direct: 1-e }); }
for (const [kind, M, N] of [['chain', 1, 10], ['chain', 1, 100], ['nest', 5, 50], ['nest', 10, 100], ['nest', 10, 1000], ['nest', 20, 400], ['nest', 20, 2000], ['nest', 40, 1000]]) { const o = trace(kind, M, N, false), s = score(kind, M, N, 0), P = w => go(kind, M, N, 0, w).out[+w]**2; out.trace.push({ kind, M, N, F: s.F, P: s.P, Fc: s.Fc, lost0: 1-P(false), lost1: 1-P(true), weak0: o.weak, coh0: o.coh, bits: leak(kind, M, N, 0).bits }); }
for (const M of grid(2, 40, 14)) for (const N of grid(5, 2000, 14)) out.map.push([M, N, score('nest', M, N, 0).F, trace('nest', M, N, false).weak]);
for (const e of [1e-4, 1e-3, .01]) for (const kind of ['chain', 'nest']) { const s = best(kind, e); out.fixed.push({ kind, e, M: s.M, N: s.N, bits: leak(kind, s.M, s.N, e).bits, weak0: trace(kind, s.M, s.N, false).weak }); }
// 何も送らず測って作り直すだけの限界 2/3 を、届かない分も失敗と数えて超えられる最大の損失
out.edge = Object.fromEntries(['chain', 'nest'].map(k => { let a = 1e-6, b = .2; for (let i = 0; i < 12; i++) { const e = Math.sqrt(a*b); if (best(k, e, 5000).F > 2/3) a = e; else b = e; } return [k, a]; }));
console.log('2/3 を超える損失の境目', out.edge);
require('fs').writeFileSync(__dirname+'/carry.json', JSON.stringify(out, (k, v) => typeof v === 'number' ? +v.toPrecision(5) : v));
for (const k of ['best', 'trace', 'fixed']) { console.log(k); console.table(out[k].map(r => Object.fromEntries(Object.entries(r).map(([a, b]) => [a, typeof b === 'number' ? +b.toPrecision(4) : b])))); }
