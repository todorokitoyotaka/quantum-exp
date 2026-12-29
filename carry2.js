// 実験 13: 痕跡を消す修正 (Aharonov・Vaidman 2019, arXiv:1805.10634 の図 4c) を実験 11 の二重の方式に入れる。node carry2.js [--test]
// 外側の鏡 1 枚ごとに、内側の鎖 (N 回) を R 回続けて通す。鎖の終わりに b へ出た分は毎回捨てる。R=1 が元の方式、R=2 が修正版
// 壁なしなら 1 本目で V が空になるので、2 本目に入る光はなく、逆向きの波は 1 本目に届かない → 重なりがない
const assert = require('assert'), fs = require('fs'), J = f => JSON.parse(fs.readFileSync(`${__dirname}/${f}.json`));
// 振幅の計算。err = 内側の鏡の角度のずれ (割合), ph = b を通るたびの位相 (同じ目印を使い続ける場合), eta = b を通るたびに掛かる「目印が変わらない」振幅。w = [実, 虚] を別々に持つ
function go(R, M, N, e, wall, { err = 0, ph = 0, eta = 1, log = null } = {}) {
  const T = Math.PI/2/N*(1+err), c = Math.cos(T), s = Math.sin(T), t = Math.PI/2/M, C = Math.cos(t), S = Math.sin(t), q = Math.sqrt(1-e), p = Math.sqrt(e), cp = eta*Math.cos(ph), sp = eta*Math.sin(ph);
  let H = 1, Hi = 0, V = 0, Vi = 0;
  for (let m = 0; m < M; m++) { [H, V, Hi, Vi] = [C*H-S*V, S*H+C*V, C*Hi-S*Vi, S*Hi+C*Vi];
    for (let r = 0; r < R; r++) { let b = 0, bi = 0; for (let k = 0; k < N; k++) { [V, b, Vi, bi] = [c*V-s*b, s*V+c*b, c*Vi-s*bi, s*Vi+c*bi]; if (log) log.push(wall ? b : 0);
        if (wall) b = bi = 0; else [b, bi] = [cp*b-sp*bi, sp*b+cp*bi];
        if (log) log.push(p*V, p*b, p*H); V *= q; b *= q; H *= q; Vi *= q; bi *= q; Hi *= q; } if (log) log.push(b); } }
  return { out: [H, V], im: [Hi, Vi] }; }
const h2 = p => p <= 1e-15 || p >= 1-1e-15 ? 0 : -p*Math.log2(p)-(1-p)*Math.log2(1-p), nl = p => p <= 1e-15 ? 0 : -p*Math.log2(p);
function score(R, M, N, e) { const A = go(R, M, N, e, false).out, B = go(R, M, N, e, true).out, sq = A[0]**2+A[1]**2+B[0]**2+B[1]**2, F = ((A[0]+B[1])**2+sq)/6; return { R, M, N, laps: R*M*N, F, P: sq/2, Fc: 2*F/sq, P0: A[0]**2, P1: B[1]**2 }; }
function leak(R, M, N, e) { const L = [[], []], ps = [0, 1].map(w => { const o = go(R, M, N, e, !!w, { log: L[w] }).out; return o[0]**2+o[1]**2; }), dot = (a, b) => a.reduce((s, x, i) => s+x*b[i], 0), a = dot(L[0], L[0])/2, b = dot(L[1], L[1])/2, c = dot(L[0], L[1])/2, r = Math.hypot(a-b, 2*c);
  return { norm: [ps[0]+2*a, ps[1]+2*b], bits: nl((ps[0]+ps[1])/2)+nl((a+b+r)/2)+nl((a+b-r)/2)-(h2(ps[0])+h2(ps[1]))/2 }; }
// 弱い極限の痕跡 (壁なし)。前向きの波 × 逆向きの波。weak = Σ w², coh = Σ w。err があれば鏡のずれ込み
function weak(R, M, N, err = 0) { const T = Math.PI/2/N*(1+err), c = Math.cos(T), s = Math.sin(T), t = Math.PI/2/M, C = Math.cos(t), S = Math.sin(t), f = []; let H = 1, V = 0;
  for (let m = 0; m < M; m++) { [H, V] = [C*H-S*V, S*H+C*V]; for (let r = 0; r < R; r++) { let b = 0; for (let k = 0; k < N; k++) { [V, b] = [c*V-s*b, s*V+c*b]; f.push(b); } } }
  const amp = H; let h = 1, v = 0, w = 0, coh = 0; // 逆向き: 出口 H から戻す
  for (let m = 0; m < M; m++) { for (let r = 0; r < R; r++) { let b = 0; for (let k = 0; k < N; k++) { const x = f.pop()*b/amp; w += x*x; coh += x; [v, b] = [c*v+s*b, -s*v+c*b]; } } [h, v] = [C*h+S*v, -S*h+C*v]; }
  return { weak: w, coh }; }
// 目印の強さが有限の場合。1 回通ると確率 g で目印が変わる。届いた光子のうち、目印が 1 つでも変わっている割合
// sep: 通るたびに別々の目印 (密度行列)。same: 同じ目印を回し続ける (目印の向きで位相 ±θ, sin²θ = g)
function marked(R, M, N, g) { const T = Math.PI/2/N, c = Math.cos(T), s = Math.sin(T), t = Math.PI/2/M, C = Math.cos(t), S = Math.sin(t), eta = Math.sqrt(1-g);
  let hh = 1, hv = 0, vv = 0; for (let m = 0; m < M; m++) { [hh, hv, vv] = [C*C*hh-2*C*S*hv+S*S*vv, C*S*(hh-vv)+(C*C-S*S)*hv, S*S*hh+2*C*S*hv+C*C*vv];
    for (let r = 0; r < R; r++) { let hb = 0, vb = 0, bb = 0; for (let k = 0; k < N; k++) { [hv, hb] = [c*hv-s*hb, s*hv+c*hb]; [vv, vb, bb] = [c*c*vv-2*c*s*vb+s*s*bb, c*s*(vv-bb)+(c*c-s*s)*vb, s*s*vv+2*c*s*vb+c*c*bb]; hb *= eta; vb *= eta; } } }
  const u = go(R, M, N, 0, false, { eta }).out[0], z = go(R, M, N, 0, false, { ph: Math.asin(Math.sqrt(g)) }); return { P: hh, sep: 1-u*u/hh, same: z.im[0]**2/(z.out[0]**2+z.im[0]**2) }; }
const grid = (lo, hi, n) => [...new Set(Array.from({ length: n }, (_, i) => Math.round(lo*(hi/lo)**(i/(n-1)))))];
// 閉じた形: 鎖 1 本で H は q^N 倍、V は壁なしなら 0、壁ありなら (q cosT)^N 倍。1 組あたり O(M)
function fast(R, M, N, e) { const t = Math.PI/2/M, C = Math.cos(t), S = Math.sin(t), h = Math.sqrt(1-e)**(R*N), v = [0, (Math.sqrt(1-e)*Math.cos(Math.PI/2/N))**(R*N)], [A, B] = v.map(v => { let H = 1, V = 0; for (let m = 0; m < M; m++) [H, V] = [h*(C*H-S*V), v*(S*H+C*V)]; return [H, V]; }); const sq = A[0]**2+A[1]**2+B[0]**2+B[1]**2, F = ((A[0]+B[1])**2+sq)/6; return { R, M, N, laps: R*M*N, F, P: sq/2, Fc: 2*F/sq, P0: A[0]**2, P1: B[1]**2 }; }
function best(R, e, cap = 20000, Mx = 60, Nx = 3000) { let b = null; for (const M of grid(2, Mx, 80)) for (const N of grid(2, Nx, 160)) { if (R*M*N > cap) continue; const s = fast(R, M, N, e); if (!b || s.F > b.F) b = s; } return b; }
if (process.argv[2] === '--test') { const near = (a, b, t, m) => assert(Math.abs(a-b) < t, `${m}: ${a} ${b}`), K = J('carry');
  for (const q of K.best.filter(q => q.kind === 'nest')) { const s = score(1, q.M, q.N, q.e); near(s.F, q.F, 1e-4, 'R=1 は実験 11 と一致'); near(s.P, q.P, 1e-4, '届く割合も'); }
  for (const q of K.trace.filter(q => q.kind === 'nest')) { const t = weak(1, q.M, q.N); near(t.weak/q.weak0, 1, 1e-3, '痕跡も'); near(t.coh/q.coh0, 1, 1e-3, '和も'); near(leak(1, q.M, q.N, 0).bits, q.bits, 1e-4, '漏れも'); }
  for (const R of [1, 2, 3]) for (const e of [0, .01]) leak(R, 4, 9, e).norm.forEach(x => near(x, 1, 1e-10, '合計 1'));
  { const t = weak(2, 8, 60); near(t.weak, 0, 1e-20, '修正版の 1 次の痕跡は 0'); near(t.coh, 0, 1e-12, '和も 0'); }
  near(score(2, 7, 30, 0).P0, Math.cos(Math.PI/14)**14, 1e-12, '壁なしの届き方は修正前と同じ');
  for (const err of [0, .03]) for (const R of [1, 2]) { const d = 1e-5, z = go(R, 5, 20, 0, false, { err, ph: d }); near(z.im[0]/z.out[0]/d, weak(R, 5, 20, err).coh, 1e-5, '位相の微分 = 弱い値の和'); }
  { const g = 1e-7, m = marked(1, 6, 25, g), t = weak(1, 6, 25); near(m.sep/g/t.weak, 1, 1e-3, '有限の目印 → 弱い極限'); near(m.same/g/t.coh**2, 1, 1e-3, '同じ目印も'); }
  { // 小さな例を、目印を全部持つ状態ベクトルで総当たり
    const R = 2, M = 2, N = 2, g = .2, n = R*M*N, D = 1 << n, eta = Math.sqrt(1-g), ep = Math.sqrt(g), t = Math.PI/2/M, T = Math.PI/2/N, rot = (X, Y, a) => { for (let i = 0; i < D; i++) [X[i], Y[i]] = [Math.cos(a)*X[i]-Math.sin(a)*Y[i], Math.sin(a)*X[i]+Math.cos(a)*Y[i]]; };
    const H = new Float64Array(D), V = new Float64Array(D); H[0] = 1; let j = 0; for (let m = 0; m < M; m++) { rot(H, V, t); for (let r = 0; r < R; r++) { let b = new Float64Array(D); for (let k = 0; k < N; k++, j++) { rot(V, b, T); const z = new Float64Array(D); for (let i = 0; i < D; i++) if (b[i]) { z[i] += eta*b[i]; z[i | 1 << j] += ep*b[i]; } b = z; } } }
    const P = H.reduce((s, x) => s+x*x, 0), q = marked(R, M, N, g); near(P, q.P, 1e-12, '総当たりの届く割合'); near(1-H[0]**2/P, q.sep, 1e-12, '総当たりの目印'); }
  for (const R of [1, 2]) for (const [M, N, e] of [[3, 9, .01], [9, 81, 1e-4], [20, 200, 0], [8, 2, .03]]) for (const k of ['F', 'P', 'P0', 'P1']) near(fast(R, M, N, e)[k], score(R, M, N, e)[k], 1e-11, '閉じた形');
  console.log('ok'); process.exit(); }
// 計算の部。引数なしなら全部。互いに独立なので node carry2.js best などと分けて同時に走らせてよい
const Rs = [1, 2], cross = f => { let a = 1e-9, b = .5; if (f(b) < 1) return null; for (let i = 0; i < 40; i++) { const x = Math.sqrt(a*b); if (f(x) < 1) a = x; else b = x; } return a; };
const parts = {
  best() { const r = []; for (const e of [1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3]) for (const R of Rs) { const s = best(R, e); r.push({ e, ...s, bits: leak(R, s.M, s.N, e).bits, weak: weak(R, s.M, s.N).weak }); } return r; },
  // 2/3 の境目と、損失が小さい極限で 1-F が何倍になるか (R=2 対 1。手計算: 1-F ≈ A/M + B·R·M/N + C·e·R·M·N の最小は √R·e^(1/4) に比例 → √2 倍。だから境目は 1/R² = 1/4)
  edge() { return { edge: Rs.map(R => { let a = 1e-6, b = .2; for (let i = 0; i < 24; i++) { const e = Math.sqrt(a*b); if (best(R, e).F > 2/3) a = e; else b = e; } return a; }), ratio: [1e-5, 1e-6, 1e-7, 1e-8, 1e-9].map(e => { const [a, b] = Rs.map(R => best(R, e, 1e9, 2000, 60000)); return { e, one: 1-a.F, two: 1-b.F, ratio: (1-b.F)/(1-a.F) }; }) }; },
  same() { const r = []; for (const [M, N] of [[5, 50], [10, 100]]) for (const e of [0, 1e-4]) for (const [name, R, n] of [['元の方式', 1, N], ['修正版', 2, N], ['修正版（周回の合計は同じ）', 2, N/2]]) r.push({ name, e, ...score(R, M, n, e), bits: leak(R, M, n, e).bits }); return r; },
  // 忠実度 2/3 を超える組のうち、外に漏れる情報が最小のもの
  fair() { const r = []; for (const e of [0, 1e-5, 3e-5]) for (const R of Rs) { let b = null; for (const M of grid(2, 60, 30)) for (const N of grid(2, 2000, 40)) { if (R*M*N > 20000) continue; const s = fast(R, M, N, e); if (s.F <= 2/3) continue; const x = leak(R, M, N, e).bits; if (!b || x < b.bits) b = { ...s, bits: x }; } r.push({ e, ...b }); } return r; },
  mark() { const r = []; for (const [M, N] of [[10, 100], [20, 400]]) for (const R of Rs) { for (const g of [1e-6, 1e-5, 1e-4, 1e-3, .01]) r.push({ M, N, g, R, ...marked(R, M, N, g) }); } return r; },
  err() { const r = []; for (const [M, N] of [[10, 100], [20, 400]]) for (const err of [0, 1e-3, .003, .01, .03, .1]) for (const R of Rs) { const w = weak(R, M, N, err); r.push({ M, N, err, R, weak: w.weak, same: w.coh**2 }); } return r; },
  // 修正版でも「同じ目印」の痕跡が 1 回通った光子に追いつくところ
  cross() { return [[10, 100], [20, 400]].map(([M, N]) => ({ M, N, g: cross(g => marked(2, M, N, g).same/g), err: cross(x => weak(2, M, N, x).coh**2) })); } };
for (const k of process.argv[2] ? [process.argv[2]] : Object.keys(parts)) { const r = parts[k](); fs.writeFileSync(`${__dirname}/carry2-${k}.json`, JSON.stringify(r, (k, v) => typeof v === 'number' ? +v.toPrecision(5) : v)); console.log(k); if (Array.isArray(r)) console.table(r.map(q => Object.fromEntries(Object.entries(q).map(([a, b]) => [a, typeof b === 'number' ? +b.toPrecision(4) : b])))); else console.log(JSON.stringify(r)); }
