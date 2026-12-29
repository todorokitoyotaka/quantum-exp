// 案 B: 直列ループの長さと往復。node loops.js --test | spread | loss | cross | error
// M 個のスクイーズドパルス。長さ d のループ = k を小さい順に、パルス k-d と k を鏡 exp(iθ[[0,1],[1,0]]) で混ぜ、最後に各パルスの位相を回す。
// どのパルスも各ループを 1 回ずつ回るので損失は全パルス共通 → 全体の透過率 T にまとめられる。
const { rng, mean, sem } = require('./sim.js'), assert = require('assert');
const M = 64, R = Math.log(10)/2; // 10 dB スクイーズ
const D = { geo4: [1,2,4,8], fib4: [1,2,3,5], fib5: [1,2,3,5,8], geo5: [1,2,4,8,16], one5: [1,1,1,1,1] };
// 往復の種類: fwd 片道 / rep 同じ向きに 2 回 / pal ループの順だけ逆 / tr 全操作の順を逆 (転置) / dag 順も向きも逆 (ダガー)
const MODES = ['fwd', 'rep', 'pal', 'tr', 'dag'];
function program(ds, kind, seed) { const r = rng(seed); return ds.map(d => ({ d, th: Array.from({length: M}, () => kind === 'half' ? Math.PI/4 : Math.PI/2*r()), ph: Array.from({length: M}, () => kind === 'half' ? 0 : 2*Math.PI*r()) })); }
const eye = () => ({ re: Array.from({length: M}, (_, i) => Float64Array.from({length: M}, (_, j) => +(i === j))), im: Array.from({length: M}, () => new Float64Array(M)) });
function loop(U, L, e, order, inv) { // e = 鏡の回しすぎの割合, order=-1 で中の操作も逆順
  const { re, im } = U, g = inv ? -1 : 1;
  const phase = () => { for (let k = 0; k < M; k++) { const c = Math.cos(L.ph[k]), s = g*Math.sin(L.ph[k]), a = re[k], b = im[k]; for (let j = 0; j < M; j++) { const x = a[j]; a[j] = c*x-s*b[j]; b[j] = s*x+c*b[j]; } } };
  const bs = k => { const t = g*L.th[k]*(1+e), c = Math.cos(t), s = Math.sin(t), a = re[k-L.d], b = im[k-L.d], p = re[k], q = im[k];
    for (let j = 0; j < M; j++) { const x = a[j], y = b[j], u = p[j], v = q[j]; a[j] = c*x-s*v; b[j] = c*y+s*u; p[j] = c*u-s*y; q[j] = c*v+s*x; } };
  if (order > 0) { for (let k = L.d; k < M; k++) bs(k); phase(); } else { phase(); for (let k = M-1; k >= L.d; k--) bs(k); }
}
function unitary(P, mode, e1 = P.map(() => 0), e2 = e1) { // e1, e2 = 行き・帰りの各ループの回しすぎ
  const U = eye(), n = P.length; P.forEach((L, i) => loop(U, L, e1[i], 1));
  if (mode === 'rep') P.forEach((L, i) => loop(U, L, e2[i], 1));
  if (mode === 'pal') for (let i = n-1; i >= 0; i--) loop(U, P[i], e2[i], 1);
  if (mode === 'tr' || mode === 'dag') for (let i = n-1; i >= 0; i--) loop(U, P[i], e2[i], -1, mode === 'dag');
  return U;
}
const corr = ({ re, im }) => { // A = U U^T。|A_ij|² はパルス i の相手が j である重み (行の和は 1)
  const a = eye(), b = eye(); for (let i = 0; i < M; i++) for (let j = i; j < M; j++) { let x = 0, y = 0; for (let k = 0; k < M; k++) { x += re[i][k]*re[j][k]-im[i][k]*im[j][k]; y += re[i][k]*im[j][k]+im[i][k]*re[j][k]; } a.re[i][j] = a.re[j][i] = x; a.im[i][j] = a.im[j][i] = y; } return a; };
// 対称行列の固有値 (Householder 三重対角化 → QL)
function eigs(a) {
  const n = a.length, d = new Float64Array(n), e = new Float64Array(n);
  for (let i = n-1; i > 0; i--) { let h = 0; const v = a[i]; if (i > 1) { let sc = 0; for (let k = 0; k < i; k++) sc += Math.abs(v[k]);
      if (sc === 0) e[i] = v[i-1]; else { for (let k = 0; k < i; k++) { v[k] /= sc; h += v[k]*v[k]; } let f = v[i-1], g = f >= 0 ? -Math.sqrt(h) : Math.sqrt(h); e[i] = sc*g; h -= f*g; v[i-1] = f-g; f = 0;
        for (let j = 0; j < i; j++) { g = 0; for (let k = 0; k <= j; k++) g += a[j][k]*v[k]; for (let k = j+1; k < i; k++) g += a[k][j]*v[k]; e[j] = g/h; f += e[j]*v[j]; }
        const hh = f/(2*h); for (let j = 0; j < i; j++) { f = v[j]; e[j] = g = e[j]-hh*f; const w = a[j]; for (let k = 0; k <= j; k++) w[k] -= f*e[k]+g*v[k]; } } } else e[i] = v[i-1]; }
  for (let i = 0; i < n; i++) d[i] = a[i][i];
  for (let i = 1; i < n; i++) e[i-1] = e[i]; e[n-1] = 0;
  for (let l = 0; l < n; l++) for (let it = 0; ; it++) { let m = l; for (; m < n-1; m++) { const dd = Math.abs(d[m])+Math.abs(d[m+1]); if (Math.abs(e[m]) <= 1e-15*dd) break; } if (m === l) break; if (it > 60) throw Error('QL');
    let g = (d[l+1]-d[l])/(2*e[l]), r = Math.hypot(g, 1); g = d[m]-d[l]+e[l]/(g+(g >= 0 ? r : -r)); let s = 1, c = 1, p = 0, i = m-1;
    for (; i >= l; i--) { let f = s*e[i]; const b = c*e[i]; e[i+1] = r = Math.hypot(f, g); if (r === 0) { d[i+1] -= p; e[m] = 0; break; } s = f/r; c = g/r; g = d[i+1]-p; r = (d[i]-g)*s+2*c*b; d[i+1] = g+(p = s*r); g = c*r-b; }
    if (r === 0 && i >= l) continue; d[l] -= p; e[l] = g; e[m] = 0; }
  return d;
}
// 対数ネガティビティ (bit)。side[i] = パルス i がどちら側か, T = 全体の透過率。真空の分散を 1 とする
function logneg(A, side, T) {
  const n = 2*M, ch = T*Math.cosh(2*R)+1-T, sh = T*Math.sinh(2*R), sg = side.map(b => b ? -1 : 1), V = Array.from({length: n}, () => new Float64Array(n));
  for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) { const x = sh*A.re[i][j], y = sh*A.im[i][j], o = i === j ? ch : 0; V[i][j] = o+x; V[M+i][M+j] = (o-x)*sg[i]*sg[j]; V[i][M+j] = y*sg[j]; V[M+i][j] = y*sg[i]; }
  for (let j = 0; j < n; j++) { for (let k = 0; k < j; k++) { const c = V[j][k]; if (c) for (let i = j; i < n; i++) V[i][j] -= V[i][k]*c; } if (!(V[j][j] > 0)) throw Error('chol'); const q = Math.sqrt(V[j][j]); for (let i = j; i < n; i++) V[i][j] /= q; for (let i = 0; i < j; i++) V[i][j] = 0; }
  const K = Array.from({length: n}, () => new Float64Array(n)); // K = L^T Ω L (反対称)
  for (let k = 0; k < M; k++) for (let i = 0; i < n; i++) { const a = V[k][i], b = V[M+k][i]; if (a || b) for (let j = 0; j < n; j++) K[i][j] += a*V[M+k][j]-b*V[k][j]; }
  const G = Array.from({length: n}, () => new Float64Array(n));
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) { let s = 0; for (let k = 0; k < n; k++) s += K[i][k]*K[j][k]; G[i][j] = G[j][i] = s; }
  let E = 0; for (const v of eigs(G)) if (v < 1) E -= Math.log2(Math.max(v, 1e-30))/4; // v = ν², 各 ν は 2 重
  return E;
}
const early = Array.from({length: M}, (_, i) => i >= M/2);
const cut = seed => { const r = rng(seed), a = Array.from({length: M}, (_, i) => i%2 === 1); for (let i = M-1; i > 0; i--) { const j = Math.floor(r()*(i+1)); [a[i], a[j]] = [a[j], a[i]]; } return a; };
const gateErr = (U, V) => { let x = 0, y = 0; for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) { x += U.re[i][j]*V.re[i][j]+U.im[i][j]*V.im[i][j]; y += U.re[i][j]*V.im[i][j]-U.im[i][j]*V.re[i][j]; } return 1-(x*x+y*y)/M/M; };
const FIB = 0.2*0.033; // 1 パルス分 ≈ 33 m, 0.2 dB/km
const trans = (ds, c, two) => (ds.reduce((t, d) => t*(1-c)*10**(-FIB*d/10), 1))**(two ? 2 : 1);
const near = (a, b, t, m) => assert(Math.abs(a-b) < t, `${m}: ${a} vs ${b}`);

const part = process.argv[2], out = {};
if (part === '--test') {
  const P = program(D.fib5, 'rand', 1), U = unitary(P, 'fwd'), I = eye();
  near(gateErr(unitary(P, 'dag'), I), 0, 1e-12, 'ダガーで元に戻る');
  // 順だけ逆 = 転置: tr は U^T U
  const W = unitary(P, 'tr'); let m = 0; for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) { let x = 0, y = 0; for (let k = 0; k < M; k++) { x += U.re[k][i]*U.re[k][j]-U.im[k][i]*U.im[k][j]; y += U.re[k][i]*U.im[k][j]+U.im[k][i]*U.re[k][j]; } m = Math.max(m, Math.abs(x-W.re[i][j]), Math.abs(y-W.im[i][j])); } near(m, 0, 1e-12, '順の逆転 = 転置');
  const A = corr(U); for (let i = 0; i < M; i++) near(A.re[i].reduce((s, x, j) => s+x*x+A.im[i][j]**2, 0), 1, 1e-10, '行の和');
  near(logneg(corr(I), early, 1), 0, 1e-6, '混ぜなければ 0');
  // 鏡 1 枚 (50:50) は 2 モードスクイーズ: E = 2r/ln2, 損失後 ν = T e^{-2r}+1-T
  const Q = [{ d: 1, th: Array.from({length: M}, (_, k) => k === M/2 ? Math.PI/4 : 0), ph: Array(M).fill(0) }], B = corr(unitary(Q, 'fwd'));
  near(logneg(B, early, 1), 2*R/Math.LN2, 1e-6, '2 モード'); near(logneg(B, early, .7), -Math.log2(.7*Math.exp(-2*R)+.3), 1e-6, '2 モード+損失');
  console.log('ok'); process.exit();
}
const kinds = ['half', 'rand'], NP = { half: 1, rand: 12 };
const each = (kind, f) => Array.from({length: NP[kind]}, (_, i) => f(i));
if (part === 'spread') for (const kind of kinds) for (const n in D) for (const mode of MODES.slice(0, 3)) { // 損失なし
  const v = each(kind, i => { const A = corr(unitary(program(D[n], kind, 100+i), mode)); let far = 0, dist = 0, part = 0;
    for (let a = 0; a < M; a++) { let q = 0; for (let b = 0; b < M; b++) { const w = A.re[a][b]**2+A.im[a][b]**2; q += w*w; dist += w*Math.abs(a-b)/M; } part += 1/q/M; }
    const c = Array.from({length: 6}, (_, s) => logneg(A, cut(s), 1)); return [logneg(A, early, 1), mean(c), dist, part]; });
  out[`${kind} ${n} ${mode}`] = { half: mean(v.map(x => x[0])), rand: mean(v.map(x => x[1])), dist: mean(v.map(x => x[2])), partners: mean(v.map(x => x[3])) }; }
if (part === 'loss') for (const kind of kinds) for (const n of ['geo4', 'fib5', 'fib4', 'geo5']) for (const mode of ['fwd', 'pal', 'rep']) {
  const As = each(kind, i => corr(unitary(program(D[n], kind, 100+i), mode)));
  for (const c of [0, .01, .02, .05, .1, .2]) { const T = trans(D[n], c, mode !== 'fwd'); out[`${kind} ${n} ${mode} c${c}`] = { T, half: mean(As.map(A => logneg(A, early, T))), rand: mean(As.map(A => mean([0, 1].map(s => logneg(A, cut(s), T))))) }; } }
if (part === 'cross') for (const kind of kinds) for (const n of ['geo4', 'fib5', 'geo5']) { // 前半|後半のもつれで、往復が片道に並ぶ 1 ループの損失
  const F = each(kind, i => corr(unitary(program(D[n], kind, 100+i), 'fwd'))), B = each(kind, i => corr(unitary(program(D[n], kind, 100+i), 'pal')));
  const gain = c => mean(B.map(A => logneg(A, early, trans(D[n], c, true))))-mean(F.map(A => logneg(A, early, trans(D[n], c, false))));
  if (gain(0) <= 0) { out[`${kind} ${n}`] = { c: 0 }; continue; } // 0 = 部品の損失がなくても往復は勝てない
  let a = 0, b = .3; assert(gain(b) < 0, n); for (let i = 0; i < 9; i++) { const c = (a+b)/2; if (gain(c) > 0) a = c; else b = c; } out[`${kind} ${n}`] = { c: (a+b)/2 }; }
if (part === 'error') for (const kind of kinds) for (const n of ['geo4', 'fib5']) for (const t of ['common', 'fixed', 'fresh']) for (const mode of MODES) {
  // common: 全ループが +2%。fixed: ループごとに違う (sd 2%) が行きと帰りは同じ。fresh: 行きと帰りも別
  const v = Array.from({length: 24}, (_, i) => { const P = program(D[n], kind, 100+i), r = rng(500+i), g = () => P.map(() => t === 'common' ? .02 : .02*r.g()), a = g(), b = t === 'fresh' ? g() : a; return gateErr(unitary(P, mode), unitary(P, mode, a, b)); });
  out[`${kind} ${n} ${t} ${mode}`] = { err: mean(v), sem: sem(v) }; }
for (const k in out) console.log(k.padEnd(26), Object.entries(out[k]).map(([n, v]) => `${n} ${v.toFixed(4)}`).join('  '));
require('fs').writeFileSync(`${__dirname}/loops-${part}.json`, JSON.stringify(out, (k, v) => typeof v === 'number' ? +v.toPrecision(4) : v));
