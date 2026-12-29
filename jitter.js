// 実験 14: 損失 e と位相の乱れ σ (rad/周) が両方あるときの最適な回数。node jitter.js [--test | 部の名前]
// 乱れは 2 種類。fast = 毎周ばらばら (実験 10 と同じ), slow = 試行のあいだずっと同じずれ (大きさは正規分布)
// 壁があれば b の光は必ず吸収されるので「なし」とは出ない。間違いは「壁に当てる」(d) と「壁がないのにありと答える」(f) の 2 つ
const assert = require('assert'), fs = require('fs'), { rng } = require('./sim.js'), Z = require('./zeno.js'), PI = Math.PI;
function wall(N, e) { const c2 = Math.cos(PI/2/N)**2, r = (1-e)*c2, stay = r**N, abs = (1-c2)*(1-stay)/(1-r); return { stay, abs, d: abs/(abs+stay) }; }
// 壁なしで、届いた光が a にいる割合。損失は両方の道で同じなので効かない
const memo = new Map();
function fast(N, s) { const key = N+','+s; if (memo.has(key)) return memo.get(key); const C = Math.cos(PI/N), S = Math.sin(PI/N), k = Math.exp(-s*s/2); let z = 1, x = 0; for (let i = 0; i < N; i++) [z, x] = [C*z-S*x, k*(S*z+C*x)]; const f = (1+z)/2; memo.set(key, f); return f; }
const fix = (N, p) => { const s = Math.sin(PI/2/N), a = Math.acos(Math.cos(PI/2/N)*Math.cos(p/2)); return 1-(s*Math.sin(N*a)/Math.sin(a))**2; };
const slow = (N, s, m = 1) => { let t = 0, w = 0; const K = 1200; for (let i = 0; i <= K; i++) { const u = 6*i/K, g = Math.exp(-u*u/2)*(i%K ? 1 : .5); t += g*fix(N, u*s)**m; w += g; } return t/w; }; // m 回とも同じずれ
const F = { fast: (N, s, m = 1) => fast(N, s)**m, slow };
const one = (N, e, s, kind = 'fast') => { const q = (1-e)**N; return 1-(wall(N, e).stay+q*(1-F[kind](N, s)))/2; }; // 1 回で正しく答えられない割合 (壁の有無は半々)
const redo = (N, e, s, m = 1, kind = 'fast') => (1-(1-wall(N, e).d)**m+F[kind](N, s, m))/2;    // 失われたらやり直す。「なし」が出れば確定、「あり」は m 回続いたら信じる
function argmin(f, hi) { const g = [...new Set(Array.from({ length: 90 }, (_, i) => Math.round(2*(hi/2)**(i/89))))], v = g.map(f); let j = v.indexOf(Math.min(...v)), lo = g[Math.max(0, j-1)], up = g[Math.min(g.length-1, j+1)]; while (up-lo > 2) { const a = lo+Math.floor((up-lo)/3), b = up-Math.floor((up-lo)/3); if (f(a) <= f(b)) up = b; else lo = a; } let N = lo; for (let n = lo; n <= up; n++) if (f(n) < f(N)) N = n; return { N, v: f(N) }; }
// 式。1 回: N = π / (2√(2e + σ²/8)), 失敗 = π√((e + σ²/16)/2)。やり直し: x = eN が (2(e^x-1) - x e^x)/x³ = (σ/e)²/(2π²) の解
const N1 = (e, s) => PI/2/Math.sqrt(2*e+s*s/8), E1 = (e, s) => PI*Math.sqrt((e+s*s/16)/2);
function N2(e, s) { let a = 1e-9, b = 1.5936242600; const h = x => (2*Math.expm1(x)-x*Math.exp(x))/x**3; for (let i = 0; i < 200; i++) { const x = (a+b)/2; if (h(x) > (s/e)**2/2/PI**2) a = x; else b = x; } return a/e; }
const N2s = (e, s) => 1/Math.hypot(s/(Math.SQRT2*PI), e/1.5936); // 覚えやすい近似
const hi = (e, s) => Math.max(20, Math.min(Math.ceil(5/e), 60000));
if (process.argv[2] === '--test') { const near = (a, b, t, m) => assert(Math.abs(a-b) < t, `${m}: ${a} ${b}`);
  for (const [N, e] of [[7, .01], [160, .01], [50, 0]]) { const a = wall(N, e), b = Z.run(N, { e }); near(a.stay, b.stay, 1e-12, '壁の閉じた形'); near(a.abs, b.abs, 1e-12, '当たる割合'); }
  for (const q of JSON.parse(fs.readFileSync(__dirname+'/zeno.json')).noise.filter(q => q.name === 'ph')) near(fast(q.N, q.k), q.absent, 4*q.sem, '実験 10 の乱数の結果と一致');
  for (const [N, p] of [[9, .2], [60, .03], [60, .4]]) near(fix(N, p), Z.run(N, { t: 1, ph: p, r: { g: () => 1 } }).stay, 1e-10, '同じずれの閉じた形');
  { const r = rng(5), K = 2e5; for (const m of [1, 2]) { let t = 0; for (let i = 0; i < K; i++) t += fix(40, .03*r.g())**m; near(slow(40, .03, m), t/K, .003, '正規分布の平均'); } }
  for (const [N, s] of [[16, .1], [160, .1], [1000, .01]]) near(fast(N, s)/((1-Math.exp(-s*s*N/4))/2), 1, .02, 'f = (1-e^(-σ²N/4))/2');
  near(slow(100, 1e-3)/(1e-3*100/PI)**2, 1, .01, '遅い乱れは (σN/π)²');
  { // やり直しの手順そのものを乱数で
    const r = rng(9), N = 30, e = .02, s = .2, m = 2, w = wall(N, e), f = fast(N, s), q = (1-e)**N; let bad = 0; const K = 2e5; for (let i = 0; i < K; i++) { const has = i%2; let c = 0; for (;;) { const u = r(); if (has) { if (u < w.abs) { bad++; break; } if (u < w.abs+w.stay && ++c === m) break; } else if (u < q) { if (u >= q*f) break; if (++c === m) { bad++; break; } } } } near(bad/K, redo(N, e, s, m), .004, '手順の模擬'); }
  { const f = N => redo(N, .003, .03), a = argmin(f, 2000); let b = 2; for (let n = 2; n <= 2000; n++) if (f(n) < f(b)) b = n; near(a.N, b, .5, '最適の探し方'); }
  console.log('ok'); process.exit(); }
const es = [1e-4, 1e-3, .01], ss = [0, .001, .003, .01, .03, .1, .3];
const parts = {
  curve: () => [0, .003, .01, .03, .1].map(s => ({ s, p: [...new Set(Array.from({ length: 70 }, (_, i) => Math.round(5*1000**(i/69))))].map(N => [N, redo(N, .001, s)]) })),
  one: () => es.flatMap(e => ss.map(s => { const b = argmin(N => one(N, e, s), hi(e)); return { e, s, N: b.N, fN: N1(e, s), fail: b.v, fFail: E1(e, s), atF: one(Math.max(2, Math.round(N1(e, s))), e, s) }; })),
  redo: () => es.flatMap(e => ss.map(s => { const b = argmin(N => redo(N, e, s), hi(e)), at = N => redo(Math.max(2, Math.round(N)), e, s); return { e, s, N: b.N, fN: N2(e, s), sN: N2s(e, s), fail: b.v, atF: at(N2(e, s)), atS: at(N2s(e, s)), atOld: at(1.5936/e) }; })),
  // m 回続くまで信じない。useFast = 速い乱れ用に選んだ N と m を、遅い乱れで使ったとき
  vote: () => [1e-4, 1e-3, .01].flatMap(e => [.01, .03, .1].map(s => { const o = { e, s }; for (const k of ['fast', 'slow']) { const v = (k === 'fast' ? Array.from({ length: 24 }, (_, i) => i+1) : [1, 2, 3, 4]).map(m => ({ m, ...argmin(N => redo(N, e, s, m, k), Math.min(hi(e), k === 'slow' ? 5000 : 60000)) })), b = v.reduce((x, y) => y.v < x.v ? y : x); o[k+'1'] = v[0].v; o[k+'N1'] = v[0].N; o[k+'2'] = v[1].v; o[k+'M'] = b.m; o[k+'N'] = b.N; o[k] = b.v; } o.cross = redo(o.fastN, e, s, o.fastM, 'slow'); o.cross1 = redo(o.fastN1, e, s, 1, 'slow'); return o; })) };
for (const k of process.argv[2] ? [process.argv[2]] : Object.keys(parts)) { const r = parts[k](); fs.writeFileSync(`${__dirname}/jitter-${k}.json`, JSON.stringify(r, (k, v) => typeof v === 'number' ? +v.toPrecision(5) : v)); console.log(k); if (k !== 'curve') console.table(r.map(q => Object.fromEntries(Object.entries(q).map(([a, b]) => [a, +b.toPrecision(4)])))); }
