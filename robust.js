// 鏡の誤差への強さが、144 周という終点や誤差の入れ方の偶然でないかを確かめる。node robust.js length|split|both
const { run, rng, mean, NOISE } = require('./sim.js');
let f = 'A', p = 'B'; while (f.length < 2000) [f, p] = [f+p, f];
const shuf = (s, r) => { const a = [...s]; for (let i = a.length-1; i > 0; i--) { const j = Math.floor(r()*(i+1)); [a[i], a[j]] = [a[j], a[i]]; } return a.join(''); };
const rep = w => (o, L) => w.repeat(L).slice(o, o+L);
// o = 開始位置
const Q = { ab: rep('AB'), p5: rep('ABAAB'), p8: rep('ABAABABA'), p13: rep('ABAABABAABAAB'), xy8: rep('ABABBABA'), fib: (o, L) => f.slice(o, o+L), rand: (o, L) => shuf(f.slice(o, o+L), rng(o+77)) };
const part = process.argv[2], out = {};
if (part === 'length') for (const L of [89, 144, 233, 377, 610]) for (const e of [.01, .02, .05]) { // 終点は L〜L+40 で平均, 開始 60 通り
  const r = {}; for (const n in Q) { const v = []; for (let o = 0; o < 60; o++) v.push(1-mean(run(Q[n](o, L+40), null, e).slice(L-1))); r[n] = mean(v); r[n+'_max'] = Math.max(...v); } out[`L${L} e${e}`] = r; }
if (part === 'split') for (const [ex, ez] of [[.05, 0], [0, .05], [.05, .05], [.05, -.05], [.05, .02], [.02, .05]]) {
  const r = {}; for (const n in Q) { const v = []; for (let o = 0; o < 60; o++) v.push(1-mean(run(Q[n](o, 184), null, ex, ez).slice(103))); r[n] = mean(v); } out[`A${ex} B${ez}`] = r; }
if (part === 'both') for (const e of [0, .02, .05]) { // 1/f の位相雑音 + 鏡の誤差
  const r = {}; for (const n in Q) { const v = []; for (let i = 0; i < 1000; i++) v.push(1-run(Q[n](n === 'rand' ? i : i%60, 144), NOISE.pink(rng(5000+i), .05), e)[143]); r[n] = mean(v); } out[`1/f + e${e}`] = r; }
for (const k in out) console.log(k.padEnd(14), Object.entries(out[k]).filter(([n]) => !n.endsWith('_max')).map(([n, v]) => `${n} ${v.toFixed(4)}${out[k][n+'_max'] ? '(' + out[k][n+'_max'].toFixed(3) + ')' : ''}`).join('  '));
require('fs').writeFileSync(`${__dirname}/robust-${part}.json`, JSON.stringify(out, (k, v) => typeof v === 'number' ? +v.toPrecision(4) : v));
