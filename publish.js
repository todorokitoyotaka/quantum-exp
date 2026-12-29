// 結果をダッシュボード (/quantum-exp/) に書き出す
const fs = require('fs'), d = __dirname, o = process.argv[2] || d+'/../../dashboard-serve/quantum-exp', J = f => JSON.parse(fs.readFileSync(`${d}/${f}.json`));
const r = J('results'), noise = {};
for (const k in r.noise) { noise[k] = {}; for (const n in r.noise[k]) noise[k][n] = r.noise[k][n].end; }
fs.mkdirSync(o, { recursive: true });
fs.writeFileSync(o+'/data.js', 'const DATA = '+JSON.stringify({ noise, sweep: r.sweep, length: J('robust-length'), combo: J('combo-grow') }));
fs.copyFileSync(d+'/page.html', o+'/index.html');
fs.writeFileSync(o+'/loops-data.js', 'const DATA = '+JSON.stringify(Object.fromEntries(['spread', 'loss', 'cross', 'error'].map(k => [k, J('loops-'+k)]))));
fs.copyFileSync(d+'/loops.html', o+'/loops.html');
fs.writeFileSync(o+'/zigzag-data.js', 'const DATA = '+JSON.stringify(J('zigzag')));
fs.copyFileSync(d+'/zigzag.html', o+'/zigzag.html');
fs.writeFileSync(o+'/interval-data.js', 'const DATA = '+JSON.stringify(J('interval')));
fs.copyFileSync(d+'/interval.html', o+'/interval.html');
fs.writeFileSync(o+'/event-data.js', 'const DATA = '+JSON.stringify([0, 1, 2, 3].map(i => J('event-'+i))));
fs.copyFileSync(d+'/summary.html', o+'/summary.html');
const T = m => [0, 1, 2, 3].map(i => J(`threshold-${m}-${i}`));
fs.writeFileSync(o+'/threshold-data.js', 'const DATA = '+JSON.stringify({ sweep: T('sweep'), predict: T('predict'), cap: [[0, '損失 0.3%、12 dB'], [2, '損失 1%、14 dB']].map(([i, name]) => ({ name, d: J('threshold-cap-'+i) })) }));
fs.writeFileSync(o+'/adaptive-data.js', 'const DATA = '+JSON.stringify({ pair: [0, 1, 2].map(i => J('adaptive-pair-'+i)), shape: J('adaptive-shape'), never: T('sweep').map(D => D.find(q => q.j === 0)) }));
fs.copyFileSync(d+'/adaptive.html', o+'/adaptive.html');
fs.copyFileSync(d+'/threshold.html', o+'/threshold.html');
fs.writeFileSync(o+'/where-data.js', 'const DATA = '+JSON.stringify(J('where')));
fs.copyFileSync(d+'/where.html', o+'/where.html');
fs.writeFileSync(o+'/avoid-data.js', 'const DATA = '+JSON.stringify({ block: J('block'), zeno: J('zeno'), carry: J('carry') }));
fs.copyFileSync(d+'/avoid.html', o+'/avoid.html');
fs.writeFileSync(o+'/weave-data.js', 'const DATA = '+JSON.stringify(J('weave')));
fs.copyFileSync(d+'/weave.html', o+'/weave.html');
fs.writeFileSync(o+'/trace-data.js', 'const DATA = '+JSON.stringify(Object.fromEntries(['best', 'edge', 'same', 'fair', 'mark', 'err', 'cross'].map(k => [k, J('carry2-'+k)]))));
fs.copyFileSync(d+'/trace.html', o+'/trace.html');
fs.writeFileSync(o+'/jitter-data.js', 'const DATA = '+JSON.stringify(Object.fromEntries(['curve', 'one', 'redo', 'vote'].map(k => [k, J('jitter-'+k)]))));
fs.copyFileSync(d+'/jitter.html', o+'/jitter.html');
fs.writeFileSync(o+'/echo-data.js', 'const DATA = '+JSON.stringify({ swap: J('echo-swap'), half: J('echo-half'), curve: J('echo-curve'), rows: [0, 1, 2, 3, 4, 5].flatMap(i => ['plain', 'known', 'shape', 'scan', 'both'].map(k => ({ i, k, ...J(`echo-${i}-${k}`) }))) }));
fs.copyFileSync(d+'/echo.html', o+'/echo.html');
fs.writeFileSync(o+'/gain-data.js', 'const DATA = '+JSON.stringify(J('gain')));
fs.copyFileSync(d+'/gain.html', o+'/gain.html');
fs.copyFileSync(d+'/survey.html', o+'/survey.html');
fs.writeFileSync(o+'/Proofs.lean.txt', '\ufeff'+fs.readFileSync(d+'/Proofs.lean')); // ブラウザで文字化けせず開けるように BOM を付ける
