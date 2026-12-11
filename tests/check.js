// Run with:  node tests/check.js
// 1. Runs the in-page port of the two-microphone separator and compares it, line by line,
//    with the output of the Haskell program (tests/expected_output.txt).
// 2. Runs the one-microphone moving-grid separator on known mixtures and prints the scores.
const fs = require('fs');
const path = require('path');
const root = path.join(__dirname, '..');
const html = fs.readFileSync(path.join(root, 'docs', 'index.html'), 'utf8');
const grab = id => html.match(new RegExp('<script id="' + id + '">([\\s\\S]*?)</script>'))[1];
(0, eval)(grab('separator'));
(0, eval)(grab('sieve'));
const S = globalThis.Separator, V = globalThis.Sieve;

// ---- 1. two microphones (ICA) ----
const s1 = S.voice(S.LOW), s2 = S.voice(S.HIGH), lines = [];
const P = (name, y) => { const p = S.purity(s1, s2, y); lines.push(`${name} purity_dB ${p.dB.toFixed(6)} closest_source ${p.k}`); };
lines.push('experiment 1: two voices, two microphones');
let mics = S.mix(S.mixingMatrix(1), s1, s2), r = S.separate(mics);
P('mic1', mics[0]); P('mic2', mics[1]); P('out1', r.out[0]); P('out2', r.out[1]);
lines.push('out1 checksum ' + S.checksum(r.out[0]).toFixed(10));
lines.push('out2 checksum ' + S.checksum(r.out[1]).toFixed(10));
lines.push('experiment 2: one voice only, separator still asked for two');
r = S.separate(S.mix([[1, 0], [0.5, 0]], s1, new Float64Array(S.N)));
lines.push('out1 correlation_with_voice ' + S.inner(S.standardise(r.out[0]), s1).toFixed(6));
lines.push('out2 correlation_with_voice ' + S.inner(S.standardise(r.out[1]), s1).toFixed(6));
lines.push('out2 is microphone hiss amplified by_dB ' + S.dB(1 / r.eig[1]).toFixed(3));
lines.push('eigenvalues ' + r.eig[0].toFixed(10) + ' ' + r.eig[1].toFixed(12));
lines.push('out2 checksum ' + S.checksum(r.out[1]).toFixed(10));
lines.push('experiment 3: microphone difference against purity of the worse output');
for (const d of [1, 0.3, 0.1, 0.03, 0.01, 0.003]) {
  const q = S.separate(S.mix(S.mixingMatrix(d), s1, s2));
  lines.push(`difference ${d.toFixed(3)} worst_purity_dB ${Math.min(S.purity(s1, s2, q.out[0]).dB, S.purity(s1, s2, q.out[1]).dB).toFixed(6)}`);
}
const expected = fs.readFileSync(path.join(__dirname, 'expected_output.txt'), 'utf8').trim().split('\n');
let bad = 0;
expected.forEach((e, i) => { if (e !== lines[i]) { bad++; console.log('MISMATCH line ' + (i + 1) + '\n  expected: ' + e + '\n  got:      ' + lines[i]); } });
if (lines.length !== expected.length) bad++;
console.log(bad ? `two-microphone port: ${bad} mismatches` : `two-microphone port: all ${expected.length} lines match the Haskell output`);

// ---- 2. one microphone (moving grid) ----
const lowV = p => S.voice(Object.assign({}, S.LOW, { pitch: p }));
const highV = p => S.voice(Object.assign({}, S.HIGH, { pitch: p }));
const add = (a, b) => a.map((v, i) => v + b[i]);
const rows = [];
function two(pl, ph) {
  const a = lowV(pl), b = highV(ph), x = add(a, b), q = V.analyse(x);
  rows.push({ case: `two voices ${pl}+${ph} Hz`, framesWithTwoGrids: (100 * q.twoFraction).toFixed(0) + '%',
    foundLow: q.medianLow.toFixed(1), foundHigh: q.medianHigh.toFixed(1),
    rawMixLow_dB: V.matchDb(x, a).toFixed(1), outLow_dB: V.matchDb(q.outs[0], a).toFixed(1),
    rawMixHigh_dB: V.matchDb(x, b).toFixed(1), outHigh_dB: V.matchDb(q.outs[1], b).toFixed(1) });
}
function one(make, p) {
  const s = make(p), q = V.analyse(s);
  rows.push({ case: `ONE voice ${p} Hz`, framesWithTwoGrids: (100 * q.twoFraction).toFixed(0) + '%',
    foundLow: q.medianLow.toFixed(1), foundHigh: q.medianHigh.toFixed(1),
    rawMixLow_dB: '-', outLow_dB: V.matchDb(q.outs[0], s).toFixed(1), rawMixHigh_dB: '-', outHigh_dB: V.matchDb(q.outs[1], s).toFixed(1) });
}
for (const ph of [140, 150, 165, 185, 200, 210, 220, 240, 260]) two(110, ph);
two(95, 250); two(130, 170);
one(lowV, 110); one(lowV, 90); one(lowV, 150); one(highV, 210); one(highV, 170); one(highV, 250);
console.table(rows);
process.exit(bad ? 1 : 0);
