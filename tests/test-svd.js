// Run with:  node tests/test-svd.js
// Checks the step-recording SVD against an independent one-sided Jacobi SVD.
const S = require('../js/svd.js');

function jacobiSigma(A) {
  let M = A[0].length > A.length ? S.transpose(A) : A.map(r => r.slice());
  const m = M.length, n = M[0].length;
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      let a = 0, b = 0, c = 0;
      for (let i = 0; i < m; i++) { a += M[i][p] ** 2; b += M[i][q] ** 2; c += M[i][p] * M[i][q]; }
      if (Math.abs(c) <= 1e-15 * Math.sqrt(a * b)) continue;
      off = Math.max(off, Math.abs(c) / Math.sqrt(a * b));
      const z = (b - a) / (2 * c), t = Math.sign(z || 1) / (Math.abs(z) + Math.hypot(1, z));
      const cs = 1 / Math.hypot(1, t), sn = cs * t;
      for (let i = 0; i < m; i++) { const x = M[i][p], y = M[i][q]; M[i][p] = cs * x - sn * y; M[i][q] = sn * x + cs * y; }
    }
    if (off < 1e-15) break;
  }
  const sig = [];
  for (let j = 0; j < n; j++) { let s = 0; for (let i = 0; i < m; i++) s += M[i][j] ** 2; sig.push(Math.sqrt(s)); }
  return sig.sort((x, y) => y - x);
}

let worst = { res: 0, orth: 0, sig: 0 }, count = 0, maxSweepsPerN = 0, fails = 0;
function check(A, label) {
  const r = S.computeSVD(A);
  const ref = jacobiSigma(A);
  const s1 = r.S[0] || 1;
  let sigErr = 0;
  for (let i = 0; i < ref.length; i++) sigErr = Math.max(sigErr, Math.abs(r.S[i] - ref[i]) / s1);
  for (let i = 1; i < r.S.length; i++) if (r.S[i] > r.S[i - 1] || r.S[i] < 0) throw new Error('not sorted/nonneg ' + label);
  if (r.U.length !== A.length || r.V.length !== A[0].length) throw new Error('shape ' + label);
  worst.res = Math.max(worst.res, r.residual);
  worst.orth = Math.max(worst.orth, r.orthU, r.orthV);
  worst.sig = Math.max(worst.sig, sigErr);
  maxSweepsPerN = Math.max(maxSweepsPerN, r.sweeps / Math.min(A.length, A[0].length));
  if (r.failed) fails++;
  if (r.residual > 1e-13 || r.orthU > 1e-13 || r.orthV > 1e-13 || sigErr > 1e-12) {
    console.log('FAIL', label, r.residual, r.orthU, r.orthV, sigErr); process.exitCode = 1;
  }
  count++;
  return r;
}

for (let m = 1; m <= 8; m++) for (let n = 1; n <= 8; n++) for (let seed = 1; seed <= 60; seed++) {
  check(S.randomIntMatrix(m, n, seed * 7919 + m * 31 + n), `rand ${m}x${n} s${seed}`);
  check(S.randomIntMatrix(m, n, seed, 0, 1), `01 ${m}x${n} s${seed}`);   // many zeros / rank deficiency
}
const special = {
  zero: [[0, 0, 0], [0, 0, 0]],
  one: [[5]], neg: [[-3]],
  defective: [[1, 1], [0, 1]],
  rank2: [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
  rank1: [[1, 2, 3], [2, 4, 6], [3, 6, 9], [4, 8, 12]],
  repeated: [[3, 0], [0, 3]], swap: [[0, 2], [2, 0]],
  diagUnsorted: [[1, 0, 0], [0, -5, 0], [0, 0, 3]],
  zeroDiagBidiag: [[0, 1, 0, 0], [0, 2, 1, 0], [0, 0, 0, 1], [0, 0, 0, 3]],
  identity8: Array.from({ length: 8 }, (_, i) => Array.from({ length: 8 }, (_, j) => +(i === j))),
  row: [[1, -2, 3, 4, 0]], col: [[1], [2], [-2]],
};
for (const [k, A] of Object.entries(special)) {
  const r = check(A, k);
  console.log(k.padEnd(15), 'σ =', r.S.map(x => +x.toPrecision(6)).join(', ').padEnd(40), 'rank', r.rank, 'sweeps', r.sweeps, 'steps', r.steps.length);
}
console.log(`\n${count} matrices | worst residual ${worst.res.toExponential(2)} | worst orth ${worst.orth.toExponential(2)} | worst σ err ${worst.sig.toExponential(2)} | max sweeps/n ${maxSweepsPerN.toFixed(2)} | failures ${fails}`);
