/*
 * svd.js — Golub–Kahan–Reinsch SVD with a full step-by-step record.
 *
 *   Phase 1  Householder bidiagonalization   A = U1 · B · V1ᵀ
 *   Phase 2  Implicit-shift QR (bulge chasing) on B, with Wilkinson shift,
 *            deflation and zero-diagonal handling
 *   Phase 3  Make σ ≥ 0 and sort them in decreasing order
 *
 * Everything is done on a small dense copy of the matrix so every
 * intermediate state can be shown. Works in the browser (window.SVDCore)
 * and in Node (module.exports) — no dependencies.
 */
(function (root) {
  'use strict';

  var EPS = Number.EPSILON;          // ≈ 2.22e-16
  var DEFLATE_TOL = 64 * EPS;        // relative test for negligible e_k

  /* ---------- small dense helpers ---------- */
  function zeros(m, n) {
    var M = new Array(m);
    for (var i = 0; i < m; i++) { M[i] = new Array(n).fill(0); }
    return M;
  }
  function eye(n) { var M = zeros(n, n); for (var i = 0; i < n; i++) M[i][i] = 1; return M; }
  function clone(M) { return M.map(function (r) { return r.slice(); }); }
  function transpose(M) {
    var m = M.length, n = M[0].length, T = zeros(n, m);
    for (var i = 0; i < m; i++) for (var j = 0; j < n; j++) T[j][i] = M[i][j];
    return T;
  }
  function matmul(A, B) {
    var m = A.length, k = B.length, n = B[0].length, C = zeros(m, n);
    for (var i = 0; i < m; i++) for (var p = 0; p < k; p++) {
      var a = A[i][p]; if (a === 0) continue;
      for (var j = 0; j < n; j++) C[i][j] += a * B[p][j];
    }
    return C;
  }
  function frob(M) {
    var s = 0, scale = 0, i, j;
    for (i = 0; i < M.length; i++) for (j = 0; j < M[0].length; j++) scale = Math.max(scale, Math.abs(M[i][j]));
    if (scale === 0) return 0;
    for (i = 0; i < M.length; i++) for (j = 0; j < M[0].length; j++) { var t = M[i][j] / scale; s += t * t; }
    return scale * Math.sqrt(s);
  }
  function norm2(x) { return x.length ? Math.hypot.apply(null, x) : 0; }

  /* rotate rows i,j of M:  row_i ← c·row_i + s·row_j,  row_j ← −s·row_i + c·row_j */
  function rotRows(M, i, j, c, s) {
    var Ri = M[i], Rj = M[j];
    for (var k = 0; k < Ri.length; k++) {
      var a = Ri[k], b = Rj[k];
      Ri[k] = c * a + s * b; Rj[k] = -s * a + c * b;
    }
  }
  /* rotate columns i,j of M:  col_i ← c·col_i + s·col_j,  col_j ← −s·col_i + c·col_j */
  function rotCols(M, i, j, c, s) {
    for (var k = 0; k < M.length; k++) {
      var a = M[k][i], b = M[k][j];
      M[k][i] = c * a + s * b; M[k][j] = -s * a + c * b;
    }
  }
  /* Givens: returns c, s, r with  c·y + s·z = r,  −s·y + c·z = 0 */
  function givens(y, z) {
    var r = Math.hypot(y, z);
    if (r === 0) return { c: 1, s: 0, r: 0 };
    return { c: y / r, s: z / r, r: r };
  }

  /* ---------- seeded integer matrices ---------- */
  function mulberry32(seed) {
    var a = seed >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) >>> 0;
      var t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  function randomIntMatrix(m, n, seed, lo, hi) {
    lo = (lo == null) ? -9 : lo; hi = (hi == null) ? 9 : hi;
    var rnd = mulberry32(seed), M = zeros(m, n);
    for (var i = 0; i < m; i++) for (var j = 0; j < n; j++) M[i][j] = lo + Math.floor(rnd() * (hi - lo + 1));
    return M;
  }

  /* ======================================================================
   *  computeSVD(A) → { U, S, V, steps, conv, ... }
   * ====================================================================== */
  function computeSVD(A0, opts) {
    opts = opts || {};
    var mA = A0.length, nA = A0[0].length;
    var transposed = nA > mA;                     // work with a tall matrix
    var W = transposed ? transpose(A0) : clone(A0);
    var m = W.length, n = W[0].length;
    var U = eye(m), V = eye(n);
    var steps = [], conv = [];
    var phase = 0, sweeps = 0, failed = false;
    var maxSweeps = opts.maxSweeps || 75 * Math.max(n, 1);

    function f(x) { return fmt(x); }
    function snap(kind, title, text, hl, extra) {
      var s = { kind: kind, phase: phase, title: title, text: text, M: clone(W),
                hl: hl || {}, sweeps: sweeps, convLen: conv.length, n: n };
      if (extra) for (var key in extra) s[key] = extra[key];
      steps.push(s);
    }
    function dd(i) { return W[i][i]; }
    function ee(i) { return W[i][i + 1]; }
    function eRow() { var r = []; for (var i = 0; i < n - 1; i++) r.push(Math.abs(ee(i))); return r; }

    /* ----- Phase 0: start ----- */
    snap('start', 'The starting matrix',
      transposed
        ? 'A is wide (' + mA + '×' + nA + '), so we decompose its transpose Aᵀ (' + m + '×' + n + '). ' +
          'If Aᵀ = U Σ Vᵀ then A = V Σᵀ Uᵀ, so nothing is lost. Goal: rotate and reflect until only the diagonal survives.'
        : 'Each cell is one entry; brightness shows its size on a log scale, colour shows its sign. ' +
          'Goal: use only rotations and reflections (which never change lengths) until only the diagonal survives.',
      {});

    /* ----- Phase 1: Householder bidiagonalization ----- */
    phase = 1;
    for (var k = 0; k < n; k++) {
      // left reflection: zero W[k+1..m-1][k]
      if (k < m - 1) {
        var x = [], i, j, r;
        for (i = k; i < m; i++) x.push(W[i][k]);
        var tail = norm2(x.slice(1));
        if (tail > 0) {
          var nx = norm2(x);
          var alpha = x[0] >= 0 ? -nx : nx;       // sign chosen to avoid cancellation
          var v = x.slice(); v[0] -= alpha;
          var beta = 2 / v.reduce(function (s, t) { return s + t * t; }, 0);
          for (j = k; j < n; j++) {
            var s1 = 0; for (i = k; i < m; i++) s1 += v[i - k] * W[i][j];
            s1 *= beta; for (i = k; i < m; i++) W[i][j] -= s1 * v[i - k];
          }
          for (r = 0; r < m; r++) {
            var s2 = 0; for (i = k; i < m; i++) s2 += U[r][i] * v[i - k];
            s2 *= beta; for (i = k; i < m; i++) U[r][i] -= s2 * v[i - k];
          }
          W[k][k] = alpha; for (i = k + 1; i < m; i++) W[i][k] = 0;
          var tg = []; for (i = k + 1; i < m; i++) tg.push([i, k]);
          snap('house-left', 'Householder reflection from the left (column ' + (k + 1) + ')',
            'A mirror H = I − 2vvᵀ/vᵀv reflects column ' + (k + 1) + ' (rows ' + (k + 1) + '–' + m + ') onto the axis. ' +
            'Its length ‖x‖ = ' + f(nx) + ' is kept and lands on the diagonal; ' + (m - k - 1) +
            ' entr' + (m - k - 1 === 1 ? 'y' : 'ies') + ' below become exactly 0.',
            { rowBand: [k, m - 1], colBand: [k, n - 1], target: tg, pivot: [[k, k]] });
        } else {
          snap('house-skip', 'Column ' + (k + 1) + ' is already clear',
            'Everything below the diagonal in column ' + (k + 1) + ' is already zero, so no reflection is needed.',
            { pivot: [[k, k]] });
        }
      }
      // right reflection: zero W[k][k+2..n-1]
      if (k < n - 2) {
        var y = W[k].slice(k + 1);
        var tailR = norm2(y.slice(1));
        if (tailR > 0) {
          var ny = norm2(y);
          var alphaR = y[0] >= 0 ? -ny : ny;
          var w = y.slice(); w[0] -= alphaR;
          var betaR = 2 / w.reduce(function (s, t) { return s + t * t; }, 0);
          for (r = k; r < m; r++) {
            var s3 = 0; for (j = k + 1; j < n; j++) s3 += W[r][j] * w[j - k - 1];
            s3 *= betaR; for (j = k + 1; j < n; j++) W[r][j] -= s3 * w[j - k - 1];
          }
          for (r = 0; r < n; r++) {
            var s4 = 0; for (j = k + 1; j < n; j++) s4 += V[r][j] * w[j - k - 1];
            s4 *= betaR; for (j = k + 1; j < n; j++) V[r][j] -= s4 * w[j - k - 1];
          }
          W[k][k + 1] = alphaR; for (j = k + 2; j < n; j++) W[k][j] = 0;
          var tgR = []; for (j = k + 2; j < n; j++) tgR.push([k, j]);
          snap('house-right', 'Householder reflection from the right (row ' + (k + 1) + ')',
            'Now a mirror acting on columns ' + (k + 2) + '–' + n + ' clears row ' + (k + 1) +
            ' to the right of the superdiagonal. Length ' + f(ny) + ' moves onto the superdiagonal. ' +
            'Acting on columns never disturbs the zeros we already made in column ' + (k + 1) + '.',
            { rowBand: [k, m - 1], colBand: [k + 1, n - 1], target: tgR, pivot: [[k, k + 1]] });
        }
      }
    }
    snap('bidiag-done', 'Bidiagonal form reached',
      'A = U₁ B V₁ᵀ, where B has non-zeros only on the diagonal d and the superdiagonal e. ' +
      'This took a fixed, finite number of steps. The singular values are hidden in B; ' +
      'from here on it must be an iterative process — no finite formula exists for n ≥ 5.',
      {});
    conv.push(eRow());

    /* ----- Phase 2: implicit-shift QR on the bidiagonal ----- */
    phase = 2;
    var bnorm = 0;
    for (var t = 0; t < n; t++) { bnorm = Math.max(bnorm, Math.abs(dd(t))); if (t < n - 1) bnorm = Math.max(bnorm, Math.abs(ee(t))); }
    var tolD = Math.max(n, 1) * EPS * bnorm;

    function wilkinson(p, q) {
      var dm = dd(q - 1), dn = dd(q), em = ee(q - 1), el = (q - 1 > p) ? ee(q - 2) : 0;
      var a = dm * dm + el * el, b = dm * em, c = dn * dn + em * em;
      if (b === 0) return c;
      var delta = (a - c) / 2, sg = delta >= 0 ? 1 : -1;
      return c - (b * b) / (delta + sg * Math.hypot(delta, b));
    }

    function gkStep(p, q) {
      var mu = wilkinson(p, q);
      var y = dd(p) * dd(p) - mu, z = dd(p) * ee(p), g, k2;
      snap('shift', 'QR sweep ' + sweeps + ' on rows/cols ' + (p + 1) + '–' + (q + 1),
        'The Wilkinson shift μ = ' + f(mu) + ' is the eigenvalue of the bottom 2×2 corner of BᵀB closest to its last entry, ' +
        'so √μ ≈ ' + f(Math.sqrt(Math.max(mu, 0))) + ' is a guess for a singular value. ' +
        'The first rotation is aimed using this guess.',
        { rowBand: [q - 1, q], colBand: [q - 1, q], pivot: [[q, q]] }, { mu: mu });
      for (k2 = p; k2 < q; k2++) {
        g = givens(y, z);
        rotCols(W, k2, k2 + 1, g.c, g.s); rotCols(V, k2, k2 + 1, g.c, g.s);
        if (k2 > p) { W[k2 - 1][k2] = g.r; W[k2 - 1][k2 + 1] = 0; }
        snap('rot-right', k2 === p ? 'Rotation from the right creates a bulge' : 'Right rotation pushes the bulge down',
          (k2 === p
            ? 'Rotating columns ' + (k2 + 1) + ' and ' + (k2 + 2) + ' by the shifted angle breaks the bidiagonal pattern: '
            : 'Rotating columns ' + (k2 + 1) + ' and ' + (k2 + 2) + ' clears the bulge above the superdiagonal, but ') +
          'an unwanted "bulge" appears below the diagonal at (' + (k2 + 2) + ',' + (k2 + 1) + ').',
          { rowBand: [Math.max(p, k2 - 1), Math.min(q, k2 + 1)], colBand: [k2, k2 + 1],
            target: k2 > p ? [[k2 - 1, k2 + 1]] : [], bulge: [[k2 + 1, k2]] });
        g = givens(dd(k2), W[k2 + 1][k2]);
        rotRows(W, k2, k2 + 1, g.c, g.s); rotCols(U, k2, k2 + 1, g.c, g.s);
        W[k2][k2] = g.r; W[k2 + 1][k2] = 0;
        var bul = k2 < q - 1 ? [[k2, k2 + 2]] : [];
        snap('rot-left', 'Left rotation chases the bulge',
          'Rotating rows ' + (k2 + 1) + ' and ' + (k2 + 2) + ' kills the bulge below the diagonal' +
          (bul.length ? ', which pops up again above the superdiagonal at (' + (k2 + 1) + ',' + (k2 + 3) + ').'
                      : ' — it has fallen off the corner. The sweep is complete and B is bidiagonal again.'),
          { rowBand: [k2, k2 + 1], colBand: [k2, Math.min(q, k2 + 2)],
            target: [[k2 + 1, k2]], pivot: [[k2, k2]], bulge: bul });
        if (k2 < q - 1) { y = W[k2][k2 + 1]; z = W[k2][k2 + 2]; }
      }
    }

    function chaseRow(i, q) {   // d_i = 0: chase e_i to the right with left rotations
      snap('zero-diag', 'A zero on the diagonal',
        'd' + sub(i + 1) + ' is zero, so ' + 'the matrix is singular here. We push the superdiagonal entry of row ' + (i + 1) +
        ' out to the right; row ' + (i + 1) + ' then becomes all zeros and splits off — one singular value is exactly 0.',
        { pivot: [[i, i]], rowBand: [i, i], colBand: [i, q] });
      for (var j = i + 1; j <= q; j++) {
        var g = givens(dd(j), W[i][j]);
        rotRows(W, j, i, g.c, g.s); rotCols(U, j, i, g.c, g.s);
        W[j][j] = g.r; W[i][j] = 0;
        snap('chase-row', 'Clearing row ' + (i + 1),
          'Rotating rows ' + (j + 1) + ' and ' + (i + 1) + ' moves the entry of row ' + (i + 1) + ' one step right.',
          { rowBand: [i, j], colBand: [j, Math.min(q, j + 1)], target: [[i, j]], pivot: [[j, j]],
            bulge: j < q ? [[i, j + 1]] : [] });
      }
    }
    function chaseCol(p, q) {   // d_q = 0: chase e_{q-1} upward with right rotations
      snap('zero-diag', 'A zero at the bottom of the diagonal',
        'd' + sub(q + 1) + ' is zero, so a singular value here is exactly 0. We push the entry above it up and out of column ' + (q + 1) + '.',
        { pivot: [[q, q]], colBand: [q, q], rowBand: [p, q] });
      for (var j = q - 1; j >= p; j--) {
        var g = givens(dd(j), W[j][q]);
        rotCols(W, j, q, g.c, g.s); rotCols(V, j, q, g.c, g.s);
        W[j][j] = g.r; W[j][q] = 0;
        snap('chase-col', 'Clearing column ' + (q + 1),
          'Rotating columns ' + (j + 1) + ' and ' + (q + 1) + ' moves the entry of column ' + (q + 1) + ' one step up.',
          { colBand: [j, q], rowBand: [Math.max(p, j - 1), j], target: [[j, q]], pivot: [[j, j]],
            bulge: j > p ? [[j - 1, q]] : [] });
      }
    }

    while (true) {
      // 1. negligible superdiagonal entries → exactly zero (deflation)
      for (var i2 = 0; i2 < n - 1; i2++) {
        var e2 = ee(i2);
        if (e2 !== 0 && Math.abs(e2) <= DEFLATE_TOL * (Math.abs(dd(i2)) + Math.abs(dd(i2 + 1)))) {
          W[i2][i2 + 1] = 0;
          snap('deflate', 'Deflation: e' + sub(i2 + 1) + ' is negligible',
            '|e' + sub(i2 + 1) + '| = ' + f(Math.abs(e2)) + ' is below rounding level relative to its neighbours, so it is set to 0. ' +
            'The problem splits into two smaller independent pieces.',
            { target: [[i2, i2 + 1]] });
        }
      }
      // 2. negligible diagonal entries → exactly zero
      for (var i3 = 0; i3 < n; i3++) {
        if (dd(i3) !== 0 && Math.abs(dd(i3)) <= tolD) {
          var old = dd(i3); W[i3][i3] = 0;
          snap('tiny-diag', 'Negligible diagonal entry',
            'd' + sub(i3 + 1) + ' = ' + f(old) + ' is at rounding level compared with ‖B‖, so it is set to exactly 0.',
            { target: [[i3, i3]] });
        }
      }
      // 3. find the bottom unreduced block p..q
      var q = n - 1;
      while (q > 0 && ee(q - 1) === 0) q--;
      if (q === 0) break;
      var p = q - 1;
      while (p > 0 && ee(p - 1) !== 0) p--;
      // 4. zero on the diagonal?
      var handled = false;
      for (var i4 = p; i4 < q; i4++) if (dd(i4) === 0) { chaseRow(i4, q); handled = true; break; }
      if (!handled && dd(q) === 0) { chaseCol(p, q); handled = true; }
      if (handled) continue;
      // 5. a QR sweep
      if (sweeps >= maxSweeps) {
        failed = true;
        snap('fail', 'Iteration limit reached',
          'After ' + sweeps + ' sweeps the off-diagonal has not become negligible. This is extraordinarily rare; ' +
          'the partial result is shown but is not a converged SVD.', {});
        break;
      }
      sweeps++;
      gkStep(p, q);
      conv.push(eRow());
    }

    /* ----- Phase 3: signs and order ----- */
    phase = 3;
    var flips = [];
    for (var a = 0; a < n; a++) if (W[a][a] < 0) {
      W[a][a] = -W[a][a];
      for (var b = 0; b < n; b++) V[b][a] = -V[b][a];
      flips.push([a, a]);
    }
    if (flips.length) snap('signs', 'Making every σ non-negative',
      flips.length + ' diagonal entr' + (flips.length === 1 ? 'y was' : 'ies were') + ' negative. ' +
      'Flipping the sign of the matching column of V fixes this without changing the product.',
      { pivot: flips });
    var swapped = false;
    for (var s5 = 0; s5 < n; s5++) {
      var best = s5;
      for (var t5 = s5 + 1; t5 < n; t5++) if (W[t5][t5] > W[best][best]) best = t5;
      if (best !== s5) {
        swapped = true;
        var tmp = W[s5][s5]; W[s5][s5] = W[best][best]; W[best][best] = tmp;
        for (var r5 = 0; r5 < m; r5++) { tmp = U[r5][s5]; U[r5][s5] = U[r5][best]; U[r5][best] = tmp; }
        for (r5 = 0; r5 < n; r5++) { tmp = V[r5][s5]; V[r5][s5] = V[r5][best]; V[r5][best] = tmp; }
      }
    }
    if (swapped) snap('sort', 'Sorting σ₁ ≥ σ₂ ≥ …',
      'Swapping diagonal entries, together with the matching columns of U and V, puts the singular values in decreasing order.',
      { pivot: diagCells(n) });

    var S = []; for (var d5 = 0; d5 < n; d5++) S.push(W[d5][d5]);
    var rankTol = Math.max(mA, nA) * EPS * (S[0] || 0);
    var rank = S.filter(function (sv) { return sv > rankTol; }).length;

    var Uout = transposed ? V : U, Vout = transposed ? U : V;
    var res = residuals(A0, Uout, S, Vout);

    phase = 4;
    snap('done', failed ? 'Stopped' : 'Done: A = U Σ Vᵀ',
      failed ? 'The iteration limit was reached.'
        : 'Singular values: ' + S.map(function (sv) { return f(sv); }).join(', ') + '. ' +
          'Rank = ' + rank + (rank < Math.min(mA, nA) ? ' — some singular values are 0, so A squashes some direction flat.' : ' (full rank).') +
          ' Check: ‖A − UΣVᵀ‖/‖A‖ = ' + res.rel.toExponential(1) + '.',
      { pivot: diagCells(n) });

    return { U: Uout, V: Vout, S: S, m: mA, n: nA, transposed: transposed, steps: steps, conv: conv,
             sweeps: sweeps, failed: failed, rank: rank, rankTol: rankTol,
             residual: res.rel, orthU: res.orthU, orthV: res.orthV };
  }

  function residuals(A, U, S, V) {
    var m = A.length, n = A[0].length, k = S.length, i, j, p;
    var R = zeros(m, n);
    for (i = 0; i < m; i++) for (j = 0; j < n; j++) {
      var s = 0; for (p = 0; p < k; p++) s += U[i][p] * S[p] * V[j][p];
      R[i][j] = A[i][j] - s;
    }
    var nA = frob(A);
    var rel = nA === 0 ? frob(R) : frob(R) / nA;
    return { rel: rel, orthU: orthErr(U), orthV: orthErr(V) };
  }
  function orthErr(Q) {
    var G = matmul(transpose(Q), Q), e = 0;
    for (var i = 0; i < G.length; i++) for (var j = 0; j < G.length; j++) e = Math.max(e, Math.abs(G[i][j] - (i === j ? 1 : 0)));
    return e;
  }
  function diagCells(n) { var c = []; for (var i = 0; i < n; i++) c.push([i, i]); return c; }
  function sub(k) { return String(k).replace(/\d/g, function (c) { return '₀₁₂₃₄₅₆₇₈₉'[+c]; }); }
  function fmt(x) {
    if (x === 0) return '0';
    var a = Math.abs(x);
    if (a >= 1e-3 && a < 1e5) return (+x.toFixed(a >= 100 ? 2 : 4)).toString();
    return x.toExponential(2);
  }

  var api = { computeSVD: computeSVD, randomIntMatrix: randomIntMatrix, fmt: fmt, sub: sub,
              matmul: matmul, transpose: transpose, EPS: EPS };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.SVDCore = api;
})(this);
