/* app.js — UI for SVD in Motion (vanilla JS, no modules, works from file://) */
(function () {
  'use strict';
  var Core = window.SVDCore;
  var MAXDIM = 8, MINV = -999, MAXV = 999;
  var POS = '34, 211, 238', NEG = '244, 114, 182';
  var DELAYS = [1900, 1350, 980, 720, 520, 360, 240, 150, 90, 45];

  var $ = function (id) { return document.getElementById(id); };
  var state = { rows: 4, cols: 4, A: null, seed: 1976, run: null, idx: 0, playing: false, timer: null, maxAbs: 1 };

  /* ---------------- presets ---------------- */
  var PRESETS = {
    rank2: [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
    rank1: [[1, 2, 3], [2, 4, 6], [-1, -2, -3], [3, 6, 9]],
    defective: [[1, 1], [0, 1]],
    rotation: [[0, -2], [2, 0]]
  };

  function setMatrix(A) {
    state.A = A; state.rows = A.length; state.cols = A[0].length;
    $('rowsOut').textContent = state.rows; $('colsOut').textContent = state.cols;
    buildEditor(); recompute();
  }
  function randomMatrix(m, n) { return Core.randomIntMatrix(m, n, state.seed); }

  function applyPreset() {
    var p = $('preset').value;
    if (p === 'random') setMatrix(randomMatrix(state.rows, state.cols));
    else if (p === 'zero') setMatrix(zeros(state.rows, state.cols));
    else if (p === 'tall') setMatrix(randomMatrix(6, 3));
    else if (p === 'wide') setMatrix(randomMatrix(2, 5));
    else setMatrix(PRESETS[p].map(function (r) { return r.slice(); }));
  }
  function zeros(m, n) { var Z = []; for (var i = 0; i < m; i++) Z.push(new Array(n).fill(0)); return Z; }

  function resize(m, n) {
    // keep the entries you already have, fill new ones from the seed
    var R = randomMatrix(m, n);
    for (var i = 0; i < m; i++) for (var j = 0; j < n; j++)
      if (i < state.rows && j < state.cols) R[i][j] = state.A[i][j];
    setMatrix(R);
  }

  /* ---------------- editor ---------------- */
  function buildEditor() {
    var ed = $('editor'); ed.innerHTML = '';
    ed.style.gridTemplateColumns = 'repeat(' + state.cols + ', minmax(30px, 1fr))';
    for (var i = 0; i < state.rows; i++) for (var j = 0; j < state.cols; j++) {
      var inp = document.createElement('input');
      inp.type = 'number'; inp.step = '1'; inp.min = MINV; inp.max = MAXV;
      inp.value = state.A[i][j]; inp.dataset.i = i; inp.dataset.j = j;
      inp.setAttribute('aria-label', 'entry row ' + (i + 1) + ' column ' + (j + 1));
      inp.addEventListener('input', onEdit);
      inp.addEventListener('change', onEdit);
      ed.appendChild(inp);
    }
  }
  function onEdit(ev) {
    var inp = ev.target, s = inp.value.trim();
    var ok = /^-?\d+$/.test(s) && +s >= MINV && +s <= MAXV;
    inp.classList.toggle('bad', !ok);
    if (!ok) return;
    var v = parseInt(s, 10), i = +inp.dataset.i, j = +inp.dataset.j;
    if (state.A[i][j] === v) return;
    state.A[i][j] = v;
    $('preset').value = 'random';
    recompute();
  }

  /* ---------------- run ---------------- */
  function recompute() {
    pause();
    state.run = Core.computeSVD(state.A);
    var mx = 0;
    state.run.steps.forEach(function (s) { s.M.forEach(function (r) { r.forEach(function (x) { mx = Math.max(mx, Math.abs(x)); }); }); });
    state.maxAbs = mx || 1;
    state.idx = 0;
    buildGrid(); render();
  }

  /* ---------------- stage grid ---------------- */
  var cells = [];
  function buildGrid() {
    var M = state.run.steps[0].M, m = M.length, n = M[0].length;
    var g = $('grid'); g.innerHTML = ''; cells = [];
    g.style.gridTemplateColumns = '18px repeat(' + n + ', var(--cell))';
    g.appendChild(lbl(''));
    for (var j = 0; j < n; j++) g.appendChild(lbl(j + 1));
    for (var i = 0; i < m; i++) {
      g.appendChild(lbl(i + 1)); cells.push([]);
      for (j = 0; j < n; j++) {
        var c = document.createElement('div'); c.className = 'cell';
        var v = document.createElement('span'); v.className = 'v'; c.appendChild(v);
        g.appendChild(c); cells[i].push(c);
      }
    }
    sizeCells();
  }
  function lbl(t) { var d = document.createElement('div'); d.className = 'lbl'; d.textContent = t; return d; }
  function sizeCells() {
    if (!state.run) return;
    var M = state.run.steps[0].M, m = M.length, n = M[0].length;
    var w = $('grid').parentElement.clientWidth - 40;
    var size = Math.floor(Math.min((w - 6 * n) / n, (560 - 6 * m) / m, 84));
    size = Math.max(34, size);
    document.documentElement.style.setProperty('--cell', size + 'px');
  }

  function cellFmt(x) {
    if (x === 0) return '0';
    if (Number.isInteger(x) && Math.abs(x) < 1000) return String(x);
    var a = Math.abs(x);
    if (a >= 100) return x.toFixed(0);
    if (a >= 10) return x.toFixed(1);
    if (a >= 0.01) return x.toFixed(2);
    return x.toExponential(0);        // tiny but not zero: show its size, e.g. 3e-9
  }

  function inBand(hl, i, j) {
    return hl.rowBand && hl.colBand && i >= hl.rowBand[0] && i <= hl.rowBand[1] && j >= hl.colBand[0] && j <= hl.colBand[1];
  }
  function has(list, i, j) { if (!list) return false; for (var k = 0; k < list.length; k++) if (list[k][0] === i && list[k][1] === j) return true; return false; }

  function isolated(M, i) {   // row i and column i are zero except the diagonal
    for (var j = 0; j < M[0].length; j++) if (j !== i && M[i][j] !== 0) return false;
    for (var r = 0; r < M.length; r++) if (r !== i && M[r][i] !== 0) return false;
    return true;
  }

  function render() {
    var run = state.run, s = run.steps[state.idx], M = s.M, hl = s.hl;
    var m = M.length, n = M[0].length;
    for (var i = 0; i < m; i++) for (var j = 0; j < n; j++) {
      var c = cells[i][j], x = M[i][j];
      c.firstChild.textContent = cellFmt(x);
      paint(c, x);
      var cl = c.classList;
      cl.toggle('pattern', s.phase < 3 ? (j === i || j === i + 1) : j === i);
      cl.toggle('band', inBand(hl, i, j));
      cl.toggle('pivot', has(hl.pivot, i, j));
      cl.toggle('target', has(hl.target, i, j));
      cl.toggle('bulge', has(hl.bulge, i, j));
      cl.toggle('locked', s.phase >= 2 && i === j && isolated(M, i));
    }
    // text
    var tags = ['Start', 'Phase 1 · Householder', 'Phase 2 · QR iteration', 'Phase 3 · Polish', 'Finished'];
    $('phaseTag').textContent = tags[s.phase] + (s.phase === 2 && s.sweeps ? ' · sweep ' + s.sweeps : '');
    $('stepTitle').textContent = s.title;
    $('stepText').textContent = s.text;
    var ex = document.querySelector('.explain'); ex.classList.remove('flash'); void ex.offsetWidth; ex.classList.add('flash');
    // phases
    document.querySelectorAll('#phases span').forEach(function (sp) {
      var p = +sp.dataset.p;
      sp.classList.toggle('on', p === s.phase);
      sp.classList.toggle('done', p < s.phase);
    });
    // formula
    var T = run.transposed ? 'A<sup>T</sup>' : 'A';
    var fm = [
      '<b>' + T + '</b> &nbsp;<span style="color:var(--muted)">' + m + '×' + n + '</span>',
      T + ' = U₁ · <b>B</b> · V₁ᵀ',
      T + ' = U · (<b>B → Σ</b>) · Vᵀ',
      T + ' = U · <span class="s">Σ</span> · Vᵀ',
      'A = U · <span class="s">Σ</span> · Vᵀ ✓'
    ];
    $('formula').innerHTML = fm[s.phase];
    // progress
    var N = run.steps.length;
    $('counter').textContent = (state.idx + 1) + ' / ' + N;
    $('bar').style.width = (100 * (state.idx + 1) / N) + '%';
    drawPlot(s);
    if (state.idx === N - 1) showResults(); else $('results').hidden = true;
  }

  function paint(c, x) {
    if (x === 0) { c.style.background = ''; c.style.boxShadow = ''; c.classList.add('zero'); return; }
    c.classList.remove('zero');
    var t = 1 + Math.log10(Math.abs(x) / state.maxAbs) / 7;   // 7 decades of dynamic range
    t = Math.max(0.05, Math.min(1, t));
    var rgb = x > 0 ? POS : NEG;
    c.style.background = 'rgba(' + rgb + ',' + (0.07 + 0.6 * t).toFixed(3) + ')';
    c.style.boxShadow = '0 0 ' + Math.round(26 * t * t) + 'px rgba(' + rgb + ',' + (0.5 * t * t).toFixed(3) + ')';
  }

  /* ---------------- convergence plot ---------------- */
  var SVGNS = 'http://www.w3.org/2000/svg';
  function el(name, attrs, text) {
    var e = document.createElementNS(SVGNS, name);
    for (var k in attrs) e.setAttribute(k, attrs[k]);
    if (text != null) e.textContent = text;
    return e;
  }
  function drawPlot(step) {
    var svg = $('plot'); while (svg.firstChild) svg.removeChild(svg.firstChild);
    var conv = state.run.conv, K = conv.length ? conv[0].length : 0;
    var W = 340, H = 210, L = 34, R = 10, Tp = 10, B = 26;
    if (K === 0) {
      svg.appendChild(el('text', { x: W / 2, y: H / 2, 'text-anchor': 'middle' }, 'One column: no off-diagonal entries.'));
      $('plotHint').textContent = 'With a single column, the bidiagonal form is already diagonal.';
      return;
    }
    $('plotHint').textContent = 'Phase 2 drives these to zero — typically several digits per sweep. A line ends when its entry is deflated to exactly 0.';
    var total = Math.max(1, conv.length - 1);
    var top = Math.ceil(Math.log10(state.maxAbs)) + 0.3, bot = -17;
    var X = function (s) { return L + (W - L - R) * s / total; };
    var Y = function (v) { return Tp + (H - Tp - B) * (top - v) / (top - bot); };
    // axes & grid
    for (var v = 5 * Math.floor(top / 5); v >= bot; v -= 5) {
      svg.appendChild(el('line', { x1: L, x2: W - R, y1: Y(v), y2: Y(v), stroke: 'rgba(255,255,255,.07)' }));
      svg.appendChild(el('text', { x: L - 4, y: Y(v) + 3, 'text-anchor': 'end' }, '1e' + v));
    }
    var epsY = Y(Math.log10(Core.EPS));
    svg.appendChild(el('line', { x1: L, x2: W - R, y1: epsY, y2: epsY, stroke: 'rgba(251,191,36,.5)', 'stroke-dasharray': '4 4' }));
    svg.appendChild(el('text', { x: L + 4, y: epsY - 4, 'text-anchor': 'start', fill: '#fbbf24' }, 'machine precision'));
    var stepEvery = Math.max(1, Math.ceil(total / 10));
    for (var s = 0; s <= total; s += stepEvery) svg.appendChild(el('text', { x: X(s), y: H - 10, 'text-anchor': 'middle' }, s));
    svg.appendChild(el('text', { x: L, y: H - 0, 'text-anchor': 'start' }, 'QR sweep →'));

    var shown = step.phase >= 2 ? step.convLen : 0;
    if (step.kind === 'bidiag-done') shown = 0;
    if (step.phase >= 2 && shown === 0) shown = 1;
    for (var k = 0; k < K; k++) {
      var col = 'hsl(' + (190 + k * 37) % 360 + ' 90% 65%)', pts = [], dead = null;
      for (var t = 0; t < shown; t++) {
        var e = conv[t][k];
        if (e === 0) { dead = t; break; }
        pts.push(X(t).toFixed(1) + ',' + Y(Math.log10(e)).toFixed(1));
      }
      if (dead !== null) pts.push(X(dead).toFixed(1) + ',' + Y(bot).toFixed(1));
      if (pts.length > 1) svg.appendChild(el('polyline', { points: pts.join(' '), fill: 'none', stroke: col, 'stroke-width': 2, 'stroke-linejoin': 'round', style: 'filter: drop-shadow(0 0 3px ' + col + ')' }));
      pts.forEach(function (p, idx) {
        var xy = p.split(',');
        svg.appendChild(el('circle', { cx: xy[0], cy: xy[1], r: (dead !== null && idx === pts.length - 1) ? 3.5 : 2.2, fill: col }));
      });
      if (K <= 4 && pts.length > 1 && dead === null) {
        var last = pts[pts.length - 1].split(',');
        svg.appendChild(el('text', { x: +last[0] + 5, y: +last[1] + 3, fill: col }, 'e' + Core.sub(k + 1)));
      }
    }
  }

  /* ---------------- results ---------------- */
  function showResults() {
    var run = state.run, box = $('results');
    if (!box.hidden) return;
    box.hidden = false;
    var chips = [];
    chips.push(chip('‖A − UΣVᵀ‖/‖A‖ = ' + run.residual.toExponential(1), run.residual < 1e-12 ? '' : 'warn'));
    chips.push(chip('‖UᵀU − I‖ = ' + run.orthU.toExponential(1), run.orthU < 1e-12 ? '' : 'warn'));
    chips.push(chip('‖VᵀV − I‖ = ' + run.orthV.toExponential(1), run.orthV < 1e-12 ? '' : 'warn'));
    chips.push(chip('rank ' + run.rank + ' of ' + Math.min(run.m, run.n), run.rank < Math.min(run.m, run.n) ? 'warn' : ''));
    chips.push(chip(run.sweeps + ' QR sweep' + (run.sweeps === 1 ? '' : 's'), ''));
    if (run.failed) chips.push(chip('did not converge', 'bad'));
    $('checks').innerHTML = chips.join('');

    var s1 = run.S[0] || 1, html = '';
    run.S.forEach(function (sv, i) {
      var z = sv <= run.rankTol;
      html += '<div class="sbar' + (z ? ' z' : '') + '"><span>σ' + Core.sub(i + 1) + '</span>' +
        '<div class="track"><div class="fill" data-w="' + (z ? 0 : 100 * sv / s1) + '"></div></div>' +
        '<span class="val">' + (z ? '0' : Core.fmt(sv)) + '</span></div>';
    });
    if (run.rank < run.S.length) html += '<p class="hint">σ = 0 means A flattens some direction completely: A is rank-deficient. The SVD still exists.</p>';
    $('sigmaBars').innerHTML = html;
    requestAnimationFrame(function () { requestAnimationFrame(function () {
      document.querySelectorAll('.sbar .fill').forEach(function (f) { f.style.width = f.dataset.w + '%'; });
    }); });

    var Sig = zeros(run.m, run.n); run.S.forEach(function (sv, i) { Sig[i][i] = sv; });
    $('factors').innerHTML =
      fac('A', state.A, 'your matrix') + '<div class="eq">=</div>' +
      fac('U', run.U, 'left singular vectors (columns)') +
      fac('Σ', Sig, 'stretch factors') +
      fac('Vᵀ', Core.transpose(run.V), 'right singular vectors (rows)');
  }
  function chip(t, cls) { return '<span class="chip ' + cls + '">' + t + '</span>'; }
  function fac(name, M, sub) {
    var mx = 0; M.forEach(function (r) { r.forEach(function (x) { mx = Math.max(mx, Math.abs(x)); }); });
    var h = '<div class="fac"><h4>' + name + ' <span>' + sub + '</span></h4><div class="mini" style="grid-template-columns:repeat(' + M[0].length + ',46px)">';
    M.forEach(function (r) {
      r.forEach(function (x) {
        var txt = Number.isInteger(x) ? String(x) : x.toFixed(2);
        if (txt === '-0.00') txt = '0.00';
        var style = '';
        if (x !== 0 && mx > 0) {
          var t = Math.max(0.05, Math.min(1, 1 + Math.log10(Math.abs(x) / mx) / 4));
          style = ' style="background:rgba(' + (x > 0 ? POS : NEG) + ',' + (0.08 + 0.5 * t).toFixed(2) + ')"';
        }
        h += '<div' + (x === 0 ? ' class="zero"' : '') + style + ' title="' + x + '">' + txt + '</div>';
      });
    });
    return h + '</div></div>';
  }

  /* ---------------- playback ---------------- */
  function delay() { return DELAYS[+$('speed').value - 1]; }
  function setSpeedVars() {
    document.documentElement.style.setProperty('--tdur', Math.min(420, Math.round(delay() * 0.8)) + 'ms');
  }
  function play() {
    if (state.idx >= state.run.steps.length - 1) { state.idx = 0; render(); }
    state.playing = true; $('play').textContent = '❚❚'; tick();
  }
  function tick() {
    clearTimeout(state.timer);
    if (!state.playing) return;
    state.timer = setTimeout(function () {
      if (state.idx < state.run.steps.length - 1) { state.idx++; render(); tick(); }
      else pause();
    }, delay());
  }
  function pause() { state.playing = false; clearTimeout(state.timer); $('play').textContent = '▶'; }
  function step() { pause(); if (state.idx < state.run.steps.length - 1) { state.idx++; render(); } }
  function finish() { pause(); state.idx = state.run.steps.length - 1; render(); }
  function restart() { pause(); state.idx = 0; render(); }

  /* ---------------- wiring ---------------- */
  document.querySelectorAll('.stepper').forEach(function (st) {
    st.addEventListener('click', function (ev) {
      var b = ev.target.closest('button'); if (!b) return;
      var d = +b.dataset.d, m = state.rows, n = state.cols;
      if (st.dataset.target === 'rows') m = Math.max(1, Math.min(MAXDIM, m + d));
      else n = Math.max(1, Math.min(MAXDIM, n + d));
      if (m !== state.rows || n !== state.cols) {
        if ($('preset').value === 'zero') setMatrix(zeros(m, n)); else { $('preset').value = 'random'; resize(m, n); }
      }
    });
  });
  $('preset').addEventListener('change', applyPreset);
  $('seed').addEventListener('change', function () {
    var v = parseInt($('seed').value, 10); if (!isFinite(v) || v < 0) v = 0;
    state.seed = v; $('preset').value = 'random'; setMatrix(randomMatrix(state.rows, state.cols));
  });
  $('dice').addEventListener('click', function () {
    state.seed = Math.floor(Math.random() * 1e6); $('seed').value = state.seed;
    $('preset').value = 'random'; setMatrix(randomMatrix(state.rows, state.cols));
  });
  $('go').addEventListener('click', function () { restart(); play(); });
  $('play').addEventListener('click', function () { state.playing ? pause() : play(); });
  $('step').addEventListener('click', step);
  $('finish').addEventListener('click', finish);
  $('restart').addEventListener('click', restart);
  $('speed').addEventListener('input', setSpeedVars);
  $('showNums').addEventListener('change', function () { $('grid').classList.toggle('nonums', !this.checked); });
  window.addEventListener('resize', sizeCells);
  document.addEventListener('keydown', function (ev) {
    var tag = (ev.target.tagName || '').toLowerCase();
    if (tag === 'input' || tag === 'select' || tag === 'textarea') return;
    if (ev.key === ' ') { ev.preventDefault(); state.playing ? pause() : play(); }
    else if (ev.key === 'ArrowRight') step();
    else if (ev.key === 'End') finish();
    else if (ev.key === 'r' || ev.key === 'R') restart();
  });

  setSpeedVars();
  setMatrix(randomMatrix(state.rows, state.cols));
})();
