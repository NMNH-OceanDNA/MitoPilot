// inst/app/www/crossview.js
// Multi-method results lined up on shared columns (tools/auto_assembly_cross_compare_design.md,
// "Viewer"). The payload is lined up in R; this file only draws it. seqviewer.js must load first.
(function () {
  'use strict';

  // ---- geometry: pure functions over shared columns, testable without a canvas ----
  // Per row: counts[c] = non-gap characters in columns 1..c, cols[k-1] = column of the k-th.
  function prep(row) {
    if (row.__g) return row.__g;
    var s = row.aligned || '', counts = new Int32Array(s.length + 1), cols = [];
    for (var i = 0; i < s.length; i++) {
      var gap = s.charAt(i) === '-';
      counts[i + 1] = counts[i] + (gap ? 0 : 1);
      if (!gap) cols.push(i + 1);
    }
    return (row.__g = { counts: counts, cols: cols });
  }
  function wrap(p, n) { return ((p - 1) % n + n) % n + 1; }
  function ownPos(row, col) {
    var s = row.aligned || '';
    if (col < 1 || col > s.length || s.charAt(col - 1) === '-') return null;
    var p = row.start + (row.dir < 0 ? -1 : 1) * (prep(row).counts[col] - 1);
    return row.circular || row.wrap ? wrap(p, row.length) : p;
  }
  // Walk index (1-based) of own position pos; may fall outside 1..n.
  function kOf(row, pos) {
    var d = row.dir < 0 ? row.start - pos : pos - row.start;
    return (row.circular ? wrap(d + 1, row.length) - 1 : d) + 1;
  }
  function colOf(row, pos) {
    var k = kOf(row, pos), cols = prep(row).cols;
    return k >= 1 && k <= cols.length ? cols[k - 1] : null;
  }
  // Column spans covered by own span [s, e] (e > length wraps to the start).
  function repeatCols(row, s, e) {
    var cols = prep(row).cols, n = cols.length, len = e - s;
    var k0 = kOf(row, row.dir < 0 ? (row.circular ? wrap(e, row.length) : e) : s), ks = [];
    if (row.circular && k0 + len > row.length) ks.push([k0, row.length], [1, k0 + len - row.length]);
    else ks.push([k0, k0 + len]);
    var out = [];
    ks.forEach(function (k) {
      var a = Math.max(1, k[0]), b = Math.min(n, k[1]);
      if (a <= b) out.push([cols[a - 1], cols[b - 1]]);
    });
    return out;
  }
  // Per row, prefix counts of each column state 0..4 (5 is the rest):
  // 0 agrees, 1 base change, 2 small gap, 3 missing here, 4 extra here, 5 absent.
  function stateTable(rows, cls) {
    var L = cls.length, has = {};
    rows.forEach(function (row) {
      var m = has[row.method] || (has[row.method] = new Uint8Array(L + 1)), s = row.aligned || '';
      for (var i = 0; i < L; i++) if (s.charAt(i) && s.charAt(i) !== '-') m[i + 1] = 1;
    });
    return rows.map(function (row) {
      var t = [0, 1, 2, 3, 4].map(function () { return new Int32Array(L + 1); });
      var s = row.aligned || '', m = has[row.method];
      for (var i = 0; i < L; i++) {
        var d = +cls.charAt(i), rHas = !!s.charAt(i) && s.charAt(i) !== '-', st;
        if (row.states) st = +row.states.charAt(i);
        else if (rHas) st = d === 3 ? 4 : d;
        else st = d === 0 || m[i + 1] ? 5 : d;
        for (var j = 0; j < 5; j++) t[j][i + 1] = t[j][i] + (st === j ? 1 : 0);
      }
      return t;
    });
  }
  var RANK = [4, 3, 2, 1, 0];
  function spanState(tab, r, c1, c2) {
    var t = tab[r];
    for (var i = 0; i < RANK.length; i++) if (t[RANK[i]][c2] - t[RANK[i]][c1 - 1] > 0) return RANK[i];
    return 5;
  }
  function rowState(rows, cls, r, c1, c2) { return spanState(stateTable(rows, cls), r, c1, c2); }

  window.mpcross = window.mpcross || {};
  window.mpcross.geom = { ownPos: ownPos, colOf: colOf, repeatCols: repeatCols, rowState: rowState,
                          stateTable: stateTable, spanState: spanState };
})();

(function () {
  'use strict';
  var G = window.mpcross.geom;
  var MAX_PPC = 14, LETTER = 8;
  var RULER_H = 22, LANE_H = 28, BAR_Y = 5, BAR_H = 16, GUTTER = 200, PAD = 4, COV_H = 16, GENE_H = 18;
  // Same base shades as seqviewer.js; difference colours as synteny.js.
  var BASE = { A: '#4faf45', C: '#e0a53f', G: '#e0555a', T: '#4a90d9', N: '#666666' };
  var KIND = ['', 'base change', 'small gap', 'stretch only in some results'];
  var viewers = {};
  function ui() { return window.mpseq.ui; }
  function cssVar(n, f) { return ui().cssVar(n, f); }
  function stateColors() {
    return [cssVar('--mp-border', '#cccccc'), '#E55330', '#e69f00',
            cssVar('--mp-danger', '#b02a37'), cssVar('--mp-primary', '#337ab7')];
  }

  function Viewer(id) {
    this.id = id;
    this.canvas = document.getElementById(id);
    this.wrap = this.canvas.parentElement;
    this.tip = document.getElementById(id.replace(/canvas$/, 'tip'));
    if (this.tip) this.tip.style.whiteSpace = 'pre';
    this.section = this.canvas.closest('details');
    this.L = 0; this.version = null; this.viewStart = 1; this.ppc = 1;
    this.rows = []; this.tab = []; this.ribbons = []; this.cls = ''; this.guideIdx = -1;
    this.showCov = true; this.depthMax = 1;
    this.bindControls();
    var self = this;
    if (window.ResizeObserver) new ResizeObserver(function () {
      if (self.pendingFit && self.wrap.clientWidth) {
        var f = self.pendingFit; delete self.pendingFit; self.fitCols(f[0], f[1]);
      } else self.draw();
    }).observe(this.wrap);
    if (this.section) this.section.addEventListener('toggle', function () { self.draw(); });
  }

  Viewer.prototype.load = function (p) {
    var same = this.version === p.version && this.L === p.ncol;
    this.version = p.version; this.L = p.ncol || 0; this.cls = p.cls || '';
    this.guideInput = p.guideInput; this.guide = p.guide;
    this.rows = p.rows || []; this.ribbons = p.ribbons || []; this.genes = p.genes || [];
    this.tab = G.stateTable(this.rows, this.cls);
    // Track scale: twice the median depth, so one spike does not flatten the rest.
    var all = [].concat.apply([], this.rows.map(function (r) { return r.depth || []; })).sort(function (x, y) { return x - y; });
    this.depthMax = Math.max(1, 2 * (all[Math.floor(all.length / 2)] || 0));
    this.guideIdx = this.rows.findIndex(function (r) { return r.key === p.guide; });
    this.repeats = this.rows.map(function (r) {
      return [].concat.apply([], (r.repeats || []).map(function (s) { return G.repeatCols(r, s[0], s[1]); }));
    });
    if (!same) this.whole(); else this.draw();
  };

  // ---- view state (linear over columns 1..L) ----
  Viewer.prototype.width = function () { return Math.max(200, this.wrap.clientWidth - GUTTER); };
  Viewer.prototype.minPpc = function () { return this.L ? this.width() / this.L : MAX_PPC; };
  Viewer.prototype.viewLen = function () { return this.width() / this.ppc; };
  Viewer.prototype.clamp = function () {
    this.ppc = Math.min(MAX_PPC, Math.max(this.minPpc(), this.ppc));
    this.viewStart = Math.max(1, Math.min(this.L - this.viewLen() + 1, this.viewStart));
  };
  Viewer.prototype.whole = function () { this.ppc = this.minPpc(); this.viewStart = 1; this.clamp(); this.draw(); };
  Viewer.prototype.pan = function (frac) { this.viewStart += frac * this.viewLen(); this.clamp(); this.draw(); };
  Viewer.prototype.zoom = function (factor, atCol) {
    var centre = atCol || (this.viewStart + this.viewLen() / 2);
    var np = Math.min(MAX_PPC, Math.max(this.minPpc(), this.ppc * factor));
    this.viewStart = centre - (centre - this.viewStart) * (this.ppc / np);
    this.ppc = np; this.clamp(); this.draw();
  };
  Viewer.prototype.fitCols = function (a, b) {
    // A dialog still opening has no width yet; fit once it is laid out.
    if (!this.wrap.clientWidth) { this.pendingFit = [a, b]; return; }
    var span = b - a + 1, margin = Math.max(3, span * 0.05);
    this.ppc = Math.min(MAX_PPC, this.width() / (span + 2 * margin));
    this.viewStart = (a + b + 1) / 2 - this.viewLen() / 2; this.clamp(); this.draw();
  };
  Viewer.prototype.x = function (col) { return GUTTER + (col - this.viewStart) * this.ppc; };
  Viewer.prototype.colF = function (px) { return this.viewStart + (px - GUTTER) / this.ppc; };
  Viewer.prototype.colAt = function (px) { return Math.floor(this.colF(px)); };
  Viewer.prototype.visible = function () {
    return [Math.max(1, Math.floor(this.viewStart)), Math.min(this.L, Math.ceil(this.viewStart + this.viewLen()))];
  };
  Viewer.prototype.letters = function () { return this.ppc >= LETTER; };
  Viewer.prototype.covOn = function () { return this.showCov && this.rows.some(function (r) { return r.depth; }); };
  Viewer.prototype.laneH = function () { return LANE_H + (this.covOn() ? COV_H + 4 : 0); };
  Viewer.prototype.laneY = function (r) { return RULER_H + PAD + (this.genes && this.genes.length ? GENE_H + 4 : 0) + r * this.laneH(); };
  Viewer.prototype.depthAt = function (row, col) {
    var p = row.depth ? G.ownPos(row, col) : null;
    return p === null ? null : row.depth[Math.floor((p - 1) / row.depthBin)];
  };
  Viewer.prototype.height = function () { return this.laneY(this.rows.length) + PAD; };

  // ---- drawing ----
  Viewer.prototype.draw = function () {
    if (!this.canvas.offsetParent) return;
    this.clamp();
    var dpr = window.devicePixelRatio || 1, W = this.wrap.clientWidth, H = this.height();
    this.canvas.width = W * dpr; this.canvas.height = H * dpr; this.canvas.style.height = H + 'px';
    var c = this.canvas.getContext('2d'); c.setTransform(dpr, 0, 0, dpr, 0, 0);
    c.clearRect(0, 0, W, H);
    if (!this.L || !this.rows.length) return;
    c.font = '12px ' + cssVar('--mp-font-mono', 'monospace');
    c.save(); c.beginPath(); c.rect(GUTTER, 0, W - GUTTER, H); c.clip();
    this.drawRuler(c);
    this.drawGenes(c);
    this.drawRibbons(c);
    for (var r = 0; r < this.rows.length; r++) {
      if (this.letters()) this.drawLetters(c, r); else this.drawBar(c, W, r);
      this.drawRepeats(c, r);
      if (this.covOn()) this.drawCov(c, W, r);
    }
    c.restore();
    this.drawLabels(c);
  };
  Viewer.prototype.drawRuler = function (c) {
    if (this.guideIdx < 0) return;
    var g = this.rows[this.guideIdx], step = ui().niceStep(90 / this.ppc), v = this.visible();
    c.fillStyle = cssVar('--mp-text-muted', '#6a6a6a'); c.strokeStyle = cssVar('--mp-border', '#ccc');
    c.textAlign = 'center'; c.textBaseline = 'top'; c.lineWidth = 1;
    for (var col = v[0]; col <= v[1]; col++) {
      var p = G.ownPos(g, col);
      if (p === null || p % step !== 0) continue;
      var x = this.x(col) + this.ppc / 2;
      c.beginPath(); c.moveTo(x, RULER_H - 6); c.lineTo(x, RULER_H); c.stroke();
      c.fillText(p.toLocaleString(), x, 2);
    }
  };
  // Genes of the guide row, in its own positions; a gene over the origin is drawn in two parts.
  Viewer.prototype.drawGenes = function (c) {
    if (this.guideIdx < 0 || !this.genes || !this.genes.length) return;
    var self = this, g = this.rows[this.guideIdx], y = RULER_H + PAD;
    c.textAlign = 'center'; c.textBaseline = 'middle'; c.font = '11px ' + cssVar('--mp-font-mono', 'monospace');
    this.genes.forEach(function (f) {
      var parts = f.pos1 <= f.pos2 ? [[f.pos1, f.pos2]] : [[f.pos1, g.length], [1, f.pos2]];
      parts.forEach(function (sp) {
        var a = G.colOf(g, sp[0]), b = G.colOf(g, sp[1]);
        if (a === null || b === null) return;
        var x0 = self.x(Math.min(a, b)), x1 = self.x(Math.max(a, b) + 1);
        c.fillStyle = ui().typeColor(f.type); c.globalAlpha = 0.45; c.fillRect(x0, y, Math.max(1, x1 - x0), GENE_H); c.globalAlpha = 1;
        var vx0 = Math.max(x0, GUTTER), vx1 = Math.min(x1, self.wrap.clientWidth);
        if (vx1 - vx0 > c.measureText(f.gene).width + 6) { c.fillStyle = cssVar('--mp-text', '#333'); c.fillText(f.gene, (vx0 + vx1) / 2, y + GENE_H / 2); }
      });
    });
  };
  Viewer.prototype.drawRibbons = function (c) {
    var self = this;
    c.fillStyle = 'rgba(51, 122, 183, 0.18)';
    this.ribbons.forEach(function (rb) {
      if (!self.rows[rb.a] || !self.rows[rb.b]) return;
      var down = rb.a < rb.b;
      var ya = self.laneY(rb.a) + (down ? BAR_Y + BAR_H : BAR_Y), yb = self.laneY(rb.b) + (down ? BAR_Y : BAR_Y + BAR_H);
      c.beginPath();
      c.moveTo(self.x(rb.c1a), ya); c.lineTo(self.x(rb.c2a + 1), ya);
      c.lineTo(self.x(rb.c2b + 1), yb); c.lineTo(self.x(rb.c1b), yb);
      c.closePath(); c.fill();
    });
  };
  // One state per pixel column, from prefix counts; one path per state.
  // Rows with their own states (reference view): a pixel shows the share of base changes
  // as orange over grey, an indel as a block when it fills most of the pixel, else a tick.
  Viewer.prototype.drawOwnBar = function (c, W, r) {
    var y = this.laneY(r) + BAR_Y, t = this.tab[r], col = stateColors();
    for (var px = GUTTER; px < W; px++) {
      var c0 = Math.max(1, Math.floor(this.colF(px))), c1 = Math.min(this.L, Math.ceil(this.colF(px + 1)) - 1);
      if (c0 > this.L) break;
      if (c1 < c0) c1 = c0;
      var n = [0, 1, 2, 3, 4].map(function (s) { return t[s][c1] - t[s][c0 - 1]; }), span = c1 - c0 + 1;
      var big = n[4] >= n[3] ? 4 : 3;
      if (n[big] * 2 > span) {
        c.fillStyle = col[big];
        if (big === 3) { c.fillRect(px, y, 1, 1.5); c.fillRect(px, y + BAR_H - 1.5, 1, 1.5); } else c.fillRect(px, y, 1, BAR_H);
        continue;
      }
      if (n[0] + n[1] > 0) {
        c.fillStyle = col[0]; c.fillRect(px, y, 1, BAR_H);
        if (n[1]) { c.globalAlpha = Math.min(1, 2 * n[1] / (n[0] + n[1])); c.fillStyle = col[1]; c.fillRect(px, y, 1, BAR_H); c.globalAlpha = 1; }
      }
      if (n[3] + n[4] > 0) { c.fillStyle = col[big]; c.fillRect(px, y + BAR_H - 4, 1, 4); }
    }
  };
  Viewer.prototype.drawBar = function (c, W, r) {
    if (this.rows[r].states) { this.drawOwnBar(c, W, r); return; }
    var y = this.laneY(r) + BAR_Y, paths = [[], [], [], [], []], col = stateColors();
    for (var px = GUTTER; px < W; px++) {
      var c0 = Math.max(1, Math.floor(this.colF(px))), c1 = Math.min(this.L, Math.ceil(this.colF(px + 1)) - 1);
      if (c0 > this.L) break;
      if (c1 < c0) c1 = c0;
      var s = G.spanState(this.tab, r, c0, c1);
      if (s < 5) paths[s].push(px);
    }
    paths.forEach(function (xs, s) {
      if (!xs.length) return;
      c.fillStyle = col[s]; c.beginPath();
      xs.forEach(function (px) {
        if (s === 3) { c.rect(px, y, 1, 1.5); c.rect(px, y + BAR_H - 1.5, 1, 1.5); } else c.rect(px, y, 1, BAR_H);
      });
      c.fill();
    });
  };
  Viewer.prototype.drawLetters = function (c, r) {
    var v = this.visible(), row = this.rows[r], s = row.aligned, y = this.laneY(r) + BAR_Y, w = this.ppc - 1;
    var col = stateColors();
    c.textAlign = 'center'; c.textBaseline = 'middle';
    for (var k = v[0]; k <= v[1]; k++) {
      var ch = s.charAt(k - 1), x = this.x(k), st = G.spanState(this.tab, r, k, k);
      if (st === 5) continue;
      if (ch === '-') {
        c.fillStyle = col[st];
        if (st === 3) { c.fillRect(x, y, w, 1.5); c.fillRect(x, y + BAR_H - 1.5, w, 1.5); }
        else c.fillRect(x, y + BAR_H - 3, w, 3);
        c.fillText('-', x + this.ppc / 2, y + BAR_H / 2);
        continue;
      }
      c.fillStyle = (BASE[ch] || BASE.N) + (st === 0 ? '55' : 'cc'); c.fillRect(x, y, w, BAR_H);
      if (st !== 0) { c.fillStyle = col[st]; c.fillRect(x, y + BAR_H - 3, w, 3); }
      c.fillStyle = '#000000'; c.fillText(ch, x + this.ppc / 2, y + BAR_H / 2);
    }
  };
  // Read depth under the row: one bar per pixel column, the max of the columns under it.
  Viewer.prototype.drawCov = function (c, W, r) {
    var row = this.rows[r], y = this.laneY(r) + LANE_H, bars = new Path2D(), bg = new Path2D();
    if (!row.depth) return;
    for (var px = GUTTER; px < W; px++) {
      var c0 = Math.max(1, Math.floor(this.colF(px))), c1 = Math.min(this.L, Math.ceil(this.colF(px + 1)) - 1), v = null;
      if (c0 > this.L) break;
      for (var k = c0; k <= Math.max(c0, c1); k += Math.max(1, Math.floor((c1 - c0) / 4))) {
        var d = this.depthAt(row, k);
        if (d !== null && d !== undefined && (v === null || d > v)) v = d;
      }
      if (v === null) continue;
      bg.rect(px, y, 1, COV_H);
      var bh = Math.min(COV_H, Math.round(v / this.depthMax * COV_H));
      if (bh > 0) bars.rect(px, y + COV_H - bh, 1, bh);
    }
    c.fillStyle = cssVar('--mp-surface-alt', '#f5f5f5'); c.fill(bg);
    c.fillStyle = cssVar('--mp-primary', '#337ab7'); c.globalAlpha = 0.6; c.fill(bars); c.globalAlpha = 1;
  };
  Viewer.prototype.drawRepeats = function (c, r) {
    var self = this, y = this.laneY(r) + BAR_Y + BAR_H + 2;
    c.fillStyle = cssVar('--mp-neutral', '#495057');
    this.repeats[r].forEach(function (sp) {
      c.fillRect(self.x(sp[0]), y, (sp[1] - sp[0] + 1) * self.ppc, 2);
    });
  };
  Viewer.prototype.drawLabels = function (c) {
    var self = this, muted = cssVar('--mp-text-muted', '#6a6a6a'), mono = cssVar('--mp-font-mono', 'monospace');
    c.textAlign = 'left'; c.textBaseline = 'middle';
    this.rows.forEach(function (row, r) {
      var mid = self.laneY(r) + BAR_Y + BAR_H / 2, guide = r === self.guideIdx;
      if (guide) { c.fillStyle = cssVar('--mp-primary', '#337ab7'); c.fillRect(0, mid - BAR_H / 2, 3, BAR_H); }
      c.font = (guide ? 'bold ' : '') + '12px ' + mono;
      c.fillStyle = row.placed === false ? muted : cssVar('--mp-text', '#333');
      c.fillText(row.label, 8, row.placed === false ? mid - 5 : mid, GUTTER - 14);
      if (row.placed === false) {
        c.font = '10px ' + mono; c.fillStyle = muted; c.fillText(row.note || 'not lined up', 8, mid + 8, GUTTER - 14);
      }
    });
  };

  // ---- interaction ----
  Viewer.prototype.hitTest = function (px, py) {
    var r = Math.floor((py - this.laneY(0)) / this.laneH());
    if (py < this.laneY(0)) r = -1;
    if (!this.L || r < 0 || r >= this.rows.length) return null;
    var row = this.rows[r];
    if (px < GUTTER) return { kind: 'label', row: r, key: row.key };
    var col = this.colAt(px);
    return col >= 1 && col <= this.L ? { kind: 'row', row: r, key: row.key, col: col } : null;
  };
  Viewer.prototype.tipText = function (h) {
    if (!h) return '';
    var row = this.rows[h.row];
    if (h.kind === 'label') {
      return row.label + ' | ' + Number(row.length).toLocaleString('en-US') + ' bp, ' +
        (row.circular ? 'circular' : 'linear') + (h.row === this.guideIdx ? ' | guide row: the other rows are lined up to it'
                                                  : ' | click to line the other rows up to this one') +
        (row.placed === false ? ' | not lined up' : '');
    }
    var col = h.col, kind = KIND[+this.cls.charAt(col - 1)] || '';
    var tab = this.tab, self = this;
    return (kind ? [kind] : []).concat(this.rows.map(function (rw, i) {
      var p = G.ownPos(rw, col), d = self.depthAt(rw, col);
      if (p !== null) return rw.label + ': ' + p.toLocaleString() + ' ' + rw.aligned.charAt(col - 1) +
        (d === null || d === undefined ? '' : ' | depth ' + d);
      return rw.label + ': ' + (G.spanState(tab, i, col, col) === 5 ? 'not here' : 'gap');
    })).join('\n');
  };
  Viewer.prototype.click = function (px, py) {
    var h = this.hitTest(px, py);
    if (h && h.kind === 'label' && this.guideInput && window.Shiny) {
      window.Shiny.setInputValue(this.guideInput, h.key, { priority: 'event' });
    }
  };
  Viewer.prototype.bindControls = function () {
    var self = this, sec = this.section || document, cv = this.canvas, dragging = null;
    cv.addEventListener('wheel', function (e) {
      e.preventDefault();
      var rect = cv.getBoundingClientRect(), px = e.clientX - rect.left;
      var pan = e.shiftKey ? e.deltaY : Math.abs(e.deltaX) > Math.abs(e.deltaY) ? e.deltaX : 0;
      if (pan) { self.viewStart += pan / self.ppc; self.clamp(); self.draw(); return; }
      self.zoom(Math.pow(1.15, -e.deltaY / 100), self.colF(px));
    }, { passive: false });
    cv.addEventListener('mousedown', function (e) { cv.style.cursor = ''; dragging = { x: e.clientX, start: self.viewStart, moved: false }; });
    window.addEventListener('mousemove', function (e) {
      if (!dragging) return;
      var dx = e.clientX - dragging.x; if (Math.abs(dx) > 2) dragging.moved = true;
      self.viewStart = dragging.start - dx / self.ppc; self.clamp(); self.draw();
    });
    window.addEventListener('mouseup', function (e) {
      if (!dragging) return;
      var rect = cv.getBoundingClientRect();
      if (!dragging.moved) self.click(e.clientX - rect.left, e.clientY - rect.top);
      dragging = null;
    });
    cv.addEventListener('mousemove', function (e) {
      var rect = cv.getBoundingClientRect(), px = e.clientX - rect.left, py = e.clientY - rect.top;
      var h = self.hitTest(px, py);
      if (!dragging) cv.style.cursor = h && h.kind === 'label' && self.guideInput ? 'pointer' : '';
      if (!self.tip) return;
      var t = self.tipText(h);
      if (!t) { self.tip.hidden = true; return; }
      self.tip.textContent = t; self.tip.hidden = false;
      var tw = self.tip.offsetWidth, th = self.tip.offsetHeight;
      self.tip.style.left = Math.max(0, Math.min(px + 12, cv.clientWidth - tw)) + 'px';
      self.tip.style.top = (py + 12 + th > cv.clientHeight ? py - th - 8 : py + 12) + 'px';
    });
    cv.addEventListener('mouseleave', function () { if (self.tip) self.tip.hidden = true; });
    sec.querySelectorAll('[data-mpcross]').forEach(function (btn) {
      btn.addEventListener('click', function () {
        var a = btn.getAttribute('data-mpcross');
        if (a === 'zoom_in') self.zoom(2); else if (a === 'zoom_out') self.zoom(0.5); else if (a === 'whole') self.whole();
        else if (a === 'cov') { self.showCov = !self.showCov; btn.classList.toggle('active', self.showCov); self.draw(); }
      });
    });
  };

  function get(id) {
    var el = document.getElementById(id);
    if (!el) return null;
    if (viewers[id] && viewers[id].canvas !== el) delete viewers[id];
    return viewers[id] || (viewers[id] = new Viewer(id));
  }
  // The canvas lives in a uiOutput and may reach the DOM after the message.
  function withViewer(id, fn, tries) {
    var v = get(id);
    if (v) { fn(v); return; }
    if ((tries || 0) >= 40) return;
    setTimeout(function () { withViewer(id, fn, (tries || 0) + 1); }, 250);
  }
  // The modal content re-renders after the payload has gone to the previous
  // canvas, so keep the last payload per id and reload it into the new one.
  var cache = {}, revivePending = null;
  function revive() {
    Object.keys(cache).forEach(function (id) {
      var el = document.getElementById(id);
      if (el && (!viewers[id] || viewers[id].canvas !== el)) get(id).load(cache[id]);
    });
  }
  if (window.MutationObserver) {
    new MutationObserver(function () {
      if (revivePending) return;
      revivePending = setTimeout(function () { revivePending = null; revive(); }, 50);
    }).observe(document.documentElement, { childList: true, subtree: true });
  }
  if (window.Shiny) {
    window.Shiny.addCustomMessageHandler('mpcross', function (p) { cache[p.id] = p; withViewer(p.id, function (v) { v.load(p); }); });
    window.Shiny.addCustomMessageHandler('mpcross_goto', function (p) { withViewer(p.id, function (v) { v.fitCols(p.col1, p.col2); }); });
  }
  window.mpcross.state = function (id) {
    var v = viewers[id]; if (!v) return null;
    var vis = v.visible();
    return { L: v.L, version: v.version, viewStart: v.viewStart, ppc: v.ppc, c1: vis[0], c2: vis[1],
             rows: v.rows.length, guide: v.guideIdx, letters: v.letters(), height: v.height(),
             gutter: GUTTER, barH: BAR_H, laneY: v.rows.map(function (r, i) { return v.laneY(i) + BAR_Y; }),
             live: v.canvas === document.getElementById(id) };
  };
  window.mpcross.zoom = function (id, f) { var v = get(id); if (v) v.zoom(f); };
  window.mpcross.whole = function (id) { var v = get(id); if (v) v.whole(); };
  window.mpcross.pan = function (id, frac) { var v = get(id); if (v) v.pan(frac); };
  window.mpcross.fitCols = function (id, c1, c2) { var v = get(id); if (v) v.fitCols(c1, c2); };
  window.mpcross.click = function (id, px, py) { var v = get(id); if (v) v.click(px, py); };
  window.mpcross.hitTest = function (id, px, py) { var v = get(id); return v ? v.hitTest(px, py) : null; };
  window.mpcross.tipAt = function (id, px, py) { var v = get(id); return v ? v.tipText(v.hitTest(px, py)) : ''; };
})();
