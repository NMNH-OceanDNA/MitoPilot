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
    return (row.circular || row.wrap ? wrap(d + 1, row.length) - 1 : d) + 1;
  }
  function colOf(row, pos) {
    var k = kOf(row, pos), cols = prep(row).cols;
    return k >= 1 && k <= cols.length ? cols[k - 1] : null;
  }
  // Column spans covered by own span [s, e] (e > length wraps to the start).
  function repeatCols(row, s, e) {
    var cols = prep(row).cols, n = cols.length, len = e - s, circ = row.circular || row.wrap;
    var k0 = kOf(row, row.dir < 0 ? (circ ? wrap(e, row.length) : e) : s), ks = [];
    if (circ && k0 + len > row.length) ks.push([k0, row.length], [1, k0 + len - row.length]);
    else ks.push([k0, k0 + len]);
    var out = [];
    ks.forEach(function (k) {
      var a = Math.max(1, k[0]), b = Math.min(n, k[1]);
      if (a <= b) out.push([cols[a - 1], cols[b - 1]]);
    });
    return out;
  }
  // Per row, prefix counts of each column state 0..4 (5 is the rest):
  // 0 agrees, 1 base pair, 3 gap missing here, 4 gap extra here, 5 absent (2 unused).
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
        else if (rHas) st = d >= 2 ? 4 : d;
        else st = d === 0 || m[i + 1] ? 5 : (d === 1 ? 1 : 3);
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
  var RULER_H = 22, LANE_H = 26, REP_H = 16, REP_GAP = 4, BAR_Y = 5, BAR_H = 16, GUTTER = 200, PAD = 4, COV_H = 24, GENE_H = 22, TICK = 5;
  // Same base shades as seqviewer.js; difference colours as synteny.js.
  var BASE = { A: '#4faf45', C: '#e0a53f', G: '#e0555a', T: '#4a90d9', N: '#666666' };
  var KIND = ['', 'base pair', 'small gap', 'large gap'];
  var viewers = {};
  function ui() { return window.mpseq.ui; }
  function cssVar(n, f) { return ui().cssVar(n, f); }
  function famLetter(f) { return String.fromCharCode(65 + (f - 1) % 26); }
  // overlapping items go to the next free lane; returns the lane count
  function pack(items, lo, hi) {
    var ends = [];
    items.slice().sort(function (x, y) { return lo(x) - lo(y); }).forEach(function (f) {
      var l = 0; while (ends[l] !== undefined && ends[l] >= lo(f)) l++;
      f.lane = l; ends[l] = hi(f);
    });
    return ends.length;
  }
  function stateColors() {
    var gap = cssVar('--mp-diff-gap', '#0072B2');
    return [cssVar('--mp-border', '#cccccc'), cssVar('--mp-diff-base', '#D55E00'), gap, gap, gap];
  }

  function Viewer(id) {
    this.id = id;
    this.canvas = document.getElementById(id);
    this.wrap = this.canvas.parentElement;
    this.tip = document.getElementById(id.replace(/canvas$/, 'tip'));
    if (this.tip) this.tip.style.whiteSpace = 'pre';
    this.section = this.canvas.closest('details');
    this.L = 0; this.version = null; this.viewStart = 1; this.ppc = 1;
    this.rows = []; this.tab = []; this.ribbons = []; this.repeats = []; this.cls = ''; this.guideIdx = -1;
    this.showCov = true; this.showRep = true; this.showGenes = true; this.repLanes = 0; this.rowGenes = 0;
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
    this.geneLanes = pack(this.genes, function (f) { return f.pos1; }, function (f) { return f.pos1 <= f.pos2 ? f.pos2 : Infinity; });
    var a = function (f) { return f.a; }, b = function (f) { return f.b; };
    this.rowGenes = Math.max.apply(null, [0].concat(this.rows.map(function (r) { return r.genes ? pack(r.genes, a, b) : 0; })));
    this.tab = G.stateTable(this.rows, this.cls);
    // Each track is scaled to its own deepest point, named beside it.
    this.rows.forEach(function (r) { r.depthMax = Math.max.apply(null, [1].concat(r.depth || [])); });
    this.guideIdx = this.rows.findIndex(function (r) { return r.key === p.guide; });
    this.repeats = this.rows.map(function (r) {
      return [].concat.apply([], (r.repeats || []).map(function (s, i) {
        return G.repeatCols(r, s[0], s[1]).map(function (sp) { return [sp[0], sp[1], i]; });
      }));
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
  Viewer.prototype.repOn = function () { return this.showRep && this.repeats.some(function (s) { return s.length; }); };
  // Per-row gene lanes sit right under the bar, above the repeat brackets.
  Viewer.prototype.genesOn = function () { return this.showGenes && this.rowGenes > 0; };
  Viewer.prototype.geneH = function () { return this.genesOn() ? this.rowGenes * GENE_H : 0; };
  Viewer.prototype.laneH = function () { return LANE_H + (this.covOn() ? COV_H : 0) + this.repLanes * REP_H + this.geneH(); };
  // The reference row (first, has a url) has no depth track, so it takes no room for one.
  Viewer.prototype.refGap = function () { return this.covOn() && this.rows[0] && this.rows[0].url ? COV_H : 0; };
  Viewer.prototype.barY = function (r) { return this.laneY(r) + BAR_Y + (this.covOn() && !(r === 0 && this.refGap()) ? COV_H : 0); };
  Viewer.prototype.laneY = function (r) {
    return RULER_H + PAD + (this.geneLanes ? this.geneLanes * GENE_H + 4 : 0) + r * this.laneH() - (r > 0 ? this.refGap() : 0);
  };
  Viewer.prototype.depthAt = function (row, col) {
    var p = row.depth ? G.ownPos(row, col) : null;
    return p === null ? null : row.depth[Math.floor((p - 1) / row.depthBin)];
  };
  Viewer.prototype.height = function () { return this.laneY(this.rows.length) + PAD; };

  // ---- drawing ----
  Viewer.prototype.draw = function () {
    if (!this.canvas.offsetParent) return;
    this.clamp();
    this.layoutReps();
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
      if (this.repOn()) this.drawRepeats(c, r);
      if (this.genesOn() && this.rows[r].genes) this.drawRowGenes(c, W, r);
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
    var self = this, g = this.rows[this.guideIdx], W = this.wrap.clientWidth, h = GENE_H - 6;
    c.textAlign = 'center'; c.textBaseline = 'middle'; c.font = '11px ' + cssVar('--mp-font-mono', 'monospace');
    this.genes.forEach(function (f) {
      var col = ui().typeColor(f.type), y = RULER_H + PAD + f.lane * GENE_H, fwd = f.dir !== '-';
      var parts = f.pos1 <= f.pos2 ? [[f.pos1, f.pos2]] : [[f.pos1, g.length], [1, f.pos2]];
      parts.forEach(function (sp) {
        var a = G.colOf(g, sp[0]), b = G.colOf(g, sp[1]);
        if (a === null || b === null) return;
        var x0 = Math.max(GUTTER, self.x(Math.min(a, b))), x1 = Math.min(W, self.x(Math.max(a, b) + 1));
        if (x1 - x0 < 1) return;
        var pts = ui().arrowPath(c, x0, x1, y, h, fwd);
        c.fillStyle = col + '55'; c.fill();
        c.lineWidth = 1; c.strokeStyle = col; ui().strokeArrow(c, pts, fwd, null, null);
        if (x1 - x0 > c.measureText(f.gene).width + 8) { c.fillStyle = cssVar('--mp-text', '#333'); c.fillText(f.gene, (x0 + x1) / 2, y + h / 2); }
      });
    });
  };
  // One row's own genes, pointed by strand as the reference lane: one path per type
  // colour, red outline for an internal stop.
  Viewer.prototype.drawRowGenes = function (c, W, r) {
    var P = function () { var p = new Path2D(); p.beginPath = function () {}; return p; };
    var self = this, y0 = this.barY(r) + BAR_H + 3, h = GENE_H - 6, fills = {}, bad = P(), labels = [];
    this.rows[r].genes.forEach(function (f) {
      var x0 = Math.max(GUTTER, self.x(f.a)), x1 = Math.min(W, self.x(f.b + 1)), y = y0 + f.lane * GENE_H;
      if (x1 - x0 < 1) return;
      var col = ui().typeColor(f.type);
      ui().arrowPath(fills[col] = fills[col] || P(), x0, x1, y, h, f.dir !== '-');
      if (f.bad) ui().arrowPath(bad, x0, x1, y, h, f.dir !== '-');
      labels.push([f.name, x0, x1, y]);
    });
    c.save(); c.lineWidth = 1;
    Object.keys(fills).forEach(function (col) {
      c.fillStyle = col + '55'; c.fill(fills[col]); c.strokeStyle = col; c.stroke(fills[col]);
    });
    c.lineWidth = 2; c.strokeStyle = cssVar('--mp-danger', '#d9534f'); c.stroke(bad);
    c.textAlign = 'center'; c.textBaseline = 'middle'; c.font = '11px ' + cssVar('--mp-font-mono', 'monospace');
    c.fillStyle = cssVar('--mp-text', '#333');
    labels.forEach(function (l) { if (l[2] - l[1] > c.measureText(l[0]).width + 8) c.fillText(l[0], (l[1] + l[2]) / 2, l[3] + h / 2); });
    c.restore();
  };
  Viewer.prototype.drawRibbons = function (c) {
    var self = this;
    c.fillStyle = cssVar('--mp-diff-band', '#CC79A7'); c.globalAlpha = 0.25;
    this.ribbons.forEach(function (rb) {
      if (!self.rows[rb.a] || !self.rows[rb.b]) return;
      var down = rb.a < rb.b;
      var ya = self.barY(rb.a) + (down ? BAR_H : 0), yb = self.barY(rb.b) + (down ? 0 : BAR_H);
      c.beginPath();
      c.moveTo(self.x(rb.c1a), ya); c.lineTo(self.x(rb.c2a + 1), ya);
      c.lineTo(self.x(rb.c2b + 1), yb); c.lineTo(self.x(rb.c1b), yb);
      c.closePath(); c.fill();
    });
    c.globalAlpha = 1;
  };
  // One state per pixel column, from prefix counts; one path per state.
  // Rows with their own states (reference view): a gap is a block when it fills most of
  // the pixel, else a foot under the bar.
  Viewer.prototype.drawOwnBar = function (c, W, r) {
    var y = this.barY(r), t = this.tab[r], col = stateColors(), P = function () { return new Path2D(); };
    // One path per colour, filled once: separately filled 1px rects leave seams at a
    // fractional devicePixelRatio.
    var grey = P(), gap = P(), base = P();
    for (var px = GUTTER; px < W; px++) {
      var c0 = Math.max(1, Math.floor(this.colF(px))), c1 = Math.min(this.L, Math.ceil(this.colF(px + 1)) - 1);
      if (c0 > this.L) break;
      if (c1 < c0) c1 = c0;
      var n = [0, 1, 2, 3, 4].map(function (s) { return t[s][c1] - t[s][c0 - 1]; }), span = c1 - c0 + 1;
      var big = n[4] >= n[3] ? 4 : 3, h = BAR_H;
      if (n[big] * 2 > span) {
        if (big === 3) { gap.rect(px, y, 1, 1.5); gap.rect(px, y + BAR_H - 1.5, 1, 1.5); } else gap.rect(px, y, 1, BAR_H);
        continue;
      }
      // a short gap inside the pixel: solid foot when extra, notched foot when missing
      if (n[3] + n[4] > 0) {
        h = BAR_H - TICK;
        if (big === 4) gap.rect(px, y + h, 1, TICK); else gap.rect(px, y + BAR_H - 1.5, 1, 1.5);
      }
      if (n[0] + n[1] > 0) {
        if (n[1]) base.rect(px, y, 1, h); else grey.rect(px, y, 1, h);
      }
    }
    c.fillStyle = col[0]; c.fill(grey);
    c.fillStyle = col[1]; c.fill(base);
    c.fillStyle = col[4]; c.fill(gap);
  };
  Viewer.prototype.drawBar = function (c, W, r) {
    if (this.rows[r].states) { this.drawOwnBar(c, W, r); return; }
    var y = this.barY(r), paths = [[], [], [], [], []], col = stateColors();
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
    var v = this.visible(), row = this.rows[r], s = row.aligned, y = this.barY(r), w = this.ppc - 1;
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
  Viewer.prototype.drawCov = function (c, W, r) {
    var row = this.rows[r], y = this.barY(r) - COV_H, bars = new Path2D(), bg = new Path2D();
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
      var bh = Math.min(COV_H, Math.round(v / row.depthMax * COV_H));
      if (bh > 0) bars.rect(px, y + COV_H - bh, 1, bh);
    }
    c.fillStyle = cssVar('--mp-surface-alt', '#f5f5f5'); c.fill(bg);
    c.fillStyle = cssVar('--mp-depth', '#8a9bb0'); c.fill(bars);
  };
  // Brackets that would touch go to a second lane; sets each span's lane and the lane count.
  Viewer.prototype.layoutReps = function () {
    var self = this;
    this.repLanes = 0;
    if (!this.repOn()) return;
    this.repeats.forEach(function (spans) {
      var end = [-Infinity, -Infinity];
      spans.slice().sort(function (p, q) { return p[0] - q[0]; }).forEach(function (sp) {
        var x0 = self.x(sp[0]), l = x0 >= end[0] + REP_GAP ? 0 : x0 >= end[1] + REP_GAP ? 1 : (end[0] <= end[1] ? 0 : 1);
        sp[3] = l; end[l] = self.x(sp[1] + 1);
        self.repLanes = Math.max(self.repLanes, l + 1);
      });
    });
  };
  Viewer.prototype.drawRepeats = function (c, r) {
    // Bracket under the bar with the family letter; the hovered family is highlighted.
    var self = this, row = this.rows[r], hot = this.hotRep, W = this.wrap.clientWidth;
    c.textAlign = 'center'; c.textBaseline = 'middle'; c.font = 'bold 9px ' + cssVar('--mp-font-mono', 'monospace');
    this.repeats[r].forEach(function (sp) {
      var y = self.barY(r) + BAR_H + 3 + self.geneH() + sp[3] * REP_H;
      var x0 = self.x(sp[0]), w = (sp[1] - sp[0] + 1) * self.ppc, fam = row.repeats[sp[2]][2] || 1;
      c.fillStyle = hot && hot[0] === r && hot[1] === fam ? cssVar('--mp-primary', '#337ab7') : cssVar('--mp-neutral', '#495057');
      c.fillRect(x0, y, w, 3); c.fillRect(x0, y, 1, 5); c.fillRect(x0 + w - 1, y, 1, 5);
      var b = row.repeats[sp[2]], txt = famLetter(fam);
      if (b[3]) {
        // one tick per unit of a tandem repeat
        for (var q = b[0] + b[3]; q <= b[1]; q += b[3]) {
          var tc = G.colOf(row, (q - 1) % row.length + 1);
          if (tc !== null && tc > sp[0] && tc <= sp[1]) c.fillRect(self.x(tc) - 1, y - 2, 2, 7);
        }
      }
      // label under the visible part of the bracket, only where it fits
      var v0 = Math.max(x0, GUTTER), room = Math.min(x0 + w, W) - v0;
      var full = b[3] ? txt + ': ' + b[3] + ' bp x ' + ((b[1] - b[0] + 1) / b[3]).toFixed(1) : txt;
      if (c.measureText(full).width + 6 <= room) txt = full; else if (c.measureText(txt).width + 4 > room) return;
      c.fillText(txt, v0 + room / 2, y + 10);
    });
  };
  Viewer.prototype.drawLabels = function (c) {
    var self = this, muted = cssVar('--mp-text-muted', '#6a6a6a'), mono = cssVar('--mp-font-mono', 'monospace');
    c.textAlign = 'left'; c.textBaseline = 'middle';
    this.rows.forEach(function (row, r) {
      var mid = self.barY(r) + BAR_H / 2, guide = r === self.guideIdx && !!row.url, top = mid - BAR_H / 2;
      // the reference label stands for its gene track and its bar together
      if (row.url && self.geneLanes) { top = RULER_H + PAD; mid = (top + self.barY(r) + BAR_H) / 2; }
      if (guide) { c.fillStyle = cssVar('--mp-primary', '#337ab7'); c.fillRect(0, top, 3, 2 * (mid - top)); }
      c.font = (guide ? 'bold ' : '') + '12px ' + mono;
      c.fillStyle = row.placed === false ? muted : row.url ? cssVar('--mp-primary', '#337ab7') : cssVar('--mp-text', '#333');
      var sub = row.placed === false ? row.note || 'not lined up' : row.sub;
      c.fillText(row.label, 8, sub ? mid - 5 : mid, GUTTER - 14);
      if (sub) { c.font = '10px ' + mono; c.fillStyle = muted; c.fillText(sub, 8, mid + 8, GUTTER - 14); }
      // top of this track's depth scale
      if (self.covOn() && row.depth) {
        c.font = '9px ' + mono; c.fillStyle = muted; c.textAlign = 'right'; c.textBaseline = 'top';
        c.fillText(row.depthMax.toLocaleString() + 'x', GUTTER - 4, self.barY(r) - COV_H);
        c.textAlign = 'left'; c.textBaseline = 'middle';
      }
    });
  };

  // ---- interaction ----
  Viewer.prototype.hitTest = function (px, py) {
    var r = -1;
    if (px < GUTTER && this.geneLanes && this.rows[0] && this.rows[0].url && py >= RULER_H + PAD && py < this.laneY(0)) {
      return { kind: 'label', row: 0, key: this.rows[0].key };
    }
    while (r + 1 < this.rows.length && py >= this.laneY(r + 1)) r++;
    if (py >= this.laneY(this.rows.length)) r = this.rows.length;
    if (!this.L || r < 0 || r >= this.rows.length) return null;
    var row = this.rows[r];
    if (px < GUTTER) return { kind: 'label', row: r, key: row.key };
    var col = this.colAt(px), by = this.barY(r) + BAR_H;
    if (this.genesOn() && row.genes && py >= by + 3 && py < by + 3 + this.geneH()) {
      var gl = Math.floor((py - by - 3) / GENE_H);
      var gi = row.genes.findIndex(function (f) { return f.lane === gl && col >= f.a && col <= f.b; });
      if (gi >= 0) return { kind: 'gene', row: r, key: row.key, col: col, gene: gi };
    }
    by += this.geneH();
    if (this.repOn() && py >= by && py <= by + this.repLanes * REP_H + 3) {
      var ln = Math.max(0, Math.floor((py - by - 1) / REP_H));
      var sp = this.repeats[r].filter(function (s) { return col >= s[0] && col <= s[1] && s[3] === ln; })[0];
      if (sp) return { kind: 'repeat', row: r, key: row.key, col: col, rep: sp[2] };
    }
    return col >= 1 && col <= this.L ? { kind: 'row', row: r, key: row.key, col: col } : null;
  };
  Viewer.prototype.tipText = function (h) {
    if (!h) return '';
    var row = this.rows[h.row];
    if (h.kind === 'label') {
      if (row.url) return row.label + ' | ' + Number(row.length).toLocaleString('en-US') + ' bp | click to open the GenBank record';
      return row.label + ' | ' + Number(row.length).toLocaleString('en-US') + ' bp, ' +
        (row.circular ? 'circular' : 'linear') + (this.guideInput ? (h.row === this.guideIdx ? ' | guide row: the other rows are lined up to it'
                                                  : ' | click to line the other rows up to this one') : '') +
        (row.placed === false ? ' | ' + (row.note || 'not lined up') : '');
    }
    if (h.kind === 'gene') { var f = row.genes[h.gene]; return f.name + ', ' + Number(f.len).toLocaleString('en-US') + ' bp'; }
    if (h.kind === 'repeat') {
      var b = row.repeats[h.rep], span = function (x) {
        var w = function (p) { return ((p - 1) % row.length + 1).toLocaleString('en-US'); };
        return w(x[0]) + '-' + w(x[1]);
      };
      var others = row.repeats.filter(function (x, i) { return i !== h.rep && x[2] === b[2]; }).map(span);
      return row.label + ' | repeat ' + famLetter(b[2] || 1) + ' | ' + (b[1] - b[0] + 1).toLocaleString('en-US') + ' bp at ' + span(b) +
        (b[3] ? '\nTandem repeat: ' + b[3] + ' bp unit, ' + ((b[1] - b[0] + 1) / b[3]).toFixed(1) + ' copies in a row' : '') +
        (others.length ? '\nOther ' + (others.length > 1 ? 'copies' : 'copy') + ' at ' + others.join(', ') : b[3] ? '' : '\nNo matching block found');
    }
    var col = h.col, kind = KIND[+this.cls.charAt(col - 1)] || '';
    var tab = this.tab, self = this;
    return (kind ? [kind] : []).concat(this.rows.map(function (rw, i) {
      var p = G.ownPos(rw, col), d = self.depthAt(rw, col);
      if (p !== null) return rw.label + ': ' + p.toLocaleString() + ' ' + rw.aligned.charAt(col - 1) +
        (d === null || d === undefined ? '' : ' | depth ' + d);
      return rw.label + ': ' + (G.spanState(tab, i, col, col) === 5 ? 'NA' : 'gap');
    })).join('\n');
  };
  Viewer.prototype.click = function (px, py) {
    var h = this.hitTest(px, py);
    if (h && h.kind === 'label' && this.rows[h.row].url) { window.open(this.rows[h.row].url, '_blank', 'noopener'); return; }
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
      var hot = h && h.kind === 'repeat' ? [h.row, self.rows[h.row].repeats[h.rep][2] || 1] : null;
      if (String(hot) !== String(self.hotRep)) { self.hotRep = hot; self.draw(); }
      if (!dragging) cv.style.cursor = h && h.kind === 'label' && (self.guideInput || self.rows[h.row].url) ? 'pointer' : '';
      if (!self.tip) return;
      var t = self.showTip === false ? '' : self.tipText(h);
      if (!t) { self.tip.hidden = true; return; }
      self.tip.textContent = t; self.tip.hidden = false;
      var tw = self.tip.offsetWidth, th = self.tip.offsetHeight;
      self.tip.style.left = Math.max(0, Math.min(px + 12, cv.clientWidth - tw)) + 'px';
      self.tip.style.top = (py + 12 + th > cv.clientHeight ? py - th - 8 : py + 12) + 'px';
    });
    cv.addEventListener('mouseleave', function () {
      if (self.tip) self.tip.hidden = true;
      if (self.hotRep) { self.hotRep = null; self.draw(); }
    });
    sec.querySelectorAll('[data-mpcross]').forEach(function (btn) {
      btn.addEventListener('click', function () {
        var a = btn.getAttribute('data-mpcross');
        if (a === 'zoom_in') self.zoom(2); else if (a === 'zoom_out') self.zoom(0.5); else if (a === 'whole') self.whole();
        else if (a === 'cov') { self.showCov = !self.showCov; btn.classList.toggle('active', self.showCov); self.draw(); }
        else if (a === 'tip') { self.showTip = self.showTip === false; btn.classList.toggle('active', self.showTip); if (self.tip) self.tip.hidden = true; }
        else if (a === 'rep') { self.showRep = !self.showRep; btn.classList.toggle('active', self.showRep); self.draw(); }
        else if (a === 'genes') { self.showGenes = !self.showGenes; btn.classList.toggle('active', self.showGenes); self.draw(); }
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
             rows: v.rows.length, guide: v.guideIdx, letters: v.letters(), height: v.height(), rowGenes: v.genesOn() ? v.rowGenes : 0,
             gutter: GUTTER, barH: BAR_H, laneY: v.rows.map(function (r, i) { return v.barY(i); }),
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
