# tests/testthat/test-crossview-js.R
cx_page <- function() {
  b <- chromote_session_or_skip(envir = parent.frame())
  html <- readLines(testthat::test_path("crossview", "index.html"), warn = FALSE)
  for (f in c("seqviewer.js", "crossview.js")) {
    js_file <- system.file("app", "www", f, package = "MitoPilot")
    html <- sub(sprintf('src="[^"]*%s"', f), sprintf('src="%s"', chromote_file_url(js_file)), html)
  }
  page <- testthat::test_path("crossview", "index.generated.html")
  writeLines(html, page)
  withr::defer(unlink(page), envir = parent.frame())
  chromote_navigate(b, chromote_file_url(page))
  Sys.sleep(1)
  if (!identical(js(b, "typeof window.mpcross"), "object")) {
    stop("crossview.js did not load")
  }
  b
}
js <- chromote_js
L <- function(r) jsonlite::fromJSON(r, simplifyVector = FALSE)

test_that("own positions follow start, direction and wrap", {
  b <- cx_page()
  r <- js(b, "(function(){var g=window.mpcross.geom;
    var f={aligned:'--ACG-T', start:3, dir:1, length:4, circular:true};
    var rv={aligned:'--ACG-T', start:2, dir:-1, length:4, circular:true};
    var lin={aligned:'-ACG', start:5, dir:1, length:9, circular:false};
    var inv=[1,2,3,4].map(function(p){ return [g.ownPos(f, g.colOf(f,p)), g.ownPos(rv, g.colOf(rv,p))]; });
    return JSON.stringify({f:[3,4,5,7,1,6].map(function(c){ return g.ownPos(f,c); }),
      rv:[3,4,5,7].map(function(c){ return g.ownPos(rv,c); }), inv:inv,
      lin:[g.ownPos(lin,2), g.ownPos(lin,4), g.colOf(lin,7), g.colOf(lin,8), g.colOf(lin,4)],
      rep:g.repeatCols({aligned:'ACGT'.repeat(100), start:1, dir:1, length:400, circular:true}, 390, 410),
      repRev:g.repeatCols(rv, 1, 2)});})()")
  x <- L(r)
  expect_equal(x$f, list(3, 4, 1, 2, NULL, NULL))
  expect_equal(x$rv, list(2, 1, 4, 3))
  expect_equal(x$inv, lapply(1:4, function(p) list(p, p)))
  expect_equal(x$lin, list(5, 7, 4, NULL, NULL))
  expect_equal(x$rep, list(list(390, 400), list(1, 10)))
  expect_equal(x$repRev, list(list(3, 4)))
})

test_that("row state picks the strongest class in a span", {
  b <- cx_page()
  r <- js(b, "(function(){var g=window.mpcross.geom, cls='0012300';
    var a={aligned:'ACGT-A-', method:0}, h={aligned:'ACCTGAA', method:1}, p={aligned:'----G--', method:0};
    var rows=[a,h], s=function(rs,r,c1,c2){ return g.rowState(rs, cls, r, c1, c2); };
    return JSON.stringify({lack:[s(rows,0,1,2), s(rows,0,3,3), s(rows,0,4,4), s(rows,0,5,5), s(rows,0,1,7),
                                 s(rows,0,3,4), s(rows,0,7,7), s(rows,0,6,7)],
      have:[s(rows,1,5,5), s(rows,1,1,7), s(rows,1,6,7), s(rows,1,3,4)],
      piece:[s([a,h,p],0,5,5), s([a,h,p],2,5,5), s([a,h,p],2,1,2)]});})()")
  x <- L(r)
  expect_equal(x$lack, list(0, 1, 2, 3, 3, 2, 5, 0))
  expect_equal(x$have, list(4, 4, 0, 2))
  expect_equal(x$piece, list(5, 4, 5))
})

test_that("a row lacking a base change or small gap gets the same tick as the rows that have it", {
  b <- cx_page()
  r <- js(b, "(function(){var g=window.mpcross.geom, cls='0012300';
    var gap={aligned:'AC--GA-', method:0}, h={aligned:'ACCTGAA', method:1}, rows=[gap,h];
    return JSON.stringify([g.rowState(rows,cls,0,3,3), g.rowState(rows,cls,1,3,3),
                           g.rowState(rows,cls,0,4,4), g.rowState(rows,cls,1,4,4), g.rowState(rows,cls,0,5,5)]);})()")
  expect_equal(L(r), list(1, 1, 2, 2, 4))
})

# 400 columns: guide G has every column; B (linear, 300) misses the first and
# last 50, which are stretches only in G; column 151 is a base change.
cx_payload <- function() paste0(
  "{id:'cx-canvas', version:1, ncol:400, guide:'g', guideInput:'cx-guide',",
  " cls:'3'.repeat(50) + '0'.repeat(100) + '1' + '0'.repeat(199) + '3'.repeat(50),",
  " rows:[{key:'g', label:'GetOrganelle p1', method:0, length:400, circular:true, aligned:'ACGT'.repeat(100),",
  "        start:1, dir:1, placed:true, repeats:[[390,410]]},",
  "       {key:'b', label:'MitoFinder pc1', method:1, length:300, circular:false,",
  "        aligned:'-'.repeat(50) + 'ACGT'.repeat(75) + '-'.repeat(50), start:1, dir:1, placed:true, repeats:[]},",
  "       {key:'u', label:'MitoZ', method:2, length:20, circular:false,",
  "        aligned:'-'.repeat(380) + 'ACGT'.repeat(5), start:1, dir:1, placed:false, repeats:[]}],",
  " ribbons:[{a:0, c1a:60, c2a:80, b:1, c1b:200, c2b:220}]}")

test_that("a payload loads, fits the whole view and zooms to a column span", {
  b <- cx_page()
  r <- js(b, sprintf("(function(){ window.__handlers.mpcross(%s); var s0 = window.mpcross.state('cx-canvas');
    window.mpcross.fitCols('cx-canvas', 10, 20); var s1 = window.mpcross.state('cx-canvas');
    window.mpcross.fitCols('cx-canvas', 200, 200); var m = window.mpcross.state('cx-canvas');
    window.mpcross.whole('cx-canvas');
    window.__handlers.mpcross_goto({id:'cx-canvas', col1:200, col2:260}); var s2 = window.mpcross.state('cx-canvas');
    window.mpcross.whole('cx-canvas');
    document.querySelector('[data-mpcross=zoom_in]').click(); var s3 = window.mpcross.state('cx-canvas');
    document.querySelector('[data-mpcross=zoom_out]').click(); var s4 = window.mpcross.state('cx-canvas');
    window.mpcross.zoom('cx-canvas', 100); var s5 = window.mpcross.state('cx-canvas');
    window.mpcross.pan('cx-canvas', 0.5); var s6 = window.mpcross.state('cx-canvas');
    document.querySelector('[data-mpcross=whole]').click(); var s7 = window.mpcross.state('cx-canvas');
    return JSON.stringify({m:m, s0:s0, s1:s1, s2:s2, s3:s3, s4:s4, s5:s5, s6:s6, s7:s7});})()", cx_payload()))
  x <- L(r)
  expect_equal(x$s0$c1, 1); expect_equal(x$s0$c2, 400); expect_equal(x$s0$rows, 3); expect_false(x$s0$letters)
  expect_true(x$s1$c1 <= 10 && x$s1$c2 >= 20 && x$s1$c2 - x$s1$c1 + 1 < 400)
  expect_true(x$s2$c1 <= 200 && x$s2$c2 >= 260 && x$s2$c2 - x$s2$c1 + 1 < 400)
  expect_lt(abs((x$m$c1 + x$m$c2) / 2 - 200.5), 2)
  expect_equal(x$s3$ppc, x$s0$ppc * 2); expect_equal(x$s4$ppc, x$s0$ppc)
  expect_true(x$s5$letters); expect_gt(x$s6$viewStart, x$s5$viewStart)
  expect_equal(x$s7$c1, 1); expect_equal(x$s7$c2, 400)
})

test_that("clicking a row label reports the key; an empty rows payload draws without error", {
  b <- cx_page()
  r <- js(b, sprintf("(function(){ window.__handlers.mpcross(%s); var s = window.mpcross.state('cx-canvas');
    var mid = function(i){ return s.laneY[i] + s.barH / 2; };
    var hl = window.mpcross.hitTest('cx-canvas', 10, mid(1));
    window.mpcross.click('cx-canvas', 10, mid(1)); var n1 = window.__inputs.length;
    window.mpcross.click('cx-canvas', s.gutter + 100, mid(1)); var n2 = window.__inputs.length;
    window.mpcross.click('cx-canvas', 10, 2); var n3 = window.__inputs.length;
    return JSON.stringify({hl:hl, n1:n1, n2:n2, n3:n3, i:window.__inputs[0]});})()", cx_payload()))
  x <- L(r)
  expect_equal(x$hl$kind, "label"); expect_equal(x$hl$key, "b")
  expect_equal(x$n1, 1); expect_equal(x$n2, 1); expect_equal(x$n3, 1)
  expect_equal(x$i, list(name = "cx-guide", value = "b", opts = list(priority = "event")))
  r <- js(b, "(function(){ var err = null;
    try { window.__handlers.mpcross({id:'cx-canvas', version:2, ncol:0, cls:'', guide:null, guideInput:'cx-guide',
                                     rows:[], ribbons:[]});
          window.mpcross.zoom('cx-canvas', 2); window.mpcross.whole('cx-canvas'); window.mpcross.pan('cx-canvas', 1);
    } catch (e) { err = String(e); }
    var s = window.mpcross.state('cx-canvas');
    return JSON.stringify({err:err, rows:s.rows, hit:window.mpcross.hitTest('cx-canvas', 300, 30),
                           tip:window.mpcross.tipAt('cx-canvas', 300, 30)});})()")
  x <- L(r)
  expect_null(x$err); expect_equal(x$rows, 0); expect_null(x$hit); expect_equal(x$tip, "")
})

test_that("the tip names each row's own position and the difference kind", {
  b <- cx_page()
  r <- js(b, sprintf("(function(){ window.__handlers.mpcross(%s); window.mpcross.whole('cx-canvas');
    var s = window.mpcross.state('cx-canvas'), y = s.laneY[0] + s.barH / 2;
    var x = function(col){ return s.gutter + (col - s.viewStart + 0.5) * s.ppc; };
    return JSON.stringify([window.mpcross.tipAt('cx-canvas', x(151), y), window.mpcross.tipAt('cx-canvas', x(25), y),
                           window.mpcross.tipAt('cx-canvas', 10, y), window.mpcross.tipAt('cx-canvas', x(300), y)]);})()",
    cx_payload()))
  x <- unlist(L(r))
  expect_match(x[4], "MitoFinder pc1: 250 C"); expect_match(x[4], "MitoZ: not here")
  expect_false(grepl("gap", x[4]))
  expect_match(x[1], "base change"); expect_match(x[1], "GetOrganelle p1: 151 G")
  expect_match(x[1], "MitoFinder pc1: 101 A"); expect_match(x[1], "MitoZ: gap")
  expect_match(x[2], "only in some results"); expect_match(x[2], "MitoFinder pc1: gap")
  expect_match(x[3], "GetOrganelle p1"); expect_match(x[3], "guide"); expect_match(x[3], "400 bp, circular")
  expect_false(any(grepl("NaN|undefined", x)))
})

test_that("bars are coloured by row state", {
  b <- cx_page()
  r <- js(b, sprintf("(function(){ window.__handlers.mpcross(%s); window.mpcross.whole('cx-canvas');
    var s = window.mpcross.state('cx-canvas'), cv = document.getElementById('cx-canvas');
    var dpr = window.devicePixelRatio || 1, c = cv.getContext('2d');
    var px = function(col, lane){ var x = s.gutter + (col - s.viewStart + 0.5) * s.ppc, y = s.laneY[lane] + s.barH / 2;
      return Array.from(c.getImageData(Math.round(x * dpr), Math.round(y * dpr), 1, 1).data); };
    return JSON.stringify({extra:px(25, 0), open:px(25, 1), agree:px(300, 1), absent:px(300, 2), unplaced:px(390, 2)});})()",
    cx_payload()))
  x <- L(r)
  blue <- function(p) p[[3]] - p[[1]] > 60
  expect_true(blue(x$extra))
  expect_equal(x$open[[4]], 0); expect_equal(x$absent[[4]], 0)
  expect_gt(x$agree[[4]], 0); expect_false(blue(x$agree))
  expect_gt(x$unplaced[[4]], 0)
})

test_that("at letter zoom a gap in a small-gap column is highlighted like the bases", {
  b <- cx_page()
  p <- sub("'0'.repeat(100) + '1'", "'0'.repeat(100) + '2'", cx_payload(), fixed = TRUE)
  p <- sub("length:300", "length:299", p, fixed = TRUE)
  p <- sub("aligned:'-'.repeat(50) + 'ACGT'.repeat(75)",
           "aligned:'-'.repeat(50) + 'ACGT'.repeat(25) + '-CGT' + 'ACGT'.repeat(49)", p, fixed = TRUE)
  r <- js(b, sprintf("(function(){ window.__handlers.mpcross(%s); window.mpcross.fitCols('cx-canvas', 151, 151);
    var s = window.mpcross.state('cx-canvas'), cv = document.getElementById('cx-canvas');
    var dpr = window.devicePixelRatio || 1, c = cv.getContext('2d');
    var px = function(col, lane){ var x = s.gutter + (col - s.viewStart + 0.5) * s.ppc, y = s.laneY[lane] + s.barH - 1.5;
      return Array.from(c.getImageData(Math.round(x * dpr), Math.round(y * dpr), 1, 1).data); };
    return JSON.stringify({letters:s.letters, gap:px(151, 1), has:px(151, 0), plain:px(152, 1),
      st:[window.mpcross.geom.rowState(%s.rows, %s.cls, 1, 151, 151)]});})()", p, p, p))
  x <- L(r)
  orange <- function(q) q[[4]] == 255 && q[[1]] > 200 && q[[2]] > 130 && q[[2]] < 190 && q[[3]] < 60
  expect_true(x$letters); expect_equal(x$st, list(2))
  expect_true(orange(x$gap)); expect_true(orange(x$has)); expect_false(orange(x$plain))
})

test_that("a canvas replaced after the payload arrived is redrawn from the cached payload", {
  b <- cx_page()
  js(b, sprintf("(function(){ window.__handlers.mpcross(%s); var old = document.getElementById('cx-canvas');
    var nw = document.createElement('canvas'); nw.id = 'cx-canvas'; old.parentNode.replaceChild(nw, old); })()", cx_payload()))
  Sys.sleep(0.5)
  x <- L(js(b, "JSON.stringify(window.mpcross.state('cx-canvas'))"))
  expect_true(x$live); expect_equal(x$L, 400); expect_gt(x$height, 0)
  expect_equal(js(b, "parseInt(document.getElementById('cx-canvas').style.height, 10) > 0"), TRUE)
})
