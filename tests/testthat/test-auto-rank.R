u <- function(set, order, topology = "circular", length = 16500, path = 1L,
              scaffold = "s1", ref_length = 16500, ref_complete = 1, ...) {
  d <- data.frame(
    set = set, order = order, path = path, scaffold = scaffold,
    topology = topology, length = length, ref_length = ref_length,
    ref_complete = ref_complete, length_diff = length - ref_length,
    repeat_bp = 0, repeat_max = 0, repeat_blocks = 0, repeat_spike = 0,
    depth_cv = 0.1, depth_low = 0, depth_high = 0, error_mean = 0.001,
    error_high = 0, stringsAsFactors = FALSE
  )
  for (n in names(list(...))) d[[n]] <- list(...)[[n]]
  d
}
nrow_chk <- function(set, order, ...) u(set, order, ref_length = NA, ref_complete = NA, length_diff = NA, repeat_max = NA, repeat_spike = NA, depth_cv = NA, error_mean = NA, ...)

test_that("circular beats linear by default", {
  r <- auto_rank(rbind(u("a", 1, "linear"), u("b", 2, "circular")))
  expect_equal(r$set[1], "b")
  expect_no_match(r$notes[r$set == "a"], "not circular")
})

test_that("linear expected: circular earns nothing and is flagged", {
  r <- auto_rank(rbind(u("a", 1, "circular"), u("b", 2, "linear")), shape = "linear")
  expect_equal(r$set[1], "a")
  expect_match(r$notes[r$set == "a"], "circular, expected linear")
})

test_that("length band beats exact difference", {
  r <- auto_rank(rbind(
    u("a", 1, length = 16583, repeat_max = 500, repeat_spike = 1),
    u("b", 2, length = 16665)
  ))
  expect_equal(r$set[1], "b")
})

test_that("shape is compared before length", {
  r <- auto_rank(rbind(u("a", 1, length = 20625), u("b", 2, "linear")))
  expect_equal(r$set[1], "a")
  expect_match(r$notes[1], "25% longer than closest GenBank reference")
  expect_equal(r$len_band[1], "bad")
})

test_that("caution band beats bad, ok beats caution", {
  r <- auto_rank(rbind(u("a", 1, length = 20625), u("b", 2, length = 18150)))
  expect_equal(r$set[1], "b")
  expect_equal(r$len_band[1], "caution")
  expect_match(r$notes[1], "10% longer than closest GenBank reference")
  r <- auto_rank(rbind(u("a", 1, length = 18150), u("b", 2, length = 16830)))
  expect_equal(r$set[1], "b")
  expect_equal(r$len_band[1], "ok")
  r <- auto_rank(u("a", 1, length = 14850))
  expect_match(r$notes, "10% shorter than closest GenBank reference")
})

test_that("repeat with spike is worse than plain repeat is worse than none", {
  r <- auto_rank(rbind(
    u("a", 1, repeat_max = 500, repeat_spike = 1),
    u("b", 2, repeat_max = 1500),
    u("c", 3)
  ))
  expect_equal(r$set, c("c", "b", "a"))
  expect_match(r$notes[r$set == "b"], "1.5 kb repeat block")
  expect_match(r$notes[r$set == "a"], "500 bp repeat block; repeat block with depth spike")
  expect_false(grepl("repeat", r$notes[r$set == "c"]))
  r <- auto_rank(rbind(u("a", 1, repeat_max = 99), u("b", 2)))
  expect_equal(r$set[1], "a")
})

test_that("coverage then error break remaining ties", {
  r <- auto_rank(rbind(
    u("a", 1, error_mean = 0.05),
    u("b", 2, depth_cv = 0.9),
    u("c", 3)
  ))
  expect_equal(r$set, c("c", "a", "b"))
  expect_match(r$notes[r$set == "b"], "uneven coverage")
  expect_match(r$notes[r$set == "a"], "high error rate")
})

test_that("partial relative: longer is ok and unnoted, and says so", {
  r <- auto_rank(rbind(u("a", 1, ref_complete = 0), u("b", 2, ref_complete = 0, length = 30000)))
  expect_equal(r$len_band, c("ok", "ok"))
  expect_true(all(grepl("closest GenBank reference may be partial", r$notes)))
  expect_false(any(grepl("longer|shorter", r$notes)))
  expect_equal(r$set[1], "a")
})

test_that("partial relative is a lower bound: much shorter still counts", {
  for (o in list(c(2, 1), c(1, 2))) {
    r <- auto_rank(rbind(
      u("a", o[1], length = 12851, ref_length = 19013, ref_complete = 0),
      u("b", o[2], length = 19332, ref_length = 19013, ref_complete = 0, repeat_max = 1183)
    ))
    expect_equal(r$set[1], "b")
    expect_equal(r$len_band[r$set == "a"], "bad")
    expect_match(r$notes[r$set == "a"], "32% shorter than closest GenBank reference")
    expect_true(all(grepl("closest GenBank reference may be partial", r$notes)))
    expect_false(grepl("longer|shorter", r$notes[r$set == "b"]))
  }
  r <- auto_rank(u("a", 1, length = 21450, ref_complete = 0))
  expect_equal(r$len_band, "ok"); expect_false(grepl("longer", r$notes))
  r <- auto_rank(u("a", 1, length = 14850, ref_complete = 0))
  expect_equal(r$len_band, "caution"); expect_match(r$notes, "10% shorter than closest GenBank reference")
})

test_that("missing length with a relative gives no band and no error", {
  for (rc in c(1, 0)) {
    r <- auto_rank(rbind(u("a", 1, length = NA, ref_complete = rc), u("b", 2, ref_complete = rc)))
    expect_true(is.na(r$len_band[r$set == "a"]))
    expect_false(grepl("longer|shorter", r$notes[r$set == "a"]))
  }
})

test_that("partial and missing relatives: length ignored in ordering, own phrases", {
  r <- auto_rank(rbind(
    u("a", 1, length = 11550, ref_complete = 0),
    u("b", 2, ref_length = NA, ref_complete = NA)
  ))
  expect_equal(r$set[1], "a")
  expect_equal(r$len_band[r$set == "a"], "bad")
  expect_match(r$notes[r$set == "a"], "closest GenBank reference may be partial; 30% shorter than closest GenBank reference")
  expect_match(r$notes[r$set == "b"], "no GenBank reference to compare")
})

test_that("no relative skips length", {
  r <- auto_rank(rbind(u("a", 1, ref_length = NA, ref_complete = NA), u("b", 2, ref_length = NA, ref_complete = NA)))
  expect_true(all(is.na(r$len_band)))
  expect_match(r$notes[1], "no GenBank reference to compare")
})

test_that("several paths: best path represents the set", {
  r <- auto_rank(rbind(
    u("a", 1, path = 101L, repeat_max = 500),
    u("a", 1, path = 102L),
    u("b", 3, repeat_max = 500)
  ))
  expect_equal(r$path[r$set == "a"], 102)
  expect_equal(r$set[1], "a")
  expect_false(grepl("repeat", r$notes[r$set == "a"]))
  expect_false(grepl("similar", r$notes[1]))
})

test_that("several scaffolds: summed, circular when every contig is, noted", {
  r <- auto_rank(rbind(
    u("a", 1, scaffold = "s1", length = 8000),
    u("a", 1, scaffold = "s2", length = 8500),
    u("b", 2, "linear", length = 16500)
  ))
  expect_match(r$notes[r$set == "a"], "in 2 contigs")
  expect_no_match(r$notes[r$set == "a"], "not circular")
  expect_equal(r$len_band[r$set == "a"], "ok")
  expect_true(r$shape_ok[r$set == "a"])
  expect_equal(r$set[1], "a")
  m <- auto_rank(rbind(u("a", 1, scaffold = "s1", length = 8000),
                       u("a", 1, "linear", scaffold = "s2", length = 8500)))
  expect_false(m$shape_ok)
})

test_that("exact tie goes to earlier order with a similar note", {
  r <- auto_rank(rbind(u("b", 2), u("a", 1)))
  expect_equal(r$set, c("a", "b"))
  expect_match(r$notes[1], "similar to b")
  expect_false(grepl("similar", r$notes[2]))
})

test_that("no similar note unless both top sets have checks", {
  r <- auto_rank(rbind(nrow_chk("a", 1, length = 19332), nrow_chk("b", 2, length = 12851)))
  expect_false(any(grepl("similar", r$notes)))
  r <- auto_rank(rbind(u("a", 1), nrow_chk("b", 2)))
  expect_false(any(grepl("similar", r$notes)))
})

test_that("complete flag comes from the piece that has the relative", {
  r <- auto_rank(rbind(
    u("a", 1, scaffold = "s1", length = 8000, ref_length = NA, ref_complete = 0),
    u("a", 1, scaffold = "s2", length = 9500, ref_length = 16500, ref_complete = 1)
  ))
  expect_false(grepl("partial", r$notes))
  expect_equal(r$len_band, "caution")
})

test_that("missing checks never count against a candidate", {
  r <- auto_rank(nrow_chk("a", 1))
  expect_match(r$notes, "checks not available")
  r <- auto_rank(rbind(nrow_chk("a", 1), u("b", 2, repeat_max = 500)))
  expect_equal(r$set[1], "a")
  r <- auto_rank(rbind(u("a", 1, depth_cv = NA), u("b", 2)))
  expect_equal(r$set[1], "a")
  expect_false(grepl("coverage", r$notes[1]))
  r <- auto_rank(rbind(u("a", 1, error_mean = NA), u("b", 2)))
  expect_equal(r$set[1], "a")
  expect_false(grepl("error", r$notes[1]))
  r <- auto_rank(rbind(u("a", 1, repeat_max = NA, repeat_spike = 1), u("b", 2, repeat_max = 500)))
  expect_false(grepl("NA", r$notes[1]))
})

test_that("checkless set does not hide another set's length problem", {
  r <- auto_rank(rbind(nrow_chk("a", 1), u("b", 2, length = 21450)))
  expect_equal(r$len_band[r$set == "b"], "bad")
  expect_match(r$notes[r$set == "b"], "30% longer than closest GenBank reference")
  expect_false(grepl("no GenBank reference", r$notes[r$set == "b"]))
})

test_that("each set gets its own relative phrase", {
  r <- auto_rank(rbind(u("a", 1, ref_complete = 0), u("b", 2, ref_length = NA, ref_complete = NA)))
  expect_match(r$notes[r$set == "a"], "closest GenBank reference may be partial")
  expect_match(r$notes[r$set == "b"], "no GenBank reference to compare")
  expect_false(grepl("no GenBank reference", r$notes[r$set == "a"]))
})

test_that("length ignored in ordering when a set lacks a comparison, notes still show", {
  r <- auto_rank(rbind(u("a", 1, length = 20625), u("b", 2, ref_length = NA, ref_complete = NA)))
  expect_equal(r$set[1], "a")
  expect_match(r$notes[r$set == "a"], "25% longer than closest GenBank reference")
  expect_equal(r$len_band[r$set == "a"], "bad")
})

test_that("one usable candidate is always suggested", {
  r <- auto_rank(u("a", 1, "linear"))
  expect_true(r$suggested[1])
  r <- auto_rank(rbind(u("a", 1), u("b", 2)))
  expect_equal(r$suggested, c(TRUE, FALSE))
  expect_equal(r$rank, 1:2)
})

test_that("empty units give an empty table", {
  e <- auto_rank(u("a", 1)[0, ])
  expect_equal(nrow(e), 0)
  expect_named(e, c("set", "rank", "suggested", "path", "shape_ok", "len_band", "notes"))
})

an <- function(set, status = "done", n_missing = 0L, n_stops = 0L, n_extra = 0L, n_warn = 0L, path = 1L) {
  data.frame(set = set, path = path, status = status, n_missing = n_missing, n_stops = n_stops,
             n_extra = n_extra, n_warn = n_warn, stringsAsFactors = FALSE)
}

test_that("annotation: fewer missing genes wins when assembly checks tie", {
  r <- auto_rank(rbind(u("a", 1), u("b", 2)), annot = rbind(an("a", n_missing = 1L), an("b")))
  expect_equal(r$set, c("b", "a"))
  expect_true(r$suggested[1])
})

test_that("annotation: shape and length stay ahead of missing genes", {
  r <- auto_rank(rbind(u("a", 1, "linear"), u("b", 2, length = 16500)),
                 annot = rbind(an("a"), an("b", n_missing = 1L)))
  expect_equal(r$set[1], "b")
  r <- auto_rank(rbind(u("a", 1, length = 20625), u("b", 2)), annot = rbind(an("a"), an("b", n_missing = 3L)))
  expect_equal(r$set[1], "b")
})

test_that("annotation: stops beat coverage; NA stops skip the step", {
  r <- auto_rank(rbind(u("a", 1, depth_cv = 0.1), u("b", 2, depth_cv = 5)),
                 annot = rbind(an("a", n_stops = 1L), an("b")))
  expect_equal(r$set[1], "b")
  r <- auto_rank(rbind(u("a", 1, repeat_max = 1500), u("b", 2)),
                 annot = rbind(an("a", n_stops = NA_integer_), an("b", n_stops = 2L)))
  expect_equal(r$set[1], "b")
})

test_that("annotation: extra genes and warnings break last ties", {
  r <- auto_rank(rbind(u("a", 1), u("b", 2), u("c", 3)),
                 annot = rbind(an("a", n_extra = 1L), an("b", n_warn = 1L), an("c")))
  expect_equal(r$set, c("c", "b", "a"))
})

test_that("annotation: a result that is not done ranks last and is never suggested", {
  r <- auto_rank(rbind(u("a", 1), u("b", 2, "linear")), annot = rbind(an("a", "failed"), an("b")))
  expect_equal(r$set, c("b", "a"))
  r <- auto_rank(u("a", 1), annot = an("a", "waiting"))
  expect_false(r$suggested)
})

test_that("annot = NULL is the plain ranking", {
  x <- rbind(u("a", 1, "linear"), u("b", 2, length = 16665), u("c", 3))
  expect_identical(auto_rank(x, annot = NULL), auto_rank(x))
})
