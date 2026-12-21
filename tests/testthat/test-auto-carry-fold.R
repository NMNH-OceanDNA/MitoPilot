fold_units <- function(states) {
  rbind(
    data.frame(ID = "M1", path = c(101L, 201L, 301L)[seq_along(states)], scaffold = 1L,
               annotate_switch = states, annotate_lock = 1L, annotate_opts = "default",
               curate_opts = "default", orf_opts = "default", PCGCount = 13L, length = 16000L,
               annotate_notes = "x", time_stamp = 1L, stringsAsFactors = FALSE),
    data.frame(ID = "O1", path = 1L, scaffold = 1:2, annotate_switch = 2L, annotate_lock = 1L,
               annotate_opts = "default", curate_opts = "default", orf_opts = "default",
               PCGCount = 13L, length = 16000L, annotate_notes = "y", time_stamp = 1L,
               stringsAsFactors = FALSE)
  )
}

test_that("a multi-method sample folds to one row; ordinary samples pass through", {
  u <- fold_units(c(2L, 2L, 3L))
  out <- annotate_fold_unpicked(u, "M1")
  expect_equal(nrow(out), 3L)
  f <- out[out$ID == "M1", ]
  expect_true(is.na(f$path) && is.na(f$scaffold) && is.na(f$PCGCount) && is.na(f$length))
  expect_equal(f$auto_n, 3L)
  expect_equal(f$view, "pick")
  expect_equal(f$annotate_switch, 3L)
  expect_equal(f$annotate_lock, 0L)
  expect_equal(f$annotate_notes, "Multi: 2 of 3 results annotated, pick one")
  expect_equal(f$annotate_opts, "default")
  o <- out[out$ID == "O1", ]
  expect_equal(o$scaffold, 1:2)
  expect_true(all(is.na(o$auto_n)) && all(is.na(o$view)))
  expect_equal(o$PCGCount, c(13L, 13L))
})

test_that("view waits while a unit is waiting or running, else offers the pick once one is annotated", {
  st <- function(v) {
    f <- annotate_fold_unpicked(fold_units(v), "M1")
    f[f$ID == "M1", c("view", "annotate_notes", "annotate_switch")]
  }
  expect_equal(st(c(2L, 2L, 3L))[1:2], data.frame(view = "pick", annotate_notes = "Multi: 2 of 3 results annotated, pick one"),
               ignore_attr = TRUE)
  expect_equal(st(c(2L, 3L, 3L))[1:2], data.frame(view = "pick", annotate_notes = "Multi: 1 of 3 results annotated, pick one"),
               ignore_attr = TRUE)
  expect_equal(st(c(2L, 2L, 2L))$annotate_notes, "Multi: 3 results, pick one")
  bad <- st(c(3L, 3L, 3L))
  expect_equal(bad$view, "wait")
  expect_equal(bad$annotate_notes, "Multi: none of 3 results annotated; unlock and pick in Assemble")
  for (v in list(c(2L, 1L, 3L), c(2L, 2L, 1L), c(2L, 2L, 4L), c(1L, 1L, 1L))) {
    w <- st(v)
    expect_equal(w$view, "wait", info = paste(v, collapse = ","))
    expect_equal(w$annotate_notes, "Multi: 3 results, annotating", info = paste(v, collapse = ","))
  }
  expect_equal(st(c(2L, 1L, 3L))$annotate_switch, 1L)
  expect_equal(st(c(2L, 2L, 4L))$annotate_switch, 4L)
})

test_that("mixed option sets show as mixed", {
  u <- fold_units(c(2L, 2L, 2L))
  u$curate_opts[2] <- "other"
  f <- annotate_fold_unpicked(u, "M1")
  expect_equal(f$curate_opts[f$ID == "M1"], "mixed")
  expect_equal(f$annotate_opts[f$ID == "M1"], "default")
})

test_that("nothing unpicked returns units plus the two NA columns", {
  u <- fold_units(c(2L, 2L, 3L))
  out <- annotate_fold_unpicked(u, character(0))
  expect_identical(out[names(u)], u)
  expect_true(all(is.na(out$auto_n)) && all(is.na(out$view)))
})

test_that("stale annotate row without an assemblies row is not counted or folded", {
  dir <- withr::local_tempdir()
  con <- auto_carry_db(dir, list(ok3 = c(1, 1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "INSERT INTO annotate (ID, path, scaffold, annotate_switch, annotate_lock, annotate_opts)
                       VALUES ('ok3', 1, 1, 2, 1, 'default')")
  ses <- list(userData = list(con = con, user_annot = FALSE))
  units <- fetch_annotate_units(ses)
  expect_equal(nrow(units), 3L)
  out <- annotate_fold_unpicked(units, auto_unpicked(con, unique(units$ID)))
  expect_equal(out$auto_n, 3L)
  expect_equal(annotate_row_units(con, out[1, ])$path, c(101L, 201L, 301L))
})

test_that("annotate_row_units gives all units for a folded row, one for an ordinary row", {
  dir <- withr::local_tempdir()
  con <- auto_carry_db(dir, list(ok3 = c(1, 1, 1)), annotated = TRUE)
  folded <- data.frame(ID = "ok3", path = NA_integer_, scaffold = NA_integer_)
  expect_equal(nrow(annotate_row_units(con, folded)), 3L)
  one <- data.frame(ID = "ok3", path = 201L, scaffold = 1L)
  expect_equal(annotate_row_units(con, one), one, ignore_attr = TRUE)
})

test_that("row actions: pick, wait, details, undo", {
  d <- data.frame(ID = c("a", "b", "c", "d"), annotate_switch = c(2L, 2L, 2L, 1L),
                  view = c("pick", "wait", NA, NA), stringsAsFactors = FALSE)
  out <- annotate_row_actions(d, undo_ids = "c")
  expect_equal(out$view, c("pick", "wait", "undo", NA))
  expect_equal(out$output, c(NA, NA, "output", NA))
})

test_that("annotate_expand_units replaces a folded row with its units", {
  con <- auto_carry_db(withr::local_tempdir(), list(ok3 = c(1, 1, 1)), annotated = TRUE)
  upd <- data.frame(ID = c("ok3", "ok3"), path = c(NA, NA), scaffold = c(NA, NA),
                    annotate_switch = 1)
  ex <- annotate_expand_units(con, upd)
  expect_equal(ex$path, c(101L, 201L, 301L))
  expect_true(all(ex$annotate_switch == 1))
  one <- data.frame(ID = "ok3", path = 201L, scaffold = 1L, annotate_switch = 1)
  expect_identical(annotate_expand_units(con, one), one)
})

test_that("row actions: a Failed contig with no stored result has no Details or output folder", {
  d <- data.frame(ID = c("never", "rerun", "ok"), annotate_switch = c(3L, 3L, 2L), PCGCount = c(NA, 13L, 13L),
                  view = NA_character_, stringsAsFactors = FALSE)
  out <- annotate_row_actions(d)
  expect_equal(out$view, c(NA, "details", "details"))
  expect_equal(out$output, c(NA, "output", "output"))
})
