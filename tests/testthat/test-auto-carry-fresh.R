fresh_rows <- function(con, stamps = c(100, 200, 100)) {
  DBI::dbExecute(con, "UPDATE assemblies SET time_stamp = CASE path WHEN 101 THEN ? WHEN 201 THEN ? ELSE ? END",
                 params = as.list(stamps))
  for (p in c(101L, 201L, 301L)) {
    DBI::dbExecute(con, "INSERT INTO auto_checks (ID, path, scaffold, accession, ref_length, ref_complete, length_diff,
                         repeat_bp, repeat_max, repeat_blocks, repeat_spike, depth_cv, depth_low, depth_high, error_mean,
                         error_high, time_stamp) VALUES ('S', ?, 1, 'ACC1', 16000, 1, 0, 2, 2, '1-2', 0, 0.1, 0, 0,
                         0.001, 0, 100)", params = list(p))
  }
  DBI::dbExecute(con, "INSERT INTO auto_cross VALUES
    ('S', 101, 1, 201, 1, 1, 4, 4, 1, 4, 1, 4, '+', 4, ':4', 100),
    ('S', 101, 1, 301, 1, 1, 4, 4, 1, 4, 1, 4, '+', 4, ':4', 100),
    ('S', 201, 1, 301, 1, 1, 4, 4, 1, 4, 1, 4, '+', 4, ':4', 100)")
  con
}

test_that("a contig whose sequence is newer than its saved rows is stale", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  fresh_rows(con)
  f <- auto_rows_fresh(con, "S")
  expect_equal(f$path, c(101L, 201L, 301L))
  expect_equal(f$fresh, c(TRUE, FALSE, TRUE))
  expect_equal(auto_rows_fresh(con, "S", "auto_cross")$fresh, c(TRUE, FALSE, TRUE))
  DBI::dbExecute(con, "UPDATE auto_checks SET time_stamp = 200 WHERE path = 201")
  expect_equal(auto_rows_fresh(con, "S")$fresh, c(TRUE, TRUE, TRUE))
  expect_equal(auto_rows_fresh(con, "S", "auto_cross")$fresh, c(TRUE, FALSE, TRUE))
})

test_that("missing stamps or tables count as fresh", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  fresh_rows(con)
  DBI::dbExecute(con, "UPDATE auto_checks SET time_stamp = NULL")
  expect_true(all(auto_rows_fresh(con, "S")$fresh))
  DBI::dbExecute(con, "DROP TABLE auto_cross")
  expect_true(all(auto_rows_fresh(con, "S", "auto_cross")$fresh))
})

test_that("cross blocks keep only pairs of two fresh contigs", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  fresh_rows(con)
  x <- auto_cross_blocks(con, "S")
  expect_equal(paste(x$path_a, x$path_b), "101 301")
  expect_equal(attr(x, "stale"), "201 1")
})

test_that("checks of a stale contig read as NA and the ranking still works", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  fresh_rows(con)
  u <- auto_candidate_units(con, "S")
  expect_true(all(is.na(unlist(u[u$path == 201, AUTO_CHECK_COLS]))))
  expect_equal(u$ref_length[u$path != 201], c(16000, 16000))
  expect_no_error(s <- auto_candidates_summary(con, "S", annotated = TRUE))
  expect_equal(nrow(s), 3)
  expect_match(s$notes[s$set == "m2"], "checks not available")
  expect_true(is.na(s$cross[s$set == "m2"]))
  expect_false(any(grepl("m2", s$cross[s$set != "m2"])))
})

test_that("stale repeats are not drawn and the viewer says why", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  fresh_rows(con)
  r <- auto_cross_repeats(con, "S", c(101L, 201L), c(1L, 1L), c("ACGT", "ACGT"), c(TRUE, TRUE))
  expect_length(r[[1]], 1)
  expect_equal(r[[2]], list())
  p <- auto_cross_payload(con, "S", data.frame(set = c("m1", "m2", "m3"), path = c(101L, 201L, 301L), scaffold = 1L))
  expect_equal(vapply(p$rows, `[[`, NA, "placed"), c(TRUE, FALSE, TRUE))
  expect_equal(p$rows[[2]]$note, "comparison not available until the sample is run again")
  expect_null(p$rows[[1]]$note)
  expect_false(any(grepl("m2", c(p$diffs$has, p$diffs$lacks))))
})

test_that("all contigs stale: the viewer lists them, none lined up", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  fresh_rows(con, c(200, 200, 200))
  p <- auto_cross_payload(con, "S", data.frame(set = c("m1", "m2"), path = c(101L, 201L), scaffold = 1L))
  expect_equal(vapply(p$rows, `[[`, NA, "placed"), c(FALSE, FALSE))
  expect_equal(nrow(p$diffs), 0)
})

test_that("a sample never annotated reads exactly as with no stamps", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  fresh_rows(con, c(100, 100, 100))
  expect_true(all(auto_rows_fresh(con, "S")$fresh))
  expect_equal(nrow(auto_cross_blocks(con, "S")), 3)
  shown <- data.frame(set = c("m1", "m2", "m3"), path = c(101L, 201L, 301L), scaffold = 1L)
  s1 <- auto_candidates_summary(con, "S", annotated = TRUE)
  p1 <- auto_cross_payload(con, "S", shown)
  DBI::dbExecute(con, "UPDATE assemblies SET time_stamp = NULL")
  DBI::dbExecute(con, "UPDATE auto_checks SET time_stamp = NULL")
  DBI::dbExecute(con, "UPDATE auto_cross SET time_stamp = NULL")
  expect_identical(auto_candidates_summary(con, "S", annotated = TRUE), s1)
  expect_identical(auto_cross_payload(con, "S", shown), p1)
})

partial_db <- function(con, stamps, keep_pairs) {
  fresh_rows(con, stamps)
  DBI::dbExecute(con, "DELETE FROM auto_cross")
  for (pr in keep_pairs) {
    DBI::dbExecute(con, "INSERT INTO auto_cross VALUES ('S', ?, 1, ?, 1, 1, 4, 4, 1, 4, 1, 4, '+', 4, ':4', ?)",
                   params = list(pr[1], pr[2], pr[3]))
  }
}
shown3 <- data.frame(set = c("m1", "m2", "m3"), path = c(101L, 201L, 301L), scaffold = 1L)
left_out <- function(con, out) {
  f <- auto_rows_fresh(con, "S", "auto_cross")
  expect_equal(f$path[!f$fresh], out)
  p <- auto_cross_payload(con, "S", shown3)
  expect_length(p$rows, 3)
  k <- match(out, shown3$path)
  expect_false(any(vapply(p$rows[k], `[[`, NA, "placed")))
  expect_true(all(vapply(p$rows[k], function(r) identical(r$note, "comparison not available until the sample is run again"), NA)))
  sets <- shown3$set[k]
  expect_false(any(vapply(sets, function(s) any(grepl(s, c(p$diffs$has, p$diffs$lacks))), NA)))
  s <- auto_candidates_summary(con, "S", annotated = TRUE)
  expect_true(all(is.na(s$cross[s$set %in% sets])))
  expect_false(any(vapply(sets, function(x) any(grepl(x, s$cross, fixed = TRUE)), NA)))
}

test_that("partial run: a result left out of the rebuilt comparison is not available, not extra", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  partial_db(con, c(200, 200, 100), list(c(101, 201, 200)))
  left_out(con, 301L)
})

test_that("a result newer than the comparison rows, with none of its own, is not available", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  partial_db(con, c(100, 100, 200), list(c(101, 201, 100)))
  left_out(con, 301L)
})

test_that("one result rerun alone (no comparison rows left): the others are not available", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  partial_db(con, c(100, 100, 200), list())
  left_out(con, c(101L, 201L))
})

test_that("never annotated, one contig without comparison rows: fresh and as with no stamps", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  partial_db(con, c(100, 100, 100), list(c(101, 201, 100)))
  expect_true(all(auto_rows_fresh(con, "S", "auto_cross")$fresh))
  p1 <- auto_cross_payload(con, "S", shown3)
  expect_null(p1$rows[[3]]$note)
  s1 <- auto_candidates_summary(con, "S", annotated = TRUE)
  DBI::dbExecute(con, "UPDATE assemblies SET time_stamp = NULL")
  DBI::dbExecute(con, "UPDATE auto_checks SET time_stamp = NULL")
  DBI::dbExecute(con, "UPDATE auto_cross SET time_stamp = NULL")
  expect_identical(auto_cross_payload(con, "S", shown3), p1)
  expect_identical(auto_candidates_summary(con, "S", annotated = TRUE), s1)
})
