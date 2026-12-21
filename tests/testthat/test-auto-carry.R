test_that("auto_carry_ok keeps only one-contig-per-method samples", {
  con <- auto_carry_db(withr::local_tempdir(),
    list(ok3 = c(1, 1, 1), frag = c(1, 2, 1), failed1 = c(1, NA, 1), one = c(1, NA, NA)))
  expect_setequal(auto_carry_ok(con, c("ok3", "frag", "failed1", "one")), "ok3")
})
test_that("ignored contigs do not count", {
  con <- auto_carry_db(withr::local_tempdir(), list(frag = c(1, 2, 1)))
  DBI::dbExecute(con, "UPDATE assemblies SET ignore = 1 WHERE ID = 'frag' AND path / 100 = 2 AND scaffold = 2")
  expect_identical(auto_carry_ok(con, "frag"), "frag")
})
test_that("projects without multi-method tables have nothing to carry", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  withr::defer(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT)")
  expect_identical(auto_carry_ok(con, "x"), character(0))
})
test_that("lock message mentions carried multi-method samples", {
  expect_match(assemble_lock_message(3, 6, carried = 2L, kept = 5L),
               "2 multi-method samples went to Annotate with 5 kept results; compare and pick there.",
               fixed = TRUE)
  expect_false(grepl("multi-method", assemble_lock_message(3, 6)))
})
test_that("pick and undo work on a locked, annotated sample", {
  dir <- withr::local_tempdir()
  con <- auto_carry_db(dir, list(ok3 = c(1, 1, 1)), annotated = TRUE)
  q <- function(s) DBI::dbGetQuery(con, s)
  setB <- "m2"
  expect_error(auto_pick_candidate(con, dir, "ok3", setB), "locked")
  auto_pick_candidate(con, dir, "ok3", setB, allow_locked = TRUE)
  expect_equal(q("SELECT assemble_lock, assemble_opts, auto_pick FROM assemble WHERE ID='ok3'"),
               data.frame(assemble_lock = 1, assemble_opts = setB, auto_pick = setB), ignore_attr = TRUE)
  expect_equal(q("SELECT DISTINCT path / 100 AS b FROM annotations WHERE ID='ok3'")$b, 2L)
  expect_equal(q("SELECT COUNT(*) n FROM annotate WHERE ID='ok3'")$n, 1L)
  expect_false(auto_pick_touched(con, "ok3"))
  auto_unpick(con, "ok3", allow_locked = TRUE)
  expect_equal(q("SELECT COUNT(*) n FROM annotations WHERE ID='ok3'")$n, 9L)
  expect_equal(q("SELECT COUNT(*) n FROM annotate WHERE ID='ok3'")$n, 3L)
  expect_equal(q("SELECT assemble_lock FROM assemble WHERE ID='ok3'")$assemble_lock, 1)
  expect_equal(q("SELECT COUNT(*) n FROM annotate WHERE ID='ok3' AND annotate_switch = 2")$n, 3L)
  expect_error(auto_unpick(con, "ok3", allow_locked = TRUE), "no pick")
})
test_that("a pick made in Assemble, then locked and annotated, has no Undo in Annotate", {
  dir <- withr::local_tempdir()
  con <- auto_carry_db(dir, list(ok3 = c(1, 1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 0")
  auto_pick_candidate(con, dir, "ok3", "m2")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
  expect_equal(auto_undo_ids(con), "ok3")
  expect_equal(auto_undo_ids(con, locked = TRUE), character(0))
  d <- data.frame(ID = "ok3", annotate_switch = 2L, view = NA_character_)
  expect_equal(annotate_row_actions(d, auto_undo_ids(con, locked = TRUE))$view, "details")
})
test_that("undoing a pick made in Annotate after unlocking in Assemble keeps the sample unlocked", {
  dir <- withr::local_tempdir()
  con <- auto_carry_db(dir, list(ok3 = c(1, 1, 1)), annotated = TRUE)
  auto_pick_candidate(con, dir, "ok3", "m2", allow_locked = TRUE)
  expect_equal(auto_undo_ids(con, locked = TRUE), "ok3")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 0")
  auto_unpick(con, "ok3")
  expect_equal(DBI::dbGetQuery(con, "SELECT assemble_lock FROM assemble WHERE ID='ok3'")$assemble_lock, 0)
  expect_equal(auto_unpicked(con, "ok3"), "ok3")
})
test_that("the locked-pick filter with no picked backups returns nothing", {
  con <- auto_carry_db(withr::local_tempdir(), list(ok3 = c(1, 1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "CREATE TABLE auto_pick_backup (ID TEXT PRIMARY KEY, data BLOB, time_stamp INTEGER)")
  expect_identical(auto_undo_ids(con, locked = TRUE), character(0))
})
test_that("the locked-pick filter reads each backup once and picks up a new pick", {
  rm(list = ls(auto_undo_cache), envir = auto_undo_cache)
  dir <- withr::local_tempdir()
  con <- auto_carry_db(dir, list(ok3 = c(1, 1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 0")
  auto_pick_candidate(con, dir, "ok3", "m2")
  expect_equal(auto_undo_ids(con, locked = TRUE), character(0))
  expect_length(ls(auto_undo_cache), 1L)
  blob <- DBI::dbGetQuery(con, "SELECT data FROM auto_pick_backup")$data
  DBI::dbExecute(con, "UPDATE auto_pick_backup SET data = zeroblob(LENGTH(data))")
  expect_equal(auto_undo_ids(con, locked = TRUE), character(0))
  DBI::dbExecute(con, "UPDATE auto_pick_backup SET data = ?", params = list(blob))
  auto_unpick(con, "ok3")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
  auto_pick_candidate(con, dir, "ok3", "m2", allow_locked = TRUE)
  DBI::dbExecute(con, "UPDATE auto_pick_backup SET time_stamp = time_stamp + 10")
  expect_equal(auto_undo_ids(con, locked = TRUE), "ok3")
  expect_length(ls(auto_undo_cache), 2L)
})
test_that("work after a locked pick counts as touched", {
  edits <- c("UPDATE annotations SET edited = 1 WHERE ID='ok3' AND gene = 'COX1'",
             "UPDATE assemblies SET edited = 1 WHERE ID='ok3'",
             "UPDATE annotate SET annotate_lock = 1 WHERE ID='ok3'",
             "UPDATE annotate SET reviewed = 'yes' WHERE ID='ok3'")
  for (e in edits) {
    dir <- withr::local_tempdir()
    con <- auto_carry_db(dir, list(ok3 = c(1, 1, 1)), annotated = TRUE)
    auto_pick_candidate(con, dir, "ok3", "m2", allow_locked = TRUE)
    expect_false(auto_pick_touched(con, "ok3"))
    DBI::dbExecute(con, e)
    expect_true(auto_pick_touched(con, "ok3"), info = e)
  }
})
