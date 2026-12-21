wf2_text <- function() {
  paste(readLines(app_sys("nextflow", "modules", "annotate_workflow.nf"), warn = FALSE), collapse = "\n")
}
wf2_query_text <- function() nf_sql("annotate_workflow.nf", "sqlRead")

test_that("WF2 no longer excludes unpicked multi-method samples", {
  expect_no_match(wf2_text(), "auto_pick IS NULL", fixed = TRUE)
})

test_that("WF2 query resolves each unit's own set folder", {
  con <- auto_carry_db(withr::local_tempdir(), list(ok3 = c(1, 1, 1)))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
  r <- DBI::dbGetQuery(con, wf2_query_text())
  cand <- DBI::dbGetQuery(con, "SELECT block, assemble_opts FROM auto_candidates")
  expect_identical(nrow(r), 3L)
  for (b in 1:3) {
    expect_identical(r$asm_dir[r$path == b * 100 + 1], cand$assemble_opts[cand$block == b])
  }
})

test_that("WF2 query gives a picked sample its one unit in the picked set", {
  con <- auto_carry_db(withr::local_tempdir(), list(ok3 = c(1, 1, 1)))
  DBI::dbExecute(con, "DELETE FROM assemblies WHERE path != 201")
  DBI::dbExecute(con, "DELETE FROM annotate WHERE path != 201")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1, assemble_opts = 'm2', auto_pick = 'm2'")
  expect_identical(nrow(DBI::dbGetQuery(con, "SELECT * FROM auto_candidates")), 3L)
  r <- DBI::dbGetQuery(con, wf2_query_text())
  expect_identical(nrow(r), 1L)
  expect_identical(r$path, 201L)
  expect_identical(r$asm_dir, "m2")
})

test_that("WF2 query falls back to assemble_opts for ordinary samples", {
  con <- auto_carry_db(withr::local_tempdir(), list(ok3 = c(1, 1, 1)))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1, assemble_opts = 'm2', auto_set = NULL")
  DBI::dbExecute(con, "DELETE FROM auto_candidates")
  r <- DBI::dbGetQuery(con, wf2_query_text())
  expect_identical(unique(r$asm_dir), "m2")
})

test_that("the same query runs on a user-assembly project DB", {
  td <- withr::local_tempdir()
  mapping_fn <- file.path(td, "mapping.csv")
  utils::write.csv(data.frame(ID = "s1", Taxon = "Danio rerio", Assembly = "s1.fasta", Topology = "linear"),
                   mapping_fn, row.names = FALSE)
  db_path <- file.path(td, ".sqlite")
  new_db_userAsmb(db_path = db_path, mapping_fn = mapping_fn, no_raw_data = TRUE)
  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  withr::defer(DBI::dbDisconnect(con))
  expect_no_error(DBI::dbGetQuery(con, wf2_query_text()))
})

test_that("WF2 reads FASTA and coverage from asm_dir", {
  wf <- wf2_text()
  expect_match(wf, "'/assemble/' + it[29]", fixed = TRUE)
  expect_no_match(wf, "'/assemble/' + it[3]", fixed = TRUE)
})

fresh_query <- function() nf_sql("annotate_workflow.nf", "sqlReadAutoFresh")
main_wf2 <- function() {
  m <- paste(readLines(app_sys("nextflow", "main.nf"), warn = FALSE), collapse = "\n")
  sub("(?s)^.*\nworkflow WF2 \\{(.*?)\n\\}.*$", "\\1", m, perl = TRUE)
}

test_that("WF2 runs the checks and the comparison again, after the validate writer", {
  wf2 <- main_wf2()
  expect_match(wf2, "AUTO_FRESH(VALIDATE.out.validated, CURATE.out[0])", fixed = TRUE)
  expect_gt(regexpr("AUTO_FRESH(", wf2, fixed = TRUE), regexpr("VALIDATE(", wf2, fixed = TRUE))
  wf <- wf2_text()
  expect_match(wf, "auto_checks as auto_checks_annotated", fixed = TRUE)
  expect_match(wf, "write_auto_checks as write_auto_checks_annotated", fixed = TRUE)
  expect_match(wf, "auto_cross as auto_cross_annotated", fixed = TRUE)
  expect_match(wf, "write_auto_cross as write_auto_cross_annotated", fixed = TRUE)
  expect_match(wf, "groupTuple(remainder: true)", fixed = TRUE)
  expect_no_match(wf, "groupTuple(sort", fixed = TRUE)
})

test_that("in WF2 the checks writer leaves the reference alignments alone", {
  nf <- paste(readLines(app_sys("nextflow", "modules", "auto_checks.nf"), warn = FALSE), collapse = "\n")
  expect_match(nf, "alignment instanceof java.nio.file.Path", fixed = TRUE)
  expect_match(wf2_text(), "tuple(id, path, scaffold, acc, checks, '')", fixed = TRUE)
})

test_that("the recheck query takes the units of an unpicked sample only", {
  con <- auto_carry_db(withr::local_tempdir(), list(un = c(1, 1, 1), pk = c(1, 1, 1), od = c(1, 1, 1)))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
  DBI::dbExecute(con, "DELETE FROM assemblies WHERE ID = 'pk' AND path != 201")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = 'm2', auto_pick = 'm2' WHERE ID = 'pk'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = 'm1', auto_set = NULL WHERE ID = 'od'")
  DBI::dbExecute(con, "DELETE FROM auto_candidates WHERE ID = 'od'")
  DBI::dbAppendTable(con, "blast_ref_candidates", data.frame(
    ID = "un", path = c(101L, 101L), scaffold = 1L, rank = c(2L, 1L), accession = c("ALT", "TOP")))
  DBI::dbAppendTable(con, "blast_ref_sequences", data.frame(
    accession = c("ALT", "TOP"), sequence = c("AAAA", "ACGT"), topology = c("linear", "circular")))
  r <- DBI::dbGetQuery(con, fresh_query())
  expect_equal(r$ID, rep("un", 3))
  expect_equal(r$path, c(101L, 201L, 301L))
  expect_equal(r[r$path == 101, 4:6], data.frame(accession = "TOP", sequence = "ACGT", topology = "circular"),
               ignore_attr = TRUE)
  expect_true(all(is.na(r$accession[r$path != 101])))
  expect_equal(r$n_units, rep(3L, 3))
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 2 WHERE ID = 'un' AND path = 301")
  r <- DBI::dbGetQuery(con, fresh_query())
  expect_equal(r$path, c(101L, 201L))
  expect_equal(r$n_units, c(2L, 2L))
})

test_that("the recheck query runs on a user-assembly project DB", {
  td <- withr::local_tempdir()
  mapping_fn <- file.path(td, "mapping.csv")
  utils::write.csv(data.frame(ID = "s1", Taxon = "Danio rerio", Assembly = "s1.fasta", Topology = "linear"),
                   mapping_fn, row.names = FALSE)
  db_path <- file.path(td, ".sqlite")
  new_db_userAsmb(db_path = db_path, mapping_fn = mapping_fn, no_raw_data = TRUE)
  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  withr::defer(DBI::dbDisconnect(con))
  expect_equal(nrow(DBI::dbGetQuery(con, fresh_query())), 0)
})
