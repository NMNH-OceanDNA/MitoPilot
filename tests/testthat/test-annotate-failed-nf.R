nf_text <- function(...) paste(readLines(app_sys("nextflow", ...), warn = FALSE), collapse = "\n")
failed_wf <- function() sub("(?s)^.*\nworkflow ANNOTATE_FAILED \\{(.*?)\n\\}.*$", "\\1", nf_text("modules", "validate_workflow.nf"), perl = TRUE)
failed_proc <- function() sub("(?s)^.*\nprocess write_failed_units \\{(.*?)\n\\}\\s*$", "\\1", nf_text("modules", "validate.nf"), perl = TRUE)
wf2_body <- function() sub("(?s)^.*\nworkflow WF2 \\{(.*?)\n\\}.*$", "\\1", nf_text("main.nf"), perl = TRUE)

test_that("WF2 marks unfinished contigs from channel copies, after the writer, as a side branch", {
  wf2 <- wf2_body()
  call <- "ANNOTATE_FAILED(ANNOTATE.out.selected, ANNOTATE.out.ch, CURATE.out[0], VALIDATE.out.checked, VALIDATE.out.validated)"
  expect_match(wf2, call, fixed = TRUE)
  expect_gt(regexpr("ANNOTATE_FAILED(", wf2, fixed = TRUE), regexpr("VALIDATE(", wf2, fixed = TRUE))
  # nothing reads its output
  expect_no_match(wf2, "ANNOTATE_FAILED.out", fixed = TRUE)
  # selection comes from the ANNOTATE unit channel, not a second query
  expect_match(nf_text("modules", "annotate_workflow.nf"), "selected = annotate_pre.map { t -> tuple(t[0], t[1], t[2]) }", fixed = TRUE)
  w <- failed_wf()
  expect_no_match(w, "fromQuery", fixed = TRUE)
  expect_match(w, "filter { k, s -> s.contains(0) && !s.contains(4) }", fixed = TRUE)
  expect_match(w, "committed.map { t -> tuple(key(t), 4) }", fixed = TRUE)
  expect_match(w, ".collect(flat: false)", fixed = TRUE)
  for (n in c("gene annotation", "curation", "validation")) {
    expect_match(w, paste0("Annotation failed: ", n, " step did not finish."), fixed = TRUE)
  }
})

test_that("the marking process is driver-side, ignored on error, and guarded", {
  p <- failed_proc()
  expect_match(p, "executor 'local'", fixed = TRUE)
  expect_match(p, "errorStrategy 'ignore'", fixed = TRUE)
  expect_match(p, "exec:", fixed = TRUE)
  expect_no_match(p, "sqlInsert", fixed = TRUE)
  expect_match(p, "WHERE ID = ? AND path = ? AND scaffold = ? AND annotate_switch = 1 AND annotate_lock = 0", fixed = TRUE)
})

test_that("the guarded UPDATE never touches a committed or locked contig", {
  sql <- regmatches(failed_proc(), regexpr('"UPDATE annotate SET annotate_switch = 3[^)]*', failed_proc()))
  sql <- gsub('"\\s*\\+\\s*"', "", sub('"$', "", sub('^"', "", sql)))
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "CREATE TABLE annotate (ID TEXT, path INTEGER, scaffold INTEGER, annotate_switch INTEGER,
                       annotate_lock INTEGER, annotate_notes TEXT, time_stamp INTEGER)")
  DBI::dbExecute(con, "INSERT INTO annotate VALUES ('done', 1, 1, 2, 0, 'kept', 5), ('lock', 1, 1, 1, 1, NULL, 5),
                       ('ready', 1, 1, 1, 0, NULL, 5)")
  for (id in c("done", "lock", "ready")) {
    DBI::dbExecute(con, sql, params = list("Annotation failed: curation step did not finish.", "9", id, 1L, 1L))
  }
  r <- DBI::dbGetQuery(con, "SELECT ID, annotate_switch, annotate_notes, time_stamp FROM annotate ORDER BY ID")
  expect_equal(r$annotate_switch, c(2L, 1L, 3L))
  expect_equal(r$annotate_notes, c("kept", NA, "Annotation failed: curation step did not finish."))
  expect_equal(r$time_stamp, c(5L, 5L, 9L))
})

test_that("the success writer drops an earlier failure sentence", {
  expect_match(nf_text("modules", "validate.nf"), "!it.trim().startsWith('Annotation failed:')", fixed = TRUE)
})
