# Kept methods through annotation: a left-out method's contigs are outside annotation

ka_db <- function(shapes, keep = list(), annotated = FALSE, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  auto_carry_db(dir, shapes, annotated = annotated)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(dir, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 0")
  for (id in names(keep)) auto_set_keep(con, id, keep[[id]])
  auto_lock_keep(con, names(shapes))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
  con
}
ka_keep <- function(con, id) {
  DBI::dbGetQuery(con, "SELECT keep FROM auto_candidates WHERE ID = ? ORDER BY block", params = list(id))$keep
}
ka_paths <- function(r, id) sort(unique(r$path[r$ID == id]))
ka_ses <- function(con) list(userData = list(con = con, user_annot = FALSE))
ka_fold <- function(con) {
  u <- fetch_annotate_units(ka_ses(con))
  annotate_fold_unpicked(u, auto_unpicked(con, unique(u$ID)))
}

test_that("the annotation run's unit query takes 2 of 3, 2 of 4, 4 of 6 kept methods and nothing left out", {
  con <- ka_db(list(T3 = c(1, 1, 1), F4 = c(1, 1, 1, 1), S6 = rep(1, 6), X3 = c(1, 1, 2)),
               keep = list(T3 = 1:2, F4 = c(1L, 3L), S6 = c(1L, 2L, 4L, 6L), X3 = 1:2))
  r <- DBI::dbGetQuery(con, nf_sql("annotate_workflow.nf", "sqlRead"))
  expect_equal(ka_paths(r, "T3"), c(101L, 201L))
  expect_equal(ka_paths(r, "F4"), c(101L, 301L))
  expect_equal(ka_paths(r, "S6"), c(101L, 201L, 401L, 601L))
  expect_equal(ka_paths(r, "X3"), c(101L, 201L))
  expect_equal(nrow(r), 10L)
})

test_that("unchanged: no saved choice, ordinary samples, picked samples", {
  con <- ka_db(list(NC = c(1, 1, 1), OD = c(1, 1, 1), PK = c(1, 1, 1)))
  # locked before the keep column existed
  DBI::dbExecute(con, "UPDATE auto_candidates SET keep = NULL WHERE ID = 'NC'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = 'm1', auto_set = NULL WHERE ID = 'OD'")
  DBI::dbExecute(con, "DELETE FROM auto_candidates WHERE ID = 'OD'")
  DBI::dbExecute(con, "DELETE FROM assemblies WHERE ID = 'OD' AND path > 101")
  auto_pick_candidate(con, withr::local_tempdir(), "PK", "m2", allow_locked = TRUE)
  r <- DBI::dbGetQuery(con, nf_sql("annotate_workflow.nf", "sqlRead"))
  expect_equal(ka_paths(r, "NC"), c(101L, 201L, 301L))
  expect_equal(ka_paths(r, "OD"), 101L)
  expect_equal(ka_paths(r, "PK"), 201L)
})

test_that("the end-of-run recheck query takes kept methods only and counts only them", {
  con <- ka_db(list(T3 = c(1, 1, 1), S6 = rep(1, 6)), keep = list(T3 = c(1L, 3L), S6 = c(2L, 3L, 5L, 6L)))
  r <- DBI::dbGetQuery(con, nf_sql("annotate_workflow.nf", "sqlReadAutoFresh"))
  expect_equal(r$path[r$ID == "T3"], c(101L, 301L))
  expect_equal(r$n_units[r$ID == "T3"], c(2L, 2L))
  expect_equal(r$path[r$ID == "S6"], c(201L, 301L, 501L, 601L))
  expect_equal(unique(r$n_units[r$ID == "S6"]), 4L)
})

test_that("both annotation queries and the app use one kept rule", {
  rd <- nf_sql("annotate_workflow.nf", "sqlRead")
  fr <- nf_sql("annotate_workflow.nf", "sqlReadAutoFresh")
  expect_true(grepl(auto_kept_sql("a"), rd, fixed = TRUE))
  expect_true(grepl(auto_kept_sql("a"), fr, fixed = TRUE))
  expect_true(grepl(auto_kept_sql("a2"), fr, fixed = TRUE))
})

test_that("lock writes the choice explicitly; the run and the app then agree", {
  con <- ka_db(list(ALL = c(1, 1, 1), X3 = c(1, 1, 2), CH = c(1, 1, 2)), keep = list(X3 = 1:2))
  expect_equal(ka_keep(con, "ALL"), c(1, 1, 1))
  expect_equal(ka_keep(con, "X3"), c(1, 1, 0))
  expect_true(all(is.na(ka_keep(con, "CH"))))
  r <- DBI::dbGetQuery(con, nf_sql("annotate_workflow.nf", "sqlRead"))
  for (id in c("ALL", "X3")) {
    s <- auto_candidates_summary(con, id, annotated = TRUE)
    expect_setequal(s$path, ka_paths(r, id))
  }
  expect_equal(auto_left_out(con, "X3"), 3L)
  expect_length(auto_left_out(con, "ALL"), 0L)
})

test_that("Annotate row: folded count and note use kept methods only", {
  con <- ka_db(list(X3 = c(1, 1, 2), S6 = rep(1, 6)), keep = list(X3 = 1:2, S6 = c(1L, 2L, 4L, 6L)),
               annotated = TRUE)
  f <- ka_fold(con)
  x <- f[f$ID == "X3", ]
  expect_equal(nrow(x), 1L)
  expect_equal(x$auto_n, 2L)
  expect_equal(x$annotate_notes, "Multi: 2 results, pick one")
  expect_equal(f$annotate_notes[f$ID == "S6"], "Multi: 4 results, pick one")
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 3 WHERE ID = 'S6' AND path = 201")
  f <- ka_fold(con)
  expect_equal(f$annotate_notes[f$ID == "S6"], "Multi: 3 of 4 results annotated, pick one")
  expect_equal(annotate_row_units(con, x)$path, c(101L, 201L))
  ex <- annotate_expand_units(con, data.frame(ID = "X3", path = NA_integer_, scaffold = NA_integer_, annotate_switch = 1))
  expect_equal(ex$path, c(101L, 201L))
})

test_that("Update counts only kept methods' contigs", {
  con <- ka_db(list(T3 = c(1, 1, 1)), keep = list(T3 = c(1L, 3L)))
  expect_equal(annotate_queued_ids(con), c("T3", "T3"))
})

ka_cross_db <- function(env = parent.frame()) {
  con <- ka_db(list(T3 = c(1, 1, 1)), keep = list(T3 = 1:2), annotated = TRUE, env = env)
  s <- strrep("ACGT", 1500)
  DBI::dbExecute(con, "UPDATE assemblies SET sequence = ?, length = 6000", params = list(s))
  DBI::dbExecute(con, "UPDATE annotations SET type = CASE gene WHEN 'rrnL' THEN 'rRNA' ELSE 'PCG' END, translation = 'MKL'")
  for (p in list(c(101, 201), c(101, 301), c(201, 301))) {
    DBI::dbExecute(con, "INSERT INTO auto_cross VALUES ('T3', ?, 1, ?, 1, 1, 6000, 6000, 1, 6000, 1, 6000, '+',
                         6000, ':5999*ag', NULL)", params = list(p[1], p[2]))
  }
  if (!DBI::dbExistsTable(con, "blast_ref_sequences")) {
    DBI::dbExecute(con, "CREATE TABLE blast_ref_sequences (accession TEXT, sequence TEXT)")
  }
  DBI::dbExecute(con, "INSERT INTO blast_ref_sequences (accession, sequence) VALUES ('R1', ?)", params = list(s))
  for (p in c(101, 201, 301)) {
    DBI::dbExecute(con, "INSERT INTO blast_ref_alignment (ID, path, scaffold, accession, aligned_sample, aligned_ref,
                         rotation, ref_length, strand, sample_rotation) VALUES ('T3', ?, 1, 'R1', ?, ?, 0, 6000, '+', 0)",
                   params = list(p, s, s))
  }
  con
}

test_that("annotated window: summary, comparisons, both viewers and the gene table never hold a left-out method", {
  con <- ka_cross_db()
  m3 <- opts_shown("m3", DBI::dbGetQuery(con, "SELECT assembler FROM assemble_opts WHERE assemble_opts = 'm3'")$assembler)
  s0 <- auto_candidates_summary(con, "T3")
  expect_setequal(s0$set, c("m1", "m2", "m3"))
  expect_true(any(grepl(m3, s0$cross, fixed = TRUE)))
  s <- auto_candidates_summary(con, "T3", annotated = TRUE)
  expect_setequal(s$set, c("m1", "m2"))
  expect_false(301L %in% attr(s, "units")$path)
  expect_false(any(grepl(m3, s$cross, fixed = TRUE)))
  u <- attr(s, "units")
  shown <- data.frame(set = u$set, path = u$path, scaffold = u$scaffold)
  p <- auto_cross_payload(con, "T3", shown, annotated = TRUE)
  expect_setequal(vapply(p$rows, `[[`, "", "key"), c("101.1", "201.1"))
  expect_false(any(grepl(m3, unlist(lapply(p$rows, `[[`, "label")), fixed = TRUE)))
  expect_false(any(grepl(m3, c(p$diffs$has, p$diffs$lacks), fixed = TRUE)))
  r <- auto_ref_payload(con, "T3", shown, "R1", annotated = TRUE)
  expect_setequal(vapply(r$rows, `[[`, "", "key"), c("ref", "101.1", "201.1"))
  expect_match(names(auto_ref_refs(con, "T3", shown)), "2 of 2 contigs aligned", fixed = TRUE)
  t <- auto_gene_table_data(con, "T3", s)
  expect_true(all(c("m1", "m2") %in% names(t)))
  expect_false(any(grepl("^m3", names(t))))
})

test_that("choice changed from 3 kept to 2 after an annotation run: no trace of the third in Annotate", {
  con <- ka_db(list(T3 = c(1, 1, 1)), annotated = TRUE)
  expect_equal(ka_fold(con)$annotate_notes, "Multi: 3 results, pick one")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 0")
  auto_set_keep(con, "T3", c(1L, 3L))
  auto_lock_keep(con, "T3")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
  f <- ka_fold(con)
  expect_equal(f$auto_n, 2L)
  expect_equal(f$annotate_notes, "Multi: 2 results, pick one")
  expect_false(201L %in% fetch_annotate_units(ka_ses(con))$path)
  expect_equal(annotate_row_units(con, f)$path, c(101L, 301L))
  expect_setequal(auto_candidates_summary(con, "T3", annotated = TRUE)$set, c("m1", "m3"))
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 1")
  expect_equal(ka_paths(DBI::dbGetQuery(con, nf_sql("annotate_workflow.nf", "sqlRead")), "T3"), c(101L, 301L))
  expect_equal(annotate_queued_ids(con), c("T3", "T3"))
  # the old records are kept (filtered), so unlocking and keeping it again brings them back
  expect_equal(DBI::dbGetQuery(con, "SELECT COUNT(*) FROM annotations WHERE ID = 'T3' AND path = 201")[[1]], 3L)
})

test_that("a left-out method cannot be picked from Annotate; a kept one can, and undo keeps it left out", {
  con <- ka_db(list(T3 = c(1, 1, 1)), keep = list(T3 = 1:2), annotated = TRUE)
  dir <- withr::local_tempdir()
  expect_error(auto_pick_candidate(con, dir, "T3", "m3", allow_locked = TRUE), "left out of annotation")
  expect_equal(DBI::dbGetQuery(con, "SELECT auto_pick FROM assemble WHERE ID = 'T3'")$auto_pick, NA_character_)
  auto_pick_candidate(con, dir, "T3", "m1", allow_locked = TRUE)
  expect_true(all(is.na(ka_keep(con, "T3"))))
  auto_unpick(con, "T3", allow_locked = TRUE)
  expect_equal(ka_keep(con, "T3"), c(1, 1, 0))
  expect_equal(ka_fold(con)$auto_n, 2L)
})

ka_lock <- function(shapes, keep = list(), fail = FALSE, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  auto_carry_db(dir, shapes)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(dir, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  for (id in names(keep)) auto_set_keep(con, id, keep[[id]])
  out <- file.path(dir, "out")
  a <- DBI::dbGetQuery(con, "SELECT ID, path FROM assemblies WHERE path > 0")
  for (i in seq_len(nrow(a))) {
    d <- file.path(out, a$ID[i], "assemble", paste0("m", a$path[i] %/% 100))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    writeLines(">x", file.path(d, paste0(a$ID[i], "_assembly_", a$path[i], ".fasta")))
  }
  said <- character(0)
  testthat::local_mocked_bindings(
    mp_alert = function(title, text = NULL, ...) said <<- c(said, paste(title, as.character(text))),
    mp_toast = function(text, ...) said <<- c(said, text), trigger = function(...) invisible(), .env = env
  )
  ses <- list(userData = list(con = con, dir_out = out), ns = identity)
  rv <- new.env()
  rv$data <- DBI::dbGetQuery(con, "SELECT ID, assemble_lock, join_switch, time_stamp FROM assemble ORDER BY ID")
  if (fail) testthat::local_mocked_bindings(apply_assemble_lock = function(...) stop("lock write failed"))
  err <- tryCatch({
    assemble_lock_begin(rv, seq_len(nrow(rv$data)), session = ses)
    NULL
  }, error = conditionMessage)
  list(con = con, said = said, err = err, locked = DBI::dbGetQuery(con, "SELECT ID FROM assemble WHERE assemble_lock = 1")$ID)
}

test_that("Lock button: writes keep for every method of locked samples, toast counts kept methods only", {
  r <- ka_lock(list(ALL = c(1, 1, 1), X3 = c(1, 1, 2), CH = c(1, 1, 2)), keep = list(X3 = 1:2))
  expect_setequal(r$locked, c("ALL", "X3"))
  expect_equal(ka_keep(r$con, "ALL"), c(1, 1, 1))
  expect_equal(ka_keep(r$con, "X3"), c(1, 1, 0))
  expect_true(all(is.na(ka_keep(r$con, "CH"))))
  expect_equal(r$said[1], paste("Choose methods to keep",
                                "Not locked: CH. Open Compare and pick and choose which methods to keep for annotation."))
  expect_equal(r$said[2], paste("2 samples locked - 5 assemblies will be annotated on the next update.",
                                "2 multi-method samples went to Annotate with 5 kept results; compare and pick there."))
})

test_that("lock refusal titles fit the reason", {
  r <- ka_lock(list(ONE = c(1, 2, 0)))
  expect_match(r$said[1], "^Pick a result first Not locked: ONE")
  r <- ka_lock(list(ONE = c(1, 2, 0), FEW = c(1, 1, 2)), keep = list(FEW = 1L))
  expect_match(r$said[1], "^Pick a result or choose methods to keep Not locked: ONE")
})

test_that("the keep tick-box table shows every method on one page", {
  con <- ka_db(list(S = rep(1, 3)))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 0")
  s <- auto_candidates_summary(con, "S")
  w <- auto_compare_table(s, keep = auto_keep_state(con, "S"), session = list(ns = shiny::NS("x")))
  expect_false(w$x$tag$attribs$pagination)
  w0 <- auto_compare_table(s, session = list(ns = shiny::NS("x")))
  expect_false(isFALSE(w0$x$tag$attribs$pagination))
})

test_that("the failed-marking writer is never served from the resume cache", {
  p <- sub("(?s)^.*\nprocess write_failed_units \\{(.*?)\n\\}\\s*$", "\\1",
           paste(readLines(app_sys("nextflow", "modules", "validate.nf"), warn = FALSE), collapse = "\n"), perl = TRUE)
  expect_match(p, "cache false", fixed = TRUE)
})

test_that("Files on disk: the annotated window drops a left-out method's folder, the Assemble window keeps it", {
  d <- withr::local_tempdir()
  auto_carry_db(d, list(T3 = c(1, 1, 1)))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con))
  auto_set_keep(con, "T3", 1:2)
  auto_lock_keep(con, "T3")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
  out <- file.path(d, "out")
  for (s in c("m1", "m2", "m3")) {
    dir.create(file.path(out, "T3", "assemble", s), recursive = TRUE)
    writeLines(">x", file.path(out, "T3", "assemble", s, "T3_assembly_101.fasta"))
  }
  m3 <- opts_shown("m3", DBI::dbGetQuery(con, "SELECT assembler FROM assemble_opts WHERE assemble_opts = 'm3'")$assembler)
  panel <- function(annotated) {
    html <- NULL
    ms <- shiny::MockShinySession$new()
    ms$userData$con <- con
    ms$userData$dir_out <- out
    testthat::local_mocked_bindings(showModal = function(...) NULL)
    srv <- function(id) shiny::moduleServer(id, function(input, output, session) {
      rv <- reactiveValues()
      open <- auto_compare_server(input, output, session, rv, annotated = annotated, on_change = function() NULL)
      observeEvent(input$go, open("T3", "Danio rerio"))
    })
    shiny::testServer(srv, args = list(id = "x"), session = ms, {
      session$setInputs(go = 1)
      html <<- output[["auto_files-panel"]]$html
    })
    as.character(html)
  }
  a <- panel(TRUE)
  expect_match(a, "/m1", fixed = TRUE)
  expect_false(grepl(m3, a, fixed = TRUE))
  expect_false(grepl("/m3", a, fixed = TRUE))
  expect_match(panel(FALSE), m3, fixed = TRUE)
})

test_that("a lock that fails leaves the choice unwritten", {
  r <- ka_lock(list(ALL = c(1, 1, 1), X3 = c(1, 1, 2)), keep = list(X3 = 1:2), fail = TRUE)
  expect_match(r$err, "lock write failed")
  expect_length(r$locked, 0L)
  expect_true(all(is.na(ka_keep(r$con, "ALL"))))
  expect_equal(ka_keep(r$con, "X3"), c(1, 1, 0))
})
