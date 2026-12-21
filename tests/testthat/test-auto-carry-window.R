rt_data <- function(w) as.data.frame(jsonlite::fromJSON(w$x$tag$attribs$data))
rt_names <- function(w) vapply(w$x$tag$attribs$columns, function(x) x$name %||% x$id, "")
ses <- list(ns = shiny::NS("x"))
annot_cols <- c("pcg", "trna", "rrna", "missing", "extra", "stops", "warn")

test_that("annotated compare table puts the annotation columns right after Length", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  d0 <- rt_data(auto_compare_table(auto_candidates_summary(con, "S"), session = ses))
  d0a <- rt_data(auto_compare_table(auto_candidates_summary(con, "S", annotated = TRUE), session = ses))
  expect_equal(names(d0a), names(d0))
  expect_equal(names(d0), c("use", "set", "assembler", "shape", "paths", "scaffolds", "length_note", "blast_hit",
                            "pident", "qcovs", "lineage", "repeats", "depth", "error", "cross", "notes", "key"))
  w <- auto_compare_table(auto_candidates_summary(con, "S", annotated = TRUE), annotated = TRUE, session = ses)
  d <- rt_data(w)
  k <- match("length_note", names(d0))
  expect_equal(names(d), c(names(d0)[seq_len(k)], annot_cols, names(d0)[-seq_len(k)]))
  expect_true(all(c("PCGs", "tRNAs", "rRNAs", "Missing", "Extra", "Internal stops", "Warnings") %in% rt_names(w)))
})

test_that("failed annotation: blank annotation cells, no select button; unknown stops are blank", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 3 WHERE path = 301")
  DBI::dbExecute(con, "UPDATE annotations SET type = CASE gene WHEN 'rrnL' THEN 'rRNA' ELSE 'PCG' END")
  s <- auto_candidates_summary(con, "S", annotated = TRUE)
  d <- rt_data(auto_compare_table(s, annotated = TRUE, session = ses))
  f <- d$key == "m3"
  expect_true(all(is.na(unlist(d[f, annot_cols]))))
  expect_equal(d$use[f], "<span class='text-muted'>Annotation failed</span>")
  expect_match(d$use[!f], "Select this method")
  # fixture genes carry no translation, so internal stops are unknown, not 0
  expect_true(all(is.na(d$stops)))
  expect_equal(d$pcg[!f], c(2L, 2L))
  expect_equal(d$rrna[!f], c(1L, 1L))
})

test_that("a waiting method (state 1) reads Not annotated, a failed one (state 3) Annotation failed; neither can be selected", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 1 WHERE path = 201")
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 3 WHERE path = 301")
  d <- rt_data(auto_compare_table(auto_candidates_summary(con, "S", annotated = TRUE), annotated = TRUE, session = ses))
  f <- d$key %in% c("m2", "m3")
  expect_equal(d$use[match(c("m2", "m3"), d$key)], c("<span class='text-muted'>Not annotated</span>",
                                                     "<span class='text-muted'>Annotation failed</span>"))
  expect_true(all(is.na(unlist(d[f, annot_cols]))))
  expect_match(d$use[!f], "Select this method")
  d0 <- rt_data(auto_compare_table(auto_candidates_summary(con, "S"), session = ses))
  expect_equal(sum(grepl("Select this method", d0$use)), 3L)
})

test_that("missing, extra and stops name the genes when three or fewer, else count; worse cells tinted", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE annotate SET missing = 'ND1;ND2' WHERE path = 101")
  DBI::dbExecute(con, "UPDATE annotate SET missing = 'ND1;ND2;ND3;ND4', extra = 'ORF1' WHERE path = 201")
  DBI::dbExecute(con, "UPDATE annotations SET type = 'PCG', translation = 'MK*L' WHERE gene = 'COX1' AND path = 201")
  DBI::dbExecute(con, "UPDATE annotations SET type = 'PCG', translation = 'MKL' WHERE gene = 'COX1' AND path = 101")
  s <- auto_candidates_summary(con, "S", annotated = TRUE)
  w <- auto_compare_table(s, annotated = TRUE, session = ses)
  d <- rt_data(w)
  m1 <- d$key == "m1"
  expect_equal(d$missing[m1], "ND1, ND2")
  expect_equal(d$missing[!m1], "4")
  expect_equal(d$extra[m1], "0")
  expect_equal(d$extra[!m1], "ORF1")
  expect_equal(d$stops[m1], "0")
  expect_equal(d$stops[!m1], "COX1")
  html <- as.character(htmltools::as.tags(w))
  expect_equal(lengths(regmatches(html, gregexpr("mp-cell-caution", html))), 3L)
})

test_that("compare window intro and annotated slot", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE)
  s <- auto_candidates_summary(con, "S", annotated = TRUE)
  testthat::local_mocked_bindings(showModal = function(ui, ...) ui)
  html <- function(a) as.character(shiny::withReactiveDomain(ses, auto_compare_modal(s, "S", annotated = a, session = ses)))
  expect_match(html(TRUE), "Review each method's assembly and annotation, then select one to keep for editing and export.",
               fixed = TRUE)
  expect_match(html(FALSE), "Review results of different assembly methods, select one to use for annotation and export.",
               fixed = TRUE)
})

test_that("annotated window picks and undoes on a locked sample, then refreshes", {
  d <- withr::local_tempdir()
  con <- auto_carry_db(d, list(S = c(1, 1)), annotated = TRUE)
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- con
  ms$userData$dir_out <- file.path(d, "out")
  said <- character(0)
  testthat::local_mocked_bindings(
    showModal = function(...) NULL, removeModal = function(...) NULL,
    mp_confirm = function(id, title, text, ...) said <<- c(said, text),
    mp_alert = function(title, text, ...) said <<- c(said, paste(title, text)),
    mp_toast = function(text, ...) said <<- c(said, text)
  )
  n <- 0L
  srv <- function(id) shiny::moduleServer(id, function(input, output, session) {
    rv <- reactiveValues()
    open <- auto_compare_server(input, output, session, rv, annotated = TRUE, on_change = function() n <<- n + 1L)
    observeEvent(input$go, open("S", "Danio rerio"))
  })
  q <- function(sql) DBI::dbGetQuery(con, sql)
  shiny::testServer(srv, args = list(id = "annotate"), session = ms, {
    session$setInputs(go = 1)
    expect_true(all(c("pcg", "missing") %in% names(rv$auto_cmp)))
    session$setInputs(auto_use = "m2")
    expect_equal(tail(said, 1), "Keep the result of 'GetOrganelle-m2' for S? The other results and their annotations are removed. You can undo this.")
    session$setInputs(auto_use_confirm = TRUE)
    expect_equal(q("SELECT auto_pick, assemble_lock FROM assemble"), data.frame(auto_pick = "m2", assemble_lock = 1L))
    expect_equal(n, 1L)
    expect_equal(q("SELECT COUNT(*) AS n FROM annotate")$n, 1L)
    session$setInputs(auto_undo = "S")
    expect_match(tail(said, 1), "Bring back all multi-method results of S")
    session$setInputs(auto_undo_confirm = TRUE)
    expect_true(is.na(q("SELECT auto_pick FROM assemble")$auto_pick))
    expect_equal(q("SELECT COUNT(*) AS n FROM annotate")$n, 2L)
    expect_equal(n, 2L)
  })
})
