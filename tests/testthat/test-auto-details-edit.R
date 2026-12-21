# Ignoring contigs and settling paths per method in the assembly details window

de_db <- function(shapes, paths = list(), env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  auto_carry_db(d, shapes, paths = paths)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  DBI::dbExecute(con, "UPDATE assemblies SET length = 1000 * scaffold + path, time_stamp = 1000 WHERE path > 0")
  out <- file.path(d, "out")
  a <- DBI::dbGetQuery(con, "SELECT DISTINCT a.ID, a.path, b.auto_set FROM assemblies a JOIN assemble b ON a.ID = b.ID
                             WHERE a.path > 0")
  for (i in seq_len(nrow(a))) {
    for (s in c(a$auto_set[i], paste0("m", a$path[i] %/% 100))) {
      dir.create(file.path(out, a$ID[i], "assemble", s), recursive = TRUE, showWarnings = FALSE)
    }
  }
  list(con = con, out = out)
}

# Fresh checks for every contig, and a comparison row for every pair of contigs of different methods
de_saved <- function(con, id) {
  a <- DBI::dbGetQuery(con, "SELECT path, scaffold FROM assemblies WHERE ID = ? AND path > 0 ORDER BY path, scaffold",
                       params = list(id))
  DBI::dbAppendTable(con, "auto_checks", data.frame(
    ID = id, path = a$path, scaffold = a$scaffold, accession = "ACC1", ref_length = 16000L, ref_complete = 1L,
    repeat_max = 0L, repeat_blocks = "", repeat_spike = 0, depth_cv = 0.1, error_mean = 0.001, time_stamp = 1000L))
  pr <- which(outer(a$path %/% 100, a$path %/% 100, "<"), arr.ind = TRUE)
  DBI::dbAppendTable(con, "auto_cross", data.frame(
    ID = id, path_a = a$path[pr[, 1]], scaffold_a = a$scaffold[pr[, 1]], path_b = a$path[pr[, 2]],
    scaffold_b = a$scaffold[pr[, 2]], block = 1L, len_a = 4L, len_b = 4L, a_start = 1L, a_end = 4L, b_start = 1L,
    b_end = 4L, strand = "+", matches = 4L, cs = ":4", time_stamp = 1000L))
}

de_asm <- function(con, id) {
  DBI::dbGetQuery(con, "SELECT * FROM assemblies WHERE ID = ? ORDER BY path, scaffold", params = list(id))
}
de_one <- function(con, tab, id) {
  DBI::dbGetQuery(con, paste("SELECT * FROM", tab, "WHERE ID = ? ORDER BY 1, 2, 3"), params = list(id))
}
de_row <- function(s, set) s[s$set == set, , drop = FALSE]
de_rt <- function(w) as.data.frame(jsonlite::fromJSON(w$x$tag$attribs$data))
de_ses <- list(ns = shiny::NS("x"))

de_server <- function(con) {
  data <- DBI::dbGetQuery(con, "SELECT * FROM assemble")
  data$Taxon <- "Danio rerio"
  function(id) shiny::moduleServer(id, function(input, output, session) {
    gargoyle::init("refresh_assemble")
    rv <- reactiveValues(data = data, updating = NULL)
    open <- auto_compare_server(input, output, session, rv, annotated = FALSE, on_change = function() NULL)
    observeEvent(input$go, open(input$go_id, "Danio rerio"))
    assembly_coverage_details_server("coverage_details", rv)
  })
}

# Runs `code` inside the comparison window of `id` with the details module; tog(path, scaffold)
# clicks that contig's Ignore toggle in the open details window
de_mocks <- function(st, env = parent.frame()) {
  testthat::local_mocked_bindings(
    showModal = function(ui, ...) st$shown <- c(st$shown, as.character(ui)),
    removeModal = function(...) NULL,
    mp_alert = function(title, text = NULL, ...) st$said <- c(st$said, paste(title, as.character(text))),
    mp_toast = function(text, ...) st$said <- c(st$said, text),
    maptoref_viewer_server = function(...) NULL, .env = env
  )
}
de_session <- function(db) {
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- db$con
  ms$userData$dir_out <- db$out
  ms
}

test_that("3 methods: ignoring 3 of 4 contigs of method 2 acts on method 2 only and makes it keepable", {
  db <- de_db(list(T3 = c(1, 4, 1)))
  con <- db$con
  de_saved(con, "T3")
  asm0 <- de_asm(con, "T3")
  asmb0 <- de_one(con, "assemble", "T3")
  ann0 <- de_one(con, "annotate", "T3")
  s0 <- auto_candidates_summary(con, "T3")
  expect_equal(de_row(s0, "m2")$pieces, 4L)
  expect_equal(auto_can_keep(con, "T3")$reason[2], "4 contigs, cannot be kept yet")
  st <- new.env()
  de_mocks(st)
  shiny::testServer(de_server(con), args = list(id = "a"), session = de_session(db), {
    tog <- function(p, k) {
      session$setInputs(`coverage_details-ignore` = NULL)
      session$setInputs(`coverage_details-ignore` = which(rv$focal_assembly$path == p & rv$focal_assembly$scaffold == k))
    }
    session$setInputs(go_id = "T3", go = 1)
    session$setInputs(auto_details = 2)
    expect_false(grepl("View only", jsonlite::toJSON(output[["coverage_details-table"]]), fixed = TRUE))
    for (k in 2:4) tog(201, k)
    expect_equal(rv$focal_assembly$ignore, c(0, 1, 1, 1))
    expect_match(tail(st$said, 1), "^Contig 4 ignored\\.$")
    asm <- de_asm(con, "T3")
    other <- asm$path %/% 100 != 2
    expect_identical(asm[other, ], asm0[other, ])
    expect_equal(asm$ignore[!other], c(0L, 1L, 1L, 1L))
    expect_true(all(asm$time_stamp[!other] > 1000))
    expect_identical(de_one(con, "assemble", "T3"), asmb0)
    expect_identical(de_one(con, "annotate", "T3"), ann0)
    expect_true(all(auto_can_keep(con, "T3")$can_keep))
    s <- auto_candidates_summary(con, "T3")
    expect_equal(de_row(s, "m2")$pieces, 1L)
    expect_equal(de_row(s, "m2")$paths, 1L)
    expect_equal(de_row(s, "m2")$lengths, "1201")
    expect_equal(de_row(s, "m2")$length_note, "1,201 (-92.5%)")
    expect_false(grepl("(^|; )in 4 contigs", de_row(s, "m2")$notes))
    expect_match(de_row(s, "m2")$notes, "Assembly is in 4 contigs; only 1 is long enough to keep\\.$")
    expect_false(is.na(de_row(s, "m2")$rank))
    cols <- c("set", "pieces", "lengths", "length_note")
    expect_equal(as.list(s[s$set != "m2", cols]), as.list(s0[match(s$set[s$set != "m2"], s0$set), cols]))
    # checks of the remaining contig carried forward, comparisons of method 2 stale
    u <- attr(s, "units")
    expect_equal(u$accession[u$path == 201 & u$scaffold == 1], "ACC1")
    b <- auto_cross_blocks(con, "T3")
    expect_equal(unique(paste(b$path_a, b$path_b)), "101 301")
    expect_true(is.na(de_row(s, "m2")$cross))
    expect_false(is.na(de_row(s, "m1")$cross))
    expect_false(grepl("m2", de_row(s, "m1")$cross))
    p <- auto_cross_payload(con, "T3", data.frame(set = c("m1", "m2", "m3"), path = c(101, 201, 301), scaffold = 1))
    expect_equal(p$rows[[2]]$note, "comparison not available until the sample is run again")
    expect_false(p$rows[[2]]$placed)
    expect_null(p$rows[[1]]$note)
    # back to the comparison: method 2's tick box is enabled
    session$setInputs(`coverage_details-close_modal` = 1)
    expect_match(tail(st$shown, 1), "Compare and pick: T3", fixed = TRUE)
    d <- de_rt(auto_compare_table(rv$auto_cmp, keep = rv$auto_keep, session = de_ses))
    expect_false(grepl("disabled", d$keep[d$key == "m2"]))
    # un-ignore restores
    session$setInputs(auto_details = NULL)
    session$setInputs(auto_details = 2)
    for (k in 2:4) tog(201, k)
    expect_equal(auto_can_keep(con, "T3")$reason[2], "4 contigs, cannot be kept yet")
    expect_equal(de_row(auto_candidates_summary(con, "T3"), "m2")$pieces, 4L)
    # every contig ignored: no result, cannot be kept or selected, still open for editing
    for (k in 1:4) tog(201, k)
    s <- auto_candidates_summary(con, "T3")
    expect_equal(de_row(s, "m2")$status, "no result")
    expect_equal(de_row(s, "m2")$notes, "Every contig is ignored.")
    expect_true(is.na(de_row(s, "m2")$rank))
    expect_equal(auto_can_keep(con, "T3")$reason[2], "no result")
    d <- de_rt(auto_compare_table(s, keep = auto_keep_state(con, "T3"), session = de_ses))
    expect_true(is.na(d$use[d$key == "m2"]))
    expect_match(d$details[d$key == "m2"], "auto_details", fixed = TRUE)
    expect_error(auto_pick_candidate(con, db$out, "T3", "m2"), "cannot be picked")
  })
})

test_that("choosing one of two paths in a method makes it keepable", {
  db <- de_db(list(P3 = c(1, 1, 1)), paths = list(P3 = c(1, 2, 1)))
  con <- db$con
  expect_equal(auto_can_keep(con, "P3")$reason[2], "2 paths, cannot be kept yet")
  expect_match(de_row(auto_candidates_summary(con, "P3"), "m2")$notes,
               "Assembler found 2 alternative versions of the genome (paths). Review and keep one.", fixed = TRUE)
  st <- new.env()
  de_mocks(st)
  shiny::testServer(de_server(con), args = list(id = "a"), session = de_session(db), {
    session$setInputs(go_id = "P3", go = 1)
    session$setInputs(auto_details = 2)
    session$setInputs(`coverage_details-ignore` = which(rv$focal_assembly$path == 202))
    expect_match(tail(st$said, 1), "^Path 2 contig 1 ignored\\.$")
  })
  expect_true(all(auto_can_keep(con, "P3")$can_keep))
  s <- auto_candidates_summary(con, "P3")
  expect_equal(de_row(s, "m2")$paths, 1L)
  expect_equal(de_row(s, "m2")$path, 201L)
  expect_false(grepl("Assembler found", de_row(s, "m2")$notes, fixed = TRUE))
})

de_lock <- function(db, ids, env = parent.frame()) {
  said <- character(0)
  testthat::local_mocked_bindings(
    mp_alert = function(title, text = NULL, ...) said <<- c(said, paste(title, as.character(text))),
    mp_toast = function(text, ...) said <<- c(said, text), trigger = function(...) invisible()
  )
  for (id in ids) {
    a <- DBI::dbGetQuery(db$con, "SELECT path FROM assemblies WHERE ID = ? AND path > 0", params = list(id))
    for (p in unique(a$path)) {
      writeLines(">x", file.path(db$out, id, "assemble", paste0("m", p %/% 100), paste0(id, "_assembly_", p, ".fasta")))
    }
  }
  rv <- new.env()
  rv$data <- DBI::dbGetQuery(db$con, "SELECT ID, assemble_lock, join_switch, time_stamp FROM assemble ORDER BY ID")
  assemble_lock_begin(rv, match(ids, rv$data$ID), session = list(userData = list(con = db$con, dir_out = db$out),
                                                                   ns = identity))
  said
}
de_keep <- function(con, id) {
  DBI::dbGetQuery(con, "SELECT keep FROM auto_candidates WHERE ID = ? ORDER BY block", params = list(id))$keep
}

test_that("all-single sample locked, unlocked, one method made fragmented by un-ignore: choice cleared, relock refused", {
  db <- de_db(list(K3 = c(1, 1, 1)))
  con <- db$con
  # method 3 has a short contig the run ignored (no annotate row)
  DBI::dbExecute(con, "INSERT INTO assemblies (ID, path, scaffold, topology, length, ignore, depth, sequence, time_stamp)
                       VALUES ('K3', 301, 2, 'linear', 300, 1, '10 10', 'ACGT', 1000)")
  said <- de_lock(db, "K3")
  expect_match(said[1], "1 sample locked")
  expect_equal(de_keep(con, "K3"), c(1, 1, 1))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 0 WHERE ID = 'K3'")
  st <- new.env()
  de_mocks(st)
  shiny::testServer(de_server(con), args = list(id = "a"), session = de_session(db), {
    session$setInputs(go_id = "K3", go = 1)
    expect_match(as.character(output$auto_keep_ui$html), "Kept for annotation: 3 of 3 methods")
    session$setInputs(auto_details = 3)
    session$setInputs(`coverage_details-ignore` = which(rv$focal_assembly$scaffold == 2))
    expect_match(tail(st$said, 1), "Contig 2 included. The saved choice of methods to keep was cleared. Choose and save it again.",
                 fixed = TRUE)
    expect_true(all(is.na(de_keep(con, "K3"))))
    expect_equal(DBI::dbGetQuery(con, "SELECT COUNT(*) FROM annotate WHERE ID = 'K3' AND path = 301 AND scaffold = 2")[[1]], 1L)
    session$setInputs(`coverage_details-close_modal` = 1)
    expect_match(as.character(output$auto_keep_ui$html),
                 "Choice cleared by an edit in the details window. Choose and save it again.", fixed = TRUE)
    session$setInputs(auto_keep_save = "1,2")
    expect_match(as.character(output$auto_keep_ui$html), "Kept for annotation: 2 of 3 methods")
    DBI::dbExecute(con, "UPDATE auto_candidates SET keep = NULL WHERE ID = 'K3'")
  })
  said <- de_lock(db, "K3")
  expect_equal(said[1], paste("Choose methods to keep",
                              "Not locked: K3. Open Compare and pick and choose which methods to keep for annotation."))
  expect_equal(DBI::dbGetQuery(con, "SELECT assemble_lock FROM assemble WHERE ID = 'K3'")$assemble_lock, 0L)
})

test_that("an edit that changes no method's keepability keeps the saved choice; one that does clears it", {
  db <- de_db(list(C3 = c(1, 1, 3)))
  con <- db$con
  auto_set_keep(con, "C3", 1:2)
  st <- new.env()
  de_mocks(st)
  shiny::testServer(de_server(con), args = list(id = "a"), session = de_session(db), {
    session$setInputs(go_id = "C3", go = 1)
    session$setInputs(auto_details = 3)
    session$setInputs(`coverage_details-ignore` = 3)
    expect_equal(de_keep(con, "C3"), c(1, 1, 0))
    expect_match(tail(st$said, 1), "^Contig 3 ignored\\.$")
    session$setInputs(`coverage_details-ignore` = 2)
    expect_true(all(is.na(de_keep(con, "C3"))))
    session$setInputs(`coverage_details-close_modal` = 1)
    expect_match(as.character(output$auto_keep_ui$html), "Choice cleared", fixed = TRUE)
    # a ticked method reduced to one contig starts ticked again
    expect_equal(rv$auto_keep$methods$ticked, c(TRUE, TRUE, TRUE))
  })
})

test_that("edits are refused when the sample was locked or picked behind the window", {
  db <- de_db(list(L3 = c(1, 2, 1)))
  con <- db$con
  st <- new.env()
  de_mocks(st)
  shiny::testServer(de_server(con), args = list(id = "a"), session = de_session(db), {
    session$setInputs(go_id = "L3", go = 1)
    session$setInputs(auto_details = 2)
    DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'L3'")
    session$setInputs(`coverage_details-ignore` = 2)
    expect_equal(de_asm(con, "L3")$ignore, c(0L, 0L, 0L, 0L))
    DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 0, auto_pick = 'm1' WHERE ID = 'L3'")
    session$setInputs(`coverage_details-ignore` = 1)
    expect_equal(de_asm(con, "L3")$ignore, c(0L, 0L, 0L, 0L))
  })
})

test_that("5 methods: an edit of method 4 leaves the other four and their comparisons alone", {
  db <- de_db(list(F5 = c(1, 3, 1, 2, 1)))
  con <- db$con
  de_saved(con, "F5")
  asm0 <- de_asm(con, "F5")
  s0 <- auto_candidates_summary(con, "F5")
  st <- new.env()
  de_mocks(st)
  shiny::testServer(de_server(con), args = list(id = "a"), session = de_session(db), {
    session$setInputs(go_id = "F5", go = 1)
    session$setInputs(auto_details = 4)
    expect_equal(rv$focal_assembly$path, c(401, 401))
    session$setInputs(`coverage_details-ignore` = 2)
  })
  asm <- de_asm(con, "F5")
  other <- asm$path %/% 100 != 4
  expect_identical(asm[other, ], asm0[other, ])
  expect_equal(auto_can_keep(con, "F5")$can_keep, c(TRUE, FALSE, TRUE, TRUE, TRUE))
  s <- auto_candidates_summary(con, "F5")
  expect_equal(de_row(s, "m4")$pieces, 1L)
  expect_equal(sum(!is.na(s$rank)), 5L)
  expect_identical(s[s$set == "m2", c("pieces", "lengths", "length_note")], s0[s0$set == "m2", c("pieces", "lengths", "length_note")])
  b <- auto_cross_blocks(con, "F5")
  expect_false(any(c(b$path_a, b$path_b) %/% 100 == 4))
  expect_true(all(c(1, 2, 3, 5) %in% (c(b$path_a, b$path_b) %/% 100)))
})

test_that("pick after ignore keeps the flags; undo restores every method's flags", {
  db <- de_db(list(U3 = c(1, 3, 2)))
  con <- db$con
  DBI::dbExecute(con, "UPDATE assemblies SET ignore = 1 WHERE ID = 'U3' AND path IN (201, 301) AND scaffold > 1")
  asm0 <- de_asm(con, "U3")
  auto_pick_candidate(con, db$out, "U3", "m2")
  asm <- de_asm(con, "U3")
  expect_equal(asm$path, c(201, 201, 201))
  expect_equal(asm$ignore, c(0L, 1L, 1L))
  a <- DBI::dbGetQuery(con, "SELECT paths, length, assemble_notes FROM assemble WHERE ID = 'U3'")
  expect_equal(a$paths, 1L)
  expect_equal(a$length, "1201")
  expect_equal(a$assemble_notes, "Assembly is in 3 contigs; only 1 is long enough to keep.")
  auto_unpick(con, "U3")
  expect_equal(as.list(de_asm(con, "U3")[names(asm0)]), as.list(asm0))
})

test_that("annotation runs only the non-ignored contigs of a kept method (real query text)", {
  db <- de_db(list(Q3 = c(1, 4, 1), R3 = c(1, 4, 1)))
  con <- db$con
  DBI::dbExecute(con, "UPDATE assemblies SET ignore = 1 WHERE path = 201 AND scaffold > 1")
  auto_lock_keep(con, c("Q3", "R3"))
  DBI::dbExecute(con, "UPDATE auto_candidates SET keep = 0 WHERE ID = 'R3' AND block = 3")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
  expect_equal(de_keep(con, "Q3"), c(1, 1, 1))
  r <- DBI::dbGetQuery(con, nf_sql("annotate_workflow.nf", "sqlRead"))
  expect_equal(sort(paste(r$path, r$scaffold)[r$ID == "Q3"]), c("101 1", "201 1", "301 1"))
  expect_equal(sort(paste(r$path, r$scaffold)[r$ID == "R3"]), c("101 1", "201 1"))
  f <- DBI::dbGetQuery(con, nf_sql("annotate_workflow.nf", "sqlReadAutoFresh"))
  expect_equal(unique(f$n_units[f$ID == "Q3"]), 3L)
})

test_that("the ordinary Details click in the Assemble module resets method mode and the return flag", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  shown <- character(0)
  testthat::local_mocked_bindings(showModal = function(ui, ...) shown <<- c(shown, as.character(ui)),
                                  maptoref_viewer_server = function(...) NULL)
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- f$con
  ms$userData$dir_out <- f$out
  shiny::testServer(assemble_server, args = list(id = "a"), session = ms, {
    session$flushReact()
    rv$details_method <- list(block = 2L, name = "MitoFinder-mf")
    session$userData$compare_return <- TRUE
    session$setInputs(details = which(rv$data$ID == "S1"))
    expect_null(rv$details_method)
    expect_false(isTRUE(session$userData$compare_return))
    expect_match(tail(shown, 1), "Assembly details: S1", fixed = TRUE)
  })
})
