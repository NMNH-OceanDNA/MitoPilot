# Search GenBank again: details window line and button, queued tag, Update window gate

bra_db <- function(lock = 0L, run_blast = 1L, env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(d))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 2, assemble_lock = ?, assemble_opts = 'default',
                       paths = 1, scaffolds = 1, assemble_notes = '', blast_accession = 'MN123456',
                       blast_species = 'Danio rerio'", params = list(lock))
  DBI::dbExecute(con, "UPDATE blast_opts SET run_blast = ?", params = list(run_blast))
  DBI::dbAppendTable(con, "assemblies", data.frame(
    ID = "S1", path = 1L, scaffold = 1L, topology = "linear", length = 16000L, length_raw = 16000L,
    ignore = 0L, depth = "10 10", sequence = "ACGT", time_stamp = 1000L))
  DBI::dbExecute(con, "DELETE FROM annotate")
  out <- file.path(d, "out")
  dir <- file.path(out, "S1", "assemble", "default")
  dir.create(dir, recursive = TRUE)
  writeLines(">x", file.path(dir, "S1_assembly_1.fasta"))
  list(con = con, out = out)
}

bra_server <- function(con) {
  data <- DBI::dbGetQuery(con, "SELECT * FROM assemble")
  function(id) shiny::moduleServer(id, function(input, output, session) {
    gargoyle::init("refresh_assemble", "update_assemble_table")
    rv <- reactiveValues(data = data, updating = NULL)
    observeEvent(input$open, {
      rv$updating <- rv$data[rv$data$ID == "S1", , drop = FALSE]
      gargoyle::trigger("coverage_modal")
    })
    assembly_coverage_details_server("coverage_details", rv)
  })
}

bra_run <- function(db, code_fn) {
  confirms <- list()
  testthat::local_mocked_bindings(
    showModal = function(...) NULL, removeModal = function(...) NULL,
    mp_alert = function(...) NULL, mp_toast = function(...) NULL,
    mp_confirm = function(id, title, text, action_label, danger = FALSE, ...) {
      confirms[[length(confirms) + 1L]] <<- list(id = id, title = title, action = action_label,
                                                 text = gsub("\\s+", " ", as.character(text)))
      invisible(FALSE)
    },
    maptoref_viewer_server = function(...) NULL
  )
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- db$con
  ms$userData$dir_out <- db$out
  shiny::testServer(bra_server(db$con), args = list(id = "a"), session = ms, {
    session$flushReact()
    session$setInputs(open = 1)
    line <- function() gsub("\\s+", " ", as.character(output[["coverage_details-blast_redo_ui"]]$html))
    code_fn(session, rv, line, function() confirms)
  })
}

bra_flag <- function(con) DBI::dbGetQuery(con, "SELECT blast_switch FROM assemble WHERE ID = 'S1'")$blast_switch

test_that("details window: queue a search behind the confirm, then cancel it without one", {
  db <- bra_db()
  bra_run(db, function(session, rv, line, confirms) {
    expect_match(line(), "GenBank reference: MN123456 (Danio rerio)", fixed = TRUE)
    expect_match(line(), ">Search GenBank again<", fixed = TRUE)
    expect_false(grepl("shinyjs-disabled", line(), fixed = TRUE))

    session$setInputs(`coverage_details-blast_redo` = 1)
    expect_length(confirms(), 1L)
    cf <- confirms()[[1]]
    expect_equal(cf$title, "Search GenBank again")
    expect_equal(cf$action, "Search GenBank again")
    expect_match(cf$id, "blast_redo_confirm$")
    expect_match(cf$text, "searches GenBank again for the contigs of S1", fixed = TRUE)
    expect_match(cf$text, "current GenBank reference (MN123456) is cleared.", fixed = TRUE)
    expect_true(is.na(bra_flag(db$con)))

    session$setInputs(`coverage_details-blast_redo_confirm` = TRUE)
    expect_equal(bra_flag(db$con), 1L)
    expect_equal(rv$data$blast_switch, 1L)
    expect_match(line(), "GenBank search queued. It runs on the next update.", fixed = TRUE)
    expect_match(line(), ">Cancel GenBank search<", fixed = TRUE)

    session$setInputs(`coverage_details-blast_redo` = 2)
    expect_length(confirms(), 1L)
    expect_true(is.na(bra_flag(db$con)))
    expect_true(is.na(rv$data$blast_switch))
    expect_match(line(), ">Search GenBank again<", fixed = TRUE)
  })
})

test_that("details window: a sample with no reference says so", {
  db <- bra_db()
  DBI::dbExecute(db$con, "UPDATE assemble SET blast_accession = NULL, blast_species = NULL")
  bra_run(db, function(session, rv, line, confirms) {
    expect_match(line(), "No GenBank reference.", fixed = TRUE)
    session$setInputs(`coverage_details-blast_redo` = 1)
    expect_match(confirms()[[1]]$text, "current GenBank reference is cleared.", fixed = TRUE)
  })
})

test_that("details window: a full GenBank title is shown as the species", {
  db <- bra_db()
  DBI::dbExecute(db$con, "UPDATE assemble SET blast_accession = 'NC_083028.1', blast_species =
    'Xyrichtys novacula voucher USNM:FISH:454742 mitochondrion, complete genome'")
  bra_run(db, function(session, rv, line, confirms) {
    expect_match(line(), "GenBank reference: NC_083028.1 (Xyrichtys novacula)<", fixed = TRUE)
  })
})

test_that("details window: a sample whose reference download failed has no GenBank reference", {
  db <- bra_db()
  DBI::dbExecute(db$con, "UPDATE assemble SET assemble_switch = 4")
  DBI::dbExecute(db$con, nf_sql("blast_ref_fetch_workflow.nf", "sqlWriteBlastRefFetchFailed"),
                 params = list(nf_sql("blast_ref_fetch_workflow.nf", "refFetchFailedMsg"), "MN123456", "S1"))
  bra_run(db, function(session, rv, line, confirms) {
    expect_match(line(), "No GenBank reference.", fixed = TRUE)
    expect_false(grepl("MN123456", line(), fixed = TRUE))
  })
})

test_that("details window: locked and refused samples get a disabled button and the reason", {
  db <- bra_db(lock = 1L)
  bra_run(db, function(session, rv, line, confirms) {
    expect_match(line(), "shinyjs-disabled", fixed = TRUE)
    expect_match(line(), "This sample is locked, so the pipeline will not search for it. Unlock it first.",
                 fixed = TRUE)
    session$setInputs(`coverage_details-blast_redo` = 1)
    expect_length(confirms(), 0L)
    expect_true(is.na(bra_flag(db$con)))
  })

  db <- bra_db(run_blast = 0L)
  bra_run(db, function(session, rv, line, confirms) {
    expect_match(line(), "shinyjs-disabled", fixed = TRUE)
    expect_match(line(), "BLAST is turned off in this sample's BLAST options", fixed = TRUE)
  })
})

bra_gate_db <- function(env = parent.frame()) {
  ids <- c("Q2", "Q3", "IN", "LK", "NU", "R1", "F2")
  d <- withr::local_tempdir(.local_envir = env)
  mapping <- file.path(d, "mapping.csv")
  utils::write.csv(data.frame(ID = ids, Taxon = "Danio rerio", R1 = "a.fq.gz", R2 = "b.fq.gz"),
                   mapping, row.names = FALSE)
  suppressWarnings(new_db(db_path = file.path(d, ".sqlite"), mapping_fn = mapping))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  set <- function(id, state, flag, lock = 0L) {
    DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = ?, blast_switch = ?, assemble_lock = ? WHERE ID = ?",
                   params = list(state, flag, lock, id))
  }
  set("Q2", 2L, 1L); set("Q3", 3L, 1L); set("IN", 4L, 2L); set("LK", 2L, 1L, 1L)
  set("NU", 2L, NA_integer_); set("R1", 1L, 1L); set("F2", 2L, 2L)
  con
}

test_that("assemble_search_queued_ids returns queued and interrupted searches only", {
  con <- bra_gate_db()
  expect_setequal(assemble_search_queued_ids(con), c("Q2", "Q3", "IN"))
})

test_that("the Update count line", {
  expect_null(search_count_line(c("A", "B"), character(0)))
  expect_equal(search_count_line(c("A", "B", "C"), c("A", "B")),
               "2 of these only search GenBank again; nothing is assembled again for them.")
  expect_equal(search_count_line(c("A", "B", "C"), "A"),
               "1 of these only searches GenBank again; nothing is assembled again for it.")
  expect_equal(search_count_line("A", "A"),
               "This only searches GenBank again; nothing is assembled again for it.")
  expect_equal(search_count_line(c("A", "B"), c("A", "B")),
               "All of these only search GenBank again; nothing is assembled again for them.")
})

test_that("both Update gates take a project whose only work is one queued search", {
  gate <- function(maker, srv) {
    proj <- withr::local_tempdir()
    suppressMessages(maker(path = proj, executor = "local", Rproj = FALSE))
    con <- DBI::dbConnect(RSQLite::SQLite(), file.path(proj, ".sqlite"))
    withr::defer(DBI::dbDisconnect(con))
    DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 2, assemble_lock = 0, join_switch = NULL")
    id <- DBI::dbGetQuery(con, "SELECT ID FROM assemble LIMIT 1")$ID
    DBI::dbExecute(con, "UPDATE assemble SET blast_switch = 1 WHERE ID = ?", params = list(id))
    withr::local_options(MitoPilot.db = file.path(proj, ".sqlite"))
    shown <- character(0)
    testthat::local_mocked_bindings(showModal = function(ui, ...) shown <<- c(shown, as.character(ui)))
    ms <- shiny::MockShinySession$new()
    ms$userData$con <- con
    ms$userData$mode <- "Assemble"
    gargoyle::init("run_modal", "refresh_assemble", session = ms)
    shiny::testServer(srv, args = list(id = "run"), session = ms, {
      session$flushReact()
      gargoyle::trigger("run_modal", session = ms)
      session$flushReact()
    })
    expect_length(shown, 1L)
    expect_false(grepl("nothing to update", shown))
    expect_match(shown, "Assemble: updating 1 sample", fixed = TRUE)
    expect_match(shown, "This only searches GenBank again; nothing is assembled again for it.", fixed = TRUE)
  }
  gate(function(...) new_test_project(n = 2, fetch_metadata = FALSE, ...), pipeline_server)
  gate(function(...) new_test_project_userAsmb(fetch_metadata = FALSE, ...), pipeline_server_userAsmb)
})

test_that("fetch_assemble_data tags a queued search on a finished sample only", {
  db <- bra_db()
  DBI::dbExecute(db$con, "UPDATE assemble SET blast_switch = 1")
  sess <- list(userData = list(con = db$con))
  tag <- "GenBank search queued"
  expect_match(fetch_assemble_data(sess)$shape_tags, tag, fixed = TRUE)
  expect_match(fetch_assemble_data(sess)$shape_tags, "Runs on the next update. Cancel it in the assembly details.",
               fixed = TRUE)
  DBI::dbExecute(db$con, "UPDATE assemble SET assemble_switch = 1")
  expect_false(grepl(tag, fetch_assemble_data(sess)$shape_tags, fixed = TRUE))

  u <- withr::local_tempdir()
  mapping_fn <- file.path(u, "mapping.csv")
  utils::write.csv(data.frame(ID = c("s1", "s2"), Taxon = "Danio rerio", Assembly = c("s1.fasta", "s2.fasta"),
                              Topology = "linear"), mapping_fn, row.names = FALSE)
  new_db_userAsmb(db_path = file.path(u, ".sqlite"), mapping_fn = mapping_fn, no_raw_data = TRUE)
  con2 <- DBI::dbConnect(RSQLite::SQLite(), file.path(u, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con2))
  DBI::dbExecute(con2, "UPDATE assemble SET assemble_switch = 3, blast_switch = 1 WHERE ID = 's1'")
  out <- fetch_assemble_data_userAsmb(list(userData = list(con = con2)))
  expect_equal(grepl(tag, out$shape_tags[match(c("s1", "s2"), out$ID)], fixed = TRUE), c(TRUE, FALSE))
})

test_that("details window: a sample with a cleared reference shows no earlier hits, and its join note", {
  hits <- function(db) {
    out <- NULL
    bra_run(db, function(session, rv, line, confirms) {
      out <<- list(acc = rv$focal_assembly$blast_accession, line = line())
    })
    out
  }
  db <- bra_db()
  DBI::dbExecute(db$con, "UPDATE assemblies SET blast_accession = 'MN123456', blast_species = 'Danio rerio'")
  x <- hits(db)
  expect_equal(x$acc, "MN123456")
  expect_false(grepl("Scaffold notes", x$line))
  DBI::dbExecute(db$con, "UPDATE assemble SET blast_accession = NULL, blast_switch = 2, assemble_switch = 4,
                          join_notes = 'Not joined: no reference.'")
  x <- hits(db)
  expect_true(is.na(x$acc))
  expect_match(x$line, "Scaffold notes:", fixed = TRUE)
  expect_match(x$line, ">Not joined: no reference.<", fixed = TRUE)
  expect_equal(DBI::dbGetQuery(db$con, "SELECT blast_accession FROM assemblies")$blast_accession, "MN123456")
  # a consensus keeps the hit it was built with
  DBI::dbAppendTable(db$con, "assemblies", data.frame(ID = "S1", path = c(0L, 2L), scaffold = c(0L, 1L), topology = "linear",
    length = 16000L, length_raw = 16000L, ignore = 0L, depth = "10 10", sequence = "ACGT", blast_accession = "MN123456"))
  seen <- NULL
  bra_run(db, function(session, rv, line, confirms) seen <<- as.data.frame(rv$focal_assembly))
  expect_identical(seen$blast_accession[order(seen$path)], c("MN123456", NA, NA))
})

test_that("join panel: no advice to search again while a search is queued or cut short", {
  db <- bra_db()
  DBI::dbAppendTable(db$con, "assemblies", data.frame(
    ID = "S1", path = 1L, scaffold = 2L, topology = "linear", length = 9000L, length_raw = 9000L,
    ignore = 0L, depth = "10 10", sequence = "ACGT"))
  ask <- "Use Search GenBank again to look for one"
  queued <- "GenBank search queued. It runs on the next update."
  panel <- function() {
    out <- NULL
    bra_run(db, function(session, rv, line, confirms)
      out <<- as.character(session$output[["coverage_details-scaffold_join_div"]]$html))
    out
  }
  x <- panel()
  expect_match(x, ask, fixed = TRUE)
  DBI::dbExecute(db$con, "UPDATE assemble SET blast_switch = 1")
  x <- panel()
  expect_match(x, queued, fixed = TRUE)
  expect_false(grepl(ask, x, fixed = TRUE))
  DBI::dbExecute(db$con, "UPDATE assemble SET blast_switch = 2, assemble_switch = 4")
  x <- panel()
  expect_match(x, "so they stay separate.", fixed = TRUE)
  expect_false(grepl(paste(ask, queued, sep = "|"), x))
})

test_that("details window: a search that can no longer be queued says why", {
  db <- bra_db()
  bra_run(db, function(session, rv, line, confirms) {
    said <- NULL
    local_mocked_bindings(mp_alert = function(title, text, ...) said <<- c(title, as.character(text)))
    session$setInputs(`coverage_details-blast_redo` = 1)
    DBI::dbExecute(db$con, "UPDATE assemble SET assemble_lock = 1")
    session$setInputs(`coverage_details-blast_redo_confirm` = TRUE)
    expect_equal(said[1], "Nothing to search")
    expect_match(said[2], "S1: locked; unlock first", fixed = TRUE)
    expect_true(is.na(bra_flag(db$con)))
  })
})

test_that("bulk: a search that can no longer be queued for any sample says why, with no toast", {
  db <- bra_db(lock = 1L)
  gargoyle_session <- shiny::MockShinySession$new()
  gargoyle_session$userData$con <- db$con
  gargoyle_session$userData$dir_out <- db$out
  gargoyle::init("refresh_assemble", session = gargoyle_session)
  said <- NULL
  local_mocked_bindings(
    trigger = function(...) NULL,
    mp_alert = function(title, ...) said <<- c(said, title),
    mp_toast = function(text, ...) said <<- c(said, text)
  )
  rv <- new.env()
  rv$search_pending <- "S1"
  blast_redo_bulk_finish(rv, gargoyle_session)
  expect_equal(said, "Nothing to search")
})

test_that("the lock toast counts only contigs that still wait for annotation", {
  db <- bra_db(lock = 1L)
  DBI::dbAppendTable(db$con, "annotate", data.frame(ID = "S1", path = 1L, scaffold = 1L, annotate_switch = 1L,
                                                    annotate_lock = 0L))
  expect_equal(count_annotate_units(db$con, "S1"), 1L)
  DBI::dbExecute(db$con, "UPDATE annotate SET annotate_switch = 2")
  expect_equal(count_annotate_units(db$con, "S1"), 0L)
  expect_equal(assemble_lock_message(1, 0), "1 sample locked - no contigs will be annotated on the next update.")
})

test_that("Trim to consensus cancels a queued search and a queued join, and says so", {
  db <- bra_db()
  DBI::dbExecute(db$con, "UPDATE assemblies SET depth = '10 10 10 10', gc = '1 1 1 1', errors = '0 0 0 0'")
  DBI::dbAppendTable(db$con, "assemblies", data.frame(
    ID = "S1", path = 2L, scaffold = 1L, topology = "linear", length = 4L, length_raw = 4L,
    ignore = 0L, depth = "10 10 10 10", sequence = "ACGT", time_stamp = 1000L))
  DBI::dbExecute(db$con, "UPDATE assemble SET blast_switch = 1, join_switch = 1, paths = 2")
  dir <- file.path(db$out, "S1", "assemble", "default")
  for (p in 1:2) utils::write.csv(data.frame(SeqId = paste0("S1.", p, ".1"), Position = 1:4, Depth = 10, GC = 1, ErrorRate = 0),
                                  file.path(dir, paste0("S1_assembly_", p, "_coverageStats.csv")), row.names = FALSE)
  said <- NULL
  local_mocked_bindings(getReactableState = function(outputId, name = NULL, ...) if (identical(name, "selected")) 1:2,
                        .package = "reactable")
  bra_run(db, function(session, rv, line, confirms) {
    local_mocked_bindings(mp_toast = function(text, ...) said <<- c(said, text))
    rv$alignment <- list(seqs = Biostrings::DNAStringSet(c(a = "ACGT", b = "ACGT")), consStart = 1L, consEnd = 4L)
    session$setInputs(`coverage_details-trim_confirm` = TRUE)
    session$setInputs(`coverage_details-consensus_topology_choice` = "linear")
    session$setInputs(`coverage_details-consensus_topology_confirm` = 1)
    expect_true(is.na(rv$data$blast_switch))
    expect_true(is.na(rv$data$join_switch))
  })
  expect_equal(said, paste("Trimmed consensus saved. The sample is now locked. A queued join was cancelled for 1 sample.",
                           "A queued GenBank search was cancelled for 1 sample."))
  a <- DBI::dbGetQuery(db$con, "SELECT assemble_lock, blast_switch, join_switch FROM assemble")
  expect_equal(a$assemble_lock, 1L)
  expect_true(is.na(a$blast_switch) && is.na(a$join_switch))
})
