# A scaffold built by hand stores its full note in Scaffold notes (join_notes) and a
# short line in Notes; rebuilding replaces both, deleting clears both.

jna_db <- function(env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(d))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  set.seed(9)
  ref <- paste(sample(c("A", "C", "G", "T"), 3000, TRUE), collapse = "")
  ctg <- c(substring(ref, 1, 1000), substring(ref, 1201, 2000), substring(ref, 2001, 3000))
  dep <- vapply(nchar(ctg), function(n) paste(rep(30, n), collapse = " "), "")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 2, assemble_lock = 0, assemble_opts = 'default',
                       paths = 1, scaffolds = 3, assemble_notes = 'Kept note.', blast_accession = 'NC_X',
                       join_notes = 'Not joined: an old pipeline reason.'")
  DBI::dbAppendTable(con, "assemblies", data.frame(
    ID = "S1", path = 1L, scaffold = 1:3, topology = "linear", length = nchar(ctg), ignore = 0L,
    sequence = ctg, depth = dep, gc = dep, errors = dep, blast_accession = "NC_X", time_stamp = 1000L))
  DBI::dbExecute(con, "DELETE FROM annotate")
  DBI::dbAppendTable(con, "annotate", data.frame(ID = "S1", path = 1L, scaffold = 1:3,
                                                 annotate_switch = 1L, annotate_lock = 0L, annotate_opts = "default"))
  DBI::dbAppendTable(con, "blast_ref_sequences", data.frame(accession = "NC_X", sequence = ref))
  DBI::dbAppendTable(con, "scaffold_mappings", data.frame(
    ID = "S1", ref_accession = "NC_X", scaffold = 1:3, ref_start = c(0L, 1200L, 2000L),
    ref_end = c(1000L, 2000L, 3000L), strand = "+", nmatch = nchar(ctg), qcov = 1, qstart = 0L, mapped = 1L))
  out <- file.path(d, "out")
  dir.create(file.path(out, "S1", "assemble", "default"), recursive = TRUE)
  list(con = con, out = out)
}

jna_run <- function(db, code_fn, toast = function(...) NULL) {
  testthat::local_mocked_bindings(
    showModal = function(...) NULL, removeModal = function(...) NULL,
    mp_alert = function(...) NULL, mp_toast = toast,
    maptoref_viewer_server = function(...) NULL, .env = parent.frame()
  )
  data <- DBI::dbGetQuery(db$con, "SELECT * FROM assemble")
  srv <- function(id) shiny::moduleServer(id, function(input, output, session) {
    gargoyle::init("refresh_assemble", "update_assemble_table")
    rv <- reactiveValues(data = data, updating = NULL)
    observeEvent(input$open, {
      rv$updating <- rv$data[rv$data$ID == "S1", , drop = FALSE]
      gargoyle::trigger("coverage_modal")
    })
    assembly_coverage_details_server("coverage_details", rv)
  })
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- db$con
  ms$userData$dir_out <- db$out
  shiny::testServer(srv, args = list(id = "a"), session = ms, {
    session$flushReact()
    session$setInputs(open = 1)
    if (length(formals(code_fn)) > 2) code_fn(session, rv, output) else code_fn(session, rv)
  })
}

jna_notes <- function(con) DBI::dbGetQuery(con, "SELECT assemble_notes, join_notes FROM assemble WHERE ID = 'S1'")

test_that("a hand-built scaffold keeps its note in Scaffold notes; rebuild replaces, delete clears", {
  skip_if_not_installed("pwalign")
  db <- jna_db()
  testthat::local_mocked_bindings(delay = function(ms, expr) expr, .package = "shinyjs")
  testthat::local_mocked_bindings(waiter_show = function(...) NULL, waiter_hide = function(...) NULL,
                                  .package = "waiter")
  full <- paste(
    "Joined 3 contigs in this order: 1, 2, 3.",
    "Between contigs 1 and 2: no overlap; gap of about 200 bp filled with Ns.",
    "Between contigs 2 and 3: no overlap and no gap; joined end to end.",
    paste("The scaffold has 1 gap, holding 200 Ns (6.7% of the scaffold).",
          "Genes that fall in a gap cannot be annotated."),
    paste("The scaffold contains Ns or ambiguity codes, which annotation tools such as MITOS",
          "handle poorly. Check the annotations near them."), sep = "\n")
  jna_run(db, function(session, rv, output) {
    session$setInputs(`coverage_details-join_build` = 1)
    n1 <- jna_notes(db$con)
    p0 <- function() DBI::dbGetQuery(db$con, "SELECT sequence, contig_hash FROM assemblies WHERE path = 0")
    h1 <- p0()
    expect_identical(h1$contig_hash, contig_hashes(h1$sequence))
    # the details window's table, one row per contig, shows it
    expect_match(as.character(output$`coverage_details-table`), paste0('"contig_hash":["', h1$contig_hash, '"'), fixed = TRUE)
    expect_identical(n1$join_notes, full)
    expect_identical(n1$assemble_notes, "[Assembly edited: Joined 3 contigs into a scaffold.] Kept note.")
    expect_identical(rv$data$join_notes[rv$data$ID == "S1"], full)

    session$setInputs(`coverage_details-join_build` = 2)
    n2 <- jna_notes(db$con)
    expect_identical(p0(), h1)
    expect_identical(n2$join_notes, full)
    expect_identical(n2$assemble_notes, "[Assembly edited: Joined 3 contigs into a scaffold.] Kept note.")

    session$setInputs(`coverage_details-delete_consensus_confirm` = TRUE)
    n3 <- jna_notes(db$con)
    expect_true(is.na(n3$join_notes))
    expect_identical(n3$assemble_notes, "Kept note.")
  })
  s <- assemble_shape(db$con)
  expect_true(is.na(s$joined_from[s$ID == "S1"]))
})

test_that("Trim to consensus gives the consensus its own hash", {
  db <- jna_db()
  same <- DBI::dbGetQuery(db$con, "SELECT sequence FROM assemblies WHERE scaffold = 1")[[1]]
  DBI::dbExecute(db$con, "DELETE FROM assemblies WHERE scaffold = 3")
  DBI::dbExecute(db$con, "UPDATE assemblies SET path = scaffold")
  DBI::dbExecute(db$con, "UPDATE assemblies SET scaffold = 1")
  DBI::dbExecute(db$con, "UPDATE assemblies SET sequence = ?, contig_hash = ? WHERE path = ?", params = list(
    c(paste0("ACGACGACGA", same), paste0("TTTTTTTTTT", same)), c("aaaa", "bbbb"), 1:2))
  DBI::dbExecute(db$con, "UPDATE assemble SET paths = 2, scaffolds = 1, topology = 'linear'")
  utils::write.csv(data.frame(SeqId = "S1.1.1", Position = 1:1010, Depth = 9, GC = 0.4, ErrorRate = 0),
                   file.path(db$out, "S1", "assemble", "default", "S1_assembly_1_coverageStats.csv"), row.names = FALSE)
  testthat::local_mocked_bindings(getReactableState = function(...) 1:2, updateReactable = function(...) NULL,
                                  .package = "reactable")
  jna_run(db, function(session, rv) {
    session$setInputs(`coverage_details-align` = 1)
    session$setInputs(`coverage_details-trim_confirm` = TRUE)
    session$setInputs(`coverage_details-consensus_topology_choice` = "linear",
                      `coverage_details-consensus_topology_confirm` = 1)
  })
  a <- DBI::dbGetQuery(db$con, "SELECT sequence, contig_hash FROM assemblies WHERE path = 0")
  expect_gte(nchar(a$sequence), 1000L)
  expect_identical(a$contig_hash, contig_hashes(a$sequence))
})

test_that("building a scaffold by hand cancels a queued GenBank search or join and says so", {
  skip_if_not_installed("pwalign")
  testthat::local_mocked_bindings(delay = function(ms, expr) expr, .package = "shinyjs")
  testthat::local_mocked_bindings(waiter_show = function(...) NULL, waiter_hide = function(...) NULL,
                                  .package = "waiter")
  build <- function(flag, join = NA_integer_) {
    db <- jna_db()
    DBI::dbExecute(db$con, "UPDATE assemble SET blast_switch = ?, join_switch = ?", params = list(flag, join))
    said <- NULL
    jna_run(db, function(session, rv) {
      session$setInputs(`coverage_details-join_build` = 1)
      expect_true(is.na(rv$data$blast_switch))
      expect_true(is.na(rv$data$join_switch))
      expect_equal(rv$updating$assemble_lock, 1)
    }, toast = function(text, ...) said <<- c(said, text))
    a <- DBI::dbGetQuery(db$con, "SELECT assemble_lock, blast_switch, join_switch FROM assemble")
    expect_equal(a$assemble_lock, 1L)
    expect_true(is.na(a$blast_switch))
    expect_true(is.na(a$join_switch))
    said
  }
  expect_equal(build(1L), "Scaffold saved. The sample is now locked. A queued GenBank search was cancelled for 1 sample.")
  expect_equal(build(NA_integer_, 1L), "Scaffold saved. The sample is now locked. A queued join was cancelled for 1 sample.")
  expect_equal(build(NA_integer_), "Scaffold saved. The sample is now locked.")
})

test_that("Contigs not placed yet shows only when the user picks that reference", {
  db <- jna_db()
  DBI::dbExecute(db$con, "DELETE FROM scaffold_mappings")
  DBI::dbExecute(db$con, "UPDATE assemblies SET blast_accession = 'NC_Y' WHERE scaffold = 2")
  DBI::dbExecute(db$con, "INSERT INTO blast_ref_sequences (accession, sequence) VALUES ('NC_Y', 'ACGT')")
  jna_run(db, function(session, rv) {
    said <- NULL
    local_mocked_bindings(mp_alert = function(title, ...) said <<- c(said, title))
    pick <- function(acc) session$setInputs(`coverage_details-join_reference` = acc)
    pick("NC_Y")
    said <- NULL
    default <- rv$join_ref_seen
    session$setInputs(open = 2)
    pick(rv$join_ref_seen)
    expect_null(said)
    pick("NC_Y")
    pick("NC_X")
    expect_equal(said, rep("Contigs not placed yet", length(said)))
    expect_gte(length(said), 1L)
  })
})
