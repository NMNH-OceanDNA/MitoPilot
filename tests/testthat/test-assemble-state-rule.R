# Ignoring contigs and deleting a join never change the sample's state

sr_db <- function(state, joined = FALSE, env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(d))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = ?, assemble_lock = ?, assemble_opts = 'default',
                       paths = ?, scaffolds = 3, assemble_notes = ''",
                 params = list(state, as.integer(joined), if (joined) -1L else 1L))
  asm <- data.frame(ID = "S1", path = 1L, scaffold = 1:3, topology = "linear", length = 5000L,
                    ignore = as.integer(joined), depth = "10 10", sequence = "ACGT", time_stamp = 1000L)
  if (joined) asm <- rbind(data.frame(ID = "S1", path = 0L, scaffold = 0L, topology = "linear", length = 15000L,
                                      ignore = 0L, depth = "10 10", sequence = "ACGT", time_stamp = 1000L), asm)
  DBI::dbAppendTable(con, "assemblies", asm)
  DBI::dbExecute(con, "DELETE FROM annotate")
  DBI::dbAppendTable(con, "annotate", data.frame(ID = "S1", path = asm$path, scaffold = asm$scaffold,
                                                 annotate_switch = 1L, annotate_lock = 0L, annotate_opts = "default"))
  out <- file.path(d, "out")
  dir.create(file.path(out, "S1", "assemble", "default"), recursive = TRUE)
  list(con = con, out = out)
}

sr_server <- function(con) {
  data <- DBI::dbGetQuery(con, "SELECT * FROM assemble")
  function(id) shiny::moduleServer(id, function(input, output, session) {
    gargoyle::init("refresh_assemble")
    rv <- reactiveValues(data = data, updating = NULL)
    observeEvent(input$open, {
      rv$updating <- rv$data[rv$data$ID == "S1", , drop = FALSE]
      gargoyle::trigger("coverage_modal")
    })
    assembly_coverage_details_server("coverage_details", rv)
  })
}

sr_run <- function(db, code_fn) {
  said <- character(0)
  testthat::local_mocked_bindings(
    showModal = function(...) NULL, removeModal = function(...) NULL,
    mp_alert = function(title, text = NULL, ...) said <<- c(said, title),
    mp_toast = function(text, ...) said <<- c(said, text),
    maptoref_viewer_server = function(...) NULL
  )
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- db$con
  ms$userData$dir_out <- db$out
  shiny::testServer(sr_server(db$con), args = list(id = "a"), session = ms, {
    session$flushReact()
    session$setInputs(open = 1)
    code_fn(session, rv)
  })
  said
}

sr_state <- function(con) DBI::dbGetQuery(con, "SELECT assemble_switch FROM assemble WHERE ID = 'S1'")$assemble_switch

for (st in c(2L, 3L)) {
  test_that(paste0("ignoring and un-ignoring contigs leaves state ", st, " as it was"), {
    db <- sr_db(st)
    said <- sr_run(db, function(session, rv) {
      tog <- function(k) {
        session$setInputs(`coverage_details-ignore` = NULL)
        session$setInputs(`coverage_details-ignore` = k)
      }
      tog(1)
      expect_equal(rv$focal_assembly$ignore, c(1, 0, 0))
      expect_equal(sr_state(db$con), st)
      expect_equal(rv$updating$assemble_switch, st)
      tog(2)
      expect_equal(sum(rv$focal_assembly$ignore == 0), 1)
      expect_equal(sr_state(db$con), st)
      expect_equal(rv$data$assemble_switch, st)
      tog(2)
      tog(1)
      expect_equal(rv$focal_assembly$ignore, c(0, 0, 0))
      expect_equal(sr_state(db$con), st)
      expect_equal(rv$updating$assemble_switch, st)
    })
    expect_length(said, 4L)
    expect_false(any(grepl("State is now|Failed|Success", said)))
  })
}

test_that("deleting a join leaves the sample's state as it was", {
  db <- sr_db(2L, joined = TRUE)
  said <- sr_run(db, function(session, rv) {
    session$setInputs(`coverage_details-delete_consensus_confirm` = TRUE)
    expect_equal(rv$updating$assemble_switch, 2L)
  })
  a <- DBI::dbGetQuery(db$con, "SELECT assemble_switch, assemble_lock FROM assemble WHERE ID = 'S1'")
  expect_equal(a$assemble_switch, 2L)
  expect_equal(a$assemble_lock, 0L)
  expect_equal(DBI::dbGetQuery(db$con, "SELECT path FROM assemblies WHERE ID = 'S1' AND ignore = 0")$path, c(1L, 1L, 1L))
  expect_false(any(grepl("State is now|Failed", said)))
})
