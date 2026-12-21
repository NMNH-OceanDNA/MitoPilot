# 4 methods: m1 2 contigs, m2 two paths, m3 no result, m4 3 contigs; O is an ordinary sample
det_db <- function(env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  auto_carry_db(d, list(F4 = c(2, 1, 0, 3), O = c(1, 1, 1, 1)), paths = list(F4 = c(1, 2, 1, 1)))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  DBI::dbExecute(con, "DELETE FROM assemblies WHERE ID = 'O' AND path > 101")
  DBI::dbExecute(con, "DELETE FROM auto_candidates WHERE ID = 'O'")
  DBI::dbExecute(con, "UPDATE assemblies SET path = 1 WHERE ID = 'O'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = 'm1', auto_set = NULL WHERE ID = 'O'")
  out <- file.path(d, "out")
  for (s in c("auto1", "m1", "m2", "m4")) {
    dir.create(file.path(out, "F4", "assemble", s), recursive = TRUE)
    writeLines(">x", file.path(out, "F4", "assemble", s, paste0("F4_", s, ".fasta")))
  }
  dir.create(file.path(out, "O", "assemble", "m1"), recursive = TRUE)
  list(con = con, out = out)
}

det_rt <- function(w) as.data.frame(jsonlite::fromJSON(w$x$tag$attribs$data))
det_ses <- list(ns = shiny::NS("x"))

test_that("method rows: only the block's contigs, for blocks 1, 2 and 4", {
  db <- det_db()
  a <- DBI::dbGetQuery(db$con, "SELECT * FROM assemblies WHERE ID = 'F4'")
  expect_equal(auto_details_rows(a, 1)$path, c(101, 101))
  expect_equal(sort(auto_details_rows(a, 2)$path), c(201, 202))
  expect_equal(auto_details_rows(a, 4)$path, rep(401, 3))
  expect_equal(nrow(auto_details_rows(a, 3)), 0L)
})

test_that("method folder is the member set, not the multi-method set", {
  db <- det_db()
  expect_equal(DBI::dbGetQuery(db$con, "SELECT assemble_opts FROM assemble WHERE ID = 'F4'")$assemble_opts, "auto1")
  expect_equal(auto_details_set(db$con, "F4", 2), "m2")
  expect_equal(auto_details_set(db$con, "F4", 4L), "m4")
})

test_that("Details button on method rows with a result only, Assemble window only, not when locked", {
  db <- det_db()
  s <- auto_candidates_summary(db$con, "F4")
  d <- det_rt(auto_compare_table(s, keep = auto_keep_state(db$con, "F4"), session = det_ses))
  expect_true("details" %in% names(d))
  b <- c(m1 = 1, m2 = 2, m3 = 3, m4 = 4)[d$key]
  has <- !is.na(d$details) & nzchar(d$details)
  expect_equal(unname(has), unname(b != 3))
  for (i in which(has)) {
    expect_match(d$details[i], sprintf("Shiny.setInputValue(\"x-auto_details\", %d,", b[i]), fixed = TRUE)
    expect_match(d$details[i], "aria-label='Details'", fixed = TRUE)
    expect_match(d$details[i], "icon-bttn-text", fixed = TRUE)
  }
  expect_false("details" %in% names(det_rt(auto_compare_table(s, session = det_ses))))
  DBI::dbExecute(db$con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'F4'")
  d <- det_rt(auto_compare_table(s, keep = auto_keep_state(db$con, "F4"), session = det_ses))
  expect_false("details" %in% names(d))
})

det_server <- function(db) {
  data <- DBI::dbGetQuery(db$con, "SELECT * FROM assemble")
  data$Taxon <- "Danio rerio"
  function(id) shiny::moduleServer(id, function(input, output, session) {
    gargoyle::init("refresh_assemble")
    rv <- reactiveValues(data = data, updating = NULL)
    open <- auto_compare_server(input, output, session, rv, annotated = FALSE, on_change = function() NULL)
    observeEvent(input$go, open(input$go_id, "Danio rerio"))
    observeEvent(input$details, {
      rv$details_method <- NULL
      rv$updating <- rv$data[rv$data$ID == input$details, , drop = FALSE]
      gargoyle::trigger("coverage_modal")
    })
    assembly_coverage_details_server("coverage_details", rv)
  })
}

test_that("Details opens one method view only; closing goes back to the comparison", {
  db <- det_db()
  m2 <- opts_shown("m2", DBI::dbGetQuery(db$con, "SELECT assembler FROM assemble_opts WHERE assemble_opts = 'm2'")$assembler)
  shown <- character(0)
  said <- character(0)
  removed <- 0L
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- db$con
  ms$userData$dir_out <- db$out
  testthat::local_mocked_bindings(
    showModal = function(ui, ...) shown <<- c(shown, as.character(ui)),
    removeModal = function(...) removed <<- removed + 1L,
    mp_alert = function(title, text = NULL, ...) said <<- c(said, paste(title, as.character(text))),
    mp_toast = function(text, ...) said <<- c(said, text), maptoref_viewer_server = function(...) NULL
  )
  shiny::testServer(det_server(db), args = list(id = "assemble"), session = ms, {
    session$setInputs(go_id = "F4", go = 1)
    expect_match(tail(shown, 1), "Compare and pick: F4", fixed = TRUE)
    session$setInputs(auto_details = 2)
    expect_length(said, 0L)
    expect_true(isTRUE(session$userData$compare_return))
    expect_equal(rv$details_method$block, 2L)
    expect_equal(rv$updating$assemble_opts, "m2")
    expect_true(all(rv$focal_assembly$path %/% 100 == 2))
    expect_equal(sort(rv$focal_assembly$path), c(201, 202))
    expect_match(rv$asmb_dir, "/m2$")
    h <- tail(shown, 1)
    expect_match(h, paste0("F4: ", m2), fixed = TRUE)
    expect_false(grepl("Assembly details: F4", h, fixed = TRUE))
    expect_false(grepl("coverage_details-lock\"", h, fixed = TRUE))
    expect_false(grepl("coverage_details-notes", h, fixed = TRUE))
    expect_false(grepl("coverage_details-align", h, fixed = TRUE))
    expect_match(h, "coverage_details-close_modal", fixed = TRUE)
    expect_equal(jsonlite::fromJSON(output[["coverage_details-table"]])$x$tag$attribs$data$path, c(1, 2))
    p <- as.character(output[["coverage_details-files-panel"]]$html)
    expect_match(p, "/F4/assemble/m2", fixed = TRUE)
    expect_false(grepl("/F4/assemble/m1", p, fixed = TRUE))
    expect_false(grepl("/F4/assemble/auto1", p, fixed = TRUE))
    n <- length(shown)
    session$setInputs(`coverage_details-close_modal` = 1)
    expect_false(isTRUE(session$userData$compare_return))
    expect_null(rv$details_method)
    expect_gt(length(shown), n)
    expect_match(tail(shown, 1), "Compare and pick: F4", fixed = TRUE)
    # an ordinary open after the return: whole sample, no method mode
    session$setInputs(details = "O")
    expect_match(tail(shown, 1), "Assembly details: O", fixed = TRUE)
    expect_match(tail(shown, 1), "coverage_details-lock\"", fixed = TRUE)
    expect_match(tail(shown, 1), "coverage_details-notes", fixed = TRUE)
    n <- length(shown)
    session$setInputs(`coverage_details-close_modal` = 2)
    expect_equal(length(shown), n)
  })
})

test_that("an unpicked sample opened without a method is still refused", {
  db <- det_db()
  shown <- character(0)
  said <- character(0)
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- db$con
  ms$userData$dir_out <- db$out
  testthat::local_mocked_bindings(
    showModal = function(ui, ...) shown <<- c(shown, as.character(ui)),
    removeModal = function(...) NULL,
    mp_alert = function(title, text = NULL, ...) said <<- c(said, paste(title, as.character(text))),
    mp_toast = function(text, ...) said <<- c(said, text), maptoref_viewer_server = function(...) NULL
  )
  shiny::testServer(det_server(db), args = list(id = "assemble"), session = ms, {
    session$flushReact()
    session$setInputs(details = "F4")
    expect_match(said[1], "Pick a result first", fixed = TRUE)
    expect_length(shown, 0L)
  })
})
