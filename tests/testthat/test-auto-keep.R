keep_col <- function(con, id) {
  DBI::dbGetQuery(con, "SELECT block, keep FROM auto_candidates WHERE ID = ? ORDER BY block", params = list(id))$keep
}

# auto_carry_db closes its connection when the caller returns; reopen one that lives in env
keep_reopen <- function(dir, env) {
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(dir, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  con
}

keep_db <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  auto_carry_db(dir, list(A3 = c(4, 1, 1), T3 = c(1, 1, 2), F4 = c(1, 1, 0, 1), S6 = rep(1, 6), N2 = c(1, NA)),
                paths = list(A3 = c(1, 2, 1)))
  keep_reopen(dir, env)
}

test_that("auto_can_keep gives one row per method with the reason a method cannot be kept", {
  con <- keep_db()
  a <- auto_can_keep(con, "A3")
  expect_equal(a$block, 1:3)
  expect_equal(a$assemble_opts, c("m1", "m2", "m3"))
  expect_equal(a$can_keep, c(FALSE, FALSE, TRUE))
  expect_equal(a$reason, c("4 contigs, cannot be kept yet", "2 paths, cannot be kept yet", ""))
  f <- auto_can_keep(con, "F4")
  expect_equal(f$can_keep, c(TRUE, TRUE, FALSE, TRUE))
  expect_equal(f$reason[3], "no result")
  s <- auto_can_keep(con, "S6")
  expect_equal(nrow(s), 6L)
  expect_true(all(s$can_keep))
  expect_true(all(s$reason == ""))
  expect_equal(auto_can_keep(con, "N2")$reason[2], "no result")
})

test_that("ignored contigs do not count toward can_keep", {
  con <- keep_db()
  DBI::dbExecute(con, "UPDATE assemblies SET ignore = 1 WHERE ID = 'T3' AND path = 301 AND scaffold = 2")
  expect_true(all(auto_can_keep(con, "T3")$can_keep))
  DBI::dbExecute(con, "UPDATE assemblies SET ignore = 1 WHERE ID = 'T3' AND path = 101")
  expect_equal(auto_can_keep(con, "T3")$reason[1], "no result")
})

test_that("auto_set_keep saves, refuses methods that cannot be kept, and refuses locked or picked samples", {
  con <- keep_db()
  auto_set_keep(con, "S6", c(1L, 3L, 4L, 6L))
  expect_equal(keep_col(con, "S6"), c(1, 0, 1, 1, 0, 1))
  expect_error(auto_set_keep(con, "A3", c(1L, 3L)), "cannot be kept")
  expect_true(all(is.na(keep_col(con, "A3"))))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'T3'")
  expect_error(auto_set_keep(con, "T3", 1:2), "locked")
  DBI::dbExecute(con, "UPDATE assemble SET auto_pick = 'm1' WHERE ID = 'F4'")
  expect_error(auto_set_keep(con, "F4", c(1L, 2L)), "no multi-method results")
  auto_clear_keep(con, "S6")
  expect_true(all(is.na(keep_col(con, "S6"))))
})

test_that("auto_kept: no choice gives all when every method can be kept, else none; a choice is honoured", {
  con <- keep_db()
  k <- auto_kept(con, c("S6", "T3", "F4", "A3"))
  expect_equal(names(k), c("ID", "block", "assemble_opts"))
  expect_equal(k$ID, rep("S6", 6))
  auto_set_keep(con, "T3", 1:2)
  auto_set_keep(con, "F4", c(1L, 4L))
  auto_set_keep(con, "S6", c(1L, 3L, 4L, 6L))
  k <- auto_kept(con, c("T3", "F4", "S6"))
  expect_equal(k$block[k$ID == "T3"], 1:2)
  expect_equal(k$assemble_opts[k$ID == "F4"], c("m1", "m4"))
  expect_equal(k$block[k$ID == "S6"], c(1L, 3L, 4L, 6L))
  expect_equal(nrow(auto_kept(con, "A3")), 0L)
})

test_that("auto_carry_ok needs two or more kept methods", {
  con <- keep_db()
  expect_equal(auto_carry_ok(con, c("S6", "T3", "F4", "A3", "N2")), "S6")
  auto_set_keep(con, "T3", 1:2)
  auto_set_keep(con, "F4", 1L)
  expect_setequal(auto_carry_ok(con, c("S6", "T3", "F4")), c("S6", "T3"))
  auto_set_keep(con, "S6", 2L)
  expect_equal(auto_carry_ok(con, c("S6", "T3", "F4")), "T3")
})

keep_lock <- function(shapes, setup = NULL, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  auto_carry_db(dir, shapes)
  con <- keep_reopen(dir, env)
  if (!is.null(setup)) setup(con)
  out <- file.path(dir, "out")
  a <- DBI::dbGetQuery(con, "SELECT ID, path FROM assemblies WHERE path > 0")
  for (i in seq_len(nrow(a))) {
    d <- file.path(out, a$ID[i], "assemble", paste0("m", a$path[i] %/% 100))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    writeLines(">x", file.path(d, paste0(a$ID[i], "_assembly_", a$path[i], ".fasta")))
  }
  alerts <- character(0)
  testthat::local_mocked_bindings(
    mp_alert = function(title, text = NULL, ...) alerts <<- c(alerts, paste(title, as.character(text))),
    mp_toast = function(...) invisible(), trigger = function(...) invisible(),
    mp_confirm = function(...) TRUE, .env = env
  )
  ses <- list(userData = list(con = con, dir_out = out), ns = identity)
  rv <- new.env()
  rv$data <- DBI::dbGetQuery(con, "SELECT ID, assemble_lock, join_switch, time_stamp FROM assemble ORDER BY ID")
  assemble_lock_begin(rv, seq_len(nrow(rv$data)), session = ses)
  list(con = con, rv = rv, ses = ses, alerts = alerts,
       locked = DBI::dbGetQuery(con, "SELECT ID FROM assemble WHERE assemble_lock = 1")$ID)
}

test_that("lock refusal texts come in order: only one keepable, choice needed, fewer than two kept", {
  r <- keep_lock(list(Q = c(1, 1, 1), ONE = c(1, 2, 0), CH = c(1, 1, 2), FEW = c(1, 1, 2), BOTH = c(1, 2, 2)),
                 setup = function(con) {
                   auto_set_keep(con, "FEW", 1L)
                   auto_set_keep(con, "BOTH", 1L)
                 })
  expect_equal(r$locked, "Q")
  expect_length(r$alerts, 1L)
  expect_equal(r$alerts, paste(
    "Pick a result or choose methods to keep",
    "Not locked: BOTH, ONE. Only one method gave a single contig. Open Compare and pick and select it.",
    "Not locked: CH. Open Compare and pick and choose which methods to keep for annotation.",
    "Not locked: FEW. Keep at least two methods for annotation, or select one."
  ))
})

test_that("a saved choice of two or more locks the sample; unlocking keeps the choice", {
  r <- keep_lock(list(T3 = c(1, 1, 2), F4 = c(1, 1, 0, 1)), setup = function(con) {
    auto_set_keep(con, "T3", 1:2)
    auto_set_keep(con, "F4", c(1L, 2L, 4L))
  })
  expect_setequal(r$locked, c("T3", "F4"))
  expect_length(r$alerts, 0L)
  r$rv$data <- DBI::dbGetQuery(r$con, "SELECT ID, assemble_lock, join_switch, time_stamp FROM assemble ORDER BY ID")
  assemble_lock_begin(r$rv, 1:2, session = r$ses)
  expect_length(DBI::dbGetQuery(r$con, "SELECT ID FROM assemble WHERE assemble_lock = 1")$ID, 0L)
  expect_equal(keep_col(r$con, "T3"), c(1, 1, 0))
  expect_equal(keep_col(r$con, "F4"), c(1, 1, 0, 1))
})

test_that("re-assembly and pick clear the choice; undo of a pick brings it back", {
  dir <- withr::local_tempdir()
  con <- auto_carry_db(dir, list(T3 = c(1, 1, 2)))
  auto_set_keep(con, "T3", 1:2)
  DBI::dbExecute(con, nf_sql("assemble_workflow.nf", "sqlWriteAutoCandidate"),
                 params = list("T3", "m1", 1L, "ok", NA_character_, 9L))
  expect_true(is.na(keep_col(con, "T3")[1]))
  expect_equal(keep_col(con, "T3")[2], 1)
  auto_set_keep(con, "T3", 1:2)
  auto_pick_candidate(con, dir, "T3", "m2")
  expect_true(all(is.na(keep_col(con, "T3"))))
  auto_unpick(con, "T3")
  expect_equal(keep_col(con, "T3"), c(1, 1, 0))
  auto_set_keep(con, "T3", 1:2)
  expect_equal(keep_col(con, "T3"), c(1, 1, 0))
})

test_that("an old project without the keep column gets it on open", {
  d <- withr::local_tempdir()
  db <- auto_test_db(d)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  expect_true("keep" %in% DBI::dbListFields(con, "auto_candidates"))
  DBI::dbExecute(con, "ALTER TABLE auto_candidates DROP COLUMN keep")
  expect_true(any(grepl("auto_candidates", schema_gaps(con))))
  DBI::dbDisconnect(con)
  writeLines(paste0("process.container = 'macguigand/mitopilot:",
                    utils::packageVersion("MitoPilot"), "'"), file.path(d, ".config"))
  suppressMessages(backwards_compatibility(path = d, update_config = FALSE))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con))
  expect_true("keep" %in% DBI::dbListFields(con, "auto_candidates"))
  expect_length(schema_gaps(con), 0L)
})

test_that("user-assembly projects create auto_candidates with the keep column", {
  td <- withr::local_tempdir()
  map <- file.path(td, "mapping.csv")
  utils::write.csv(data.frame(ID = "s1", Taxon = "Danio rerio", Assembly = "s1.fasta", Topology = "linear"),
                   map, row.names = FALSE)
  new_db_userAsmb(db_path = file.path(td, ".sqlite"), mapping_fn = map, no_raw_data = TRUE)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(td, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  expect_true("keep" %in% DBI::dbListFields(con, "auto_candidates"))
})

keep_rt <- function(w) as.data.frame(jsonlite::fromJSON(w$x$tag$attribs$data))
keep_ses <- list(ns = shiny::NS("x"))

test_that("Assemble compare table: Keep for annotation column after the select button, ticks from can_keep", {
  con <- keep_db()
  s <- auto_candidates_summary(con, "A3")
  w <- auto_compare_table(s, keep = auto_keep_state(con, "A3"), session = keep_ses)
  d <- keep_rt(w)
  expect_equal(names(d)[1:3], c("use", "keep", "set"))
  expect_true("Keep for annotation" %in% vapply(w$x$tag$attribs$columns, function(x) x$name %||% x$id, ""))
  k <- d$keep[match(c("m1", "m2", "m3"), d$key)]
  expect_match(k[1], "disabled")
  expect_match(k[1], "4 contigs, cannot be kept yet", fixed = TRUE)
  expect_match(k[2], "2 paths, cannot be kept yet", fixed = TRUE)
  expect_match(k[3], "value='3' checked>", fixed = TRUE)
  expect_false(grepl("disabled", k[3]))
  expect_false("keep" %in% names(keep_rt(auto_compare_table(s, session = keep_ses))))
})

test_that("a locked sample shows the ticks read-only and no save button", {
  con <- keep_db()
  auto_set_keep(con, "T3", 1:2)
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'T3'")
  k <- auto_keep_state(con, "T3")
  d <- keep_rt(auto_compare_table(auto_candidates_summary(con, "T3"), keep = k, session = keep_ses))
  expect_true(all(grepl("disabled", d$keep)))
  expect_equal(sum(grepl("checked", d$keep)), 2L)
  html <- as.character(auto_keep_ui(keep_ses$ns, k))
  expect_false(grepl("Keep ticked methods for annotation", html))
  expect_match(html, "Kept for annotation: 2 of 3 methods")
})

test_that("Assemble window: tick two of three, save, status line, reopen shows the saved ticks", {
  d <- withr::local_tempdir()
  auto_carry_db(d, list(S = c(1, 1, 1), A3 = c(4, 1, 1)))
  con <- keep_reopen(d, environment())
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- con
  ms$userData$dir_out <- file.path(d, "out")
  said <- character(0)
  testthat::local_mocked_bindings(
    showModal = function(...) NULL, removeModal = function(...) NULL,
    mp_alert = function(title, text, ...) said <<- c(said, paste(title, text)),
    mp_toast = function(text, ...) said <<- c(said, text)
  )
  srv <- function(id) shiny::moduleServer(id, function(input, output, session) {
    rv <- reactiveValues()
    open <- auto_compare_server(input, output, session, rv, annotated = FALSE, on_change = function() NULL)
    observeEvent(input$go, open(input$go_id, "Danio rerio"))
  })
  shiny::testServer(srv, args = list(id = "assemble"), session = ms, {
    session$setInputs(go_id = "S", go = 1)
    expect_match(output$auto_keep_ui$html, "No choice saved yet")
    expect_match(output$auto_keep_ui$html, "Keep ticked methods for annotation")
    expect_equal(rv$auto_keep$methods$ticked, c(TRUE, TRUE, TRUE))
    session$setInputs(auto_keep_save = "1,3")
    expect_equal(keep_col(con, "S"), c(1, 0, 1))
    expect_match(output$auto_keep_ui$html, "Kept for annotation: 2 of 3 methods")
    session$setInputs(go = 2)
    expect_equal(rv$auto_keep$methods$ticked, c(TRUE, FALSE, TRUE))
    t <- keep_rt(auto_compare_table(rv$auto_cmp, keep = rv$auto_keep, session = keep_ses))
    expect_equal(grepl("checked", t$keep[match(c("m1", "m2", "m3"), t$key)]), c(TRUE, FALSE, TRUE))
    session$setInputs(go_id = "A3", go = 3)
    session$setInputs(auto_keep_save = "1,3")
    expect_match(tail(said, 1), "cannot be kept")
    expect_true(all(is.na(keep_col(con, "A3"))))
  })
})
