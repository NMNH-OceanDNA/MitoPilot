# M1 unpicked (three method units), O1 ordinary; every unit locked and in export group g
guard_db <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  con <- auto_carry_db(dir, list(M1 = c(1, 1, 1), O1 = c(1, 1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE assemble SET auto_set = NULL, assemble_opts = 'm1' WHERE ID = 'O1'")
  DBI::dbExecute(con, "DELETE FROM assemblies WHERE ID = 'O1' AND path > 101")
  DBI::dbExecute(con, "DELETE FROM annotate WHERE ID = 'O1' AND path > 101")
  DBI::dbExecute(con, "DELETE FROM annotations WHERE ID = 'O1' AND path > 101")
  DBI::dbExecute(con, "UPDATE annotate SET annotate_lock = 1")
  DBI::dbExecute(con, "UPDATE annotations SET type = 'PCG'")
  DBI::dbExecute(con, "INSERT INTO export (ID, path, scaffold, export_group)
                       SELECT ID, path, scaffold, 'g' FROM annotate")
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(dir, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  list(con = con, dir = dir)
}

folded_row <- function(...) data.frame(ID = "M1", path = NA_integer_, scaffold = NA_integer_, ...)

test_that("fetch_export_data leaves out an unpicked sample", {
  g <- guard_db()
  expect_equal(unique(fetch_export_data(g$con)$ID), "O1")
  expect_equal(unique(fetch_export_data(g$con, locked_only = FALSE)$ID), "O1")
})

test_that("export group readers leave out an unpicked sample", {
  g <- guard_db()
  expect_equal(unique(export_group_units(g$con, "g")$ID), "O1")
  expect_false("M1" %in% export_left_out(g$con, "g")$ID)
  expect_false("M1" %in% get_export_PCG_annotations(g$con, "g")$ID)
  expect_equal(export_group_unpicked(g$con, "g"), "M1")
  expect_equal(export_skip_msg(1), "Skipped 1 multi-method sample(s) with no result picked yet.")
})

test_that("export_files by ID skips an unpicked sample", {
  g <- guard_db()
  expect_message(
    expect_error(export_files(IDs = "M1", out_dir = file.path(g$dir, "out")), "No samples selected"),
    "Skipped 1 multi-method sample"
  )
})

test_that("Annotate lock refuses an unpicked sample and keeps the others", {
  g <- guard_db()
  upd <- rbind(folded_row(annotate_lock = 1), data.frame(ID = "O1", path = 101L, scaffold = 1L, annotate_lock = 1))
  res <- annotate_lock_filter(g$con, upd)
  expect_equal(res$upd$ID, "O1")
  expect_match(res$msg, "pick")
  expect_equal(res$msg, "Not locked: M1. Use Compare and pick in the Annotate table first.")
  expect_null(annotate_lock_filter(g$con, upd[2, ])$msg)
})

test_that("Details opener refuses a folded row", {
  g <- guard_db()
  expect_match(annotate_details_refusal(g$con, folded_row()), "pick")
  expect_null(annotate_details_refusal(g$con, data.frame(ID = "O1", path = 101L, scaffold = 1L)))
})

test_that("locked check reads the real units of a folded row", {
  g <- guard_db()
  DBI::dbExecute(g$con, "UPDATE annotate SET annotate_lock = 0")
  DBI::dbExecute(g$con, "UPDATE annotate SET annotate_lock = 1 WHERE ID = 'M1' AND path = 201")
  rows <- rbind(folded_row(annotate_lock = 0), data.frame(ID = "O1", path = 101L, scaffold = 1L, annotate_lock = 0))
  expect_equal(annotate_locked_ids(g$con, rows), "M1")
  expect_equal(annotate_locked_ids(g$con, rows[2, ]), character(0))
})

test_that("option set users count the real units of a folded row", {
  g <- guard_db()
  DBI::dbExecute(g$con, "UPDATE annotate SET annotate_lock = 0")
  DBI::dbExecute(g$con, "UPDATE annotate SET annotate_opts = 'x', annotate_lock = 1 WHERE ID = 'M1' AND path = 201")
  d <- rbind(folded_row(annotate_lock = 0L, annotate_opts = "mixed"),
             data.frame(ID = "O1", path = 101L, scaffold = 1L, annotate_lock = 0L, annotate_opts = "x"))
  u <- annotate_opts_users(g$con, d, "annotate_opts", "x", d[2, ])
  expect_equal(u$path, 201L)
  expect_equal(u$annotate_lock, 1L)
  expect_equal(nrow(annotate_opts_users(g$con, d, "annotate_opts", "x", d[1, ])), 1L)
})

test_that("option set dialogs open on a folded row with mixed sets", {
  g <- guard_db()
  rv <- list(updating = folded_row(annotate_opts = "mixed", curate_opts = "mixed", orf_opts = "mixed"),
             annotate_opts = DBI::dbReadTable(g$con, "annotate_opts"),
             curate_opts = DBI::dbReadTable(g$con, "curate_opts"),
             orf_opts = DBI::dbReadTable(g$con, "orf_opts"))
  s <- shiny::MockShinySession$new()
  s$userData$user_annot <- FALSE
  shiny::withReactiveDomain(s, {
    expect_no_error(annotate_opts_modal(rv, s))
    expect_no_error(curate_opts_modal(rv, s))
    expect_no_error(orf_opts_modal(rv, s))
  })
})

lock_gate <- function(ids, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  con <- auto_carry_db(dir, list(Q = c(1, 1), N = c(2, 1), B = c(1, 1)))
  out <- file.path(dir, "out")
  for (id in c("Q", "N", "B")) {
    for (b in 1:2) {
      if (id == "B" && b == 2) next
      d <- file.path(out, id, "assemble", paste0("m", b))
      dir.create(d, recursive = TRUE)
      writeLines(">x", file.path(d, paste0(id, "_assembly_", b * 100 + 1, ".fasta")))
    }
  }
  alerts <- list()
  testthat::local_mocked_bindings(
    mp_alert = function(title, text = NULL, ...) alerts[[length(alerts) + 1]] <<- paste(title, as.character(text)),
    mp_toast = function(...) invisible(), trigger = function(...) invisible(), .env = env
  )
  ses <- list(userData = list(con = con, dir_out = out), ns = identity)
  rv <- new.env()
  rv$data <- DBI::dbGetQuery(con, "SELECT ID, assemble_lock, join_switch, time_stamp FROM assemble ORDER BY ID")
  assemble_lock_begin(rv, which(rv$data$ID %in% ids), session = ses)
  list(locked = DBI::dbGetQuery(con, "SELECT ID FROM assemble WHERE assemble_lock = 1")$ID, alerts = alerts)
}

test_that("Assemble lock takes a qualifying sample whose files sit in its methods' folders", {
  r <- lock_gate("Q")
  expect_equal(r$locked, "Q")
  expect_length(r$alerts, 0L)
})

test_that("a mixed Assemble lock shows the pick and missing output messages together", {
  r <- lock_gate(c("Q", "N", "B"))
  expect_equal(r$locked, "Q")
  last <- r$alerts[[length(r$alerts)]]
  expect_match(last, "Not locked: N")
  expect_match(last, "Assembly output not found")
  expect_match(last, "<b>B</b>\\s+points at parameter set\\s+<code>m2</code>")
})

test_that("Update counts only units with a live contig, not an unpicked sample's leftover path 1 row", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 1")
  expect_equal(sort(annotate_queued_ids(f$con)), c("S1", rep("S2", 4)))
})

test_that("Details opener refuses a Failed contig with no stored result", {
  g <- guard_db()
  never <- data.frame(ID = "O1", path = 101L, scaffold = 1L, annotate_switch = 3L, PCGCount = NA_integer_)
  expect_match(annotate_details_refusal(g$con, never), "annotation failed", ignore.case = TRUE)
  rerun <- transform(never, PCGCount = 13L)
  expect_null(annotate_details_refusal(g$con, rerun))
})
