auto_q <- function(f, sql) DBI::dbGetQuery(f$con, sql)[[1]]

auto_fixture <- function(executor = "local", env = parent.frame()) {
  f <- local_project_fixture(ids = c("A", "B"), on_disk = c("A", "B"), assembled = TRUE, depth = c(80, 2),
    annotate_units = data.frame(ID = c("A", "B"), path = 1, scaffold = 1),
    executor = executor, env = env)
  testthat::local_mocked_bindings(check_nextflow_version = function(...) invisible(NULL), .env = env)
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_switch = 1")
  DBI::dbExecute(f$con, "UPDATE annotate SET annotate_switch = 1")
  f
}

mock_runs <- function(f, calls) {
  function(project, workflow, ...) {
    calls$v <- c(calls$v, workflow)
    if (workflow == "assemble") {
      DBI::dbExecute(f$con, "UPDATE assemble SET assemble_switch = 2")
    } else {
      DBI::dbExecute(f$con, "UPDATE annotate SET annotate_switch = 2, warnings = 0, problematic = 'no', partial = 'no'")
    }
    list(status = 0L, queued = 1L)
  }
}

test_that("auto accepts clean units, parks the rest, exports, and exits 2", {
  f <- auto_fixture()
  calls <- new.env(); exported <- NULL
  local_mocked_bindings(run_pipeline = mock_runs(f, calls),
    cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) { exported <<- group; 0L })
  expect_equal(suppressMessages(cli_cmd_auto(c("--group", "g1", "--project", f$path, "--yes"))), 2L)
  expect_equal(calls$v, c("assemble", "annotate")); expect_equal(exported, "g1")
  st <- project_status(f$con)
  expect_equal(st$export_group[st$ID == "A"], "g1"); expect_true(is.na(st$export_group[st$ID == "B"]))
})

test_that("auto stops with exit 1 when the assemble run fails", {
  f <- auto_fixture()
  local_mocked_bindings(run_pipeline = function(...) list(status = 1L, queued = 1L))
  expect_equal(suppressMessages(cli_cmd_auto(c("--project", f$path, "--yes"))), 1L)
  expect_equal(auto_q(f, "SELECT COUNT(*) FROM export WHERE export_group IS NOT NULL"), 0)
})

test_that("a second auto launches no run and exports nothing new", {
  f <- auto_fixture()
  calls <- new.env(); n_exp <- 0L
  local_mocked_bindings(run_pipeline = mock_runs(f, calls),
    cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) {
      n_exp <<- n_exp + 1L
      DBI::dbExecute(f$con, "UPDATE export SET export_time_stamp = 1 WHERE export_group = ?", params = list(group))
      0L
    })
  expect_equal(suppressMessages(cli_cmd_auto(c("--group", "g1", "--project", f$path))), 2L)
  calls$v <- character()
  expect_equal(suppressMessages(cli_cmd_auto(c("--group", "g1", "--project", f$path))), 2L)
  expect_length(calls$v, 0L); expect_equal(n_exp, 1L)
})

test_that("auto --dry-run launches and exports nothing", {
  f <- auto_fixture()
  local_mocked_bindings(run_pipeline = function(...) stop("must not launch"),
    cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) stop("must not export"))
  out <- capture.output(st <- suppressMessages(cli_cmd_auto(c("--dry-run", "--project", f$path))))
  expect_equal(st, 0L); expect_true(any(grepl("nextflow", out)))
  expect_equal(auto_q(f, "SELECT SUM(assemble_lock) FROM assemble"), 0)
})

test_that("auto --submit --dry-run prints a job script without --yes", {
  f <- auto_fixture("slurm")
  local_mocked_bindings(cli_self_command = function() "/x/mitopilot", run_pipeline = function(...) stop("must not launch"))
  out <- capture.output(st <- suppressMessages(cli_cmd_auto(c("--submit", "--dry-run", "--project", f$path))))
  ln <- grep("mitopilot auto", out, value = TRUE)
  expect_equal(st, 0L); expect_false(any(grepl("--yes", ln, fixed = TRUE)))
  expect_false(any(grepl("--submit", ln, fixed = TRUE)))
})

clean_fixture <- function(env = parent.frame()) {
  f <- auto_fixture(env = env)
  DBI::dbExecute(f$con, "UPDATE assemblies SET depth = '80 80 80 80 80'")
  f
}

test_that("auto skips annotate when gene names are unconfirmed but still groups and exports", {
  f <- auto_fixture()
  DBI::dbExecute(f$con, "UPDATE annotate SET annotate_switch = 2, warnings = 0, problematic = 'no', partial = 'no'")
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_switch = 2")
  calls <- new.env(); exported <- character()
  local_mocked_bindings(run_pipeline = mock_runs(f, calls), annot_import_pending = function(...) TRUE,
    cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) { exported <<- c(exported, group); 0L })
  suppressMessages(cli_cmd_auto(c("--group", "g1", "--project", f$path)))
  expect_length(calls$v, 0L); expect_equal(exported, "g1")
})

test_that("auto exits 2 and says so when annotate was skipped for unconfirmed gene names", {
  f <- clean_fixture()
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_switch = 2")
  calls <- new.env()
  local_mocked_bindings(run_pipeline = mock_runs(f, calls), annot_import_pending = function(...) TRUE,
    cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) 0L)
  msgs <- testthat::capture_messages(st <- cli_cmd_auto(c("--group", "g1", "--project", f$path)))
  expect_equal(st, 2L)
  expect_true(any(grepl("Annotate did not run: imported gene names await confirmation in the app", msgs, fixed = TRUE)))
  expect_true(any(grepl("0 parked, 2 waiting", msgs, fixed = TRUE)))
})

test_that("auto exits 2 when an assembly could not be locked because its output is missing", {
  f <- clean_fixture()
  unlink(file.path(f$dir_out, "B"), recursive = TRUE)
  calls <- new.env()
  local_mocked_bindings(run_pipeline = mock_runs(f, calls),
    cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) 0L)
  msgs <- testthat::capture_messages(st <- cli_cmd_auto(c("--group", "g1", "--project", f$path)))
  expect_equal(st, 2L)
  expect_true(any(grepl("output_missing (1)", msgs, fixed = TRUE)))
})

test_that("a group is exported again when a unit was re-annotated or edited after its export", {
  f <- local_export_fixture("g1", c("A", "B"))
  DBI::dbExecute(f$con, "UPDATE export SET export_time_stamp = 100")
  DBI::dbExecute(f$con, "UPDATE annotate SET time_stamp = 90")
  DBI::dbExecute(f$con, "UPDATE assemblies SET time_stamp = 90")
  expect_length(cli_groups_needing_export(f$con), 0L)
  DBI::dbExecute(f$con, "UPDATE annotate SET time_stamp = 150 WHERE ID = 'B'")
  expect_equal(cli_groups_needing_export(f$con), "g1")
  DBI::dbExecute(f$con, "UPDATE annotate SET time_stamp = 90")
  DBI::dbAppendTable(f$con, "annotations", data.frame(ID = "A", path = 1, scaffold = 1, gene = "cox1", pos1 = 1, time_stamp = 150.5))
  expect_equal(cli_groups_needing_export(f$con), "g1")
  DBI::dbExecute(f$con, "DELETE FROM annotations")
  DBI::dbExecute(f$con, "UPDATE assemblies SET time_stamp = 150 WHERE ID = 'A'")
  expect_equal(cli_groups_needing_export(f$con), "g1")
})

test_that("units that can never be exported are not grouped and do not trigger an export", {
  f <- local_project_fixture(ids = c("A", "B"), annotated = TRUE,
    annotate_units = data.frame(ID = c("A", "A", "B"), path = 1, scaffold = c(1, 2, 1)))
  DBI::dbExecute(f$con, "UPDATE annotate SET annotate_lock = 1")
  DBI::dbExecute(f$con, "UPDATE assemblies SET ignore = 1 WHERE ID = 'A' AND scaffold = 2")
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 0 WHERE ID = 'B'")
  expect_equal(cli_ungrouped_units(f$con)$scaffold, 1)
  expect_equal(cli_ungrouped_units(f$con)$ID, "A")
  assign_export_group(f$con, data.frame(ID = "A", path = 1, scaffold = 1), "g1")
  assign_export_group(f$con, data.frame(ID = c("A", "B"), path = 1, scaffold = c(2, 1)), "g2")
  DBI::dbExecute(f$con, "UPDATE export SET export_time_stamp = 5 WHERE export_group = 'g1'")
  expect_length(cli_groups_needing_export(f$con), 0L)
})

test_that("an export that returns 2 gives exit 2 when nothing is parked, 0 otherwise", {
  f <- clean_fixture()
  calls <- new.env()
  local_mocked_bindings(run_pipeline = mock_runs(f, calls), cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) 2L)
  expect_equal(suppressMessages(cli_cmd_auto(c("--group", "g1", "--project", f$path))), 2L)
  expect_equal(auto_q(f, "SELECT COUNT(*) FROM export WHERE export_group = 'g1'"), 2)
  g <- clean_fixture()
  local_mocked_bindings(run_pipeline = mock_runs(g, calls), cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) 0L)
  expect_equal(suppressMessages(cli_cmd_auto(c("--group", "g1", "--project", g$path))), 0L)
})

test_that("a failing annotate run exits 1 and groups nothing", {
  f <- clean_fixture()
  local_mocked_bindings(run_pipeline = function(project, workflow, ...) {
    if (workflow == "assemble") DBI::dbExecute(f$con, "UPDATE assemble SET assemble_switch = 2")
    list(status = if (workflow == "annotate") 1L else 0L, queued = 1L)
  }, cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) stop("must not export"))
  expect_equal(suppressMessages(cli_cmd_auto(c("--project", f$path))), 1L)
  expect_equal(auto_q(f, "SELECT COUNT(*) FROM export WHERE export_group IS NOT NULL"), 0)
})

test_that("an export that errors gives exit 1 and later groups still export", {
  f <- clean_fixture()
  calls <- new.env(); done <- character()
  run <- mock_runs(f, calls)
  local_mocked_bindings(
    run_pipeline = function(project, workflow, ...) {
      r <- run(project, workflow, ...)
      if (workflow == "annotate") DBI::dbExecute(f$con, "UPDATE annotate SET partial = 'yes' WHERE ID = 'B'")
      r
    },
    cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) {
      if (group == "g1-complete") cli_fail("bad header")
      done <<- c(done, group); 0L
    })
  expect_equal(suppressMessages(cli_cmd_auto(c("--group", "g1", "--project", f$path))), 1L)
  expect_equal(done, "g1-partial")
})

test_that("an export that needs confirmation is held: exit 2, with the way forward", {
  f <- clean_fixture()
  withr::local_options(MitoPilot.cli_interactive = FALSE)
  calls <- new.env()
  local_mocked_bindings(run_pipeline = mock_runs(f, calls),
    cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) { cli_confirm("Export anyway?", FALSE, detail = "NMNH values missing"); 0L })
  msgs <- testthat::capture_messages(st <- cli_cmd_auto(c("--group", "g1", "--project", f$path)))
  expect_equal(st, 2L)
  expect_true(any(grepl("NMNH values missing", msgs, fixed = TRUE)))
  expect_true(any(grepl("mitopilot export g1 --yes", msgs, fixed = TRUE)))
})

test_that("auto --yes is passed to export only when given", {
  f <- clean_fixture()
  calls <- new.env(); got <- list()
  local_mocked_bindings(run_pipeline = mock_runs(f, calls), cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) { got[[length(got) + 1L]] <<- yes; 0L })
  suppressMessages(cli_cmd_auto(c("--group", "g1", "--project", f$path)))
  expect_false(got[[1]])
  DBI::dbExecute(f$con, "UPDATE export SET export_group = NULL")
  suppressMessages(cli_cmd_auto(c("--group", "g1", "--yes", "--project", f$path)))
  expect_true(got[[2]])
})

test_that("auto --flagged keep confirms once and tells export it is confirmed", {
  f <- clean_fixture()
  calls <- new.env(); got <- NULL
  withr::local_options(MitoPilot.cli_interactive = TRUE, MitoPilot.cli_input = textConnection("y"))
  local_mocked_bindings(run_pipeline = mock_runs(f, calls), cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) { got <<- list(yes = yes, keep = keep_confirmed); 0L })
  suppressMessages(cli_cmd_auto(c("--flagged", "keep", "--group", "g1", "--project", f$path)))
  expect_true(got$keep); expect_false(got$yes)
})

test_that("auto passes the app options on to export", {
  f <- clean_fixture()
  calls <- new.env(); got <- NULL
  local_mocked_bindings(run_pipeline = mock_runs(f, calls), cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) { got <<- endpoint; 0L })
  suppressMessages(cli_cmd_auto(c("--group", "g1", "--host", "0.0.0.0", "--port", "4991", "--no-browser", "--project", f$path)))
  expect_equal(got[c("host", "port", "browser")], list(host = "0.0.0.0", port = "4991", browser = FALSE))
})

test_that("auto --submit adds --yes to the job only when given", {
  f <- auto_fixture("slurm")
  local_mocked_bindings(cli_self_command = function() "/x/mitopilot")
  line <- function(...) {
    out <- capture.output(suppressMessages(cli_cmd_auto(c("--submit", "--dry-run", ..., "--project", f$path))))
    grep("mitopilot auto", out, value = TRUE)
  }
  expect_false(any(grepl("--yes", line(), fixed = TRUE)))
  expect_true(any(grepl("--yes", line("--yes"), fixed = TRUE)))
})

test_that("groups needing export: unstamped accepted units unless dropped on purpose", {
  f <- local_project_fixture(ids = c("A", "B", "C"), annotated = TRUE)
  DBI::dbExecute(f$con, "UPDATE annotate SET annotate_lock = 1")
  u <- DBI::dbGetQuery(f$con, "SELECT ID, path, scaffold FROM annotate ORDER BY ID")
  assign_export_group(f$con, u, c("g1", "g1", "g2"))
  local_mocked_bindings(export_group_units = function(con, group) u)
  expect_equal(cli_groups_needing_export(f$con), c("g1", "g2"))
  DBI::dbExecute(f$con, "UPDATE export SET export_time_stamp = 5 WHERE ID IN ('A', 'C')")
  expect_equal(cli_groups_needing_export(f$con), "g1")
  log_review(f$con, u[2, ], "export", "dropped", rules = "low_identity")
  expect_length(cli_groups_needing_export(f$con), 0L)
  expect_equal(project_status(f$con)$accepted_by, rep("manual", 3))
})

test_that("a group that got a new unit after its first export is exported on the next run", {
  f <- clean_fixture()
  calls <- new.env(); got <- character()
  local_mocked_bindings(run_pipeline = mock_runs(f, calls), cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) {
    got <<- c(got, group)
    if (length(got) == 1L) {
      DBI::dbExecute(f$con, "UPDATE export SET export_time_stamp = 5 WHERE ID = 'A'")
      return(0L)
    }
    if (length(got) == 2L) cli_confirm("Export anyway?", FALSE, detail = "x")
    DBI::dbExecute(f$con, "UPDATE export SET export_time_stamp = 6 WHERE export_group = ?", params = list(group))
    0L
  })
  withr::local_options(MitoPilot.cli_interactive = FALSE)
  suppressMessages(cli_cmd_auto(c("--group", "g1", "--project", f$path)))
  expect_equal(suppressMessages(cli_cmd_auto(c("--group", "g1", "--project", f$path))), 2L)
  expect_equal(suppressMessages(cli_cmd_auto(c("--group", "g1", "--yes", "--project", f$path))), 0L)
  expect_equal(got, c("g1", "g1", "g1"))
  expect_equal(auto_q(f, "SELECT COUNT(*) FROM export WHERE export_time_stamp IS NULL"), 0)
})

test_that("a group whose export errored is retried, and a plain R error does not abort the chain", {
  f <- clean_fixture()
  calls <- new.env(); got <- character()
  local_mocked_bindings(run_pipeline = mock_runs(f, calls), cli_export = function(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL) {
    got <<- c(got, group); stop("plain failure")
  })
  msgs <- testthat::capture_messages(st <- cli_cmd_auto(c("--group", "g1", "--project", f$path)))
  expect_equal(st, 1L); expect_true(any(grepl("plain failure", msgs))); expect_true(any(grepl("Summary", msgs)))
  suppressMessages(cli_cmd_auto(c("--group", "g1", "--project", f$path)))
  expect_equal(got, c("g1", "g1"))
})

test_that("an existing NAME-complete holding partial genomes is not extended with complete ones", {
  f <- local_project_fixture(ids = c("A", "B"), annotated = TRUE)
  DBI::dbExecute(f$con, "UPDATE annotate SET annotate_lock = 1")
  DBI::dbExecute(f$con, "UPDATE annotate SET partial = 'yes' WHERE ID = 'A'")
  u <- DBI::dbGetQuery(f$con, "SELECT ID, path, scaffold FROM annotate ORDER BY ID")
  assign_export_group(f$con, u[1, ], "g-complete")
  expect_error(cli_assign_group(f$con, u[2, ], "g", split = TRUE), "g-complete", class = "mitopilot_cli_error")
  expect_true(is.na(cli_assign_group(f$con, u[2, ], "g", split = TRUE, strict = FALSE)))
  expect_equal(auto_q(f, "SELECT COUNT(*) FROM export WHERE export_group = 'g' OR ID = 'B' AND export_group IS NOT NULL"), 0)
})

test_that("group assignment respects existing members and never yields NA names", {
  f <- local_project_fixture(ids = c("A", "B", "C"), annotated = TRUE)
  DBI::dbExecute(f$con, "UPDATE annotate SET annotate_lock = 1")
  DBI::dbExecute(f$con, "UPDATE annotate SET partial = 'yes' WHERE ID IN ('B', 'C')")
  u <- DBI::dbGetQuery(f$con, "SELECT ID, path, scaffold FROM annotate ORDER BY ID")
  assign_export_group(f$con, u[1, ], "g")
  expect_error(cli_assign_group(f$con, u[2, ], "g", split = FALSE), "mix", class = "mitopilot_cli_error")
  expect_equal(cli_assign_group(f$con, u[2, ], "g", split = TRUE), "g-partial")
  expect_equal(cli_assign_group(f$con, u[3, ], "g", split = TRUE), "g-partial")
  orig <- fetch_export_data
  local_mocked_bindings(fetch_export_data = function(...) {
    x <- orig(...); x$completeness[x$ID == "C"] <- NA; x
  })
  expect_error(cli_assign_group(f$con, u[3, ], "h", split = TRUE), "C", class = "mitopilot_cli_error")
  expect_true(is.na(cli_assign_group(f$con, u[3, ], "h", split = TRUE, strict = FALSE)))
  expect_equal(auto_q(f, "SELECT COUNT(*) FROM export WHERE export_group = 'h'"), 0)
})

test_that("auto --flagged keep needs --yes in a script and stops before any run", {
  f <- auto_fixture()
  withr::local_options(MitoPilot.cli_interactive = FALSE)
  local_mocked_bindings(run_pipeline = function(...) stop("must not launch"))
  expect_equal(suppressMessages(cli_main(c("auto", "--flagged", "keep", "--project", f$path))), 1L)
})

test_that("auto rejects a bad group name and a bad --flagged value", {
  f <- auto_fixture()
  expect_error(cli_cmd_auto(c("--group", "a b", "--project", f$path)), class = "mitopilot_cli_error")
  expect_error(cli_cmd_auto(c("--flagged", "ask", "--project", f$path)), class = "mitopilot_cli_error")
})
