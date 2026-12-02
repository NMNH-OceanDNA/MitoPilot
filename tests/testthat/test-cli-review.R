rev_run_loud <- function(f, answers, ...) {
  con <- textConnection(answers); withr::defer(close(con))
  withr::local_options(MitoPilot.cli_interactive = TRUE, MitoPilot.cli_input = con)
  cli_cmd_review(c("--project", f$path, ...))
}
rev_run <- function(f, answers, ...) suppressMessages(rev_run_loud(f, answers, ...))
rev_msgs <- function(f, answers, ...) {
  m <- character()
  code <- withCallingHandlers(rev_run_loud(f, answers, ...),
                              message = function(x) { m <<- c(m, conditionMessage(x)); invokeRestart("muffleMessage") })
  list(code = code, msgs = paste(m, collapse = ""))
}

test_that("review needs a terminal", {
  f <- local_project_fixture("A", assembled = TRUE, topology = "linear")
  withr::local_options(MitoPilot.cli_interactive = FALSE)
  expect_equal(cli_main(c("review", "--project", f$path)), 1L)
})
test_that("nothing parked returns 0", {
  f <- local_project_fixture("A", assembled = TRUE, on_disk = "A")   # circular, deep: passes
  expect_equal(rev_run(f, character()), 0L)
})
test_that("choices follow the failed checks", {
  expect_false("accept" %in% names(cli_review_choices(data.frame(stage = "assemble", failed_checks = "failed,linear"))))
  expect_false("hold" %in% names(cli_review_choices(data.frame(stage = "assemble", failed_checks = "on_hold"))))
  expect_equal(names(cli_review_choices(data.frame(stage = "annotate", failed_checks = "warnings"))),
               c("open", "requeue", "accept", "hold", "skip", "quit"))
})
test_that("accept anyway locks and logs an override with the reason", {
  f <- local_project_fixture("A", assembled = TRUE, topology = "linear", on_disk = "A")
  expect_equal(rev_run(f, c("3", "looked fine")), 0L)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_lock FROM assemble")[[1]], 1)
  lg <- DBI::dbGetQuery(f$con, "SELECT action, rules, reason FROM review_log")
  expect_equal(lg$action, "override"); expect_match(lg$rules, "linear"); expect_equal(lg$reason, "looked fine")
})
test_that("skip leaves it parked and returns 2; quit stops early", {
  f <- local_project_fixture(c("A", "B"), assembled = TRUE, topology = "linear", on_disk = c("A", "B"))
  before <- db_dump(f$con)
  expect_equal(rev_run(f, c("5", "6")), 2L)      # skip A, quit at B
  expect_equal(db_dump(f$con), before)
})
test_that("run again with same settings queues the unit", {
  f <- local_project_fixture("A", assembled = TRUE, topology = "linear", on_disk = "A")
  expect_equal(rev_run(f, c("2", "1")), 0L)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_switch FROM assemble")[[1]], 1)
})
test_that("run again with a different settings set assigns it", {
  f <- local_project_fixture("A", assembled = TRUE, topology = "linear", on_disk = "A")
  opts(f, "set", "assemble", "big", "--memory", "64")
  st <- opts_stages("reads"); i <- which(st$stage[st$switch_stage %in% "assemble"] == "assemble")
  rev_run(f, c("2", as.character(i + 1L), "1"))   # run again; assemble settings; first other set
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_opts, assemble_switch FROM assemble")[1, ], data.frame(assemble_opts = "big", assemble_switch = 1), ignore_attr = TRUE)
})
test_that("only one set: told how to make another, back at the menu", {
  f <- local_project_fixture("A", assembled = TRUE, topology = "linear", on_disk = "A")
  expect_message(rev_run_loud(f, c("2", "2", "5")), "mitopilot opts set")   # run again; first settings stage; then skip
})
test_that("open in app passes the unit, reports the change, and writes nothing itself", {
  f <- local_project_fixture("A", annotated = TRUE, warnings = 2)
  got <- NULL; mid <- NULL
  local_mocked_bindings(
    cli_app_endpoint = function(opts) list(host = "127.0.0.1", port = 4990L, browser = FALSE),
    cli_run_app = function(path, launch, endpoint) {
      got <<- launch
      DBI::dbExecute(f$con, "UPDATE annotate SET annotate_lock = 1")   # the user locked it in the app
      mid <<- db_dump(f$con)
      TRUE
    })
  expect_equal(rev_run(f, "1"), 0L)
  expect_equal(got, list(mode = "review", focus = list(stage = "annotate", ID = "A", path = 1L, scaffold = 1L)))
  expect_equal(db_dump(f$con), mid)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT COUNT(*) n FROM review_log")$n, 0)
})
test_that("interrupted app returns to the same unit", {
  f <- local_project_fixture("A", annotated = TRUE, warnings = 2); n <- 0
  local_mocked_bindings(cli_app_endpoint = function(opts) list(host = "x", port = 1L, browser = FALSE),
                        cli_run_app = function(...) { n <<- n + 1; FALSE })
  expect_equal(rev_run(f, c("1", "1", "5")), 2L); expect_equal(n, 2)
})
test_that("change report wording", {
  u <- data.frame(ID = "A", path = NA, scaffold = NA, stage = "assemble")
  b <- data.frame(ID = c("A", "B"), path = 1, scaffold = 1, stage = "assemble", locked = FALSE,
                  failed_checks = c("linear", ""), waiting = FALSE, state = "Success")
  a <- b; a$failed_checks[1] <- ""; a$waiting <- c(TRUE, TRUE)
  out <- cli_review_change(b, a, u)
  expect_match(out$lines[1], "A: queued to run again"); expect_match(out$lines[2], "1 other unit")
  expect_equal(out$outcome, "queued")
  expect_match(cli_review_change(b, b, u)$lines[1], "still parked \\(linear\\)")
  expect_match(cli_review_change(b, b[2, ], u)$lines[1], "no longer in the project")
  a <- b; a$stage[1] <- "annotate"; a$failed_checks[1] <- ""; a$state[1] <- "Ready to run"
  out <- cli_review_change(b, a, u)
  expect_equal(out$lines, "A: accepted at assemble; annotate: Ready to run"); expect_equal(out$outcome, "accepted")
  ua <- data.frame(ID = "A", path = 1, scaffold = 1, stage = "annotate")
  out <- cli_review_change(a, b, ua)
  expect_equal(out$lines, "A:1:1: sent back to assemble (linear)"); expect_equal(out$outcome, "sent_back")
})
test_that("--samples: unknown is an error, not parked is skipped; refused during a run", {
  f <- local_project_fixture(c("A", "B"), assembled = TRUE, topology = c("linear", "circular"), on_disk = c("A", "B"))
  expect_equal(cli_main(c("review", "--project", f$path, "--samples", "ZZ")), 1L)
  expect_equal(rev_run(f, character(), "--samples", "B"), 0L)
  local_mocked_bindings(run_active = function(path) "run_x")
  withr::local_options(MitoPilot.cli_interactive = TRUE)
  expect_equal(cli_main(c("review", "--project", f$path)), 1L)
})
test_that("could not accept: a second path is explained in words", {
  f <- local_project_fixture("A", annotated = TRUE, warnings = 2,
                             annotate_units = data.frame(ID = "A", path = c(1, 2), scaffold = 1))
  r <- rev_msgs(f, c("3", "", "3", "", "5"))   # accept 1, accept 2 (blocked), skip 2
  expect_equal(r$code, 2L)
  expect_match(r$msgs, "Could not accept: A:2:1 (another path of this sample", fixed = TRUE)
  expect_match(r$msgs, "keep one path", fixed = TRUE)
  expect_no_match(r$msgs, "multiple_paths", fixed = TRUE)
})
test_that("hold puts the unit on hold and returns 2", {
  f <- local_project_fixture("A", assembled = TRUE, topology = "linear", on_disk = "A")
  expect_equal(rev_run(f, "4"), 2L)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_switch FROM assemble")[[1]], 0)
  expect_match(project_status(f$con, f$dir_out)$failed_checks, "on_hold")
})
test_that("--stage limits the walk-through to that stage", {
  f <- local_project_fixture(c("A", "B"), annotated = TRUE, warnings = 2)
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 0 WHERE ID = 'B'")
  r <- rev_msgs(f, "5", "--stage", "annotate")
  expect_equal(r$code, 2L)
  expect_match(r$msgs, "[1 of 1] A:1:1", fixed = TRUE); expect_no_match(r$msgs, "] B", fixed = TRUE)
  r <- rev_msgs(f, "5", "--stage", "assemble")
  expect_match(r$msgs, "[1 of 1] B  stage: assemble", fixed = TRUE)
})
