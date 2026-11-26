db_dump <- function(con) {
  tb <- setdiff(DBI::dbListTables(con), "sqlite_sequence")
  lapply(stats::setNames(nm = tb), function(t) DBI::dbReadTable(con, t))
}

opts <- function(f, ...) invisible(suppressMessages(cli_cmd_opts(c(..., "--project", f$path))))

units_fixture <- function(ids, ...) {
  local_project_fixture(ids, annotate_units = data.frame(ID = ids, path = 1, scaffold = 1), ..., env = parent.frame())
}

export_file <- function(f) {
  fn <- tempfile(fileext = ".json")
  opts(f, "export", fn)
  fn
}

read_file <- function(fn) jsonlite::fromJSON(fn, simplifyVector = FALSE)

write_file <- function(x) {
  fn <- tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(x, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA), fn)
  fn
}

test_that("export then apply on the same project is a no-op", {
  f <- units_fixture(c("A", "B"))
  opts(f, "set", "pre", "fast", "--cpus", "8")
  opts(f, "assign", "pre", "fast", "--samples", "A")
  fn <- export_file(f)
  x <- read_file(fn)
  expect_equal(x$project_type, "reads")
  expect_equal(x$sets$pre$fast$cpus, 8)
  expect_null(x$sets$pre$default$dedup)
  expect_null(x$sets$curate$default$custom_db)
  expect_null(x$sets$annotate$default$ref_dir)
  expect_equal(x$assignments[[1]]$pre, "fast")
  before <- db_dump(f$con)
  msg <- testthat::capture_messages(st <- cli_cmd_opts(c("apply", fn, "--yes", "--project", f$path)))
  expect_equal(st, 0L)
  expect_true(any(grepl("No changes", msg)))
  expect_equal(db_dump(f$con), before)
})

test_that("export from A, apply to fresh B", {
  a <- units_fixture(c("A", "B"))
  opts(a, "set", "pre", "fast", "--cpus", "8")
  opts(a, "set", "assemble", "mf", "--assembler", "MitoFinder")
  opts(a, "set", "annotate", "a2", "--use-arwen")
  opts(a, "set", "export", "t2", "--fasta-header", "{seqid} x")
  opts(a, "assign", "pre", "fast", "--samples", "A")
  opts(a, "assign", "annotate", "a2", "--samples", "A")
  opts(a, "assign", "export", "t2")
  suppressMessages(cli_cmd_rules(c("--min-coverage", "5", "--accept-linear", "--project", a$path)))
  fa <- read_file(export_file(a))
  b <- units_fixture(c("A", "C"))
  msg <- testthat::capture_messages(st <- cli_cmd_opts(c("apply", export_file(a), "--yes", "--project", b$path)))
  expect_equal(st, 0L)
  expect_true(any(grepl("not in the project.*B", msg)))
  fb <- read_file(export_file(b))
  expect_equal(fb[c("project_type", "quality_checks", "export_template", "sets")],
               fa[c("project_type", "quality_checks", "export_template", "sets")])
  ida <- vapply(fa$assignments, `[[`, "", "ID")
  idb <- vapply(fb$assignments, `[[`, "", "ID")
  expect_equal(fb$assignments[idb == "A"], fa$assignments[ida == "A"])
})

test_that("bad items fail by name and leave the database unchanged", {
  f <- units_fixture("A")
  x <- read_file(export_file(f))
  before <- db_dump(f$con)
  apply_x <- function(y) cli_cmd_opts(c("apply", write_file(y), "--yes", "--project", f$path))
  y <- x
  y$sets$asemble <- y$sets$assemble
  expect_error(apply_x(y), "asemble", class = "mitopilot_cli_error")
  y <- x
  y$sets$pre$default$cpu <- 2
  expect_error(apply_x(y), "cpu", class = "mitopilot_cli_error")
  y <- x
  y$project_type <- "userAsmb"
  expect_error(apply_x(y), "userAsmb", class = "mitopilot_cli_error")
  y <- x
  y$sets$pre$p2 <- list(cpus = 2)
  y$sets$orf$o2 <- list(orf_min_len = 1)
  expect_error(apply_x(y), "orf_min_len", class = "mitopilot_cli_error")
  y <- x
  y$assignments[[1]]$pre <- "nope"
  expect_error(apply_x(y), "nope", class = "mitopilot_cli_error")
  expect_equal(db_dump(f$con), before)
})

test_that("--dry-run prints the change list and writes nothing", {
  f <- units_fixture("A")
  x <- read_file(export_file(f))
  x$sets$pre$default$cpus <- 8
  x$sets$pre$big <- list(memory = 64)
  fn <- write_file(x)
  before <- db_dump(f$con)
  msg <- testthat::capture_messages(st <- cli_cmd_opts(c("apply", fn, "--dry-run", "--project", f$path)))
  expect_equal(st, 0L)
  expect_true(any(grepl("cpus: 4 -> 8", msg, fixed = TRUE)))
  expect_true(any(grepl("memory: 16 -> 64", msg, fixed = TRUE)))
  expect_equal(db_dump(f$con), before)
})

test_that("apply that reruns finished units needs --yes when not interactive", {
  withr::local_options(MitoPilot.cli_interactive = FALSE)
  f <- units_fixture(c("A", "B"), assembled = TRUE)
  x <- read_file(export_file(f))
  x$sets$pre$default$cpus <- 8
  x$quality_checks$min_coverage <- 3
  fn <- write_file(x)
  before <- db_dump(f$con)
  expect_error(cli_cmd_opts(c("apply", fn, "--project", f$path)), "2 finished", class = "mitopilot_needs_confirm")
  expect_equal(db_dump(f$con), before)
  msg <- testthat::capture_messages(st <- cli_cmd_opts(c("apply", fn, "--yes", "--project", f$path)))
  expect_equal(st, 0L)
  expect_equal(get_opts_set(f$con, "pre", "default")$cpus, 8)
  expect_equal(project_settings(f$con)$min_mean_depth, 3)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_switch FROM assemble")[[1]], c(1, 1))
})

settings_for_init <- function() {
  f <- units_fixture("A")
  opts(f, "set", "assemble", "fast", "--cpus", "2")
  opts(f, "set", "pre", "p8", "--memory", "8")
  suppressMessages(cli_cmd_rules(c("--min-coverage", "4", "--project", f$path)))
  x <- read_file(export_file(f))
  x$assignments <- list()
  write_file(x)
}

test_that("init --test reads --settings creates the project with the file's sets", {
  local_mocked_bindings(check_nextflow_version = function(...) invisible(NULL))
  fn <- settings_for_init()
  proj <- file.path(withr::local_tempdir(), "p")
  suppressMessages(st <- cli_cmd_init(c(proj, "--test", "reads", "--n", "2", "--no-metadata", "--settings", fn)))
  expect_equal(st, 0L)
  p <- open_project(proj)
  withr::defer(DBI::dbDisconnect(p$con))
  expect_equal(get_opts_set(p$con, "assemble", "fast")$cpus, 2)
  expect_equal(get_opts_set(p$con, "pre", "p8")$memory, 8)
  expect_equal(project_settings(p$con)$min_mean_depth, 4)
  bad <- read_file(fn)
  bad$sets$pre$default$cpus <- 0
  proj2 <- file.path(dirname(proj), "p2")
  expect_error(cli_cmd_init(c(proj2, "--test", "reads", "--n", "2", "--no-metadata", "--settings", write_file(bad))),
               "at least 1", class = "mitopilot_cli_error")
  expect_false(dir.exists(proj2))
})

test_that("mapping column assigns a set", {
  local_mocked_bindings(check_nextflow_version = function(...) invisible(NULL))
  fn <- settings_for_init()
  td <- withr::local_tempdir()
  dir.create(file.path(td, "reads"))
  m <- utils::read.csv(app_sys("test_data", "mapping_test.csv"))[1:2, c("ID", "Taxon", "R1", "R2")]
  file.copy(app_sys("test_data", c(m$R1, m$R2)), file.path(td, "reads"))
  m$assemble_opts <- c("fast", "")
  utils::write.csv(m, file.path(td, "m.csv"), row.names = FALSE)
  proj <- file.path(td, "p")
  init <- function(p, map) {
    cli_cmd_init(c(p, "--mapping", map, "--data", file.path(td, "reads"), "--no-metadata", "--settings", fn))
  }
  expect_equal(suppressMessages(init(proj, file.path(td, "m.csv"))), 0L)
  p <- open_project(proj)
  withr::defer(DBI::dbDisconnect(p$con))
  expect_equal(DBI::dbGetQuery(p$con, "SELECT assemble_opts FROM assemble ORDER BY ID")[[1]], c("fast", "default"))
  expect_false("assemble_opts" %in% DBI::dbListFields(p$con, "samples"))
  m$assemble_opts[2] <- "ghost"
  utils::write.csv(m, file.path(td, "m2.csv"), row.names = FALSE)
  expect_error(init(file.path(td, "p2"), file.path(td, "m2.csv")), "ghost", class = "mitopilot_cli_error")
  expect_false(dir.exists(file.path(td, "p2")))
})
