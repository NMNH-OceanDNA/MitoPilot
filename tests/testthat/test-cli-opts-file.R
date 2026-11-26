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
  expect_identical(x$sets$curate$default$custom_db, "")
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
  expect_error(apply_x(y), "nope.*Sets: default", class = "mitopilot_cli_error")
  y <- x
  y$sets$export$t2 <- utils::modifyList(y$sets$export$default, list(start_aa = 12))
  expect_error(apply_x(y), "start_aa", class = "mitopilot_cli_error")
  expect_equal(db_dump(f$con), before)
})

test_that("a set that fails a project check leaves the earlier sets unwritten", {
  f <- units_fixture(c("A", "B"))
  x <- read_file(export_file(f))
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'A'")
  x$quality_checks$min_coverage <- 3
  x$sets$pre <- list(p2 = list(cpus = 2), default = list(cpus = 8))
  before <- db_dump(f$con)
  expect_error(cli_cmd_opts(c("apply", write_file(x), "--yes", "--project", f$path)), "accepted",
               class = "mitopilot_cli_error")
  expect_equal(db_dump(f$con), before)
})

test_that("interactive apply asks once for the whole file", {
  withr::local_options(MitoPilot.cli_interactive = TRUE)
  n <- 0L
  local_mocked_bindings(cli_readline = function(prompt) {
    n <<- n + 1L
    "y"
  })
  f <- units_fixture(c("A", "B"), assembled = TRUE)
  x <- read_file(export_file(f))
  x$sets$pre$default$cpus <- 8
  x$sets$assemble$a2 <- list(cpus = 2)
  x$assignments[[1]]$assemble <- "a2"
  suppressMessages(st <- cli_cmd_opts(c("apply", write_file(x), "--project", f$path)))
  expect_equal(st, 0L)
  expect_equal(n, 1L)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_opts FROM assemble ORDER BY ID")[[1]], c("a2", "default"))
})

test_that("custom curation databases and mapper flags survive the round trip", {
  db <- file.path(withr::local_tempdir(), "mydb")
  dir.create(file.path(db, "featureProt"), recursive = TRUE)
  a <- units_fixture("A")
  opts(a, "set", "curate", "c2", "--custom-db", db)
  opts(a, "set", "assemble", "m2", "--assembler", "MapToRef", "--maptoref-mapper", "bwa-mem",
       "--maptoref=--very-sensitive-local")
  expect_equal(get_opts_set(a$con, "assemble", "m2")$maptoref, "--very-sensitive-local")
  fa <- read_file(export_file(a))
  expect_equal(fa$sets$curate$c2$custom_db, db)
  expect_identical(fa$sets$curate$default$custom_db, "")
  b <- units_fixture("A")
  expect_equal(opts(b, "apply", export_file(a), "--yes"), 0L)
  q <- "SELECT ref_dir, ref_db FROM curate_opts WHERE curate_opts = 'c2'"
  expect_equal(DBI::dbGetQuery(b$con, q), DBI::dbGetQuery(a$con, q))
  expect_equal(read_file(export_file(b))$sets, fa$sets)
  before <- db_dump(b$con)
  expect_equal(opts(b, "apply", export_file(b), "--yes"), 0L)
  expect_equal(db_dump(b$con), before)
})

test_that("units not in the project are listed as units", {
  f <- units_fixture("A")
  x <- read_file(export_file(f))
  x$assignments <- list(list(ID = "A", path = 2L, scaffold = 1L, annotate = "default"))
  msg <- testthat::capture_messages(cli_cmd_opts(c("apply", write_file(x), "--dry-run", "--project", f$path)))
  expect_true(any(grepl("Units in the file that are not in the project (skipped): A:2:1", msg, fixed = TRUE)))
  expect_false(any(grepl("Samples in the file", msg)))
})

test_that("export into a missing folder fails plainly", {
  f <- units_fixture("A")
  expect_error(opts(f, "export", file.path(f$path, "nope", "s.json")), "folder", class = "mitopilot_cli_error")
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
  bad <- read_file(fn)
  bad$sets$curate$cx <- list(custom_db = "/no/such/db")
  expect_error(cli_cmd_init(c(proj2, "--test", "reads", "--n", "2", "--no-metadata", "--settings", write_file(bad))),
               "not a curation database", class = "mitopilot_cli_error")
  expect_false(dir.exists(proj2))
})

test_that("init says plainly when the project was made but the settings were not applied", {
  local_mocked_bindings(check_nextflow_version = function(...) invisible(NULL),
                        cli_opts_file_plan = function(...) cli_fail("late problem"))
  fn <- settings_for_init()
  proj <- file.path(withr::local_tempdir(), "p")
  err <- tryCatch(suppressMessages(cli_cmd_init(c(proj, "--test", "reads", "--n", "1", "--no-metadata", "--settings", fn))),
                  mitopilot_cli_error = function(e) conditionMessage(e))
  expect_match(err, "project was made")
  expect_match(err, "late problem")
  expect_match(err, paste0("mitopilot opts apply ", fn), fixed = TRUE)
  expect_true(file.exists(file.path(proj, ".sqlite")))
})

test_that("mapping column assigns a set", {
  local_mocked_bindings(check_nextflow_version = function(...) invisible(NULL))
  fn <- settings_for_init()
  td <- withr::local_tempdir()
  dir.create(file.path(td, "reads"))
  m <- utils::read.csv(app_sys("test_data", "mapping_test.csv"))[1:2, c("ID", "Taxon", "R1", "R2")]
  file.copy(app_sys("test_data", c(m$R1, m$R2)), file.path(td, "reads"))
  m$assemble_opts <- c("fast", "")
  m$Notes <- c("NA", "")
  utils::write.csv(m, file.path(td, "m.csv"), row.names = FALSE)
  proj <- file.path(td, "p")
  tmp_before <- list.files(tempdir(), pattern = "\\.csv$")
  init <- function(p, map) {
    cli_cmd_init(c(p, "--mapping", map, "--data", file.path(td, "reads"), "--no-metadata", "--settings", fn))
  }
  expect_equal(suppressMessages(init(proj, file.path(td, "m.csv"))), 0L)
  p <- open_project(proj)
  withr::defer(DBI::dbDisconnect(p$con))
  expect_equal(DBI::dbGetQuery(p$con, "SELECT assemble_opts FROM assemble ORDER BY ID")[[1]], c("fast", "default"))
  expect_false("assemble_opts" %in% DBI::dbListFields(p$con, "samples"))
  expect_equal(utils::read.csv(file.path(proj, "mapping.csv"), na.strings = character())$Notes, c("NA", ""))
  expect_length(setdiff(list.files(tempdir(), pattern = "\\.csv$"), tmp_before), 0)
  m$assemble_opts[2] <- "ghost"
  utils::write.csv(m, file.path(td, "m2.csv"), row.names = FALSE)
  expect_error(init(file.path(td, "p2"), file.path(td, "m2.csv")), "ghost", class = "mitopilot_cli_error")
  expect_false(dir.exists(file.path(td, "p2")))
})

test_that("a project's own file applies even with values the app stored outside the limits", {
  f <- units_fixture(c("A", "B"))
  DBI::dbExecute(f$con, "UPDATE blast_opts SET max_target_seqs = 100")
  DBI::dbExecute(f$con, "UPDATE pre_opts SET cpus = 6.5")
  fn <- export_file(f)
  before <- db_dump(f$con)
  expect_equal(opts(f, "apply", fn, "--yes"), 0L)
  expect_equal(db_dump(f$con), before)
  x <- read_file(fn)
  x$sets$blast$default$max_target_seqs <- 60
  e <- expect_error(opts(f, "apply", write_file(x), "--yes"), class = "mitopilot_cli_error")
  expect_match(conditionMessage(e), "In blast settings set 'default': blast max_target_seqs: 60 is out of range", fixed = TRUE)
  expect_false(grepl("cpus", conditionMessage(e)))
  expect_equal(db_dump(f$con), before)
})

test_that("init refuses such a file, naming the set and the setting", {
  local_mocked_bindings(check_nextflow_version = function(...) invisible(NULL))
  f <- units_fixture("A")
  DBI::dbExecute(f$con, "UPDATE blast_opts SET max_target_seqs = 100")
  proj <- file.path(withr::local_tempdir(), "p")
  e <- expect_error(cli_cmd_init(c(proj, "--test", "reads", "--n", "1", "--no-metadata", "--settings", export_file(f))),
                    class = "mitopilot_cli_error")
  expect_match(conditionMessage(e), "Fix them in the settings file and run init again", fixed = TRUE)
  expect_match(conditionMessage(e), "In blast settings set 'default': blast max_target_seqs: 100 is out of range", fixed = TRUE)
  expect_false(dir.exists(proj))
})

test_that("a set name the app allows is refused in a file with a rename hint", {
  f <- units_fixture("A")
  x <- read_file(export_file(f))
  x$sets$pre[["low mem"]] <- list(cpus = 2)
  g <- units_fixture("A")
  e <- expect_error(opts(g, "apply", write_file(x), "--yes"), class = "mitopilot_cli_error")
  expect_match(conditionMessage(e), "Rename the set in the file, both under \"sets\" and in \"assignments\"", fixed = TRUE)
})

test_that("a curation set on the bundled database switches a custom one back", {
  db <- file.path(withr::local_tempdir(), "mydb")
  dir.create(file.path(db, "featureProt"), recursive = TRUE)
  a <- units_fixture("A")
  b <- units_fixture("A")
  opts(b, "set", "curate", "default", "--custom-db", db)
  expect_equal(opts(b, "apply", export_file(a), "--yes"), 0L)
  expect_equal(DBI::dbGetQuery(b$con, "SELECT ref_db FROM curate_opts")$ref_db, CURATE_BUNDLED_DB)
})

test_that("init reports the project when applying fails with a plain error", {
  local_mocked_bindings(check_nextflow_version = function(...) invisible(NULL),
                        cli_opts_file_plan = function(...) stop("database is locked"))
  fn <- settings_for_init()
  proj <- file.path(withr::local_tempdir(), "p")
  err <- tryCatch(suppressMessages(cli_cmd_init(c(proj, "--test", "reads", "--n", "1", "--no-metadata", "--settings", fn))),
                  mitopilot_cli_error = function(e) conditionMessage(e))
  expect_match(err, "project was made")
  expect_match(err, "database is locked")
})

test_that("yes/no settings in a file take the same words as the command line", {
  f <- units_fixture("A")
  x <- read_file(export_file(f))
  x$sets$blast$default$run_blast <- "no"
  x$sets$blast$default$remote_fallback <- "Yes"
  expect_equal(opts(f, "apply", write_file(x), "--yes"), 0L)
  expect_equal(get_opts_set(f$con, "blast", "default")[c("run_blast", "remote_fallback")], list(run_blast = 0L, remote_fallback = 1L))
  x$sets$blast$default$run_blast <- "maybe"
  before <- db_dump(f$con)
  expect_error(opts(f, "apply", write_file(x), "--yes"), "run_blast: must be yes or no, got 'maybe'", class = "mitopilot_cli_error")
  expect_equal(db_dump(f$con), before)
})

test_that("a pre-1.6.0 project's own file changes nothing and requeues nothing", {
  f <- units_fixture("A", annotated = TRUE)
  DBI::dbExecute(f$con, "UPDATE annotate SET annotate_lock = 0")
  DBI::dbExecute(f$con, "UPDATE curate_opts SET params = ?", params = list(old_curate_params()))
  fn <- export_file(f)
  before <- db_dump(f$con)
  msg <- testthat::capture_messages(cli_cmd_opts(c("apply", fn, "--yes", "--project", f$path)))
  expect_equal(msg, "No changes\n")
  expect_equal(db_dump(f$con), before)
})
