test_that("opts commands work on an old project brought up to date", {
  f <- local_old_project()
  out <- function(...) paste(capture.output(suppressMessages(cli_cmd_opts(c(..., "--project", f$path)))), collapse = "\n")
  expect_match(out("list"), "curate")
  for (s in opts_stages("reads")$stage) expect_match(out("show", s), paste0(s, " settings set 'default'"), label = s)
  fn <- tempfile(fileext = ".json")
  expect_equal(opts(f, "export", fn), 0L)
  expect_identical(DBI::dbGetQuery(f$con, "SELECT params FROM curate_opts")$params, old_curate_params())
  expect_equal(DBI::dbGetQuery(f$con, "SELECT ref_db FROM annotate_opts")$ref_db, "Metazoa_RefSeq235")
  DBI::dbExecute(f$con, "UPDATE annotate SET annotate_switch = 2")
  before <- db_dump(f$con)
  msg <- testthat::capture_messages(cli_cmd_opts(c("apply", fn, "--yes", "--project", f$path)))
  expect_equal(msg, "No changes\n")
  expect_equal(db_dump(f$con), before)
  sets <- list(pre = c("--cpus", "3"), assemble = c("--max-paths", "4"), blast = "--no-run-blast",
               annotate = c("--ref-db", "Metazoa_RefSeq89"), curate = c("--genetic-code", "5"),
               orf = "--use-orffinder", export = c("--start-aa", "8"))
  for (s in names(sets)) {
    expect_equal(opts(f, "set", s, "new", sets[[s]]), 0L, label = s)
    expect_equal(opts(f, "set", s, "default", sets[[s]], "--yes"), 0L, label = s)
    if (s != "export") expect_equal(opts(f, "assign", s, "new", "--all", "--yes"), 0L, label = s)
  }
  expect_equal(get_opts_set(f$con, "curate", "default")$genetic_code, "5")
  expect_equal(DBI::dbGetQuery(f$con, "SELECT orf_opts FROM annotate")$orf_opts, "new")
  g <- local_project_fixture("A", annotate_units = data.frame(ID = "A", path = 1, scaffold = 1))
  expect_equal(opts(f, "export", fn), 0L)
  expect_equal(opts(g, "apply", fn, "--yes"), 0L)
  fg <- tempfile(fileext = ".json")
  opts(g, "export", fg)
  strip <- function(x) x[setdiff(names(x), "mitopilot")]
  expect_equal(strip(jsonlite::fromJSON(fg, simplifyVector = FALSE)), strip(jsonlite::fromJSON(fn, simplifyVector = FALSE)))
})
