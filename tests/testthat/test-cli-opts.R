db_dump <- function(con) {
  tb <- setdiff(DBI::dbListTables(con), "sqlite_sequence")
  lapply(stats::setNames(nm = tb), function(t) DBI::dbReadTable(con, t))
}

opts <- function(f, ...) invisible(suppressMessages(cli_cmd_opts(c(..., "--project", f$path))))

test_that("set creates a copy of default with one change", {
  f <- local_project_fixture(c("A", "B"))
  expect_equal(opts(f, "set", "pre", "lowmem", "--memory", "8"), 0L)
  got <- get_opts_set(f$con, "pre", "lowmem")
  def <- get_opts_set(f$con, "pre", "default")
  expect_equal(got$memory, 8)
  expect_equal(got[setdiff(names(def), "memory")], def[setdiff(names(def), "memory")])
  expect_equal(def$memory, 16)
  before <- db_dump(f$con)
  expect_error(opts(f, "set", "pre", "x2", "--from", "nope", "--cpus", "2"), "default", class = "mitopilot_cli_error")
  expect_error(opts(f, "set", "pre", "bad name", "--cpus", "2"), class = "mitopilot_cli_error")
  expect_equal(db_dump(f$con), before)
})

test_that("set parses flag forms", {
  f <- local_project_fixture("A")
  opts(f, "set", "blast", "b1", "--no-run-blast")
  opts(f, "set", "blast", "b2", "--run-blast=no")
  opts(f, "set", "blast", "b3", "--Run_Blast=no")
  opts(f, "set", "blast", "b4", "--from", "b3", "--Run_Blast")
  rb <- function(n) get_opts_set(f$con, "blast", n)$run_blast
  expect_equal(c(rb("b1"), rb("b2"), rb("b3"), rb("b4")), c(0, 0, 0, 1))
  expect_error(opts(f, "set", "blast", "b5", "--run-blast=maybe"), class = "mitopilot_cli_error")
})

test_that("text starting with dashes", {
  f <- local_project_fixture("A")
  expect_equal(opts(f, "set", "pre", "p2", "--fastp=--trim_poly_g --dedup"), 0L)
  got <- get_opts_set(f$con, "pre", "p2")
  expect_match(got$fastp, "--trim_poly_g")
  expect_true(got$dedup)
  before <- db_dump(f$con)
  expect_error(opts(f, "set", "pre", "p3", "--fastp", "--trim_poly_g"), "--fastp=\"", fixed = TRUE)
  expect_equal(db_dump(f$con), before)
})

test_that("values the window would block are refused with the allowed range", {
  f <- local_project_fixture("A")
  before <- db_dump(f$con)
  expect_error(opts(f, "set", "blast", "default", "--max-target-seqs", "500"), "1 to 50", class = "mitopilot_cli_error")
  expect_error(opts(f, "set", "pre", "default", "--cpus", "0"), "at least 1", class = "mitopilot_cli_error")
  expect_error(opts(f, "set", "pre", "new", "--cpus", "many"), "int", class = "mitopilot_cli_error")
  expect_error(opts(f, "set", "blast", "default", "--taxids", "7711;x"), "taxon", class = "mitopilot_cli_error")
  expect_equal(db_dump(f$con), before)
  a <- local_userasmb_project()
  before <- db_dump(a$con)
  expect_error(opts(a, "set", "find-mito", "default", "--min-identity", "150"), "0 to 100", class = "mitopilot_cli_error")
  expect_equal(db_dump(a$con), before)
})

test_that("settings that do not belong to the project are refused, hidden ones noted", {
  f <- local_project_fixture("A")
  before <- db_dump(f$con)
  expect_error(opts(f, "set", "circularize", "default", "--attempt"), "annotate", class = "mitopilot_cli_error")
  expect_error(opts(f, "set", "pre", "default", "--cpu", "4"), "cpus", class = "mitopilot_cli_error")
  expect_error(opts(f, "set", "annotate", "a2", "--ref-dir", "/x"), "use_mitos", class = "mitopilot_cli_error")
  expect_equal(db_dump(f$con), before)
  msg <- testthat::capture_messages(
    cli_cmd_opts(c("set", "assemble", "mf", "--assembler", "MitoFinder", "--getOrganelle=-R 5", "--project", f$path)))
  expect_true(any(grepl("getOrganelle.*no effect", msg)))
  expect_equal(get_opts_set(f$con, "assemble", "mf")$getOrganelle, "-R 5")
  a <- local_userasmb_project()
  before <- db_dump(a$con)
  expect_error(opts(a, "set", "assemble", "user", "--getOrganelle", "x"), "join_scaffolds", class = "mitopilot_cli_error")
  expect_error(opts(a, "set", "assemble", "a2", "--min-assembly-length", "900"), class = "mitopilot_cli_error")
  expect_equal(db_dump(a$con), before)
})

test_that("locked samples block edits and assigns, nothing written", {
  f <- local_project_fixture(c("A", "B"))
  opts(f, "set", "pre", "p2", "--cpus", "2")
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'A'")
  before <- db_dump(f$con)
  expect_error(opts(f, "set", "pre", "default", "--cpus", "8", "--yes"), "A", class = "mitopilot_cli_error")
  e <- expect_error(opts(f, "assign", "pre", "p2", "--samples", "A,B", "--yes"), class = "mitopilot_cli_error")
  expect_match(conditionMessage(e), "A")
  expect_match(conditionMessage(e), "requeue")
  expect_equal(db_dump(f$con), before)
})

test_that("editing a used set requeues its users", {
  f <- local_project_fixture(c("A", "B"), assembled = TRUE)
  withr::local_options(MitoPilot.cli_interactive = FALSE)
  before <- db_dump(f$con)
  expect_error(opts(f, "set", "pre", "default", "--cpus", "8"), class = "mitopilot_needs_confirm")
  expect_equal(db_dump(f$con), before)
  expect_equal(opts(f, "set", "pre", "default", "--cpus", "8", "--yes"), 0L)
  expect_equal(get_opts_set(f$con, "pre", "default")$cpus, 8)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_switch FROM assemble")[[1]], c(1, 1))
})

test_that("set with no settings prints the set and changes nothing", {
  f <- local_project_fixture("A")
  before <- db_dump(f$con)
  out <- capture.output(st <- opts(f, "set", "pre", "default"))
  expect_equal(st, 0L)
  expect_true(any(grepl("cpus", out)))
  expect_equal(db_dump(f$con), before)
})

test_that("assign --all and assign --samples", {
  f <- local_project_fixture(c("A", "B"))
  opts(f, "set", "pre", "p2", "--cpus", "2")
  expect_error(opts(f, "assign", "pre", "p2", "--samples", "A,Z"), "Z", class = "mitopilot_cli_error")
  expect_error(opts(f, "assign", "pre", "nope", "--all"), "p2", class = "mitopilot_cli_error")
  expect_equal(opts(f, "assign", "pre", "p2", "--samples", "A"), 0L)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT pre_opts FROM preprocess ORDER BY ID")[[1]], c("p2", "default"))
  expect_equal(opts(f, "assign", "pre", "p2", "--all"), 0L)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT pre_opts FROM preprocess ORDER BY ID")[[1]], c("p2", "p2"))

  u <- data.frame(ID = "A", path = 1, scaffold = 1:2)
  g <- local_project_fixture("A", annotate_units = u)
  opts(g, "set", "orf", "o2", "--use-orffinder")
  expect_equal(opts(g, "assign", "orf", "o2", "--samples", "A"), 0L)
  expect_equal(DBI::dbGetQuery(g$con, "SELECT orf_opts FROM annotate ORDER BY scaffold")[[1]], c("o2", "o2"))
  opts(g, "set", "orf", "o3", "--orf-min-len", "400")
  expect_equal(opts(g, "assign", "orf", "o3", "--samples", "A:1:2"), 0L)
  expect_equal(DBI::dbGetQuery(g$con, "SELECT orf_opts FROM annotate ORDER BY scaffold")[[1]], c("o2", "o3"))
})

test_that("assign of finished samples needs confirmation", {
  f <- local_project_fixture(c("A", "B"), assembled = TRUE)
  withr::local_options(MitoPilot.cli_interactive = FALSE)
  opts(f, "set", "blast", "b2", "--max-target-seqs", "3")
  before <- db_dump(f$con)
  expect_error(opts(f, "assign", "blast", "b2", "--samples", "A"), class = "mitopilot_needs_confirm")
  expect_equal(db_dump(f$con), before)
  expect_equal(opts(f, "assign", "blast", "b2", "--samples", "A", "--yes"), 0L)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_switch FROM assemble ORDER BY ID")[[1]], c(1, 2))
})

test_that("assign export lab sets the active template", {
  f <- local_project_fixture("A")
  opts(f, "set", "export", "lab", "--fasta-header", "{seqid} [organism={Taxon}]")
  expect_equal(opts(f, "assign", "export", "lab"), 0L)
  expect_equal(export_last_template(f$con), "lab")
  out <- capture.output(opts(f, "show", "export", "--json"))
  j <- jsonlite::fromJSON(paste(out, collapse = "\n"))
  expect_length(j, 7)
  expect_equal(j$fasta_header, "{seqid} [organism={Taxon}]")
})

test_that("refused while a run is active", {
  f <- local_project_fixture("A")
  local_mocked_bindings(run_active = function(...) "assemble_20261125_101500")
  before <- db_dump(f$con)
  expect_equal(suppressMessages(cli_main(c("opts", "set", "pre", "p2", "--cpus", "2", "--project", f$path))), 1L)
  expect_equal(suppressMessages(cli_main(c("opts", "assign", "pre", "default", "--all", "--project", f$path))), 1L)
  expect_equal(db_dump(f$con), before)
})

test_that("show --json output parses", {
  f <- local_project_fixture("A")
  out <- capture.output(opts(f, "show", "pre", "default", "--json"))
  j <- jsonlite::fromJSON(paste(out, collapse = "\n"))
  expect_equal(j$cpus, 4)
  expect_false(j$dedup)
})

test_that("list and show print sets, values, and defaults", {
  f <- local_project_fixture(c("A", "B"))
  out <- capture.output(opts(f, "list"))
  expect_true(any(grepl("^pre", out)))
  expect_true(any(grepl("default.*2", out)))
  out <- capture.output(opts(f, "show", "assemble"))
  expect_true(any(grepl("maptoref_mapper.*no effect", out)))
  expect_error(opts(f, "show", "pre", "nope"), "default", class = "mitopilot_cli_error")
})

test_that("curation target refresh is reported", {
  f <- local_project_fixture("A")
  msg <- testthat::capture_messages(cli_cmd_opts(c("set", "curate", "c2", "--target", "fish_mito", "--project", f$path)))
  expect_true(any(grepl("thresholds", msg)))
})

test_that("help TOOL prints bundled help", {
  out <- capture.output(st <- cli_cmd_opts(c("help", "fastp")))
  expect_equal(st, 0L)
  expect_true(length(out) > 3)
  expect_error(cli_cmd_opts(c("help", "nope")), "fastp", class = "mitopilot_cli_error")
})

test_that("change and assign run inside a caller's transaction", {
  f <- local_project_fixture(c("A", "B"), assembled = TRUE)
  proj <- open_project(f$path)
  on.exit(DBI::dbDisconnect(proj$con))
  before <- db_dump(f$con)
  expect_error(DBI::dbWithTransaction(proj$con, suppressMessages({
    cli_opts_change(proj, "pre", "p2", list(cpus = 2))
    cli_opts_assign(proj, "pre", "p2", "A", yes = TRUE)
    cli_opts_change(proj, "pre", "p3", list(cpus = 0))
  })), "at least 1")
  expect_equal(db_dump(f$con), before)
  n <- DBI::dbWithTransaction(proj$con, suppressMessages(
    cli_opts_change(proj, "pre", "default", list(memory = 8), yes = TRUE)))
  expect_equal(n, 2L)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_switch FROM assemble")[[1]], c(1, 1))
})

test_that("assign checks its units and counts the rows it updated", {
  f <- local_project_fixture(c("A", "B"), annotate_units = data.frame(ID = c("A", "B"), path = 1, scaffold = 1))
  proj <- open_project(f$path)
  on.exit(DBI::dbDisconnect(proj$con))
  before <- db_dump(f$con)
  expect_error(cli_opts_assign(proj, "annotate", "default", "A"), "path", class = "mitopilot_cli_error")
  expect_error(cli_opts_assign(proj, "pre", "default", c("A", "Z")), "Z", class = "mitopilot_cli_error")
  expect_error(cli_opts_assign(proj, "annotate", "default", data.frame(ID = "A", path = 9, scaffold = 1)),
               "A:9:1", class = "mitopilot_cli_error")
  expect_equal(db_dump(f$con), before)
  expect_equal(suppressMessages(cli_opts_assign(proj, "pre", "default", c("A", "A", "B"))), 2L)
})

test_that("changing the mapper drops the old mapper's default flags", {
  f <- local_project_fixture("A")
  opts(f, "set", "assemble", "m2", "--assembler", "MapToRef", "--maptoref-mapper", "bwa-aln")
  expect_equal(get_opts_set(f$con, "assemble", "m2")$maptoref, "-l 1024 -n 0.01 -o 2")
  opts(f, "set", "assemble", "m2", "--maptoref", "-n 0.04")
  opts(f, "set", "assemble", "m2", "--maptoref-mapper", "bowtie2")
  expect_equal(get_opts_set(f$con, "assemble", "m2")$maptoref, "-n 0.04")
})
