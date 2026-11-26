# Runs `opts edit` with a scripted conversation (a function answer runs at that prompt);
# returns status, messages, and prompts
edit_run <- function(f, input, ..., tty = TRUE) {
  i <- 0L
  prompts <- character()
  local_mocked_bindings(
    cli_is_interactive = function() tty,
    cli_readline = function(prompt) {
      i <<- i + 1L
      prompts <<- c(prompts, prompt)
      if (i > length(input)) stop("script ran out of input")
      x <- input[[i]]
      if (is.function(x)) x() else x
    }
  )
  msg <- testthat::capture_messages(st <- cli_main(c("opts", "edit", ..., "--project", f$path)))
  list(status = st, out = paste(msg, collapse = ""), msg = msg, prompts = prompts, used = i)
}

test_that("edit pre, change cpus, save", {
  f <- local_project_fixture(c("A", "B"))
  r <- edit_run(f, c("1", "1", "1", "8", "s", "y"))
  expect_equal(r$status, 0L)
  expect_equal(r$used, 6L)
  expect_equal(get_opts_set(f$con, "pre", "default")$cpus, 8)
  expect_match(r$out, "mitopilot opts set pre default --cpus 8", fixed = TRUE)
})

test_that("hidden settings appear", {
  f <- local_project_fixture("A")
  before <- db_dump(f$con)
  r <- edit_run(f, c("1", "6", "MapToRef", "q", "y"), "assemble")
  expect_equal(r$status, 0L)
  lists <- grep("1) cpus", r$msg, fixed = TRUE, value = TRUE)
  expect_length(lists, 2)
  expect_false(grepl("maptoref_mapper", lists[1]))
  expect_true(grepl("getOrganelle", lists[1]))
  expect_true(grepl("maptoref_mapper", lists[2]))
  expect_false(grepl("getOrganelle", lists[2]))
  expect_equal(db_dump(f$con), before)
})

test_that("invalid value asks again", {
  f <- local_project_fixture("A")
  r <- edit_run(f, c("1", "1", "0", "8", "s", "y"), "pre")
  expect_equal(r$status, 0L)
  expect_match(r$out, "at least 1")
  expect_equal(sum(grepl("New value", r$prompts)), 2L)
  expect_equal(get_opts_set(f$con, "pre", "default")$cpus, 8)
})

test_that("help, tool help, and blank input keep the value", {
  f <- local_project_fixture("A")
  before <- db_dump(f$con)
  r <- edit_run(f, c("1", "3", "?", "??", "", "q"), "pre")
  expect_equal(r$status, 0L)
  expect_match(r$out, "fastp", ignore.case = TRUE)
  expect_true(sum(grepl("fastp, which trims", r$msg)) >= 2L)
  tool_line <- grep("[a-z]", strsplit(read_tool_help("fastp"), "\n")[[1]], value = TRUE)[2]
  expect_match(r$out, tool_line, fixed = TRUE)
  expect_equal(db_dump(f$con), before)
})

test_that("quit with pending changes writes nothing", {
  f <- local_project_fixture("A")
  before <- db_dump(f$con)
  r <- edit_run(f, c("1", "1", "8", "q", "y"), "pre")
  expect_equal(r$status, 0L)
  expect_equal(r$used, 5L)
  expect_equal(db_dump(f$con), before)
})

test_that("new set copied from default, assigned to typed samples", {
  f <- local_project_fixture(c("A", "B"))
  r <- edit_run(f, c("2", "p2", "2", "8", "s", "y", "2", "A"), "pre")
  expect_equal(r$status, 0L)
  expect_equal(get_opts_set(f$con, "pre", "p2")$memory, 8)
  expect_equal(get_opts_set(f$con, "pre", "p2")$cpus, get_opts_set(f$con, "pre", "default")$cpus)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT pre_opts FROM preprocess ORDER BY ID")[[1]], c("p2", "default"))
  expect_match(r$out, "mitopilot opts set pre p2 --from default --memory 8", fixed = TRUE)
  expect_match(r$out, "mitopilot opts assign pre p2 --samples A", fixed = TRUE)
})

test_that("refuses without a terminal", {
  f <- local_project_fixture("A")
  r <- edit_run(f, character(), "pre", tty = FALSE)
  expect_equal(r$status, 1L)
  expect_match(r$out, "opts set")
  expect_match(r$out, "opts apply")
})

test_that("printed command reproduces the edit", {
  f <- local_project_fixture("A")
  g <- local_project_fixture("A")
  r <- edit_run(f, c("2", "mf", "6", "MitoFinder", "5", "--new-genes --max-contig 1", "9", "yes", "s", "y", "3"),
                "assemble")
  expect_equal(r$status, 0L)
  cmd <- regmatches(r$out, regexpr("mitopilot opts set [^\n]+", r$out))
  expect_match(cmd, "--from default", fixed = TRUE)
  cmd <- gsub(f$path, g$path, cmd, fixed = TRUE)
  args <- system(paste("printf '%s\\n'", sub("^mitopilot ", "", cmd)), intern = TRUE)
  expect_equal(suppressMessages(cli_main(args)), 0L)
  got <- get_opts_set(f$con, "assemble", "mf")
  expect_equal(got$assembler, "MitoFinder")
  expect_equal(got$mitofinder, "--new-genes --max-contig 1")
  expect_equal(got$join_scaffolds, 1)
  expect_equal(get_opts_set(g$con, "assemble", "mf"), got)
})

test_that("locked set is refused when chosen; user-assembly offers no new assemble set", {
  f <- local_project_fixture(c("A", "B"))
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'A'")
  before <- db_dump(f$con)
  r <- edit_run(f, c("1", "3"), "pre")
  expect_match(r$out, "used by accepted samples", fixed = TRUE)
  expect_false(any(grepl("New value", r$prompts)))
  expect_equal(db_dump(f$con), before)
  a <- local_userasmb_project()
  r <- edit_run(a, c("2"), "assemble")
  expect_false(grepl("new settings set", r$out, ignore.case = TRUE))
})

test_that("new export template can be made active", {
  f <- local_project_fixture("A")
  r <- edit_run(f, c("2", "lab", "1", "{seqid} [organism={Taxon}]", "s", "y", "y"), "export")
  expect_equal(r$status, 0L)
  expect_match(r$out, "whole project")
  expect_equal(export_last_template(f$con), "lab")
  expect_match(r$out, "mitopilot opts assign export lab", fixed = TRUE)
})

test_that("refused while a run is active", {
  f <- local_project_fixture("A")
  local_mocked_bindings(run_active = function(...) "assemble_20261125_101500")
  r <- edit_run(f, character(), "pre")
  expect_equal(r$status, 1L)
  expect_match(r$out, "in progress")
})

test_that("mistyped values are explained in plain words", {
  f <- local_project_fixture("A")
  r <- edit_run(f, c("1", "10", "maybe", "yes", "1", "abc", "2.5", "3", "s", "y"), "assemble")
  expect_equal(r$status, 0L)
  expect_match(r$out, "Type yes or no.", fixed = TRUE)
  expect_match(r$out, "Type a whole number.", fixed = TRUE)
  expect_false(grepl("must be", r$out))
  got <- get_opts_set(f$con, "assemble", "default")
  expect_equal(got$join_scaffolds, 1)
  expect_equal(got$cpus, 3)
})

test_that("a cross-field problem at save writes nothing, keeps the changes, and can be fixed", {
  a <- local_userasmb_project()
  db <- file.path(a$path, "ref.gb")
  writeLines("LOCUS x", db)
  before <- db_dump(a$con)
  check <- function() {
    expect_equal(db_dump(a$con), before)
    "2"
  }
  r <- edit_run(a, list("1", "1", "yes", "s", check, db, "s", "y"), "find-mito")
  expect_equal(r$status, 0L)
  expect_match(r$out, "Cannot save yet", fixed = TRUE)
  expect_match(r$out, "GenBank")
  lists <- grep("1) attempt", r$msg, fixed = TRUE, value = TRUE)
  expect_match(lists[3], "attempt +yes .*\\* changed")
  got <- get_opts_set(a$con, "find-mito", "default")
  expect_equal(got$attempt, 1)
  expect_equal(got$mitofinder_db, db)
})

test_that("declining the save keeps the changes and writes nothing", {
  f <- local_project_fixture("A")
  before <- db_dump(f$con)
  r <- edit_run(f, c("1", "1", "8", "s", "n", "q", "y"), "pre")
  expect_equal(r$status, 0L)
  expect_match(r$out, "Not saved")
  lists <- grep("1) cpus", r$msg, fixed = TRUE, value = TRUE)
  expect_match(lists[length(lists)], "cpus +8 .*\\* changed")
  expect_equal(db_dump(f$con), before)
})

test_that("a set locked after it was chosen is refused at save", {
  f <- local_project_fixture(c("A", "B"))
  before <- NULL
  lock <- function() {
    DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'A'")
    before <<- db_dump(f$con)
    "s"
  }
  r <- edit_run(f, list("1", "1", "8", lock, "q", "y"), "pre")
  expect_equal(r$status, 0L)
  expect_match(r$out, "Cannot save: samples that use 'default' have been accepted: A", fixed = TRUE)
  expect_false(grepl("--from|opts ", r$out))
  expect_equal(db_dump(f$con), before)
})

test_that("out-of-range menu numbers ask again; b and blank names go back", {
  f <- local_project_fixture("A")
  before <- db_dump(f$con)
  r <- edit_run(f, c("9", "2", "", "1", "99", "1", "8", "b", "y", "3"), "pre")
  expect_equal(r$status, 0L)
  expect_match(r$out, "Enter a number from 1 to 3", fixed = TRUE)
  expect_match(r$out, "Type a number from 1 to 4", fixed = TRUE)
  expect_equal(sum(grepl("Which pre settings set", r$msg)), 4L)
  expect_equal(db_dump(f$con), before)
})

test_that("new set assigned to one typed unit", {
  u <- data.frame(ID = "A", path = 1, scaffold = 1:2)
  f <- local_project_fixture("A", annotate_units = u)
  r <- edit_run(f, c("2", "o2", "1", "yes", "s", "y", "2", "A:1:2"), "orf")
  expect_equal(r$status, 0L)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT orf_opts FROM annotate ORDER BY scaffold")[[1]], c("default", "o2"))
  expect_match(r$out, "mitopilot opts assign orf o2 --samples A:1:2", fixed = TRUE)
})

test_that("curation target change says the thresholds are refreshed", {
  f <- local_project_fixture("A")
  r <- edit_run(f, c("1", "5", "bird_mito", "s", "y"), "curate")
  expect_equal(r$status, 0L)
  expect_match(r$out, "thresholds will be refreshed from rule set 'bird_mito' when you save", fixed = TRUE)
  expect_match(r$out, "Curation thresholds refreshed from rule set 'bird_mito'", fixed = TRUE)
  expect_equal(get_opts_set(f$con, "curate", "default")$target, "bird_mito")
})

test_that("dedup row follows a pending fastp text", {
  f <- local_project_fixture("A")
  r <- edit_run(f, c("1", "3", "--trim_poly_g --dedup", "q", "y"), "pre")
  lists <- grep("1) cpus", r$msg, fixed = TRUE, value = TRUE)
  expect_match(lists[1], "dedup +no")
  expect_match(lists[2], "dedup +yes")
})

test_that("a new mapper shows its default flags as pending", {
  f <- local_project_fixture("A")
  opts(f, "set", "assemble", "m", "--assembler", "MapToRef")
  reg <- cli_opts_reg(list(con = f$con), "assemble")
  v <- get_opts_set(f$con, "assemble", "m")
  vis <- reg$key[vapply(reg$when, cli_opts_applies, NA, values = v)]
  r <- edit_run(f, c("2", as.character(match("maptoref_mapper", vis)), "bwa-mem", "s", "y"), "assemble")
  expect_equal(r$status, 0L)
  lists <- grep("1) cpus", r$msg, fixed = TRUE, value = TRUE)
  rows <- strsplit(lists[length(lists)], "\n")[[1]]
  expect_match(grep(") maptoref ", rows, fixed = TRUE, value = TRUE), "(empty).*\\* changed")
  expect_match(grep(") maptoref_mapper ", rows, fixed = TRUE, value = TRUE), "bwa-mem.*\\* changed")
  expect_match(r$out, "maptoref: --very-sensitive-local -> (empty)", fixed = TRUE)
  expect_equal(get_opts_set(f$con, "assemble", "m")$maptoref, .mtr_default_bwa)
})
