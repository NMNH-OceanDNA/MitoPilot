nf_text <- function(module) {
  readLines(app_sys("nextflow", "modules", module), warn = FALSE)
}

sql_read_columns <- function() {
  txt <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  stmt <- regmatches(txt, regexpr("(?s)params\\.sqlRead\\s*=.*?'FROM assemble a", txt, perl = TRUE))
  strings <- regmatches(stmt, gregexpr("(['\"])(?:(?!\\1).)*\\1", stmt, perl = TRUE))[[1]]
  sel <- paste(substr(strings, 2, nchar(strings) - 1), collapse = "")
  sel <- sub("^SELECT\\s+", "", sub("\\s*FROM assemble a$", "", sel))
  trimws(strsplit(sel, ",\\s*(?![^(]*\\))", perl = TRUE)[[1]])
}

test_that("sqlRead appends the MitoZ columns after every existing column", {
  cols <- sql_read_columns()
  expect_equal(cols[1:25][c(1, 8, 20, 25)],
               c("a.ID", "opts.assembler", "NULLIF(TRIM(a.maptoref_ref), '')", "opts.maptoref_mapper"))
  expect_equal(cols[26:27], c("opts.mitoz", "opts.mitoz_clade"))
  expect_equal(cols[28], "(SELECT GROUP_CONCAT(DISTINCT p.path) FROM assemblies p WHERE p.ID = a.ID AND p.path > 0)")
  expect_length(cols, 28L)
  wf <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  expect_match(wf, "mitoz:\\s*\\(it\\[25\\] \\?: \"\"\\)")
  expect_match(wf, "mitoz_clade:\\s*\\(it\\[26\\] \\?: \"\"\\)")
})

test_that("assemble.nf has a MitoZ branch between MitoFinder and MapToRef", {
  nf <- nf_text("assemble.nf")
  at <- function(re) grep(re, nf)[1]
  mf <- at('opts.assembler\\}" = "MitoFinder"')
  mz <- at('opts.assembler\\}" = "MitoZ"')
  mtr <- at('opts.assembler\\}" = "MapToRef"')
  expect_true(!is.na(mz) && mf < mz && mz < mtr)
  branch <- paste(nf[mz:(mtr - 1)], collapse = "\n")
  expect_match(branch, 'getExportedValue("MitoPilot", "mitoz_assemble")', fixed = TRUE)
  expect_match(branch, 'stop("MitoZ is not installed in this image/environment", call. = FALSE)',
               fixed = TRUE)
  expect_match(branch, ">No assembly found", fixed = TRUE)
  expect_match(branch, "cat mitoz_rscript.err >> !{outDir}/assembler.log.txt", fixed = TRUE)
  expect_false(grepl("cp mitoz_rscript.err", branch, fixed = TRUE))
  expect_match(branch, "NF_work_dir_assemble.txt", fixed = TRUE)
})

test_that("database values never reach the MitoZ shell line unquoted", {
  nf <- paste(nf_text("assemble.nf"), collapse = "\n")
  expect_false(grepl("!{opts.mitoz", nf, fixed = TRUE))
  expect_false(grepl("!{params.mitoz_condaenv", nf, fixed = TRUE))
  expect_match(nf, "params.mitoz_condaenv = 'mitoz'", fixed = TRUE)
})

test_that("every shipped config with mitos_condaenv also sets mitoz_condaenv", {
  cfgs <- list.files(app_sys(), pattern = "^config\\.", full.names = TRUE)
  cfgs <- cfgs[vapply(cfgs, function(f) any(grepl("mitos_condaenv", readLines(f))), logical(1))]
  expect_gt(length(cfgs), 0L)
  for (f in cfgs) {
    expect_true(any(grepl("^\\s*mitoz_condaenv = 'mitoz'\\s*$", readLines(f))), info = basename(f))
  }
})

test_that("only an R error becomes a failed assembly; other exits propagate", {
  nf <- nf_text("assemble.nf")
  at <- function(re) grep(re, nf)[1]
  branch <- paste(nf[at('opts.assembler\\}" = "MitoZ"'):(at('opts.assembler\\}" = "MapToRef"') - 1)],
                  collapse = "\n")
  expect_match(branch, "|| rc=$?", fixed = TRUE)
  expect_match(branch, 'if [ "$rc" -eq 1 ]; then', fixed = TRUE)
  expect_match(branch, 'elif [ "$rc" -ne 0 ]; then\n            exit "$rc"', fixed = TRUE)
  expect_false(grepl("if ! Rscript", branch, fixed = TRUE))
})

test_that("coverage treats MitoZ like MitoFinder and MapToRef", {
  nf <- nf_text("coverage.nf")
  line <- grep('assembler\\}" = "MitoFinder"', nf, value = TRUE)
  expect_length(line, 1L)
  expect_match(line, '[ "!{assembler}" = "MitoZ" ]', fixed = TRUE)
  expect_match(line, '[ "!{assembler}" = "MapToRef" ]', fixed = TRUE)
})
