nf_text <- function(module) {
  readLines(app_sys("nextflow", "modules", module), warn = FALSE)
}

test_that("MitoFinder branch calls the rescue only after an empty first pass", {
  nf <- nf_text("assemble.nf")
  mf <- grep('opts.assembler\\}" = "MitoFinder"', nf)[1]
  mz <- grep('opts.assembler\\}" = "MitoZ"', nf)[1]
  branch <- paste(nf[mf:(mz - 1)], collapse = "\n")
  expect_match(branch, 'getExportedValue("MitoPilot", "mitofinder_rescue")', fixed = TRUE)
  expect_match(branch, "|| true", fixed = TRUE)
  expect_match(branch, "### MitoPilot sensitive search ###", fixed = TRUE)
  expect_match(branch, "rescue/!{id}", fixed = TRUE)
  expect_match(branch,
    "Found by sensitive search (MitoFinder's default search found no mitochondrial contig)",
    fixed = TRUE)
  first_run <- regexpr("-1 ../../!{reads[0]}", branch, fixed = TRUE)
  rescue_at <- regexpr("mitofinder_rescue", branch, fixed = TRUE)
  format_at <- regexpr("### FORMAT ASSEMBLIES ###", branch, fixed = TRUE)
  expect_true(first_run < rescue_at && rescue_at < format_at)
})

test_that("result lookup cannot wander outside the sample's MitoFinder folder", {
  nf <- nf_text("assemble.nf")
  mf <- grep('opts.assembler\\}" = "MitoFinder"', nf)[1]
  mz <- grep('opts.assembler\\}" = "MitoZ"', nf)[1]
  branch <- paste(nf[mf:(mz - 1)], collapse = "\n")
  expect_false(grepl("find !{workingDir}/!{id}/*_Final_Results", branch, fixed = TRUE))
  expect_match(branch, "-maxdepth 2", fixed = TRUE)
})

test_that("summary notes keep their own tag, untagged ones stay maptoref", {
  wf <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  expect_match(wf, "startsWith('[') ? ", fixed = TRUE)
  nf <- paste(nf_text("assemble.nf"), collapse = "\n")
  expect_match(nf, "note=[mitofinder] Found by sensitive search", fixed = TRUE)
})

test_that("the rescue is handed the user's MitoFinder options", {
  nf <- paste(nf_text("assemble.nf"), collapse = "\n")
  expect_match(nf, 'mitofinder_opts = a[7]', fixed = TRUE)
  expect_match(nf, '!{opts.memory} "!{opts.mitofinder}" || true', fixed = TRUE)
})
