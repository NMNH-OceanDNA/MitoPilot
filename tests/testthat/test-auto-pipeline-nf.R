nf_text <- function(module) {
  readLines(app_sys("nextflow", "modules", module), warn = FALSE)
}

test_that("assemble.nf names paths through the offset, never a hard-coded .1.", {
  nf <- nf_text("assemble.nf")
  expect_false(any(grepl("!\\{id\\}\\.1\\.", nf)))
  expect_false(any(grepl("_assembly_1\\.fasta", nf)))
  expect_false(any(grepl("\\{#\\}", nf[!grepl("pathNum\\s*=", nf)])))
  expect_true(any(grepl("opts.path_offset", nf, fixed = TRUE)))
  expect_true(any(grepl("path_offset = as.integer(a[11])", nf, fixed = TRUE)))
})

test_that("ordinary samples render the original path numbering", {
  nf <- paste(nf_text("assemble.nf"), collapse = "\n")
  expect_match(nf, "pathOffset ? '{= $_ = $job->seq() + ' + pathOffset + ' =}' : '{#}'",
               fixed = TRUE)
})

test_that("Auto members run through three aliased assemble processes", {
  wf <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  for (a in c("GetOrganelle", "MitoFinder", "MitoZ")) {
    expect_match(wf, paste0("assemble as assemble_auto_", a), fixed = TRUE)
    expect_match(wf, paste0("assemble_auto_", a, "("), fixed = TRUE)
  }
  expect_match(wf, "path_offset", fixed = TRUE)
})

test_that("the ordinary cross never sees an Auto options row", {
  wf <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  expect_match(wf, "filter { it[2].assembler != 'Auto' }", fixed = TRUE)
})

test_that("candidates are upserted and stale ones cleared by time stamp", {
  wf <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  expect_match(wf, "INSERT INTO auto_candidates (ID, assemble_opts, block, status, notes, time_stamp)",
               fixed = TRUE)
  expect_match(wf, "ON CONFLICT(ID, assemble_opts) DO UPDATE", fixed = TRUE)
  expect_match(wf, "DELETE FROM auto_candidates WHERE ID = ? AND time_stamp != ?", fixed = TRUE)
  expect_false(grepl("INSERT OR REPLACE INTO auto_candidates", wf, fixed = TRUE))
})

test_that("members merge per sample without dropping a group that never fills", {
  wf <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  expect_match(wf, "groupKey(", fixed = TRUE)
  expect_match(wf, "groupTuple(remainder: true)", fixed = TRUE)
  expect_match(wf, "'AutoFull'", fixed = TRUE)
})

test_that("coverage has an AutoFull branch on the trimmed read pair", {
  nf <- paste(nf_text("coverage.nf"), collapse = "\n")
  expect_match(nf, '"!{assembler}" = "AutoFull"', fixed = TRUE)
  expect_match(nf, "MitoPilot::coverage('!{assembly}', '!{reads[0]}', '!{reads[1]}', 'NA'",
               fixed = TRUE)
})

test_that("an Auto member that fails still leaves an empty-result placeholder", {
  nf <- paste(nf_text("assemble.nf"), collapse = "\n")
  expect_match(nf, "if [ !{pathOffset} -gt 0 ]; then", fixed = TRUE)
  expect_match(nf, "trap auto_fail EXIT", fixed = TRUE)
})

test_that("an edited Auto member is searched on GenBank again", {
  nf <- paste(nf_text("blast_genbank_workflow.nf"), collapse = "\n")
  expect_match(nf, "path_idx >= 100", fixed = TRUE)
  expect_match(nf, ".md5()", fixed = TRUE)
})

test_that("member depth is released only after the sample's merged item passes", {
  wf <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  expect_match(wf, ".combine(member_ok, by: 0)", fixed = TRUE)
  expect_false(grepl(".mix(member_ok)", wf, fixed = TRUE))
  emit <- sub("^[\\s\\S]*emit:", "", wf, perl = TRUE)
  expect_match(emit, "raw[7] == 'Auto' }", fixed = TRUE)
})

test_that("a signal death of an Auto member stays a task failure", {
  nf <- paste(nf_text("assemble.nf"), collapse = "\n")
  expect_match(nf, 'if [ "$rc" -ge 137 ] && [ "$rc" -le 140 ]; then exit "$rc"; fi', fixed = TRUE)
  expect_false(grepl("!{task.attempt}", nf, fixed = TRUE))
})

test_that("depth writes wait for the assemblies upsert to commit", {
  wf <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  expect_match(wf, ".sqlInsert(statement: params.sqlWriteAssemblies, db: 'sqlite')\n            .count()\n            .set { rows_done }", fixed = TRUE)
  cov <- paste(nf_text("coverage_workflow.nf"), collapse = "\n")
  expect_match(cov, ".combine(rows_done)\n            .map { it -> it[0..-2] }\n            .sqlInsert(statement: params.sqlWrite", fixed = TRUE)
  main <- paste(readLines(app_sys("nextflow", "main.nf"), warn = FALSE), collapse = "\n")
  expect_match(main, "COVERAGE(ASSEMBLE.out.cov, ASSEMBLE.out.rows_done)", fixed = TRUE)
})

test_that("a join redo reads only the sample's current assembly paths", {
  wf <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  expect_match(wf, "(SELECT GROUP_CONCAT(DISTINCT p.path) FROM assemblies p WHERE p.ID = a.ID AND p.path > 0)",
               fixed = TRUE)
  expect_match(wf, "tuple(id, opts, join_scaffolds, blast_accession, paths)", fixed = TRUE)
  sj <- paste(nf_text("scaffold_join_workflow.nf"), collapse = "\n")
  expect_match(sj, 'keep.collect { p -> "${id}_assembly_${p}.fasta".toString() }', fixed = TRUE)
  expect_match(sj, 'keep.collect { p -> "${id}_assembly_${p}_coverageStats.csv".toString() }', fixed = TRUE)
  # user-assembly redo rows still have four fields
  expect_match(sj, "row.size() > 4 ? row[4] : null", fixed = TRUE)
})
