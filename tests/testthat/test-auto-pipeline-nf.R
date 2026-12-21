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

test_that("multi-method checks run per unit and are written in one transaction", {
  nf <- paste(nf_text("auto_checks.nf"), collapse = "\n")
  expect_match(nf, "process auto_checks {", fixed = TRUE)
  expect_match(nf, "process write_auto_checks {", fixed = TRUE)
  chk <- sub("process write_auto_checks[\\s\\S]*$", "", nf, perl = TRUE)
  expect_match(chk, "container params.blast_ref_align.container", fixed = TRUE)
  expect_match(chk, "errorStrategy 'ignore'", fixed = TRUE)
  expect_match(chk, "MitoPilot::compute_auto_checks(", fixed = TRUE)
  expect_match(chk, "seq_id = '!{id}.!{path}.!{scaffold}'", fixed = TRUE)
  w <- sub("^[\\s\\S]*process write_auto_checks", "", nf, perl = TRUE)
  for (s in c("executor 'local'", "maxForks 1", "errorStrategy 'ignore'", "cache false",
              "PRAGMA busy_timeout=30000", "setAutoCommit(false)", "rollback()",
              "params.sqlWriteAutoChecks", "params.sqlWriteAutoAlignment")) {
    expect_match(w, s, fixed = TRUE)
  }
  expect_match(nf, "INSERT OR REPLACE INTO auto_checks", fixed = TRUE)
  expect_match(nf, paste0("INSERT OR REPLACE INTO blast_ref_alignment\n    (ID, path, scaffold, accession, ",
                          "aligned_sample, aligned_ref, rotation, ref_length, ref_start, strand, sample_rotation, time_stamp)"),
               fixed = TRUE)
  expect_length(gregexpr("conn.commit()", w, fixed = TRUE)[[1]], 1L)
  expect_match(nf, "params.sqlDeleteAutoAlignment = 'DELETE FROM blast_ref_alignment WHERE ID = ? AND path = ? AND scaffold = ?'",
               fixed = TRUE)
  expect_match(w, "((own_aln ? [[params.sqlDeleteAutoAlignment, key[0..2]]] : []) + [[params.sqlWriteAutoChecks, check_row]] +",
               fixed = TRUE)
  expect_false(grepl("assemble_switch", nf, fixed = TRUE))
})

test_that("main.nf runs the checks beside WF1 for multi-method units only", {
  main <- paste(readLines(app_sys("nextflow", "main.nf"), warn = FALSE), collapse = "\n")
  expect_match(main, "include {auto_checks; write_auto_checks} from './modules/auto_checks.nf'",
               fixed = TRUE)
  wf1 <- sub("workflow WF1_userAsmb[\\s\\S]*$", "", main, perl = TRUE)
  expect_match(wf1, "auto_checks(", fixed = TRUE)
  expect_match(wf1, "write_auto_checks(auto_checks.out)", fixed = TRUE)
  expect_match(wf1, "it[7] == 'AutoFull'", fixed = TRUE)
  expect_match(wf1, "BLAST_REF_FETCH.out.ref_files", fixed = TRUE)
  expect_match(wf1, "join(unit_refs, by: [0, 1, 2], remainder: true)", fixed = TRUE)
  rest <- sub("^[\\s\\S]*workflow WF1_userAsmb", "", main, perl = TRUE)
  expect_false(grepl("auto_checks(", rest, fixed = TRUE))
  expect_false(grepl("assemble_switch", main, fixed = TRUE))
  fetch <- paste(nf_text("blast_ref_fetch_workflow.nf"), collapse = "\n")
  expect_match(sub("^[\\s\\S]*emit:", "", fetch, perl = TRUE), "ref_files = ref_out", fixed = TRUE)
})

test_that("the checks steps sort after the reference fetch on the progress board", {
  o <- MITOPILOT_PROCESS_ORDER
  expect_identical(o[match("blast_ref_stamp", o) + 1:2], c("auto_checks", "write_auto_checks"))
  expect_identical(resolve_process_name("WF1:auto_checks"), "auto_checks")
  expect_identical(resolve_process_name("WF1:write_auto_checks"), "write_auto_checks")
  expect_true(is.na(resolve_process_name("WF1...auto_checks")))
})

test_that("a bad header, NaN cell, or incomplete alignment cannot sink a checks row", {
  main <- paste(readLines(app_sys("nextflow", "main.nf"), warn = FALSE), collapse = "\n")
  expect_match(main, "m.matches() ? [tuple(id, path, m.group(1) as Integer", fixed = TRUE)
  expect_false(grepl("tokenize('.')[-1]", main, fixed = TRUE))
  nf <- paste(nf_text("auto_checks.nf"), collapse = "\n")
  expect_match(nf, "['', 'NA', 'NaN', 'Inf', '-Inf']", fixed = TRUE)
  expect_match(nf, ".findAll { !it.contains(null) }", fixed = TRUE)
})

test_that("each unit is aligned to all of its fetched GenBank references in one task", {
  bg <- paste(nf_text("blast_genbank_workflow.nf"), collapse = "\n")
  emit <- sub("^[\\s\\S]*emit:", "", bg, perl = TRUE)
  expect_match(emit, "candidates = unit_candidates", fixed = TRUE)
  expect_match(bg, "unit_candidates.flatMap { rows -> rows }.set { scaffold_candidates }", fixed = TRUE)
  main <- paste(readLines(app_sys("nextflow", "main.nf"), warn = FALSE), collapse = "\n")
  wf1 <- sub("workflow WF1_userAsmb[\\s\\S]*$", "", main, perl = TRUE)
  expect_match(wf1, "BLAST_GENBANK.out.candidates", fixed = TRUE)
  expect_match(wf1, "groupKey(unit, n)", fixed = TRUE)
  expect_match(wf1, ".groupTuple(remainder: true)", fixed = TRUE)
  blk <- sub("^[\\s\\S]*def no_file = ", "", sub("write_auto_checks\\(auto_checks.out\\)[\\s\\S]*$", "", wf1, perl = TRUE), perl = TRUE)
  expect_false(grepl("fromQuery", blk, fixed = TRUE))
  nf <- paste(nf_text("auto_checks.nf"), collapse = "\n")
  expect_match(nf, "val(alt_accessions), path(alt_refs, stageAs: 'alt_ref_?.txt'), val(alt_topologies)", fixed = TRUE)
  chk <- sub("process write_auto_checks[\\s\\S]*$", "", nf, perl = TRUE)
  for (s in c("ref_accession = '!{accession}'", "alt_ref_files = strsplit('!{alt_refs}', ' ')[[1]]",
              "alt_accessions = strsplit('!{alt_accessions.join(',')}', ',')[[1]]")) {
    expect_match(chk, s, fixed = TRUE)
  }
  w <- sub("^[\\s\\S]*process write_auto_checks", "", nf, perl = TRUE)
  expect_match(w, "['accession', 'aligned_sample', 'aligned_ref', 'rotation'", fixed = TRUE)
  expect_match(w, ".findAll { !it.contains(null) }", fixed = TRUE)
})

test_that("multi-method results are compared per sample and written in one transaction", {
  nf <- paste(nf_text("auto_cross.nf"), collapse = "\n")
  expect_match(nf, "process auto_cross {", fixed = TRUE)
  expect_match(nf, "process write_auto_cross {", fixed = TRUE)
  x <- sub("process write_auto_cross[\\s\\S]*$", "", nf, perl = TRUE)
  expect_match(x, "container params.blast_ref_align.container", fixed = TRUE)
  expect_match(x, "errorStrategy 'ignore'", fixed = TRUE)
  expect_match(x, "tuple val(id), path(fastas)", fixed = TRUE)
  expect_match(x, "tuple val(id), path(\"cross.csv\")", fixed = TRUE)
  expect_match(x, "MitoPilot::compute_auto_cross(strsplit('!{fastas}', ' ')[[1]], 'cross.csv')", fixed = TRUE)
  w <- sub("^[\\s\\S]*process write_auto_cross", "", nf, perl = TRUE)
  for (s in c("executor 'local'", "maxForks 1", "cache false", "tuple val(id), val(cross)",
              "PRAGMA busy_timeout=30000", "setAutoCommit(false)", "rollback()",
              "params.sqlDeleteAutoCross", "params.sqlWriteAutoCross")) {
    expect_match(w, s, fixed = TRUE)
  }
  expect_match(nf, "DELETE FROM auto_cross WHERE ID = ?", fixed = TRUE)
  expect_match(nf, "INSERT INTO auto_cross", fixed = TRUE)
  expect_length(gregexpr("conn.commit()", w, fixed = TRUE)[[1]], 1L)
})

test_that("main.nf compares the multi-method results without waiting on GenBank or the checks", {
  main <- paste(readLines(app_sys("nextflow", "main.nf"), warn = FALSE), collapse = "\n")
  expect_match(main, "include {auto_cross; write_auto_cross} from './modules/auto_cross.nf'",
               fixed = TRUE)
  wf1 <- sub("workflow WF1_userAsmb[\\s\\S]*$", "", main, perl = TRUE)
  expect_match(wf1, "auto_cross(auto_cross_in)", fixed = TRUE)
  expect_match(wf1, "write_auto_cross(auto_cross.out)", fixed = TRUE)
  blk <- sub("^[\\s\\S]*\\.set \\{ auto_fasta \\}", "", sub("\\.set \\{ auto_cross_in \\}[\\s\\S]*$", "", wf1, perl = TRUE), perl = TRUE)
  expect_match(blk, "it[7] == 'AutoFull'", fixed = TRUE)
  expect_match(blk, "_assembly_[1-9]\\d*\\.fasta$/", fixed = TRUE)
  expect_match(blk, ".groupTuple()", fixed = TRUE)
  for (s in c("BLAST_", "auto_checks", "join(")) expect_false(grepl(s, blk, fixed = TRUE))
  rest <- sub("^[\\s\\S]*workflow WF1_userAsmb", "", main, perl = TRUE)
  expect_false(grepl("auto_cross(", rest, fixed = TRUE))
})

test_that("the comparison steps sort after the checks on the progress board", {
  o <- MITOPILOT_PROCESS_ORDER
  expect_identical(o[match("write_auto_checks", o) + 1:2], c("auto_cross", "write_auto_cross"))
})

test_that("the Annotate run's checks, comparison, and failed-marking steps sort last on the progress board", {
  new <- c("auto_checks_annotated", "write_auto_checks_annotated", "auto_cross_annotated",
           "write_auto_cross_annotated", "write_failed_units")
  o <- MITOPILOT_PROCESS_ORDER
  expect_identical(o[match("blast_ref_align", o) + 1:5], new)
  for (n in new) expect_identical(resolve_process_name(paste0("WF2:", n)), n)
})

test_that("the run's end picks identical single-contig results, and only those", {
  main <- paste(readLines(app_sys("nextflow", "main.nf"), warn = FALSE), collapse = "\n")
  expect_match(main, "workflow.onComplete", fixed = TRUE)
  expect_match(main, "AutoPick.run(", fixed = TRUE)
  skip_on_cran()
  skip_on_ci()
  skip_if(Sys.which("nextflow") == "", "nextflow not installed")
  run <- function(third) {
    d <- withr::local_tempdir(.local_envir = parent.frame())
    f <- auto_pick_db(d)
    DBI::dbExecute(f$con, "UPDATE assemble_opts SET auto_members = '2=mf;3=mz;1=default' WHERE assemble_opts = 'auto1'")
    DBI::dbExecute(f$con, "DELETE FROM assemblies WHERE ID = 'S2'")
    # the same circle three times: as is, rotated, and reverse-complemented
    DBI::dbAppendTable(f$con, "assemblies", data.frame(
      ID = "S2", path = c(101L, 201L, 301L), scaffold = 1L, topology = "circular", length = 8L, ignore = 0L,
      sequence = c("AACCGGTA", "CCGGTAAA", third)
    ))
    DBI::dbExecute(f$con, "UPDATE auto_candidates SET status = 'ok', time_stamp = 5")
    DBI::dbExecute(f$con, "UPDATE assemble SET assemble_notes = 'x; [blast] No GenBank reference: none.' WHERE ID = 'S2'")
    DBI::dbDisconnect(f$con)
    file.copy(app_sys("nextflow", "lib"), d, recursive = TRUE)
    writeLines("plugins {\n id 'nf-sqldb@0.5.0'\n}", file.path(d, "nextflow.config"))
    writeLines(c(
      "params.ts = '5'", "params.publishDir = 'out'",
      "workflow.onComplete { AutoPick.run(\"${workflow.launchDir}/.sqlite\", \"${workflow.launchDir}/${params.publishDir}\", params.ts as Long) }",
      "workflow WF1 { Channel.of(1) }"
    ), file.path(d, "main.nf"))
    withr::with_dir(d, withr::with_envvar(c(NXF_SYNTAX_PARSER = "v1"), suppressWarnings(
      system2("nextflow", c("run", "main.nf", "-entry", "WF1"), stdout = FALSE, stderr = FALSE)
    )))
    con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
    on.exit(DBI::dbDisconnect(con))
    list(a = DBI::dbGetQuery(con, "SELECT assemble_opts, auto_pick, paths, scaffolds, assemble_notes FROM assemble WHERE ID = 'S2'"),
         paths = DBI::dbGetQuery(con, "SELECT path FROM assemblies WHERE ID = 'S2'")$path,
         copied = file.exists(file.path(d, "out", "S2", "assemble", "default", "blast_genbank_101.txt")))
  }
  r <- run("TTTACCGG")
  skip_if(is.na(r$a$auto_pick) && length(r$paths) == 3L && !nzchar(Sys.getenv("MITOPILOT_NF_TESTS")),
          "nextflow could not run here")
  expect_identical(r$a$assemble_opts, "default")
  expect_identical(r$a$auto_pick, "default")
  expect_equal(c(r$a$paths, r$a$scaffolds), c(1L, 1L))
  expect_match(r$a$assemble_notes, "GetOrganelle selected automatically")
  # a sample with no GenBank reference keeps that note
  expect_match(r$a$assemble_notes, "automatically; [blast] No GenBank reference: none.", fixed = TRUE)
  expect_identical(r$paths, 101L)
  expect_true(r$copied)
  r <- run("AACCGGTT")
  expect_true(is.na(r$a$auto_pick))
  expect_length(r$paths, 3L)
})

test_that("the run's end clears a re-assembled set's old files only, and lists kept contigs", {
  skip_on_cran()
  skip_on_ci()
  skip_if(Sys.which("nextflow") == "", "nextflow not installed")
  d <- withr::local_tempdir()
  auto_test_db(d)
  old <- function(...) {
    f <- file.path(d, "out", "S1", "assemble", ...)
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    writeLines("old", f)
    Sys.setFileTime(f, as.POSIXct("2020-01-01"))
    f
  }
  # a reused assembly: its pointer names a work folder older than the run
  cached <- c(old("reused", "S1_all_contigs.fasta.gz"), old("reused", "NF_work_dir_assemble.txt"))
  dir.create(file.path(d, "oldwork"))
  writeLines("", file.path(d, "oldwork", ".command.begin"))
  Sys.setFileTime(file.path(d, "oldwork", ".command.begin"), as.POSIXct("2020-01-01"))
  writeLines(c("Nextflow assemble working directory:", file.path(d, "oldwork")), cached[2])
  stale <- c(old("default", "S1_assembly_2.fasta"), old("default", "blast_ref_X", "ref.json"),
             old("default", "S1_all_contigs.fasta.gz"))
  kept <- c(old("other", "S1_assembly_1.fasta"), old("other", "S1_all_contigs.fasta.gz"),
            old("other", "S1_all_contigs_info.txt"))
  writeLines(c("method=MitoFinder", "options=--megahit, x", "n_contigs=7"), kept[3])
  file.copy(app_sys("nextflow", "lib"), d, recursive = TRUE)
  writeLines("plugins {\n id 'nf-sqldb@0.5.0'\n}", file.path(d, "nextflow.config"))
  writeLines(c(
    "process asm {",
    "    publishDir \"${launchDir}/out\", overwrite: true, mode: 'copy'",
    "    output: path('S1/assemble/default/*')",
    "    shell:",
    "    '''",
    "    mkdir -p S1/assemble/default; cd S1/assemble/default",
    "    echo $OLDPWD > NF_work_dir_assemble.txt; echo '>a' > S1_assembly_1.fasta",
    "    printf 'method=MitoZ\\nn_contigs=3\\n' > S1_all_contigs_info.txt; echo c | gzip > S1_all_contigs.fasta.gz",
    "    '''",
    "}",
    "workflow.onComplete {",
    "    def out = \"${workflow.launchDir}/out\"",
    "    OutputTidy.cleanStale(out, workflow.start.toInstant().toEpochMilli())",
    "    OutputTidy.writeIndex(\"${workflow.launchDir}/.sqlite\", out)",
    "}",
    "workflow WF1 { asm() }"
  ), file.path(d, "main.nf"))
  withr::with_dir(d, withr::with_envvar(c(NXF_SYNTAX_PARSER = "v1"), suppressWarnings(
    system2("nextflow", c("run", "main.nf", "-entry", "WF1"), stdout = FALSE, stderr = FALSE)
  )))
  new <- file.path(d, "out", "S1", "assemble", "default")
  skip_if(!file.exists(file.path(new, "NF_work_dir_assemble.txt")) && !nzchar(Sys.getenv("MITOPILOT_NF_TESTS")),
          "nextflow could not run here")
  expect_false(any(file.exists(stale[1:2])))
  expect_false(dir.exists(file.path(new, "blast_ref_X")))
  expect_true(all(file.exists(file.path(new, c("S1_assembly_1.fasta", "S1_all_contigs.fasta.gz")))))
  expect_true(all(file.exists(kept)))
  expect_true(all(file.exists(cached)))
  idx <- utils::read.csv(file.path(d, "out", "all_contigs_index.csv"))
  idx <- idx[idx$parameter_set != "reused", ]
  expect_identical(idx$parameter_set, c("default", "other"))
  expect_identical(idx$current, c("yes", "no"))
  expect_identical(idx$method, c("MitoZ", "MitoFinder"))
  expect_equal(idx$n_contigs, c(3, 7))
  expect_identical(idx$options[2], "--megahit, x")
  expect_true(all(file.exists(idx$path)))
})

test_that("full contigs are left by the assembly task and saved by a separate step", {
  nf <- paste(nf_text("assemble.nf"), collapse = "\n")
  expect_match(nf, "path(\"${id}/assemble/${opts_id}/raw_contigs.fa\"), optional: true", fixed = TRUE)
  expect_match(nf, "fn.endsWith('raw_contigs.fa') ? null : fn", fixed = TRUE)
  expect_match(nf, "*spades/scaffolds.fasta", fixed = TRUE)
  expect_match(nf, "_link_*.scafSeq", fixed = TRUE)
  expect_match(nf, "process archive_contigs", fixed = TRUE)
  wf <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  # the tickbox must not reach the assembly task's inputs, or ticking it reruns the assembly
  expect_false(grepl("opts.keep_contigs", wf, fixed = TRUE))
  expect_match(wf, "FROM assemble_opts WHERE keep_contigs = 1", fixed = TRUE)
  expect_match(wf, "archive_contigs(archive_in)", fixed = TRUE)
})
