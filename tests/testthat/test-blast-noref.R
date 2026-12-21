# Samples with contigs but no GenBank reference end at Success; the real pipeline SQL runs on SQLite

bg <- "blast_genbank_workflow.nf"
brf <- "blast_ref_fetch_workflow.nf"
sj <- "scaffold_join_workflow.nf"

noref_db <- function(env = parent.frame()) {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  withr::defer(DBI::dbDisconnect(con), envir = env)
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT PRIMARY KEY, assemble_switch INTEGER, assemble_notes TEXT,
    poor_blast_ref TEXT, blast_accession TEXT, blast_accession_auto TEXT, blast_species TEXT, blast_pident REAL,
    blast_qcovs REAL, blast_evalue REAL, blast_lineage TEXT, join_notes TEXT, join_switch INTEGER,
    assemble_opts TEXT DEFAULT 'on')")
  DBI::dbExecute(con, "CREATE TABLE assemble_opts (assemble_opts TEXT, join_scaffolds INTEGER)")
  DBI::dbExecute(con, "INSERT INTO assemble_opts VALUES ('on', 1), ('off', 0), ('unset', NULL)")
  con
}

# A sample carrying the previous run's reference
add_sample <- function(con, id, state, notes = "", acc = "OLD.1") {
  DBI::dbExecute(con, paste("INSERT INTO assemble (ID, assemble_switch, assemble_notes, poor_blast_ref, blast_accession,",
    "blast_accession_auto, blast_species, blast_pident, blast_qcovs, blast_evalue, blast_lineage, join_notes, join_switch)",
    "VALUES (?, ?, ?, 'good', ?, ?, 'Old species', 99, 98, 0, 'Old;lineage', NULL, 1)"),
                 params = list(id, state, notes, acc, acc))
}

row_of <- function(con, id) DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID = ?", params = list(id))

no_hit <- function(con, id) DBI::dbExecute(con, nf_sql(bg, "sqlWriteBlastNoHit"),
                                           params = list(nf_sql(bg, "blastNoHitMsg"), id))
crash <- function(con, id) DBI::dbExecute(con, nf_sql(bg, "sqlWriteBlastNoOutput"),
                                          params = list(nf_sql(bg, "blastNoOutputMsg"), id))
fetch_failed <- function(con, id, acc) DBI::dbExecute(con, nf_sql(brf, "sqlWriteBlastRefFetchFailed"),
                                                      params = list(nf_sql(brf, "refFetchFailedMsg"), acc, id))
join_noref <- function(con, id) DBI::dbExecute(con, nf_sql(sj, "sqlWriteJoinNoRef"),
                                               params = list(nf_sql(sj, "joinNoRefMsg"), id))
join_failed <- function(con, id) DBI::dbExecute(con, nf_sql(sj, "sqlWriteJoinFailed"),
                                                params = list("Contigs were not joined: coverage missing.", id))

test_that("no hit: Success with the note, and the old reference is cleared", {
  con <- noref_db()
  add_sample(con, "S1", 4L, "Assembly is in 3 contigs.")
  no_hit(con, "S1")
  r <- row_of(con, "S1")
  expect_equal(r$assemble_switch, 2L)
  expect_identical(r$assemble_notes, paste0("Assembly is in 3 contigs.; [blast] ", nf_sql(bg, "blastNoHitMsg")))
  expect_match(r$assemble_notes, "[blast] No GenBank reference: BLAST found no match in GenBank", fixed = TRUE)
  for (f in c("poor_blast_ref", "blast_accession", "blast_accession_auto", "blast_species", "blast_pident",
              "blast_qcovs", "blast_evalue", "blast_lineage")) expect_true(is.na(r[[f]]), info = f)
})

test_that("failed download: Success with the note naming the accession; stale lineage cleared", {
  con <- noref_db()
  add_sample(con, "S1", 4L, "", acc = "MN123456.1")
  fetch_failed(con, "S1", "MN123456.1")
  r <- row_of(con, "S1")
  expect_equal(r$assemble_switch, 2L)
  expect_match(r$assemble_notes, "^\\[ref\\] No GenBank reference: BLAST matched MN123456\\.1, but its sequence")
  expect_false(grepl("<accession>", r$assemble_notes, fixed = TRUE))
  expect_equal(r$poor_blast_ref, "failed")
  expect_equal(r$blast_accession, "MN123456.1")
  expect_true(is.na(r$blast_lineage))
})

test_that("BLAST crash stays Failed, alone or followed by a no-hit write", {
  con <- noref_db()
  add_sample(con, "C", 4L); add_sample(con, "M1", 4L)
  crash(con, "C")
  crash(con, "M1"); no_hit(con, "M1")
  expect_equal(row_of(con, "C")$assemble_switch, 3L)
  expect_match(row_of(con, "C")$assemble_notes, "^\\[blast\\] BLAST produced no output")
  expect_true(is.na(row_of(con, "C")$blast_accession))
  expect_true(is.na(row_of(con, "C")$blast_lineage))
  expect_equal(row_of(con, "M1")$assemble_switch, 3L)
})

test_that("the no-hit write is fed only by samples whose every path was searched", {
  code <- paste(sub("//.*$", "", readLines(app_sys("nextflow", "modules", bg), warn = FALSE)), collapse = "\n")
  chains <- strsplit(code, "\\.sqlInsert\\(")[[1]]
  i <- grep("^statement:\\s*params\\.sqlWriteBlastNoHit\\b", chains[-1]) + 1L
  expect_length(i, 1L)
  feeder <- chains[i - 1L]
  expect_match(feeder, "sample_agg\\s*\\.filter\\s*\\{[^}]*ranked")
  # sample_agg groups by groupKey(id, n_paths) without remainder, so a crashed path keeps the sample out
  agg <- regmatches(code, regexpr("perpath_ch\\s*\\.combine[\\s\\S]*?\\.set \\{ sample_agg \\}", code, perl = TRUE))
  expect_match(agg, "groupKey(id, n_paths)", fixed = TRUE)
  expect_false(grepl("remainder", agg))
})

test_that("guard: only In progress is promoted; Failed keeps its state; others untouched", {
  con <- noref_db()
  for (s in c(0L, 1L, 2L, 3L)) add_sample(con, paste0("S", s), s, "keep")
  for (id in paste0("S", 0:3)) { no_hit(con, id); fetch_failed(con, id, "X.1") }
  r <- DBI::dbGetQuery(con, "SELECT * FROM assemble ORDER BY ID")
  expect_equal(r$assemble_switch, 0:3)
  expect_equal(r$assemble_notes[1:3], rep("keep", 3))
  expect_equal(r$blast_accession[1:3], rep("OLD.1", 3))
  expect_match(r$assemble_notes[4], "[blast] No GenBank reference", fixed = TRUE)
})

test_that("fragmented sample with no reference: Success with a join note, whatever the order", {
  con <- noref_db()
  add_sample(con, "A", 4L); add_sample(con, "B", 4L); add_sample(con, "F", 4L)
  no_hit(con, "A"); join_noref(con, "A")
  join_noref(con, "B"); fetch_failed(con, "B", "MN1.1")
  r <- DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID IN ('A', 'B') ORDER BY ID")
  expect_equal(r$assemble_switch, c(2L, 2L))
  expect_equal(r$join_notes, rep(nf_sql(sj, "joinNoRefMsg"), 2))
  expect_match(r$join_notes[1], "^Not joined: this sample has no GenBank reference")
  expect_true(all(is.na(r$join_switch)))
  # the join no-reference write never touches the state
  join_noref(con, "F")
  expect_equal(row_of(con, "F")$assemble_switch, 4L)
})

test_that("missing coverage keeps a dropped join sample Failed in either order", {
  con <- noref_db()
  add_sample(con, "A", 4L); add_sample(con, "B", 4L)
  no_hit(con, "A"); join_failed(con, "A")
  join_failed(con, "B"); no_hit(con, "B")
  r <- DBI::dbGetQuery(con, "SELECT * FROM assemble ORDER BY ID")
  expect_equal(r$assemble_switch, c(3L, 3L))
  expect_true(all(grepl("[blast] No GenBank reference", r$assemble_notes, fixed = TRUE)))
})

test_that("dropped join samples are Failed only when coverage is missing, in both pipelines", {
  code <- paste(sub("//.*$", "", readLines(app_sys("nextflow", "modules", sj), warn = FALSE)), collapse = "\n")
  expect_match(code, "dropped\\s*\\.branch\\s*\\{\\s*id,\\s*missing,\\s*no_cov\\s*->\\s*failed:\\s*no_cov")
  chains <- strsplit(code, "\\.sqlInsert\\(")[[1]]
  i <- grep("^statement:\\s*params\\.sqlWriteJoinNoRef\\b", chains[-1]) + 1L
  expect_length(i, 1L)
  expect_match(chains[i - 1L], "dropped_by\\.no_ref")
  main <- readLines(app_sys("nextflow", "main.nf"), warn = FALSE)
  expect_equal(sum(grepl("tuple(row[0], missing.join(', '), row[4] == null)", main, fixed = TRUE)), 2L)
})

test_that("the reference download is never cached", {
  nf <- readLines(app_sys("nextflow", "modules", "blast_ref_fetch.nf"), warn = FALSE)
  body <- nf[grep("^process blast_ref_fetch \\{", nf):grep("^process blast_ref_stamp \\{", nf)]
  expect_true(any(grepl("^\\s*cache false\\s*$", body)))
})

test_that("notes use the agreed vocabulary and never send the user to Ready to run", {
  for (m in c(nf_sql(bg, "blastNoHitMsg"), nf_sql(brf, "refFetchFailedMsg"), nf_sql(sj, "joinNoRefMsg"))) {
    expect_false(grepl("Ready|re-run|rerun|\u2014|piece|fragment\\b", m), info = m)
    expect_true(all(utf8ToInt(m) < 128), info = m)
  }
})

test_that("All BLAST Hits says the search found nothing once it has run", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT, assemble_opts TEXT)")
  DBI::dbExecute(con, "CREATE TABLE assemble_opts (assemble_opts TEXT, min_assembly_length INTEGER)")
  DBI::dbExecute(con, "INSERT INTO assemble_opts VALUES ('default', 1000), ('nolen', NULL)")
  DBI::dbExecute(con, "INSERT INTO assemble VALUES ('N', 'default'), ('U', 'default'), ('X', 'default'),
                       ('S', 'default'), ('I', 'default'), ('D', 'nolen'), ('P', 'default')")
  DBI::dbExecute(con, "CREATE TABLE assemblies (ID TEXT, path INTEGER, scaffold INTEGER, length INTEGER,
                       length_raw INTEGER, ignore INTEGER, blast_accession TEXT)")
  DBI::dbExecute(con, "INSERT INTO assemblies VALUES
    ('N', 1, 1, 5000, 5000, 0, 'NO HIT'), ('N', 1, 2, 6000, 6000, 0, 'NO HIT'),
    ('U', 1, 1, 5000, 5000, 0, NULL),
    ('X', 1, 1, 5000, 5000, 0, 'NO HIT'), ('X', 2, 1, 5000, 5000, 0, NULL),
    -- a contig below the minimum length is never searched
    ('S', 1, 1, 5000, 5000, 0, 'NO HIT'), ('S', 1, 2, 300, 300, 1, NULL),
    -- a searched contig the user ignored afterwards keeps its result
    ('I', 1, 1, 5000, 5000, 0, 'NO HIT'), ('I', 1, 2, 4000, 4000, 1, 'NO HIT'),
    -- no minimum set: the pipeline uses 500
    ('D', 1, 1, 5000, 5000, 0, 'NO HIT'), ('D', 1, 2, 400, 400, 1, NULL),
    -- a scaffold or consensus is never searched; trimming by curation shortens length, not length_raw
    ('P', 0, 1, 9000, 9000, 0, NULL), ('P', 1, 1, 800, 1200, 0, 'NO HIT')")
  for (id in c("N", "S", "I", "D", "P")) {
    expect_match(blast_hits_empty_text(con, id), "^BLAST found no match in GenBank", info = id)
  }
  expect_match(blast_hits_empty_text(con, "U"), "yet")
  # some contigs found nothing, the search did not finish for the rest
  expect_false(grepl("found no match", blast_hits_empty_text(con, "X")))
  expect_match(blast_hits_empty_text(con, "X"), "did not finish")
})

test_that("a fragmented sample with joining off gets no join note for a missing reference", {
  con <- noref_db()
  for (id in c("ON", "OFF", "UNSET")) add_sample(con, id, 4L)
  DBI::dbExecute(con, "UPDATE assemble SET join_notes = 'old note', assemble_opts = LOWER(ID)")
  for (id in c("ON", "OFF", "UNSET")) { no_hit(con, id); join_noref(con, id) }
  r <- DBI::dbGetQuery(con, "SELECT * FROM assemble ORDER BY ID")
  expect_equal(r$ID, c("OFF", "ON", "UNSET"))
  expect_equal(r$assemble_switch, c(2L, 2L, 2L))
  expect_equal(r$join_notes[2], nf_sql(sj, "joinNoRefMsg"))
  expect_true(all(is.na(r$join_notes[c(1, 3)])))
  expect_true(all(is.na(r$join_switch)))
})

# The reference download task, run as Nextflow would run it, with a stand-in
# Rscript that downloads only the accessions named in `ok`
run_fetch_script <- function(accs, ok, stored, env = parent.frame()) {
  nf <- readLines(app_sys("nextflow", "modules", "blast_ref_fetch.nf"), warn = FALSE)
  from <- grep("^process blast_ref_fetch \\{", nf)
  q <- grep("^\\s*'''\\s*$", nf)
  q <- q[q > from][1:2]
  sh <- nf[(q[1] + 1):(q[2] - 1)]
  sh <- gsub("!{task.attempt}", "1", sh, fixed = TRUE)
  sh <- gsub("!{params.ncbi_api_key ?: \"\"}", "", sh, fixed = TRUE)
  sh <- gsub("!{acc_csv}", paste(accs, collapse = ","), sh, fixed = TRUE)
  d <- withr::local_tempdir(.local_envir = env)
  bin <- file.path(d, "bin"); dir.create(bin)
  writeLines(c("#!/bin/bash", paste0("for a in ", paste(ok, collapse = " "), "; do"),
               "  mkdir -p ref_$a && echo downloaded > ref_$a/blast_ref_sequence.txt", "done"),
             file.path(bin, "Rscript"))
  Sys.chmod(file.path(bin, "Rscript"), "755")
  task <- file.path(d, "task"); dir.create(file.path(task, "stored"), recursive = TRUE)
  src <- file.path(d, "src")
  for (a in stored) {
    dir.create(file.path(src, paste0("ref_", a)), recursive = TRUE)
    writeLines("stored", file.path(src, paste0("ref_", a), "blast_ref_sequence.txt"))
    file.symlink(file.path(src, paste0("ref_", a)), file.path(task, "stored", paste0("ref_", a)))
  }
  writeLines(sh, file.path(d, "cmd.sh"))
  err <- withr::with_dir(task, withr::with_path(bin, system2("bash", c("-ue", file.path(d, "cmd.sh")),
                                                             stdout = TRUE, stderr = TRUE)))
  dirs <- sort(list.files(task, pattern = "^ref_"))
  list(dirs = dirs, err = err, task = task,
       seq = vapply(dirs, function(x) readLines(file.path(task, x, "blast_ref_sequence.txt")), ""))
}

test_that("a failed download falls back to the reference stored in the project", {
  skip_on_os("windows")
  r <- run_fetch_script(c("A.1", "B.1", "C.1"), ok = "A.1", stored = c("A.1", "B.1"))
  expect_equal(r$dirs, c("ref_A.1", "ref_B.1"))
  expect_equal(unname(r$seq), c("downloaded", "stored"))
  # a real folder, not a link into the staged input
  expect_false(nzchar(Sys.readlink(file.path(r$task, "ref_B.1"))))
  expect_true(any(grepl("B.1", r$err, fixed = TRUE)))
  expect_false(any(grepl("A.1", r$err, fixed = TRUE)))
  # nothing downloaded and nothing stored: no folder, so the sample gets the [ref] note
  r <- run_fetch_script("C.1", ok = character(0), stored = character(0))
  expect_length(r$dirs, 0L)
})

test_that("stored references reach the download task, and a no-hit sample's old reference files go", {
  main <- paste(readLines(app_sys("nextflow", "main.nf"), warn = FALSE), collapse = "\n")
  done <- regmatches(main, regexpr("workflow\\.onComplete \\{[\\s\\S]*?\n\\}", main, perl = TRUE))
  expect_match(done, "BlastRefs.drop(\"${workflow.workDir}/stored_refs\"", fixed = TRUE)
  wf <- paste(sub("//.*$", "", readLines(app_sys("nextflow", "modules", brf), warn = FALSE)), collapse = "\n")
  expect_match(wf, "BlastRefs\\.stored\\(")
  expect_match(wf, "blast_ref_fetch\\(\\s*fetch_batches\\s*\\)")
  nf <- paste(readLines(app_sys("nextflow", "modules", "blast_ref_fetch.nf"), warn = FALSE), collapse = "\n")
  expect_match(nf, "path(stored, stageAs: 'stored/*')", fixed = TRUE)
  code <- paste(sub("//.*$", "", readLines(app_sys("nextflow", "modules", bg), warn = FALSE)), collapse = "\n")
  chains <- strsplit(code, "\\.sqlInsert\\(")[[1]]
  i <- grep("^statement:\\s*params\\.sqlWriteBlastNoHit\\b", chains[-1]) + 1L
  expect_match(chains[i - 1L], "BlastRefs\\.clear\\(")
})

test_that("a sample whose top reference came from the stored copy is treated as a good download", {
  con <- noref_db()
  add_sample(con, "S", 4L, "Assembly is in 2 contigs.; [ref] No GenBank reference: old")
  DBI::dbExecute(con, gsub("${stripBlastAndRefTagsSql()}", "assemble_notes", nf_sql(brf, "sqlWriteBlastRefGood"), fixed = TRUE),
                 params = list("S"))
  r <- row_of(con, "S")
  expect_equal(r$assemble_switch, 2L)
  expect_equal(r$poor_blast_ref, "good")
})

test_that("stored copies are complete or not written, and old reference files are cleared (Nextflow)", {
  skip_on_cran()
  skip_on_ci()
  skip_if(Sys.which("nextflow") == "", "nextflow not installed")
  d <- withr::local_tempdir()
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "CREATE TABLE blast_ref_sequences (accession TEXT PRIMARY KEY, sequence TEXT NOT NULL,
    ref_length INTEGER, genetic_code INTEGER, lineage TEXT, topology TEXT, time_stamp INTEGER)")
  DBI::dbExecute(con, "CREATE TABLE blast_ref_annotations (accession TEXT NOT NULL, gene TEXT NOT NULL, type TEXT,
    pos1 INTEGER, pos2 INTEGER, direction TEXT, ref_length INTEGER, partial_start INTEGER, partial_stop INTEGER,
    time_stamp INTEGER, PRIMARY KEY (accession, gene, pos1))")
  DBI::dbExecute(con, "INSERT INTO blast_ref_sequences VALUES
    ('GOOD.1', 'ACGTACGTAA', 10, 5, 'Chordata; Perciformes', 'circular', 1),
    ('NOANN.1', 'ACGTACGTAA', 10, 2, NULL, NULL, 1),
    ('BAD.1', '<html>error</html>', 18, 2, NULL, NULL, 1)")
  DBI::dbExecute(con, "INSERT INTO blast_ref_annotations VALUES
    ('GOOD.1', 'COX1', 'PCG', 1, 6, '+', 10, 0, 1, 1),
    ('GOOD.1', 'trnF', 'tRNA', 7, 10, '-', 10, NULL, NULL, 1),
    ('BAD.1', 'COX1', 'PCG', 1, 6, '+', 18, 0, 0, 1)")
  DBI::dbDisconnect(con)
  old <- file.path(d, "out", "S1", "assemble", "default")
  dir.create(file.path(old, "blast_ref_OLD.1"), recursive = TRUE)
  writeLines("{}", file.path(old, "blast_ref_OLD.1", "remote_blast_ref.json"))
  writeLines("{}", file.path(old, "remote_blast_ref.json"))
  writeLines("x", file.path(old, "blast_genbank_1.txt"))
  file.copy(app_sys("nextflow", "lib"), d, recursive = TRUE)
  writeLines("plugins {\n id 'nf-sqldb@0.5.0'\n}", file.path(d, "nextflow.config"))
  writeLines(c(
    "workflow {",
    "  def st = \"${launchDir}/st\"",
    "  def got = BlastRefs.stored(\"${launchDir}/.sqlite\", ['GOOD.1', 'NOANN.1', 'BAD.1', 'MISS.1'], st)",
    "  new File(\"${launchDir}/got.txt\").text = got.collect { it.toString() }.join('\\n')",
    "  def kept = new File(\"${launchDir}/kept\"); kept.mkdirs()",
    "  got[0].toFile().listFiles().each { f -> new File(kept, f.name).text = f.text }",
    "  def again = BlastRefs.stored(\"${launchDir}/.sqlite\", ['MISS.1', 'GOOD.1'], st)",
    "  new File(\"${launchDir}/again.txt\").text = again.collect { it.toString() }.join('\\n')",
    "  def seqf = new File(\"${st}/GOOD.1/ref_GOOD.1/blast_ref_sequence.txt\")",
    "  seqf.text = 'marker'",
    "  BlastRefs.stored(\"${launchDir}/.sqlite\", ['GOOD.1'], st)",
    "  new File(\"${launchDir}/seq_after.txt\").text = seqf.text",
    "  new File(\"${launchDir}/st_list.txt\").text = new File(st).list().join(',')",
    "  BlastRefs.drop(st)",
    "  BlastRefs.clear(\"${launchDir}/out/S1/assemble/default\")",
    "  new File(\"${launchDir}/none.txt\").text = BlastRefs.stored(\"${launchDir}/missing.sqlite\", ['GOOD.1'], \"${launchDir}/st2\").size().toString()",
    "}"
  ), file.path(d, "main.nf"))
  withr::with_dir(d, withr::with_envvar(c(NXF_SYNTAX_PARSER = "v1"), suppressWarnings(
    system2("nextflow", c("run", "main.nf"), stdout = FALSE, stderr = FALSE)
  )))
  skip_if(!file.exists(file.path(d, "got.txt")) && !nzchar(Sys.getenv("MITOPILOT_NF_TESTS")),
          "nextflow could not run here")
  got <- readLines(file.path(d, "got.txt"), warn = FALSE)
  expect_length(got, 1L)
  expect_equal(basename(got), "ref_GOOD.1")
  kept <- file.path(d, "kept")
  expect_equal(sort(list.files(kept)), sort(c("blast_ref_annotations.csv", "blast_ref_sequence.txt",
                                             "blast_ref_genetic_code.txt", "remote_blast_ref.json")))
  expect_equal(readLines(file.path(kept, "blast_ref_sequence.txt")), "ACGTACGTAA")
  expect_equal(readLines(file.path(kept, "blast_ref_genetic_code.txt")), "5")
  ann <- utils::read.csv(file.path(kept, "blast_ref_annotations.csv"))
  expect_equal(names(ann), c("gene", "type", "pos1", "pos2", "direction", "ref_length", "partial_start", "partial_stop"))
  expect_equal(ann$gene, c("COX1", "trnF"))
  expect_equal(ann$pos2, c(6L, 10L))
  j <- jsonlite::fromJSON(file.path(kept, "remote_blast_ref.json"), simplifyDataFrame = TRUE)
  expect_equal(j$accession, "GOOD.1")
  expect_equal(j$sequence, "ACGTACGTAA")
  expect_equal(j$genetic_code, 5L)
  expect_equal(j$topology, "circular")
  expect_equal(j$lineage, "Chordata; Perciformes")
  expect_equal(j$pcg$gene, "COX1")
  expect_equal(j$pcg$pos1, 1L)
  expect_equal(readLines(file.path(d, "none.txt"), warn = FALSE), "0")
  # one copy per accession per run, shared by every sample and not written again
  expect_equal(readLines(file.path(d, "again.txt"), warn = FALSE), got)
  expect_equal(readLines(file.path(d, "seq_after.txt"), warn = FALSE), "marker")
  expect_equal(readLines(file.path(d, "st_list.txt"), warn = FALSE), "GOOD.1")
  # removed at the end of the run
  expect_false(dir.exists(file.path(d, "st")))
  # the old run's reference files are gone, the BLAST results stay
  expect_equal(list.files(old), "blast_genbank_1.txt")
})
