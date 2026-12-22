# Search GenBank again in the reads pipeline: the real pipeline SQL runs on SQLite

br <- "blast_redo_workflow.nf"

redo_db <- function(env = parent.frame()) {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  withr::defer(DBI::dbDisconnect(con), envir = env)
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT PRIMARY KEY, assemble_switch INTEGER, blast_switch INTEGER,
    assemble_lock INTEGER DEFAULT 0, time_stamp INTEGER, assemble_notes TEXT, poor_blast_ref TEXT,
    blast_accession TEXT, blast_accession_auto TEXT, blast_species TEXT, blast_pident REAL, blast_qcovs REAL,
    blast_evalue REAL, blast_lineage TEXT, join_switch INTEGER, join_notes TEXT)")
  DBI::dbExecute(con, "CREATE TABLE assemblies (ID TEXT, path INTEGER, scaffold INTEGER, blast_accession TEXT,
    blast_species TEXT, blast_pident REAL, blast_qcovs REAL, blast_evalue REAL, blast_lineage TEXT)")
  DBI::dbExecute(con, "CREATE TABLE blast_ref_candidates (ID TEXT, path INTEGER, scaffold INTEGER, accession TEXT)")
  DBI::dbExecute(con, "CREATE TABLE blast_ref_override (ID TEXT, path INTEGER, scaffold INTEGER, accession TEXT)")
  con
}

redo_project_db <- function(dir, ids) {
  mapping <- file.path(dir, "mapping.csv")
  utils::write.csv(data.frame(ID = ids, Taxon = "Danio rerio",
                              R1 = paste0(ids, "_R1.fastq.gz"), R2 = paste0(ids, "_R2.fastq.gz")),
                   mapping, row.names = FALSE)
  db <- file.path(dir, ".sqlite")
  suppressWarnings(new_db(db_path = db, mapping_fn = mapping))
  DBI::dbConnect(RSQLite::SQLite(), db)
}

add_row <- function(con, id, state, flag, notes = NA_character_, lock = 0L, ts = 100L) {
  DBI::dbExecute(con, paste(
    "INSERT INTO assemble (ID, assemble_switch, blast_switch, assemble_lock, time_stamp, assemble_notes,",
    "poor_blast_ref, blast_accession, blast_accession_auto, blast_species, blast_pident, blast_qcovs,",
    "blast_evalue, blast_lineage, join_notes) VALUES (?, ?, ?, ?, ?, ?, 'good', 'OLD.1', 'OLD.1', 'Old species', 99, 98, 0,",
    "'Old;lineage', 'Not joined: old.')"), params = list(id, state, flag, lock, ts, notes))
}

row_of <- function(con, id) DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID = ?", params = list(id))

ref_cols <- c("blast_accession", "blast_accession_auto", "blast_species", "blast_pident", "blast_qcovs",
              "blast_evalue", "blast_lineage", "poor_blast_ref", "join_notes")

# Body of a process or workflow block, comments removed
nf_block <- function(file, start) {
  nf <- sub("//.*$", "", readLines(file, warn = FALSE))
  i <- grep(start, nf)[1]
  j <- i + which(nf[(i + 1):length(nf)] == "}")[1]
  paste(nf[i:j], collapse = "\n")
}

test_that("start write: queued and interrupted samples go In progress with no reference; others untouched", {
  con <- redo_db()
  add_row(con, "S2", 2L, 1L, "Assembly is in 3 contigs.; [ref] old")
  add_row(con, "S3", 3L, 1L, "[blast] old")
  add_row(con, "S4", 4L, 2L)
  add_row(con, "SL", 2L, 1L, "kept", lock = 1L)
  add_row(con, "S1", 1L, 1L, "kept")
  add_row(con, "SN", 2L, NA_integer_, "kept")
  before <- DBI::dbGetQuery(con, "SELECT * FROM assemble ORDER BY ID")
  sql <- nf_sql(br, "sqlBlastRedoStart")
  n <- vapply(c("S2", "S3", "S4", "SL", "S1", "SN"),
              function(id) DBI::dbExecute(con, sql, params = list(500L, id)), 0)
  expect_equal(unname(n), c(1, 1, 1, 0, 0, 0))
  r <- DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID IN ('S2', 'S3', 'S4') ORDER BY ID")
  expect_equal(r$assemble_switch, c(4L, 4L, 4L))
  expect_equal(r$blast_switch, c(2L, 2L, 2L))
  expect_equal(r$time_stamp, c(500L, 500L, 500L))
  for (k in ref_cols) expect_true(all(is.na(r[[k]])), info = k)
  expect_equal(r$assemble_notes, c("Assembly is in 3 contigs.", "", ""))
  after <- DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID IN ('SL', 'S1', 'SN') ORDER BY ID")
  expect_equal(as.list(after), as.list(before[before$ID %in% c("SL", "S1", "SN"), ]))
})

test_that("the start clears every hit on the sample's contigs, and its candidate references", {
  d <- withr::local_tempdir()
  con <- redo_project_db(d, c("S", "T"))
  withr::defer(DBI::dbDisconnect(con))
  # the real table, so a blast_ column added later has to be cleared too
  hit <- grep("^blast_", DBI::dbListFields(con, "assemblies"), value = TRUE)
  DBI::dbExecute(con, "DELETE FROM assemblies")
  DBI::dbExecute(con, "INSERT INTO assemblies (ID, path, scaffold, sequence, ignore) VALUES
    ('S', 0, 0, 'A', 0), ('S', 1, 1, 'A', 1), ('S', 1, 2, 'A', 0), ('S', 2, 1, 'A', 0), ('T', 1, 1, 'A', 0)")
  DBI::dbExecute(con, paste0("UPDATE assemblies SET ", paste0(hit, " = '1'", collapse = ", ")))
  DBI::dbExecute(con, "INSERT INTO blast_ref_candidates (ID, path, scaffold, accession) VALUES
    ('S', 1, 1, 'A.1'), ('S', 2, 1, 'B.1'), ('T', 1, 1, 'A.1')")
  DBI::dbExecute(con, nf_sql(br, "sqlBlastRedoContigs"), params = list("S"))
  DBI::dbExecute(con, nf_sql(br, "sqlBlastRedoCandidates"), params = list("S"))
  r <- DBI::dbGetQuery(con, "SELECT * FROM assemblies ORDER BY ID, path, scaffold")
  # a scaffold or consensus (path 0) keeps the hit it took over
  for (k in hit) expect_equal(is.na(r[[k]]), c(FALSE, TRUE, TRUE, TRUE, FALSE), info = k)
  expect_equal(r$sequence, rep("A", 5))
  expect_equal(r$ignore, c(0L, 1L, 0L, 0L, 0L))
  expect_equal(DBI::dbGetQuery(con, "SELECT ID FROM blast_ref_candidates")$ID, "T")
})

test_that("the start transaction clears a reference chosen by hand; a refused sample keeps its own", {
  con <- redo_db()
  add_row(con, "S", 2L, 1L)
  add_row(con, "R", 2L, 1L)
  DBI::dbExecute(con, "INSERT INTO blast_ref_override VALUES ('S', 1, 1, 'H.1'), ('S', 1, 2, 'H.2'), ('R', 1, 1, 'H.3')")
  p <- nf_block(app_sys("nextflow", "modules", br), "^process redo_db \\{")
  by_action <- strsplit(p, "action == ", fixed = TRUE)[[1]]
  for (s in c("sqlBlastRedoContigs", "sqlBlastRedoCandidates", "sqlBlastRedoOverride")) {
    expect_match(by_action[2], paste0("^'start'.*if \\(started\\) \\{[^}]*", s))
  }
  expect_equal(sum(grepl("sqlBlastRedoOverride", by_action, fixed = TRUE)), 1L)
  DBI::dbExecute(con, nf_sql(br, "sqlBlastRedoStart"), params = list(500L, "S"))
  DBI::dbExecute(con, nf_sql(br, "sqlBlastRedoOverride"), params = list("S"))
  DBI::dbExecute(con, nf_sql(br, "sqlBlastRedoRefused"), params = list("m", "m", "R"))
  expect_equal(DBI::dbGetQuery(con, "SELECT ID, accession FROM blast_ref_override"),
               data.frame(ID = "R", accession = "H.3"))
})

test_that("clear write changes only the flag", {
  con <- redo_db()
  add_row(con, "S", 1L, 1L, "note")
  before <- row_of(con, "S")
  DBI::dbExecute(con, nf_sql(br, "sqlBlastRedoClear"), params = list("S"))
  after <- row_of(con, "S")
  expect_true(is.na(after$blast_switch))
  expect_equal(after[names(after) != "blast_switch"], before[names(before) != "blast_switch"])
})

test_that("refused write keeps the state (In progress becomes Failed) and notes why", {
  con <- redo_db()
  add_row(con, "R2", 2L, 1L, "Assembly is in 3 contigs.")
  add_row(con, "R3", 3L, 1L, "Assembly is in 2 contigs.; [blast] older")
  add_row(con, "R4", 4L, 2L)
  msg <- "[blast] Search GenBank again did not run: why. Nothing was changed."
  sql <- nf_sql(br, "sqlBlastRedoRefused")
  for (id in c("R2", "R3", "R4")) DBI::dbExecute(con, sql, params = list(msg, msg, id))
  r <- DBI::dbGetQuery(con, "SELECT * FROM assemble ORDER BY ID")
  expect_equal(r$assemble_switch, c(2L, 3L, 3L))
  expect_true(all(is.na(r$blast_switch)))
  expect_equal(r$assemble_notes, c(paste0("Assembly is in 3 contigs.; ", msg),
                                   paste0("Assembly is in 2 contigs.; ", msg), msg))
  expect_equal(r$blast_accession, rep("OLD.1", 3))
  expect_equal(r$join_notes, rep("Not joined: old.", 3))
})

test_that("end of run: an interrupted search is Failed and queued again; finished ones are cleared", {
  con <- redo_db()
  add_row(con, "I", 4L, 2L, "Assembly is in 2 contigs.", ts = 500L)
  add_row(con, "O", 4L, 2L, "old run", ts = 400L)
  add_row(con, "D2", 2L, 2L, ts = 500L)
  add_row(con, "D3", 3L, 2L, ts = 500L)
  add_row(con, "Q2", 2L, 1L)
  add_row(con, "Q3", 3L, 1L)
  before <- DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID = 'O'")
  DBI::dbExecute(con, nf_sql(br, "sqlBlastRedoInterrupted"), params = list(500L))
  DBI::dbExecute(con, nf_sql(br, "sqlBlastRedoFinished"))
  r <- DBI::dbGetQuery(con, "SELECT * FROM assemble ORDER BY ID")
  rownames(r) <- r$ID
  expect_equal(r["I", "assemble_switch"], 3L)
  expect_equal(r["I", "blast_switch"], 1L)
  expect_equal(r["I", "assemble_notes"], paste0(
    "Assembly is in 2 contigs.; [blast] The GenBank search was stopped before it finished, so this sample ",
    "has no GenBank reference. It is queued again and runs on the next update."))
  expect_equal(as.list(r["O", ]), as.list(before))
  expect_true(all(is.na(r[c("D2", "D3"), "blast_switch"])))
  expect_equal(r[c("Q2", "Q3"), "blast_switch"], c(1L, 1L))
})

test_that("redo query returns queued and interrupted unlocked samples with what the split needs", {
  d <- withr::local_tempdir()
  con <- redo_project_db(d, c("Q1", "Q2", "QA", "QL", "QN"))
  withr::defer(DBI::dbDisconnect(con))
  auto_add_set(con, "auto1", "Auto")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 2, blast_switch = 1")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 4, blast_switch = 2 WHERE ID = 'Q2'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = 'auto1', blast_opts = 'gone' WHERE ID = 'QA'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'QL'")
  DBI::dbExecute(con, "UPDATE assemble SET blast_switch = NULL WHERE ID = 'QN'")
  DBI::dbExecute(con, "DELETE FROM assemblies")
  DBI::dbExecute(con, "INSERT INTO assemblies (ID, path, scaffold) VALUES
    ('Q1', 0, 0), ('Q1', 1, 1), ('Q1', 1, 2), ('Q1', 2, 1), ('Q2', 1, 1)")
  r <- DBI::dbGetQuery(con, nf_sql(br, "sqlReadBlastRedo"))
  expect_equal(ncol(r), 9L)
  r <- r[order(r[[1]]), ]
  expect_equal(r[[1]], c("Q1", "Q2", "QA"))
  expect_equal(r[[2]], c("default", "default", "auto1"))
  expect_equal(r[[3]], c(2L, 4L, 2L))
  expect_equal(r[[4]], c(1L, 2L, 1L))
  expect_equal(r[[5]], c(1L, 1L, NA))
  expect_equal(r[[7]], c("GetOrganelle", "GetOrganelle", "Auto"))
  expect_equal(r[[8]][1:2], c(500L, 500L))
  expect_equal(r[[9]][1:2], c("1,2", "1"))
})

test_that("preprocess skips a sample whose search was cut short, not one set to Ready to run", {
  d <- withr::local_tempdir()
  con <- redo_project_db(d, c("P4F2", "P4", "P1F2"))
  withr::defer(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 4, blast_switch = 2 WHERE ID = 'P4F2'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 4 WHERE ID = 'P4'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 1, blast_switch = 2 WHERE ID = 'P1F2'")
  r <- DBI::dbGetQuery(con, nf_sql("preprocess_workflow.nf", "sqlRead"))
  expect_setequal(r[[1]], c("P4", "P1F2"))
})

ua_project_db <- function(dir, ids) {
  mapping <- file.path(dir, "mapping.csv")
  utils::write.csv(data.frame(ID = ids, Taxon = "Danio rerio", Assembly = paste0(ids, ".fasta"),
                              Topology = "linear"), mapping, row.names = FALSE)
  db <- file.path(dir, ".sqlite")
  suppressWarnings(new_db_userAsmb(db_path = db, mapping_fn = mapping, no_raw_data = TRUE))
  DBI::dbConnect(RSQLite::SQLite(), db)
}

test_that("user assemblies: a search cut short is not assembled again, one set to Ready to run is", {
  d <- withr::local_tempdir()
  con <- ua_project_db(d, c("U4F2", "U4", "U1F2"))
  withr::defer(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 4, blast_switch = 2 WHERE ID = 'U4F2'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 4 WHERE ID = 'U4'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 1, blast_switch = 2 WHERE ID = 'U1F2'")
  r <- DBI::dbGetQuery(con, nf_sql("coverage_userAsmb_workflow.nf", "sqlRead"))
  expect_setequal(r[[1]], c("U4", "U1F2"))
})

test_that("user assemblies: the assembly summary never sets back a sample already at Success or Failed", {
  d <- withr::local_tempdir()
  con <- ua_project_db(d, c("A1", "A4", "A2", "A3"))
  withr::defer(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 1, assemble_notes = NULL WHERE ID = 'A1'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 4, assemble_notes = NULL WHERE ID = 'A4'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 2, assemble_notes = '[blast] No GenBank reference.',
    poor_blast_ref = NULL WHERE ID = 'A2'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 3, assemble_notes = '[blast] BLAST produced no output.',
    poor_blast_ref = 'failed' WHERE ID = 'A3'")
  before <- DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID IN ('A2', 'A3') ORDER BY ID")
  sql <- nf_sql("coverage_userAsmb_workflow.nf", "sqlWriteAssemble")
  n <- vapply(c("A1", "A4", "A2", "A3"), function(id) {
    DBI::dbExecute(con, sql, params = list(1L, 2L, "9000;800", "linear", "4", "Assembly is in 2 contigs.", 500L, id))
  }, 0)
  expect_equal(unname(n), c(1, 1, 0, 0))
  r <- DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID IN ('A1', 'A4') ORDER BY ID")
  expect_equal(r$assemble_switch, c(4L, 4L))
  expect_equal(r$assemble_notes, rep("Assembly is in 2 contigs.", 2))
  after <- DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID IN ('A2', 'A3') ORDER BY ID")
  expect_equal(after, before)
})

test_that("user assemblies: each search starts once its own summary is saved, not after other samples' coverage (Nextflow)", {
  skip_on_cran()
  skip_on_ci()
  skip_on_os("windows")
  skip_if(Sys.which("nextflow") == "", "nextflow not installed")
  d <- withr::local_tempdir()
  con <- ua_project_db(d, c("S1", "S2"))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 1")
  # as after a project's first run: switching to WAL at launch races between connections
  DBI::dbGetQuery(con, "PRAGMA journal_mode = WAL")
  DBI::dbDisconnect(con)
  seq <- paste(rep("ACGT", 200), collapse = "")
  for (id in c("S1", "S2")) {
    o <- file.path(d, "cov", id)
    dir.create(o, recursive = TRUE)
    # S1 in two contigs: its summary must wait for both, and only for both
    n <- if (id == "S1") 2 else 1
    writeLines(c(rbind(paste0(">", id, ".1.", seq_len(n), " linear"), seq)),
               file.path(o, paste0(id, "_assembly_1.fasta")))
    writeLines(c("SeqId,MeanDepth,GC,ErrorRate", paste0(id, ".1.", seq_len(n), ",10,0.4,0.01")),
               file.path(o, paste0(id, "_assembly_1_coverageStats.csv")))
  }
  writeLines(c("plugins {\n id 'nf-sqldb@0.5.0'\n}",
               "sql { db { sqlite { url = 'jdbc:sqlite:.sqlite?journal_mode=WAL&busy_timeout=5000' } } }",
               "params.publishDir = 'out'", "params.coverage = [executor: 'local']",
               "params.assemble = [executor: 'local']", "params.blast_gb = [:]",
               "params.circularize = [:]", "params.find_mito = [:]"),
             file.path(d, "nextflow.config"))
  file.copy(app_sys("nextflow", "lib"), d, recursive = TRUE)
  # stand-in for the BLAST outcome write: guarded on In progress, run the moment the search is released
  outcome <- "UPDATE assemble SET assemble_switch = 2 WHERE ID = ? AND assemble_switch = 4"
  writeLines(c(
    "include { fromQuery; sqlInsert } from 'plugin/nf-sqldb'",
    "params.ts = '500'",
    paste0("include { COVERAGE_userAsmb_WRITE } from '",
           app_sys("nextflow", "modules", "coverage_userAsmb_workflow.nf"), "'"),
    "workflow {",
    "  def c = launchDir.resolve('cov')",
    "  def ids = ['S1', 'S2']",
    "  def ord = launchDir.resolve('order.txt').toFile()",
    "  def item = { id ->",
    "    def csv = c.resolve(id).resolve(id + '_assembly_1_coverageStats.csv')",
    "    def fa = c.resolve(id).resolve(id + '_assembly_1.fasta')",
    "    tuple([csv, fa], c.resolve(id), id, fa, 'default') }",
    # S2's coverage finishes 4 s later
    "  def cov = channel.of('S1')",
    "    .mix(channel.of('S2').map { id -> sleep(4000); ord << 'S2 coverage done\\n'; id })",
    "    .map { id -> item(id) }",
    "  def lk = { v -> channel.fromList(ids.collect { id -> tuple(id, v) }) }",
    "  COVERAGE_userAsmb_WRITE(cov, lk(500), lk(500), lk(0), lk(1))",
    # notes the state the sample is in when its search is released, then writes the outcome
    "  COVERAGE_userAsmb_WRITE.out.blast_in.subscribe { id, a, o ->",
    "    AutoPick.connect(\"${launchDir}/.sqlite\".toString()).withCloseable { conn ->",
    "      AutoPick.exec(conn, 'PRAGMA busy_timeout=60000')",
    "      def st = AutoPick.rows(conn, 'SELECT assemble_switch FROM assemble WHERE ID = ?', [id])[0].assemble_switch",
    "      ord << \"search ${id} ${st}\\n\"",
    paste0("      AutoPick.exec(conn, '", outcome, "', [id])"),
    "    }",
    "  }",
    "}"
  ), file.path(d, "main.nf"))
  withr::with_dir(d, withr::with_envvar(c(NXF_SYNTAX_PARSER = "v1"), suppressWarnings(
    system2("nextflow", c("run", "main.nf"), stdout = FALSE, stderr = FALSE)
  )))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con))
  a <- DBI::dbGetQuery(con, "SELECT ID, assemble_switch, time_stamp FROM assemble ORDER BY ID")
  skip_if(!any(a$time_stamp %in% 500L) && !nzchar(Sys.getenv("MITOPILOT_NF_TESTS")), "nextflow could not run here")
  expect_equal(a$time_stamp, c(500L, 500L))
  expect_equal(a$assemble_switch, c(2L, 2L))
  # S1 searched while S2's coverage was still running, and each only once its summary was saved
  expect_equal(readLines(file.path(d, "order.txt")), c("search S1 4", "S2 coverage done", "search S2 4"))
})

test_that("join-only redo reads the hits of its path from the project", {
  con <- redo_db()
  DBI::dbExecute(con, "INSERT INTO assemblies (ID, path, scaffold, blast_accession, blast_pident) VALUES
    ('S', 1, 2, 'B.1', 97.5), ('S', 1, 1, 'A.1', 99), ('S', 1, 3, 'NO HIT', NULL), ('S', 0, 0, 'A.1', NULL),
    ('S', 2, 1, 'C.1', 90), ('T', 1, 1, 'D.1', 80)")
  r <- DBI::dbGetQuery(con, nf_sql("scaffold_join_workflow.nf", "sqlReadRedoHits"), params = list("S", 1L))
  expect_equal(r[[1]], 1:3)
  expect_equal(r[[2]], c("A.1", "B.1", "NO HIT"))
  expect_equal(r[[3]], c(99, 97.5, NA))
})

test_that("pipeline text: redo branch wiring, fresh search folder, and stamps", {
  nfdir <- app_sys("nextflow")
  wf <- paste(readLines(file.path(nfdir, "modules", br), warn = FALSE), collapse = "\n")
  expect_false(grepl(".sqlInsert(", wf, fixed = TRUE))
  expect_match(nf_block(file.path(nfdir, "modules", br), "^process redo_db \\{"), "\n\\s*cache false\\s*\n")
  bg <- paste(readLines(file.path(nfdir, "modules", "blast_genbank_workflow.nf"), warn = FALSE), collapse = "\n")
  expect_match(bg, "redo_${params.ts}", fixed = TRUE)
  main <- paste(sub("//.*$", "", readLines(file.path(nfdir, "main.nf"), warn = FALSE)), collapse = "\n")
  wf1 <- regmatches(main, regexpr("workflow WF1 \\{[\\s\\S]*?\n\\}", main, perl = TRUE))
  expect_match(wf1, "BLAST_REDO()", fixed = TRUE)
  expect_match(wf1, "BLAST_GENBANK\\([^\n]*\\.mix\\(BLAST_REDO\\.out\\.blast_in\\)")
  expect_match(wf1, "ASSEMBLE.out.join_eligible.mix(BLAST_REDO.out.join_eligible)", fixed = TRUE)
  expect_match(wf1, "COVERAGE.out.cov_files.mix(BLAST_REDO.out.cov_files)", fixed = TRUE)
  expect_equal(lengths(regmatches(wf1, gregexpr("ASSEMBLE.out.join_expected.mix(BLAST_REDO.out.join_expected)",
                                                wf1, fixed = TRUE))), 1L)
  expect_match(wf1, "ASSEMBLE.out.join_flag.mix(BLAST_REDO.out.join_flag), BLAST_GENBANK.out.hit_saved)", fixed = TRUE)
  expect_false(grepl("ASSEMBLE.out.join_expected)", wf1, fixed = TRUE))
  ua <- regmatches(main, regexpr("workflow WF1_userAsmb \\{[\\s\\S]*?\n\\}", main, perl = TRUE))
  expect_match(ua, "BLAST_REDO()", fixed = TRUE)
  expect_match(ua, "BLAST_GENBANK(cov.blast_in.map { id, a, o -> tuple(id, a, o, false) }.mix(BLAST_REDO.out.blast_in),",
               fixed = TRUE)
  expect_match(ua, "cov.join_eligible.mix(BLAST_REDO.out.join_eligible)", fixed = TRUE)
  expect_match(ua, "cov.cov_files.mix(BLAST_REDO.out.cov_files)", fixed = TRUE)
  expect_equal(lengths(regmatches(ua, gregexpr("cov.join_expected.mix(BLAST_REDO.out.join_expected)",
                                               ua, fixed = TRUE))), 1L)
  expect_match(ua, "cov.join_flag.mix(BLAST_REDO.out.join_flag),", fixed = TRUE)
  expect_false(grepl("cov.join_expected)", ua, fixed = TRUE))
  done <- regmatches(main, regexpr("workflow\\.onComplete \\{[\\s\\S]*?\n\\}", main, perl = TRUE))
  expect_match(done, "blastRedoFinish(", fixed = TRUE)
  sj <- paste(sub("//.*$", "", readLines(file.path(nfdir, "modules", "scaffold_join_workflow.nf"), warn = FALSE)),
              collapse = "\n")
  expect_match(sj, "redo_db\\(\\s*redo\\s*\\.map \\{[^}]*'stamp'")
  expect_match(sj, "RedoInputs.files(", fixed = TRUE)
  expect_match(sj, "RedoInputs.hits(", fixed = TRUE)
  expect_false(grepl("covs, ref_fa, '', missing", sj, fixed = TRUE))
})

test_that("download caching: keyed on the stored top hit, never failing the run", {
  f <- app_sys("nextflow", "modules", "blast_ref_fetch.nf")
  fetch <- nf_block(f, "^process blast_ref_fetch \\{")
  expect_false(grepl("\n\\s*cache\\b", fetch))
  expect_match(fetch, "tuple val(id), val(opts_id), val(accessions), val(key)", fixed = TRUE)
  expect_false(grepl("\n\\s*exit [0-9]", fetch))
  expect_false(grepl("path(stored", fetch, fixed = TRUE))
  brf <- paste(sub("//.*$", "", readLines(app_sys("nextflow", "modules", "blast_ref_fetch_workflow.nf"),
                                          warn = FALSE)), collapse = "\n")
  expect_match(brf, "fresh ?: BlastRefs.key(db, top, stored_base, params.ts.toString())", fixed = TRUE)
  expect_match(brf, "blast_ref_fetch(fetch_batches)", fixed = TRUE)
  expect_match(brf, ".join(fetched_dirs, remainder: true)", fixed = TRUE)
  expect_match(brf, "BlastRefs.fill(", fixed = TRUE)
  expect_match(brf, "[accession, seq, seq.length() as Long, gc, lineage, topology, params.ts as Long]", fixed = TRUE)
  bg <- paste(sub("//.*$", "", readLines(app_sys("nextflow", "modules", "blast_genbank_workflow.nf"),
                                         warn = FALSE)), collapse = "\n")
  expect_match(bg, "tuple(id, opts_id, accs, ranked ? ranked[0][1] : '', fresh ? params.ts : '')", fixed = TRUE)
})

test_that("a stored reference keeps the time it was first stored", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "CREATE TABLE blast_ref_sequences (accession TEXT NOT NULL, sequence TEXT NOT NULL,
    ref_length INTEGER, genetic_code INTEGER, lineage TEXT, topology TEXT, time_stamp INTEGER, PRIMARY KEY (accession))")
  sql <- nf_sql("blast_ref_fetch_workflow.nf", "sqlWriteRefSeq")
  DBI::dbExecute(con, sql, params = list("A.1", "ACGT", 4L, 2L, NA, "linear", 100L))
  DBI::dbExecute(con, sql, params = list("A.1", "ACGTT", 5L, 5L, "L", "circular", 200L))
  r <- DBI::dbGetQuery(con, "SELECT * FROM blast_ref_sequences")
  expect_equal(nrow(r), 1L)
  expect_equal(r$sequence, "ACGTT")
  expect_equal(r$genetic_code, 5L)
  expect_equal(r$lineage, "L")
  expect_equal(r$topology, "circular")
  expect_equal(r$time_stamp, 100L)
})

test_that("downloads: a missed top hit keeps the run going and is tried again; a good one is cached (Nextflow)", {
  skip_on_cran()
  skip_on_ci()
  skip_on_os("windows")
  skip_if(Sys.which("nextflow") == "", "nextflow not installed")
  d <- withr::local_tempdir()
  m <- file.path(d, "mapping.csv")
  utils::write.csv(data.frame(ID = paste0("S", 1:4), Taxon = "Danio rerio", R1 = "a", R2 = "b"),
                   m, row.names = FALSE)
  suppressWarnings(new_db(db_path = file.path(d, ".sqlite"), mapping_fn = m))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 4")
  DBI::dbExecute(con, "INSERT INTO blast_ref_sequences VALUES ('D.1', 'ACGTACGTAA', 10, 2, 'Old', 'linear', 7)")
  DBI::dbExecute(con, "INSERT INTO blast_ref_annotations VALUES ('D.1', 'COX1', 'PCG', 1, 6, '+', 10, 0, 0, 7)")
  DBI::dbGetQuery(con, "PRAGMA journal_mode = WAL")
  DBI::dbDisconnect(con)
  # stand-in Rscript: downloads only the accessions listed in ok.txt, logs each download task
  dir.create(file.path(d, "bin"))
  calls <- file.path(d, "calls.txt")
  ok <- file.path(d, "ok.txt")
  writeLines(c("#!/bin/bash",
               "case \"$2\" in *fetch_blast_refs*) ;; *) exit 0 ;; esac",
               paste0("echo \"$2\" | grep -o \"'[^']*'\" | head -1 >> ", calls),
               paste0("for a in $(cat ", ok, "); do"),
               "  case \"$2\" in *\"'\"*$a*) ;; *) continue ;; esac",
               "  mkdir -p ref_$a",
               "  printf 'gene,type,pos1,pos2,direction,ref_length,partial_start,partial_stop\\nCOX1,PCG,1,6,+,10,0,0\\n' > ref_$a/blast_ref_annotations.csv",
               "  echo ACGTACGTAA > ref_$a/blast_ref_sequence.txt",
               "  echo 2 > ref_$a/blast_ref_genetic_code.txt",
               "  echo '{\"lineage\": \"L\"}' > ref_$a/remote_blast_ref.json",
               "done"), file.path(d, "bin", "Rscript"))
  Sys.chmod(file.path(d, "bin", "Rscript"), "755")
  writeLines(c("plugins {\n id 'nf-sqldb@0.5.0'\n}",
               "sql { db { sqlite { url = 'jdbc:sqlite:.sqlite?journal_mode=WAL&busy_timeout=5000' } } }",
               "workflow.failOnIgnore = true",
               "params.blast_gb = [executor: 'local', container: null, maxForks: 2, memory: null]",
               "params.scaffold_join = [executor: 'local', container: null, cpus: 1, memory: null]",
               "params.ncbi_api_key = ''", "params.publishDir = 'out'", "params.fresh = ''"),
             file.path(d, "nextflow.config"))
  file.copy(app_sys("nextflow", "lib"), d, recursive = TRUE)
  writeLines(c(
    "include { fromQuery; sqlInsert } from 'plugin/nf-sqldb'",
    "params.ts = workflow.start.toInstant().getEpochSecond().toString()",
    paste0("include { BLAST_REF_FETCH } from '", app_sys("nextflow", "modules", "blast_ref_fetch_workflow.nf"), "'"),
    "workflow {",
    "  BLAST_REF_FETCH(",
    "    channel.of(tuple('S1', 'A.1', 'sp', 0.0, 'o', true), tuple('S2', 'C.1', 'sp', 0.0, 'o', true),",
    "               tuple('S2', 'B.1', 'sp', 0.0, 'o', false), tuple('S2', 'D.1', 'sp', 0.0, 'o', false),",
    "               tuple('S3', 'D.1', 'sp', 0.0, 'o', true), tuple('S4', 'E.1', 'sp', 0.0, 'o', true)),",
    "    channel.of(tuple('S1', []), tuple('S2', []), tuple('S3', []), tuple('S4', [])),",
    "    channel.of(tuple('S1', 'o', ['A.1'], 'A.1', params.fresh), tuple('S2', 'o', ['C.1', 'B.1', 'D.1'], 'C.1', ''),",
    "               tuple('S3', 'o', ['D.1'], 'D.1', ''), tuple('S4', 'o', ['E.1'], 'E.1', '')),",
    "    channel.empty(), channel.of('S1', 'S2', 'S3', 'S4'))",
    "}"
  ), file.path(d, "main.nf"))
  # the stand-in must come before the real Rscript; Nextflow only appends bin/
  run <- function(...) {
    Sys.sleep(1.1)
    withr::with_dir(d, withr::with_path(file.path(d, "bin"), withr::with_envvar(
      c(NXF_SYNTAX_PARSER = "v1"), suppressWarnings(
        system2("nextflow", c("run", "main.nf", "-resume", ...), stdout = FALSE, stderr = FALSE)))))
  }
  db <- function(sql) {
    con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
    on.exit(DBI::dbDisconnect(con))
    DBI::dbGetQuery(con, sql)
  }
  writeLines(c("A.1", "B.1"), ok)
  st <- run()
  skip_if(!file.exists(calls) && !nzchar(Sys.getenv("MITOPILOT_NF_TESTS")), "nextflow could not run here")
  # the top hit C.1, and everything of S3 and S4, was not downloaded: the run
  # still ends cleanly, and nothing is tried twice
  expect_equal(st, 0L)
  expect_equal(sort(readLines(calls)), sort(c("'A.1'", "'C.1,B.1,D.1'", "'D.1'", "'E.1'")))
  refs <- db("SELECT accession, time_stamp FROM blast_ref_sequences ORDER BY accession")
  # B.1 downloaded with it is kept; D.1 came from the stored copy and keeps its time
  expect_equal(refs$accession, c("A.1", "B.1", "D.1"))
  expect_equal(refs$time_stamp[3], 7L)
  a <- db("SELECT ID, assemble_switch, poor_blast_ref, assemble_notes FROM assemble ORDER BY ID")
  expect_equal(a$assemble_switch, rep(2L, 4))
  # the stored copy stands in for S3's reference; S4 has none
  expect_equal(a$poor_blast_ref, c("good", "failed", "good", "failed"))
  expect_match(a$assemble_notes[2], "[ref] No GenBank reference: BLAST matched C.1", fixed = TRUE)
  expect_match(a$assemble_notes[4], "[ref] No GenBank reference: BLAST matched E.1", fixed = TRUE)
  log <- readLines(file.path(d, ".nextflow.log"), warn = FALSE)
  expect_true(any(grepl("S2: download failed for D.1, using the copy stored in the project", log, fixed = TRUE)))
  expect_false(any(grepl("Error is ignored|Execution is retried", log)))
  # they can be downloaded now: all but S1 run again
  writeLines(c("A.1", "B.1", "C.1", "D.1", "E.1"), ok)
  expect_equal(run(), 0L)
  expect_equal(sort(readLines(calls)[-(1:4)]), sort(c("'C.1,B.1,D.1'", "'D.1'", "'E.1'")))
  # nothing changed: all cached
  expect_equal(run(), 0L)
  expect_length(readLines(calls), 7L)
  # Search GenBank again: downloads again with the same best match
  expect_equal(run("--fresh", "500"), 0L)
  expect_equal(readLines(calls)[-(1:7)], "'A.1'")
})

test_that("redo inputs come from the published folder: recorded paths only, never a scaffold (Nextflow)", {
  skip_on_cran()
  skip_on_ci()
  skip_if(Sys.which("nextflow") == "", "nextflow not installed")
  d <- withr::local_tempdir()
  a <- file.path(d, "out", "S", "assemble", "set1")
  dir.create(a, recursive = TRUE)
  for (p in c(0, 1, 2)) {
    writeLines(c(paste0(">S.", p, ".1"), "ACGTACGT", paste0(">S.", p, ".2"), "ACG"),
               file.path(a, paste0("S_assembly_", p, ".fasta")))
    writeLines("SeqId", file.path(a, paste0("S_assembly_", p, "_coverageStats.csv")))
  }
  writeLines("x", file.path(a, "T_assembly_1.fasta"))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "CREATE TABLE assemblies (ID TEXT, path INTEGER, scaffold INTEGER, blast_accession TEXT,
    blast_pident REAL)")
  DBI::dbExecute(con, "INSERT INTO assemblies VALUES ('S', 1, 2, 'B.1', NULL), ('S', 1, 1, 'A.1', 99.5),
    ('S', 1, 3, NULL, NULL), ('S', 2, 1, 'C.1', 90)")
  DBI::dbDisconnect(con)
  file.copy(app_sys("nextflow", "lib"), d, recursive = TRUE)
  writeLines("plugins {\n id 'nf-sqldb@0.5.0'\n}", file.path(d, "nextflow.config"))
  sql <- nf_sql("scaffold_join_workflow.nf", "sqlReadRedoHits")
  show <- "{ r -> r.collect { l -> l.collect { it.fileName.toString() }.join(',') }.join('|') }"
  writeLines(c(
    "workflow {",
    paste0("  def show = ", show),
    "  def ld = launchDir.toString()",
    "  def lines = [",
    "    show(RedoInputs.files(ld, 'out', 'S', 'set1', '1,2')),",
    "    show(RedoInputs.files(ld, 'out', 'S', 'set1', '2')),",
    "    show(RedoInputs.files(ld, 'out', 'S', 'set1', null)),",
    "    show(RedoInputs.files(ld, 'out', 'S', 'gone', '1')),",
    "    RedoInputs.lengths(RedoInputs.files(ld, 'out', 'S', 'set1', '1')[0][0]).join(','),",
    paste0("    RedoInputs.hits(\"${ld}/.sqlite\", \"", sql, "\", 'S', 1)"),
    "  ]",
    "  new File(\"${ld}/got.txt\").text = lines.join('\\n') + '\\n'",
    "}"
  ), file.path(d, "main.nf"))
  withr::with_dir(d, withr::with_envvar(c(NXF_SYNTAX_PARSER = "v1"), suppressWarnings(
    system2("nextflow", c("run", "main.nf"), stdout = FALSE, stderr = FALSE)
  )))
  skip_if(!file.exists(file.path(d, "got.txt")) && !nzchar(Sys.getenv("MITOPILOT_NF_TESTS")),
          "nextflow could not run here")
  got <- readLines(file.path(d, "got.txt"), warn = FALSE)
  expect_equal(got[1], paste0("S_assembly_1.fasta,S_assembly_2.fasta|",
                              "S_assembly_1_coverageStats.csv,S_assembly_2_coverageStats.csv"))
  expect_equal(got[2], "S_assembly_2.fasta|S_assembly_2_coverageStats.csv")
  expect_equal(got[3], got[1])
  expect_equal(got[4], "|")
  expect_equal(got[5], "8,3")
  expect_equal(got[6], "1|A.1|99.5;2|B.1|;3||")
})
