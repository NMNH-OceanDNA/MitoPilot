# A sample must never wait for other samples to finish a step. Each test holds
# one sample (a sleep stand-in) and checks the other moves on before it finishes.

nf_skip <- function() {
  skip_on_cran()
  skip_on_ci()
  skip_on_os("windows")
  skip_if(Sys.which("nextflow") == "", "nextflow not installed")
}

# Stand-in tool, put first on PATH so nothing real runs (or reaches NCBI)
stand_in <- function(d, name, lines) {
  dir.create(file.path(d, "bin"), showWarnings = FALSE)
  f <- file.path(d, "bin", name)
  writeLines(c("#!/bin/bash", lines), f)
  Sys.chmod(f, "755")
}

to_wal <- function(db) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  DBI::dbGetQuery(con, "PRAGMA journal_mode = WAL")
  DBI::dbDisconnect(con)
}

# The search modules take the join note from the scaffold join's module
join_config <- "params.scaffold_join = [executor: 'local', container: null, cpus: 1, memory: null, clusterOptions: null, maxRetries: 1]"

nf_go <- function(d, config, main, ts = "500", args = character()) {
  writeLines(c("plugins {\n id 'nf-sqldb@0.5.0'\n}",
               "sql { db { sqlite { url = 'jdbc:sqlite:.sqlite?journal_mode=WAL&busy_timeout=5000' } } }",
               "workflow.failOnIgnore = true", "params.publishDir = 'out'", paste0("params.ts = '", ts, "'"), config),
             file.path(d, "nextflow.config"))
  file.copy(app_sys("nextflow", "lib"), d, recursive = TRUE)
  writeLines(c("include { fromQuery; sqlInsert } from 'plugin/nf-sqldb'", main), file.path(d, "main.nf"))
  if (!dir.exists(file.path(d, "bin"))) dir.create(file.path(d, "bin"))
  withr::with_dir(d, withr::with_path(file.path(d, "bin"), withr::with_envvar(
    c(NXF_SYNTAX_PARSER = "v1"), suppressWarnings(
      system2("nextflow", c("run", "main.nf", args), stdout = FALSE, stderr = FALSE)))))
}

got_order <- function(d) {
  f <- file.path(d, "order.txt")
  skip_if(!file.exists(f) && !nzchar(Sys.getenv("MITOPILOT_NF_TESTS")), "nextflow could not run here")
  readLines(f, warn = FALSE)
}

fasta <- function(f, headers, len = 600) {
  seq <- paste(rep("ACGT", len / 4), collapse = "")
  writeLines(c(rbind(paste0(">", headers), seq)), f)
}

reads_project <- function(d, ids) {
  m <- file.path(d, "mapping.csv")
  utils::write.csv(data.frame(ID = ids, Taxon = "Danio rerio", R1 = "a", R2 = "b"), m, row.names = FALSE)
  suppressWarnings(new_db(db_path = file.path(d, ".sqlite"), mapping_fn = m))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 4")
  DBI::dbDisconnect(con)
  to_wal(file.path(d, ".sqlite"))
}

# Shell loop for a held sample: waits up to 20 s for another sample's state to
# reach 2 in the database, then logs the state it saw
poll_state <- function(d, id, label) {
  c(paste0("for i in $(seq 40); do st=$(sqlite3 ", file.path(d, ".sqlite"),
           " \"SELECT assemble_switch FROM assemble WHERE ID = '", id, "'\")"),
    "  [ \"$st\" = 2 ] && break; sleep 0.5; done",
    paste0("echo \"", id, " $st while ", label, " held\" >> ", file.path(d, "order.txt")))
}

test_that("WF1 coverage: each sample's coverage files go to the join once its own are in (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  a <- file.path(d, "asm")
  dir.create(a)
  for (b in c("S1_assembly_1", "S1_assembly_2", "S2_assembly_1", "F_assembly_1", "F_assembly_2",
              "A_assembly_101", "A_assembly_201")) {
    fasta(file.path(a, paste0(b, ".fasta")), paste0(sub("_assembly_.*", "", b), ".", sub(".*_", "", b), ".1"))
  }
  writeLines("x", file.path(d, "x.txt"))
  withr::with_dir(d, utils::tar("reads.tar.gz", "x.txt", compression = "gzip"))
  for (f in c("r1.fq", "r2.fq")) writeLines("@r\nA\n+\nI", file.path(d, f))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "CREATE TABLE assemblies (ID TEXT, path INTEGER, scaffold INTEGER, depth TEXT, gc TEXT,
    errors TEXT, time_stamp INTEGER)")
  DBI::dbDisconnect(con)
  to_wal(file.path(d, ".sqlite"))
  ord <- file.path(d, "order.txt")
  # S2's coverage is slow; F's second path fails
  stand_in(d, "Rscript", c(
    "q=$(echo \"$2\" | grep -o \"'[^']*'\")",
    "asm=$(echo \"$q\" | head -1 | tr -d \"'\"); out=$(echo \"$q\" | tail -1 | tr -d \"'\")",
    "b=${asm%.fasta}; mkdir -p \"$out\"",
    paste0("case $b in S2_*) sleep 8; echo 'S2 coverage done' >> ", ord, " ;; F_assembly_2) exit 1 ;; esac"),
    "printf 'SeqId,MeanDepth,GC,ErrorRate\\n%s.%s.1,10,0.4,0.01\\n' ${b%%_assembly_*} ${b##*_} > \"$out/${b}_coverageStats.csv\""))
  nf_go(d,
    "params.coverage = [executor: 'local', container: null, cpus: 1, memory: null, clusterOptions: null]",
    c(paste0("include { COVERAGE } from '", app_sys("nextflow", "modules", "coverage_workflow.nf"), "'"),
      "workflow {",
      "  def a = launchDir.resolve('asm')",
      "  def fa = { n -> a.resolve(n + '.fasta') }",
      "  def rd = launchDir.resolve('reads.tar.gz')",
      "  def rr = [launchDir.resolve('r1.fq'), launchDir.resolve('r2.fq')]",
      "  def mk = { id, fl, r, asm -> tuple(id, fl.size() == 1 ? fl[0] : fl, r, null, 'default', null, null, asm) }",
      "  def items = [mk('S1', [fa('S1_assembly_1'), fa('S1_assembly_2')], rd, 'MitoFinder'),",
      "               mk('S2', [fa('S2_assembly_1')], rd, 'MitoFinder'),",
      "               mk('F', [fa('F_assembly_1'), fa('F_assembly_2')], rd, 'MitoFinder'),",
      "               mk('A', [fa('A_assembly_101')], rr, 'AutoFull'), mk('A', [fa('A_assembly_201')], rr, 'AutoFull')]",
      "  COVERAGE(channel.fromList(items))",
      "  def ord = launchDir.resolve('order.txt').toFile()",
      "  COVERAGE.out.cov_files.subscribe { id, csvs -> ord << \"cov ${id} ${csvs.collect { f -> f.name }.sort().join(',')}\\n\" }",
      "}"))
  o <- got_order(d)
  # S1 (two paths, both files) before S2 finished
  expect_equal(o[1], "cov S1 S1_assembly_1_coverageStats.csv,S1_assembly_2_coverageStats.csv")
  expect_equal(o[2], "S2 coverage done")
  # the held sample, a sample with a failed path (as before: what it has, at the
  # end), and a multi-method sample (all its members together, at the end)
  expect_setequal(o[-(1:2)], c("cov S2 S2_assembly_1_coverageStats.csv", "cov F F_assembly_1_coverageStats.csv",
                               "cov A A_assembly_101_coverageStats.csv,A_assembly_201_coverageStats.csv"))
})

test_that("user assemblies: each sample's coverage files go to the join without waiting for other samples (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  m <- file.path(d, "mapping.csv")
  ids <- c("S1", "S2", "S3")
  utils::write.csv(data.frame(ID = ids, Taxon = "Danio rerio", Assembly = paste0(ids, ".fasta"),
                              Topology = "linear"), m, row.names = FALSE)
  suppressWarnings(new_db_userAsmb(db_path = file.path(d, ".sqlite"), mapping_fn = m, no_raw_data = TRUE))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 1")
  DBI::dbDisconnect(con)
  to_wal(file.path(d, ".sqlite"))
  # S3: two contigs, both too short, so it fails and is not joinable
  for (id in ids) {
    o <- file.path(d, "cov", id)
    dir.create(o, recursive = TRUE)
    n <- if (id == "S2") 1 else 2
    fasta(file.path(o, paste0(id, "_assembly_1.fasta")), paste0(id, ".1.", seq_len(n), " linear"),
          len = if (id == "S3") 100 else 600)
    writeLines(c("SeqId,MeanDepth,GC,ErrorRate", paste0(id, ".1.", seq_len(n), ",10,0.4,0.01")),
               file.path(o, paste0(id, "_assembly_1_coverageStats.csv")))
  }
  nf_go(d,
    c("params.coverage = [executor: 'local']", "params.assemble = [executor: 'local']", "params.blast_gb = [:]",
      "params.circularize = [:]", "params.find_mito = [:]"),
    c(paste0("include { COVERAGE_userAsmb_WRITE } from '",
             app_sys("nextflow", "modules", "coverage_userAsmb_workflow.nf"), "'"),
      "workflow {",
      "  def c = launchDir.resolve('cov')",
      "  def ord = launchDir.resolve('order.txt').toFile()",
      "  def item = { id ->",
      "    def csv = c.resolve(id).resolve(id + '_assembly_1_coverageStats.csv')",
      "    def fa = c.resolve(id).resolve(id + '_assembly_1.fasta')",
      "    tuple([csv, fa], c.resolve(id), id, fa, 'default') }",
      "  def cov = channel.of('S1', 'S3')",
      "    .mix(channel.of('S2').map { id -> sleep(6000); ord << 'S2 coverage done\\n'; id })",
      "    .map { id -> item(id) }",
      "  def lk = { v -> channel.fromList(['S1', 'S2', 'S3'].collect { id -> tuple(id, v) }) }",
      "  COVERAGE_userAsmb_WRITE(cov, lk(500), lk(500), lk(0), lk(1))",
      "  COVERAGE_userAsmb_WRITE.out.cov_files.subscribe { id, csvs -> ord << \"cov ${id} ${csvs*.name.join(',')}\\n\" }",
      "  def fl = launchDir.resolve('flags.txt').toFile()",
      "  COVERAGE_userAsmb_WRITE.out.join_flag.subscribe { id, f -> fl << \"flag ${id} ${f}\\n\" }",
      "  COVERAGE_userAsmb_WRITE.out.join_expected.subscribe { id -> fl << \"expected ${id}\\n\" }",
      "  COVERAGE_userAsmb_WRITE.out.join_eligible.subscribe { r -> fl << \"eligible ${r[0]}\\n\" }",
      "}"))
  o <- got_order(d)
  expect_equal(o[3:4], c("S2 coverage done", "cov S2 S2_assembly_1_coverageStats.csv"))
  expect_setequal(o[1:2], c("cov S1 S1_assembly_1_coverageStats.csv", "cov S3 S3_assembly_1_coverageStats.csv"))
  # only the joinable sample is held for the join and sent to it; one join flag per sample
  expect_setequal(readLines(file.path(d, "flags.txt")),
                  c("flag S1 true", "flag S2 false", "flag S3 false", "expected S1", "eligible S1"))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con))
  expect_equal(DBI::dbGetQuery(con, "SELECT assemble_switch FROM assemble ORDER BY ID")[[1]], c(4L, 4L, 3L))
})

test_that("user assemblies: assembling again resets the annotation of a contig whose sequence changed, and keeps the others (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  m <- file.path(d, "mapping.csv")
  ids <- c("A", "B")
  utils::write.csv(data.frame(ID = ids, Taxon = "Danio rerio", Assembly = paste0(ids, ".fasta"),
                              Topology = "linear"), m, row.names = FALSE)
  suppressWarnings(new_db_userAsmb(db_path = file.path(d, ".sqlite"), mapping_fn = m, no_raw_data = TRUE))
  same <- paste(rep("ACGT", 150), collapse = "")
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 1")
  # both annotated and locked; A's stored sequence was rotated since, B's only changed case
  DBI::dbExecute(con, "DELETE FROM assemblies")
  DBI::dbExecute(con, "INSERT INTO assemblies (ID, path, scaffold, length, topology, time_stamp, sequence, ignore)
                       VALUES (?, 1, 1, 600, 'linear', 1, ?, 0)",
                 params = list(ids, c(paste0(substring(same, 3), "AC"), tolower(same))))
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 2, annotate_lock = 1, reviewed = 'yes',
                       PCGCount = 13, structure = 'x', curate_opts = 'mine'")
  to_wal(file.path(d, ".sqlite"))
  for (id in ids) {
    o <- file.path(d, "cov", id)
    dir.create(o, recursive = TRUE)
    fasta(file.path(o, paste0(id, "_assembly_1.fasta")), paste0(id, ".1.1 linear"))
    writeLines(c("SeqId,MeanDepth,GC,ErrorRate", paste0(id, ".1.1,10,0.4,0.01")),
               file.path(o, paste0(id, "_assembly_1_coverageStats.csv")))
  }
  nf_go(d,
    c("params.coverage = [executor: 'local']", "params.assemble = [executor: 'local']", "params.blast_gb = [:]",
      "params.circularize = [:]", "params.find_mito = [:]"),
    c(paste0("include { COVERAGE_userAsmb_WRITE } from '",
             app_sys("nextflow", "modules", "coverage_userAsmb_workflow.nf"), "'"),
      "workflow {",
      "  def c = launchDir.resolve('cov')",
      "  def cov = channel.of('A', 'B').map { id ->",
      "    def csv = c.resolve(id).resolve(id + '_assembly_1_coverageStats.csv')",
      "    def fa = c.resolve(id).resolve(id + '_assembly_1.fasta')",
      "    tuple([csv, fa], c.resolve(id), id, fa, 'default') }",
      "  def lk = { v -> channel.fromList(['A', 'B'].collect { id -> tuple(id, v) }) }",
      "  COVERAGE_userAsmb_WRITE(cov, lk(500), lk(500), lk(0), lk(1))",
      "  def ord = launchDir.resolve('order.txt').toFile()",
      "  COVERAGE_userAsmb_WRITE.out.blast_in.subscribe { r -> ord << \"saved ${r[0]}\\n\" }",
      "}"))
  expect_setequal(got_order(d), c("saved A", "saved B"))
  n <- DBI::dbGetQuery(con, "SELECT * FROM annotate ORDER BY ID")
  expect_equal(n$annotate_switch, c(1L, 2L))
  expect_equal(n$annotate_lock, c(0L, 1L))
  expect_equal(n$reviewed, c("no", "yes"))
  expect_equal(n$PCGCount, c(NA, 13L))
  expect_equal(n$structure, c(NA, "x"))
  expect_equal(n$curate_opts, c("mine", "mine"))
  a <- DBI::dbGetQuery(con, "SELECT sequence, contig_hash FROM assemblies ORDER BY ID")
  expect_equal(a$sequence, c(same, same))
  expect_equal(a$contig_hash, rep(contig_hashes(same), 2))
})

blast_stand_ins <- function(d, hold) {
  stand_in(d, "blastdbcmd", "exit 0")
  # one hit per contig, named by path and contig; contig 2 of S1 and every
  # contig of N find nothing
  stand_in(d, "blastn", c(
    "while [ $# -gt 0 ]; do [ \"$1\" = -query ] && q=$2; shift; done",
    "grep '^>' \"$q\" | cut -c2- | cut -d' ' -f1 | while read -r h; do",
    "  case $h in S1.1.2|N.*) continue ;; esac",
    "  p=$(echo $h | cut -d. -f2); s=$(echo $h | cut -d. -f3)",
    "  printf '%s\\tP%sS%s.1\\tDanio rerio\\t99.5\\t100\\t0.0\\n' $h $p $s",
    "done",
    "if grep -q '^>S2' \"$q\"; then", hold, "fi"))
}

blast_main <- function(items) {
  c(paste0("include { BLAST_GENBANK } from '", app_sys("nextflow", "modules", "blast_genbank_workflow.nf"), "'"),
    "workflow {",
    "  def a = launchDir.resolve('asm')",
    "  def fa = { n -> a.resolve(n + '.fasta') }",
    paste0("  def items = channel.of(", items, ")"),
    "  BLAST_GENBANK(items, items.map { it -> tuple(it[0], false) })",
    "  def ord = launchDir.resolve('order.txt').toFile()",
    "  BLAST_GENBANK.out.scaffold_hits.subscribe { id, h -> ord << \"hits ${id} ${h}\\n\" }",
    "}")
}

blast_config <- function(d) {
  c(paste0("params.blast_gb = [executor: 'local', container: null, maxForks: 4, memory: null, cpus: 1, ",
           "db_dir: '", d, "', db_name: 'x']"), "params.ncbi_api_key = ''", join_config)
}

test_that("GenBank search: each sample's contig hits go to the join once its own search is done (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  reads_project(d, c("S1", "S2", "S3"))
  a <- file.path(d, "asm")
  dir.create(a)
  fasta(file.path(a, "S1_assembly_1.fasta"), paste0("S1.1.", 1:3, " linear"))
  fasta(file.path(a, "S2_assembly_1.fasta"), paste0("S2.1.", 1:2, " linear"))
  fasta(file.path(a, "S3_assembly_1.fasta"), paste0("S3.1.", 1:2, " linear"))
  fasta(file.path(a, "S3_assembly_2.fasta"), paste0("S3.2.", 1:2, " linear"))
  blast_stand_ins(d, c("  sleep 8", paste0("  echo 'S2 search done' >> ", file.path(d, "order.txt"))))
  # S1 comes from Search GenBank again (fresh); S2's search is slow; S3 has two paths
  nf_go(d, blast_config(d), blast_main(paste(
    "tuple('S1', [fa('S1_assembly_1')], 'default', true), tuple('S2', [fa('S2_assembly_1')], 'default', false),",
    "tuple('S3', [fa('S3_assembly_1'), fa('S3_assembly_2')], 'default', false)")))
  o <- got_order(d)
  done <- which(o == "S2 search done")
  expect_length(done, 1)
  s1 <- which(o == "hits S1 1|P1S1.1|99.5;2|NO HIT|;3|P1S3.1|99.5")
  expect_length(s1, 1)
  expect_lt(s1, done)
  # both paths of S3, each path's contigs together and in order
  s3 <- grep("^hits S3 ", o)
  expect_lt(s3, done)
  h3 <- strsplit(sub("^hits S3 ", "", o[s3]), ";")[[1]]
  expect_true(identical(h3, c("1|P1S1.1|99.5", "2|P1S2.1|99.5", "1|P2S1.1|99.5", "2|P2S2.1|99.5")) ||
                identical(h3, c("1|P2S1.1|99.5", "2|P2S2.1|99.5", "1|P1S1.1|99.5", "2|P1S2.1|99.5")))
  expect_equal(o[length(o)], "hits S2 1|P1S1.1|99.5;2|P1S2.1|99.5")
})

test_that("GenBank search: a sample's state is saved as soon as it is written, not in tens (Nextflow)", {
  nf_skip()
  skip_if(Sys.which("sqlite3") == "", "sqlite3 not installed")
  d <- withr::local_tempdir()
  reads_project(d, c("N", "S2"))
  a <- file.path(d, "asm")
  dir.create(a)
  fasta(file.path(a, "N_assembly_1.fasta"), "N.1.1 linear")
  fasta(file.path(a, "S2_assembly_1.fasta"), "S2.1.1 linear")
  # N finds nothing (Success with the no-hit note) while S2's search is held
  blast_stand_ins(d, poll_state(d, "N", "S2"))
  nf_go(d, blast_config(d), blast_main(
    "tuple('N', [fa('N_assembly_1')], 'default', false), tuple('S2', [fa('S2_assembly_1')], 'default', false)"))
  o <- got_order(d)
  expect_true("N 2 while S2 held" %in% o)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con))
  expect_equal(DBI::dbGetQuery(con, "SELECT assemble_switch FROM assemble WHERE ID = 'N'")[[1]], 2L)
})

test_that("downloads: a finished sample is Success without waiting for other downloads; a join sample still waits (Nextflow)", {
  nf_skip()
  skip_if(Sys.which("sqlite3") == "", "sqlite3 not installed")
  d <- withr::local_tempdir()
  reads_project(d, c("S1", "S2", "J", "K"))
  # downloads every accession; S2's download is held
  stand_in(d, "Rscript", c(
    "case \"$2\" in *fetch_blast_refs*) ;; *) exit 0 ;; esac",
    "case \"$2\" in *B.1*)", poll_state(d, "S1", "S2"), ";; esac",
    "for a in A.1 B.1 C.1 D.1; do",
    "  case \"$2\" in *\"'\"*$a*) ;; *) continue ;; esac",
    "  mkdir -p ref_$a",
    "  printf 'gene,type,pos1,pos2,direction,ref_length,partial_start,partial_stop\\nCOX1,PCG,1,6,+,10,0,0\\n' > ref_$a/blast_ref_annotations.csv",
    "  echo ACGTACGTAA > ref_$a/blast_ref_sequence.txt",
    "  echo 2 > ref_$a/blast_ref_genetic_code.txt",
    "  echo '{\"lineage\": \"L\"}' > ref_$a/remote_blast_ref.json",
    "done"))
  nf_go(d,
    c("params.blast_gb = [executor: 'local', container: null, maxForks: 3, memory: null]",
      "params.ncbi_api_key = ''", join_config),
    c(paste0("include { BLAST_REF_FETCH } from '", app_sys("nextflow", "modules", "blast_ref_fetch_workflow.nf"), "'"),
      "workflow {",
      "  BLAST_REF_FETCH(",
      "    channel.of(tuple('S1', 'A.1', 'sp', 0.0, 'o', true), tuple('S2', 'B.1', 'sp', 0.0, 'o', true),",
      "               tuple('J', 'C.1', 'sp', 0.0, 'o', true), tuple('K', 'D.1', 'sp', 0.0, 'o', true)),",
      "    channel.of(tuple('S1', []), tuple('S2', []), tuple('J', []), tuple('K', [])),",
      "    channel.of(tuple('S1', 'o', ['A.1'], 'A.1', ''), tuple('S2', 'o', ['B.1'], 'B.1', ''),",
      "               tuple('J', 'o', ['C.1'], 'C.1', ''), tuple('K', 'o', ['D.1'], 'D.1', '')),",
      # J is waiting for its contigs to be joined; K has no flag
      "    channel.of(tuple('S1', false), tuple('S2', false), tuple('J', true)), channel.of('S1', 'S2', 'J', 'K'))",
      "}"))
  o <- got_order(d)
  expect_equal(o, "S1 2 while S2 held")
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con))
  r <- DBI::dbGetQuery(con, "SELECT ID, assemble_switch, poor_blast_ref FROM assemble ORDER BY ID")
  expect_equal(r$ID, c("J", "K", "S1", "S2"))
  # the join owns J's final state, its reference still marked good; K, with no
  # flag, is not dropped: it is promoted at the end of the stage, as before
  expect_equal(r$assemble_switch, c(4L, 2L, 2L, 2L))
  expect_equal(r$poor_blast_ref, rep("good", 4))
})

test_that("mitogenome search: each sample is picked once its own screen is done (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  m <- file.path(d, "mapping.csv")
  ids <- c("S1", "S2", "S3")
  utils::write.csv(data.frame(ID = ids, Taxon = "Danio rerio", Assembly = paste0(ids, ".fasta"),
                              Topology = "linear"), m, row.names = FALSE)
  suppressWarnings(new_db_userAsmb(db_path = file.path(d, ".sqlite"), mapping_fn = m, no_raw_data = TRUE))
  to_wal(file.path(d, ".sqlite"))
  fasta(file.path(d, "S1.fasta"), paste0("S1c", 1:2))
  fasta(file.path(d, "S2.fasta"), "S2c1")
  fasta(file.path(d, "S3.fasta"), paste0("S3c", 1:3))
  dir.create(file.path(d, "mfdb"))
  writeLines("x", file.path(d, "mfdb", "x"))
  ord <- file.path(d, "order.txt")
  # S2's screen is slow; one of S3's three chunks fails
  stand_in(d, "blastn", c(
    "while [ $# -gt 0 ]; do [ \"$1\" = -query ] && q=$2; shift; done",
    paste0("grep -q '^>S2' \"$q\" && { sleep 8; echo 'S2 screen done' >> ", ord, "; }"),
    "grep -q '^>S3c3' \"$q\" && exit 1", "exit 0"))
  stand_in(d, "Rscript", c(
    "id=$(echo \"$2\" | grep -o 'id = \"[^\"]*\"' | cut -d'\"' -f2)",
    "out=$(echo \"$2\" | grep -o 'out_dir = \"[^\"]*\"' | cut -d'\"' -f2)",
    paste0("echo \"pick $id $(ls hits_*.txt | wc -l)\" >> ", ord),
    "mkdir -p $out; echo '>c' > $out/${id}_mito_contigs.fasta; echo ok > $out/status.txt",
    "echo found > $out/note.txt; touch $out/find_mito.log",
    "echo 'contig,length,accession,pident,aligned_length,aligned_fraction,genes,rank,selected,reason' > $out/find_mito_candidates.csv"))
  nf_go(d,
    c("params.find_mito = [chunk_size: 1, executor: 'local', container: null]",
      "params.assemble = [executor: 'local', container: null]",
      paste0("params.blast_gb = [db_dir: '", d, "', db_name: 'x']")),
    c(paste0("include { FIND_MITO_userAsmb } from '", app_sys("nextflow", "modules", "find_mito_workflow.nf"), "'"),
      "workflow {",
      paste0("  def fo = [attempt: '1', mitofinder_db: '", file.path(d, "mfdb"), "', min_contig_length: 1, ",
             "min_identity: 90, min_aligned_length: 100, min_aligned_fraction: 0.5, max_candidates: 5, ",
             "min_genes: 1, cpus: 1, memory: 1]"),
      "  def mk = { id -> tuple(id, launchDir.resolve(id + '.fasta'), 'linear', 'default', [:], 2, fo) }",
      "  FIND_MITO_userAsmb(channel.of(mk('S1'), mk('S2'), mk('S3')))",
      "}"))
  o <- got_order(d)
  # S1 with both its chunks, before S2's screen finished
  expect_equal(o[1:2], c("pick S1 2", "S2 screen done"))
  # S3 with its two good chunks, as before: at the end of the screens
  expect_setequal(o[3:4], c("pick S2 1", "pick S3 2"))
})

test_that("pipeline text: per-sample state writes commit one row at a time, bulk writes keep their batches", {
  nf <- function(f) paste(readLines(app_sys("nextflow", "modules", f), warn = FALSE), collapse = "\n")
  one <- function(f, stmt) {
    m <- gregexpr(paste0("sqlInsert\\(\\s*statement: params\\.", stmt, "\\b[^)]*\\)"), nf(f))
    regmatches(nf(f), m)[[1]]
  }
  state <- list(
    "assemble_workflow.nf" = "sqlWriteAssemble",
    "find_mito_workflow.nf" = c("sqlFailFindMito", "sqlFailFindMitoUnits"),
    "blast_genbank_workflow.nf" = c("sqlWriteAssembleSwitch", "sqlWriteBlastNoOutput", "sqlWriteBlastNoHit",
                                    "sqlWriteBlastHit"),
    "blast_ref_fetch_workflow.nf" = c("sqlWriteBlastRefGood", "sqlWriteBlastRefFetchFailed",
                                      "sqlWriteBlastRefGoodHeld"),
    "scaffold_join_workflow.nf" = c("sqlWriteJoinDone", "sqlWriteJoinSkipped", "sqlWriteJoinFailed",
                                    "sqlSyncAnnotateJoin", "sqlUpsertJoined", "sqlIgnoreOriginals",
                                    "sqlWriteJoinedSummary"))
  for (f in names(state)) for (s in state[[f]]) {
    w <- one(f, s)
    expect_gt(length(w), 0)
    expect_true(all(grepl("batchSize: 1)", w, fixed = TRUE)), label = paste(f, s))
  }
  expect_match(one("blast_ref_fetch_workflow.nf", "sqlWriteBlastRef"), "batchSize: 1000", fixed = TRUE)
  expect_false(grepl("batchSize", one("orf_workflow.nf", "sqlWriteAnnotations")))
  # a sample's assembly and search rows are each written in one transaction, not by sqlInsert
  for (s in c("sqlDeleteAssemblies", "sqlWriteAssemblies", "sqlSeedAnnotate")) {
    expect_length(one("assemble_workflow.nf", s), 0)
    expect_length(one("coverage_userAsmb_workflow.nf", s), 0)
  }
  for (s in c("sqlWriteCandidate", "sqlDeleteCandidates", "sqlWriteBlastHitScaffold", "sqlWriteAssemblyBlast",
              "sqlDeleteAssemblyBlast")) {
    expect_length(one("blast_genbank_workflow.nf", s), 0)
  }
  for (s in c("sqlWriteRefSeq", "sqlWriteBlastLineage", "sqlWriteBlastLineageScaffold")) {
    expect_length(one("blast_ref_fetch_workflow.nf", s), 0)
  }
})

test_that("WF1: the one join test holds back only samples in one path of several contigs (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  nf_go(d, c("params.assemble = [executor: 'local']", "params.blast_ref_align = [executor: 'local']", "params.blast_gb = [:]"),
    c(paste0("include { joinable } from '", app_sys("nextflow", "modules", "assemble_workflow.nf"), "'"),
      "workflow {",
      "  def ord = launchDir.resolve('order.txt').toFile()",
      "  [[1, 2, 'GetOrganelle'], [1, 1, 'GetOrganelle'], [2, 3, 'MitoFinder'], [1, 3, 'Auto']].each { c ->",
      "    ord << \"${c.join(' ')} ${joinable(c[0], c[1], c[2])}\\n\" }",
      "}"))
  expect_equal(got_order(d), c("1 2 GetOrganelle true", "1 1 GetOrganelle false", "2 3 MitoFinder false",
                               "1 3 Auto false"))
})

# Search stand-ins for the gate tests: contig 1 of each sample hits <ID>X1.1
# (the top hit), contig 2 a weaker <ID>X2.1
gate_stand_ins <- function(d, fetch_extra = character(), stamp = "exit 0", skip = "NONE") {
  stand_in(d, "blastdbcmd", "exit 0")
  stand_in(d, "blastn", c(
    "while [ $# -gt 0 ]; do [ \"$1\" = -query ] && q=$2; shift; done",
    "grep '^>' \"$q\" | cut -c2- | cut -d' ' -f1 | while read -r h; do",
    "  case $h in N.*) continue ;; esac",
    "  s=${h##*.}; [ $s = 1 ] && e=0.0 || e=1e-50",
    "  printf '%s\\t%sX%s.1\\tDanio rerio\\t99.5\\t100\\t%s\\n' $h ${h%%.*} $s $e",
    "done"))
  stand_in(d, "Rscript", c(
    "case \"$2\" in *patch_blast_ref_meta*) ;; *fetch_blast_refs*) ;; *) exit 0 ;; esac",
    "case \"$2\" in *patch_blast_ref_meta*)", stamp, ";; esac",
    "for a in $(echo \"$2\" | grep -o \"'[^']*'\" | head -1 | tr -d \"'\" | tr ',' ' '); do",
    paste0("  case $a in ", skip, ") continue ;; esac"),
    "  mkdir -p ref_$a",
    "  printf 'gene,type,pos1,pos2,direction,ref_length,partial_start,partial_stop\\nCOX1,PCG,1,6,+,10,0,0\\n' > ref_$a/blast_ref_annotations.csv",
    "  echo ACGTACGTAA > ref_$a/blast_ref_sequence.txt",
    fetch_extra,
    "  echo 2 > ref_$a/blast_ref_genetic_code.txt",
    "  echo '{\"lineage\": \"L\"}' > ref_$a/remote_blast_ref.json",
    "done"))
}

gate_project <- function(d, ids) {
  reads_project(d, ids)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  for (id in ids) DBI::dbExecute(con, paste0("INSERT OR IGNORE INTO assemblies (ID, path, scaffold) VALUES ('",
                                             id, "', 1, 1), ('", id, "', 1, 2)"))
  DBI::dbDisconnect(con)
  dir.create(file.path(d, "asm"))
  for (id in ids) fasta(file.path(d, "asm", paste0(id, "_assembly_1.fasta")), paste0(id, ".1.", 1:2, " linear"))
}

gate_main <- function(ids, held = character()) {
  c(paste0("include { BLAST_GENBANK } from '", app_sys("nextflow", "modules", "blast_genbank_workflow.nf"), "'"),
    paste0("include { BLAST_REF_FETCH } from '", app_sys("nextflow", "modules", "blast_ref_fetch_workflow.nf"), "'"),
    "workflow {",
    "  def a = launchDir.resolve('asm')",
    "  def mk = { id -> tuple(id, [a.resolve(id + '_assembly_1.fasta')], 'default', false) }",
    paste0("  def flags = channel.of(", paste0("tuple('", ids, "', ", tolower(ids %in% held), ")", collapse = ", "), ")"),
    paste0("  BLAST_GENBANK(channel.of(", paste0("mk('", ids, "')", collapse = ", "), "), flags)"),
    "  BLAST_REF_FETCH(BLAST_GENBANK.out.ref_input, BLAST_GENBANK.out.sample_scaffolds, BLAST_GENBANK.out.ref_batches,",
    "    flags, BLAST_GENBANK.out.hit_saved)",
    "}")
}

test_that("search: Success waits for a slow second reference; a sample with no reference sequence is not held (Nextflow)", {
  nf_skip()
  skip_if(Sys.which("sqlite3") == "", "sqlite3 not installed")
  d <- withr::local_tempdir()
  gate_project(d, c("S1", "E"))
  db <- file.path(d, ".sqlite")
  q <- function(sql) paste0("$(sqlite3 ", db, " \"", sql, "\")")
  # S1's second reference is slow to finish; while it is, log S1's and E's state
  gate_stand_ins(d,
    fetch_extra = "  case $a in E*) : > ref_$a/blast_ref_sequence.txt ;; esac",
    stamp = c("case \"$2\" in *blast_ref_S1X2.1/*)",
              "  for i in $(seq 16); do",
              paste0("    s=", q("SELECT assemble_switch FROM assemble WHERE ID = 'S1'"),
                     "; e=", q("SELECT assemble_switch FROM assemble WHERE ID = 'E'")),
              "    [ \"$s\" = 2 ] && break; [ \"$e\" = 2 ] && [ $i -gt 8 ] && break; sleep 0.5",
              "  done",
              paste0("  echo \"S1 $s E $e ", q("SELECT count(*) FROM blast_ref_sequences WHERE accession = 'S1X2.1'"),
                     " while S1X2.1 slow\" >> ", file.path(d, "order.txt")),
              ";; esac", "exit 0"))
  nf_go(d, blast_config(d), gate_main(c("S1", "E")))
  expect_equal(got_order(d), "S1 4 E 2 0 while S1X2.1 slow")
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  withr::defer(DBI::dbDisconnect(con))
  expect_equal(DBI::dbGetQuery(con, "SELECT assemble_switch FROM assemble ORDER BY ID")[[1]], c(2L, 2L))
  expect_equal(DBI::dbGetQuery(con, "SELECT count(*) FROM blast_ref_sequences WHERE accession = 'S1X2.1'")[[1]], 1L)
})

test_that("search: when a sample is Success its top hit, lineages and reference sequences are saved (Nextflow)", {
  nf_skip()
  skip_if(Sys.which("sqlite3") == "", "sqlite3 not installed")
  d <- withr::local_tempdir()
  reads_project(d, c("S1", "S2", "S3", "J"))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "INSERT OR IGNORE INTO assemblies (ID, path, scaffold) VALUES
    ('S1', 1, 1), ('S1', 1, 2), ('S2', 1, 1), ('S3', 1, 1), ('J', 1, 1), ('J', 1, 2)")
  DBI::dbDisconnect(con)
  a <- file.path(d, "asm")
  dir.create(a)
  for (id in c("S1", "S2", "S3", "J")) {
    fasta(file.path(a, paste0(id, "_assembly_1.fasta")),
          paste0(id, ".1.", seq_len(if (id %in% c("S1", "J")) 2 else 1), " linear"))
  }
  db <- file.path(d, ".sqlite")
  q <- function(sql) paste0("$(sqlite3 ", db, " \"", sql, "\")")
  stand_in(d, "blastdbcmd", "exit 0")
  # each contig hits its own accession; S2's search is held until S1, S3 and J
  # are done, then what is saved for them is logged
  stand_in(d, "blastn", c(
    "while [ $# -gt 0 ]; do [ \"$1\" = -query ] && q=$2; shift; done",
    "if grep -q '^>S2' \"$q\"; then",
    "  for i in $(seq 40); do",
    paste0("    a=", q("SELECT assemble_switch FROM assemble WHERE ID = 'S1'"),
           "; b=", q("SELECT assemble_switch FROM assemble WHERE ID = 'S3'"),
           "; c=", q("SELECT poor_blast_ref FROM assemble WHERE ID = 'J'")),
    "    [ \"$a\" = 2 ] && [ \"$b\" = 2 ] && [ \"$c\" = good ] && break; sleep 0.5",
    "  done",
    paste0("  echo \"S1 $a S3 $b J $c while S2 held\" >> ", file.path(d, "order.txt")),
    "  for s in S1 S3 J; do",
    paste0("    echo \"$s ", q("SELECT COALESCE(blast_accession, '-') || ' ' || COALESCE(blast_lineage, '-') FROM assemble WHERE ID = '$s'"),
           " ", q("SELECT group_concat(COALESCE(blast_lineage, '-'), ',') FROM (SELECT blast_lineage FROM assemblies WHERE ID = '$s' ORDER BY scaffold)"),
           " ", q("SELECT count(*) FROM blast_ref_sequences WHERE accession LIKE '$s%'"),
           "\" >> ", file.path(d, "order.txt")),
    "  done",
    "fi",
    "grep '^>' \"$q\" | cut -c2- | cut -d' ' -f1 | while read -r h; do",
    "  printf '%s\\t%sX%s.1\\tDanio rerio\\t99.5\\t100\\t0.0\\n' $h ${h%%.*} ${h##*.}",
    "done"))
  # downloads every accession asked for; S3's references carry no lineage
  stand_in(d, "Rscript", c(
    "case \"$2\" in *fetch_blast_refs*) ;; *) exit 0 ;; esac",
    "for a in $(echo \"$2\" | grep -o \"'[^']*'\" | head -1 | tr -d \"'\" | tr ',' ' '); do",
    "  mkdir -p ref_$a",
    "  printf 'gene,type,pos1,pos2,direction,ref_length,partial_start,partial_stop\\nCOX1,PCG,1,6,+,10,0,0\\n' > ref_$a/blast_ref_annotations.csv",
    "  echo ACGTACGTAA > ref_$a/blast_ref_sequence.txt",
    "  echo 2 > ref_$a/blast_ref_genetic_code.txt",
    "  case $a in S3*) echo '{}' ;; *) echo '{\"lineage\": \"L\"}' ;; esac > ref_$a/remote_blast_ref.json",
    "done"))
  nf_go(d, blast_config(d),
    c(paste0("include { BLAST_GENBANK } from '", app_sys("nextflow", "modules", "blast_genbank_workflow.nf"), "'"),
      paste0("include { BLAST_REF_FETCH } from '", app_sys("nextflow", "modules", "blast_ref_fetch_workflow.nf"), "'"),
      "workflow {",
      "  def a = launchDir.resolve('asm')",
      "  def mk = { id -> tuple(id, [a.resolve(id + '_assembly_1.fasta')], 'default', false) }",
      # J is waiting for its contigs to be joined
      "  def flags = channel.of(tuple('S1', false), tuple('S2', false), tuple('S3', false), tuple('J', true))",
      "  BLAST_GENBANK(channel.of(mk('S1'), mk('S2'), mk('S3'), mk('J')), flags)",
      "  BLAST_REF_FETCH(BLAST_GENBANK.out.ref_input, BLAST_GENBANK.out.sample_scaffolds, BLAST_GENBANK.out.ref_batches,",
      "    flags, BLAST_GENBANK.out.hit_saved)",
      "}"))
  o <- got_order(d)
  # S3 (no lineage) and J (held for the join) are not kept waiting either
  expect_equal(o[1], "S1 2 S3 2 J good while S2 held")
  # top hit, top lineage, each contig's lineage, and each reference sequence
  expect_equal(o[-1], c("S1 S1X1.1 L L,L 2", "S3 S3X1.1 - - 1", "J JX1.1 L L,L 2"))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  withr::defer(DBI::dbDisconnect(con))
  expect_equal(DBI::dbGetQuery(con, "SELECT assemble_switch FROM assemble ORDER BY ID")[[1]], c(4L, 2L, 2L, 2L))
})

test_that("join: when a sample is done, its joined scaffold, ignored contigs and summary are saved (Nextflow)", {
  nf_skip()
  skip_if(Sys.which("sqlite3") == "", "sqlite3 not installed")
  d <- withr::local_tempdir()
  reads_project(d, c("J", "K", "H"))
  db <- file.path(d, ".sqlite")
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  DBI::dbExecute(con, "INSERT OR IGNORE INTO assemblies (ID, path, scaffold, ignore) VALUES
    ('J', 1, 1, 0), ('J', 1, 2, 0), ('K', 1, 1, 0), ('K', 1, 2, 0), ('H', 1, 1, 0), ('H', 1, 2, 0)")
  DBI::dbDisconnect(con)
  a <- file.path(d, "asm")
  dir.create(a)
  for (id in c("J", "K", "H")) {
    fasta(file.path(a, paste0(id, "_assembly_1.fasta")), paste0(id, ".1.", 1:2, " linear"))
    writeLines("SeqId,MeanDepth,GC,ErrorRate", file.path(a, paste0(id, "_cov.csv")))
  }
  writeLines("ACGT", file.path(a, "ref.txt"))
  q <- function(sql) paste0("$(sqlite3 ", db, " \"", sql, "\")")
  # J joins, K's join is switched off (skipped), H is held until J and K are done
  stand_in(d, "Rscript", c(
    "case \"$2\" in *run_scaffold_join*) ;; *) exit 0 ;; esac",
    "set -- $(echo \"$2\" | sed -E \"s/.*'ref.fa', '([^']*)', '([^']*)'.*auto_join=([A-Z]*).*/\\1 \\2 \\3/\")",
    "id=$1; dir=$2; auto=$3; mkdir -p $dir",
    "echo 'ID,ref_accession,scaffold,ref_start,ref_end,strand,nmatch,qcov,qstart,mapped' > $dir/${id}_contig_mappings.csv",
    "echo 'ID,junction,gap_index,start,end,gap_bases,size_known' > $dir/${id}_scaffold_junctions.csv",
    ": > $dir/join_note.txt",
    "if [ $id = H ]; then",
    "  for i in $(seq 40); do",
    paste0("    j=", q("SELECT assemble_switch FROM assemble WHERE ID = 'J'"),
           "; k=", q("SELECT assemble_switch FROM assemble WHERE ID = 'K'")),
    "    [ \"$j\" = 2 ] && [ \"$k\" = 2 ] && break; sleep 0.5",
    "  done",
    paste0("  echo \"J $j K $k while H held\" >> ", file.path(d, "order.txt")),
    paste0("  echo \"J ", q("SELECT count(*) FROM assemblies WHERE ID = 'J' AND path = 0"),
           " ", q("SELECT group_concat(ignore, ',') FROM (SELECT ignore FROM assemblies WHERE ID = 'J' AND path > 0 ORDER BY scaffold)"),
           " ", q("SELECT length || ' ' || scaffolds FROM assemble WHERE ID = 'J'"),
           " ", q("SELECT count(*) FROM annotate WHERE ID = 'J' AND path = 0"),
           "\" >> ", file.path(d, "order.txt")),
    "  echo declined > $dir/join_status.txt; echo 'not joined' > $dir/join_note.txt; exit 0",
    "fi",
    "if [ $auto = FALSE ]; then echo skipped > $dir/join_status.txt; exit 0; fi",
    "printf '>J.0.0\\nACGT\\n' > $dir/${id}_assembly_0.fasta",
    "echo 'SeqId,MeanDepth,GC,ErrorRate' > $dir/${id}_assembly_0_coverageStats.csv",
    "printf 'ID,path,scaffold,topology,length,length_raw,sequence,depth,gc,errors,ignore,edited,time_stamp\\n%s,0,0,linear,1200,1200,ACGT,10,0.4,0.01,0,0,500\\n' $id > $dir/${id}_joined_row.csv",
    "echo 'joined 2 contigs' > $dir/join_note.txt; echo joined > $dir/join_status.txt"))
  nf_go(d,
    join_config,
    c(paste0("include { SCAFFOLD_JOIN } from '", app_sys("nextflow", "modules", "scaffold_join_workflow.nf"), "'"),
      "workflow {",
      "  def a = launchDir.resolve('asm')",
      "  def mk = { id, auto -> tuple(id, a.resolve(id + '_assembly_1.fasta'), 'default', auto,",
      "    [a.resolve(id + '_cov.csv')], a.resolve('ref.txt'), '1|X.1|99;2|X.1|99') }",
      "  SCAFFOLD_JOIN(channel.of(mk('J', 1), mk('K', 0), mk('H', 1)), channel.empty(), channel.empty(),",
      "    channel.of('J', 'K', 'H'))",
      "}"))
  o <- got_order(d)
  # K (no joined scaffold) is not kept waiting either
  expect_equal(o, c("J 2 K 2 while H held", "J 1 1,1 1200 1 1"))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  withr::defer(DBI::dbDisconnect(con))
  r <- DBI::dbGetQuery(con, "SELECT ID, assemble_switch, join_notes FROM assemble ORDER BY ID")
  expect_equal(r$assemble_switch, c(2L, 2L, 2L))
  expect_equal(r$join_notes, c("not joined", "joined 2 contigs", NA))
})

test_that("join: the done state waits for the sample's search results to be saved (Nextflow)", {
  nf_skip()
  skip_if(Sys.which("sqlite3") == "", "sqlite3 not installed")
  d <- withr::local_tempdir()
  reads_project(d, "J")
  db <- file.path(d, ".sqlite")
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  DBI::dbExecute(con, "INSERT OR IGNORE INTO assemblies (ID, path, scaffold, ignore) VALUES ('J', 1, 1, 0), ('J', 1, 2, 0)")
  DBI::dbDisconnect(con)
  a <- file.path(d, "asm")
  dir.create(a)
  fasta(file.path(a, "J_assembly_1.fasta"), paste0("J.1.", 1:2, " linear"))
  writeLines("SeqId,MeanDepth,GC,ErrorRate", file.path(a, "J_cov.csv"))
  writeLines("ACGT", file.path(a, "ref.txt"))
  stand_in(d, "Rscript", c(
    "case \"$2\" in *run_scaffold_join*) ;; *) exit 0 ;; esac",
    "set -- $(echo \"$2\" | sed -E \"s/.*'ref.fa', '([^']*)', '([^']*)'.*/\\1 \\2/\")",
    "id=$1; dir=$2; mkdir -p $dir",
    "echo 'ID,ref_accession,scaffold,ref_start,ref_end,strand,nmatch,qcov,qstart,mapped' > $dir/${id}_contig_mappings.csv",
    "echo 'ID,junction,gap_index,start,end,gap_bases,size_known' > $dir/${id}_scaffold_junctions.csv",
    "printf '>J.0.0\\nACGT\\n' > $dir/${id}_assembly_0.fasta",
    "echo 'SeqId,MeanDepth,GC,ErrorRate' > $dir/${id}_assembly_0_coverageStats.csv",
    "printf 'ID,path,scaffold,topology,length,length_raw,sequence,depth,gc,errors,ignore,edited,time_stamp\\n%s,0,0,linear,1200,1200,ACGT,10,0.4,0.01,0,0,500\\n' $id > $dir/${id}_joined_row.csv",
    "echo 'joined 2 contigs' > $dir/join_note.txt; echo joined > $dir/join_status.txt"))
  nf_go(d,
    join_config,
    c(paste0("include { SCAFFOLD_JOIN } from '", app_sys("nextflow", "modules", "scaffold_join_workflow.nf"), "'"),
      "workflow {",
      "  def a = launchDir.resolve('asm')",
      "  def db = launchDir.resolve('.sqlite').toString()",
      "  def ord = launchDir.resolve('order.txt').toFile()",
      "  def st = { ['sqlite3', db, \"SELECT assemble_switch FROM assemble WHERE ID = 'J'\"].execute().text.trim() }",
      # J's search verdict is saved late: log J's state just before it is
      "  def held = channel.of('J').map { id ->",
      "    def s = st(); for (int i = 0; i < 20 && s != '2'; i++) { sleep(500); s = st() }",
      "    ord << \"J ${s} before its search was saved\\n\"; id }",
      "  SCAFFOLD_JOIN(channel.of(tuple('J', a.resolve('J_assembly_1.fasta'), 'default', 1,",
      "    [a.resolve('J_cov.csv')], a.resolve('ref.txt'), '1|X.1|99;2|X.1|99')), channel.empty(), channel.empty(), held)",
      "}"))
  expect_equal(got_order(d), "J 4 before its search was saved")
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  withr::defer(DBI::dbDisconnect(con))
  expect_equal(DBI::dbGetQuery(con, "SELECT assemble_switch, join_notes FROM assemble")[1, ],
               data.frame(assemble_switch = 2L, join_notes = "joined 2 contigs"))
})

# Rows the per-sample transaction must leave, the same as the earlier
# row-by-row writes left (checked against them): (ID|path|scaffold|... with
# SQLite storage types)
search_rows_r1 <- list(
  hits = c(
    "A|101|1|A1011H1.1|Danio rerio|98.5|real|98|real|1e-59|real|500|integer",
    "A|201|1|A2011H1.1|Danio rerio|98.5|real|98|real|1e-59|real|500|integer",
    "M|1|1|M11H1.1|Danio rerio|98.5|real|98|real|1e-59|real|500|integer",
    "M|1|2|M12H1.1|Danio rerio|98.5|real|98|real|1e-59|real|500|integer",
    "M|1|3|OLD.1|NA|NA|null|NA|null|NA|null|400|integer",
    "M|2|1|M21H1.1|Danio rerio|98.5|real|98|real|1e-59|real|500|integer",
    "M|2|2|NO HIT|NA|NA|null|NA|null|NA|null|500|integer",
    "N|1|1|NO HIT|NA|NA|null|NA|null|NA|null|500|integer",
    "R|1|1|R11H1.1|Danio rerio|98.5|real|98|real|1e-59|real|500|integer"
  ),
  paths = c(
    "A|101|integer|default|A1011H1.1|98.5|real|1e-59|500",
    "A|201|integer|default|A2011H1.1|98.5|real|1e-59|500",
    "M|1|integer|default|M11H1.1|98.5|real|1e-59|500",
    "M|2|integer|default|M21H1.1|98.5|real|1e-59|500",
    "N|1|integer|default|NO HIT|NA|null|NA|500",
    "R|1|integer|default|R11H1.1|98.5|real|1e-59|500"
  ),
  cands = c(
    "A|101|1|1|A1011H1.1|Danio rerio|98.5|real|98|1e-59|real|500",
    "A|101|1|2|A1011H2.1|Danio rerio|97.5|real|97|1e-58|real|500",
    "A|101|1|3|A1011H3.1|Danio rerio|96.5|real|96|1e-57|real|500",
    "A|201|1|1|A2011H1.1|Danio rerio|98.5|real|98|1e-59|real|500",
    "A|201|1|2|A2011H2.1|Danio rerio|97.5|real|97|1e-58|real|500",
    "A|201|1|3|A2011H3.1|Danio rerio|96.5|real|96|1e-57|real|500",
    "M|1|1|1|M11H1.1|Danio rerio|98.5|real|98|1e-59|real|500",
    "M|1|1|2|M11H2.1|Danio rerio|97.5|real|97|1e-58|real|500",
    "M|1|1|3|M11H3.1|Danio rerio|96.5|real|96|1e-57|real|500",
    "M|1|2|1|M12H1.1|Danio rerio|98.5|real|98|1e-59|real|500",
    "M|1|2|2|M12H2.1|Danio rerio|97.5|real|97|1e-58|real|500",
    "M|1|2|3|M12H3.1|Danio rerio|96.5|real|96|1e-57|real|500",
    "M|2|1|1|M21H1.1|Danio rerio|98.5|real|98|1e-59|real|500",
    "M|2|1|2|M21H2.1|Danio rerio|97.5|real|97|1e-58|real|500",
    "M|2|1|3|M21H3.1|Danio rerio|96.5|real|96|1e-57|real|500",
    "R|1|1|1|R11H1.1|Danio rerio|98.5|real|98|1e-59|real|500",
    "R|1|1|2|R11H2.1|Danio rerio|97.5|real|97|1e-58|real|500",
    "R|1|1|3|R11H3.1|Danio rerio|96.5|real|96|1e-57|real|500"
  )
)

search_rows_r2 <- list(
  hits = c(
    "A|101|1|A1011H1.1|Danio rerio|98.5|real|98|real|1e-59|real|600|integer",
    "A|201|1|A2011H1.1|Danio rerio|98.5|real|98|real|1e-59|real|600|integer",
    "M|1|1|M11H1.1|Danio rerio|98.5|real|98|real|1e-59|real|600|integer",
    "M|1|2|M12H1.1|Danio rerio|98.5|real|98|real|1e-59|real|600|integer",
    "M|1|3|OLD.1|NA|NA|null|NA|null|NA|null|400|integer",
    "M|2|1|M21H1.1|Danio rerio|98.5|real|98|real|1e-59|real|500|integer",
    "M|2|2|NO HIT|NA|NA|null|NA|null|NA|null|500|integer",
    "N|1|1|NO HIT|NA|NA|null|NA|null|NA|null|600|integer",
    "R|1|1|R11H1.1|Danio rerio|98.5|real|98|real|1e-59|real|600|integer"
  ),
  paths = c(
    "A|101|integer|default|A1011H1.1|98.5|real|1e-59|600",
    "A|201|integer|default|A2011H1.1|98.5|real|1e-59|600",
    "M|1|integer|default|M11H1.1|98.5|real|1e-59|600",
    "N|1|integer|default|NO HIT|NA|null|NA|600",
    "R|1|integer|default|R11H1.1|98.5|real|1e-59|600"
  ),
  cands = c(
    "A|101|1|1|A1011H1.1|Danio rerio|98.5|real|98|1e-59|real|600",
    "A|201|1|1|A2011H1.1|Danio rerio|98.5|real|98|1e-59|real|600",
    "M|1|1|1|M11H1.1|Danio rerio|98.5|real|98|1e-59|real|600",
    "M|1|2|1|M12H1.1|Danio rerio|98.5|real|98|1e-59|real|600",
    "R|1|1|1|R11H1.1|Danio rerio|98.5|real|98|1e-59|real|600"
  )
)

test_that("search rows: one transaction per sample writes every row and clears the last run's extras (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  ids <- c("M", "N", "A", "R")
  reads_project(d, ids)
  db <- file.path(d, ".sqlite")
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  DBI::dbExecute(con, "INSERT OR IGNORE INTO assemblies (ID, path, scaffold, time_stamp) VALUES
    ('M', 1, 1, 400), ('M', 1, 2, 400), ('M', 2, 1, 400), ('M', 2, 2, 400), ('N', 1, 1, 400),
    ('A', 101, 1, 400), ('A', 201, 1, 400), ('R', 1, 1, 400)")
  # M 1.3: a contig below the minimum length, not searched; keeps its old hit
  DBI::dbExecute(con, "INSERT INTO assemblies (ID, path, scaffold, blast_accession, time_stamp) VALUES ('M', 1, 3, 'OLD.1', 400)")
  # last run's extras: a path and a candidate rank that this run will not produce
  DBI::dbExecute(con, "INSERT INTO assembly_blast (ID, path, blast_opts, blast_accession, time_stamp) VALUES ('M', 3, 'default', 'OLD.1', 400)")
  DBI::dbExecute(con, "INSERT INTO blast_ref_candidates (ID, path, scaffold, rank, accession, time_stamp) VALUES ('M', 1, 1, 9, 'OLD.1', 400)")
  DBI::dbDisconnect(con)
  a <- file.path(d, "asm")
  dir.create(a)
  fasta(file.path(a, "M_assembly_1.fasta"), c("M.1.1 linear", "M.1.2 linear"))
  fasta(file.path(a, "M_assembly_2.fasta"), c("M.2.1 linear", "M.2.2 linear"))
  fasta(file.path(a, "N_assembly_1.fasta"), "N.1.1 linear")
  fasta(file.path(a, "A_assembly_101.fasta"), "A.101.1 linear")
  fasta(file.path(a, "A_assembly_201.fasta"), "A.201.1 linear")
  fasta(file.path(a, "R_assembly_1.fasta"), "R.1.1 linear")
  stand_in(d, "blastdbcmd", "exit 0")
  # k hits per contig, best first; N and contig M.2.2 find nothing
  stand_in(d, "blastn", c(
    "while [ $# -gt 0 ]; do [ \"$1\" = -query ] && q=$2; shift; done",
    paste0("k=$(cat ", file.path(d, "k.txt"), ")"),
    "grep '^>' \"$q\" | cut -c2- | cut -d' ' -f1 | while read -r h; do",
    "  case $h in N.*|M.2.2) continue ;; esac",
    "  for i in $(seq $k); do",
    "    printf '%s\\t%sH%s.1\\tDanio rerio\\t9%s.5\\t9%s\\t1e-%s\\n' $h $(echo $h | tr -d .) $i $((9 - i)) $((9 - i)) $((60 - i))",
    "  done",
    "done"))
  main <- function(m_paths) {
    c(paste0("include { BLAST_GENBANK } from '", app_sys("nextflow", "modules", "blast_genbank_workflow.nf"), "'"),
      "workflow {",
      "  def a = launchDir.resolve('asm')",
      "  def mk = { id, paths, fresh -> tuple(id, paths.collect { p -> a.resolve(id + '_assembly_' + p + '.fasta') }, 'default', fresh) }",
      paste0("  BLAST_GENBANK(channel.of(mk('M', [", m_paths, "], false), mk('N', [1], false), mk('A', [101, 201], false),"),
      "    mk('R', [1], true)), channel.of('M', 'N', 'A', 'R').map { id -> tuple(id, false) })",
      "}")
  }
  dump <- function() {
    con <- DBI::dbConnect(RSQLite::SQLite(), db)
    on.exit(DBI::dbDisconnect(con))
    q <- function(sql) do.call(paste, c(DBI::dbGetQuery(con, sql), sep = "|"))
    list(
      hits = q("SELECT ID, path, scaffold, blast_accession, blast_species, blast_pident, typeof(blast_pident),
                blast_qcovs, typeof(blast_qcovs), blast_evalue, typeof(blast_evalue), time_stamp, typeof(time_stamp)
                FROM assemblies ORDER BY ID, path, scaffold"),
      paths = q("SELECT ID, path, typeof(path), blast_opts, blast_accession, blast_pident, typeof(blast_pident),
                 blast_evalue, time_stamp FROM assembly_blast ORDER BY ID, path"),
      cands = q("SELECT ID, path, scaffold, rank, accession, species, pident, typeof(pident), qcovs, evalue,
                 typeof(evalue), time_stamp FROM blast_ref_candidates ORDER BY ID, path, scaffold, rank"))
  }
  writeLines("3", file.path(d, "k.txt"))
  nf_go(d, blast_config(d), main("1, 2"))
  r1 <- dump()
  # fewer candidates and one path fewer for M
  writeLines("1", file.path(d, "k.txt"))
  nf_go(d, blast_config(d), main("1"), ts = "600")
  r2 <- dump()
  # the same again from the cache of the last run
  nf_go(d, blast_config(d), main("1"), ts = "700", args = "-resume")
  r3 <- dump()
  expect_equal(r1, search_rows_r1)
  # M's path 2 and its candidates, and every rank past 1, are gone
  expect_equal(r2, search_rows_r2)
  # a resumed run writes the same rows with its own time stamp
  expect_equal(r3, lapply(r2, gsub, pattern = "\\|600(\\||$)", replacement = "|700\\1"))
})

test_that("search rows: a sample whose rows cannot be saved keeps its old rows and is not finished, on every route (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  ids <- c("S1", "N", "J", "F")
  gate_project(d, ids)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "UPDATE assemblies SET blast_accession = 'OLD.1', time_stamp = 400")
  DBI::dbExecute(con, "INSERT INTO assembly_blast (ID, path, blast_opts, blast_accession, time_stamp)
                       SELECT ID, 1, 'default', 'OLD.1', 400 FROM assemble")
  DBI::dbExecute(con, "INSERT INTO blast_ref_candidates (ID, path, scaffold, rank, accession, time_stamp)
                       SELECT ID, 1, 1, 9, 'OLD.1', 400 FROM assemble")
  # the per-path rows come after the deletes and the contig rows
  DBI::dbExecute(con, "CREATE TRIGGER no_paths BEFORE INSERT ON assembly_blast BEGIN SELECT RAISE(ABORT, 'held'); END")
  DBI::dbDisconnect(con)
  # S1 would be Success, N no hit, J held for the join, F's top reference fails to download
  gate_stand_ins(d, skip = "FX1.1")
  st <- nf_go(d, blast_config(d), gate_main(ids, held = "J"))
  expect_false(st == 0)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con))
  r <- DBI::dbGetQuery(con, "SELECT ID, assemble_switch, poor_blast_ref FROM assemble ORDER BY ID")
  expect_equal(r$assemble_switch, rep(4L, 4))
  expect_true(all(is.na(r$poor_blast_ref)))
  expect_equal(unique(DBI::dbGetQuery(con, "SELECT blast_accession FROM assemblies")[[1]]), "OLD.1")
  expect_equal(DBI::dbGetQuery(con, "SELECT ID || accession FROM blast_ref_candidates ORDER BY ID")[[1]],
               paste0(sort(ids), "OLD.1"))
  expect_equal(DBI::dbGetQuery(con, "SELECT count(*) FROM assembly_blast WHERE time_stamp = 400")[[1]], 4L)
})

test_that("reference rows: a sample whose reference rows cannot be saved keeps none of them and is not finished (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  gate_project(d, c("S1", "J", "P"))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  # the contig lineages are the last rows of the transaction
  DBI::dbExecute(con, "CREATE TRIGGER no_lineage BEFORE UPDATE OF blast_lineage ON assemblies
                       BEGIN SELECT RAISE(ABORT, 'held'); END")
  DBI::dbDisconnect(con)
  # P's top reference fails to download, its second one arrives
  gate_stand_ins(d, skip = "PX1.1")
  st <- nf_go(d, blast_config(d), gate_main(c("S1", "J", "P"), held = "J"))
  expect_false(st == 0)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con))
  r <- DBI::dbGetQuery(con, "SELECT assemble_switch, poor_blast_ref, blast_lineage, blast_accession FROM assemble ORDER BY ID")
  expect_equal(r$assemble_switch, c(4L, 4L, 4L))
  expect_true(all(is.na(r$poor_blast_ref)) && all(is.na(r$blast_lineage)))
  expect_equal(r$blast_accession, c("JX1.1", "PX1.1", "S1X1.1"))
  expect_equal(DBI::dbGetQuery(con, "SELECT count(*) FROM blast_ref_sequences")[[1]], 0L)
})

test_that("no reference: a sample waiting for the join is Success only with its join note saved, without waiting for others (Nextflow)", {
  nf_skip()
  skip_if(Sys.which("sqlite3") == "", "sqlite3 not installed")
  d <- withr::local_tempdir()
  # N finds nothing; none of F's downloads succeed, only P's second one does;
  # G is as F but not one to join; S1's download is held
  ids <- c("N", "F", "P", "G", "S1")
  gate_project(d, ids)
  db <- file.path(d, ".sqlite")
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  DBI::dbExecute(con, "UPDATE assemble_opts SET join_scaffolds = 1")
  DBI::dbDisconnect(con)
  gate_stand_ins(d, skip = "FX*|GX*|PX1.1", fetch_extra = c(
    "  if [ $a = S1X1.1 ]; then",
    "    for i in $(seq 40); do",
    paste0("      n=$(sqlite3 ", db, " \"SELECT count(*) FROM assemble WHERE assemble_switch = 2\")"),
    "      [ \"$n\" = 4 ] && break; sleep 0.5",
    "    done",
    paste0("    sqlite3 ", db, " \"SELECT ID, assemble_switch, substr(COALESCE(join_notes, '-'), 1, 47) FROM assemble ORDER BY ID\" >> ",
           file.path(d, "order.txt")),
    "  fi"))
  st <- nf_go(d, blast_config(d), gate_main(ids, held = c("N", "F", "P", "S1")))
  note <- "Not joined: this sample has no GenBank reference"
  expect_equal(got_order(d), c(paste0("F|2|", substr(note, 1, 47)), "G|2|-", paste0("N|2|", substr(note, 1, 47)),
                               paste0("P|2|", substr(note, 1, 47)), "S1|4|-"))
  # no download at all is a normal result, not a failed task
  expect_equal(st, 0)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  withr::defer(DBI::dbDisconnect(con))
  r <- DBI::dbGetQuery(con, "SELECT poor_blast_ref, assemble_notes, join_notes FROM assemble ORDER BY ID")
  expect_equal(r$poor_blast_ref, c("failed", "failed", NA, "failed", "good"))
  expect_equal(r$join_notes[c(1, 3, 4)], rep(gsub("\\n", "\n", nf_sql("scaffold_join_workflow.nf", "joinNoRefMsg"), fixed = TRUE), 3))
  expect_match(r$assemble_notes[1], "[ref] No GenBank reference: BLAST matched FX1.1", fixed = TRUE)
})

test_that("no reference: a sample whose join note cannot be saved is not finished (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  gate_project(d, c("N", "F", "G"))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "CREATE TRIGGER no_note BEFORE UPDATE OF join_notes ON assemble
                       BEGIN SELECT RAISE(ABORT, 'held'); END")
  DBI::dbDisconnect(con)
  gate_stand_ins(d, skip = "FX*|GX*")
  st <- nf_go(d, blast_config(d), gate_main(c("N", "F", "G"), held = c("N", "F")))
  expect_false(st == 0)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con))
  # G has no contigs to join, so no join note to wait for
  expect_equal(DBI::dbGetQuery(con, "SELECT assemble_switch FROM assemble ORDER BY ID")[[1]], c(4L, 2L, 4L))
})

# Rows the per-sample reference transaction must leave, the same as the earlier
# row-by-row writes left (checked against them)
ref_rows_r500 <- list(
  seqs = c(
    "BX.1|ACGTACGTAA|10|integer|5|integer|L_BX.1|circular|500|integer",
    "NOLIN.1|ACGTACGTAA|10|integer|2|integer|NA|NA|500|integer",
    "S1T.1|ACGTACGTAA|10|integer|2|integer|L_S1T.1|circular|500|integer",
    "SHARED.1|ACGTACGTAA|10|integer|2|integer|L_SHARED.1|circular|500|integer",
    "STORED.1|ACGTACGTACGT|12|integer|5|integer|L_STORED|circular|100|integer"
  ),
  samples = c(
    "A|2|good|SHARED.1|L_SHARED.1",
    "B|2|good|SHARED.1|L_SHARED.1",
    "E|2|good|EMPTY.1|L_EMPTY.1",
    "L|2|good|NOLIN.1|NA",
    "S1|2|good|S1T.1|L_S1T.1"
  ),
  contigs = c(
    "A|1|1|SHARED.1|L_SHARED.1",
    "B|1|1|SHARED.1|L_SHARED.1",
    "B|1|2|BX.1|L_BX.1",
    "E|1|1|EMPTY.1|L_EMPTY.1",
    "L|1|1|NOLIN.1|NA",
    "S1|1|1|S1T.1|L_S1T.1",
    "S1|1|2|STORED.1|L_STORED"
  )
)

test_that("reference rows: one transaction per sample writes every reference row (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  ids <- c("S1", "A", "B", "E", "L")
  reads_project(d, ids)
  db <- file.path(d, ".sqlite")
  n <- c(S1 = 2, A = 1, B = 2, E = 1, L = 1)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  for (id in ids) for (s in seq_len(n[[id]])) {
    DBI::dbExecute(con, sprintf("INSERT OR IGNORE INTO assemblies (ID, path, scaffold) VALUES ('%s', 1, %d)", id, s))
  }
  # a reference stored by an earlier run, not downloaded this time
  DBI::dbExecute(con, "INSERT INTO blast_ref_sequences (accession, sequence, ref_length, genetic_code, lineage, topology, time_stamp)
                       VALUES ('STORED.1', 'ACGTACGTACGT', 12, 5, 'L_STORED', 'circular', 100)")
  DBI::dbExecute(con, "INSERT INTO blast_ref_annotations (accession, gene, type, pos1, pos2, direction, ref_length, time_stamp)
                       VALUES ('STORED.1', 'COX1', 'PCG', 1, 6, '+', 12, 100)")
  DBI::dbDisconnect(con)
  a <- file.path(d, "asm")
  dir.create(a)
  for (id in ids) fasta(file.path(a, paste0(id, "_assembly_1.fasta")), paste0(id, ".1.", seq_len(n[[id]]), " linear"))
  stand_in(d, "blastdbcmd", "exit 0")
  # S1: own top hit, second contig hits the stored reference; A and B share a
  # reference; E's reference has no sequence; L's reference has no lineage
  stand_in(d, "blastn", c(
    "while [ $# -gt 0 ]; do [ \"$1\" = -query ] && q=$2; shift; done",
    "grep '^>' \"$q\" | cut -c2- | cut -d' ' -f1 | while read -r h; do",
    "  case $h in S1.1.1) a=S1T.1 ;; S1.1.2) a=STORED.1 ;; A.1.1|B.1.1) a=SHARED.1 ;; B.1.2) a=BX.1 ;;",
    "    E.1.1) a=EMPTY.1 ;; L.1.1) a=NOLIN.1 ;; esac",
    "  s=${h##*.}; [ $s = 1 ] && e=0.0 || e=1e-50",
    "  printf '%s\\t%s\\tDanio rerio\\t99.5\\t100\\t%s\\n' $h $a $e",
    "done"))
  stand_in(d, "Rscript", c(
    "case \"$2\" in *fetch_blast_refs*) ;; *) exit 0 ;; esac",
    "for a in $(echo \"$2\" | grep -o \"'[^']*'\" | head -1 | tr -d \"'\" | tr ',' ' '); do",
    "  [ $a = STORED.1 ] && continue",
    "  mkdir -p ref_$a",
    "  printf 'gene,type,pos1,pos2,direction,ref_length,partial_start,partial_stop\\nCOX1,PCG,1,6,+,10,0,0\\n' > ref_$a/blast_ref_annotations.csv",
    "  if [ $a = EMPTY.1 ]; then : > ref_$a/blast_ref_sequence.txt; else echo ACGTACGTAA > ref_$a/blast_ref_sequence.txt; fi",
    "  if [ $a = BX.1 ]; then echo 5; else echo 2; fi > ref_$a/blast_ref_genetic_code.txt",
    "  if [ $a = NOLIN.1 ]; then echo '{}'; else echo \"{\\\"lineage\\\": \\\"L_$a\\\", \\\"topology\\\": \\\"circular\\\"}\"; fi > ref_$a/remote_blast_ref.json",
    "done"))
  dump <- function() {
    con <- DBI::dbConnect(RSQLite::SQLite(), db)
    on.exit(DBI::dbDisconnect(con))
    q <- function(sql) do.call(paste, c(DBI::dbGetQuery(con, sql), sep = "|"))
    list(
      seqs = q("SELECT accession, sequence, ref_length, typeof(ref_length), genetic_code, typeof(genetic_code),
                lineage, topology, time_stamp, typeof(time_stamp) FROM blast_ref_sequences ORDER BY accession"),
      samples = q("SELECT ID, assemble_switch, poor_blast_ref, blast_accession, blast_lineage FROM assemble ORDER BY ID"),
      contigs = q("SELECT ID, path, scaffold, blast_accession, blast_lineage FROM assemblies ORDER BY ID, path, scaffold"))
  }
  for (ts in c("500", "600")) {
    con <- DBI::dbConnect(RSQLite::SQLite(), db)
    DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 4")
    DBI::dbDisconnect(con)
    nf_go(d, blast_config(d), gate_main(ids), ts = ts)
    assign(paste0("r", ts), dump())
  }
  expect_equal(r500, ref_rows_r500)
  # a second run keeps when each reference was first stored
  expect_equal(r600, ref_rows_r500)
})

test_that("reference rows: a contig missing from the project stops the sample's save (Nextflow)", {
  nf_skip()
  d <- withr::local_tempdir()
  gate_project(d, c("S1", "S2"))
  st <- nf_go(d, blast_config(d),
    c(paste0("include { write_ref_rows } from '", app_sys("nextflow", "modules", "blast_ref_fetch_workflow.nf"), "'"),
      "workflow {",
      "  write_ref_rows(channel.of(['S1', [], [['L', 'S1']], [['L', 'S1', 1, 1], ['L', 'S1', 1, 9]], false],",
      "                            ['S2', [], [['L', 'S2']], [['L', 'S2', 1, 1], ['L', 'S2', 1, 2]], false]))",
      "}"))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con))
  r <- DBI::dbGetQuery(con, "SELECT blast_lineage FROM assemble ORDER BY ID")[[1]]
  skip_if(all(is.na(r)) && !nzchar(Sys.getenv("MITOPILOT_NF_TESTS")), "nextflow could not run here")
  expect_false(st == 0)
  expect_equal(r, c(NA, "L"))
  expect_equal(DBI::dbGetQuery(con, "SELECT blast_lineage FROM assemblies ORDER BY ID, scaffold")[[1]], c(NA, NA, "L", "L"))
})

# The real writer, search, and join together: J (two contigs) is searched and
# joined while S2 is still being assembled, then S2 finishes. The save of F (two
# contigs) fails, until fix_held_join_db().
held_join_stand_in <- function(d, extra = character()) {
  gate_stand_ins(d)
  f <- file.path(d, "bin", "Rscript")
  writeLines(c("#!/bin/bash", extra,
    "if [[ \"$2\" == *run_scaffold_join* ]]; then",
    "  id=$(echo \"$2\" | grep -o \"'ref.fa', '[^']*'\" | cut -d\"'\" -f4); dir=$id/assemble/default; mkdir -p $dir",
    "  echo 'ID,ref_accession,scaffold,ref_start,ref_end,strand,nmatch,qcov,qstart,mapped' > $dir/${id}_contig_mappings.csv",
    "  echo 'ID,junction,gap_index,start,end,gap_bases,size_known' > $dir/${id}_scaffold_junctions.csv",
    "  printf \">$id.0.0\\nACGT\\n\" > $dir/${id}_assembly_0.fasta",
    "  echo 'SeqId,MeanDepth,GC,ErrorRate' > $dir/${id}_assembly_0_coverageStats.csv",
    # as run_scaffold_join() stamps it: the time of the join, not of the run
    "  printf 'ID,path,scaffold,topology,length,length_raw,sequence,depth,gc,errors,ignore,edited,time_stamp\\n%s,0,0,linear,1200,1200,ACGT,10,0.4,0.01,0,1,%s\\n' $id $(date +%s) > $dir/${id}_joined_row.csv",
    "  echo 'joined 2 contigs' > $dir/join_note.txt; echo joined > $dir/join_status.txt; exit 0",
    "fi", readLines(f)[-1]), f)
}

# Inputs of the join as main.nf wires them, without the searched-again samples
held_join_wiring <- function(out) {
  x <- readLines(app_sys("nextflow", "main.nf"))
  i <- grep("join_eligible.mix(", x, fixed = TRUE)[if (out == "ASSEMBLE.out") 1 else 2]
  j <- grep("SCAFFOLD_JOIN(", x, fixed = TRUE)
  x <- gsub("\\.mix\\(BLAST_REDO\\.out\\.\\w+\\)", "", x[i:min(j[j > i])])
  x <- gsub("\\b(COVERAGE\\.out|cov)\\.cov_files", "cov_files", x)
  gsub("\\b(ASSEMBLE\\.out|cov)\\.join", "asm.join", x)
}

held_join_main <- function(first, out) {
  imp <- function(p, f) paste0("include { ", p, " } from '", app_sys("nextflow", "modules", f), "'")
  c(if (out == "ASSEMBLE.out") imp("ASSEMBLE", "assemble_workflow.nf") else imp("COVERAGE_userAsmb_WRITE", "coverage_userAsmb_workflow.nf"),
    imp("BLAST_GENBANK", "blast_genbank_workflow.nf"), imp("BLAST_REF_FETCH", "blast_ref_fetch_workflow.nf"),
    imp("SCAFFOLD_JOIN", "scaffold_join_workflow.nf"),
    "workflow {", first, paste0("  def asm = ", out),
    "  BLAST_GENBANK(blast_in, asm.join_flag)",
    "  BLAST_REF_FETCH(BLAST_GENBANK.out.ref_input, BLAST_GENBANK.out.sample_scaffolds, BLAST_GENBANK.out.ref_batches,",
    "    asm.join_flag, BLAST_GENBANK.out.hit_saved)",
    held_join_wiring(out), "}")
}

# J and S2 were assembled before (time stamp 1), J with one contig more
held_join_db <- function(db) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 1")
  DBI::dbExecute(con, "UPDATE assemble_opts SET join_scaffolds = 1")
  DBI::dbExecute(con, "UPDATE annotate SET annotate_opts = 'mine'")
  DBI::dbExecute(con, "DELETE FROM assemblies")
  DBI::dbExecute(con, "INSERT INTO assemblies (ID, path, scaffold, blast_accession, blast_lineage, edit_positions, time_stamp)
    SELECT ID, 1, 1, 'OLD.1', 'Old', '5', 1 FROM assemble UNION ALL SELECT 'J', 1, 3, 'OLD.1', 'Old', NULL, 1")
  DBI::dbExecute(con, "CREATE TRIGGER no_f BEFORE INSERT ON assemblies WHEN NEW.ID = 'F' AND NEW.scaffold = 2
    BEGIN SELECT RAISE(ABORT, 'disk'); END")
}

held_join_f <- function(db) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con))
  list(sample = DBI::dbGetQuery(con, "SELECT assemble_switch, assemble_notes, join_notes, poor_blast_ref FROM assemble WHERE ID = 'F'"),
       rows = DBI::dbGetQuery(con, "SELECT path, scaffold, blast_accession FROM assemblies WHERE ID = 'F' ORDER BY path, scaffold"))
}

# A sample whose save failed is as it was, still queued, and with no note
expect_f_untouched <- function(db) {
  f <- held_join_f(db)
  expect_equal(f$sample$assemble_switch, 1L)
  expect_true(all(is.na(f$sample[-1])))
  expect_equal(paste(f$rows$path, f$rows$scaffold, f$rows$blast_accession), "1 1 OLD.1")
}

fix_held_join_db <- function(db) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "DROP TRIGGER no_f")
}

# ... and the next update finishes it
expect_f_finished <- function(db) {
  f <- held_join_f(db)
  expect_equal(f$sample$assemble_switch, 2L)
  expect_equal(f$sample$join_notes, "joined 2 contigs")
  expect_equal(paste(f$rows$path, f$rows$scaffold, f$rows$blast_accession), c("0 0 FX1.1", "1 1 FX1.1", "1 2 FX2.1"))
}

expect_held_join <- function(db) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con))
  r <- DBI::dbGetQuery(con, "SELECT * FROM assemblies WHERE ID IN ('J', 'S2') ORDER BY ID, path, scaffold")
  expect_equal(paste(r$ID, r$path, r$scaffold), c("J 0 0", "J 1 1", "J 1 2", "S2 1 1"))
  expect_equal(r$ignore, c(0L, 1L, 1L, 0L))
  expect_equal(r$blast_accession, c("JX1.1", "JX1.1", "JX2.1", "S2X1.1"))
  expect_equal(r$blast_lineage, rep("L", 4))
  expect_equal(nchar(r$sequence), c(4L, 600L, 600L, 600L))
  expect_equal(r$length, c(1200L, 600L, 600L, 600L))
  # J's two contigs hold the same sequence; the scaffold's hash is its own
  expect_equal(r$contig_hash, c(contig_hashes("ACGT"), contig_hashes(r$sequence[2:3]), contig_hashes(r$sequence[4])))
  expect_true(all(is.na(r$edit_positions)))
  a <- DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID IN ('J', 'S2') ORDER BY ID")
  expect_equal(a$assemble_switch, c(2L, 2L))
  expect_equal(a$join_notes, c("joined 2 contigs", NA))
  expect_equal(a$scaffolds, c(1L, 1L))
  # every annotate row has its contig or scaffold, with the option set kept
  n <- DBI::dbGetQuery(con, "SELECT * FROM annotate WHERE ID IN ('J', 'S2') ORDER BY ID, path, scaffold")
  expect_equal(paste(n$ID, n$path, n$scaffold), paste(r$ID, r$path, r$scaffold))
  expect_equal(n$annotate_opts, rep("mine", 4))
  expect_equal(n$partial, rep("yes", 4))
  r
}

test_that("WF1: a sample searched and joined while another is assembled keeps its scaffold and lineage (Nextflow)", {
  nf_skip()
  skip_if(Sys.which("sqlite3") == "", "sqlite3 not installed")
  d <- withr::local_tempdir()
  # E assembles to nothing, P to more paths than allowed: their old contigs go
  reads_project(d, c("J", "S2", "F", "E", "P"))
  db <- file.path(d, ".sqlite")
  held_join_db(db)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  DBI::dbExecute(con, paste0("UPDATE assemble_opts SET assembler = 'MapToRef', max_paths = 1, cpus = 1, memory = 1, seeds_db = '",
                             d, "/x', labels_db = '", d, "/y', mitofinder_db = '", d, "/z'"))
  DBI::dbDisconnect(con)
  for (f in c("r1.fastq.gz", "r2.fastq.gz", "x", "y", "z")) writeLines("x", file.path(d, f))
  held_join_stand_in(d, c(
    "if [[ \"$2\" == *map_to_ref* ]]; then",
    "  id=$(echo \"$2\" | cut -d\"'\" -f2); o=$id/assemble/default; seq=$(printf 'ACGT%.0s' $(seq 150))",
    "  if [ $id = S2 ]; then for i in $(seq 120); do",
    paste0("    st=$(sqlite3 ", db, " \"SELECT assemble_switch FROM assemble WHERE ID = 'J'\"); [ \"$st\" = 2 ] && break; sleep 0.5"),
    paste0("  done; echo \"J $st while S2 held\" >> ", file.path(d, "order.txt"), "; fi"),
    "  touch $o/${id}_summary.txt $o/assembler.log.txt",
    "  [ $id = E ] && { : > $o/${id}_assembly_0.fasta; exit 0; }",
    "  printf \">$id.1.1 linear\\n$seq\\n\" > $o/${id}_assembly_1.fasta",
    "  [[ $id = [JF] ]] && printf \">$id.1.2 linear\\n$seq\\n\" >> $o/${id}_assembly_1.fasta",
    "  [ $id = P ] && printf \">$id.2.1 linear\\n$seq\\n\" > $o/${id}_assembly_2.fasta",
    "  exit 0",
    "fi"))
  go <- function(...) nf_go(d, ..., config = c(blast_config(d), "params.assemble = [executor: 'local', container: null, maxRetries: 1]",
                   "params.blast_ref_align = [executor: 'local']", "params.minDepth = 1"),
    main = held_join_main(out = "ASSEMBLE.out", c(
      "  ASSEMBLE(channel.of('J', 'S2', 'F', 'E', 'P').map { id ->",
      "    tuple(id, [launchDir.resolve('r1.fastq.gz'), launchDir.resolve('r2.fastq.gz')], '9999999') })",
      "  def blast_in = ASSEMBLE.out.blast.map { it -> tuple(it[0], it[1], it[4], false) }",
      "  def cov_files = ASSEMBLE.out.cov.map { it ->",
      "    def f = launchDir.resolve(it[0] + '_cov.csv'); f.text = 'SeqId,MeanDepth,GC,ErrorRate\\n'; tuple(it[0], [f]) }")))
  st <- go()
  expect_equal(got_order(d), "J 2 while S2 held")
  expect_false(st == 0)
  expect_f_untouched(db)
  expect_held_join(db)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  withr::defer(DBI::dbDisconnect(con))
  a <- DBI::dbGetQuery(con, "SELECT assemble_switch, assemble_notes FROM assemble WHERE ID IN ('E', 'P') ORDER BY ID")
  expect_equal(a$assemble_switch, c(3L, 3L))
  expect_equal(a$assemble_notes, c("failed assembly", "2 assembly paths, exceeds limit (1)"))
  expect_equal(DBI::dbGetQuery(con, "SELECT count(*) FROM assemblies WHERE ID IN ('E', 'P')")[[1]], 0L)
  fix_held_join_db(db)
  expect_equal(go(ts = "600", args = "-resume"), 0)
  expect_f_finished(db)
  expect_held_join(db)
})

test_that("user assemblies: a sample searched and joined while another waits keeps its scaffold, lineage, and depth (Nextflow)", {
  nf_skip()
  skip_if(Sys.which("sqlite3") == "", "sqlite3 not installed")
  d <- withr::local_tempdir()
  m <- file.path(d, "mapping.csv")
  ids <- c("J", "S2", "F")
  utils::write.csv(data.frame(ID = ids, Taxon = "Danio rerio", Assembly = paste0(ids, ".fasta"), Topology = "linear"),
                   m, row.names = FALSE)
  suppressWarnings(new_db_userAsmb(db_path = file.path(d, ".sqlite"), mapping_fn = m, no_raw_data = TRUE))
  db <- file.path(d, ".sqlite")
  held_join_db(db)
  to_wal(db)
  for (id in ids) {
    o <- file.path(d, "cov", id)
    dir.create(o, recursive = TRUE)
    n <- if (id == "S2") 1 else 1:2
    fasta(file.path(o, paste0(id, "_assembly_1.fasta")), paste0(id, ".1.", n, " linear"))
    writeLines(c("SeqId,MeanDepth,GC,ErrorRate", paste0(id, ".1.", rep(n, each = 2), ",", 10:11, ",0.4,0.01")),
               file.path(o, paste0(id, "_assembly_1_coverageStats.csv")))
  }
  held_join_stand_in(d)
  go <- function(...) nf_go(d, ..., config = c(blast_config(d), "params.coverage = [executor: 'local']", "params.assemble = [executor: 'local']",
                   "params.circularize = [:]", "params.find_mito = [:]"),
    main = held_join_main(out = "COVERAGE_userAsmb_WRITE.out", c(
      "  def db = launchDir.resolve('.sqlite').toString()",
      "  def sw = { ['sqlite3', db, \"SELECT assemble_switch FROM assemble WHERE ID = 'J'\"].execute().text.trim() }",
      "  def hold = { id -> def s = sw(); for (int i = 0; i < 120 && s != '2'; i++) { sleep(500); s = sw() }",
      "    launchDir.resolve('order.txt').toFile() << \"J ${s} while S2 held\\n\"; id }",
      "  def lk = { v -> channel.of('J', 'S2', 'F').map { id -> tuple(id, v) } }",
      "  COVERAGE_userAsmb_WRITE(channel.of('J', 'F').mix(channel.of('S2').map(hold)).map { id ->",
      "    def c = launchDir.resolve('cov').resolve(id); def fa = c.resolve(id + '_assembly_1.fasta')",
      "    tuple([c.resolve(id + '_assembly_1_coverageStats.csv'), fa], c, id, fa, 'default') }, lk(500), lk(500), lk(1), lk(1))",
      "  def blast_in = COVERAGE_userAsmb_WRITE.out.blast_in.map { id, a, o -> tuple(id, a, o, false) }",
      "  def cov_files = COVERAGE_userAsmb_WRITE.out.cov_files")))
  st <- go()
  expect_equal(got_order(d), "J 2 while S2 held")
  expect_false(st == 0)
  expect_f_untouched(db)
  r <- expect_held_join(db)
  expect_equal(r$depth, c("10", "10 11", "10 11", "10 11"))
  fix_held_join_db(db)
  expect_equal(go(ts = "600", args = "-resume"), 0)
  expect_f_finished(db)
  expect_held_join(db)
})
