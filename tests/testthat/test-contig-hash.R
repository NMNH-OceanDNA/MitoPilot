# Every contig gets a short hash that names its exported record. R (app) and
# Groovy (pipeline) must make the same one for the same sequence.

# input sequences and the hashes both languages must give, in order
hash_known <- list(
  sequence = c("ACGT", "acgt", "TTTT", "ACGT", "GATTACANNN"),
  hash = c("f1f8", "f1f8f", "2f80", "f1f8f4", "2974")
)

# One statement of a pipeline module, as written there
nf_statement <- function(module, param) {
  x <- paste(readLines(app_sys("nextflow", "modules", module), warn = FALSE), collapse = "\n")
  m <- regmatches(x, regexec(paste0("(?s)params\\.", param, " *= *'''(.*?)'''"), x, perl = TRUE))[[1]]
  expect_length(m, 2L)
  m[2]
}

hash_of <- function(con, where = "1 = 1") {
  DBI::dbGetQuery(con, paste("SELECT contig_hash FROM assemblies WHERE", where, "ORDER BY ID, path, scaffold"))[[1]]
}

hash_db <- function(env = parent.frame()) {
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(withr::local_tempdir(.local_envir = env)))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  con
}

test_that("hashes: first 4 characters of the md5, any case, lengthened on a clash", {
  expect_identical(contig_hashes(hash_known$sequence), hash_known$hash)
  expect_identical(contig_hashes("ACGT", taken = c("f1f8", "f1f8f", NA)), "f1f8f4")
  expect_identical(contig_hashes(character(0)), character(0))
})

test_that("two different sequences that share 4 characters both stay unique", {
  s <- vapply(0:1023, function(i) paste(c("A", "C", "G", "T")[(i %/% 4^(0:4)) %% 4 + 1], collapse = ""), "")
  h4 <- substr(cli::hash_md5(s), 1, 4)
  pair <- s[h4 == h4[duplicated(h4)][1]][1:2]
  h <- contig_hashes(pair)
  expect_identical(h[1], substr(cli::hash_md5(pair[1]), 1, 4))
  expect_identical(h[2], substr(cli::hash_md5(pair[2]), 1, 5))
})

test_that("the pipeline makes the same hashes, in path and contig order (Nextflow)", {
  skip_on_cran()
  skip_on_ci()
  skip_on_os("windows")
  skip_if(Sys.which("nextflow") == "", "nextflow not installed")
  d <- withr::local_tempdir()
  file.copy(app_sys("nextflow", "lib"), d, recursive = TRUE)
  writeLines("plugins {\n id 'nf-sqldb@0.5.0'\n}", file.path(d, "nextflow.config"))
  # contigs in the file in reverse order, one sequence over two lines
  s <- hash_known$sequence
  writeLines(c(">S.1.5 linear", s[5], ">S.2.1 linear", s[1], ">S.1.4 linear", "AC", "GT", ">S.1.3 linear", s[3],
               ">S.1.2 linear", s[2], ">S.1.1 linear", s[1]), file.path(d, "S_assembly_1.fasta"))
  writeLines(c(
    "workflow {",
    "  def rows = SampleRows.contigs('S', file(\"${launchDir}/S_assembly_1.fasta\"), 5, '7')",
    "  file(\"${launchDir}/out.txt\").text = rows.collect { r -> [r[1], r[2], r[8], r[9], r.size()].join(' ') }.join('\\n') + '\\n'",
    "}"), file.path(d, "main.nf"))
  withr::with_dir(d, withr::with_envvar(c(NXF_SYNTAX_PARSER = "v1"), suppressWarnings(
    system2("nextflow", c("run", "main.nf"), stdout = FALSE, stderr = FALSE))))
  f <- file.path(d, "out.txt")
  skip_if(!file.exists(f) && !nzchar(Sys.getenv("MITOPILOT_NF_TESTS")), "nextflow could not run here")
  # contig 1 of path 2 holds the sequence of contig 1 of path 1, and gets the same hash
  expect_identical(readLines(f), paste(c(1, 2, 1, 1, 1, 1), c(5, 1, 4:1), c(0, 1, 1, 1, 1, 1),
                                       c(hash_known$hash[5], "f1f8", rev(hash_known$hash[1:4])), 10))
})

test_that("assembling again takes the hash of the new sequence, in both project types", {
  for (m in c("assemble_workflow.nf", "coverage_userAsmb_workflow.nf")) {
    con <- hash_db()
    sql <- nf_statement(m, "sqlWriteAssemblies")
    save <- function(s, ts) {
      DBI::dbExecute(con, sql, params = list("S1", 1L, 1L, nchar(s), nchar(s), "linear", ts, s, 0L, contig_hashes(s)))
    }
    save("ACGT", 1L)
    expect_identical(hash_of(con), "f1f8")
    # stored sequence rotated since, the assembler gives the same contig again
    DBI::dbExecute(con, "UPDATE assemblies SET sequence = 'GTAC'")
    save("ACGT", 2L)
    expect_identical(hash_of(con), "f1f8")
    save("TTTT", 3L)
    expect_identical(hash_of(con), "2f80")
  }
})

test_that("every statement that adds an assembled contig sets its hash", {
  f <- list.files(app_sys("nextflow", "modules"), "\\.nf$", full.names = TRUE)
  x <- unlist(lapply(f, function(p) {
    s <- paste(readLines(p, warn = FALSE), collapse = "\n")
    regmatches(s, gregexpr("INTO assemblies\\s*\\([^)]*\\)", s))[[1]]
  }))
  # the one without writes BLAST hits onto rows that are already there
  expect_length(x, 4L)
  expect_length(grep("contig_hash", x), 3L)
  expect_match(x[!grepl("contig_hash", x)], "(blast_accession, blast_species,", fixed = TRUE)
})

test_that("annotation and app edits change the sequence, never the hash", {
  # the pipeline's own statement (validate.nf)
  x <- readLines(app_sys("nextflow", "modules", "validate.nf"), warn = FALSE)
  i <- grep('"UPDATE assemblies SET sequence', x, fixed = TRUE)
  expect_length(i, 1L)
  sql <- paste(gsub('^[^"]*"|"[^"]*$', "", x[i:(i + 1)]), collapse = "")
  con <- hash_db()
  DBI::dbAppendTable(con, "assemblies", data.frame(ID = "S1", path = 1L, scaffold = 1L, sequence = "ACGT",
                                                   ignore = 0L, contig_hash = "f1f8"))
  DBI::dbExecute(con, sql, params = list("GTAC", 4L, "", "", "", 5L, "S1", 1L, 1L))
  a <- DBI::dbGetQuery(con, "SELECT sequence, contig_hash FROM assemblies")
  expect_identical(c(a$sequence, a$contig_hash), c("GTAC", "f1f8"))

  # Rotate and Restore in the app
  set.seed(3)
  s <- paste(sample(c("A", "C", "G", "T"), 60, TRUE), collapse = "")
  per <- paste(1:60, collapse = " ")
  DBI::dbExecute(con, "UPDATE assemblies SET sequence = ?, length = 60, topology = 'circular', depth = ?",
                 params = list(s, per))
  DBI::dbExecute(con, "UPDATE annotate SET path = 1, scaffold = 1, length = 60, topology = 'circular'")
  DBI::dbAppendTable(con, "annotations", data.frame(ID = "S1", path = 1L, scaffold = 1L, gene = "cox1", type = "PCG",
                                                    pos1 = 11L, pos2 = 30L, direction = "+", time_stamp = 1L))
  dir <- withr::local_tempdir()
  reorient_assembly_unit(con, "S1", 1, 1, dir, "cox1", 11)
  expect_false(DBI::dbGetQuery(con, "SELECT sequence FROM assemblies")[[1]] == s)
  expect_identical(hash_of(con), "f1f8")
  restore_assembly_unit(con, "S1", 1, 1, dir)
  expect_identical(DBI::dbGetQuery(con, "SELECT sequence FROM assemblies")[[1]], s)
  expect_identical(hash_of(con), "f1f8")
})

test_that("undoing a pick saved before the upgrade fills the hashes", {
  f <- auto_pick_db(withr::local_tempdir())
  withr::defer(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "UPDATE assemblies SET contig_hash = NULL")
  auto_pick_candidate(f$con, f$out, "S2", "mf")
  auto_unpick(f$con, "S2")
  expect_identical(hash_of(f$con, "ID = 'S2'"), c("f1f8", "f1f8", "f1f8", "f1f8f"))
})

test_that("a picked result keeps the hash it has when assembled alone", {
  f <- auto_pick_db(withr::local_tempdir())
  withr::defer(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "UPDATE assemblies SET sequence = 'TTTTGGGG' WHERE path = 201 AND scaffold = 2")
  # an ignored contig of the same path still counts
  DBI::dbExecute(f$con, "INSERT INTO assemblies (ID, path, scaffold, sequence, ignore) VALUES ('S2', 201, 3, 'ACGT', 1)")
  DBI::dbExecute(f$con, "UPDATE assemblies SET contig_hash = NULL")
  fill_contig_hashes(f$con)
  auto_pick_candidate(f$con, f$out, "S2", "mf")
  a <- DBI::dbGetQuery(f$con, "SELECT sequence, contig_hash FROM assemblies WHERE ID = 'S2' ORDER BY scaffold")
  expect_identical(a$contig_hash, contig_hashes(a$sequence))
  expect_identical(nchar(a$contig_hash), c(4L, 4L, 5L))
})

# The hash shows only where one row is one contig
test_that("the Assemble tables, one row per sample, have no contig hash", {
  con <- hash_db()
  DBI::dbAppendTable(con, "assemblies", data.frame(ID = "S1", path = 1L, scaffold = 1L, length = 10L,
                                                   ignore = 0L, contig_hash = "aaaa"))
  expect_false("contig_hash" %in% names(fetch_assemble_data(session = list(userData = list(con = con)))))
  d <- withr::local_tempdir()
  m <- file.path(d, "mapping.csv")
  utils::write.csv(data.frame(ID = "S1", Taxon = "Danio rerio", Assembly = "a.fasta", Topology = "linear"), m,
                   row.names = FALSE)
  suppressWarnings(new_db_userAsmb(db_path = file.path(d, ".sqlite"), mapping_fn = m, no_raw_data = TRUE))
  con2 <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con2))
  expect_true("contig_hash" %in% DBI::dbListFields(con2, "assemblies"))
  expect_false(any(grepl("contig_hash", schema_gaps(con2))))
  expect_false("contig_hash" %in% names(fetch_assemble_data_userAsmb(session = list(userData = list(con = con2)))))
  DBI::dbExecute(con2, "ALTER TABLE assemblies DROP COLUMN contig_hash")
  expect_true(any(grepl("contig_hash", schema_gaps(con2))))
})

test_that("Annotate leaves the hash of a multi-method sample blank until a result is picked", {
  f <- auto_pick_db(withr::local_tempdir())
  withr::defer(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "UPDATE assemblies SET ignore = 1 WHERE path = 102 OR scaffold = 2")
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 1")
  get <- function() {
    a <- fetch_annotate_data(session = list(userData = list(con = f$con, user_annot = FALSE)))
    split(a$contig_hash, a$ID)
  }
  expect_identical(get(), list(S1 = "f1f8", S2 = NA_character_))
  auto_pick_candidate(f$con, f$out, "S2", "mf", allow_locked = TRUE)
  expect_identical(get(), list(S1 = "f1f8", S2 = hash_of(f$con, "ID = 'S2' AND ignore = 0")))
})

test_that("Annotate, Export, and the database CSV give each contig its own hash; the group does not matter", {
  d <- withr::local_tempdir()
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(d))
  withr::defer(DBI::dbDisconnect(con))
  DBI::dbAppendTable(con, "assemblies", data.frame(
    ID = "S1", path = 1L, scaffold = 1:2, length = 10L, length_raw = 10L, ignore = 0L, sequence = "ACGT",
    topology = "linear", contig_hash = c("aaaa", "bbbb")))
  DBI::dbExecute(con, "DELETE FROM annotate")
  DBI::dbAppendTable(con, "annotate", data.frame(
    ID = "S1", path = 1L, scaffold = 1:2, annotate_switch = 2L, annotate_lock = 1L, annotate_opts = "default",
    curate_opts = "default", orf_opts = "default", time_stamp = 1L))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
  a <- fetch_annotate_data(session = list(userData = list(con = con, user_annot = FALSE)))
  expect_identical(a$contig_hash[order(a$scaffold)], c("aaaa", "bbbb"))
  ids <- function() {
    x <- fetch_export_data(con = con)
    expect_identical(x$contig_hash[order(x$scaffold)], c("aaaa", "bbbb"))
    x$seqid[order(x$scaffold)]
  }
  expect_identical(ids(), c("S1_aaaa", "S1_bbbb"))
  DBI::dbExecute(con, "DELETE FROM export")
  DBI::dbAppendTable(con, "export", data.frame(ID = "S1", path = 1L, scaffold = 1:2, export_group = c("g", "h")))
  expect_identical(ids(), c("S1_aaaa", "S1_bbbb"))
  DBI::dbExecute(con, "UPDATE export SET export_group = 'g'")
  expect_identical(ids(), c("S1_aaaa", "S1_bbbb"))
  suppressMessages(export_db_to_csv(d))
  csv <- utils::read.csv(list.files(file.path(d, "db_csv_export"), full.names = TRUE))
  expect_identical(csv$contig_hash[order(csv$contig)], c("aaaa", "bbbb"))
  # a mapping file column of that name, in a project made before it was refused
  DBI::dbExecute(con, "ALTER TABLE samples ADD COLUMN contig_hash TEXT")
  DBI::dbExecute(con, "UPDATE samples SET contig_hash = 'mine'")
  expect_identical(ids(), c("S1_aaaa", "S1_bbbb"))
  unlink(file.path(d, "db_csv_export"), recursive = TRUE)
  suppressMessages(export_db_to_csv(d))
  csv <- utils::read.csv(list.files(file.path(d, "db_csv_export"), full.names = TRUE))
  expect_identical(csv$contig_hash[order(csv$contig)], c("aaaa", "bbbb"))
  expect_false(any(grepl("contig_hash.", names(csv), fixed = TRUE)))
  # a project not upgraded yet still opens the table
  DBI::dbExecute(con, "ALTER TABLE assemblies DROP COLUMN contig_hash")
  expect_true(all(is.na(fetch_export_data(con = con)$seqid)))
})

test_that("a mapping file cannot have a column named contig_hash", {
  iss <- check_mapping(data.frame(ID = "s1", Taxon = "x", R1 = "a", R2 = "b", contig_hash = "1"))
  expect_match(paste(iss$errors, collapse = " "), "reserved names.*contig_hash")
})
