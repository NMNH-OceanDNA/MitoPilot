# Files MitoPilot writes say "contig" for an assembled sequence; the database
# and the in-memory tables keep their old names (dev/fragmented_ux/OUTPUT_RENAMES.md).

test_that("every record is named <ID>_<contig hash>", {
  expect_identical(export_seqid(c("S", "S", "T"), c("00a1", "00a2", "00a1")), c("S_00a1", "S_00a2", "T_00a1"))
  expect_identical(export_seqid(character(0), character(0)), character(0))
  expect_error(export_seqid(c("S", "T"), c("00a1", NA)), "contig hash.*: T\\..*backwards_compatibility\\(update_config = FALSE\\)")
})

test_that("written tables say contig; the table itself keeps its names", {
  d <- data.frame(ID = "S", path = 1L, scaffold = 2L, scaffolds = 3L, scaffolds_n = 3L,
                  scaffolds_ignored = 0L, paths_n = 1L, join_notes = "x")
  w <- mp_output_names(d)
  expect_identical(names(w), c("ID", "path", "contig", "contigs", "contigs_n", "contigs_ignored",
                               "paths_n", "join_notes"))
  expect_identical(names(d)[3:6], c("scaffold", "scaffolds", "scaffolds_n", "scaffolds_ignored"))
  expect_identical(unname(unlist(w[1, ])), unname(unlist(d[1, ])))
})

test_that("{contig} fills a header, and a saved {scaffold} template still does", {
  d <- data.frame(seqid = "S_00a2", ID = "S", path = 1L, scaffold = 2L, Taxon = "X")
  expect_identical(as.character(header_fill(d, "{seqid} c={contig} s={scaffold}")), "S_00a2 c=2 s=2")
  expect_false(identical(validate_fasta_header("{seqid} {contig}", d)$level, "error"))
  expect_false(identical(validate_fasta_header("{seqid} {scaffold}", d)$level, "error"))
  expect_match(as.character(hdr_preview_ui("{seqid} {contig}", d)), ">2</span>", fixed = TRUE)
  expect_match(as.character(hdr_preview_ui("{seqid} {scaffold}", d)), ">2</span>", fixed = TRUE)
  b <- export_token_groups(d, c("ID", "Taxon"), character())$Basics$tokens
  expect_true("contig" %in% b$token)
  expect_false("scaffold" %in% b$token)
  expect_identical(b$insert[b$token == "contig"], "{contig}")
  expect_identical(b$example[b$token == "contig"], "2")
  expect_false("contig" %in% names(d))
})

test_that("export clears only this sample's files under SeqIDs it no longer has, only in its own folder", {
  d <- withr::local_tempdir()
  mk <- function(id, f) {
    dir.create(file.path(d, id, "export"), recursive = TRUE, showWarnings = FALSE)
    file.create(file.path(d, id, "export", f))
    f
  }
  old <- vapply(c("S1.fasta", "S1.tbl", "S1.gff", "S1_cox1.fasta", "S1_rrn12.tbl", "S1_cox1.1.fasta",
                  "S1_s2.fasta", "S1_p1_s1.fasta", "S1_p1_s2.tbl", "S1_p2_s10_cox1.fasta", "S1_p1_c1.tbl",
                  "S1_dead.fasta", "S1_dead_cox1.tbl", "S1_ab12c.fasta"),
                mk, "", id = "S1")
  keep <- vapply(c("S1_ab12.fasta", "S1_ab12_cox1.fasta", "S1_00ff0.gff", "S1_p1_s1x.fasta", "S10.fasta",
                   "S10_dead.fasta", "S1_b.fasta", "S1_b_dead.fasta", "XS1.fasta", "XS1_dead.fasta",
                   "S1_dead.txt", "notes.txt"), mk, "", id = "S1")
  others <- list(c("S10", "S10.fasta"), c("S10", "S10_dead.fasta"), c("S1_b", "S1_b.fasta"),
                 c("S1_b", "S1_b_dead.fasta"), c("S1_dead", "S1_dead_beef.fasta"))
  for (o in others) mk(o[1], o[2])
  left <- function(id) list.files(file.path(d, id, "export"))
  export_clear_old_seqids(file.path(d, "S1", "export"), "S1", c("S1_ab12", "S1_00ff0"))
  expect_setequal(left("S1"), keep)
  for (o in others) expect_true(o[2] %in% left(o[1]))
  # an ID that itself ends like a hash or an old suffix
  mk("S1_dead", "S1_dead.fasta")
  export_clear_old_seqids(file.path(d, "S1_dead", "export"), "S1_dead", "S1_dead_beef")
  expect_identical(left("S1_dead"), "S1_dead_beef.fasta")
})

test_that("the pipeline loads a mappings file with the contig header or the old scaffold header", {
  skip_on_cran()
  skip_on_ci()
  skip_if(Sys.which("nextflow") == "", "nextflow not installed")
  d <- withr::local_tempdir()
  auto_test_db(d)
  hdr <- function(col) paste0("ID,ref_accession,", col, ",ref_start,ref_end,strand,nmatch,qcov,qstart,mapped")
  w <- file.path(d, "w", "A", "assemble", "set1")
  pub <- file.path(d, "out", "A", "assemble", c("set1", "set2"), "A_scaffold_mappings.csv")
  for (f in c(w, dirname(pub))) dir.create(f, recursive = TRUE)
  file.create(pub)
  writeLines(c(hdr("contig"), "A,NC_1,1,0,100,+,100,1,0,1"), file.path(w, "A_contig_mappings.csv"))
  writeLines(c(hdr("scaffold"), "B,NC_1,2,0,100,+,100,1,0,1"), file.path(d, "B_scaffold_mappings.csv"))
  writeLines("ID,junction,gap_index,start,end,gap_bases,size_known", file.path(d, "j.csv"))
  dir.create(file.path(d, "modules"))
  file.copy(app_sys("nextflow", "modules", c("scaffold_join_workflow.nf", "scaffold_join.nf", "blast_redo_workflow.nf")),
            file.path(d, "modules"))
  writeLines("plugins {\n id 'nf-sqldb@0.5.0'\n}", file.path(d, "nextflow.config"))
  writeLines(c(
    "params.ts = '5'", "params.publishDir = 'out'",
    "params.scaffold_join = [executor: 'local', container: null, cpus: 1, memory: 1]",
    "include { write_scaffold_mappings } from './modules/scaffold_join_workflow.nf'",
    "workflow WF1 { write_scaffold_mappings(Channel.of(",
    "  tuple('A', \"${launchDir}/w/A/assemble/set1/A_contig_mappings.csv\", \"${launchDir}/j.csv\"),",
    "  tuple('B', \"${launchDir}/B_scaffold_mappings.csv\", \"${launchDir}/j.csv\"))) }"
  ), file.path(d, "main.nf"))
  withr::with_dir(d, withr::with_envvar(c(NXF_SYNTAX_PARSER = "v1"), suppressWarnings(
    system2("nextflow", c("run", "main.nf", "-entry", "WF1"), stdout = FALSE, stderr = FALSE)
  )))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  m <- DBI::dbGetQuery(con, "SELECT ID, scaffold FROM scaffold_mappings ORDER BY ID")
  skip_if(!nrow(m) && !nzchar(Sys.getenv("MITOPILOT_NF_TESTS")), "nextflow could not run here")
  expect_identical(m$ID, c("A", "B"))
  expect_equal(m$scaffold, c(1, 2))
  # the published old-named file of that parameter set goes; another set's stays
  expect_identical(file.exists(pub), c(FALSE, TRUE))
})

test_that("each renamed download header matches its own column's screen label", {
  old <- c("scaffold", "scaffolds", "scaffolds_n", "scaffolds_ignored")
  new <- names(mp_output_names(as.data.frame(stats::setNames(as.list(old), old))))
  expect_identical(new, c("contig", "contigs", "contigs_n", "contigs_ignored"))
  # labelled columns: the header is the label's word ("Contig #" -> contig, "# Contigs" -> contigs)
  for (i in 1:2) expect_identical(gsub("[# ]", "", tolower(MP_COL_NAMES[[old[i]]])), new[i])
  # unlabelled count columns keep the labelled column's word plus their suffix
  expect_identical(new[3:4], paste0(new[2], c("_n", "_ignored")))
})

test_that("a mapping-file column named contig is kept under another name", {
  d <- data.frame(ID = "S", seqid = "S_00a2", path = 1L, scaffold = 2L, contig = "user")
  expect_identical(as.character(header_fill(d, "{seqid} {contig}")), "S_00a2 2")
  expect_match(as.character(hdr_preview_ui("{seqid} {contig}", d)), ">2</span>", fixed = TRUE)
  b <- export_token_groups(d, c("ID", "contig"), character())
  expect_identical(b$Basics$tokens$example[b$Basics$tokens$token == "contig"], "2")
  expect_false("contig" %in% b$`Your mapfile columns`$tokens$token)
  expect_identical(b$`Your mapfile columns`$tokens$insert, "{contig_mapfile}")
  expect_identical(as.character(header_fill(template_data(d), "{seqid} {contig} {contig_mapfile}")), "S_00a2 2 user")
  v <- validate_fasta_header("{seqid} {contig}", d)
  expect_identical(v$level, "warn")
  expect_match(v$message, "Use {contig_mapfile} for your column.", fixed = TRUE)
  expect_false(grepl("contig_mapfile", validate_fasta_header("{seqid} {contig}", d[names(d) != "contig"])$message))
  expect_message(w <- mp_output_names(d), "contig is written as contig_mapfile", fixed = TRUE)
  expect_identical(names(w), c("ID", "seqid", "path", "contig", "contig_mapfile"))
  expect_identical(w$contig, 2L)
  expect_identical(w$contig_mapfile, "user")
})

test_that("a mapping-file contig column equal to the contig number is still found", {
  d <- data.frame(ID = "S", seqid = "S_00a2", path = 1L, scaffold = 2L, contig = 2L)
  expect_identical(as.character(header_fill(d, "{seqid} [note={contig_mapfile}]")), "S_00a2 [note=2]")
  # converting twice, also after taking rows, changes nothing
  two <- template_data(rbind(d, transform(d, contig = 7L)))
  expect_identical(template_data(two), two)
  expect_identical(as.character(header_fill(two[2, , drop = FALSE], "{contig} {contig_mapfile}")), "2 7")
  expect_match(validate_fasta_header("{seqid} {contig}", two)$message, "Use {contig_mapfile} for your column.", fixed = TRUE)
})

test_that("a mapping file with both contig and contig_mapfile keeps both", {
  d <- data.frame(ID = "S", seqid = "S_00a2", path = 1L, scaffold = 2L, contig = "a", contig_mapfile = "b")
  expect_identical(as.character(header_fill(d, "{contig} {contig_mapfile} {contig_mapfile_1}")), "2 b a")
  expect_match(validate_fasta_header("{seqid} {contig}", d)$message, "Use {contig_mapfile_1} for your column.", fixed = TRUE)
  b <- export_token_groups(d, c("ID", "contig", "contig_mapfile"), character())$`Your mapfile columns`$tokens
  expect_setequal(b$insert, c("{contig_mapfile}", "{contig_mapfile_1}"))
  expect_message(w <- mp_output_names(d), "contig is written as contig_mapfile_1", fixed = TRUE)
  expect_identical(names(w), c("ID", "seqid", "path", "contig", "contig_mapfile_1", "contig_mapfile"))
  expect_identical(w$contig_mapfile_1, "a")
  expect_identical(w$contig_mapfile, "b")
})

# Two picked multi-method units (paths 101) and two ordinary units of one sample each
mm_fixture <- function(d, pick = "default") {
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  u <- data.frame(ID = c("s1", "s1", "s2", "s2"), path = c(101L, 101L, 1L, 1L), scaffold = c(1L, 2L, 1L, 2L))
  DBI::dbWriteTable(con, "annotations", cbind(u,
    contig = paste(u$ID, u$path, u$scaffold, sep = "."), type = "PCG", gene = "cox1", product = "cox1",
    pos1 = 100L, pos2 = 700L, length = 601L, direction = "+", start_codon = "ATG", stop_codon = "TAA",
    translation = strrep("M", 30L), anticodon = NA_character_, partial_start = 0L, partial_stop = 0L,
    notes = NA_character_, refHits = "{}", warnings = NA_character_))
  DBI::dbWriteTable(con, "assemblies", cbind(u,
    ignore = 0L, contig_hash = paste0("00a", u$scaffold), topology = "linear",
    sequence = strrep("ACGT", 300L), blast_accession = "NC_000001",
    blast_species = "Testus testus", blast_lineage = "Metazoa", blast_pident = 99, blast_qcovs = 99))
  DBI::dbWriteTable(con, "export", cbind(u, export_group = "g1", export_time_stamp = NA_integer_))
  DBI::dbWriteTable(con, "annotate", cbind(u,
    annotate_lock = 1L, topology = "linear", partial = "no", curate_opts = "default", orf_opts = "default",
    length = 1200L, structure = "", PCGCount = 1L, tRNACount = 0L, rRNACount = 0L,
    missing = NA_character_, extra = NA_character_, warnings = NA_character_))
  DBI::dbWriteTable(con, "curate_opts", data.frame(curate_opts = "default", params = "{}", linear_complete = 0L))
  DBI::dbWriteTable(con, "orf_opts", data.frame(orf_opts = "default", use_orffinder = 0L))
  DBI::dbWriteTable(con, "samples", data.frame(ID = c("s1", "s2"), Taxon = "Testus testus", genetic_code = 2L,
                                               topology = "linear", R1 = NA_character_, R2 = NA_character_))
  DBI::dbWriteTable(con, "assemble", data.frame(ID = c("s1", "s2"), assemble_lock = 1L,
    blast_accession = "NC_000001", blast_accession_auto = 0L, poor_blast_ref = "ok",
    auto_set = c("auto1", NA), auto_pick = c(pick, NA)))
}

test_that("a picked multi-method sample exports the path number users see", {
  d <- withr::local_tempdir()
  out <- file.path(d, "out")
  mm_fixture(d)
  dir.create(file.path(out, "s1", "export"), recursive = TRUE)
  file.create(file.path(out, "s1", "export", "s1_p101_s1.fasta"))
  suppressMessages(export_files(IDs = c("s1", "s2"), out_dir = out, fasta_header = "{seqid} p={path} c={contig}",
                                generateAAalignments = FALSE, gene_export = FALSE, review = FALSE))
  expect_setequal(list.files(file.path(out, "s1", "export"), "fasta$"), c("s1_00a1.fasta", "s1_00a2.fasta"))
  expect_setequal(list.files(file.path(out, "s2", "export"), "fasta$"), c("s2_00a1.fasta", "s2_00a2.fasta"))
  expect_identical(readLines(file.path(out, "s1", "export", "s1_00a2.fasta"))[1], ">s1_00a2 p=1 c=2")
  s <- utils::read.csv(list.files(out, "^sample_info_", full.names = TRUE)[1])
  expect_identical(s$seqid, c("s1_00a1", "s1_00a2", "s2_00a1", "s2_00a2"))
  expect_equal(s$path, c(1, 1, 1, 1))
  expect_false(anyDuplicated(s$seqid) > 0)
  # the Export table: database key unchanged, shown number and SeqID as in the files
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  x <- fetch_export_data(con = con, locked_only = FALSE)
  x <- x[order(x$ID, x$scaffold), ]
  expect_equal(x$path, c(101, 101, 1, 1))
  expect_identical(x$seqid, s$seqid)
  expect_equal(mp_output_names(x)$path, s$path)
  expect_match(as.character(hdr_preview_ui("{seqid} p={path}", x)), ">1</span>", fixed = TRUE)
  expect_equal(unit_path_shown(con, c("s1", "s1", "s2"), c(101L, 0L, 1L)), c(1, 0, 1))
})

test_that("an unpicked multi-method sample is not exported", {
  d <- withr::local_tempdir()
  mm_fixture(d, pick = NA)
  expect_error(suppressMessages(export_files(IDs = "s1", out_dir = file.path(d, "out"),
                                             generateAAalignments = FALSE, review = FALSE)),
               "No samples selected")
})

test_that("the Annotate table and its download show the path number users see", {
  td <- withr::local_tempdir()
  utils::write.csv(data.frame(ID = c("s1", "s2"), Taxon = "Danio rerio", R1 = "a", R2 = "b"),
                   file.path(td, "mapping.csv"), row.names = FALSE)
  suppressMessages(new_db(db_path = file.path(td, ".sqlite"), mapping_fn = file.path(td, "mapping.csv")))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(td, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
  DBI::dbExecute(con, "UPDATE assemble SET auto_set = 'auto1', auto_pick = 'default' WHERE ID = 's1'")
  DBI::dbExecute(con, "UPDATE annotate SET path = CASE ID WHEN 's1' THEN 301 ELSE 1 END, scaffold = 1")
  DBI::dbAppendTable(con, "assemblies", data.frame(
    ID = c("s1", "s2"), path = c(301L, 1L), scaffold = 1L, length_raw = 16000L, ignore = 0L))
  a <- fetch_annotate_data(session = list(userData = list(con = con, user_annot = FALSE)))
  a <- a[order(a$ID), ]
  expect_equal(a$path, c(301, 1))
  expect_equal(a$path_shown, c(1, 1))
  dl <- mp_output_names(a)
  expect_equal(dl$path, c(1, 1))
  expect_false("path_shown" %in% names(dl))
})

test_that("a sequence built in MitoPilot reads scaffold or consensus, never path 0", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con))
  DBI::dbWriteTable(con, "assemble", data.frame(ID = c("F", "P", "M"), auto_set = c(NA, NA, "a"), auto_pick = c(NA, NA, "x")))
  DBI::dbWriteTable(con, "assemblies", data.frame(
    ID = c("F", "F", "F", "P", "P", "P", "M"), path = c(0, 1, 1, 0, 1, 2, 302), scaffold = c(0, 1, 2, 0, 1, 1, 1)))
  expect_identical(unit_path_label(con, c("F", "P", "M", "F"), c(0, 0, 302, 1)), c("scaffold", "consensus", "2", "1"))
  expect_equal(unit_path_label(con, c("M", NA), c(302, NA)), c(2, NA))
  expect_identical(unit_words(con, c("F", "P", "M"), c(0, 0, 302), c(0, 0, 1)),
                   c("scaffold", "consensus", "path 2 contig 1"))
  # on screen: the word beside a sortable number; in files: the number
  d <- data.frame(ID = c("F", "M", "F"), path = c(0, 302, 1), path_shown = c(0, 2, 1))
  s <- screen_paths(con, d)
  expect_equal(s$path, c(0, 2, 1))
  expect_identical(s$.path_label, c("scaffold", "2", "1"))
  expect_equal(mp_output_names(d)$path, c(0, 2, 1))
})

test_that("a scaffold is written to files with path 0", {
  d <- withr::local_tempdir()
  out <- file.path(d, "out")
  mm_fixture(d)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  for (tb in c("assemblies", "annotations", "annotate", "export"))
    DBI::dbExecute(con, sprintf("UPDATE %s SET path = 0, scaffold = 0 WHERE ID = 's2' AND scaffold = 2", tb))
  DBI::dbExecute(con, "UPDATE assemblies SET ignore = 1 WHERE ID = 's2' AND path = 1")
  DBI::dbExecute(con, "INSERT INTO assemblies (ID, path, scaffold, ignore) VALUES ('s2', 1, 2, 1)")
  suppressMessages(export_files(IDs = c("s1", "s2"), out_dir = out, fasta_header = "{seqid} p={path} c={contig}",
                                generateAAalignments = FALSE, gene_export = FALSE, review = FALSE))
  expect_identical(readLines(file.path(out, "s2", "export", "s2_00a2.fasta"))[1], ">s2_00a2 p=0 c=0")
  s <- utils::read.csv(list.files(out, "^sample_info_", full.names = TRUE)[1])
  expect_equal(s$path[s$ID == "s2"], 0)
  expect_type(s$path, "integer")
  x <- fetch_export_data(con = con, locked_only = FALSE)
  expect_equal(mp_output_names(x)$path[x$ID == "s2" & x$path == 0], 0)
  expect_identical(screen_paths(con, x)$.path_label[x$ID == "s2" & x$path == 0], "scaffold")
})

test_that("exporting one group keeps the files another group wrote for the same sample", {
  d <- withr::local_tempdir()
  out <- file.path(d, "out")
  mm_fixture(d)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  for (tb in c("assemblies", "annotations", "annotate", "export")) {
    DBI::dbExecute(con, sprintf("CREATE TEMP TABLE x AS SELECT * FROM %s WHERE ID = 's2' AND scaffold = 2", tb))
    DBI::dbExecute(con, "UPDATE x SET scaffold = 3")
    if (tb == "assemblies") DBI::dbExecute(con, "UPDATE x SET contig_hash = '00a3'")
    DBI::dbExecute(con, sprintf("INSERT INTO %s SELECT * FROM x", tb))
    DBI::dbExecute(con, "DROP TABLE x")
  }
  DBI::dbExecute(con, "UPDATE export SET export_group = CASE scaffold WHEN 1 THEN 'x-complete' ELSE 'x-partial' END WHERE ID = 's2'")
  go <- function(g) suppressMessages(export_files(group = g, out_dir = out, generateAAalignments = FALSE, review = FALSE))
  dir <- file.path(out, "s2", "export")
  dir.create(dir, recursive = TRUE)
  # an old name, contigs that are gone, and contig 1 of the other group
  file.create(file.path(dir, c("s2_p1_s1.fasta", "s2_00a9.fasta", "s2_00a1.fasta", "s2_00a9_cox1.fasta")))
  file.create(file.path(dir, "s2.fasta"))
  go("x-partial")
  expect_false("s2.fasta" %in% list.files(dir))
  expect_true(all(c("s2_00a2.fasta", "s2_00a3.fasta") %in% list.files(dir)))
  go("x-complete")
  expect_setequal(list.files(dir, "fasta$"), c("s2_00a1.fasta", "s2_00a2.fasta", "s2_00a3.fasta"))
  go("x-partial")
  expect_setequal(list.files(dir, "fasta$"), c("s2_00a1.fasta", "s2_00a2.fasta", "s2_00a3.fasta"))
})

test_that("two export groups with one contig each of a sample do not overwrite each other", {
  d <- withr::local_tempdir()
  out <- file.path(d, "out")
  mm_fixture(d)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "UPDATE export SET export_group = 'g' || scaffold WHERE ID = 's2'")
  DBI::dbExecute(con, "UPDATE assemblies SET sequence = REPLACE(sequence, 'A', 'T') WHERE ID = 's2' AND scaffold = 2")
  go <- function(g) suppressMessages(export_files(group = g, out_dir = out, generateAAalignments = FALSE, review = FALSE))
  read <- function(h) paste(readLines(file.path(out, "s2", "export", paste0("s2_", h, ".fasta")))[-1], collapse = "")
  go("g1")
  go("g2")
  expect_setequal(list.files(file.path(out, "s2", "export")),
                  outer(c("s2_00a1", "s2_00a2"), c(".fasta", ".tbl", ".gff"), paste0))
  expect_true(grepl("A", read("00a1")))
  expect_false(grepl("A", read("00a2")))
})

test_that("a contig without a hash stops the export before the group's folder is touched", {
  d <- withr::local_tempdir()
  out <- file.path(d, "out")
  mm_fixture(d)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  f <- file.path(out, "export", "g1", "g1.fasta")
  dir.create(dirname(f), recursive = TRUE)
  file.create(f)
  go <- function() suppressMessages(export_files(group = "g1", out_dir = out, generateAAalignments = FALSE, review = FALSE))
  DBI::dbExecute(con, "UPDATE assemblies SET contig_hash = NULL WHERE ID = 's2' AND scaffold = 2")
  expect_error(go(), "s2\\..*backwards_compatibility")
  DBI::dbExecute(con, "ALTER TABLE assemblies DROP COLUMN contig_hash")
  expect_error(go(), "s1, s2\\..*backwards_compatibility")
  expect_true(file.exists(f))
})

test_that("two records with one SeqID stop the export", {
  d <- withr::local_tempdir()
  out <- file.path(d, "out")
  mm_fixture(d)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "UPDATE assemblies SET contig_hash = '00a1' WHERE ID = 's2'")
  expect_error(suppressMessages(export_files(group = "g1", out_dir = out, generateAAalignments = FALSE, review = FALSE)),
               "same SeqID: s2_00a1\\.")
  expect_false(dir.exists(file.path(out, "export", "g1")))
})

test_that("{contig_hash} and {length} are the same in the file, the preview, and the summary CSV", {
  d <- withr::local_tempdir()
  out <- file.path(d, "out")
  mm_fixture(d)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "ALTER TABLE samples ADD COLUMN contig_hash TEXT")
  DBI::dbExecute(con, "UPDATE samples SET contig_hash = 'mine'")
  tmpl <- "{seqid} h={contig_hash} len={length}"
  suppressMessages(export_files(group = "g1", out_dir = out, fasta_header = tmpl,
                                generateAAalignments = FALSE, review = FALSE))
  h <- grep("^>", readLines(file.path(out, "export", "g1", "g1.fasta")), value = TRUE)
  x <- fetch_export_data(con = con)
  expect_setequal(h, paste0(">", header_fill(x, tmpl)))
  expect_true(">s2_00a2 h=00a2 len=1200" %in% h)
  s <- utils::read.csv(file.path(out, "export", "g1", "g1_sample_info.csv"))
  expect_setequal(s$seqid, c("s1_00a1", "s1_00a2", "s2_00a1", "s2_00a2"))
  expect_setequal(s$contig_hash, c("00a1", "00a2"))
})

test_that("a failed export shows the error and never Export complete", {
  d <- withr::local_tempdir()
  mm_fixture(d)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  on.exit(DBI::dbDisconnect(con))
  shown <- character(0)
  testthat::local_mocked_bindings(mp_alert = function(title, ...) shown <<- c(shown, title))
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- con
  ms$userData$dir <- d
  ms$userData$dir_out <- file.path(d, "out")
  ms$userData$mode <- "annotate"
  for (f in c("goto_annotate", "reopen_outlier_review", "run_modal")) gargoyle::init(f, session = ms)
  shiny::testServer(export_server, args = list(id = "exp"), session = ms, {
    session$setInputs(export_group = "g1", review_outliers = FALSE, include_alignments = FALSE,
                      export_genes = FALSE, fasta_header = "{seqid} x", fasta_header_gene = "{seqid} x")
    both <- function() {
      shown <<- character(0)
      isolate({
        run_export()
        finalize_export()
      })
      shown
    }
    expect_identical(both(), rep("Export complete", 2))
    DBI::dbExecute(con, "UPDATE assemblies SET contig_hash = NULL WHERE ID = 's2'")
    expect_identical(both(), rep("Export failed", 2))
  })
})

test_that("All BLAST hits names the method of each section until a method is picked", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "DELETE FROM blast_ref_candidates")
  DBI::dbAppendTable(f$con, "blast_ref_candidates", data.frame(
    ID = "S2", path = c(101L, 201L), scaffold = 1L, rank = 1L, accession = "ACC", species = "x"))
  shown <- NULL
  local_mocked_bindings(showModal = function(ui, ...) shown <<- as.character(ui))
  open <- function() {
    blast_hits_modal(list(updating = data.frame(ID = "S2", Taxon = "x")),
                     list(ns = identity, userData = list(con = f$con)))
    shown
  }
  x <- open()
  expect_match(x, "GetOrganelle-default / Path 1 / Contig 1 (1 hit)", fixed = TRUE)
  expect_match(x, "MitoFinder-mf / Path 1 / Contig 1 (1 hit)", fixed = TRUE)
  expect_false(grepl("Path [12]01", x))
})
