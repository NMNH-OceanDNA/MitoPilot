# Files MitoPilot writes say "contig" for an assembled sequence; the database
# and the in-memory tables keep their old names (dev/fragmented_ux/OUTPUT_RENAMES.md).

test_that("a sample with several records gets _p<path>_c<contig> IDs", {
  expect_identical(export_seqid("S", 1, 2, 3), "S_p1_c2")
  expect_identical(
    export_seqid(c("S", "S", "T"), c(1L, 1L, 1L), c(1L, 2L, 1L), c(2L, 2L, 1L)),
    c("S_p1_c1", "S_p1_c2", "T")
  )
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
  d <- data.frame(seqid = "S_p1_c2", ID = "S", path = 1L, scaffold = 2L, Taxon = "X")
  expect_identical(as.character(header_fill(d, "{seqid} c={contig} s={scaffold}")), "S_p1_c2 c=2 s=2")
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

test_that("export clears only this sample's old _s files, only in its own folder", {
  d <- withr::local_tempdir()
  mk <- function(id, f) {
    dir.create(file.path(d, id, "export"), recursive = TRUE, showWarnings = FALSE)
    file.create(file.path(d, id, "export", f))
    f
  }
  old <- vapply(c("S1_p1_s1.fasta", "S1_p1_s2.tbl", "S1_p1_s1.gff", "S1_p2_s10_cox1.fasta"),
                mk, "", id = "S1")
  keep <- vapply(c("S1.fasta", "S1_p1_c1.fasta", "S1_p1_s1x.fasta", "S10_p1_s1.fasta",
                   "XS1_p1_s1.fasta", "notes.txt"), mk, "", id = "S1")
  # a sample whose own ID ends like an old suffix, and another sample
  own <- mk("S1_p1_s1", "S1_p1_s1.fasta")
  own_old <- mk("S1_p1_s1", "S1_p1_s1_p1_s2.fasta")
  other <- mk("S2", "S2_p1_s1.fasta")
  other_s1 <- mk("S2", "S1_p1_s1.fasta")
  export_clear_old_seqids(file.path(d, "S1", "export"), "S1")
  expect_false(any(file.exists(file.path(d, "S1", "export", old))))
  expect_true(all(file.exists(file.path(d, "S1", "export", keep))))
  expect_true(file.exists(file.path(d, "S1_p1_s1", "export", own)))
  expect_true(file.exists(file.path(d, "S1_p1_s1", "export", own_old)))
  expect_true(all(file.exists(file.path(d, "S2", "export", c(other, other_s1)))))
  export_clear_old_seqids(file.path(d, "S1_p1_s1", "export"), "S1_p1_s1")
  expect_true(file.exists(file.path(d, "S1_p1_s1", "export", own)))
  expect_false(file.exists(file.path(d, "S1_p1_s1", "export", own_old)))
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
  file.copy(app_sys("nextflow", "modules", c("scaffold_join_workflow.nf", "scaffold_join.nf")),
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

test_that("a mapping-file column named contig neither shadows the token nor doubles the header", {
  d <- data.frame(ID = "S", seqid = "S_p1_c2", path = 1L, scaffold = 2L, contig = "user")
  expect_identical(as.character(header_fill(d, "{seqid} {contig}")), "S_p1_c2 2")
  expect_match(as.character(hdr_preview_ui("{seqid} {contig}", d)), ">2</span>", fixed = TRUE)
  b <- export_token_groups(d, c("ID", "contig"), character())
  expect_identical(b$Basics$tokens$example[b$Basics$tokens$token == "contig"], "2")
  expect_false("contig" %in% b$`Your mapfile columns`$tokens$token)
  w <- mp_output_names(d)
  expect_identical(names(w), c("ID", "seqid", "path", "contig"))
  expect_identical(w$contig, 2L)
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
    ignore = 0L, topology = "linear", sequence = strrep("ACGT", 300L), blast_accession = "NC_000001",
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
  expect_setequal(list.files(file.path(out, "s1", "export"), "fasta$"), c("s1_p1_c1.fasta", "s1_p1_c2.fasta"))
  expect_setequal(list.files(file.path(out, "s2", "export"), "fasta$"), c("s2_p1_c1.fasta", "s2_p1_c2.fasta"))
  expect_identical(readLines(file.path(out, "s1", "export", "s1_p1_c2.fasta"))[1], ">s1_p1_c2 p=1 c=2")
  s <- utils::read.csv(list.files(out, "^sample_info_", full.names = TRUE)[1])
  expect_identical(s$seqid, c("s1_p1_c1", "s1_p1_c2", "s2_p1_c1", "s2_p1_c2"))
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
