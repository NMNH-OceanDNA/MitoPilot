# Join notes: the approved sentences (dev/fragmented_ux/JOIN_NOTE_WORDING.md), exact text

jn_bp <- function(n) paste0(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
jn_lay <- function(ids, gap_before, rc = FALSE, ...) {
  data.frame(scaffold = ids, order = seq_along(ids), rc = rc, gap_before = gap_before,
             include = TRUE, ..., stringsAsFactors = FALSE)
}
jn_note <- function(seqs, lay, depth = NULL, circ = character(0)) {
  j <- join_scaffolds(seqs, lay, scaffold_depth = depth)
  compose_join_note(lay, j, summarize_join_quality(j, lay), circ)
}
jn_lines <- function(note) strsplit(note, "\n", fixed = TRUE)[[1]]

test_that("A1, A9, A22: a clean overlap join", {
  set.seed(1); ov <- jn_bp(30)
  note <- jn_note(c("1" = paste0(jn_bp(50), ov), "2" = paste0(ov, jn_bp(50))),
                  jn_lay(c("1", "2"), c(NA, -30)))
  expect_identical(jn_lines(note), c(
    "Joined 2 contigs in this order: 1, 2.",
    "Between contigs 1 and 2: 30 bp overlap (100% match), merged.",
    "The scaffold has no gaps."))
})

test_that("A1 reversed, A13, A21 one gap with thousands separators", {
  set.seed(2)
  note <- jn_note(c("1" = jn_bp(500), "2" = jn_bp(500)),
                  jn_lay(c("1", "2"), c(NA, 1310), rc = c(TRUE, FALSE)))
  expect_identical(jn_lines(note), c(
    "Joined 2 contigs in this order: 1 (reversed), 2.",
    "Between contigs 1 and 2: no overlap; gap of about 1,310 bp filled with Ns.",
    paste("The scaffold has 1 gap, holding 1,310 Ns (56.7% of the scaffold).",
          "Genes that fall in a gap cannot be annotated.")))
})

test_that("A14 end to end, and A21 with several gaps", {
  set.seed(3)
  note <- jn_note(c("1" = jn_bp(500), "2" = jn_bp(500), "3" = jn_bp(400)),
                  jn_lay(c("1", "2", "3"), c(NA, 0, 600)))
  expect_identical(jn_lines(note)[2], "Between contigs 1 and 2: no overlap and no gap; joined end to end.")
  set.seed(4)
  note <- jn_note(c("1" = jn_bp(400), "2" = jn_bp(400), "3" = jn_bp(400)),
                  jn_lay(c("1", "2", "3"), c(NA, 400, 400)))
  expect_identical(utils::tail(jn_lines(note), 1), paste(
    "The scaffold has 2 gaps, holding 800 Ns in total (40.0% of the scaffold).",
    "Genes that fall in a gap cannot be annotated."))
})

test_that("A10: differing bases settled by read depth", {
  set.seed(5)
  ov <- strsplit(jn_bp(40), "")[[1]]
  ovb <- ov; ovb[10] <- if (ovb[10] == "A") "G" else "A"
  a <- paste0(jn_bp(30), paste(ov, collapse = ""))
  b <- paste0(paste(ovb, collapse = ""), jn_bp(30))
  note <- jn_note(c("1" = a, "2" = b), jn_lay(c("1", "2"), c(NA, -40)),
                  depth = list("1" = rep(10, 70), "2" = rep(50, 70)))
  expect_identical(jn_lines(note)[2], paste(
    "Between contigs 1 and 2: 40 bp overlap (98% match), merged.",
    "The contigs differed at 1 position; the base with more reads was kept."))
  cc <- function(n, i = 0L, m = 0L) list(n_mismatch = n, n_iupac = i, n_n = m)
  expect_identical(mismatch_sentence(cc(3L)),
                   "The contigs differed at 3 positions; the base with more reads was kept at each.")
  expect_identical(mismatch_sentence(cc(5L, 1L, 1L)), paste(
    "The contigs differed at 5 positions: the base with more reads was kept at 3,",
    "1 got an ambiguity code (coverage too even to choose), and 1 became N (too few reads).",
    "Check these bases near this junction."))
  expect_identical(mismatch_sentence(cc(2L, 2L)), paste(
    "The contigs differed at 2 positions: 2 got an ambiguity code (coverage too even to choose).",
    "Check these bases near this junction."))
})

test_that("A11: an overlap with an insertion names the contig whose bases were kept", {
  skip_if_not_installed("pwalign")
  set.seed(133)
  shared <- jn_bp(200)
  a <- paste0(jn_bp(300), shared)
  b <- paste0(substring(shared, 1L, 100L), "G", substring(shared, 101L), jn_bp(400))
  note <- jn_note(list(A = a, B = b), jn_lay(c("A", "B"), c(NA, -200)),
                  depth = list(A = rep(10, nchar(a)), B = rep(50, nchar(b))))
  expect_identical(jn_lines(note)[2], paste(
    "Between contigs A and B: 201 bp overlap (99% match), merged.",
    "The overlap has 1 bp of insertions or deletions between the contigs, so the bases",
    "from contig A were kept there. Check this junction in the coverage plot."))
})

test_that("A12: an expected overlap that could not be confirmed", {
  a <- strrep("A", 70); b <- paste0(strrep("T", 20), strrep("C", 50))
  note <- jn_note(c(a = a, b = b), jn_lay(c("a", "b"), c(NA, -20)))
  expect_identical(jn_lines(note)[2], paste(
    "Between contigs a and b: the GenBank reference suggests about 20 bp of overlap, but the",
    "contig ends do not match well enough to confirm it. 20 bp were trimmed from the start of",
    "contig b so the sequence is not repeated. Check this junction against the GenBank reference."))
})

test_that("A16 and owner answer 3: a contig that adds nothing is not counted", {
  set.seed(11)
  base <- jn_bp(3000)
  seqs <- list(A = substring(base, 1, 2400), B = substring(base, 2301, 2400),
               C = substring(base, 2501, 3000))
  lay <- jn_lay(c("A", "B", "C"), c(NA, -1300, 1300),
                ref_start = c(0L, 1100L, 2500L), ref_end = c(2400L, 1200L, 3000L))
  expect_identical(jn_lines(jn_note(seqs, lay)), c(
    "Joined 2 contigs in this order: A, C.",
    "Contig B adds no new sequence: all of it overlaps contig A, so it was left out.",
    "Between contigs A and C: no overlap; gap of about 100 bp filled with Ns.",
    paste("The scaffold has 1 gap, holding 100 Ns (3.3% of the scaffold).",
          "Genes that fall in a gap cannot be annotated.")))
})

test_that("A2: one contig used, with no closing gap line", {
  lay <- jn_lay("2", NA_real_)
  expect_identical(jn_lines(jn_note(c("2" = "ACGTACGT"), lay)),
                   "Only contig 2 was used, so nothing was joined.")
})

test_that("a contig dropped on an unconfirmed reference overlap is not called redundant", {
  set.seed(21)
  note <- jn_note(c("1" = jn_bp(500), "2" = jn_bp(80)), jn_lay(c("1", "2"), c(NA, -200)))
  expect_identical(jn_lines(note), c(
    "Only contig 1 was used, so nothing was joined.",
    paste("Contig 2 was left out. It maps to a region of the GenBank reference that contig 1",
          "already covers, but its sequence differs from contig 1 there.",
          "It may be a nuclear copy (NUMT), contamination, or a repeat.",
          "Look at contig 2 before trusting this scaffold.")))
})

test_that("match percentages never round to 100 with a difference, or to 0 with a match", {
  expect_identical(fmt_pct(299 / 300), "99")
  expect_identical(fmt_pct(1), "100")
  expect_identical(fmt_pct(0.001), "1")
  expect_identical(fmt_pct(0), "0")
  set.seed(22)
  ov <- strsplit(jn_bp(300), "")[[1]]
  ovb <- ov; ovb[150] <- if (ovb[150] == "A") "G" else "A"
  a <- paste0(jn_bp(100), paste(ov, collapse = ""))
  b <- paste0(paste(ovb, collapse = ""), jn_bp(100))
  note <- jn_note(c("1" = a, "2" = b), jn_lay(c("1", "2"), c(NA, -300)),
                  depth = list("1" = rep(10, 400), "2" = rep(50, 400)))
  expect_identical(jn_lines(note)[2], paste(
    "Between contigs 1 and 2: 300 bp overlap (99% match), merged.",
    "The contigs differed at 1 position; the base with more reads was kept."))
})

test_that("A3 to A8: contigs left out, with and without a reason", {
  j <- list(junctions = character(0), dropped = character(0))
  q <- list(n_gap_junctions = 0)
  lay <- data.frame(scaffold = c("1", "2", "3", "4"), include = c(TRUE, TRUE, FALSE, FALSE),
                    rc = FALSE, stringsAsFactors = FALSE)
  expect_identical(jn_lines(compose_join_note(lay, j, q))[2], "Contigs 3 and 4 were left out.")
  lay$include[4] <- TRUE
  expect_identical(jn_lines(compose_join_note(lay, j, q))[2], "Contig 3 was left out.")

  lay <- data.frame(scaffold = c("1", "2", "3", "4", "5", "6"),
                    include = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE), rc = FALSE,
                    exclude_reason = c(NA, NA, EXCLUDE_UNMAPPED, EXCLUDE_LOW_COVER,
                                       paste0(EXCLUDE_CONTAINED, "2"), EXCLUDE_COVERED),
                    qcov = c(1, 1, 0, 0.34, 0.95, 0.95), stringsAsFactors = FALSE)
  expect_identical(jn_lines(compose_join_note(lay, j, q)), c(
    "Joined 2 contigs in this order: 1, 2.",
    "Contig 3 was left out: it does not match the GenBank reference.",
    "Contig 4 was left out: only 34% of it matches the GenBank reference.",
    "Contig 5 was left out: its sequence is already contained in contig 2.",
    "Contig 6 was left out: its sequence is already covered by a longer contig.",
    "Check the BLAST hits of left-out contigs in the assembly details.",
    "The scaffold has no gaps."))
})

test_that("left-out reasons come from the automatic layout in the approved words", {
  mappings <- data.frame(
    scaffold = c("A", "B", "C", "D", "E"),
    ref_start = c(0L, 500L, 2100L, NA, 5000L), ref_end = c(2000L, 800L, 4000L, NA, 5100L),
    strand = "+", nmatch = c(1800L, 290L, 1850L, NA, 90L),
    qcov = c(0.95, 0.95, 0.95, 0, 0.2), qstart = 0L,
    mapped = c(TRUE, TRUE, TRUE, FALSE, TRUE), stringsAsFactors = FALSE)
  lay <- derive_scaffold_layout(mappings, min_qcov = 0.5)
  r <- stats::setNames(lay$exclude_reason, lay$scaffold)
  expect_identical(unname(r[c("B", "D", "E")]),
                   c("contained in contig A", "no match to the GenBank reference",
                     "too little matches the GenBank reference"))
})

test_that("a scaffold built by hand keeps the pipeline's reasons for contigs left out", {
  set.seed(6)
  ids <- as.character(1:6)
  df <- data.frame(scaffold = ids, sequence = vapply(ids, function(i) jn_bp(200), ""),
                   depth = "5", gc = "0.4", errors = "0")
  auto <- data.frame(scaffold = ids, include = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
                     exclude_reason = c(NA, NA, EXCLUDE_UNMAPPED, EXCLUDE_LOW_COVER,
                                        paste0(EXCLUDE_CONTAINED, "2"), EXCLUDE_COVERED),
                     qcov = c(1, 1, 0, 0.34, 0.95, 0.95), stringsAsFactors = FALSE)
  build <- function(inc, ...) {
    lay <- jn_lay(ids, ifelse(seq_along(ids) > 1, 50, NA))
    lay$include <- ids %in% inc
    jn_lines(assemble_from_layout(df, lay, ref_seq = NULL, ...)$note)
  }
  n <- build(c("1", "2"), auto_layout = auto)
  expect_identical(n[1], "Joined 2 contigs in this order: 1, 2.")
  expect_identical(n[2:6], c(
    "Contig 3 was left out: it does not match the GenBank reference.",
    "Contig 4 was left out: only 34% of it matches the GenBank reference.",
    "Contig 5 was left out: its sequence is already contained in contig 2.",
    "Contig 6 was left out: its sequence is already covered by a longer contig.",
    "Check the BLAST hits of left-out contigs in the assembly details."))
  # contig 2 left out by hand, 4 put back: no reason for 2, and none that rests on it
  n <- build(c("1", "4"), auto_layout = auto)
  expect_identical(n[1:3], c("Joined 2 contigs in this order: 1, 4.", "Contigs 2, 5, and 6 were left out.",
                             "Contig 3 was left out: it does not match the GenBank reference."))
  # without the automatic layout the note is as before
  expect_identical(build(c("1", "2"))[2], "Contigs 3, 4, 5, and 6 were left out.")
})

test_that("A17 to A20: circle lines", {
  skip_if_not_installed("pwalign")
  set.seed(170)
  ov <- jn_bp(60); core <- jn_bp(300)
  s <- paste0(ov, core, ov); n <- nchar(s)
  df <- data.frame(scaffold = "1", sequence = s, depth = paste(rep(5, n), collapse = " "),
                   gc = paste(rep(0.4, n), collapse = " "), errors = paste(rep(0, n), collapse = " "))
  lay <- jn_lay("1", NA_real_)
  lin <- assemble_from_layout(df, lay, circular = FALSE, ref_seq = NULL)
  expect_true(paste(
    "The scaffold's two ends overlap by 60 bp (100% match), but Circular was not ticked,",
    "so that sequence appears twice. To fix it, tick Circular and build again.") %in% jn_lines(lin$note))
  cir <- assemble_from_layout(df, lay, circular = TRUE, ref_seq = NULL)
  expect_true(paste(
    "The scaffold's two ends overlap by 60 bp (100% match), so it was closed into a circle",
    "and the repeated end was removed.") %in% jn_lines(cir$note))

  s2 <- jn_bp(400)
  df2 <- data.frame(scaffold = "1", sequence = s2, depth = paste(rep(5, 400), collapse = " "),
                    gc = paste(rep(0.4, 400), collapse = " "), errors = paste(rep(0, 400), collapse = " "))
  plain <- assemble_from_layout(df2, lay, circular = TRUE, ref_seq = NULL)
  expect_true("Marked circular as asked; the ends did not overlap, so nothing was removed." %in%
                jn_lines(plain$note))
  expect_false(any(grepl("Marked circular", assemble_from_layout(df2, lay, ref_seq = NULL)$note)))

  set.seed(172)
  ov <- jn_bp(60L); core <- jn_bp(400L)
  s3 <- paste0(ov, core, ov); n3 <- nchar(s3)
  df3 <- data.frame(scaffold = "1", sequence = s3, depth = paste(rep(5, n3), collapse = " "),
                    gc = paste(rep(0.4, n3), collapse = " "), errors = paste(rep(0, n3), collapse = " "))
  testthat::local_mocked_bindings(run_minimap2_paf = function(...) data.frame(
    scaffold = "joined", qlen = n3 - 60L, qstart = 100L, qend = 300L, strand = "+",
    ref_start = 0L, ref_end = 200L, nmatch = 200L, cigar = NA_character_))
  rot <- assemble_from_layout(df3, lay, ref_seq = paste0(core, ov))
  expect_true("The circle was turned to start where the GenBank reference starts (shifted 100 bp)." %in%
                jn_lines(rot$note))
})

test_that("B1: contigs that match different GenBank references", {
  sc <- data.frame(scaffold = c("1", "2"), blast_accession = c("NC_002081", "NC_037963"))
  expect_identical(join_declined_note(sc), paste0(
    "Not joined: the contigs match different GenBank references (NC_002081 and NC_037963), ",
    "so they were left separate.\n",
    "Check each contig's BLAST hit in the assembly details; you can still join them there."))
  sc3 <- data.frame(scaffold = c("1", "2", "3"), blast_accession = c("NC_1", "NC_2", "NC_3"))
  expect_match(join_declined_note(sc3), "(NC_1, NC_2, and NC_3)", fixed = TRUE)
})

test_that("B2 and T3: gaps that cannot be estimated name the contigs", {
  ji <- data.frame(from = c("2", "4", "5"), to = c("4", "5", "6"))
  one <- data.frame(junction = 2L, start = 10L, end = 109L, length = 100L, size_known = 0L)
  expect_identical(unsized_join_note(one, ji), paste0(
    "Not joined: the gap between contigs 4 and 5 could not be estimated, because at least one ",
    "of them does not match the GenBank reference.\n",
    "GenBank needs each gap's Ns to match its estimated length, so the contigs were left separate.\n",
    "They can be submitted as separate sequences under one BioSample, or joined without the ",
    "unmatched contig in the assembly details."))
  two <- data.frame(junction = c(1L, 2L, 2L), start = 1L, end = 2L, length = 2L, size_known = 0L)
  expect_match(unsized_join_note(two, ji), paste(
    "^Not joined: 2 gaps could not be estimated \\(between contigs 2 and 4, and between",
    "contigs 4 and 5\\), because at least one contig in each does not match the GenBank reference\\.\n"))
  expect_identical(unsized_join_note(one, ji, app = TRUE), paste(
    "The gap between contigs 4 and 5 cannot be estimated, because at least one of them does not",
    "match the GenBank reference. GenBank needs each gap's Ns to match its estimated length.",
    "Untick the unmatched contig to join the rest."))
})

test_that("B3 to B5: pipeline failure notes use the approved wording", {
  nf <- paste(readLines(app_sys("nextflow", "modules", "scaffold_join_workflow.nf"), warn = FALSE),
              collapse = "\n")
  for (s in c(
    "Joining the contigs failed: the join task stopped without reporting a result.\\n",
    "Check .command.log in the task's work folder. If it holds only a signal message, the cluster stopped the task (exit 137 means out of memory, exit 140 means the SGE time limit).\\n",
    "To retry, use Redo join in pipeline in the assembly details.",
    "'Contigs were not joined: an earlier step failed, so the join was missing '",
    "\"Check this sample's assembly notes, then run the update again.\"",
    "'Redo join did not run because it is missing '",
    "'The assembly settings may have been renamed or reassigned, '",
    "'or the output folder moved.\\nRun Assembly again for this sample.'",
    "'the saved GenBank reference'", "'a GenBank reference (none was ever chosen for this sample)'"))
    expect_true(grepl(s, nf, fixed = TRUE), info = s)
  main <- readLines(app_sys("nextflow", "main.nf"), warn = FALSE)
  for (s in c("'the coverage statistics'", "'the GenBank reference sequence'", "'the BLAST hits for each contig'"))
    expect_equal(sum(grepl(s, main, fixed = TRUE)), 2L, info = s)
})

test_that("join notes never contain ']' so the app wrapper pattern keeps working", {
  set.seed(2)
  note <- jn_note(c("1" = jn_bp(500), "2" = jn_bp(500)),
                  jn_lay(c("1", "2"), c(NA, 1310), rc = c(TRUE, FALSE)))
  expect_false(grepl("]", note, fixed = TRUE))
  boxed <- paste0("[Assembly edited: ", note, "] Kept note.")
  expect_identical(strip_edit_note(boxed), "Kept note.")
  old <- "[Assembly edited: Joined 3 scaffolds: 1(rc) -> 2 -> 3; 1310 N gap bases.] Kept."
  expect_identical(strip_edit_note(old), "Kept.")
})

test_that("Redo join is refused while a GenBank search waits or runs, not for a flag left on a finished sample", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  withr::defer(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT, assemble_switch INTEGER, blast_switch INTEGER, join_switch INTEGER,
    blast_accession TEXT, assemble_opts TEXT)")
  DBI::dbExecute(con, "CREATE TABLE assemble_opts (assemble_opts TEXT, join_scaffolds INTEGER)")
  DBI::dbExecute(con, "CREATE TABLE assemblies (ID TEXT, path INTEGER, scaffold INTEGER)")
  DBI::dbExecute(con, "INSERT INTO assemble VALUES ('S', 2, NULL, NULL, 'A.1', 'default')")
  DBI::dbExecute(con, "INSERT INTO assemble_opts VALUES ('default', 1)")
  DBI::dbExecute(con, "INSERT INTO assemblies VALUES ('S', 1, 1), ('S', 1, 2)")
  d <- withr::local_tempdir()
  dir.create(file.path(d, "S", "assemble", "default"), recursive = TRUE)
  state <- function(state, flag) {
    DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = ?, blast_switch = ?", params = list(state, flag))
    redo_join_status(con, d, "S")$state
  }
  expect_equal(state(2L, 1L), "search_queued")
  expect_equal(state(3L, 1L), "search_queued")
  expect_equal(state(4L, 2L), "search_queued")
  # the run was cut off after the search finished
  expect_false(state(2L, 2L) == "search_queued")
  expect_equal(state(2L, 2L), state(2L, NA))
  expect_equal(state(3L, 2L), state(3L, NA))
})
