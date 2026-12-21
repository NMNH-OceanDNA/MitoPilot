ann_rows <- function(id, path, scaffold = 1L, genes, trans = NA_character_, types = "PCG", notes = NA_character_) {
  n <- length(genes)
  data.frame(ID = id, path = path, scaffold = scaffold, type = rep(types, length.out = n), gene = genes,
             pos1 = seq_len(n) * 100L, pos2 = seq_len(n) * 100L + 50L, direction = "+", codon_start = 1L,
             translation = rep(trans, length.out = n), notes = rep(notes, length.out = n), edited = 0L)
}
ann_reset <- function(con, ...) {
  DBI::dbExecute(con, "DELETE FROM annotations")
  for (a in list(...)) DBI::dbAppendTable(con, "annotations", a)
}

test_that("annot summary counts, status, missing and warnings per method", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  ann_reset(con,
    ann_rows("S", 101L, genes = c("COX1", "ND1", "trnA", "rrnL"), types = c("PCG", "PCG", "tRNA", "rRNA"),
             trans = c("MKLS", "MKLS", NA, NA)),
    ann_rows("S", 201L, genes = c("COX1", "trnA"), types = c("PCG", "tRNA"), trans = c("MKLS", NA)))
  DBI::dbExecute(con, "UPDATE annotate SET missing = 'ND1;ND2', extra = 'ORF1', warnings = 2 WHERE path = 201")
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 3 WHERE path = 301")
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 4 WHERE path = 401")
  s <- auto_annot_summary(con, "S")
  expect_equal(s$set, c("m1", "m2", "m3"))
  expect_equal(s$status, c("done", "done", "failed"))
  expect_equal(s$path, c(101L, 201L, 301L))
  expect_equal(s[s$set == "m1", c("pcg", "trna", "rrna")], data.frame(pcg = 2L, trna = 1L, rrna = 1L), ignore_attr = TRUE)
  m2 <- s[s$set == "m2", ]
  expect_equal(c(m2$missing, m2$extra, m2$n_missing, m2$n_extra, m2$n_warn), c("ND1;ND2", "ORF1", "2", "1", "2"))
  expect_equal(s$n_missing[1], 0L)
  expect_equal(s$n_stops[1], 0L)
})

test_that("annot summary: waiting status, stale and ignored units skipped", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 1 WHERE path = 201")
  DBI::dbAppendTable(con, "annotate", data.frame(ID = "S", path = 1L, scaffold = 1L, annotate_switch = 2L))
  DBI::dbExecute(con, "UPDATE assemblies SET ignore = 1 WHERE path = 101")
  s <- auto_annot_summary(con, "S")
  expect_equal(s$set, "m2")
  expect_equal(s$status, "waiting")
})

test_that("internal stops follow internal_stop_records: any * counts, NA translation is not a stop", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  ann_reset(con,
    ann_rows("S", 101L, genes = c("COX1", "ND1"), trans = c("MK*LS*", "MK*LS")),
    ann_rows("S", 201L, genes = c("COX1", "ND1"), trans = c("MKLS", NA)),
    ann_rows("S", 301L, genes = c("COX1", "ND1"), trans = NA_character_))
  s <- auto_annot_summary(con, "S")
  expect_equal(s$n_stops, c(3L, 0L, NA))
  expect_equal(s$stop_genes, c("COX1, ND1", "", ""))
})

test_that("a joined two-part gene is one PCG and is judged on the spliced protein", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE assemblies SET sequence = 'TAACCCGGGAAA'")
  j <- ann_rows("S", 101L, genes = c("ND1", "ND1"), trans = c("", "PG"), notes = "JOIN: mode=exon group=1")
  j$pos1 <- c(1L, 3L); j$pos2 <- c(2L, 6L)
  ann_reset(con, j, ann_rows("S", 101L, genes = "COX1", trans = "MKLS"))
  s <- auto_annot_summary(con, "S")
  expect_equal(s$pcg, 2L)
  expect_equal(s$n_stops, 1L)
  expect_equal(s$stop_genes, "ND1")
})

test_that("auto_candidates_summary(annotated = TRUE) adds the annotation columns and ranks with them", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE annotate SET missing = 'ND1' WHERE path = 101")
  s0 <- auto_candidates_summary(con, "S")
  expect_false("n_missing" %in% names(s0))
  s <- auto_candidates_summary(con, "S", annotated = TRUE)
  expect_true(all(c("n_missing", "n_stops", "n_warn") %in% names(s)))
  expect_false(s$suggested[s$set == "m1"])
  expect_true(s$suggested[s$set == "m2"])
})

test_that("a gene split in parts is spliced when the curation rule says intron", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE assemblies SET sequence = 'TAACCCGGGAAA'")
  j <- ann_rows("S", 101L, genes = c("ND1", "ND1"), trans = c("", "PG"))
  j$pos1 <- c(1L, 3L); j$pos2 <- c(2L, 6L)
  ann_reset(con, j)
  expect_equal(auto_annot_summary(con, "S")$n_stops, 0L)
  p <- DBI::dbGetQuery(con, "SELECT params FROM curate_opts WHERE curate_opts = 'default'")$params
  expect_true(grepl("\"rules\":{", p, fixed = TRUE))
  DBI::dbExecute(con, "UPDATE curate_opts SET params = ? WHERE curate_opts = 'default'",
                 params = list(sub("\"rules\":{", "\"rules\":{\"ND1\":{\"intron\":[true]},", p, fixed = TRUE)))
  s <- auto_annot_summary(con, "S")
  expect_equal(s$n_stops, 1L)
  expect_equal(s$stop_genes, "ND1")
})

gl_ann <- function() data.frame(
  gene = c("COX1", "rrnL", "trnA", "ND6", "CYTB"), type = c("PCG", "rRNA", "tRNA", "PCG", "PCG"),
  pos1 = c(10L, 200L, 400L, 600L, 950L), pos2 = c(100L, 300L, 460L, 500L, 50L),
  direction = c("+", "+", "+", "-", "+"), stringsAsFactors = FALSE)

test_that("gene lane: one entry per gene with its type, a <= b, wrap gives two, bad from stop genes", {
  a <- gl_ann()
  a$pos1[4] <- 500L; a$pos2[4] <- 600L
  g <- auto_gene_lane(a[1:3, ], identity, 1000L)
  expect_length(g, 3)
  expect_equal(vapply(g, `[[`, "", "type"), c("PCG", "rRNA", "tRNA"))
  expect_equal(vapply(g, `[[`, "", "name"), c("COX1", "rrnL", "trnA"))
  expect_equal(c(g[[1]]$a, g[[1]]$b), c(10L, 100L))
  m <- auto_gene_lane(a[4, ], identity, 1000L)
  expect_equal(c(m[[1]]$a, m[[1]]$b), c(500L, 600L))
  rv <- auto_gene_lane(a[4, ], function(p) 1001L - p, 1000L)
  expect_true(rv[[1]]$a <= rv[[1]]$b)
  expect_equal(c(rv[[1]]$a, rv[[1]]$b), c(401L, 501L))
  w <- auto_gene_lane(a[5, ], identity, 1000L)
  expect_length(w, 2)
  expect_equal(sum(vapply(w, function(z) z$b - z$a + 1L, 1L)), 101L)
  expect_equal(w[[1]]$len, 101L)
  b <- auto_gene_lane(a, identity, 1000L, bad = a$gene == "ND6")
  expect_equal(vapply(b, `[[`, NA, "bad"), c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE))
  # arrow direction on screen: strand, turned round where the row runs backwards
  expect_equal(vapply(g, `[[`, "", "dir"), c("+", "+", "+"))
  expect_equal(m[[1]]$dir, "-")
  expect_equal(rv[[1]]$dir, "+")
  expect_equal(auto_gene_lane(a[1, ], function(p) 1001L - p, 1000L)[[1]]$dir, "-")
})

test_that("gene lane: a gene over the origin stays whole where the viewer shows the origin unbroken", {
  a <- gl_ann()[5, ]
  # circular contig of 1000 shown from position 901
  g <- auto_gene_lane(a, function(p) (p - 901L) %% 1000L + 1L, 1000L)
  expect_length(g, 1)
  expect_equal(c(g[[1]]$a, g[[1]]$b), c(50L, 150L))
  expect_length(auto_gene_lane(a, function(p) rep(NA_integer_, length(p)), 1000L), 0)
})

gene_payload_db <- function(con) {
  s <- strrep("ACGT", 1500)
  DBI::dbExecute(con, "UPDATE assemblies SET sequence = ?, length = 6000", params = list(s))
  DBI::dbExecute(con, "UPDATE annotations SET type = CASE gene WHEN 'rrnL' THEN 'rRNA' ELSE 'PCG' END,
                       translation = CASE gene WHEN 'ND1' THEN 'MK*L' ELSE 'MKL' END")
  DBI::dbExecute(con, "INSERT INTO auto_cross VALUES ('S', 101, 1, 201, 1, 1, 6000, 6000, 1, 6000, 1, 6000, '+',
                       6000, ':6000', NULL)")
  if (!DBI::dbExistsTable(con, "blast_ref_sequences")) {
    DBI::dbExecute(con, "CREATE TABLE blast_ref_sequences (accession TEXT, sequence TEXT)")
  }
  DBI::dbExecute(con, "INSERT INTO blast_ref_sequences (accession, sequence) VALUES ('R1', ?)", params = list(s))
  DBI::dbExecute(con, "INSERT INTO blast_ref_alignment (ID, path, scaffold, accession, aligned_sample, aligned_ref,
                       rotation, ref_length, strand, sample_rotation) VALUES
                       ('S', 101, 1, 'R1', ?, ?, 0, 6000, '+', 0), ('S', 201, 1, 'R1', ?, ?, 0, 6000, '+', 0)",
                 params = list(s, s, s, s))
  con
}

test_that("payload rows carry genes only in annotated mode, never for a stale or reference row", {
  con <- gene_payload_db(auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE))
  sh <- data.frame(set = c("m1", "m2"), path = c(101L, 201L), scaffold = 1L)
  p0 <- auto_cross_payload(con, "S", sh)
  expect_false(any(vapply(p0$rows, function(r) "genes" %in% names(r), NA)))
  p <- auto_cross_payload(con, "S", sh, annotated = TRUE)
  g <- p$rows[[1]]$genes
  expect_equal(vapply(g, `[[`, "", "name"), c("COX1", "ND1", "rrnL"))
  expect_equal(vapply(g, `[[`, "", "type"), c("PCG", "PCG", "rRNA"))
  expect_equal(vapply(g, `[[`, NA, "bad"), c(FALSE, TRUE, FALSE))
  expect_equal(c(g[[1]]$a, g[[1]]$b), c(1L, 1500L))
  expect_length(p$rows[[2]]$genes, 3)
  r0 <- auto_ref_payload(con, "S", sh, "R1")
  expect_false(any(vapply(r0$rows, function(r) "genes" %in% names(r), NA)))
  r <- auto_ref_payload(con, "S", sh, "R1", annotated = TRUE)
  expect_null(r$rows[[1]]$genes)
  expect_equal(vapply(r$rows[[2]]$genes, `[[`, 1L, "b"), c(1500L, 3000L, 5000L))
  DBI::dbExecute(con, "UPDATE assemblies SET time_stamp = CASE path WHEN 201 THEN 200 ELSE 100 END")
  DBI::dbExecute(con, "UPDATE auto_cross SET time_stamp = 100")
  ps <- auto_cross_payload(con, "S", sh, annotated = TRUE)
  expect_equal(ps$rows[[2]]$note, "comparison not available until the sample is run again")
  expect_null(ps$rows[[2]]$genes)
})

test_that("Genes button only when asked for", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "INSERT INTO auto_cross VALUES ('S', 101, 1, 201, 1, 1, 4, 4, 1, 4, 1, 4, '+', 4, ':4', NULL)")
  s <- auto_candidates_summary(con, "S", annotated = TRUE)
  ns <- shiny::NS("x")
  for (f in list(auto_cross_ui, auto_ref_ui)) {
    expect_false(grepl("data-mpcross=\"genes\"", as.character(f(ns, attr(s, "units"), s))))
    expect_match(as.character(f(ns, attr(s, "units"), s, genes = TRUE)), "data-mpcross=\"genes\"")
  }
})

gene_row <- function(key, len) list(key = key, aligned = strrep("A", len), start = 1L, dir = 1L, length = len, placed = TRUE)

test_that("only the copy with the internal stop is marked, not other copies of the same gene", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE assemblies SET sequence = ?", params = list(strrep("ACGT", 1500)))
  c2 <- ann_rows("S", 101L, genes = c("COX1", "COX1", "trnA", "trnA"), types = c("PCG", "PCG", "tRNA", "tRNA"),
                 trans = c("MKL", "MK*L", NA, NA))
  ann_reset(con, c2)
  g <- auto_rows_genes(con, "S", list(gene_row("101.1", 6000L)))[[1]]$genes
  expect_equal(vapply(g, `[[`, "", "name"), c("COX1", "COX1", "trnA", "trnA"))
  expect_equal(vapply(g, `[[`, NA, "bad"), c(FALSE, TRUE, FALSE, FALSE))
  expect_equal(auto_annot_summary(con, "S")$stop_genes, "COX1")
})

test_that("a joined gene with a stop is marked in all its parts, another copy is not", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE assemblies SET sequence = 'TAACCCGGGAAA'")
  j <- ann_rows("S", 101L, genes = c("ND1", "ND1"), trans = c("", "PG"), notes = "JOIN: mode=exon group=1")
  j$pos1 <- c(1L, 3L); j$pos2 <- c(2L, 6L)
  o <- ann_rows("S", 101L, genes = "ND1", trans = "MKL")
  o$pos1 <- 8L; o$pos2 <- 10L
  ann_reset(con, j, o)
  g <- auto_rows_genes(con, "S", list(gene_row("101.1", 12L)))[[1]]$genes
  expect_equal(vapply(g, `[[`, 1L, "a"), c(1L, 3L, 8L))
  expect_equal(vapply(g, `[[`, NA, "bad"), c(TRUE, TRUE, FALSE))
})

test_that("a row the line-up could not place gets no genes", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  gene_payload_db(con)
  p <- auto_cross_payload(con, "S", data.frame(set = c("m1", "m2", "m3"), path = c(101L, 201L, 301L), scaffold = 1L),
                          annotated = TRUE)
  expect_false(p$rows[[3]]$placed)
  expect_null(p$rows[[3]]$note)
  expect_null(p$rows[[3]]$genes)
  expect_length(p$rows[[1]]$genes, 3)
})

gt_rows <- function(set, genes, len = 100L, types = "PCG", dir = "+", start = "ATG", stop = "TAA",
                    trans = NA_character_, notes = NA_character_, warn = NA_character_, pos1 = NULL) {
  n <- length(genes)
  len <- rep(as.integer(len), length.out = n)
  p1 <- as.integer(pos1 %||% (cumsum(c(1L, len[-n] + 10L))))
  r <- function(x) rep(x, length.out = n)
  data.frame(set = set, ID = "S", path = 101L, scaffold = 1L, type = r(types), gene = genes, pos1 = p1,
             pos2 = p1 + len - 1L, length = len, direction = r(dir), start_codon = r(start), stop_codon = r(stop),
             translation = r(trans), notes = r(notes), warnings = r(warn), stringsAsFactors = FALSE)
}
gt_sets <- c("m1", "m2", "m3")
gt_genes <- c("COX1", "ND1", "rrnL", "trnA")
gt_types <- c("PCG", "PCG", "rRNA", "tRNA")
gt_lens <- c(1551L, 975L, 1682L, 69L)
gt_three <- function(f = function(set, a) a) {
  do.call(rbind, lapply(gt_sets, function(s) f(s, gt_rows(s, gt_genes, gt_lens, gt_types))))
}

test_that("gene table: identical genes do not differ, even far apart on the contigs", {
  a <- gt_three(function(s, a) {
    if (s == "m2") a$pos1 <- a$pos1 + 5000L
    if (s == "m3") a <- a[4:1, ]
    a
  })
  t <- auto_gene_table(a, gt_sets)
  expect_equal(t$gene, gt_genes)
  expect_equal(t$type, gt_types)
  expect_false(any(t$differs))
  expect_equal(t$m1, c("1551 bp", "975 bp", "1682 bp", "69 bp"))
  expect_equal(t$m2, t$m1)
  expect_true(all(t$m3__cls == ""))
  expect_equal(names(t$detail[[1]]), c("set", "copy", "part", "pos1", "pos2", "length", "direction", "start_codon",
                                       "stop_codon", "warnings", "translation", "path", "scaffold"))
  expect_equal(t$detail[[1]]$set, gt_sets)
  expect_equal(auto_gene_table(a, c("m3", "m1", "m2"))$detail[[1]]$set, c("m3", "m1", "m2"))
})

test_that("gene table: a gene absent from one set, row order from the first set then the next", {
  a <- gt_three(function(s, a) {
    if (s == "m3") a <- a[a$gene != "trnA", ]
    if (s == "m2") a <- rbind(a, gt_rows("m2", "ND5", 1839L, pos1 = 9000L))
    a
  })
  t <- auto_gene_table(a, gt_sets)
  expect_equal(t$gene, c(gt_genes, "ND5"))
  r <- t[t$gene == "trnA", ]
  expect_equal(r$m3, "not found")
  expect_equal(r$m3__cls, "miss")
  expect_equal(r$m1__cls, "diff")
  expect_true(r$differs)
  expect_equal(t$m1[t$gene == "ND5"], "not found")
  expect_equal(t$differs, c(FALSE, FALSE, FALSE, TRUE, TRUE))
})

test_that("gene table: two copies in one set", {
  a <- gt_three(function(s, a) {
    rbind(a, if (s == "m2") gt_rows(s, c("trnS2", "trnS2"), c(69L, 68L), "tRNA", pos1 = c(8000L, 9000L))
             else gt_rows(s, "trnS2", 68L, "tRNA", pos1 = 8000L))
  })
  t <- auto_gene_table(a, gt_sets)
  r <- t[t$gene == "trnS2", ]
  expect_equal(r$m2, "2 copies: 68, 69 bp")
  expect_equal(r$m1, "68 bp")
  expect_true(r$differs)
  d <- r$detail[[1]]
  expect_equal(sum(d$set == "m2"), 2L)
  expect_equal(d$copy[d$set == "m2"], 1:2)
})

join2 <- function(s, len = c(900L, 654L), stop = c("", "TAA"), notes = "JOIN: mode=exon group=1") {
  gt_rows(s, c("COX1", "COX1"), len, start = c("ATG", ""), stop = stop, notes = notes, pos1 = c(1L, 2000L))
}

test_that("gene table: a joined gene is one copy with its spliced length and parts", {
  a <- gt_three(function(s, a) if (s == "m2") rbind(a[a$gene != "COX1", ], join2(s)) else a)
  t <- auto_gene_table(a, gt_sets)
  r <- t[t$gene == "COX1", ]
  expect_equal(r$m2, "1554 bp, 2 parts")
  expect_equal(r$m1, "1551 bp")
  expect_true(r$differs)
  d <- r$detail[[1]]
  expect_equal(d$copy[d$set == "m2"], c(1L, 1L))
  expect_equal(d$part[d$set == "m2"], 1:2)
})

test_that("gene table: joined the same way in all sets does not differ; stop codon comes from the last part", {
  same <- function(st) gt_three(function(s, a) {
    rbind(a[a$gene != "COX1", ], if (s == "m3") join2(s, stop = st) else join2(s))
  })
  expect_false(auto_gene_table(same(c("", "TAA")), gt_sets)$differs[1])
  expect_false(auto_gene_table(same(c("TAG", "TAA")), gt_sets)$differs[1])
  expect_true(auto_gene_table(same(c("", "TAG")), gt_sets)$differs[1])
})

test_that("gene table: the curation intron rule joins parts, only for PCGs", {
  a <- gt_three(function(s, a) {
    if (s != "m1") return(a)
    rbind(a[!a$gene %in% c("COX1", "trnA"), ], join2(s, notes = NA_character_),
          gt_rows(s, c("trnA", "trnA"), 69L, "tRNA", pos1 = c(5000L, 6000L)))
  })
  expect_equal(auto_gene_table(a, gt_sets)$m1[1], "2 copies: 654, 900 bp")
  rule <- list(default_rules = list(PCG = list(intron = FALSE)), rules = list(COX1 = list(intron = TRUE)))
  t <- auto_gene_table(a, gt_sets, joins = list(m1 = rule))
  expect_equal(t$m1[t$gene == "COX1"], "1554 bp, 2 parts")
  all_on <- list(default_rules = list(PCG = list(intron = TRUE)))
  expect_equal(auto_gene_table(a, gt_sets, joins = list(m1 = all_on))$m1[t$gene == "trnA"], "2 copies: 69, 69 bp")
})

test_that("gene table: same length, different stop codon differs", {
  a <- gt_three(function(s, a) {
    if (s == "m3") a$stop_codon[a$gene == "COX1"] <- "TA-"
    a
  })
  t <- auto_gene_table(a, gt_sets)
  expect_true(t$differs[t$gene == "COX1"])
  expect_equal(t$m3[t$gene == "COX1"], "1551 bp")
  expect_false(any(t$differs[t$gene != "COX1"]))
})

test_that("gene table: internal stop and warning tags", {
  a <- gt_three(function(s, a) {
    a$translation[a$type == "PCG"] <- "MKL"
    if (s == "m2") a$translation[a$gene == "ND1"] <- "MK*L"
    if (s == "m3") a$warnings[a$gene == "rrnL"] <- "low reference similarity, check the reference; short"
    if (s == "m1") a$warnings[a$gene == "trnA"] <- "non-standard anticodon; other"
    a
  })
  t <- auto_gene_table(a, gt_sets)
  r <- t[t$gene == "ND1", ]
  expect_equal(r$m2, "975 bp; internal stop")
  expect_equal(r$m2__cls, "bad")
  expect_equal(r$m1__cls, "diff")
  expect_true(r$differs)
  expect_equal(t$m3[t$gene == "rrnL"], "1682 bp; low reference similarity, c...")
  expect_equal(nchar(sub("^1682 bp; ", "", t$m3[t$gene == "rrnL"])), 30L)
  expect_equal(t$m1[t$gene == "trnA"], "69 bp; non-standard anticodon")
  expect_equal(t$differs, c(FALSE, TRUE, TRUE, TRUE))
})

test_that("gene table: a set with no translations gets no stop tags", {
  a <- gt_three(function(s, a) {
    if (s != "m3") a$translation[a$type == "PCG"] <- "MKL"
    a
  })
  t <- auto_gene_table(a, gt_sets)
  expect_false(any(grepl("internal stop", unlist(t[gt_sets]))))
  expect_false(any(t$differs))
})

test_that("gene table: a set with no annotation reads 'not annotated' and is left out of the comparison", {
  a <- gt_three()
  a <- a[a$set != "m3", ]
  a$length[a$set == "m2" & a$gene == "ND1"] <- 976L
  t <- auto_gene_table(a, gt_sets)
  expect_equal(t$m3, rep("not annotated", 4))
  expect_true(all(t$m3__cls == ""))
  expect_equal(t$differs, c(FALSE, TRUE, FALSE, FALSE))
})

test_that("gene table data: done methods only, joined copies judged on the spliced protein", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  DBI::dbExecute(con, "UPDATE assemblies SET sequence = 'TAACCCGGGAAA'")
  j <- ann_rows("S", 101L, genes = c("ND1", "ND1"), trans = c("", "PG"), notes = "JOIN: mode=exon group=1")
  j$pos1 <- c(1L, 3L); j$pos2 <- c(2L, 6L)
  ok <- ann_rows("S", 201L, genes = "ND1", trans = "PG")
  ann_reset(con, j, ok, ann_rows("S", 301L, genes = "ND1", trans = "PG"))
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 3 WHERE path = 301")
  s <- auto_candidates_summary(con, "S", annotated = TRUE)
  t <- auto_gene_table_data(con, "S", s)
  expect_equal(t$gene, "ND1")
  expect_equal(t$m1__cls, "bad")
  expect_match(t$m1, "2 parts; internal stop", fixed = TRUE)
  expect_equal(t$m3, "annotation failed")
  expect_true(t$differs)
})

test_that("side by side panel only in the annotated window; table uses shown names and cell classes", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE)
  s <- auto_candidates_summary(con, "S", annotated = TRUE)
  ses <- shiny::MockShinySession$new()
  testthat::local_mocked_bindings(showModal = function(ui, ...) ui)
  html <- function(a) as.character(shiny::withReactiveDomain(ses, auto_compare_modal(s, "S", annotated = a, session = ses)))
  expect_match(html(TRUE), "Annotations side by side", fixed = TRUE)
  expect_match(html(TRUE), "data-mp-panel=\"auto-genes\"", fixed = TRUE)
  expect_false(grepl("Annotations side by side", html(FALSE), fixed = TRUE))
  a <- gt_three(function(s, a) {
    if (s == "m2") a <- a[a$gene != "trnA", ]
    a
  })
  t <- auto_gene_table(a, gt_sets)
  w <- htmltools::as.tags(auto_gene_reactable(t, c(m1 = "GetOrganelle-default", m2 = "MitoZ-default",
                                                    m3 = "MitoFinder-default")))
  h <- as.character(w)
  expect_match(h, "GetOrganelle-default", fixed = TRUE)
  expect_match(h, "mp-gt-miss", fixed = TRUE)
  expect_match(h, "mp-gene-slot", fixed = TRUE)
})

test_that("gene table: a finished method with no genes is 'not found' and differs; a failed one stays out", {
  a <- gt_three()
  a <- a[a$set != "m3", ]
  t <- auto_gene_table(a, c(gt_sets, "m4"), done = c("m1", "m2", "m3"))
  expect_equal(t$m3, rep("not found", 4))
  expect_equal(t$m3__cls, rep("miss", 4))
  expect_equal(t$m4, rep("not annotated", 4))
  expect_equal(t$m4__cls, rep("", 4))
  expect_equal(auto_gene_table(a, c(gt_sets, "m4"), done = c("m1", "m2", "m3"), failed = "m4")$m4,
               rep("annotation failed", 4))
  expect_true(all(t$differs))
  expect_false(any(auto_gene_table(a, c(gt_sets, "m4"), done = c("m1", "m2"))$differs))
})

test_that("gene table data: done with no genes vs failed, from annot status", {
  con <- auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE)
  ann_reset(con, ann_rows("S", 101L, genes = "ND1", trans = "MKL"))
  DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 3 WHERE path = 301")
  s <- auto_candidates_summary(con, "S", annotated = TRUE)
  t <- auto_gene_table_data(con, "S", s)
  expect_equal(t$m2, "not found")
  expect_equal(t$m2__cls, "miss")
  expect_equal(t$m3, "annotation failed")
  expect_equal(t$m3__cls, "")
  expect_true(t$differs)
})

test_that("gene table: detail lines by method order, then copy, then part", {
  a <- gt_three(function(s, a) {
    if (s != "m2") return(a)
    j <- join2(s)
    j$pos1 <- c(5000L, 7000L); j$pos2 <- j$pos1 + j$length - 1L
    rbind(a, j)
  })
  t <- auto_gene_table(a, c("m2", "m1", "m3"))
  d <- t$detail[[which(t$gene == "COX1")]]
  expect_equal(d$set, c("m2", "m2", "m2", "m1", "m3"))
  expect_equal(d$copy, c(1L, 2L, 2L, 1L, 1L))
  expect_equal(d$part, c(1L, 1L, 2L, 1L, 1L))
})

test_that("gene table: gene names match across methods whatever their case, first set's spelling shown", {
  a <- gt_three(function(s, a) {
    if (s == "m2") a$gene[a$gene == "COX1"] <- "cox1"
    a
  })
  t <- auto_gene_table(a, gt_sets)
  expect_equal(t$gene, gt_genes)
  expect_equal(t$m2[1], "1551 bp")
  expect_false(any(t$differs))
})
