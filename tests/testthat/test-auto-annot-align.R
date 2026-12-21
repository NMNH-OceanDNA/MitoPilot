p1 <- "MTLSFFDQFMSPFFLGIPLMALALLLPWVLFPTPTARWRTNRLLTLQNWFINRFTQQLLLPMSLGGHKWALILTSLMLF"
p2 <- "MSLSFYDQFLSPFFLGIPLMVLALLLPWLLFPTPTSRWITNRLLTLQSWFVNRFTQQLLLPLNLGGHKWALLLTSLMLF"

test_that("align: identical methods with two refs give no differences; rows carry the names", {
  a <- auto_gene_align(list(methods = c(GetOrganelle = p1, MitoZ = p1), refs = c(r1 = p2, r2 = p1), kind = "protein"))
  expect_equal(a$n_diff, 0L)
  expect_equal(length(a$aln), 4L)
  expect_equal(names(a$aln)[1:2], c("GetOrganelle", "MitoZ"))
  expect_equal(nrow(a$diffs), 0L)
  expect_equal(a$marker, strrep("-", Biostrings::width(a$aln)[1]))
})

test_that("align: a substitution or a deleted residue is one difference", {
  sub <- p1
  substr(sub, 30, 30) <- "K"
  expect_equal(auto_gene_align(list(methods = c(a = p1, b = sub), refs = c(r = p2), kind = "protein"))$n_diff, 1L)
  del <- paste0(substr(p1, 1, 39), substr(p1, 41, nchar(p1)))
  expect_equal(auto_gene_align(list(methods = c(a = p1, b = del), refs = c(r = p2), kind = "protein"))$n_diff, 1L)
})

test_that("align: diffs label and marker of a single substitution", {
  a <- auto_gene_align(list(methods = c(a = "MKTLG", b = "MKTL*", c = "MKTLG"), refs = character(), kind = "protein"))
  expect_equal(nrow(a$diffs), 1L)
  expect_equal(a$diffs$from, 5L)
  expect_equal(a$diffs$to, 5L)
  expect_equal(a$diffs$label, "5: G / * / G")
  expect_equal(a$marker, "----X")
})

test_that("align: neighbouring differing columns are one entry", {
  x <- substr(p1, 1, 25)
  y <- x
  substr(y, 7, 9) <- "WWW"
  substr(y, 20, 20) <- "W"
  a <- auto_gene_align(list(methods = c(a = x, b = y), refs = character(), kind = "protein"))
  expect_equal(nrow(a$diffs), 2L)
  expect_equal(a$diffs$from, c(7L, 20L))
  expect_equal(a$diffs$to, c(9L, 20L))
  expect_equal(a$diffs$label[1], "7-9")
  expect_equal(a$n_diff, 4L)
})

test_that("align: references differing from methods that agree do not count", {
  r <- p1
  substr(r, 30, 30) <- "K"
  a <- auto_gene_align(list(methods = c(a = p1, b = p1), refs = c(r1 = r, r2 = p2), kind = "protein"))
  expect_equal(a$n_diff, 0L)
  expect_equal(nrow(a$diffs), 0L)
  expect_false(grepl("X", a$marker))
})

test_that("align: an internal stop is kept in the alignment", {
  s <- p1
  substr(s, 30, 30) <- "*"
  a <- auto_gene_align(list(methods = c(a = p1, b = s), refs = c(r = p2), kind = "protein"))
  expect_true(grepl("*", as.character(a$aln)[["b"]], fixed = TRUE))
  expect_equal(a$n_diff, 1L)
})

test_that("align: one method row gives NA, no refs still aligns the methods", {
  a <- auto_gene_align(list(methods = c(a = p1), refs = c(r = p2), kind = "protein"))
  expect_true(is.na(a$n_diff))
  expect_equal(length(a$aln), 2L)
  expect_equal(nrow(a$diffs), 0L)
  a1 <- auto_gene_align(list(methods = c(a = p1), refs = character(), kind = "protein"))
  expect_true(is.na(a1$n_diff))
  expect_equal(as.character(a1$aln)[["a"]], p1)
  del <- paste0(substr(p1, 1, 39), substr(p1, 41, nchar(p1)))
  a2 <- auto_gene_align(list(methods = c(a = p1, b = del), refs = character(), kind = "protein"))
  expect_equal(length(unique(Biostrings::width(a2$aln))), 1L)
  expect_equal(a2$n_diff, 1L)
})

test_that("align: nucleotides align as DNA", {
  d <- "ACGTTGCAACGTAGCTAGCTAGGCTAGCATCGATCGATCGTAGCTAGCTAGCTAG"
  e <- d
  substr(e, 10, 10) <- "A"
  a <- auto_gene_align(list(methods = c(a = d, b = e), refs = c(r = d), kind = "nucleotide"))
  expect_s4_class(a$aln, "DNAStringSet")
  expect_equal(a$n_diff, 1L)
})

# Two results m1 (path 101) and m2 (path 201), both annotated
align_prep <- function(con) {
  DBI::dbExecute(con, "UPDATE assemblies SET sequence = 'TAACCCGGGAAA'")
  DBI::dbExecute(con, "DELETE FROM annotations")
  con
}
arow <- function(path, gene, pos1, pos2, trans = NA_character_, type = "PCG", dir = "+", notes = NA_character_,
                 hits = NA_character_, start = NA_character_, stop = NA_character_) {
  data.frame(ID = "S", path = path, scaffold = 1L, type = type, gene = gene, pos1 = pos1, pos2 = pos2,
             direction = dir, translation = trans, notes = notes, refHits = hits, start_codon = start,
             stop_codon = stop, edited = 0L)
}
hits_json <- function(target, sim) {
  jsonlite::toJSON(data.frame(acc = paste0("A", seq_along(target)), Taxon = paste("taxon", target),
                              similarity = sim, target = target))
}
gene_detail <- function(con, gene) {
  s <- auto_candidates_summary(con, "S", annotated = TRUE)
  t <- auto_gene_table_data(con, "S", s)
  t$detail[[which(t$gene == gene)]]
}

test_that("gene seqs: two copies are named <set> and <set> copy 2, a method without the gene is absent", {
  con <- align_prep(auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE))
  DBI::dbAppendTable(con, "annotations", rbind(arow(101L, "ND1", 1L, 6L, "MKL"), arow(101L, "ND1", 7L, 12L, "MKV"),
                                               arow(201L, "COX1", 1L, 6L, "MKL")))
  g <- auto_gene_seqs(con, "S", "ND1", "PCG", gene_detail(con, "ND1"), shown = c(m1 = "GetOrganelle", m2 = "MitoZ"))
  expect_equal(g$methods, c(GetOrganelle = "MKL", "GetOrganelle copy 2" = "MKV"))
  expect_equal(g$absent, "MitoZ")
  expect_equal(g$kind, "protein")
})

test_that("gene seqs: a joined gene gives one spliced protein", {
  con <- align_prep(auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE))
  DBI::dbAppendTable(con, "annotations", rbind(
    arow(101L, "COX1", 1L, 2L, "", notes = "JOIN: mode=exon group=1"),
    arow(101L, "COX1", 3L, 6L, "PG", notes = "JOIN: mode=exon group=1"),
    arow(201L, "COX1", 1L, 6L, "MKL")))
  g <- auto_gene_seqs(con, "S", "COX1", "PCG", gene_detail(con, "COX1"))
  expect_equal(length(g$methods), 2L)
  expect_equal(g$methods[["m1"]], "*P")
  expect_equal(g$methods[["m2"]], "MKL")
})

test_that("gene seqs: tRNAs are refused", {
  con <- align_prep(auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE))
  DBI::dbAppendTable(con, "annotations", arow(101L, "trnA", 1L, 6L, type = "tRNA"))
  expect_error(auto_gene_seqs(con, "S", "trnA", "tRNA", gene_detail(con, "trnA")), "only PCGs and rRNAs")
})

test_that("gene seqs: references pooled across methods, a shared target once, best five by similarity", {
  con <- align_prep(auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE))
  DBI::dbAppendTable(con, "annotations", rbind(
    arow(101L, "COX1", 1L, 6L, "MKL", hits = hits_json(c("MKLA", "MKLB", "MKLC"), c(90, 80, 70))),
    arow(201L, "COX1", 1L, 6L, "MKL", hits = hits_json(c("MKLB", "MKLD", "MKLE", "MKLF"), c(80, 95, 60, 50)))))
  g <- auto_gene_seqs(con, "S", "COX1", "PCG", gene_detail(con, "COX1"))
  expect_equal(unname(g$refs), c("MKLD", "MKLA", "MKLB", "MKLC", "MKLE"))
  expect_equal(names(g$refs)[1], "taxon MKLD")
})

test_that("gene seqs: rRNA cut from the assembly, reverse complement on the minus strand", {
  con <- align_prep(auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE))
  DBI::dbAppendTable(con, "annotations", rbind(arow(101L, "rrnL", 1L, 6L, type = "rRNA"),
                                               arow(201L, "rrnL", 1L, 6L, type = "rRNA", dir = "-",
                                                    hits = hits_json("TAACCA", 99))))
  g <- auto_gene_seqs(con, "S", "rrnL", "rRNA", gene_detail(con, "rrnL"))
  expect_equal(g$kind, "nucleotide")
  expect_equal(unname(g$methods), c("TAACCC", "GGGTTA"))
  expect_equal(unname(g$refs), "TAACCA")
})

test_that("gene align UI: summary line, jump buttons, Differences row", {
  res <- auto_gene_align(list(methods = c(a = "MKTLG", b = "MKTL*", c = "MKTLG"), refs = character(),
                              kind = "protein"))
  h <- gsub("&#39;", "'", as.character(auto_gene_align_ui(res, list(absent = "MitoZ", kind = "protein"), "x-msa")))
  expect_match(h, "Methods differ at 1 position", fixed = TRUE)
  expect_match(h, "Not found in: MitoZ", fixed = TRUE)
  expect_match(h, "5: G / * / G", fixed = TRUE)
  expect_match(h, "mpMsaScrollToCol(document.getElementById('x-msa'), 5, 5)", fixed = TRUE)
  expect_match(h, "Differences", fixed = TRUE)
  same <- auto_gene_align(list(methods = c(a = p1, b = p1), refs = character(), kind = "protein"))
  expect_match(as.character(auto_gene_align_ui(same, list(absent = character(), kind = "protein"), "x")),
               "Methods identical", fixed = TRUE)
  many <- list(aln = res$aln, n_diff = 25L, marker = "-----",
               diffs = data.frame(from = 1:25, to = 1:25, label = paste0(1:25, ": x")))
  hm <- as.character(auto_gene_align_ui(many, list(absent = character(), kind = "protein"), "x"))
  expect_match(hm, "+5 more", fixed = TRUE)
  expect_false(grepl(">21: x<", hm, fixed = TRUE))
})

test_that("gene slot holds an alignment output only for PCGs and rRNAs", {
  d <- data.frame(set = "m1", copy = 1L, part = 1L, pos1 = 1L, pos2 = 6L, length = 6L, direction = "+",
                  start_codon = "", stop_codon = "", warnings = "", translation = "MK")
  ns <- shiny::NS("annotate")
  expect_match(as.character(auto_gene_detail(d, c(m1 = "m1"), "nad5", "PCG", ns, "auto_ga_1")), "annotate-auto_ga_1", fixed = TRUE)
  expect_match(as.character(auto_gene_detail(d, c(m1 = "m1"), "rrnS", "rRNA", ns, "auto_ga_2")), "annotate-auto_ga_2", fixed = TRUE)
  expect_false(grepl("auto_ga_", as.character(auto_gene_detail(d, c(m1 = "m1"), "trnA", "tRNA", ns, "auto_ga_3"))))
})

test_that("gene seqs: a PCG copy without a stored translation is not compared, never 'Methods identical'", {
  con <- align_prep(auto_carry_db(withr::local_tempdir(), list(S = c(1, 1, 1)), annotated = TRUE))
  DBI::dbAppendTable(con, "annotations", rbind(
    arow(101L, "COX1", 1L, 6L, "MK"), arow(201L, "COX1", 1L, 6L, "MK"), arow(301L, "COX1", 1L, 6L)))
  g <- auto_gene_seqs(con, "S", "COX1", "PCG", gene_detail(con, "COX1"))
  expect_equal(names(g$methods), c("m1", "m2"))
  expect_equal(g$skipped, "m3")
  h <- as.character(auto_gene_align_ui(auto_gene_align(g), g, "x"))
  expect_match(h, "Not compared: m3", fixed = TRUE)
  expect_false(grepl("Methods identical", h, fixed = TRUE))
})

test_that("gene align UI: one method row and nothing else to say", {
  a <- auto_gene_align(list(methods = c(a = p1), refs = c(r = p2), kind = "protein"))
  h <- as.character(auto_gene_align_ui(a, list(absent = character(), skipped = character(), kind = "protein"), "x"))
  expect_match(h, "Only one method has this gene", fixed = TRUE)
})

test_that("rRNA parts are cut in gene order whatever the detail order", {
  con <- align_prep(auto_carry_db(withr::local_tempdir(), list(S = c(1, 1)), annotated = TRUE))
  d <- data.frame(set = "m1", copy = 1L, part = 1:2, pos1 = c(1L, 4L), pos2 = c(3L, 6L), direction = "-",
                  translation = NA_character_, path = 101L, scaffold = 1L)
  expect_equal(auto_gene_seqs(con, "S", "rrnL", "rRNA", d)$methods[["m1"]], "GGGTTA")
})

test_that("alignment cache key follows the gene's copies", {
  d <- data.frame(path = 101L, scaffold = 1L, pos1 = 5L, pos2 = 90L)
  d2 <- d
  d2$pos1 <- 6L
  expect_false(identical(auto_ga_key("S", "nad5", d), auto_ga_key("S", "nad5", d2)))
  expect_identical(auto_ga_key("S", "nad5", d), auto_ga_key("S", "nad5", d))
})

test_that("alignment output ids come from the row, so punctuation cannot collide", {
  t <- auto_gene_table(data.frame(set = "m1", ID = "S", path = 101L, scaffold = 1L, type = "PCG",
                                  gene = c("orf(1)", "orf_1_"), pos1 = c(1L, 100L), pos2 = c(60L, 160L),
                                  direction = "+", translation = "MK", notes = NA, warnings = NA,
                                  start_codon = NA, stop_codon = NA), "m1")
  t$oid <- paste0("auto_ga_", seq_len(nrow(t)))
  h <- as.character(htmltools::as.tags(auto_gene_reactable(t, c(m1 = "m1"), ns = shiny::NS("annotate"))))
  expect_match(h, "annotate-auto_ga_1", fixed = TRUE)
  expect_match(h, "annotate-auto_ga_2", fixed = TRUE)
})
