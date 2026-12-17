test_that("gene names fold to the 15 standard keys", {
  expect_equal(mito_gene_key(c("COI", "coxI", "CO1", "cox1")), rep("COX1", 4))
  expect_equal(mito_gene_key(c("COB", "cytb")), rep("CYTB", 2))
  expect_equal(mito_gene_key(c("NAD4L", "nd4l", "NADH4L")), rep("ND4L", 3))
  expect_equal(mito_gene_key(c("NAD4", "ND4")), rep("ND4", 2))
  expect_equal(mito_gene_key(c("ATPASE6", "atp6", "ATP8")), c("ATP6", "ATP6", "ATP8"))
  expect_equal(mito_gene_key(c("rrnL", "16SribosomalRNA", "l-rRNA")), rep("rrnL", 3))
  expect_equal(mito_gene_key(c("rrnS", "12SribosomalRNA", "s-rRNA")), rep("rrnS", 3))
  expect_true(all(is.na(mito_gene_key(c("orf314", "rps3", "")))))
})

test_that("real copepod hits keep only the mitogenome contig", {
  hits <- utils::read.delim(test_path("fixtures", "mitofinder_rescue", "copepod_blastn.tsv"),
                            header = FALSE)
  names(hits) <- c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
                   "qstart", "qend", "sstart", "send", "evalue", "bitscore")
  ids <- unique(hits$sseqid)
  lens <- stats::setNames(as.integer(sub(".*_length_([0-9]+)_cov.*", "\\1", ids)), ids)
  res <- mitofinder_rescue_pick(hits, lens)
  expect_equal(res$contig[res$keep], "NODE_384_length_15979_cov_35.893180")
  expect_equal(res$n_genes[1], 8L)
  expect_true(all(res$n_genes[-1] <= 2L))
})

test_that("one gene hit by many references counts once", {
  hits <- data.frame(qseqid = paste0("REF", 1:40, "@", rep(c("COI", "COX1", "CO1", "coxI"), 10)),
                     sseqid = "k141_7", bitscore = 200)
  res <- mitofinder_rescue_pick(hits, c(k141_7 = 5000L))
  expect_equal(res$n_genes, 1L)
  expect_false(res$keep)
})

test_that("non-standard genes do not count toward the threshold", {
  hits <- data.frame(qseqid = c("R@COX1", "R@CYTB", "R@orf314", "R@rps3"),
                     sseqid = "c1", bitscore = 100)
  expect_false(mitofinder_rescue_pick(hits, c(c1 = 5000L))$keep)
})

test_that("length limits and threshold are applied", {
  hits <- data.frame(qseqid = rep(c("R@COX1", "R@CYTB", "R@ND1"), 3),
                     sseqid = rep(c("short", "ok", "huge"), each = 3), bitscore = 100)
  lens <- c(short = 999L, ok = 1000L, huge = 25001L)
  res <- mitofinder_rescue_pick(hits, lens)
  expect_equal(res$contig[res$keep], "ok")
  expect_false(any(mitofinder_rescue_pick(hits, lens, min_genes = 4)$keep))
})

test_that("no hits gives an empty table with the full column set", {
  res <- mitofinder_rescue_pick(NULL, integer())
  expect_equal(nrow(res), 0L)
  expect_named(res, c("contig", "length", "n_genes", "genes", "best_bitscore", "keep"))
})
