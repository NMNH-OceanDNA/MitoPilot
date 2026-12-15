rnd <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
rc <- function(s) as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))
set.seed(1)
u120 <- rnd(120)
u200 <- rnd(200)
dispersed <- paste0(rnd(500), u200, rnd(2300), u200, rnd(500))
inverted <- paste0(rnd(500), u200, rnd(2300), rc(u200), rnd(500))
u80 <- rnd(80)
wrap <- paste0(substr(u80, 41, 80), rnd(500), u80, rnd(500), substr(u80, 1, 40))

test_that("random sequence has no repeat blocks", {
  expect_equal(nrow(auto_repeat_blocks(rnd(5000))), 0)
})
test_that("tandem repeat is found", {
  b <- auto_repeat_blocks(paste0(rnd(1000), strrep(u120, 3), rnd(1000)))
  expect_equal(nrow(b), 1)
  expect_lte(abs(b$start - 1001), 20)
  expect_gte(b$end - b$start + 1, 340)
})
test_that("dispersed copy gives two blocks", {
  expect_equal(nrow(auto_repeat_blocks(dispersed)), 2)
})
test_that("inverted copy is found", {
  expect_equal(nrow(auto_repeat_blocks(inverted)), 2)
})
test_that("origin-spanning repeat needs circular", {
  expect_equal(nrow(auto_repeat_blocks(wrap, circular = FALSE)), 0)
  b <- auto_repeat_blocks(wrap, circular = TRUE)
  expect_equal(nrow(b), 2)
  b <- b[b$end > nchar(wrap), ]
  expect_equal(nrow(b), 1)
  expect_lte(abs(b$start - 1121), 2)
  expect_gt(b$end, nchar(wrap))
  expect_lte(abs(b$end - b$start + 1 - 80), 2)
})
test_that("60 bp wrapped repeat split 30/30 is found", {
  u60 <- rnd(60)
  w60 <- paste0(substr(u60, 31, 60), rnd(500), u60, rnd(500), substr(u60, 1, 30))
  b <- auto_repeat_blocks(w60, circular = TRUE)
  expect_equal(nrow(b), 2)
  expect_equal(sum(b$end > nchar(w60)), 1)
})
test_that("short and all-N input are safe", {
  expect_equal(nrow(auto_repeat_blocks("ACGT")), 0)
  expect_equal(nrow(auto_repeat_blocks(strrep("N", 500))), 0)
})

test_that("unit checks report length, repeats, coverage, and error", {
  s <- paste0(rnd(1000), strrep(u120, 3), rnd(1000))
  d <- rep(100, nchar(s)); d[1001:1360] <- 300
  x <- auto_unit_checks(s, "circular", d, rep(0.001, nchar(s)), ref_length = 2300L, ref_topology = "circular")
  expect_equal(x$length_diff, nchar(s) - 2300L)
  expect_equal(x$ref_complete, 1); expect_gte(x$repeat_max, 340); expect_equal(x$repeat_spike, 1)
  expect_gt(x$depth_cv, 0); expect_equal(x$error_high, 0)
})
test_that("no reference and no depth are safe", {
  x <- auto_unit_checks(rnd(2000), "linear", numeric(0), numeric(0))
  expect_true(is.na(x$length_diff)); expect_true(is.na(x$depth_cv)); expect_equal(x$repeat_bp, 0)
  expect_equal(x$repeat_spike, 0)
})
test_that("origin-spanning repeat is capped at unit length", {
  x <- auto_unit_checks(wrap, "circular", rep(50, nchar(wrap)), rep(0, nchar(wrap)))
  expect_lte(x$repeat_bp, nchar(wrap)); expect_lte(x$repeat_max, nchar(wrap))
  expect_gt(x$repeat_bp, 0)
})
test_that("rotation is found without genes, on either strand", {
  ref <- rnd(6000); k <- 2500
  smp <- paste0(substr(ref, k + 1, 6000), substr(ref, 1, k))
  expect_lte(abs(auto_seq_rotation(smp, ref, "circular", "circular")$rotation - k), 5)
  rcs <- rc(smp)
  r <- auto_seq_rotation(rcs, ref, "circular", "circular")$rotation
  of <- tempfile()
  compute_blast_ref_alignment(rcs, ref, r, of)
  a <- read.csv(of)
  expect_equal(a$strand, "-")
  expect_gt(mean(strsplit(a$aligned_sample, "")[[1]] == strsplit(a$aligned_ref, "")[[1]]), 0.95)
})
test_that("entry point writes checks, and an alignment only with a reference", {
  ref <- rnd(6000); k <- 2500
  smp <- rc(paste0(substr(ref, k + 1, 6000), substr(ref, 1, k)))
  other <- rnd(800)
  td <- tempfile(); dir.create(td)
  fa <- file.path(td, "a.fasta")
  writeLines(c(">S1.1.1 linear", other, ">S1.1.2 circular", smp), fa)
  cov <- file.path(td, "cov.csv")
  n <- nchar(smp)
  write.csv(rbind(
    data.frame(SeqId = "S1.1.1", Position = 1:800, Call = "A", Depth = 1, Correct = 1, ErrorRate = 0.5, MeanDepth = "#1", GC = NA),
    data.frame(SeqId = "S1.1.2", Position = n:1, Call = "A", Depth = 80, Correct = 80, ErrorRate = 0, MeanDepth = "#80", GC = NA)
  ), cov, row.names = FALSE)
  rf <- file.path(td, "ref.txt"); writeLines(ref, rf)
  ck <- file.path(td, "ck.csv"); al <- file.path(td, "al.csv")
  compute_auto_checks("S1.1.2", fa, cov, rf, "circular", ck, al)
  x <- read.csv(ck); a <- read.csv(al)
  expect_equal(x$length_diff, 0); expect_equal(x$ref_complete, 1)
  expect_equal(x$error_high, 0); expect_equal(x$depth_low, 0)
  expect_equal(nrow(a), 1); expect_equal(a$strand, "-")
  idn <- mean(strsplit(a$aligned_sample, "")[[1]] == strsplit(a$aligned_ref, "")[[1]])
  expect_gt(idn, 0.95)

  ck2 <- file.path(td, "ck2.csv"); al2 <- file.path(td, "al2.csv")
  compute_auto_checks("S1.1.2", fa, cov, NULL, NA, ck2, al2)
  expect_true(is.na(read.csv(ck2)$length_diff)); expect_false(file.exists(al2))

  ck3 <- file.path(td, "ck3.csv")
  compute_auto_checks("S1.1.2", file.path(td, "nope.fasta"), cov, rf, "circular", ck3, file.path(td, "al3.csv"))
  expect_true(file.exists(ck3)); expect_true(is.na(read.csv(ck3)$repeat_bp))
})

test_that("rotation survives a divergent start", {
  mut <- function(x, p) {
    v <- strsplit(x, "")[[1]]; i <- runif(length(v)) < p
    v[i] <- sample(c("A", "C", "G", "T"), sum(i), TRUE); paste(v, collapse = "")
  }
  ref <- rnd(16000); k <- 7000
  smp <- paste0(substr(ref, k + 1, 16000), substr(ref, 1, k))
  smp <- paste0(mut(substr(smp, 1, 3000), 0.25), mut(substr(smp, 3001, 16000), 0.03))
  expect_lte(abs(auto_seq_rotation(smp, ref, "circular", "circular")$rotation - k), 5)
})
test_that("missing coverage file only blanks depth and error columns", {
  td <- tempfile(); dir.create(td)
  ref <- rnd(3000)
  fa <- file.path(td, "a.fasta"); writeLines(c(">S1.1.1 circular", ref), fa)
  rf <- file.path(td, "ref.txt"); writeLines(ref, rf)
  ck <- file.path(td, "ck.csv"); al <- file.path(td, "al.csv")
  compute_auto_checks("S1.1.1", fa, file.path(td, "none.csv"), rf, "circular", ck, al)
  x <- read.csv(ck)
  expect_equal(x$length_diff, 0); expect_equal(x$repeat_bp, 0)
  expect_true(is.na(x$depth_cv)); expect_true(is.na(x$error_mean))
  expect_equal(nrow(read.csv(al)), 1)
})

test_that("hash-prefixed coverage values are read as numbers", {
  td <- tempfile(); dir.create(td)
  s <- rnd(1000)
  fa <- file.path(td, "a.fasta"); writeLines(c(">S1.1.1 linear", s), fa)
  d <- rep(c(50, 100), 500); e <- rep(c(0, 0.1), 500)
  mk <- function(dd, ee) data.frame(SeqId = "S1.1.1", Position = 1:1000, Call = "A", Depth = dd, Correct = 1, ErrorRate = ee)
  c1 <- file.path(td, "c1.csv"); c2 <- file.path(td, "c2.csv")
  write.csv(mk(d, e), c1, row.names = FALSE)
  write.csv(mk(ifelse(seq_along(d) %% 3 == 0, paste0("#", d), d), ifelse(seq_along(e) %% 3 == 0, paste0("#", e), e)), c2, row.names = FALSE)
  k1 <- file.path(td, "k1.csv"); k2 <- file.path(td, "k2.csv")
  expect_no_warning({
    compute_auto_checks("S1.1.1", fa, c1, NULL, NA, k1, file.path(td, "a1.csv"))
    compute_auto_checks("S1.1.1", fa, c2, NULL, NA, k2, file.path(td, "a2.csv"))
  })
  x1 <- read.csv(k1); x2 <- read.csv(k2)
  expect_false(is.na(x2$error_mean))
  expect_equal(x2[, c("depth_cv", "error_mean", "error_high")], x1[, c("depth_cv", "error_mean", "error_high")])
})

aln_idn <- function(smp, ref, r) {
  of <- tempfile()
  compute_blast_ref_alignment(smp, ref, r$rotation, of, r$sample_rotation)
  a <- read.csv(of)
  s <- strsplit(a$aligned_sample, "")[[1]]; f <- strsplit(a$aligned_ref, "")[[1]]
  k <- range(which(s != "-"))
  list(idn = mean(s[k[1]:k[2]] == f[k[1]:k[2]]), strand = a$strand)
}
set.seed(8)
uu <- rnd(300)

test_that("linear contig with repeated ends against a linear relative is not rotated", {
  ref <- paste0(rnd(500), uu, rnd(6000), uu, rnd(500))
  smp <- rc(substr(ref, 501, 7100))
  r <- auto_seq_rotation(smp, ref, "linear", "linear")
  expect_equal(r$rotation, 0L); expect_equal(r$sample_rotation, 0L)
  expect_gt(aln_idn(smp, ref, r)$idn, 0.95)
})
test_that("circular relative is rotated by a unique anchor, not a repeat", {
  ref <- paste0(rnd(1000), uu, rnd(4000), uu, rnd(3000))
  for (st in c(1001, 5301)) {
    smp <- substr(paste0(ref, ref), st, st + 3999)
    r <- auto_seq_rotation(smp, ref, "linear", "circular")
    expect_lte(abs(r$rotation - (st - 1)), 5); expect_equal(r$sample_rotation, 0L)
    expect_gt(aln_idn(smp, ref, r)$idn, 0.95)
  }
})
test_that("circular sample against a linear relative rotates the sample", {
  ref <- rnd(8000)
  smp <- paste0(substr(ref, 3001, 8000), substr(ref, 1, 3000))
  for (x in list(list(smp, "+"), list(rc(smp), "-"))) {
    r <- auto_seq_rotation(x[[1]], ref, "circular", "linear")
    expect_equal(r$rotation, 0L)
    a <- aln_idn(x[[1]], ref, r)
    expect_gt(a$idn, 0.95); expect_equal(a$strand, x[[2]])
  }
})

test_that("entry point rotates a circular sample against a linear relative", {
  td <- tempfile(); dir.create(td)
  ref <- rnd(6000)
  fa <- file.path(td, "a.fasta")
  writeLines(c(">S1.1.1 circular", paste0(substr(ref, 2501, 6000), substr(ref, 1, 2500))), fa)
  rf <- file.path(td, "ref.txt"); writeLines(ref, rf)
  al <- file.path(td, "al.csv")
  compute_auto_checks("S1.1.1", fa, file.path(td, "none.csv"), rf, "linear", file.path(td, "ck.csv"), al)
  a <- read.csv(al)
  expect_equal(a$rotation, 0); expect_true(a$sample_rotation != 0)
  s <- strsplit(a$aligned_sample, "")[[1]]; f <- strsplit(a$aligned_ref, "")[[1]]
  k <- range(which(s != "-"))
  expect_gt(mean(s[k[1]:k[2]] == f[k[1]:k[2]]), 0.95)
})

test_that("a circular sample covering only the middle of a linear relative keeps the best cut", {
  set.seed(9)
  td <- tempfile(); dir.create(td)
  ref <- rnd(12000)
  mid <- substr(ref, 3001, 9000)
  fa <- file.path(td, "a.fasta")
  writeLines(c(">S1.1.1 circular", paste0(substr(mid, 2501, 6000), substr(mid, 1, 2500))), fa)
  rf <- file.path(td, "ref.txt"); writeLines(ref, rf)
  al <- file.path(td, "al.csv")
  compute_auto_checks("S1.1.1", fa, file.path(td, "none.csv"), rf, "linear", file.path(td, "ck.csv"), al)
  a <- read.csv(al)
  s <- strsplit(a$aligned_sample, "")[[1]]; f <- strsplit(a$aligned_ref, "")[[1]]
  expect_gte(sum(s == f & s != "-"), 0.95 * 6000)
  k <- range(which(s != "-"))
  bad <- rle(s[k[1]:k[2]] != f[k[1]:k[2]])
  expect_lt(max(c(0, bad$lengths[bad$values])), 50)
})

test_that("entry point aligns every reference, top first, and drops only a failed extra one", {
  set.seed(11)
  td <- tempfile(); dir.create(td)
  ref <- rnd(5000); alt <- rnd(5000)
  fa <- file.path(td, "a.fasta"); writeLines(c(">S1.1.1 circular", ref), fa)
  rf <- file.path(td, "ref.txt"); writeLines(ref, rf)
  af <- file.path(td, "alt.txt"); writeLines(alt, af)
  bad <- file.path(td, "bad.txt"); writeLines("<html>", bad)
  ck <- file.path(td, "ck.csv"); al <- file.path(td, "al.csv")
  compute_auto_checks("S1.1.1", fa, file.path(td, "none.csv"), rf, "circular", ck, al,
                      ref_accession = "TOP.1", alt_ref_files = c(bad, af, file.path(td, "missing.txt")),
                      alt_accessions = c("BAD.1", "ALT.1", "GONE.1"), alt_topologies = c("circular", "NA", "linear"))
  a <- read.csv(al)
  expect_equal(a$accession, c("TOP.1", "ALT.1"))
  expect_true(all(c("aligned_sample", "aligned_ref", "rotation", "ref_length", "ref_start", "strand",
                    "sample_rotation") %in% names(a)))
  expect_equal(a$ref_length, c(5000, 5000))
  expect_equal(read.csv(ck)$ref_length, 5000)

  al2 <- file.path(td, "al2.csv")
  compute_auto_checks("S1.1.1", fa, file.path(td, "none.csv"), rf, "circular", file.path(td, "ck2.csv"), al2,
                      ref_accession = "TOP.1", alt_ref_files = bad, alt_accessions = "BAD.1",
                      alt_topologies = "linear")
  expect_equal(read.csv(al2)$accession, "TOP.1")
})

test_that("rotation candidates stop once one matches nearly the whole sample", {
  set.seed(12)
  td <- tempfile(); dir.create(td)
  ref <- rnd(6000); k <- 2500
  smp <- paste0(substr(ref, k + 1, 6000), substr(ref, 1, k))
  expect_gt(length(auto_seq_rotation(smp, ref, "circular", "circular", all = TRUE)), 1)
  fa <- file.path(td, "a.fasta"); writeLines(c(">S1.1.1 circular", smp), fa)
  rf <- file.path(td, "ref.txt"); writeLines(ref, rf)
  n <- 0L
  orig <- compute_blast_ref_alignment
  testthat::local_mocked_bindings(compute_blast_ref_alignment = function(...) {
    n <<- n + 1L
    orig(...)
  })
  compute_auto_checks("S1.1.1", fa, file.path(td, "none.csv"), rf, "circular", file.path(td, "ck.csv"),
                      file.path(td, "al.csv"), ref_accession = "TOP.1")
  expect_equal(n, 1L)
})
