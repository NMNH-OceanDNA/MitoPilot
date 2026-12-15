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
