nf_src <- function(f) paste(readLines(testthat::test_path("..", "..", "inst", "nextflow", "modules", f), warn = FALSE), collapse = "\n")

NEW_NOTES <- c("Assembly is in ", "; only 1 is long enough to keep.",
               "alternative versions of the genome (paths)", ", some in several contigs", ". Review and keep one.")
OLD_NOTES <- c("disconnected contigs", "Unable to resolve single assembly from reads")

test_that("auto_block_note gives the four plain sentences", {
  r <- function(path, ignore = 0L) data.frame(path = path, ignore = ignore)
  expect_equal(auto_block_note(r(c(101, 101, 101))), "Assembly is in 3 contigs.")
  expect_equal(auto_block_note(r(c(101, 101, 101), c(0L, 1L, 1L))), "Assembly is in 3 contigs; only 1 is long enough to keep.")
  expect_equal(auto_block_note(r(c(101, 102))),
               "Assembler found 2 alternative versions of the genome (paths). Review and keep one.")
  expect_equal(auto_block_note(r(c(101, 101, 102))),
               "Assembler found 2 alternative versions of the genome (paths), some in several contigs. Review and keep one.")
  expect_true(is.na(auto_block_note(r(101))))
})

test_that("both workflow files hold the new sentences and none of the old", {
  for (f in c("assemble_workflow.nf", "coverage_userAsmb_workflow.nf")) {
    s <- nf_src(f)
    for (x in NEW_NOTES) expect_true(grepl(x, s, fixed = TRUE), info = paste(f, x))
    for (x in OLD_NOTES) expect_false(grepl(x, s, fixed = TRUE), info = paste(f, x))
  }
})

test_that("editing a path note strips old and new multi-path text alike", {
  for (n in c("Unable to resolve single assembly from reads",
              "Assembler found 3 alternative versions of the genome (paths). Review and keep one.",
              "Assembler found 3 alternative versions of the genome (paths), some in several contigs. Review and keep one.")) {
    expect_equal(strip_path_note(paste("keep this.", n)), "keep this.")
  }
  expect_equal(strip_path_note("Assembly is in 2 contigs."), "Assembly is in 2 contigs.")
})
