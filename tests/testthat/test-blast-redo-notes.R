# Notes and app messages for samples without a GenBank reference point to Search GenBank again

pkg_root <- function() test_path("..", "..")

# A file's string literals with paste() pieces rejoined, whitespace collapsed
flat_text <- function(f) {
  x <- paste(readLines(f, warn = FALSE), collapse = " ")
  gsub("\\s+", " ", gsub("\"\\s*,\\s*\"", " ", x))
}

test_that("no note or app message tells the user to set a sample to Ready for a BLAST retry", {
  files <- c(list.files(file.path(pkg_root(), "R"), "\\.R$", full.names = TRUE),
             list.files(file.path(pkg_root(), "inst", "nextflow", "modules"), "\\.nf$", full.names = TRUE))
  for (f in files) {
    x <- readLines(f, warn = FALSE)
    expect_false(any(grepl("Ready to Assemble", x, fixed = TRUE)), info = basename(f))
    expect_false(any(grepl("set this sample back", x, fixed = TRUE)), info = basename(f))
  }
})

test_that("the pipeline notes carry the Search GenBank again sentences of the design", {
  ends <- function(x, s) expect_true(endsWith(x, s), info = x)
  ends(nf_sql("blast_genbank_workflow.nf", "blastNoHitMsg"),
       " To search again without assembling again, use Search GenBank again.")
  ends(nf_sql("blast_ref_fetch_workflow.nf", "refFetchFailedMsg"),
       " To try the download again, use Search GenBank again; the assembly is kept.")
  ends(nf_sql("blast_genbank_workflow.nf", "blastNoOutputMsg"),
       ". To retry, use Search GenBank again; the assembly is kept.")
  ends(nf_sql("scaffold_join_workflow.nf", "joinNoRefMsg"),
       " Use Search GenBank again to look for a reference.")
  expect_equal(nf_sql("blast_redo_workflow.nf", "blastRedoRefusedMsg"),
               "[blast] Search GenBank again did not run: <reason>. Nothing was changed.")
  expect_match(nf_sql("blast_redo_workflow.nf", "sqlBlastRedoInterrupted"),
               paste("[blast] The GenBank search was stopped before it finished, so this sample has no GenBank",
                     "reference. It is queued again and runs on the next update."), fixed = TRUE)
})

test_that("the app's join messages point to Search GenBank again", {
  det <- flat_text(file.path(pkg_root(), "R", "app_assemble_coverage_details.R"))
  has <- function(x, s) expect_true(grepl(s, x, fixed = TRUE), info = s)
  has(det, "The chosen GenBank reference has no saved sequence. Use Search GenBank again to get one.")
  has(det, "Use Search GenBank again to look for one, or lock and annotate the contigs as they are.")
  expect_false(grepl("Run BLAST first", det, fixed = TRUE))
  sj <- flat_text(file.path(pkg_root(), "R", "scaffold_join.R"))
  has(sj, paste("This sample has no GenBank reference recorded, and the join needs one to order the",
                "contigs. Use Search GenBank again to look for a reference."))
  has(sj, "A GenBank search is queued for this sample; its contigs are joined again after the search.")
})
