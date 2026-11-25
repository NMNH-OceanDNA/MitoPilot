test_that("install_cli writes an executable wrapper bound to an Rscript", {
  d <- withr::local_tempdir()
  p <- suppressMessages(install_cli(dir = d, rscript = "/opt/R/bin/Rscript"))
  expect_true(file.exists(p))
  expect_equal(basename(p), "mitopilot")
  txt <- readLines(p)
  expect_true(any(grepl('exec "/opt/R/bin/Rscript" --no-save --no-restore --no-init-file', txt, fixed = TRUE)))
  expect_false(any(grepl("--vanilla|R_LIBS", txt)))
  expect_equal(unname(file.access(p, 1)), 0)
})

test_that("install_cli bakes this session's library paths in front of the caller's", {
  d <- withr::local_tempdir()
  p <- suppressMessages(install_cli(dir = d))
  txt <- readLines(p)
  expect_true(paste0('R_LIBS="', paste(.libPaths(), collapse = ":"), '${R_LIBS:+:$R_LIBS}"; export R_LIBS') %in% txt)
})
