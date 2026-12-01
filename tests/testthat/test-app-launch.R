test_that("no launch option means no restrictions", {
  withr::local_options(MitoPilot.launch = NULL)
  expect_null(app_launch())
  expect_false(launch_blocks(NULL, "run")); expect_false(launch_blocks(NULL, "export"))
})
test_that("review mode blocks run and export, app mode only run", {
  r <- list(mode = "review", focus = list(stage = "assemble", ID = "A")); a <- list(mode = "app", focus = NULL)
  expect_true(launch_blocks(r, "run")); expect_true(launch_blocks(r, "export"))
  expect_true(launch_blocks(a, "run")); expect_false(launch_blocks(a, "export"))
})
test_that("a malformed option is ignored", {
  withr::local_options(MitoPilot.launch = "review"); expect_null(app_launch())
  withr::local_options(MitoPilot.launch = list(mode = "other")); expect_null(app_launch())
})
