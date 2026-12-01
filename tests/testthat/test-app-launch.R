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
test_that("launch_tab maps the focus stage", {
  expect_null(launch_tab(NULL)); expect_null(launch_tab(list(mode = "app", focus = NULL)))
  expect_equal(launch_tab(list(mode = "review", focus = list(stage = "assemble", ID = "A"))), "Assemble")
  expect_equal(launch_tab(list(mode = "review", focus = list(stage = "annotate", ID = "A", path = 1L, scaffold = 1L))), "Annotate")
  expect_equal(launch_tab(list(mode = "review", focus = list(stage = "export", group = "g"))), "Export")
})
test_that("launch_focus_row finds one unit or nothing", {
  d <- data.frame(ID = c("A", "A", "B"), path = c(1, 2, 1), scaffold = c(1, 1, 1))
  expect_equal(nrow(launch_focus_row(d, list(stage = "annotate", ID = "A", path = 2L, scaffold = 1L))), 1L)
  expect_equal(nrow(launch_focus_row(d, list(stage = "annotate", ID = "C", path = 1L, scaffold = 1L))), 0L)
  expect_equal(launch_focus_row(data.frame(ID = c("A", "B")), list(stage = "assemble", ID = "B"))$ID, "B")
})
test_that("launch_has_window needs a Details button and something to show", {
  expect_true(launch_has_window(data.frame(view = "details", paths = 1, topology = "fragmented"), "assemble"))
  expect_false(launch_has_window(data.frame(view = "details", paths = NA), "assemble"))
  expect_false(launch_has_window(data.frame(view = NA_character_, paths = 1), "assemble"))
  expect_true(launch_has_window(data.frame(view = "details", topology = "circular"), "annotate"))
  expect_false(launch_has_window(data.frame(view = "details", topology = "fragmented"), "annotate"))
})
