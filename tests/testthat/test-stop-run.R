# Stop in the Update window: ask first, kill only when the grace is over

dummy_run <- function(trap, env = parent.frame()) {
  skip_on_os("windows")
  p <- processx::process$new("bash", c("-c", paste0("trap '", trap, "' TERM; echo up; while :; do sleep 0.1; done")),
                             stdout = "|")
  withr::defer(p$kill(), envir = env)
  p$poll_io(5000)
  p
}

test_that("a run that shuts down when asked is not killed", {
  p <- dummy_run("exit 7")
  by <- stop_nextflow(p)
  expect_gt(as.numeric(by - Sys.time(), units = "secs"), NF_STOP_GRACE - 5)
  kill_overdue(p, by)
  p$wait(5000)
  expect_equal(p$get_exit_status(), 7L)
  expect_null(stop_nextflow(p))
})

test_that("a run that ignores the request is killed once its grace is over", {
  p <- dummy_run("")
  by <- stop_nextflow(p)
  kill_overdue(p, by)
  kill_overdue(p, NULL)
  p$wait(500)
  expect_true(p$is_alive())
  kill_overdue(p, Sys.time() - 1)
  p$wait(5000)
  expect_equal(p$get_exit_status(), -9L)
})
