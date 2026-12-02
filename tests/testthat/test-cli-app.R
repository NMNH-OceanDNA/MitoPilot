test_that("endpoint: desktop opens a browser on loopback", {
  withr::local_envvar(SSH_CONNECTION = NA, SSH_TTY = NA, DISPLAY = ":0")
  local_mocked_bindings(is_hydra_cluster = function() FALSE, is_sedna_cluster = function() FALSE)
  e <- cli_app_endpoint(list())
  expect_equal(e$host, "127.0.0.1"); expect_true(e$browser); expect_true(e$port >= 3000 && e$port <= 8000)
})
test_that("endpoint: SSH session binds for a tunnel, no browser", {
  withr::local_envvar(SSH_CONNECTION = "1.2.3.4 1 5.6.7.8 22")
  e <- cli_app_endpoint(list())
  expect_equal(e$host, "0.0.0.0"); expect_false(e$browser)
})
test_that("endpoint: flags override, bad or busy port refused", {
  withr::local_envvar(SSH_CONNECTION = "x")
  e <- cli_app_endpoint(list(host = "127.0.0.1", port = "4999", browser = FALSE))
  expect_equal(e$port, 4999L); expect_equal(e$host, "127.0.0.1")
  expect_error(cli_app_endpoint(list(port = "80")), "1024")
  expect_error(cli_app_endpoint(list(port = "abc")), "port")
  s <- serverSocket(4998); withr::defer(close(s))
  expect_error(cli_app_endpoint(list(port = "4998")), "4998")
})
test_that("cli_run_app refuses during a run and sets options only while running", {
  f <- local_project_fixture("A")
  seen <- NULL
  local_mocked_bindings(
    run_app = function(...) "app",
    cli_shiny_run = function(app) { seen <<- list(launch = getOption("MitoPilot.launch"), wd = getwd()); invisible() }
  )
  l <- list(mode = "app", focus = NULL)
  expect_true(cli_run_app(f$path, l, list(host = "127.0.0.1", port = 4997L, browser = FALSE)))
  expect_equal(seen$launch, l); expect_equal(normalizePath(seen$wd), normalizePath(f$path))
  expect_null(getOption("MitoPilot.launch"))
  local_mocked_bindings(run_active = function(path) "run_x")
  expect_error(cli_run_app(f$path, l, list(host = "127.0.0.1", port = 4997L, browser = FALSE)), "still in progress")
})
test_that("cli_run_app: port taken at bind time is a plain refusal, state restored", {
  f <- local_project_fixture("A")
  local_mocked_bindings(run_app = function(...) "app", cli_shiny_run = function(app) stop("Failed to create server"))
  wd <- getwd(); l <- list(mode = "app", focus = NULL)
  e <- tryCatch(cli_run_app(f$path, l, list(host = "127.0.0.1", port = 4994L, browser = FALSE)), error = function(e) e)
  expect_s3_class(e, "mitopilot_cli_error")
  expect_match(conditionMessage(e), "port 4994")
  expect_equal(getwd(), wd); expect_null(getOption("MitoPilot.launch"))
  local_mocked_bindings(cli_shiny_run = function(app) stop("other problem"))
  expect_error(cli_run_app(f$path, l, list(host = "127.0.0.1", port = 4993L, browser = FALSE)), "other problem")
})
test_that("a tab left open by Ctrl-C cannot stop the next launch", {
  f <- local_project_fixture("A")
  stops <- 0; ends <- list()
  local_mocked_bindings(stopApp = function(...) stops <<- stops + 1, .package = "shiny")
  withr::defer(.mitopilot_app$active_sessions <- 0L)
  tab <- function() register_app_lifecycle(list(onSessionEnded = function(f) ends[[length(ends) + 1]] <<- f), grace = 0)
  ep <- list(host = "127.0.0.1", port = 4992L, browser = FALSE); l <- list(mode = "app", focus = NULL)
  local_mocked_bindings(run_app = function(...) "app", cli_shiny_run = function(app) tab())
  cli_run_app(f$path, l, ep)
  local_mocked_bindings(cli_shiny_run = function(app) {
    ends[[1]](); later::run_now()
    expect_equal(stops, 0)
    tab(); ends[[2]](); later::run_now()
    expect_equal(stops, 1)
  })
  cli_run_app(f$path, l, ep)
})
test_that("app command parses --no-browser and returns 0", {
  f <- local_project_fixture("A"); got <- NULL
  local_mocked_bindings(cli_run_app = function(path, launch, endpoint) { got <<- list(launch, endpoint); TRUE })
  expect_equal(cli_main(c("app", "--project", f$path, "--no-browser", "--port", "4996")), 0L)
  expect_equal(got[[1]]$mode, "app"); expect_false(got[[2]]$browser); expect_equal(got[[2]]$port, 4996L)
})
