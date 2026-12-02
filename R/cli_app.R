CLI_DESC_APP <- c(
  host = "address the app listens on (default: 127.0.0.1 on a desktop, 0.0.0.0 over SSH or on a cluster)",
  port = "port the app listens on, 1024 to 65535 (default: a free port)",
  browser = "open a browser (default: yes on a desktop, no over SSH or on a cluster; --no-browser prints the link)"
)

#' @noRd
cli_port_free <- function(port) {
  tryCatch({
    close(suppressWarnings(serverSocket(port)))
    TRUE
  }, error = function(e) FALSE)
}

#' A free port from 3000 to 8000, skipping ports browsers refuse
#' @noRd
cli_free_port <- function() {
  ports <- setdiff(3000:8000, c(3659, 4045, 5060, 5061, 6000, 6566, 6665:6669, 6697))
  for (p in sample(ports)) if (cli_port_free(p)) return(p)
  cli_fail("No free port from 3000 to 8000; pick one with --port")
}

#' Where the app listens and whether a browser opens
#' @noRd
cli_app_endpoint <- function(opts) {
  remote <- nzchar(Sys.getenv("SSH_CONNECTION")) || nzchar(Sys.getenv("SSH_TTY")) ||
    (Sys.info()[["sysname"]] == "Linux" && !nzchar(Sys.getenv("DISPLAY")) &&
       !nzchar(Sys.getenv("WAYLAND_DISPLAY"))) ||
    is_hydra_cluster() || is_sedna_cluster()
  port <- if (is.null(opts[["port"]])) cli_free_port() else {
    p <- suppressWarnings(as.numeric(opts[["port"]]))
    if (is.na(p) || p != round(p) || p < 1024 || p > 65535) {
      cli_fail(paste0("--port must be a whole number from 1024 to 65535, got '", opts[["port"]], "'"))
    }
    if (!cli_port_free(p)) cli_fail(paste0("Port ", p, " is already in use; pick another with --port"))
    as.integer(p)
  }
  list(host = opts[["host"]] %||% if (remote) "0.0.0.0" else "127.0.0.1",
       port = port, browser = opts[["browser"]] %||% !remote)
}

cli_shiny_run <- function(app) shiny::runApp(app)

#' Run the app in the foreground for a project
#' @return invisible TRUE when the app stopped normally, FALSE when interrupted
#' @noRd
cli_run_app <- function(path, launch, endpoint) {
  live <- run_active(path)
  if (!is.na(live)) cli_fail(paste0("A run is still in progress in this project: ", live))
  path <- normalizePath(path)
  old_wd <- setwd(path)
  on.exit(setwd(old_wd), add = TRUE)
  old_opts <- options(MitoPilot.launch = launch, MitoPilot.db = file.path(path, ".sqlite"))
  on.exit(options(old_opts), add = TRUE)
  .mitopilot_app$launch <- .mitopilot_app$launch + 1L
  .mitopilot_app$active_sessions <- 0L
  message("Opening the app. Close the browser tab when you are done; this command continues afterwards.")
  ok <- tryCatch({
    cli_shiny_run(run_app(host = endpoint$host, port = endpoint$port, launch.browser = endpoint$browser))
    TRUE
  }, interrupt = function(e) {
    message("App stopped.")
    FALSE
  }, error = function(e) {
    if (!grepl("Failed to create server", conditionMessage(e), fixed = TRUE)) stop(e)
    cli_fail(paste0("Could not start the app on ", endpoint$host, " port ", endpoint$port,
                    ": the port is in use or the address is not on this machine; pick another with --port or --host"))
  })
  invisible(ok)
}

#' @noRd
cli_cmd_app <- function(args) {
  p <- cli_parse_cmd(args, "app", c(CLI_DESC_PROJECT, CLI_DESC_APP), flags = "browser")
  if (is.null(p)) return(0L)
  if (length(p$pos)) cli_fail(paste0("app takes no arguments, got: ", paste(p$pos, collapse = " ")))
  endpoint <- cli_app_endpoint(p$opts)
  proj <- open_project(p$opts[["project"]] %||% ".")
  DBI::dbDisconnect(proj$con)
  cli_run_app(proj$path, list(mode = "app", focus = NULL), endpoint)
  0L
}
