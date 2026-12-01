#' Command-line launch of the app, or NULL for a normal launch
#' @noRd
app_launch <- function() {
  l <- getOption("MitoPilot.launch")
  if (is.list(l) && isTRUE(l[["mode"]] %in% c("review", "app"))) l else NULL
}

#' TRUE when a command-line launch switches off `what` ("run" or "export")
#' @noRd
launch_blocks <- function(launch, what) {
  !is.null(launch) && (what == "run" || identical(launch[["mode"]], "review"))
}

#' @noRd
launch_notice <- function(what) {
  switch(what,
    run = "Started from the command line. Run workflows with 'mitopilot run' after closing this window.",
    export = "Started from the command line for review. Export continues in the terminal after closing this window."
  )
}

#' Grey out the toolbar buttons a command-line launch switches off
#' @noRd
launch_apply <- function(session, launch) {
  sel <- c(run = "button#run_modal", export = "button#export")
  shiny::withReactiveDomain(session, {
    for (what in names(sel)) {
      if (!launch_blocks(launch, what)) next
      shinyjs::disable(selector = sel[[what]])
      shinyjs::runjs(sprintf("$('%s').attr('title', %s);", sel[[what]],
        jsonlite::toJSON(launch_notice(what), auto_unbox = TRUE)))
    }
  })
}
