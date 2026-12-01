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

#' App tab for the focused stage, or NULL when there is no focus
#' @noRd
launch_tab <- function(launch) {
  st <- launch[["focus"]][["stage"]]
  if (length(st) == 1) switch(st, assemble = "Assemble", annotate = "Annotate", export = "Export")
}

#' The focused row of a module's table data (zero rows when absent)
#' @noRd
launch_focus_row <- function(data, focus) {
  keep <- data$ID %in% focus[["ID"]]
  if (identical(focus[["stage"]], "annotate")) {
    keep <- keep & data$path %in% focus[["path"]] & data$scaffold %in% focus[["scaffold"]]
  }
  utils::head(data[keep, , drop = FALSE], 1)
}

#' TRUE when the row's details window has something to show
#' @noRd
launch_has_window <- function(row, stage) {
  if (!isTRUE(row$view == "details")) return(FALSE)
  if (stage == "assemble") isFALSE(is.na(row$paths)) else !isTRUE(row$topology == "fragmented")
}

#' Put `value` in a table's ID filter box, waiting up to 10 s for the table
#' @noRd
launch_filter_table <- function(table_id, value, session) {
  js <- sprintf(
    "(function(id, v, t0) { (function go() {
      try { Reactable.setFilter(id, 'ID', v); } catch (e) { if (Date.now() - t0 < 10000) setTimeout(go, 250); }
    })(); })(%s, %s, Date.now());",
    jsonlite::toJSON(table_id, auto_unbox = TRUE), jsonlite::toJSON(value, auto_unbox = TRUE))
  shiny::withReactiveDomain(session, shinyjs::runjs(js))
}

#' Once per session, filter a module's table to the focused sample and open its
#' details window through the module's own flag
#' @noRd
launch_focus_module <- function(session, rv, stage, flag) {
  focus <- session$userData$launch[["focus"]]
  if (!identical(focus[["stage"]], stage)) return(invisible())
  shiny::observeEvent(rv$data, once = TRUE, {
    launch_filter_table(session$ns("table"), focus[["ID"]], session)
    row <- launch_focus_row(rv$data, focus)
    if (nrow(row) == 0) {
      return(mp_toast(paste0(focus[["ID"]], " is not in this table. Clear the ID filter to see all samples."),
                      type = "warning"))
    }
    if (!launch_has_window(row, stage)) {
      return(mp_toast(paste0(focus[["ID"]], " has no details window yet. Use the table to change its state or settings."),
                      type = "warning"))
    }
    if (stage == "annotate") session$userData$in_outlier_review <- FALSE
    rv$updating <- row
    gargoyle::trigger(flag)
  })
}
