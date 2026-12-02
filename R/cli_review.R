CLI_DESC_REVIEW <- c(
  stage = "assemble or annotate (default: both)",
  samples = "only these samples, comma separated (sample IDs or ID:path:scaffold)"
)

#' @noRd
cli_review_key <- function(x) {
  an <- x$stage == "annotate"
  paste(x$stage, x$ID, ifelse(an, x$path, NA), ifelse(an, x$scaffold, NA), sep = "|")
}

#' Parked units: one row per sample at assemble, one per unit at annotate
#' @noRd
cli_review_todo <- function(con, dir_out, stage = NULL, units = NULL) {
  cli_check_stage(stage)
  st <- project_status(con, dir_out)
  st <- st[!st$locked & nzchar(st$failed_checks) & st$stage %in% c("assemble", "annotate"), , drop = FALSE]
  if (!is.null(stage)) st <- st[st$stage == stage, , drop = FALSE]
  st$path[st$stage == "assemble"] <- NA_integer_
  st$scaffold[st$stage == "assemble"] <- NA_integer_
  out <- st[c("ID", "path", "scaffold", "stage", "failed_checks")]
  out <- out[!duplicated(cli_review_key(out)), , drop = FALSE]
  if (!is.null(units)) out <- out[cli_review_key(out) %in% cli_review_key(units), , drop = FALSE]
  out <- out[order(out$stage != "assemble", out$ID, out$path, out$scaffold), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @noRd
cli_review_choices <- function(u) {
  fc <- strsplit(u$failed_checks[1], "[,;[:space:]]+")[[1]]
  ch <- c(open = "open in app", requeue = "run again (same or different settings)",
          accept = "accept anyway (logged as an override)", hold = "put on hold",
          skip = "skip", quit = "quit")
  if (any(c("failed", "on_hold", "output_missing") %in% fc)) ch <- ch[names(ch) != "accept"]
  if ("on_hold" %in% fc) ch <- ch[names(ch) != "hold"]
  ch
}

#' Status rows of a unit (all rows of the sample at assemble)
#' @noRd
cli_review_rows <- function(st, u) {
  i <- st$ID == u$ID
  if (u$stage[1] == "annotate") i <- i & st$path %in% u$path & st$scaffold %in% u$scaffold
  st[i, , drop = FALSE]
}

#' @return list(lines, outcome)
#' @noRd
cli_review_change <- function(before, after, u) {
  lab <- cli_unit_label(u)
  r <- cli_review_rows(after, u)
  same <- r[r$stage == u$stage[1], , drop = FALSE]
  if (nrow(r) == 0L) {
    outcome <- "gone"
    first <- paste0(lab, ": no longer in the project")
  } else if (nrow(same) == 0L || (nrow(same) && same$locked[1])) {
    moved <- r[r$stage != u$stage[1], , drop = FALSE]
    stages <- c("assemble", "annotate", "export")
    if (nrow(moved) == 0L) {
      outcome <- "accepted"
      first <- paste0(lab, ": accepted")
    } else {
      what <- if (nzchar(moved$failed_checks[1])) moved$failed_checks[1] else moved$state[1]
      if (match(moved$stage[1], stages) > match(u$stage[1], stages)) {
        outcome <- "accepted"
        first <- paste0(lab, ": accepted at ", u$stage[1], "; ", moved$stage[1], ": ", what)
      } else {
        outcome <- "sent_back"
        first <- paste0(lab, ": sent back to ", moved$stage[1], " (", what, ")")
      }
    }
  } else if (nzchar(same$failed_checks[1])) {
    outcome <- "parked"
    first <- paste0(lab, ": still parked (", same$failed_checks[1], ")")
  } else if (isTRUE(same$waiting[1])) {
    outcome <- "queued"
    first <- paste0(lab, ": queued to run again")
  } else {
    outcome <- "cleared"
    first <- paste0(lab, ": no longer parked")
  }
  mine <- cli_review_rows(after, u)
  was <- before$waiting %in% TRUE
  now <- after$waiting %in% TRUE
  k <- function(x) paste(x$ID, x$path, x$scaffold)
  newly <- now & !k(after) %in% k(before)[was] & !k(after) %in% k(mine)
  n <- sum(newly)
  lines <- if (n > 0L) c(first, sprintf("%d other unit(s) queued to run again", n)) else first
  list(lines = lines, outcome = outcome)
}

CLI_BLOCKED_WHY <- c(
  multiple_paths = "another path of this sample is or would be accepted; open the sample in the app and keep one path",
  output_missing = "its assembly output is missing; run it again",
  assembly_not_accepted = "its assembly is not accepted yet",
  unknown_unit = "it is no longer in the project"
)

#' Settings sets a unit could move to, per settings stage that applies
#' @noRd
cli_review_current_set <- function(con, st, u) {
  key <- if (st$by_unit) UNIT_KEY else "ID"
  w <- paste(sprintf("%s = ?", key), collapse = " AND ")
  DBI::dbGetQuery(con, sprintf("SELECT %s AS s FROM %s WHERE %s", st$table, st$sample_table, w),
                  params = unname(as.list(u[1, key])))$s[1]
}

#' @return TRUE when the unit was requeued, FALSE for back
#' @noRd
cli_review_requeue <- function(proj, u) {
  con <- proj$con
  ptype <- opts_project_type(proj)
  stages <- opts_stages(ptype)
  stages <- stages[stages$switch_stage %in% u$stage[1], , drop = FALSE]
  repeat {
    menu <- c(same = "same settings", stats::setNames(paste(stages$stage, "settings"), stages$stage), back = "back")
    pick <- cli_ask("Run again with:", menu)
    if (pick == "back") return(FALSE)
    if (pick == "same") {
      set_unit_state(con, u$stage[1], u, 1)
      return(TRUE)
    }
    st <- stages[stages$stage == pick, , drop = FALSE]
    cur <- cli_review_current_set(con, st, u)
    sets <- list_opts_sets(con, pick, ptype)$set
    sets <- setdiff(sets, cur)
    if (length(sets) == 0L) {
      message(sprintf("Only one %s settings set exists. Create another with: mitopilot opts set %s NAME --key value", pick, pick))
      return(FALSE)
    }
    s <- cli_ask(sprintf("%s settings set:", pick), c(stats::setNames(sets, sets), back = "back"))
    if (s == "back") next
    cli_opts_assign(proj, pick, s, u[intersect(names(u), if (st$by_unit) UNIT_KEY else "ID")], yes = TRUE)
    return(TRUE)
  }
}

#' @noRd
cli_review_focus <- function(u) {
  if (u$stage[1] == "assemble") return(list(stage = "assemble", ID = u$ID))
  list(stage = "annotate", ID = u$ID, path = as.integer(u$path), scaffold = as.integer(u$scaffold))
}

#' @noRd
cli_cmd_review <- function(args) {
  desc <- c(CLI_DESC_PROJECT, CLI_DESC_REVIEW, CLI_DESC_APP)
  p <- cli_parse_cmd(args, "review", desc, flags = "browser")
  if (is.null(p)) return(0L)
  if (length(p$pos)) cli_fail(paste0("review takes no arguments, got: ", paste(p$pos, collapse = " ")))
  o <- p$opts
  if (!cli_is_interactive()) {
    cli_fail("review needs a terminal; use 'mitopilot accept --override', 'mitopilot hold', and 'mitopilot requeue' instead")
  }
  cli_check_stage(o[["stage"]])
  proj <- open_project(o[["project"]] %||% ".")
  on.exit(DBI::dbDisconnect(proj$con), add = TRUE)
  con <- proj$con
  live <- run_active(proj$path)
  if (!is.na(live)) cli_fail(paste0("A run is still in progress in this project: ", live))
  stage <- o[["stage"]]
  units <- NULL
  if (!is.null(o[["samples"]])) {
    nm <- trimws(strsplit(o[["samples"]], ",", fixed = TRUE)[[1]])
    units <- cli_resolve_units(con, nm[nzchar(nm)], stage)
    parked <- cli_review_todo(con, proj$dir_out, stage)
    miss <- units[!cli_review_key(units) %in% cli_review_key(parked), , drop = FALSE]
    if (nrow(miss)) message("Not parked: ", paste(unique(cli_unit_label(miss)), collapse = ", "))
    units <- units[cli_review_key(units) %in% cli_review_key(parked), , drop = FALSE]
    if (nrow(units) == 0L) {
      message("Nothing parked")
      return(0L)
    }
  }
  if (nrow(cli_review_todo(con, proj$dir_out, stage, units)) == 0L) {
    message("Nothing parked")
    return(0L)
  }
  endpoint <- cli_app_endpoint(o)
  visited <- character()
  n <- c(accepted = 0L, queued = 0L, held = 0L, skipped = 0L)
  repeat {
    todo <- cli_review_todo(con, proj$dir_out, stage, units)
    todo <- todo[!cli_review_key(todo) %in% visited, , drop = FALSE]
    if (nrow(todo) == 0L) break
    u <- todo[1, , drop = FALSE]
    key <- cli_review_key(u)
    message(sprintf("[%d of %d] %s  stage: %s  failed quality checks: %s",
                    length(visited) + 1L, length(visited) + nrow(todo), cli_unit_label(u), u$stage, u$failed_checks))
    pick <- cli_ask("What now?", cli_review_choices(u))
    if (pick == "quit") break
    if (pick == "open") {
      before <- project_status(con, proj$dir_out)
      done <- cli_run_app(proj$path, list(mode = "review", focus = cli_review_focus(u)), endpoint)
      if (!isTRUE(done)) next
      after <- project_status(con, proj$dir_out)
      out <- cli_review_change(before, after, u)
      message(paste(out$lines, collapse = "\n"))
      if (out$outcome %in% c("accepted", "queued")) n[[out$outcome]] <- n[[out$outcome]] + 1L
    } else if (pick == "accept") {
      reason <- trimws(cli_readline("Reason (optional): "))
      r <- override_accept(con, proj$dir_out, u$stage, u, reason = if (nzchar(reason)) reason else NA)
      if (nrow(r$blocked)) {
        why <- CLI_BLOCKED_WHY[r$blocked$reasons]
        why[is.na(why)] <- r$blocked$reasons[is.na(why)]
        message("Could not accept: ", paste(cli_unit_why(r$blocked, why), collapse = ", "))
        next
      }
      n[["accepted"]] <- n[["accepted"]] + 1L
    } else if (pick == "hold") {
      set_unit_state(con, u$stage, u, 0)
      n[["held"]] <- n[["held"]] + 1L
    } else if (pick == "requeue") {
      if (!cli_review_requeue(proj, u)) next
      n[["queued"]] <- n[["queued"]] + 1L
    } else {
      n[["skipped"]] <- n[["skipped"]] + 1L
    }
    visited <- c(visited, key)
  }
  left <- nrow(cli_review_todo(con, proj$dir_out, stage, units))
  st <- project_status(con, proj$dir_out)
  w <- unique(st$stage[st$waiting %in% TRUE & !st$locked])
  w <- intersect(c("assemble", "annotate"), w)
  message(sprintf("Accepted %d, queued to run again %d, put on hold %d, skipped %d; still parked %d",
                  n[["accepted"]], n[["queued"]], n[["held"]], n[["skipped"]], left))
  if (length(w)) message("Run them with: ", paste0("mitopilot run ", w, collapse = " and "))
  if (left > 0L) 2L else 0L
}
