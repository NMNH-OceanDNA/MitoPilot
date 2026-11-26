CLI_OPTS_USAGE <- paste(
  "Usage:",
  "  mitopilot opts list [STAGE]",
  "  mitopilot opts show STAGE [SET] [--json]",
  "  mitopilot opts set STAGE SET [--from SET] [--KEY VALUE ...] [--yes]",
  "  mitopilot opts assign STAGE SET (--samples A,B,... | --all) [--yes]",
  "  mitopilot opts edit [STAGE]           (menus; needs a terminal)",
  "  mitopilot opts export [FILE]",
  "  mitopilot opts apply FILE [--dry-run] [--yes]",
  "  mitopilot opts help TOOL",
  "",
  "Stages: pre, assemble, blast, circularize, find-mito, annotate, curate, orf, export",
  "(circularize and find-mito exist only in user-assembly projects).",
  "'mitopilot opts show STAGE' lists the settings of a stage with their values.",
  "Yes/no settings take --KEY, --no-KEY, or --KEY=yes|no.",
  "A value that starts with dashes needs the = form: --fastp=\"--trim_poly_g --dedup\"",
  "export writes every settings set, the quality checks, and which samples use",
  "which set to a JSON settings file; apply reads one back (or into another project).",
  "Every command takes --project DIR (default: current directory).",
  sep = "\n"
)

#' @noRd
cli_cmd_opts <- function(args) {
  sub <- args[1]
  if (is.na(sub) || sub %in% c("--help", "-h") || (sub == "help" && length(args) == 1L)) {
    message(CLI_OPTS_USAGE)
    return(0L)
  }
  fn <- switch(sub,
    list = cli_opts_list, show = cli_opts_show, set = cli_opts_set,
    assign = cli_opts_assign_cmd, help = cli_opts_help, export = cli_opts_export, apply = cli_opts_apply,
    edit = cli_opts_edit,
    cli_fail(paste0("Unknown opts command: ", sub, " (use list, show, set, assign, edit, export, apply, or help)"))
  )
  fn(args[-1])
}

cli_opts_parse <- function(args, flags = character(), known = character()) {
  all <- c(known, flags, "help", "project")
  p <- cli_parse_args(args, flags = c(flags, "help"), known = all)
  if (isTRUE(p$opts$help)) {
    message(CLI_OPTS_USAGE)
    return(NULL)
  }
  cli_check_opts(p$opts, all)
  p
}

cli_opts_stage <- function(proj, stage) {
  st <- opts_stages(opts_project_type(proj))
  if (is.na(stage) || !stage %in% st$stage) {
    cli_fail(paste0(if (is.na(stage)) "Missing settings stage" else paste0("Unknown settings stage '", stage, "'"),
                    ". Stages for this project: ", paste(st$stage, collapse = ", ")))
  }
  st[st$stage == stage, , drop = FALSE]
}

cli_opts_reg <- function(proj, stage) {
  reg <- opts_registry(opts_project_type(proj), proj$con)
  reg[reg$stage == stage, , drop = FALSE]
}

cli_opts_get <- function(proj, stage, name) {
  v <- get_opts_set(proj$con, stage, name)
  if (is.null(v)) {
    sets <- list_opts_sets(proj$con, stage, opts_project_type(proj))$set
    cli_fail(sprintf("No %s settings set '%s'. Sets: %s", stage, name, paste(sets, collapse = ", ")))
  }
  v
}

cli_opts_idle <- function(proj) {
  live <- run_active(proj$path)
  if (!is.na(live)) cli_fail(paste0("A run is still in progress in this project: ", live, "; settings cannot change until it ends"))
}

cli_opts_txn <- function(con, code) {
  if (RSQLite::sqliteIsTransacting(con)) code else DBI::dbWithTransaction(con, code)
}

cli_opts_applies <- function(when, values) {
  is.na(when) || isTRUE(tryCatch(eval(parse(text = when), values, baseenv()), error = function(e) TRUE))
}

cli_opts_fmt <- function(x, type = "text") {
  if (.opts_blank(x)) return("")
  if (type == "flag") return(if (.opts_truthy(x)) "yes" else "no")
  as.character(x)
}

cli_opts_print <- function(proj, stage, name, v = cli_opts_get(proj, stage, name)) {
  reg <- cli_opts_reg(proj, stage)
  l <- list_opts_sets(proj$con, stage, opts_project_type(proj))
  i <- seq_len(nrow(reg))
  shown <- function(x) ifelse(nzchar(x), x, "(empty)")
  val <- vapply(i, function(j) cli_opts_fmt(v[[reg$key[j]]], reg$type[j]), "")
  def <- vapply(i, function(j) cli_opts_fmt(reg$default[[j]], reg$type[j]), "")
  off <- !vapply(reg$when, cli_opts_applies, NA, values = v)
  use <- if (stage == "export") {
    if (isTRUE(l$active[l$set == name])) "active header template" else "not active"
  } else {
    sprintf("used by %d", sum(l$n_samples[l$set == name]))
  }
  cat(sprintf("%s settings set '%s' (%s)\n", stage, name, use))
  cat(paste0("  ", format(reg$key), "  ", shown(val),
             ifelse(val == def, "  (default)", paste0("  (default: ", shown(def), ")")),
             ifelse(off, "  [no effect now]", ""), "\n"), sep = "")
  invisible(NULL)
}

cli_opts_list <- function(args) {
  p <- cli_opts_parse(args)
  if (is.null(p)) return(0L)
  if (length(p$pos) > 1L) cli_fail("Usage: mitopilot opts list [STAGE]")
  proj <- open_project(p$opts[["project"]] %||% ".")
  on.exit(DBI::dbDisconnect(proj$con), add = TRUE)
  ptype <- opts_project_type(proj)
  st <- if (length(p$pos)) cli_opts_stage(proj, p$pos[1]) else opts_stages(ptype)
  for (j in seq_len(nrow(st))) {
    s <- st$stage[j]
    l <- list_opts_sets(proj$con, s, ptype)
    n <- if (s == "export") {
      ifelse(l$active, "active header template", "")
    } else {
      paste(l$n_samples, if (st$by_unit[j]) "unit(s)" else "sample(s)")
    }
    cat(s, "\n", paste0("  ", format(l$set), "  ", n, "\n"), sep = "")
  }
  0L
}

cli_opts_show <- function(args) {
  p <- cli_opts_parse(args, flags = "json")
  if (is.null(p)) return(0L)
  if (!length(p$pos) %in% 1:2) cli_fail("Usage: mitopilot opts show STAGE [SET] [--json]")
  proj <- open_project(p$opts[["project"]] %||% ".")
  on.exit(DBI::dbDisconnect(proj$con), add = TRUE)
  stage <- p$pos[1]
  cli_opts_stage(proj, stage)
  name <- p$pos[2]
  if (is.na(name)) {
    l <- list_opts_sets(proj$con, stage, opts_project_type(proj))
    name <- if (stage == "export") c(l$set[l$active], "default")[1] else l$set[which.max(l$n_samples)]
  }
  v <- cli_opts_get(proj, stage, name)
  if (isTRUE(p$opts$json)) {
    r <- cli_opts_reg(proj, stage)
    for (k in intersect(r$key[r$type == "flag"], names(v))) v[[k]] <- .opts_truthy(v[[k]])
    cat(jsonlite::toJSON(v, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = NA), "\n", sep = "")
  } else {
    cli_opts_print(proj, stage, name, v)
  }
  0L
}

cli_opts_project_arg <- function(args) {
  i <- which(args == "--project")
  if (length(i)) {
    if (i[1] == length(args)) cli_fail("Option --project needs a value")
    return(args[i[1] + 1L])
  }
  eq <- grep("^--project=", args, value = TRUE)
  if (length(eq)) sub("^--project=", "", eq[1]) else "."
}

# `--KEY` options for one stage, matched to registry keys ignoring case and `-`/`_`
cli_opts_flags <- function(args, stage, reg) {
  is_opt <- startsWith(args, "--") & args != "--"
  k <- sub("=.*$", "", substring(args, 3))
  norm <- ifelse(is_opt, paste0("--", tolower(gsub("-", "_", k)), substring(args, 3 + nchar(k))), args)
  lk <- tolower(reg$key)
  fl <- lk[reg$type == "flag"]
  vals <- c(setdiff(lk, fl), "from", "project")
  for (i in which(is_opt)) {
    key <- sub("=.*$", "", substring(norm[i], 3))
    base <- if (startsWith(key, "no_") && sub("^no_", "", key) %in% fl) sub("^no_", "", key) else key
    orig <- sub("=.*$", "", args[i])
    if (!base %in% c(lk, "from", "project", "yes")) {
      cli_fail(sprintf("%s: unknown setting '%s'. Valid settings: %s", stage, orig, paste(reg$key, collapse = ", ")))
    }
    if (base %in% fl && !grepl("=", norm[i], fixed = TRUE) && i < length(args) &&
        tolower(args[i + 1L]) %in% c("yes", "no", "true", "false", "0", "1")) {
      yes <- tolower(args[i + 1L]) %in% c("yes", "true", "1")
      cli_fail(sprintf("A yes/no setting takes no separate value: use %s=%s or %s",
                       orig, args[i + 1L], if (yes) orig else paste0("--no-", sub("^--", "", orig))))
    }
    if (base %in% vals && !grepl("=", norm[i], fixed = TRUE) &&
        (i == length(args) || startsWith(args[i + 1L], "--"))) {
      cli_fail(sprintf("Option %s needs a value. A value that starts with dashes needs the = form: %s=\"%s\"",
                       orig, orig, if (i < length(args)) paste(args[i + 1L], "...") else "..."))
    }
  }
  p <- cli_parse_args(norm, flags = c(fl, "yes"), known = vals)
  if (length(p$pos)) cli_fail(paste0("Unexpected argument(s): ", paste(p$pos, collapse = " ")))
  keys <- setdiff(names(p$opts), c("from", "project", "yes"))
  values <- lapply(keys, function(x) {
    v <- p$opts[[x]]
    if (reg$type[lk == x] %in% c("int", "num")) {
      n <- suppressWarnings(as.numeric(v))
      if (!is.na(n)) v <- n
    }
    v
  })
  names(values) <- reg$key[match(keys, lk)]
  list(values = values, from = p$opts$from, yes = isTRUE(p$opts$yes))
}

cli_opts_set <- function(args) {
  if (any(args %in% c("--help", "-h"))) {
    message(CLI_OPTS_USAGE)
    return(0L)
  }
  pj <- cli_opts_project_arg(args)
  i <- which(args == "--project")[1]
  args <- args[!grepl("^--project=", args) & !seq_along(args) %in% c(i, i + 1L)]
  if (length(args) < 2L || any(startsWith(args[1:2], "--"))) {
    cli_fail("Usage: mitopilot opts set STAGE SET [--from SET] [--KEY VALUE ...] [--yes]")
  }
  proj <- open_project(pj)
  on.exit(DBI::dbDisconnect(proj$con), add = TRUE)
  stage <- args[1]
  name <- args[2]
  cli_opts_stage(proj, stage)
  o <- cli_opts_flags(args[-(1:2)], stage, cli_opts_reg(proj, stage))
  if (!length(o$values) && is.null(o$from) && !is.null(get_opts_set(proj$con, stage, name))) {
    cli_opts_print(proj, stage, name)
    return(0L)
  }
  cli_opts_change(proj, stage, name, o$values, o$from, o$yes)
  0L
}

#' Create or edit a settings set and requeue the units that use it
#'
#' Only values that differ from the stored set are checked and written. All
#' checks (stage, keys, values, run in progress, locks, confirmation) run
#' before the first write. Writes run in one transaction, or inside the
#' caller's when one is already open.
#' @param values named list keyed by registry key; absent keys keep the stored
#'   value (or the `from` set's for a new set)
#' @param from set to copy for a new set; NULL uses the stage's base set
#' @param plan TRUE: run every check, write nothing, and return the planned
#'   change (NULL when there is none)
#' @return invisibly, the number of units requeued
#' @noRd
cli_opts_change <- function(proj, stage, name, values, from = NULL, yes = FALSE, plan = FALSE) {
  con <- proj$con
  ptype <- opts_project_type(proj)
  st <- cli_opts_stage(proj, stage)
  reg <- cli_opts_reg(proj, stage)
  bad <- setdiff(names(values), reg$key)
  if (length(bad)) {
    cli_fail(sprintf("%s: unknown setting '%s'. Valid settings: %s", stage, bad[1], paste(reg$key, collapse = ", ")))
  }
  cli_opts_idle(proj)
  cur <- get_opts_set(con, stage, name)
  if (is.null(cur)) {
    bad_new <- cli_opts_new_set_problem(stage, name, ptype)
    if (length(bad_new)) cli_fail(bad_new)
    from <- from %||% "default"
  } else if (!is.null(from)) {
    cli_fail(sprintf("Settings set '%s' already exists; --from is only for new sets", name))
  }
  src <- if (is.null(cur)) from else name
  base <- if (is.null(cur)) cli_opts_get(proj, stage, src) else cur
  base$ref_dir <- NULL
  row <- if (stage != "export") {
    DBI::dbGetQuery(con, sprintf("SELECT * FROM %1$s WHERE %1$s = ?", .opts_q(con, st$table)), params = list(src))
  }
  types <- stats::setNames(reg$type, reg$key)
  given <- values
  asked_target <- !is.null(given[["target"]])
  values <- given[!vapply(names(given), function(k) cli_opts_same(given[[k]], base[[k]], types[[k]]), NA)]
  merged <- opts_merge(stage, base, given)
  stale <- stage == "curate" && !.opts_params_current(row$params, merged$target)
  none <- function() {
    if (!plan) message(sprintf("No changes to %s settings set '%s'", stage, name))
    if (plan) NULL else invisible(0L)
  }
  if (!is.null(cur) && !length(values) && !(asked_target && stale)) return(none())
  problems <- c(.opts_registry_checks(stage, values, reg),
                opts_check(stage, merged, proj, strict = FALSE, changed = names(values)))
  if (length(problems)) cli_fail(paste(problems, collapse = "\n"))
  cols <- tryCatch(opts_derive(stage, given, proj, current = if (stage == "export") base else row),
                   error = function(e) cli_fail(conditionMessage(e)))
  stored <- if (stage == "export") base else as.list(row)
  changed <- names(cols)[!vapply(names(cols), function(k) .opts_same_stored(stored[[k]], cols[[k]]), NA)]
  if (!is.null(cur) && !length(changed) && !(asked_target && stale)) return(none())
  users <- cli_opts_unlocked(con, stage, name)
  off <- names(values)[!vapply(reg$when[match(names(values), reg$key)], cli_opts_applies, NA, values = merged)]
  p <- list(stage = stage, name = name, new = is.null(cur), from = from, values = given, old = stored,
            cols = cols, changed = changed, refresh = stale, off = off, when = reg$when[match(off, reg$key)],
            users = users, types = types)
  if (plan) return(p)
  n_fin <- sum(users$finished)
  if (n_fin > 0L && !cli_confirm(sprintf("%d finished unit(s) will rerun", n_fin), yes)) {
    cli_fail("Cancelled; nothing changed")
  }
  key <- setdiff(names(users), c("locked", "finished"))
  cli_opts_txn(con, {
    save_opts_set(con, stage, name, cols)
    if (nrow(users)) assign_opts_set(con, stage, name, users[key], dir_out = proj$dir_out)
  })
  message(if (is.null(cur)) sprintf("Created %s settings set '%s' from '%s'", stage, name, from)
          else sprintf("Saved %s settings set '%s'", stage, name))
  for (l in cli_opts_change_lines(p)) message(l)
  if (nrow(users)) message(sprintf("Requeued %d unit(s) that use '%s' (%d finished, will rerun)", nrow(users), name, n_fin))
  invisible(nrow(users))
}

.opts_same_stored <- function(a, b) {
  if (.opts_blank(a) || .opts_blank(b)) return(.opts_blank(a) && .opts_blank(b))
  num <- function(x) is.numeric(x) || is.logical(x)
  if (num(a) && num(b)) return(isTRUE(as.numeric(a) == as.numeric(b)))
  identical(as.character(a), as.character(b))
}

# Why a new set cannot be made under this name, or NULL
cli_opts_new_set_problem <- function(stage, name, ptype) {
  if (stage == "assemble" && ptype != "reads") {
    return(paste0("New assembly settings sets cannot be made in a user-assembly project ('", name, "'); edit the 'user' set"))
  }
  if (!valid_opts_set_name(name)) {
    paste0("Settings set name '", name, "' may use only letters, numbers, dots, hyphens, and underscores")
  }
}

cli_opts_unlocked <- function(con, stage, name) {
  users <- opts_set_users(con, stage, name)
  locked <- users[users$locked, , drop = FALSE]
  if (nrow(locked) && stage == "assemble" && opts_project_type(list(con = con)) != "reads") {
    lab <- cli_unit_label(locked)
    cli_fail(sprintf("Settings set '%s' is used by accepted samples: %s. Nothing changed. Unlock them first with 'mitopilot requeue %s'",
                     name, paste(lab, collapse = ", "), paste(lab, collapse = " ")))
  }
  if (nrow(locked)) {
    cli_fail(sprintf(paste0(
      "Settings set '%1$s' is used by accepted samples: %2$s. Nothing changed. Make a copy and assign it instead: ",
      "mitopilot opts set %3$s NEWNAME --from %1$s ..., then mitopilot opts assign %3$s NEWNAME --samples ..."),
      name, paste(cli_unit_label(locked), collapse = ", "), stage))
  }
  users
}

cli_opts_change_lines <- function(p) {
  fmt <- function(x, k) {
    v <- cli_opts_fmt(x, if (k %in% names(p$types)) p$types[[k]] else "text")
    if (nzchar(v)) v else if (k == "genetic_code") "auto" else "(empty)"
  }
  shared <- intersect(p$changed, OPTS_EXPORT_SHARED)
  c(vapply(p$changed, function(k) sprintf("  %s: %s -> %s", k, fmt(p$old[[k]], k), fmt(p$cols[[k]], k)), "", USE.NAMES = FALSE),
    if (p$refresh) paste0("Curation thresholds refreshed from rule set '", p$cols$target, "'"),
    if (p$stage == "export" && length(shared)) {
      paste0("Note: ", paste(shared, collapse = ", "), if (length(shared) == 1L) " applies" else " apply",
             " to every export header template, not only '", p$name, "' (saved on 'default')")
    },
    sprintf("Note: %s is saved but has no effect now (it applies when %s)", p$off, p$when))
}

#' Point samples or units at an existing settings set and requeue them
#'
#' Checks run before the first write; writes run in one transaction, or
#' inside the caller's when one is already open.
#' @param units sample IDs (assemble-side stages) or a data frame `ID, path,
#'   scaffold` (annotate, curate, orf); ignored for export
#' @param plan TRUE: the caller checks that the set exists; run the other
#'   checks, write nothing, and return the units with `stage` and `finished`
#' @return invisibly, the number of units requeued
#' @noRd
cli_opts_assign <- function(proj, stage, name, units, yes = FALSE, plan = FALSE) {
  con <- proj$con
  st <- cli_opts_stage(proj, stage)
  cli_opts_idle(proj)
  if (!plan) cli_opts_get(proj, stage, name)
  if (stage == "export") {
    if (plan) return(NULL)
    cli_opts_txn(con, assign_opts_set(con, stage, name, NULL))
    message("Active header template: ", name)
    return(invisible(0L))
  }
  key <- if (st$by_unit) UNIT_KEY else "ID"
  if (is.character(units) && !st$by_unit) units <- data.frame(ID = units)
  if (!is.data.frame(units) || !all(key %in% names(units))) {
    cli_fail(sprintf("%s settings are assigned to %s", stage, if (st$by_unit) "units (ID, path, scaffold)" else "sample IDs"))
  }
  units <- unique(units[key])
  have <- DBI::dbGetQuery(con, sprintf("SELECT %s FROM %s", paste(.opts_q(con, key), collapse = ", "),
                                       .opts_q(con, st$sample_table)))
  miss <- units[!do.call(paste, units) %in% do.call(paste, have), , drop = FALSE]
  if (nrow(miss)) {
    cli_fail(paste0("No such ", if (st$by_unit) "unit" else "sample", ": ",
                    paste(cli_unit_label(miss), collapse = ", "), ". Nothing changed"))
  }
  if (nrow(units) == 0L) {
    message("Nothing to assign")
    return(invisible(0L))
  }
  s <- cli_unit_state_switch(con, data.frame(units, stage = st$switch_stage))
  lk <- units[s$lk %in% 1, , drop = FALSE]
  if (nrow(lk)) {
    cli_fail(sprintf("Accepted samples cannot change settings: %s. Nothing changed. Unlock them first with 'mitopilot requeue %s'",
                     paste(cli_unit_label(lk), collapse = ", "), paste(cli_unit_label(lk), collapse = " ")))
  }
  if (plan) return(data.frame(units, stage = st$switch_stage, finished = s$sw %in% 2))
  n_fin <- sum(s$sw %in% 2)
  if (n_fin > 0L && !cli_confirm(sprintf("%d finished unit(s) will rerun", n_fin), yes)) {
    cli_fail("Cancelled; nothing changed")
  }
  r <- cli_opts_txn(con, assign_opts_set(con, stage, name, units, dir_out = proj$dir_out))
  message(sprintf("Assigned %s settings set '%s' to %d %s and requeued them (%d finished, will rerun)",
                  stage, name, nrow(units), if (st$by_unit) "unit(s)" else "sample(s)", n_fin))
  if (length(r$no_output)) {
    message("No assembly output under '", name, "' yet, so these samples will assemble again: ",
            paste(r$no_output, collapse = ", "))
  }
  invisible(nrow(units))
}

cli_opts_assign_cmd <- function(args) {
  p <- cli_opts_parse(args, flags = c("all", "yes"), known = "samples")
  if (is.null(p)) return(0L)
  o <- p$opts
  if (length(p$pos) != 2L) cli_fail("Usage: mitopilot opts assign STAGE SET (--samples A,B,... | --all) [--yes]")
  proj <- open_project(o[["project"]] %||% ".")
  on.exit(DBI::dbDisconnect(proj$con), add = TRUE)
  st <- cli_opts_stage(proj, p$pos[1])
  units <- NULL
  if (st$stage != "export") {
    if (!is.null(o[["samples"]]) == isTRUE(o[["all"]])) cli_fail("assign needs exactly one of --samples or --all")
    nm <- if (!is.null(o[["samples"]])) trimws(strsplit(o[["samples"]], ",")[[1]])
    units <- if (st$by_unit) {
      if (is.null(nm)) cli_live_units(proj$con) else cli_resolve_units(proj$con, nm, "annotate")[UNIT_KEY]
    } else {
      ids <- DBI::dbGetQuery(proj$con, sprintf("SELECT ID FROM %s", .opts_q(proj$con, st$sample_table)))$ID
      bad <- setdiff(nm, ids)
      if (length(bad)) {
        cli_fail(paste0("No such sample: ", paste(bad, collapse = ", "),
                        if (any(grepl(":", bad))) " (these settings apply to whole samples; give sample IDs)"))
      }
      nm %||% ids
    }
  }
  cli_opts_assign(proj, st$stage, p$pos[2], units, isTRUE(o[["yes"]]))
  0L
}

cli_opts_help <- function(args) {
  if (length(args) != 1L) cli_fail("Usage: mitopilot opts help TOOL")
  tools <- sub("\\.txt$", "", list.files(system.file("tool_help", package = "MitoPilot"), pattern = "\\.txt$"))
  if (!args[1] %in% tools) cli_fail(paste0("No bundled help for '", args[1], "'. Tools: ", paste(tools, collapse = ", ")))
  cat(read_tool_help(args[1]), "\n", sep = "")
  0L
}
