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
  reg <- opts_registry(opts_project_type(proj))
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
  if (length(args) < 2L || any(startsWith(args[1:2], "--"))) {
    cli_fail("Usage: mitopilot opts set STAGE SET [--from SET] [--KEY VALUE ...] [--yes]")
  }
  proj <- open_project(cli_opts_project_arg(args))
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
#' All checks (stage, keys, values, run in progress, locks, confirmation) run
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
  user_asm <- stage == "assemble" && ptype != "reads"
  if (is.null(cur)) {
    if (user_asm) cli_fail("New assembly settings sets cannot be made in a user-assembly project; edit the 'user' set")
    if (!valid_opts_set_name(name)) {
      cli_fail(paste0("Settings set name '", name, "' may use only letters, numbers, dots, hyphens, and underscores"))
    }
    from <- from %||% "default"
  } else if (!is.null(from)) {
    cli_fail(sprintf("Settings set '%s' already exists; --from is only for new sets", name))
  }
  src <- if (is.null(cur)) from else name
  base <- if (is.null(cur)) cli_opts_get(proj, stage, src) else cur
  row <- if (stage != "export") {
    DBI::dbGetQuery(con, sprintf("SELECT * FROM %1$s WHERE %1$s = ?", .opts_q(con, st$table)), params = list(src))
  }
  base$ref_dir <- NULL
  derive <- function(v) {
    tryCatch(opts_derive(stage, v, proj, current = row), error = function(e) cli_fail(conditionMessage(e)))
  }
  old <- derive(base)
  if ("fastp" %in% names(values) && !"dedup" %in% names(values)) base$dedup <- NULL
  merged <- utils::modifyList(base, values)
  problems <- c(.opts_registry_checks(stage, values, reg), opts_check(stage, merged, proj, strict = FALSE))
  if (length(problems)) cli_fail(paste(problems, collapse = "\n"))
  cols <- derive(merged)
  changed <- names(cols)[!vapply(names(cols), function(k) identical(old[[k]], cols[[k]]), NA)]
  refresh <- stage == "curate" && "target" %in% names(values)
  if (!is.null(cur) && !length(changed) && !refresh) {
    if (plan) return(NULL)
    message(sprintf("No changes to %s settings set '%s'", stage, name))
    return(invisible(0L))
  }
  users <- cli_opts_unlocked(con, stage, name)
  off <- names(values)[!vapply(reg$when[match(names(values), reg$key)], cli_opts_applies, NA, values = merged)]
  p <- list(stage = stage, name = name, new = is.null(cur), from = from, values = values, old = old,
            cols = cols, changed = changed, refresh = refresh, off = off, when = reg$when[match(off, reg$key)],
            users = users)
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

cli_opts_unlocked <- function(con, stage, name) {
  users <- opts_set_users(con, stage, name)
  locked <- users[users$locked, , drop = FALSE]
  if (nrow(locked)) {
    cli_fail(sprintf(paste0(
      "Settings set '%1$s' is used by accepted samples: %2$s. Nothing changed. Make a copy and assign it instead: ",
      "mitopilot opts set %3$s NEWNAME --from %1$s ..., then mitopilot opts assign %3$s NEWNAME --samples ..."),
      name, paste(cli_unit_label(locked), collapse = ", "), stage))
  }
  users
}

cli_opts_change_lines <- function(p) {
  fmt <- function(x) vapply(x, function(v) if (nzchar(v <- cli_opts_fmt(v))) v else "(empty)", "")
  c(sprintf("  %s: %s -> %s", p$changed, fmt(p$old[p$changed]), fmt(p$cols[p$changed])),
    if (p$refresh) paste0("Curation thresholds refreshed from rule set '", p$cols$target, "'"),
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

# Settings file: `opts export`, `opts apply`, `init --settings` ----

CLI_OPTS_FILE_KEYS <- c("mitopilot", "project_type", "quality_checks", "export_template", "sets", "assignments")

cli_opts_few <- function(x, n = 10L) {
  if (length(x) <= n) paste(x, collapse = ", ") else paste0(paste(x[seq_len(n)], collapse = ", "), ", and ", length(x) - n, " more")
}

#' Settings file of a project, as a list ready for JSON
#' @noRd
cli_opts_file_build <- function(proj) {
  con <- proj$con
  ptype <- opts_project_type(proj)
  st <- opts_stages(ptype)
  reg <- opts_registry(ptype)
  qs <- project_settings(con)
  sets <- list()
  for (s in st$stage) {
    r <- reg[reg$stage == s & !is.na(reg$column), ]
    sets[[s]] <- list()
    for (n in list_opts_sets(con, s, ptype)$set) {
      v <- get_opts_set(con, s, n)
      v <- v[intersect(r$key, names(v))]
      for (k in intersect(r$key[r$type == "flag"], names(v))) v[[k]] <- .opts_truthy(v[[k]])
      sets[[s]][[n]] <- v
    }
  }
  side <- st[st$stage != "export" & !st$by_unit, ]
  unit <- st[st$by_unit, ]
  ids <- DBI::dbGetQuery(con, "SELECT ID FROM assemble ORDER BY ID")$ID
  a <- data.frame(ID = ids)
  for (j in seq_len(nrow(side))) {
    d <- DBI::dbGetQuery(con, sprintf("SELECT ID, %s AS v FROM %s", .opts_q(con, side$table[j]), .opts_q(con, side$sample_table[j])))
    a[[side$stage[j]]] <- d$v[match(ids, d$ID)]
  }
  u <- DBI::dbGetQuery(con, sprintf("SELECT ID, path, scaffold, %s FROM annotate ORDER BY ID, path, scaffold",
                                    paste(.opts_q(con, unit$table), collapse = ", ")))
  names(u)[match(unit$table, names(u))] <- unit$stage
  us <- split(u, u$ID)
  drop_na <- function(l) l[!vapply(l, function(z) is.na(z[1]), NA)]
  rows <- list()
  for (i in seq_along(ids)) {
    base <- drop_na(as.list(a[i, , drop = FALSE]))
    uu <- us[[ids[i]]]
    if (is.null(uu)) {
      rows[[length(rows) + 1L]] <- base
    } else if (nrow(unique(uu[unit$stage])) == 1L) {
      rows[[length(rows) + 1L]] <- c(base, drop_na(as.list(uu[1, unit$stage])))
    } else {
      for (k in seq_len(nrow(uu))) {
        rows[[length(rows) + 1L]] <- c(base["ID"], as.list(uu[k, c("path", "scaffold")]), base[-1], drop_na(as.list(uu[k, unit$stage])))
      }
    }
  }
  list(mitopilot = as.character(utils::packageVersion("MitoPilot")), project_type = ptype,
       quality_checks = list(min_coverage = qs$min_mean_depth, accept_linear = qs$accept_linear),
       export_template = export_last_template(con), sets = sets, assignments = rows)
}

cli_opts_file_read <- function(file) {
  if (!file.exists(file)) cli_fail(paste0("Settings file not found: ", file))
  x <- tryCatch(jsonlite::fromJSON(file, simplifyVector = FALSE),
                error = function(e) cli_fail(paste0("Could not read settings file ", file, ": ", conditionMessage(e))))
  if (!is.list(x) || (length(x) && is.null(names(x)))) cli_fail(paste0("Settings file ", file, " must hold one JSON object"))
  bad <- setdiff(names(x), CLI_OPTS_FILE_KEYS)
  if (length(bad)) {
    cli_fail(sprintf("Unknown entry '%s' in settings file %s. Entries: %s", bad[1], file, paste(CLI_OPTS_FILE_KEYS, collapse = ", ")))
  }
  x
}

# One set from the file, typed for the registry: null is blank text, or "keep" for other types
cli_opts_file_values <- function(raw, r) {
  out <- list()
  for (k in names(raw)) {
    z <- raw[[k]]
    if (is.list(z)) z <- unlist(z)
    t <- r$type[r$key == k]
    if (is.null(z)) {
      if (!length(t)) out[k] <- list(NA) else if (t %in% c("text", "choice")) out[k] <- list("")
      next
    }
    out[k] <- list(z)
  }
  out
}

cli_opts_same <- function(a, b, type) {
  if (!length(type)) return(FALSE)
  if (.opts_blank(a) || .opts_blank(b)) return(.opts_blank(a) && .opts_blank(b))
  switch(type,
    int = , num = isTRUE(as.numeric(a) == as.numeric(b)),
    flag = .opts_truthy(a) == .opts_truthy(b),
    identical(as.character(a), as.character(b))
  )
}

#' Problems in a settings file that need no project, only its type
#' @param have named list, stage -> set names the project has
#' @noRd
cli_opts_file_problems <- function(x, ptype, have) {
  out <- character()
  add <- function(...) out <<- c(out, sprintf(...))
  if (!is.null(x$project_type) && !identical(x$project_type, ptype)) {
    add("The settings file is for a '%s' project; this project is '%s'", paste(x$project_type, collapse = ","), ptype)
  }
  qc <- x$quality_checks
  if (!is.null(qc) && !is.list(qc)) {
    add("quality_checks: must be an object with min_coverage and accept_linear")
    qc <- NULL
  }
  for (k in setdiff(names(qc), c("min_coverage", "accept_linear"))) {
    add("quality_checks: unknown entry '%s'. Entries: min_coverage, accept_linear", k)
  }
  mc <- qc$min_coverage
  if (!is.null(mc) && !(is.numeric(mc) && length(mc) == 1L && isTRUE(mc >= 0))) add("quality_checks min_coverage: must be a number, 0 or more")
  al <- qc$accept_linear
  if (!is.null(al) && !(is.logical(al) && length(al) == 1L && !is.na(al))) add("quality_checks accept_linear: must be true or false")
  st <- opts_stages(ptype)
  reg <- opts_registry(ptype)
  sets <- x$sets
  if (!is.null(sets) && (!is.list(sets) || (length(sets) && is.null(names(sets))))) {
    add("sets: must be an object of stages")
    sets <- NULL
  }
  known <- have
  for (s in names(sets)) {
    if (!s %in% st$stage) {
      add("Unknown settings stage '%s'. Stages for this project: %s", s, paste(st$stage, collapse = ", "))
      next
    }
    r <- reg[reg$stage == s, ]
    for (n in names(sets[[s]])) {
      if (!valid_opts_set_name(n)) {
        add("%s settings set name '%s' may use only letters, numbers, dots, hyphens, and underscores", s, n)
        next
      }
      if (s == "assemble" && ptype != "reads" && !n %in% have$assemble) {
        add("New assembly settings sets cannot be made in a user-assembly project: '%s'; edit the 'user' set", n)
      }
      raw <- sets[[s]][[n]]
      if (!is.list(raw) || (length(raw) && is.null(names(raw)))) {
        add("%s settings set '%s': must be an object of settings", s, n)
        next
      }
      p <- .opts_registry_checks(s, cli_opts_file_values(raw, r), r)
      if (length(p)) out <- c(out, paste0("In ", s, " settings set '", n, "': ", p))
      known[[s]] <- union(known[[s]], n)
    }
  }
  et <- x$export_template
  if (!is.null(et) && !(is.character(et) && length(et) == 1L && et %in% known$export)) {
    add("export_template '%s' is not a header template in the file or the project", paste(et, collapse = ","))
  }
  stages <- setdiff(st$stage, "export")
  seen <- list()
  for (i in seq_along(x$assignments)) {
    a <- x$assignments[[i]]
    id <- if (is.list(a)) a$ID
    if (!is.character(id) || length(id) != 1L) {
      add("assignments entry %d: needs an ID", i)
      next
    }
    for (k in setdiff(names(a), c("ID", "path", "scaffold", stages))) {
      add("assignments %s: unknown entry '%s'. Entries: ID, path, scaffold, %s", id, k, paste(stages, collapse = ", "))
    }
    if (is.null(a$path) != is.null(a$scaffold)) add("assignments %s: give both path and scaffold, or neither", id)
    for (s in intersect(names(a), stages)) {
      nm <- a[[s]]
      if (!(is.character(nm) && length(nm) == 1L && nm %in% known[[s]])) {
        add("assignments %s: %s settings set '%s' is not in the file or the project", id, s, paste(nm, collapse = ","))
      } else if (is.null(a$path)) {
        k <- paste(s, id)
        if (!is.null(seen[[k]]) && seen[[k]] != nm) add("assignments %s: two different %s settings sets ('%s' and '%s')", id, s, seen[[k]], nm)
        seen[[k]] <- nm
      }
    }
  }
  out
}

#' Everything a settings file would change, after every check; writes nothing
#' @noRd
cli_opts_file_plan <- function(proj, x) {
  con <- proj$con
  ptype <- opts_project_type(proj)
  st <- opts_stages(ptype)
  reg <- opts_registry(ptype)
  have <- stats::setNames(lapply(st$stage, function(s) list_opts_sets(con, s, ptype)$set), st$stage)
  probs <- cli_opts_file_problems(x, ptype, have)
  if (length(probs)) cli_fail(paste(c("The settings file has problems; nothing changed:", probs), collapse = "\n  "))
  cli_opts_idle(proj)
  errs <- character()
  try_plan <- function(expr) tryCatch(expr, mitopilot_cli_error = function(e) {
    errs <<- c(errs, conditionMessage(e))
    NULL
  })

  qs <- project_settings(con)
  qc <- list()
  mc <- x$quality_checks$min_coverage
  if (!is.null(mc) && !isTRUE(mc == qs$min_mean_depth)) qc$min_mean_depth <- c(qs$min_mean_depth, mc)
  al <- x$quality_checks$accept_linear
  if (!is.null(al) && al != qs$accept_linear) qc$accept_linear <- c(qs$accept_linear, al)
  tmpl <- x$export_template
  if (identical(tmpl, export_last_template(con))) tmpl <- NULL

  changes <- list()
  for (s in names(x$sets)) {
    r <- reg[reg$stage == s, ]
    for (n in names(x$sets[[s]])) {
      v <- cli_opts_file_values(x$sets[[s]][[n]], r)
      base <- get_opts_set(con, s, n) %||% get_opts_set(con, s, "default")
      v <- v[!vapply(names(v), function(k) cli_opts_same(v[[k]], base[[k]], r$type[r$key == k]), NA)]
      if (n %in% have[[s]] && !length(v)) next
      p <- try_plan(cli_opts_change(proj, s, n, v, plan = TRUE))
      if (!is.null(p)) changes[[length(changes) + 1L]] <- p
    }
  }

  asg <- x$assignments
  ids <- DBI::dbGetQuery(con, "SELECT ID FROM assemble")$ID
  aid <- vapply(asg, function(a) a$ID, "")
  skipped <- unique(setdiff(aid, ids))
  moves <- list()
  for (j in which(st$stage != "export")) {
    s <- st$stage[j]
    key <- if (st$by_unit[j]) UNIT_KEY else "ID"
    cur <- DBI::dbGetQuery(con, sprintf("SELECT %s, %s AS cur FROM %s", paste(.opts_q(con, key), collapse = ", "),
                                        .opts_q(con, st$table[j]), .opts_q(con, st$sample_table[j])))
    want <- do.call(rbind, lapply(asg, function(a) {
      if (is.null(a[[s]]) || !a$ID %in% ids) return(NULL)
      if (!st$by_unit[j]) return(data.frame(ID = a$ID, set = a[[s]]))
      if (is.null(a$path)) {
        u <- cur[cur$ID == a$ID, UNIT_KEY, drop = FALSE]
        return(if (nrow(u)) data.frame(u, set = a[[s]]))
      }
      data.frame(ID = a$ID, path = a$path, scaffold = a$scaffold, set = a[[s]])
    }))
    if (is.null(want)) next
    want <- unique(want)
    wk <- do.call(paste, want[key])
    ck <- do.call(paste, cur[key])
    miss <- !wk %in% ck
    skipped <- union(skipped, cli_unit_label(want[miss, key, drop = FALSE]))
    want <- want[!miss, , drop = FALSE]
    wk <- wk[!miss]
    dup <- unique(wk[duplicated(wk)])
    if (length(dup)) {
      errs <- c(errs, sprintf("assignments name two different %s settings sets for: %s", s,
                              cli_opts_few(cli_unit_label(want[match(dup, wk), key, drop = FALSE]))))
      next
    }
    cs <- cur$cur[match(wk, ck)]
    want <- want[is.na(cs) | want$set != cs, , drop = FALSE]
    for (nm in unique(want$set)) {
      u <- want[want$set == nm, key, drop = FALSE]
      m <- try_plan(cli_opts_assign(proj, s, nm, u, plan = TRUE))
      if (!is.null(m)) moves[[length(moves) + 1L]] <- list(stage = s, name = nm, units = u, plan = m)
    }
  }
  if (length(errs)) cli_fail(paste(c("The settings file cannot be applied; nothing changed:", errs), collapse = "\n  "))

  rq <- do.call(rbind, c(
    lapply(changes, function(p) {
      if (nrow(p$users)) data.frame(stage = st$switch_stage[st$stage == p$stage], unit = cli_unit_label(p$users), finished = p$users$finished)
    }),
    lapply(moves, function(m) data.frame(stage = m$plan$stage, unit = cli_unit_label(m$plan), finished = m$plan$finished))
  ))
  if (is.null(rq)) rq <- data.frame(stage = character(), unit = character(), finished = logical())
  fin <- tapply(rq$finished, paste(rq$stage, rq$unit), any)
  list(qc = qc, template = tmpl, changes = changes, moves = moves, skipped = skipped,
       n_requeue = length(fin), n_finished = sum(fin))
}

cli_opts_file_print <- function(pl, con) {
  lines <- character()
  for (k in names(pl$qc)) {
    shown <- if (k == "accept_linear") ifelse(pl$qc[[k]], "yes", "no") else pl$qc[[k]]
    lines <- c(lines, sprintf("Quality checks %s: %s -> %s", c(min_mean_depth = "min_coverage", accept_linear = "accept_linear")[[k]],
                              shown[1], shown[2]))
  }
  if (!is.null(pl$template)) lines <- c(lines, sprintf("Active export header template: %s -> %s", export_last_template(con), pl$template))
  for (p in pl$changes) {
    lines <- c(lines, if (p$new) sprintf("New %s settings set '%s' (from '%s')", p$stage, p$name, p$from)
                      else sprintf("%s settings set '%s'", p$stage, p$name), cli_opts_change_lines(p))
  }
  for (m in pl$moves) {
    lines <- c(lines, sprintf("Assign %s settings set '%s' to %d %s: %s", m$stage, m$name, nrow(m$units),
                              if (is.null(m$units$path)) "sample(s)" else "unit(s)", cli_opts_few(cli_unit_label(m$units))))
  }
  if (!length(lines)) lines <- "No changes"
  if (pl$n_requeue) lines <- c(lines, sprintf("%d unit(s) will be requeued (%d finished, will rerun)", pl$n_requeue, pl$n_finished))
  if (length(pl$skipped)) lines <- c(lines, paste0("Samples in the file that are not in the project (skipped): ", cli_opts_few(pl$skipped)))
  for (l in lines) message(l)
}

#' Check a settings file against a project, print the change list, and apply it in one transaction
#' @param fresh TRUE for a project just made: nothing has run, so no notes about old output
#' @noRd
cli_opts_file_apply <- function(proj, x, yes = FALSE, dry = FALSE, fresh = FALSE) {
  con <- proj$con
  pl <- cli_opts_file_plan(proj, x)
  cli_opts_file_print(pl, con)
  if (dry || !(length(pl$qc) || !is.null(pl$template) || length(pl$changes) || length(pl$moves))) return(invisible(pl))
  if (pl$n_finished > 0L && !cli_confirm(sprintf("%d finished unit(s) will rerun", pl$n_finished), yes)) {
    cli_fail("Cancelled; nothing changed")
  }
  quiet <- function(expr) withCallingHandlers(expr, message = function(m) {
    if (fresh || !startsWith(conditionMessage(m), "No assembly output")) invokeRestart("muffleMessage")
  })
  cli_opts_txn(con, quiet({
    for (k in names(pl$qc)) set_project_setting(con, k, pl$qc[[k]][2])
    for (p in pl$changes) cli_opts_change(proj, p$stage, p$name, p$values, yes = TRUE)
    if (!is.null(pl$template)) cli_opts_assign(proj, "export", pl$template, NULL, yes = TRUE)
    for (m in pl$moves) cli_opts_assign(proj, m$stage, m$name, m$units, yes = TRUE)
  }))
  message(sprintf("Applied the settings file (%d unit(s) requeued, %d finished, will rerun)", pl$n_requeue, pl$n_finished))
  invisible(pl)
}

cli_opts_export <- function(args) {
  p <- cli_opts_parse(args)
  if (is.null(p)) return(0L)
  if (length(p$pos) > 1L) cli_fail("Usage: mitopilot opts export [FILE]")
  proj <- open_project(p$opts[["project"]] %||% ".")
  on.exit(DBI::dbDisconnect(proj$con), add = TRUE)
  txt <- jsonlite::toJSON(cli_opts_file_build(proj), auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = NA)
  if (length(p$pos)) {
    writeLines(txt, p$pos[1])
    message("Wrote settings file: ", p$pos[1])
  } else {
    cat(txt, "\n", sep = "")
  }
  0L
}

cli_opts_apply <- function(args) {
  p <- cli_opts_parse(args, flags = c("dry-run", "yes"))
  if (is.null(p)) return(0L)
  if (length(p$pos) != 1L) cli_fail("Usage: mitopilot opts apply FILE [--dry-run] [--yes]")
  x <- cli_opts_file_read(p$pos[1])
  proj <- open_project(p$opts[["project"]] %||% ".")
  on.exit(DBI::dbDisconnect(proj$con), add = TRUE)
  cli_opts_file_apply(proj, x, yes = isTRUE(p$opts$yes), dry = isTRUE(p$opts$dry_run))
  0L
}
