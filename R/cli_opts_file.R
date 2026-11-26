# Settings file: `opts export`, `opts apply`, `init --settings`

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
