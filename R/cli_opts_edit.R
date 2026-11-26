# `mitopilot opts edit`: menus over the same checks and writes as `opts set` and `opts assign`

CLI_OPTS_STAGE_LABELS <- c(
  pre = "read trimming and filtering (fastp)", assemble = "assembly", blast = "reference search (BLAST)",
  circularize = "circularizing linear assemblies", `find-mito` = "finding mitochondrial contigs",
  annotate = "gene annotation", curate = "curation of the annotations", orf = "open reading frame (ORF) search",
  export = "export headers and checks"
)

cli_opts_edit <- function(args) {
  p <- cli_opts_parse(args)
  if (is.null(p)) return(0L)
  if (length(p$pos) > 1L) cli_fail("Usage: mitopilot opts edit [STAGE]")
  if (!cli_is_interactive()) {
    cli_fail(paste("The settings editor needs a terminal. Without one, change settings with",
                   "'mitopilot opts set' or apply a settings file with 'mitopilot opts apply'."))
  }
  proj <- open_project(p$opts[["project"]] %||% ".")
  on.exit(DBI::dbDisconnect(proj$con), add = TRUE)
  cli_opts_idle(proj)
  stage <- p$pos[1]
  if (is.na(stage)) {
    s <- opts_stages(opts_project_type(proj))$stage
    stage <- cli_ask("Which settings do you want to edit? Type a number:",
                     c(stats::setNames(paste0(s, ": ", CLI_OPTS_STAGE_LABELS[s]), s), " quit" = "Quit"))
    if (stage == " quit") return(0L)
  }
  st <- cli_opts_stage(proj, stage)
  repeat {
    pick <- cli_opts_edit_pick(proj, st)
    if (is.null(pick)) return(0L)
    r <- cli_opts_edit_loop(proj, st, pick$name, pick$from, p$opts[["project"]])
    if (!identical(r, "back")) return(r)
  }
}

cli_opts_edit_pick <- function(proj, st) {
  stage <- st$stage
  l <- list_opts_sets(proj$con, stage, opts_project_type(proj))
  use <- if (stage == "export") {
    ifelse(l$active, "active header template", "not active")
  } else {
    sprintf("used by %d %s", l$n_samples, if (st$by_unit) "unit(s)" else "sample(s)")
  }
  ch <- c(stats::setNames(paste0(l$set, "  (", use, ")"), l$set),
          if (!(stage == "assemble" && opts_project_type(proj) != "reads")) {
            c(" new" = "New settings set (starts as a copy of an existing one)")
          },
          " quit" = "Quit")
  repeat {
    name <- cli_ask(sprintf("Which %s settings set? Type a number:", stage), ch)
    if (name == " quit") return(NULL)
    if (name != " new") {
      err <- tryCatch({
        cli_opts_unlocked(proj$con, stage, name)
        NULL
      }, mitopilot_cli_error = conditionMessage)
      if (is.null(err)) return(list(name = name, from = NULL))
      message(err, if (" new" %in% names(ch)) "\nOr choose 'New settings set' below to make the copy here.")
      next
    }
    repeat {
      new <- trimws(cli_readline("Name for the new set (letters, numbers, dots, hyphens, underscores; Enter to go back): "))
      if (!nzchar(new)) break
      if (new %in% l$set) {
        message("There is already a set called '", new, "'. Type another name.")
      } else if (!valid_opts_set_name(new)) {
        message("Use only letters, numbers, dots, hyphens, and underscores, with no spaces.")
      } else {
        break
      }
    }
    if (!nzchar(new)) next
    from <- if (nrow(l) == 1L) l$set else {
      cli_ask(sprintf("Copy which set into '%s'? Type a number:", new), stats::setNames(l$set, l$set))
    }
    return(list(name = new, from = from))
  }
}

cli_opts_edit_list <- function(stage, name, from, reg, vis, v, pending) {
  val <- vapply(vis, function(j) cli_opts_fmt(v[[reg$key[j]]], reg$type[j]), "")
  def <- vapply(vis, function(j) cli_opts_fmt(reg$default[[j]], reg$type[j]), "")
  shown <- function(x) ifelse(nzchar(x), x, "(empty)")
  off <- setdiff(names(pending), reg$key[vis])
  message(paste(c(
    "",
    sprintf("%s settings set '%s'%s", stage, name, if (is.null(from)) "" else sprintf(" (new, copied from '%s')", from)),
    "Type a setting's number to see what it does and change it.",
    paste0(format(paste0(seq_along(vis), ")"), justify = "right"), " ", format(reg$key[vis]), "  ", shown(val),
           ifelse(val == def, "  (default)", paste0("  (default: ", shown(def), ")")),
           ifelse(reg$key[vis] %in% names(pending), "  * changed", "")),
    if (length(off)) paste0("Also changed, but no effect with the choices above: ", paste(off, collapse = ", ")),
    if (stage == "export") {
      paste("fasta_header and fasta_header_gene belong to this template. The other export settings",
            "apply to the whole project (they are saved on 'default'), whichever template you edit.")
    }
  ), collapse = "\n"))
}

# One value from the user, typed for the registry; NULL keeps the current value
cli_opts_edit_value <- function(stage, reg, j, cur, v) {
  row <- reg[j, , drop = FALSE]
  ch <- row$choices[[1]]
  numbered <- !is.null(ch) && !any(grepl("^[0-9]+$", ch))
  shown <- function(x) ifelse(nzchar(x), x, "(blank)")
  blank <- grepl("blank", row$help, ignore.case = TRUE) || .opts_blank(row$default[[1]])
  tool <- regmatches(row$help, regexpr("(?<=mitopilot opts help )[^`]+", row$help, perl = TRUE))
  tools <- unlist(strsplit(tool, ",?\\s+or\\s+|,\\s*"))
  if (length(tools) > 1L && length(intersect(tools, unlist(v)))) tools <- intersect(tools, unlist(v))
  rng <- if (!is.na(row$min) && !is.na(row$max)) {
    sprintf(", from %s to %s", row$min, row$max)
  } else if (!is.na(row$min)) {
    paste(", at least", row$min)
  } else {
    ""
  }
  allowed <- switch(row$type,
    flag = "yes or no",
    int = paste0("a whole number", rng),
    num = paste0("a number", rng),
    choice = if (numbered) {
      paste0("one of these (type its number or its name)\n", paste(utils::capture.output(
        cat(format(paste0(seq_along(ch), ") ", shown(ch))), fill = 78, labels = " ", sep = "   ")), collapse = "\n"))
    } else {
      paste0("one of: ", paste(shown(ch), collapse = ", "))
    },
    text = if (blank) "text (type - to leave it blank)" else "text"
  )
  info <- function() {
    message(paste(c(
      "", paste0(row$key, ": ", row$help),
      paste0("Allowed: ", allowed),
      paste0("Current value: ", if (nzchar(x <- cli_opts_fmt(cur, row$type))) x else "(empty)"),
      paste0("Press Enter to keep it. Type ? to see this help again",
             if (length(tools)) paste0(", or ?? to read the ", paste(tools, collapse = " and "), " help"), ".")
    ), collapse = "\n"))
  }
  info()
  repeat {
    t <- trimws(cli_readline(sprintf("New value for %s: ", row$key)))
    if (!nzchar(t)) return(NULL)
    if (t == "?") {
      info()
      next
    }
    if (t == "??") {
      message(if (length(tools)) paste(vapply(tools, read_tool_help, ""), collapse = "\n\n") else "This setting has no tool help.")
      next
    }
    lt <- tolower(t)
    n <- suppressWarnings(as.numeric(t))
    val <- switch(row$type,
      flag = if (lt %in% c("y", "yes", "true", "1", "on")) TRUE else if (lt %in% c("n", "no", "false", "0", "off")) FALSE,
      int = if (!is.na(n) && n == round(n)) n,
      num = if (!is.na(n)) n,
      choice = {
        m <- match(lt, tolower(ch))
        if (!is.na(m)) ch[m] else if (t == "-" && "" %in% ch) "" else if (numbered && isTRUE(n %in% seq_along(ch))) ch[n]
      },
      if (t == "-" && blank) "" else t
    )
    if (is.null(val)) {
      message(switch(row$type, flag = "Type yes or no.", int = "Type a whole number.", num = "Type a number.",
                     "Type one of the numbers or names listed above."))
      next
    }
    problems <- .opts_registry_checks(stage, stats::setNames(list(val), row$key), reg)
    if (!length(problems)) return(val)
    message(paste(problems, collapse = "\n"), "\nTry again, or press Enter to keep the current value.")
  }
}

cli_opts_edit_opt <- function(opt, v) {
  v <- as.character(v)
  if (grepl("^[A-Za-z0-9._/:,+@%=-]+$", v) && !startsWith(v, "-")) paste(opt, v) else paste0(opt, "=", shQuote(v))
}

cli_opts_edit_loop <- function(proj, st, name, from, project_arg) {
  stage <- st$stage
  reg <- cli_opts_reg(proj, stage)
  base <- get_opts_set(proj$con, stage, from %||% name)
  base$ref_dir <- NULL
  pending <- list()
  repeat {
    v <- utils::modifyList(base, pending)
    if (stage == "pre") {
      # show what saving stores: the fastp text decides dedup unless dedup itself was changed
      m <- v
      if (!is.null(pending[["fastp"]]) && is.null(pending[["dedup"]])) m$dedup <- NULL
      v$fastp <- opts_derive("pre", m, proj)$fastp
      v$dedup <- identical(v$fastp, opts_derive("pre", list(fastp = v$fastp, dedup = TRUE), proj)$fastp)
    }
    vis <- which(vapply(reg$when, cli_opts_applies, NA, values = v))
    cli_opts_edit_list(stage, name, from, reg, vis, v, pending)
    a <- tolower(trimws(cli_readline(sprintf(
      "Type a number (1-%d), s to save, b to go back to the list of sets, or q to quit: ", length(vis)))))
    if (a == "b") {
      if (!length(pending) || cli_confirm(sprintf("Go back and throw away %d unsaved change(s)?", length(pending)))) {
        return("back")
      }
    } else if (a == "q") {
      if (!length(pending) || cli_confirm(sprintf("Quit and throw away %d unsaved change(s)?", length(pending)))) {
        message("Nothing was saved.")
        return(0L)
      }
    } else if (a == "s") {
      if (cli_opts_edit_save(proj, st, name, from, pending, reg, project_arg)) return(0L)
    } else {
      i <- suppressWarnings(as.integer(a))
      if (is.na(i) || i < 1L || i > length(vis)) {
        message(sprintf("Type a number from 1 to %d, s, b, or q.", length(vis)))
        next
      }
      j <- vis[i]
      k <- reg$key[j]
      val <- cli_opts_edit_value(stage, reg, j, v[[k]], v)
      if (is.null(val)) next
      pending[[k]] <- if (!cli_opts_same(val, base[[k]], reg$type[j])) val
      if (stage == "curate" && k == "target" && !is.null(pending[["target"]])) {
        message("The curation thresholds will be refreshed from rule set '", val, "' when you save.")
      }
    }
  }
}

# TRUE when saved; FALSE returns to the settings list
cli_opts_edit_save <- function(proj, st, name, from, pending, reg, project_arg) {
  stage <- st$stage
  u <- opts_set_users(proj$con, stage, name)
  if (any(u$locked)) {
    message(sprintf("Cannot save: samples that use '%s' have been accepted: %s. Nothing was saved.%s",
                    name, paste(cli_unit_label(u[u$locked, , drop = FALSE]), collapse = ", "),
                    if (stage == "assemble" && opts_project_type(proj) != "reads") "" else
                      "\nType b to go back and choose 'New settings set' to save your changes as a copy."))
    return(FALSE)
  }
  p <- tryCatch(cli_opts_change(proj, stage, name, pending, from, plan = TRUE), mitopilot_cli_error = function(e) {
    message("Cannot save yet:\n", conditionMessage(e), "\nNothing was saved. Fix the setting and type s again, or q to quit.")
    FALSE
  })
  if (isFALSE(p)) return(FALSE)
  if (is.null(p)) {
    message("No changes to save.")
    return(FALSE)
  }
  lines <- cli_opts_change_lines(p)
  ref <- startsWith(lines, "Curation thresholds")
  unit <- if (st$by_unit) "unit(s)" else "sample(s)"
  n <- nrow(p$users)
  fin <- sum(p$users$finished)
  message(paste(c(
    "",
    if (p$new) sprintf("New %s settings set '%s', copied from '%s':", stage, name, from)
    else sprintf("Changes to %s settings set '%s':", stage, name),
    if (!length(p$changed)) "  (no changes: an exact copy)",
    sub("^Curation thresholds refreshed", "Curation thresholds will be refreshed", lines),
    if (n) sprintf("%d %s use this set and will be queued to run again (%d already finished).", n, unit, fin)
  ), collapse = "\n"))
  if (!cli_confirm(if (fin) sprintf("Save, and rerun %d finished %s?", fin, unit) else "Save these changes?")) {
    message("Not saved. You can keep editing.")
    return(FALSE)
  }
  withCallingHandlers(cli_opts_change(proj, stage, name, pending, from, yes = TRUE), message = function(m) {
    if (sub("\n$", "", conditionMessage(m)) %in% lines[!ref]) invokeRestart("muffleMessage")
  })
  args <- c(if (p$new) paste("--from", from), vapply(names(pending), function(k) {
    opt <- paste0("--", gsub("_", "-", k))
    if (reg$type[reg$key == k] != "flag") cli_opts_edit_opt(opt, pending[[k]])
    else if (.opts_truthy(pending[[k]])) opt else sub("^--", "--no-", opt)
  }, ""))
  proj_arg <- if (!is.null(project_arg)) paste(" --project", shQuote(project_arg))
  cmds <- paste0("mitopilot opts set ", stage, " ", name, paste0(" ", args, collapse = ""), proj_arg)
  if (p$new && stage == "export") {
    if (cli_confirm(sprintf("Make '%s' the active template?", name))) {
      cli_opts_assign(proj, "export", name, NULL, yes = TRUE)
      cmds <- c(cmds, paste0("mitopilot opts assign export ", name, proj_arg))
    }
  } else if (p$new) {
    repeat {
      a <- cli_ask(sprintf("Use '%s' for which samples now? Type a number:", name),
                   c(all = "All samples", some = "Only the samples I type", none = "None for now"))
      if (a == "none") break
      sel <- "--all"
      sel_args <- sel
      if (a == "some") {
        ids <- gsub("\\s", "", cli_readline(paste0("Sample IDs, separated by commas",
                                                   if (st$by_unit) " (ID:path:scaffold picks one assembly)", ": ")))
        if (!nzchar(ids)) next
        sel <- cli_opts_edit_opt("--samples", ids)
        sel_args <- c("--samples", ids)
      }
      ok <- tryCatch({
        cli_opts_assign_cmd(c(stage, name, sel_args, "--project", proj$path))
        TRUE
      }, mitopilot_cli_error = function(e) {
        message(conditionMessage(e))
        FALSE
      })
      if (ok) {
        cmds <- c(cmds, paste0("mitopilot opts assign ", stage, " ", name, " ", sel, proj_arg))
        break
      }
    }
  }
  message("\nThe same change as ", if (length(cmds) > 1L) "commands" else "a command",
          if (is.null(project_arg)) " (run inside the project folder)", ":\n", paste0("  ", cmds, collapse = "\n"))
  TRUE
}
