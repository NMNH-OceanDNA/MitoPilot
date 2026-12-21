#' Brief inline help text shown directly under an options-modal field
#'
#' Renders a small muted paragraph (the existing `text-muted` convention) to sit
#' immediately below an input. Optionally appends a "(learn more)" link to the
#' MitoPilot documentation or an external tool page.
#'
#' @param ... help text (character/tags), one short sentence.
#' @param href optional URL to link out to.
#' @param link_text label for the trailing link (default "learn more").
#' @param id optional element id (namespace via `ns()`) so the help can be
#'   shown/hidden together with the field it describes.
#' @return a `tags$p` element.
#' @noRd
opts_help <- function(..., href = NULL, link_text = "learn more", id = NULL,
                      nested = FALSE) {
  inner <- list(...)
  if (!is.null(href)) {
    inner <- c(inner, list(
      " (",
      shiny::tags$a(href = href, target = "_blank", rel = "noopener", link_text),
      ")"
    ))
  }
  # The default negative top margin snugs the help under a sibling input. When
  # the help is appended INSIDE the input's container (nested = TRUE), that
  # negative margin overlaps the input box, so use a small positive margin.
  margin_top <- if (nested) "2px" else "-6px"
  shiny::tags$p(
    id = id,
    class = "text-muted mp-help-text",
    style = paste0("margin-top: ", margin_top, "; margin-bottom: 14px;"),
    inner
  )
}

#' Small "?" icon that opens a help popover on click or keyboard focus
#'
#' The one help affordance: a grey `circle-question` always means "click for
#' a popover". The popover itself is wired up once in `custom.js` for every
#' `[data-toggle="mp-popover"]` on the page, so this works inside modals and
#' inside dynamically rendered UI with no server code.
#'
#' @param text help text, one or two sentences (HTML allowed).
#' @param label optional name of the thing being explained, used in the
#'   accessible name.
#' @return a focusable button carrying the popover content.
#' @noRd
mp_help_tip <- function(text, label = NULL) {
  name <- if (is.null(label)) "Show help" else paste("Show help for", label)
  # a span, not a button: shinyjs::disabled() on a field would switch a button off
  shiny::tags$span(
    role = "button", tabindex = "0",
    class = "mp-help-icon",
    `data-toggle` = "mp-popover",
    `data-content` = as.character(text),
    `aria-label` = name,
    shiny::tags$i(class = "fa-solid fa-circle-question", `aria-hidden` = "true")
  )
}

#' Help popover content as a short bullet list
#' @param ... one string (or tag) per bullet.
#' @noRd
mp_help_bullets <- function(...) {
  as.character(shiny::tags$ul(class = "mp-help-list", lapply(Filter(Negate(is.null), list(...)), shiny::tags$li)))
}

#' A checkbox with a help popover beside it
#'
#' The icon sits beside the checkbox, not in its label: the invisible input of
#' a pretty checkbox covers the label and would swallow the click.
#' @param box the checkbox tag.
#' @param ... one string (or tag) per bullet.
#' @param label name of the thing explained, for the accessible name.
#' @noRd
mp_check_help <- function(box, ..., label = NULL) {
  shiny::div(class = "mp-check-help", box, mp_help_tip(mp_help_bullets(...), label = label))
}

#' "Parameter set name:" label with its help popover
#' @param noun what the set applies to ("samples" or "assemblies").
#' @param status_id namespaced output id for the live name check, see
#'   `mp_pset_name_check()`.
#' @noRd
mp_pset_label <- function(noun = "samples", status_id = NULL) {
  shiny::tagList(
    mp_help_label("Parameter set name:", mp_help_bullets(
      paste0("A named, reusable set of options for the selected ", noun, "."),
      "Tick Edit to change values. Type a new name to make a new set.",
      "Names use letters, numbers, dots, underscores, and hyphens only.",
      paste0("Saving sets the selected ", noun, " to Ready to run.")
    )),
    if (!is.null(status_id)) shiny::uiOutput(status_id)
  )
}

#' Check a parameter set name
#' @return NULL when the name is fine, otherwise a message naming the
#'   characters that are not allowed.
#' @noRd
opts_name_problem <- function(name) {
  if (length(name) != 1 || is.na(name) || !nzchar(name)) return(NULL)
  bad <- unique(strsplit(gsub("[A-Za-z0-9._-]", "", name), "")[[1]])
  if (!length(bad)) return(NULL)
  bad[grepl("\\s", bad)] <- "space"
  paste0(
    "Invalid character in name: ", paste(unique(bad), collapse = " "),
    ". Use only letters, numbers, dots, underscores, and hyphens."
  )
}

#' Green/amber/red status line shown beside an input
#' @param res list with `message` and `level` ("ok", "warn", "error"), or `ok`.
#' @noRd
render_hdr_status <- function(res) {
  style_for <- switch(
    res$level %||% if (isTRUE(res$ok)) "ok" else "error",
    ok    = list(cls = "mp-fg-success", ic = "circle-check"),
    warn  = list(cls = "mp-fg-warning", ic = "triangle-exclamation"),
    error = list(cls = "mp-fg-danger", ic = "circle-xmark")
  )
  shiny::span(
    class = style_for$cls,
    style = "font-size: var(--mp-fs-meta);",
    shiny::icon(style_for$ic), " ", res$message
  )
}

#' Selectize options for a parameter set name box
#'
#' Bad names cannot be added, and the text being typed is sent to
#' `mp_pset_name_check()` so the message shows before "Add".
#' @param typing_id namespaced input id that receives the typed text.
#' @noRd
mp_pset_selectize_opts <- function(typing_id) {
  send <- function(val) {
    I(sprintf("function(s) { Shiny.setInputValue('%s', %s); }", typing_id, val))
  }
  list(
    create = TRUE, maxItems = 1,
    createFilter = "^[A-Za-z0-9._-]+$",
    onType = send("s"), onBlur = send("''")
  )
}

#' Field checks for the options windows
#'
#' Each returns a `function(value, input)` giving NULL or a message, for the
#' `checks` argument of `mp_pset_name_check()`.
#' @param when optional `function(input)`; the check only applies when TRUE.
#' @noRd
opts_chk <- function(check, when = NULL) {
  function(v, input) {
    if (is.null(v) || (!is.null(when) && !isTRUE(when(input)))) return(NULL)
    check(v)
  }
}

#' @rdname opts_chk
#' @noRd
opts_chk_num <- function(min = 1, max = Inf, whole = TRUE, when = NULL) {
  opts_chk(function(v) {
    range <- if (is.finite(max)) paste0(" from ", min, " to ", max) else paste0(" of ", min, " or more")
    if (!is.numeric(v) || is.na(v) || v < min || v > max || (whole && v != round(v))) {
      paste0("Enter a ", if (whole) "whole ", "number", range, ".")
    }
  }, when)
}

# names the disallowed characters found in `v`, or NULL
#' @noRd
opts_bad_chars_msg <- function(v, re) {
  bad <- unique(regmatches(v, gregexpr(re, v))[[1]])
  if (!length(bad)) return(NULL)
  bad[bad == "\n"] <- "line break"
  bad[bad %in% c(" ", "\t")] <- "space"
  bad <- unique(bad)
  paste0("Invalid character", if (length(bad) > 1) "s", ": ", paste(bad, collapse = ", "))
}

# tool flags pasted inside a quoted R command (annotate.nf, orf.nf)
#' @rdname opts_chk
#' @noRd
opts_chk_quoted <- function(when = NULL) {
  opts_chk(function(v) {
    opts_bad_chars_msg(v, .mtr_bad_chars_re)
  }, when)
}

# tool flags pasted straight onto a shell command line (single quotes allowed)
#' @rdname opts_chk
#' @noRd
opts_chk_shell <- function(when = NULL) {
  opts_chk(function(v) {
    msg <- opts_bad_chars_msg(v, "[\"`$;|&<>\\\\\n]")
    if (!is.null(msg)) return(msg)
    if (lengths(regmatches(v, gregexpr("'", v, fixed = TRUE))) %% 2 == 1) {
      "Single quotes must come in pairs."
    }
  }, when)
}

# a web address, or a file or folder that exists
#' @rdname opts_chk
#' @noRd
opts_chk_path <- function(when = NULL) {
  opts_chk(function(v) {
    v <- trimws(v)
    if (is.na(v) || !nzchar(v) || grepl("^(https?|ftp)://\\S+$", v)) return(NULL)
    if (grepl("\\s", v)) return("The path cannot contain spaces.")
    if (!file.exists(v)) "No file or folder found at this path."
  }, when)
}

#' Live checks for an options window, call once per set in a module server
#'
#' Shows a status line by the name box, for the text being typed or else the
#' chosen name, and disables Save for a bad name. A bad name that matches a
#' set already saved in the project only warns, unless `strict`. While Edit is
#' ticked, each field in `checks` also gets a message under its box and keeps
#' Save disabled until fixed.
#' @param key the set, e.g. "assemble_opts"; also its input id and `rv` table.
#' @param strict block bad names even when already saved (name is a folder).
#' @param checks named list, input id -> `function(value, input)`, see `opts_chk()`.
#' @return a function giving the current field problems, named by input id.
#' @noRd
mp_pset_name_check <- function(key, input, output, rv, strict = FALSE, checks = list(),
                               session = shiny::getDefaultReactiveDomain()) {
  typing <- paste0(key, "_typing")
  check <- function(name) {
    msg <- opts_name_problem(name)
    if (is.null(msg)) return(NULL)
    saved <- !strict && any(grepl(name, rv[[key]][[key]], fixed = TRUE))
    list(level = if (saved) "warn" else "error", message = msg)
  }
  output[[paste0(key, "_status")]] <- shiny::renderUI({
    res <- check(if (shiny::isTruthy(input[[typing]])) input[[typing]] else input[[key]])
    if (!is.null(res)) render_hdr_status(res)
  })

  fields <- lapply(stats::setNames(nm = names(checks)), function(id) {
    msg <- shiny::reactive({
      if (isTRUE(input[[paste0("edit_", key)]])) checks[[id]](input[[id]], input)
    })
    shiny::observe({
      sid <- session$ns(paste0(id, "_status"))
      shiny::removeUI(paste0("#", sid), immediate = TRUE)
      if (!is.null(msg())) {
        shiny::insertUI(
          paste0("#", session$ns(id)), "afterEnd", immediate = TRUE,
          ui = shiny::div(id = sid, render_hdr_status(list(level = "error", message = msg())))
        )
      }
    })
    msg
  })
  problems <- function() Filter(Negate(is.null), lapply(fields, function(f) f()))

  shiny::observe({
    shinyjs::toggleState(
      paste0("update_", key),
      condition = !identical(check(input[[key]])$level, "error") && !length(problems())
    )
  })
  invisible(problems)
}

#' A field or column label with a help popover beside it
#'
#' @param label the visible label text.
#' @param tip help text for the popover.
#' @noRd
mp_help_label <- function(label, tip) {
  shiny::tagList(label, mp_help_tip(tip, label = label))
}

#' Read a bundled tool help text file
#'
#' @param tool short name (matches `inst/tool_help/<tool>.txt`)
#' @return character scalar with the file contents, or a fallback message
#' @noRd
read_tool_help <- function(tool) {
  f <- system.file("tool_help", paste0(tool, ".txt"), package = "MitoPilot")
  if (!nzchar(f) || !file.exists(f)) {
    return("Help for this tool is not bundled in this build.")
  }
  paste(readLines(f, warn = FALSE), collapse = "\n")
}

#' Small inline "?" icon that toggles an in-place popover with the tool's
#' bundled --help text
#'
#' Use inside any opts modal next to the textInput that takes that tool's args.
#' The help text is rendered into a hidden popover that sits inside the same
#' modal and is shown/hidden client-side (custom.js), so opening help never tears down the
#' options modal (and therefore never discards unsaved edits).
#'
#' @param tool short name (matches inst/tool_help/<tool>.txt)
#' @param label optional tooltip label (default: tool name + "options")
#' @param session current Shiny session (defaults to the calling reactive
#'   context's session). Required to namespace input IDs correctly.
#' @return a span with the icon link and its hidden help popover
#' @noRd
tool_help_icon <- function(tool,
                           label = paste(tool, "options"),
                           session = shiny::getDefaultReactiveDomain(),
                           intro = NULL) {
  ns <- session$ns
  input_id <- paste0("help_", tool)
  panel_id <- paste0("help_panel_", tool)
  shiny::tags$span(
    style = "position: relative; display: inline-block;",
    # a span, not a button: shinyjs::disabled() on a field would switch a button off
    shiny::tags$span(
      role = "button", tabindex = "0", id = ns(input_id), class = "mp-help-icon",
      `data-toggle` = "mp-tool-help", `aria-expanded` = "false",
      `aria-label` = paste("Show", label, "documentation"),
      shiny::tags$i(class = "fa-solid fa-circle-question", `aria-hidden` = "true")
    ),
    shiny::tags$div(
      id = ns(panel_id),
      class = "mp-tool-help-popover",
      style = paste(
        "display: none; position: absolute; z-index: 1080;",
        "left: 0; top: 1.6em; width: 720px; max-width: 90vw;",
        "max-height: 50vh; overflow-y: auto; text-align: left;",
        "font-weight: normal; background: var(--mp-surface);",
        "border: 1px solid var(--mp-border);",
        "border-radius: var(--mp-radius); box-shadow: 0 4px 16px rgba(0,0,0,0.2);",
        "padding: 10px;"
      ),
      if (!is.null(intro)) shiny::div(class = "mp-tool-help-intro", intro),
      shiny::tags$pre(
        style = paste(
          "white-space: pre-wrap; font-size: var(--mp-fs-meta); margin: 0;",
          "background: transparent; border: none; padding: 0;"
        ),
        read_tool_help(tool)
      )
    )
  )
}
