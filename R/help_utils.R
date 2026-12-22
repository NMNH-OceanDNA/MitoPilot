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
#' @noRd
mp_pset_label <- function(noun = "samples") {
  mp_help_label("Parameter set name:", mp_help_bullets(
    paste0("A named, reusable set of options for the selected ", noun, "."),
    "Tick Edit to change values. Type a new name to make a new set.",
    paste0("Saving sets the selected ", noun, " to Ready to run.")
  ))
}

#' Help popovers for the multi-method "Compare and pick" window
#' @noRd
auto_compare_help <- function() {
  list(
    shape = mp_help_bullets(
      "The topology you expect for this genome: circular or linear. Most animal mitogenomes are circular.",
      "Changing it only reorders the results and their notes. Nothing is rerun.",
      "Saved on the multi-method option set, so it covers every sample on that set."
    ),
    columns = mp_help_bullets(
      "Recommended: the result that did best on the checks. Its notes still list any problems, and any usable result can be picked.",
      "Length (vs BLAST hit): total length, and how much longer or shorter it is than the result's own top BLAST hit, linked in the cell. Results can have different top hits.",
      "Repeats: the longest repeated stretch. A long one can mean part of the genome was assembled twice.",
      "Depth: read depth along the assembly and its mean. Spikes or dips can point to a problem.",
      "Error: average read error rate against the assembly.",
      "Compared with other results: how this result differs from each other result, as base pair differences, small gaps, and large gaps (stretches it has extra or is missing). Blank when no comparison was saved.",
      "Checks not available: no checks were saved for this result, so only its topology counts toward the suggestion.",
      "GenBank reference: open \"Alignment to GenBank reference\" below the table to see the results lined up on a GenBank reference. When there are several references, pick one from the list there. This only changes the view."
    ),
    keep = paste(
      "Tick the methods whose results should be annotated, then save. Only a method that gave one contig can be kept;",
      "to get there, open the method's Details and ignore its other contigs or paths.",
      "Keep at least two, or select one method instead. Methods left out are not annotated and do not appear in Annotate;",
      "unlock the sample here to change the choice."
    ),
    pick_annot = paste(
      "Compare the multi-method results and pick one.",
      "Each method's contig is annotated; pick one before editing, locking, or export."
    ),
    annot_cols = mp_help_bullets(
      "PCGs, tRNAs, rRNAs: how many of each gene type were annotated on the method's contig.",
      "Missing and Extra: expected genes not found on the contig, and genes found more often than expected. Gene names are shown when there are three or fewer.",
      "Internal stops: protein-coding genes with a stop codon inside them. Blank means unknown (no protein was saved for this contig).",
      "Warnings: how many annotation warnings the method's contig carries.",
      "Tinted cells are worse than the best method in that column.",
      "Recommended here weighs, in order: circular if expected, right length, fewest missing genes, fewest internal stops, then repeats, coverage, and error. If results still tie, the one with the fewest Extra genes, then the fewest Warnings, is recommended.",
      "A method whose annotation did not finish has blank columns and cannot be selected."
    ),
    genes = "Show or hide the genes under each row (PCG, rRNA, tRNA; red outline: internal stop)",
    side_by_side = mp_help_bullets(
      "One row per gene, one column per method. A cell gives the length and a check mark, a short problem tag, \"not found\", \"not annotated\" while that method waits for annotation, or \"annotation failed\".",
      "Differences only lists genes where the methods disagree on presence, copies, parts, length, strand, start or stop codon, or checks. Start and end positions do not count, since each assembler starts a circular contig at a different base.",
      "Click a gene to see each method's copies, then, for PCGs and rRNAs, an alignment of the methods and their reference sequences.",
      "The line above the alignment says whether the methods are identical; click a difference to scroll to it."
    )
  )
}

#' Help for the Assemble "Assembly:" filter and hover text for the shape tags
#' @noRd
assemble_shape_help <- function() {
  list(
    filter = mp_help_bullets(
      "Single contig or scaffold: one contig, a scaffold MitoPilot built by joining contigs, or a consensus built from several paths.",
      "Fragmented: at least one path is in several contigs.",
      "Multiple paths: the assembler gave more than one version of the genome.",
      "Other: any sample that is not at Success, such as not run yet, running, or failed. Also a sample with all of its contigs ignored, and a multi-method sample with no result picked.",
      "Ignored contigs and paths are not counted. A sample that is both fragmented and has several paths shows under either choice."
    ),
    contigs = "The assembly is in several contigs. In Details, join them into a scaffold or ignore the ones you do not want, or keep them as separate records",
    paths = "The assembler gave several versions of the genome (paths). Keep one in Details",
    scaffold = "Scaffold built in MitoPilot by joining contigs",
    consensus = "Consensus built in MitoPilot from several paths"
  )
}

#' Help popover for Search GenBank again in the assembly details window
#' @noRd
blast_redo_help <- function() {
  mp_help_bullets(
    "Searches GenBank again for this sample's contigs and downloads the best match as its GenBank reference. If the assembly is in several contigs and joining is on, the contigs are then joined using that reference.",
    "Nothing is assembled again: contigs, edits, and ignore choices are kept, unless the sample has a scaffold or is joined into one.",
    "It runs on the next update. A scaffold the sample already has is deleted when you confirm. When the search starts, the sample's GenBank reference is cleared, even one you chose by hand; if nothing is found, the sample is left with no reference.",
    "To search for several samples, select them in the Assemble table and use Search GenBank again in the toolbar.",
    "Saving new BLAST options does not do this: it sets the samples to Ready to run, and the next update assembles them again."
  )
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
#' @param prefix prepended to the icon and panel ids
#' @return a span with the icon link and its hidden help popover
#' @noRd
tool_help_icon <- function(tool,
                           label = paste(tool, "options"),
                           session = shiny::getDefaultReactiveDomain(),
                           intro = NULL,
                           prefix = "") {
  ns <- session$ns
  input_id <- paste0(prefix, "help_", tool)
  panel_id <- paste0(prefix, "help_panel_", tool)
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
