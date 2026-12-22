#' Search GenBank again: which samples can queue a fresh search, and why not
#'
#' Checks run in a fixed order and the first that applies wins. Grouped
#' queries only, so large projects stay fast.
#'
#' @param con database connection
#' @param dir_out project output directory
#' @param ids sample IDs
#'
#' @return data.frame(ID, state, message, short), one row per ID in `ids`.
#'   `state` is "ready", "queued", "interrupted", "locked", "unpicked",
#'   "not_finished", "no_contigs", "missing_output", "blast_off" or "too_short".
#' @noRd
blast_redo_plan <- function(con, dir_out, ids) {
  a <- DBI::dbGetQuery(con, paste(
    "SELECT a.ID, a.assemble_switch, a.assemble_lock, a.blast_switch, b.run_blast,",
    "COALESCE(o.min_assembly_length, 500) AS min_len, m.n, m.max_len",
    "FROM assemble a",
    "LEFT JOIN blast_opts b ON b.blast_opts = a.blast_opts",
    "LEFT JOIN assemble_opts o ON o.assemble_opts = a.assemble_opts",
    "LEFT JOIN (SELECT ID, COUNT(*) AS n, MAX(COALESCE(length_raw, length)) AS max_len",
    "FROM assemblies WHERE path > 0 GROUP BY ID) m ON m.ID = a.ID"
  ))
  a <- a[match(ids, a$ID), , drop = FALSE]
  stale <- stale_assemble_dirs(con, dir_out, ids = ids, pending_only = FALSE)$ID
  interrupted <- a$assemble_switch %in% 4 & a$blast_switch %in% 2
  state <- dplyr::case_when(
    a$assemble_lock %in% 1 ~ "locked",
    ids %in% auto_unpicked(con, ids) ~ "unpicked",
    !a$assemble_switch %in% c(2, 3) & !interrupted ~ "not_finished",
    is.na(a$n) ~ "no_contigs",
    ids %in% stale ~ "missing_output",
    !a$run_blast %in% 1 ~ "blast_off",
    a$max_len < a$min_len ~ "too_short",
    a$blast_switch %in% 1 ~ "queued",
    interrupted ~ "interrupted",
    .default = "ready"
  )
  msg <- c(
    locked = "This sample is locked, so the pipeline will not search for it. Unlock it first.",
    unpicked = "This multi-method sample has no result picked yet. Pick one with Compare and pick first; the search then uses the picked contigs.",
    not_finished = "This sample is %s. Only finished samples (Success or Failed) can search again; otherwise the search runs as part of the assembly.",
    no_contigs = "This sample has no contigs to search. Set it to Ready to run to assemble it again.",
    missing_output = "This sample's assembly files are not on disk, so there is nothing to search. Set it to Ready to run to assemble it again.",
    blast_off = "BLAST is turned off in this sample's BLAST options, so the pipeline would not search. Turning it on sets the sample to Ready to run, and the next update assembles and searches it.",
    too_short = "None of this sample's contigs reaches the minimum assembly length, so there is nothing to search.",
    interrupted = "The last GenBank search for this sample was stopped before it finished. It runs again on the next update."
  )
  short <- c(
    locked = "locked; unlock first",
    unpicked = "multi-method, no result picked yet",
    not_finished = "not finished; the search runs with its assembly",
    no_contigs = "no contigs",
    missing_output = "assembly files not on disk",
    blast_off = "BLAST turned off in its BLAST options",
    too_short = "no contig reaches the minimum assembly length",
    queued = "already queued",
    interrupted = "search interrupted; runs again on the next update"
  )
  message <- unname(msg[state])
  nf <- state == "not_finished"
  label <- vapply(as.character(a$assemble_switch[nf]),
                  function(k) MP_STATE_META[[k]]$label %||% "not finished", "")
  message[nf] <- sprintf(message[nf], label)
  data.frame(ID = ids, state = state, message = message, short = unname(short[state]))
}

#' A sample's GenBank reference accession, NA when it has none
#'
#' A failed reference download keeps its accession and adds a `[ref]` note.
#' @param accession,notes `assemble.blast_accession` and `assemble.assemble_notes`
#' @noRd
sample_ref <- function(accession, notes) {
  none <- accession %in% c("", "NO HIT") | grepl("[ref]", notes, fixed = TRUE)
  ifelse(none, NA_character_, accession)
}

#' Facts the Search GenBank again confirm window needs, per sample
#'
#' @param con database connection
#' @param ids sample IDs
#'
#' @return data.frame(ID, accession, hand_ref, has_scaffold, join_on,
#'   join_queued, annotated), one row per ID in `ids`. `hand_ref` names the
#'   reference(s) chosen by hand, NA when there are none.
#' @noRd
blast_redo_context <- function(con, ids) {
  a <- DBI::dbGetQuery(con, paste(
    "SELECT a.ID, a.assemble_notes, a.blast_accession, a.blast_accession_auto, a.join_switch, o.join_scaffolds,",
    "EXISTS (SELECT 1 FROM annotate n WHERE n.ID = a.ID AND n.annotate_switch IN (2, 3)) AS annotated",
    "FROM assemble a LEFT JOIN assemble_opts o ON o.assemble_opts = a.assemble_opts"
  ))
  a <- a[match(ids, a$ID), , drop = FALSE]
  asm <- DBI::dbGetQuery(con, "SELECT ID, path, scaffold FROM assemblies")
  joined <- intersect(ids, asm$ID[asm$path %in% 0])
  asm <- asm[asm$ID %in% joined & asm$path > 0, , drop = FALSE]
  has <- function(x) !is.na(x) & nzchar(x)
  ovr <- DBI::dbGetQuery(con, "SELECT ID, accession FROM blast_ref_override ORDER BY ID, path, scaffold")
  ovr <- vapply(split(ovr$accession, ovr$ID), function(x) and_list(unique(x)), "")
  data.frame(
    ID = ids,
    accession = sample_ref(a$blast_accession, a$assemble_notes),
    hand_ref = dplyr::case_when(
      ids %in% names(ovr) ~ unname(ovr[ids]),
      has(a$blast_accession) & has(a$blast_accession_auto) &
        a$blast_accession != a$blast_accession_auto ~ a$blast_accession
    ),
    has_scaffold = ids %in% redo_join_eligible_ids(joined, asm),
    join_on = a$join_scaffolds %in% 1,
    join_queued = a$join_switch %in% 1,
    annotated = a$annotated %in% 1
  )
}

#' Title, text, and style of the Search GenBank again confirm window
#'
#' @param plan [blast_redo_plan()] rows of the selection
#' @param context [blast_redo_context()] rows of (at least) the ready samples
#'
#' @return list(title, text, danger, ids), or NULL when no sample is ready
#' @noRd
blast_redo_confirm <- function(plan, context) {
  ids <- plan$ID[plan$state == "ready"]
  if (!length(ids)) return(NULL)
  cx <- context[match(ids, context$ID), , drop = FALSE]
  n <- length(ids)
  p <- shiny::tags$p
  if (n == 1L) {
    acc <- cx$accession
    has_acc <- !is.na(acc) && nzchar(acc)
    title <- "Search GenBank again"
    body <- list(
      p(paste0("On the next update, the pipeline searches GenBank again for the contigs of ", ids,
               " and downloads the best match as its GenBank reference. If the assembly is in several contigs and",
               " joining is on, it then joins them using that reference. Nothing is assembled again: your contigs, edits, and",
               " ignore choices are kept, unless the sample has a scaffold or is joined into one.")),
      p(paste0("When the search starts, the sample's current GenBank reference",
               if (has_acc) paste0(" (", acc, ")"),
               " is cleared. If nothing is found, the sample is left with no reference.")),
      if (!is.na(cx$hand_ref)) {
        many <- grepl(" and ", cx$hand_ref, fixed = TRUE)
        p(paste0("You chose ", cx$hand_ref, " as this sample's reference", if (many) "s", " by hand. ",
                 if (many) "They are" else "It is", " cleared when the search starts, even if nothing is found."))
      },
      if (cx$has_scaffold && cx$join_on) p(paste(
        "This sample has a scaffold. It is deleted now, which brings back all of its contigs, including ones",
        "you had ignored. The pipeline builds a new one from the new GenBank reference. If no reference is found, or the contigs cannot be joined, they stay separate.",
        "Cancelling the search does not bring the scaffold back.")),
      if (cx$has_scaffold && !cx$join_on) p(paste(
        "This sample has a scaffold. It is deleted now, because it was built on the current GenBank",
        "reference. This brings back all of its contigs, including ones you had ignored. Joining is turned off in this sample's assembly settings, so build a new scaffold by",
        "hand after the search. Cancelling the search does not bring the scaffold back.")),
      if (cx$join_queued) p("The queued pipeline join is cancelled; the search joins the contigs itself."),
      if (cx$annotated) p(paste("This sample was annotated before, using the earlier GenBank reference or none.",
                                "Annotate it again after the search."))
    )
  } else {
    line <- function(which, one, many) {
      k <- ids[which]
      if (!length(k)) return(NULL)
      p(paste0(mp_n(length(k), "sample"), " ", if (length(k) == 1L) one else many, ": ",
               paste(k, collapse = ", "), "."))
    }
    title <- paste("Search GenBank again for", mp_n(n, "sample"))
    body <- list(
      p(paste0("On the next update, the pipeline searches GenBank again for the contigs of ", mp_n(n, "sample"),
               " and downloads each best match as the sample's GenBank reference. Samples whose assembly is in",
               " several contigs, and that have joining on, are then joined using that reference. Nothing is assembled again: contigs,",
               " edits, and ignore choices are kept, unless a sample has a scaffold or is joined into one.")),
      p(paste("When the search starts, each sample's current GenBank reference is cleared.",
              "A sample with no match is left with no reference.")),
      line(!is.na(cx$hand_ref),
           "has a GenBank reference chosen by hand. It is cleared when the search starts, even if nothing is found",
           "have a GenBank reference chosen by hand. These are cleared when the search starts, even if nothing is found"),
      line(cx$has_scaffold,
           paste("has a scaffold. This scaffold is deleted now, which brings back all of its contigs, including",
                 "ones you had ignored. Where joining is on, the pipeline builds a new one if it can; otherwise",
                 "the contigs stay separate. Where it is off, build it again by hand after the search. Cancelling",
                 "the search does not bring it back"),
           paste("have a scaffold. These scaffolds are deleted now, which brings back all of their contigs,",
                 "including ones you had ignored. Where joining is on, the pipeline builds new ones if it can;",
                 "otherwise the contigs stay separate. Where it is off, build them again by hand after the search.",
                 "Cancelling the search does not bring them back")),
      line(cx$join_queued,
           "had a queued pipeline join; it is cancelled, and the search joins the contigs itself",
           "had a queued pipeline join; these are cancelled, and the search joins the contigs itself"),
      line(cx$annotated,
           "was annotated before. Annotate it again after the search",
           "were annotated before. Annotate them again after the search")
    )
  }
  refused <- plan[plan$state != "ready", , drop = FALSE]
  if (nrow(refused)) {
    why <- unique(refused$short)
    body <- c(body, list(p("Not queued:"), shiny::tags$ul(lapply(why, function(s) {
      shiny::tags$li(paste0(paste(refused$ID[refused$short == s], collapse = ", "), ": ", s))
    }))))
  }
  list(title = title, text = shiny::tags$div(body), danger = any(!is.na(cx$hand_ref) | cx$has_scaffold), ids = ids)
}

#' Delete a sample's scaffold and bring back its contigs
#'
#' What the details window's "Delete scaffold" does: removes the path 0 row and
#' its two files, the junction rows, un-ignores the contigs, refreshes the
#' summary, unlocks the sample, and clears the edit and join notes.
#'
#' @param con database connection
#' @param dir_out project output directory
#' @param ID sample ID
#'
#' @return (invisibly) the one-row update written to `assemble`
#' @noRd
delete_scaffold <- function(con, dir_out, ID) {
  a <- DBI::dbGetQuery(con, "SELECT assemble_opts, paths, assemble_notes FROM assemble WHERE ID = ?",
                       params = list(ID))
  DBI::dbExecute(con, "DELETE FROM assemblies WHERE ID = ? AND path = 0", params = list(ID))
  DBI::dbExecute(con, "UPDATE assemblies SET ignore = 0 WHERE ID = ?", params = list(ID))
  unlink(file.path(dir_out, ID, "assemble", a$assemble_opts,
                   paste0(ID, c("_assembly_0.fasta", "_assembly_0_coverageStats.csv"))))
  store_scaffold_junctions(con, ID, NULL)
  summ <- refresh_assemble_summary(con, ID)
  update <- data.frame(
    ID = ID,
    paths = abs(a$paths),
    assemble_lock = 0L,
    length = summ$length, scaffolds = summ$scaffolds,
    assemble_notes = stringr::str_trim(strip_edit_note(a$assemble_notes %|NA|% "")),
    join_notes = NA_character_
  )
  DBI::dbExecute(con, "UPDATE assemble SET paths = ?, assemble_lock = 0, assemble_notes = ?, join_notes = NULL
                       WHERE ID = ?", params = list(update$paths, update$assemble_notes, ID))
  invisible(update)
}

#' Queue a fresh GenBank search for the ready samples among `ids`
#'
#' A scaffold is deleted first, and a queued join-only redo is cancelled,
#' because the search's own join replaces both.
#'
#' @param con database connection
#' @param dir_out project output directory
#' @param ids sample IDs; only those [blast_redo_plan()] calls ready change
#'
#' @return (invisibly) the queued IDs
#' @noRd
queue_blast_redo <- function(con, dir_out, ids) {
  plan <- blast_redo_plan(con, dir_out, ids)
  ready <- plan$ID[plan$state == "ready"]
  if (!length(ready)) return(invisible(ready))
  cx <- blast_redo_context(con, ready)
  for (id in cx$ID[cx$has_scaffold]) delete_scaffold(con, dir_out, id)
  DBI::dbExecute(con, "UPDATE assemble SET blast_switch = 1, join_switch = NULL WHERE ID = ?",
                 params = list(ready))
  invisible(ready)
}

#' Cancel a queued GenBank search
#'
#' @param con database connection
#' @param ID sample ID
#' @noRd
cancel_blast_redo <- function(con, ID) {
  DBI::dbExecute(con, "UPDATE assemble SET blast_switch = NULL WHERE ID = ?", params = list(ID))
  drop_requeue_note(con, ID)
}

# Written by the pipeline (sqlBlastRedoInterrupted) after a stopped search; untrue once
# that search is cancelled
REQUEUE_SENTENCE <- " It is queued again and runs on the next update."
drop_requeue_note <- function(con, ids) {
  DBI::dbExecute(con, "UPDATE assemble SET assemble_notes = replace(assemble_notes, ?, '') WHERE ID = ?",
                 params = list(rep(REQUEUE_SENTENCE, length(ids)), ids))
}
