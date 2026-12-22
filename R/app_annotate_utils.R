#' Per-unit annotate frame (one row per (ID, path, scaffold) annotation unit)
#'
#' Multi-assembly: a locked sample can carry more than one annotation unit, each
#' its own row in the Annotate table. This returns one row per non-ignored unit,
#' with the full per-unit detail the table and annotation editor need. Wrapped by
#' [fetch_annotate_data] (adds the details/output actions + column order).
#'
#' @param session reactive session
#' @noRd
fetch_annotate_units <- function(session = getDefaultReactiveDomain()) {
  db <- session$userData$con

  annotate <- dplyr::tbl(db, "annotate")

  # Only locked samples advance; poor_blast_ref (ref-fetch status) is per sample.
  assemble <- dplyr::tbl(db, "assemble") |>
    dplyr::filter(assemble_lock == 1) |>
    dplyr::select(ID, dplyr::any_of("poor_blast_ref"))

  taxa <- dplyr::tbl(db, "samples") |>
    dplyr::select(ID, Taxon)

  # Export state is per unit, so a fragmented sample's scaffolds can legitimately
  # carry different groups / export times rather than one broadcast sample value.
  export_state <- dplyr::tbl(db, "export") |>
    dplyr::select(ID, path, scaffold, export_group, export_time_stamp)

  # Per-unit annotations rollup (warnings + ORF count) keyed on the unit.
  annotations <- dplyr::tbl(db, "annotations") |>
    dplyr::select(ID, path, scaffold, type, warnings, tool, gene, pos1) |>
    dplyr::collect() |>
    dplyr::arrange(pos1) |>
    dplyr::group_by(ID, path, scaffold) |>
    dplyr::summarise(
      warnings_details = warnings[!is.na(warnings) & warnings != ""] |>
        paste(collapse = "; "),
      ORFCount = sum(type == "ORF"),
      tf = list(tool_feature_summary(dplyr::pick(gene, pos1, tool, type), session$userData$user_annot)),
      toolCount = tf[[1]]$n,
      toolGenes = tf[[1]]$genes,
      .groups = "drop"
    ) |>
    dplyr::select(-tf)

  # use_orffinder per sample, to blank the ORF count when ORF finding is off
  orf_enabled <- dplyr::tbl(db, "annotate") |>
    dplyr::select(ID, path, scaffold, orf_opts) |>
    dplyr::left_join(dplyr::tbl(db, "orf_opts"), by = "orf_opts") |>
    dplyr::select(ID, path, scaffold, use_orffinder) |>
    dplyr::collect()

  # Per-unit assembly facts: raw length, topology, and THIS scaffold's own BLAST
  # hit. Each scaffold/unit is independent, so BLAST is per scaffold (from
  # assemblies), not the sample-level assemble.blast_*. The ignore!=1 filter (via
  # the inner join) gates units to a non-ignored assembly (annotate can retain
  # stale rows after a Path-0 join, whose assemblies are ignore=1).
  assemblies_unit <- dplyr::tbl(db, "assemblies") |>
    dplyr::filter(ignore != 1) |>
    dplyr::select(ID, path, scaffold, length_raw, asm_topology = topology, dplyr::any_of("contig_hash")) |>
    dplyr::collect() |>
    # Resolved reference: the user's per-unit override if set, else this scaffold's
    # own BLAST top hit. Shared with the Export table, synteny default and export
    # note so all four name the same reference.
    dplyr::left_join(unit_ref_facts(db), by = c("ID", "path", "scaffold"))

  # contigs of multi-method results left out of annotation are not shown
  left_out <- DBI::dbGetQuery(db, paste("SELECT a.ID, a.path, a.scaffold FROM annotate a WHERE NOT",
                                        auto_kept_sql("a")))

  dplyr::inner_join(annotate, assemble, by = "ID") |>
    dplyr::left_join(taxa, by = "ID") |>
    dplyr::left_join(export_state, by = c("ID", "path", "scaffold")) |>
    dplyr::collect() |>
    .specimen_status_join(db) |>
    dplyr::inner_join(assemblies_unit, by = c("ID", "path", "scaffold")) |>
    dplyr::anti_join(left_out, by = c("ID", "path", "scaffold")) |>
    dplyr::left_join(annotations, by = c("ID", "path", "scaffold")) |>
    dplyr::left_join(orf_enabled, by = c("ID", "path", "scaffold")) |>
    # topology: curated (annotate) value once validated, else the assembly's.
    dplyr::mutate(topology = dplyr::coalesce(topology, asm_topology)) |>
    dplyr::select(
      annotate_lock,
      annotate_switch,
      ID,
      path,
      scaffold,
      dplyr::any_of("contig_hash"),
      Taxon,
      dplyr::any_of(c("specimen", "specimen_message", "specimen_icons")),
      ID_verified,
      annotate_opts,
      curate_opts,
      orf_opts,
      length_raw,
      length,
      topology,
      scaffolds,
      blast_accession,
      # this scaffold's own BLAST top hit; the table marks the cell when it differs
      # from the displayed (overridden) accession
      blast_accession_auto,
      blast_species,
      blast_lineage,
      blast_pident,
      blast_qcovs,
      structure,
      PCGCount,
      tRNACount,
      rRNACount,
      ORFCount,
      toolCount,
      toolGenes,
      missing,
      extra,
      warnings,
      reviewed,
      problematic,
      partial,
      time_stamp,
      export_group,
      export_time_stamp,
      annotate_notes,
      warnings_details,
      use_orffinder,
      dplyr::any_of("poor_blast_ref")
    ) |>
    # Blank the ORF count when ORF finding is disabled for the sample
    dplyr::mutate(
      ORFCount = dplyr::if_else(
        is.na(use_orffinder) | use_orffinder != 1L,
        NA_integer_,
        as.integer(ORFCount)
      )
    ) |>
    dplyr::mutate(
      toolCount = dplyr::coalesce(as.integer(toolCount), 0L),
      toolGenes = dplyr::coalesce(toolGenes, "")
    ) |>
    dplyr::select(-use_orffinder) |>
    dplyr::arrange(ID, path, scaffold) |>
    # Ref-align status is only meaningful when this unit has a real BLAST hit.
    dplyr::mutate(
      blast_ref_status = dplyr::if_else(
        is.na(blast_accession) | blast_accession == "NO HIT",
        NA_character_, poor_blast_ref
      )
    ) |>
    dplyr::relocate(blast_ref_status, .after = blast_accession) |>
    dplyr::mutate(ID_verified = dplyr::coalesce(ID_verified, "no"))
}

# Features added by MitoPilot's tools in a user-annotation project (not ORFs).
.is_tool_row <- function(tool, type) {
  !is.na(tool) & tool != "user" & !(type %in% "ORF")
}

#' Count and pos1-ordered gene list of tool-added features in one unit
#' @noRd
tool_feature_summary <- function(ann, user_annot) {
  if (!isTRUE(user_annot) || is.null(ann$tool) || nrow(ann) == 0) {
    return(list(n = 0L, genes = ""))
  }
  ann <- ann[order(ann$pos1), , drop = FALSE]
  k <- .is_tool_row(ann$tool, ann$type)
  list(n = sum(k), genes = paste(ann$gene[k], collapse = "; "))
}

#' Columns left out of the Annotate table's CSV download
#' @noRd
annotate_csv_drop <- function(user_annot) {
  c("output", "view", "poor_blast_ref", "warnings_details", "blast_accession_auto",
    "toolGenes", "auto_n", if (!isTRUE(user_annot)) "toolCount")
}

# Annotate state codes from least to most advanced
ANNOTATE_STATE_RANK <- c("0", "1", "4", "3", "2")

#' Fold the per-method unit rows of unpicked multi-method samples into one row each
#' @param units frame from [fetch_annotate_units]
#' @param unpicked sample IDs to fold
#' @noRd
annotate_fold_unpicked <- function(units, unpicked) {
  units$auto_n <- NA_integer_
  units$view <- NA_character_
  if (!any(units$ID %in% unpicked)) return(units)
  blank <- intersect(
    c("path", "scaffold", "contig_hash", "length_raw", "length", "topology", "scaffolds", "blast_accession",
      "blast_ref_status", "blast_accession_auto", "blast_species", "blast_lineage", "blast_pident",
      "blast_qcovs", "structure", "PCGCount", "tRNACount", "rRNACount", "ORFCount", "toolCount",
      "toolGenes", "missing", "extra", "warnings", "warnings_details", "reviewed", "problematic",
      "partial", "export_group", "export_time_stamp"),
    names(units))
  keep <- rep(TRUE, nrow(units))
  for (id in intersect(unpicked, units$ID)) {
    k <- which(units$ID == id)
    keep[k[-1]] <- FALSE
    sw <- as.character(units$annotate_switch[k])
    busy <- any(sw %in% c("0", "1", "4"))
    ndone <- sum(sw == "2")
    shared <- function(col) {
      v <- unique(units[[col]][k])
      if (length(v) > 1L) "mixed" else v
    }
    for (col in intersect(c("annotate_opts", "curate_opts", "orf_opts"), names(units))) {
      units[[col]][k[1]] <- shared(col)
    }
    for (col in blank) units[[col]][k[1]] <- NA
    units$annotate_switch[k[1]] <- as.integer(sw[which.min(match(sw, ANNOTATE_STATE_RANK))])
    units$annotate_lock[k[1]] <- 0L
    units$auto_n[k[1]] <- length(k)
    units$view[k[1]] <- if (!busy && ndone >= 1L) "pick" else "wait"
    units$annotate_notes[k[1]] <- if (busy) {
      paste0("Multi: ", length(k), " results, annotating")
    } else if (ndone == 0L) {
      paste0("Multi: none of ", length(k), " results annotated; unlock and pick in Assemble")
    } else if (ndone < length(k)) {
      paste0("Multi: ", ndone, " of ", length(k), " results annotated, pick one")
    } else {
      paste0("Multi: ", length(k), " results, pick one")
    }
  }
  units[keep, , drop = FALSE]
}

#' Details/output/undo cell values; folded rows keep their pick/wait view
#' @noRd
annotate_row_actions <- function(df, undo_ids = character(0)) {
  folded <- df$view %in% c("pick", "wait")
  done <- df$annotate_switch == 2 | (df$annotate_switch == 3 & !is.na(df$PCGCount %||% NA))
  df$output <- ifelse(done & !folded, "output", NA_character_)
  df$view <- ifelse(folded, df$view,
                    ifelse(!done, NA_character_, ifelse(df$ID %in% undo_ids, "undo", "details")))
  df
}

#' Icon button for an Annotate cell that sets a Shiny input to the row's sample ID
#' @noRd
annotate_id_bttn <- function(inputId, icon, title) {
  sprintf(
    "function(ci) {
      var id = String(ci.row.ID).replace(/'/g, '&#39;');
      return `<button type='button' class='icon-bttn-text grow' data-id='${id}' title='%s' aria-label='%s' ` +
        `onclick='event.stopPropagation(); Shiny.setInputValue(&#39;%s&#39;, this.dataset.id, {priority: &#39;event&#39;})'>` +
        `<i class='%s' aria-hidden='true'></i></button>`;
    }",
    mp_js_attr(title), mp_js_attr(title), inputId, icon
  )
}

#' Replace folded rows (NA path) of an update frame by one row per live unit
#' @noRd
annotate_expand_units <- function(con, upd) {
  folded <- is.na(upd$path)
  if (!any(folded)) return(upd)
  vals <- unique(upd[folded, setdiff(names(upd), c("path", "scaffold")), drop = FALSE])
  units <- annotate_row_units(con, upd[folded, , drop = FALSE])
  rbind(upd[!folded, , drop = FALSE],
        dplyr::left_join(units[units$ID %in% vals$ID, ], vals, by = "ID")[names(upd)])
}

#' Annotation units a table row acts on: its own unit, or every live unit of a folded row
#' @param con database connection
#' @param row data frame with ID, path, scaffold
#' @param cols annotate columns to return; folded rows read them from the database
#' @noRd
annotate_row_units <- function(con, row, cols = c("ID", "path", "scaffold")) {
  one <- row[!is.na(row$path), cols, drop = FALSE]
  ids <- unique(row$ID[is.na(row$path)])
  if (!length(ids)) return(as.data.frame(one))
  all <- DBI::dbGetQuery(con, paste0(
    "SELECT ", paste0("a.", cols, collapse = ", "), " FROM annotate a JOIN assemblies s ",
    "ON s.ID = a.ID AND s.path = a.path AND s.scaffold = a.scaffold ",
    "WHERE s.ignore != 1 AND ", auto_kept_sql("a"), " AND a.ID IN (",
    paste(DBI::dbQuoteString(con, ids), collapse = ","), ")"))
  rbind(as.data.frame(one), all)
}

#' Sample IDs with a locked unit among table rows (folded rows checked unit by unit)
#' @noRd
annotate_locked_ids <- function(con, rows) {
  u <- annotate_row_units(con, rows, c("ID", "path", "scaffold", "annotate_lock"))
  unique(u$ID[u$annotate_lock %in% 1])
}

#' Units of table rows d using option set `set` in column col, minus the units of sel
#' @noRd
annotate_opts_users <- function(con, d, col, set, sel) {
  u <- annotate_row_units(con, d, c("ID", "path", "scaffold", "annotate_lock", col))
  dplyr::anti_join(u[u[[col]] %in% set, , drop = FALSE], annotate_row_units(con, sel),
                   by = c("ID", "path", "scaffold"))
}

#' Drop unpicked multi-method samples from a lock update; msg names them
#' @noRd
annotate_lock_filter <- function(con, upd) {
  un <- auto_unpicked(con, unique(upd$ID))
  list(
    upd = upd[!upd$ID %in% un, , drop = FALSE],
    msg = if (length(un)) {
      paste0("Not locked: ", mp_id_list(un), ". Use Compare and pick in the Annotate table first.")
    }
  )
}

# Option set shown preselected: NA or "mixed" (folded row) fall back to the default set
opts_preselect <- function(x) {
  x[is.na(x) | x == "mixed"] <- "default"
  x
}

#' Populate the Annotate table - one row per (ID, path, scaffold) unit
#'
#' Multi-assembly: each non-ignored scaffold/path is its own annotation unit and
#' its own row (no parent/child rollup), except unpicked multi-method samples, which
#' fold to one row. Per-sample columns (Taxon, BLAST ref)
#' repeat across a sample's unit rows. `path`/`scaffold` are shown so the user can
#' tell units apart and they key every per-row action.
#'
#' @param session reactive session
#' @noRd
fetch_annotate_data <- function(session = getDefaultReactiveDomain()) {
  con <- session$userData$con
  units <- fetch_annotate_units(session)
  annotate_fold_unpicked(units, auto_unpicked(con, unique(units$ID))) |>
    annotate_row_actions(auto_undo_ids(con, locked = TRUE)) |>
    dplyr::mutate(path_shown = unit_path_shown(con, ID, path)) |>
    dplyr::arrange(dplyr::desc(time_stamp), ID, path, scaffold) |>
    # reactable renders in data-frame order: keep main's layout with path/scaffold
    # inserted right after ID.
    dplyr::select(
      dplyr::any_of(c(
        "annotate_lock", "annotate_switch", "ID", "path", "scaffold", "contig_hash", "Taxon",
        "specimen", "specimen_message", "specimen_icons",
        "ID_verified", "annotate_opts", "curate_opts", "orf_opts", "length_raw",
        "length", "topology", "scaffolds", "blast_accession", "blast_ref_status",
        "blast_accession_auto", "blast_species", "blast_lineage", "blast_pident",
        "blast_qcovs", "structure", "PCGCount", "tRNACount", "rRNACount",
        "ORFCount", "toolCount", "toolGenes", "missing", "extra", "warnings", "reviewed", "problematic",
        "partial", "time_stamp", "export_group", "export_time_stamp",
        "annotate_notes", "warnings_details", "poor_blast_ref", "output", "view"
      )),
      dplyr::everything()
    )
}

#' Get top BLASTP hits
#'
#' If blastp is not available on the path loaded in system(), set
#' options("MitoPilot.blastp" = "/path/to/blastp/executable")
#'
#' @param ref_db reference database
#' @param query query sequences
#' @param max_blast_hits Maximum number of top BLAST hits to retain (default = 10)
#'
#' @export
#'
get_top_hits_local <- function(
  ref_db = NULL,
  query = NULL,
  max_blast_hits = 10
) {
  stringr::str_glue(
    "-db {ref_db}",
    "-max_hsps 1",
    "-qcov_hsp_perc 80",
    "-max_target_seqs {BLAST_REF_CANDIDATES}",
    "-outfmt '6 salltitles evalue sseq'",
    "-query -",
    .sep = " "
  ) |>
    system2(getOption("MitoPilot.blastp", "blastp"), args = _, input = query, stdout = TRUE) |>
    purrr::map_dfr(~ {
      df <- data.frame(stringr::str_split(.x, "\\t", simplify = T))
      colnames(df) <- c("hit", "eval", "target")
      df |>
        dplyr::mutate(
          Taxon = stringr::str_extract(hit, "(?<=\\[).*?(?=\\])"),
          eval = as.numeric(eval)
        )
    }) |>
    dplyr::arrange(eval) |>
    top_similar_hits(query, max_blast_hits)
}

#' Update the annotation options
#'
#' @param rv the local reactive vals object
#' @param session current shiny session
#'
#' @noRd
annotate_opts_modal <- function(rv = NULL, session = getDefaultReactiveDomain()) {
  ns <- session$ns
  user_annot <- isTRUE(session$userData$user_annot)

  current <- list()
  # An annotate row can carry NA option sets (a unit rebuilt with nothing to
  # inherit from). Comparing against NA subsets to a row of NAs, and fromJSON()
  # then errors and takes the whole app down, so treat NA as the default set.
  sel_annotate <- opts_preselect(rv$updating$annotate_opts)
  sel_curate <- opts_preselect(rv$updating$curate_opts)
  if (length(unique(sel_annotate)) == 1) {
    current <- rv$annotate_opts[rv$annotate_opts$annotate_opts == sel_annotate[1], ]
    run_tools_on <- isTRUE(as.logical(current$run_tools %||% 0L))
    cur_params <- rv$curate_opts$params[rv$curate_opts$curate_opts == sel_curate[1]] |>
      jsonlite::fromJSON()

    showModal(
      modalDialog(
        title = mp_modal_title(
          paste("Set annotation options for", mp_n(nrow(rv$updating), "assembly"))
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          selectizeInput(
            ns("annotate_opts"),
            label = mp_pset_label("assemblies"),
            choices = rv$annotate_opts$annotate_opts,
            selected = current$annotate_opts,
            options = list(
              create = TRUE,
              maxItems = 1
            )
          ),
          div(
            class = "form-group shiny-input-container mp-opts-checkbox",
            mp_checkbox(
              ns("edit_annotate_opts"),
              label = "Edit",
              value = FALSE
            )
          )
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          div(
            style = "flex: 1",
            numericInput(
              ns("annotate_opts_cpus"), "CPUs:",
              width = "100%",
              value = current$cpus %||% numeric(0)
            ) |> shinyjs::disabled()
          ),
          div(
            style = "flex: 1",
            numericInput(
              ns("annotate_opts_memory"), "Memory (GB):",
              width = "100%",
              value = current$memory %||% numeric(0)
            ) |> shinyjs::disabled()
          )
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          div(
            style = "flex: 1",
            selectizeInput(
              ns("start_gene"),
              label = "Starting gene for circular assemblies:",
              choices = c("(none)" = "", MITO_GENE_CHOICES),
              selected = dplyr::coalesce(current$start_gene[1], ""),
              width = "100%",
              options = list(
                create = FALSE,
                maxItems = 1,
                allowEmptyOption = TRUE
              )
            ) |> shinyjs::disabled()
          )
        ),
        opts_help("Circular mitogenomes are rotated to begin at this gene, giving a ",
                  "consistent start position across samples (e.g. tRNA-Phe in vertebrates)."),
        if (user_annot) {
          div(
            id = ns("run_tools_box"),
            mp_check_help(
              mp_checkbox(
                ns("run_tools"),
                label = "Run annotation tools",
                value = run_tools_on
              ) |> shinyjs::disabled(),
              "Adds features the tools find that your annotation lacks.",
              "Never replaces or trims your features. A tool feature that overlaps one of yours is dropped.",
              "Curation still checks every feature, yours included.",
              label = "Run annotation tools"
            )
          )
        },
        # Annotation tools section, boxed off from the surrounding options.
        div(
          id = ns("tools_box"),
          class = if (user_annot && !run_tools_on) "shinyjs-hide",
          style = paste(
            "border: 1px solid #ddd; border-radius: 6px;",
            "padding: 12px 14px 4px; margin: 8px 0 14px;"
          ),
        tags$div(
          style = "font-weight: bold; margin-bottom: 8px;",
          mp_help_label("Annotation tools", mp_help_bullets(
            "Tool priority: when tools disagree, the higher-priority tool wins and the others only fill gaps.",
            "Genes and rRNAs: MITOS2 > MitoFinder. tRNAs: tRNAscan-SE > ARWEN > ARAGORN > MITOS2."
          ))
        ),
        mp_checkbox(
          ns("use_mitos"),
          label = "Use MITOS2",
          value = isTRUE(as.logical(current$use_mitos %||% 1L))
        ) |> shinyjs::disabled(),
        div(
          id = ns("mitos_opts_box"),
          textInput(
            ns("mitos_opts"),
            label = tagList("MITOS2 options:", tool_help_icon("mitos", intro = tagList(
              "Main annotator for genes, tRNAs, and rRNAs. The options box takes extra MITOS2 flags. ",
              "--best keeps only the top-scoring of overlapping predictions. ",
              tags$a(href = "http://mitos2.bioinf.uni-leipzig.de/index.py",
                     target = "_blank", rel = "noopener", "Learn more")))),
            value = current$mitos_opts %||% character(0),
            width = "100%"
          ) |> shinyjs::disabled()
        ),
        div(
          id = ns("mitos_best_box"),
          style = "display: flex; flex-flow: row nowrap; align-items: center; margin-bottom: 8px;",
          mp_checkbox(
            ns("use_mitos_best"),
            label = "Keep only best of overlapping predictions (--best)",
            value = isTRUE(as.logical(current$use_mitos_best %||% 1L))
          ) |> shinyjs::disabled()
        ),
        div(
          id = ns("rescue_no_trna_box"),
          mp_check_help(
            mp_checkbox(
              ns("rescue_no_trna"),
              label = "Rescue rRNAs/PCGs lost to tRNA overlap",
              value = isTRUE(as.logical(current$rescue_no_trna %||% 1L))
            ) |> shinyjs::disabled(),
            "Runs MITOS2 a second time without tRNA prediction, to recover rRNAs and PCGs it drops when a tRNA overlaps them.",
            "Adds some runtime.",
            label = "Rescue rRNAs/PCGs"
          )
        ),
        div(
          id = ns("mitos_ref_box"),
          div(
            style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
            div(
              style = "flex: 1; min-width: 0; word-wrap : break-word; word-break: break-word;",
              selectizeInput(
                ns("mitos_ref_dir"),
                label = "MITOS2 reference folder:",
                choices = unique(rv$annotate_opts$ref_dir),
                selected = current$ref_dir %||% character(0),
                width = "100%",
                options = list(
                  create = TRUE,
                  maxItems = 1
                )
              ) |> shinyjs::disabled()
            ),
            div(
              style = "flex: 1",
              selectizeInput(
                ns("mitos_ref_db"),
                label = "MITOS2 reference database:",
                # choices = unique(rv$annotate_opts$ref_db),
                choices = c("Metazoa_RefSeq89", "Chordata"),
                selected = current$ref_db %||% character(0),
                width = "100%",
                options = list(
                  create = TRUE,
                  maxItems = 1
                )
              ) |> shinyjs::disabled()
            )
          ),
          opts_help("Folder holding the MITOS2 reference databases, and the database ",
                    "to annotate against; pick the clade closest to your samples.",
                    href = "https://nmnh-oceandna.github.io/MitoPilot/articles/custom_dbs.html")
        ),
        mp_checkbox(
          ns("use_trnaScan"),
          label = "Use tRNAscan-SE",
          value = isTRUE(as.logical(current$use_trnaScan %||% 1L))
        ) |> shinyjs::disabled(),
        div(
          id = ns("trnascan_opts_box"),
          textInput(
            ns("trnaScan_opts"),
            label = tagList("tRNAscan-SE options:", tool_help_icon("trnaScan-SE")),
            value = current$trnaScan_opts %||% character(0),
            width = "100%"
          ) |> shinyjs::disabled()
        ),
        mp_checkbox(
          ns("use_mitofinder"),
          label = "Also use MitoFinder for annotation",
          value = isTRUE(as.logical(current$use_mitofinder %||% 0L))
        ) |> shinyjs::disabled(),
        div(
          id = ns("mitofinder_box"),
          textInput(
            ns("mitofinder_db"),
            label = "MitoFinder reference database (.gb format):",
            value = current$mitofinder_db %||% character(0),
            width = "100%"
          ) |> shinyjs::disabled(),
          opts_help("GenBank-format (.gb) reference used by MitoFinder to identify ",
                    "genes. The MitoPilot custom_assembly_db() function can generate ",
                    "this annotation database for a clade.",
                    href = "https://nmnh-oceandna.github.io/MitoPilot/articles/custom_dbs.html"),
          div(
            style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
            div(
              style = "flex: 2",
              textInput(
                ns("mitofinder_opts"),
                label = tagList("MitoFinder options:", tool_help_icon("mitofinder")),
                value = current$mitofinder_opts %||% character(0),
                width = "100%"
              ) |> shinyjs::disabled()
            ),
            div(
              style = "margin-top: 24px;",
              mp_checkbox(
                ns("mitofinder_new_genes"),
                label = "Annotate non-standard genes (--new-genes)",
                value = isTRUE(as.logical(current$mitofinder_new_genes %||% 0L))
              ) |> shinyjs::disabled()
            ),
            div(
              style = "margin-top: 24px;",
              mp_checkbox(
                ns("mitofinder_allow_introns"),
                label = "Search for genes with introns (--allow-intron)",
                value = isTRUE(as.logical(current$mitofinder_allow_introns %||% 0L))
              ) |> shinyjs::disabled()
            )
          )
        ),
        mp_checkbox(
          ns("use_arwen"),
          label = "Also use ARWEN for tRNA prediction",
          value = isTRUE(as.logical(current$use_arwen))
        ) |> shinyjs::disabled(),
        div(
          id = ns("arwen_box"),
          textInput(
            ns("arwen_opts"),
            label = tagList("ARWEN options:", tool_help_icon("arwen")),
            value = current$arwen_opts %||% character(0),
            width = "100%"
          ) |> shinyjs::disabled()
        ),
        mp_checkbox(
          ns("use_aragorn"),
          label = "Also use ARAGORN for tRNA prediction",
          value = isTRUE(as.logical(current$use_aragorn))
        ) |> shinyjs::disabled(),
        div(
          id = ns("aragorn_box"),
          textInput(
            ns("aragorn_opts"),
            label = tagList("ARAGORN options:", tool_help_icon("aragorn")),
            value = current$aragorn_opts %||% character(0),
            width = "100%"
          ) |> shinyjs::disabled()
        )
        ),
        mp_checkbox(
          ns("coverage_trim"),
          label = "Trim low-coverage ends of linear assemblies",
          value = isTRUE(as.logical(current$coverage_trim %||% 1L))
        ) |> shinyjs::disabled(),
        opts_help("Remove poorly supported bases at the ends of linear contigs based ",
                  "on read depth."),
        mp_checkbox(
          ns("feature_trim"),
          label = "Trim un-annotated ends of linear contigs (by gene features)",
          value = isTRUE(as.logical(current$feature_trim %||% 1L))
        ) |> shinyjs::disabled(),
        opts_help("Trim linear contig ends that extend past the outermost annotated ",
                  "gene features."),
        mp_check_help(
          mp_checkbox(
            ns("ref_based_rc"),
            label = "Reverse-complement assembly to match reference orientation",
            value = isTRUE(as.logical(current$ref_based_rc %||% 0L))
          ) |> shinyjs::disabled(),
          "Flips a contig when it matches the top BLAST reference better reversed.",
          "Usually not needed: the rRNAs and the starting gene already set the direction.",
          "Turn on for taxa where that fails, for example scyphozoan jellyfish with rRNAs on opposite strands.",
          label = "Reverse-complement"
        ),
        mp_checkbox(
          ns("retain_low_conf_trna"),
          label = "Retain low-confidence (NNN anticodon) tRNAs",
          value = isTRUE(as.logical(current$retain_low_conf_trna %||% 0L))
        ) |> shinyjs::disabled(),
        opts_help("Keep predicted tRNAs whose anticodon could not be confidently ",
                  "determined (reported with an NNN anticodon)."),
        size = "m",
        footer = mp_footer(
          primary = actionButton(ns("update_annotate_opts"), "Save")
        )
      )
    )
  } else {
    mp_alert(
      title = "The selection uses more than one annotation parameter set",
      text = "Select rows that share one parameter set, then open this window again.",
      type = "warning"
    )
  }
}

#' Update the curation options
#'
#' @param rv the local reactive vals object
#' @param session current shiny session
#' @import reactR
#' @noRd
curate_opts_modal <- function(rv = NULL, session = getDefaultReactiveDomain()) {
  ns <- session$ns
  req(rv$updating)
  current <- list()
  # NA option sets subset to a row of NAs and crash fromJSON(); see annotate_opts_modal
  sel_curate <- opts_preselect(rv$updating$curate_opts)
  rv$params <- rv$curate_opts$params[rv$curate_opts$curate_opts == sel_curate[1]] |>
    jsonlite::fromJSON()

  if (length(unique(sel_curate)) == 1) {
    current <- rv$curate_opts[rv$curate_opts$curate_opts == sel_curate[1], ]

    showModal(
      modalDialog(
        title = mp_modal_title(
          paste("Set curation options for", mp_n(nrow(rv$updating), "assembly"))
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          selectizeInput(
            ns("curate_opts"),
            label = mp_pset_label("assemblies"),
            choices = rv$curate_opts$curate_opts,
            selected = current$curate_opts,
            options = list(
              create = TRUE,
              maxItems = 1
            )
          ),
          div(
            class = "form-group shiny-input-container mp-opts-checkbox",
            mp_checkbox(
              ns("edit_curate_opts"),
              label = "Edit",
              value = FALSE
            )
          )
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          div(
            style = "flex: 1",
            numericInput(
              ns("curate_opts_cpus"), "CPUs:",
              width = "100%",
              value = current$cpus %||% numeric(0)
            ) |> shinyjs::disabled()
          ),
          div(
            style = "flex: 1",
            numericInput(
              ns("curate_opts_memory"), "Memory (GB):",
              width = "100%",
              value = current$memory %||% numeric(0)
            ) |> shinyjs::disabled()
          )
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          div(
            style = "flex: 1",
            numericInput(
              ns("max_blast_hits"),
              label = "Max BLAST hits:",
              value = current$max_blast_hits %||% character(0),
              min = 1,
              max = 1000,
              width = "100%"
            ) |> shinyjs::disabled()
          )
        ),
        opts_help("Maximum number of reference BLAST hits per gene used when ",
                  "validating and curating annotations."),
        div(
          class = "form-group shiny-input-container",
          mp_checkbox(
            ns("curate_custom_db"),
            label = "Use custom curation database",
            value = curate_db_is_custom(current$ref_db)
          ) |> shinyjs::disabled()
        ),
        conditionalPanel(
          "input.curate_custom_db", ns = ns,
          textInput(
            ns("curate_custom_db_path"),
            label = "Custom curation database folder:",
            value = if (curate_db_is_custom(current$ref_db)) {
              file.path(current$ref_dir, current$ref_db)
            } else {
              ""
            },
            width = "100%"
          ) |> shinyjs::disabled()
        ),
        opts_help("Reference database used to validate gene boundaries. The bundled ",
                  CURATE_BUNDLED_DB, " database is used unless you tick the custom ",
                  "database and give the full path to its folder.",
                  href = "https://nmnh-oceandna.github.io/MitoPilot/articles/custom_dbs.html"),
        div(
          style = "flex: 1",
          selectizeInput(
            ns("target"),
            label = "Target:",
            # Values = full keys (dispatch); labels = "Scientific (common)".
            # Ordered alphabetically by the displayed label.
            choices = local({
              tg <- names(RULESET_MAP)
              labs <- vapply(tg, function(k)
                paste0(RULESET_MAP[[k]]$ncbi, " (", RULESET_MAP[[k]]$label, ") v", ruleset_version(k)),
                character(1))
              ord <- order(labs)
              stats::setNames(tg[ord], labs[ord])
            }),
            selected = current$target %||% character(0),
            width = "100%",
            options = list(
              create = FALSE,
              maxItems = 1
            )
          ) |> shinyjs::disabled()
        ),
        opts_help("Taxonomic ruleset of expected genes and naming conventions used ",
                  "to curate annotations; pick the clade closest to your samples.",
                  href = "https://nmnh-oceandna.github.io/MitoPilot/articles/Ruleset-Browser.html"),
        div(
          style = "flex: 1",
          selectizeInput(
            ns("genetic_code"),
            label = "Genetic code:",
            # "auto" = auto-from-ruleset; explicit values override the ruleset default.
            choices = gcode_choices(current$target %||% "fish_mito"),
            selected = if (is.null(current$genetic_code) || is.na(current$genetic_code)) {
              "auto"
            } else {
              as.character(current$genetic_code)
            },
            width = "100%",
            options = list(maxItems = 1)
          ) |> shinyjs::disabled()
        ),
        opts_help("NCBI translation table for protein-coding genes. Auto takes it from the ruleset.",
                  href = "https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi"),
        div(
          class = "form-group shiny-input-container",
          mp_checkbox(
            ns("linear_complete"),
            label = "Complete mitogenomes are linear (label linear assemblies as 'complete genome' on export)",
            value = isTRUE(as.integer(current$linear_complete %||% 0L) == 1L)
          ) |> shinyjs::disabled()
        ),
        tags$details(
          tags$summary(
            "Curation rules saved in this project: ",
            tryCatch(ruleset_version_label(current$target, current$params),
                     error = function(e) "unknown version")
          ),
          div(
            style = "margin-bottom: 14px; height: 300px; overflow: auto;",
            listviewer::reactjsonOutput(ns("params"))
          ),
          opts_help("Per-gene curation rules (expected length, start and stop ",
                    "codons, and so on) for the selected ruleset.",
                    href = "https://nmnh-oceandna.github.io/MitoPilot/articles/Curation-and-Validation.html")
        ),
        size = "m",
        footer = mp_footer(
          primary = actionButton(ns("update_curate_opts"), "Save")
        )
      )
    )
  } else {
    mp_alert(
      title = "The selection uses more than one curation parameter set",
      text = "Select rows that share one parameter set, then open this window again.",
      type = "warning"
    )
  }
}

#' Update the ORF-finder options
#'
#' @param rv the local reactive vals object
#' @param session current shiny session
#'
#' @noRd
orf_opts_modal <- function(rv = NULL, session = getDefaultReactiveDomain()) {
  ns <- session$ns
  req(rv$updating)
  current <- list()

  # NA option sets subset to a row of NAs, not zero rows, so the nrow() fallback
  # below never fires for them; see annotate_opts_modal
  sel_orf <- opts_preselect(rv$updating$orf_opts)
  if (length(unique(sel_orf)) == 1) {
    current <- rv$orf_opts[rv$orf_opts$orf_opts == sel_orf[1], ]
    # Fall back to the default parameter set if the sample's orf_opts is unset
    # or doesn't match a saved set, so the fields are never blank.
    if (nrow(current) == 0) {
      current <- rv$orf_opts[rv$orf_opts$orf_opts == "default", ]
    }

    # The per-run parameters are only relevant when ORF finding is enabled, so
    # they live in one div that is hidden while "Run ORF finder step" is off.
    orf_on <- isTRUE(as.logical(current$use_orffinder %||% 0L))
    orf_param_opts <- div(
      id = ns("orf_param_opts"),
      div(
        style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
        div(
          style = "flex: 1",
          numericInput(
            ns("orf_min_len"),
            label = "Min ORF length (nt):",
            value = current$orf_min_len %||% character(0),
            min = 30,
            width = "100%"
          ) |> shinyjs::disabled()
        ),
        div(
          style = "flex: 1",
          numericInput(
            ns("orf_max_overlap"),
            label = "Max overlap w/ existing annotations (fraction of ORF length):",
            value = current$orf_max_overlap %||% character(0),
            min = 0,
            max = 1,
            step = 0.05,
            width = "100%"
          ) |> shinyjs::disabled()
        )
      ),
      mp_checkbox(
        ns("orf_nested"),
        label = "Include nested/overlapping ORFs",
        value = isTRUE(as.logical(current$orf_nested %||% 0L))
      ) |> shinyjs::disabled(),
      opts_help("Also report ORFs that fall inside or overlap another ORF, rather ",
                "than only the longest one per region."),
      textInput(
        ns("orffinder_opts"),
        label = tagList("ORFfinder options:", tool_help_icon("orffinder", intro = tagList(HTML(mp_help_bullets(
          "Extra flags passed to NCBI ORFfinder.",
          "Genetic code (-g) and minimum length (-ml) are set for you, from the curation ruleset and the minimum ORF length above."
        )), tags$a(href = "https://www.ncbi.nlm.nih.gov/orffinder/",
                   target = "_blank", rel = "noopener", "Learn more")))),
        value = current$orffinder_opts %||% character(0),
        width = "100%"
      ) |> shinyjs::disabled()
    )
    if (!orf_on) orf_param_opts <- shinyjs::hidden(orf_param_opts)

    showModal(
      modalDialog(
        title = mp_modal_title(
          paste("Set ORF finder options for", mp_n(nrow(rv$updating), "assembly"))
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          selectizeInput(
            ns("orf_opts"),
            label = mp_pset_label("assemblies"),
            choices = rv$orf_opts$orf_opts,
            selected = current$orf_opts,
            options = list(
              create = TRUE,
              maxItems = 1
            )
          ),
          div(
            class = "form-group shiny-input-container mp-opts-checkbox",
            mp_checkbox(
              ns("edit_orf_opts"),
              label = "Edit",
              value = FALSE
            )
          )
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          div(
            style = "flex: 1",
            numericInput(
              ns("orf_opts_cpus"), "CPUs:",
              width = "100%",
              value = current$cpus %||% numeric(0)
            ) |> shinyjs::disabled()
          ),
          div(
            style = "flex: 1",
            numericInput(
              ns("orf_opts_memory"), "Memory (GB):",
              width = "100%",
              value = current$memory %||% numeric(0)
            ) |> shinyjs::disabled()
          )
        ),
        mp_check_help(
          mp_checkbox(
            ns("use_orffinder"),
            label = "Run ORF finder step",
            value = isTRUE(as.logical(current$use_orffinder %||% 0L))
          ) |> shinyjs::disabled(),
          "Optional. Scans unannotated regions for open reading frames with NCBI ORFfinder.",
          "When on, consider turning off trimming of unannotated ends in the annotation options.",
          label = "Run ORF finder step"
        ),
        orf_param_opts,
        size = "m",
        footer = mp_footer(
          primary = actionButton(ns("update_orf_opts"), "Save")
        )
      )
    )
  } else {
    mp_alert(
      title = "The selection uses more than one ORF parameter set",
      text = "Select rows that share one parameter set, then open this window again.",
      type = "warning"
    )
  }
}

#' Unlock warning shared by the Annotate table and the Annotate details window.
#' @noRd
annotate_unlock_text <- function(n) {
  paste0(
    "Unlocking removes ", mp_n(n, "assembly"), " from Export. ",
    "Any assembly whose state is Ready to run will be re-annotated by ",
    "the next update, replacing your curated results."
  )
}

# The one bundled curation database. Any other ref_db is a custom database.
CURATE_BUNDLED_DB <- "Metazoa_RefSeq235"

#' Is a curate_opts ref_db a custom (non-bundled) database?
#' @noRd
curate_db_is_custom <- function(ref_db) {
  length(ref_db) == 1 && !is.na(ref_db) && nzchar(ref_db) && ref_db != CURATE_BUNDLED_DB
}

#' Resolve the curation options form to the stored ref_dir / ref_db pair
#'
#' @param custom is the custom database switch on?
#' @param path custom database folder (or tarball) entered by the user
#' @param bundled_dir folder holding the bundled databases
#' @return list(ref_dir, ref_db), or list(error) when the custom path is unusable
#' @noRd
curate_db_fields <- function(custom, path, bundled_dir) {
  if (!isTRUE(custom)) {
    return(list(ref_dir = bundled_dir, ref_db = CURATE_BUNDLED_DB))
  }
  path <- sub("/+$", "", trimws(path %||% ""))
  if (!dir.exists(file.path(path, "featureProt")) &&
      !(grepl("\\.tar\\.gz$", path) && file.exists(path))) {
    return(list(error = paste0(
      "'", path, "' is not a curation database folder (no featureProt folder found)."
    )))
  }
  # a FASTA without its BLAST index means makeblastdb never ran on it
  fas <- list.files(file.path(path, "featureProt"), pattern = "\\.fas$", full.names = TRUE)
  no_index <- fas[!file.exists(sprintf("%s.pin", fas))]
  if (length(no_index) > 0) {
    return(list(error = paste0(
      "No BLAST index found for: ", paste(basename(no_index), collapse = ", "),
      ". Rebuild the database with custom_curation_db()."
    )))
  }
  # full path, so the workflow finds it wherever it is launched from
  path <- normalizePath(path, winslash = "/")
  list(ref_dir = dirname(path), ref_db = basename(path))
}
