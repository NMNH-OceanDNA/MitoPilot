#' Populate assemble table
#'
#' @param db database connection
#' @param session reactive session
#'
#' @noRd
fetch_assemble_data <- function(session = getDefaultReactiveDomain()) {
  db <- session$userData$con

  preprocess <- dplyr::tbl(db, "preprocess") |>
    dplyr::select(!time_stamp)

  assemble <- dplyr::tbl(db, "assemble")

  taxa <- dplyr::tbl(db, "samples") |>
    dplyr::select(ID, Taxon)

  assemble_opts_tbl <- dplyr::tbl(db, "assemble_opts") |>
    dplyr::select(assemble_opts, min_assembly_length, assembler)

  # Per-sample BLAST display rule (n_total = rows in assemblies for this ID):
  #   n_total NA               -> keep sample-level value (assembly not yet run)
  #   n_kept == 1              -> show kept scaffold's BLAST
  #   n_kept != 1 (incl. 0)    -> blank
  blast_cols <- c("blast_accession", "blast_species", "blast_pident",
                  "blast_qcovs", "blast_evalue", "blast_lineage")

  assemblies_tbl <- dplyr::tbl(db, "assemblies") |>
    dplyr::select(ID, length, ignore, dplyr::any_of(blast_cols)) |>
    dplyr::collect()

  total_counts <- assemblies_tbl |>
    dplyr::count(ID, name = "n_total")

  kept <- assemblies_tbl |> dplyr::filter(ignore == 0)

  kept_counts <- kept |>
    dplyr::count(ID, name = "n_kept")

  kept_single <- kept |>
    dplyr::semi_join(dplyr::filter(kept_counts, n_kept == 1L), by = "ID") |>
    dplyr::select(ID, dplyr::any_of(blast_cols)) |>
    dplyr::rename_with(~ paste0(.x, "_kept"), dplyr::any_of(blast_cols))

  # Per-scaffold length + ignore flags, and kept/ignored path and scaffold
  # counts, from the contigs themselves.
  length_ignore <- assemble_contig_summary(db)

  swap_blast <- function(df, col) {
    kept_col <- paste0(col, "_kept")
    if (!col %in% names(df) || !kept_col %in% names(df)) return(df)
    na_val <- if (is.numeric(df[[col]])) NA_real_ else NA_character_
    df[[col]] <- dplyr::case_when(
      is.na(df$n_total)                        ~ df[[col]],
      df$n_kept == 1L & !is.na(df[[kept_col]]) ~ df[[kept_col]],
      df$n_kept == 1L                          ~ df[[col]],  # fall back to assemble-level value
      .default = na_val
    )
    df
  }

  out <- dplyr::left_join(assemble, preprocess, by = "ID") |>
    dplyr::left_join(taxa, by = "ID") |>
    dplyr::left_join(assemble_opts_tbl, by = "assemble_opts") |>
    dplyr::collect() |>
    .specimen_status_join(db) |>
    dplyr::left_join(total_counts, by = "ID") |>
    dplyr::left_join(kept_counts, by = "ID") |>
    dplyr::left_join(kept_single, by = "ID") |>
    dplyr::left_join(length_ignore, by = "ID") |>
    dplyr::left_join(auto_unpicked_counts(db), by = "ID") |>
    dplyr::mutate(
      length = dplyr::coalesce(length_per_scaffold, length),
      paths_n = dplyr::coalesce(paths_n, abs(paths)),
      scaffolds_n = dplyr::coalesce(scaffolds_n, as.integer(scaffolds))
    ) |>
    (\(df) purrr::reduce(blast_cols, swap_blast, .init = df))() |>
    dplyr::select(-n_total, -n_kept, -length_per_scaffold,
                  -dplyr::any_of(paste0(blast_cols, "_kept"))) |>
    dplyr::arrange(dplyr::desc(time_stamp)) |>
    dplyr::mutate(
      blast_ref_status = poor_blast_ref,
      blast_hits = dplyr::if_else(assemble_switch > 1, "All BLAST Hits", NA_character_),
      maptoref_ref = mtr_display_ref(assembler, maptoref_ref, maptoref_topology),
      assemble_opts_shown = opts_shown(assemble_opts, assembler)
    )

  out |>
    dplyr::relocate(
      assemble_lock,
      assemble_switch,
      ID,
      Taxon,
      pre_opts,
      assemble_opts_shown,
      assemble_opts,
      blast_opts,
      maptoref_ref,
      reads,
      trimmed_reads,
      mean_length,
      topology,
      length,
      paths,
      scaffolds,
      blast_accession,
      blast_ref_status,
      blast_species,
      blast_lineage,
      blast_pident,
      blast_qcovs,
      blast_evalue,
      time_stamp,
      assemble_notes,
      join_notes
    ) |>
    dplyr::mutate(
      output = dplyr::case_when(
        assemble_switch > 1 ~ "output",
        .default = NA_character_
      ),
      view = dplyr::case_when(
        assemble_switch > 1 ~ "details",
        .default = NA_character_
      )
    ) |>
    # The action columns render last and adjacent (theme T19).
    dplyr::relocate(output, view, .after = dplyr::last_col()) |>
    dplyr::relocate(blast_hits, .after = blast_accession) |>
    dplyr::relocate(paths_n, scaffolds_n, .after = scaffolds) |>
    dplyr::relocate(dplyr::any_of(c("specimen", "specimen_message", "specimen_icons")), .after = Taxon) |>
    auto_table_actions() |>
    assemble_shape_join(db)
}

#' Update the preprocessing options
#'
#' @param rv the local reactive vals object
#' @param session current shiny session
#'
#' @noRd
pre_opts_modal <- function(rv = NULL, session = getDefaultReactiveDomain()) {
  ns <- session$ns

  current <- list()
  if (length(unique(rv$updating$pre_opts)) == 1) {
    current <- rv$pre_opts[rv$pre_opts$pre_opts == rv$updating$pre_opts[1], ]

    showModal(
      modalDialog(
        title = mp_modal_title(
          paste("Preprocessing options for", mp_n(nrow(rv$updating), "sample"))
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          selectizeInput(
            ns("pre_opts"),
            label = mp_pset_label(),
            choices = rv$pre_opts$pre_opts,
            selected = current$pre_opts,
            options = list(
              create = TRUE,
              maxItems = 1
            )
          ),
          div(
            class = "form-group shiny-input-container mp-opts-checkbox",
            mp_checkbox(ns("edit_pre_opts"), label = "Edit", value = FALSE)
          )
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          div(
            style = "flex: 1",
            numericInput(
              ns("pre_opts_cpus"), "CPUs:",
              width = "100%",
              value = current$cpus %||% numeric(0)
            ) |> shinyjs::disabled()
          ),
          div(
            style = "flex: 1",
            numericInput(
              ns("pre_opts_memory"), "Memory (GB):",
              width = "100%",
              value = current$memory %||% numeric(0)
            ) |> shinyjs::disabled()
          )
        ),
        textInput(
          ns("fastp"),
          label = tagList("fastp options:", tool_help_icon("fastp")),
          value =  current$fastp %||% character(0),
          width = "100%"
        ) |> shinyjs::disabled(),
        opts_help("Command-line flags passed to fastp, which trims adapters and ",
                  "filters low-quality reads.",
                  href = "https://github.com/OpenGene/fastp"),
        mp_check_help(
          mp_checkbox(
            ns("dedup"),
            label = "Remove duplicate reads (fastp --dedup)",
            value = grepl("--dedup", current$fastp %||% "", fixed = TRUE)
          ) |> shinyjs::disabled(),
          "Drops PCR and optical duplicate reads before assembly.",
          "Lowers depth. In the test data it removed about a fifth of the reads and changed almost no base calls.",
          label = "Remove duplicate reads"
        ),
        size = "m",
        footer = mp_footer(primary = actionButton(ns("update_pre_opts"), "Save"))
      )
    )

  } else {
    mp_alert(
      title = "Multiple preprocess parameter sets selected",
      text = paste(
        "One modal edits one parameter set. Select samples that share a set,",
        "or edit them one set at a time."
      ),
      type = "warning"
    )
  }
}

#' Method-specific assembly inputs followed by the shared rows
#'
#' Returns a tagList: a CPUs and Memory row, the inputs for `methods`, then the
#' shared rows.
#'
#' @noRd
assemble_method_fields <- function(ns, current, methods, prefix) {
  id <- function(x) ns(paste0(prefix, x))
  has <- function(m) m %in% methods
  tagList(
    div(
      style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
      div(
        style = "flex: 1",
        numericInput(
          id("assemble_opts_cpus"), "CPUs:",
          width = "100%",
          value = current$cpus %||% numeric(0)
        ) |> shinyjs::disabled()
      ),
      div(
        style = "flex: 1",
        numericInput(
          id("assemble_opts_memory"), "Memory (GB):",
          width = "100%",
          value = current$memory %||% numeric(0)
        ) |> shinyjs::disabled()
      )
    ),
    if (has("MitoFinder")) tagList(
      textInput(
        id("mitofinder"),
        label = tagList("MitoFinder options:", tool_help_icon("mitofinder", prefix = prefix)),
        value = current$mitofinder %||% character(0),
        width = "100%"
      ) |> shinyjs::disabled() |>
        tagAppendChild(opts_help(
          "Extra command-line flags passed to MitoFinder.",
          href = "https://github.com/RemiAllio/MitoFinder", nested = TRUE)),
      textInput(
        id("mf_db"),
        label = "MitoFinder database:",
        value = current$mitofinder_db %||% character(0),
        width = "100%"
      ) |> shinyjs::disabled() |>
        tagAppendChild(opts_help(
          "Path to the MitoFinder reference database (GenBank .gb format) ",
          "used to seed the assembly.",
          href = "https://nmnh-oceandna.github.io/MitoPilot/articles/custom_dbs.html",
          id = id("help_mf_db"), nested = TRUE))
    ),
    if (has("MitoZ")) tagList(
      selectizeInput(
        id("mitoz_clade"),
        label = mp_help_label("MitoZ animal group:", mp_help_bullets(
          "MitoZ only supports the groups listed here. It does not support cnidarians, ctenophores, or flatworms.",
          "A wrong group makes MitoZ discard the real genome, so pick the closest match.",
          "Tunicates may assemble poorly."
        )),
        choices = c("", .mitoz_clades),
        selected = if (identical(current$assembler, "MitoZ")) current$mitoz_clade %||% NA %|NA|% "" else "",
        width = "100%",
        options = list(placeholder = "Pick an animal group", create = FALSE,
                       maxItems = 1)
      ) |> shinyjs::disabled(),
      textInput(
        id("mitoz"),
        label = tagList("MitoZ options:", tool_help_icon("mitoz", intro = tagList(HTML(mp_help_bullets(
          "Extra command-line flags passed to MitoZ.",
          "If a sample fails, try adding --slow_search or --min_abundance."
        ))), prefix = prefix)),
        value = current$mitoz %||% NA %|NA|% .mitoz_default,
        width = "100%"
      ) |> shinyjs::disabled()
    ),
    if (has("GetOrganelle")) tagList(
      textInput(
        id("getOrganelle"),
        label = tagList("GetOrganelle options:", tool_help_icon("getOrganelle", prefix = prefix)),
        value = current$getOrganelle %||% character(0),
        width = "100%"
      ) |> shinyjs::disabled() |>
        tagAppendChild(opts_help(
          "Extra command-line flags passed to GetOrganelle.",
          href = "https://github.com/Kinggerm/GetOrganelle/wiki", nested = TRUE)),
      textInput(
        id("seeds_db"),
        label = "GetOrganelle seed database:",
        value = current$seeds_db %||% character(0),
        width = "100%"
      ) |> shinyjs::disabled() |>
        tagAppendChild(opts_help(
          "Seed database: reference sequences GetOrganelle uses to start ",
          "recruiting mitochondrial reads.",
          href = "https://nmnh-oceandna.github.io/MitoPilot/articles/custom_dbs.html",
          id = id("help_seeds_db"), nested = TRUE)),
      textInput(
        id("labels_db"),
        label = "GetOrganelle label database:",
        value = current$labels_db %||% character(0),
        width = "100%"
      ) |> shinyjs::disabled() |>
        tagAppendChild(opts_help(
          "Label database: reference genes GetOrganelle uses to identify ",
          "and extend mitochondrial contigs.",
          href = "https://nmnh-oceandna.github.io/MitoPilot/articles/custom_dbs.html",
          id = id("help_labels_db"), nested = TRUE))
    ),
    if (has("MapToRef")) tagList(
      selectInput(
        id("maptoref_mapper"),
        label = mp_help_label("MapToRef mapper:", mp_help_bullets(
          "bowtie2 and bwa-mem: modern reads.",
          "bwa-aln: short or damaged reads (ancient DNA, degraded museum tissue).",
          "First pass maps to your reference with relaxed seeding, so a distant reference still recruits reads.",
          "Later passes map to the sample's own consensus, with the options as given."
        )),
        choices = c("bowtie2", "bwa-mem", "bwa-aln"),
        selected = current$maptoref_mapper %||% NA %|NA|% "bowtie2",
        width = "100%"
      ) |> shinyjs::disabled(),
      textInput(
        id("maptoref"),
        label = tagList(
          "MapToRef mapper options:",
          mtr_mapper_help(current$maptoref_mapper %||% NA %|NA|% "bowtie2", ns, prefix)
        ),
        value = current$maptoref %||% character(0),
        width = "100%"
      ) |> shinyjs::disabled() |>
        tagAppendChild(mtr_mapper_help_text(current$maptoref_mapper %||% NA %|NA|% "bowtie2", ns, prefix)),
      textInput(
        id("maptoref_consensus"),
        label = tagList("MapToRef samtools consensus options:",
                        tool_help_icon("samtools-consensus", intro = tagList(HTML(mp_help_bullets(
                          "Flags passed to samtools consensus.",
                          "-d: depth below which a site is called N. --min-BQ: lowest base quality counted.",
                          "Options MitoPilot sets itself are refused."
                        )), tags$a(href = "https://www.htslib.org/doc/samtools-consensus.html",
                                   target = "_blank", rel = "noopener", "Learn more")),
                                        prefix = prefix)),
        value = current$maptoref_consensus %||% character(0),
        width = "100%"
      ) |> shinyjs::disabled(),
      numericInput(
        id("maptoref_iter"),
        label = mp_help_label("Maximum passes:", mp_help_bullets(
          "How many times reads are re-mapped to the new consensus.",
          "Stops early when the sequence stops changing.",
          "Distant reference: try 10 to 25."
        )),
        value = current$maptoref_iter %||% NA %|NA|% 5,
        min = 1, step = 1,
        width = "100%"
      ) |> shinyjs::disabled()
    ),
    div(
      style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
      div(
        style = "flex: 1",
        numericInput(
          id("max_paths"), "Max assembly paths:",
          width = "100%",
          min = 1,
          step = 1,
          value = current$max_paths %||% 10
        ) |> shinyjs::disabled()
      ),
      div(
        style = "flex: 1",
        numericInput(
          id("max_scaffolds"), "Max contigs:",
          width = "100%",
          min = 1,
          step = 1,
          value = current$max_scaffolds %||% 10
        ) |> shinyjs::disabled()
      )
    ),
    opts_help("Samples above the max paths or max contigs threshold are ",
              "marked as failed."),
    div(
      id = id("min_len_row"),
      div(
        style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
        div(
          style = "flex: 1",
          numericInput(
            id("min_assembly_length"), "Min assembly length (bp):",
            width = "100%",
            min = 1,
            step = 1,
            value = current$min_assembly_length %||% 500
          ) |> shinyjs::disabled()
        )
      ),
      opts_help("Contigs shorter than this threshold are stored, but left ",
                "out of any further processing.")
    ),
    mp_check_help(
      mp_checkbox(
        id("join_scaffolds"),
        label = "Automatically join contigs into a scaffold",
        value = as.logical(current$join_scaffolds %||% 0)
      ) |> shinyjs::disabled(),
      "On: an assembly split into several contigs on one path is ordered against the reference and joined into a scaffold.",
      "Only when the contigs share a BLAST hit.",
      "The join editor in Assembly details works with this on or off.",
      label = "Automatically join contigs into a scaffold"
    ),
    if (!identical(methods, "MapToRef")) mp_check_help(
      mp_checkbox(
        id("keep_contigs"),
        label = "Keep all contigs",
        value = as.logical(current$keep_contigs %||% 0)
      ) |> shinyjs::disabled(),
      "On: every contig the assembler built is saved to the sample's folder on disk, not only the mitochondrial ones.",
      "MitoFinder and MitoZ save their assembly of all reads. GetOrganelle only assembles reads that look mitochondrial, so its file holds those contigs.",
      "These files can be large.",
      "To find a sample's file: click its Details button in the Assemble table, then open the \"Files on disk\" section. From there you can download the file or open its folder.",
      "When a run ends and there are saved contig files, a list of them for all samples is written to all_contigs_index.csv in the project's \"out\" folder.",
      label = "Keep all contigs"
    )
  )
}

#' Update the assemble options
#'
#' @param rv the local reactive vals object
#' @param session current shiny session
#'
#' @noRd
assemble_opts_modal <- function(rv = NULL, session = getDefaultReactiveDomain()) {
  ns <- session$ns
  if (length(unique(rv$updating$assemble_opts)) != 1) {
    mp_alert(
      title = "Multiple assembly parameter sets selected",
      text = paste(
        "One modal edits one parameter set. Select samples that share a set,",
        "or edit them one set at a time."
      ),
      type = "warning"
    )
    return(invisible(NULL))
  }
  opts <- rv$assemble_opts
  set <- rv$updating$assemble_opts[1]
  a <- unique(rv$updating[["auto_set"]])
  st <- opts_window_state(opts, set, if (length(a) == 1L) a else NA)
  many <- nrow(rv$updating) > 1L
  # drawn in their true state: the later enable message can be lost while the window loads
  multi_off <- if (sum(unlist(st$on)) >= 2) identity else shinyjs::disabled
  note <- tags$p(id = ns("picked_note"), class = "mp-help-text", if (st$picked) paste0(
    if (many) "These samples use the " else "This sample uses the ",
    opts_shown(set, opts$assembler[opts$assemble_opts %in% set][1]), " result picked from ",
    opts_shown(st$multi, "Auto"), ". Saving runs ", if (many) "them" else "it",
    " as multi-method again and the pick is lost. To run one method only, turn the others off."
  ))
  showModal(
    modalDialog(
      title = mp_modal_title(
        paste("Assembly options for", mp_n(nrow(rv$updating), "sample"))
      ),
      div(
        id = ns("multi_box"),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          div(
            style = "flex: 2",
            selectizeInput(
              ns("multi_name"),
              label = "Multi-method set name:",
              choices = c("", opts_shorts(opts, "Auto")),
              selected = opts_short(st$multi, "Auto") %|NA|% "",
              width = "100%",
              options = list(create = TRUE, maxItems = 1, placeholder = "type a new name to create")
            ) |> multi_off()
          ),
          div(
            style = "flex: 1",
            numericInput(
              ns("multi_min_len"), "Min assembly length (bp):",
              value = opts_multi_min_len(opts, st$multi),
              min = 1, step = 1, width = "100%"
            ) |> multi_off()
          )
        ),
        tags$p(id = ns("multi_hint"), class = "text-muted mp-help-text",
               "Turn on two or more methods to use a multi-method set."),
        tags$p(id = ns("multi_reason"), class = "mp-fg-warning")
      ),
      if (st$picked) note else shinyjs::hidden(note),
      do.call(tabsetPanel, c(
        list(id = ns("opts_tabs"), selected = names(which(st$on))[1] %|NA|% OPTS_METHODS[1]),
        lapply(OPTS_METHODS, function(m) auto_tab_panel(ns, opts, m, st$sets[[m]], st$on[[m]]))
      )),
      size = "m",
      footer = mp_footer(primary = actionButton(ns("update_assemble_opts"), "Save"))
    )
  )
  invisible(st)
}

# Multi-method Min assembly length: the set's own value, else the project default row's
opts_multi_min_len <- function(opts, multi) {
  v <- opts$min_assembly_length[opts$assemble_opts %in% multi]
  if (!length(v)) v <- opts$min_assembly_length[opts$assemble_opts %in% "default"]
  c(v, NA)[1] %|NA|% 500
}

# One method tab: Use, set picker, Edit, that method's fields, status line.
# A method with no saved set offers a new "default" set.
auto_tab_panel <- function(ns, opts, m, set, on) {
  id <- function(x) ns(paste0(x, m))
  new <- is.na(set)
  short <- if (new) "default" else opts_short(set, m)
  row <- if (new) auto_tab_new_row(opts, m, opts_stored(short, m, opts)) else opts[opts$assemble_opts %in% set, ]
  fields <- assemble_method_fields(ns, row, methods = m, prefix = paste0("opts_", m, "_"))
  # A new set opens editable: shinyjs disables flagged fields after insert, undoing any enable
  if (new) {
    fields <- htmltools::tagQuery(div(fields))$find(".shinyjs-disabled")$
      removeClass("shinyjs-disabled")$allTags()
  }
  tabPanel(
    title = tags$span(id = id("opts_tab_"), m),
    value = m,
    div(
      style = "margin-top: 10px;",
      mp_checkbox(id("opts_use_"), label = paste("Use", m), value = on)
    ),
    div(
      style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
      selectizeInput(
        id("opts_set_"),
        label = mp_pset_label(),
        choices = c(opts_shorts(opts, m), if (new) short),
        selected = short,
        options = list(create = TRUE, maxItems = 1, placeholder = "type a new name to create")
      ),
      div(
        class = "form-group shiny-input-container mp-opts-checkbox",
        mp_checkbox(id("opts_edit_"), label = "Edit", value = new)
      )
    ),
    fields,
    tags$p(id = id("opts_reason_"), class = "mp-fg-warning")
  )
}

#' Update the BLAST options
#'
#' @param rv the local reactive vals object
#' @param session current shiny session
#'
#' @noRd
blast_opts_modal <- function(rv = NULL, session = getDefaultReactiveDomain()) {
  ns <- session$ns

  if (length(unique(rv$updating$blast_opts)) == 1) {
    current <- rv$blast_opts[rv$blast_opts$blast_opts == rv$updating$blast_opts[1], ]

    showModal(
      modalDialog(
        title = mp_modal_title(
          paste("BLAST options for", mp_n(nrow(rv$updating), "sample"))
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          selectizeInput(
            ns("blast_opts"),
            label = mp_pset_label(),
            choices = rv$blast_opts$blast_opts,
            selected = current$blast_opts,
            options = list(
              create = TRUE,
              maxItems = 1
            )
          ),
          div(
            class = "form-group shiny-input-container mp-opts-checkbox",
            mp_checkbox(ns("edit_blast_opts"), label = "Edit", value = FALSE)
          )
        ),
        mp_check_help(
          mp_checkbox(
            ns("run_blast"),
            label = "Run BLAST reference search using assembly as query",
            value = as.logical(current$run_blast %||% 1L)
          ) |> shinyjs::disabled(),
          "Finds the closest reference mitogenome for each assembly. Used for orientation and curation.",
          "Searches the bundled metazoan mitogenome database on this machine.",
          "The reference's annotations are still fetched from NCBI.",
          label = "Run BLAST reference search"
        ),
        local_blast_db_note(session$userData$dir_out),
        div(
          id = ns("blast_taxids_group"),
          textInput(
            ns("taxids"),
            label = tagList(
              "Restrict search to taxon IDs (optional):",
              mp_help_tip(mp_help_bullets(
                "NCBI taxon ID numbers, separated by commas. Names are not accepted.",
                "Blank searches the whole database.",
                "Applies to local and remote searches."
              ), label = "Restrict search to taxon IDs"),
              tags$a("NCBI Taxonomy Browser",
                href = "https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi",
                target = "_blank", rel = "noopener"
              )
            ),
            value = current$taxids %||% "",
            placeholder = "e.g. 7711 for Chordata, or 7711,6656",
            width = "100%"
          ) |> shinyjs::disabled()
        ),
        div(
          id = ns("blast_remote_group"),
          mp_check_help(
            mp_checkbox(
              ns("remote_blast"),
              label = "Remote BLAST",
              value = as.logical(current$remote_blast %||% 0L)
            ) |> shinyjs::disabled(),
            "Searches NCBI online instead of the bundled database.",
            "Much slower, rate limited, and needs internet.",
            "Use only for sequences the bundled database lacks.",
            label = "Remote BLAST"
          ),
          mp_checkbox(
            ns("remote_fallback"),
            label = "Fall back to remote BLAST when no local hit",
            value = as.logical(current$remote_fallback %||% 1L)
          ) |> shinyjs::disabled(),
          opts_help("If the local search finds no significant hit, retry the search ",
                    "once against NCBI.")
        ),
        div(
          id = ns("blast_entrez_group"),
          # Remote-only setting: hidden unless the remote toggle is on
          style = if (isTRUE(as.logical(current$remote_blast %||% 0L))) NULL else "display: none;",
          textInput(
            ns("entrez_query"),
            label = tagList(
              "Entrez query (remote BLAST only):",
              mp_help_tip(mp_help_bullets(
                "For remote searches only. Limits hits to matching GenBank records. Default: mitochondrial sequences only.",
                "A local search cannot apply this filter, and will not run if the box is changed from the default. To narrow a local search, use taxon IDs."
              ), label = "Entrez query"),
              tags$a("Entrez help documentation",
                href = "https://www.ncbi.nlm.nih.gov/books/NBK3837/",
                target = "_blank", rel = "noopener"
              )
            ),
            value = current$entrez_query %||% "mitochondrion[Location]",
            width = "100%"
          ) |> shinyjs::disabled()
        ),
        div(
          id = ns("blast_mts_group"),
          numericInput(
            ns("max_target_seqs"),
            label = "Candidate reference mitogenomes to retain:",
            value = as.integer(current$max_target_seqs %||% 5L),
            min = 1, max = 50, step = 1, width = "120px"
          ) |> shinyjs::disabled(),
          opts_help("Number of top BLAST hits kept per sample (-max_target_seqs).")
        ),
        div(
          id = ns("blast_extra_group"),
          textAreaInput(
            ns("extra_opts"),
            label = tagList("Additional blastn options:", tool_help_icon("blastn")),
            value = current$extra_opts %||% "",
            width = "100%",
            rows = 2
          ) |> shinyjs::disabled(),
          opts_help("Extra flags passed to blastn. Cannot override -outfmt, ",
                    "-max_hsps, or -max_target_seqs.")
        ),
        size = "m",
        footer = mp_footer(primary = actionButton(ns("update_blast_opts"), "Save"))
      )
    )

    if (!as.logical(current$run_blast %||% 1L)) {
      shinyjs::hide(id = "blast_taxids_group")
      shinyjs::hide(id = "blast_remote_group")
      shinyjs::hide(id = "blast_entrez_group")
      shinyjs::hide(id = "blast_mts_group")
      shinyjs::hide(id = "blast_extra_group")
    }

  } else {
    mp_alert(
      title = "Multiple BLAST parameter sets selected",
      text = paste(
        "One modal edits one parameter set. Select samples that share a set,",
        "or edit them one set at a time."
      ),
      type = "warning"
    )
  }
}

#' Text for a sample with no BLAST hits: settled once the search has run
#' @noRd
blast_hits_empty_text <- function(con, id) {
  # Only contigs BLAST searches: assembled ones (not a scaffold or consensus) at or
  # above the minimum assembly length; a searched contig keeps its result if ignored later
  hits <- tryCatch(DBI::dbGetQuery(con, paste(
    "SELECT a.blast_accession FROM assemblies a",
    "LEFT JOIN assemble s ON s.ID = a.ID",
    "LEFT JOIN assemble_opts o ON o.assemble_opts = s.assemble_opts",
    "WHERE a.ID = ? AND a.path > 0 AND (a.blast_accession IS NOT NULL OR",
    "COALESCE(a.length_raw, a.length) >= COALESCE(o.min_assembly_length, 500))"),
    params = list(id))$blast_accession, error = function(e) NULL)
  if (length(hits) && all(hits %in% "NO HIT")) {
    "BLAST found no match in GenBank for this sample's contigs, so it has no GenBank reference."
  } else if (any(hits %in% "NO HIT")) {
    "No BLAST hits are available for this sample: the search did not finish for all of its contigs."
  } else {
    "No BLAST hits are available for this sample yet."
  }
}

#' Modal listing all BLAST hits for one sample, kept separate per scaffold/path
#'
#' Opened from the "All BLAST Hits" table button. BLAST hits are stored per
#' (ID, path, scaffold) - never merged across scaffolds/paths - so the modal
#' shows one collapsible, ranked candidate list per path/scaffold (accession,
#' species, percents, e-value, per-accession lineage from blast_ref_sequences).
#' Accessions are hyperlinks to NCBI. Header mirrors the assembly-details modal.
#'
#' @param rv the local reactive vals object (uses rv$updating$ID / $Taxon)
#' @param session current shiny session
#' @noRd
blast_hits_modal <- function(rv = NULL, session = getDefaultReactiveDomain()) {
  ns <- session$ns
  con <- session$userData$con
  id <- rv$updating$ID[1]
  taxon <- rv$updating$Taxon[1] %|NA|% "NA"

  cand <- tryCatch(
    dplyr::tbl(con, "blast_ref_candidates") |>
      dplyr::filter(ID == !!id) |>
      dplyr::left_join(
        dplyr::tbl(con, "blast_ref_sequences") |>
          dplyr::select(accession, lineage),
        by = "accession"
      ) |>
      dplyr::select(path, scaffold, rank, accession, species, pident, qcovs, evalue, lineage) |>
      dplyr::collect() |>
      dplyr::arrange(path, scaffold, rank),
    error = function(e) data.frame()
  )

  cand_cols <- list(
    rank = reactable::colDef(name = "Rank", maxWidth = 60, align = "center"),
    accession = reactable::colDef(
      name = "BLAST Hit", html = TRUE, minWidth = 120, cell = rt_ncbi_link()
    ),
    species = reactable::colDef(
      name = "BLAST Species", html = TRUE, minWidth = 160, cell = rt_longtext()
    ),
    pident = reactable::colDef(name = "% Ident", maxWidth = 90, align = "center"),
    qcovs = reactable::colDef(name = "% Cov", maxWidth = 90, align = "center"),
    evalue = reactable::colDef(name = "E-value", maxWidth = 100, align = "center"),
    lineage = reactable::colDef(
      name = "BLAST Lineage", html = TRUE, minWidth = 220, cell = rt_longtext()
    )
  )

  body <- if (nrow(cand) == 0) {
    div(
      style = "padding: 8px; color: #555;",
      blast_hits_empty_text(con, id)
    )
  } else {
    combos <- unique(cand[, c("path", "scaffold")])
    combos <- combos[order(combos$path, combos$scaffold), , drop = FALSE]
    multi <- nrow(combos) > 1
    where <- paste("Path", unit_path_shown(con, id, combos$path), "/ Contig", combos$scaffold)
    # A multi-method sample with no pick: path numbers repeat between methods, so name the method
    if (length(auto_unpicked(con, id))) {
      m <- DBI::dbGetQuery(con, paste(
        "SELECT c.block, c.assemble_opts, o.assembler FROM auto_candidates c",
        "LEFT JOIN assemble_opts o ON o.assemble_opts = c.assemble_opts WHERE c.ID = ?"), params = list(id))
      name <- opts_shown(m$assemble_opts, m$assembler)[match(combos$path %/% 100, m$block)]
      where <- ifelse(is.na(name), where, paste(name, "/", where))
    }
    lapply(seq_len(nrow(combos)), function(i) {
      p <- combos$path[i]; s <- combos$scaffold[i]
      sub <- cand[cand$path == p & cand$scaffold == s,
                  c("rank", "accession", "species", "pident", "qcovs", "evalue", "lineage")]
      tbl <- reactable::reactable(
        sub, defaultExpanded = TRUE, bordered = TRUE, highlight = TRUE,
        compact = TRUE, wrap = FALSE,
        defaultColDef = reactable::colDef(align = "left"),
        columns = cand_cols
      )
      # One collapsible section per (path, scaffold). Open by default so the
      # embedded table sizes correctly. For a single scaffold, no wrapper.
      if (!multi) return(tbl)
      tags$details(
        open = NA,
        style = "margin-top: 12px;",
        tags$summary(
          style = "cursor: pointer; font-weight: bold;",
          paste0(where[i], " (", mp_n(nrow(sub), "hit"), ")")
        ),
        div(style = "margin-top: 8px;", tbl)
      )
    })
  }

  showModal(modalDialog(
    title = mp_modal_title(
      paste("All BLAST hits for", id),
      subtitle = paste("Taxon:", taxon)
    ),
    size = "l",
    body,
    easyClose = TRUE,
    footer = modalButton("Close")
  ))
}

#' Get assembly from database
#'
#' @param ID sample ID
#' @param path assembly getOrganelle path
#' @param scaffold scaffold name(s) to get (NULL for all, default)
#' @param con database connection
#'
#' @export
get_assembly <- function(ID, path, scaffold = NULL, con) {
  qry <- dplyr::tbl(con, "assemblies") |>
    dplyr::filter(ID == !!ID & path == !!path) |>
    dplyr::select(ID, path, scaffold, topology, sequence) |>
    dplyr::arrange(scaffold) |>
    dplyr::collect()
  if (!is.null(scaffold)) {
    qry <- dplyr::filter(qry, scaffold %in% !!scaffold)
  }
  qry |>
    tidyr::unite("scaffold_name", c(ID, path, scaffold), sep = ".") |>
    tidyr::unite("seq_name", c(scaffold_name, topology), sep = " ") |>
    dplyr::pull(sequence, name = "seq_name") |>
    Biostrings::DNAStringSet()
}

#' Per-sample contig lengths and kept/ignored counts for the Assemble tables
#'
#' Lengths list every contig, longest first, with a matching ignore flag each so
#' the table can mark ignored ones. Counts come from the contigs themselves, so
#' they stay right after contigs are ignored. Paths are alternative versions of
#' one genome, so scaffolds are counted within a path (the largest kept path),
#' and a path with nothing kept counts as an ignored path, not as scaffolds.
#' Path 0 built from a single original path (a scaffold join or trim) stands in
#' for that path, so its ignored contigs count as ignored scaffolds.
#'
#' @param db database connection
#' @noRd
assemble_contig_summary <- function(db) {
  a <- DBI::dbGetQuery(db, "SELECT ID, path, length, ignore FROM assemblies")
  a <- a[order(a$ID, -a$length), ]
  a$kept <- a$ignore %in% 0
  n_orig <- tapply(a$path, a$ID, function(p) length(unique(p[p != 0])))
  has_p0 <- tapply(a$path, a$ID, function(p) any(p == 0))
  single <- names(n_orig)[n_orig == 1 & has_p0]
  a$unit <- ifelse(a$ID %in% single, 0, a$path)
  per_path <- dplyr::summarise(a, ignored = sum(!kept), kept = sum(kept), .by = c("ID", "unit"))
  counts <- dplyr::summarise(
    per_path,
    paths_n = sum(kept > 0),
    paths_ignored = sum(kept == 0),
    scaffolds_n = if (any(kept > 0)) max(kept) else 0L,
    scaffolds_ignored = sum(ignored[kept > 0]),
    .by = "ID"
  )
  a |>
    dplyr::summarise(
      length_per_scaffold = paste(length, collapse = ";"),
      ignore_flags = paste(as.integer(!kept), collapse = ";"),
      .by = "ID"
    ) |>
    dplyr::left_join(counts, by = "ID")
}

#' Contig lengths with ignored contigs marked, for the Assemble tables
#' @noRd
rt_scaffold_lengths <- function() {
  htmlwidgets::JS("function(cellInfo) {
    var val = cellInfo.value;
    if (!val) return val;
    var flagsStr = cellInfo.row['ignore_flags'];
    var flags = flagsStr ? String(flagsStr).split(';') : [];
    var parts = String(val).split(';');
    var marked = parts.map(function(p, i) {
      if (flags[i] === '1') {
        return `<span class='mp-pill mp-pill-danger' ` +
          `title='Ignored: left out of annotation and export'>` +
          p.trim() + '</span>';
      }
      return p.trim();
    });
    return marked.join('; ');
  }")
}

#' Kept count plus "(N ignored)"; the cell value stays the kept count so the
#' column sorts on it
#' @param ignored_col column holding the ignored count
#' @noRd
rt_kept_count <- function(ignored_col) {
  htmlwidgets::JS(sprintf("function(cellInfo) {
    var v = cellInfo.value;
    if (v === null || v === undefined) return '';
    var n = cellInfo.row['%s'];
    return n > 0 ? v + \" <span class='mp-ignored-note'>(\" + n + ' ignored)</span>' : String(v);
  }", ignored_col))
}

#' Rewrite a sample's assemble summary from its active contigs
#'
#' `assemble.length` and `assemble.scaffolds` describe what is currently active,
#' so every action that changes which contigs are ignored has to refresh them.
#' Lengths are listed in full, longest first: three equal fragments read as
#' "6008;6008;6008" rather than collapsing to a single value that looks like a
#' total.
#'
#' @param con database connection
#' @param id sample ID
#'
#' @return (invisibly) list(length, scaffolds) as written
#'
#' @noRd
refresh_assemble_summary <- function(con, id) {
  lens <- DBI::dbGetQuery(
    con, "SELECT length FROM assemblies WHERE ID = ? AND ignore = 0",
    params = list(id)
  )$length
  lens <- sort(as.integer(lens), decreasing = TRUE)

  out <- list(
    length = if (length(lens)) paste(lens, collapse = ";") else NA_character_,
    scaffolds = length(lens)
  )
  DBI::dbExecute(
    con, "UPDATE assemble SET length = ?, scaffolds = ? WHERE ID = ?",
    params = list(out$length, out$scaffolds, id)
  )
  invisible(out)
}

#' "Compare and pick" window for one unpicked multi-method sample
#'
#' @param s [auto_candidates_summary()] of the sample
#' @param id sample ID
#' @param annotated TRUE in Annotate: the results are annotated
#' @param session current shiny session
#'
#' @noRd
auto_compare_modal <- function(s, id, shape = "circular", taxon = "NA", annotated = FALSE,
                               session = getDefaultReactiveDomain()) {
  ns <- session$ns
  h <- auto_compare_help()
  showModal(modalDialog(
    title = mp_modal_title(paste("Compare and pick:", id), subtitle = paste("Taxon:", taxon)),
    size = "xl",
    p(if (annotated) "Review each method's assembly and annotation, then select one to keep for editing and export."
      else "Review results of different assembly methods, select one to use for annotation and export.",
      if (annotated) mp_help_tip(h$annot_cols, label = "the annotation columns")),
    radioButtons(ns("auto_shape"), mp_help_label("Expected topology:", h$shape),
                 c(Circular = "circular", Linear = "linear"), selected = shape, inline = TRUE),
    reactable::reactableOutput(ns("auto_cmp_tbl")),
    if (!annotated) uiOutput(ns("auto_keep_ui")),
    if (annotated) auto_gene_panel_ui(ns),
    uiOutput(ns("auto_cross")),
    uiOutput(ns("auto_cmp_detail")),
    files_on_disk_ui(ns("auto_files")),
    footer = mp_footer(dismiss = "Close")
  ))
}

# "Annotations side by side" section of the Annotate compare window
auto_gene_panel_ui <- function(ns) {
  tags$details(
    `data-mp-panel` = "auto-genes", class = "mp-cross",
    tags$summary("Annotations side by side"),
    uiOutput(ns("auto_gt_ctrl")),
    reactable::reactableOutput(ns("auto_gt_tbl"))
  )
}

auto_gene_controls <- function(ns, n) {
  div(class = "mp-seqview-controls",
      shinyWidgets::radioGroupButtons(ns("auto_gt_mode"), NULL, size = "sm", selected = "diff",
                                      choices = stats::setNames(c("diff", "all"),
                                                                c("Differences only", paste0("All genes (", n, ")")))),
      shinyWidgets::checkboxGroupButtons(ns("auto_gt_types"), NULL, size = "sm", choices = c("PCG", "rRNA", "tRNA"),
                                         selected = c("PCG", "rRNA", "tRNA"), checkIcon = list(yes = icon("check"))),
      mp_help_tip(auto_compare_help()$side_by_side, label = "Annotations side by side"))
}

# Side-by-side gene table ([auto_gene_table()] rows); shown: display names, named by set
auto_gene_reactable <- function(t, shown, empty = "No differences between the methods.", ns = NULL) {
  sets <- names(shown)
  set_col <- function(s) {
    cls <- t[[paste0(s, "__cls")]]
    colDef(
      name = shown[[s]], minWidth = 150, align = "center", headerClass = "mp-gt-col",
      class = function(value, index) paste("mp-gt-col", if (nzchar(cls[index])) paste0("mp-gt-", cls[index])),
      cell = function(value, index) {
        x <- strsplit(value, "; ", fixed = TRUE)[[1]]
        if (x[1] %in% c("not found", "not annotated", "annotation failed")) return(tags$em(x[1]))
        tagList(x[1], if (length(x) > 1) tags$span(class = "mp-gt-tag", paste(x[-1], collapse = "; "))
                else if (!cls[index] %in% "bad") tags$i(class = "fas fa-check mp-gt-ok", `aria-hidden` = "true"))
      }
    )
  }
  d <- t[c("gene", "type", sets)]
  cols <- c(list(gene = colDef(name = "Gene", minWidth = 90, style = list(fontWeight = 600)),
                 type = colDef(name = "Type", width = 70)),
            stats::setNames(lapply(sets, set_col), sets))
  reactable::reactable(
    d, columns = cols, compact = TRUE, sortable = FALSE, pagination = FALSE, onClick = "expand",
    rowStyle = list(cursor = "pointer"), language = reactable::reactableLang(noData = empty),
    details = function(index) auto_gene_detail(t$detail[[index]], shown, t$gene[index], t$type[index], ns, t$oid[index])
  )
}

# Opened gene row: one line per method per copy or part, then the gene alignment (PCG, rRNA)
auto_gene_detail <- function(d, shown, gene, type = NULL, ns = NULL, oid = NULL) {
  parts <- stats::ave(d$part, d$set, d$copy, FUN = max)
  copy <- paste0(d$copy, ifelse(parts > 1, paste0(", part ", d$part), ""))
  num <- function(x) format(x, big.mark = ",", trim = TRUE)
  head <- c("Method", "Copy", "Start", "End", "Length", "Strand", "Start codon", "Stop codon", "Warnings")
  div(class = "mp-gt-open",
      tags$table(class = "mp-gt-detail",
                 tags$thead(tags$tr(lapply(head, tags$th))),
                 tags$tbody(lapply(seq_len(nrow(d)), function(i) tags$tr(
                   tags$td(shown[[d$set[i]]]), tags$td(copy[i]), tags$td(num(d$pos1[i])), tags$td(num(d$pos2[i])),
                   tags$td(num(d$length[i])), tags$td(d$direction[i]), tags$td(d$start_codon[i]),
                   tags$td(d$stop_codon[i]), tags$td(d$warnings[i]))))),
      div(class = "mp-gene-slot", `data-gene` = gene,
          if (!is.null(ns) && !is.null(oid) && isTRUE(type %in% c("PCG", "rRNA"))) uiOutput(ns(oid))))
}

# Gene alignment of an opened gene row: summary line, jump buttons, alignment with a Differences row.
# res: auto_gene_align(); seqs: auto_gene_seqs(); wid: id of the box around the alignment
auto_gene_align_ui <- function(res, seqs, wid) {
  n <- res$n_diff
  txt <- c(if (!is.na(n)) if (n > 0) paste0("Methods differ at ", n, " position", if (n != 1) "s")
                          else if (length(seqs$skipped)) "No differences between the methods compared"
                          else "Methods identical",
           if (length(seqs$absent)) paste0("Not found in: ", paste(seqs$absent, collapse = ", ")),
           if (length(seqs$skipped)) paste0("Not compared: ", paste(seqs$skipped, collapse = ", ")))
  if (!length(txt)) txt <- "Only one method has this gene"
  len <- Biostrings::width(res$aln)[1]
  d <- res$diffs
  jump <- lapply(utils::head(seq_len(nrow(d)), 20), function(i) {
    tags$button(type = "button", class = "btn btn-default btn-xs mp-gene-jump", d$label[i],
                onclick = sprintf("mpMsaScrollToCol(document.getElementById('%s'), %d, %d)", wid, d$from[i], len))
  })
  aln <- Biostrings::AAStringSet(c(Differences = res$marker, as.character(res$aln)))
  div(class = "mp-gene-aln",
      div(class = "mp-gene-aln-head", tags$strong(paste(txt, collapse = ". ")), jump,
          if (nrow(d) > 20) tags$span(class = "text-muted", paste0("+", nrow(d) - 20, " more"))),
      div(id = wid, class = "mp-msa-box", msaR::msaR(
        aln, overviewbox = FALSE, seqlogo = FALSE, menu = FALSE, conservation = TRUE, labelNameLength = 200,
        colorscheme = if (identical(seqs$kind, "nucleotide")) "nucleotide" else "zappo", rowheight = 20,
        alignmentHeight = min(20 + length(aln) * 20, 200), width = "100%", height = "100%")))
}

auto_spark_svg <- function(v, w = 80, h = 18) {
  if (length(v) < 2) return("")
  y <- if (max(v) > 0) h - 1 - (h - 2) * v / max(v) else rep(h - 1, length(v))
  sprintf(paste0("<svg width='%d' height='%d' viewBox='0 0 %d %d' aria-hidden='true' style='vertical-align: middle;'>",
                 "<polyline points='%s' fill='none' stroke='currentColor' stroke-width='1.2'/></svg>"),
          w, h, w, h, paste(sprintf("%.1f,%.1f", seq(0, w, length.out = length(v)), y), collapse = " "))
}

# Save button and status line under the Assemble compare table; keep: auto_keep_state()
auto_keep_ui <- function(ns, keep) {
  js <- sprintf(paste0("Shiny.setInputValue('%s', Array.prototype.map.call(document.querySelectorAll(",
                       "'#%s input.mp-auto-keep:checked'), function(x) { return x.value; }).join(','), ",
                       "{priority: 'event'})"), ns("auto_keep_save"), ns("auto_cmp_tbl"))
  div(style = "display: flex; align-items: center; gap: 12px; margin: 8px 0;",
      if (!keep$locked) tags$button(type = "button", class = "btn btn-default btn-sm", onclick = js,
                                    "Keep ticked methods for annotation"),
      tags$span(class = "text-muted",
                if (keep$saved) paste0("Kept for annotation: ", keep$n_kept, " of ", nrow(keep$methods), " methods")
                else if (isTRUE(keep$cleared)) "Choice cleared by an edit in the details window. Choose and save it again."
                else "No choice saved yet"))
}

# Method mode of the assembly details window: one method's rows, and its folder
auto_details_rows <- function(rows, block) rows[rows$path %/% 100 == block, , drop = FALSE]
auto_details_set <- function(con, id, block) {
  DBI::dbGetQuery(con, "SELECT assemble_opts FROM auto_candidates WHERE ID = ? AND block = ?",
                  params = list(id, as.integer(block)))$assemble_opts[1]
}

# keep: auto_keep_state() in the Assemble window, adds the "Keep for annotation" tick boxes and Details buttons
auto_compare_table <- function(s, annotated = FALSE, keep = NULL, session = getDefaultReactiveDomain()) {
  ok <- s$status == "ok"
  can <- if (annotated) ok & s$annot_status %in% "done" else ok
  d <- data.frame(
    set = opts_shown(s$set, s$assembler),
    assembler = s$assembler,
    shape = ifelse(ok, s$topology, NA),
    paths = s$paths,
    scaffolds = s$pieces,
    # each result is measured against its own BLAST hit, named and linked in the cell
    length_note = ifelse(is.na(s$len_acc) | !grepl("\\)$", s$length_note), s$length_note, sprintf(
      "%s vs <a href='https://www.ncbi.nlm.nih.gov/nuccore/%s' target='_blank' title='Open the GenBank record (new tab)'>%s</a>)",
      sub("\\)$", "", s$length_note), s$len_acc, s$len_acc)),
    blast_hit = s$relative,
    pident = s$pident,
    qcovs = s$qcovs,
    lineage = s$lineage,
    repeats = s$repeats,
    depth = vapply(seq_len(nrow(s)), function(i) {
      if (!ok[i]) return("")
      paste(auto_spark_svg(s$spark[[i]]), if (!is.na(s$rep_depth[i])) paste0(round(s$rep_depth[i]), "x"))
    }, ""),
    error = ifelse(is.na(s$error), NA, sprintf("%.1f%%", s$error)),
    cross = s$cross,
    notes = s$notes,
    use = ifelse(can, sprintf(paste0(
      "<button type='button' class='btn btn-xs %s' title='Keep this result for the sample' data-set='%s' ",
      "onclick='event.stopPropagation(); Shiny.setInputValue(\"%s\", this.dataset.set, {priority: \"event\"})'>",
      "<i class='fas fa-check' aria-hidden='true' style='margin-right: 4px;'></i>Select this method</button>%s"
    ), ifelse(s$suggested, "btn-primary", "btn-default"), mp_js_attr(s$set), session$ns("auto_use"),
    ifelse(s$suggested, "<div class='mp-auto-rec' title='The result the checks rate best'>Recommended</div>", "")),
    ifelse(annotated & ok, sprintf("<span class='text-muted'>%s</span>",
                                   ifelse(s$annot_status %in% "failed", "Annotation failed", "Not annotated")),
           NA_character_)),
    key = s$set
  )
  if (!is.null(keep)) {
    k <- keep$methods[match(s$set, keep$methods$assemble_opts), , drop = FALSE]
    d$keep <- sprintf("<label style='font-weight: normal;'><input type='checkbox' class='mp-auto-keep' value='%d'%s%s>%s</label>",
                      k$block, ifelse(k$ticked %in% TRUE, " checked", ""),
                      ifelse(!k$can_keep %in% TRUE | keep$locked, " disabled", ""),
                      ifelse(!is.na(k$reason) & nzchar(k$reason), paste0(" <span class='text-muted'>", k$reason, "</span>"), ""))
    if (!keep$locked) d$details <- ifelse(s$has_contigs %in% TRUE, sprintf(paste0(
      "<button type='button' class='icon-bttn-text grow' title='Open the details window for this method' aria-label='Details' ",
      "onclick='event.stopPropagation(); Shiny.setInputValue(\"%s\", %d, {priority: \"event\"})'>",
      "<i class='fas fa-square-arrow-up-right' aria-hidden='true'></i></button>"), session$ns("auto_details"), k$block), NA_character_)
  }
  d <- d[c("use", intersect("keep", names(d)), setdiff(names(d), c("use", "keep", "details")), intersect("details", names(d)))]
  cols <- list(
    use = colDef(name = "", html = TRUE, width = 150, align = "center"),
    set = colDef(name = "Option set", minWidth = 120),
    assembler = colDef(name = "Assembler"),
    shape = colDef(name = "Topology"),
    paths = colDef(name = mp_col_name("paths"), header = mp_col_header("paths"), width = 80, align = "center"),
    scaffolds = colDef(name = mp_col_name("scaffolds"), header = mp_col_header("scaffolds"), width = 100, align = "center"),
    length_note = colDef(name = "Length (vs BLAST hit)", html = TRUE, minWidth = 230),
    blast_hit = colDef(name = mp_col_name("blast_species"), minWidth = 160),
    pident = colDef(name = mp_col_name("blast_pident"), width = 90, align = "center"),
    qcovs = colDef(name = mp_col_name("blast_qcovs"), width = 95, align = "center"),
    lineage = colDef(name = mp_col_name("blast_lineage"), minWidth = 260),
    repeats = colDef(name = "Repeats", width = 80),
    depth = colDef(name = "Depth", html = TRUE, minWidth = 130),
    error = colDef(name = "Error", width = 70, align = "center"),
    cross = colDef(name = "Compared with other results", minWidth = 220),
    notes = colDef(name = "Notes", minWidth = 220),
    key = colDef(show = FALSE)
  )
  if (!is.null(keep)) {
    cols$keep <- colDef(name = "Keep for annotation", header = rt_header("Keep for annotation", auto_compare_help()$keep),
                        html = TRUE, minWidth = 160, align = "center")
    if (!keep$locked) cols$details <- colDef(name = "Details", html = TRUE, width = 70, align = "center", sticky = "right",
                                             class = "mp-actions-sticky mp-sticky-edge", headerClass = "mp-actions-sticky mp-sticky-edge")
  }
  if (annotated) {
    a <- auto_compare_annot_cols(s)
    k <- seq_len(match("length_note", names(d)))
    d <- cbind(d[k], a$data, d[-k])
    cols <- c(cols, a$cols)
  }
  reactable::reactable(d, compact = TRUE, sortable = FALSE, resizable = TRUE, columns = cols,
                       pagination = is.null(keep))
}

# Annotation columns of the compare table; cells worse than the best annotated row are tinted
auto_compare_annot_cols <- function(s) {
  done <- s$annot_status %in% "done"
  genes <- function(txt, n) {
    nm <- lapply(strsplit(ifelse(is.na(txt), "", txt), "[;,]"), function(x) setdiff(trimws(x), ""))
    out <- ifelse(n > 0 & n <= 3, vapply(nm, paste, "", collapse = ", "), as.character(n))
    ifelse(done & !is.na(n), out, NA_character_)
  }
  num <- function(x) ifelse(done, x, NA_integer_)
  worse <- function(n) {
    best <- suppressWarnings(min(n[done], na.rm = TRUE))
    done & !is.na(n) & n > best
  }
  tint <- function(n) {
    w <- worse(n)
    function(value, index) if (w[index]) "mp-cell-caution"
  }
  num_col <- function(name, ...) colDef(name = name, width = 75, align = "center", ...)
  list(
    data = data.frame(pcg = num(s$pcg), trna = num(s$trna), rrna = num(s$rrna),
                      missing = genes(s$missing, s$n_missing), extra = genes(s$extra, s$n_extra),
                      stops = genes(s$stop_genes, s$n_stops), warn = num(s$n_warn)),
    cols = list(
      pcg = num_col("PCGs"),
      trna = num_col("tRNAs"),
      rrna = num_col("rRNAs"),
      missing = colDef(name = "Missing", minWidth = 85, align = "center", class = tint(s$n_missing)),
      extra = colDef(name = "Extra", minWidth = 85, align = "center", class = tint(s$n_extra)),
      stops = colDef(name = "Internal stops", minWidth = 85, align = "center", class = tint(s$n_stops)),
      warn = colDef(name = "Warnings", width = 85, align = "center", class = tint(s$n_warn))
    )
  )
}

auto_cross_multi_piece <- function(u) any(table(u$path) > 1)

# One result's entry in the compare picker: result, then its paths, then the path's contigs
auto_cross_controls <- function(ns, i, u, r, prefix = "auto_x") {
  id <- function(x) ns(paste0(prefix, "_", x, "_", i))
  pc <- u[u$path == r$path, , drop = FALSE]
  paths <- unique(u$path)
  div(
    class = "mp-cross-result",
    mp_checkbox(id("show"), opts_shown(r$set, r$assembler), value = TRUE),
    if (length(paths) > 1) {
      div(class = "mp-cross-nest",
          radioButtons(id("path"), "Path", choiceNames = as.character(paths %% 100), choiceValues = paths,
                       selected = r$path, inline = TRUE))
    },
    if (auto_cross_multi_piece(u)) {
      div(class = "mp-cross-nest mp-cross-nest2",
          checkboxGroupInput(id("pieces"), "Contigs",
                             stats::setNames(pc$scaffold, paste("contig", pc$scaffold)),
                             selected = pc$scaffold[pc$ignore %in% 0], inline = TRUE))
    }
  )
}

# "Alignment to GenBank reference" section: the chosen contigs lined up on one reference
auto_ref_ui <- function(ns, units, s, genes = FALSE) {
  use <- auto_cross_use(s)
  if (!length(use)) return(NULL)
  btn <- function(action, label, icon = NULL, title = NULL) {
    tags$button(type = "button", class = "btn btn-default", `data-mpcross` = action,
                title = title, `aria-label` = title %||% label, icon, label)
  }
  tags$details(
    `data-mp-panel` = "auto-aln", class = "mp-cross",
    tags$summary("Alignment to GenBank reference"),
    div(class = "mp-seqview-controls",
        tags$details(
          class = "mp-cross-pick",
          tags$summary(class = "btn btn-default", icon("list-check"), "Results shown"),
          div(class = "mp-cross-pick-body", lapply(use, function(i) {
            auto_cross_controls(ns, i, units[units$set == s$set[i], , drop = FALSE], s[i, ], prefix = "auto_r")
          }))
        ),
        btn("whole", "Whole view"),
        btn("zoom_in", NULL, icon("magnifying-glass-plus"), "Zoom in"),
        btn("zoom_out", NULL, icon("magnifying-glass-minus"), "Zoom out"),
        tags$button(type = "button", class = "btn btn-default active", `data-mpcross` = "cov",
                    title = "Show or hide read depth above each row", icon("chart-area"), "Coverage"),
        if (genes) auto_genes_btn(),
        tags$button(type = "button", class = "btn btn-default active", `data-mpcross` = "rep",
                    title = "Show or hide repeat brackets under each row", icon("repeat"), "Repeats"),
        tags$button(type = "button", class = "btn btn-default active", `data-mpcross` = "tip",
                    title = "Show or hide the details box that follows the pointer", icon("comment-dots"), "Hover details")),
    uiOutput(ns("auto_ref_pick_ui")),
    auto_cross_legend(ref = TRUE),
    div(class = "mp-seqview",
        tags$canvas(id = ns("auto_ref_canvas"), class = "mp-seqview-canvas"),
        tags$div(id = ns("auto_ref_tip"), class = "mp-maptoref-tip", hidden = NA)),
    uiOutput(ns("auto_r_note"))
  )
}

auto_genes_btn <- function() {
  tags$button(type = "button", class = "btn btn-default active", `data-mpcross` = "genes",
              title = auto_compare_help()$genes, icon("dna"), "Genes")
}

# "Compare results with each other" section of the compare window
# Colour key shared by the compare and GenBank viewers (colours: --mp-diff-* in custom.css)
auto_cross_legend <- function(ref = FALSE) {
  item <- function(cls, label) tags$span(tags$i(class = paste0("mp-lg-", cls)), label)
  div(class = "mp-cross-legend",
      item("same", if (ref) "Same as reference" else "All results agree"),
      item("base", "Base pair difference"),
      item("extra", "Gap: extra in this row"),
      item("miss", "Gap: missing in this row"),
      item("rep", "Repeat (same letter: copies)"),
      if (!ref) item("band", "Also matches elsewhere"),
      item("depth", "Read depth"),
      tags$span("Blank: no sequence here"))
}
auto_cross_ui <- function(ns, units, s, genes = FALSE) {
  use <- auto_cross_use(s)
  if (!length(use)) return(NULL)
  title <- tags$summary("Compare results with each other")
  msg <- function(x) tags$details(`data-mp-panel` = "auto-cross", class = "mp-cross", title, p(class = "text-muted", x))
  if (length(use) < 2) return(msg("Only one usable result, nothing to compare."))
  if (all(is.na(s$cross[use]))) {
    return(msg("No saved comparison for this sample. Run the sample again to compare its results with each other."))
  }
  btn <- function(action, label, icon = NULL, title = NULL) {
    tags$button(type = "button", class = "btn btn-default", `data-mpcross` = action,
                title = title, `aria-label` = title %||% label, icon, label)
  }
  tags$details(
    `data-mp-panel` = "auto-cross", class = "mp-cross", title,
    div(class = "mp-seqview-controls",
        tags$details(
          class = "mp-cross-pick",
          tags$summary(class = "btn btn-default", icon("list-check"), "Results shown"),
          div(class = "mp-cross-pick-body",
              lapply(use, function(i) auto_cross_controls(ns, i, units[units$set == s$set[i], , drop = FALSE], s[i, ])))
        ),
        btn("whole", "Whole view"),
        btn("zoom_in", NULL, icon("magnifying-glass-plus"), "Zoom in"),
        btn("zoom_out", NULL, icon("magnifying-glass-minus"), "Zoom out"),
        tags$button(type = "button", class = "btn btn-default active", `data-mpcross` = "cov",
                    title = "Show or hide read depth above each row", icon("chart-area"), "Coverage"),
        if (genes) auto_genes_btn(),
        tags$button(type = "button", class = "btn btn-default active", `data-mpcross` = "rep",
                    title = "Show or hide repeat brackets under each row", icon("repeat"), "Repeats"),
        tags$button(type = "button", class = "btn btn-default active", `data-mpcross` = "tip",
                    title = "Show or hide the details box that follows the pointer", icon("comment-dots"), "Hover details")),
    auto_cross_legend(),
    div(class = "mp-seqview",
        tags$canvas(id = ns("auto_cross_canvas"), class = "mp-seqview-canvas"),
        tags$div(id = ns("auto_cross_tip"), class = "mp-maptoref-tip", hidden = NA)),
    uiOutput(ns("auto_x_note")),
    reactable::reactableOutput(ns("auto_x_diffs"))
  )
}

# Differences of a compare payload as table rows; positions are the guide row's,
# else the first row's that has the span
auto_cross_diff_rows <- function(p) {
  d <- p$diffs
  if (!nrow(d)) {
    return(data.frame(kind = character(0), size = character(0), has = character(0), lacks = character(0),
                      pos = character(0), note = character(0)))
  }
  keys <- vapply(p$rows, `[[`, "", "key")
  g <- match(p$guide, keys)
  ord <- c(g, setdiff(seq_along(keys), g))
  cnt <- lapply(p$rows, function(r) cumsum(strsplit(r$aligned, "", fixed = TRUE)[[1]] != "-"))
  pos <- vapply(seq_len(nrow(d)), function(k) {
    for (j in ord) {
      r <- p$rows[[j]]
      cols <- d$col1[k]:d$col2[k]
      cols <- cols[substring(r$aligned, cols, cols) != "-"]
      if (!length(cols)) next
      x <- (r$start - 1L + r$dir * (cnt[[j]][range(cols)] - 1L)) %% r$length + 1L
      if (r$dir < 0) x <- rev(x)
      txt <- paste(unique(format(x, big.mark = ",", trim = TRUE)), collapse = "-")
      return(if (j == g) txt else paste0(r$label, ": ", txt))
    }
    ""
  }, "")
  # a difference on or next to a repeat block of a shown row is likely a copy-number difference
  own <- lapply(seq_along(p$rows), function(j) {
    r <- p$rows[[j]]
    x <- (r$start - 1L + r$dir * (cnt[[j]] - 1L)) %% r$length + 1L
    x[strsplit(r$aligned, "", fixed = TRUE)[[1]] == "-"] <- NA
    x
  })
  note <- vapply(seq_len(nrow(d)), function(k) {
    cols <- max(1L, d$col1[k] - 1L):min(length(own[[1]]), d$col2[k] + 1L)
    for (j in ord) {
      x <- own[[j]][cols]
      x <- x[!is.na(x)]
      for (b in p$rows[[j]]$repeats) {
        if (!any((x >= b[1] & x <= b[2]) | (x + p$rows[[j]]$length >= b[1] & x + p$rows[[j]]$length <= b[2]))) next
        return(paste0("In ", if (isTRUE(b[4] > 0)) "tandem repeat " else "repeat ", LETTERS[(b[3] - 1L) %% 26L + 1L],
                      " of ", p$rows[[j]]$label, if (isTRUE(b[4] > 0)) paste0(" (", b[4], " bp unit)")))
      }
    }
    ""
  }, "")
  data.frame(kind = c(base = "Base pair", gap = "Small gap", stretch = "Large gap")[d$kind],
             size = vapply(d$size, auto_fmt_bp, ""), has = d$has, lacks = d$lacks, pos = pos, note = note,
             row.names = NULL)
}

auto_cross_diff_table <- function(p, ns) {
  reactable::reactable(
    auto_cross_diff_rows(p), compact = TRUE, sortable = FALSE, selection = "single",
    defaultPageSize = 10,
    onClick = htmlwidgets::JS(sprintf(paste(
      "function(rowInfo) { rowInfo.toggleRowSelected(true);",
      "Shiny.setInputValue('%s', rowInfo.index + 1, {priority: 'event'}); }"
    ), ns("auto_x_diff"))),
    rowStyle = rt_highlight_row(),
    language = reactable::reactableLang(noData = "No differences between the results shown."),
    columns = list(
      .selection = colDef(show = FALSE),
      kind = colDef(name = "Difference"),
      size = colDef(name = "Size", width = 90),
      has = colDef(name = "In", minWidth = 160),
      lacks = colDef(name = "Not in", minWidth = 160),
      pos = colDef(name = "Position", minWidth = 160),
      note = colDef(name = "Note", minWidth = 200)
    )
  )
}

auto_ref_link <- function(acc) {
  tags$a(class = "btn btn-default", href = paste0("https://www.ncbi.nlm.nih.gov/nuccore/", acc), target = "_blank",
         title = paste("Open", acc, "in GenBank (new tab)"),
         "View GenBank record", icon("arrow-up-right-from-square", style = "margin-left: 6px; font-size: 0.8em;"))
}

#' Set-state modal, shared by both Assemble variants
#'
#' Words, order and consequences all come from `MP_STATE_META`, so the filter
#' picker, the state icon column and this modal can never disagree (theme T06).
#'
#' @param ids sample IDs in the selection
#' @param current current state code when the selection shares one, else empty
#' @param session current shiny session
#'
#' @noRd
assemble_state_modal <- function(ids, current = character(0),
                                 session = getDefaultReactiveDomain()) {
  ns <- session$ns
  codes <- MP_STATE_SETTABLE
  effect <- c(
    `0` = "Skipped by the next Update.",
    `1` = "Processed by the next Update; results this module already stored are replaced.",
    `2` = "Treated as finished; the next Update skips it.",
    `3` = "Treated as finished with an error; the next Update skips it."
  )
  choice_names <- lapply(codes, function(k) {
    tagList(
      tags$strong(MP_STATE_META[[k]]$label),
      tags$span(class = "text-muted", style = "font-size: 0.85em;",
                paste0(" - ", effect[[k]]))
    )
  })
  showModal(
    modalDialog(
      title = mp_modal_title(paste("Set state for", mp_n(length(ids), "sample"))),
      tags$p(class = "text-muted", mp_id_list(ids)),
      if (length(current) == 1 && current == "4") {
        tags$p(class = "text-muted",
               paste("These are In progress. The pipeline sets that state;",
                     "choose another to take them out of it."))
      } else if (length(current) == 0) {
        tags$p(class = "text-muted", "The selected rows are not all in the same state.")
      },
      shinyWidgets::prettyRadioButtons(
        ns("new_state"),
        label = "New state",
        choiceValues = codes,
        choiceNames = choice_names,
        selected = if (length(current) == 1 && current %in% codes) current else character(0),
        shape = "round",
        status = "primary"
      ),
      size = "m",
      easyClose = TRUE,
      footer = mp_footer(primary = actionButton(ns("update_state"), "Set state"))
    )
  )
}

#' Count the annotation units a set of samples hands to WF2
#'
#' Called after the lock is written, so the lock toast can say how much work the
#' click created (theme T02). Contigs already annotated do not run again.
#'
#' @param con database connection
#' @param ids sample IDs
#'
#' @noRd
count_annotate_units <- function(con, ids) {
  out <- tryCatch(
    sum(annotate_queued_ids(con) %in% ids),
    error = function(e) NA_integer_
  )
  if (length(out) != 1 || is.na(out)) NA_integer_ else as.integer(out)
}

#' Accessible name for each state glyph: the label plus its meaning.
#'
#' @param module "assemble" or "annotate"
#'
#' @noRd
assemble_state_titles <- function(module) {
  codes <- MP_STATE_CODES[[module]]
  stats::setNames(
    paste0(mp_state_labels(module), " - ", mp_state_tips(module)),
    codes
  )
}

#' Lock or unlock the selected samples
#'
#' Locking is the routine, reversible half of the toggle, so it writes and
#' reports. Unlocking drops the samples out of Annotate, so it asks first and
#' writes from `rv$lock_pending` in [assemble_lock_finish()] (theme T02).
#'
#' @param rv the local reactive vals object
#' @param rows row indices of the current selection
#' @param unit noun for one annotation unit ("assembly" or "contig")
#' @param session current shiny session
#'
#' @noRd
assemble_lock_begin <- function(rv, rows, unit = "contig",
                                session = getDefaultReactiveDomain()) {
  upd <- rv$data |>
    dplyr::select(ID, assemble_lock, join_switch, dplyr::any_of("blast_switch")) |>
    dplyr::slice(rows)
  # A mixed selection is already collapsed to one direction by majority.
  lock_current <- as.numeric(names(which.max(table(upd$assemble_lock))))
  if (lock_current != 0) {
    rv$lock_pending <- upd |> dplyr::select(ID, assemble_lock)
    n_locked <- sum(upd$assemble_lock %in% 1)
    skipped <- mp_confirm(
      session$ns("lock_confirm"),
      title = paste("Unlock", mp_n(n_locked, "sample")),
      text = paste0(
        "Unlocking removes ", mp_n(n_locked, "sample"), " from Annotate. ",
        "Any sample whose state is Ready to run will be re-assembled by the ",
        "next update, replacing its current results."
      ),
      action_label = "Unlock",
      danger = TRUE,
      skippable = TRUE,
      session = session
    )
    if (skipped) assemble_lock_finish(rv, session)
    return(invisible(NULL))
  }
  carried <- auto_carry_ok(session$userData$con, upd$ID)
  unpicked <- setdiff(auto_unpicked(session$userData$con, upd$ID), carried)
  pick_msg <- NULL
  if (length(unpicked) > 0L) {
    upd <- upd |> dplyr::filter(!ID %in% unpicked)
    pick_msg <- auto_lock_refusal(session$userData$con, unpicked)
  }
  stale <- if (nrow(upd) > 0L) tryCatch(
    stale_assemble_dirs(
      session$userData$con, session$userData$dir_out,
      ids = upd$ID, pending_only = FALSE
    ),
    error = function(e) NULL
  )
  if (!is.null(pick_msg) && (is.null(stale) || nrow(stale) == 0L)) {
    mp_alert(title = attr(pick_msg, "title"), text = pick_msg, type = "warning", session = session)
    if (nrow(upd) == 0L) {
      return(invisible(NULL))
    }
  }
  # Locking hands the sample to WF2, which rebuilds the published output path
  # from assemble_opts. Samples whose output is not on disk are held back.
  if (!is.null(stale) && nrow(stale) > 0L) {
    upd <- upd |> dplyr::filter(!ID %in% stale$ID)
    mp_alert(
      title = "Assembly output not found",
      text = shiny::tags$div(
        if (!is.null(pick_msg)) shiny::tags$p(shiny::tags$b(paste0(attr(pick_msg, "title"), ". ")), pick_msg),
        shiny::tags$p(
          "These samples were not locked, because Annotation and Curation ",
          "would look for assembly output that is not on disk:"
        ),
        shiny::tags$ul(stale_assemble_items(stale)),
        shiny::tags$p("Either:"),
        shiny::tags$ul(
          shiny::tags$li("set the assembly parameter set back to the name that exists on disk, or"),
          shiny::tags$li("re-run Assembly so the output is published under the assigned name.")
        ),
        shiny::tags$p(
          if (nrow(upd) > 0L) {
            "The rest of the selected samples were locked."
          } else {
            "No other samples remained, so nothing was locked."
          }
        )
      ),
      type = "error", html = TRUE, session = session
    )
    if (nrow(upd) == 0L) {
      return(invisible(NULL))
    }
  }
  # Rows that were already locked are written again but change nothing, so the
  # toast counts only the rows whose value moved.
  changed <- upd |> dplyr::filter(!assemble_lock %in% 1)
  joins <- sum(changed$join_switch %in% 1, na.rm = TRUE)
  searches <- sum(changed$blast_switch %in% 1)
  apply_assemble_lock(rv, upd |> dplyr::select(ID, assemble_lock), 1, session)
  # after the lock: a failed lock writes no choice; if this write fails, an unsaved choice
  # stays NULL, which the rule already reads as every method kept (auto_kept with no choice)
  auto_lock_keep(session$userData$con, intersect(carried, upd$ID))
  units <- count_annotate_units(session$userData$con, changed$ID)
  kept <- nrow(auto_kept(session$userData$con, intersect(carried, changed$ID)))
  if (nrow(changed) > 0L) {
    mp_toast(
      assemble_lock_message(nrow(changed), units, unit, joins,
                            carried = sum(changed$ID %in% carried), kept = kept,
                            n_searches = searches),
      type = "success", session = session
    )
  }
  invisible(NULL)
}

#' Write the unlock the user confirmed
#'
#' @param rv the local reactive vals object
#' @param session current shiny session
#'
#' @noRd
assemble_lock_finish <- function(rv, session = getDefaultReactiveDomain()) {
  upd <- rv$lock_pending
  rv$lock_pending <- NULL
  if (is.null(upd) || nrow(upd) == 0L) {
    return(invisible(NULL))
  }
  n_locked <- sum(upd$assemble_lock %in% 1)
  apply_assemble_lock(rv, upd, 0, session)
  if (n_locked > 0L) {
    mp_toast(paste0(mp_n(n_locked, "sample"), " unlocked."), session = session)
  }
  invisible(NULL)
}

#' Write one lock value to the database and to the table data
#'
#' @param rv the local reactive vals object
#' @param upd data frame of ID / assemble_lock rows
#' @param lock 1 to lock, 0 to unlock
#' @param session current shiny session
#'
#' @noRd
apply_assemble_lock <- function(rv, upd, lock, session = getDefaultReactiveDomain()) {
  upd$assemble_lock <- as.numeric(lock)
  # A locked sample is never admitted by WF1, so a queued join could never run
  # and the flag would sit at 1 forever. Locking resolves it.
  if (lock == 1) {
    upd$join_switch <- NA_integer_
    upd$blast_switch <- NA_integer_
  }
  upd$time_stamp <- as.integer(Sys.time())
  dplyr::tbl(session$userData$con, "assemble") |>
    dplyr::rows_update(
      upd,
      unmatched = "ignore", in_place = TRUE, copy = TRUE, by = "ID"
    )
  rv$data <- rv$data |> dplyr::rows_update(upd[names(upd) %in% names(rv$data)], by = "ID")
  if (lock == 1) {
    drop_requeue_note(session$userData$con, upd$ID)
    if ("assemble_notes" %in% names(rv$data)) {
      i <- rv$data$ID %in% upd$ID
      rv$data$assemble_notes[i] <- sub(REQUEUE_SENTENCE, "", rv$data$assemble_notes[i], fixed = TRUE)
    }
  }
  trigger("update_assemble_table")
  trigger("refresh_annotate")
  trigger("refresh_export")
  invisible(upd)
}

#' The sentence a lock reports
#'
#' @param n_samples,n_units how many samples were locked, and how many
#'   annotation units that hands to the next step
#' @param unit noun for one annotation unit
#' @param n_joins how many queued scaffold joins the lock cleared
#' @param n_searches how many queued GenBank searches the lock cleared
#' @param carried,kept multi-method samples sent to Annotate unpicked, and their kept results
#'
#' @noRd
assemble_lock_message <- function(n_samples, n_units, unit = "contig",
                                  n_joins = 0, carried = 0L, kept = 0L, n_searches = 0) {
  msg <- paste0(mp_n(n_samples, "sample"), " locked")
  if (!is.na(n_units)) {
    msg <- paste0(msg, " - ", if (n_units == 0) paste0("no ", unit, "s") else mp_n(n_units, unit),
                  " will be annotated on the next update")
  }
  msg <- paste0(msg, ".")
  if (n_joins > 0) {
    msg <- paste0(msg, " A queued join was cancelled for ",
                  mp_n(n_joins, "sample"), ".")
  }
  if (n_searches > 0) {
    msg <- paste0(msg, " A queued GenBank search was cancelled for ",
                  mp_n(n_searches, "sample"), ".")
  }
  if (carried > 0) {
    msg <- paste0(msg, " ", mp_n(carried, "multi-method sample"), " went to Annotate with ",
                  mp_n(kept, "kept result"), "; compare and pick there.")
  }
  msg
}

#' IDs of the selected rows that are locked
#'
#' @param rv the local reactive vals object
#' @param rows row indices
#'
#' @noRd
assemble_locked_ids <- function(rv, rows) {
  rows <- rows[!is.na(rows)]
  if (length(rows) == 0) {
    return(character(0))
  }
  rv$data$ID[rows][rv$data$assemble_lock[rows] == 1]
}

#' Rows an options-cell click applies to, or NULL once it has explained itself
#'
#' Replaces the bare `req(FALSE)` that used to abort the click in silence
#' whenever the clicked row sat outside a non-empty selection (theme T01).
#'
#' @param rv the local reactive vals object
#' @param row the clicked row index
#' @param sel the current selection
#' @param session current shiny session
#'
#' @noRd
assemble_opts_rows <- function(rv, row, sel, session = getDefaultReactiveDomain()) {
  if (!row_in_selection(row, sel, rv$data$ID[row], session = session)) {
    return(NULL)
  }
  rows <- unique(c(row, sel))
  if (!need_unlocked(assemble_locked_ids(rv, rows), session = session)) {
    return(NULL)
  }
  rows
}

#' What an options save did: the set applied, and the re-queue that follows
#'
#' @param n rows written
#' @param set name of the parameter set applied
#' @param noun unit noun for those rows
#' @param session current shiny session
#'
#' @noRd
mp_opts_saved_toast <- function(n, set, noun = "sample",
                                session = getDefaultReactiveDomain()) {
  mp_toast(
    paste0(mp_n(n, noun), " switched to ", set, " and set to Ready to run."),
    session = session
  )
}

#' Canonical header text for a table column
#'
#' @param field data-frame column name, or a semantic key from `MP_COL_NAMES`
#'
#' @noRd
mp_col_name <- function(field) unname(MP_COL_NAMES[[field]])

#' Canonical header, with its tooltip when the name needs one
#'
#' @param field see [mp_col_name()]
#' @param tip override tooltip; defaults to the `MP_COL_TIPS` entry
#'
#' @noRd
mp_col_header <- function(field, tip = NULL) {
  if (is.null(tip)) {
    tip <- unname(MP_COL_TIPS[field])
    if (is.na(tip)) tip <- NULL
  }
  rt_header(mp_col_name(field), tip)
}

#' Column width that fits the longest value in `x`
#'
#' 8.5px per character is measured for the default Helvetica/Arial stack at
#' 14px; 26px is the compact cell padding plus a safety margin (theme T09).
#'
#' @param x the column values
#' @param floor,cap width bounds, so one pathological value cannot eat the
#'   viewport
#'
#' @noRd
mp_fit_width <- function(x, floor = 120, cap = 260) {
  n <- suppressWarnings(max(nchar(as.character(x)), na.rm = TRUE))
  if (!is.finite(n)) {
    return(floor)
  }
  max(floor, min(cap, ceiling(8.5 * n) + 26))
}

#' The two CSV download buttons, labelled for what they actually do
#'
#' `mp_csv_download_row()` calls the first download "filtered", which
#' reactable 0.4.5 cannot report. Both buttons say what they really send
#' (theme T13).
#'
#' @param ns the module's namespace function
#'
#' @noRd
assemble_csv_row <- function(ns) {
  row <- mp_csv_download_row(ns)
  labels <- c("Download selected rows", "Download all rows")
  for (i in seq_along(row$children)) {
    row$children[[i]]$children[[2]] <- labels[i]
  }
  row
}

#' The row-count and selection line above a sample table
#'
#' @param n_visible,n_total,n_selected counts for the current view
#'
#' @noRd
assemble_table_status <- function(n_visible, n_total, n_selected, noun = "sample") {
  div(
    class = "mp-table-status", role = "status", `aria-live` = "polite",
    span(
      "Showing ", tags$b(n_visible), " of ", tags$b(n_total), " ",
      sub("^\\S+ ", "", mp_n(n_total, noun))
    ),
    span(class = "mp-sep", `aria-hidden` = "true", HTML("&middot;")),
    span(tags$b(n_selected), " selected"),
    # Filtered-out rows are hidden by CSS, so reactable's own noData never fires.
    if (n_visible == 0) {
      span(class = "mp-empty-state", "No rows match the current filters.")
    }
  )
}


# Mapper help: one "?" icon per mapper, only the selected mapper's visible.
# bowtie2 keeps a short line under the field; the bwa notes sit at the top of
# their help panel. Toggled client-side when the mapper select changes.
.mtr_mapper_help_spec <- list(
  "bowtie2" = list(
    text = c("Flags passed to bowtie2 on every pass. Presets: --fast-local, ",
             "--sensitive-local, --very-sensitive-local (default), ",
             "--very-sensitive-local -N 1 for a distant reference."),
    href = "https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml"),
  "bwa-mem" = list(
    intro = "Blank uses bwa defaults. Distant reference: try -B 2 -T 20.",
    href = "https://bio-bwa.sourceforge.net/bwa.shtml"),
  "bwa-aln" = list(
    intro = "Default turns off seeding and allows more mismatches: the usual ancient-DNA settings.",
    href = "https://bio-bwa.sourceforge.net/bwa.shtml")
)

#' @noRd
mtr_mapper_help <- function(selected, ns, prefix = "") {
  tagList(lapply(names(.mtr_mapper_help_spec), function(m) {
    sp <- .mtr_mapper_help_spec[[m]]
    intro <- if (!is.null(sp$intro)) {
      tagList(sp$intro, " ", tags$a(href = sp$href, target = "_blank", rel = "noopener", "Learn more"))
    }
    el <- tags$span(id = ns(paste0(prefix, "help_icon_", m)), tool_help_icon(m, intro = intro, prefix = prefix))
    if (identical(m, selected)) el else shinyjs::hidden(el)
  }))
}

#' @noRd
mtr_mapper_help_text <- function(selected, ns, prefix = "") {
  tagList(lapply(names(.mtr_mapper_help_spec), function(m) {
    sp <- .mtr_mapper_help_spec[[m]]
    if (is.null(sp$text)) return(NULL)
    el <- do.call(opts_help, c(as.list(sp$text), list(
      href = sp$href, id = ns(paste0(prefix, "help_maptoref_", m)), nested = TRUE)))
    if (identical(m, selected)) el else shinyjs::hidden(el)
  }))
}

#' Set one sample's MapToRef reference and, for a FASTA, its topology
#' @noRd
maptoref_ref_modal <- function(id, ref, topology, session = getDefaultReactiveDomain()) {
  ns <- session$ns
  showModal(
    modalDialog(
      title = mp_modal_title(paste("MapToRef reference for", id)),
      textInput(
        ns("maptoref_ref_value"),
        label = mp_help_label("Reference:", mp_help_bullets(
          "One complete mitogenome to map this sample's reads to.",
          "Give a file path on this machine, a URL, or an NCBI accession (for example NC_002333).",
          "Blank clears the reference."
        )),
        value = ref %|NA|% "",
        width = "100%"
      ) |> tagAppendChild(opts_help("Saving re-queues the sample.", nested = TRUE)),
      {
        el <- selectInput(
          ns("maptoref_ref_topology"),
          label = "Reference topology:",
          choices = c("", "circular", "linear"),
          selected = topology %|NA|% "",
          width = "100%"
        ) |> tagAppendChild(opts_help(
          "Required for a FASTA reference, whose header carries no topology. ",
          "A GenBank record or accession supplies its own.", nested = TRUE))
        if (!.mtr_needs_topology(ref %|NA|% "")) shinyjs::hidden(el) else el
      },
      footer = mp_footer(primary = actionButton(ns("update_maptoref_ref"), "Save"))
    )
  )
}

#' Say why none of the samples can search GenBank again
#'
#' @param plan [blast_redo_plan()] rows
#' @param session current shiny session
#'
#' @noRd
blast_redo_refused <- function(plan, session = getDefaultReactiveDomain()) {
  mp_alert("Nothing to search", shiny::tags$ul(lapply(unique(plan$short), function(s) {
    shiny::tags$li(paste0(paste(plan$ID[plan$short %in% s], collapse = ", "), ": ", s))
  })), type = "info", html = TRUE, session = session)
  invisible(NULL)
}

#' Ask to queue a fresh GenBank search for the selected samples
#'
#' @param rv the local reactive vals object
#' @param rows row indices of the selection
#' @param session current shiny session
#'
#' @noRd
blast_redo_bulk_begin <- function(rv, rows, session = getDefaultReactiveDomain()) {
  con <- session$userData$con
  plan <- blast_redo_plan(con, session$userData$dir_out, rv$data$ID[rows])
  ready <- plan$ID[plan$state == "ready"]
  if (!length(ready)) return(blast_redo_refused(plan, session))
  cf <- blast_redo_confirm(plan, blast_redo_context(con, ready))
  rv$search_pending <- cf$ids
  mp_confirm("search_again_confirm", title = cf$title, text = cf$text, action_label = "Search GenBank again",
             danger = cf$danger, html = TRUE, session = session)
}

#' Queue the GenBank search the user confirmed
#'
#' @param rv the local reactive vals object
#' @param session current shiny session
#'
#' @noRd
blast_redo_bulk_finish <- function(rv, session = getDefaultReactiveDomain()) {
  ids <- rv$search_pending
  rv$search_pending <- NULL
  if (!length(ids)) return(invisible(NULL))
  done <- queue_blast_redo(session$userData$con, session$userData$dir_out, ids)
  trigger("refresh_assemble")
  if (!length(done)) {
    return(blast_redo_refused(blast_redo_plan(session$userData$con, session$userData$dir_out, ids), session))
  }
  mp_toast(paste0("GenBank search queued for ", mp_n(length(done), "sample"), "."), type = "success",
           session = session)
}
