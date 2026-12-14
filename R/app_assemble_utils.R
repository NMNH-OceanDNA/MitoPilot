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
      maptoref_ref = mtr_display_ref(assembler, maptoref_ref, maptoref_topology)
    )

  out |>
    dplyr::relocate(
      assemble_lock,
      assemble_switch,
      ID,
      Taxon,
      pre_opts,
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
    auto_table_actions()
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
#' Returns a tagList of two parts: the inputs for `methods` (after a CPUs and
#' Memory row when `resources`), then the shared rows: [[1]] method fields,
#' [[2]] shared rows.
#'
#' @noRd
assemble_method_fields <- function(ns, current,
                                    methods = c("GetOrganelle", "MitoFinder", "MapToRef", "MitoZ"),
                                    prefix = "", resources = FALSE) {
  id <- function(x) ns(paste0(prefix, x))
  has <- function(m) m %in% methods
  tagList(
    tagList(
      if (resources) div(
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
            href = "https://github.com/RemiAllio/MitoFinder",
            id = id("help_mitofinder"), nested = TRUE)),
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
          selected = if (identical(current$assembler, "MitoZ")) current$mitoz_clade else "",
          width = "100%",
          options = list(placeholder = "Pick an animal group", create = FALSE,
                         maxItems = 1)
        ) |> shinyjs::disabled(),
        textInput(
          id("mitoz"),
          label = mp_help_label("MitoZ options:", mp_help_bullets(
            "Extra command-line flags passed to MitoZ.",
            "If a sample fails, try adding --slow_search or --min_abundance."
          )),
          value = current$mitoz %||% .mitoz_default,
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
            href = "https://github.com/Kinggerm/GetOrganelle/wiki",
            id = id("help_getOrganelle"), nested = TRUE)),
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
          selected = current$maptoref_mapper %||% "bowtie2",
          width = "100%"
        ) |> shinyjs::disabled(),
        textInput(
          id("maptoref"),
          label = tagList(
            "MapToRef mapper options:",
            mtr_mapper_help(current$maptoref_mapper %||% "bowtie2", ns)
          ),
          value = current$maptoref %||% character(0),
          width = "100%"
        ) |> shinyjs::disabled() |>
          tagAppendChild(mtr_mapper_help_text(current$maptoref_mapper %||% "bowtie2", ns)),
        textInput(
          id("maptoref_consensus"),
          label = tagList("MapToRef samtools consensus options:",
                          tool_help_icon("samtools-consensus", intro = tagList(HTML(mp_help_bullets(
                            "Flags passed to samtools consensus.",
                            "-d: depth below which a site is called N. --min-BQ: lowest base quality counted.",
                            "Options MitoPilot sets itself are refused."
                          )), tags$a(href = "https://www.htslib.org/doc/samtools-consensus.html",
                                     target = "_blank", rel = "noopener", "Learn more")))),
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
          value = current$maptoref_iter %||% 5,
          min = 1, step = 1,
          width = "100%"
        ) |> shinyjs::disabled()
      )
    ),
    tagList(
      div(
        id = id("max_row"),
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
            id("max_scaffolds"), "Max scaffolds:",
            width = "100%",
            min = 1,
            step = 1,
            value = current$max_scaffolds %||% 10
          ) |> shinyjs::disabled()
        )
      ),
      opts_help("Samples above the max paths or max scaffolds threshold are ",
                "marked as failed.", id = id("help_max")),
      if (prefix == "") tagList(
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
        opts_help("Scaffolds shorter than this threshold are stored, but left ",
                  "out of any further processing.")
      ),
      mp_check_help(
        mp_checkbox(
          id("join_scaffolds"),
          label = "Automatically join multi-scaffold assemblies (Path 0)",
          value = as.logical(current$join_scaffolds %||% 0)
        ) |> shinyjs::disabled(),
        "On: an assembly split into several scaffolds on one path is ordered against the reference and joined into Path 0.",
        "Only when the scaffolds share a BLAST hit.",
        "The join editor in Assembly details works with this on or off.",
        label = "Automatically join multi-scaffold assemblies"
      ) |> tagAppendAttributes(id = id("join_box"))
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

  current <- list()
  if (length(unique(rv$updating$assemble_opts)) == 1) {
    current <- rv$assemble_opts[rv$assemble_opts$assemble_opts == rv$updating$assemble_opts[1], ]
    tab_sets <- auto_tab_sets(rv$assemble_opts, current$auto_members[1])
    fields <- assemble_method_fields(ns, current)

    showModal(
      modalDialog(
        title = mp_modal_title(
          paste("Assembly options for", mp_n(nrow(rv$updating), "sample"))
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          selectizeInput(
            ns("assemble_opts"),
            label = mp_pset_label(),
            choices = rv$assemble_opts$assemble_opts,
            selected = current$assemble_opts,
            options = list(
              create = TRUE,
              maxItems = 1
            )
          ),
          div(
            class = "form-group shiny-input-container mp-opts-checkbox",
            mp_checkbox(ns("edit_assemble_opts"), label = "Edit", value = FALSE)
          )
        ),
        div(
          id = ns("res_row"),
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          div(
            style = "flex: 1",
            numericInput(
              ns("assemble_opts_cpus"), "CPUs:",
              width = "100%",
              value = current$cpus %||% numeric(0)
            ) |> shinyjs::disabled()
          ),
          div(
            style = "flex: 1",
            numericInput(
              ns("assemble_opts_memory"), "Memory (GB):",
              width = "100%",
              value = current$memory %||% numeric(0)
            ) |> shinyjs::disabled()
          )
        ),
        # Assembler choice + its tool-specific options, boxed off.
        div(
          style = paste(
            "border: 1px solid #ddd; border-radius: 6px;",
            "padding: 12px 14px 4px; margin: 8px 0 14px;"
          ),
        tags$div(
          style = "font-weight: bold; margin-bottom: 8px;",
          mp_help_label("Assembler", mp_help_bullets(
            tagList(
              tags$a(href = "https://github.com/Kinggerm/GetOrganelle",
                     target = "_blank", rel = "noopener", "GetOrganelle"),
              " and ",
              tags$a(href = "https://github.com/RemiAllio/MitoFinder",
                     target = "_blank", rel = "noopener", "MitoFinder"),
              " build the mitogenome from reads."),
            tagList(
              tags$a(href = "https://github.com/linzhi2013/MitoZ",
                     target = "_blank", rel = "noopener", "MitoZ"),
              " also builds it from reads, with no database; you pick the animal group."),
            "MapToRef maps reads to a reference mitogenome you supply.",
            "Auto runs several option sets on each sample so you can compare the results and keep one.",
            "Options for the chosen tool appear below."
          ))
        ),
        div(
          style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
          div(
            style = "flex: 1",
            selectizeInput(
              ns("assembler"),
              label = NULL,
              choices = c("GetOrganelle", "MitoFinder", "MapToRef", "MitoZ", "Auto"),
              selected = current$assembler %||% character(0),
              width = "100%",
              options = list(
                create = FALSE,
                maxItems = 1
              )
            ) |> shinyjs::disabled()
          )
        ),
        div(
          id = ns("auto_box"),
          do.call(tabsetPanel, c(list(id = ns("auto_tabs")), lapply(names(tab_sets), function(m) {
            auto_tab_panel(ns, rv$assemble_opts, m, tab_sets[[m]])
          }))),
          opts_help("Auto needs at least two methods.")
        ),
        fields[[1]]
        ),
        fields[[2]],
        size = "m",
        footer = mp_footer(primary = actionButton(ns("update_assemble_opts"), "Save"))
      )
    )

    # Hide the non-selected assembler's inputs. Each help line lives inside its
    # input's container, so hiding the input hides its help too - do NOT hide the
    # help_* ids separately, or showing the input later won't bring the help back.
    maptoref_ids <- c("maptoref_mapper",
                      "maptoref", "maptoref_consensus", "maptoref_iter")
    mitoz_ids <- c("mitoz", "mitoz_clade")
    if(current$assembler == "GetOrganelle"){
      shinyjs::hide(id = "mitofinder")
      shinyjs::hide(id = "mf_db")
      for (i in c(maptoref_ids, mitoz_ids)) shinyjs::hide(id = i)
    } else if(current$assembler == "MitoFinder"){
      shinyjs::hide(id = "getOrganelle")
      shinyjs::hide(id = "seeds_db")
      shinyjs::hide(id = "labels_db")
      for (i in c(maptoref_ids, mitoz_ids)) shinyjs::hide(id = i)
    } else if(current$assembler == "MapToRef"){
      shinyjs::hide(id = "getOrganelle")
      shinyjs::hide(id = "seeds_db")
      shinyjs::hide(id = "labels_db")
      shinyjs::hide(id = "mitofinder")
      shinyjs::hide(id = "mf_db")
      for (i in mitoz_ids) shinyjs::hide(id = i)
    } else if(current$assembler == "MitoZ"){
      for (i in c("getOrganelle", "seeds_db", "labels_db", "mitofinder",
                  "mf_db", maptoref_ids)) shinyjs::hide(id = i)
    }
    auto_fields_toggle(current$assembler)
  } else {
    mp_alert(
      title = "Multiple assembly parameter sets selected",
      text = paste(
        "One modal edits one parameter set. Select samples that share a set,",
        "or edit them one set at a time."
      ),
      type = "warning"
    )
  }
}

# Auto shows its member rows and only the minimum length; other assemblers hide the rows.
auto_fields_toggle <- function(assembler) {
  auto <- identical(assembler, "Auto")
  shinyjs::toggle(id = "auto_box", condition = auto)
  for (i in c("res_row", "max_row", "help_max", "join_box")) shinyjs::toggle(id = i, condition = !auto)
  if (auto) {
    for (i in c("getOrganelle", "seeds_db", "labels_db", "mitofinder", "mf_db", "mitoz",
                "mitoz_clade", "maptoref_mapper", "maptoref", "maptoref_consensus",
                "maptoref_iter")) shinyjs::hide(id = i)
  }
}

# One Auto method tab: Include, set picker, Edit, that method's fields, status lines.
auto_tab_panel <- function(ns, opts, m, set) {
  id <- function(x) ns(paste0(x, m))
  row <- if (is.na(set)) list() else opts[opts$assemble_opts %in% set, ]
  fields <- assemble_method_fields(ns, row, methods = m, prefix = paste0("auto_", m, "_"),
                                   resources = TRUE)
  tabPanel(
    title = tags$span(id = id("auto_tab_"), m),
    value = m,
    div(
      style = "margin-top: 10px;",
      mp_checkbox(id("auto_inc_"), label = paste("Include", m, "in Auto"),
                  value = !is.na(set)) |> shinyjs::disabled()
    ),
    div(
      style = "display: flex; flex-flow: row nowrap; align-items: center; gap: 2em;",
      selectizeInput(
        id("auto_set_"),
        label = mp_pset_label(),
        choices = c("", opts$assemble_opts[opts$assembler %in% m]),
        selected = set %|NA|% "",
        options = list(create = TRUE, maxItems = 1, placeholder = "type a new name to create")
      ) |> shinyjs::disabled(),
      div(
        class = "form-group shiny-input-container mp-opts-checkbox",
        mp_checkbox(id("auto_edit_"), label = "Edit", value = FALSE) |> shinyjs::disabled()
      )
    ),
    fields[[1]],
    fields[[2]],
    tags$p(id = id("auto_reason_"), class = "mp-fg-warning"),
    tags$p(id = id("auto_note_"), class = "text-muted mp-help-text")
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
      "No BLAST hits are available for this sample yet."
    )
  } else {
    combos <- unique(cand[, c("path", "scaffold")])
    combos <- combos[order(combos$path, combos$scaffold), , drop = FALSE]
    multi <- nrow(combos) > 1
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
          stringr::str_glue("Path {p} / Scaffold {s} ({mp_n(nrow(sub), 'hit')})")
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

#' "Compare and pick" window for one unpicked Auto sample
#'
#' @param s [auto_candidates_summary()] of the sample
#' @param id sample ID
#' @param session current shiny session
#'
#' @noRd
auto_compare_modal <- function(s, id, session = getDefaultReactiveDomain()) {
  s$status <- unname(c(ok = "Usable", failed = "Failed", `no result` = "No result")[s$status])
  s <- cbind(use = ifelse(s$status == "Usable", "Use this", NA_character_), s)
  showModal(modalDialog(
    title = mp_modal_title(paste("Compare and pick:", id)),
    size = "xl",
    p("Each row is what one option set made for this sample. Keep one with Use this. ",
      "The others are then removed from this sample's records; their files stay in their own folders."),
    reactable::reactable(
      s, compact = TRUE, striped = TRUE, sortable = FALSE,
      columns = list(
        set = colDef(name = "Option set"),
        assembler = colDef(name = "Assembler"),
        status = colDef(name = "Result"),
        pieces = colDef(name = "Pieces", align = "center", width = 70),
        lengths = colDef(name = "Lengths (bp)", minWidth = 120),
        topology = colDef(name = "Circular or linear"),
        mean_depth = colDef(name = "Mean depth", align = "center"),
        relative = colDef(name = "Closest GenBank relative", minWidth = 150),
        pident = colDef(name = "Identity (%)", align = "center"),
        notes = colDef(name = "Notes", minWidth = 150),
        use = colDef(name = "", html = TRUE, width = 100, align = "center",
                     cell = rt_icon_bttn_text(session$ns("auto_use"), "fas fa-check", label = "Use this",
                                              title = "Keep this result for the sample"))
      )
    ),
    footer = mp_footer(dismiss = "Close")
  ))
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
#' Locking advances every non-ignored (path, scaffold) unit, so the lock toast
#' can say how much work the click created (theme T02).
#'
#' @param con database connection
#' @param ids sample IDs
#'
#' @noRd
count_annotate_units <- function(con, ids) {
  out <- tryCatch(
    dplyr::tbl(con, "assemblies") |>
      dplyr::filter(ignore == 0 & ID %in% !!ids) |>
      dplyr::count() |>
      dplyr::pull(n),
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
assemble_lock_begin <- function(rv, rows, unit = "assembly",
                                session = getDefaultReactiveDomain()) {
  upd <- rv$data |>
    dplyr::select(ID, assemble_lock, join_switch) |>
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
  unpicked <- auto_unpicked(session$userData$con, upd$ID)
  if (length(unpicked) > 0L) {
    upd <- upd |> dplyr::filter(!ID %in% unpicked)
    mp_alert(
      title = "Pick a result first",
      text = paste0(
        "Not locked: ", paste(unpicked, collapse = ", "), ". ",
        if (length(unpicked) == 1L) "This sample" else "These samples",
        " ran as Auto, and no result has been picked yet. ",
        "Use Compare and pick in the Assemble table, then lock."
      ),
      type = "warning", session = session
    )
    if (nrow(upd) == 0L) {
      return(invisible(NULL))
    }
  }
  # Locking hands the sample to WF2, which rebuilds the published output path
  # from assemble_opts. Samples whose output is not on disk are held back.
  stale <- tryCatch(
    stale_assemble_dirs(
      session$userData$con, session$userData$dir_out,
      ids = upd$ID, pending_only = FALSE
    ),
    error = function(e) NULL
  )
  if (!is.null(stale) && nrow(stale) > 0L) {
    upd <- upd |> dplyr::filter(!ID %in% stale$ID)
    mp_alert(
      title = "Assembly output not found",
      text = shiny::tags$div(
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
  units <- count_annotate_units(session$userData$con, changed$ID)
  apply_assemble_lock(rv, upd |> dplyr::select(ID, assemble_lock), 1, session)
  if (nrow(changed) > 0L) {
    mp_toast(
      assemble_lock_message(nrow(changed), units, unit, joins),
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
  }
  upd$time_stamp <- as.integer(Sys.time())
  dplyr::tbl(session$userData$con, "assemble") |>
    dplyr::rows_update(
      upd,
      unmatched = "ignore", in_place = TRUE, copy = TRUE, by = "ID"
    )
  rv$data <- rv$data |> dplyr::rows_update(upd, by = "ID")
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
#'
#' @noRd
assemble_lock_message <- function(n_samples, n_units, unit = "assembly",
                                  n_joins = 0) {
  msg <- paste0(mp_n(n_samples, "sample"), " locked")
  if (!is.na(n_units)) {
    msg <- paste0(msg, " - ", mp_n(n_units, unit),
                  " will be annotated on the next update")
  }
  msg <- paste0(msg, ".")
  if (n_joins > 0) {
    msg <- paste0(msg, " A queued scaffold join was cleared for ",
                  mp_n(n_joins, "sample"), ".")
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
mtr_mapper_help <- function(selected, ns) {
  tagList(lapply(names(.mtr_mapper_help_spec), function(m) {
    sp <- .mtr_mapper_help_spec[[m]]
    intro <- if (!is.null(sp$intro)) {
      tagList(sp$intro, " ", tags$a(href = sp$href, target = "_blank", rel = "noopener", "Learn more"))
    }
    el <- tags$span(id = ns(paste0("help_icon_", m)), tool_help_icon(m, intro = intro))
    if (identical(m, selected)) el else shinyjs::hidden(el)
  }))
}

#' @noRd
mtr_mapper_help_text <- function(selected, ns) {
  tagList(lapply(names(.mtr_mapper_help_spec), function(m) {
    sp <- .mtr_mapper_help_spec[[m]]
    if (is.null(sp$text)) return(NULL)
    el <- do.call(opts_help, c(as.list(sp$text), list(
      href = sp$href, id = ns(paste0("help_maptoref_", m)), nested = TRUE)))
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
