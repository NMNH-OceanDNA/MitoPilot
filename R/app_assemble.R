# Togglable column groups for the Assemble table. Cols not listed here
# (sticky cols, action buttons) are always shown.
ASSEMBLE_COL_GROUPS <- list(
  Options  = c("pre_opts", "assemble_opts", "maptoref_ref", "blast_opts"),
  Stats    = c("trimmed_reads", "mean_length", "topology", "length",
               "paths_n", "scaffolds_n"),
  BLAST    = c("blast_accession", "blast_hits", "blast_ref_status", "blast_species",
               "blast_lineage", "blast_pident", "blast_qcovs"),
  Notes    = c("time_stamp", "assemble_notes", "join_notes"),
  # the columns picked with the Metadata button (meta_view_col_defs)
  Metadata = character(0)
)
# Reverse lookup col -> group, used to tag colDefs with a CSS class so the
# column-group picker can show/hide columns via CSS without re-rendering
# the table (preserves filters, sort, page, selection).
ASSEMBLE_COL_GROUP_LOOKUP <- {
  out <- character()
  for (.g in names(ASSEMBLE_COL_GROUPS)) {
    for (.c in ASSEMBLE_COL_GROUPS[[.g]]) out[.c] <- .g
  }
  out
}

# Status-filter pickers. Values match the assemble_lock / assemble_switch
# codes; each row is tagged with mp-lock-<v> / mp-state-<v> classes so
# unselected codes can be hidden via CSS (same mechanism as the column
# picker, so sort order, search, other filters, page, and selection survive).
ASSEMBLE_LOCK_CHOICES <- c("Unlocked" = "0", "Locked" = "1")
# State labels, icons and codes come from MP_STATE_META (R/constants.R). They
# cannot be derived at the top level here: R/ is collated alphabetically and
# constants.R loads after this file.

#' assemble UI
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
assemble_ui <- function(id) {
  ns <- NS(id)
  tagList(
    uiOutput(ns("col_css")),
    div(
      class = "mp-filter-row",
      mp_filter_picker(ns("lock_filter"), "Lock:", ASSEMBLE_LOCK_CHOICES,
                       width = "140px"),
      mp_filter_picker(ns("state_filter"), "State:", mp_state_choices("assemble"),
                       width = "150px"),
      shinyWidgets::airDatepickerInput(
        inputId     = ns("date_filter"),
        label       = "Updated between:",
        range       = TRUE,
        clearButton = TRUE,
        value       = NULL,
        width       = "220px",
        placeholder = "any time"
      ),
      div(
        class = "mp-filter-cols",
        mp_filter_picker(ns("col_groups"), "Columns:", names(ASSEMBLE_COL_GROUPS),
                         width = "150px"),
        meta_view_button(ns)
      )
    ),
    uiOutput(ns("n_selected")),
    div(class = "mp-table-resize", reactableOutput(ns("table"))),
    assemble_csv_row(ns)
  )
}

#' assemble Server
#'
#' @noRd
assemble_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    specimen_viewer_server("specimen", open = reactive(input$specimen_open),
                        on_change = function() trigger("refresh_assemble"))
    meta_view_setup(input, output, session)
    fetch_data <- function() meta_view_join(fetch_assemble_data(), session$userData$con)

    # Prepare data ----
    rv <- reactiveValues(
      pre_opts = dplyr::tbl(session$userData$con, "pre_opts") |>
        dplyr::collect(),
      assemble_opts = dplyr::tbl(session$userData$con, "assemble_opts") |>
        dplyr::collect(),
      blast_opts = dplyr::tbl(session$userData$con, "blast_opts") |>
        dplyr::collect(),
      data = fetch_data(),
      updating = NULL
    )

    # Date-range filter on "Last Updated" (time_stamp is epoch seconds). Empty
    # picker = no filter; end day is inclusive. Unlike the lock/state CSS filters
    # this subsets the rows, so selection may reset when the range changes.
    filtered_data <- reactive({
      req(rv$data)
      out <- rv$data
      dr <- input$date_filter
      if (!is.null(dr) && length(dr) == 2 && all(!is.na(dr))) {
        lo <- as.numeric(as.POSIXct(as.Date(dr[1])))
        hi <- as.numeric(as.POSIXct(as.Date(dr[2]) + 1))
        out <- out |>
          dplyr::filter(!is.na(time_stamp) & time_stamp >= lo & time_stamp < hi)
      }
      out
    })

    # Refresh table when the date-range filter changes (ignoreNULL = FALSE so
    # clearing the range restores all rows).
    observeEvent(input$date_filter, {
      req(rv$data)
      trigger("update_assemble_table")
    }, ignoreNULL = FALSE, ignoreInit = TRUE)

    # Refresh ----
    init("refresh_assemble")
    on("refresh_assemble", {
      rv$data <- fetch_data()
      updateReactable(
        "table",
        data = filtered_data()
      )
    })
    meta_ver <- reactiveVal(0L)
    on("meta_view", {
      rv$data <- fetch_data()
      meta_ver(meta_ver() + 1L)
    })

    # Mirror the column-group picker so NULL (= user cleared all) is
    # distinguishable from the pre-init state. Default: all groups on.
    col_groups_rv <- reactiveVal(names(ASSEMBLE_COL_GROUPS))
    observeEvent(input$col_groups, {
      col_groups_rv(input$col_groups %||% character(0))
    }, ignoreNULL = FALSE, ignoreInit = TRUE)

    # Mirror the lock / state status pickers the same way, so clearing all
    # is distinguishable from the pre-init state. Default: all codes shown.
    lock_filter_rv <- reactiveVal(unname(ASSEMBLE_LOCK_CHOICES))
    observeEvent(input$lock_filter, {
      lock_filter_rv(input$lock_filter %||% character(0))
    }, ignoreNULL = FALSE, ignoreInit = TRUE)
    state_filter_rv <- reactiveVal(MP_STATE_CODES[["assemble"]])
    observeEvent(input$state_filter, {
      state_filter_rv(input$state_filter %||% character(0))
    }, ignoreNULL = FALSE, ignoreInit = TRUE)

    # CSS class for a togglable column. Returned class is added to both the
    # body cell (class) and the header cell (headerClass) so the
    # whole column collapses when the matching group is unselected.
    .grp <- function(col) {
      g <- ASSEMBLE_COL_GROUP_LOOKUP[col]
      if (is.na(g)) NULL else paste0("mp-grp-", g)
    }

    # Inject a <style> tag that display:nones unselected column groups.
    # Hiding via CSS keeps the columns mounted in the DOM, so filters,
    # sort order, current page, and selection all survive toggling.
    # Also hide rows whose lock / state code is unselected. Rows are tagged
    # with mp-lock-<v> / mp-state-<v> classes (see rowClass below); hiding via
    # CSS keeps every row mounted, so sort, search, other column filters,
    # page, and selection all survive toggling.
    output$col_css <- renderUI({
      hidden_grp   <- setdiff(names(ASSEMBLE_COL_GROUPS), col_groups_rv())
      hidden_lock  <- setdiff(unname(ASSEMBLE_LOCK_CHOICES), lock_filter_rv())
      hidden_state <- setdiff(MP_STATE_CODES[["assemble"]], state_filter_rv())
      no_mtr <- is.null(rv$data) || !any(rv$data$assembler %in% "MapToRef")
      # Scope to THIS module's table so rules don't hit the shared mp-lock /
      # mp-state / mp-grp classes on the annotate, export, and userAsmb tables.
      sel <- paste0("#", ns("table"), " ")
      rules <- c(
        if (length(hidden_grp))   paste0(sel, ".mp-grp-",   hidden_grp,   " { display: none !important; }"),
        if (length(hidden_lock))  paste0(sel, ".mp-lock-",  hidden_lock,  " { display: none !important; }"),
        if (length(hidden_state)) paste0(sel, ".mp-state-", hidden_state, " { display: none !important; }"),
        if (no_mtr) paste0(sel, ".mp-col-maptoref { display: none !important; }")
      )
      if (length(rules) == 0) return(NULL)
      tags$style(HTML(paste(rules, collapse = "\n")))
    })
    # Style-only output has no size, so Shiny would treat it as hidden and
    # stop re-rendering it after the first pass.
    outputOptions(output, "col_css", suspendWhenHidden = FALSE)

    # Render table ----
    # Render order comes from the data frame, not this list. See
    # fetch_assemble_data().
    output$table <- renderReactable({
      meta_ver()
      tbl_data <- isolate(req(filtered_data()))
      meta_cols <- meta_view_table_defs(session$userData$con, tbl_data)
      tbl_data |>
        reactable(
          resizable = TRUE,
          filterable = TRUE,
          striped = TRUE,
          compact = TRUE,
          defaultPageSize = 100,
          showPageSizeOptions = TRUE,
          onClick = "select",
          selection = "multiple",
          searchable = TRUE,
          defaultSorted = list(time_stamp = "desc"),
          height = "100%",
          wrap = FALSE,
          pageSizeOptions = c(25, 50, 100, 200, 500),
          rowStyle = rt_highlight_row(),
          rowClass = JS("function(rowInfo) {
            if (!rowInfo || !rowInfo.values) return '';
            return 'mp-lock-' + rowInfo.values['assemble_lock'] +
                   ' mp-state-' + rowInfo.values['assemble_switch'];
          }"),
          theme = reactable::reactableTheme(
            headerStyle = list(
              whiteSpace = "normal", lineHeight = "1.2",
              # wrap = FALSE puts .rt-nowrap on the table, which sets nowrap on
              # the inner div; the theme selector outranks it.
              "& .rt-th-inner" = list(whiteSpace = "normal", textOverflow = "clip"),
              "& .rt-text-content" = list(whiteSpace = "normal", textOverflow = "clip")
            )
          ),
          defaultColDef = colDef(show = FALSE),
          columns = c(meta_cols, list(
            `.selection` = colDef(show = T, sticky = "left", width = 28, align = "center"),
            assemble_lock = colDef(
              show = TRUE,
              sticky = "left",
              name = mp_col_name("assemble_lock"),
              header = mp_col_header("assemble_lock", tip = MP_LOCK_DEF("assemble")),
              html = TRUE,
              width = 52,
              align = "center",
              filterable = FALSE,
              cell = rt_dynamicIcon(
                icons = c(`0` = "fa fa-lock-open", `1` = "fa fa-lock"),
                labels = c(`0` = "Unlocked", `1` = MP_LOCK_DEF("assemble")),
                inputId = ns("lock_row")
              )
            ),
            assemble_switch = colDef(
              show = TRUE,
              sticky = "left",
              name = mp_col_name("assemble_switch"),
              header = mp_col_header("assemble_switch"),
              html = TRUE,
              width = 62,
              align = "center",
              filterable = FALSE,
              cell = rt_dynamicIcon(
                icons = mp_state_icons("assemble"),
                labels = assemble_state_titles("assemble"),
                inputId = ns("state_row")
              )
            ),
            ID = colDef(
              show = T,
              name = mp_col_name("ID"),
              minWidth = mp_fit_width(tbl_data$ID),
              sticky = "left",
              html = T,
              cell = rt_longtext()
            ),
            Taxon = colDef(
              show = T,
              name = mp_col_name("Taxon"),
              minWidth = 140,
              sticky = "left",
              html = T,
              cell = rt_longtext()
            ),
            specimen = specimen_col_def(ns("specimen_open"), sticky = "left"),
            pre_opts = colDef(
              show = TRUE, class = .grp("pre_opts"), headerClass = .grp("pre_opts"),
              name = mp_col_name("pre_opts"),
              header = mp_col_header("pre_opts"),
              html = T,
              width = 130,
              cell = rt_link(ns("set_pre_opts"), title = "Edit preprocessing options",
                             lock_col = "assemble_lock")
            ),
            trimmed_reads = colDef(
              show = TRUE, class = .grp("trimmed_reads"), headerClass = .grp("trimmed_reads"),
              name = mp_col_name("trimmed_reads"),
              header = mp_col_header("trimmed_reads"),
              filterable = FALSE,
              align = "center",
              minWidth = 100
            ),
            mean_length = colDef(
              show = TRUE, class = .grp("mean_length"), headerClass = .grp("mean_length"),
              name = mp_col_name("mean_length"),
              header = mp_col_header("mean_length"),
              filterable = FALSE,
              align = "center",
              minWidth = 100
            ),
            assemble_opts = colDef(
              show = TRUE, class = .grp("assemble_opts"), headerClass = .grp("assemble_opts"),
              name = mp_col_name("assemble_opts"),
              header = mp_col_header("assemble_opts"),
              html = T,
              width = 130,
              cell = rt_link(ns("set_assemble_opts"), title = "Edit assembly options",
                             lock_col = "assemble_lock")
            ),
            blast_opts = colDef(
              show = TRUE, class = .grp("blast_opts"), headerClass = .grp("blast_opts"),
              name = mp_col_name("blast_opts"),
              header = mp_col_header("blast_opts"),
              html = T,
              width = 120,
              cell = rt_link(ns("set_blast_opts"), title = "Edit BLAST options",
                             lock_col = "assemble_lock")
            ),
            maptoref_ref = colDef(
              show = TRUE,
              class = paste(.grp("maptoref_ref"), "mp-col-maptoref"),
              headerClass = paste(.grp("maptoref_ref"), "mp-col-maptoref"),
              name = mp_col_name("maptoref_ref"),
              header = mp_col_header("maptoref_ref"),
              html = TRUE,
              minWidth = 180,
              cell = rt_link(ns("set_maptoref_ref"), title = "Set MapToRef reference",
                             lock_col = "assemble_lock")
            ),
            topology = colDef(
              show = TRUE, class = paste(.grp("topology"), "mp-note-cell"),
              headerClass = .grp("topology"),
              minWidth = 120,
              align = "center",
              name = mp_col_name("topology"),
              header = mp_col_header("topology"),
              html = TRUE, cell = rt_topology()
            ),
            length = colDef(
              show = TRUE, class = .grp("length"), headerClass = .grp("length"),
              minWidth = 140,
              align = "center",
              name = mp_col_name("length"),
              header = mp_col_header("length"),
              filterable = FALSE,
              html = TRUE,
              cell = rt_scaffold_lengths()
            ),
            min_assembly_length = colDef(show = FALSE),
            ignore_flags = colDef(show = FALSE),
            paths_n = colDef(
              show = TRUE, class = .grp("paths_n"), headerClass = .grp("paths_n"),
              width = 110,
              align = "center",
              name = mp_col_name("paths"),
              header = mp_col_header("paths"),
              html = TRUE,
              cell = rt_kept_count("paths_ignored"),
              style = JS("function(rowInfo){ if (rowInfo.values.paths < 0) return { backgroundColor: '#00000020' }}")
            ),
            scaffolds_n = colDef(
              show = TRUE, class = .grp("scaffolds_n"), headerClass = .grp("scaffolds_n"),
              width = 120,
              align = "center",
              name = mp_col_name("scaffolds"),
              header = mp_col_header("scaffolds"),
              html = TRUE,
              cell = rt_kept_count("scaffolds_ignored")
            ),
            blast_accession = colDef(
              show = TRUE, class = .grp("blast_accession"), headerClass = .grp("blast_accession"),
              name = mp_col_name("blast_accession"),
              header = mp_col_header("blast_accession"),
              html = TRUE,
              width = 120,
              cell = rt_ncbi_link()
            ),
            poor_blast_ref = colDef(show = FALSE),
            blast_ref_status = colDef(
              show = TRUE, class = .grp("blast_ref_status"), headerClass = .grp("blast_ref_status"),
              name = mp_col_name("blast_ref_status"),
              header = mp_col_header("blast_ref_status"),
              html = TRUE,
              minWidth = 130,
              resizable = TRUE,
              align = "center",
              filterable = TRUE,
              cell = rt_blast_ref_status()
            ),
            blast_species = colDef(
              show = TRUE, class = .grp("blast_species"), headerClass = .grp("blast_species"),
              name = mp_col_name("blast_species"),
              header = mp_col_header("blast_species"),
              html = TRUE,
              minWidth = 160,
              cell = rt_longtext()
            ),
            blast_lineage = colDef(
              show = TRUE, class = .grp("blast_lineage"), headerClass = .grp("blast_lineage"),
              name = mp_col_name("blast_lineage"),
              header = mp_col_header("blast_lineage"),
              html = TRUE,
              minWidth = 200,
              cell = rt_longtext()
            ),
            blast_pident = colDef(
              show = TRUE, class = .grp("blast_pident"), headerClass = .grp("blast_pident"),
              name = mp_col_name("blast_pident"),
              header = mp_col_header("blast_pident"),
              filterable = FALSE,
              align = "center",
              width = 90
            ),
            blast_qcovs = colDef(
              show = TRUE, class = .grp("blast_qcovs"), headerClass = .grp("blast_qcovs"),
              name = mp_col_name("blast_qcovs"),
              header = mp_col_header("blast_qcovs"),
              filterable = FALSE,
              align = "center",
              width = 90
            ),
            time_stamp = colDef(
              show = TRUE, class = .grp("time_stamp"), headerClass = .grp("time_stamp"),
              name = mp_col_name("time_stamp"),
              header = mp_col_header("time_stamp"),
              filterable = FALSE,
              html = T,
              width = 150,
              align = "center",
              cell = rt_ts_date()
            ),
            assemble_notes = colDef(
              show = TRUE, class = paste(c(.grp("assemble_notes"), "mp-note-cell"), collapse = " "),
              headerClass = .grp("assemble_notes"),
              name = mp_col_name("assemble_notes"),
              header = mp_col_header("assemble_notes"),
              html = TRUE,
              minWidth = 150,
              cell = rt_longtext()
            ),
            join_notes = colDef(
              show = TRUE, class = paste(c(.grp("join_notes"), "mp-note-cell"), collapse = " "),
              headerClass = .grp("join_notes"),
              name = mp_col_name("join_notes"),
              header = mp_col_header("join_notes"),
              html = TRUE,
              minWidth = 150,
              cell = rt_longtext()
            ),
            blast_hits = colDef(
              show = TRUE, class = .grp("blast_hits"), headerClass = .grp("blast_hits"),
              name = mp_col_name("blast_hits"),
              filterable = FALSE,
              sortable = FALSE,
              html = TRUE,
              width = 95,
              align = "center",
              cell = JS(sprintf(
                "function(ci) { return ci.value === 'none' ? null : (%s)(ci); }",
                rt_icon_bttn_text(
                  ns("all_blast_hits"), "fas fa-list", "All BLAST Hits",
                  title = "Show every BLAST hit for this sample", icon_only = TRUE
                )
              ))
            ),
            view = colDef(
              show = TRUE,
              sticky = "right",
              class = "mp-actions-sticky",
              headerClass = "mp-actions-sticky",
              filterable = FALSE,
              sortable = FALSE,
              name = mp_col_name("view"),
              html = TRUE,
              width = if (any(!is.na(tbl_data$auto_set))) 150 else 70,
              align = "center",
              cell = JS(sprintf(
                "function(ci) { return ci.value === 'pick' ? (%s)(ci) : (%s)(ci); }",
                rt_icon_bttn_text(ns("compare_pick"), "fas fa-scale-balanced fa-xs",
                                  label = "Compare and pick",
                                  title = "Compare the Auto results and pick one"),
                rt_icon_bttn_text(
                  ns("details"), "fas fa-square-arrow-up-right fa-xs",
                  label = "Details",
                  title = "Open the details window for this sample", icon_only = TRUE
                )
              ))
            ),
            output = colDef(
              show = TRUE,
              sticky = "right",
              class = "mp-actions-sticky mp-sticky-edge",
              headerClass = "mp-actions-sticky mp-sticky-edge",
              filterable = FALSE,
              sortable = FALSE,
              name = mp_col_name("output"),
              html = TRUE,
              width = 70,
              align = "center",
              cell = rt_icon_bttn_text(
                ns("output"), "fas fa-folder-open fa-xs",
                label = "Output",
                title = "Open the output folder for this sample", icon_only = TRUE
              )
            )
          ))
        )
    })

    # update table ----
    init("update_assemble_table")
    on("update_assemble_table", {
      reactable::updateReactable(
        "table",
        data = filtered_data() |>
          dplyr::mutate(
            output = dplyr::case_when(
              assemble_switch > 1 ~ "output",
              .default = NA_character_
            ),
            view = dplyr::case_when(
              assemble_switch > 1 ~ "details",
              .default = NA_character_
            ),
            blast_hits = dplyr::case_when(
              assemble_switch > 1 ~ "All BLAST Hits",
              .default = NA_character_
            )
          ) |>
          auto_table_actions(),
        selected = reactable::getReactableState("table", "selected"),
        page = reactable::getReactableState("table", "page")
      )
    })

    # table selection ----
    # Rows hidden by the lock/state filters stay mounted in reactable's row
    # model, so a shift-click range can select them. Drop currently-hidden rows
    # so bulk ops only ever touch visible samples.
    selected <- reactive({
      sel <- reactable::getReactableState("table", "selected")
      if (is.null(sel) || length(sel) == 0) return(sel)
      visible <- as.character(rv$data$assemble_lock)   %in% lock_filter_rv() &
                 as.character(rv$data$assemble_switch) %in% state_filter_rv()
      intersect(sel, which(visible))
    })

    # The toolbar lives in the top-level UI, so this is scoped by container
    # class, not by id (theme T01).
    observe({
      shinyjs::toggleState(
        selector = "#asmb_ctrls .mp-needs-selection",
        condition = length(selected()) > 0
      )
    })

    # Rows the pickers and the date filter leave visible. reactable's own
    # search and column filters are client-side, so they are not counted.
    output$n_selected <- renderUI({
      vis <- filtered_data()
      shown <- sum(
        as.character(vis$assemble_lock) %in% lock_filter_rv() &
          as.character(vis$assemble_switch) %in% state_filter_rv()
      )
      assemble_table_status(shown, nrow(rv$data), length(selected()))
    })

    # Publish current selection so the work-dir browser can pre-select this sample
    observe({
      session$userData$wd_selected[["Assemble"]] <- unique(rv$data$ID[selected()])
    })

    # Prune hidden rows from reactable's actual selection whenever the
    # selection OR the filters change. Triggering on the selection itself is
    # what catches a shift-click range: hidden rows are removed immediately, so
    # they never persist in reactable's state to reappear when later revealed.
    observeEvent(
      list(reactable::getReactableState("table", "selected"),
           lock_filter_rv(), state_filter_rv()), {
      sel <- reactable::getReactableState("table", "selected")
      if (is.null(sel) || length(sel) == 0) return()
      visible <- as.character(rv$data$assemble_lock)   %in% lock_filter_rv() &
                 as.character(rv$data$assemble_switch) %in% state_filter_rv()
      keep <- intersect(sel, which(visible))
      if (length(keep) != length(sel)) {
        reactable::updateReactable("table", selected = keep)
      }
    }, ignoreInit = TRUE)

    # Set State ----
    init("state")
    open_state <- function(rows) {
      if (!need_unlocked(assemble_locked_ids(rv, rows))) return()
      rv$updating <- rv$data |>
        dplyr::select(ID, assemble_switch) |>
        dplyr::slice(rows)
      current <- character(0)
      if (length(unique(rv$updating$assemble_switch)) == 1) {
        current <- as.character(rv$updating$assemble_switch[1])
      }
      assemble_state_modal(rv$updating$ID, current)
    }
    on("state", {
      req(session$userData$mode == "Assemble")
      if (!need_selection(length(selected()))) return()
      open_state(selected())
    })
    # Row icons act on their own row only; the table shows filtered_data().
    row_of <- function(i) match(filtered_data()$ID[as.numeric(i)], rv$data$ID)
    observeEvent(input$state_row, open_state(row_of(input$state_row)))
    observeEvent(input$update_state, {
      if (!isTruthy(input$new_state)) {
        mp_toast("Choose a state first.", type = "warning")
        return()
      }
      n <- nrow(rv$updating)
      rv$updating$assemble_switch <- as.numeric(input$new_state)
      dplyr::tbl(session$userData$con, "assemble") |>
        dplyr::rows_update(
          rv$updating,
          unmatched = "ignore",
          in_place = TRUE,
          copy = TRUE,
          by = "ID"
        )
      rv$data <- rv$data |>
        dplyr::rows_update(
          rv$updating,
          by = "ID"
        )
      trigger("update_assemble_table")
      removeModal()
      mp_toast(paste0(
        mp_n(n, "sample"), " set to ",
        MP_STATE_META[[as.character(input$new_state)]]$label, "."
      ))
    })

    # Toggle lock ----
    init("lock")
    on("lock", {
      req(session$userData$mode == "Assemble")
      if (!need_selection(length(selected()))) return()
      assemble_lock_begin(rv, selected(), unit = "assembly")
    })
    observeEvent(input$lock_row, {
      assemble_lock_begin(rv, row_of(input$lock_row), unit = "assembly")
    })
    observeEvent(input$lock_confirm, {
      if (isTRUE(input$lock_confirm)) assemble_lock_finish(rv)
    })


    # Set Pre-process Opts ----
    observeEvent(input$set_pre_opts, {
      rows <- assemble_opts_rows(rv, as.numeric(input$set_pre_opts), selected())
      if (is.null(rows)) return()
      rv$updating <- rv$data |> dplyr::slice(rows)
      rv$updating_indirect <- rv$updating |> dplyr::slice(0)
      pre_opts_modal(rv)
    })
    observeEvent(input$pre_opts, ignoreInit = T, {
      exists <- input$pre_opts %in% rv$pre_opts$pre_opts
      shinyWidgets::updatePrettyCheckbox(
        inputId = "edit_pre_opts",
        value = !exists
      )
      if (exists) {
        cur <- rv$pre_opts[rv$pre_opts$pre_opts == input$pre_opts, ]
        updateNumericInput(
          inputId = "pre_opts_cpus",
          value = cur$cpus
        )
        updateNumericInput(
          inputId = "pre_opts_memory",
          value = cur$memory
        )
        updateTextAreaInput(
          inputId = "fastp",
          value = cur$fastp
        )
        shinyWidgets::updatePrettyCheckbox(
          inputId = "dedup",
          value = grepl("--dedup", cur$fastp %||% "", fixed = TRUE)
        )
      }
    })
    observeEvent(input$edit_pre_opts, ignoreInit = T, {
      shinyjs::toggleState("pre_opts_cpus", condition = input$edit_pre_opts)
      shinyjs::toggleState("pre_opts_memory", condition = input$edit_pre_opts)
      shinyjs::toggleState("fastp", condition = input$edit_pre_opts)
      shinyjs::toggleState("dedup", condition = input$edit_pre_opts)
      # Check if editing opts that apply beyond selection
      if (input$edit_pre_opts && input$pre_opts %in% rv$data$pre_opts) {
        rv$updating_indirect <- rv$data |>
          dplyr::filter(pre_opts == input$pre_opts) |>
          dplyr::anti_join(rv$updating, by = "ID")

        # Prevent editing opts that apply to locked
        if (nrow(rv$updating_indirect) > 0L && any(rv$updating_indirect$assemble_lock == 1)) {
          mp_alert(
            title = "Locked samples cannot be edited",
            text = paste(
              "This parameter set is also used by locked samples, so its",
              "values cannot be changed. Unlock those samples first."
            ),
            type = "warning"
          )
          shinyWidgets::updatePrettyCheckbox(
            inputId = "edit_pre_opts",
            value = FALSE
          )
          req(F)
        }

        if (nrow(rv$updating_indirect) > 0L) {
          mp_confirm(
            "editing_opts_indirect",
            title = "Edit beyond the selection",
            text = paste0(
              "These preprocessing options also apply to ",
              mp_n(nrow(rv$updating_indirect), "sample"),
              " outside the current selection, which this edit will change too."
            ),
            action_label = "Continue",
            skippable = TRUE
          )
        }
      } else {
        rv$updating_indirect <- rv$updating |> dplyr::slice(0)
      }
    })
    # Confirm editing opts that apply beyond selection
    observeEvent(input$editing_opts_indirect, ignoreInit = T, {
      if (!input$editing_opts_indirect) {
        rv$updating_indirect <- rv$updating |> dplyr::slice(0)
        shinyWidgets::updatePrettyCheckbox(
          inputId = "edit_pre_opts",
          value = FALSE
        )
      }
    })
    observeEvent(input$update_pre_opts, ignoreInit = T, {
      if (input$edit_pre_opts) {
        dplyr::tbl(session$userData$con, "pre_opts") |>
          dplyr::rows_upsert(
            data.frame(
              pre_opts = req(input$pre_opts),
              cpus = req(input$pre_opts_cpus),
              memory = req(input$pre_opts_memory),
              fastp = .fastp_set_dedup(req(input$fastp), isTRUE(input$dedup))
            ),
            in_place = TRUE,
            copy = TRUE,
            by = "pre_opts"
          )
        rv$pre_opts <- dplyr::tbl(session$userData$con, "pre_opts") |>
          dplyr::collect()
      }
      ## Update Assembly / Pre-processing Tables ----
      update <- data.frame(
        ID = c(rv$updating$ID, rv$updating_indirect$ID),
        pre_opts = input$pre_opts,
        assemble_switch = 1
      )
      dplyr::tbl(session$userData$con, "preprocess") |>
        dplyr::rows_update(
          update[, c("ID", "pre_opts")],
          unmatched = "ignore",
          in_place = TRUE,
          copy = TRUE,
          by = "ID"
        )
      dplyr::tbl(session$userData$con, "assemble") |>
        dplyr::rows_update(
          update[, c("ID", "assemble_switch")],
          unmatched = "ignore",
          in_place = TRUE,
          copy = TRUE,
          by = "ID"
        )
      rv$data <- rv$data |>
        dplyr::rows_update(
          update,
          by = "ID"
        ) |>
        dplyr::mutate(
          output = dplyr::case_when(
            assemble_switch > 1 ~ "output",
            .default = NA_character_
          ),
          view = dplyr::case_when(
            assemble_switch > 1 ~ "details",
            .default = NA_character_
          ),
        )
      rv$updating <- rv$updating_indirect <- NULL
      removeModal()
      trigger("update_assemble_table")
      mp_opts_saved_toast(nrow(update), input$pre_opts)
    })

    # Set Assemble Opts ----
    observeEvent(input$set_assemble_opts, {
      rows <- assemble_opts_rows(rv, as.numeric(input$set_assemble_opts), selected())
      if (is.null(rows)) return()
      rv$updating <- rv$data |> dplyr::slice(rows)
      rv$updating_indirect <- rv$updating |> dplyr::slice(0)
      assemble_opts_modal(rv)
    })
    observeEvent(input$set_maptoref_ref, {
      row <- as.numeric(input$set_maptoref_ref)
      if (!need_unlocked(assemble_locked_ids(rv, row))) return()
      id <- rv$data$ID[row]
      rv$mtr_ref_id <- id
      cur <- DBI::dbGetQuery(
        session$userData$con,
        "SELECT maptoref_ref, maptoref_topology FROM assemble WHERE ID = ?",
        params = list(id)
      )
      maptoref_ref_modal(id, cur$maptoref_ref, cur$maptoref_topology)
    })
    # Only a FASTA needs the topology select.
    observeEvent(input$maptoref_ref_value, {
      shinyjs::toggle("maptoref_ref_topology",
                      condition = .mtr_needs_topology(input$maptoref_ref_value %||% ""))
    }, ignoreNULL = FALSE)
    observeEvent(input$update_maptoref_ref, {
      id <- req(rv$mtr_ref_id)
      res <- tryCatch({
        val <- .mtr_validate_refs(input$maptoref_ref_value %||% "", ids = id,
                                  context = "the MapToRef reference")
        topo <- .mtr_validate_ref_topology(val, input$maptoref_ref_topology %||% "",
                                       ids = id, context = "the MapToRef reference")
        list(val = val, topo = topo)
      }, error = function(e) {
        mp_alert(title = "Invalid reference", text = conditionMessage(e), type = "error")
        NULL
      })
      if (is.null(res)) return()
      dplyr::tbl(session$userData$con, "assemble") |>
        dplyr::rows_update(
          data.frame(ID = id, maptoref_ref = res$val, maptoref_topology = res$topo,
                     assemble_switch = 1),
          unmatched = "ignore", in_place = TRUE, copy = TRUE, by = "ID"
        )
      rv$mtr_ref_id <- NULL
      removeModal()
      trigger("refresh_assemble")
    })
    # Auto method tabs ----
    auto_methods <- c("GetOrganelle", "MitoFinder", "MitoZ")
    auto_tab_ids <- function(m) {
      f <- auto_tab_fields(m)
      alias <- c(cpus = "assemble_opts_cpus", memory = "assemble_opts_memory", mitofinder_db = "mf_db")
      stats::setNames(paste0("auto_", m, "_", ifelse(f %in% names(alias), alias[f], f)), f)
    }
    auto_tab_vals <- function(m) lapply(auto_tab_ids(m), function(i) input[[i]])
    auto_tab_lock <- function(m, on) for (i in auto_tab_ids(m)) shinyjs::toggleState(i, condition = on)
    auto_tab_load <- function(m, row) {
      ids <- auto_tab_ids(m)
      for (f in names(ids)) {
        v <- row[[f]][1]
        if (length(v) && is.na(v)) v <- NULL
        if (f == "join_scaffolds") {
          shinyWidgets::updatePrettyCheckbox(session = session, inputId = ids[[f]],
                                             value = as.logical(v %||% 0))
        } else if (f == "mitoz_clade") {
          updateSelectizeInput(inputId = ids[[f]], selected = v %||% "")
        } else if (f %in% c("cpus", "memory", "max_paths", "max_scaffolds")) {
          updateNumericInput(inputId = ids[[f]], value = v %||% "")
        } else {
          updateTextInput(inputId = ids[[f]], value = v %||% (if (f == "mitoz") .mitoz_default else ""))
        }
      }
    }
    auto_tab_saved <- function(m) rv$assemble_opts$assemble_opts[rv$assemble_opts$assembler %in% m]
    auto_tab_row <- function(s) rv$assemble_opts[rv$assemble_opts$assemble_opts %in% s, ]
    auto_tab_state <- function(m) {
      other_sets <- unlist(lapply(setdiff(auto_methods, m), function(o) {
        if (isTRUE(input[[paste0("auto_inc_", o)]])) input[[paste0("auto_set_", o)]]
      }))
      auto_tab_status(m, input[[paste0("auto_inc_", m)]], input[[paste0("auto_set_", m)]],
                      auto_tab_vals(m), rv$assemble_opts, input$assemble_opts, other_sets)
    }
    auto_locked_alert <- function() {
      mp_alert(
        title = "Locked samples cannot be edited",
        text = paste(
          "This parameter set is also used by locked samples, so its",
          "values cannot be changed. Unlock those samples first."
        ),
        type = "warning"
      )
    }
    auto_tabs_reload <- function(members) {
      sets <- auto_tab_sets(rv$assemble_opts, members)
      for (m in auto_methods) {
        s <- sets[[m]]
        shinyWidgets::updatePrettyCheckbox(session = session, inputId = paste0("auto_inc_", m),
                                           value = !is.na(s))
        updateSelectizeInput(inputId = paste0("auto_set_", m), selected = s %|NA|% "")
        if (!is.na(s)) auto_tab_load(m, auto_tab_row(s))
        shinyWidgets::updatePrettyCheckbox(session = session, inputId = paste0("auto_edit_", m),
                                           value = FALSE)
      }
    }
    lapply(auto_methods, function(m) {
      set_id <- paste0("auto_set_", m)
      edit_id <- paste0("auto_edit_", m)
      untick <- function() shinyWidgets::updatePrettyCheckbox(session = session, inputId = edit_id,
                                                              value = FALSE)
      observeEvent(input[[set_id]], ignoreInit = TRUE, {
        s <- input[[set_id]]
        if (s %in% auto_tab_saved(m)) {
          auto_tab_load(m, auto_tab_row(s))
          untick()
        } else if (nzchar(s)) {
          auto_tab_load(m, auto_tab_new_row(rv$assemble_opts, m, s))
          shinyWidgets::updatePrettyCheckbox(session = session, inputId = edit_id, value = TRUE)
        }
      })
      observeEvent(input[[edit_id]], ignoreInit = TRUE, {
        s <- input[[set_id]] %||% ""
        if (!isTRUE(input[[edit_id]])) {
          auto_tab_lock(m, FALSE)
          if (s %in% auto_tab_saved(m)) {
            auto_tab_load(m, auto_tab_row(s))
          } else if (nzchar(s)) {
            updateSelectizeInput(inputId = set_id, selected = "")
          }
          return()
        }
        if (!nzchar(s)) {
          untick()
          return()
        }
        if (s %in% auto_tab_saved(m)) {
          ind <- setdiff(auto_samples_using(session$userData$con, s), rv$updating$ID)
          if (any(rv$data$assemble_lock[rv$data$ID %in% ind] %in% 1)) {
            auto_locked_alert()
            untick()
            return()
          }
          if (length(ind)) {
            picked <- auto_picked_rerun(session$userData$con, character(0), NA, indirect = ind)
            mp_confirm(
              paste0("auto_edit_confirm_", m),
              title = "Edit a shared set",
              text = paste0("Set '", s, "' is also used by ", mp_n(length(ind), "sample"),
                            " outside the current selection. Saving changes will set them to run again.",
                            if (picked > 0L) paste0(" ", auto_picked_msg(picked))),
              action_label = "Continue"
            )
          }
        }
        auto_tab_lock(m, TRUE)
      })
      observeEvent(input[[paste0("auto_edit_confirm_", m)]], ignoreInit = TRUE, {
        if (!isTRUE(input[[paste0("auto_edit_confirm_", m)]])) untick()
      })
      observe({
        req(identical(input$assembler, "Auto"))
        st <- auto_tab_state(m)
        look <- list(ready = c("circle-check", "Ready", "mp-fg-success"),
                     attention = c("triangle-exclamation", "Needs attention", "mp-fg-warning"),
                     off = c("circle-minus", "Off", "mp-fg-neutral"))[[st$state]]
        tab <- paste0("auto_tab_", m)
        shinyjs::html(tab, as.character(tagList(m, " ", icon(look[1]), " ", look[2])))
        shinyjs::removeClass(tab, "mp-fg-success mp-fg-warning mp-fg-neutral")
        shinyjs::addClass(tab, look[3])
        shinyjs::html(paste0("auto_reason_", m), htmltools::htmlEscape(st$reason))
        sets <- auto_tab_sets(rv$assemble_opts, auto_tab_row(input$assemble_opts)$auto_members[1])
        d <- intersect(attr(sets, "dropped"), auto_tab_saved(m))
        shinyjs::html(paste0("auto_note_", m), if (length(d)) htmltools::htmlEscape(paste0(
          "This Auto set had more than one ", m, " set. Only '", sets[[m]], "' is kept when you save."
        )) else "")
      })
    })
    observeEvent(input$assemble_opts, ignoreInit = T, {
      exists <- input$assemble_opts %in% rv$assemble_opts$assemble_opts
      shinyWidgets::updatePrettyCheckbox(
        inputId = "edit_assemble_opts",
        value = !exists
      )
      if (exists) {
        cur <- rv$assemble_opts[rv$assemble_opts$assemble_opts == input$assemble_opts, ]
        updateNumericInput(
          inputId = "assemble_opts_cpus",
          value = cur$cpus
        )
        updateNumericInput(
          inputId = "assemble_opts_memory",
          value = cur$memory
        )
        updateNumericInput(
          inputId = "max_paths",
          value = cur$max_paths %||% 10
        )
        updateNumericInput(
          inputId = "max_scaffolds",
          value = cur$max_scaffolds %||% 10
        )
        updateNumericInput(
          inputId = "min_assembly_length",
          value = cur$min_assembly_length %||% 500
        )
        shinyWidgets::updatePrettyCheckbox(
          session = session,
          inputId = "join_scaffolds",
          value = as.logical(cur$join_scaffolds %||% 0)
        )
        updateTextAreaInput(
          inputId = "getOrganelle",
          value = cur$getOrganelle
        )
        updateTextAreaInput(
          inputId = "seeds_db",
          value = cur$seeds_db
        )
        updateTextAreaInput(
          inputId = "labels_db",
          value = cur$labels_db
        )
        updateTextAreaInput(
          inputId = "mf_db",
          value = cur$mitofinder_db
        )
        updateTextAreaInput(
          inputId = "mitofinder",
          value = cur$mitofinder
        )
        updateSelectInput(inputId = "maptoref_mapper",
                          selected = cur$maptoref_mapper %||% "bowtie2")
        updateTextInput(inputId = "maptoref", value = cur$maptoref)
        updateTextInput(inputId = "maptoref_consensus", value = cur$maptoref_consensus)
        updateNumericInput(inputId = "maptoref_iter", value = cur$maptoref_iter)
        updateTextInput(inputId = "mitoz", value = cur$mitoz %||% .mitoz_default %|NA|% .mitoz_default)
        updateSelectizeInput(
          inputId = "mitoz_clade",
          selected = if (identical(cur$assembler, "MitoZ") && !is.na(cur$mitoz_clade)) {
            cur$mitoz_clade
          } else {
            ""
          }
        )
        updateSelectizeInput(
          inputId = "assembler",
          selected = cur$assembler
        )
        maptoref_ids <- c("maptoref_mapper",
                          "maptoref", "maptoref_consensus", "maptoref_iter")
        mitoz_ids <- c("mitoz", "mitoz_clade")
        # Each help line lives inside its input's container, so toggling the
        # input shows/hides its help too (no separate help_* toggles needed).
        if (cur$assembler == "GetOrganelle") {
          shinyjs::hide(id = "mitofinder")
          shinyjs::hide(id = "mf_db")
          shinyjs::show(id = "getOrganelle")
          shinyjs::show(id = "seeds_db")
          shinyjs::show(id = "labels_db")
          for (i in c(maptoref_ids, mitoz_ids)) shinyjs::hide(id = i)
        } else if (cur$assembler == "MitoFinder") {
          shinyjs::show(id = "mitofinder")
          shinyjs::show(id = "mf_db")
          shinyjs::hide(id = "getOrganelle")
          shinyjs::hide(id = "seeds_db")
          shinyjs::hide(id = "labels_db")
          for (i in c(maptoref_ids, mitoz_ids)) shinyjs::hide(id = i)
        } else if (cur$assembler == "MapToRef") {
          shinyjs::hide(id = "mitofinder")
          shinyjs::hide(id = "mf_db")
          shinyjs::hide(id = "getOrganelle")
          shinyjs::hide(id = "seeds_db")
          shinyjs::hide(id = "labels_db")
          for (i in mitoz_ids) shinyjs::hide(id = i)
          for (i in maptoref_ids) shinyjs::show(id = i)
        } else if (cur$assembler == "MitoZ") {
          for (i in c("mitofinder", "mf_db", "getOrganelle", "seeds_db",
                      "labels_db", maptoref_ids)) shinyjs::hide(id = i)
          for (i in mitoz_ids) shinyjs::show(id = i)
        }
        auto_tabs_reload(cur$auto_members[1])
        auto_fields_toggle(cur$assembler)
      }
    })
    observeEvent(input$edit_assemble_opts, ignoreInit = T, {
      shinyjs::toggleState("assembler", condition = input$edit_assemble_opts)
      shinyjs::toggleState("assemble_opts_cpus", condition = input$edit_assemble_opts)
      shinyjs::toggleState("assemble_opts_memory", condition = input$edit_assemble_opts)
      shinyjs::toggleState("getOrganelle", condition = input$edit_assemble_opts)
      shinyjs::toggleState("seeds_db", condition = input$edit_assemble_opts)
      shinyjs::toggleState("labels_db", condition = input$edit_assemble_opts)
      shinyjs::toggleState("mf_db", condition = input$edit_assemble_opts)
      shinyjs::toggleState("mitofinder", condition = input$edit_assemble_opts)
      shinyjs::toggleState("mitoz", condition = input$edit_assemble_opts)
      shinyjs::toggleState("mitoz_clade", condition = input$edit_assemble_opts)
      shinyjs::toggleState("max_paths", condition = input$edit_assemble_opts)
      shinyjs::toggleState("max_scaffolds", condition = input$edit_assemble_opts)
      shinyjs::toggleState("min_assembly_length", condition = input$edit_assemble_opts)
      shinyjs::toggleState("join_scaffolds", condition = input$edit_assemble_opts)
      for (i in c("maptoref_mapper",
                  "maptoref", "maptoref_consensus", "maptoref_iter",
                  paste0(rep(c("auto_inc_", "auto_set_", "auto_edit_"), each = 3), auto_methods))) {
        shinyjs::toggleState(i, condition = input$edit_assemble_opts)
      }
      for (m in auto_methods) {
        auto_tab_lock(m, input$edit_assemble_opts && isTRUE(input[[paste0("auto_edit_", m)]]))
      }
      # Check if editing opts that apply beyond selection (Auto samples included)
      if (input$edit_assemble_opts) {
        rv$updating_indirect <- rv$data |>
          dplyr::filter(ID %in% auto_samples_using(session$userData$con, input$assemble_opts)) |>
          dplyr::anti_join(rv$updating, by = "ID")
        # Prevent editing opts that apply to locked samples
        if (nrow(rv$updating_indirect) > 0L && any(rv$updating_indirect$assemble_lock == 1)) {
          mp_alert(
            title = "Locked samples cannot be edited",
            text = paste(
              "This parameter set is also used by locked samples, so its",
              "values cannot be changed. Unlock those samples first."
            ),
            type = "warning"
          )
          shinyWidgets::updatePrettyCheckbox(
            inputId = "edit_assemble_opts",
            value = FALSE
          )
          req(F)
        }
        # Confirm editing opts that apply beyond selection, or that rerun picked samples as Auto
        n_ind <- nrow(rv$updating_indirect)
        picked <- auto_picked_rerun(session$userData$con, rv$updating$ID, input$assemble_opts,
                                    indirect = rv$updating_indirect$ID)
        if (n_ind > 0L || picked > 0L) {
          mp_confirm(
            "editing_assemble_opts_indirect",
            title = if (n_ind > 0L) "Edit beyond the selection" else "Run as Auto again",
            text = trimws(paste0(
              if (n_ind > 0L) paste0(
                "These assembly options also apply to ", mp_n(n_ind, "sample"),
                " outside the current selection, which this edit will change too."
              ),
              if (picked > 0L) paste0(" ", auto_picked_msg(picked))
            )),
            action_label = "Continue",
            skippable = picked == 0L
          )
        }
      } else {
        rv$updating_indirect <- rv$updating |> dplyr::slice(0)
      }
    })
    # Confirm editing opts that apply beyond selection
    observeEvent(input$editing_assemble_opts_indirect, ignoreInit = T, {
      if (!input$editing_assemble_opts_indirect) {
        rv$updating_indirect <- rv$updating |> dplyr::slice(0)
        shinyWidgets::updatePrettyCheckbox(
          inputId = "edit_assemble_opts",
          value = FALSE
        )
      }
    })
    # toggle parameters depending on selected assembler. Each help line lives
    # inside its input's container, so toggling the input carries its help too.
    # Switching mapper swaps the options box only when it still holds the
    # other mapper's default.
    observeEvent(input$maptoref_mapper, {
      cur <- trimws(input$maptoref %||% "")
      defaults <- .mtr_mapper_defaults
      if (cur %in% defaults) {
        updateTextInput(inputId = "maptoref",
                        value = defaults[[input$maptoref_mapper]])
      }
      for (m in names(defaults)) {
        shinyjs::toggle(id = paste0("help_icon_", m), condition = m == input$maptoref_mapper)
        shinyjs::toggle(id = paste0("help_maptoref_", m), condition = m == input$maptoref_mapper)
      }
    }, ignoreInit = TRUE)
    observeEvent(input$assembler, {
      maptoref_ids <- c("maptoref_mapper",
                        "maptoref", "maptoref_consensus", "maptoref_iter")
      mitoz_ids <- c("mitoz", "mitoz_clade")
      if (input$assembler == "GetOrganelle") {
        shinyjs::hide(id = "mitofinder")
        shinyjs::hide(id = "mf_db")
        shinyjs::show(id = "getOrganelle")
        shinyjs::show(id = "seeds_db")
        shinyjs::show(id = "labels_db")
        for (i in c(maptoref_ids, mitoz_ids)) shinyjs::hide(id = i)
      } else if (input$assembler == "MitoFinder") {
        shinyjs::show(id = "mitofinder")
        shinyjs::show(id = "mf_db")
        shinyjs::hide(id = "getOrganelle")
        shinyjs::hide(id = "seeds_db")
        shinyjs::hide(id = "labels_db")
        for (i in c(maptoref_ids, mitoz_ids)) shinyjs::hide(id = i)
      } else if (input$assembler == "MapToRef") {
        shinyjs::hide(id = "mitofinder")
        shinyjs::hide(id = "mf_db")
        shinyjs::hide(id = "getOrganelle")
        shinyjs::hide(id = "seeds_db")
        shinyjs::hide(id = "labels_db")
        for (i in mitoz_ids) shinyjs::hide(id = i)
        for (i in maptoref_ids) shinyjs::show(id = i)
      } else if (input$assembler == "MitoZ") {
        for (i in c("mitofinder", "mf_db", "getOrganelle", "seeds_db",
                    "labels_db", maptoref_ids)) shinyjs::hide(id = i)
        for (i in mitoz_ids) shinyjs::show(id = i)
      }
      if (identical(input$assembler, "Auto")) {
        o <- rv$assemble_opts
        auto_tabs_reload(o$auto_members[o$assemble_opts %in% input$assemble_opts][1])
      }
      auto_fields_toggle(input$assembler)
    })
    ## Save Changes ----
    observeEvent(input$save_picked_confirm, {
      if (isTRUE(input$save_picked_confirm)) {
        rv$picked_ok <- TRUE
        shinyjs::click("update_assemble_opts")
      }
    })
    observeEvent(input$update_assemble_opts, ignoreInit = T, {
      # Plain save that reruns picked samples as Auto: confirm first (the Edit route asked already)
      if (!isTRUE(input$edit_assemble_opts) && !isTRUE(rv$picked_ok)) {
        picked <- auto_picked_rerun(session$userData$con, rv$updating$ID, input$assemble_opts)
        if (picked > 0L) {
          mp_confirm("save_picked_confirm", title = "Run as Auto again",
                     text = auto_picked_msg(picked), action_label = "Continue")
          return()
        }
      }
      rv$picked_ok <- NULL
      auto_rerun <- character(0)
      ## Add to params table if new or editing ----
      if (input$edit_assemble_opts) {
        if (identical(input$assembler, "MapToRef") &&
            grepl(.mtr_bad_chars_re, paste(input$maptoref %||% "",
                                           input$maptoref_consensus %||% ""))) {
          mp_alert(
            title = "Invalid characters in MapToRef options",
            text = paste("The mapper and samtools consensus values",
                         "are passed through a shell call, so they cannot",
                         "contain a quote, dollar sign, backtick, or backslash."),
            type = "error"
          )
          return()
        }
        mz_problem <- mitoz_opts_problem(input$assembler, input$mitoz_clade, input$mitoz)
        if (!is.null(mz_problem)) {
          mp_alert(title = "Check MitoZ options", text = mz_problem, type = "error")
          return()
        }
        con <- session$userData$con
        in_auto <- auto_sets_containing(con, input$assemble_opts)
        if (length(in_auto) && (input$assembler %in% c("MapToRef", "Auto") ||
                                !isTRUE(input$max_paths <= 99))) {
          mp_alert(
            title = "Check assembly options",
            text = paste0(
              "This set is part of Auto set ", paste(in_auto, collapse = ", "),
              ". A set in Auto cannot use MapToRef or Auto, and needs a maximum ",
              "number of assembly paths of 99 or less."
            ),
            type = "error"
          )
          return()
        }
        auto <- member_rows <- NULL
        if (identical(input$assembler, "Auto")) {
          st <- lapply(stats::setNames(nm = auto_methods), auto_tab_state)
          state <- vapply(st, `[[`, "", "state")
          if (any(state == "attention")) {
            bad <- st[state == "attention"]
            mp_alert(title = "Check Auto methods", type = "error",
                     text = paste0(names(bad), ": ", vapply(bad, `[[`, "", "reason"), collapse = " "))
            return()
          }
          if (sum(state == "ready") < 2L) {
            mp_alert(title = "Check Auto methods", text = "Auto needs at least two methods that are ready.",
                     type = "error")
            return()
          }
          members <- vapply(auto_methods[state == "ready"], function(m) input[[paste0("auto_set_", m)]], "")
          for (m in names(members)) {
            row <- auto_tab_row(members[[m]])
            vals <- auto_tab_vals(m)
            if (!auto_tab_changed(vals, row)) next
            r <- as.data.frame(if (nrow(row)) row else auto_tab_new_row(rv$assemble_opts, m, members[[m]]))
            vals$join_scaffolds <- as.integer(isTRUE(vals$join_scaffolds))
            if (m == "MitoZ" && !nzchar(trimws(vals$mitoz %||% ""))) vals$mitoz <- .mitoz_default
            for (f in c("max_paths", "max_scaffolds")) vals[[f]] <- as.integer(vals[[f]])
            for (f in names(vals)) r[[f]] <- vals[[f]] %||% NA
            member_rows <- rbind(member_rows, r)
            auto_rerun <- c(auto_rerun, setdiff(auto_samples_using(con, members[[m]]), rv$updating$ID))
          }
          if (any(rv$data$assemble_lock[rv$data$ID %in% auto_rerun] %in% 1)) {
            auto_locked_alert()
            return()
          }
          old <- rv$assemble_opts[rv$assemble_opts$assemble_opts == input$assemble_opts, ]
          auto <- auto_members_set(old$auto_members[1], unname(members),
                                   old$auto_next_block[1] %|NA|% 1L)
        }
        opts_row <- data.frame(
          assemble_opts = req(input$assemble_opts),
          cpus = req(input$assemble_opts_cpus),
          memory = req(input$assemble_opts_memory),
          getOrganelle = req(input$getOrganelle),
          seeds_db = req(input$seeds_db),
          labels_db = req(input$labels_db),
          assembler = req(input$assembler),
          mitofinder_db = req(input$mf_db),
          mitofinder = req(input$mitofinder),
          max_paths = as.integer(req(input$max_paths)),
          max_scaffolds = as.integer(req(input$max_scaffolds)),
          min_assembly_length = as.integer(req(input$min_assembly_length)),
          join_scaffolds = as.integer(isTRUE(input$join_scaffolds)),
          maptoref_ref = NA_character_,
          maptoref_mapper = input$maptoref_mapper %||% "bowtie2",
          maptoref = if (nzchar(trimws(input$maptoref %||% ""))) {
            input$maptoref
          } else {
            .mtr_mapper_defaults[[input$maptoref_mapper %||% "bowtie2"]]
          },
          maptoref_consensus = if (nzchar(trimws(input$maptoref_consensus %||% ""))) {
            input$maptoref_consensus
          } else {
            .mtr_default_consensus
          },
          maptoref_iter = as.integer(input$maptoref_iter %||% 5L) %|NA|% 5L,
          maptoref_topology = NA_character_,
          mitoz = if (identical(input$assembler, "MitoZ") &&
                      nzchar(trimws(input$mitoz %||% ""))) {
            input$mitoz
          } else {
            .mitoz_default
          },
          mitoz_clade = if (identical(input$assembler, "MitoZ")) {
            input$mitoz_clade
          } else {
            NA_character_
          }
        )
        if (!is.null(auto)) {
          opts_row$auto_members <- auto$members
          opts_row$auto_next_block <- auto$next_block
        }
        if (is.null(auto)) {
          dplyr::tbl(con, "assemble_opts") |>
            dplyr::rows_upsert(
              opts_row,
              in_place = TRUE,
              copy = TRUE,
              by = "assemble_opts"
            )
        } else {
          auto_tabs_save(con, opts_row, member_rows)
        }
        rv$assemble_opts <- dplyr::tbl(session$userData$con, "assemble_opts") |>
          dplyr::collect()
      }
      ## Update Assembly Table ----
      # Captured before the write, rv$updating is cleared below. Indirect samples keep their set.
      prior <- rv$updating |>
        dplyr::select(dplyr::any_of(c("ID", "assemble_opts")))
      upd_ids <- c(rv$updating$ID, rv$updating_indirect$ID)
      auto_assign(session$userData$con, rv$updating$ID, input$assemble_opts,
                  rerun = unique(c(rv$updating_indirect$ID, auto_rerun)))
      # Re-read rather than patch: the set's assembler and the MapToRef ref
      # cell both depend on the new assignment.
      rv$data <- fetch_data()
      ## Flag samples with no output under the new parameter set ----
      dir_out <- session$userData$dir_out
      unpublished <- prior |> dplyr::slice(0)
      if (nrow(prior) > 0L && "assemble_opts" %in% names(prior) &&
          length(dir_out) == 1L && !is.na(dir_out) && nzchar(dir_out)) {
        unpublished <- prior |>
          dplyr::filter(
            assemble_opts != input$assemble_opts,
            !dir.exists(assemble_out_dir(dir_out, ID, input$assemble_opts))
          )
      }
      rv$updating <- rv$updating_indirect <- NULL
      removeModal()
      trigger("update_assemble_table")
      n_set <- sum(rv$data$ID %in% upd_ids & rv$data$assemble_opts %in% input$assemble_opts)
      if (n_set > 0L) mp_opts_saved_toast(n_set, input$assemble_opts)
      if (length(upd_ids) > n_set) {
        mp_toast(paste0(mp_n(length(upd_ids) - n_set, "sample"),
                        " will run as Auto again and set to Ready to run."))
      }
      n_other <- length(setdiff(auto_rerun, upd_ids))
      if (n_other > 0L) mp_toast(paste0(mp_n(n_other, "other sample"), " set to run again."))
      if (nrow(unpublished) > 0L) {
        shown <- unpublished |> dplyr::slice(seq_len(min(nrow(unpublished), 10)))
        items <- lapply(seq_len(nrow(shown)), function(i) {
          shiny::tags$li(
            shiny::tags$b(shown$ID[i]),
            " previously used ",
            shiny::tags$code(shown$assemble_opts[i])
          )
        })
        if (nrow(unpublished) > nrow(shown)) {
          items <- c(items, list(shiny::tags$li(
            paste0("... and ", nrow(unpublished) - nrow(shown), " more")
          )))
        }
        mp_alert(
          title = "No assembly output for this parameter set",
          text = shiny::tags$div(
            shiny::tags$p(
              "These samples are now assigned to parameter set ",
              shiny::tags$code(input$assemble_opts),
              ", which has no assembly output on disk:"
            ),
            shiny::tags$ul(items),
            shiny::tags$p(
              "Re-run Assembly before locking these samples, or set the ",
              "parameter set back to a name that exists on disk."
            )
          ),
          html = TRUE,
          type = "warning"
        )
      }
    })

    # Set BLAST Opts ----
    observeEvent(input$set_blast_opts, {
      rows <- assemble_opts_rows(rv, as.numeric(input$set_blast_opts), selected())
      if (is.null(rows)) return()
      rv$updating <- rv$data |> dplyr::slice(rows)
      rv$updating_indirect <- rv$updating |> dplyr::slice(0)
      blast_opts_modal(rv)
    })
    observeEvent(input$blast_opts, ignoreInit = T, {
      exists <- input$blast_opts %in% rv$blast_opts$blast_opts
      shinyWidgets::updatePrettyCheckbox(
        inputId = "edit_blast_opts",
        value = !exists
      )
      if (exists) {
        cur <- rv$blast_opts[rv$blast_opts$blast_opts == input$blast_opts, ]
        shinyWidgets::updatePrettyCheckbox(
          inputId = "run_blast",
          value = as.logical(cur$run_blast)
        )
        # isTRUE()/is.na() rather than a bare as.logical(): a row inserted by an
        # older MitoPilot has NA in these columns, which %||% does not catch.
        updateTextInput(
          inputId = "taxids",
          value = if (is.na(cur$taxids %||% NA)) "" else cur$taxids
        )
        shinyWidgets::updatePrettyCheckbox(
          inputId = "remote_blast",
          value = isTRUE(as.logical(cur$remote_blast %||% 0L))
        )
        shinyWidgets::updatePrettyCheckbox(
          inputId = "remote_fallback",
          value = !isFALSE(as.logical(cur$remote_fallback %||% 1L))
        )
        updateTextInput(inputId = "entrez_query", value = cur$entrez_query %||% "")
        updateNumericInput(inputId = "max_target_seqs", value = as.integer(cur$max_target_seqs %||% 5L))
        updateTextAreaInput(inputId = "extra_opts", value = cur$extra_opts %||% "")
        if (as.logical(cur$run_blast)) {
          shinyjs::show(id = "blast_taxids_group")
          shinyjs::show(id = "blast_remote_group")
          # Entrez query only applies to the remote search
          shinyjs::toggle(
            id = "blast_entrez_group",
            condition = isTRUE(as.logical(cur$remote_blast %||% 0L))
          )
          shinyjs::show(id = "blast_mts_group")
          shinyjs::show(id = "blast_extra_group")
        } else {
          shinyjs::hide(id = "blast_taxids_group")
          shinyjs::hide(id = "blast_remote_group")
          shinyjs::hide(id = "blast_entrez_group")
          shinyjs::hide(id = "blast_mts_group")
          shinyjs::hide(id = "blast_extra_group")
        }
      }
    })
    observeEvent(input$edit_blast_opts, ignoreInit = T, {
      shinyjs::toggleState("run_blast",       condition = input$edit_blast_opts)
      shinyjs::toggleState("taxids",          condition = input$edit_blast_opts)
      shinyjs::toggleState("remote_blast",    condition = input$edit_blast_opts)
      shinyjs::toggleState("remote_fallback", condition = input$edit_blast_opts)
      shinyjs::toggleState("entrez_query",    condition = input$edit_blast_opts)
      shinyjs::toggleState("max_target_seqs", condition = input$edit_blast_opts)
      shinyjs::toggleState("extra_opts",      condition = input$edit_blast_opts)
      # Check if editing opts that apply beyond selection
      if (input$edit_blast_opts && input$blast_opts %in% rv$data$blast_opts) {
        rv$updating_indirect <- rv$data |>
          dplyr::filter(blast_opts == input$blast_opts) |>
          dplyr::anti_join(rv$updating, by = "ID")
        if (nrow(rv$updating_indirect) > 0L && any(rv$updating_indirect$assemble_lock == 1)) {
          mp_alert(
            title = "Locked samples cannot be edited",
            text = paste(
              "This parameter set is also used by locked samples, so its",
              "values cannot be changed. Unlock those samples first."
            ),
            type = "warning"
          )
          shinyWidgets::updatePrettyCheckbox(inputId = "edit_blast_opts", value = FALSE)
          req(F)
        }
        if (nrow(rv$updating_indirect) > 0L) {
          mp_confirm(
            "editing_blast_opts_indirect",
            title = "Edit beyond the selection",
            text = paste0(
              "These BLAST options also apply to ",
              mp_n(nrow(rv$updating_indirect), "sample"),
              " outside the current selection, which this edit will change too."
            ),
            action_label = "Continue",
            skippable = TRUE
          )
        }
      } else {
        rv$updating_indirect <- rv$updating |> dplyr::slice(0)
      }
    })
    observeEvent(input$editing_blast_opts_indirect, ignoreInit = T, {
      if (!input$editing_blast_opts_indirect) {
        rv$updating_indirect <- rv$updating |> dplyr::slice(0)
        shinyWidgets::updatePrettyCheckbox(inputId = "edit_blast_opts", value = FALSE)
      }
    })
    # Show/hide search restriction + extra opts when run_blast toggle changes
    observeEvent(input$run_blast, ignoreInit = T, {
      if (isTRUE(input$run_blast)) {
        shinyjs::show(id = "blast_taxids_group")
        shinyjs::show(id = "blast_remote_group")
        shinyjs::toggle(id = "blast_entrez_group", condition = isTRUE(input$remote_blast))
        shinyjs::show(id = "blast_mts_group")
        shinyjs::show(id = "blast_extra_group")
      } else {
        shinyjs::hide(id = "blast_taxids_group")
        shinyjs::hide(id = "blast_remote_group")
        shinyjs::hide(id = "blast_entrez_group")
        shinyjs::hide(id = "blast_mts_group")
        shinyjs::hide(id = "blast_extra_group")
      }
    })
    # Entrez query is remote-only, so reveal it live with the remote toggle
    observeEvent(input$remote_blast, ignoreInit = T, {
      shinyjs::toggle(
        id = "blast_entrez_group",
        condition = isTRUE(input$run_blast) && isTRUE(input$remote_blast)
      )
    })
    observeEvent(input$update_blast_opts, ignoreInit = T, {
      if (input$edit_blast_opts) {
        # Numeric NCBI taxon IDs only; validated here, with no network lookup, so
        # the save path keeps working offline.
        taxids <- paste(
          trimws(strsplit(trimws(input$taxids %||% ""), ",")[[1]]),
          collapse = ","
        )
        if (nzchar(taxids) && !grepl("^[0-9]+(,[0-9]+)*$", taxids)) {
          mp_alert(
            title = "Invalid taxon restriction",
            text = paste0(
              "Enter comma-separated numeric NCBI taxon IDs (e.g. 7711 or ",
              "7711,6656), or leave the field blank. Look up IDs at ",
              "https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi"
            ),
            type = "error"
          )
          req(F)
        }
        dplyr::tbl(session$userData$con, "blast_opts") |>
          dplyr::rows_upsert(
            data.frame(
              blast_opts      = req(input$blast_opts),
              run_blast       = as.integer(isTRUE(input$run_blast)),
              # An emptied field is stored as the historical default rather than
              # "": that is a no-op for the local search (so emptying the field is
              # the documented way out of a blocked legacy query) and it keeps a
              # remote search mitochondrion-restricted instead of hitting all of
              # core_nt, where a nuclear or NUMT record could win rank 1.
              # Forced to the default whenever Remote BLAST is off. The field is
              # hidden in that state, so a value left over from a previous remote
              # setup would otherwise be saved unseen and then fail every sample
              # at the local search, with the field needed to fix it invisible.
              entrez_query    = if (isTRUE(input$remote_blast) &&
                                    nzchar(trimws(input$entrez_query %||% ""))) {
                input$entrez_query
              } else {
                "mitochondrion[Location]"
              },
              taxids          = taxids,
              remote_blast    = as.integer(isTRUE(input$remote_blast)),
              remote_fallback = as.integer(input$remote_fallback %||% TRUE),
              max_target_seqs = as.integer(input$max_target_seqs %||% 5L),
              extra_opts      = input$extra_opts %||% ""
            ),
            in_place = TRUE,
            copy = TRUE,
            by = "blast_opts"
          )
        rv$blast_opts <- dplyr::tbl(session$userData$con, "blast_opts") |>
          dplyr::collect()
      }
      update <- data.frame(
        ID = c(rv$updating$ID, rv$updating_indirect$ID),
        blast_opts = input$blast_opts,
        assemble_switch = 1L
      )
      dplyr::tbl(session$userData$con, "assemble") |>
        dplyr::rows_update(
          update,
          unmatched = "ignore",
          in_place = TRUE,
          copy = TRUE,
          by = "ID"
        )
      rv$data <- rv$data |>
        dplyr::rows_update(update, by = "ID")
      rv$updating <- rv$updating_indirect <- NULL
      removeModal()
      trigger("update_assemble_table")
      mp_opts_saved_toast(nrow(update), input$blast_opts)
    })

    # Open output folder ----
    observeEvent(input$output, ignoreInit = T, {
      i <- as.numeric(input$output)
      pth <- file.path(session$userData$dir_out, rv$data$ID[i], "assemble")
      if (!isTRUE(rv$data$assemble_opts[i] == rv$data$auto_set[i])) {
        pth <- file.path(pth, rv$data$assemble_opts[i])
      }
      open_path(pth)
    })

    # Open Assembly Details ----
    observeEvent(input$details, ignoreInit = T, {
      rv$updating <- rv$data |> dplyr::slice(as.numeric(input$details))
      trigger("coverage_modal")
    })
    assembly_coverage_details_server(ns("coverage_details"), rv)

    # Open All BLAST Hits ----
    observeEvent(input$all_blast_hits, ignoreInit = T, {
      rv$updating <- rv$data |> dplyr::slice(as.numeric(input$all_blast_hits))
      blast_hits_modal(rv)
    })

    # Compare and pick (Auto) ----
    observeEvent(input$compare_pick, ignoreInit = T, {
      rv$auto_id <- rv$data$ID[row_of(input$compare_pick)]
      rv$auto_cmp <- auto_candidates_summary(session$userData$con, rv$auto_id)
      auto_compare_modal(rv$auto_cmp, rv$auto_id)
    })
    observeEvent(input$auto_use, ignoreInit = T, {
      rv$auto_use_set <- rv$auto_cmp$set[as.numeric(input$auto_use)]
      mp_confirm("auto_use_confirm", title = "Use this result",
                 text = paste0("Keep the result of '", rv$auto_use_set, "' for ", rv$auto_id,
                               "? The other results are removed from its records. ",
                               "To pick again later, the sample has to run as Auto again."),
                 action_label = "Use this")
    })
    observeEvent(input$auto_use_confirm, {
      req(isTRUE(input$auto_use_confirm))
      warn <- NULL
      ok <- tryCatch(withCallingHandlers(
        auto_pick_candidate(session$userData$con, session$userData$dir_out, rv$auto_id, rv$auto_use_set),
        warning = function(w) {
          warn <<- conditionMessage(w)
          invokeRestart("muffleWarning")
        }
      ), error = function(e) {
        mp_alert("Not picked", conditionMessage(e), type = "error")
        FALSE
      })
      req(isTRUE(ok))
      removeModal()
      trigger("refresh_assemble")
      if (is.null(warn)) {
        mp_toast(paste0(rv$auto_id, " now uses '", rv$auto_use_set, "'."), type = "success")
      } else {
        mp_alert("Picked, with a problem", warn, type = "warning")
      }
    })

    # CSV Export ----
    .export_cols_drop <- c("ignore_flags", "min_assembly_length", "output", "view", "blast_hits", "poor_blast_ref",
                           "auto_n")

    observe({
      shinyjs::toggleState("export_selected", condition = length(selected()) > 0)
    })

    output$export_selected <- downloadHandler(
      filename = function() paste0("assemble_selected_", Sys.Date(), ".csv"),
      content = function(file) {
        req(length(selected()) > 0)
        rv$data |>
          dplyr::slice(selected()) |>
          dplyr::select(-dplyr::any_of(.export_cols_drop)) |>
          write.csv(file, row.names = FALSE)
      }
    )

    output$export_all <- downloadHandler(
      filename = function() paste0("assemble_all_", Sys.Date(), ".csv"),
      content = function(file) {
        rv$data |>
          dplyr::select(-dplyr::any_of(.export_cols_drop)) |>
          write.csv(file, row.names = FALSE)
      }
    )
  })
}
