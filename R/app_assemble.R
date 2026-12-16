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
              minWidth = 130,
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
            assemble_opts_shown = colDef(
              show = TRUE, class = .grp("assemble_opts"), headerClass = .grp("assemble_opts"),
              name = mp_col_name("assemble_opts"),
              header = mp_col_header("assemble_opts"),
              html = T,
              minWidth = 130,
              cell = rt_link(ns("set_assemble_opts"), title = "Edit assembly options",
                             lock_col = "assemble_lock")
            ),
            blast_opts = colDef(
              show = TRUE, class = .grp("blast_opts"), headerClass = .grp("blast_opts"),
              name = mp_col_name("blast_opts"),
              header = mp_col_header("blast_opts"),
              html = T,
              minWidth = 120,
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
                "function(ci) { return ci.value === 'pick' ? (%s)(ci) : (ci.value === 'undo' ? (%s)(ci) : '') + (%s)(ci); }",
                rt_icon_bttn_text(ns("compare_pick"), "fas fa-scale-balanced fa-xs",
                                  label = "Compare and pick",
                                  title = "Compare the multi-method results and pick one"),
                rt_icon_bttn_text(ns("undo_pick"), "fas fa-rotate-left fa-xs", label = "Undo pick",
                                  title = "Undo the pick and compare the multi-method results again",
                                  icon_only = TRUE),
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
      rv$multi_ok <- rv$picked_ok <- NULL
      st <- assemble_opts_modal(rv)
      if (is.null(st)) return()
      opts_load(st)
      opts_win$multi <- opts_short(st$multi, "Auto") %|NA|% ""
      opts_win$min_len <- opts_multi_min_len(rv$assemble_opts, st$multi)
      opts_opened(opts_opened() + 1)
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
    # Method tabs ----
    opts_win <- new.env()
    opts_opened <- reactiveVal(0)
    tab_ids <- function(m) {
      f <- auto_tab_fields(m)
      alias <- c(cpus = "assemble_opts_cpus", memory = "assemble_opts_memory", mitofinder_db = "mf_db")
      stats::setNames(paste0("opts_", m, "_", ifelse(f %in% names(alias), alias[f], f)), f)
    }
    tab_vals <- function(m) lapply(tab_ids(m), function(i) input[[i]])
    tab_lock <- function(m, on) for (i in tab_ids(m)) shinyjs::toggleState(i, condition = on)
    tab_row <- function(s) rv$assemble_opts[rv$assemble_opts$assemble_opts %in% s, ]
    tab_load <- function(m, row) {
      ids <- tab_ids(m)
      for (f in names(ids)) {
        v <- row[[f]][1]
        if (length(v) && is.na(v)) v <- NULL
        if (f == "join_scaffolds") {
          shinyWidgets::updatePrettyCheckbox(session = session, inputId = ids[[f]],
                                             value = as.logical(v %||% 0))
        } else if (f == "mitoz_clade") {
          updateSelectizeInput(inputId = ids[[f]], selected = v %||% "")
        } else if (f == "maptoref_mapper") {
          updateSelectInput(inputId = ids[[f]], selected = v %||% "bowtie2")
        } else if (f %in% c("cpus", "memory", "max_paths", "max_scaffolds", "min_assembly_length",
                            "maptoref_iter")) {
          updateNumericInput(inputId = ids[[f]], value = v %||% "")
        } else {
          updateTextInput(inputId = ids[[f]], value = v %||% (if (f == "mitoz") .mitoz_default else ""))
        }
      }
    }
    uses <- reactive(OPTS_METHODS[vapply(OPTS_METHODS, function(m) isTRUE(input[[paste0("opts_use_", m)]]), logical(1))])
    n_on <- reactive(length(uses()))
    tab_state <- function(m) {
      auto_tab_status(m, input[[paste0("opts_use_", m)]], input[[paste0("opts_set_", m)]],
                      tab_vals(m), rv$assemble_opts, n_on())
    }
    # Sets every tab from an opts_window_state() result; opts_win holds the values put
    # in the pickers, so their observers skip them.
    opts_load <- function(st) {
      o <- rv$assemble_opts
      for (m in OPTS_METHODS) {
        new <- is.na(st$sets[[m]])
        short <- if (new) "default" else opts_short(st$sets[[m]], m)
        opts_win[[m]] <- short
        shinyWidgets::updatePrettyCheckbox(session = session, inputId = paste0("opts_use_", m),
                                           value = st$on[[m]])
        updateSelectizeInput(inputId = paste0("opts_set_", m),
                             choices = c(opts_shorts(o, m), if (new) short), selected = short)
        tab_load(m, if (new) auto_tab_new_row(o, m, opts_stored(short, m, o)) else tab_row(st$sets[[m]]))
        shinyWidgets::updatePrettyCheckbox(session = session, inputId = paste0("opts_edit_", m),
                                           value = new)
        tab_lock(m, new)
      }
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
    lapply(OPTS_METHODS, function(m) {
      use_id <- paste0("opts_use_", m)
      set_id <- paste0("opts_set_", m)
      edit_id <- paste0("opts_edit_", m)
      edit_to <- function(v) shinyWidgets::updatePrettyCheckbox(session = session, inputId = edit_id,
                                                                value = v)
      observeEvent(input[[use_id]], ignoreInit = TRUE, {
        if (!isTRUE(input[[use_id]])) return()
        for (o in if (m == "MapToRef") setdiff(OPTS_METHODS, m) else "MapToRef") {
          if (isTRUE(input[[paste0("opts_use_", o)]])) {
            shinyWidgets::updatePrettyCheckbox(session = session, inputId = paste0("opts_use_", o),
                                               value = FALSE)
          }
        }
      })
      observeEvent(input[[set_id]], ignoreInit = TRUE, {
        s <- input[[set_id]]
        if (identical(s, opts_win[[m]])) return()
        opts_win[[m]] <- s
        o <- rv$assemble_opts
        if (s %in% opts_shorts(o, m)) {
          tab_load(m, tab_row(opts_stored(s, m, o)))
          edit_to(FALSE)
        } else if (nzchar(s)) {
          tab_load(m, auto_tab_new_row(o, m, opts_stored(s, m, o)))
          edit_to(TRUE)
        }
      })
      observeEvent(input[[edit_id]], ignoreInit = TRUE, {
        s <- opts_win[[m]] %||% ""
        o <- rv$assemble_opts
        saved <- s %in% opts_shorts(o, m)
        if (!isTRUE(input[[edit_id]])) {
          tab_lock(m, FALSE)
          if (saved) tab_load(m, tab_row(opts_stored(s, m, o)))
          return()
        }
        if (!nzchar(s)) {
          edit_to(FALSE)
          return()
        }
        if (saved) {
          stored <- opts_stored(s, m, o)
          ind <- setdiff(auto_samples_using(session$userData$con, stored), rv$updating$ID)
          if (any(rv$data$assemble_lock[rv$data$ID %in% ind] %in% 1)) {
            auto_locked_alert()
            edit_to(FALSE)
            return()
          }
          if (length(ind)) {
            picked <- auto_picked_count(session$userData$con, ind)
            mp_confirm(
              paste0("opts_edit_confirm_", m),
              title = "Edit a shared set",
              text = paste0("Set '", opts_shown(stored, m), "' is also used by ", mp_n(length(ind), "sample"),
                            " outside the current selection. Saving changes will set them to run again.",
                            if (picked > 0L) paste0(" ", auto_picked_msg(picked))),
              action_label = "Continue"
            )
          }
        }
        tab_lock(m, TRUE)
      })
      observeEvent(input[[paste0("opts_edit_confirm_", m)]], ignoreInit = TRUE, {
        if (!isTRUE(input[[paste0("opts_edit_confirm_", m)]])) edit_to(FALSE)
      })
      observe({
        req(opts_opened() > 0)
        st <- tab_state(m)
        look <- list(on = c("circle-check", "On", "mp-fg-success"),
                     attention = c("triangle-exclamation", "Needs attention", "mp-fg-warning"),
                     off = c("circle-minus", "Off", "mp-fg-neutral"))[[st$state]]
        tab <- paste0("opts_tab_", m)
        shinyjs::html(tab, as.character(tagList(m, " ", icon(look[1]), " ", look[2])))
        shinyjs::removeClass(tab, "mp-fg-success mp-fg-warning mp-fg-neutral")
        shinyjs::addClass(tab, look[3])
        shinyjs::html(paste0("opts_reason_", m), htmltools::htmlEscape(st$reason))
      })
    })
    observe({
      req(opts_opened() > 0)
      multi <- n_on() >= 2
      for (i in c("multi_name", "multi_min_len")) shinyjs::toggleState(i, condition = multi)
      shinyjs::toggle("multi_hint", condition = !multi)
      for (m in OPTS_METHODS) shinyjs::toggle(paste0("opts_", m, "_min_len_row"), condition = !multi)
      shinyjs::html("multi_reason", if (multi) {
        htmltools::htmlEscape(opts_name_problem(input$multi_name, "Auto", rv$assemble_opts))
      } else "")
    })
    observeEvent(input$multi_name, ignoreInit = TRUE, {
      s <- input$multi_name %||% ""
      if (identical(s, opts_win$multi)) return()
      opts_win$multi <- s
      o <- rv$assemble_opts
      if (s %in% opts_shorts(o, "Auto")) {
        stored <- opts_stored(s, "Auto", o)
        opts_load(opts_window_state(o, stored))
      } else {
        if (!isTRUE(as.numeric(input$multi_min_len) == opts_win$min_len)) return()
        stored <- NA
      }
      opts_win$min_len <- opts_multi_min_len(o, stored)
      updateNumericInput(inputId = "multi_min_len", value = opts_win$min_len)
    })
    # Switching mapper swaps the options box only when it still holds the
    # other mapper's default.
    observeEvent(input$opts_MapToRef_maptoref_mapper, {
      mapper <- input$opts_MapToRef_maptoref_mapper
      defaults <- .mtr_mapper_defaults
      if (trimws(input$opts_MapToRef_maptoref %||% "") %in% defaults) {
        updateTextInput(inputId = "opts_MapToRef_maptoref", value = defaults[[mapper]])
      }
      for (m in names(defaults)) {
        shinyjs::toggle(id = paste0("opts_MapToRef_help_icon_", m), condition = m == mapper)
        shinyjs::toggle(id = paste0("opts_MapToRef_help_maptoref_", m), condition = m == mapper)
      }
    }, ignoreInit = TRUE)
    ## Save Changes ----
    lapply(c("multi", "picked"), function(k) {
      id <- paste0("save_", k, "_confirm")
      observeEvent(input[[id]], {
        if (isTRUE(input[[id]])) {
          rv[[paste0(k, "_ok")]] <- TRUE
          shinyjs::click("update_assemble_opts")
        } else {
          rv$multi_ok <- rv$picked_ok <- NULL
        }
      })
    })
    observeEvent(input$update_assemble_opts, ignoreInit = T, {
      con <- session$userData$con
      o <- rv$assemble_opts
      sel <- rv$updating$ID
      on <- uses()
      if (!length(on)) {
        mp_alert(title = "Check assembly methods", text = "Turn on at least one method.", type = "error")
        return()
      }
      many <- length(on) >= 2L
      multi <- input$multi_name %||% ""
      min_len <- input$multi_min_len
      st <- lapply(stats::setNames(nm = on), tab_state)
      bad <- st[vapply(st, `[[`, "", "state") == "attention"]
      why <- sprintf("%s: %s", names(bad), vapply(bad, `[[`, "", "reason"))
      if (many) {
        p <- opts_name_problem(multi, "Auto", o)
        if (!nzchar(p) && (length(min_len) != 1L || is.na(min_len))) p <- "Min assembly length is not set."
        if (nzchar(p)) why <- c(why, paste0("Multi-method set: ", p))
      }
      if (length(why)) {
        mp_alert(title = "Check assembly methods", text = paste(why, collapse = " "), type = "error")
        return()
      }
      tabs <- lapply(stats::setNames(nm = on), function(m) list(short = opts_win[[m]] %||% "", vals = tab_vals(m)))
      plan <- opts_save_plan(o, tabs, multi, min_len)
      shown <- opts_shown(plan$target, if (many) "Auto" else on)
      others <- if (plan$shared) setdiff(auto_samples_using(con, plan$target), sel) else character(0)
      rerun <- unique(c(unlist(lapply(plan$changed, function(s) setdiff(auto_samples_using(con, s), sel))), others))
      a <- DBI::dbGetQuery(con, "SELECT ID, assemble_opts, auto_set, auto_pick, assemble_lock FROM assemble")
      if (any(a$assemble_lock[a$ID %in% rerun] %in% 1)) {
        rv$multi_ok <- rv$picked_ok <- NULL
        auto_locked_alert()
        return()
      }
      if (length(others) && !isTRUE(rv$multi_ok)) {
        picked <- auto_picked_count(con, others)
        mp_confirm("save_multi_confirm", title = "Change a shared multi-method set",
                   text = paste0(shown, " is also used by ", mp_n(length(others), "sample"),
                                 " outside the current selection. They will run again with the new settings.",
                                 if (picked > 0L) paste0(" ", auto_picked_msg(picked))),
                   action_label = "Continue")
        return()
      }
      picked <- auto_picked_count(con, sel, waiting = !many)
      if (picked > 0L && !isTRUE(rv$picked_ok)) {
        mp_confirm("save_picked_confirm",
                   title = if (many) "Run as multi-method again" else "Run with one method",
                   text = if (many) auto_picked_msg(picked) else paste0(
                     if (picked == 1L) "This sample" else paste("These", picked, "samples"),
                     " will run again with this one method. Results from the other methods will no longer be offered."
                   ),
                   action_label = "Continue")
        return()
      }
      rv$multi_ok <- rv$picked_ok <- NULL
      a <- a[a$ID %in% sel, ]
      ids <- if (is.null(plan$auto) && !NROW(plan$rows)) {
        a$ID[!(a$assemble_opts %in% plan$target & is.na(a$auto_pick) &
                 (if (many) a$auto_set %in% plan$target else is.na(a$auto_set)))]
      } else sel
      saved <- tryCatch({
        opts_save_write(con, plan, ids, rerun, detach = !many)
        TRUE
      }, error = function(e) {
        mp_alert("Not saved", paste("Nothing was changed.", conditionMessage(e)), type = "error")
        FALSE
      })
      if (!saved) return()
      rv$assemble_opts <- dplyr::tbl(con, "assemble_opts") |> dplyr::collect()
      # Re-read rather than patch: the set's assembler and the MapToRef ref
      # cell both depend on the new assignment.
      rv$data <- fetch_data()
      ## Flag samples with no output under the new parameter set ----
      dir_out <- session$userData$dir_out
      unpublished <- a[0, ]
      if (length(dir_out) == 1L && !is.na(dir_out) && nzchar(dir_out)) {
        unpublished <- a[a$ID %in% ids & !a$assemble_opts %in% plan$target &
                           !dir.exists(assemble_out_dir(dir_out, a$ID, plan$target)), ]
      }
      rv$updating <- rv$updating_indirect <- NULL
      removeModal()
      trigger("update_assemble_table")
      if (length(ids)) mp_opts_saved_toast(length(ids), shown)
      if (length(rerun)) mp_toast(paste0(mp_n(length(rerun), "other sample"), " set to run again."))
      if (nrow(unpublished) > 0L) {
        old <- unpublished |> utils::head(10)
        items <- lapply(seq_len(nrow(old)), function(i) {
          shiny::tags$li(
            shiny::tags$b(old$ID[i]),
            " previously used ",
            shiny::tags$code(opts_shown(old$assemble_opts[i], o$assembler[match(old$assemble_opts[i], o$assemble_opts)]))
          )
        })
        if (nrow(unpublished) > nrow(old)) {
          items <- c(items, list(shiny::tags$li(
            paste0("... and ", nrow(unpublished) - nrow(old), " more")
          )))
        }
        mp_alert(
          title = "No assembly output for this parameter set",
          text = shiny::tags$div(
            shiny::tags$p(
              "These samples are now assigned to parameter set ",
              shiny::tags$code(shown),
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

    # Compare and pick (multi-method) ----
    auto_x_guide <- reactiveVal(NULL)
    auto_x_open <- reactiveVal(0L)
    observeEvent(input$compare_pick, ignoreInit = T, {
      rv$auto_id <- rv$data$ID[row_of(input$compare_pick)]
      shape <- auto_shape_get(session$userData$con, rv$auto_id)
      auto_x_guide(NULL)
      auto_x_open(auto_x_open() + 1L)
      rv$auto_cmp <- auto_candidates_summary(session$userData$con, rv$auto_id, shape)
      auto_compare_modal(rv$auto_cmp, rv$auto_id, shape)
    })
    output$auto_cmp_tbl <- reactable::renderReactable(auto_compare_table(req(rv$auto_cmp)))
    observeEvent(input$auto_shape, ignoreInit = T, {
      con <- session$userData$con
      req(rv$auto_id, input$auto_shape != auto_shape_get(con, rv$auto_id))
      auto_shape_set(con, auto_sample_set(con, rv$auto_id), input$auto_shape)
      rv$assemble_opts <- dplyr::tbl(con, "assemble_opts") |> dplyr::collect()
      rv$auto_cmp <- auto_candidates_summary(con, rv$auto_id, input$auto_shape)
    })
    output$auto_cmp_detail <- renderUI({
      auto_x_open()
      s <- req(rv$auto_cmp)
      auto_ref_ui(ns, attr(s, "units"), s)
    })
    output$auto_cross <- renderUI({
      auto_x_open()
      s <- req(rv$auto_cmp)
      auto_cross_ui(ns, attr(s, "units"), s)
    })
    # Contigs switched on in one of the two result pickers (prefix auto_x or auto_r)
    auto_shown_for <- function(prefix) {
      prev <- new.env()
      observe({
        s <- req(rv$auto_cmp)
        u <- attr(s, "units")
        for (i in auto_cross_use(s)) {
          id <- paste0(prefix, "_path_", i)
          pth <- input[[id]]
          old <- prev[[id]]
          prev[[id]] <- pth
          if (is.null(pth) || is.null(old) || old == pth || !auto_cross_multi_piece(u[u$set == s$set[i], , drop = FALSE])) next
          pc <- u[u$set == s$set[i] & u$path == as.integer(pth), , drop = FALSE]
          updateCheckboxGroupInput(session, paste0(prefix, "_pieces_", i), inline = TRUE,
                                   choices = stats::setNames(pc$scaffold, paste("contig", pc$scaffold)),
                                   selected = pc$scaffold[pc$ignore %in% 0])
        }
      })
      reactive({
        auto_x_open()
        s <- req(rv$auto_cmp)
        u <- attr(s, "units")
        out <- lapply(auto_cross_use(s), function(i) {
          if (isFALSE(input[[paste0(prefix, "_show_", i)]])) return(NULL)
          uu <- u[u$set == s$set[i], , drop = FALSE]
          pth <- as.integer(input[[paste0(prefix, "_path_", i)]] %||% s$path[i])
          if (!pth %in% uu$path) pth <- s$path[i]
          pc <- uu[uu$path == pth, , drop = FALSE]
          keep <- pc$ignore %in% 0
          pid <- paste0(prefix, "_pieces_", i)
          if (auto_cross_multi_piece(uu) && pid %in% names(input)) keep <- pc$scaffold %in% as.integer(input[[pid]])
          data.frame(set = rep(s$set[i], sum(keep)), path = pc$path[keep], scaffold = pc$scaffold[keep])
        })
        do.call(rbind, c(list(data.frame(set = character(0), path = integer(0), scaffold = integer(0))), out))
      })
    }
    auto_x_shown <- auto_shown_for("auto_x")
    auto_r_shown <- auto_shown_for("auto_r")
    auto_r_refs <- reactive({
      s <- req(rv$auto_cmp)
      u <- attr(s, "units")
      auto_ref_refs(session$userData$con, rv$auto_id, auto_r_shown(), first = u$accession[match(s$path[1], u$path)])
    })
    auto_r_acc <- reactive({
      r <- auto_r_refs()
      if (!length(r)) return(NULL)
      if (isTRUE(input$auto_ref %in% r)) input$auto_ref else r[[1]]
    })
    output$auto_ref_pick_ui <- renderUI({
      r <- auto_r_refs()
      if (!length(r)) return(NULL)
      keep <- isolate(input$auto_ref)
      div(
        style = "display: flex; align-items: flex-end; gap: 8px;",
        div(style = "flex: 1;", selectInput(ns("auto_ref"), "GenBank reference", r, width = "100%",
                                            selected = if (isTRUE(keep %in% r)) keep else r[[1]])),
        uiOutput(ns("auto_ref_link"), style = "margin-bottom: 18px;")
      )
    })
    output$auto_ref_link <- renderUI(auto_ref_link(req(auto_r_acc())))
    auto_r_version <- 0L
    observe({
      sh <- auto_r_shown()
      acc <- req(auto_r_acc())
      auto_r_version <<- auto_r_version + 1L
      p <- tryCatch(auto_ref_payload(session$userData$con, rv$auto_id, sh, acc, auto_r_version), error = function(e) NULL)
      req(p)
      p$id <- ns("auto_ref_canvas")
      session$sendCustomMessage("mpcross", p)
    })
    output$auto_r_note <- renderUI({
      if (!nrow(auto_r_shown())) p(class = "text-muted", "Switch on at least one result.")
      else if (!length(auto_r_refs())) p(class = "text-muted", "No saved alignment for the results shown.")
    })
    observeEvent(input$auto_x_guide, auto_x_guide(input$auto_x_guide))
    observeEvent(auto_x_shown(), {
      g <- auto_x_guide()
      sh <- auto_x_shown()
      if (!is.null(g) && !g %in% paste(sh$path, sh$scaffold, sep = ".")) auto_x_guide(NULL)
    })
    auto_x_version <- 0L
    auto_x_keys <- NULL
    auto_x_pay <- reactive({
      sh <- auto_x_shown()
      k <- paste(sh$path, sh$scaffold)
      if (!identical(k, auto_x_keys)) {
        auto_x_version <<- auto_x_version + 1L
        auto_x_keys <<- k
      }
      tryCatch(auto_cross_payload(session$userData$con, rv$auto_id, sh, auto_x_guide(), auto_x_version),
               error = function(e) NULL)
    })
    observe({
      p <- req(auto_x_pay())
      p$diffs <- NULL
      p$id <- ns("auto_cross_canvas")
      p$guideInput <- ns("auto_x_guide")
      session$sendCustomMessage("mpcross", p)
    })
    output$auto_x_note <- renderUI({
      if (!nrow(auto_x_shown())) p(class = "text-muted", "Switch on at least one result.")
    })
    output$auto_x_diffs <- reactable::renderReactable({
      p <- req(auto_x_pay())
      req(length(p$rows))
      auto_cross_diff_table(p, ns)
    })
    observeEvent(input$auto_x_diff, {
      p <- req(auto_x_pay())
      d <- p$diffs[input$auto_x_diff, , drop = FALSE]
      req(nrow(d) == 1)
      pad <- ceiling(0.1 * (d$col2 - d$col1 + 1))
      session$sendCustomMessage("mpcross_goto", list(id = ns("auto_cross_canvas"), col1 = max(1L, d$col1 - pad),
                                                     col2 = min(p$ncol, d$col2 + pad)))
    })
    observeEvent(input$auto_use, ignoreInit = T, {
      i <- match(input$auto_use, rv$auto_cmp$set)
      req(!is.na(i), rv$auto_cmp$status[i] == "ok")
      rv$auto_use_set <- rv$auto_cmp$set[i]
      rv$auto_use_shown <- opts_shown(rv$auto_use_set, rv$auto_cmp$assembler[i])
      mp_confirm("auto_use_confirm", title = "Use this result",
                 text = paste0("Keep the result of '", rv$auto_use_shown, "' for ", rv$auto_id,
                               "? The other results are removed from its records. ",
                               "The pick can be undone later from the sample's row."),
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
        mp_toast(paste0(rv$auto_id, " now uses '", rv$auto_use_shown, "'."), type = "success")
      } else {
        mp_alert("Picked, with a problem", warn, type = "warning")
      }
    })

    observeEvent(input$undo_pick, ignoreInit = T, {
      rv$auto_undo_id <- rv$data$ID[row_of(input$undo_pick)]
      touched <- auto_pick_touched(session$userData$con, rv$auto_undo_id)
      mp_confirm("undo_pick_confirm", title = "Undo pick", danger = touched,
                 text = paste0("Bring back all multi-method results of ", rv$auto_undo_id, " to compare and pick again?",
                               if (touched) paste(" This sample was changed after the pick. Everything done to it since",
                                                  "(assembly edits, annotation, curation, and export records) will be lost.")),
                 action_label = "Undo pick")
    })
    observeEvent(input$undo_pick_confirm, {
      req(isTRUE(input$undo_pick_confirm))
      ok <- tryCatch(auto_unpick(session$userData$con, rv$auto_undo_id), error = function(e) {
        mp_alert("Pick not undone", conditionMessage(e), type = "error")
        FALSE
      })
      req(isTRUE(ok))
      trigger("refresh_assemble")
      mp_toast(paste0(rv$auto_undo_id, " is back to its multi-method results."), type = "success")
    })

    # CSV Export ----
    .export_cols_drop <- c("ignore_flags", "min_assembly_length", "output", "view", "blast_hits", "poor_blast_ref",
                           "auto_n", "auto_undo", "assemble_opts_shown")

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
