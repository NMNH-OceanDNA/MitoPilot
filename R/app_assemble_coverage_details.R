#' Widest base-pair zoom window (bp) the scaffold-join view will render.
#' @noRd
ZOOM_WINDOW_MAX_BP <- 1000L

#' Alignment row names: path as the details table shows it, plus the contig when the
#' path has several rows
#' @noRd
align_row_labels <- function(path, contig) {
  lab <- ifelse(path == 0, "Consensus", paste("Path", path))
  many <- duplicated(path) | duplicated(path, fromLast = TRUE)
  lab[many] <- paste0(lab[many], ", contig ", contig[many])
  make.unique(lab)
}

#' coverage_details Server Functions
#'
#' @noRd
assembly_coverage_details_server <- function(id, rv) {
  moduleServer(id, function(input, output, session) {
    # Method mode (rv$details_method: block, name): one method of an unpicked sample; ignoring contigs only
    files_on_disk_server("files", reactive(rv$updating$ID[1]), hide = reactive(if (is.null(rv$details_method)) character(0) else
      setdiff(assemble_dirs_on_disk(session$userData$dir_out, rv$updating$ID[1]), rv$updating$assemble_opts[1])))
    ns <- session$ns

    # One lock predicate for every editing control in this window (T02).
    locked <- reactive(isTRUE(rv$updating[["assemble_lock"]] == 1))

    init("coverage_modal")

    # Reads and writes below rebuild the published output path from
    # assemble_opts, so it is absent when the option set was reassigned or out/
    # was moved. Report it, never create it: a directory holding only the Path 0
    # files would look complete while the raw path assemblies stay orphaned.
    require_assemble_output <- function(pth) {
      if (length(pth) == 1L && !is.na(pth) && nzchar(pth) && file.exists(pth)) {
        return(TRUE)
      }
      on_disk <- tryCatch(
        assemble_dirs_on_disk(session$userData$dir_out, rv$updating$ID),
        error = function(e) character(0)
      )
      mp_alert(
        title = "Assembly output not found",
        text = tags$div(
          tags$p(
            "The assembly output for ", tags$b(rv$updating$ID),
            " is not where the project database expects it:"
          ),
          tags$ul(tags$li(tags$code(pth))),
          if (length(on_disk) > 0) {
            tags$p(
              "Assembly parameter sets published on disk: ",
              tags$code(paste(on_disk, collapse = ", "))
            )
          } else {
            tags$p("No assembly output is published for this sample.")
          },
          tags$p(
            "Re-run Assembly for this sample, or set its assembly parameter ",
            "set back to the name that exists on disk."
          )
        ),
        html = TRUE,
        type = "error"
      )
      FALSE
    }

    on("coverage_modal", {
      meth <- rv$details_method
      if (is.null(meth) && length(auto_unpicked(session$userData$con, rv$updating$ID)) > 0L) {
        mp_alert("Pick a result first", paste(
          rv$updating$ID, if (isTRUE(rv$updating$assemble_switch == 4)) {
            "ran as multi-method but is still running or did not finish, so its details are not available. Run the pipeline update again."
          } else {
            "ran as multi-method and no result has been picked yet, so its details are not available. Use Compare and pick in the Assemble table."
          }
        ), type = "info")
        return()
      }
      rv$alignment <- NULL
      # Navigation state kept separate from rv$alignment so block changes don't
      # invalidate (and re-render) the msaR widget, which would reset its scroll.
      rv$cur_block <- 0L
      rv$focal_assembly <- dplyr::tbl(session$userData$con, "assemblies") |>
        dplyr::filter(ID == !!rv$updating$ID) |>
        dplyr::select(
          ignore, ID, path, scaffold, dplyr::any_of("contig_hash"),
          topology, length_raw, length, sequence, depth, gc, errors,
          dplyr::any_of(c("blast_accession", "blast_species", "blast_pident", "blast_qcovs", "blast_evalue", "blast_lineage"))
        ) |>
        dplyr::collect() |>
        dplyr::mutate(
          view_coverage = NA_character_
        )
      if (!is.null(meth)) rv$focal_assembly <- auto_details_rows(rv$focal_assembly, meth$block)
      # No reference on the sample: show no hits on its contigs either
      ref <- DBI::dbGetQuery(session$userData$con, "SELECT blast_accession FROM assemble WHERE ID = ?",
                             params = list(rv$updating$ID))$blast_accession
      if (is.null(meth) && all(is.na(ref))) {
        old <- startsWith(names(rv$focal_assembly), "blast_")
        # a consensus keeps the hit it was built with
        rv$focal_assembly[old] <- lapply(rv$focal_assembly[old], function(x) replace(x, rv$focal_assembly$path != 0, NA))
      }

      # Multi-scaffold guard. A single fragmented path is "join eligible" (the
      # scaffold-join tools handle it); multiple competing fragmented paths stay
      # blocked (ambiguous which path's scaffolds to join). Both still disable the
      # MSA/consensus Align tools, which only compare complete single-scaffold paths.
      raw_asmb <- rv$focal_assembly |> dplyr::filter(path > 0)
      rv$asmb_join_eligible <- is.null(meth) && scaffold_join_eligible(raw_asmb)
      rv$asmb_multiscaffold_blocked <- is.null(meth) &&
        nrow(raw_asmb) > 0 && max(table(raw_asmb$path)) > 1 && !rv$asmb_join_eligible
      rv$asmb_multiscaffold <- rv$asmb_join_eligible || rv$asmb_multiscaffold_blocked
      rv$join_layout <- NULL
      rv$join_ref_len <- NULL
      rv$join_zoom_anchor <- NULL
      # Session-scoped, so they must be cleared per sample: if compute_join_layout
      # early-returns for this sample, a stale accession would be stamped onto its
      # Path 0 and a stale reference/orientation drawn under its scaffolds.
      rv$join_ref_accession <- NULL
      rv$join_ref_seq <- NULL
      rv$join_oriented <- NULL
      # Auto-run reference-guided mapping on open so the layout + mapping plot show
      # without an extra click; the Auto-layout button re-runs after edits.
      if (isTRUE(rv$asmb_join_eligible)) {
        rv$join_ref_seen <- choose_reference(raw_asmb)
        compute_join_layout(rv$join_ref_seen, notify = FALSE)
      }
      rv$asmb_dir <- file.path(
        session$userData$dir_out, rv$updating$ID, "assemble",
        rv$updating$assemble_opts
      )

      # Score paths (recommend-only) ----
      # Read each path's coverageStats CSV (all scaffolds) to feed depth/error
      # into the scoring engine, then merge per-path score/flags onto the table.
      cov_by_path <- {
        paths <- unique(rv$focal_assembly$path)
        stats <- lapply(paths, function(p) {
          f <- file.path(
            session$userData$dir_out, rv$updating$ID, "assemble",
            rv$updating$assemble_opts,
            paste0(rv$updating$ID, "_assembly_", p, "_coverageStats.csv")
          )
          if (file.exists(f)) {
            tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
          } else NULL
        })
        stats::setNames(stats, as.character(paths))
      }
      rv$path_scores <- tryCatch(
        score_assembly_paths(rv$focal_assembly, cov_by_path),
        error = function(e) data.frame()
      )
      if (nrow(rv$path_scores) > 0) {
        m <- rv$path_scores[match(rv$focal_assembly$path, rv$path_scores$path), ]
        rv$focal_assembly$path_flags <- m$flags
      } else {
        rv$focal_assembly$path_flags <- NA_character_
      }
      # Path 0 is the edited/consensus sequence, not a raw assembler path; no flags.
      rv$focal_assembly$path_flags[rv$focal_assembly$path == 0] <- ""
      rv$focal_assembly <- dplyr::relocate(
        rv$focal_assembly, path_flags,
        .after = scaffold
      )

      modalDialog(
        title = mp_modal_title(
          if (is.null(meth)) stringr::str_glue("Assembly details: {rv$updating$ID}") else paste0(rv$updating$ID, ": ", meth$name),
          subtitle = stringr::str_glue("Taxon: {rv$updating$Taxon %|NA|% 'NA'}")
        ),
        size = "l",
        if (locked()) {
          div(
            class = "alert alert-warning mp-lock-banner", role = "status",
            icon("lock"), tags$b(" This sample is locked", .noWS = "after"),
            if (any(rv$focal_assembly$path == 0, na.rm = TRUE)) {
              tagList(", so editing is off. Unlock it in the Assemble table, or use ",
                      tags$b(if (isTRUE(rv$asmb_join_eligible)) "Delete scaffold" else "Delete consensus", .noWS = "after"), ".")
            } else {
              ", so editing is off. Unlock it in the Assemble table."
            },
            mp_help_tip(mp_help_bullets(
              "Locked samples are finished with this step.",
              "Their options cannot be changed, and the next update will not re-run them.",
              "They move on to Annotate.",
              "You can unlock at any time."
            ), label = "locking")
          )
        },
        if (isTRUE(rv$asmb_multiscaffold_blocked)) {
          div(
            class = "mp-panel-warning",
            tags$b("This sample has several paths, and at least one is in several contigs."),
            div(style = "margin-top: 6px;",
                paste("Joining contigs only works when there is a single path. The alignment",
                      "and conflict tools only compare paths that are each one contig, so",
                      "neither applies here.")),
            div(style = "margin-top: 6px;",
                paste("To annotate this sample, ignore all but one contig with the ignore",
                      "buttons in the table below; that contig is then used for annotation.",
                      "Or look at the assembly files yourself:")),
            tags$code(style = "display: block; margin-top: 6px; word-break: break-all;",
                      rv$asmb_dir)
          )
        },
        if (!is.null(meth) && nrow(raw_asmb) > 0 && max(table(raw_asmb$path)) > 1) {
          div(class = "mp-coverage-caption", style = "margin-bottom: 8px;",
              "Joining contigs is not available for multi-method samples yet.")
        },
        # The help panel is only useful when there is a choice to make.
        if (length(setdiff(rv$focal_assembly$path, 0)) > 1) {
          div(
            class = "mp-coverage-caption", style = "margin-bottom: 8px;",
            "This sample has more than one assembly path. ",
            tool_help_icon("assembly_paths", label = "choosing an assembly path")
          )
        },
        if (is.null(meth)) uiOutput(ns("blast_redo_ui")),
        div(class = "mp-coverage-table", reactableOutput(ns("table"), width = "100%")),
        uiOutput(ns("consensus_admin")),
        maptoref_viewer_ui(ns("maptoref_viewer")),
        uiOutput(ns("scaffold_join_div")),
        uiOutput(ns("msa_div")),
        files_on_disk_ui(ns("files")),
        if (is.null(meth)) {
          div(
            style = "margin: 10px;",
            textAreaInput(
              ns("notes"),
              label = "Notes:",
              value = rv$updating$assemble_notes %|NA|% character(0),
              width = "100%"
            ) |>
              (\(x) if (locked()) shinyjs::disabled(x) else x)()
          )
        },
        footer = mp_footer(
          dismiss = NULL,
          extra = tagList(
            uiOutput(ns("clip")) |> shinyjs::hidden(),
            if (is.null(meth)) {
              actionButton(ns("align"), "Align", icon("align-justify"),
                           class = "btn-default") |> shinyjs::hidden()
            },
            if (locked()) {
              actionButton(ns("unlock"), "Unlock", icon = icon("lock-open"), class = "btn-default",
                           title = "Unlock this sample and keep the window open")
            },
            if (!locked() && isTRUE(!is.na(rv$updating$auto_pick))) {
              actionButton(ns("auto_repick"), "Change assembly method", icon = icon("rotate"), class = "btn-default",
                           title = "Bring back the multi-method results and pick another one")
            },
            actionButton(ns("close_modal"), "Close", class = "btn-default"),
            if (!locked() && is.null(meth)) {
              actionButton(ns("lock"), "Lock", icon = icon("lock"), class = "btn-default",
                           title = "Lock this sample and keep the window open")
            }
          )
        )
      ) |>
        showModal()

      # The header X dismisses client-side, which would skip the table refresh
      # the Close button does. Route it through the same input.
      shinyjs::runjs(sprintf(
        "setTimeout(function(){$('#shiny-modal .modal-header .close').on('click', function(){
           Shiny.setInputValue('%s', Date.now(), {priority: 'event'});});}, 0);",
        ns("close_modal")
      ))
    })

    # Lock this sample with the toolbar's checks, then redraw the window
    # read-only when the lock went through.
    observeEvent(input$lock, {
      id <- rv$updating$ID
      assemble_lock_begin(rv, match(id, rv$data$ID), unit = "contig")
      if (isTRUE(rv$data$assemble_lock[match(id, rv$data$ID)] == 1)) {
        rv$updating$assemble_lock <- 1
        trigger("coverage_modal")
      }
    })
    # Unlock in place, behind the toolbar's unlock warning. assemble_lock_begin
    # raises that confirm in this module's namespace, so it is answered here.
    redraw_if_unlocked <- function() {
      id <- rv$updating$ID
      if (isTRUE(rv$data$assemble_lock[match(id, rv$data$ID)] == 0)) {
        rv$updating$assemble_lock <- 0
        trigger("coverage_modal")
      }
    }
    observeEvent(input$unlock, {
      req(locked())
      assemble_lock_begin(rv, match(rv$updating$ID, rv$data$ID), unit = "contig")
      redraw_if_unlocked()
    })
    observeEvent(input$lock_confirm, {
      if (isTRUE(input$lock_confirm)) {
        assemble_lock_finish(rv)
        redraw_if_unlocked()
      }
    })

    # Change the assembly method of a picked multi-method sample: restore the saved
    # results when the pick kept them, else rerun the sample as multi-method ----
    observeEvent(input$auto_repick, {
      con <- session$userData$con
      id <- rv$updating$ID
      if (id %in% auto_undo_ids(con)) {
        touched <- auto_pick_touched(con, id)
        mp_confirm("auto_repick_confirm", title = "Change assembly method", danger = touched,
                   text = auto_undo_text(id, touched),
                   action_label = "Change assembly method")
      } else {
        mp_confirm("auto_repick_confirm", title = "Change assembly method",
                   text = paste(auto_picked_msg(1L), "It is set to Ready to run; pick again after the next update."),
                   action_label = "Run as multi-method again", danger = TRUE)
      }
    })
    observeEvent(input$auto_repick_confirm, {
      req(isTRUE(input$auto_repick_confirm), !locked())
      con <- session$userData$con
      id <- rv$updating$ID
      if (id %in% auto_undo_ids(con)) {
        ok <- tryCatch(auto_unpick(con, id), error = function(e) {
          mp_alert("Not changed", conditionMessage(e), type = "error")
          FALSE
        })
        req(isTRUE(ok))
        msg <- paste0(id, " is back to its multi-method results.")
      } else {
        auto_assign(con, character(0), NA, rerun = id)
        msg <- paste(id, "will run as multi-method on the next update.")
      }
      removeModal()
      trigger("refresh_assemble")
      mp_toast(msg, type = "success")
    })

    # MapToRef coverage viewer (renders only for MapToRef samples) ----
    maptoref_viewer_server("maptoref_viewer", rv)

    # Render table ----
    details_tbl <- function() {
      # Bases that are not A/C/G/T, per contig: join spacers, or ambiguity codes
      # that came in with a user-supplied or consensus assembly. Column hides
      # itself when every contig is clean.
      tbl <- rv$focal_assembly |>
        dplyr::mutate(
          ambiguous_bases = vapply(sequence, ambiguous_base_count, integer(1)),
          .after = "length"
        )
      tbl$path <- unit_path_label(session$userData$con, tbl$ID, tbl$path)
      tbl
    }
    output$table <- renderReactable({
      tbl <- details_tbl()
      tbl |>
        reactable(
          compact = TRUE,
          wrap = FALSE,
          width = "100%",
          language = reactable::reactableLang(
            noData = "No assembly for this sample yet."
          ),
          # Headers wrap instead of clipping; wrap = FALSE only governs cells.
          theme = reactable::reactableTheme(
            headerStyle = list(
              whiteSpace = "normal", lineHeight = "1.2",
              "& .rt-th-inner" = list(whiteSpace = "normal", textOverflow = "clip"),
              "& .rt-text-content" = list(whiteSpace = "normal", textOverflow = "clip")
            )
          ),
          onClick = "select",
          selection = "multiple",
          defaultPageSize = 20,
          rowStyle = rt_highlight_row(),
          defaultColDef = colDef(align = "center"),
          columns = list(
            ignore = colDef(
              name = "Ignore",
              width = 62,
              html = TRUE, align = "center",
              sortable = FALSE, filterable = FALSE,
              cell = rt_bool_bttn(
                ns("ignore"), "fa fa-circle-xmark", "far fa-circle",
                title_true = "Ignored - click to include this contig",
                title_false = "Included - click to ignore this contig",
                disabled = if (locked()) MP_LOCK_DEF("assemble") else FALSE
              )
            ),
            ID = colDef(name = "ID", align = "left", minWidth = mp_fit_width(tbl$ID)),
            path = colDef(
              name = "Path", width = if (is.character(tbl$path)) 90 else 45, align = "center"
            ),
            scaffold = colDef(
              name = "Contig", width = 74, align = "center"
            ),
            contig_hash = colDef(name = MP_COL_NAMES[["contig_hash"]], width = 80, align = "center"),
            path_flags = colDef(
              name = "Flags", minWidth = 100, resizable = TRUE, align = "left",
              html = TRUE, cell = rt_longtext()
            ),
            topology = colDef(
              name = "Topology", width = 90, align = "center", html = TRUE,
              cell = rt_topology()
            ),
            length_raw = colDef(
              name = "Length (raw)", width = 80, align = "center"
            ),
            length = colDef(
              name = "Length (trimmed)", width = 90, align = "center"
            ),
            ambiguous_bases = colDef(
              name = "Ambiguous Bases", width = 105, align = "center",
              show = any(tbl$ambiguous_bases > 0)
            ),
            sequence = colDef(show = FALSE),
            depth = colDef(show = FALSE),
            gc = colDef(show = FALSE),
            errors = colDef(show = FALSE),
            blast_accession = colDef(
              name = "BLAST Top Hit", minWidth = 120, resizable = TRUE, align = "center", html = TRUE,
              cell = rt_ncbi_link()
            ),
            blast_species = colDef(
              name = "BLAST Species", minWidth = 160, resizable = TRUE, align = "left", html = TRUE,
              cell = rt_longtext()
            ),
            blast_pident = colDef(
              name = "% Ident", width = 80, align = "center"
            ),
            blast_qcovs = colDef(
              name = "% Cov", width = 80, align = "center"
            ),
            blast_evalue = colDef(
              name = "E-value", width = 90, align = "center"
            ),
            blast_lineage = colDef(
              name = "BLAST Lineage", minWidth = 200, resizable = TRUE, align = "left", html = TRUE,
              cell = rt_longtext()
            ),
            # Sticky, so it needs the opaque background and edge shadow or the
            # BLAST Species text scrolls underneath it (T09).
            view_coverage = colDef(
              name = MP_COL_NAMES[["view_coverage"]], html = T, width = 90,
              align = "center", sticky = "right",
              sortable = FALSE, filterable = FALSE,
              class = "mp-actions-sticky mp-sticky-edge",
              headerClass = "mp-actions-sticky mp-sticky-edge",
              cell = rt_icon_bttn_text(
                ns("view_coverage"), "fas fa-eye fa-xs", "View",
                title = "Open this contig's read-coverage plot (PDF)"
              )
            )
          )
        )
    })

    # Close modal ----
    observeEvent(input$close_modal, ignoreInit = T, {
      removeModal()
      trigger("refresh_assemble")
      if (isTRUE(session$userData$compare_return)) {
        session$userData$compare_return <- FALSE
        rv$details_method <- NULL
        trigger("reopen_compare")
      }
    })

    # Table selection ----
    selected <- reactive(reactable::getReactableState("table", "selected"))
    observe({
      shinyjs::toggle("clip", condition = length(selected()) > 0)
      shinyjs::toggle("align", condition = !isTRUE(rv$asmb_multiscaffold) && length(selected()) > 1)
      shinyjs::toggle("msa_div", condition = !isTRUE(rv$asmb_multiscaffold) && length(selected()) > 1)
    })

    # Keep the per-unit annotate row in sync when a scaffold's ignore flag is
    # toggled (multi-assembly). Un-ignore seeds a row mirroring the assemble-time
    # seed (opts inherited from the sample's min-path annotate row); ignore prunes
    # it, so ignored units never carry a stale annotate/annotation unit.
    reconcile_annotate_ignore <- function(ID, path, scaffold, ignore) {
      con <- session$userData$con
      if (as.integer(ignore) == 1L) {
        DBI::dbExecute(
          con,
          "DELETE FROM annotate WHERE ID = ? AND path = ? AND scaffold = ?",
          params = list(ID, path, scaffold)
        )
      } else {
        DBI::dbExecute(
          con,
          paste0(
            "INSERT OR IGNORE INTO annotate ",
            "(ID, path, scaffold, topology, partial, annotate_opts, curate_opts, ",
            "orf_opts, annotate_switch, annotate_lock, reviewed) ",
            "SELECT asm.ID, asm.path, asm.scaffold, asm.topology, ",
            "CASE WHEN asm.topology = 'circular' OR co.linear_complete = 1 ",
            "THEN 'no' ELSE 'yes' END, ",
            # COALESCE to 'default': ignoring a scaffold deletes its annotate row,
            # so ignoring every scaffold leaves nothing to inherit from and the
            # LEFT JOIN yields NULL opts, which crashes the opts modals.
            "COALESCE(an.annotate_opts, 'default'), ",
            "COALESCE(an.curate_opts, 'default'), ",
            "COALESCE(an.orf_opts, 'default'), 1, 0, 'no' ",
            "FROM assemblies asm ",
            "LEFT JOIN (SELECT ID, annotate_opts, curate_opts, orf_opts, MIN(path) ",
            "FROM annotate GROUP BY ID) an ON an.ID = asm.ID ",
            # COALESCE here too: joining on the raw NULL leaves co.linear_complete
            # NULL, so `partial` would resolve to 'yes' for a linear scaffold even
            # though the row is being seeded with curate_opts = 'default'.
            "LEFT JOIN curate_opts co ON co.curate_opts = COALESCE(an.curate_opts, 'default') ",
            "WHERE asm.ID = ? AND asm.path = ? AND asm.scaffold = ?"
          ),
          params = list(ID, path, scaffold)
        )
      }
    }

    # Method mode: the flag changes on this method's row only; nothing at sample level is written
    ignore_in_method <- function(meth, row) {
      con <- session$userData$con
      id <- rv$updating$ID
      a <- DBI::dbGetQuery(con, "SELECT assemble_lock FROM assemble WHERE ID = ?", params = list(id))
      if (!length(auto_unpicked(con, id)) || isTRUE(a$assemble_lock == 1)) {
        mp_alert("Not changed", paste(id, "is locked or already picked. Close this window and open it again."),
                 type = "warning")
        return(invisible())
      }
      r <- rv$focal_assembly[row, , drop = FALSE]
      req(nrow(r) == 1L, r$path %/% 100 == meth$block)
      new <- as.integer(!isTRUE(r$ignore == 1))
      cleared <- FALSE
      DBI::dbWithTransaction(con, {
        before <- auto_can_keep(con, id)$can_keep
        DBI::dbExecute(con, "UPDATE assemblies SET ignore = ? WHERE ID = ? AND path = ? AND scaffold = ?",
                       params = list(new, id, r$path, r$scaffold))
        # an included contig the run ignored has no annotate row yet
        if (new == 0L) reconcile_annotate_ignore(id, r$path, r$scaffold, 0L)
        auto_method_edited(con, id, meth$block)
        cleared <- !identical(before, auto_can_keep(con, id)$can_keep) && auto_keep_saved(con, id)
        if (cleared) auto_clear_keep(con, id)
      })
      if (cleared) session$userData$keep_cleared <- id
      rv$focal_assembly$ignore[row] <- new
      many <- length(unique(rv$focal_assembly$path)) > 1L
      mp_toast(paste0(
        if (many) sprintf("Path %s contig %s", r$path %% 100, r$scaffold) else paste("Contig", r$scaffold),
        if (new == 1L) " ignored." else " included.",
        if (cleared) " The saved choice of methods to keep was cleared. Choose and save it again."
      ), type = if (cleared) "warning" else "message", duration = 5)
    }

    # Ignore bttn ----
    observeEvent(input$ignore, {
      if (!is.null(rv$details_method)) return(ignore_in_method(rv$details_method, as.numeric(input$ignore)))
      if (locked()) {
        mp_alert(title = "This sample is locked", text = MP_LOCK_DEF("assemble"),
                 type = "warning")
        req(F)
      }
      row <- as.numeric(input$ignore)
      rv$focal_assembly$ignore[row] <- as.numeric(!rv$focal_assembly$ignore[row])
      dplyr::tbl(session$userData$con, "assemblies") |>
        dplyr::rows_update(
          data.frame(
            ID = rv$focal_assembly$ID[row],
            path = rv$focal_assembly$path[row],
            scaffold = rv$focal_assembly$scaffold[row],
            ignore = rv$focal_assembly$ignore[row]
          ),
          in_place = TRUE,
          unmatched = "ignore",
          copy = TRUE,
          by = c("ID", "path", "scaffold")
        )
      reconcile_annotate_ignore(
        rv$focal_assembly$ID[row],
        rv$focal_assembly$path[row],
        rv$focal_assembly$scaffold[row],
        rv$focal_assembly$ignore[row]
      )
      # Length/scaffolds track the active contigs, so an un-ignored scaffold
      # reappears in the Assemble table instead of leaving a stale summary.
      summ <- refresh_assemble_summary(session$userData$con, rv$updating$ID)
      summ_update <- data.frame(ID = rv$updating$ID, length = summ$length,
                                scaffolds = summ$scaffolds)
      rv$updating$length <- summ$length
      rv$updating$scaffolds <- summ$scaffolds
      rv$data <- rv$data |> dplyr::rows_update(summ_update, by = "ID")
      reactable::updateReactable(
        "table",
        data = details_tbl(),
        selected = selected()
      )

      unit <- if (length(unique(rv$focal_assembly$path)) > 1) {
        stringr::str_to_sentence(unit_words(session$userData$con, rv$updating$ID[1], rv$focal_assembly$path[row],
                                            rv$focal_assembly$scaffold[row]))
      } else {
        sprintf("Contig %s", rv$focal_assembly$scaffold[row])
      }
      mp_toast(paste0(unit, if (rv$focal_assembly$ignore[row] == 1) " ignored." else " included."),
               type = "message", duration = 5)
    })

    # Notes ----
    notes_update <- reactive({
      input$notes
    }) |> debounce(500)
    observeEvent(notes_update(), ignoreInit = T, ignoreNULL = T, {
      req(!locked())
      req(input$notes != (rv$updating$assemble_notes %|NA|% ""))
      rv$updating$assemble_notes <- input$notes |>
        stringr::str_remove_all(",")
      dplyr::tbl(session$userData$con, "assemble") |>
        dplyr::rows_update(
          rv$updating[, c("ID", "assemble_notes")],
          in_place = TRUE,
          unmatched = "ignore",
          copy = TRUE,
          by = "ID"
        )
      rv$data <- rv$data |>
        dplyr::rows_update(rv$updating[c("ID", "assemble_notes")], by = "ID")
    })

    # View Coverage PDF ----
    observeEvent(input$view_coverage, {
      row <- as.numeric(input$view_coverage)
      pdf_path <- file.path(
        dirname(getOption("MitoPilot.db") %||% "."),
        "out", rv$updating$ID,
        "assemble", rv$updating$assemble_opts,
        paste0(rv$updating$ID, "_assembly_",
               rv$focal_assembly$path[row], "_",
               rv$focal_assembly$scaffold[row], "_coverage.pdf")
      )
      req(require_assemble_output(pdf_path))
      # The PDF opens on the machine running the app, which is not the user's
      # machine over RStudio Server or a remote session. Say so either way, so
      # a click never looks like it did nothing (T01).
      opened <- !isTRUE(getOption("MitoPilot.headless")) &&
        isTRUE(tryCatch({
          browseURL(pdf_path)
          TRUE
        }, error = function(e) FALSE))
      if (opened) {
        mp_toast(paste0("Opened on the machine running MitoPilot: ", pdf_path),
                 type = "message", duration = 5)
      } else {
        mp_toast(
          paste0("This session cannot open a PDF viewer. The coverage plot is at: ",
                 pdf_path),
          type = "warning", duration = 10
        )
      }
    })

    # Copy as fasta ----
    output$clip <- renderUI({
      fasta <- purrr::map(req(selected()), ~ {
        seqid <- paste(paste0(">", rv$updating$ID),
          rv$focal_assembly$path[.x], rv$focal_assembly$scaffold[.x],
          sep = "."
        ) |>
          paste(rv$focal_assembly$topology[.x])
        seq <- rv$focal_assembly$sequence[.x] |>
          stringr::str_replace_all(paste0("(.{80})"), "\\1\n")
        c(seqid, seq)
      }) |>
        purrr::flatten() |>
        paste(collapse = "\n")
      rclipboard::rclipButton(
        inputId = ns("clipbtn"),
        label = "Fasta",
        clipText = fasta %||% "",
        icon = icon("copy"),
        modal = TRUE
      )
    })

    # Align ----
    wait_align <- waiter::Waiter$new(
      id = ns("table"),
      html = waiter::spin_3(),
      color = waiter::transparent(.5)
    )
    observeEvent(input$align, {
      wait_align$show()
      seqs <- rv$focal_assembly$sequence[selected()] |> Biostrings::DNAStringSet()
      names(seqs) <- align_row_labels(unit_path_shown(session$userData$con, rv$updating$ID[1], rv$focal_assembly$path[selected()]),
                                      rv$focal_assembly$scaffold[selected()])
      rv$alignment$seqs <- DECIPHER::AlignSeqs(seqs, verbose = F, processors = NULL)
      dists <- DECIPHER::DistanceMatrix(
        rv$alignment$seqs,
        includeTerminalGaps = T,
        type = "dist",
        verbose = FALSE
      ) |>
        range()
      if (dists[1] != dists[2]) {
        rv$alignment$pct_id_range <- stringr::str_glue(
          "Pairwise similarity: {round(100-100*dists[1],4)}% - {round(100-100*dists[2],4)}%"
        )
      } else {
        rv$alignment$pct_id_range <- stringr::str_glue(
          "Pairwise similarity: {round(100-100*dists[1],4)}%"
        )
      }

      # Run length encoded aligned positions
      align_pos <- rv$alignment$seqs |>
        as.matrix() |>
        apply(2, function(x) {
          length(unique(x)) == 1
        })
      align_rle <- rle(align_pos)
      rv$alignment$consEnd <- sum(align_rle$lengths[1:which.max(align_rle$lengths & align_rle$values)])
      rv$alignment$consStart <- rv$alignment$consEnd - align_rle$lengths[which.max(align_rle$lengths & align_rle$values)] + 1

      if (rv$updating$topology == "circular" & rv$alignment$consStart == 1) {
        rv$alignment$consStart <- c(
          max(which(!align_pos)) + 1, rv$alignment$consStart
        )
        rv$alignment$consEnd <- c(
          length(align_pos), rv$alignment$consEnd
        )
      } else if (rv$updating$topology == "circular" & rv$alignment$consEnd == rv$alignment$seqs@ranges@width[1]) {
        rv$alignment$consStart <- c(
          rv$alignment$consStart, 1
        )
        rv$alignment$consEnd <- c(
          rv$alignment$consEnd, min(which(!align_pos)) - 1
        )
      }

      rv$alignment$consLen <- purrr::map2_dbl(rv$alignment$consStart, rv$alignment$consEnd, ~ {
        .y - .x + 1
      }) |> sum()

      rv$alignment$consRegion <- stringr::str_glue(
        "Longest Consensus Region: ",
        "{rv$alignment$consLen} bp ",
        "({round(100*rv$alignment$consLen/max(rv$alignment$seqs@ranges@width),2)}% of total length)"
      )

      rv$alignment$alignmentHeight <- 5 + (length(selected()) * 20)

      # Conflict block detection ----
      # `align_pos` is TRUE where all selected paths agree at that column.
      # Conflict = mismatch run (any disagreement, includes gaps) of >= min_len.
      min_block_len <- 1L
      aln_mat <- rv$alignment$seqs |> as.matrix()
      aln_len <- ncol(aln_mat)
      conflict_pos <- !align_pos
      cf_rle <- rle(conflict_pos)
      cf_ends <- cumsum(cf_rle$lengths)
      cf_starts <- c(1L, head(cf_ends, -1L) + 1L)
      keep <- cf_rle$values & cf_rle$lengths >= min_block_len
      if (any(keep)) {
        starts <- cf_starts[keep]
        ends   <- cf_ends[keep]
        block_stats <- purrr::map2_dfr(starts, ends, function(s, e) {
          sub <- aln_mat[, s:e, drop = FALSE]
          # SNP cols: no gaps, >1 distinct base. Indel cols: any gap.
          gap_cols <- apply(sub, 2, function(x) any(x == "-"))
          var_cols <- apply(sub, 2, function(x) length(unique(toupper(x))) > 1)
          data.frame(
            aln_start = s,
            aln_end   = e,
            len       = e - s + 1L,
            n_indels  = sum(gap_cols & var_cols),
            n_snps    = sum(!gap_cols & var_cols)
          )
        })
        block_stats$block_id <- seq_len(nrow(block_stats))
        rv$alignment$conflicts <- block_stats
      } else {
        rv$alignment$conflicts <- data.frame(
          block_id = integer(), aln_start = integer(), aln_end = integer(),
          len = integer(), n_indels = integer(), n_snps = integer()
        )
      }
      rv$alignment$aln_mat <- aln_mat
      rv$alignment$aln_len <- aln_len

      # Project per-path coverage stats onto MSA columns ----
      sel_rows <- selected()
      # Helper: align a per-position vector to MSA columns using gap positions.
      align_to_msa <- function(vec, i) {
        if (is.null(vec) || length(vec) == 0L) return(rep(NA_real_, aln_len))
        aln_chars <- aln_mat[i, ]
        nongap_cols <- which(aln_chars != "-")
        out <- rep(NA_real_, aln_len)
        n <- min(length(vec), length(nongap_cols))
        out[nongap_cols[seq_len(n)]] <- vec[seq_len(n)]
        out
      }
      stats_per_path <- purrr::map(seq_along(sel_rows), function(i) {
        idx <- sel_rows[i]
        # Try DB-stored depth first (single-value-per-position string)
        depth_raw <- rv$focal_assembly$depth[idx]
        d_db <- NULL
        if (!is.na(depth_raw) && nzchar(depth_raw)) {
          d_db <- suppressWarnings(as.numeric(strsplit(depth_raw, " ")[[1]]))
          if (length(d_db) < 2L) d_db <- NULL
        }
        # Always try to read coverageStats CSV for richer stats (Correct, ErrorRate).
        p <- rv$focal_assembly$path[idx]
        s <- rv$focal_assembly$scaffold[idx]
        csv_path <- file.path(
          session$userData$dir_out,
          rv$updating$ID,
          "assemble",
          rv$updating$assemble_opts,
          paste0(rv$updating$ID, "_assembly_", p, "_coverageStats.csv")
        )
        cov <- NULL
        if (file.exists(csv_path)) {
          cov <- tryCatch(read.csv(csv_path, stringsAsFactors = FALSE),
                          error = function(e) NULL)
          if (!is.null(cov) && "SeqId" %in% names(cov)) {
            seq_id <- paste(rv$updating$ID, p, s, sep = ".")
            cov_path <- cov[cov$SeqId == seq_id, , drop = FALSE]
            if (nrow(cov_path) > 0) cov <- cov_path
          }
        }
        d <- d_db
        corr <- NULL
        err <- NULL
        gc <- NULL
        if (!is.null(cov) && "Depth" %in% names(cov)) {
          if (is.null(d)) d <- suppressWarnings(as.numeric(cov$Depth))
          if ("Correct" %in% names(cov)) {
            corr <- suppressWarnings(as.numeric(cov$Correct))
          }
          if ("ErrorRate" %in% names(cov)) {
            # ErrorRate is stored as character with '#' prefix when masked.
            err_chr <- sub("^#", "", as.character(cov$ErrorRate))
            err <- suppressWarnings(as.numeric(err_chr))
          }
          if ("GC" %in% names(cov)) gc <- suppressWarnings(as.numeric(cov$GC))
        }
        list(
          depth   = align_to_msa(d, i),
          correct = align_to_msa(corr, i),
          error   = align_to_msa(err, i),
          gc      = align_to_msa(gc, i)
        )
      })
      nm <- rownames(aln_mat)
      rv$alignment$depth_aligned   <- setNames(purrr::map(stats_per_path, "depth"),   nm)
      rv$alignment$correct_aligned <- setNames(purrr::map(stats_per_path, "correct"), nm)
      rv$alignment$error_aligned   <- setNames(purrr::map(stats_per_path, "error"),   nm)
      rv$alignment$gc_aligned      <- setNames(purrr::map(stats_per_path, "gc"),      nm)

      # Per-block classification (likely cause + suggested tools) ----
      cf <- rv$alignment$conflicts
      if (nrow(cf) > 0) {
        dl <- rv$alignment$depth_aligned
        el <- rv$alignment$error_aligned
        fin <- function(x) x[is.finite(x)]
        # Do the selected paths disagree taxonomically? (possible NUMT signal)
        sel_species <- rv$focal_assembly$blast_species[sel_rows]
        sel_lineage <- if ("blast_lineage" %in% names(rv$focal_assembly)) {
          rv$focal_assembly$blast_lineage[sel_rows]
        } else rep(NA_character_, length(sel_rows))
        key <- ifelse(!is.na(sel_lineage) & nzchar(sel_lineage), sel_lineage, sel_species)
        tops <- unique(.top_taxon(key[!is.na(key)]))
        blast_div <- length(tops) > 1L
        is_circ <- isTRUE(tolower(rv$updating$topology) == "circular")
        cls <- lapply(seq_len(nrow(cf)), function(i) {
          b <- cf[i, ]
          cols <- seq.int(b$aln_start, b$aln_end)
          min_d <- suppressWarnings(min(unlist(lapply(dl, function(v) fin(v[cols]))), na.rm = TRUE))
          max_e <- if (!is.null(el)) {
            suppressWarnings(max(unlist(lapply(el, function(v) fin(v[cols]))), na.rm = TRUE))
          } else NA_real_
          if (!is.finite(min_d)) min_d <- NA_real_
          if (!is.finite(max_e)) max_e <- NA_real_
          at_junc <- is_circ && (b$aln_start <= 1L || b$aln_end >= rv$alignment$aln_len)
          classify_conflict_block(
            list(len = b$len, n_snps = b$n_snps, n_indels = b$n_indels,
                 min_depth = min_d, max_error = max_e),
            at_junction = at_junc, blast_divergent = blast_div
          )
        })
        cf$cause <- vapply(cls, function(x) x$cause, character(1))
        cf$label <- vapply(cls, function(x) x$label, character(1))
        rv$alignment$conflicts <- cf
        rv$alignment$block_class <- cls
      } else {
        rv$alignment$block_class <- list()
      }

      # Reset navigator + per-block resolution decisions
      rv$decisions <- list()
      # Default base path = the first selected path.
      rv$base_label <- nm[1]
      rv$cur_block <- if (nrow(rv$alignment$conflicts) > 0) 1L else 0L
      # Unique signature for this alignment, used as a plot cache key so that
      # revisiting a previously rendered block returns the cached image.
      rv$alignment$sig <- paste(rv$updating$ID, as.numeric(Sys.time()), sep = "-")
    })
    output$msa_div <- renderUI({
      # Only render once the alignment is fully built. During the rapid
      # coverage_modal re-triggers, rv$alignment can briefly exist with some
      # fields unset; requiring seqs + conflicts avoids length-zero `if`s below.
      req(rv$alignment, rv$alignment$seqs, rv$alignment$conflicts)

      wait_align$hide()

      # Summary stats ----
      cf <- rv$alignment$conflicts
      n_blocks <- if (is.null(cf)) 0L else nrow(cf)
      aln_len <- rv$alignment$aln_len %||% 0L
      total_cf <- if (n_blocks > 0) sum(cf$len) else 0L
      pct_cf <- if (aln_len > 0) round(100 * total_cf / aln_len, 2) else 0
      longest <- if (n_blocks > 0) max(cf$len) else 0L
      n_indels <- if (n_blocks > 0) sum(cf$n_indels) else 0L
      n_snps <- if (n_blocks > 0) sum(cf$n_snps) else 0L
      summary_txt <- if (n_blocks == 0) {
        "No conflict blocks detected."
      } else {
        sprintf(
          "Conflicts: %d blocks | %d bp total (%.2f%%) | longest %d bp | %d SNP cols, %d indel cols",
          n_blocks, total_cf, pct_cf, longest, n_snps, n_indels
        )
      }

      # center the chevron within each nav button (default render looks left-justified)
      nav_btn_style <- "display: inline-flex; align-items: center; justify-content: center; width: 40px;"

      navigator <- if (n_blocks > 0) {
        div(
          style = "margin-top: 12px; padding: 8px; border: 1px solid #ddd; border-radius: 4px;",
          div(
            style = "display: flex; align-items: center; gap: 8px; margin-bottom: 6px;",
            actionButton(ns("prev_block"), icon("chevron-left"),
                         style = nav_btn_style),
            actionButton(ns("next_block"), icon("chevron-right"),
                         style = nav_btn_style),
            div(style = "font-size: 12px; color: #555;", uiOutput(ns("block_info"), inline = TRUE))
          ),
          uiOutput(ns("block_interp")),
          div(style = "font-size: 11px; color: #555; margin: 6px 0 4px 0;",
              paste("Overview, full alignment (red = conflict blocks, blue box = zoomed window).",
                    "Mean depth and mean error rate across paths:")),
          plotOutput(ns("minimap_plot"), height = "70px"),
          plotOutput(ns("minimap_error"), height = "70px"),
          div(style = "font-size: 11px; color: #555; margin: 10px 0 4px 0;",
              "Zoomed view of the current conflict (between the black lines).",
              mp_help_tip(mp_help_bullets(
                "Rows: alignment, depth per path, error rate, and read support.",
                "Read support: green matches the called base, black is a mismatch."
              ), label = "the zoomed view")),
          plotOutput(ns("zoom_plot"), height = paste0(zoom_plot_height(), "px")),
          div(style = "font-size: 11px; color: #555; margin: 14px 0 4px 0;",
              "Conflict block summary (click a row to jump to that block):"),
          reactableOutput(ns("blocks_table")),
          uiOutput(ns("resolve_ui")),
          div(
            style = "display: flex; align-items: center; gap: 8px; margin-top: 10px;",
            actionButton(ns("prev_block_btm"), icon("chevron-left"),
                         style = nav_btn_style),
            actionButton(ns("next_block_btm"), icon("chevron-right"),
                         style = nav_btn_style)
          )
        )
      } else NULL

      msa <- msaR::renderMsaR(
        msaR::msaR(
          rv$alignment$seqs,
          alignmentHeight = rv$alignment$alignmentHeight,
          overviewbox = TRUE,
          seqlogo = FALSE,
          menu = FALSE,
          colorscheme = "nucleotide",
          conservation = TRUE,
          overviewboxHeight = 20
        )
      )

      div(
        style = "margin: 30px 5px 30px 5px;",
        msa,
        p(rv$alignment$pct_id_range),
        p(rv$alignment$consRegion),
        p(style = "font-weight: bold;", summary_txt),
        navigator,
        div(
          style = "display: flex; gap: 8px; margin-top: 10px;",
          actionButton(ns("trim_consensus"), "Trim to consensus",
                       icon = icon("scissors"),
                       class = "btn-default",
                       title = paste("Keep only the longest region where all selected paths",
                                     "agree; discards the conflicting ends, saves a trimmed",
                                     "consensus and locks the sample. Asks to confirm.")),
          if (n_blocks > 0) {
            actionButton(ns("build_resolved"),
                         "Build resolved assembly",
                         icon = icon("wand-magic-sparkles"),
                         class = "btn-primary",
                         title = paste("Combine the per-block resolution choices and the base",
                                       "path into a single consensus, and lock the",
                                       "sample. Blocks left unset are N-masked. Confirms",
                                       "topology first."))
          }
        )
      ) |> tagList()
    })

    # Navigator handlers ----
    # Arrows move the TABLE selection only; the selection observer below is the
    # single writer of current_block. (Writing current_block here and also
    # syncing the table from current_block creates a feedback loop.)
    go_prev_block <- function() {
      req(rv$alignment$conflicts, nrow(rv$alignment$conflicts) > 0)
      n <- nrow(rv$alignment$conflicts)
      cur <- rv$cur_block %||% 1L
      reactable::updateReactable("blocks_table",
                                 selected = if (cur <= 1L) n else cur - 1L)
    }
    go_next_block <- function() {
      req(rv$alignment$conflicts, nrow(rv$alignment$conflicts) > 0)
      n <- nrow(rv$alignment$conflicts)
      cur <- rv$cur_block %||% 1L
      reactable::updateReactable("blocks_table",
                                 selected = if (cur >= n) 1L else cur + 1L)
    }
    # top and bottom navigation arrows drive the same table selection
    observeEvent(input$prev_block, go_prev_block())
    observeEvent(input$next_block, go_next_block())
    observeEvent(input$prev_block_btm, go_prev_block())
    observeEvent(input$next_block_btm, go_next_block())

    output$block_info <- renderUI({
      req(rv$alignment$conflicts, nrow(rv$alignment$conflicts) > 0)
      cur <- rv$cur_block %||% 1L
      b <- rv$alignment$conflicts[cur, ]
      lbl <- if (!is.null(b$label) && !is.na(b$label)) {
        sprintf(" &middot; <b>%s</b>", b$label)
      } else ""
      HTML(sprintf(
        "Block <b>%d / %d</b> &middot; aln cols %d&ndash;%d &middot; %d bp &middot; %d SNP, %d indel%s",
        cur, nrow(rv$alignment$conflicts), b$aln_start, b$aln_end, b$len, b$n_snps, b$n_indels, lbl
      ))
    })

    # Center the msaR viewer on the current conflict block ----
    observe({
      req(rv$alignment$conflicts, rv$alignment$aln_len)
      cf <- rv$alignment$conflicts
      cur <- rv$cur_block %||% 0L
      req(cur >= 1L, cur <= nrow(cf))
      b <- cf[cur, ]
      session$sendCustomMessage("msaScrollToCol", list(
        col = (b$aln_start + b$aln_end) / 2,
        alnLen = rv$alignment$aln_len
      ))
    })

    # Interpretation strip: plain-language cause + advice for current block ----
    output$block_interp <- renderUI({
      req(rv$alignment$block_class, length(rv$alignment$block_class) > 0)
      cur <- rv$cur_block %||% 1L
      cl <- rv$alignment$block_class[[cur]]
      req(!is.null(cl))
      div(
        style = paste(
          "margin: 4px 0 8px 0; padding: 6px 10px; font-size: 12px;",
          "background: #f7f7f7; border-left: 3px solid #E55330; border-radius: 3px;"
        ),
        tags$b(cl$label), ": ", cl$advice
      )
    })

    # Shared zoom window (current block +/- padding) ----
    # Padding (bp) shown on either side of the current conflict block in the
    # zoomed views. Shared so the nucleotide alignment, depth/error bars, and
    # the minimap marker all cover exactly the same window.
    ZOOM_PAD <- 20L
    zoom_win <- reactive({
      req(rv$alignment$conflicts, rv$alignment$aln_len)
      cf <- rv$alignment$conflicts
      cur <- rv$cur_block %||% 0L
      if (nrow(cf) == 0L || cur < 1L || cur > nrow(cf)) return(NULL)
      b <- cf[cur, ]
      c(max(1L, b$aln_start - ZOOM_PAD),
        min(rv$alignment$aln_len, b$aln_end + ZOOM_PAD))
    })

    # Pixel height of the combined zoomed plot. Computed in the UI (plotOutput
    # height) rather than via renderPlot's `height` arg, because bindCache()
    # does not forward a dynamic height function (the plot would collapse).
    zoom_plot_height <- function() {
      n_seq <- if (!is.null(rv$alignment$aln_mat)) nrow(rv$alignment$aln_mat) else 2L
      n_path <- if (!is.null(rv$alignment$depth_aligned)) {
        length(rv$alignment$depth_aligned)
      } else 2L
      aln_h <- as.integer(20 + n_seq * 11)               # ~half height per path
      bar_h <- as.integer((40 + n_path * 70) * 0.75)      # 25% shorter bars
      aln_h + 3L * bar_h + 30L
    }

    # Zoomed sub-MSA palette. Hex values match the exact shades the msaR widget
    # renders for the "nucleotide" colorscheme so the zoomed tiles match it.
    base_color_nt <- function(b) {
      u <- toupper(b)
      dplyr::case_when(
        u == "A" ~ "#a2fa8c",
        u == "C" ~ "#ffd18c",
        u == "G" ~ "#f38d8a",
        u == "T" ~ "#8ab8f5",
        u == "U" ~ "#8ab8f5",
        b == "-" ~ "#BBBBBB",
        TRUE     ~ "#666666"
      )
    }

    # Combined zoomed view: nucleotide alignment tiles stacked above per-path
    # depth and error-rate bar plots, all on the SAME alignment-column x axis.
    # patchwork aligns the panels so the columns line up exactly; bars are one
    # per bp position so they register against the tiles above.
    output$zoom_plot <- renderPlot({
      req(rv$alignment$conflicts, nrow(rv$alignment$conflicts) > 0)
      cur <- rv$cur_block %||% 1L
      cf <- rv$alignment$conflicts
      b <- cf[cur, ]
      aln_mat <- rv$alignment$aln_mat
      aln_len <- rv$alignment$aln_len
      win_start <- max(1L, b$aln_start - ZOOM_PAD)
      win_end   <- min(aln_len, b$aln_end + ZOOM_PAD)
      cols <- win_start:win_end
      xlim <- c(win_start - 0.5, win_end + 0.5)
      path_levels <- names(rv$alignment$depth_aligned) %||% rownames(aln_mat)

      # Shared x scale + conflict-position highlight applied to every sub-plot:
      # two black vertical lines bracketing the current conflict block.
      x_scale <- ggplot2::scale_x_continuous(
        limits = xlim, expand = c(0, 0),
        minor_breaks = seq(win_start - 0.5, win_end + 0.5, by = 1)
      )
      bracket <- ggplot2::geom_vline(
        xintercept = c(b$aln_start - 0.5, b$aln_end + 0.5),
        color = "black", linewidth = 0.5
      )
      # Light horizontal guide lines for the depth/error/read panels. Zero
      # vertical panel spacing so the black conflict brackets read as one
      # continuous line down the whole stack.
      hguides <- ggplot2::theme(
        panel.grid.minor.y = ggplot2::element_blank(),
        panel.grid.minor.x = ggplot2::element_line(color = "grey90", linewidth = 0.2),
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.major.y = ggplot2::element_line(color = "grey85", linewidth = 0.3),
        panel.spacing.y = grid::unit(6, "pt")
      )

      # --- (A) Nucleotide tiles, absolute alignment columns ---
      sub <- aln_mat[, cols, drop = FALSE]
      seq_names <- rownames(sub)
      n_seq <- nrow(sub)
      dfa <- expand.grid(row = seq_len(n_seq), ci = seq_along(cols),
                         KEEP.OUT.ATTRS = FALSE)
      dfa$col <- cols[dfa$ci]
      dfa$base <- as.vector(sub)
      dfa$fill <- base_color_nt(dfa$base)
      dfa$y <- n_seq - dfa$row + 1L

      p_aln <- ggplot2::ggplot(dfa) +
        ggplot2::geom_tile(ggplot2::aes(x = col, y = y, fill = I(fill)),
                           color = "white", linewidth = 0.2) +
        ggplot2::geom_text(ggplot2::aes(x = col, y = y, label = base),
                           size = 5, color = "#111111", fontface = "bold",
                           family = "mono") +
        bracket +
        ggplot2::scale_y_continuous(breaks = seq_len(n_seq),
                                    labels = rev(seq_names), expand = c(0, 0)) +
        # Column-number axis on TOP of the nucleotide panel (bottom panel keeps
        # the matching axis), so both ends of the stack are labelled.
        ggplot2::scale_x_continuous(limits = xlim, expand = c(0, 0),
                                    position = "top") +
        ggplot2::labs(x = "alignment column", y = NULL) +
        ggplot2::theme_minimal(base_size = 11, base_family = "sans") +
        ggplot2::theme(
          panel.grid = ggplot2::element_blank(),
          axis.text.y = ggplot2::element_text(size = 10, color = "#333333"),
          axis.text.x = ggplot2::element_text(size = 9, color = "#555555"),
          axis.title.x = ggplot2::element_text(size = 10, color = "#333333"),
          legend.position = "none"
        )

      # --- per-path single-value bar plot builder (depth / error) ---
      bar_panel <- function(aligned, ylab, fill, show_x) {
        df <- melt_per_path(aligned, "val", aln_len)
        df <- df[df$col >= win_start & df$col <= win_end, , drop = FALSE]
        df$path <- factor(df$path, levels = path_levels)
        if (all(is.na(df$val))) {
          return(
            ggplot2::ggplot() +
              ggplot2::annotate("text", x = mean(xlim), y = 0.5,
                                label = paste("No", ylab, "data."),
                                size = 3.5, color = "#888888") +
              x_scale + ggplot2::labs(x = NULL, y = ylab) +
              ggplot2::theme_void()
          )
        }
        p <- ggplot2::ggplot(df) +
          ggplot2::geom_col(ggplot2::aes(x = col, y = val), width = 1,
                            fill = fill, color = "grey80", linewidth = 0.15,
                            na.rm = TRUE) +
          bracket +
          ggplot2::facet_wrap(~ path, ncol = 1, scales = "fixed",
                              strip.position = "right") +
          x_scale +
          ggplot2::labs(x = if (show_x) "alignment column" else NULL, y = ylab) +
          ggplot2::theme_minimal(base_size = 11, base_family = "sans") +
          hguides +
          ggplot2::theme(
            legend.position = "none",
            axis.title = ggplot2::element_text(size = 10, color = "#333333"),
            axis.text = ggplot2::element_text(size = 9, color = "#555555"),
            strip.text.y.right = ggplot2::element_text(angle = 0, size = 10,
                                                       color = "#333333", hjust = 0)
          )
        if (!show_x) {
          p <- p + ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                                  axis.ticks.x = ggplot2::element_blank())
        }
        p
      }

      # --- per-path read-support stacked bars (match vs mismatch) ---
      support_panel <- function(show_x) {
        df <- purrr::imap_dfr(rv$alignment$depth_aligned, function(d, nm) {
          corr <- rv$alignment$correct_aligned[[nm]]
          depth <- d[cols]; depth[is.na(depth)] <- 0
          if (is.null(corr) || all(is.na(corr))) {
            correct <- depth
          } else {
            correct <- corr[cols]; correct[is.na(correct)] <- 0
          }
          mismatch <- pmax(depth - correct, 0)
          rbind(
            data.frame(col = cols, path = nm, kind = "match",    n = correct,
                       stringsAsFactors = FALSE),
            data.frame(col = cols, path = nm, kind = "mismatch", n = mismatch,
                       stringsAsFactors = FALSE)
          )
        })
        df$path <- factor(df$path, levels = path_levels)
        df$kind <- factor(df$kind, levels = c("mismatch", "match"))
        if (sum(df$n, na.rm = TRUE) == 0) {
          return(
            ggplot2::ggplot() +
              ggplot2::annotate("text", x = mean(xlim), y = 0.5,
                                label = "No per-base read data.",
                                size = 3.5, color = "#888888") +
              x_scale + ggplot2::labs(x = NULL, y = "reads") +
              ggplot2::theme_void()
          )
        }
        p <- ggplot2::ggplot(df, ggplot2::aes(x = col, y = n, fill = kind)) +
          ggplot2::geom_col(width = 1, color = "grey80", linewidth = 0.15) +
          bracket +
          ggplot2::scale_fill_manual(values = c(match = "#009E73",
                                                mismatch = "#000000")) +
          ggplot2::facet_wrap(~ path, ncol = 1, scales = "fixed",
                              strip.position = "right") +
          x_scale +
          ggplot2::labs(x = if (show_x) "alignment column" else NULL,
                        y = "reads", fill = NULL) +
          ggplot2::theme_minimal(base_size = 11, base_family = "sans") +
          hguides +
          ggplot2::theme(
            legend.position = "bottom",
            axis.title = ggplot2::element_text(size = 10, color = "#333333"),
            axis.text = ggplot2::element_text(size = 9, color = "#555555"),
            strip.text.y.right = ggplot2::element_text(angle = 0, size = 10,
                                                       color = "#333333", hjust = 0)
          )
        if (!show_x) {
          p <- p + ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                                  axis.ticks.x = ggplot2::element_blank())
        }
        p
      }

      p_depth   <- bar_panel(rv$alignment$depth_aligned, "depth", "#337ab7", FALSE)
      p_error   <- bar_panel(rv$alignment$error_aligned, "error rate", "#C0392B", FALSE)
      p_support <- support_panel(TRUE)

      n_path <- length(path_levels)
      patchwork::wrap_plots(
        p_aln, p_depth, p_error, p_support, ncol = 1,
        heights = c(max(1, n_seq * 0.5), n_path * 1.5, n_path * 1.5, n_path * 1.5)
      ) &
        ggplot2::theme(plot.margin = ggplot2::margin(3, 4, 3, 4))
    }) |>
      shiny::bindCache(rv$alignment$sig, rv$cur_block)

    # Helper: build long-format df for a named list of per-path vectors.
    melt_per_path <- function(lst, value_col, aln_len) {
      path_levels <- names(lst)
      df <- purrr::imap_dfr(lst, function(v, nm) {
        d <- data.frame(col = seq_len(aln_len), val = v, path = nm,
                        stringsAsFactors = FALSE)
        d
      })
      df$path <- factor(df$path, levels = path_levels)
      names(df)[names(df) == "val"] <- value_col
      df
    }


    # Full-length overview: mean of a per-path aligned stat across the whole
    # alignment, with all conflict blocks shaded, the current zoom window boxed,
    # and the current conflict block bracketed by black vertical lines.
    overview_plot <- function(values_list, line_color, ylab) {
      aln_len <- rv$alignment$aln_len
      mat <- do.call(rbind, lapply(values_list, function(v) {
        if (length(v) == aln_len) v else rep(NA_real_, aln_len)
      }))
      mean_v <- colMeans(mat, na.rm = TRUE)
      mean_v[is.nan(mean_v)] <- NA_real_
      df <- data.frame(col = seq_len(aln_len), val = mean_v)

      cf  <- rv$alignment$conflicts
      cur <- rv$cur_block %||% 0L
      win <- zoom_win()

      p <- ggplot2::ggplot()
      if (!is.null(cf) && nrow(cf) > 0) {
        p <- p + ggplot2::geom_rect(
          data = cf,
          ggplot2::aes(xmin = aln_start - 0.5, xmax = aln_end + 0.5,
                       ymin = -Inf, ymax = Inf),
          fill = "#E55330", alpha = 0.30, inherit.aes = FALSE
        )
      }
      if (!is.null(win)) {
        p <- p + ggplot2::annotate(
          "rect", xmin = win[1], xmax = win[2],
          ymin = -Inf, ymax = Inf,
          fill = "#08306b", alpha = 0.45
        )
      }
      p <- p + ggplot2::geom_line(
        data = df, ggplot2::aes(x = col, y = val),
        color = line_color, linewidth = 0.3, na.rm = TRUE
      )
      p +
        ggplot2::scale_x_continuous(expand = c(0, 0), limits = c(1, aln_len)) +
        ggplot2::labs(x = NULL, y = ylab) +
        ggplot2::theme_minimal(base_size = 10, base_family = "sans") +
        ggplot2::theme(
          panel.grid = ggplot2::element_blank(),
          axis.text = ggplot2::element_text(size = 8, color = "#777777"),
          axis.text.y = ggplot2::element_blank(),
          axis.ticks.y = ggplot2::element_blank(),
          axis.title.y = ggplot2::element_text(size = 9, color = "#555555"),
          plot.margin = ggplot2::margin(2, 4, 2, 4)
        )
    }

    output$minimap_plot <- renderPlot({
      req(rv$alignment$depth_aligned, rv$alignment$aln_len)
      overview_plot(rv$alignment$depth_aligned, "#555555", "depth")
    }) |>
      shiny::bindCache(rv$alignment$sig, rv$cur_block)
    output$minimap_error <- renderPlot({
      req(rv$alignment$error_aligned, rv$alignment$aln_len)
      overview_plot(rv$alignment$error_aligned, "#C0392B", "error")
    }) |>
      shiny::bindCache(rv$alignment$sig, rv$cur_block)

    # Block summary table (click to navigate) ----
    output$blocks_table <- renderReactable({
      req(rv$alignment$conflicts, rv$alignment$depth_aligned)
      cf <- rv$alignment$conflicts
      if (nrow(cf) == 0L) return(NULL)
      dl <- rv$alignment$depth_aligned
      el <- rv$alignment$error_aligned
      # Per-block summary stats: min depth, mean depth, max error across paths.
      finite_only <- function(x) x[is.finite(x)]
      safe_min  <- function(x) { x <- finite_only(x); if (!length(x)) NA_real_ else min(x) }
      safe_mean <- function(x) { x <- finite_only(x); if (!length(x)) NA_real_ else mean(x) }
      safe_max  <- function(x) { x <- finite_only(x); if (!length(x)) NA_real_ else max(x) }
      summarize_block <- function(b) {
        cols <- seq.int(b$aln_start, b$aln_end)
        min_d  <- vapply(dl, function(v) safe_min(v[cols]),  numeric(1))
        mean_d <- vapply(dl, function(v) safe_mean(v[cols]), numeric(1))
        max_e  <- if (!is.null(el)) {
          vapply(el, function(v) safe_max(v[cols]), numeric(1))
        } else NA_real_
        data.frame(
          min_depth  = round(safe_min(min_d),  1),
          mean_depth = round(safe_mean(mean_d), 1),
          max_error  = round(safe_max(max_e), 3)
        )
      }
      extras <- purrr::map_dfr(seq_len(nrow(cf)), function(i) summarize_block(cf[i, ]))
      tbl <- cbind(cf, extras)
      keep_cols <- c("block_id", "label", "aln_start", "aln_end", "len",
                     "n_snps", "n_indels", "min_depth", "mean_depth", "max_error")
      tbl <- tbl[, intersect(keep_cols, names(tbl))]
      # Read current_block without taking a reactive dependency: the table is
      # re-rendered only when the alignment/conflicts change, while block
      # navigation just updates the highlighted row via updateReactable() below.
      # (A reactive dependency here would re-render the table on every arrow
      # press and fight the navigation handlers.)
      cur <- isolate(rv$cur_block) %||% 0L
      reactable(
        tbl,
        compact = TRUE,
        defaultPageSize = 10,
        selection = "single",
        onClick = "select",
        defaultSelected = if (cur >= 1L && cur <= nrow(tbl)) cur else NULL,
        defaultColDef = colDef(align = "center"),
        columns = list(
          block_id  = colDef(name = "Block", width = 70),
          label     = colDef(name = "Likely Cause", minWidth = 180, align = "left",
                             html = TRUE, cell = rt_longtext()),
          aln_start = colDef(name = "Start"),
          aln_end   = colDef(name = "End"),
          len       = colDef(name = "Length"),
          n_snps    = colDef(name = "SNPs"),
          n_indels  = colDef(name = "Indels"),
          min_depth  = colDef(name = "Min Depth"),
          mean_depth = colDef(name = "Mean Depth"),
          max_error  = colDef(name = "Max Error Rate")
        )
      )
    })

    # Single writer of current_block: the blocks_table selection (set by a row
    # click or by the arrow handlers via updateReactable()).
    observe({
      sel <- reactable::getReactableState("blocks_table", "selected")
      req(length(sel) == 1L, !is.na(sel))
      sel <- as.integer(sel)
      if (!identical(sel, rv$cur_block)) {
        rv$cur_block <- sel
      }
    })

    # Resolution toolbox UI (per-block) ----
    # Human-readable labels for each resolution mode.
    res_tool_labels <- c(
      path     = "Use one path's bases (splice)",
      majority = "Coverage-majority base",
      iupac    = "IUPAC ambiguity (SNP only)",
      nmask    = "Mask with N"
    )
    output$resolve_ui <- renderUI({
      req(rv$alignment$conflicts, nrow(rv$alignment$conflicts) > 0)
      cur <- rv$cur_block %||% 1L
      b <- rv$alignment$conflicts[cur, ]
      labs <- rownames(rv$alignment$aln_mat)
      cl <- rv$alignment$block_class[[cur]]

      # Tools available for this block (IUPAC only when no indels).
      avail <- c("path", "majority", "nmask")
      if (isTRUE(b$n_indels == 0L)) avail <- c(avail, "iupac")
      rec <- intersect(cl$tools %||% character(0), avail)
      ordered <- c(rec, setdiff(avail, rec))

      stored <- rv$decisions[[as.character(cur)]]
      # Default selection = N-mask (matches the build default for unset blocks).
      sel_mode <- stored$mode %||% "nmask"
      sel_path <- if (!is.null(stored$row)) labs[stored$row] else labs[1]

      # Summary of decisions explicitly made so far.
      made <- rv$decisions
      n_set <- sum(vapply(made, function(d) !is.null(d), logical(1)))

      div(
        class = "mp-panel-neutral",
        tags$b("Resolve conflicts into a single assembly"),
        div(class = "mp-coverage-caption", style = "margin: 2px 0 8px 0;",
            "Set how to resolve the current block, navigate to others, then build. ",
            "Blocks left unset are N-masked."),
        radioButtons(
          ns("res_mode"),
          label = sprintf("Block %d (%s):", cur, cl$label %||% "conflict"),
          choices = stats::setNames(ordered, res_tool_labels[ordered]),
          selected = sel_mode, inline = TRUE
        ),
        if (sel_mode == "path") {
          selectInput(ns("res_path"), "Path to use for this block:",
                      choices = labs, selected = sel_path, width = "260px")
        },
        tags$hr(style = "margin: 8px 0;"),
        selectInput(ns("base_path"),
                    "Base path (backbone for the non-conflicting regions):",
                    choices = labs,
                    selected = rv$base_label %||% labs[1],
                    width = "320px"),
        div(class = "mp-coverage-caption", style = "margin: -4px 0 8px 0;",
            paste("Provides the sequence for the non-conflicting (agreed) regions.",
                  "Conflict blocks you don't resolve above are filled with N.")),
        div(class = "mp-coverage-caption", style = "margin-bottom: 8px;",
            sprintf("%d of %d conflict block(s) resolved; the rest will be N-masked.",
                    n_set, nrow(rv$alignment$conflicts)))
      )
    })

    # Store the per-block decision when the controls change ----
    # Guard against writing identical values: resolve_ui re-renders on
    # decisions changes and re-sets the inputs, so an unconditional write would
    # invalidate -> re-render -> write -> ... (infinite loop).
    observeEvent(list(input$res_mode, input$res_path), ignoreInit = TRUE, {
      cur <- rv$cur_block %||% 0L
      req(cur >= 1L)
      row <- match(input$res_path %||% NA_character_, rownames(rv$alignment$aln_mat))
      new_dec <- list(
        mode = input$res_mode %||% "base",
        row  = if (is.na(row)) NULL else as.integer(row)
      )
      if (!identical(rv$decisions[[as.character(cur)]], new_dec)) {
        rv$decisions[[as.character(cur)]] <- new_dec
      }
    })
    observeEvent(input$base_path, ignoreInit = TRUE, {
      if (!identical(rv$base_label, input$base_path)) {
        rv$base_label <- input$base_path
      }
    })

    # Persist a resolved/edited single sequence as Path 0 (shared writer) ----
    # Compose assemble notes for an edit: replace any previous edit note (so
    # repeated consensus generation does not stack them) while leaving other
    # notes intact. Edit notes are wrapped in [Assembly edited: ...] so they can
    # be found and removed regardless of internal punctuation.
    compose_edit_notes <- function(edit_text) {
      prior <- rv$updating$assemble_notes %|NA|% ""
      prior <- strip_edit_note(prior)
      prior <- strip_path_note(prior)
      prior <- stringr::str_trim(prior)
      stringr::str_trim(paste0("[Assembly edited: ", edit_text, "] ", prior))
    }

    # --- BLAST hit inheritance for the consensus (Path 0) -------------------
    blast_cols_names <- c("blast_accession", "blast_species", "blast_pident",
                          "blast_qcovs", "blast_evalue", "blast_lineage")

    # Pull the blast columns out of a chosen candidate row (or NULL)
    blast_cols <- function(blast_row) {
      if (is.null(blast_row) || nrow(blast_row) == 0) return(NULL)
      keep <- intersect(blast_cols_names, names(blast_row))
      if (length(keep) == 0) return(NULL)
      blast_row[1, keep, drop = FALSE]
    }

    # Distinct BLAST hits among the given (non-consensus) paths
    consensus_blast_candidates <- function(paths) {
      fa <- rv$focal_assembly
      if (is.null(fa) || !"blast_accession" %in% names(fa)) return(NULL)
      sub <- fa[fa$path %in% paths & fa$path > 0 &
                  !is.na(fa$blast_accession) & nzchar(fa$blast_accession), , drop = FALSE]
      if (nrow(sub) == 0) return(NULL)
      keep <- intersect(blast_cols_names, names(sub))
      unique(sub[, keep, drop = FALSE])
    }

    # Resolve which BLAST hit to inherit, then run finalize(blast_row). If the
    # contributing paths carry more than one distinct hit, ask the user first.
    resolve_blast_then <- function(paths, finalize) {
      cand <- consensus_blast_candidates(paths)
      if (is.null(cand) || nrow(cand) == 0) return(finalize(NULL))
      if (nrow(cand) == 1) return(finalize(cand))
      sp <- if ("blast_species" %in% names(cand)) cand$blast_species else rep(NA, nrow(cand))
      labels <- sprintf(
        "%s (%s%s%s)",
        ifelse(is.na(sp) | !nzchar(sp), "unknown sp.", sp),
        cand$blast_accession,
        if ("blast_pident" %in% names(cand)) paste0(", pident ", cand$blast_pident, "%") else "",
        if ("blast_qcovs" %in% names(cand)) paste0(", qcov ", cand$blast_qcovs, "%") else ""
      )
      rv$consensus_finalize <- finalize
      rv$consensus_blast_choices <- cand
      showModal(modalDialog(
        title = mp_modal_title("Multiple BLAST hits among paths"),
        radioButtons(ns("consensus_blast_choice"),
                     "Choose a BLAST hit to assign to the consensus assembly:",
                     choiceNames = labels, choiceValues = as.character(seq_len(nrow(cand)))),
        footer = mp_footer(
          primary = actionButton(ns("consensus_blast_confirm"), "Assign hit")
        ),
        easyClose = FALSE
      ))
    }

    observeEvent(input$consensus_blast_confirm, {
      removeModal()
      fin <- rv$consensus_finalize
      cand <- rv$consensus_blast_choices
      idx <- suppressWarnings(as.integer(input$consensus_blast_choice))
      rv$consensus_finalize <- NULL
      rv$consensus_blast_choices <- NULL
      req(!is.null(fin), !is.null(cand), !is.na(idx))
      fin(cand[idx, , drop = FALSE])
    })

    # Resolve the consensus topology, then run finalize(topology). The default is
    # inherited from the contributing paths: "circular" only when every source
    # path is circular, else "linear". The user confirms/overrides because manual
    # editing or trimming can break a circular molecule.
    resolve_topology_then <- function(paths, finalize) {
      topo <- rv$focal_assembly |>
        dplyr::filter(path %in% !!paths) |>
        dplyr::distinct(path, topology)
      inherited <- if (nrow(topo) > 0 &&
                       all(tolower(topo$topology) == "circular", na.rm = TRUE)) {
        "circular"
      } else {
        "linear"
      }
      path_lines <- topo |>
        dplyr::arrange(path) |>
        dplyr::mutate(line = sprintf("Path %s: %s", unit_path_shown(session$userData$con, rv$updating$ID[1], path), ifelse(is.na(topology), "NA", topology))) |>
        dplyr::pull(line)
      rv$consensus_topology_finalize <- finalize
      showModal(modalDialog(
        title = mp_modal_title("Confirm consensus topology"),
        div(
          style = "font-size: 0.9em; color: #555; margin-bottom: 8px;",
          "Source path topologies:",
          tags$ul(lapply(path_lines, tags$li))
        ),
        radioButtons(ns("consensus_topology_choice"),
                     "Topology to assign to the consensus assembly:",
                     choices = c("linear", "circular"), selected = inherited),
        footer = mp_footer(
          primary = actionButton(ns("consensus_topology_confirm"), "Confirm topology")
        ),
        easyClose = FALSE
      ))
    }

    observeEvent(input$consensus_topology_confirm, {
      removeModal()
      fin <- rv$consensus_topology_finalize
      topology <- input$consensus_topology_choice
      rv$consensus_topology_finalize <- NULL
      req(!is.null(fin), topology %in% c("linear", "circular"))
      fin(topology)
    })

    # Mirror the consensus (Path 0) assembly metadata into the annotate row so the
    # Annotate table shows path/length/topology/scaffolds immediately. Normally these
    # are only set later by the curate step (curate_workflow.nf), leaving a freshly
    # built consensus blank in the Annotate table.
    sync_consensus_annotate <- function(ID, length, topology = "linear") {
      # Mirror scaffold_join_workflow.nf's sqlSyncAnnotateJoin: upsert the single
      # joined unit (ID,0,0), inheriting the sample's option sets from an existing
      # annotate row. The original per-scaffold annotate rows are left in place but
      # never selected (their assemblies are ignore=1 and children filter ignore=0).
      # rows_update(by="ID") cannot be used: a multi-scaffold sample now has several
      # annotate rows, and they must collapse to the one (0,0) unit.
      DBI::dbExecute(
        session$userData$con,
        paste0(
          "INSERT OR REPLACE INTO annotate ",
          "(ID, path, scaffold, scaffolds, topology, length, partial, ",
          "annotate_opts, curate_opts, orf_opts, annotate_switch, annotate_lock, ",
          "reviewed, time_stamp) ",
          "SELECT ?, 0, 0, 1, ?, ?, ",
          "CASE WHEN ? = 'circular' OR co.linear_complete = 1 THEN 'no' ELSE 'yes' END, ",
          "an.annotate_opts, an.curate_opts, an.orf_opts, 1, 0, 'no', ? ",
          "FROM (SELECT annotate_opts, curate_opts, orf_opts FROM annotate ",
          "WHERE ID = ? ORDER BY path, scaffold LIMIT 1) an ",
          "LEFT JOIN curate_opts co ON co.curate_opts = an.curate_opts"
        ),
        params = list(ID, topology, as.integer(length), topology,
                      as.numeric(Sys.time()), ID)
      )
    }

    persist_path0 <- function(seq_str, depth_vec, gc_vec, err_vec, note, blast_row = NULL,
                              topology = "linear", gap_intervals = NULL, join_note = NULL) {
      ID <- rv$updating$ID
      dir <- file.path(session$userData$dir_out, ID, "assemble",
                       rv$updating$assemble_opts)
      req(require_assemble_output(dir))
      # Shared with the Nextflow auto-join: writes {ID}_assembly_0.fasta and the
      # matching _coverageStats.csv in the layout annotate() reads.
      write_joined_files(dir, ID, seq_str, depth_vec, gc_vec, err_vec, topology)

      DBI::dbExecute(
        session$userData$con,
        stringr::str_glue("UPDATE assemblies SET ignore = 1 WHERE ID = '{ID}';")
      )
      bl <- blast_cols(blast_row)
      a <- joined_assemblies_row(ID, seq_str, depth_vec, gc_vec, err_vec, topology)
      a$contig_hash <- contig_hashes(seq_str)
      if (!is.null(bl)) a <- cbind(a, bl)
      dplyr::tbl(session$userData$con, "assemblies") |>
        dplyr::rows_upsert(a, by = c("ID", "path", "scaffold"), copy = T, in_place = T)

      # Spacer intervals for the consensus we just wrote. Passing NULL clears
      # the sample, which is what a consensus built without a join should do.
      store_scaffold_junctions(session$userData$con, ID, gap_intervals)
      # Summary now describes the consensus, not the scaffolds it replaced.
      summ <- refresh_assemble_summary(session$userData$con, ID)
      # One active assembly now, whatever the scaffolds before it were called.
      update <- data.frame(
        ID = ID, paths = -abs(rv$updating$paths), assemble_lock = 1,
        assemble_switch = 2L, topology = topology,
        length = summ$length, scaffolds = summ$scaffolds,
        assemble_notes = compose_edit_notes(note)
      )
      if (!is.null(join_note)) update$join_notes <- join_note
      if (!is.null(bl)) update <- cbind(update, bl)
      rv$data <- rv$data |> dplyr::rows_update(update, by = "ID")
      dplyr::tbl(session$userData$con, "assemble") |>
        dplyr::rows_update(update, by = "ID", copy = T, in_place = T,
                           unmatched = "ignore")
      sync_consensus_annotate(ID, nchar(seq_str), topology)
      cancelled <- cancel_queued(ID)
      rv$updating <- rv$data |> dplyr::filter(ID == !!ID)
      trigger("coverage_modal")
      mp_toast(paste0(if (isTRUE(rv$asmb_join_eligible)) "Scaffold saved. The sample is now locked."
                      else "Consensus saved. The sample is now locked.", cancelled), type = "message")
    }

    # Multi-scaffold join editor (single-path fragmented assemblies) ----
    # Raw scaffold rows for the (single) fragmented path.
    join_scaffold_rows <- function() {
      fa <- rv$focal_assembly
      if (is.null(fa)) return(NULL)
      fa[!is.na(fa$path) & fa$path > 0, , drop = FALSE]
    }

    # BLAST row for the joined Path 0: the reference used for the join, with
    # %ident/%cov/evalue blanked (no longer valid for the joined assembly).
    join_reference_blast_row <- function(accession, rows) {
      if (is.null(accession) || is.na(accession) || !nzchar(accession)) return(NULL)
      sub <- rows[!is.na(rows$blast_accession) & rows$blast_accession == accession, , drop = FALSE]
      get1 <- function(col) if (nrow(sub) && col %in% names(sub)) sub[[col]][1] else NA_character_
      data.frame(
        blast_accession = accession,
        blast_species = get1("blast_species"),
        blast_pident = NA_real_, blast_qcovs = NA_real_, blast_evalue = NA_real_,
        blast_lineage = get1("blast_lineage"),
        stringsAsFactors = FALSE
      )
    }

    # Load the precomputed reference mapping for the given accession and store the
    # layout (+ ref length) so the editor controls and mapping plot populate.
    # Mappings are computed once by the Nextflow scaffold-join and read here, so
    # the app needs no minimap2. notify=TRUE warns when mappings/reference are
    # missing (manual button); notify=FALSE stays silent on automatic modal open.
    compute_join_layout <- function(accession, notify = TRUE) {
      rows <- join_scaffold_rows()
      if (is.null(rows) || nrow(rows) <= 1) return(invisible(FALSE))
      ref_seq <- join_reference_seq(accession)
      if (is.na(ref_seq)) {
        if (notify) mp_alert(
          title = "No GenBank reference sequence",
          text = "The chosen GenBank reference has no saved sequence. Use Search GenBank again to get one.",
          type = "warning")
        return(invisible(FALSE))
      }
      mappings <- load_scaffold_mappings(session$userData$con, rv$updating$ID, accession)
      if (is.null(mappings)) {
        if (notify) mp_alert(
          title = "Contigs not placed yet",
          text = paste("The contigs have not been placed on this GenBank reference yet.",
                       "Run Assembly again for this sample to do it."),
          type = "warning")
        return(invisible(FALSE))
      }
      seqs <- stats::setNames(rows$sequence, as.character(rows$scaffold))
      rv$join_ref_len <- nchar(ref_seq)
      lay <- derive_scaffold_layout(mappings, nchar(ref_seq), isTRUE(input$join_circular))
      rv$join_layout <- lay
      # Store reference + oriented included scaffolds for the base-pair zoom view.
      rv$join_ref_seq <- ref_seq
      inc <- lay[lay$include, , drop = FALSE]
      rv$join_oriented <- stats::setNames(
        lapply(seq_len(nrow(inc)), function(i) {
          sq <- seqs[[as.character(inc$scaffold[i])]]
          if (isTRUE(inc$rc[i])) rc_seq(sq) else sq
        }), as.character(inc$scaffold))
      rv$join_zoom_anchor <- NULL
      # Record which accession the stored layout was actually built from so the
      # build step inherits that reference's BLAST hit, not a stale dropdown value.
      rv$join_ref_accession <- accession
      invisible(TRUE)
    }

    # Reference sequence for an accession from the blast_ref_sequences cache.
    join_reference_seq <- function(accession) {
      if (is.null(accession) || is.na(accession) || !nzchar(accession)) return(NA_character_)
      out <- tryCatch(
        dplyr::tbl(session$userData$con, "blast_ref_sequences") |>
          dplyr::filter(accession == !!accession) |>
          dplyr::pull(sequence),
        error = function(e) character(0)
      )
      if (length(out) == 0) NA_character_ else out[[1]]
    }

    output$scaffold_join_div <- renderUI({
      req(isTRUE(rv$asmb_join_eligible))
      rows <- join_scaffold_rows()
      req(!is.null(rows), nrow(rows) > 1)
      accs <- unique(rows$blast_accession[!is.na(rows$blast_accession) & nzchar(rows$blast_accession) &
                                            rows$blast_accession != "NO HIT"])
      if (all(is.na(vapply(accs, join_reference_seq, "")))) {
        rv$blast_redo_tick
        search <- blast_redo_plan(session$userData$con, session$userData$dir_out, rv$updating$ID[1])$state
        return(div(
          class = "mp-panel-info",
          tags$b("Join contigs into a scaffold"),
          div(class = "mp-coverage-caption",
              tags$b("No GenBank reference for this sample."),
              paste("The join needs a reference to put the contigs in order, so they stay separate.",
                    switch(search,
                           queued = "GenBank search queued. It runs on the next update.",
                           interrupted = "",
                           "Use Search GenBank again to look for one, or lock and annotate the contigs as they are.")))
        ))
      }
      default_ref <- choose_reference(rows)
      disagree <- scaffold_hits_disagree(rows)
      # A disabled input shows no tooltip of its own, so the reason sits on the
      # container the user hovers (T01, T02).
      lock_title <- if (locked()) MP_LOCK_DEF("assemble")
      off <- function(x) if (locked()) shinyjs::disabled(x) else x
      div(
        class = "mp-panel-info",
        tags$b("Join contigs into a scaffold"),
        div(class = "mp-coverage-caption",
            paste("This assembly is in several contigs, ordered here by where they match the",
                  "GenBank reference. Change the order or direction below, then build the scaffold.")),
        if (disagree) div(
          class = "mp-panel-danger",
          tags$b("Warning: the contigs match different GenBank references."),
          div(style = "margin-top: 4px;",
              paste("Joining them may give poor overlaps and an unreliable scaffold.",
                    "Check the plot below before joining.")),
          off(checkboxInput(ns("join_override_diff"),
                            "I understand the risk; allow joining anyway",
                            value = FALSE))
        ),
        div(style = "display: flex; gap: 12px; align-items: flex-end; margin-top: 8px; flex-wrap: wrap;",
            title = lock_title,
            off(selectInput(ns("join_reference"), "Reference",
                            choices = accs, selected = default_ref,
                            width = "200px")),
            div(style = "padding-bottom: 6px;",
                off(checkboxInput(ns("join_circular"), "Circular",
                                  value = FALSE))),
            actionButton(ns("join_autolayout"), "Re-map to reference",
                         icon = icon("wand-magic-sparkles"),
                         class = "btn-default",
                         title = paste("Order the contigs again against the selected",
                                       "GenBank reference. Your manual changes are lost.")) |>
              (\(b) if (length(accs) == 0 || locked()) shinyjs::disabled(b) else b)()
        ),
        uiOutput(ns("join_layout_ui")),
        uiOutput(ns("join_map_div")),
        div(
          style = "margin-top: 8px;",
          # A disabled button fires no pointer events, so the reason for the
          # disabled state rides on the wrapper (T01).
          tags$span(
            title = if (locked()) {
              MP_LOCK_DEF("assemble")
            } else if (disagree) {
              "Tick 'I understand the risk' to join contigs that match different GenBank references."
            },
            actionButton(ns("join_build"), "Build scaffold",
                         icon = icon("compress"), class = "btn-primary",
                         title = "Build the scaffold from the layout above and lock the sample.") |>
              # Rendered disabled, not left to the observer below: a toggleState
              # in the same flush lands before this button exists. isolate()
              # keeps the checkbox from re-rendering the whole panel.
              (\(b) if (locked() ||
                        (disagree && !isTRUE(isolate(input$join_override_diff)))) {
                 shinyjs::disabled(b)
               } else {
                 b
               })()
          ),
          div(class = "mp-coverage-caption",
              paste("Builds the scaffold from the layout above, replacing any earlier",
                    "scaffold. The contigs themselves are kept; the sample is locked."))
        ),
        uiOutput(ns("join_redo_ui"))
      )
    })

    # One enabled condition, not two observers: the lock (T02) and the
    # disagreeing-reference risk gate (T04) both govern this button, and two
    # racing toggleState calls would let the later one win.
    join_build_ok <- reactive({
      rows <- join_scaffold_rows()
      !locked() && !is.null(rows) && nrow(rows) > 1 &&
        (!scaffold_hits_disagree(rows) || isTRUE(input$join_override_diff))
    })
    observe(shinyjs::toggleState("join_build", condition = join_build_ok()))

    # Hand the join back to the pipeline instead of building it here. Lives beside
    # the manual build because this is where a fragmented sample is actually being
    # looked at; it only QUEUES the join, which then runs on the next update.
    output$join_redo_ui <- renderUI({
      req(isTRUE(rv$asmb_join_eligible))
      rv$join_redo_tick
      st <- redo_join_status(session$userData$con, session$userData$dir_out,
                             rv$updating$ID)
      # An explanation of why a control is off is information, not an error, so
      # it reads muted rather than red (T12, T21).
      note <- function(txt) div(class = "mp-coverage-caption", txt)
      if (st$state == "queued") {
        return(div(
          style = "margin-top: 10px; padding-top: 8px; border-top: 1px solid #eee;",
          actionButton(ns("join_redo"), "Cancel queued pipeline join",
                       icon = icon("xmark"), class = "btn-default",
                       title = "Take this sample out of the queued pipeline join."),
          note(paste("Queued. On the next update the pipeline joins this sample's",
                     "contigs again from the saved assembly files."))
        ))
      }
      btn <- actionButton(ns("join_redo"), "Redo join in pipeline",
                          icon = icon("rotate"), class = "btn-default",
                          title = paste("Queue the join so the pipeline rebuilds it on",
                                        "the next update."))
      # redo_join_status() has no lock branch, so a locked sample would report
      # "ready" and queue a join the pipeline can never run.
      ready <- st$state == "ready" && !locked()
      div(
        style = "margin-top: 10px; padding-top: 8px; border-top: 1px solid #eee;",
        title = if (locked()) MP_LOCK_DEF("assemble"),
        if (ready) btn else shinyjs::disabled(btn),
        note(
          if (ready) {
            paste("Queues the join for the next pipeline update. Uses the GenBank",
                  "reference and settings on record, not the layout above.")
          } else if (locked()) {
            paste("This sample is locked, so the pipeline will not run a join",
                  "for it. Unlock it first.")
          } else {
            st$message
          }
        )
      )
    })

    observeEvent(input$join_redo, {
      ID <- rv$updating$ID
      st <- redo_join_status(session$userData$con, session$userData$dir_out, ID)
      # Toggle: a queued sample is unqueued, so a mis-click is undoable here
      # rather than surviving until the next run.
      queued <- identical(st$state, "queued")
      if (!queued && !identical(st$state, "ready")) return()
      upd <- data.frame(ID = ID,
                        join_switch = if (queued) NA_integer_ else 1L,
                        stringsAsFactors = FALSE)
      dplyr::tbl(session$userData$con, "assemble") |>
        dplyr::rows_update(upd, unmatched = "ignore", in_place = TRUE,
                           copy = TRUE, by = "ID")
      rv$data <- rv$data |> dplyr::rows_update(upd, by = "ID")
      rv$join_redo_tick <- (rv$join_redo_tick %||% 0L) + 1L
      trigger("update_assemble_table")
    })

    # Search GenBank again for this sample; a queued search is cancelled the same way
    output$blast_redo_ui <- renderUI({
      rv$blast_redo_tick
      req(rv$updating$ID)
      con <- session$userData$con
      ID <- rv$updating$ID
      st <- blast_redo_plan(con, session$userData$dir_out, ID)
      ref <- DBI::dbGetQuery(con, paste("SELECT blast_accession, blast_species, assemble_notes, join_notes",
                                        "FROM assemble WHERE ID = ?"), params = list(ID))
      has <- function(x) length(x) == 1L && !is.na(x) && nzchar(x) && x != "NO HIT"
      queued <- st$state == "queued"
      line <- if (queued) {
        "GenBank search queued. It runs on the next update."
      } else if (!is.na(sample_ref(ref$blast_accession, ref$assemble_notes))) {
        paste0("GenBank reference: ", ref$blast_accession,
               if (has(ref$blast_species)) paste0(" (", gb_species(ref$blast_species), ")"))
      } else {
        "No GenBank reference."
      }
      btn <- actionButton(ns("blast_redo"), if (queued) "Cancel GenBank search" else "Search GenBank again",
                          icon = icon(if (queued) "xmark" else "magnifying-glass"), class = "btn-sm")
      ok <- st$state %in% c("ready", "queued")
      div(
        style = "margin-bottom: 8px;",
        div(style = "display: flex; align-items: center; gap: 10px;",
            span(class = "mp-coverage-caption", style = "margin-top: 0;", line),
            if (ok) btn else shinyjs::disabled(btn),
            mp_help_tip(blast_redo_help(), label = "Search GenBank again")),
        if (!ok) div(class = "mp-coverage-caption", st$message),
        if (has(ref$join_notes)) {
          div(class = "mp-coverage-caption", tags$b(paste0(MP_COL_NAMES[["join_notes"]], ":")),
              span(style = "white-space: pre-line;", ref$join_notes))
        }
      )
    })

    observeEvent(input$blast_redo, {
      con <- session$userData$con
      ID <- rv$updating$ID
      st <- blast_redo_plan(con, session$userData$dir_out, ID)
      if (st$state == "queued") {
        cancel_blast_redo(con, ID)
        blast_redo_sync(ID)
      } else if (st$state == "ready") {
        cf <- blast_redo_confirm(st, blast_redo_context(con, ID))
        mp_confirm("blast_redo_confirm", title = cf$title, text = cf$text,
                   action_label = "Search GenBank again", danger = cf$danger, html = TRUE)
      } else {
        blast_redo_refused(st, session)
      }
    })

    observeEvent(input$blast_redo_confirm, {
      req(isTRUE(input$blast_redo_confirm))
      ID <- rv$updating$ID
      scaffold <- any(rv$focal_assembly$path == 0, na.rm = TRUE)
      if (!length(queue_blast_redo(session$userData$con, session$userData$dir_out, ID))) {
        blast_redo_refused(blast_redo_plan(session$userData$con, session$userData$dir_out, ID), session)
        blast_redo_sync(ID)
        return()
      }
      blast_redo_sync(ID)
      if (scaffold && !any(DBI::dbGetQuery(session$userData$con, "SELECT path FROM assemblies WHERE ID = ?",
                                           params = list(ID))$path == 0)) {
        trigger("coverage_modal")
      }
    })

    # A hand-built sequence locks the sample, which cancels a queued search or join.
    # Returns the sentences for the toast, or NULL.
    cancel_queued <- function(ID) {
      con <- session$userData$con
      q <- DBI::dbGetQuery(con, "SELECT join_switch, blast_switch FROM assemble WHERE ID = ?", params = list(ID))
      if (!any(unlist(q) %in% 1)) return(NULL)
      DBI::dbExecute(con, "UPDATE assemble SET join_switch = NULL WHERE ID = ?", params = list(ID))
      cancel_blast_redo(con, ID)
      blast_redo_sync(ID)
      paste0(if (q$join_switch %in% 1) " A queued join was cancelled for 1 sample.",
             if (q$blast_switch %in% 1) " A queued GenBank search was cancelled for 1 sample.")
    }

    # Copy the queue's writes into the table data and redraw the line
    blast_redo_sync <- function(ID) {
      upd <- DBI::dbGetQuery(session$userData$con, paste(
        "SELECT ID, blast_switch, join_switch, paths, scaffolds, assemble_notes, join_notes",
        "FROM assemble WHERE ID = ?"), params = list(ID))
      upd <- upd[intersect(names(upd), names(rv$data))]
      rv$data <- dplyr::rows_update(rv$data, upd, by = "ID")
      rv$updating <- rv$data[rv$data$ID == ID, , drop = FALSE]
      rv$blast_redo_tick <- (rv$blast_redo_tick %||% 0L) + 1L
      rv$join_redo_tick <- (rv$join_redo_tick %||% 0L) + 1L
      trigger("update_assemble_table")
    }

    # Reference-mapping visualization (shown once Auto-layout has run).
    output$join_map_div <- renderUI({
      req(isTRUE(rv$asmb_join_eligible), !is.null(rv$join_layout))
      tagList(
        div(style = "font-size: 11px; color: #888; text-align: center; margin-top: 6px;",
            "Click the plot to see the bases at that position."),
        plotOutput(ns("join_map_plot"), height = "220px",
                   click = ns("join_map_click")),
        uiOutput(ns("join_zoom_ui"))
      )
    })
    # Live layout for the verification views: auto geometry (ref_start/ref_end/
    # qcov/qstart) overlaid with the user's current RC/include widget choices, so
    # the mapping plot and bp zoom reflect manual edits without re-running minimap.
    # Order is intentionally NOT applied (plot x = fixed reference coordinates).
    live_layout <- reactive({
      lay <- rv$join_layout
      if (is.null(lay)) return(NULL)
      for (i in seq_len(nrow(lay))) {
        s <- lay$scaffold[i]
        rcv <- input[[paste0("join_rc_", s)]]
        incv <- input[[paste0("join_inc_", s)]]
        # qstart is a FORWARD-query coordinate from the auto mapping. Once the user
        # flips RC, live_oriented() hands the zoom a reverse-complemented sequence
        # that this coordinate no longer indexes, so drop it rather than pairing
        # the two: zoom_window_base_maps already skips rows with qstart NA, which
        # is far better than a confidently drawn wrong base map.
        if (!is.null(rcv) && !identical(isTRUE(rcv), isTRUE(lay$rc[i]))) {
          lay$qstart[i] <- NA_integer_
        }
        if (!is.null(rcv)) lay$rc[i] <- isTRUE(rcv)
        if (!is.null(incv)) lay$include[i] <- isTRUE(incv)
      }
      lay
    })
    live_oriented <- reactive({
      lay <- live_layout()
      if (is.null(lay)) return(NULL)
      rows <- join_scaffold_rows()
      if (is.null(rows)) return(NULL)
      seqs <- stats::setNames(rows$sequence, as.character(rows$scaffold))
      inc <- lay[lay$include, , drop = FALSE]
      stats::setNames(
        lapply(seq_len(nrow(inc)), function(i) {
          sq <- seqs[[as.character(inc$scaffold[i])]]
          if (isTRUE(inc$rc[i])) rc_seq(sq) else sq
        }), as.character(inc$scaffold))
    })
    output$join_map_plot <- renderPlot({
      lay <- live_layout()
      req(!is.null(lay), !is.null(rv$join_ref_len))
      rows <- join_scaffold_rows()
      slen <- if (!is.null(rows)) stats::setNames(rows$length, as.character(rows$scaffold)) else NULL
      plot_scaffold_mapping(lay, rv$join_ref_len, slen)
    })

    # Click the overview -> anchor the base-pair zoom at that reference position.
    observeEvent(input$join_map_click, {
      x <- input$join_map_click$x
      req(!is.null(x), !is.null(rv$join_ref_len))
      rv$join_zoom_anchor <- max(1L, min(as.integer(rv$join_ref_len), as.integer(round(x))))
    })

    zoom_win_rv <- reactiveVal(60L)
    observeEvent(input$join_zoom_window, ignoreInit = TRUE, {
      v <- input$join_zoom_window
      if (is.null(v) || is.na(v)) return()
      # Ceiling: the plot is 15 px/bp and Shiny scales the device by the client's
      # pixelratio (2 on HiDPI), while cairo refuses a surface wider than 32767 px.
      # 1000 bp -> 30000 px, the widest window that renders on every display.
      clamped <- max(20L, min(ZOOM_WINDOW_MAX_BP, as.integer(v)))
      if (clamped != v) updateNumericInput(session, "join_zoom_window", value = clamped)
      if (clamped != zoom_win_rv()) zoom_win_rv(clamped)
    })

    output$join_zoom_ui <- renderUI({
      req(!is.null(rv$join_zoom_anchor))
      win <- zoom_win_rv()
      plot_w <- as.integer(win * 15L)
      div(
        style = "margin-top: 10px; border-top: 1px solid #ddd; padding-top: 8px;",
        div(style = "font-size: 11px; color: #555; margin-bottom: 4px;",
            sprintf("Bases compared with the GenBank reference, centered near %s bp, %s bp window",
                    fmt_n(rv$join_zoom_anchor), fmt_n(win))),
        # Labels live in their own fixed panel so they stay readable while the
        # alignment itself scrolls horizontally.
        div(style = "display: flex; align-items: flex-start;",
            div(style = "flex: 0 0 auto;",
                plotOutput(ns("join_zoom_labels"), width = "120px",
                           height = "160px")),
            div(style = "flex: 1 1 auto; min-width: 0; overflow-x: auto;",
                plotOutput(ns("join_zoom_plot"), width = paste0(plot_w, "px"),
                           height = "160px"))),
        numericInput(ns("join_zoom_window"), "Window size (bp)",
                     value = isolate(input$join_zoom_window) %||% 60L,
                     min = 20L, max = ZOOM_WINDOW_MAX_BP, step = 20L, width = "140px")
      )
    })

    output$join_zoom_plot <- renderPlot({
      req(!is.null(rv$join_zoom_anchor), !is.null(rv$join_ref_seq))
      lay <- live_layout()
      oriented <- live_oriented()
      req(!is.null(lay), !is.null(oriented))
      win <- zoom_win_rv()
      anchor <- rv$join_zoom_anchor
      ws <- max(1L, anchor - win %/% 2L)
      we <- min(nchar(rv$join_ref_seq), ws + win - 1L)
      inc <- lay[lay$include, , drop = FALSE]
      bm <- zoom_window_base_maps(rv$join_ref_seq, inc, oriented, ws, we)
      plot_scaffold_zoom(rv$join_ref_seq, bm, inc$scaffold, ws, we,
                         draw_labels = FALSE)
    })

    output$join_zoom_labels <- renderPlot({
      req(!is.null(rv$join_zoom_anchor))
      lay <- live_layout()
      req(!is.null(lay))
      plot_scaffold_zoom_labels(lay$scaffold[lay$include])
    })

    # Per-scaffold order + orientation controls, seeded from the current layout.
    output$join_layout_ui <- renderUI({
      req(isTRUE(rv$asmb_join_eligible))
      rows <- join_scaffold_rows()
      req(!is.null(rows), nrow(rows) > 1)
      lay <- rv$join_layout
      scaffolds <- if (!is.null(lay)) lay$scaffold else as.character(rows$scaffold)
      order_seed <- if (!is.null(lay)) lay$order else seq_along(scaffolds)
      rc_seed <- if (!is.null(lay)) lay$rc else rep(FALSE, length(scaffolds))
      inc_seed <- if (!is.null(lay) && "include" %in% names(lay)) lay$include else rep(TRUE, length(scaffolds))
      qcov <- if (!is.null(lay) && "qcov" %in% names(lay)) lay$qcov else rep(NA_real_, length(scaffolds))
      reason_seed <- if (!is.null(lay) && "exclude_reason" %in% names(lay)) lay$exclude_reason else rep(NA_character_, length(scaffolds))
      off <- function(x) if (locked()) shinyjs::disabled(x) else x
      tagList(
        div(style = "margin-top: 8px; font-weight: bold; color: #555;",
            "Contig layout (only ticked contigs go into the scaffold)"),
        div(
          title = if (locked()) MP_LOCK_DEF("assemble"),
          lapply(seq_along(scaffolds), function(i) {
            s <- scaffolds[i]
            qc <- if (!is.na(qcov[i])) sprintf(" (%.0f%% matched)", 100 * qcov[i]) else ""
            why <- if (!isTRUE(inc_seed[i]) && !is.na(reason_seed[i]))
              span(class = "mp-coverage-caption", reason_seed[i]) else NULL
            div(style = "display: flex; gap: 12px; align-items: center; margin-top: 4px;",
                off(checkboxInput(ns(paste0("join_inc_", s)), NULL,
                                  value = isTRUE(inc_seed[i]), width = "30px")),
                span(style = "width: 150px;", sprintf("Contig %s%s", s, qc)),
                off(numericInput(ns(paste0("join_order_", s)), NULL,
                                 value = order_seed[i], min = 1, width = "80px")),
                off(checkboxInput(ns(paste0("join_rc_", s)), "reversed",
                                  value = isTRUE(rc_seed[i]))),
                why)
          })
        )
      )
    })

    observeEvent(input$join_autolayout, {
      compute_join_layout(input$join_reference, notify = TRUE)
    })

    # Switching the reference must recompute the layout so the geometry, widgets
    # and the blast_row attributed at build time all come from one accession.
    # ignoreInit: the modal-open compute (choose_reference) already covers the
    # dropdown's initial value, so only user changes recompute here. If the new
    # reference has no cached seq/mapping the recompute fails; notify and snap the
    # dropdown back to the last good accession so it never disagrees with the layout.
    observeEvent(input$join_reference, ignoreInit = TRUE, {
      # ignoreInit only covers the very first value. This input is re-rendered
      # whenever scaffold_join_div redraws for a different sample, which fires the
      # observer again and would pop the alert the modal-open path deliberately
      # suppressed with notify = FALSE. If the dropdown already agrees with the
      # accession the layout was built from, there is nothing to recompute.
      # rv$join_ref_seen covers a default reference that has no layout to compare with.
      seen <- identical(input$join_reference, rv$join_ref_seen)
      rv$join_ref_seen <- input$join_reference
      if (seen || identical(input$join_reference, rv$join_ref_accession)) return()
      ok <- compute_join_layout(input$join_reference, notify = TRUE)
      # Only snap back to a target the new sample actually offers; reverting to a
      # previous sample's accession would blank the control.
      rws <- join_scaffold_rows()
      accs <- if (is.null(rws)) character(0) else
        unique(rws$blast_accession[!is.na(rws$blast_accession) & nzchar(rws$blast_accession)])
      if (!isTRUE(ok) && !is.null(rv$join_ref_accession) &&
          !identical(input$join_reference, rv$join_ref_accession) &&
          rv$join_ref_accession %in% accs) {
        shiny::updateSelectInput(session, "join_reference",
                                 selected = rv$join_ref_accession)
      }
    })

    observeEvent(input$join_build, {
      rows <- join_scaffold_rows()
      req(!is.null(rows), nrow(rows) > 1)
      # Conflicting BLAST hits: block the join until the user explicitly overrides.
      if (scaffold_hits_disagree(rows) && !isTRUE(input$join_override_diff)) {
        mp_alert(
          title = "Contigs match different GenBank references",
          text = paste("Joining contigs with different BLAST hits can give a poor scaffold.",
                       "Tick 'I understand the risk' to join them anyway."),
          type = "warning")
        req(FALSE)
      }
      # Iterate in the on-screen layout order so equal manual order values
      # tie-break by the visible list, not invisible DB row order.
      lay0 <- rv$join_layout
      scaffolds <- if (!is.null(lay0)) as.character(lay0$scaffold) else as.character(rows$scaffold)
      ord <- vapply(scaffolds, function(s) {
        v <- input[[paste0("join_order_", s)]]
        if (is.null(v) || is.na(v)) NA_real_ else as.numeric(v)
      }, numeric(1))
      rc <- vapply(scaffolds, function(s) isTRUE(input[[paste0("join_rc_", s)]]), logical(1))
      inc <- vapply(scaffolds, function(s) {
        v <- input[[paste0("join_inc_", s)]]
        if (is.null(v)) TRUE else isTRUE(v)
      }, logical(1))
      if (!any(inc)) {
        mp_alert(
          title = "No contigs selected",
          text = "Tick at least one contig to build the scaffold.",
          type = "warning")
        req(FALSE)
      }
      ord[is.na(ord)] <- seq_along(ord)[is.na(ord)]
      o <- order(ord)
      if (anyDuplicated(ord)) {
        mp_toast(
          "Two contigs have the same order number; they were joined in the order shown on screen.",
          type = "warning")
      }
      layout <- data.frame(
        scaffold = scaffolds[o], order = seq_along(o), rc = rc[o],
        gap_before = NA_real_, mapped = TRUE, include = inc[o], stringsAsFactors = FALSE)
      # Reference-derived gaps. Reuse them verbatim when the order and include set
      # both match auto; otherwise RECOMPUTE them from the stored reference
      # coordinates rather than discarding the vector. Leaving gap_before all-NA
      # would switch off join_scaffolds' overlap probe at every junction
      # (do_probe requires !is.na(gap_before)), turning each one into a blind
      # 100-N spacer with the shared bases duplicated - including the junctions
      # the user never touched.
      lay <- rv$join_layout
      # Carry the reference coordinates onto the manual layout as well: they are
      # what lets join_scaffolds re-measure a junction whose predecessor it drops
      # at runtime. Without them that correction is inert on the editor path.
      if (!is.null(lay) && all(c("ref_start", "ref_end") %in% names(lay))) {
        m0 <- match(layout$scaffold, lay$scaffold)
        layout$ref_start <- lay$ref_start[m0]
        layout$ref_end   <- lay$ref_end[m0]
      }
      if (!is.null(lay) && identical(layout$scaffold, lay$scaffold) &&
          "include" %in% names(lay) && identical(layout$include, lay$include)) {
        layout$gap_before <- lay$gap_before
      } else if (!is.null(lay) &&
                 all(c("ref_start", "ref_end") %in% names(lay))) {
        m <- match(layout$scaffold, lay$scaffold)
        rs <- lay$ref_start[m]; re <- lay$ref_end[m]
        g <- rep(NA_real_, nrow(layout))
        ii <- which(layout$include)
        if (length(ii) >= 2) for (k in 2:length(ii)) {
          g[ii[k]] <- rs[ii[k]] - re[ii[k - 1]]
        }
        layout$gap_before <- g
      }
      idx <- match(scaffolds, as.character(rows$scaffold))
      scaffolds_df <- data.frame(
        scaffold = scaffolds, sequence = rows$sequence[idx],
        depth = rows$depth[idx], gc = rows$gc[idx], errors = rows$errors[idx],
        stringsAsFactors = FALSE)
      circular <- isTRUE(input$join_circular)
      # Show the overlay first, then defer the (blocking) build one tick so the
      # "hold tight" message actually paints before work starts.
      waiter::waiter_show(
        html = tagList(
          waiter::spin_fading_circles(),
          tags$h4(style = "color:white; margin-top:1em;",
                  "Building the scaffold, hold tight...")
        ),
        color = "rgba(40,40,40,0.85)"
      )
      shinyjs::delay(100, {
        tryCatch({
          # 100 N is the standard "gap of unknown length" convention; not user-tunable.
          # ref_seq omitted so minimap-based origin rotation is skipped in the app; the
          # molecule circularizes (end-overlap trim) only when the user checks Circular.
          res <- assemble_from_layout(scaffolds_df, layout, gap_len = 100L,
                                      circular = circular,
                                      ref_seq = NULL,
                                      auto_layout = rv$join_layout)
          if (count_ambiguities(res$seq) > 0) {
            res$note <- paste0(res$note, "\nThe scaffold contains Ns or ambiguity codes, which ",
                               "annotation tools such as MITOS handle poorly. Check the annotations near them.")
          }
          # Inherit the BLAST hit from the reference the layout was actually built from
          # (accession + species + lineage), but blank %ident / %cov / evalue: those
          # described a single scaffold's hit and are meaningless for the joined
          # assembly. Use the stored accession, not the raw dropdown, so a reference
          # whose recompute failed cannot mislabel Path 0.
          # Same refusal as the pipeline: a spacer of invented length cannot be
          # submitted, so the sample stays fragmented instead.
          unsized <- unsized_gaps(res$gap_intervals)
          if (nrow(unsized) > 0) {
            mp_alert(
              title = "Cannot build the scaffold",
              text = unsized_join_note(unsized, res$junction_info, app = TRUE),
              type = "error"
            )
            req(FALSE)
          }
          join_acc <- rv$join_ref_accession
          if (is.null(join_acc)) join_acc <- input$join_reference
          blast_row <- join_reference_blast_row(join_acc, rows)
          short <- if (length(res$contigs_used) == 1) {
            sprintf("Only contig %s was used, so nothing was joined.", res$contigs_used)
          } else {
            sprintf("Joined %d contigs into a scaffold.", length(res$contigs_used))
          }
          persist_path0(res$seq, res$depth, res$gc, res$errors, short,
                        blast_row, res$topology,
                        gap_intervals = res$gap_intervals, join_note = res$note)
        }, finally = waiter::waiter_hide())
      })
    })

    # Delete the edited consensus (Path 0) and revert the sample ----
    output$consensus_admin <- renderUI({
      req(rv$focal_assembly)
      if (!any(rv$focal_assembly$path == 0, na.rm = TRUE)) return(NULL)
      join <- isTRUE(rv$asmb_join_eligible)
      div(
        style = "margin: 8px 0;",
        actionButton(ns("delete_consensus"), if (join) "Delete scaffold" else "Delete consensus",
                     icon = icon("trash"), class = "btn-danger"),
        span(style = "font-size: 11px; color: #777; margin-left: 8px;",
             if (join) "Removes the scaffold, brings back its contigs, unlocks the sample, and clears the join note."
             else paste("Removes the consensus, restores all paths (un-ignored),",
                        "unlocks the sample, and clears the edit note."))
      )
    })

    observeEvent(input$delete_consensus, {
      join <- isTRUE(rv$asmb_join_eligible)
      mp_confirm(
        id = ns("delete_consensus_confirm"),
        title = if (join) "Delete scaffold" else "Delete consensus",
        text = if (join) {
          "This deletes the scaffold, brings back the contigs it was built from, unlocks the sample, and removes the join note. The contigs themselves are not changed."
        } else paste(
          "This deletes the edited consensus sequence, brings back all the",
          "original assembly paths (un-ignored), unlocks the sample, and removes the",
          "edit note. The original paths themselves are not changed."
        ),
        action_label = if (join) "Delete scaffold" else "Delete consensus",
        danger = TRUE
      )
    })

    observeEvent(input$delete_consensus_confirm, {
      req(isTRUE(input$delete_consensus_confirm))
      ID <- rv$updating$ID
      # Number of paths/scaffolds remaining (excludes the just-deleted Path 0).
      n_remaining <- sum(rv$focal_assembly$path != 0, na.rm = TRUE)

      if (isTRUE(rv$asmb_join_eligible)) {
        update <- delete_scaffold(session$userData$con, session$userData$dir_out, ID)
      } else {
        # Remove Path 0 from the DB and its files; un-ignore all remaining paths.
        DBI::dbExecute(
          session$userData$con,
          stringr::str_glue("DELETE FROM assemblies WHERE ID = '{ID}' AND path = 0;")
        )
        DBI::dbExecute(
          session$userData$con,
          stringr::str_glue("UPDATE assemblies SET ignore = 0 WHERE ID = '{ID}';")
        )
        dir <- file.path(session$userData$dir_out, ID, "assemble",
                         rv$updating$assemble_opts)
        unlink(file.path(dir, c(paste0(ID, "_assembly_0.fasta"),
                                paste0(ID, "_assembly_0_coverageStats.csv"))))

        new_notes <- (rv$updating$assemble_notes %|NA|% "") |>
          strip_edit_note() |>
          stringr::str_trim()

        # The consensus those intervals described is gone.
        store_scaffold_junctions(session$userData$con, ID, NULL)
        summ <- refresh_assemble_summary(session$userData$con, ID)
        update <- data.frame(
          ID = ID,
          paths = abs(rv$updating$paths),
          assemble_lock = 0L,
          length = summ$length, scaffolds = summ$scaffolds,
          assemble_notes = new_notes
        )
        dplyr::tbl(session$userData$con, "assemble") |>
          dplyr::rows_update(update, by = "ID", copy = T, in_place = T,
                             unmatched = "ignore")
      }
      rv$data <- rv$data |> dplyr::rows_update(update, by = "ID")
      rv$updating <- rv$data |> dplyr::filter(ID == !!ID)
      trigger("coverage_modal")
      mp_toast(if (isTRUE(rv$asmb_join_eligible)) {
        paste0("Scaffold deleted. The sample is unlocked and its ", mp_n(n_remaining, "contig"), " are back in use.")
      } else {
        paste0("Consensus deleted. The sample is unlocked and ", mp_n(n_remaining, "path"), " restored.")
      }, type = "message")
    })

    # Build resolved assembly from per-block decisions ----
    observeEvent(input$build_resolved, {
      if (locked()) {
        mp_alert(title = "This sample is locked", text = MP_LOCK_DEF("assemble"),
                 type = "warning")
        req(F)
      }
      aln_mat <- rv$alignment$aln_mat
      labs <- rownames(aln_mat)
      base_row <- match(rv$base_label %||% labs[1], labs)
      if (is.na(base_row)) base_row <- 1L
      cf <- rv$alignment$conflicts
      # Unset conflict blocks default to N-masking (safe, explicit) rather than
      # silently inheriting the base path's bases.
      decisions <- lapply(seq_len(nrow(cf)), function(i) {
        rv$decisions[[as.character(i)]] %||% list(mode = "nmask")
      })
      res <- build_resolved_sequence(
        aln_mat, cf, decisions, base_row = base_row,
        support = rv$alignment$correct_aligned
      )
      req(nzchar(res$seq))

      # Reconstruct per-base coverage from MSA-aligned vectors. For synthesized
      # bases (IUPAC/N, src_row = NA) use the mean across paths at that column.
      dl <- rv$alignment$depth_aligned
      el <- rv$alignment$error_aligned
      gl <- rv$alignment$gc_aligned
      pull <- function(vlist, col, row) {
        if (!is.na(row)) {
          v <- vlist[[labs[row]]]
          if (!is.null(v) && col <= length(v) && is.finite(v[col])) return(v[col])
        }
        vals <- vapply(vlist, function(v) {
          if (!is.null(v) && col <= length(v)) v[col] else NA_real_
        }, numeric(1))
        if (any(is.finite(vals))) mean(vals[is.finite(vals)]) else NA_real_
      }
      mp <- res$map
      depth_vec <- mapply(function(c, r) pull(dl, c, r), mp$aln_col, mp$src_row)
      err_vec   <- mapply(function(c, r) pull(el, c, r), mp$aln_col, mp$src_row)
      gc_vec    <- mapply(function(c, r) pull(gl, c, r), mp$aln_col, mp$src_row)

      modes <- vapply(decisions, function(d) d$mode %||% "base", character(1))
      note <- paste0("multi-path resolved per-block (",
                     paste(sort(unique(modes[modes != "base"])), collapse = "/"), ")")
      # Warn if the result contains ambiguous bases (IUPAC codes or Ns), which
      # can break downstream annotation (MITOS does not handle them well).
      if (any(c("iupac", "nmask") %in% modes) || count_ambiguities(res$seq) > 0) {
        note <- paste0(
          note,
          " WARNING: contains ambiguous bases (IUPAC/N) - may cause problems in ",
          "annotation; MITOS does not handle ambiguous base calls well."
        )
        mp_alert(
          title = "Ambiguous bases added",
          text = paste(
            "This resolved assembly contains ambiguous bases (IUPAC codes or Ns).",
            "These can cause problems during annotation - MITOS2 in particular does",
            "not handle ambiguous base calls well. A warning has been added to the",
            "assembly notes."
          ),
          type = "warning"
        )
      }
      # Inherit a BLAST hit from the contributing paths (prompt if >1 distinct),
      # then confirm topology (inherited from the same paths) before writing.
      cand_paths <- rv$focal_assembly$path[rv$focal_assembly$path > 0]
      resolve_topology_then(cand_paths, function(topology) {
        resolve_blast_then(cand_paths, function(blast_row) {
          persist_path0(res$seq, depth_vec, gc_vec, err_vec, note, blast_row, topology)
        })
      })
    })


    # Trim Consensus ----
    # Ask for confirmation first - "Trim Consensus" is destructive/ambiguous.
    observeEvent(input$trim_consensus, {
      if (locked()) {
        mp_alert(title = "This sample is locked", text = MP_LOCK_DEF("assemble"),
                 type = "warning")
        req(F)
      }
      mp_confirm(
        id = ns("trim_confirm"),
        title = "Trim to consensus",
        text = paste(
          "This keeps ONLY the single longest region where all selected paths agree and",
          "discards everything outside it (including the conflicting ends), saving the",
          "result as a new trimmed consensus. The original paths are kept but ignored and the",
          "sample is locked. Best used only when the disagreements are at the edges."
        ),
        action_label = "Trim to consensus",
        danger = TRUE
      )
    })

    observeEvent(input$trim_confirm, {
      req(isTRUE(input$trim_confirm))

      sel <- selected()
      # Inherit a BLAST hit from the selected paths (prompt if >1 distinct),
      # then write everything. Deferred so a cancelled picker writes nothing.
      finalize_trim <- function(blast_row, topology = "linear") {
        bl <- blast_cols(blast_row)
        out_dir <- file.path(
          session$userData$dir_out,
          rv$updating$ID,
          "assemble",
          rv$updating$assemble_opts
        )
        cov_csv <- file.path(
          out_dir,
          paste0(rv$updating$ID, "_assembly_",
                 rv$focal_assembly$path[sel[1]], "_coverageStats.csv")
        )
        # Checked before anything is written, so a missing output cannot leave a
        # half-written Path 0 behind.
        req(require_assemble_output(out_dir), require_assemble_output(cov_csv))

      # Make new assembly
      trimmed <- purrr::map2_chr(rv$alignment$consStart, rv$alignment$consEnd, ~ {
        Biostrings::subseq(rv$alignment$seqs[1], .x, .y) |> as.character()
      }) |>
        paste(collapse = "") |>
        Biostrings::DNAStringSet()
      names(trimmed) <- paste(
        rv$updating$ID,
        0, 0,
        sep = "."
      ) |> paste(topology)
      Biostrings::writeXStringSet(
        trimmed,
        file.path(out_dir, paste0(rv$updating$ID, "_assembly_0.fasta"))
      )

      # Updated coverage stats file
      coverage <- read.csv(cov_csv)

      start_offset <- (stringr::str_extract(as.character(rv$alignment$seqs[1]), "^-+") |> nchar()) %|NA|% 0

      coverage <- purrr::map2_dfr(rv$alignment$consStart, rv$alignment$consEnd, ~ {
        coverage[(.x + start_offset):(.y + start_offset), ]
      }) |>
        dplyr::mutate(
          Position = dplyr::row_number(),
          SeqId = stringr::str_replace(SeqId, "[0-9]+\\.[0-9]+$", "0.0")
        )

      readr::write_csv(
        coverage,
        file.path(out_dir, paste0(rv$updating$ID, "_assembly_0_coverageStats.csv")),
        quote = "none", na = ""
      )

      ## Update assemblies table ----
      DBI::dbExecute(
        session$userData$con,
        stringr::str_glue("UPDATE assemblies SET ignore = 1 WHERE ID = '{rv$updating$ID}';")
      )
      trimmed_assembly <- data.frame(
        ID = rv$updating$ID,
        path = 0,
        scaffold = 0,
        topology = topology,
        length = trimmed@ranges@width,
        length_raw = trimmed@ranges@width,
        sequence = unname(as.character(trimmed)),
        depth = paste(coverage$Depth, collapse = " "),
        gc = paste(coverage$GC, collapse = " "),
        errors = paste(coverage$ErrorRate, collapse = " "),
        ignore = 0,
        edited = 1,
        time_stamp = as.numeric(Sys.time())
      )
      trimmed_assembly$contig_hash <- contig_hashes(trimmed_assembly$sequence)
      if (!is.null(bl)) trimmed_assembly <- cbind(trimmed_assembly, bl)
      dplyr::tbl(session$userData$con, "assemblies") |>
        dplyr::rows_upsert(
          trimmed_assembly,
          by = c("ID", "path", "scaffold"),
          copy = T,
          in_place = T
        )

      update <- data.frame(
        ID = rv$updating$ID,
        paths = -abs(rv$updating$paths),
        assemble_lock = 1,
        topology = topology,
        assemble_notes = compose_edit_notes(
          "multi-path getOrganelle output trimmed for consensus"
        )
      )
      if (!is.null(bl)) update <- cbind(update, bl)
      rv$data <- rv$data |>
        dplyr::rows_update(
          update,
          by = "ID"
        )
      dplyr::tbl(session$userData$con, "assemble") |>
        dplyr::rows_update(
          update,
          by = "ID",
          copy = T,
          in_place = T,
          unmatched = "ignore"
        )
      sync_consensus_annotate(rv$updating$ID, trimmed@ranges@width, topology)
      cancelled <- cancel_queued(rv$updating$ID)

      rv$updating <- rv$data |>
        dplyr::filter(ID == !!rv$updating$ID)

      trigger("coverage_modal")
      mp_toast(paste0("Trimmed consensus saved. The sample is now locked.", cancelled),
               type = "message")
      } # end finalize_trim

      cand_paths <- rv$focal_assembly$path[sel]
      resolve_topology_then(cand_paths, function(topology) {
        resolve_blast_then(cand_paths, function(blast_row) {
          finalize_trim(blast_row, topology)
        })
      })
    })
  })
}
