#' Server side of the "Compare and pick" window, shared by Assemble and Annotate
#'
#' Call inside a module server. Returns `open(id, taxon)`, which shows the window.
#'
#' @param rv the module's reactiveValues
#' @param annotated TRUE in Annotate: annotation columns and picking on a locked sample
#' @param on_change the module's own table refresh, run after a pick
#'
#' @noRd
auto_compare_server <- function(input, output, session, rv, annotated = FALSE, on_change) {
  ns <- session$ns
  auto_x_open <- reactiveVal(0L)
  # Annotate: a method left out of annotation is not listed
  files_on_disk_server("auto_files", reactive(rv$auto_id), hide = reactive(if (annotated) {
    m <- auto_sample_members(session$userData$con, req(rv$auto_id))
    m$set[m$block %in% auto_left_out(session$userData$con, rv$auto_id)]
  } else character(0)))
  auto_ga <- new.env(parent = emptyenv())
  open <- function(id, taxon) {
    rm(list = ls(auto_ga), envir = auto_ga)
    rv$auto_id <- id
    rv$auto_taxon <- taxon
    shape <- auto_shape_get(session$userData$con, rv$auto_id)
    auto_x_open(auto_x_open() + 1L)
    rv$auto_cmp <- auto_candidates_summary(session$userData$con, rv$auto_id, shape, annotated = annotated)
    if (!annotated) {
      rv$auto_keep <- c(auto_keep_state(session$userData$con, rv$auto_id),
                        list(cleared = identical(session$userData$keep_cleared, id)))
    }
    auto_compare_modal(rv$auto_cmp, rv$auto_id, shape, taxon = taxon, annotated = annotated)
  }
  output$auto_cmp_tbl <- reactable::renderReactable(
    auto_compare_table(req(rv$auto_cmp), annotated = annotated, keep = if (!annotated) rv$auto_keep)
  )
  if (!annotated) {
    output$auto_keep_ui <- renderUI(auto_keep_ui(ns, req(rv$auto_keep)))
    observeEvent(input$auto_keep_save, {
      con <- session$userData$con
      blocks <- as.integer(strsplit(input$auto_keep_save, ",", fixed = TRUE)[[1]])
      ok <- tryCatch({
        auto_set_keep(con, rv$auto_id, blocks)
        TRUE
      }, error = function(e) {
        mp_alert("Not saved", conditionMessage(e), type = "error")
        FALSE
      })
      req(ok)
      session$userData$keep_cleared <- NULL
      rv$auto_keep <- auto_keep_state(con, rv$auto_id)
    })
    # One method's result in the assembly details window; closing it comes back here
    init("reopen_compare")
    on("reopen_compare", open(rv$auto_id, rv$auto_taxon))
    observeEvent(input$auto_details, {
      b <- as.integer(input$auto_details)
      set <- auto_details_set(session$userData$con, rv$auto_id, b)
      i <- match(set, rv$auto_cmp$set)
      req(!is.na(i), rv$auto_cmp$has_contigs[i], !isTRUE(rv$auto_keep$locked))
      row <- rv$data[rv$data$ID == rv$auto_id, , drop = FALSE]
      req(nrow(row) == 1L)
      row$assemble_opts <- set
      rv$details_method <- list(block = b, name = opts_shown(set, rv$auto_cmp$assembler[i]))
      rv$updating <- row
      session$userData$compare_return <- TRUE
      trigger("coverage_modal")
    })
  }
  observeEvent(input$auto_shape, ignoreInit = T, {
    con <- session$userData$con
    req(rv$auto_id, input$auto_shape != auto_shape_get(con, rv$auto_id))
    auto_shape_set(con, auto_sample_set(con, rv$auto_id), input$auto_shape)
    if (!annotated) rv$assemble_opts <- dplyr::tbl(con, "assemble_opts") |> dplyr::collect()
    rv$auto_cmp <- auto_candidates_summary(con, rv$auto_id, input$auto_shape, annotated = annotated)
  })
  output$auto_cmp_detail <- renderUI({
    auto_x_open()
    s <- req(rv$auto_cmp)
    auto_ref_ui(ns, attr(s, "units"), s, genes = annotated && any(s$annot_status %in% "done"))
  })
  output$auto_cross <- renderUI({
    auto_x_open()
    s <- req(rv$auto_cmp)
    auto_cross_ui(ns, attr(s, "units"), s, genes = annotated && any(s$annot_status %in% "done"))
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
      uiOutput(ns("auto_ref_link"), style = "margin-bottom: 15px;")
    )
  })
  output$auto_ref_link <- renderUI(auto_ref_link(req(auto_r_acc())))
  auto_r_version <- 0L
  observe({
    sh <- auto_r_shown()
    acc <- req(auto_r_acc())
    auto_r_version <<- auto_r_version + 1L
    p <- tryCatch(auto_ref_payload(session$userData$con, rv$auto_id, sh, acc, auto_r_version, annotated), error = function(e) NULL)
    req(p)
    p$id <- ns("auto_ref_canvas")
    session$sendCustomMessage("mpcross", p)
  })
  output$auto_r_note <- renderUI({
    if (!nrow(auto_r_shown())) p(class = "text-muted", "Switch on at least one result.")
    else if (!length(auto_r_refs())) p(class = "text-muted", "No saved alignment for the results shown.")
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
    tryCatch(auto_cross_payload(session$userData$con, rv$auto_id, sh, version = auto_x_version, annotated = annotated),
             error = function(e) NULL)
  })
  observe({
    p <- req(auto_x_pay())
    p$diffs <- NULL
    p$id <- ns("auto_cross_canvas")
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
    req(!is.na(i), rv$auto_cmp$status[i] == "ok", !annotated || rv$auto_cmp$annot_status[i] %in% "done")
    rv$auto_use_set <- rv$auto_cmp$set[i]
    rv$auto_use_shown <- opts_shown(rv$auto_use_set, rv$auto_cmp$assembler[i])
    mp_confirm("auto_use_confirm", title = "Select this method",
               text = paste0("Keep the result of '", rv$auto_use_shown, "' for ", rv$auto_id,
                             if (annotated) "? The other results and their annotations are removed. You can undo this."
                             else "? Other results are archived, can be restored in the sample's assembly details window."),
               action_label = "Select this method")
  })
  observeEvent(input$auto_use_confirm, {
    req(isTRUE(input$auto_use_confirm))
    warn <- NULL
    ok <- tryCatch(withCallingHandlers(
      auto_pick_candidate(session$userData$con, session$userData$dir_out, rv$auto_id, rv$auto_use_set,
                          allow_locked = annotated),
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
    on_change()
    if (is.null(warn)) {
      mp_toast(paste0(rv$auto_id, " now uses '", rv$auto_use_shown, "'."), type = "success")
    } else {
      mp_alert("Picked, with a problem", warn, type = "warning")
    }
  })
  if (annotated) {
    auto_gt <- reactive({
      t <- auto_gene_table_data(session$userData$con, rv$auto_id, req(rv$auto_cmp))
      t$oid <- paste0("auto_ga_", seq_len(nrow(t)))
      t
    })
    output$auto_gt_ctrl <- renderUI(auto_gene_controls(ns, nrow(auto_gt())))
    output$auto_gt_tbl <- reactable::renderReactable({
      t <- auto_gt()
      s <- rv$auto_cmp
      show_all <- identical(input$auto_gt_mode, "all")
      types <- if (is.null(input$auto_gt_mode)) c("PCG", "rRNA", "tRNA") else input$auto_gt_types
      t <- t[(show_all | t$differs) & t$type %in% types, , drop = FALSE]
      auto_gene_reactable(t, stats::setNames(opts_shown(s$set, s$assembler), s$set),
                          empty = if (show_all) "No genes of the types chosen." else "No differences between the methods.",
                          ns = ns)
    })
    # Gene alignments: built when a gene row is first opened, kept by sample and gene in auto_ga
    observe({
      req(input$auto_gt_mode)
      t <- auto_gt()
      s <- rv$auto_cmp
      id <- rv$auto_id
      done <- s$annot_status %in% "done"
      shown <- stats::setNames(opts_shown(s$set, s$assembler), s$set)[done]
      for (i in which(t$type %in% c("PCG", "rRNA"))) local({
        g <- t$gene[i]
        ty <- t$type[i]
        det <- t$detail[[i]]
        oid <- t$oid[i]
        output[[oid]] <- renderUI({
          key <- auto_ga_key(id, g, det)
          if (is.null(auto_ga[[key]])) {
            auto_ga[[key]] <- tryCatch({
              sq <- auto_gene_seqs(session$userData$con, id, g, ty, det, shown)
              list(seqs = sq, res = if (length(sq$methods)) auto_gene_align(sq))
            }, error = function(e) list(err = conditionMessage(e)))
          }
          a <- auto_ga[[key]]
          if (!is.null(a$err)) return(p(class = "text-muted", paste("Alignment not available:", a$err)))
          if (is.null(a$res)) return(p(class = "text-muted", paste("No sequence could be read for this gene:",
                                                                   paste(a$seqs$skipped, collapse = ", "))))
          auto_gene_align_ui(a$res, a$seqs, ns(paste0(oid, "_msa")))
        })
      })
    })
    observeEvent(input$auto_undo, {
      con <- session$userData$con
      req(input$auto_undo %in% auto_undo_ids(con, locked = TRUE))
      rv$auto_undo_id <- input$auto_undo
      touched <- auto_pick_touched(con, rv$auto_undo_id)
      mp_confirm("auto_undo_confirm", title = "Undo the pick", danger = touched,
                 text = auto_undo_text(rv$auto_undo_id, touched), action_label = "Undo the pick")
    })
    observeEvent(input$auto_undo_confirm, {
      req(isTRUE(input$auto_undo_confirm))
      ok <- tryCatch(auto_unpick(session$userData$con, rv$auto_undo_id, allow_locked = TRUE), error = function(e) {
        mp_alert("Not undone", conditionMessage(e), type = "error")
        FALSE
      })
      req(isTRUE(ok))
      on_change()
      mp_toast(paste0(rv$auto_undo_id, " is back to its multi-method results."), type = "success")
    })
  }
  open
}

# Confirm text for bringing back the results of a picked sample
auto_undo_text <- function(id, touched) {
  paste0("Bring back all multi-method results of ", id, " to compare and pick again?",
         if (touched) paste(" This sample was changed after the pick. Everything done to it since",
                            "(assembly edits, annotation, curation, and export records) will be lost."))
}
