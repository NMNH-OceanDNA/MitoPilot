#' run_pipeline Server Functions
#'
#' @noRd

# Canonical workflow order (WF1 then WF2, plus userAsmb), by leaf process name.
# Used ONLY to render the progress board in workflow order; process identity is
# keyed by frame POSITION (see progress_update), never by this list.
MITOPILOT_PROCESS_ORDER <- c(
  # WF1 (Assemble)
  "redo_db", "preprocess", "assemble", "assemble_auto_GetOrganelle", "assemble_auto_MitoFinder",
  "assemble_auto_MitoZ", "record_assembly",
  "coverage", "coverage_userAsmb", "record_summary",
  "blast_genbank", "write_search_rows", "blast_ref_fetch", "write_ref_rows", "blast_ref_stamp",
  "auto_checks", "write_auto_checks", "auto_cross", "write_auto_cross",
  "scaffold_join", "write_scaffold_mappings",
  # WF2 (Annotate)
  "annotate", "curate", "validate", "write_curated_result", "orf",
  "blast_ref_align", "auto_checks_annotated", "write_auto_checks_annotated",
  "auto_cross_annotated", "write_auto_cross_annotated", "write_failed_units"
)

# Resolve a Nextflow board token to its canonical leaf-process name, or NA when it
# can't be resolved unambiguously. Nextflow shrinks the name column when a long
# task tag widens a row, so a name may arrive full ("WF2:ANNOTATE:annotate"),
# truncated ("WF2...semble"), or collapsed to 1-2 chars ("WF2...te", ambiguous
# between annotate/curate/validate). Only used for best-effort render ordering;
# NA => keep frame position. Never used for row identity.
resolve_process_name <- function(token) {
  k <- sub("^.*:", "", token)                        # drop path prefix to last ':'
  stripped <- sub("^.*(\u2026|\\.\\.\\.)", "", k)     # drop leading ellipsis truncation
  if (nchar(stripped) < 3) return(NA_character_)
  # An untruncated name is exact, even when another name ends with it
  if (k == stripped && k %in% MITOPILOT_PROCESS_ORDER) return(k)
  hits <- MITOPILOT_PROCESS_ORDER[endsWith(MITOPILOT_PROCESS_ORDER, stripped)]
  if (length(hits) == 1) hits else NA_character_
}

# Render a position-keyed board (ordered list of list(line=, name=)) into workflow
# order: resolved names sort by MITOPILOT_PROCESS_ORDER; unresolved rows keep their
# frame (registration) position, which for our pipelines already equals workflow
# order. Returns the display lines.
render_progress_board <- function(board) {
  if (!length(board)) return(character(0))
  nm  <- vapply(board, function(x) x$name %||% NA_character_, character(1))
  ord <- match(nm, MITOPILOT_PROCESS_ORDER)
  na  <- is.na(ord)
  ord[na] <- length(MITOPILOT_PROCESS_ORDER) + which(na)  # preserve position order
  vapply(board[order(ord)], function(x) x$line, character(1))
}

# Seconds a stopped run gets to shut down and write its end-of-run results
NF_STOP_GRACE <- 30

# Ask Nextflow to shut down; returns when to kill it, or NULL if it had already ended
stop_nextflow <- function(p) {
  if (isTRUE(p$signal(tools::SIGTERM))) Sys.time() + NF_STOP_GRACE
}

# Kill a run still alive after its grace
kill_overdue <- function(p, deadline) {
  if (!is.null(deadline) && Sys.time() > deadline) p$kill()
}

pipeline_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    nf_cmd <- reactiveVal()
    process <- reactiveVal()
    stop_by <- NULL # when a run being stopped is killed
    job_submitting <- reactiveVal(FALSE)

    # One name per run for its command, script, and logs (set when the run modal opens)
    run_base <- reactiveVal()
    run_log <- NULL   # Nextflow log of the in-app run in progress

    # Headless submission state (set when the run modal opens in headless mode)
    headless_nf <- reactiveVal()     # full "nextflow ..." command string
    headless_exec <- reactiveVal()   # scheduler executor from .config
    headless_queue <- reactiveVal()  # queue from .config

    headless_work_dir <- function() normalizePath(dirname(getOption("MitoPilot.db") %||% "."))
    headless_log_file <- function() {
      file.path(run_dir(headless_work_dir(), "logs"), paste0(run_base(), ".log"))
    }

    make_nf_cmd <- function() {
      cmd <- nextflow_cmd(session$userData$mode, base = run_base())
      if (isFALSE(input$resume)) cmd <- stringr::str_remove(cmd, "-resume")
      cmd
    }

    # TRUE (after an error alert) when an Assemble run is queued with a MitoZ set lacking a group
    mitoz_blocked <- function() {
      if (!identical(session$userData$mode, "Assemble")) return(FALSE)
      bad <- mitoz_missing_clade(session$userData$con)
      if (!length(bad)) return(FALSE)
      mp_alert(
        title = "Cannot start",
        text = paste0("Pick an animal group for MitoZ in: ", paste(bad, collapse = ", ")),
        type = "error"
      )
      TRUE
    }

    # New base when this one's Nextflow log already exists (a second launch
    # from the same modal); returns the run's Nextflow log path
    claim_run_base <- function(in_app = FALSE) {
      wd <- normalizePath(dirname(getOption("MitoPilot.db") %||% "."))
      log_path <- function() file.path(run_dir(wd, "nextflow"), paste0(run_base(), ".nextflow.log"))
      job <- file.path(run_dir(wd, "jobs"), paste0(run_base(), ".sh"))
      if (file.exists(log_path()) || (in_app && file.exists(job))) {
        run_base(run_basename(session$userData$mode))
        nf_cmd(make_nf_cmd())
      }
      log_path()
    }

    # Write the run's report (never breaks the app), then check for new reports
    end_run <- function(p, how = NULL, notify = TRUE) {
      force(how)
      base <- NULL
      tryCatch({
        if (p$is_alive()) {
          p$kill()
          p$wait(2000)
        }
        if (!is.null(run_log) && file.exists(run_log)) {
          wd <- normalizePath(dirname(getOption("MitoPilot.db") %||% "."))
          r <- run_report(wd, run_log, exit_status = p$get_exit_status(), how = how)
          write_run_report(wd, r)
          base <- r$meta$base
        }
      }, error = function(e) message("Run report not written: ", conditionMessage(e)))
      run_log <<- NULL
      session$userData$run_live_log <- NULL
      if (notify && is.function(session$userData$run_reports_check)) {
        tryCatch(session$userData$run_reports_check(base), error = function(e) NULL)
      }
    }

    session$onSessionEnded(function() {
      p <- isolate(process())
      if (!is.null(p) && p$is_alive()) end_run(p, "stopped", notify = FALSE)
    })

    # Sync the editable script with the -resume toggle. Swap just the nextflow
    # command line so the user's other edits are preserved; full rebuild only if
    # that line is missing (e.g. first call or user removed it).
    refresh_headless_script <- function() {
      old_nfc <- headless_nf()
      new_nfc <- paste(c("nextflow", nf_cmd()), collapse = " ")
      headless_nf(new_nfc)
      current <- input$submit_script
      if (!is.null(current) && nzchar(current) &&
          !is.null(old_nfc) && grepl(old_nfc, current, fixed = TRUE)) {
        updated <- sub(old_nfc, new_nfc, current, fixed = TRUE)
      } else {
        updated <- paste(build_submit_script(
          headless_work_dir(), headless_exec(), headless_queue(),
          new_nfc, run_base(), headless_log_file()
        ), collapse = "\n")
      }
      shiny::updateTextAreaInput(session, "submit_script", value = updated)
    }

    on("run_modal", {
      job_submitting(FALSE)
      # Generate Nextflow params ----
      run_base(run_basename(session$userData$mode))
      nf_cmd(make_nf_cmd())

      # Count what the run will update: samples in Assemble, one row per
      # sequence (path/scaffold unit) in Annotate.
      unit_label <- "samples"
      unit_noun <- "sample"
      searched <- character(0)
      if (session$userData$mode == "Assemble") {
        samples <- dplyr::tbl(session$userData$con, "assemble") |>
          # join_switch = 1 is a join-only redo: WF1 admits it on its own
          # (assemble_workflow.nf), so the launch gate has to as well or the
          # modal reports "nothing to update" and refuses to start the run.
          dplyr::filter(assemble_switch %in% c(1, 4) |
                          (join_switch == 1 & assemble_lock == 0)) |>
          dplyr::pull(ID)
        searched <- assemble_search_queued_ids(session$userData$con)
        samples <- union(samples, searched)
      }
      if (session$userData$mode == "Annotate") {
        unit_label <- "assemblies"
        unit_noun <- "contig"
        samples <- annotate_queued_ids(session$userData$con)
      }
      if (length(samples) == 0) {
        why_txt <- if (session$userData$mode == "Assemble") {
          "No samples are queued. Locked or already-successful samples are skipped. Unlock a sample, or set its state to Ready to run, then press Update."
        } else {
          "No contigs are queued. A contig needs its sample locked in Assemble and its own state set to Ready to run. Lock the sample, or set the contig's state to Ready to run, then press Update."
        }
        modalDialog(
          title = stringr::str_glue("{session$userData$mode}: nothing to update"),
          size = "l",
          p(why_txt),
          tags$details(
            tags$summary("Show Nextflow command"),
            div(class = "code-block", paste(c("nextflow", nf_cmd()), collapse = " "))
          ),
          footer = tagList(actionButton(ns("close"), "Close"))
        ) |> showModal()
        req(F)
      }

      # Headless: prepare an editable submission script for the modal
      headless <- isTRUE(getOption("MitoPilot.headless"))
      headless_ui <- NULL
      if (headless) {
        wd <- headless_work_dir()
        cfg <- read_config_executor(file.path(wd, ".config"))
        headless_exec(cfg$executor)
        headless_queue(cfg$queue)
        nfc <- paste(c("nextflow", nf_cmd()), collapse = " ")
        headless_nf(nfc)
        script_init <- paste(
          build_submit_script(wd, cfg$executor, cfg$queue, nfc,
                              run_base(), headless_log_file()),
          collapse = "\n"
        )
        headless_ui <- div(
          h5("Cluster submission script (edit as needed, then submit):"),
          shiny::textAreaInput(ns("submit_script"), label = NULL,
                               value = script_init, width = "100%", height = "320px")
        )
      }

      modalDialog(
        title = div(
          style = "display: flex; justify-content: space-between; align-items: center; height: 42px;",
          span(
            stringr::str_glue(
              "{session$userData$mode}: updating {mp_n(length(samples), unit_noun)}"
            )
          ),
          span(id = ns("gears"), class = "gears paused")
        ),
        if (length(intersect(samples, searched))) p(search_count_line(samples, searched)),
        div(
          style = "display: flex; justify-content: space-between; align-items: left;",
          shinyWidgets::prettyCheckbox(
            ns("resume"),
            label = "Resume previous run?",
            status = "primary",
            inline = TRUE,
            value = TRUE
          )
        ),
        size = "l",
        if (!headless) h5("Nextflow command"),
        if (!headless) div(style = "display: flex; justify-content: space-between; align-items: left;", class = "code-block", textOutput(ns(
          "nf_code_block"
        ))),
        headless_ui,
        div(
          id = ns("progress_div"),
          h5("Progress"),
          div(
            id = ns("progress_div_text"),
            style = "max-height: 300px; overflow-y: auto;",
            class = "code-block",
            textOutput(ns("progress_header")),
            textOutput(ns("progress_executor")),
            textOutput(ns("progress_process")),
            textOutput(ns("progress_footer"))
          )
        ) |> shinyjs::hidden(),
        footer = tagList(
          actionButton(ns("stop"), "Stop / Interrupt") |> shinyjs::hidden(),
          actionButton(ns("close"), "Close"),
          uiOutput(ns("start_button_ui"), inline = TRUE)
        )
      ) |> showModal()
    })

    output$start_button_ui <- renderUI({
      # Headless: never run Nextflow from the app; edit + submit a job script.
      if (isTRUE(getOption("MitoPilot.headless"))) {
        cmd <- submit_command(headless_exec())
        submit_btn <- if (is.null(cmd)) {
          shinyjs::disabled(actionButton(ns("submit_headless"), "Submit to Cluster", class = "btn-primary"))
        } else {
          actionButton(ns("submit_headless"),
                       paste0("Submit to Cluster (", cmd, ")"), class = "btn-primary")
        }
        return(tagList(
          actionButton(ns("save_script"), "Save Script Only", class = "btn-default"),
          submit_btn
        ))
      }

      is_hydra_cluster <- FALSE
      is_sedna_cluster <- FALSE

      # Use a try block to gracefully handle errors if the command fails
      motd_output <- try(system2("cat",
                                 "/etc/hosts",
                                 stdout = TRUE,
                                 stderr = FALSE),
                         silent = TRUE)

      if (!inherits(motd_output, "try-error") &&
          any(grepl("hydra", motd_output, ignore.case = TRUE))) {
        is_hydra_cluster <- TRUE
      } else if (!inherits(motd_output, "try-error") &&
                 any(grepl("sedna", motd_output, ignore.case = TRUE))) {
        is_sedna_cluster <- TRUE
      }

      if (is_hydra_cluster || is_sedna_cluster) {
        # Recommended launch path on a detected cluster is submitting a job.
        tagList(
          actionButton(ns("start"), "Run from App", class = "btn-default"),
          actionButton(ns("submit_job"), "Submit as Job", class = "btn-primary")
        )
      } else {
        # No cluster: running from the app is the only, recommended path.
        actionButton(ns("start"), "Run from App", class = "btn-primary")
      }
    })

    # Render nextflow command
    output$nf_code_block <- shiny::renderText({
      paste(c("nextflow", nf_cmd()), collapse = " ")
    })

    # Toggle "-resume" Nextflow option
    observeEvent(input$resume, {
      nf_cmd(make_nf_cmd())
      output$nf_code_block <- shiny::renderText({
        paste(c("nextflow", nf_cmd()), collapse = " ")
      })
      # Headless: keep the editable script in sync with the -resume toggle
      if (isTRUE(getOption("MitoPilot.headless")) && !is.null(run_base())) {
        refresh_headless_script()
      }
    })

    # The logic for starting the process is moved into its own function.
    start_nf_process <- function() {
      prog_header(NULL)
      prog_executor(NULL)
      prog_pos(0L)
      prog_frame_open(FALSE)
      prog_board(list())
      prog_footer(NULL)
      shinyjs::hide("start_button_ui") # Hide the container with the start buttons
      stop_by <<- NULL
      updateActionButton(session, "stop", label = "Stop / Interrupt")
      shinyjs::enable("stop")
      shinyjs::show("stop")
      shinyjs::removeClass("gears", "paused")
      shinyjs::show("progress_div")

      if (!is.null(process()) && process()$is_alive()) {
        process()$kill()
      }

      wd <- normalizePath(dirname(getOption("MitoPilot.db") %||% "."))
      nat <- read_config_executor(file.path(wd, ".config"))$native_activate
      nat_env <- if (!is.null(nat)) native_env(nat) else character()

      # Pin the Nextflow engine to a MitoPilot-compatible version for this run.
      nxf_pin <- if (length(nat_env)) native_nf_pin(nat_env) else nf_pin_version()

      run_log <<- claim_run_base(in_app = TRUE)
      session$userData$run_live_log <- run_log

      p <- processx::process$new(
        "nextflow",
        args = c(nf_cmd(), "-ansi-log"),
        stdout = "|",
        stderr = "|",
        env = c(
          "current",
          nat_env,
          if (!is.na(nxf_pin)) c(NXF_VER = nxf_pin),
          NXF_ANSI_SUMMARY = TRUE,
          # Keep Nextflow's ANSI log from truncating process names; stable, full
          # names keep the progress parser's per-process keys consistent.
          COLUMNS = 500,
          SGE = "/cm/shared/apps/uge/8.8.1/age",
          SGE_ARCH = "lx-amd64",
          SGE_CELL = "age",
          SGE_ROOT = "/cm/shared/apps/uge/8.8.1"
        ),
        wd = wd
      )
      process(p)
    }

    # The "Start Nextflow" button calls the shared function.
    observeEvent(input$start, {
      if (mitoz_blocked()) return()
      start_nf_process()
    })

    # Headless: write the (edited) script + remember its resource block for reuse
    write_headless_script <- function() {
      work_dir <- headless_work_dir()
      base <- run_base()
      full_nf_cmd <- headless_nf()
      log_file_path <- headless_log_file()
      script_path <- file.path(run_dir(work_dir, "jobs"), paste0(base, ".sh"))
      dir.create(dirname(script_path), recursive = TRUE, showWarnings = FALSE)
      dir.create(dirname(log_file_path), recursive = TRUE, showWarnings = FALSE)
      text <- input$submit_script %||% ""
      writeLines(strsplit(text, "\n", fixed = TRUE)[[1]], script_path)
      save_submit_template(text, work_dir, full_nf_cmd, base, log_file_path)
      script_path
    }

    # Headless: write the script only (user submits it manually)
    observeEvent(input$save_script, {
      if (mitoz_blocked()) return()
      tryCatch({
        script_path <- write_headless_script()
        mp_alert(
          title = "Submission script saved",
          text = paste0(
            "Wrote .runs/jobs/", basename(script_path), " in your project directory and ",
            "saved your resource settings for next time. Submit it yourself ",
            "(e.g. sbatch / qsub / bsub) from the project directory."
          ),
          type = "success"
        )
        removeModal()
      }, error = function(e) {
        mp_alert(title = "Submission script failed to save", text = e$message, type = "error")
      })
    })

    # Headless: write the script, remember it, and submit to the scheduler
    observeEvent(input$submit_headless, {
      if (mitoz_blocked()) return()
      tryCatch({
        script_path <- write_headless_script()
        res <- run_submit(script_path, headless_exec(), headless_work_dir())
        if (!isTRUE(res$success)) {
          stop(res$output)
        }
        mp_alert(
          title = "Job submitted",
          text = paste0(res$command, ": ", res$output,
                        "\nLog: .runs/logs/", basename(headless_log_file())),
          type = "success"
        )
        removeModal()
      }, error = function(e) {
        mp_alert(title = "Job submission failed", text = e$message, type = "error")
      })
    })

    # create Hydra job script and submit
    observeEvent(input$submit_job, {
      if (mitoz_blocked()) return()
      req(!job_submitting())
      job_submitting(TRUE)
      shinyjs::disable(ns("submit_job"))
      claim_run_base()

      # Let the user know submission is underway. The qsub/sbatch call below
      # blocks the R thread, so defer it to the next event-loop tick to let
      # this message render first.
      mp_toast("Submitting job to the scheduler - this can take a moment.", type = "message", duration = 4)

      later::later(function() {
       shiny::withReactiveDomain(session, {
      is_hydra_cluster <- FALSE
      is_sedna_cluster <- FALSE

      # Use a try block to gracefully handle errors if the command fails
      motd_output <- try(system2("cat",
                                 "/etc/hosts",
                                 stdout = TRUE,
                                 stderr = FALSE),
                         silent = TRUE)

      if (!inherits(motd_output, "try-error") &&
          any(grepl("hydra", motd_output, ignore.case = TRUE))) {
        is_hydra_cluster <- TRUE
      } else if (!inherits(motd_output, "try-error") &&
                 any(grepl("sedna", motd_output, ignore.case = TRUE))) {
        is_sedna_cluster <- TRUE
      }

      if (is_hydra_cluster) {
        tryCatch({
          work_dir <- normalizePath(dirname(getOption("MitoPilot.db") %||% "."))
          # nf_cmd() is reactive; read it via isolate() since this deferred
          # callback runs outside a reactive context.
          full_nf_cmd <- paste(c("nextflow", shiny::isolate(nf_cmd())), collapse = " ")

          base_filename <- shiny::isolate(run_base())
          job_name <- base_filename
          log_file_path <- file.path(run_dir(work_dir, "logs"), paste0(base_filename, ".log"))
          script_path <- file.path(run_dir(work_dir, "jobs"), paste0(base_filename, ".sh"))
          dir.create(dirname(log_file_path), recursive = TRUE, showWarnings = FALSE)
          dir.create(dirname(script_path), recursive = TRUE, showWarnings = FALSE)

          script_content <- build_submit_script(work_dir, "sge", NULL, full_nf_cmd, job_name, log_file_path)

          # Write the script to the unique, timestamped file path.
          writeLines(script_content, script_path)

          # Submit the job using the new script name.
          submit_output <- system2(
            "qsub",
            args = shQuote(script_path),
            stdout = TRUE,
            stderr = TRUE
          )

          if (any(grepl("Your job", submit_output, ignore.case = TRUE))) {
            mp_alert(
              title = "Job submitted",
              text = paste0(
                submit_output,
                ". You can monitor your job on Hydra with the `qstat` command or see `",
                paste0(".runs/logs/", base_filename, ".log"),
                "` in your project directory"
              ),
              type = "success"
            )
            removeModal()
          } else {
            stop(paste(submit_output, collapse = "\n"))
          }

        }, error = function(e) {
          job_submitting(FALSE)
          shinyjs::enable(ns("submit_job"))
          mp_alert(title = "Job submission failed", text = e$message, type = "error")
        })
      } else if (is_sedna_cluster) {
        tryCatch({
          work_dir <- normalizePath(dirname(getOption("MitoPilot.db") %||% "."))
          # nf_cmd() is reactive; read it via isolate() since this deferred
          # callback runs outside a reactive context.
          full_nf_cmd <- paste(c("nextflow", shiny::isolate(nf_cmd())), collapse = " ")

          base_filename <- shiny::isolate(run_base())
          job_name <- base_filename
          log_file_path <- file.path(run_dir(work_dir, "logs"), paste0(base_filename, ".log"))
          script_path <- file.path(run_dir(work_dir, "jobs"), paste0(base_filename, ".sh"))
          dir.create(dirname(log_file_path), recursive = TRUE, showWarnings = FALSE)
          dir.create(dirname(script_path), recursive = TRUE, showWarnings = FALSE)

          script_content <- c(
            "#!/bin/sh",
            paste0("#SBATCH -J ", job_name),
            # Use the new dynamic job name
            paste0("#SBATCH -o ", log_file_path),
            # Use the new dynamic log file path
            "#SBATCH -p standard",
            "#SBATCH -c 1",
            "#SBATCH --mem=8G",
            "#SBATCH -t 24:00:00",
            "",
            'echo "---"',
            'echo + `date` job $SLURM_JOB_NAME started in $SLURM_JOB_PARTITION with jobID=$SLURM_JOBID on $SLURM_JOB_NODELIST',
            'echo "---"',
            "",
            "source ~/.bashrc",
            "mamba activate MitoPilot_deps",
            "",
            # Pin the Nextflow engine to a MitoPilot-compatible version.
            if (!is.na(nf_pin_version())) paste0("export NXF_VER=", nf_pin_version()),
            paste("cd", shQuote(work_dir, type = "sh"), "&&", full_nf_cmd),
            nf_exit_trailer()[1:2],
            "",
            'echo "---"',
            'echo = `date` job $SLURM_JOB_NAME done',
            'echo "---"',
            nf_exit_trailer()[3]
          )

          # Write the script to the unique, timestamped file path.
          writeLines(script_content, script_path)

          # Submit the job using the new script name.
          submit_output <- system2(
            "sbatch",
            args = shQuote(script_path),
            stdout = TRUE,
            stderr = TRUE
          )

          if (any(grepl("[0-9]", submit_output, ignore.case = TRUE))) {
            mp_alert(
              title = "Job submitted",
              text = paste0(
                "Job ID: ",
                submit_output,
                ". You can monitor your job on SEDNA with the `squeue` command or see `",
                paste0(".runs/logs/", base_filename, ".log"),
                "` in your project directory"
              ),
              type = "success"
            )
            removeModal()
          } else {
            stop(paste(submit_output, collapse = "\n"))
          }

        }, error = function(e) {
          job_submitting(FALSE)
          shinyjs::enable(ns("submit_job"))
          mp_alert(title = "Job submission failed", text = e$message, type = "error")
        })
      }
       })
      }, delay = 0.05)
    })


    # Monitor progress ----
    prog_header <- reactiveVal()
    prog_executor <- reactiveVal()
    # Position-keyed board: identity is the process's ORDINAL within a redraw,
    # NOT its displayed name (which Nextflow truncates unpredictably, even to 1-2
    # ambiguous chars). The counter resets at the START OF EACH FRAME: an
    # `executor` line, OR the first process line after a blank (Nextflow reprints
    # the whole board every ~200ms; BEFORE the first task submits those redraws
    # have NO executor line, so they must be delimited by the blank separator or
    # they accumulate). prog_pos carries the running ordinal across observer ticks
    # (reads can split a frame); prog_frame_open tracks whether we are mid-frame.
    # prog_board is an ordered list; element = list(line=, name=).
    prog_pos <- reactiveVal(0L)
    prog_frame_open <- reactiveVal(FALSE)
    prog_board <- reactiveVal(list())
    prog_footer <- reactiveVal()
    progress_update <- function(process_out,
                                prog_header,
                                prog_executor,
                                prog_pos,
                                prog_frame_open,
                                prog_board,
                                prog_footer) {
      process_out <- cli::ansi_strip(process_out) # clean up ansi encoded output
      n <- length(process_out)
      is_exec <- stringr::str_detect(process_out, "^executor")
      is_blank <- grepl("^\\s*$", process_out)
      keys <- stringr::str_match(process_out,
                                 "^(?<prefix>\\[.+?\\]) (?<key>WF\\S*) +(?<suffix>.*)")
      is_prog <- !is.na(keys[, 1])
      routed <- rep(FALSE, n)
      # Header = the Nextflow banner printed before the first executor/progress
      # line; captured once, before any executor line has been seen.
      if (is.null(prog_executor)) {
        stop_at <- which(is_exec | is_prog)
        hstop <- if (length(stop_at)) min(stop_at) - 1L else n
        if (hstop >= 1) {
          prog_header <- paste(na.omit(c(
            prog_header, collapse_empty_lines(process_out[seq_len(hstop)])
          )), collapse = "\n")
          routed[seq_len(hstop)] <- TRUE
        }
      }
      # Single ordered pass. A frame starts at an `executor` line OR at the first
      # progress line after a blank (pre-submit redraws have no executor line);
      # either resets the position counter. Each progress line advances the
      # counter and upserts the board AT THAT POSITION, so the same process (row i)
      # is overwritten in place every redraw regardless of how its name is
      # truncated. A blank line closes the current frame.
      for (i in seq_len(n)) {
        if (is_blank[i]) prog_frame_open <- FALSE
        if (routed[i]) next
        if (is_exec[i]) {
          prog_executor <- process_out[i]
          prog_pos <- 0L
          prog_frame_open <- TRUE
          routed[i] <- TRUE
        } else if (is_prog[i]) {
          if (!prog_frame_open) {
            prog_pos <- 0L          # first process line of a new (executor-less) frame
            prog_frame_open <- TRUE
          }
          prog_pos <- prog_pos + 1L
          nm <- resolve_process_name(keys[i, "key"])
          prev <- if (prog_pos <= length(prog_board)) prog_board[[prog_pos]] else NULL
          if (is.na(nm) && !is.null(prev)) nm <- prev$name   # sticky name
          prog_board[[prog_pos]] <- list(line = keys[i, 1], name = nm)
          routed[i] <- TRUE
        }
      }
      # Anything not header/executor/progress (warnings, completion summary) -> footer.
      rest <- collapse_empty_lines(process_out[!routed])
      if (any(nchar(rest) > 0)) {
        prog_footer <- paste(na.omit(c(prog_footer, rest)), collapse = "\n")
      }
      list(
        prog_header = prog_header,
        prog_executor = prog_executor,
        prog_pos = prog_pos,
        prog_frame_open = prog_frame_open,
        prog_board = prog_board,
        prog_footer = prog_footer
      )
    }
    apply_progress <- function(new_output) {
      if (length(new_output) == 0) return(invisible())
      update <- progress_update(
        new_output,
        prog_header(),
        prog_executor(),
        prog_pos(),
        prog_frame_open(),
        prog_board(),
        prog_footer()
      )
      prog_header(update$prog_header)
      prog_executor(update$prog_executor)
      prog_pos(update$prog_pos)
      prog_frame_open(update$prog_frame_open)
      prog_board(update$prog_board)
      prog_footer(update$prog_footer)
    }
    observe({
      req(process())
      invalidateLater(100)
      p <- process()
      if (p$is_alive()) {
        apply_progress(p$read_output_lines())
        kill_overdue(p, stop_by)
      } else {
        # Board is upserted live, so the final read leaves it already correct.
        apply_progress(p$read_output_lines())
        process(NULL)
        end_run(p, if (!is.null(stop_by) && !identical(p$get_exit_status(), 0L)) "stopped")
        shinyjs::hide("stop")
        shinyjs::show("start_button_ui") # Show the button container again
        shinyjs::addClass("gears", "paused")
        trigger(paste0("refresh_", tolower(session$userData$mode)))
      }
    })

    # Render progress ----
    output$progress_header <- renderText({
      req(prog_header())
    })
    output$progress_executor <- renderText({
      req(prog_executor())
    })
    output$progress_process <- renderText({
      paste(render_progress_board(prog_board()), collapse = "\n")
    })
    output$progress_footer <- renderText({
      req(prog_footer())
    })

    # Stop ----
    observeEvent(input$stop, {
      p <- process()
      req(p)
      stop_by <<- stop_nextflow(p)
      shinyjs::disable("stop")
      updateActionButton(session, "stop", label = "Stopping...")
    })

    # Close modal ----
    observeEvent(input$close, {
      p <- process()
      if (!is.null(p)) end_run(p, if (p$is_alive()) "stopped")
      process(NULL)
      removeModal()
    })
  })
}

# One ID per unit the next Annotate update runs
annotate_queued_ids <- function(con) {
  DBI::dbGetQuery(con, paste(
    "SELECT a.ID FROM assemble b JOIN annotate a ON a.ID = b.ID",
    "JOIN assemblies s ON s.ID = a.ID AND s.path = a.path AND s.scaffold = a.scaffold",
    "WHERE b.assemble_lock = 1 AND a.annotate_switch = 1 AND s.ignore = 0 AND", auto_kept_sql("a")
  ))$ID
}

# Samples the next Assemble update only searches GenBank for (queued or interrupted)
assemble_search_queued_ids <- function(con) {
  DBI::dbGetQuery(con, paste(
    "SELECT ID FROM assemble WHERE assemble_lock = 0 AND",
    "((blast_switch = 1 AND assemble_switch IN (2, 3)) OR (blast_switch = 2 AND assemble_switch = 4))"
  ))$ID
}

# The Update window's line for samples that only search GenBank again
search_count_line <- function(samples, searched) {
  n <- length(intersect(samples, searched))
  if (n == 0L) return(NULL)
  if (n == length(samples)) {
    if (n == 1L) return("This only searches GenBank again; nothing is assembled again for it.")
    return("All of these only search GenBank again; nothing is assembled again for them.")
  }
  if (n == 1L) return("1 of these only searches GenBank again; nothing is assembled again for it.")
  paste(n, "of these only search GenBank again; nothing is assembled again for them.")
}
