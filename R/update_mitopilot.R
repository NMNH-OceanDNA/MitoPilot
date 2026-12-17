#' Generate Nextflow command to run pipline
#'
#' @param path MitoPilot project directory
#' @param workflow Which module to update (default = c("assemble",
#'   "annotate"))
#' @param source Nextflow script source. By default, this will be in the
#'   `nextflow/` subdirectory of the package installation.
#' @param userAsmbs User supplied assemblies, TRUE/FALSE? (default = FALSE)
#' @param base Run name used for the log file,
#'   `<path>/.runs/nextflow/<base>.nextflow.log`.
#'
#' @export
nextflow_cmd <- function(
    workflow = c("assemble", "annotate"),
    path = NULL,
    source = app_sys("nextflow"),
    userAsmbs = FALSE,
    base = run_basename(workflow)) {
  path <- path %||% dirname(getOption("MitoPilot.db") %||% normalizePath(".sqlite"))
  workflow <- tolower(workflow[1])

  if (workflow %nin% c("assemble", "annotate")) {
    stop("Invalid workflow.")
  }

  # WF2 is shared: user-supplied assemblies run the same per-unit annotate /
  # curate / validate flow as read-based projects, so only the WF1 entry differs.
  entry <- if (workflow == "assemble") {
    if (userAsmbs) "WF1_userAsmb" else "WF1"
  } else {
    "WF2"
  }

  cmd <- c(
    "-log", "{file.path(path, '.runs', 'nextflow', paste0(base, '.nextflow.log'))}",
    "run", "{source}",
    #"-ansi-log", "false",
    "-c", "{file.path(path, '.config')}",
    "-entry", "{entry}",
    "{ifelse(dir.exists(file.path(path, '.nextflow', 'cache')), '-resume', '')}"
  ) |> purrr::map_chr(~ stringr::str_glue(.x))

  return(invisible(cmd))

}

#' Read the scheduler executor (and queue) from a project .config
#'
#' Parses the Nextflow `process` block for the literal `executor = '...'` and
#' `queue = '...'` assignments. Used to tailor a cluster submission script.
#'
#' @param path Path to the project `.config` file.
#'
#' @return A list with `executor` (e.g. "slurm", "sge", "pbs", "lsf", "local",
#'   "awsbatch"; defaults to "local" if not found) and `queue` (the queue name,
#'   or `NULL` if absent / still an unfilled `<<QUEUE>>` placeholder).
#' @noRd
read_config_executor <- function(path) {
  lines <- if (file.exists(path)) readLines(path) else character(0)

  grab <- function(key) {
    m <- stringr::str_match(lines, paste0("^\\s*", key, "\\s*=\\s*['\"]([^'\"]+)['\"]"))
    vals <- stats::na.omit(m[, 2])
    if (length(vals) == 0) NULL else vals[1]
  }

  executor <- grab("executor") %||% "local"
  queue <- grab("queue")
  if (!is.null(queue) && grepl("<<", queue, fixed = TRUE)) {
    queue <- NULL
  }

  list(executor = executor, queue = queue,
       native_activate = grab("params.native_activate"))
}

#' Build a cluster submission script for a headless Nextflow run
#'
#' Emits a shell script that wraps the Nextflow command in a scheduler resource
#' block derived from the project executor. The head job is lightweight (it only
#' orchestrates Nextflow), so resource requests are modest. Cluster-specific
#' environment setup is left as commented placeholders for the user to edit.
#' This builder never submits the job.
#'
#' @param executor Scheduler name ("slurm", "sge", "pbs", "lsf", or other).
#' @param queue Queue / partition name, or `NULL` to omit the queue directive.
#' @param full_nf_cmd The full `nextflow ...` command string to run.
#' @param job_name Job name for the scheduler.
#' @param log_file Path to the combined stdout/stderr log file.
#' @param env_setup Path to a native activate.sh; when given it is sourced in
#'   place of the commented examples.
#'
#' @return Character vector of script lines, ready for `writeLines()`.
#' @noRd
submission_script <- function(executor, queue, full_nf_cmd, job_name, log_file,
                              nxf_ver = nf_pin_version(), env_setup = NULL) {
  executor <- tolower(executor %||% "local")
  if (executor == "pbspro") executor <- "pbs"

  directives <- switch(
    executor,
    slurm = c(
      paste0("#SBATCH -J ", job_name),
      paste0("#SBATCH -o ", log_file),
      if (!is.null(queue)) paste0("#SBATCH -p ", queue),
      "#SBATCH -c 1",
      "#SBATCH --mem=16G",
      "#SBATCH -t 168:00:00"
    ),
    sge = c(
      paste0("#$ -N ", job_name),
      paste0("#$ -o ", log_file),
      "#$ -cwd -j y",
      if (!is.null(queue)) paste0("#$ -q ", queue),
      "#$ -pe mthread 1",
      "#$ -S /bin/sh"
    ),
    pbs = c(
      paste0("#PBS -N ", job_name),
      paste0("#PBS -o ", log_file),
      "#PBS -j oe",
      if (!is.null(queue)) paste0("#PBS -q ", queue),
      "#PBS -l select=1:ncpus=1:mem=16gb",
      "#PBS -l walltime=168:00:00"
    ),
    lsf = c(
      paste0("#BSUB -J ", job_name),
      paste0("#BSUB -o ", log_file),
      if (!is.null(queue)) paste0("#BSUB -q ", queue),
      "#BSUB -n 1",
      "#BSUB -M 16000",
      "#BSUB -W 168:00"
    ),
    paste0("# No HPC scheduler resource block (executor: ", executor,
           "). Run this script directly or edit for your scheduler.")
  )

  c(
    "#!/bin/sh",
    directives,
    "",
    'echo "--- MitoPilot job started: `date` ---"',
    "",
    if (is.null(env_setup)) c(
      "# EDIT: load your cluster environment below (uncomment / adjust as needed)",
      "# source ~/.bashrc",
      "# module load java",
      "# mamba activate MitoPilot_deps"
    ) else c(
      "# Native MitoPilot environment (from the project .config)",
      paste0("source ", shQuote(env_setup, type = "sh"))
    ),
    "",
    # Pin the Nextflow engine to a MitoPilot-compatible version.
    if (!is.na(nxf_ver)) paste0("export NXF_VER=", nxf_ver),
    full_nf_cmd,
    nf_exit_trailer()[1:2],
    "",
    'echo "--- MitoPilot job done: `date` ---"',
    nf_exit_trailer()[3]
  )
}

#' Detect whether we are running on the Smithsonian Hydra cluster
#'
#' Mirrors the check used by the non-headless "Submit as Job" handler: greps
#' `/etc/hosts` for "hydra".
#'
#' @return `TRUE` if running on Hydra, otherwise `FALSE`.
#' @noRd
is_hydra_cluster <- function() hosts_mention("hydra")

#' @rdname is_hydra_cluster
#' @noRd
is_sedna_cluster <- function() hosts_mention("sedna")

hosts_mention <- function(name) {
  motd_output <- try(
    system2("cat", "/etc/hosts", stdout = TRUE, stderr = FALSE),
    silent = TRUE
  )
  !inherits(motd_output, "try-error") &&
    any(grepl(name, motd_output, ignore.case = TRUE))
}

#' Configure the R session environment for the Smithsonian Hydra cluster
#'
#' RStudio Server sessions on Hydra start with a stripped `PATH` that omits the
#' Univa Grid Engine, Java, and user `~/bin` directories, so Nextflow cannot find
#' `qsub` and job submission fails. Call this once per session, before launching
#' the MitoPilot app, to prepend those directories to `PATH`. Has no effect (and
#' warns) when not running on Hydra.
#'
#' @return Invisibly, `TRUE` if the Hydra environment was applied, otherwise
#'   `FALSE`.
#' @export
hydra_setup <- function() {
  if (!is_hydra_cluster()) {
    warning("Not running on the Smithsonian Hydra cluster; environment unchanged.")
    return(invisible(FALSE))
  }

  hydra_bins <- c(
    file.path(Sys.getenv("HOME"), "bin"),
    "/share/apps/tools/java/21.0.2/bin",
    "/cm/shared/apps/uge/8.8.1/bin/lx-amd64"
  )
  cur <- strsplit(Sys.getenv("PATH"), .Platform$path.sep, fixed = TRUE)[[1]]
  # Force hydra bins to the front (drop any existing low-priority copies) so the
  # UGE qsub and Java 21 always win, matching the legacy PATH setup.
  cur <- cur[!cur %in% hydra_bins]
  Sys.setenv(PATH = paste(c(hydra_bins, cur), collapse = .Platform$path.sep))

  # Now that Nextflow + Java resolve on PATH, warn on an unsupported version and
  # pin NXF_VER for this session so app / submitted runs use a compatible engine.
  check_nextflow_version("hydra_setup", on_too_old = "warn")
  pin <- nf_pin_version()
  if (!is.na(pin)) {
    Sys.setenv(NXF_VER = pin)
    message("Pinned NXF_VER=", pin, " for this session.")
  }

  invisible(TRUE)
}

detect_qsub <- function() nzchar(Sys.which("qsub"))

#' Apply the Hydra environment when the session has not been set up
#'
#' Runs when MitoPilot is attached and when the app starts. Does nothing off
#' Hydra, or once both `qsub` and `nextflow` are already on `PATH`.
#' @noRd
ensure_hydra_setup <- function() {
  if (!is_hydra_cluster() || (detect_qsub() && nf_on_path())) return(invisible(FALSE))
  message("NMNH Hydra detected: running hydra_setup() for this session.")
  hydra_setup()
}

#' Hydra-specific submission script
#'
#' Reproduces the script format used by the non-headless "Submit as Job" handler
#' on Smithsonian Hydra (SGE directives, java module load, NXF_OPTS).
#'
#' @param full_nf_cmd The full `nextflow ...` command string to run.
#' @param job_name Job name for the scheduler.
#' @param log_file Path to the combined stdout/stderr log file.
#' @return Character vector of script lines.
#' @noRd
hydra_submission_script <- function(full_nf_cmd, job_name, log_file,
                                    nxf_ver = nf_pin_version(), env_setup = NULL,
                                    prebuild = NULL) {
  c(
    "#!/bin/sh",
    paste0("#$ -N ", job_name),
    paste0("#$ -o ", log_file),
    "#$ -cwd -j y",
    "#$ -q lTWFM.sq",
    "#$ -l wfmq",
    "#$ -l mres=24G,h_data=24G,h_vmem=64G",
    "#$ -pe mthread 1",
    "#$ -S /bin/sh",
    "",
    'echo "---"',
    'echo "+ `date` job $JOB_NAME started in $QUEUE with jobID=$JOB_ID on $HOSTNAME"',
    'echo "---"',
    "",
    "source ~/.bashrc",
    if (is.null(env_setup)) "module load tools/java/21.0.2"
    else paste0("source ", shQuote(env_setup, type = "sh")),
    "",
    "export NXF_OPTS=\"-Xms512m -Xmx20g -XX:MaxMetaspaceSize=512m -Xss256k\" # Java memory limits for 16G RSS constraint",
    # Pin the Nextflow engine to a MitoPilot-compatible version.
    if (!is.na(nxf_ver)) paste0("export NXF_VER=", nxf_ver),
    prebuild,
    full_nf_cmd,
    nf_exit_trailer()[1:2],
    "",
    'echo "---"',
    'echo "= `date` job $JOB_NAME done"',
    'echo "---"',
    nf_exit_trailer()[3]
  )
}

#' Shell lines that build the project's Singularity image with capped memory
#'
#' Singularity's own squash step sizes its memory from the node's RAM and
#' outgrows the 24G limit of Hydra's workflow queue on a large image. Builds
#' the image where Nextflow looks for it, so Nextflow skips its own pull. If
#' the build fails nothing is left behind and Nextflow pulls as usual.
#' @param work_dir Project directory holding `.config`.
#' @return Character vector of shell lines, or `NULL` when there is no
#'   registry image to build.
#' @noRd
sif_prebuild_lines <- function(work_dir, mem = "8G") {
  conf <- file.path(work_dir, ".config")
  if (!file.exists(conf)) return(NULL)
  lines <- readLines(conf, warn = FALSE)
  if (!any(grepl("^\\s*singularity\\s*\\{", lines))) return(NULL)
  image <- sub("^docker://", "", config_get_param(lines, "container") %||% "")
  if (!nzchar(image) || grepl("^/|://|\\.(sif|img)$|[^A-Za-z0-9._/:@-]", image)) return(NULL)
  cache <- config_get_param(lines, "cacheDir") %||% file.path(work_dir, "work", "singularity")
  name <- paste0(gsub("[:/]", "-", image), ".img")
  c(
    "# Build the container image with capped memory, so Nextflow need not pull it",
    paste0("img_dir=${NXF_SINGULARITY_CACHEDIR:-", shQuote(cache, type = "sh"), "}"),
    paste0("img=\"$img_dir/", name, "\""),
    "if [ ! -e \"$img\" ] && command -v mksquashfs > /dev/null 2>&1; then",
    "  mkdir -p \"$img_dir\"",
    "  box=\"$img_dir/.box.$$\"",
    paste0("  singularity build --sandbox \"$box\" docker://", image,
           " 2>&1 | grep -v 'warn rootless'"),
    "  if [ -d \"$box/.singularity.d\" ]; then",
    "    chmod -R u+rwX \"$box\" 2> /dev/null",
    paste0("    mksquashfs \"$box\" \"$img.tmp.$$\" -mem ", mem,
           " -noappend -all-root -no-progress > /dev/null && mv \"$img.tmp.$$\" \"$img\""),
    "  fi",
    "  rm -rf \"$box\" \"$img.tmp.$$\"",
    "fi",
    ""
  )
}

#' Shell lines that record Nextflow's exit status in the scheduler log
#'
#' Goes right after the Nextflow command: capture status, echo it, and (last
#' line) exit with it. `read_exit_trailer()` reads the echoed line back.
#' @noRd
nf_exit_trailer <- function() {
  c("status=$?",
    'echo "[MitoPilot] nextflow exited with status $status"',
    "exit $status")
}

#' Cluster submit command for an executor
#'
#' @param executor Scheduler name.
#' @return The submit binary ("sbatch", "qsub", "bsub") or `NULL` if unknown.
#' @noRd
submit_command <- function(executor) {
  switch(tolower(executor %||% ""),
    slurm = "sbatch",
    sge = "qsub",
    pbs = "qsub",
    pbspro = "qsub",
    lsf = "bsub",
    NULL
  )
}

#' Path to a project's saved submission-script template
#'
#' @param work_dir Project directory.
#' @noRd
submit_template_path <- function(work_dir) {
  file.path(work_dir, ".mitopilot_submit.template")
}

#' Replace run-specific values in a script with reusable tokens (and back)
#'
#' Lets a user's edited submission script (resource directives, module loads,
#' etc.) be saved and reused while the job name, log path, and Nextflow command
#' are regenerated each run. The Nextflow command goes first, then `log_file`,
#' then `job_name`, because both the command and the log path contain the job name.
#'
#' @param lines Character vector of script lines.
#' @param full_nf_cmd,job_name,log_file Run-specific values.
#' @noRd
tokenize_submit_script <- function(lines, full_nf_cmd, job_name, log_file) {
  lines <- gsub(full_nf_cmd, "<<NEXTFLOW_CMD>>", lines, fixed = TRUE)
  lines <- gsub(log_file, "<<LOG_FILE>>", lines, fixed = TRUE)
  gsub(job_name, "<<JOB_NAME>>", lines, fixed = TRUE)
}

#' @rdname tokenize_submit_script
#' @noRd
fill_submit_template <- function(lines, full_nf_cmd, job_name, log_file) {
  lines <- gsub("<<LOG_FILE>>", log_file, lines, fixed = TRUE)
  lines <- gsub("<<JOB_NAME>>", job_name, lines, fixed = TRUE)
  gsub("<<NEXTFLOW_CMD>>", full_nf_cmd, lines, fixed = TRUE)
}

#' Build a submission script, reusing a saved per-project template if present
#'
#' @param work_dir Project directory (also where the template lives).
#' @param executor,queue Scheduler info (from [read_config_executor()]).
#' @param full_nf_cmd,job_name,log_file Run-specific values.
#' @return Character vector of script lines.
#' @noRd
build_submit_script <- function(work_dir, executor, queue, full_nf_cmd, job_name, log_file) {
  tmpl <- submit_template_path(work_dir)
  if (file.exists(tmpl)) {
    return(fill_submit_template(readLines(tmpl), full_nf_cmd, job_name, log_file))
  }
  full_nf_cmd <- paste("cd", shQuote(work_dir, type = "sh"), "&&", full_nf_cmd)
  env_setup <- read_config_executor(file.path(work_dir, ".config"))$native_activate
  nxf_ver <- if (is.null(env_setup)) nf_pin_version() else native_nf_pin(native_env(env_setup))
  if (is_hydra_cluster()) {
    return(hydra_submission_script(full_nf_cmd, job_name, log_file,
                                   nxf_ver = nxf_ver, env_setup = env_setup,
                                   prebuild = if (is.null(env_setup)) sif_prebuild_lines(work_dir)))
  }
  submission_script(executor, queue, full_nf_cmd, job_name, log_file,
                    nxf_ver = nxf_ver, env_setup = env_setup)
}

#' Save a user-edited submission script as a reusable project template
#'
#' @param text The (possibly edited) script, as a single string or a vector.
#' @param work_dir Project directory.
#' @param full_nf_cmd,job_name,log_file Run-specific values to tokenize out.
#' @noRd
save_submit_template <- function(text, work_dir, full_nf_cmd, job_name, log_file) {
  lines <- if (length(text) == 1) strsplit(text, "\n", fixed = TRUE)[[1]] else text
  lines <- tokenize_submit_script(lines, full_nf_cmd, job_name, log_file)
  writeLines(lines, submit_template_path(work_dir))
}

#' Submit a script to the cluster scheduler
#'
#' Runs the executor's submit command from `work_dir` so the job's working
#' directory matches the project.
#'
#' @param script_path Path to the script to submit.
#' @param executor Scheduler name (selects the submit command).
#' @param work_dir Directory to submit from.
#' @return List with `success` (logical), `command` (the binary, or `NULL`), and
#'   `output` (combined stdout/stderr).
#' @noRd
run_submit <- function(script_path, executor, work_dir) {
  cmd <- submit_command(executor)
  if (is.null(cmd)) {
    return(list(
      success = FALSE,
      command = NULL,
      output = paste0("No known submit command for executor '", executor, "'.")
    ))
  }
  old <- getwd()
  on.exit(setwd(old), add = TRUE)
  setwd(work_dir)
  out <- tryCatch(
    system2(cmd, args = shQuote(script_path), stdout = TRUE, stderr = TRUE),
    error = function(e) structure(conditionMessage(e), status = 1L)
  )
  status <- attr(out, "status")
  list(
    success = is.null(status) || status == 0,
    command = cmd,
    output = paste(out, collapse = "\n")
  )
}
