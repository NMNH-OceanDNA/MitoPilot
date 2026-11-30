#' Initialize new MitoPilot Project
#'
#' @param path Path to the project directory (default = current working
#'   directory)
#' @param mapping_fn Path to a mapping file. Should be a csv that minimally
#'   includes an `ID` column with a unique identifier for each sample, a `Taxon`
#'   column containing taxonomic information for each sample, and columns
#'   `R1` and `R2` specifying the names of the raw paired read inputs.
#'   May include additional columns with other sample metadata, and an optional
#'   \code{Reference} column naming a per-sample MapToRef reference (file path,
#'   URL, or NCBI accession). A FASTA reference also needs a
#'   \code{Reference_topology} column (circular or linear). Both values are
#'   stored on the sample and used when its parameter set assembles with
#'   MapToRef. \code{Reference} is a reserved column name: it is never stored
#'   as sample metadata, so rename the column if you use it for something else.
#' @param mapping_id The name of the column in the mapping file that contains
#'   the unique sample identifiers (default = "ID").
#' @param mapping_geome Name of the mapping-file column holding GEOME BCIDs
#'   (optional). Stored as `GEOME_BCID`. See `vignette("Specimen-Metadata")`.
#'   Passed to `new_db()`.
#' @param fetch_geome Fetch GEOME metadata for samples with a BCID during setup
#'   (default TRUE). Set FALSE when offline and run [fetch_geome()] later.
#'   Passed to `new_db()`.
#' @param mapping_gbif Name of the mapping-file column holding GBIF occurrence
#'   IDs (optional). Stored as `GBIF_ID`. See `vignette("Specimen-Metadata")`.
#'   Passed to `new_db()`.
#' @param fetch_gbif Fetch GBIF metadata for samples with a GBIF ID during setup
#'   (default TRUE). Set FALSE when offline and run [fetch_gbif()] later.
#'   Passed to `new_db()`.
#' @param mapping_ncbi Name of the mapping-file column holding NCBI
#'   BioSample or SRA accessions (optional). Must not be the sample ID column.
#'   Stored as `BioSample`. See `vignette("Specimen-Metadata")`.
#'   Passed to `new_db()`.
#' @param fetch_ncbi Fetch NCBI metadata for samples with a BioSample
#'   value during setup (default TRUE). Set FALSE when offline and run
#'   [fetch_ncbi()] later.
#'   Passed to `new_db()`.
#' @param link_sources Follow links between GEOME, GBIF, and NCBI records to
#'   fill in IDs a sample does not have yet (default FALSE). Saved as the project
#'   setting. See `vignette("Specimen-Metadata")`.
#'   Passed to `new_db()`.
#' @param data_path Path to the directory where the raw data is located. Can be
#'   a AWS s3 bucket even if not using AWS for pipeline execution..
#' @param min_depth Minimum number of paired sequences after pre-processing to proceed
#'   with assembly (default: 2000000 reads)
#' @param genetic_code Optional NCBI translation table override. Default `NULL`
#'   auto-selects the genetic code from each sample's curation ruleset. Supplying
#'   a number sets a project-wide override on the default curation options. See
#'   https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
#' @param executor The executor to use for running the nextflow pipeline. May be
#'   a built-in template ("local" (default), "awsbatch", "slurm", "sge", "pbs",
#'   "lsf", "NMNH_Hydra", "NOAA_SEDNA") or the name of a saved cluster profile
#'   created with [generate_config()]. See [list_configs()] for available names.
#' @param Rproj (logical) Initialize and open an RStudio project in the project
#'   directory (default = FALSE). This option has no effect if not running
#'   interactively in RStudio.
#' @param custom_seeds_db Full path to custom seeds database for GetOrganelle
#' @param custom_labels_db Full path to custom labels database for GetOrganelle
#' @param force (logical) Force recreating of existing project database and
#'   config files (default = FALSE).
#' @param config (optional) provide a path to an existing custom nextflow config
#'   file. If not provided a config file template will be created based on the
#'   specified executor.
#' @param profile_dir Directory searched for saved cluster profiles when
#'   resolving `executor` (default [mitopilot_config_dir()]).
#' @param container The docker container to use for pipeline execution.
#' @param ncbi_api_key Optional NCBI API key string. Used to raise NCBI request
#'   rate limits for the remote BLAST + GenBank fetch steps. See
#'   <https://www.ncbi.nlm.nih.gov/datasets/docs/v2/api/api-keys/>. May be left
#'   empty and edited later in `.config` (`params.ncbi_api_key`).
#' @param ... Additional arguments passed as default processing parameters to
#'   `new_db()`
#'
#' @export
#'
new_project <- function(
    path = ".",
    mapping_fn = NULL,
    mapping_id = "ID",
    mapping_geome = "GEOME_BCID",
    fetch_geome = TRUE,
    mapping_gbif = "GBIF_ID",
    fetch_gbif = TRUE,
    mapping_ncbi = "BioSample",
    fetch_ncbi = TRUE,
    link_sources = FALSE,
    data_path = NULL,
    min_depth = 2000000,
    genetic_code = NULL,
    executor = c("local", "awsbatch", "slurm", "sge", "pbs", "lsf", "NMNH_Hydra", "NOAA_SEDNA"),
    container = paste0("macguigand/mitopilot:", utils::packageVersion("MitoPilot")),
    custom_seeds_db = NULL,
    custom_labels_db = NULL,
    config = NULL,
    profile_dir = mitopilot_config_dir(),
    ncbi_api_key = NULL,
    Rproj = FALSE,
    force = FALSE,
    ...) {
  # Fail early on an unsupported Nextflow (see README "Nextflow compatibility").
  check_nextflow_version("new_project")

  executor <- executor[1]
  dots <- list(...)
  dots$mapping_geome <- mapping_geome
  dots$fetch_geome <- fetch_geome
  dots$mapping_gbif <- mapping_gbif
  dots$fetch_gbif <- fetch_gbif
  dots$mapping_ncbi <- mapping_ncbi
  dots$fetch_ncbi <- fetch_ncbi
  dots$link_sources <- link_sources
  preflight_project(
    path = path, mapping_fn = mapping_fn, mapping_id = mapping_id,
    data_path = data_path, executor = executor, config = config,
    profile_dir = profile_dir, container = container, min_depth = min_depth,
    genetic_code = genetic_code, ncbi_api_key = ncbi_api_key,
    custom_seeds_db = custom_seeds_db, custom_labels_db = custom_labels_db,
    force = force, db_fun = new_db, dots = dots
  )

  # Create directory if it doesn't exist ----
  if (!dir.exists(path)) {
    message("Creating project directory: ", path)
    dir.create(path, recursive = TRUE)
  }
  path <- normalizePath(path)
  if (length(data_path) == 1) {
    data_path <- normalizePath(data_path, mustWork = FALSE)
  }
  mapping_out <- file.path(path, "mapping.csv")
  if (!identical(normalizePath(mapping_fn), normalizePath(mapping_out, mustWork = FALSE))) {
    file.copy(mapping_fn, mapping_out, overwrite = TRUE)
  }

  # Initialize RStudio Project ----
  # (optional & only if running form RStudio)
  if (Rproj && !isFALSE(Sys.getenv("RSTUDIO", FALSE))) {
    if (isFALSE(requireNamespace("rstudioapi", quietly = TRUE))) {
      message("package 'rstudioapi' not available. Skipping RStudio project initialization.")
    } else {
      rstudioapi::initializeProject(path)
      on.exit(rstudioapi::openProject(path, newSession = TRUE))
    }
  }

  # Initialize sqlite db ----
  db <- file.path(path, ".sqlite")
  if (file.exists(db)) {
    message("Overwriting existing database")
    file.remove(db)
  }

  new_db(
    db_path = file.path(path, ".sqlite"),
    genetic_code = genetic_code,
    mapping_fn = mapping_out,
    mapping_id = mapping_id,
    mapping_geome = mapping_geome,
    fetch_geome = fetch_geome,
    mapping_gbif = mapping_gbif,
    fetch_gbif = fetch_gbif,
    mapping_ncbi = mapping_ncbi,
    fetch_ncbi = fetch_ncbi,
    link_sources = link_sources,
    seeds_db = custom_seeds_db,
    labels_db = custom_labels_db,
    ...
  )


  # Config file ----
  # Resolve a saved profile / built-in template (or use an explicit path),
  # then fill in the per-project placeholders.
  config <- config %||% resolve_config(executor, profile_dir = profile_dir)
  readLines(config) |>
    fill_config(list(
      CONTAINER_ENGINE = container_engine_block(
        if (executor %in% c("local", "awsbatch")) "docker" else "singularity"),
      CONTAINER_ID = container,
      RAW_DIR = data_path,
      ASMB_DIR = "NA",
      MIN_DEPTH = format(min_depth, scientific = FALSE),
      NCBI_API_KEY = ncbi_api_key %||% ""
    )) |>
    writeLines(file.path(path, ".config"))

  message("Project initialized: ", path)
  message(open_app_hint(path))
}

#' How to open the app, worded for the session at hand
#'
#' No browser can open on a Linux box with no display or reached over SSH, so
#' point those users at the tunnel form.
#' @noRd
open_app_hint <- function(path) {
  if (isTRUE(getOption("MitoPilot.cli_init"))) {
    here <- normalizePath(path, mustWork = FALSE) == normalizePath(getwd())
    return(paste0("Next steps:\n",
                  if (!here) paste0("  cd ", shQuote(path), "\n"),
                  "  mitopilot auto --dry-run   # show what would run\n",
                  "  mitopilot auto             # run every step\n",
                  "  mitopilot status           # see the results\n",
                  "The project also opens in the app at any time."))
  }
  headless <- Sys.info()[["sysname"]] == "Linux" &&
    (nzchar(Sys.getenv("SSH_CONNECTION")) || !nzchar(Sys.getenv("DISPLAY"))) &&
    !nzchar(Sys.getenv("RSTUDIO"))
  if (headless) {
    paste0("To open the app from this cluster session, run:\n",
           "  setwd(\"", path, "\")\n",
           "  MitoPilot(host = \"0.0.0.0\", port = 7591, launch.browser = FALSE)\n",
           "then open the SSH tunnel it prints and visit http://localhost:7591 ",
           "(see vignette(\"Custom-HPC\")).")
  } else {
    paste0("To open the app, run:\n  setwd(\"", path, "\")\n  MitoPilot()")
  }
}
