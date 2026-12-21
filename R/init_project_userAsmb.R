#' Initialize new MitoPilot Project with user-provided mitogenome assemblies
#'
#' @param path Path to the project directory (default = current working
#'   directory)
#' @param mapping_fn Path to a mapping file. Should be a csv that minimally
#'   includes an `ID` column with a unique identifier for each sample, a `Taxon`
#'   column containing taxonomic information for each sample, and columns
#'   `R1` and `R2` specifying the names of the raw paired read inputs, and an `Assembly`
#'   column containing names of assembly fasta files. An optional `Topology` column
#'   ("circular" or "linear") declares the topology of a single-contig assembly; an
#'   assembly holding more than one contig is recorded as "multi" and any declaration
#'   is ignored. May include additional columns with other sample metadata.
#' @param mapping_id The name of the column in the mapping file that contains
#'   the unique sample identifiers (default = "ID").
#' @param mapping_geome Name of the mapping-file column holding GEOME BCIDs
#'   (optional). Stored as `GEOME_BCID`. See `vignette("Specimen-Metadata")`.
#'   Passed to `new_db_userAsmb()`.
#' @param fetch_geome Fetch GEOME metadata for samples with a BCID during setup
#'   (default TRUE). Set FALSE when offline and run [fetch_geome()] later.
#'   Passed to `new_db_userAsmb()`.
#' @param mapping_gbif Name of the mapping-file column holding GBIF occurrence
#'   IDs (optional). Stored as `GBIF_ID`. See `vignette("Specimen-Metadata")`.
#'   Passed to `new_db_userAsmb()`.
#' @param fetch_gbif Fetch GBIF metadata for samples with a GBIF ID during setup
#'   (default TRUE). Set FALSE when offline and run [fetch_gbif()] later.
#' @param mapping_ncbi Name of the mapping-file column holding NCBI
#'   BioSample or SRA accessions (optional). Must not be the sample ID column.
#'   Stored as `BioSample`. See `vignette("Specimen-Metadata")`.
#' @param fetch_ncbi Fetch NCBI metadata for samples with a BioSample
#'   value during setup (default TRUE). Set FALSE when offline and run
#'   [fetch_ncbi()] later.
#' @param link_sources Follow links between GEOME, GBIF, and NCBI records to
#'   fill in IDs a sample does not have yet (default FALSE). Saved as the project
#'   setting. See `vignette("Specimen-Metadata")`.
#'   Passed to `new_db_userAsmb()`.
#' @param data_path Path to the directory where the raw data is located. Can be
#'   a AWS s3 bucket even if not using AWS for pipeline execution. Not required
#'   when `no_raw_data = TRUE`.
#' @param no_raw_data (logical) Run without raw sequence data (default = FALSE).
#'   When TRUE, the read-mapping coverage step is skipped: `data_path` is
#'   ignored, coverage/depth statistics are left empty, and annotation coverage
#'   trimming is disabled. Use this to annotate an assembly you already have.
#' @param assembly_path Path to the directory where the mitogenome assemblies are located. Can be
#'   a AWS s3 bucket even if not using AWS for pipeline execution.
#' @param find_mitogenome (logical) Search each supplied assembly for its
#'   mitochondrial contigs before the rest of the Assemble module runs
#'   (default = FALSE). Use
#'   this when your FASTA files hold whole assemblies rather than a mitogenome:
#'   contigs are BLASTed against the bundled metazoan mitogenome database, the
#'   survivors confirmed with MitoFinder, and only those carried forward. See
#'   [find_mito()].
#' @param mitofinder_db Path to a MitoFinder GenBank database, built with
#'   [custom_assembly_db()] (`db_type = "mitofinder"`). Required when
#'   `find_mitogenome = TRUE`.
#' @param attempt_circularization (logical) Attempt to circularize user
#'   assemblies during the Assemble module (default = FALSE). Every assembly is
#'   tried except a single-contig one already declared circular, and each contig
#'   is attempted on its own, so a fragmented assembly is eligible. Redundant
#'   overlap between a contig's ends is trimmed, and when raw reads are
#'   available the new junction must be supported by reads before that contig is
#'   called circular. Assemblies holding more than 100 contigs are left alone.
#'   Settings are editable later in the app's circularization options modal.
#'   See [circularize_asmb()].
#' @param join_scaffolds (logical) Order the contigs of a fragmented assembly
#'   against its BLAST reference and join them into a scaffold during the
#'   Assemble module (default = FALSE). Samples whose contigs match different reference mitogenomes are
#'   left alone. So is a sample with a junction the reference cannot size, since
#'   NCBI expects the number of Ns to be the estimated gap length. Because
#'   eligibility here is any multi-contig assembly rather than just
#'   mitochondrial contigs, use this alongside `find_mitogenome = TRUE` so the join sees
#'   only confirmed mitochondrial contigs.
#' @param genetic_code Optional NCBI translation table override. Default `NULL`
#'   auto-selects from each sample's curation ruleset; a number sets a
#'   project-wide override. https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
#' @param executor The executor to use for running the nextflow pipeline. May be
#'   a built-in template ("local" (default), "awsbatch", "slurm", "sge", "pbs",
#'   "lsf", "NMNH_Hydra", "NOAA_SEDNA") or the name of a saved cluster profile
#'   created with [generate_config()]. See [list_configs()] for available names.
#' @param Rproj (logical) Initialize and open an RStudio project in the project
#'   directory (default = FALSE). This option has no effect if not running
#'   interactively in RStudio.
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
#'   [new_db_userAsmb()]. Assembly parameters accepted by [new_db()] do not
#'   apply to a user-assembly project.
#'
#' @export
#'
new_project_userAsmb <- function(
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
    no_raw_data = FALSE,
    assembly_path = "NA",
    genetic_code = NULL,
    find_mitogenome = FALSE,
    mitofinder_db = NULL,
    attempt_circularization = FALSE,
    join_scaffolds = FALSE,
    executor = c("local", "awsbatch", "slurm", "sge", "pbs", "lsf", "NMNH_Hydra", "NOAA_SEDNA"),
    container = paste0("macguigand/mitopilot:", utils::packageVersion("MitoPilot")),
    config = NULL,
    profile_dir = mitopilot_config_dir(),
    ncbi_api_key = NULL,
    Rproj = FALSE,
    force = FALSE,
    ...) {

  # Fail early on an unsupported Nextflow (see README "Nextflow compatibility").
  check_nextflow_version("new_project_userAsmb")

  executor <- executor[1]
  dots <- list(...)
  dots$mapping_geome <- mapping_geome
  dots$fetch_geome <- fetch_geome
  dots$mapping_gbif <- mapping_gbif
  dots$fetch_gbif <- fetch_gbif
  dots$mapping_ncbi <- mapping_ncbi
  dots$fetch_ncbi <- fetch_ncbi
  dots$link_sources <- link_sources
  if (no_raw_data) {
    data_path <- "NA"
    message("no_raw_data = TRUE: skipping read mapping and coverage calculation.")
  }
  preflight_project(
    path = path, mapping_fn = mapping_fn, mapping_id = mapping_id,
    data_path = data_path, no_raw_data = no_raw_data, user_asmb = TRUE,
    assembly_path = assembly_path, find_mitogenome = find_mitogenome,
    mitofinder_db = mitofinder_db, executor = executor, config = config,
    profile_dir = profile_dir, container = container, genetic_code = genetic_code,
    ncbi_api_key = ncbi_api_key, force = force, db_fun = new_db_userAsmb,
    dots = c(dots, list(attempt_circularization = attempt_circularization,
                        join_scaffolds = join_scaffolds,
                        find_mitogenome = find_mitogenome))
  )

  # Project directory, mapping copy, RStudio project ----
  s <- .setup_project_dir(path, mapping_fn, data_path, assembly_path, no_raw_data, Rproj)
  path <- s$path
  data_path <- s$data_path
  assembly_path <- s$assembly_path
  mapping_out <- s$mapping_out
  if (s$open_rproj) on.exit(rstudioapi::openProject(path, newSession = TRUE))
  if (!is.null(mitofinder_db)) {
    mitofinder_db <- normalizePath(mitofinder_db, mustWork = FALSE)
  }

  # Initialize sqlite db ----
  db <- file.path(path, ".sqlite")
  if (file.exists(db)) {
    message("Overwriting existing database")
    file.remove(db)
  }

  new_db_userAsmb(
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
    assembly_path = assembly_path,
    no_raw_data = no_raw_data,
    attempt_circularization = attempt_circularization,
    join_scaffolds = join_scaffolds,
    find_mitogenome = find_mitogenome,
    mitofinder_db = mitofinder_db,
    ...
  )


  .write_project_config(path, config, executor, profile_dir, container,
                        data_path, assembly_path, ncbi_api_key)

  message("Project initialized: ", path)
  message(open_app_hint(path))
}
