.mitoz_clades <- c(
  "Chordata", "Arthropoda", "Echinodermata", "Annelida-segmented-worms",
  "Bryozoa", "Mollusca", "Nematoda", "Nemertea-ribbon-worms", "Porifera-sponges"
)
.mitoz_default <- "--assembler megahit"

mitoz_taxon <- function(clade) sub("-.*$", "", clade)

.mitoz_bad_chars_re <- "[\"'$`\\\\;&|<>]"
.mitoz_bad_chars_msg <- paste("MitoZ options cannot contain quotes, $, backticks,",
                              "backslashes, or shell operators.")

mitoz_opts_problem <- function(assembler, clade, flags) {
  if (!identical(assembler, "MitoZ")) return(NULL)
  if (length(clade) != 1L || is.na(clade) || !clade %in% .mitoz_clades) {
    return("Pick an animal group for MitoZ.")
  }
  if (length(flags) == 1L && !is.na(flags) && grepl(.mitoz_bad_chars_re, flags)) {
    return(.mitoz_bad_chars_msg)
  }
  NULL
}

mitoz_missing_clade <- function(con) {
  cols <- tryCatch(DBI::dbListFields(con, "assemble_opts"), error = function(e) character(0))
  if (!"mitoz_clade" %in% cols) return(character(0))
  used <- DBI::dbGetQuery(con, paste(
    "SELECT DISTINCT o.* FROM assemble a",
    "JOIN assemble_opts o ON a.assemble_opts = o.assemble_opts",
    "WHERE a.assemble_switch IN (1, 4) AND a.assemble_lock = 0"
  ))
  sets <- c(used$assemble_opts,
            unlist(lapply(used$auto_members[used$assembler %in% "Auto"],
                          function(x) auto_members_parse(x)$set)))
  intersect(DBI::dbGetQuery(con, paste(
    "SELECT assemble_opts FROM assemble_opts WHERE assembler = 'MitoZ'",
    "AND (mitoz_clade IS NULL OR TRIM(mitoz_clade) = '')",
    "ORDER BY assemble_opts"
  ))$assemble_opts, sets)
}

.mitoz_gencodes <- c(1:6, 9:16, 21:31, 33)
.mitoz_owned <- c("--fq1", "--fq2", "--outprefix", "--workdir")

#' Directory holding the mitoz executable, or NULL
#' @noRd
.mitoz_bin <- function(condaenv) {
  opt <- getOption("MitoPilot.mitoz_bin")
  if (!is.null(opt)) return(opt)
  prefix <- Sys.getenv("MITOPILOT_NATIVE_PREFIX")
  if (nzchar(prefix)) return(file.path(prefix, "envs", condaenv, "bin"))
  envs <- tryCatch(suppressWarnings(reticulate::conda_list()), error = function(e) NULL)
  py <- envs$python[envs$name == condaenv]
  if (length(py)) dirname(py[[1]]) else NULL
}

#' Longest read among the first 10,000 records of a FASTQ (gzip or plain)
#' @noRd
.mitoz_read_length <- function(fq) {
  con <- gzfile(fq, "r")
  on.exit(close(con))
  lines <- readLines(con, n = 40000L, warn = FALSE)
  max(0L, nchar(lines[seq_along(lines) %% 4L == 2L]))
}

#' MitoZ command-line arguments, without reads, prefix, or workdir
#' @noRd
mitoz_args <- function(clade, genetic_code, cpus, memory, read_length, extra) {
  if (length(extra) != 1L || is.na(extra)) extra <- ""
  if (grepl(.mitoz_bad_chars_re, extra)) stop(.mitoz_bad_chars_msg, call. = FALSE)
  user <- strsplit(trimws(extra), "\\s+")[[1]]
  user <- as.character(unlist(lapply(user, function(t) {
    if (startsWith(t, "--") && grepl("=", t, fixed = TRUE)) {
      c(sub("=.*$", "", t), sub("^[^=]*=", "", t))
    } else t
  })))
  flags <- user[startsWith(user, "--") & nchar(user) > 2L]
  owned <- flags[vapply(flags, function(f) any(startsWith(.mitoz_owned, f)), logical(1))]
  if (length(owned)) {
    stop("MitoZ options cannot set ", owned[1], "; MitoPilot sets it.", call. = FALSE)
  }
  ours <- c("--clade" = clade, "--requiring_taxa" = mitoz_taxon(clade),
            "--genetic_code" = genetic_code, "--thread_number" = cpus,
            "--memory" = max(1, floor(as.numeric(memory) / 10)),
            "--fastq_read_length" = read_length)
  ours <- ours[!names(ours) %in% flags]
  c(rbind(names(ours), unname(ours)), user)
}

#' Write MitoZ's mitogenome FASTA in MitoPilot's assembly format
#' @noRd
mitoz_format_assemblies <- function(mitoz_fa, id, out_dir, path_offset = 0L) {
  unlink(Sys.glob(file.path(out_dir, paste0(id, "_assembly_*.fasta"))))
  ok <- length(mitoz_fa) == 1L && !is.na(mitoz_fa) && file.exists(mitoz_fa)
  lines <- if (ok) readLines(mitoz_fa, warn = FALSE) else character()
  hdr <- startsWith(lines, ">")
  if (!any(hdr)) {
    f <- file.path(out_dir, paste0(id, "_assembly_0.fasta"))
    writeLines(">No assembly found", f)
    return(invisible(f))
  }
  topo <- ifelse(grepl("\\stopology=circular(\\s|$)", lines[hdr]), "circular", "linear")
  lines[hdr] <- paste0(">", id, ".", path_offset + 1L, ".", seq_along(topo), " ", topo)
  f <- file.path(out_dir, paste0(id, "_assembly_", path_offset + 1L, ".fasta"))
  writeLines(lines, f)
  invisible(f)
}

#' MitoZ mitogenome assembly
#'
#' Runs `mitoz assemble` on a sample's paired reads and writes the result in
#' the same shape as the other assemblers. If MitoZ's default fast search finds
#' no mitogenome in the MEGAHIT contigs, the search is repeated once with
#' `--slow_search` (unless the flags already ask for it).
#'
#' @param id Sample ID.
#' @param fq1,fq2 Preprocessed paired reads.
#' @param out_dir Output directory.
#' @param clade MitoZ animal group (`--clade`), one of the nine MitoZ clades.
#'   `--requiring_taxa` defaults to its taxon name.
#' @param genetic_code The sample's genetic code.
#' @param cpus Threads.
#' @param memory Memory limit in GB.
#' @param extra Extra MitoZ flags. They override MitoPilot's values for the
#'   same flag; `--fq1`, `--fq2`, `--outprefix`, and `--workdir` are refused.
#' @param condaenv Name of the conda env holding MitoZ.
#' @param ete_dir Directory holding the ete3 taxonomy database (`taxa.sqlite`).
#' @param path_offset Added to the path number (`<id>_assembly_<offset + 1>.fasta`).
#'
#' @return invisibly `out_dir`. Writes `<id>_assembly_<n>.fasta`,
#'   `<id>_summary.txt`, `<id>_reads.tar.gz`, `assembler.log.txt`, and
#'   `opts.txt` into it. The reads archive holds `fq1` and `fq2` under their
#'   own file names (links followed) for the coverage step; if it cannot be
#'   written, the reason is added to `assembler.log.txt`. MitoZ runs in a new
#'   scratch directory beside `out_dir` (`mitoz_work_*`), removed when the
#'   function returns.
#' @export
mitoz_assemble <- function(id, fq1, fq2, out_dir, clade, genetic_code, cpus, memory,
                           extra = .mitoz_default, condaenv = "mitoz",
                           ete_dir = Sys.getenv("MITOZ_ETE_DIR", "/opt/etetoolkit"),
                           path_offset = 0L) {
  if (length(clade) != 1L || is.na(clade) || !nzchar(trimws(clade))) {
    stop("MitoZ animal group not set", call. = FALSE)
  }
  problem <- mitoz_opts_problem("MitoZ", clade, extra)
  if (!is.null(problem)) stop(problem, call. = FALSE)
  if (length(genetic_code) != 1L || !as.character(genetic_code) %in% .mitoz_gencodes) {
    stop("MitoZ does not accept genetic code ", genetic_code, call. = FALSE)
  }
  bin <- .mitoz_bin(condaenv)
  if (is.null(bin) || !file.exists(file.path(bin, "mitoz")) ||
      !file.exists(file.path(ete_dir, "taxa.sqlite"))) {
    stop("MitoZ is not installed in this image/environment", call. = FALSE)
  }
  args <- mitoz_args(clade, genetic_code, cpus, memory, .mitoz_read_length(fq1), extra)

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  work_dir <- tempfile("mitoz_work_", tmpdir = dirname(normalizePath(out_dir)))
  dir.create(work_dir)
  on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)
  home <- tempfile("mitoz_home")
  dir.create(home)
  on.exit(unlink(home, recursive = TRUE), add = TRUE)
  file.symlink(normalizePath(ete_dir), file.path(home, ".etetoolkit"))
  env <- c("current", PATH = paste0(bin, ":/usr/bin:/bin"), HOME = home)
  run <- function(a, wd, logf) tryCatch(
    processx::run(file.path(bin, "mitoz"), a, wd = wd, env = env, stdout = logf,
                  stderr_to_stdout = TRUE, error_on_status = FALSE),
    error = function(e) cat(conditionMessage(e), "\n", file = logf, append = TRUE)
  )
  found <- function(p) {
    p <- p[file.exists(p) & file.size(p) > 0]
    if (length(p)) p[[1]] else NA_character_
  }

  log <- file.path(out_dir, "assembler.log.txt")
  run(c("assemble", "--fq1", normalizePath(fq1), "--fq2", normalizePath(fq2),
        "--outprefix", id, "--workdir", work_dir, args), work_dir, log)
  fa <- found(Sys.glob(file.path(work_dir, paste0(id, ".*.result"),
                                 paste0(id, ".*.mitogenome.fa"))))

  contigs <- file.path(work_dir, "megahit", "megahit_out", "final.contigs.fa.reformatted.fa")
  if (is.na(fa) && !"--slow_search" %in% args && file.exists(contigs)) {
    cat("\nMitoPilot: the fast search found no mitogenome; tried the slow search",
        "(mitoz findmitoscaf --slow_search) on the MEGAHIT contigs.\n", file = log, append = TRUE)
    slow_dir <- file.path(work_dir, "slow_search")
    dir.create(slow_dir)
    keep <- c("--clade", "--requiring_taxa", "--genetic_code", "--thread_number",
              "--min_abundance", "--requiring_relax", "--profiles_dir", "--abundance_pattern")
    pick <- unlist(lapply(which(args %in% keep), function(j) args[j + 0:1]))
    slow_log <- file.path(work_dir, "slow_search.log")
    run(c("findmitoscaf", "--fastafile", contigs, "--outprefix", paste0(id, ".megahit"),
          "--workdir", slow_dir, pick, intersect("--filter_by_taxa", args),
          "--skip_read_mapping", "--slow_search"), slow_dir, slow_log)
    file.append(log, slow_log)
    fa <- found(file.path(slow_dir, paste0(id, ".megahit.result"),
                          paste0(id, ".megahit.mitogenome.fa")))
    cat(if (is.na(fa)) "MitoPilot: the slow search found nothing.\n"
        else "MitoPilot: the slow search found a mitogenome.\n", file = log, append = TRUE)
  }

  mitoz_format_assemblies(fa, id, out_dir, path_offset)
  # The full contig set outlives the scratch folder, for the pipeline's "Keep all contigs" step.
  # MEGAHIT's file is known; the other assemblers' names are a best guess.
  all_fa <- found(c(file.path(work_dir, "megahit", "megahit_out", "final.contigs.fa"),
                    Sys.glob(file.path(work_dir, "*", c("scaffolds.fasta", "contigs.fasta", "*.contig", "*.scafSeq")))))
  raw <- file.path(out_dir, "raw_contigs.fa")
  if (!is.na(all_fa) && !file.rename(all_fa, raw)) file.copy(all_fa, raw, overwrite = TRUE)
  file.create(file.path(out_dir, paste0(id, "_summary.txt")))
  reads <- c(fq1, fq2)
  tarball <- file.path(normalizePath(out_dir), paste0(id, "_reads.tar.gz"))
  tar <- tryCatch(
    processx::run("tar", c("-czhf", tarball,
                           rbind("-C", normalizePath(dirname(reads)), basename(reads))),
                  error_on_status = FALSE, stderr_to_stdout = TRUE),
    error = function(e) list(status = NA, stdout = conditionMessage(e))
  )
  if (!identical(tar$status, 0L)) {
    cat("\nMitoPilot: could not archive the reads (tar status ", tar$status, "):\n",
        tar$stdout, "\n", file = log, append = TRUE, sep = "")
    utils::tar(tarball, files = character(0), compression = "gzip", tar = "internal")
  }
  writeLines(paste(args, collapse = " "), file.path(out_dir, "opts.txt"))
  invisible(out_dir)
}
