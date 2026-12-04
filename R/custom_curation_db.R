#' Generate a custom curation database
#'
#' Generate a custom curation database from user-supplied table of translated (amino acid) mitochondrial gene sequences.
#' Requires a CSV file containing three columns: "SeqID" = unique name to be used for sequence,
#' "Gene" = name of gene,
#' and "FASTA" = name of fasta file containing the protein sequence.
#' Combines your sequences with the bundled Metazoa NCBI RefSeq data (Metazoa_RefSeq235).
#' Make sure to carefully consider what you are adding to the custom database.
#' You should only use high-confidence sequences.
#' Poor quality reference data will result in poorly curated gene models.
#'
#' Values in the "Gene" column of your CSV must match a gene in the base
#' database: atp0, atp6, atp8, cob, cox1, cox2, cox3, dpo, forf, horf, lagli,
#' msh1, mttb, nad1, nad2, nad3, nad4, nad4l, nad5, nad6, orf314.
#'
#' @param path Path to the project directory (default = current working directory)
#' @param genes_to_add Path to CSV file containing three columns: SeqID = unique name to be used for sequence, Gene = name of gene, FASTA = name of fasta file containing the sequence
#' @param gene_fasta_dir Path to directory containing your gene FASTA files, one file per sequence
#' @param path_to_makeblastdb Path to the makeblastdb program, or to the folder that holds it. Only necessary if makeblastdb is not already in your PATH
#' @param base_db Base NCBI RefSeq database. Only "Metazoa" (Metazoa_RefSeq235) is supported.
#'
#' @return The full path to the new database folder, invisibly.
#'
#' @export
#'

custom_curation_db <- function(path = ".",
                               genes_to_add = NULL,
                               gene_fasta_dir = NULL,
                               path_to_makeblastdb = NULL,
                               base_db = "Metazoa") {
  if (base_db != "Metazoa") {
    stop("base_db must be \"Metazoa\": custom curation databases are built on ",
         "Metazoa_RefSeq235 (the Chordata base is no longer supported)")
  }
  if (!dir.exists(path)) {
    stop("Project directory not found: '", path, "'")
  }
  if (is.null(genes_to_add) || !file.exists(genes_to_add)) {
    stop("genes_to_add CSV file not found: '", genes_to_add, "'")
  }
  if (is.null(gene_fasta_dir) || !dir.exists(gene_fasta_dir)) {
    stop("gene_fasta_dir folder not found: '", gene_fasta_dir, "'")
  }
  # full paths, so nothing below depends on the working directory
  path <- normalizePath(path)
  gene_fasta_dir <- normalizePath(gene_fasta_dir)

  # find makeblastdb
  if (is.null(path_to_makeblastdb)) {
    path_to_makeblastdb <- unname(Sys.which("makeblastdb"))
    if (path_to_makeblastdb == "") {
      stop(
        "`makeblastdb` was not found. Install NCBI BLAST+ and add its 'bin' ",
        "folder to your PATH, or give its location with path_to_makeblastdb."
      )
    }
  } else {
    # accept the folder that holds makeblastdb as well as the program itself
    if (dir.exists(path_to_makeblastdb)) {
      path_to_makeblastdb <- file.path(path_to_makeblastdb, "makeblastdb")
    }
    if (!file.exists(path_to_makeblastdb)) {
      stop("`makeblastdb` not found at: '", path_to_makeblastdb, "'")
    }
    if (file.access(path_to_makeblastdb, mode = 1) != 0) {
      stop("File found at '", path_to_makeblastdb, "', but it is not executable.")
    }
    path_to_makeblastdb <- normalizePath(path_to_makeblastdb)
  }
  message("Using `makeblastdb` at: ", path_to_makeblastdb)

  # read in user data
  data <- read.csv(genes_to_add, header = TRUE, strip.white = TRUE)

  # make sure user CSV contains the required columns
  missing_cols <- setdiff(c("SeqID", "Gene", "FASTA"), colnames(data))
  if (length(missing_cols) > 0) {
    stop("genes_to_add CSV must contain columns \"SeqID\", \"Gene\", and \"FASTA\". ",
         "Missing: ", paste(missing_cols, collapse = ", "))
  }
  if (nrow(data) == 0) {
    stop("genes_to_add CSV contains no rows")
  }

  # Validate unique ID
  if (any(duplicated(paste0(data$SeqID, data$Gene)))) {
    bad_IDs <- unique(data$SeqID[duplicated(paste0(data$SeqID, data$Gene))])
    stop("Duplicate values found in SeqID column: ", paste(bad_IDs, collapse = ", "))
  }

  # Validate unique FASTA files
  if (any(duplicated(data$FASTA))) {
    bad_IDs <- unique(data$FASTA[duplicated(data$FASTA)])
    stop("Duplicate values found in FASTA column: ", paste(bad_IDs, collapse = ", "))
  }

  # make sure every FASTA file is there before downloading anything
  fasta_paths <- file.path(gene_fasta_dir, data$FASTA)
  if (any(!file.exists(fasta_paths))) {
    stop("FASTA file(s) listed in the CSV were not found in '", gene_fasta_dir, "': ",
         paste(data$FASTA[!file.exists(fasta_paths)], collapse = ", "))
  }

  # create directory for the custom database; removed again if the build fails
  out_dir <- file.path(
    path, "custom_curation_dbs",
    strftime(as.POSIXlt(Sys.time(), "UTC"), "%Y-%m-%dT%H-%M-%S")
  )
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  finished <- FALSE
  on.exit(if (!finished) unlink(out_dir, recursive = TRUE), add = TRUE)

  # download the base curation database
  # Metazoa_RefSeq235 base (includes the rRNA featureNuc BLAST DBs, which carry
  # through to the custom database).
  URL <- "https://raw.githubusercontent.com/Smithsonian/MitoPilot/refs/heads/main/ref_dbs/Mitos2/Metazoa_RefSeq235.tar.gz"
  tarball <- file.path(out_dir, "Metazoa_RefSeq235.tar.gz")
  old_timeout <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(old_timeout), add = TRUE)
  dl <- tryCatch(download.file(url = URL, destfile = tarball, mode = "wb"),
                 error = function(e) conditionMessage(e))
  if (!identical(dl, 0L)) {
    stop("Could not download the base curation database from ", URL,
         if (is.character(dl)) paste0(": ", dl))
  }
  untar(tarball, exdir = out_dir)
  file.remove(tarball)
  orig_db_dir <- file.path(out_dir, "Metazoa_RefSeq235")
  prot_dir <- file.path(orig_db_dir, "featureProt")

  # check that gene names match the base database
  db_genes <- sub("\\.fas$", "", list.files(prot_dir, pattern = "\\.fas$"))
  user_genes <- unique(data$Gene)
  if (any(user_genes %nin% db_genes)) {
    stop("Unsupported values in the Gene column: ",
         paste(user_genes[user_genes %nin% db_genes], collapse = ", "),
         ". Gene must be one of: ", paste(db_genes, collapse = ", "))
  }

  # append sequences to existing FASTAs in the curation directory
  for (gene in user_genes) {
    message(paste0("processing ", gene))
    gene_fas <- file.path(prot_dir, paste0(gene, ".fas"))
    all_seqs <- Biostrings::readAAStringSet(gene_fas)
    data_sub <- data[data$Gene == gene, ]
    for (i in seq_len(nrow(data_sub))) {
      fasta_file_path <- file.path(gene_fasta_dir, data_sub$FASTA[i])
      new_seq <- tryCatch(
        Biostrings::readAAStringSet(fasta_file_path),
        error = function(e) {
          stop("Failed to read the FASTA file: ", fasta_file_path,
               ". Make sure this file is properly formatted and contains ",
               "amino acid (protein) sequence data", call. = FALSE)
        }
      )
      # make sure FASTA file contains only one sequence
      if (length(new_seq) != 1) {
        stop("Each FASTA file must contain exactly one sequence, found ",
             length(new_seq), " in ", fasta_file_path)
      }
      # drop a trailing stop symbol
      new_seq <- Biostrings::AAStringSet(sub("\\*$", "", as.character(new_seq)))
      if (grepl("^[ACGTUN]+$", toupper(as.character(new_seq)))) {
        stop("This looks like a nucleotide sequence, not amino acid (protein): ",
             fasta_file_path)
      }

      # rename sequence with SeqID
      names(new_seq) <- data_sub$SeqID[i]
      # combine with database
      all_seqs <- c(all_seqs, new_seq)
    }
    # write the new fasta file
    Biostrings::writeXStringSet(all_seqs, gene_fas)
    # make BLAST database
    res <- suppressWarnings(system2(
      path_to_makeblastdb,
      args = c("-dbtype", "prot", "-in", shQuote(gene_fas)),
      stdout = TRUE,
      stderr = TRUE
    ))
    if (!is.null(attr(res, "status"))) {
      stop("makeblastdb failed for ", gene, ":\n", paste(res, collapse = "\n"))
    }
  }

  # rename directory
  custom_db_dir <- paste0(orig_db_dir, "_custom")
  if (!file.rename(orig_db_dir, custom_db_dir)) {
    stop("Could not rename '", orig_db_dir, "' to '", custom_db_dir, "'")
  }
  finished <- TRUE

  message("FINISHED creating custom curation database")
  message("In the curation options, tick 'Use custom curation database' and enter this folder:")
  message(custom_db_dir)
  invisible(custom_db_dir)
}
