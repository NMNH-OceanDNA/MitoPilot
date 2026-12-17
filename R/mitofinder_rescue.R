#' Fold mitochondrial gene name spellings to one key
#'
#' @param x gene names as written in a reference (e.g. "COI", "NAD4L")
#'
#' @return one of the 13 protein genes, `rrnL` or `rrnS`; NA for anything else
#'
#' @noRd
mito_gene_key <- function(x) {
  k <- toupper(gsub("[^A-Za-z0-9]", "", x))
  roman <- c(I = "1", II = "2", III = "3", IV = "4", IVL = "4L", V = "5", VI = "6")
  num <- function(s) ifelse(s %in% names(roman), roman[s], s)
  out <- rep(NA_character_, length(k))
  n <- "(1|2|3|4L|4|5|6|III|II|IVL|IV|VI|V|I)"

  cox <- regmatches(k, regexec(paste0("^(COX?|CYTOCHROMEC?OXIDASESUBUNIT)", n, "$"), k))
  nd <- regmatches(k, regexec(paste0("^(NADHDEHYDROGENASESUBUNIT|NADH|NAD|NDH|ND)", n, "$"), k))
  for (i in seq_along(k)) {
    if (length(cox[[i]]) && num(cox[[i]][3]) %in% c("1", "2", "3")) {
      out[i] <- paste0("COX", num(cox[[i]][3]))
    } else if (length(nd[[i]])) {
      out[i] <- paste0("ND", num(nd[[i]][3]))
    }
  }
  out[grepl("^(CYTB|COB|CYTOCHROMEB)$", k)] <- "CYTB"
  out[grepl("^(ATP|ATPASE|ATPSYNTHASEF0SUBUNIT)6$", k)] <- "ATP6"
  out[grepl("^(ATP|ATPASE|ATPSYNTHASEF0SUBUNIT)8$", k)] <- "ATP8"
  out[grepl("^(RRNL|RNL|LRRNA|16S(RRNA|RIBOSOMALRNA)?|LARGESUBUNITRIBOSOMALRNA)$", k)] <- "rrnL"
  out[grepl("^(RRNS|RNS|SRRNA|12S(RRNA|RIBOSOMALRNA)?|SMALLSUBUNITRIBOSOMALRNA)$", k)] <- "rrnS"
  out
}

#' Pick mitochondrial contigs from a sensitive MitoFinder search
#'
#' Used when MitoFinder's own search found no mitochondrial contig. A contig is
#' kept when it matches enough different standard mitochondrial genes and its
#' length is plausible for a mitogenome or a large piece of one.
#'
#' @param hits data frame of BLAST tabular hits with columns `qseqid`
#'   (`ACCESSION@GENE`), `sseqid` (contig) and `bitscore`; NULL for no hits
#' @param contig_lengths named integer vector of contig lengths, names matching
#'   `sseqid`
#' @param min_genes Different standard genes a contig must match (default = 3)
#' @param min_length,max_length Contig length limits in bp (default = 1000,
#'   25000)
#'
#' @return data frame with one row per contig that had a hit: `contig`,
#'   `length`, `n_genes`, `genes`, `best_bitscore`, `keep`; best first
#'
#' @export
mitofinder_rescue_pick <- function(hits, contig_lengths, min_genes = 3,
                                   min_length = 1000, max_length = 25000) {
  empty <- data.frame(
    contig = character(), length = integer(), n_genes = integer(),
    genes = character(), best_bitscore = numeric(), keep = logical()
  )
  if (is.null(hits) || nrow(hits) == 0) {
    return(empty)
  }
  gene <- mito_gene_key(sub(".*@", "", hits$qseqid))
  rows <- lapply(split(seq_len(nrow(hits)), hits$sseqid), function(i) {
    g <- sort(unique(stats::na.omit(gene[i])))
    contig <- hits$sseqid[i[1]]
    data.frame(
      contig = contig,
      length = as.integer(contig_lengths[[contig]]),
      n_genes = length(g),
      genes = paste(g, collapse = ";"),
      best_bitscore = max(hits$bitscore[i])
    )
  })
  res <- do.call(rbind, rows)
  res$keep <- res$n_genes >= min_genes & res$length >= min_length & res$length <= max_length
  res <- res[order(-res$n_genes, -res$best_bitscore), ]
  rownames(res) <- NULL
  res
}

#' Assembly left behind by a first MitoFinder pass
#'
#' @param mf_dir MitoFinder's per-sample output folder
#' @param id sample ID (MitoFinder job name)
#'
#' @return path to the contigs, NA when there is no usable assembly
#'
#' @noRd
rescue_assembly_file <- function(mf_dir, id) {
  lnk <- list.files(mf_dir, pattern = paste0("^", id, "_link_.*\\.scafSeq$"), full.names = TRUE)
  lnk <- lnk[file.exists(lnk) & file.size(lnk) > 0]
  if (length(lnk) == 0) NA_character_ else lnk[1]
}

#' Contig size limits from a MitoFinder options string
#'
#' @param opts the user's extra MitoFinder options, as one string
#'
#' @return c(min, max) in bp, MitoFinder's defaults when not given
#'
#' @noRd
rescue_size_limits <- function(opts) {
  get <- function(flag, default) {
    m <- regmatches(opts, regexec(paste0("--", flag, "-contig-size[ =]+([0-9]+)"), opts))[[1]]
    if (length(m) > 1) as.numeric(m[2]) else default
  }
  c(get("min", 1000), get("max", 25000))
}

#' Folder holding MitoFinder's own files
#'
#' The program on the PATH can be a wrapper script (no-container installs), in
#' which case the real folder is the one the wrapper points at.
#'
#' @param mitofinder path to the `mitofinder` program
#'
#' @return folder holding `Mitofinder.config` and `blast/bin`
#'
#' @noRd
mitofinder_home <- function(mitofinder) {
  d <- dirname(mitofinder)
  if (file.exists(file.path(d, "Mitofinder.config"))) {
    return(d)
  }
  txt <- if (file.exists(mitofinder)) readLines(mitofinder, n = 20, warn = FALSE) else character()
  hit <- as.character(unlist(regmatches(txt, gregexpr("[^\"' ]+/mitofinder(?=[\"' ]|$)", txt, perl = TRUE))))
  hit <- dirname(hit)
  hit <- hit[file.exists(file.path(hit, "Mitofinder.config"))]
  if (length(hit)) hit[1] else d
}

#' BLAST folder whose blastn defaults to the sensitive task
#'
#' @param dir folder to create
#' @param real_bin folder holding the real BLAST programs
#'
#' @return `dir` with a trailing slash
#'
#' @noRd
rescue_blast_stub <- function(dir, real_bin) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  real_bin <- normalizePath(real_bin)
  progs <- setdiff(list.files(real_bin), "blastn")
  file.symlink(file.path(real_bin, progs), file.path(dir, progs))
  stub <- file.path(dir, "blastn")
  writeLines(c(
    "#!/bin/bash",
    sprintf(
      'case " $* " in *" -task "*) exec %1$s/blastn "$@";; *) exec %1$s/blastn -task blastn "$@";; esac',
      real_bin
    )
  ), stub)
  Sys.chmod(stub, "755")
  paste0(normalizePath(dir), "/")
}

#' Second, sensitive search for a MitoFinder run that found no mitogenome
#'
#' MitoFinder picks mitochondrial contigs with a strict DNA search that misses
#' groups far from every reference. This searches the first pass's contigs
#' again in a sensitive mode, keeps the contigs [mitofinder_rescue_pick()]
#' accepts, and has MitoFinder finish them (circularity, output files). All
#' files go under `mf_dir/rescue/`. It never throws: failures are logged to
#' `rescue/rescue.log` and returned as a status.
#'
#' @param mf_dir MitoFinder's per-sample output folder from the first pass
#' @param id sample ID (MitoFinder job name)
#' @param ref_gb MitoFinder reference GenBank file
#' @param genetic_code NCBI genetic code
#' @param cpus threads (default = 1)
#' @param memory memory in GB passed to MitoFinder (default = 8)
#' @param min_genes see [mitofinder_rescue_pick()] (default = 3)
#' @param mitofinder_opts the user's extra MitoFinder options; only
#'   `--min-contig-size` and `--max-contig-size` are used (default = "")
#' @param mitofinder path to the `mitofinder` program
#'
#' @return invisibly, a list with `status` ("skipped", "none_kept",
#'   "finish_failed", "rescued" or "error"), `n_hit_contigs`, `n_kept` and
#'   `final_dir`
#'
#' @export
mitofinder_rescue <- function(mf_dir, id, ref_gb, genetic_code, cpus = 1, memory = 8,
                              min_genes = 3, mitofinder_opts = "",
                              mitofinder = Sys.which("mitofinder")) {
  size <- rescue_size_limits(paste(mitofinder_opts, collapse = " "))
  out <- list(status = "skipped", n_hit_contigs = 0L, n_kept = 0L, final_dir = NA_character_)
  assembly <- rescue_assembly_file(mf_dir, id)
  genes <- file.path(mf_dir, "contig_id_database.fasta")
  if (is.na(assembly) || !file.exists(genes) || file.size(genes) == 0) {
    return(invisible(out))
  }
  mf_dir <- normalizePath(mf_dir)
  ref_gb <- normalizePath(ref_gb, mustWork = FALSE)
  rescue <- file.path(mf_dir, "rescue")
  dir.create(rescue, showWarnings = FALSE)
  log <- file.path(rescue, "rescue.log")
  say <- function(...) cat(..., "\n", sep = "", file = log, append = TRUE)
  run <- function(cmd, args) {
    res <- tryCatch(
      suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE)),
      error = function(e) stop("could not run ", cmd, call. = FALSE)
    )
    status <- attr(res, "status") %||% 0L
    if (status != 0) stop(basename(cmd), " failed:\n", paste(utils::tail(res, 20), collapse = "\n"))
    res
  }

  tryCatch(
    {
      home <- mitofinder_home(mitofinder)
      real_bin <- file.path(home, "blast", "bin")
      contigs <- Biostrings::readDNAStringSet(assembly)
      names(contigs) <- sub("\\s.*", "", names(contigs))
      contigs <- contigs[Biostrings::width(contigs) >= size[1]]
      hits <- NULL
      if (length(contigs) > 0) {
        db <- file.path(rescue, "contigs_1kb.fasta")
        Biostrings::writeXStringSet(contigs, db)
        run(file.path(real_bin, "makeblastdb"), c("-in", db, "-dbtype", "nucl"))
        hits_fn <- file.path(rescue, "hits.tsv")
        run(file.path(real_bin, "blastn"), c(
          "-task", "blastn", "-query", genes, "-db", db, "-evalue", "1e-5",
          "-outfmt", "6", "-num_threads", cpus, "-out", hits_fn
        ))
        if (file.size(hits_fn) > 0) {
          hits <- utils::read.delim(hits_fn, header = FALSE)[, c(1, 2, 12)]
          names(hits) <- c("qseqid", "sseqid", "bitscore")
        }
      }
      picked <- mitofinder_rescue_pick(
        hits, stats::setNames(Biostrings::width(contigs), names(contigs)),
        min_genes = min_genes, min_length = size[1], max_length = size[2]
      )
      utils::write.csv(picked, file.path(rescue, "candidates.csv"), row.names = FALSE)
      out$n_hit_contigs <- nrow(picked)
      out$n_kept <- sum(picked$keep)
      say(sprintf(
        "Sensitive search: %d contigs with hits, %d kept (at least %d genes).",
        out$n_hit_contigs, out$n_kept, min_genes
      ))
      if (out$n_kept == 0) {
        out$status <- "none_kept"
        return(invisible(out))
      }

      Biostrings::writeXStringSet(contigs[picked$contig[picked$keep]], file.path(rescue, "picked.fasta"))
      stub <- rescue_blast_stub(file.path(rescue, "blast_bin"), real_bin)
      cfg <- readLines(file.path(home, "Mitofinder.config"))
      cfg[grepl("^blastfolder\\s*=", cfg)] <- paste("blastfolder =", stub)
      writeLines(cfg, file.path(rescue, "Mitofinder.config"))
      owd <- setwd(rescue)
      on.exit(setwd(owd), add = TRUE)
      mf_log <- suppressWarnings(system2(mitofinder, c(
        "--ignore", "-j", id, "-a", "picked.fasta", "-r", ref_gb, "-o", genetic_code,
        "-p", cpus, "-m", memory, "-c", "Mitofinder.config",
        "--min-contig-size", size[1], "--max-contig-size", size[2]
      ), stdout = TRUE, stderr = TRUE))
      setwd(owd)
      say(paste(mf_log, collapse = "\n"))
      final <- Sys.glob(file.path(rescue, id, "*_Final_Results"))
      found <- list.files(final, pattern = "mtDNA_contig.*\\.fasta$")
      if (any(!grepl("genes", found))) {
        out$status <- "rescued"
        out$final_dir <- final[1]
      } else {
        out$status <- "finish_failed"
        say("MitoFinder did not accept the kept contigs.")
      }
      invisible(out)
    },
    error = function(e) {
      say("Sensitive search stopped: ", conditionMessage(e))
      out$status <- "error"
      invisible(out)
    }
  )
}
