# Registry of every setting in the per-project settings sets, with the checks
# and database rewrites the settings windows and the command line share.

.OPTS_ENTREZ_DEFAULT <- "mitochondrion[Location]"
.OPTS_FASTP_BASE <- "--trim_poly_g --correction --detect_adapter_for_pe"

.opts_nd <- function(x) eval(formals(new_db)[[x]], environment(new_db))

.opts_tool <- function(tool) {
  paste0(" See the tool's own help: `mitopilot opts help ", tool, "`")
}

#' Stages with a settings set, for one project type
#' @param project_type "reads", "userAsmb", or "userAnnot"
#' @noRd
opts_stages <- function(project_type) {
  project_type <- match.arg(project_type, c("reads", "userAsmb", "userAnnot"))
  s <- data.frame(
    stage = c("pre", "assemble", "blast", "circularize", "find-mito",
              "annotate", "curate", "orf", "export"),
    table = c("pre_opts", "assemble_opts", "blast_opts", "circularize_opts",
              "find_mito_opts", "annotate_opts", "curate_opts", "orf_opts",
              "export_opts"),
    sample_table = c("preprocess", "assemble", "assemble", "assemble", "assemble",
                     "annotate", "annotate", "annotate", NA),
    switch_stage = c("assemble", "assemble", "assemble", "assemble", "assemble",
                     "annotate", "annotate", "annotate", NA),
    by_unit = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, FALSE),
    stringsAsFactors = FALSE
  )
  if (project_type != "userAsmb") {
    s <- s[!s$stage %in% c("circularize", "find-mito"), ]
  }
  rownames(s) <- NULL
  s
}

.opts_rows <- function(project_type) {
  reads <- project_type == "reads"
  annot <- project_type == "userAnnot"
  rows <- list()
  r <- function(stage, key, type, default, help, min = NA_real_, max = NA_real_,
                choices = NULL, when = NA_character_, column = key, on = TRUE,
                blank_ok = .opts_blank(default), required = FALSE) {
    if (!on) return(invisible())
    rows[[length(rows) + 1]] <<- list(
      stage = stage, key = key, column = column, type = type, choices = choices,
      min = min, max = max, when = when, help = help, default = default, blank_ok = blank_ok,
      required = required
    )
  }
  cpu <- function(stage, d) r(stage, "cpus", "int", d, "Number of CPUs for each task.", min = 1)
  mem <- function(stage, d) r(stage, "memory", "int", d, "Memory in GB for each task.", min = 1)
  asm_is <- function(a) paste0("assembler == '", a, "'")

  r("pre", "cpus", "int", 4L, "Number of CPUs for each task.", min = 1)
  mem("pre", 16L)
  r("pre", "fastp", "text", .fastp_set_dedup(.OPTS_FASTP_BASE, FALSE),
    paste0("Command-line flags passed to fastp, which trims adapters and filters low-quality reads.",
           .opts_tool("fastp")))
  r("pre", "dedup", "flag", FALSE,
    "Remove duplicate reads (fastp --dedup). Lowers depth; rewrites the fastp flags.", column = NA_character_)

  if (reads) {
    cpu("assemble", .opts_nd("assemble_cpus"))
    mem("assemble", .opts_nd("assemble_memory"))
    r("assemble", "getOrganelle", "text", .opts_nd("getOrganelle"),
      paste0("Extra command-line flags passed to GetOrganelle.", .opts_tool("getOrganelle")),
      when = asm_is("GetOrganelle"))
    r("assemble", "seeds_db", "text", .opts_nd("seeds_db"),
      "Seed database: reference sequences GetOrganelle uses to start recruiting mitochondrial reads.",
      when = asm_is("GetOrganelle"))
    r("assemble", "labels_db", "text", .opts_nd("labels_db"),
      "Label database: reference genes GetOrganelle uses to identify and extend mitochondrial contigs.",
      when = asm_is("GetOrganelle"))
    r("assemble", "assembler", "choice", "GetOrganelle",
      "GetOrganelle and MitoFinder build the mitogenome from reads; MapToRef maps reads to a reference mitogenome you supply.",
      choices = c("GetOrganelle", "MitoFinder", "MapToRef"))
    r("assemble", "mitofinder_db", "text", .opts_nd("mitofinder_db"),
      "Path to the MitoFinder reference database (GenBank .gb format) used to seed the assembly.",
      when = asm_is("MitoFinder"))
    r("assemble", "mitofinder", "text", .opts_nd("mitofinder"),
      paste0("Extra command-line flags passed to MitoFinder.", .opts_tool("mitofinder")),
      when = asm_is("MitoFinder"))
    r("assemble", "max_paths", "int", 10L,
      "Samples above the max paths or max scaffolds threshold are marked as failed.", min = 1)
    r("assemble", "max_scaffolds", "int", 10L,
      "Samples above the max paths or max scaffolds threshold are marked as failed.", min = 1)
  }
  r("assemble", "min_assembly_length", "int", 500L,
    "Scaffolds shorter than this length are stored, but left out of any further processing.", min = 1)
  r("assemble", "join_scaffolds", "flag", FALSE, "Automatically join multi-scaffold assemblies (Path 0).")
  if (reads) {
    r("assemble", "maptoref_mapper", "choice", "bowtie2",
      "Mapper for MapToRef: bowtie2 and bwa-mem for modern reads, bwa-aln for short or damaged reads.",
      choices = .mtr_mappers, when = asm_is("MapToRef"))
    r("assemble", "maptoref", "text", .mtr_default_bowtie2,
      paste0("Mapper flags. Blank uses the mapper's default. No quotes, dollar signs, backticks, or backslashes.",
             .opts_tool("bowtie2, bwa-mem, or bwa-aln")), when = asm_is("MapToRef"), blank_ok = TRUE)
    r("assemble", "maptoref_consensus", "text", .mtr_default_consensus,
      paste0("samtools consensus flags. Blank uses the default.", .opts_tool("samtools-consensus")),
      when = asm_is("MapToRef"), blank_ok = TRUE)
    r("assemble", "maptoref_iter", "int", 5L,
      "Maximum number of times reads are re-mapped to the new consensus. Distant reference: try 10 to 25.",
      min = 1, when = asm_is("MapToRef"))
  }

  r("blast", "run_blast", "flag", TRUE, "Run a BLAST reference search using the assembly as query.")
  r("blast", "entrez_query", "text", .OPTS_ENTREZ_DEFAULT,
    "Entrez query limiting remote BLAST hits. Used only with remote BLAST; blank restores the default.",
    when = "isTRUE(as.logical(run_blast)) && isTRUE(as.logical(remote_blast))", blank_ok = TRUE)
  r("blast", "taxids", "text", "",
    "Comma-separated numeric NCBI taxon IDs to restrict hits to (e.g. 7711 or 7711,6656). Blank for no restriction.",
    when = "isTRUE(as.logical(run_blast))")
  r("blast", "remote_blast", "flag", FALSE, "Search NCBI remotely instead of the local database.",
    when = "isTRUE(as.logical(run_blast))")
  r("blast", "remote_fallback", "flag", TRUE,
    "If the local search finds no significant hit, retry the search once against NCBI.",
    when = "isTRUE(as.logical(run_blast))")
  r("blast", "extra_opts", "text", "",
    paste0("Extra flags passed to blastn. Cannot override -outfmt, -max_hsps, or -max_target_seqs.",
           .opts_tool("blastn")), when = "isTRUE(as.logical(run_blast))")
  r("blast", "max_target_seqs", "int", 5L, "Number of top BLAST hits kept per sample (-max_target_seqs).",
    min = 1, max = 50, when = "isTRUE(as.logical(run_blast))")

  circ <- "isTRUE(as.logical(attempt))"
  r("circularize", "attempt", "flag", FALSE, "Attempt to circularize linear assemblies.",
    on = project_type == "userAsmb")
  r("circularize", "min_overlap", "int", 220L,
    "Shortest repeated end, in bases, that counts as a redundant copy rather than a repeat.",
    min = 0, when = circ, on = project_type == "userAsmb")
  r("circularize", "min_identity", "num", 99,
    "How similar the two ends must be to count as the same sequence (percent).",
    min = 0, max = 100, when = circ, on = project_type == "userAsmb")
  r("circularize", "min_junction_reads", "int", 5L,
    "The assembly stays linear unless at least this many reads cross the new junction.",
    min = 0, when = circ, on = project_type == "userAsmb")
  r("circularize", "min_overhang", "int", 30L,
    "Each junction read must reach at least this many bases past the junction on both sides.",
    min = 0, when = circ, on = project_type == "userAsmb")
  r("circularize", "cpus", "int", 4L, "Number of CPUs for each task.", min = 1, on = project_type == "userAsmb")
  r("circularize", "memory", "int", 8L, "Memory in GB for each task.", min = 1, on = project_type == "userAsmb")

  fm <- "isTRUE(as.logical(attempt))"
  r("find-mito", "attempt", "flag", FALSE, "Search the assembly for mitochondrial contigs.",
    on = project_type == "userAsmb")
  r("find-mito", "mitofinder_db", "text", NA_character_,
    "GenBank (.gb) database used to confirm candidate contigs. Required while the search is on.",
    when = fm, on = project_type == "userAsmb")
  r("find-mito", "min_contig_length", "int", 500L,
    "Contigs shorter than this are never searched.", min = 0, when = fm, on = project_type == "userAsmb")
  r("find-mito", "min_identity", "num", 70, "Minimum BLAST identity (percent).",
    min = 0, max = 100, when = fm, on = project_type == "userAsmb")
  r("find-mito", "min_aligned_length", "int", 300L, "Minimum aligned length in bases.",
    min = 0, when = fm, on = project_type == "userAsmb")
  r("find-mito", "min_aligned_fraction", "num", 0.5,
    "Minimum fraction of the contig that aligns. Filters out NUMTs.",
    min = 0, max = 1, when = fm, on = project_type == "userAsmb")
  r("find-mito", "max_candidates", "int", 20L, "Only the best candidates go to MitoFinder.",
    min = 0, when = fm, on = project_type == "userAsmb")
  r("find-mito", "min_genes", "int", 3L,
    "A candidate is confirmed once it carries at least this many mitochondrial genes.",
    min = 0, when = fm, on = project_type == "userAsmb")
  r("find-mito", "cpus", "int", 4L, "Number of CPUs for each task.", min = 1, on = project_type == "userAsmb")
  r("find-mito", "memory", "int", 8L, "Memory in GB for each task.", min = 1, on = project_type == "userAsmb")

  cpu("annotate", .opts_nd("annotate_cpus"))
  mem("annotate", .opts_nd("annotate_memory"))
  r("annotate", "ref_db", "text", .opts_nd("annotate_ref_db"),
    paste0("MITOS2 reference database to annotate against; pick the clade closest to your samples. ",
           "The app suggests ", paste(MITOS2_REF_DBS, collapse = " and "), "."), required = TRUE)
  r("annotate", "use_mitos", "flag", TRUE, "Run MITOS2.")
  r("annotate", "mitos_opts", "text", .opts_nd("mitos_opts"),
    paste0("Extra command-line flags passed to MITOS2.", .opts_tool("mitos")), when = "isTRUE(as.logical(use_mitos))")
  r("annotate", "use_mitos_best", "flag", TRUE, "Keep only the best-scoring MITOS2 hit for each gene.",
    when = "isTRUE(as.logical(use_mitos))")
  r("annotate", "rescue_no_trna", "flag", TRUE, "Rescue rRNAs and PCGs lost to tRNA overlap.",
    when = "isTRUE(as.logical(use_mitos))")
  r("annotate", "run_tools", "flag", FALSE,
    "Run annotation tools on the imported annotations. At least one tool must be on.", on = annot)
  r("annotate", "use_trnaScan", "flag", TRUE, "Run tRNAscan-SE.")
  r("annotate", "trnaScan_opts", "text", .opts_nd("trnaScan_opts"),
    paste0("Extra command-line flags passed to tRNAscan-SE.", .opts_tool("trnaScan-SE")),
    when = "isTRUE(as.logical(use_trnaScan))")
  r("annotate", "arwen_opts", "text", .opts_nd("arwen_opts"),
    paste0("Extra command-line flags passed to ARWEN.", .opts_tool("arwen")),
    when = "isTRUE(as.logical(use_arwen))")
  r("annotate", "use_arwen", "flag", FALSE, "Run ARWEN.")
  r("annotate", "aragorn_opts", "text", .opts_nd("aragorn_opts"),
    paste0("Extra command-line flags passed to ARAGORN.", .opts_tool("aragorn")),
    when = "isTRUE(as.logical(use_aragorn))")
  r("annotate", "use_aragorn", "flag", FALSE, "Run ARAGORN.")
  r("annotate", "use_mitofinder", "flag", FALSE, "Run MitoFinder for annotation.")
  umf <- "isTRUE(as.logical(use_mitofinder))"
  r("annotate", "mitofinder_db", "text", NA_character_,
    "GenBank-format (.gb) reference used by MitoFinder to identify genes. Blank for none.", when = umf)
  r("annotate", "mitofinder_new_genes", "flag", FALSE, "Let MitoFinder report new genes.", when = umf)
  r("annotate", "mitofinder_allow_introns", "flag", FALSE, "Let MitoFinder report introns.", when = umf)
  r("annotate", "mitofinder_opts", "text", "",
    paste0("Extra command-line flags passed to MitoFinder.", .opts_tool("mitofinder")), when = umf)
  r("annotate", "start_gene", "choice", if (annot) NA_character_ else "trnF",
    "Circular mitogenomes are rotated to begin at this gene. Blank for no rotation.",
    choices = c("", MITO_GENE_CHOICES))
  r("annotate", "coverage_trim", "flag", !annot,
    "Remove poorly supported bases at the ends of linear contigs based on read depth.")
  r("annotate", "feature_trim", "flag", TRUE,
    "Trim linear contig ends that extend past the outermost annotated gene features.")
  r("annotate", "ref_based_rc", "flag", FALSE,
    "Reverse-complement the assembly to match the reference orientation.")
  r("annotate", "retain_low_conf_trna", "flag", FALSE,
    "Keep predicted tRNAs whose anticodon could not be confidently determined.")

  r("curate", "cpus", "int", .opts_nd("curate_cpus"), "Number of CPUs for each task.", min = 1)
  r("curate", "memory", "int", .opts_nd("curate_memory"), "Memory in GB for each task.", min = 1)
  r("curate", "max_blast_hits", "int", 10L,
    "Maximum number of reference BLAST hits per gene used when validating and curating annotations.",
    min = 1, max = 1000)
  r("curate", "custom_db", "text", "",
    "Full path to a custom curation database folder. Blank uses the bundled database.", column = NA_character_)
  r("curate", "target", "choice", .opts_nd("curate_target"),
    "Taxonomic ruleset of expected genes and naming conventions used to curate annotations.",
    choices = names(RULESET_MAP))
  r("curate", "genetic_code", "choice", "auto",
    "NCBI translation table for protein-coding genes. auto takes it from the ruleset.",
    choices = unname(gcode_choices()))
  r("curate", "linear_complete", "flag", FALSE, "Treat linear assemblies as complete.")

  r("orf", "use_orffinder", "flag", FALSE, "Run the ORF finder step.")
  r("orf", "cpus", "int", 4L, "Number of CPUs for each task.", min = 1)
  r("orf", "memory", "int", 8L, "Memory in GB for each task.", min = 1)
  of <- "isTRUE(as.logical(use_orffinder))"
  r("orf", "orffinder_opts", "text", "-s 1",
    paste0("Extra command-line flags passed to ORFfinder.", .opts_tool("orffinder")), when = of)
  r("orf", "orf_min_len", "int", 300L, "Minimum ORF length in bases.", min = 30, when = of)
  r("orf", "orf_max_overlap", "num", 0.1, "Maximum overlap between ORFs, as a fraction.",
    min = 0, max = 1, when = of)
  r("orf", "orf_nested", "flag", FALSE,
    "Also report ORFs that fall inside or overlap another ORF, rather than only the longest one per region.",
    when = of)

  r("export", "fasta_header", "text", DEFAULT_FASTA_HEADER, "FASTA header template for the full mitogenome.")
  r("export", "fasta_header_gene", "text", DEFAULT_FASTA_HEADER_GENE,
    "FASTA header template for single-gene exports.", when = "isTRUE(as.logical(gene_export))")
  r("export", "start_aa", "int", 10L, "Amino acids checked at the start of each protein-coding gene.", min = 1)
  r("export", "stop_aa", "int", 10L, "Amino acids checked at the end of each protein-coding gene.", min = 1)
  r("export", "ident_pct", "num", 60, "Minimum percent identity for the amino acid alignment checks.",
    min = 1, max = 100)
  r("export", "aa_alignments", "flag", TRUE, "Include amino acid alignments in the export.")
  r("export", "gene_export", "flag", FALSE, "Also export individual genes.")
  rows
}

#' One row per setting for a project type
#' @param project_type "reads", "userAsmb", or "userAnnot"
#' @noRd
opts_registry <- function(project_type) {
  project_type <- match.arg(project_type, c("reads", "userAsmb", "userAnnot"))
  rows <- .opts_rows(project_type)
  chr <- function(f) vapply(rows, function(x) as.character(x[[f]]), "")
  reg <- data.frame(
    stage = chr("stage"), key = chr("key"), column = chr("column"), type = chr("type"),
    min = vapply(rows, function(x) as.numeric(x$min), 0),
    max = vapply(rows, function(x) as.numeric(x$max), 0),
    when = chr("when"), help = chr("help"), blank_ok = vapply(rows, function(x) isTRUE(x$blank_ok), NA),
    required = vapply(rows, function(x) isTRUE(x$required), NA), stringsAsFactors = FALSE
  )
  reg$choices <- lapply(rows, function(x) x$choices)
  reg$default <- lapply(rows, function(x) x$default)
  reg[c("stage", "key", "column", "type", "choices", "min", "max", "when", "help", "default", "blank_ok", "required")]
}

#' @param proj list with at least `con`, an open connection to the project database
#' @noRd
opts_project_type <- function(proj) {
  if (is_user_annot(proj$con)) "userAnnot" else if (is_user_asmb(proj$con)) "userAsmb" else "reads"
}

.opts_truthy <- function(x) {
  if (is.null(x) || length(x) != 1 || is.na(x)) return(FALSE)
  if (is.character(x)) tolower(x) %in% c("1", "true", "yes", "on") else isTRUE(as.logical(x))
}

.opts_blank <- function(x) {
  is.null(x) || length(x) == 0 || is.na(x[1]) || !nzchar(trimws(as.character(x[1])))
}

.opts_check_type <- function(v, type) {
  if (length(v) != 1 || is.na(v)) return("must be a single value")
  switch(type,
    int = if (!(is.numeric(v) && is.finite(v) && v == round(v) && abs(v) <= .Machine$integer.max)) {
      "must be a whole number"
    },
    num = if (!(is.numeric(v) && is.finite(v))) "must be a number",
    flag = if (!(is.logical(v) || (is.numeric(v) && v %in% 0:1))) "must be yes or no",
    text = if (!is.character(v)) "must be text",
    choice = NULL
  )
}

.opts_registry_checks <- function(stage, values, reg) {
  out <- character()
  for (k in setdiff(names(values), if (stage %in% c("annotate", "curate")) "ref_dir")) {
    row <- reg[reg$key == k, ]
    if (nrow(row) == 0) {
      out <- c(out, sprintf("%s: unknown setting '%s'. Valid settings: %s",
                            stage, k, paste(reg$key, collapse = ", ")))
      next
    }
    v <- values[[k]]
    if (row$required && .opts_blank(v)) {
      out <- c(out, sprintf("%s %s: cannot be blank", stage, k))
      next
    }
    err <- .opts_check_type(v, row$type)
    if (!is.null(err)) {
      out <- c(out, sprintf("%s %s: %s, got '%s'", stage, k, err, paste(v, collapse = ",")))
    } else if (row$type %in% c("int", "num")) {
      lo <- if (is.na(row$min)) -Inf else row$min
      hi <- if (is.na(row$max)) Inf else row$max
      if (v < lo || v > hi) {
        rng <- if (is.infinite(hi)) paste("at least", lo) else paste(lo, "to", hi)
        out <- c(out, sprintf("%s %s: %s is out of range (allowed: %s)", stage, k, v, rng))
      }
    } else if (row$type == "choice" && !as.character(v) %in% row$choices[[1]]) {
      shown <- row$choices[[1]]
      out <- c(out, sprintf("%s %s: '%s' is not a valid choice. Valid choices: %s",
                            stage, k, v, paste0("'", shown, "'", collapse = ", ")))
    }
  }
  out
}

# Alert text of the checks the settings windows run today. Cross-field checks
# read only `values`, so callers pass the full merged set of values; a missing
# assembler counts as MapToRef. With `changed`, only the checks that read one
# of those keys run.
.opts_app_checks <- function(stage, values, proj, project_type, changed = NULL) {
  txt <- function(k) if (.opts_blank(values[[k]])) "" else as.character(values[[k]])
  use <- function(...) is.null(changed) || any(c(...) %in% changed)
  switch(stage,
    assemble = if (!use("assembler", "maptoref", "maptoref_consensus") ||
                   !identical(values[["assembler"]] %||% "MapToRef", "MapToRef") ||
                   !grepl(.mtr_bad_chars_re, paste(txt("maptoref"), txt("maptoref_consensus")))) {
      character()
    } else {
      paste("The mapper and samtools consensus values",
            "are passed through a shell call, so they cannot",
            "contain a quote, dollar sign, backtick, or backslash.")
    },
    blast = {
      taxids <- paste(trimws(strsplit(trimws(txt("taxids")), ",")[[1]]), collapse = ",")
      if (use("taxids") && nzchar(taxids) && !grepl("^[0-9]+(,[0-9]+)*$", taxids)) {
        paste0(
          "Enter comma-separated numeric NCBI taxon IDs (e.g. 7711 or ",
          "7711,6656), or leave the field blank. Look up IDs at ",
          "https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi"
        )
      }
    },
    curate = c(
      if (use("target") && !is.null(values[["target"]]) && !isTRUE(values[["target"]] %in% names(RULESET_MAP))) {
        "Select a curation ruleset before saving these options."
      },
      # NA: custom database chosen, no path given
      if (use("custom_db") && (isTRUE(is.na(values[["custom_db"]])) || !.opts_blank(values[["custom_db"]]))) {
        curate_db_fields(TRUE, values[["custom_db"]] %|NA|% "", "")$error
      }
    ),
    `find-mito` = {
      db <- trimws(txt("mitofinder_db"))
      if (use("attempt", "mitofinder_db") && .opts_truthy(values[["attempt"]]) && (!nzchar(db) || !file.exists(db))) {
        paste0(
          "The mitogenome search confirms candidates with MitoFinder, which needs ",
          "a GenBank reference database. Build one for your clade with ",
          "custom_assembly_db(db_type = \"mitofinder\") and enter the path to its ",
          ".gb file."
        )
      }
    },
    annotate = if (use("run_tools", ANNOTATE_TOOL_COLS) && project_type == "userAnnot" && .opts_truthy(values[["run_tools"]]) &&
                   !any(vapply(ANNOTATE_TOOL_COLS, function(x) .opts_truthy(values[[x]]), logical(1)))) {
      "Turn on at least one tool, or switch off Run annotation tools."
    }
  )
}

#' Problems with a set of settings values
#'
#' With `strict = FALSE` only the checks the settings windows run today.
#' @param proj list with at least `con`, an open connection to the project database
#' @param changed NULL, or the keys a partial edit changes: only the cross-field
#'   checks that read one of them run
#' @return character vector of problems, empty when valid
#' @noRd
opts_check <- function(stage, values, proj, strict = TRUE, changed = NULL) {
  reg <- opts_registry(opts_project_type(proj))
  reg <- reg[reg$stage == stage, ]
  if (nrow(reg) == 0) {
    return(sprintf("Unknown settings stage '%s' for this project.", stage))
  }
  problems <- as.character(.opts_app_checks(stage, values, proj, opts_project_type(proj), changed))
  if (strict) problems <- c(problems, .opts_registry_checks(stage, values, reg))
  problems
}

# A custom curation database path as stored: trimmed, no trailing slash
.opts_custom_path <- function(x) sub("/+$", "", trimws(x))

#' Values of a set after a partial edit, both lists keyed by registry key
#'
#' `values` win over `base`. The fastp text decides dedup unless dedup itself is
#' given, and a new mapper replaces the old mapper's default flags unless flags
#' are given.
#' @noRd
opts_merge <- function(stage, base, values) {
  m <- base
  for (k in names(values)) if (!is.null(values[[k]])) m[k] <- list(values[[k]])
  if (stage == "pre") {
    dedup <- .opts_truthy(values[["dedup"]] %||% grepl("(^|\\s)--dedup(\\s|$)", m[["fastp"]]))
    m$fastp <- .fastp_set_dedup(m[["fastp"]], dedup)
    m$dedup <- dedup
  }
  if (stage == "assemble" && is.null(values[["maptoref"]]) && !is.null(values[["maptoref_mapper"]])) {
    was <- base[["maptoref_mapper"]]
    now <- m[["maptoref_mapper"]]
    if (length(was) == 1 && !is.na(was) && !identical(was, now) && isTRUE(now %in% names(.mtr_mapper_defaults)) &&
        isTRUE(trimws(m[["maptoref"]]) %in% .mtr_mapper_defaults)) {
      m$maptoref <- .mtr_mapper_defaults[[now]]
    }
  }
  m
}

#' Database column values for a settings set, with every save-time rewrite applied
#'
#' Keys absent from `values` take `current` (the stored row), else the default.
#' A curation set keeps its stored custom database, unchecked, unless `values`
#' gives a different `custom_db`.
#' @param current NULL, a list, or a one-row data frame
#' @param proj list with at least `con`, an open connection to the project database
#' @return named list of column values ready to write
#' @noRd
opts_derive <- function(stage, values, proj, current = NULL) {
  ptype <- opts_project_type(proj)
  reg <- opts_registry(ptype)
  reg <- reg[reg$stage == stage, ]
  base <- list()
  for (i in seq_len(nrow(reg))) {
    base[reg$key[i]] <- list((if (!is.na(reg$column[i])) current[[reg$column[i]]]) %||% reg$default[[i]])
  }
  v <- opts_merge(stage, base, values[intersect(names(values), reg$key)])
  for (k in names(v)) {
    t <- reg$type[reg$key == k]
    v[[k]] <- switch(t,
      int = suppressWarnings(as.integer(floor(as.numeric(v[[k]]) + 0.5))), num = as.numeric(v[[k]]),
      flag = as.integer(.opts_truthy(v[[k]])), as.character(v[[k]])
    )
  }
  out <- v
  if (stage == "pre") out$dedup <- NULL
  if (stage == "assemble" && ptype == "reads") {
    if (.opts_blank(v$maptoref)) out$maptoref <- .mtr_mapper_defaults[[v$maptoref_mapper]]
    if (.opts_blank(v$maptoref_consensus)) out$maptoref_consensus <- .mtr_default_consensus
    if (is.na(v$maptoref_iter)) out$maptoref_iter <- 5L
    out$maptoref_ref <- NA_character_
    out$maptoref_topology <- NA_character_
  }
  if (stage == "blast" && !(.opts_truthy(v$remote_blast) && !.opts_blank(v$entrez_query))) {
    out$entrez_query <- .OPTS_ENTREZ_DEFAULT
  }
  if (stage == "blast") {
    out$taxids <- paste(trimws(strsplit(trimws(v$taxids), ",")[[1]]), collapse = ",")
  }
  if (stage == "find-mito" && !is.null(values[["mitofinder_db"]]) && !is.na(values[["mitofinder_db"]][1])) {
    out$mitofinder_db <- trimws(as.character(values[["mitofinder_db"]]))
  }
  if (stage == "annotate") {
    if (.opts_blank(v$mitofinder_db)) out$mitofinder_db <- NA_character_
    if (.opts_blank(v$start_gene)) out$start_gene <- NA_character_
    if (ptype != "userAnnot") out$run_tools <- 1L
    out$ref_dir <- values[["ref_dir"]] %||% current[["ref_dir"]] %||% DBI::dbGetQuery(
      proj$con, "SELECT ref_dir FROM annotate_opts WHERE annotate_opts = 'default'")$ref_dir[1]
  }
  if (stage == "curate") {
    if (.opts_blank(v$genetic_code) || v$genetic_code == "auto") {
      out$genetic_code <- NA_integer_
    } else {
      out$genetic_code <- as.integer(v$genetic_code)
    }
    cur_custom <- !is.null(current) && curate_db_is_custom(current[["ref_db"]])
    given <- values[["custom_db"]]
    if (cur_custom && (is.null(given) || identical(.opts_custom_path(given),
                                                   file.path(current[["ref_dir"]], current[["ref_db"]])))) {
      out$ref_dir <- current[["ref_dir"]]
      out$ref_db <- current[["ref_db"]]
    } else {
      custom <- values[["custom_db"]] %||% ""
      bundled <- if (!is.null(values[["ref_dir"]])) {
        values[["ref_dir"]]
      } else if (!is.null(current) && !cur_custom) {
        current[["ref_dir"]]
      } else {
        DBI::dbGetQuery(proj$con, "SELECT ref_dir FROM annotate_opts ORDER BY rowid LIMIT 1")$ref_dir[1]
      }
      ref <- curate_db_fields(!.opts_blank(custom), custom, bundled_dir = bundled)
      if (!is.null(ref$error)) stop(ref$error, call. = FALSE)
      out$ref_dir <- ref$ref_dir
      out$ref_db <- ref$ref_db
    }
    out$custom_db <- NULL
  }
  out
}
