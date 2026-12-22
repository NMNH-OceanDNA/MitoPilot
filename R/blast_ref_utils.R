#' Resolve the reference accession for one assembly unit
#'
#' Single source of truth for "which reference is this scaffold compared against",
#' shared by the Annotate table, the Export table, the synteny view's default and
#' the export note, so they cannot name different references. Precedence:
#' \enumerate{
#'   \item the user's per-unit "Set as best reference" choice, if any;
#'   \item otherwise this scaffold's own BLAST top hit
#'     (\code{assemblies.blast_accession}, which is the first row blastn returned);
#'   \item otherwise \code{NA} - a scaffold with no hit has no reference, and callers
#'     should show/claim nothing rather than borrow a sibling's.
#' }
#' Deliberately NOT \code{blast_ref_candidates} rank 1: that rank is a synthetic
#' pident*qcovs sort rather than BLAST's own ordering, so on projects predating the
#' ranking fix it can name a different accession than the search actually preferred.
#'
#' @param con database connection
#' @param id,pth,scf the unit key (ID, path, scaffold)
#'
#' @return single accession string, or `NA_character_`
#' @noRd
resolve_unit_blast_ref <- function(con, id, pth, scf) {
  ovr <- tryCatch(
    dplyr::tbl(con, "blast_ref_override") |>
      dplyr::filter(ID == !!id & path == !!pth & scaffold == !!scf) |>
      dplyr::pull("accession"),
    error = function(e) character(0)
  )
  if (length(ovr) > 0 && !is.na(ovr[1]) && nzchar(ovr[1])) return(ovr[1])
  hit <- tryCatch(
    dplyr::tbl(con, "assemblies") |>
      dplyr::filter(ID == !!id & path == !!pth & scaffold == !!scf) |>
      dplyr::pull("blast_accession"),
    error = function(e) character(0)
  )
  if (length(hit) > 0 && !is.na(hit[1]) && nzchar(hit[1]) && hit[1] != "NO HIT") {
    hit[1]
  } else {
    NA_character_
  }
}

#' Species name from a GenBank record title
#'
#' @param x titles, e.g. "Danio rerio voucher X mitochondrion, complete genome"
#' @noRd
gb_species <- function(x) {
  # ponytail: cuts at known qualifier words, so any other qualifier (e.g. "clone") stays
  sub(" (voucher|isolate|strain|breed|haplo|genome|mitochondri).*|,.*", "", x)
}

#' Per-unit reference facts for every non-ignored assembly unit
#'
#' Vectorised form of [resolve_unit_blast_ref] that also carries the metadata
#' describing the resolved accession. When a unit is overridden, species/pident/qcovs
#' are taken from that accession's candidate row and the lineage from
#' \code{blast_ref_sequences}: otherwise the columns would keep describing the
#' scaffold's original BLAST hit while displaying the overridden accession.
#'
#' `blast_accession_auto` is kept alongside as the scaffold's own BLAST top hit, so
#' the tables can flag an override (they mark the cell when auto differs from the
#' displayed accession) and name what the search actually preferred.
#'
#' @param db database connection
#' @return data.frame: ID, path, scaffold, blast_accession, blast_accession_auto,
#'   blast_species, blast_lineage, blast_pident, blast_qcovs, ref_override
#' @noRd
unit_ref_facts <- function(db) {
  out <- dplyr::tbl(db, "assemblies") |>
    dplyr::filter(ignore != 1) |>
    dplyr::select(
      ID, path, scaffold,
      auto_accession = blast_accession, auto_species = blast_species,
      auto_lineage = blast_lineage, auto_pident = blast_pident,
      auto_qcovs = blast_qcovs
    ) |>
    dplyr::collect()

  empty_ovr <- data.frame(
    ID = character(0), path = integer(0), scaffold = integer(0),
    ovr_accession = character(0), stringsAsFactors = FALSE
  )
  ovr <- tryCatch(
    dplyr::tbl(db, "blast_ref_override") |>
      dplyr::select(ID, path, scaffold, ovr_accession = accession) |>
      dplyr::collect(),
    error = function(e) empty_ovr
  )
  out <- dplyr::left_join(out, ovr, by = c("ID", "path", "scaffold"))

  cand <- tryCatch(
    dplyr::tbl(db, "blast_ref_candidates") |>
      dplyr::select(ID, path, scaffold, ovr_accession = accession,
                    cand_species = species, cand_pident = pident,
                    cand_qcovs = qcovs) |>
      dplyr::collect(),
    error = function(e) NULL
  )
  if (!is.null(cand) && nrow(cand) > 0) {
    out <- dplyr::left_join(out, cand, by = c("ID", "path", "scaffold", "ovr_accession"))
  } else {
    out$cand_species <- NA_character_
    out$cand_pident  <- NA_real_
    out$cand_qcovs   <- NA_real_
  }

  refseq <- tryCatch(
    dplyr::tbl(db, "blast_ref_sequences") |>
      dplyr::select(ovr_accession = accession, ref_lineage = lineage) |>
      dplyr::collect(),
    error = function(e) NULL
  )
  if (!is.null(refseq) && nrow(refseq) > 0) {
    out <- dplyr::left_join(out, refseq, by = "ovr_accession")
  } else {
    out$ref_lineage <- NA_character_
  }

  out |>
    dplyr::mutate(
      ref_override    = !is.na(ovr_accession),
      blast_accession = dplyr::coalesce(ovr_accession, auto_accession),
      # This scaffold's own BLAST top hit, kept so the tables can mark an override
      # and say what the search preferred. Per unit, not the sample-level
      # assemble.blast_accession_auto, which names a different scaffold's hit.
      blast_accession_auto = auto_accession,
      blast_species   = dplyr::if_else(ref_override, cand_species, auto_species),
      blast_lineage   = dplyr::if_else(ref_override, ref_lineage, auto_lineage),
      blast_pident    = dplyr::if_else(ref_override, cand_pident, auto_pident),
      blast_qcovs     = dplyr::if_else(ref_override, cand_qcovs, auto_qcovs)
    ) |>
    dplyr::select(ID, path, scaffold, blast_accession, blast_accession_auto,
                  blast_species, blast_lineage, blast_pident, blast_qcovs,
                  ref_override)
}

#' Fetch and parse NCBI GFF3 annotations and FASTA sequence for a BLAST top hit
#'
#' Downloads the GFF3 record and, optionally, the FASTA sequence for the given
#' accession from NCBI EFetch.  The GFF3-derived annotations are written to
#' \code{output_file} as a CSV suitable for ingestion into the
#' \code{blast_ref_annotations} SQLite table.  When \code{sequence_file} is
#' supplied the raw nucleotide sequence (no FASTA header, no line-breaks) is
#' written there for ingestion into the \code{blast_ref_sequences} table.
#'
#' @param accession NCBI accession number (e.g. "NC_012345.1")
#' @param output_file path to write the annotations CSV
#' @param sequence_file optional path to write the plain nucleotide sequence
#' @param genetic_code_file optional path to write the NCBI translation table number
#' @param json_file optional path to write a JSON bundle used by curation
#' @param blast_species optional BLAST hit species label to include in JSON
#' @param blast_evalue optional BLAST hit e-value to include in JSON
#'
#' @export
fetch_blast_ref <- function(accession, output_file, sequence_file = NULL,
                            genetic_code_file = NULL, json_file = NULL,
                            blast_species = NULL, blast_evalue = NULL) {
  message(sprintf("[fetch_blast_ref] START  accession=%s  time=%s",
                  accession, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  api_qs <- .blast_ref_api_key_qs()
  base <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

  # GFF3 annotations (+ ref length, taxid, genetic code) for this accession.
  gff3_text <- httr2::resp_body_string(.blast_ref_efetch(
    paste0(base, "?db=nuccore&id=", accession, "&rettype=gff3&retmode=text", api_qs),
    120L, paste0("GFF3/", accession)
  ))
  g <- .parse_ref_gff3(accession, gff3_text)

  # Taxonomy (species + condensed lineage) for the accession's taxid.
  tax_xml <- if (!is.null(g$taxid)) {
    body <- httr2::resp_body_string(.blast_ref_efetch(
      paste0(base, "?db=taxonomy&id=", g$taxid, "&retmode=xml", api_qs),
      60L, paste0("taxonomy/", g$taxid)
    ))
    if (!grepl("<ScientificName>", body, fixed = TRUE)) {
      stop(sprintf(
        "taxonomy/%s returned no usable record (likely NCBI backend timeout) - retrying via Nextflow",
        g$taxid
      ), call. = FALSE)
    }
    body
  } else NULL
  tax <- .parse_ref_taxonomy(tax_xml)
  organism <- tax$species %||% g$gff_organism

  # Reference nucleotide sequence (optional).
  fasta_failed <- FALSE
  seq_str <- ""
  if (!is.null(sequence_file)) {
    fasta_text <- tryCatch(
      httr2::resp_body_string(.blast_ref_efetch(
        paste0(base, "?db=nuccore&id=", accession, "&rettype=fasta&retmode=text", api_qs),
        120L, paste0("FASTA/", accession)
      )),
      error = function(e) ""
    )
    seq_str <- .parse_ref_fasta(fasta_text)
    if (!nzchar(seq_str)) fasta_failed <- TRUE
  }

  .write_ref_files(accession, g$result, g$genetic_code_num, organism, tax$lineage,
                   seq_str, blast_species, blast_evalue,
                   output_file, sequence_file, genetic_code_file, json_file,
                   topology = g$topology)

  # Signal a transient FASTA failure to Nextflow so the process can retry.
  if (isTRUE(fasta_failed)) {
    stop("fetch_blast_ref: FASTA sequence fetch failed for ", accession,
         " after retries", call. = FALSE)
  }
  message(sprintf("[fetch_blast_ref] DONE  accession=%s  time=%s",
                  accession, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  invisible(NULL)
}

# NCBI API key query-string fragment (raises EFetch rate limit 3 -> 10 req/s).
.blast_ref_api_key_qs <- function() {
  k <- Sys.getenv("NCBI_API_KEY", unset = "")
  if (nzchar(k)) paste0("&api_key=", utils::URLencode(k, reserved = TRUE)) else ""
}

# Retry-aware NCBI EFetch. Returns the httr2 response on success; stops on final
# failure so callers can retry / fall back. Shared by single + batched fetch.
.blast_ref_efetch <- function(url, timeout = 120L, label = "") {
  transient <- c(429L, 500L, 503L)
  max_tries <- 5L
  for (attempt in seq_len(max_tries)) {
    safe_url <- sub("&api_key=[^&]*", "&api_key=REDACTED", url)
    message(sprintf("[fetch_blast_ref] HTTP attempt %d/%d  label=%s  url=%s",
                    attempt, max_tries, label, safe_url))
    t0 <- proc.time()[["elapsed"]]
    resp <- tryCatch(
      httr2::request(url) |>
        httr2::req_timeout(timeout) |>
        httr2::req_error(is_error = \(r) FALSE) |>
        httr2::req_perform(),
      error = function(e) e
    )
    elapsed <- proc.time()[["elapsed"]] - t0
    if (inherits(resp, "error")) {
      err_msg <- conditionMessage(resp)
      message(sprintf("[fetch_blast_ref] HTTP error after %.1fs: %s", elapsed, err_msg))
      if (attempt < max_tries) {
        message(sprintf("[fetch_blast_ref] %s attempt %d/%d failed: %s - retrying in %ds",
                        label, attempt, max_tries, err_msg, 120L * attempt))
        Sys.sleep(120L * attempt)
        next
      }
      message(sprintf("[fetch_blast_ref] %s all %d attempts failed: %s",
                      label, max_tries, err_msg))
      stop(err_msg, call. = FALSE)
    }
    status <- httr2::resp_status(resp)
    message(sprintf("[fetch_blast_ref] HTTP %d after %.1fs  label=%s", status, elapsed, label))
    if (status == 200L) return(resp)
    if (attempt < max_tries && status %in% transient) {
      message(sprintf("[fetch_blast_ref] %s attempt %d/%d returned HTTP %d - retrying in %ds",
                      label, attempt, max_tries, status, 120L * attempt))
      Sys.sleep(120L * attempt)
      next
    }
    message(sprintf("[fetch_blast_ref] %s all %d attempts failed: HTTP %d",
                    label, max_tries, status))
    stop(sprintf("HTTP %d", status), call. = FALSE)
  }
}

# Parse ONE accession's GFF3 text into the annotation data frame + metadata.
# Throws on unusable content so the caller can retry / fall back.
.parse_ref_gff3 <- function(accession, gff3_text) {
  lines <- strsplit(gff3_text, "\n", fixed = TRUE)[[1]]

  sr_line <- grep("^##sequence-region", lines, value = TRUE)[1]
  ref_length <- if (!is.na(sr_line)) {
    as.integer(strsplit(trimws(sr_line), "\\s+")[[1]][4])
  } else {
    NA_integer_
  }

  data_lines <- lines[!grepl("^#", lines) & nchar(trimws(lines)) > 0]
  if (length(data_lines) == 0) {
    stop("GFF3 response has no data lines for accession ", accession, call. = FALSE)
  }
  fields <- strsplit(data_lines, "\t", fixed = TRUE)
  fields <- fields[vapply(fields, length, integer(1)) >= 9]
  if (length(fields) == 0) {
    stop("GFF3 response has no tab-separated feature lines for accession ", accession, call. = FALSE)
  }

  df <- data.frame(
    feature    = vapply(fields, `[`, character(1), 3),
    pos1       = as.integer(vapply(fields, `[`, character(1), 4)),
    pos2       = as.integer(vapply(fields, `[`, character(1), 5)),
    direction  = vapply(fields, `[`, character(1), 7),
    attributes = vapply(fields, `[`, character(1), 9),
    stringsAsFactors = FALSE
  )

  get_attr <- function(attrs, key) {
    has_key <- grepl(paste0("(?:^|;)", key, "="), attrs, perl = TRUE)
    ifelse(
      has_key,
      sub(paste0("^.*(?:^|;)", key, "=([^;]*).*$"), "\\1", attrs, perl = TRUE),
      NA_character_
    )
  }

  df$gbkey      <- get_attr(df$attributes, "gbkey")
  df$gene_nm    <- get_attr(df$attributes, "gene")
  df$product    <- get_attr(df$attributes, "product")
  df$reg_cls    <- get_attr(df$attributes, "regulatory_class")
  df$note       <- get_attr(df$attributes, "Note")
  df$transl_tbl <- get_attr(df$attributes, "transl_table")

  region_attrs <- df$attributes[df$feature == "region"]
  gff_organism <- if (length(region_attrs) > 0L && !is.na(region_attrs[1])) {
    org <- get_attr(region_attrs[1], "organism")
    if (!is.na(org) && nzchar(org)) org else NULL
  } else NULL

  # Topology from the region feature's `Is_circular` attribute. NCBI GFF3 marks
  # circular genomes with `Is_circular=true`; linear records omit it. Used to
  # gate reference rotation: only truly circular references may be rotated to a
  # start gene (a linear GenBank record must keep its native coordinates).
  is_circular <- length(region_attrs) > 0L && !is.na(region_attrs[1]) &&
    isTRUE(tolower(get_attr(region_attrs[1], "Is_circular")) == "true")
  topology <- if (is_circular) "circular" else "linear"

  taxid <- tryCatch({
    dbxref <- if (length(region_attrs) > 0L && !is.na(region_attrs[1])) {
      get_attr(region_attrs[1], "Dbxref")
    } else NA_character_
    if (is.na(dbxref)) {
      NULL
    } else {
      m <- regmatches(dbxref, regexpr("(?<=taxon:)\\d+", dbxref, perl = TRUE))
      if (length(m) > 0L && nzchar(m)) m else NULL
    }
  }, error = function(e) NULL)

  cds_gc <- df$transl_tbl[df$feature == "CDS" & !is.na(df$transl_tbl)]
  genetic_code_num <- if (length(cds_gc) > 0) as.integer(cds_gc[1]) else 2L

  df$type <- dplyr::case_when(
    df$feature == "CDS"  | (!is.na(df$gbkey) & df$gbkey == "CDS") ~ "PCG",
    df$feature == "tRNA"  ~ "tRNA",
    df$feature == "rRNA"  ~ "rRNA",
    df$feature == "D-loop" |
      (!is.na(df$gbkey)   & df$gbkey == "D_loop") |
      (!is.na(df$reg_cls) & grepl("control", df$reg_cls, ignore.case = TRUE)) |
      (!is.na(df$note)    & grepl("control region|d-loop|d loop|displacement loop", df$note, ignore.case = TRUE)) ~ "ctrl",
    .default = NA_character_
  )
  df <- df[!is.na(df$type), ]
  if (nrow(df) == 0) {
    stop("GFF3 has no recognized mitochondrial features for accession ", accession, call. = FALSE)
  }

  df$raw <- dplyr::coalesce(df$gene_nm, df$product)
  df$gene <- mapply(normalize_mito_gene, df$raw, df$type, df$product, USE.NAMES = FALSE)
  df$direction <- dplyr::if_else(df$direction %in% c("+", "-"), df$direction, "+")
  # NCBI marks an open low-coordinate end with start_range=.,N and an open
  # high end with end_range=N,. ; which is 5' or 3' depends on strand.
  lo_open <- !is.na(get_attr(df$attributes, "start_range"))
  hi_open <- !is.na(get_attr(df$attributes, "end_range"))
  minus <- df$direction == "-"
  df$partial_start <- as.integer(ifelse(minus, hi_open, lo_open))
  df$partial_stop  <- as.integer(ifelse(minus, lo_open, hi_open))

  df$ref_length <- ref_length
  result <- df[!is.na(df$gene), c("gene", "type", "pos1", "pos2", "direction",
                                  "ref_length", "partial_start", "partial_stop")]

  list(result = result, taxid = taxid, gff_organism = gff_organism,
       genetic_code_num = genetic_code_num, ref_length = ref_length,
       topology = topology)
}

# Parse taxonomy XML (a single <Taxon> record) into species + condensed lineage.
.parse_ref_taxonomy <- function(tax_xml) {
  if (is.null(tax_xml) || !nzchar(tax_xml)) return(list(species = NULL, lineage = NULL))
  prefix <- sub("(?s)<LineageEx>.*", "", tax_xml, perl = TRUE)
  m <- regmatches(prefix, regexpr("(?<=<ScientificName>)[^<]+", prefix, perl = TRUE))
  species <- if (length(m) > 0L && nzchar(m)) m else NULL
  lineage <- tryCatch({
    lex_m <- regmatches(tax_xml, regexpr("(?s)<LineageEx>.*?</LineageEx>", tax_xml, perl = TRUE))
    if (length(lex_m) == 0L) {
      NULL
    } else {
      taxon_blocks <- regmatches(lex_m, gregexpr("(?s)<Taxon>.*?</Taxon>", lex_m, perl = TRUE))[[1]]
      get_tag <- function(block, tag) {
        pat <- paste0("(?<=<", tag, ">)[^<]+")
        mm <- regmatches(block, regexpr(pat, block, perl = TRUE))
        if (length(mm) > 0L && nzchar(mm)) mm else NA_character_
      }
      ranks <- vapply(taxon_blocks, get_tag, character(1), tag = "Rank")
      names_vec <- vapply(taxon_blocks, get_tag, character(1), tag = "ScientificName")
      keep <- ranks %in% c("phylum", "order", "family") & !is.na(names_vec)
      if (any(keep)) paste(names_vec[keep], collapse = "; ") else NULL
    }
  }, error = function(e) NULL)
  list(species = species, lineage = lineage)
}

# Strip FASTA header(s), collapse to one sequence string, validate as nucleotide.
# Returns "" for empty / invalid (e.g. an EFetch error page).
.parse_ref_fasta <- function(fasta_text) {
  if (is.null(fasta_text) || !nzchar(fasta_text)) return("")
  seq_lines <- strsplit(fasta_text, "\n", fixed = TRUE)[[1]]
  seq_lines <- seq_lines[!grepl("^>", seq_lines) & nchar(trimws(seq_lines)) > 0]
  seq_str <- paste(trimws(seq_lines), collapse = "")
  if (nzchar(seq_str) && grepl("^[ACGTNacgtnRYSWKMBDHVryswkmbdhv]+$", seq_str)) seq_str else ""
}

# Write the four per-accession output files from parsed pieces.
.write_ref_files <- function(accession, result, genetic_code_num, organism, lineage,
                             seq_str, blast_species, blast_evalue,
                             output_file, sequence_file, genetic_code_file, json_file,
                             topology = "linear") {
  if (!is.null(genetic_code_file)) writeLines(as.character(genetic_code_num), genetic_code_file)
  write.csv(result, output_file, row.names = FALSE)
  if (!is.null(sequence_file)) writeLines(seq_str, sequence_file)
  if (!is.null(json_file)) {
    pcg <- result[result$type == "PCG", c("gene", "pos1", "pos2", "direction")]
    ref_json <- list(
      accession = accession,
      blast_species = blast_species %||% accession,
      blast_evalue = blast_evalue,
      organism = organism,
      lineage = lineage,
      sequence = seq_str,
      genetic_code = genetic_code_num,
      topology = topology,
      pcg = pcg
    )
    jsonlite::write_json(ref_json, json_file, auto_unbox = TRUE, null = "null")
  }
}

# Split a batched (multi-accession) GFF3 response into per-accession text chunks,
# keyed by the accession named in each `##sequence-region` line. Keyed (not
# positional) so a scrambled/short batch cannot misassign a record.
.split_gff3_by_accession <- function(gff3_all) {
  lines <- strsplit(gff3_all, "\n", fixed = TRUE)[[1]]
  sr_idx <- grep("^##sequence-region", lines)
  if (length(sr_idx) == 0) return(list())
  ends <- c(sr_idx[-1] - 1L, length(lines))
  map <- list()
  for (i in seq_along(sr_idx)) {
    acc <- strsplit(trimws(lines[sr_idx[i]]), "\\s+")[[1]][2]
    if (!is.na(acc) && nzchar(acc)) {
      map[[acc]] <- paste(lines[sr_idx[i]:ends[i]], collapse = "\n")
    }
  }
  map
}

# Split a batched multi-FASTA into per-accession chunks keyed by header accession.
.split_fasta_by_accession <- function(fasta_all) {
  lines <- strsplit(fasta_all, "\n", fixed = TRUE)[[1]]
  hdr_idx <- grep("^>", lines)
  if (length(hdr_idx) == 0) return(list())
  ends <- c(hdr_idx[-1] - 1L, length(lines))
  map <- list()
  for (i in seq_along(hdr_idx)) {
    acc <- sub("^>\\s*(\\S+).*$", "\\1", lines[hdr_idx[i]], perl = TRUE)
    if (nzchar(acc)) map[[acc]] <- paste(lines[hdr_idx[i]:ends[i]], collapse = "\n")
  }
  map
}

# Look up an accession's chunk, allowing a version-insensitive match
# (e.g. request "OR12345.1" vs. a key "OR12345").
.lookup_by_accession <- function(map, acc) {
  if (acc %in% names(map)) return(map[[acc]])
  base_acc <- sub("\\.\\d+$", "", acc)
  keys <- names(map)
  hit <- which(sub("\\.\\d+$", "", keys) == base_acc)
  if (length(hit) > 0) return(map[[keys[hit[1]]]])
  NULL
}

# Batched path for fetch_blast_refs: 1 GFF3 call + 1 FASTA call for all
# accessions + one taxonomy call per UNIQUE taxid. Writes per-accession output
# dirs and returns the accessions successfully written. Throws only if a batched
# HTTP call fails outright (caller then falls back to per-accession fetches).
.fetch_blast_refs_batched <- function(accessions, acc_paths) {
  api_qs <- .blast_ref_api_key_qs()
  base <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
  ids <- paste(accessions, collapse = ",")

  gff3_all <- httr2::resp_body_string(.blast_ref_efetch(
    paste0(base, "?db=nuccore&id=", ids, "&rettype=gff3&retmode=text", api_qs),
    240L, paste0("GFF3-batch/", length(accessions))
  ))
  gff3_map <- .split_gff3_by_accession(gff3_all)

  fasta_all <- httr2::resp_body_string(.blast_ref_efetch(
    paste0(base, "?db=nuccore&id=", ids, "&rettype=fasta&retmode=text", api_qs),
    240L, paste0("FASTA-batch/", length(accessions))
  ))
  fasta_map <- .split_fasta_by_accession(fasta_all)

  # Parse each accession's GFF3 (need taxids before the taxonomy calls).
  parsed <- list()
  taxids <- character(0)
  for (acc in accessions) {
    chunk <- .lookup_by_accession(gff3_map, acc)
    if (is.null(chunk)) next
    g <- tryCatch(.parse_ref_gff3(acc, chunk), error = function(e) NULL)
    if (is.null(g)) next
    parsed[[acc]] <- g
    if (!is.null(g$taxid)) taxids <- c(taxids, g$taxid)
  }

  # Taxonomy once per unique taxid (single-record XML; best-effort lineage).
  tax_by_taxid <- list()
  for (tid in unique(taxids)) {
    tax_by_taxid[[tid]] <- tryCatch({
      body <- httr2::resp_body_string(.blast_ref_efetch(
        paste0(base, "?db=taxonomy&id=", tid, "&retmode=xml", api_qs),
        60L, paste0("taxonomy/", tid)
      ))
      if (!grepl("<ScientificName>", body, fixed = TRUE)) NULL else .parse_ref_taxonomy(body)
    }, error = function(e) NULL)
  }

  written <- character(0)
  for (acc in names(parsed)) {
    g <- parsed[[acc]]
    seq_str <- .parse_ref_fasta(.lookup_by_accession(fasta_map, acc) %||% "")
    if (!nzchar(seq_str)) next   # missing/invalid FASTA -> leave for fallback
    tax <- if (!is.null(g$taxid)) tax_by_taxid[[g$taxid]] else NULL
    organism <- tax$species %||% g$gff_organism
    p <- acc_paths(acc)
    dir.create(p$dir, showWarnings = FALSE, recursive = TRUE)
    ok <- tryCatch({
      .write_ref_files(acc, g$result, g$genetic_code_num, organism, tax$lineage,
                       seq_str, NULL, NULL, p$ann, p$seq, p$gc, p$json,
                       topology = g$topology)
      TRUE
    }, error = function(e) {
      message("[fetch_blast_refs] write failed for ", acc, ": ", conditionMessage(e))
      unlink(p$dir, recursive = TRUE)
      FALSE
    })
    if (ok) written <- c(written, acc)
  }
  written
}

#' Fetch NCBI references for many accessions using batched EFetch requests
#'
#' Reduces NCBI round-trips by fetching all accessions' GFF3 and FASTA in one
#' request each (plus one taxonomy request per unique taxid), then writing one
#' `ref_<accession>/` subdirectory per accession (annotations CSV, sequence,
#' genetic code, JSON) under \code{out_dir}. The concatenated responses are split
#' by accession key, so a scrambled batch can never misassign a record. Any
#' accession the batch cannot produce (missing/invalid chunk, or a failed batched
#' HTTP call) falls back to a per-accession [fetch_blast_ref()] call. A fully
#' failed accession produces no output dir (its samples are flagged downstream),
#' matching the old one-accession-per-task behavior.
#'
#' @param accessions character vector of NCBI accessions
#' @param out_dir directory to create the per-accession `ref_<accession>/` dirs in
#' @param blast_species,blast_evalue unused (per-sample metadata is stamped
#'   downstream); kept for signature parity with [fetch_blast_ref()].
#' @export
fetch_blast_refs <- function(accessions, out_dir = ".", blast_species = NULL,
                             blast_evalue = NULL) {
  accessions <- unique(accessions[nzchar(accessions)])
  if (length(accessions) == 0) return(invisible(NULL))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  acc_paths <- function(acc) {
    d <- file.path(out_dir, paste0("ref_", acc))
    list(
      dir  = d,
      ann  = file.path(d, "blast_ref_annotations.csv"),
      seq  = file.path(d, "blast_ref_sequence.txt"),
      gc   = file.path(d, "blast_ref_genetic_code.txt"),
      json = file.path(d, "remote_blast_ref.json")
    )
  }

  written <- character(0)
  written <- tryCatch(
    .fetch_blast_refs_batched(accessions, acc_paths),
    error = function(e) {
      message("[fetch_blast_refs] batched fetch failed (", conditionMessage(e),
              ") - falling back to per-accession")
      character(0)
    }
  )

  # Per-accession fallback for anything the batch did not produce.
  for (acc in setdiff(accessions, written)) {
    p <- acc_paths(acc)
    dir.create(p$dir, showWarnings = FALSE, recursive = TRUE)
    ok <- tryCatch({
      fetch_blast_ref(acc, p$ann, p$seq, p$gc, p$json)
      TRUE
    }, error = function(e) {
      message("[fetch_blast_refs] per-accession fallback failed for ", acc, ": ",
              conditionMessage(e))
      FALSE
    })
    if (!ok) unlink(p$dir, recursive = TRUE)
  }
  invisible(NULL)
}


#' Re-stamp per-sample BLAST hit metadata onto a cached reference JSON
#'
#' The BLAST reference JSON produced by [fetch_blast_ref()] is cached and shared
#' across all samples whose top hit is the same accession (see the
#' \code{blast_ref_fetch} Nextflow process). Every field is accession-derived
#' except the per-sample BLAST hit metadata, so after a sample copies the cached
#' JSON this rewrites \code{blast_species} and \code{blast_evalue} for that
#' sample. No-op if the file is missing or unreadable.
#'
#' @param json_file path to the JSON file to patch in place
#' @param blast_species BLAST hit species/title for this sample
#' @param blast_evalue BLAST hit e-value for this sample
#'
#' @export
patch_blast_ref_meta <- function(json_file, blast_species = NULL,
                                 blast_evalue = NULL) {
  if (is.null(json_file) || !file.exists(json_file)) return(invisible(NULL))
  ref <- tryCatch(
    jsonlite::fromJSON(json_file, simplifyDataFrame = TRUE),
    error = function(e) NULL
  )
  if (is.null(ref) || length(ref) == 0) return(invisible(NULL))
  if (!is.null(blast_species) && nzchar(blast_species)) {
    ref$blast_species <- blast_species
  }
  if (!is.null(blast_evalue)) ref$blast_evalue <- blast_evalue
  jsonlite::write_json(ref, json_file, auto_unbox = TRUE, null = "null")
  invisible(NULL)
}


#' Prepend remote BLAST top-hit translations to per-gene refHits in annotations
#'
#' Called in each \code{curate_*_mito()} function after the initial
#' \code{refHits} column is populated by \code{get_top_hits}.  For each PCG
#' row in \code{annotations}, all matching gene regions are extracted from
#' the remote BLAST reference sequence, translated using the genetic code
#' recorded in GenBank for that accession, and inserted as the first rows of
#' that gene's \code{refHits} JSON so they appear at the top of the alignment
#' table in the annotate details view.  When a gene has multiple copies in the
#' reference, each copy is given a distinct name
#' \code{<accession>:<pos1>-<pos2>} so they can be told apart.
#'
#' @param annotations The annotations data frame (with a \code{refHits} column)
#' @param blast_ref_file Path to a JSON file staged by Nextflow containing blast
#'   reference data (accession, blast_species, sequence, genetic_code, pcg list)
#'
#' @return The \code{annotations} data frame with updated \code{refHits} values
#'
#' @noRd
prepend_blast_hit_to_refhits <- function(annotations, blast_ref_file) {
  if (is.null(blast_ref_file) || !nzchar(blast_ref_file) || !file.exists(blast_ref_file)) {
    return(annotations)
  }

  ref_data <- tryCatch(
    jsonlite::fromJSON(blast_ref_file, simplifyDataFrame = TRUE),
    error = function(e) {
      message("prepend_blast_hit: cannot read blast_ref_file: ", e$message)
      NULL
    }
  )
  if (is.null(ref_data) || length(ref_data) == 0) return(annotations)

  accession    <- ref_data$accession
  organism     <- ref_data$organism
  taxon        <- if (!is.null(organism) && !is.na(organism) && nzchar(organism)) organism else (ref_data$blast_species %||% accession)
  blast_evalue <- ref_data$blast_evalue %||% 0
  if (is.null(accession) || is.na(accession) || accession %in% c("", "NO HIT")) {
    return(annotations)
  }

  ref_seq <- ref_data$sequence
  if (is.null(ref_seq) || !nzchar(ref_seq)) return(annotations)

  gc_num <- ref_data$genetic_code
  gc_num <- if (!is.null(gc_num) && !is.na(gc_num) && gc_num > 0) as.character(gc_num) else "2"
  ref_gc <- tryCatch(
    Biostrings::getGeneticCode(gc_num),
    error = function(e) Biostrings::getGeneticCode("2")
  )

  pcg <- ref_data$pcg
  if (is.null(pcg) || !is.data.frame(pcg) || nrow(pcg) == 0) return(annotations)

  ref_dna <- Biostrings::DNAString(ref_seq)

  # Translate one gene region; returns NULL on failure
  translate_ref_gene <- function(pos1, pos2, dir) {
    tryCatch({
      s <- Biostrings::subseq(ref_dna, start = pos1, end = pos2)
      if (identical(dir, "-")) s <- Biostrings::reverseComplement(s)
      len <- floor(length(s) / 3L) * 3L
      prot <- Biostrings::translate(Biostrings::subseq(s, 1L, len),
                                    genetic.code = ref_gc,
                                    if.fuzzy.codon = "solve")
      prot_str <- as.character(prot)
      if (endsWith(prot_str, "*")) prot_str <- substr(prot_str, 1L, nchar(prot_str) - 1L)
      prot_str
    }, error = function(e) NULL)
  }

  # Determine whether a gene has multiple copies in the reference
  gene_counts <- table(pcg$gene)

  metric_or_na <- function(expr) {
    tryCatch(expr, error = function(e) NA_real_)
  }

  # JOIN members score against the group's spliced protein
  focal <- annotations$translation
  if ("join_translation" %in% names(annotations)) {
    focal <- dplyr::coalesce(as.character(annotations$join_translation), focal)
  }

  # Update each PCG row's refHits
  annotations$refHits <- purrr::pmap_chr(
    list(annotations$type, annotations$gene, focal, annotations$refHits),
    function(type, gene, translation, refHits_json) {
      if (type != "PCG") return(refHits_json)

      pcg_rows <- pcg[pcg$gene == gene, , drop = FALSE]
      if (nrow(pcg_rows) == 0) return(refHits_json)

      multi_copy <- gene_counts[gene] > 1L

      hit_rows <- purrr::pmap_dfr(pcg_rows, function(gene, pos1, pos2, direction) {
        ref_aa <- translate_ref_gene(pos1, pos2, direction)
        if (is.null(ref_aa) || !nzchar(ref_aa) ||
            is.na(translation) || !nzchar(translation)) return(NULL)

        # Use coordinates in the name only when the gene appears more than once
        seq_name <- if (multi_copy) {
          paste0(accession, ":", pos1, "-", pos2)
        } else {
          accession
        }

        tryCatch(

          data.frame(
            acc          = seq_name,
            Taxon        = paste0(seq_name, "_", taxon),
            eval         = blast_evalue,
            target       = ref_aa,
            pctid        = metric_or_na(compare_aa(translation, ref_aa, "pctId")),
            similarity   = metric_or_na(compare_aa(translation, ref_aa, "similarity")),
            gap_leading  = metric_or_na(count_end_gaps(translation, ref_aa, "leading")),
            gap_trailing = metric_or_na(count_end_gaps(translation, ref_aa, "trailing")),
            stringsAsFactors = FALSE
          ),
          error = function(e) NULL
        )
      })

      if (nrow(hit_rows) == 0) return(refHits_json)

      existing <- json_parse(refHits_json[[1]] %|NA|% "{}", tibble = TRUE)
      has_existing <- is.data.frame(existing) && nrow(existing) > 0
      if (has_existing && "acc" %in% names(existing)) {
        existing <- existing[!existing$acc %in% hit_rows$acc, , drop = FALSE]
        has_existing <- nrow(existing) > 0
      }
      combined <- if (has_existing) dplyr::bind_rows(hit_rows, existing) else hit_rows
      json_string(combined) %||% refHits_json
    }
  )

  message("prepend_blast_hit: added ", accession, " to refHits")
  annotations
}


#' Append remote BLAST top-hit gene translations to local curation BLAST DB
#'
#' Translates each PCG region recorded in \code{blast_ref_file} from the remote
#' reference nucleotide sequence (using the genetic code recorded in GenBank for
#' that accession) and appends the resulting amino-acid sequences to the
#' per-gene FASTA files in the local curation BLAST database
#' (\code{<ref_dir>/featureProt/<gene>.fas}). After all sequences are appended,
#' \code{makeblastdb -dbtype prot} is run on each modified FASTA to rebuild the
#' BLAST index so subsequent \code{blastp} calls against the same gene FASTA
#' include the remote-derived sequence.
#'
#' Header format: \code{>{accession}[:pos1-pos2] {tag} {species}}. The
#' coordinate suffix is included only when the gene appears more than once in
#' the reference. The short \code{tag} marks the sequence as remote-derived to
#' distinguish it from the curated local DB entries in the BLAST hits table.
#'
#' The remote sequences are written to \code{out_dir} as their own small per-gene
#' FASTAs rather than appended to \code{ref_dir}, which stays read-only. Callers
#' then BLAST against both (\code{get_top_hits()} accepts several databases), so
#' each task adds a few kB instead of rewriting a ~145 MB database it shares with
#' every other task. Injections accumulate: repeated calls with different
#' candidate references append to the same per-gene file.
#'
#' @param blast_ref_file path to remote BLAST hit JSON staged by Nextflow
#' @param ref_dir path to the curation BLAST DB root (containing a
#'   \code{featureProt/} subdirectory of per-gene FASTAs). Read-only; used to
#'   decide which genes the local DB knows about.
#' @param out_dir directory to write the remote-only per-gene FASTAs (and their
#'   BLAST indexes) into. Created if absent. Must be task-private.
#' @param tag short tag (default \code{"[remote]"}) prepended to the species
#'   name in the FASTA header to indicate remote origin
#' @param path_to_makeblastdb optional explicit path to the \code{makeblastdb}
#'   executable; falls back to \code{Sys.which("makeblastdb")}
#'
#' @return Character vector of gene names whose FASTAs were written (invisible).
#'
#' @noRd
inject_remote_hits_into_blast_db <- function(blast_ref_file, ref_dir, out_dir,
                                              tag = "[remote]",
                                              path_to_makeblastdb = NULL) {
  if (is.null(blast_ref_file) || !nzchar(blast_ref_file) ||
      !file.exists(blast_ref_file)) {
    return(invisible(character()))
  }
  if (is.null(ref_dir) || !nzchar(ref_dir) || !dir.exists(ref_dir)) {
    message("inject_remote_hits: ref_dir not found: ", ref_dir)
    return(invisible(character()))
  }
  feature_prot_dir <- file.path(ref_dir, "featureProt")
  if (!dir.exists(feature_prot_dir)) {
    message("inject_remote_hits: featureProt/ not found in ref_dir")
    return(invisible(character()))
  }
  if (missing(out_dir) || is.null(out_dir) || !nzchar(out_dir)) {
    message("inject_remote_hits: out_dir not supplied")
    return(invisible(character()))
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  ref_data <- tryCatch(
    jsonlite::fromJSON(blast_ref_file, simplifyDataFrame = TRUE),
    error = function(e) NULL
  )
  if (is.null(ref_data) || length(ref_data) == 0) {
    return(invisible(character()))
  }

  accession <- ref_data$accession
  if (is.null(accession) || is.na(accession) ||
      accession %in% c("", "NO HIT")) {
    return(invisible(character()))
  }

  organism <- ref_data$organism
  species  <- if (!is.null(organism) && !is.na(organism) && nzchar(organism)) {
    organism
  } else {
    accession
  }

  ref_seq <- ref_data$sequence
  if (is.null(ref_seq) || !nzchar(ref_seq)) return(invisible(character()))

  pcg <- ref_data$pcg
  if (is.null(pcg) || !is.data.frame(pcg) || nrow(pcg) == 0) {
    return(invisible(character()))
  }

  gc_num <- ref_data$genetic_code
  gc_num <- if (!is.null(gc_num) && !is.na(gc_num) && gc_num > 0) {
    as.character(gc_num)
  } else "2"
  ref_gc <- tryCatch(
    Biostrings::getGeneticCode(gc_num),
    error = function(e) Biostrings::getGeneticCode("2")
  )

  ref_dna <- tryCatch(Biostrings::DNAString(ref_seq),
                      error = function(e) NULL)
  if (is.null(ref_dna)) return(invisible(character()))

  # Resolve makeblastdb. Missing executable is non-fatal - sequences are still
  # appended to the FASTA so a later DB rebuild (or BLAST recompute) can pick
  # them up. We just skip the index rebuild here.
  mkdb <- if (!is.null(path_to_makeblastdb) &&
              file.exists(path_to_makeblastdb)) {
    path_to_makeblastdb
  } else {
    p <- unname(Sys.which("makeblastdb"))
    if (nzchar(p)) p else NULL
  }
  if (is.null(mkdb)) {
    message("inject_remote_hits: makeblastdb not found in PATH; ",
            "DB index will not be rebuilt")
  }

  translate_region <- function(pos1, pos2, dir) {
    tryCatch({
      s <- Biostrings::subseq(ref_dna, start = pos1, end = pos2)
      if (identical(dir, "-")) s <- Biostrings::reverseComplement(s)
      len <- floor(length(s) / 3L) * 3L
      if (len < 3L) return(NULL)
      prot <- Biostrings::translate(Biostrings::subseq(s, 1L, len),
                                    genetic.code = ref_gc,
                                    if.fuzzy.codon = "solve")
      prot_str <- as.character(prot)
      if (endsWith(prot_str, "*")) {
        prot_str <- substr(prot_str, 1L, nchar(prot_str) - 1L)
      }
      if (!nzchar(prot_str)) NULL else prot_str
    }, error = function(e) NULL)
  }

  gene_counts <- table(pcg$gene)

  # Collect translations per gene so we can append + rebuild once per FASTA
  per_gene <- list()
  for (i in seq_len(nrow(pcg))) {
    gene <- pcg$gene[i]
    fas  <- file.path(feature_prot_dir, paste0(gene, ".fas"))
    if (!file.exists(fas)) next

    aa <- translate_region(pcg$pos1[i], pcg$pos2[i], pcg$direction[i])
    if (is.null(aa)) next

    seq_name <- if (gene_counts[gene] > 1L) {
      paste0(accession, ":", pcg$pos1[i], "-", pcg$pos2[i])
    } else {
      accession
    }
    header <- paste0(seq_name, " ", tag, " ", species)
    per_gene[[gene]]$headers <- c(per_gene[[gene]]$headers, header)
    per_gene[[gene]]$seqs    <- c(per_gene[[gene]]$seqs,    aa)
  }

  if (length(per_gene) == 0) return(invisible(character()))

  modified <- character()
  for (gene in names(per_gene)) {
    fas <- file.path(out_dir, paste0(gene, ".fas"))
    set <- Biostrings::AAStringSet(
      setNames(per_gene[[gene]]$seqs, per_gene[[gene]]$headers)
    )
    tryCatch({
      Biostrings::writeXStringSet(set, fas, append = TRUE)
      modified <- c(modified, gene)
    }, error = function(e) {
      message("inject_remote_hits: failed to append to ", fas, ": ",
              conditionMessage(e))
    })
  }

  if (!is.null(mkdb)) {
    for (gene in modified) {
      fas <- file.path(out_dir, paste0(gene, ".fas"))
      system2(mkdb, args = c("-dbtype", "prot", "-in", fas),
              stdout = NULL, stderr = NULL)
    }
  }

  message("inject_remote_hits: appended ", accession, " sequences to ",
          length(modified), " gene FASTA(s)")
  invisible(modified)
}


#' Normalize NCBI mitochondrial gene names to MitoPilot convention
#'
#' Accepts a raw gene/product name from an NCBI GFF3 record and returns the
#' canonical MitoPilot gene symbol (e.g. "nad1", "cox1", "rrnS", "trnL"). When
#' no confident normalization is possible, the original name is returned with
#' a "?" prefix so anomalies are visible in downstream UI (synteny plot label).
#'
#' Handles a wide range of NCBI naming variants encountered across vertebrate
#' and invertebrate mitogenomes, including:
#'   * MT-/mt-/m- HGNC-style prefixes
#'   * NADH aliases: nad/nd/ndh/nadh + 1..6, 4L
#'   * COX aliases: cox/co/coi-iii using Roman or Arabic numerals
#'   * ATP synthase aliases: atp6/8, ATPase 6/8, ATP synthase F0 subunit X
#'   * cytochrome b: cob/cytb/cyb/cytob
#'   * Product descriptions ("NADH dehydrogenase subunit 1", etc.)
#'   * rRNA: rrnS/L, s-rRNA/l-rRNA, 12S/16S, RNR1/2, mtSSU/mtLSU
#'   * tRNA: trnX, TRN-X, tRNA-Ala, tRNA-A, tRNAAla, "transfer RNA-Ala",
#'     anticodon suffixes (e.g. -UGC, (ugc)), codon-family parens
#'     (e.g. tRNA-Leu (CUN)), and isoacceptor numbers (trnL1 -> trnL)
#'
#' @param name raw gene/product name from NCBI GFF3
#' @param type one of "PCG", "tRNA", "rRNA", "ctrl"
#' @param product product name (used as fallback when name is missing or
#'   doesn't normalize)
#'
#' @noRd
normalize_mito_gene <- function(name, type, product = NA_character_) {
  if ((is.na(name) || nchar(trimws(name)) == 0) &&
      (is.na(product) || nchar(trimws(product)) == 0)) {
    return(NA_character_)
  }
  if (is.na(name) || nchar(trimws(name)) == 0) name <- product
  n_raw <- trimws(name)

  if (is.na(type)) return(flag_unknown_gene(n_raw))
  if (type == "ctrl") return("ctrl")

  # Strip mt-/MT-/mtDNA-/m- prefixes uniformly so downstream lookups work.
  n <- sub("^(?:mt[-_ ]?dna[-_ ]|mt[-_ ]|m[-_ ])", "", n_raw,
           ignore.case = TRUE, perl = TRUE)

  result <- switch(
    type,
    "PCG"  = normalize_pcg(n, product),
    "rRNA" = normalize_rrna(n, product),
    "tRNA" = normalize_trna(n, product),
    NA_character_
  )
  if (!is.na(result)) return(result)
  flag_unknown_gene(n_raw)
}

#' Flag a gene name as unrecognized.
#' @noRd
flag_unknown_gene <- function(x) {
  if (is.na(x) || nchar(trimws(x)) == 0) return(NA_character_)
  paste0("?", trimws(x))
}

#' Normalize a protein-coding gene name. Returns NA if no match.
#' @noRd
normalize_pcg <- function(n, product = NA_character_) {
  pcg_lookup <- c(
    # NADH dehydrogenase subunits
    "nad1"="nad1", "nd1"="nad1", "ndh1"="nad1", "nadh1"="nad1",
    "nad2"="nad2", "nd2"="nad2", "ndh2"="nad2", "nadh2"="nad2",
    "nad3"="nad3", "nd3"="nad3", "ndh3"="nad3", "nadh3"="nad3",
    "nad4"="nad4", "nd4"="nad4", "ndh4"="nad4", "nadh4"="nad4",
    "nad4l"="nad4l", "nd4l"="nad4l", "ndh4l"="nad4l", "nadh4l"="nad4l",
    "nad5"="nad5", "nd5"="nad5", "ndh5"="nad5", "nadh5"="nad5",
    "nad6"="nad6", "nd6"="nad6", "ndh6"="nad6", "nadh6"="nad6",
    # Cytochrome c oxidase
    "cox1"="cox1", "co1"="cox1", "coi"="cox1", "coxi"="cox1",
    "cox2"="cox2", "co2"="cox2", "coii"="cox2", "coxii"="cox2",
    "cox3"="cox3", "co3"="cox3", "coiii"="cox3", "coxiii"="cox3",
    # ATP synthase
    "atp6"="atp6", "atpase6"="atp6", "atp synthase 6"="atp6",
    "atp8"="atp8", "atpase8"="atp8", "atp synthase 8"="atp8",
    "atp9"="atp9", "atpase9"="atp9", "atp synthase 9"="atp9",
    # Cytochrome b
    "cob"="cob", "cytb"="cob", "cyb"="cob", "cytob"="cob",
    "cytochromeb"="cob",
    # DNA polymerase B accessory ORF at the medusozoan linear-mtDNA termini.
    # dpo / polB / dnaB are the same gene under inconsistent GenBank names (the
    # "dnaB / replication helicase" label is a misannotation); all -> dpo so they
    # share one reference DB + ruleset rule.
    "dpo"="dpo", "polb"="dpo", "dnapolymerase"="dpo", "dnapolymeraseb"="dpo",
    "dnapolymerasetypeb"="dpo", "dnab"="dpo", "dnahelicase"="dpo",
    "replicationhelicasesubunit"="dpo",
    "msh1"="msh1", "muts"="msh1", "mutshomolog"="msh1", "mismatchrepairprotein"="msh1"
  )

  key <- tolower(trimws(n))
  result <- pcg_lookup[key]
  if (!is.na(result)) return(unname(result))

  # Try collapsing all separators: "nd-1" -> "nd1", "ATP 6" -> "atp6"
  key_collapsed <- gsub("[[:space:]_-]+", "", key)
  result <- pcg_lookup[key_collapsed]
  if (!is.na(result)) return(unname(result))

  # Try parsing the name as a free-text product description
  result <- pcg_from_product(n)
  if (!is.na(result)) return(result)

  # Fall back to product field if it differs from name
  if (!is.na(product) && nchar(trimws(product)) > 0 && product != n) {
    pkey <- tolower(trimws(product))
    result <- pcg_lookup[pkey]
    if (!is.na(result)) return(unname(result))
    result <- pcg_lookup[gsub("[[:space:]_-]+", "", pkey)]
    if (!is.na(result)) return(unname(result))
    result <- pcg_from_product(product)
    if (!is.na(result)) return(result)
  }
  NA_character_
}

#' Parse a free-text product description into a canonical PCG symbol.
#' @noRd
pcg_from_product <- function(product) {
  p <- tolower(trimws(product))
  if (nchar(p) == 0) return(NA_character_)

  # NADH dehydrogenase subunit X (X may be "4L" / "4l")
  m <- regmatches(p, regexpr("nadh[^a-z0-9]*(?:dehydrogenase)?[^a-z0-9]*(?:subunit)?[^a-z0-9]*([0-9]+l?)", p, perl = TRUE))
  if (length(m) > 0 && nchar(m) > 0) {
    sub_id <- regmatches(m, regexpr("[0-9]+l?$", m, perl = TRUE))
    return(paste0("nad", sub_id))
  }

  # Cytochrome c oxidase subunit X (Roman or Arabic)
  m <- regmatches(p, regexpr("cytochrome[^a-z0-9]*(?:c)?[^a-z0-9]*oxidase[^a-z0-9]*(?:subunit)?[^a-z0-9]*(i{1,3}|[0-9]+)", p, perl = TRUE))
  if (length(m) > 0 && nchar(m) > 0) {
    sub_id <- regmatches(m, regexpr("(i{1,3}|[0-9]+)$", m, perl = TRUE))
    arabic <- switch(sub_id, "i" = "1", "ii" = "2", "iii" = "3", sub_id)
    return(paste0("cox", arabic))
  }

  # Cytochrome b / apocytochrome b
  if (grepl("(?:apo)?cytochrome[^a-z0-9]*b\\b", p, perl = TRUE)) {
    return("cob")
  }

  # ATP synthase F0 subunit X / ATPase X; "subunit a" is atp6
  if (grepl("atp[^a-z0-9]*synthase(?:[^a-z0-9]*f[0o])?[^a-z0-9]*subunit[^a-z0-9]*a\\b", p,
            perl = TRUE)) {
    return("atp6")
  }
  m <- regmatches(p, regexpr("(?:atp[^a-z0-9]*synthase|atpase)(?:[^a-z0-9]*f[0o]\\b)?[^0-9]*([0-9]+)",
                             p, perl = TRUE))
  if (length(m) > 0 && nchar(m) > 0) {
    sub_id <- regmatches(m, regexpr("[0-9]+$", m, perl = TRUE))
    return(paste0("atp", sub_id))
  }

  if (grepl("\\bmuts\\b|mismatch[^a-z0-9]*(?:dna[^a-z0-9]*)?repair", p, perl = TRUE)) {
    return("msh1")
  }

  NA_character_
}

#' Normalize a ribosomal RNA name. Returns NA if no match.
#' @noRd
normalize_rrna <- function(n, product = NA_character_) {
  rrna_lookup <- c(
    "s-rrna"="rrnS", "srrna"="rrnS", "rnr1"="rrnS", "rrns"="rrnS",
    "rrn12"="rrnS", "12s"="rrnS", "12s rrna"="rrnS",
    "12s ribosomal rna"="rrnS", "small subunit ribosomal rna"="rrnS",
    "ssu rrna"="rrnS", "ssu-rrna"="rrnS", "mtssu"="rrnS",
    "12s mitochondrial rrna"="rrnS",
    "l-rrna"="rrnL", "lrrna"="rrnL", "rnr2"="rrnL", "rrnl"="rrnL",
    "rrn16"="rrnL", "16s"="rrnL", "16s rrna"="rrnL",
    "16s ribosomal rna"="rrnL", "large subunit ribosomal rna"="rrnL",
    "lsu rrna"="rrnL", "lsu-rrna"="rrnL", "mtlsu"="rrnL",
    "16s mitochondrial rrna"="rrnL"
  )

  try_match <- function(x) {
    if (is.na(x) || nchar(trimws(x)) == 0) return(NA_character_)
    key <- tolower(trimws(x))
    key <- gsub("\\s+", " ", key)
    r <- rrna_lookup[key]
    if (!is.na(r)) return(unname(r))
    r <- rrna_lookup[gsub("[[:space:]_-]+", "", key)]
    if (!is.na(r)) return(unname(r))
    if (grepl("\\b12s\\b|small\\s*subunit|\\bssu\\b", key, perl = TRUE)) return("rrnS")
    if (grepl("\\b16s\\b|large\\s*subunit|\\blsu\\b", key, perl = TRUE)) return("rrnL")
    NA_character_
  }

  result <- try_match(n)
  if (!is.na(result)) return(result)
  if (!is.na(product) && product != n) {
    result <- try_match(product)
    if (!is.na(result)) return(result)
  }
  NA_character_
}

#' Normalize a tRNA name. Returns NA if no match.
#' @noRd
normalize_trna <- function(n, product = NA_character_) {
  aa3_to_letter <- c(
    "ala"="A", "cys"="C", "asp"="D", "glu"="E",
    "phe"="F", "gly"="G", "his"="H", "ile"="I",
    "lys"="K", "leu"="L", "met"="M", "asn"="N",
    "pro"="P", "gln"="Q", "arg"="R", "ser"="S",
    "thr"="T", "val"="V", "trp"="W", "tyr"="Y",
    # Common variants of methionine
    "fme"="M", "fmt"="M", "ime"="M"
  )
  valid_letters <- c("A","C","D","E","F","G","H","I","K","L",
                     "M","N","P","Q","R","S","T","V","W","Y")

  try_match <- function(x) {
    if (is.na(x) || nchar(trimws(x)) == 0) return(NA_character_)
    s <- trimws(x)

    # Expand "transfer RNA" -> "trna"
    s <- sub("(?i)\\btransfer\\s*rna\\b", "trna", s, perl = TRUE)
    # Strip codon-family parens like "(CUN)", "(UUR)", "(AGY)"
    s <- sub("\\s*\\([^)]*\\)\\s*$", "", s, perl = TRUE)
    # Strip a trailing 3-letter nucleotide anticodon suffix "trnA-UGC"
    # (restricted to ACGTU so uppercase AA names like "tRNA-SER" are not stripped)
    s <- sub("[-_][ACGTU]{3}$", "", s, perl = TRUE)
    # Strip trailing isoacceptor number "trnL1" -> "trnL"
    s_stripped <- sub("[0-9]+$", "", s)

    # tRNA-XXX or trnXXX with explicit 3-letter amino acid code
    # (do this BEFORE single-letter match so "tRNA-Ala" doesn't become "trnA")
    m <- regmatches(
      s_stripped,
      regexpr("(?i)\\bt(?:rna?)?\\s*[-_]?\\s*([A-Za-z]{3})\\b\\s*$",
              s_stripped, perl = TRUE)
    )
    if (length(m) > 0 && nchar(m) > 0) {
      aa <- tolower(regmatches(m, regexpr("[A-Za-z]{3}$", m, perl = TRUE)))
      letter <- aa3_to_letter[aa]
      if (!is.na(letter)) return(paste0("trn", letter))
    }

    # tRNA-X / trnX / TRN-X (single letter, 1-letter aa code)
    m <- regmatches(
      s_stripped,
      regexpr("(?i)^t[-_ ]?rn[-_ ]?a?[-_ ]?([A-Za-z])$",
              s_stripped, perl = TRUE)
    )
    if (length(m) > 0 && nchar(m) > 0) {
      letter <- toupper(substr(m, nchar(m), nchar(m)))
      if (letter %in% valid_letters) return(paste0("trn", letter))
    }

    NA_character_
  }

  result <- try_match(n)
  if (!is.na(result)) return(result)
  if (!is.na(product) && product != n) {
    result <- try_match(product)
    if (!is.na(result)) return(result)
  }
  NA_character_
}


#' Normalise a stored BLAST reference alignment to the assembly's orientation
#'
#' [compute_blast_ref_alignment()] aligns the assembly on whichever strand scores
#' higher, so a sample stored on the opposite strand from its reference comes back
#' reverse-complemented. Drawing that as-is puts the synteny view in a different
#' frame from the coverage map and the sequence editor: the same sample, with gene
#' order and orientation mirrored between two plots sitting next to each other.
#'
#' The homology is identical either way, so the correction is presentational: flip
#' the alignment back so the SAMPLE is always shown in its stored orientation and
#' let the REFERENCE track carry the reverse-complement instead.
#'
#' Deliberately independent of the `ref_based_rc` curate option. With that option
#' ON, CURATE has already flipped the assembly to the reference strand before
#' BLAST_REF_ALIGN runs, so the aligner returns "+" and this is a no-op. With it
#' OFF the assembly keeps its own orientation, and so must the plot.
#'
#' @param aln rows from the `blast_ref_alignment` table (usually one).
#' @return the same rows with `aligned_sample` / `aligned_ref` in sample
#'   orientation, `strand` set to "+", and a `ref_rc` flag recording whether the
#'   reference was flipped for display.
#' @noRd
normalize_blast_ref_alignment <- function(aln) {
  if (is.null(aln) || !is.data.frame(aln) || nrow(aln) == 0) return(aln)
  aln$ref_rc <- FALSE
  if (!all(c("strand", "aligned_sample", "aligned_ref") %in% names(aln))) return(aln)
  flip <- which(!is.na(aln$strand) & aln$strand == "-")
  if (length(flip) == 0) return(aln)
  # DNAString treats "-" as a gap character and complements it to itself, so the
  # gapped alignment strings round-trip. Case is normalised because the alphabet
  # is uppercase-only; downstream comparisons are case-insensitive anyway.
  rc_gapped <- function(s) {
    if (is.na(s) || !nzchar(s)) return(NA_character_)
    tryCatch(
      as.character(Biostrings::reverseComplement(Biostrings::DNAString(toupper(s)))),
      error = function(e) NA_character_)
  }
  for (i in flip) {
    rs <- rc_gapped(aln$aligned_sample[i])
    rr <- rc_gapped(aln$aligned_ref[i])
    # Both must flip or neither: a half-flipped pair would mis-pair every column.
    # Leave the row as the aligner wrote it if either conversion fails.
    if (is.na(rs) || is.na(rr)) next
    aln$aligned_sample[i] <- rs
    aln$aligned_ref[i]    <- rr
    aln$strand[i] <- "+"
    aln$ref_rc[i] <- TRUE
  }
  aln
}

#' Reference rotation offset for a synteny alignment
#'
#' A circular reference is rotated so the sample's first annotated gene (the
#' lowest `pos1` among genes the reference also carries) anchors both
#' sequences. The anchor goes to the reference START when the gene has the same
#' strand on both sequences, and to the reference END when the strands differ:
#' the aligner then reverse complements the sample, which puts the sample's
#' first gene last. The same rule serves a rotated circular sample (first gene is `start_gene`) and a
#' linear user contig (first gene is whatever the contig starts with).
#'
#' @param ref_feats,sample_feats data frames with `gene`, `pos1`, `pos2`,
#'   `direction`, or the compact `gene|pos1|pos2|direction;...` string the
#'   Nextflow workflow builds from those columns.
#' @return 0-based offset into the reference; 0 when unknown.
#' @noRd
ref_rotation_offset <- function(ref_feats, sample_feats) {
  parse <- function(x) {
    if (is.data.frame(x)) return(x)
    rows <- strsplit(paste(x, collapse = ""), ";", fixed = TRUE)[[1]]
    f <- strsplit(rows, "|", fixed = TRUE)
    f <- f[lengths(f) == 4L]
    if (!length(f)) return(data.frame(gene = character(), pos1 = integer(), pos2 = integer(), direction = character()))
    m <- do.call(rbind, f)
    data.frame(gene = m[, 1], pos1 = suppressWarnings(as.integer(m[, 2])),
               pos2 = suppressWarnings(as.integer(m[, 3])), direction = m[, 4],
               stringsAsFactors = FALSE)
  }
  tryCatch({
    ref <- parse(ref_feats); smp <- parse(sample_feats)
    ok <- function(d) d[!is.na(d$gene) & !is.na(d$pos1) & d$pos1 > 0, , drop = FALSE]
    ref <- ok(ref); smp <- ok(smp)
    smp <- smp[smp$gene %in% ref$gene, , drop = FALSE]
    if (!nrow(smp)) return(0L)
    a <- smp[order(smp$pos1), ][1, ]
    r <- ref[ref$gene == a$gene, , drop = FALSE]
    r <- r[order(r$pos1), ][1, ]
    if (identical(as.character(a$direction), as.character(r$direction))) {
      as.integer(r$pos1) - 1L
    } else {
      as.integer(r$pos2)
    }
  }, error = function(e) 0L)
}

#' Which side of a synteny alignment to rotate, and by how much
#'
#' A circular reference is rotated to the sample's first gene. When the reference is linear but the sample is
#' circular, the sample's alignment copy is rotated to the reference's first gene
#' instead (same rule, roles swapped); the stored sample sequence is untouched and
#' the synteny viewer maps coordinates back. Two linear sequences: neither moves.
#'
#' @param ref_feats,sample_feats data frames with `gene`, `pos1`, `pos2`,
#'   `direction`, or the compact `gene|pos1|pos2|direction;...` string the
#'   Nextflow workflow builds from those columns.
#' @param ref_topology "circular" or anything else (no rotation).
#' @param sample_topology "circular" or anything else.
#' @return list(rotation, sample_rotation), both 0-based offsets.
#' @export
alignment_rotations <- function(ref_feats, sample_feats, ref_topology = "linear",
                                sample_topology = "linear") {
  circ <- function(t) length(t) == 1L && !is.na(t) && t == "circular"
  if (circ(ref_topology)) {
    list(rotation = ref_rotation_offset(ref_feats, sample_feats), sample_rotation = 0L)
  } else if (circ(sample_topology)) {
    list(rotation = 0L, sample_rotation = ref_rotation_offset(sample_feats, ref_feats))
  } else {
    list(rotation = 0L, sample_rotation = 0L)
  }
}

#' [alignment_rotations()] for one unit, read from the project database
#' @noRd
unit_rotations <- function(con, id, path, scaffold, accession) {
  none <- list(rotation = 0L, sample_rotation = 0L)
  tryCatch({
    key <- list(as.character(id), as.integer(path), as.integer(scaffold))
    ref_topo <- DBI::dbGetQuery(
      con, "SELECT topology FROM blast_ref_sequences WHERE accession = ?",
      params = list(as.character(accession))
    )$topology
    smp_topo <- DBI::dbGetQuery(
      con, "SELECT topology FROM assemblies WHERE ID = ? AND path = ? AND scaffold = ?",
      params = key
    )$topology
    ref <- DBI::dbGetQuery(
      con, "SELECT gene, pos1, pos2, direction FROM blast_ref_annotations WHERE accession = ?",
      params = list(as.character(accession))
    )
    smp <- DBI::dbGetQuery(
      con,
      "SELECT gene, pos1, pos2, direction FROM annotations
       WHERE ID = ? AND path = ? AND scaffold = ?",
      params = key
    )
    alignment_rotations(ref, smp, ref_topo[1], smp_topo[1])
  }, error = function(e) none)
}

#' Compute and cache one unit's reference alignment on demand
#'
#' The synteny view reads \code{blast_ref_alignment}, which WF2 populates. An
#' in-app assembly edit can invalidate a row beyond repair, and an old or failed
#' run may never have written one, leaving the panel without its alignment until
#' the pipeline is re-run. This runs the same aligner the pipeline does
#' ([compute_blast_ref_alignment()]) against the CURRENT stored sequence and
#' caches the result, so the view repairs itself.
#'
#' Roughly 6 s and ~1.3 GB for a full mitogenome pair, single-threaded and
#' blocking, so callers should show a spinner and only ask for the reference the
#' user is actually looking at.
#'
#' @param max_cells refuse pairs whose dynamic-programming matrix exceeds this
#'   many cells. The aligner costs ~5 bytes per cell, so the default is ~3 GB.
#'   The pipeline runs the same alignment under a memory directive and can fail a
#'   task; here an oversized pair would take the whole app down with it.
#'
#' @return TRUE if a row was written.
#' @noRd
ensure_ref_alignment <- function(con, id, path, scaffold, accession,
                                 max_cells = 6e8) {
  if (is.null(accession) || is.na(accession) || !nzchar(accession)) return(FALSE)
  tryCatch({
    if (!DBI::dbExistsTable(con, "blast_ref_alignment")) return(FALSE)
    key <- list(as.character(id), as.integer(path), as.integer(scaffold))
    asm <- DBI::dbGetQuery(
      con, "SELECT sequence FROM assemblies WHERE ID = ? AND path = ? AND scaffold = ?",
      params = key
    )$sequence
    if (length(asm) == 0 || is.na(asm[1]) || !nzchar(asm[1])) return(FALSE)
    ref <- DBI::dbGetQuery(
      con, "SELECT sequence FROM blast_ref_sequences WHERE accession = ?",
      params = list(as.character(accession))
    )$sequence
    if (length(ref) == 0 || is.na(ref[1]) || !nzchar(ref[1])) return(FALSE)
    if (as.numeric(nchar(asm[1])) * as.numeric(nchar(ref[1])) > max_cells) {
      message("ensure_ref_alignment: ", id, ".", path, ".", scaffold,
              " vs ", accession, " is too large to align in the app; ",
              "re-run the pipeline for this sample instead")
      return(FALSE)
    }

    out <- tempfile(fileext = ".csv")
    on.exit(unlink(out), add = TRUE)
    rot <- unit_rotations(con, id, path, scaffold, accession)
    compute_blast_ref_alignment(
      assembly_seq    = asm[1],
      ref_seq         = ref[1],
      rotation        = rot$rotation,
      output_file     = out,
      sample_rotation = rot$sample_rotation
    )
    if (!file.exists(out)) return(FALSE)
    res <- utils::read.csv(out, stringsAsFactors = FALSE)
    if (nrow(res) == 0 || is.na(res$aligned_sample[1]) || !nzchar(res$aligned_sample[1])) {
      return(FALSE)
    }
    DBI::dbExecute(
      con,
      "INSERT OR REPLACE INTO blast_ref_alignment
         (ID, path, scaffold, accession, aligned_sample, aligned_ref, rotation,
          ref_length, ref_start, strand, sample_rotation, time_stamp)
       VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
      params = list(
        as.character(id), as.integer(path), as.integer(scaffold),
        as.character(accession),
        res$aligned_sample[1], res$aligned_ref[1],
        as.integer(res$rotation[1]), as.integer(res$ref_length[1]),
        as.integer(res$ref_start[1]), as.character(res$strand[1]),
        as.integer(res$sample_rotation[1]),
        as.integer(Sys.time())
      )
    )
    TRUE
  }, error = function(e) FALSE)
}

#' Pre-compute a whole-genome pairwise alignment of a sample against its BLAST
#' reference and write the result for ingestion into the
#' \code{blast_ref_alignment} SQLite table.
#'
#' Called from the \code{blast_ref_align} Nextflow process after annotation is
#' complete.  Both sequences are passed as plain nucleotide strings (no headers,
#' no line-breaks) so that this function can run entirely from file-based inputs
#' without a database connection.
#'
#' @param assembly_seq nucleotide sequence string for the sample assembly
#' @param ref_seq nucleotide sequence string for the BLAST reference genome
#' @param sample_rotation integer offset (0-based) applied to the SAMPLE copy
#'   before aligning, for a circular sample against a linear reference; the
#'   stored sequence is not changed
#' @param rotation integer offset (0-based) used to rotate the reference so
#'   that it starts at the same anchor gene as the sample assembly.  Equals
#'   \code{pos1 - 1} of the anchor gene in the reference's
#'   \code{blast_ref_annotations} record.
#' @param output_file path to write a one-row CSV with columns
#'   \code{aligned_sample}, \code{aligned_ref}, \code{rotation},
#'   \code{ref_length}
#'
#' @export
compute_blast_ref_alignment <- function(assembly_seq, ref_seq, rotation = 0L,
                                        output_file, sample_rotation = 0L) {
  empty <- data.frame(
    aligned_sample  = character(),
    aligned_ref     = character(),
    rotation        = integer(),
    ref_length      = integer(),
    ref_start       = integer(),
    strand          = character(),
    sample_rotation = integer()
  )

  # Quick guard: first character must be a valid IUPAC nucleotide.
  # Catches HTML error responses or other garbage from a failed NCBI fetch
  # without scanning the full sequence string in the master process.
  if (!grepl("^[ACGTNacgtnRYSWKMBDHVryswkmbdhv]", ref_seq)) {
    message("compute_blast_ref_alignment: ref_seq does not appear to be a valid nucleotide sequence, skipping")
    write.csv(empty, output_file, row.names = FALSE)
    return(invisible(NULL))
  }

  tryCatch({
    rotation <- as.integer(rotation)
    sample_rotation <- as.integer(sample_rotation)

    # Sanitise: keep only valid IUPAC nucleotide characters
    clean <- function(s) gsub("[^ACGTNacgtnRYSWKMBDHVryswkmbdhv]", "N", s)
    sample_dna <- Biostrings::DNAString(clean(assembly_seq))
    ref_dna    <- Biostrings::DNAString(clean(ref_seq))
    ref_len    <- length(ref_dna)

    rot <- function(x, k) {
      n <- length(x)
      if (is.na(k) || k <= 0L || k >= n) return(x)
      Biostrings::xscat(Biostrings::subseq(x, k + 1L, n), Biostrings::subseq(x, 1L, k))
    }
    # Rotate the reference so anchor gene aligns with sample start (circular refs),
    # or the sample copy so it starts where a linear reference does (circular samples).
    ref_dna    <- rot(ref_dna, rotation)
    sample_dna <- rot(sample_dna, sample_rotation)

    # baseOnly = FALSE so the matrix includes IUPAC ambiguity codes (esp. N, code
    # 15). Consensus/joined Path 0 assemblies carry N gap-spacers and ambiguity
    # masks; with baseOnly = TRUE those hit "key 15 not in lookup table" and the
    # whole alignment is silently dropped (errorStrategy 'ignore'), so no synteny.
    subMx <- pwalign::nucleotideSubstitutionMatrix(
      match = 1, mismatch = -1, baseOnly = FALSE
    )
    # Fitting alignment: pattern (sample) global, subject (reference) LOCAL, so a
    # short scaffold maps to just its homologous WINDOW of the reference instead of
    # being force-fit across the whole genome (which would be mostly gaps and
    # end-biased). Try both strands and keep the higher-scoring orientation - a
    # global alignment is reverse-complement-blind and silently misses a
    # reverse-strand fragment. For a near-complete scaffold the window spans (near)
    # the whole reference, so this degenerates to the old global behaviour.
    fit <- function(pat) {
      pwalign::pairwiseAlignment(
        pattern = pat, subject = ref_dna, substitutionMatrix = subMx,
        gapOpening = 10, gapExtension = 4, type = "global-local"
      )
    }
    aln_fwd <- fit(sample_dna)
    aln_rev <- fit(Biostrings::reverseComplement(sample_dna))
    if (pwalign::score(aln_rev) > pwalign::score(aln_fwd)) {
      aln <- aln_rev; strand <- "-"
    } else {
      aln <- aln_fwd; strand <- "+"
    }

    # Reference window that the scaffold maps to (1-based, rotated-ref coords).
    # Qualify start/end: inside the package namespace the bare generics resolve to
    # stats::start/end (length-2), not the Biostrings AlignedXStringSet methods.
    ws <- BiocGenerics::start(pwalign::subject(aln))
    we <- BiocGenerics::end(pwalign::subject(aln))
    aln_samp_win <- as.character(pwalign::alignedPattern(aln))
    aln_ref_win  <- as.character(pwalign::alignedSubject(aln))

    # Pad the window back to a full-length alignment so aligned_ref (ungapped)
    # still equals the whole reference: the synteny plot projects reference genes
    # by counting non-gap ref bases, so it needs the full reference present. The
    # scaffold's own bases occupy only [ws, we]; everything else is a sample gap.
    lead_ref  <- if (ws > 1L) as.character(Biostrings::subseq(ref_dna, 1L, ws - 1L)) else ""
    trail_ref <- if (we < ref_len) as.character(Biostrings::subseq(ref_dna, we + 1L, ref_len)) else ""
    aligned_ref    <- paste0(lead_ref, aln_ref_win, trail_ref)
    aligned_sample <- paste0(strrep("-", ws - 1L), aln_samp_win, strrep("-", ref_len - we))

    result <- data.frame(
      aligned_sample = aligned_sample,
      aligned_ref    = aligned_ref,
      rotation       = rotation,
      ref_length     = ref_len,
      ref_start      = ws - 1L,   # 0-based window start in rotated-ref coords
      strand         = strand,
      sample_rotation = sample_rotation,
      stringsAsFactors = FALSE
    )
    write.csv(result, output_file, row.names = FALSE)

  }, error = function(e) {
    message("compute_blast_ref_alignment error: ", e$message)
    write.csv(empty, output_file, row.names = FALSE)
  })
  invisible(NULL)
}

#' Read the local BLAST database provenance published by the pipeline
#'
#' The database lives inside the container, so the app cannot read it directly:
#' on HPC the container only exists on the compute nodes. Instead, blast_genbank
#' copies the database's VERSION file next to each sample's hits, and this reads
#' the most recently written copy.
#'
#' @param dir_out Project output directory (\code{session$userData$dir_out}).
#'
#' @return A named list with the parsed VERSION fields plus \code{built_date}
#'   (ISO date only), or NULL when no local search has run in this project or the
#'   file carries no usable build date.
#'
#' @keywords internal
local_blast_db_info <- function(dir_out) {
  # length() guard first: dir_out comes from a str_extract over .config, which
  # yields character(0) when nothing matches and length 2 when two lines mention
  # publishDir. Either would error inside `||` and take the modal down with it.
  if (is.null(dir_out) || length(dir_out) != 1L || is.na(dir_out) ||
      !dir.exists(dir_out)) {
    return(NULL)
  }
  # Targeted glob, not a recursive walk: this runs synchronously when the BLAST
  # options modal opens, and a real project's output tree holds assemblies,
  # annotations and BAMs, so recursing it would block the Shiny session.
  files <- Sys.glob(file.path(dir_out, "*", "assemble", "*", "blast_db_VERSION.txt"))
  if (length(files) == 0) {
    return(NULL)
  }
  # Newest wins: a project can hold copies from different container images if
  # some samples were re-run after an update.
  newest <- files[which.max(file.mtime(files))]

  lines <- tryCatch(readLines(newest, warn = FALSE), error = function(e) character(0))
  parts <- strsplit(lines[nzchar(lines)], "\t", fixed = TRUE)
  parts <- parts[lengths(parts) >= 2]
  if (length(parts) == 0) {
    return(NULL)
  }
  info <- stats::setNames(
    lapply(parts, function(x) paste(x[-1], collapse = "\t")),
    vapply(parts, `[`, character(1), 1)
  )
  if (is.null(info$built)) {
    return(NULL)
  }
  info$built_date <- substr(info$built, 1, 10)
  info$path <- newest
  info
}

#' Modal note stating when the bundled BLAST database was built
#'
#' Plain fact, deliberately not a staleness warning: users pinned to an older
#' container for reproducibility should not be nagged.
#'
#' @param dir_out Project output directory (\code{session$userData$dir_out}).
#'
#' @return A shiny tag.
#'
#' @keywords internal
local_blast_db_note <- function(dir_out) {
  info <- local_blast_db_info(dir_out)
  txt <- if (is.null(info)) {
    paste0("Bundled BLAST database: build date is recorded the first time a ",
           "local search runs in this project.")
  } else {
    n <- info$sequences
    n_txt <- if (!is.null(n) && grepl("^[0-9]+$", n)) {
      paste0(", ", formatC(as.numeric(n), format = "d", big.mark = ","), " sequences")
    } else {
      ""
    }
    paste0("Bundled BLAST database built ", info$built_date, n_txt, ".")
  }
  shiny::tags$p(
    class = "text-muted",
    style = "margin-top: -6px; margin-bottom: 14px; font-size: 0.85em;",
    txt
  )
}
