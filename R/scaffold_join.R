#' Multi-scaffold assembly joining
#'
#' Reference-guided ordering of the scaffolds of a single fragmented assembly
#' path into one joined sequence: map each scaffold to a reference mitogenome
#' with minimap2, order + orient by reference coordinate, insert N-gap spacers
#' where scaffolds are disjoint, and stitch per-position coverage to match.
#'
#' Pure-logic functions here back both the automatic Nextflow join (WF1) and the
#' in-app manual override editor, so they take/return plain vectors and
#' data.frames and never touch Shiny or the database directly.
#'
#' @name scaffold_join
#' @keywords internal
NULL

#' Is a sample eligible for automatic scaffold joining?
#'
#' Eligible when exactly one assembler path is present and that path is
#' fragmented into more than one scaffold. Samples with multiple competing paths
#' that are also fragmented are NOT eligible (ambiguous which path's scaffolds to
#' join) and are left blocked.
#'
#' @param assemblies_df data.frame with integer `path` and `scaffold` columns
#'   (the per-scaffold rows for one sample, path 0 / ignored rows excluded by
#'   the caller as appropriate).
#' @return TRUE if single-path multi-scaffold.
#' @noRd
scaffold_join_eligible <- function(assemblies_df) {
  raw <- assemblies_df[!is.na(assemblies_df$path) & assemblies_df$path > 0, , drop = FALSE]
  if (nrow(raw) == 0) return(FALSE)
  n_paths <- length(unique(raw$path))
  max_scaf <- max(table(raw$path))
  n_paths == 1 && max_scaf > 1
}

#' Which of a set of sample IDs are join-eligible
#'
#' Applies [scaffold_join_eligible()] per sample. Backs the app's "Redo
#' scaffold join" action.
#'
#' @param ids Character vector of sample IDs to check.
#' @param assemblies_df data.frame with `ID`, `path`, `scaffold` for those IDs.
#' @return The subset of `ids` that are join-eligible.
#' @noRd
redo_join_eligible_ids <- function(ids, assemblies_df) {
  eligible <- vapply(ids, function(id) {
    scaffold_join_eligible(assemblies_df[assemblies_df$ID == id, , drop = FALSE])
  }, logical(1))
  ids[eligible]
}

#' Classify sample IDs for a scaffold-join redo request
#'
#' Combines join-eligibility with a check for missing published assembly
#' output, so both preconditions of the "Redo scaffold join" action are
#' testable without Shiny. Callers get `missing_ids` from
#' [stale_assemble_dirs()] (`$ID` column).
#'
#' @param ids Character vector of requested sample IDs.
#' @param assemblies_df data.frame with `ID`, `path`, `scaffold` for those IDs.
#' @param missing_ids Character vector of IDs known to be missing published
#'   assembly output.
#' @param join_off_ids Character vector of IDs whose assembly parameter set has
#'   the scaffold-join toggle off. Queueing a redo for one of those is refused:
#'   the join would run, report "skipped", and finalise the sample as done,
#'   which on a sample sitting at state 3 would launder a real failure into a
#'   success.
#' @param no_ref_ids Character vector of IDs with no BLAST reference accession.
#'   The join has nothing to align scaffolds against, so a redo would report the
#'   sample as missing an input. A fragmented sample with BLAST switched off is
#'   legitimately at state 2, and the redo must not demote it.
#' @return list with five character vectors partitioning `ids`: `ready`
#'   (safe to set `join_switch = 1`), `not_eligible`, `missing_output`,
#'   `join_off`, `no_ref`.
#' @noRd
redo_join_plan <- function(ids, assemblies_df, missing_ids = character(0),
                           join_off_ids = character(0),
                           no_ref_ids = character(0)) {
  eligible <- redo_join_eligible_ids(ids, assemblies_df)
  not_eligible <- setdiff(ids, eligible)
  missing_output <- intersect(eligible, missing_ids)
  join_off <- setdiff(intersect(eligible, join_off_ids), missing_output)
  no_ref <- setdiff(intersect(eligible, no_ref_ids), c(missing_output, join_off))
  ready <- setdiff(eligible, c(missing_output, join_off, no_ref))
  list(ready = ready, not_eligible = not_eligible,
       missing_output = missing_output, join_off = join_off,
       no_ref = no_ref)
}

#' IDs with no BLAST reference accession recorded
#'
#' Must be fed the `assemble` table as stored, NOT the Assemble app table:
#' the app blanks `blast_accession` for display whenever a sample keeps more
#' than one scaffold, and every join-eligible sample keeps more than one, so
#' the display value would refuse a redo for exactly the samples the redo
#' exists for.
#'
#' @param ids Character vector of sample IDs.
#' @param assemble_df data.frame with `ID` and `blast_accession` columns,
#'   collected from the `assemble` table.
#' @return Character vector, the subset of `ids` with no usable accession.
#' @noRd
redo_join_no_ref_ids <- function(ids, assemble_df) {
  if (is.null(assemble_df) || nrow(assemble_df) == 0L ||
      !"blast_accession" %in% names(assemble_df)) {
    return(character(0))
  }
  acc <- assemble_df$blast_accession[match(ids, assemble_df$ID)]
  ids[is.na(acc) | !nzchar(as.character(acc))]
}

#' Choose a single reference accession for a multi-scaffold sample
#'
#' Scaffolds can carry different BLAST hits, but all must map to ONE reference or
#' their coordinates are not comparable. Weight each distinct accession by
#' `length * (blast_pident / 100)` and pick the max; ties broken toward a
#' complete reference (when `ref_length` supplied) then the longest scaffold's
#' hit.
#'
#' @param scaffolds_df data.frame with `blast_accession`, `length`,
#'   `blast_pident`, and optionally `ref_length` columns.
#' @return single accession string, or NA if none available.
#' @noRd
choose_reference <- function(scaffolds_df) {
  df <- scaffolds_df[!is.na(scaffolds_df$blast_accession) &
                       nzchar(scaffolds_df$blast_accession), , drop = FALSE]
  if (nrow(df) == 0) return(NA_character_)
  pid <- suppressWarnings(as.numeric(df$blast_pident))
  pid[is.na(pid)] <- 0
  len <- suppressWarnings(as.numeric(df$length))
  len[is.na(len)] <- 0
  df$weight <- len * (pid / 100)
  agg <- stats::aggregate(weight ~ blast_accession, data = df, FUN = sum)
  ord <- order(-agg$weight)
  agg <- agg[ord, , drop = FALSE]
  agg$blast_accession[1]
}

#' Parse the workflow's per-scaffold BLAST-hit string
#'
#' @param s ';'-separated records of "scaffold|accession|pident" (as emitted by
#'   BLAST_GENBANK). "NO HIT" / empty accessions become NA.
#' @param scaf_len named numeric of scaffold lengths (names = scaffold ids), used
#'   to fill the `length` column that [choose_reference()] weights by.
#' @return data.frame(scaffold, length, blast_accession, blast_pident), or NULL
#'   when `s` is empty (caller falls back to the DB).
#' @noRd
parse_scaffold_hits <- function(s, scaf_len = NULL) {
  if (is.null(s) || length(s) != 1 || is.na(s) || !nzchar(s)) return(NULL)
  recs <- strsplit(s, ";", fixed = TRUE)[[1]]
  recs <- recs[nzchar(recs)]
  if (length(recs) == 0) return(NULL)
  parts <- strsplit(recs, "|", fixed = TRUE)
  scaffold <- vapply(parts, function(p) if (length(p) >= 1) p[1] else NA_character_, character(1))
  acc      <- vapply(parts, function(p) if (length(p) >= 2) p[2] else NA_character_, character(1))
  pid      <- vapply(parts, function(p) if (length(p) >= 3) p[3] else NA_character_, character(1))
  acc[acc %in% c("", "NO HIT", "NA", "null")] <- NA_character_
  len <- if (!is.null(scaf_len)) unname(scaf_len[scaffold]) else rep(NA_real_, length(scaffold))
  data.frame(
    scaffold = scaffold,
    length = as.numeric(len),
    blast_accession = acc,
    blast_pident = suppressWarnings(as.numeric(pid)),
    stringsAsFactors = FALSE
  )
}

#' Do a sample's scaffolds carry conflicting BLAST hits?
#'
#' Joining scaffolds that hit different references is risky (poor overlap, bad
#' joins), so the automatic join is skipped and the app forces an explicit user
#' override in this case.
#'
#' @param scaffolds_df data.frame with a `blast_accession` column.
#' @return TRUE when more than one distinct non-empty accession is present.
#' @noRd
scaffold_hits_disagree <- function(scaffolds_df) {
  if (is.null(scaffolds_df) || is.null(scaffolds_df$blast_accession)) return(FALSE)
  acc <- scaffolds_df$blast_accession
  # 'NO HIT' is the sentinel the pipeline writes for a scaffold that was BLASTed
  # and matched nothing; it is not an accession and must not count as a second
  # opinion. parse_scaffold_hits() already drops it, but rows read straight from
  # the assemblies table do not go through that path. Counting it disagrees with
  # the real accession and silently cancels the automatic join.
  acc <- acc[!is.na(acc) & nzchar(acc) & acc != "NO HIT"]
  length(unique(acc)) > 1
}

#' Record the join's outcome next to its other outputs
#'
#' Mirrors the `status.txt` / `note.txt` pair [find_mito()] writes: the workflow
#' declares these files and turns them into sample state. Written on every exit
#' of [run_scaffold_join()], so a missing file means the task died.
#'
#' @param out_dir directory the join writes its outputs to.
#' @param outcome "joined" (a joined scaffold was built), "declined" (ran and
#'   deliberately did not join) or "skipped" (the join is toggled off).
#' @param note the join note ("joined") or reason ("declined"), shown in the
#'   app's Scaffold notes column. "skipped" writes a truly empty file (zero
#'   bytes, no trailing newline) so a size or nzchar test is enough downstream.
#' @noRd
write_join_outcome <- function(out_dir, outcome, note = "") {
  writeLines(outcome, file.path(out_dir, "join_status.txt"))
  note_fn <- file.path(out_dir, "join_note.txt")
  if (nzchar(note)) writeLines(note, note_fn) else file.create(note_fn)
}

#' Why the join declined to build a joined scaffold
#'
#' @param sc per-scaffold BLAST hits.
#' @return single human-readable string.
#' @noRd
join_declined_note <- function(sc) {
  acc <- sc$blast_accession
  acc <- unique(acc[!is.na(acc) & nzchar(acc) & acc != "NO HIT"])
  paste0("Not joined: the contigs match different GenBank references (", and_list(acc),
         "), so they were left separate.\n",
         "Check each contig's BLAST hit in the assembly details; you can still join them there.")
}

#' Locate the minimap2 binary
#'
#' Honors `options(MitoPilot.minimap2=)`, else `minimap2` on PATH. Returns "" if
#' not found (callers disable reference-guided layout in that case).
#' @noRd
find_minimap2 <- function() {
  p <- getOption("MitoPilot.minimap2", "")
  if (nzchar(p)) return(p)
  unname(Sys.which("minimap2"))
}

#' Map scaffolds to a reference mitogenome with minimap2
#'
#' @param scaffold_seqs named character vector of scaffold sequences (names are
#'   the scaffold identifiers used downstream).
#' @param ref_seq reference mitogenome sequence (single string).
#' @param minimap2 path to the minimap2 binary.
#' @return data.frame with one best row per scaffold:
#'   `scaffold, ref_start, ref_end, strand, nmatch, qcov, mapped`. `qcov` is the
#'   fraction of the scaffold covered by its best alignment (a "maps reasonably
#'   well" signal). Scaffolds with no alignment get `mapped = FALSE`, NA coords,
#'   and `qcov = 0`.
#' @noRd
map_scaffolds_to_reference <- function(scaffold_seqs, ref_seq,
                                       minimap2 = getOption("MitoPilot.minimap2", "minimap2")) {
  scaffolds <- names(scaffold_seqs)
  empty <- data.frame(
    scaffold = scaffolds, ref_start = NA_integer_, ref_end = NA_integer_,
    strand = NA_character_, nmatch = NA_integer_, qcov = 0, qstart = NA_integer_,
    mapped = FALSE, stringsAsFactors = FALSE
  )
  if (length(scaffold_seqs) == 0 || is.na(ref_seq) || !nzchar(ref_seq)) return(empty)

  rows <- run_minimap2_paf(scaffold_seqs, ref_seq, minimap2)
  if (nrow(rows) == 0) return(empty)

  best <- collapse_scaffold_blocks(rows)
  out <- merge(empty[, "scaffold", drop = FALSE], best, by = "scaffold", all.x = TRUE)
  out$qcov[is.na(out$qcov)] <- 0
  out$mapped <- !is.na(out$ref_start)
  out[match(scaffolds, out$scaffold), , drop = FALSE]
}

#' Map scaffolds against every candidate reference (long-format, for precompute)
#'
#' Runs [map_scaffolds_to_reference()] once per candidate reference and stacks the
#' results with a `ref_accession` column. Written to the DB by the Nextflow join
#' so the in-app manual editor can build layouts WITHOUT minimap2 installed.
#'
#' @param scaffold_seqs named character vector of scaffold sequences.
#' @param ref_seqs named character vector of reference sequences (names are the
#'   accessions; one mapping block is produced per non-empty entry).
#' @param minimap2 path to the minimap2 binary.
#' @return long data.frame: `ref_accession` plus the columns from
#'   [map_scaffolds_to_reference()] (`scaffold, ref_start, ref_end, strand,
#'   nmatch, qcov, qstart, mapped`); empty data.frame when nothing to map.
#' @noRd
compute_scaffold_mappings <- function(scaffold_seqs, ref_seqs,
                                      minimap2 = getOption("MitoPilot.minimap2", "minimap2")) {
  empty <- data.frame(
    ref_accession = character(0), scaffold = character(0),
    ref_start = integer(0), ref_end = integer(0), strand = character(0),
    nmatch = integer(0), qcov = numeric(0), qstart = integer(0),
    mapped = logical(0), stringsAsFactors = FALSE)
  if (length(scaffold_seqs) == 0 || length(ref_seqs) == 0) return(empty)
  accs <- names(ref_seqs)
  blocks <- lapply(seq_along(ref_seqs), function(i) {
    rs <- ref_seqs[[i]]
    if (is.na(rs) || !nzchar(rs)) return(NULL)
    m <- map_scaffolds_to_reference(scaffold_seqs, rs, minimap2)
    cbind(ref_accession = accs[i], m, stringsAsFactors = FALSE)
  })
  blocks <- blocks[!vapply(blocks, is.null, logical(1))]
  if (length(blocks) == 0) return(empty)
  do.call(rbind, blocks)
}

#' Load precomputed scaffold->reference mappings from the DB
#'
#' Reads the `scaffold_mappings` rows for one sample + accession and returns them
#' in the same shape [map_scaffolds_to_reference()] produces, so
#' [derive_scaffold_layout()] consumes them unchanged (no minimap2 needed).
#'
#' @param con a DBI connection.
#' @param ID sample id.
#' @param accession chosen reference accession.
#' @return data.frame with `scaffold, ref_start, ref_end, strand, nmatch, qcov,
#'   qstart, mapped`, or NULL when no rows exist.
#' @noRd
load_scaffold_mappings <- function(con, ID, accession) {
  if (is.null(accession) || is.na(accession) || !nzchar(accession)) return(NULL)
  # suppressWarnings: unmapped rows store empty strings in numeric columns, so
  # SQLite fetches those columns as character and warns about mixed types; we
  # coerce them back below.
  rows <- tryCatch(
    suppressWarnings(DBI::dbGetQuery(con, paste0(
      "SELECT scaffold, ref_start, ref_end, strand, nmatch, qcov, qstart, mapped ",
      "FROM scaffold_mappings WHERE ID = ? AND ref_accession = ?"),
      params = list(ID, accession))),
    error = function(e) NULL)
  if (is.null(rows) || nrow(rows) == 0) return(NULL)
  rows$scaffold <- as.character(rows$scaffold)
  rows$mapped <- as.logical(rows$mapped)
  # Unmapped scaffolds are stored as empty strings in these numeric columns, which
  # makes SQLite return the whole column as character; coerce back so downstream
  # ordering and gap arithmetic do not break.
  for (col in c("ref_start", "ref_end", "qstart", "nmatch")) {
    if (col %in% names(rows)) rows[[col]] <- suppressWarnings(as.integer(rows[[col]]))
  }
  rows$qcov <- suppressWarnings(as.numeric(rows$qcov))
  rows$qcov[is.na(rows$qcov)] <- 0
  rows
}

#' Total length covered by a set of (possibly overlapping) intervals
#' @noRd
union_len <- function(starts, ends) {
  if (length(starts) == 0) return(0)
  o <- order(starts)
  s <- starts[o]; e <- ends[o]
  total <- 0; cur_s <- s[1]; cur_e <- e[1]
  for (i in seq_along(s)[-1]) {
    if (s[i] <= cur_e) {
      cur_e <- max(cur_e, e[i])
    } else {
      total <- total + (cur_e - cur_s); cur_s <- s[i]; cur_e <- e[i]
    }
  }
  total + (cur_e - cur_s)
}

#' Run minimap2 (query seqs vs one reference) and parse the PAF
#' @param query_seqs named character vector of query sequences.
#' @param ref_seq reference sequence (single string).
#' @return parsed PAF data.frame (see [parse_paf()]); empty on failure.
#' @noRd
run_minimap2_paf <- function(query_seqs, ref_seq,
                             minimap2 = getOption("MitoPilot.minimap2", "minimap2"),
                             cigar = FALSE) {
  empty <- parse_paf(character(0))
  if (length(query_seqs) == 0 || is.na(ref_seq) || !nzchar(ref_seq)) return(empty)
  qfile <- tempfile(fileext = ".fa")
  tfile <- tempfile(fileext = ".fa")
  on.exit(unlink(c(qfile, tfile)), add = TRUE)
  nm <- names(query_seqs)
  writeLines(unlist(lapply(nm, function(s) c(paste0(">", s), query_seqs[[s]]))), qfile)
  writeLines(c(">ref", ref_seq), tfile)
  # Mitogenome references are often cross-species (~25-30% divergent); the asm20
  # preset alone (k=19) misses them, so use a smaller k-mer for sensitivity.
  mm_args <- getOption("MitoPilot.minimap2_args", c("-x", "asm20", "-k", "13"))
  if (isTRUE(cigar)) mm_args <- c(mm_args, "-c")
  paf <- tryCatch(
    system2(minimap2, c(mm_args, shQuote(tfile), shQuote(qfile)),
            stdout = TRUE, stderr = FALSE),
    error = function(e) character(0)
  )
  parse_paf(paf)
}

#' Parse minimap2 PAF lines (tab-separated, no extra dependency)
#' @noRd
parse_paf <- function(paf_lines) {
  parts <- strsplit(paf_lines, "\t", fixed = TRUE)
  parts <- parts[vapply(parts, length, integer(1)) >= 12]
  if (length(parts) == 0) {
    return(data.frame(scaffold = character(0), qlen = integer(0),
                      qstart = integer(0), qend = integer(0), strand = character(0),
                      ref_start = integer(0), ref_end = integer(0),
                      nmatch = integer(0), cigar = character(0),
                      stringsAsFactors = FALSE))
  }
  # CIGAR (cg:Z:) tag if present (only with minimap2 -c), captured before truncating.
  cig <- vapply(parts, function(p) {
    hit <- grep("^cg:Z:", p, value = TRUE)
    if (length(hit)) sub("^cg:Z:", "", hit[1]) else NA_character_
  }, character(1))
  m <- do.call(rbind, lapply(parts, `[`, 1:12))
  data.frame(
    scaffold  = m[, 1],
    qlen      = as.integer(m[, 2]),
    qstart    = as.integer(m[, 3]),
    qend      = as.integer(m[, 4]),
    strand    = m[, 5],
    ref_start = as.integer(m[, 8]),
    ref_end   = as.integer(m[, 9]),
    nmatch    = as.integer(m[, 10]),
    cigar     = cig,
    stringsAsFactors = FALSE
  )
}

#' Reduce one scaffold's same-strand blocks to a single colinear chain
#'
#' Anchors on the largest-nmatch block and walks outwards in reference order,
#' keeping a block only when it is monotone in BOTH the reference and the query
#' relative to the last block kept. That drops origin-wrap and distant
#' repeat/secondary blocks, which reverse one of the two axes and would otherwise
#' balloon the reference extent in [collapse_scaffold_blocks()].
#'
#' Monotonicity rather than a fixed diagonal band: a real indel shifts the
#' diagonal by its own length, so a banded test discards the far side of any
#' indel bigger than the band and then recomputes the extent from the surviving
#' half. A monotone walk admits a colinear indel of any size while still
#' rejecting a wrap. minimap2 reports query coordinates on the forward strand
#' regardless of `strand`, so on '-' the query runs backwards as the reference
#' advances.
#'
#' @param gs single-strand PAF rows for one scaffold (columns `strand`,
#'   `ref_start`, `ref_end`, `qstart`, `qend`, `nmatch`).
#' @param slop bp of overlap tolerated between consecutive blocks (block ends
#'   commonly overhang each other by a few bases).
#' @return the subset of `gs` forming the anchor block's colinear chain.
#' @noRd
colinear_chain <- function(gs, slop = 100L) {
  if (nrow(gs) <= 1L) return(gs)
  g <- gs[order(gs$ref_start, gs$ref_end), , drop = FALSE]
  a <- which.max(g$nmatch)
  minus <- identical(as.character(g$strand[1]), "-")
  keep <- rep(FALSE, nrow(g))
  keep[a] <- TRUE
  # forward: reference advances, so the query must advance too ('+') or retreat ('-')
  last <- a
  if (a < nrow(g)) for (i in (a + 1L):nrow(g)) {
    ok <- g$ref_start[i] >= g$ref_end[last] - slop &&
      if (minus) g$qend[i] <= g$qstart[last] + slop else g$qstart[i] >= g$qend[last] - slop
    if (isTRUE(ok)) { keep[i] <- TRUE; last <- i }
  }
  # backward: mirror image of the same test
  last <- a
  if (a > 1L) for (i in (a - 1L):1L) {
    ok <- g$ref_end[i] <= g$ref_start[last] + slop &&
      if (minus) g$qstart[i] >= g$qend[last] - slop else g$qend[i] <= g$qstart[last] + slop
    if (isTRUE(ok)) { keep[i] <- TRUE; last <- i }
  }
  g[keep, , drop = FALSE]
}

#' Collapse a scaffold's PAF alignment blocks to one placement row
#'
#' A scaffold crossing a duplication/rearrangement maps to the reference in
#' several colinear blocks; a single best block underplaces its order and gaps.
#' Orientation = the strand carrying the most matched residues; reference
#' placement = the UNION extent (`min(ref_start)`..`max(ref_end)`) of that
#' strand's blocks. `qstart`/`ref_start` are kept as a colinear pair (the block
#' at min `ref_start`) so the zoom view can still map reference positions back to
#' scaffold bases. `qcov` is the union of query intervals across the dominant
#' strand's colinear chain (the same blocks used for the placement extent).
#'
#' @param rows parsed PAF rows (see [parse_paf()]) for one or more scaffolds.
#' @return one row per scaffold: `scaffold, ref_start, ref_end, strand, nmatch,
#'   qcov, qstart`.
#' @noRd
collapse_scaffold_blocks <- function(rows) {
  do.call(rbind, lapply(split(rows, rows$scaffold), function(g) {
    by_strand <- tapply(g$nmatch, g$strand, sum)
    dom <- names(by_strand)[which.max(by_strand)]
    gs_all <- g[g$strand == dom, , drop = FALSE]
    # Keep only the dominant strand's colinear chain so an origin-wrap or a
    # distant repeat/secondary block cannot balloon the reference extent.
    gs <- colinear_chain(gs_all)
    anchor <- gs[which.min(gs$ref_start), , drop = FALSE]
    data.frame(
      scaffold  = g$scaffold[1],
      ref_start = min(gs$ref_start),
      ref_end   = max(gs$ref_end),
      strand    = dom,
      nmatch    = sum(gs$nmatch),
      # qcov over ALL the dominant strand's blocks, not the pruned chain: pruning
      # exists to keep a wrap from inflating the reference extent, but a wrapping
      # or rearranged scaffold still genuinely covers the query it aligns over,
      # and scoring it on half its blocks lets min_qcov drop a real scaffold.
      qcov      = union_len(gs_all$qstart, gs_all$qend) / gs_all$qlen[1],
      # Colinear (ref_start, qstart) pair for the zoom view. On '-' the sequence
      # the zoom indexes is reverse-complemented, so the forward-query PAF
      # coordinate has to be flipped to match it.
      qstart    = if (identical(dom, "-")) anchor$qlen - anchor$qend else anchor$qstart,
      stringsAsFactors = FALSE
    )
  }))
}

#' Per-reference-position scaffold bases for ONE reference window (lazy)
#'
#' For the base-pair zoom: aligns the scaffold sub-region that maps to
#' `[win_start, win_end]` against the reference window. Keeping each alignment
#' small works for divergent references (where minimap2 `-c` CIGAR is unreliable).
#'
#' The sub-region is estimated from the cached colinear offset, which is anchored
#' on ONE block (the lowest `ref_start`), so its error grows with distance from
#' that anchor and with every indel in between - the reason scaffolds that show a
#' bar in the overview plot could render blank here. Three defences:
#'
#' 1. the sub-region widens in proportion to that distance;
#' 2. a candidate alignment is scored against the reference window and rejected
#'    below `min_identity`, so a drifted estimate yields an honest blank instead
#'    of confidently wrong bases;
#' 3. when the estimate covers little of the window (or there is no offset to
#'    extrapolate from at all) the whole oriented scaffold is realigned to the
#'    window and the better-covering result wins.
#'
#' @param ref_seq reference sequence.
#' @param layout_inc included layout rows (need `scaffold, rc, ref_start, ref_end,
#'   qstart`); `ref_start`/`qstart` are 0-based as emitted by minimap2.
#' @param oriented_seqs named character vector of ORIENTED scaffold sequences.
#' @param win_start,win_end 1-based reference window.
#' @param pad bp of slack around the estimated scaffold sub-region.
#' @param min_identity minimum identity to the reference window for a candidate
#'   alignment to be drawn at all.
#' @param max_retry_len longest scaffold to attempt the whole-scaffold retry on
#'   (bounds the O(n*m) DP; mitogenome scaffolds are far below it).
#' @return named list (by scaffold id) of reference-position -> base vectors,
#'   restricted to the window. Scaffolds with no acceptable alignment are absent.
#' @noRd
zoom_window_base_maps <- function(ref_seq, layout_inc, oriented_seqs,
                                  win_start, win_end, pad = 100L,
                                  min_identity = 0.6, max_retry_len = 50000L) {
  ws <- max(1L, as.integer(win_start)); we <- min(nchar(ref_seq), as.integer(win_end))
  rsub_s <- max(1L, ws - pad); rsub_e <- min(nchar(ref_seq), we + pad)
  ref_sub <- substring(ref_seq, rsub_s, rsub_e)
  win_key <- as.character(ws:we)
  win_ref <- strsplit(substring(ref_seq, ws, we), "", fixed = TRUE)[[1]]
  mx <- pwalign::nucleotideSubstitutionMatrix(match = 1, mismatch = -1)

  # Local (not global-local) alignment: the scaffold sub-region is deliberately
  # padded wider than the reference window, and a global pattern would be forced
  # to cram that overhang in, wrecking the placement it is meant to refine.
  align_bm <- function(scaf_sub) {
    if (!nzchar(scaf_sub)) return(NULL)
    aln <- tryCatch(
      pwalign::pairwiseAlignment(
        pattern = Biostrings::DNAString(scaf_sub),
        subject = Biostrings::DNAString(ref_sub),
        substitutionMatrix = mx, gapOpening = 5, gapExtension = 2,
        type = "local"),
      error = function(e) NULL)
    if (is.null(aln)) return(NULL)
    ref_off <- rsub_s + BiocGenerics::start(pwalign::subject(aln)@range) - 1L
    bm <- build_ref_base_map(as.character(pwalign::alignedPattern(aln)),
                             as.character(pwalign::alignedSubject(aln)), ref_off)
    bm[win_key]
  }
  # Window positions covered, and identity to the reference over them. Any
  # alignment returns bases; only this says whether they belong here.
  score_bm <- function(bm) {
    if (is.null(bm)) return(list(n = 0L, ident = NA_real_))
    idx <- which(!is.na(bm))
    if (length(idx) == 0L) return(list(n = 0L, ident = NA_real_))
    keep <- idx[bm[idx] != "-"]
    list(n = length(idx),
         ident = if (length(keep)) mean(toupper(bm[keep]) == toupper(win_ref[keep])) else 0)
  }

  out <- list()
  for (i in seq_len(nrow(layout_inc))) {
    s <- as.character(layout_inc$scaffold[i])
    rstart <- layout_inc$ref_start[i]; rend <- layout_inc$ref_end[i]
    qstart <- layout_inc$qstart[i]
    if (is.na(rstart) || is.na(rend) || rend < ws || rstart > we) next
    oseq <- oriented_seqs[[s]]
    if (is.null(oseq)) next

    best <- NULL; best_sc <- list(n = 0L, ident = NA_real_)
    take <- function(bm) {
      sc <- score_bm(bm)
      if (!is.na(sc$ident) && sc$ident >= min_identity && sc$n > best_sc$n) {
        best <<- bm; best_sc <<- sc
      }
    }
    # 1. colinear estimate of scaffold coords for [ws, we] (PAF coords 0-based),
    #    padded in proportion to how far the window sits from the anchor block.
    if (!is.na(qstart)) {
      drift <- abs((ws - 1L) - rstart)
      pad_i <- pad + min(2000L, as.integer(ceiling(0.15 * drift)))
      qs_est <- qstart + ((ws - 1L) - rstart)
      qe_est <- qstart + ((we - 1L) - rstart)
      sub_s <- max(1L, qs_est + 1L - pad_i)
      sub_e <- min(nchar(oseq), qe_est + 1L + pad_i)
      if (sub_e > sub_s) take(align_bm(substring(oseq, sub_s, sub_e)))
    }
    # 2. fall back to the whole scaffold when the estimate covered under half the
    #    window, ran off the scaffold end, or never existed (qstart NA).
    if (best_sc$n < length(win_key) %/% 2L && nchar(oseq) <= max_retry_len) {
      take(align_bm(oseq))
    }
    if (!is.null(best)) out[[s]] <- best
  }
  out
}

#' Flag reference extents that are ballooned origin-wrap artifacts
#'
#' A scaffold mapping near BOTH ends of a linear reference unions two distant
#' blocks into a single extent spanning nearly the whole reference. That extent is
#' an artifact rather than a placement, so it must neither drive a junction gap
#' nor act as a containment container.
#'
#' The tell is a near-full-reference span carrying far fewer matched bases per
#' reference bp than the sample's other scaffolds. The comparison has to be
#' RELATIVE: minimap2 `nmatch` density falls with reference divergence, so an
#' absolute floor (the 0.5 this replaces) is cleared by every scaffold against a
#' conspecific reference and by none against an 83%-identity cross-species one -
#' switching the guard off exactly where fragmented assemblies need it, and
#' switching it on for genuine dense containers when the reference is close.
#'
#' @param span per-scaffold reference extent widths.
#' @param density per-scaffold matched bases per reference bp (`nmatch / span`).
#' @param ref_len reference length; falls back to the widest `ref_end` when unknown.
#' @param ref_end per-scaffold extent ends, for that fallback.
#' @param span_frac fraction of the reference a span must reach to be suspect.
#' @param density_frac fraction of the cohort's best density below which a
#'   near-full-reference span is judged an artifact.
#' @return logical vector, one entry per scaffold.
#' @noRd
ballooned_extent <- function(span, density, ref_len = NA_integer_, ref_end = NULL,
                             span_frac = 0.9, density_frac = 0.25) {
  n <- length(span)
  if (n == 0L) return(logical(0))
  ref_len <- suppressWarnings(as.numeric(ref_len)[1])
  if (!isTRUE(is.finite(ref_len)) || ref_len <= 0) {
    ref_len <- if (!is.null(ref_end) && any(is.finite(ref_end))) {
      max(ref_end[is.finite(ref_end)])
    } else NA_real_
  }
  if (!isTRUE(is.finite(ref_len)) || ref_len <= 0) return(rep(FALSE, n))
  fin <- is.finite(density)
  best <- if (any(fin)) max(density[fin]) else NA_real_
  if (!isTRUE(is.finite(best)) || best <= 0) return(rep(FALSE, n))
  out <- is.finite(span) & span >= span_frac * ref_len &
    fin & density < density_frac * best
  out[is.na(out)] <- FALSE
  out
}

#' Flag scaffolds whose reference extent is contained within a larger neighbor
#'
#' When two scaffolds map to the same reference region and one is (almost) wholly
#' contained in the other, concatenating the contained one duplicates sequence and
#' forces a large negative gap that would trim real bases out of the container (or
#' silently drop the redundant scaffold). Following the contained-read convention
#' of OLC/string-graph assemblers, the smaller scaffold is instead marked for
#' exclusion from Path 0 and the larger (container) is kept. The user can still
#' re-include it in the editor.
#'
#' @param inc mapped, included scaffold rows (need `scaffold, ref_start, ref_end`
#'   and, ideally, `nmatch`), already restricted to well-mapped scaffolds.
#' @param min_cover fraction of the smaller scaffold's reference extent that must
#'   lie within the larger's extent to call it subsumed.
#' @param ref_len reference length, used to recognise a ballooned (origin-wrapping)
#'   extent that must not act as a container. Defaults to the widest observed
#'   `ref_end` when not supplied.
#' @return character vector (length `nrow(inc)`): `NA` for kept scaffolds, else a
#'   `"contained in contig <container>"` reason string.
#' @noRd
detect_subsumed <- function(inc, min_cover = 0.90, ref_len = NA_integer_) {
  n <- nrow(inc)
  reason <- rep(NA_character_, n)
  if (n < 2) return(reason)
  rs <- inc$ref_start; re <- inc$ref_end
  span <- pmax(re - rs, 1L)
  nm <- if (!is.null(inc$nmatch)) inc$nmatch else rep(NA_real_, n)
  density <- ifelse(is.na(nm), 1, nm / span)
  ballooned <- ballooned_extent(span, density, ref_len, re)
  qcov <- if (!is.null(inc$qcov)) inc$qcov else rep(NA_real_, n)
  for (b in seq_len(n)) {
    if (is.na(rs[b]) || is.na(re[b])) next
    # Containment is judged on the reference extent, which says nothing about the
    # part of B that never aligned. A scaffold still carrying substantial
    # unaligned query sequence is not proven redundant, and dropping it would
    # discard bases no other scaffold has.
    if (!is.na(qcov[b]) && qcov[b] < 0.9) next
    hits <- integer(0)
    for (a in seq_len(n)) {
      if (a == b || is.na(rs[a]) || is.na(re[a])) next
      # A must be the strictly larger extent (the container) and not a ballooned
      # origin-wrap, whose extent is an artifact rather than a real placement.
      if (span[a] <= span[b] || isTRUE(ballooned[a])) next
      ov <- min(re[a], re[b]) - max(rs[a], rs[b])
      if (ov > 0 && ov / span[b] >= min_cover) hits <- c(hits, a)
    }
    # Name the LARGEST qualifying container, not whichever came first, so the
    # reason shown in the editor points at the scaffold actually carrying B.
    if (length(hits)) {
      reason[b] <- paste0(EXCLUDE_CONTAINED, inc$scaffold[hits[which.max(span[hits])]])
    }
  }
  # A scaffold that is itself being excluded must not be cited as a container.
  keep <- is.na(reason)
  if (any(!keep)) {
    bad <- paste0(EXCLUDE_CONTAINED, inc$scaffold[!keep])
    orphan <- !is.na(reason) & reason %in% bad
    reason[orphan] <- EXCLUDE_COVERED
  }
  reason
}

# Reasons a contig is left out of an automatic layout; shown beside the row in
# the join editor and turned into sentences by compose_join_note().
EXCLUDE_UNMAPPED <- "no match to the GenBank reference"
EXCLUDE_LOW_COVER <- "too little matches the GenBank reference"
EXCLUDE_CONTAINED <- "contained in contig "
EXCLUDE_COVERED <- "covered by a longer contig"

#' Derive scaffold layout (order + orientation + gaps) from reference mappings
#'
#' Only scaffolds that map reasonably well to the reference (query coverage
#' >= `min_qcov`) are INCLUDED in the joined Path 0. Scaffolds with no alignment
#' or poor coverage are kept in the layout (so the editor/plot can show them) but
#' flagged `include = FALSE` and left out of the join. If nothing clears the bar,
#' a fallback keeps the best-available scaffolds so Path 0 is never empty.
#'
#' @param mappings data.frame from [map_scaffolds_to_reference()].
#' @param ref_len reference length (used only when `circular`).
#' @param circular whether to treat the joined molecule as circular.
#' @param min_qcov minimum fraction of a scaffold that must align to the
#'   reference for it to be used (default from option `MitoPilot.scaffold_min_qcov`).
#' @return data.frame ordered for joining:
#'   `scaffold, order, rc, gap_before, mapped, include, qcov, ref_start, ref_end`.
#'   `gap_before` (for included neighbors) is positive = estimated N-gap
#'   (disjoint on the reference), negative = overlap to trim from the current
#'   scaffold.
#' @noRd
derive_scaffold_layout <- function(mappings, ref_len = NA_integer_, circular = FALSE,
                                   min_qcov = getOption("MitoPilot.scaffold_min_qcov", 0.5)) {
  qcov <- if (!is.null(mappings$qcov)) mappings$qcov else rep(NA_real_, nrow(mappings))
  qcov[is.na(qcov)] <- 0
  mappings$qcov <- qcov
  well <- mappings$mapped & qcov >= min_qcov
  # Fallbacks so a Path 0 is always produced: if nothing maps well, take whatever
  # mapped at all; if nothing mapped, take everything (degenerate, flagged).
  if (!any(well)) well <- mappings$mapped
  if (!any(well)) well <- rep(TRUE, nrow(mappings))

  inc <- mappings[well, , drop = FALSE]
  exc <- mappings[!well, , drop = FALSE]
  exc_reason <- if (nrow(exc) > 0)
    ifelse(exc$mapped, EXCLUDE_LOW_COVER, EXCLUDE_UNMAPPED) else character(0)
  ord <- order(inc$ref_start, inc$ref_end)
  inc <- inc[ord, , drop = FALSE]

  # Move contained/duplicate scaffolds out of Path 0 (see detect_subsumed): they
  # would otherwise force a huge negative gap that trims real bases.
  sub_reason <- detect_subsumed(inc, ref_len = ref_len)
  subsumed <- !is.na(sub_reason)
  if (any(subsumed)) {
    exc <- rbind(exc, inc[subsumed, , drop = FALSE])
    exc_reason <- c(exc_reason, sub_reason[subsumed])
    inc <- inc[!subsumed, , drop = FALSE]
  }

  # An origin-wrapping scaffold (maps near ref 0 AND near ref_len) can collapse to
  # a ballooned extent spanning nearly the whole reference; its ref_end is then not
  # a real right boundary, and deriving the next scaffold's gap from it manufactures
  # a genome-scale negative gap that over-trims (or drops) a real scaffold. Skip
  # such a predecessor's junction. See ballooned_extent() for why the sparseness
  # test is relative to the cohort rather than an absolute density floor.
  #
  # Use 0 rather than NA for the skipped junction. NA means "unknown", which
  # switches join_scaffolds' do_probe off and fabricates a blind N spacer over
  # what is usually a real overlap; 0 keeps the probe on, so refine_overlap can
  # still confirm and merge the overlap, and degrades to a butt join if it cannot.
  inc_span <- inc$ref_end - inc$ref_start
  inc_density <- ifelse(is.na(inc$nmatch) | is.na(inc_span) | inc_span <= 0,
                        NA_real_, inc$nmatch / inc_span)
  inc_ballooned <- ballooned_extent(inc_span, inc_density, ref_len, inc$ref_end)
  gap_before <- rep(NA_real_, nrow(inc))
  if (nrow(inc) >= 2) {
    for (i in 2:nrow(inc)) {
      gap_before[i] <- if (isTRUE(inc_ballooned[i - 1])) 0 else
        inc$ref_start[i] - inc$ref_end[i - 1]
    }
  }

  qstart_col <- if (!is.null(mappings$qstart)) {
    list(inc = inc$qstart, exc = exc$qstart)
  } else {
    list(inc = rep(NA_integer_, nrow(inc)), exc = rep(NA_integer_, nrow(exc)))
  }
  # Excluded rows keep their REAL orientation and reference coordinates. A
  # subsumed scaffold is well mapped by definition, and the editor invites the
  # user to re-include it; blanking rc/ref_start/ref_end would hand it back
  # forward-stranded and unplaced. Genuinely unmapped rows already hold NA, so
  # nothing is invented (the is.na sweep below coerces their rc to FALSE).
  lay <- data.frame(
    scaffold = c(inc$scaffold, exc$scaffold),
    rc = c(inc$strand == "-", exc$strand == "-"),
    gap_before = c(gap_before, rep(NA_real_, nrow(exc))),
    mapped = c(inc$mapped, exc$mapped),
    include = c(rep(TRUE, nrow(inc)), rep(FALSE, nrow(exc))),
    exclude_reason = c(rep(NA_character_, nrow(inc)), exc_reason),
    qcov = c(inc$qcov, exc$qcov),
    ref_start = c(inc$ref_start, exc$ref_start),
    ref_end = c(inc$ref_end, exc$ref_end),
    qstart = c(qstart_col$inc, qstart_col$exc),
    # Carried so the mapping plot can tell a dense placement from a union extent
    # stitched across blocks.
    nmatch = c(inc$nmatch, exc$nmatch),
    stringsAsFactors = FALSE
  )
  lay$rc[is.na(lay$rc)] <- FALSE
  # Seed the order at each scaffold's true reference position so a re-included
  # scaffold lands where it belongs rather than at the end. Unplaced rows sort last.
  lay$order <- rank(ifelse(is.na(lay$ref_start), Inf, lay$ref_start), ties.method = "first")
  lay[, c("scaffold", "order", "rc", "gap_before", "mapped", "include",
          "exclude_reason", "qcov", "ref_start", "ref_end", "qstart", "nmatch")]
}

#' Reverse-complement a DNA string
#' @noRd
rc_seq <- function(seq) {
  as.character(Biostrings::reverseComplement(Biostrings::DNAString(seq)))
}

#' Is an aligned overlap region low-complexity (homopolymer / short motif)?
#'
#' Counts distinct k-mers in the overlap; a homopolymer or short tandem repeat
#' has very few, so it can clear the identity/length bar by chance and trim real
#' bases. Used to reject such confirmations in [refine_overlap()].
#' @noRd
low_complexity_overlap <- function(s, k = 3L, min_distinct = 4L) {
  s <- toupper(s)
  n <- nchar(s)
  if (n < k) return(TRUE)
  starts <- seq_len(n - k + 1L)
  kmers <- substring(s, starts, starts + k - 1L)
  length(unique(kmers)) < min_distinct
}

#' Verify a scaffold-junction overlap by aligning the actual scaffold ends
#'
#' The reference coordinates only *suggest* an overlap of `est_overlap` bp; the
#' two scaffolds may be divergent (not the same bases) there. This aligns the 3'
#' end of `a_seq` to the 5' end of `b_seq` (free end gaps, `pwalign` overlap
#' alignment) to find the real overlap length + identity, so the join can trim at
#' the true boundary rather than a coordinate estimate.
#'
#' @param a_seq,b_seq oriented (RC-applied) sequences of the two scaffolds.
#' @param est_overlap reference-estimated overlap (bp, > 0). Also sizes the probe
#'   window, so pass a discovery window when the reference does NOT predict an
#'   overlap (see [join_scaffolds()]).
#' @param min_identity minimum overlap identity to "confirm" the overlap.
#' @param min_overlap minimum aligned length to "confirm" the overlap; raise it
#'   for overlaps not predicted by the reference to suppress spurious short hits.
#' @return list(reliable, trim_b, identity, overlap_len, pat_len, n_indel):
#'   `trim_b` = bases to drop from the start of `b_seq` (the confirmed overlap
#'   length when reliable). `pat_len` is the aligned length on A's side and
#'   `n_indel` the indel bases in the alignment; the two together tell the caller
#'   whether A's suffix and B's prefix can be paired position-for-position.
#' @noRd
refine_overlap <- function(a_seq, b_seq, est_overlap, min_identity = 0.7,
                           min_overlap = 10L) {
  est <- max(as.integer(round(est_overlap)), 1L)
  slack <- max(50L, as.integer(round(est)))
  # Size the probe window from the scaffold lengths (capped) so large true
  # overlaps are not missed when the reference under-predicts them; keep the
  # wider window when the reference itself predicts a big overlap.
  maxwin <- as.integer(getOption("MitoPilot.scaffold_overlap_maxwin", 5000L))
  L <- min(nchar(a_seq), nchar(b_seq), max(est + slack, maxwin))
  out <- list(reliable = FALSE, trim_b = 0L, identity = NA_real_, overlap_len = 0L,
              pat_len = 0L, n_indel = 0L)
  if (L < 10L) return(out)
  a_tail <- substring(a_seq, nchar(a_seq) - L + 1L)
  b_head <- substring(b_seq, 1L, L)
  mx <- pwalign::nucleotideSubstitutionMatrix(match = 1, mismatch = -1)
  aln <- tryCatch(
    pwalign::pairwiseAlignment(
      pattern = Biostrings::DNAString(a_tail),
      subject = Biostrings::DNAString(b_head),
      substitutionMatrix = mx, type = "overlap",
      gapOpening = 5, gapExtension = 2),
    error = function(e) NULL)
  if (is.null(aln)) return(out)
  alen <- pwalign::nchar(aln)
  if (alen < max(min_overlap, 1L)) return(out)
  ident <- pwalign::nmatch(aln) / alen
  # Overlap = a's suffix vs b's prefix, so the aligned subject (b_head) region
  # should start at base 1; trim b by where that aligned region ends.
  sub_rng <- pwalign::subject(aln)@range
  sub_start <- BiocGenerics::start(sub_rng)
  sub_end <- BiocGenerics::end(sub_rng)
  # The aligned pattern (a_tail) must also reach a's 3' terminus: a genuine
  # junction overlap sits at BOTH a's suffix end and b's prefix start.
  pat_rng <- pwalign::pattern(aln)@range
  pat_at_end <- (nchar(a_tail) - BiocGenerics::end(pat_rng)) <= 2L
  # ...and the terminal columns must actually MATCH. Reaching a's end is not
  # enough on its own: pwalign type="overlap" will happily drag the alignment
  # through a divergent 3' tail to get there, which both confirms a junction that
  # is not one and inflates trim_b past the real boundary. Requiring the last few
  # columns to be ungapped identities is what separates a true junction overlap
  # from a dragged alignment or an internal repeat.
  # Ungapped and >= 80% identical over the last 10 columns, rather than exactly
  # identical: a genuine overlap can carry a sequencing error at the terminus, but
  # a dragged alignment is far worse than 8/10 there (measured on real data: 5/10
  # with 42 indel bases, against 100% for a true junction).
  ap <- as.character(pwalign::alignedPattern(aln))
  sq <- as.character(pwalign::alignedSubject(aln))
  tw <- min(10L, nchar(ap), nchar(sq))
  pa <- substring(ap, nchar(ap) - tw + 1L)
  sa <- substring(sq, nchar(sq) - tw + 1L)
  tail_ok <- tw > 0L && !grepl("-", pa, fixed = TRUE) && !grepl("-", sa, fixed = TRUE) &&
    mean(strsplit(pa, "", fixed = TRUE)[[1]] == strsplit(sa, "", fixed = TRUE)[[1]]) >= 0.8
  # Reject low-complexity confirmations (homopolymer / short tandem motif at
  # AT-rich termini) that clear identity/length by chance and would trim real
  # bases from B.
  ov_lc <- low_complexity_overlap(substring(b_head, 1L, sub_end))
  ind <- tryCatch(pwalign::nindel(aln), error = function(e) NULL)
  out$n_indel <- if (is.null(ind)) 0L else
    as.integer(sum(ind@insertion[, 2], ind@deletion[, 2]))
  out$pat_len <- as.integer(BiocGenerics::end(pat_rng) - BiocGenerics::start(pat_rng) + 1L)
  out$identity <- ident
  if (ident >= min_identity && sub_start <= 2L && pat_at_end && tail_ok && !ov_lc) {
    out$reliable <- TRUE
    out$trim_b <- as.integer(sub_end)
    out$overlap_len <- as.integer(alen)
  }
  out
}

#' Coverage-majority consensus across a confirmed scaffold overlap
#'
#' For the `k`-bp overlap (scaffold A's suffix vs scaffold B's prefix), pick the
#' base from the higher read-depth scaffold at each disagreement; IUPAC code at a
#' near-tie, N where both are below `min_depth`. Per-position `src_*` point at the
#' chosen scaffold's coverage so depth stitches correctly.
#'
#' @param a_ch,b_ch length-k char vectors (A suffix, B prefix; oriented).
#' @param a_dep,b_dep length-k depth vectors.
#' @param min_depth,tie_ratio thresholds.
#' @return list(base, use_b, n_mismatch, n_iupac, n_n). `use_b[j]` = TRUE when the
#'   consensus should draw its coverage from scaffold B (position j); otherwise A's
#'   existing coverage is kept.
#' @noRd
overlap_consensus <- function(a_ch, b_ch, a_dep, b_dep,
                              min_depth = 5, tie_ratio = 1.5) {
  k <- length(a_ch)
  base <- character(k); use_b <- logical(k)
  n_mm <- 0L; n_iu <- 0L; n_n <- 0L
  for (j in seq_len(k)) {
    ab <- a_ch[j]; bb <- b_ch[j]
    ad <- if (length(a_dep) >= j && !is.na(a_dep[j])) a_dep[j] else 0
    bd <- if (length(b_dep) >= j && !is.na(b_dep[j])) b_dep[j] else 0
    if (toupper(ab) == toupper(bb)) {
      base[j] <- ab
    } else {
      n_mm <- n_mm + 1L
      if (max(ad, bd) < min_depth) {
        base[j] <- "N"; n_n <- n_n + 1L; use_b[j] <- bd > ad
      } else if (ad >= bd * tie_ratio) {
        base[j] <- ab
      } else if (bd >= ad * tie_ratio) {
        base[j] <- bb; use_b[j] <- TRUE
      } else {
        base[j] <- iupac_code(c(ab, bb)); n_iu <- n_iu + 1L; use_b[j] <- bd > ad
      }
    }
  }
  list(base = base, use_b = use_b, n_mismatch = n_mm, n_iupac = n_iu, n_n = n_n)
}

#' Join scaffolds into one sequence following a layout
#'
#' @param scaffold_seqs named character vector of scaffold sequences.
#' @param layout data.frame from [derive_scaffold_layout()] (assumed pre-ordered).
#' @param gap_len_default N-gap length used for unknown junctions (unmapped or
#'   missing gap estimate).
#' @param circular reserved for topology bookkeeping (sequence stays linear).
#' @param scaffold_depth optional named list of per-scaffold depth vectors
#'   (ORIGINAL orientation); enables coverage-majority consensus across confirmed
#'   overlaps instead of keeping the first scaffold wholesale.
#' @return list(seq, src_scaffold, src_pos, junctions, junction_info) where the
#'   two `src_*` vectors are per joined base: the contributing scaffold id and the
#'   1-based index into that scaffold's ORIENTED (RC-applied) sequence, or NA over
#'   gap spacers; `junctions` is a character vector describing overlap resolutions;
#'   `junction_info` is a data.frame (one row per junction: from, to, type,
#'   gap_bases, overlap_len, identity) backing [summarize_join_quality()].
#' @noRd
join_scaffolds <- function(scaffold_seqs, layout, gap_len_default = 100L,
                           circular = FALSE, scaffold_depth = NULL) {
  # Only included scaffolds contribute to the joined sequence.
  if ("include" %in% names(layout)) {
    layout <- layout[layout$include, , drop = FALSE]
  }
  oriented_depth <- function(s, rc) {
    if (is.null(scaffold_depth) || is.null(scaffold_depth[[s]])) return(NULL)
    d <- scaffold_depth[[s]]; if (isTRUE(rc)) rev(d) else d
  }
  pieces <- character(0)
  src_scaffold <- character(0)
  src_pos <- integer(0)
  junctions <- character(0)
  dropped <- character(0)
  # Junction index behind each inserted spacer, in the order the spacers appear.
  # src_scaffold is NA exactly at inserted bases, so the k-th NA run is this
  # vector's k-th junction. Bases a scaffold brought with it are never NA, so a
  # scaffold's own Ns can never be mistaken for a spacer.
  gap_junction <- integer(0)
  junc_rec <- list()                         # one structured record per junction
  prev_oriented <- NULL
  prev_scaf <- NULL
  prev_depth <- NULL
  # Layout index of the last scaffold actually written. Not always i-1: a scaffold
  # fully consumed by overlap trimming is dropped below, and its precomputed
  # gap_before must not be used to place the next one.
  prev_idx <- NA_integer_
  have_ref <- all(c("ref_start", "ref_end") %in% names(layout))

  for (i in seq_len(nrow(layout))) {
    s <- layout$scaffold[i]
    seq <- scaffold_seqs[[s]]
    dep <- oriented_depth(s, layout$rc[i])
    if (isTRUE(layout$rc[i])) seq <- rc_seq(seq)

    trim <- 0L
    consensus <- NULL
    # Gate on a surviving predecessor, not on i > 1: with the first scaffold
    # dropped there is nothing to junction against.
    if (!is.na(prev_idx)) {
      gb <- layout$gap_before[i]
      # gap_before was precomputed against layout row i-1. When that row was
      # dropped at runtime, re-measure against the scaffold actually present.
      # Only on a drop: the precomputed value carries the ballooned-predecessor
      # override (0, not the raw reference difference), which a blanket
      # recompute would undo.
      if (have_ref && prev_idx != (i - 1L) &&
          !is.na(layout$ref_start[i]) && !is.na(layout$ref_end[prev_idx])) {
        gb <- layout$ref_start[i] - layout$ref_end[prev_idx]
      }
      # Structured junction descriptor (type + measured overlap quality), kept
      # alongside the prose `junctions` for the join-quality summary.
      jtype <- NA_character_; j_ov_len <- 0L; j_ident <- NA_real_
      ngap <- 0L
      # TRUE when an N-gap's length came from the reference alignment, FALSE when
      # it is the placeholder used for a junction the reference cannot size.
      # Export needs the difference: a placeholder must not be submitted as a
      # measured length.
      gap_estimated <- NA

      # Probe the ACTUAL scaffold ends for an overlap at every adjacency, not just
      # when the reference predicts one. On divergent cross-species references
      # minimap2 alignments are usually inset from the true scaffold ends, so the
      # reference gap estimate is biased positive: scaffolds that truly abut or
      # overlap show gb >= 0 and would otherwise be N-padded or butt-joined
      # (duplicating the shared bases). Stringency: lenient when the reference
      # predicts the overlap (gb < 0), strict when discovering one it did not
      # (gb >= 0), and skip entirely for a large predicted gap (trust it) or an
      # unmapped/unknown junction (gb is NA).
      probe_win <- as.integer(getOption("MitoPilot.scaffold_overlap_probe", 300L))
      ref_overlap <- !is.na(gb) && gb < 0
      do_probe <- !is.na(gb) && gb <= probe_win
      est <- if (ref_overlap) abs(as.integer(round(gb))) else probe_win
      ov <- if (do_probe) refine_overlap(
        prev_oriented, seq, est,
        min_identity = if (ref_overlap) 0.7 else 0.9,
        min_overlap  = if (ref_overlap) 10L else 20L) else NULL

      between <- sprintf("Between contigs %s and %s:", prev_scaf, s)
      if (!is.null(ov) && isTRUE(ov$reliable)) {
        trim <- ov$trim_b
        jtype <- "overlap_confirmed"; j_ov_len <- ov$overlap_len; j_ident <- ov$identity
        jmsg <- sprintf("%s %s bp overlap (%s%% match), merged.",
                        between, fmt_n(ov$overlap_len), fmt_pct(ov$identity))
        # Coverage-majority consensus across the overlap (replaces A's tail).
        # Only safe when A's suffix and B's prefix line up position-for-position:
        # the consensus pairs them by index, so an indel inside the overlap, or an
        # A-side aligned length that differs from the trim taken off B, would
        # compare off-register bases and manufacture IUPAC codes across the whole
        # junction. In that case keep A's tail unmodified (the pre-consensus
        # behavior) and say so rather than quoting an identity that does not
        # describe what was written.
        alignable <- ov$n_indel == 0L && identical(as.integer(ov$pat_len), as.integer(trim))
        if (!is.null(prev_depth) && !is.null(dep) && trim >= 1L && alignable) {
          k <- min(trim, nchar(prev_oriented))
          pl <- nchar(prev_oriented)
          a_ch <- strsplit(substring(prev_oriented, pl - k + 1L), "", fixed = TRUE)[[1]]
          b_ch <- strsplit(substring(seq, 1L, k), "", fixed = TRUE)[[1]]
          cc <- overlap_consensus(
            a_ch, b_ch, utils::tail(prev_depth, k), utils::head(dep, k))
          consensus <- cc
          if (cc$n_mismatch > 0) jmsg <- paste(jmsg, mismatch_sentence(cc))
        } else if (!alignable) {
          n_indel <- if (ov$n_indel > 0L) ov$n_indel else abs(as.integer(ov$pat_len) - as.integer(trim))
          jmsg <- paste(jmsg, sprintf(paste(
            "The overlap has %s bp of insertions or deletions between the contigs,",
            "so the bases from contig %s were kept there. Check this junction in the coverage plot."),
            fmt_n(n_indel), prev_scaf))
        }
        junctions <- c(junctions, jmsg)
      } else if (ref_overlap) {
        # Reference predicted an overlap but the ends did not confirm it: trim by
        # the estimate to avoid duplicating the region, flag for review.
        est <- abs(as.integer(round(gb)))
        trim <- min(est, nchar(seq))
        jtype <- "overlap_unconfirmed"; j_ident <- if (!is.null(ov)) ov$identity else NA_real_
        junctions <- c(junctions, sprintf(paste(
          "%s the GenBank reference suggests about %s bp of overlap, but the contig ends do not",
          "match well enough to confirm it%s. %s bp were trimmed from the start of contig %s so",
          "the sequence is not repeated. Check this junction against the GenBank reference."),
          between, fmt_n(est),
          if (!is.null(ov) && !is.na(ov$identity)) sprintf(" (best %s%% match)", fmt_pct(ov$identity)) else "",
          fmt_n(trim), s))
      } else if (is.na(gb)) {
        # Never reaches a note: any unsized gap declines the join.
        ngap <- gap_len_default; jtype <- "gap"   # unmapped/unknown junction
        gap_estimated <- FALSE
      } else if (gb > 0) {
        ngap <- as.integer(round(gb)); jtype <- "gap"   # disjoint on reference
        gap_estimated <- TRUE
        junctions <- c(junctions, sprintf("%s no overlap; gap of about %s bp filled with Ns.",
                                          between, fmt_n(ngap)))
      } else {
        jtype <- "butt"                            # gb == 0, no overlap found
        junctions <- c(junctions, paste(between, "no overlap and no gap; joined end to end."))
      }
      junc_rec[[length(junc_rec) + 1L]] <- data.frame(
        from = prev_scaf, to = s, type = jtype,
        gap_bases = if (ngap > 0) as.integer(ngap) else 0L,
        size_known = as.integer(isTRUE(gap_estimated)),
        overlap_len = as.integer(j_ov_len), identity = as.numeric(j_ident),
        stringsAsFactors = FALSE)
      if (ngap > 0) {
        pieces <- c(pieces, strrep("N", ngap))
        src_scaffold <- c(src_scaffold, rep(NA_character_, ngap))
        src_pos <- c(src_pos, rep(NA_integer_, ngap))
        gap_junction <- c(gap_junction, length(junc_rec))
      }
    }

    # Replace the previous scaffold's overlap tail bases with the consensus; for
    # positions the consensus took from B, repoint coverage to B (oriented pos j),
    # leaving A-sourced positions on their existing (correct) coverage index.
    if (!is.null(consensus)) {
      k <- length(consensus$base)
      lastp <- pieces[length(pieces)]
      pieces[length(pieces)] <- paste0(substring(lastp, 1L, nchar(lastp) - k),
                                       paste0(consensus$base, collapse = ""))
      nn <- length(src_scaffold)
      idx <- (nn - k + 1L):nn
      ub <- which(consensus$use_b)
      if (length(ub) > 0) {
        src_scaffold[idx[ub]] <- s
        src_pos[idx[ub]] <- ub
      }
    }

    if (trim > 0) seq <- substring(seq, trim + 1L)
    n <- nchar(seq)
    if (n <= 0L) {
      # Scaffold fully consumed by overlap trimming (redundant/contained): drop it
      # rather than append an empty piece (which would desync src_pos), and keep
      # the previous scaffold as the anchor for the next junction.
      dropped <- c(dropped, s)
      drop_msg <- if (is.null(prev_scaf)) {
        sprintf("Contig %s adds no new sequence, so it was left out.", s)
      } else if (!identical(jtype, "overlap_confirmed")) {
        sprintf(paste(
          "Contig %s was left out. It maps to a region of the GenBank reference that contig %s",
          "already covers, but its sequence differs from contig %s there.",
          "It may be a nuclear copy (NUMT), contamination, or a repeat.",
          "Look at contig %s before trusting this scaffold."), s, prev_scaf, prev_scaf, s)
      } else {
        sprintf("Contig %s adds no new sequence: all of it overlaps contig %s, so it was left out.",
                s, prev_scaf)
      }
      # Replaces this contig's junction line: it is not part of the scaffold.
      if (trim > 0L) junctions[length(junctions)] <- drop_msg else junctions <- c(junctions, drop_msg)
      next
    }
    pieces <- c(pieces, seq)
    src_scaffold <- c(src_scaffold, rep(s, n))
    src_pos <- c(src_pos, trim + seq_len(n))
    prev_oriented <- seq
    prev_scaf <- s
    prev_idx <- i
    prev_depth <- if (is.null(dep)) NULL else if (trim > 0) dep[-(seq_len(trim))] else dep
  }

  junction_info <- if (length(junc_rec) > 0) do.call(rbind, junc_rec) else
    data.frame(from = character(0), to = character(0), type = character(0),
               gap_bases = integer(0), size_known = integer(0),
               overlap_len = integer(0), identity = numeric(0),
               stringsAsFactors = FALSE)
  list(seq = paste0(pieces, collapse = ""),
       src_scaffold = src_scaffold, src_pos = src_pos, junctions = junctions,
       junction_info = junction_info, gap_junction = gap_junction, dropped = dropped)
}

#' Thousands separator for counts in notes
#' @noRd
fmt_n <- function(n) formatC(as.integer(round(n)), format = "d", big.mark = ",")

#' Whole percent for a fraction; never 100 short of a full match, never 0 above none
#' @noRd
fmt_pct <- function(x) sprintf("%.0f", min(max(100 * x, if (x > 0) 1 else 0), if (x < 1) 99 else 100))

#' "a", "a and b", "a, b, and c"
#' @noRd
and_list <- function(x) {
  n <- length(x)
  if (n <= 2) paste(x, collapse = " and ") else paste0(paste(x[-n], collapse = ", "), ", and ", x[n])
}

#' Sentence for the differing bases in a merged overlap
#' @noRd
mismatch_sentence <- function(cc) {
  n <- cc$n_mismatch
  pos <- if (n == 1L) "1 position" else paste(fmt_n(n), "positions")
  if (cc$n_iupac == 0L && cc$n_n == 0L) {
    return(sprintf("The contigs differed at %s; the base with more reads was kept%s.",
                   pos, if (n == 1L) "" else " at each"))
  }
  k <- n - cc$n_iupac - cc$n_n
  parts <- c(if (k > 0) paste("the base with more reads was kept at", fmt_n(k)),
             if (cc$n_iupac > 0) paste(fmt_n(cc$n_iupac), "got an ambiguity code (coverage too even to choose)"),
             if (cc$n_n > 0) paste(fmt_n(cc$n_n), "became N (too few reads)"))
  tail_sep <- if (length(parts) > 1) ", and " else ""
  body <- paste0(paste(utils::head(parts, -1), collapse = ", "), tail_sep, utils::tail(parts, 1))
  sprintf("The contigs differed at %s: %s. Check these bases near this junction.", pos, body)
}

#' Stitch per-scaffold coverage vectors to match a joined sequence
#'
#' @param scaffold_cov named list; each element a list(depth, gc, err) of numeric
#'   vectors in the scaffold's ORIGINAL orientation.
#' @param layout layout data.frame (for `rc` flags).
#' @param joined list from [join_scaffolds()] (`src_scaffold`, `src_pos`).
#' @return list(depth, gc, errors) numeric vectors of length nchar(joined seq);
#'   gap bases are 0.
#' @noRd
stitch_coverage <- function(scaffold_cov, layout, joined) {
  oriented <- lapply(names(scaffold_cov), function(s) {
    cov <- scaffold_cov[[s]]
    if (isTRUE(layout$rc[match(s, layout$scaffold)])) {
      cov <- list(depth = rev(cov$depth), gc = rev(cov$gc), err = rev(cov$err))
    }
    cov
  })
  names(oriented) <- names(scaffold_cov)

  na0 <- function(x) if (length(x) == 0 || is.na(x)) 0 else x
  n <- length(joined$src_scaffold)
  depth <- numeric(n); gc <- numeric(n); err <- numeric(n)
  for (i in seq_len(n)) {
    s <- joined$src_scaffold[i]
    if (is.na(s)) next
    p <- joined$src_pos[i]
    cov <- oriented[[s]]
    depth[i] <- na0(cov$depth[p])
    gc[i] <- na0(cov$gc[p])
    err[i] <- na0(cov$err[p])
  }
  list(depth = depth, gc = gc, errors = err)
}

#' Parse a space-separated numeric coverage string to a vector
#' @noRd
parse_cov_string <- function(x, n = NULL) {
  if (is.null(x) || length(x) == 0 || is.na(x) || !nzchar(x)) {
    return(if (is.null(n)) numeric(0) else rep(NA_real_, n))
  }
  # Split on single spaces (do NOT trim/collapse) so empty cells stay as empty
  # tokens -> NA and the position count is preserved. Strip any '#' outlier-mask
  # prefix before numeric use, matching the auto (cov_string) path.
  tok <- strsplit(x, " ", fixed = TRUE)[[1]]
  v <- suppressWarnings(as.numeric(sub("^#", "", tok)))
  if (!is.null(n)) {
    if (length(v) < n) v <- c(v, rep(NA_real_, n - length(v)))
    else if (length(v) > n) v <- v[seq_len(n)]
  }
  v
}

#' Build a joined assembly from per-scaffold sequence + coverage
#'
#' Orchestrates map -> layout -> join -> coverage-stitch and composes an edit
#' note describing the layout.
#'
#' @param scaffolds_df data.frame with columns `scaffold, sequence` and the
#'   space-separated coverage strings `depth, gc, errors`.
#' @param ref_seq reference mitogenome sequence.
#' @param gap_len default N-gap length for unknown junctions.
#' @param circular whether the joined molecule is circular.
#' @param minimap2 minimap2 binary path.
#' @return list(seq, depth, gc, errors, layout, note, topology, join_quality)
#'   (`join_quality` from [summarize_join_quality()]).
#' @noRd
build_joined_assembly <- function(scaffolds_df, ref_seq, gap_len = 100L,
                                   circular = FALSE,
                                   minimap2 = getOption("MitoPilot.minimap2", "minimap2")) {
  seqs <- stats::setNames(as.character(scaffolds_df$sequence),
                          as.character(scaffolds_df$scaffold))
  ref_len <- if (length(ref_seq) == 0 || is.na(ref_seq)) 0L else nchar(ref_seq)
  mappings <- map_scaffolds_to_reference(seqs, ref_seq, minimap2)
  layout <- derive_scaffold_layout(mappings, ref_len, circular)
  assemble_from_layout(scaffolds_df, layout, gap_len, circular,
                       ref_seq = ref_seq, minimap2 = minimap2)
}

#' Detect + trim a circular self-overlap on a joined sequence
#'
#' A circular mitogenome assembled (or joined) as a linear sequence often carries
#' the same bases at its 5' start and 3' end (a scaffold that maps to BOTH ends of
#' the linear reference wraps the origin). This aligns the sequence's 3' end to its
#' 5' start; if they overlap at high identity, the molecule is circular and the
#' redundant 3' copy is trimmed (with its coverage) so the sequence represents the
#' circle once.
#'
#' @param seq joined sequence.
#' @param depth,gc,errors per-position coverage vectors (same length as seq).
#' @param min_overlap minimum redundant-end length to call circular.
#' @param min_identity minimum identity of the end overlap.
#' @return list(circular, seq, depth, gc, errors, overlap_len, identity).
#' @noRd
circularize_sequence <- function(seq, depth, gc, errors,
                                 min_overlap = 20L, min_identity = 0.9) {
  n <- nchar(seq)
  out <- list(circular = FALSE, seq = seq, depth = depth, gc = gc,
              errors = errors, overlap_len = 0L, identity = NA_real_)
  if (n < 2L * min_overlap) return(out)
  # Compare the last W bp vs the first W bp (disjoint windows, so the only match
  # is a genuine origin wrap, not the trivial full self-diagonal).
  W <- min(n %/% 2L, 5000L)
  a_end <- substring(seq, n - W + 1L)
  b_start <- substring(seq, 1L, W)
  ov <- refine_overlap(a_end, b_start, est_overlap = W, min_identity = min_identity)
  if (!isTRUE(ov$reliable) || ov$overlap_len < min_overlap) return(out)
  k <- ov$trim_b
  if (k < min_overlap || k >= n) return(out)
  keep <- seq_len(n - k)
  out$circular <- TRUE
  out$seq <- substring(seq, 1L, n - k)
  out$depth <- depth[keep]; out$gc <- gc[keep]; out$errors <- errors[keep]
  out$overlap_len <- k; out$identity <- ov$identity
  out
}

#' Rotate a (circular) sequence so it starts at reference position 1
#'
#' Maps the sequence to the reference and rotates it (with its coverage) so the
#' base aligning to the lowest reference coordinate comes first - a canonical
#' origin for the circular molecule.
#'
#' @param seq,depth,gc,errors sequence + coverage vectors.
#' @param ref_seq reference sequence.
#' @param minimap2 minimap2 binary.
#' @return list(seq, depth, gc, errors, rotated) (unchanged if mapping fails).
#' @noRd
rotate_to_reference <- function(seq, depth, gc, errors, ref_seq,
                                minimap2 = getOption("MitoPilot.minimap2", "minimap2")) {
  out <- list(seq = seq, depth = depth, gc = gc, errors = errors, rotated = 0L)
  n <- nchar(seq)
  if (is.null(ref_seq) || is.na(ref_seq) || !nzchar(ref_seq) || n < 2L) return(out)
  rows <- run_minimap2_paf(c(joined = seq), ref_seq, minimap2)
  rows <- rows[rows$strand == "+" & !is.na(rows$ref_start), , drop = FALSE]
  if (nrow(rows) == 0) return(out)
  best <- rows[which.min(rows$ref_start), , drop = FALSE]
  # Rotate only when a block actually covers reference position 0. Extrapolating
  # to ref 0 from a distant block is wrong across N-gaps / non-colinear scaffolds
  # (the colinear offset is not constant), so skip when nothing spans the origin.
  origin_tol <- as.integer(getOption("MitoPilot.scaffold_origin_tol", 50L))
  if (best$ref_start > origin_tol) return(out)
  # Query base aligning to reference position 0 (mod n).
  rp <- ((best$qstart - best$ref_start) %% n + n) %% n
  if (rp == 0L) return(out)
  idx <- c((rp + 1L):n, seq_len(rp))
  out$seq <- paste0(substring(seq, rp + 1L), substring(seq, 1L, rp))
  out$depth <- depth[idx]; out$gc <- gc[idx]; out$errors <- errors[idx]
  out$rotated <- as.integer(rp)
  out
}

#' Per-base map of which junction inserted each spacer base
#'
#' `src_scaffold` is NA exactly at bases the join inserted, so its NA runs are
#' the spacers in order, and `gap_junction` names the junction behind each one.
#' Bases a scaffold brought with it are never NA, so a scaffold's own Ns can
#' never be taken for a spacer.
#'
#' @param joined the list returned by [join_scaffolds()]
#'
#' @return integer vector, one element per base: junction index, or 0
#'
#' @noRd
spacer_track <- function(joined) {
  src <- joined$src_scaffold
  out <- integer(length(src))
  if (length(src) == 0L) {
    return(out)
  }
  gj <- joined$gap_junction %||% integer(0)
  r <- rle(is.na(src))
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1L
  k <- 0L
  for (i in seq_along(r$values)) {
    if (!isTRUE(r$values[i])) next
    k <- k + 1L
    out[starts[i]:ends[i]] <- if (k <= length(gj)) gj[k] else NA_integer_
  }
  out
}

#' Spacer intervals in final coordinates
#'
#' Rotation can split one spacer across the origin, so a junction may yield more
#' than one interval; each is reported separately against the same junction.
#'
#' @param spacer per-base junction map, after every reindexing
#' @param junction_info junction table from [join_scaffolds()]
#'
#' @return data.frame(junction, start, end, length, size_known)
#'
#' @noRd
spacer_intervals <- function(spacer, junction_info = NULL) {
  empty <- data.frame(junction = integer(0), start = integer(0), end = integer(0),
                      length = integer(0), size_known = integer(0))
  if (length(spacer) == 0L || all(spacer == 0L, na.rm = TRUE)) {
    return(empty)
  }
  v <- ifelse(is.na(spacer), 0L, spacer)
  r <- rle(v)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1L
  keep <- r$values != 0L
  if (!any(keep)) {
    return(empty)
  }
  out <- data.frame(
    junction = as.integer(r$values[keep]),
    start = as.integer(starts[keep]),
    end = as.integer(ends[keep]),
    length = as.integer(r$lengths[keep])
  )
  sk <- if (!is.null(junction_info) && nrow(junction_info) > 0) {
    junction_info$size_known[out$junction]
  } else {
    rep(NA_integer_, nrow(out))
  }
  sk[is.na(sk)] <- 0L
  out$size_known <- as.integer(sk)
  out
}

#' Join + stitch from an explicit (possibly hand-edited) layout
#'
#' The part of [build_joined_assembly()] after reference mapping: used by the
#' in-app manual override editor with a layout the user reordered/flipped.
#'
#' @param scaffolds_df see [build_joined_assembly()].
#' @param layout layout data.frame (pre-ordered) as from
#'   [derive_scaffold_layout()] or edited by the user.
#' @param gap_len default N-gap length.
#' @param circular whether the joined molecule is circular.
#' @param auto_layout the automatic layout `layout` was edited from, whose
#'   reasons for leaving contigs out are kept in the note; NULL when `layout` has
#'   its own.
#' @return list(seq, depth, gc, errors, layout, note, topology, join_quality)
#'   (`join_quality` from [summarize_join_quality()]).
#' @noRd
assemble_from_layout <- function(scaffolds_df, layout, gap_len = 100L,
                                 circular = FALSE, ref_seq = NULL,
                                 minimap2 = getOption("MitoPilot.minimap2", "minimap2"),
                                 auto_layout = NULL) {
  seqs <- stats::setNames(as.character(scaffolds_df$sequence),
                          as.character(scaffolds_df$scaffold))
  cov <- stats::setNames(lapply(seq_len(nrow(scaffolds_df)), function(i) {
    n_i <- nchar(as.character(scaffolds_df$sequence[i]))
    list(depth = parse_cov_string(scaffolds_df$depth[i], n_i),
         gc = parse_cov_string(scaffolds_df$gc[i], n_i),
         err = parse_cov_string(scaffolds_df$errors[i], n_i))
  }), as.character(scaffolds_df$scaffold))
  depth_only <- lapply(cov, `[[`, "depth")
  joined <- join_scaffolds(seqs, layout, as.integer(gap_len), circular,
                           scaffold_depth = depth_only)
  stitched <- stitch_coverage(cov, layout, joined)

  seq <- joined$seq
  depth <- stitched$depth; gc <- stitched$gc; errors <- stitched$errors
  # Junction index at each inserted base, 0 at real bases. Reindexed below by
  # exactly the same operations as the coverage vectors, so it still points at
  # the spacers once the sequence has been trimmed and rotated.
  spacer <- spacer_track(joined)
  circ_note <- character(0)

  # Circularize when the caller asserts circular or a reference is present (the
  # auto path). circularize_sequence detects the wrap by aligning the joined 3'
  # end to its 5' start; the raised min_overlap plus refine_overlap's terminal-
  # anchor and low-complexity guards reject the short AT-rich matches that used to
  # falsely self-circularize linear joins, so no reference-coordinate gate is
  # needed (and none would survive collapse_scaffold_blocks pruning the wrap
  # block off the origin scaffold's extent). The app path (no ref_seq)
  # circularizes only when the user asserts circular. The `circular` arg still
  # forces rotation below.
  has_ref <- !is.null(ref_seq) && length(ref_seq) == 1 && !is.na(ref_seq) && nzchar(ref_seq)
  # ALWAYS run the detection, even when the gate below will not act on it. The
  # gate decides whether to TRIM; leaving the detection off as well meant an
  # unticked Circular box silently emitted the origin region twice.
  cz <- circularize_sequence(seq, depth, gc, errors, min_overlap = 50L)
  may_trim <- isTRUE(circular) || has_ref
  is_circular <- (isTRUE(cz$circular) && may_trim) || isTRUE(circular)
  if (isTRUE(cz$circular) && may_trim) {
    seq <- cz$seq; depth <- cz$depth; gc <- cz$gc; errors <- cz$errors
    spacer <- utils::head(spacer, length(spacer) - cz$overlap_len)
    circ_note <- c(circ_note, sprintf(paste(
      "The scaffold's two ends overlap by %s bp (%s%% match), so it was closed into a",
      "circle and the repeated end was removed."),
      fmt_n(cz$overlap_len), fmt_pct(cz$identity)))
  } else if (isTRUE(cz$circular)) {
    circ_note <- c(circ_note, sprintf(paste(
      "The scaffold's two ends overlap by %s bp (%s%% match), but Circular was not ticked,",
      "so that sequence appears twice. To fix it, tick Circular and build again."),
      fmt_n(cz$overlap_len), fmt_pct(cz$identity)))
  } else if (isTRUE(circular)) {
    circ_note <- c(circ_note,
                   "Marked circular as asked; the ends did not overlap, so nothing was removed.")
  }
  if (is_circular && !is.null(ref_seq) && !is.na(ref_seq) && nzchar(ref_seq)) {
    rt <- rotate_to_reference(seq, depth, gc, errors, ref_seq, minimap2)
    if (rt$rotated > 0) {
      seq <- rt$seq; depth <- rt$depth; gc <- rt$gc; errors <- rt$errors
      rp <- rt$rotated
      spacer <- spacer[c(seq.int(rp + 1L, length(spacer)), seq_len(rp))]
      circ_note <- c(circ_note, sprintf(
        "The circle was turned to start where the GenBank reference starts (shifted %s bp).",
        fmt_n(rt$rotated)))
    }
  }

  topology <- if (is_circular) "circular" else "linear"
  join_quality <- summarize_join_quality(joined, layout)
  note <- compose_join_note(carry_left_out(layout, auto_layout), joined, join_quality, circ_note)

  list(seq = seq, depth = depth, gc = gc, errors = errors,
       layout = layout, note = note, topology = topology,
       contigs_used = join_contigs_used(layout, joined),
       join_quality = join_quality, junction_info = joined$junction_info,
       gap_intervals = spacer_intervals(spacer, joined$junction_info))
}

#' Write the joined Path 0 FASTA + coverageStats CSV
#'
#' Shared by the app's Path 0 writer and the Nextflow join so both emit an
#' identical `{ID}_assembly_0.fasta` / `{ID}_assembly_0_coverageStats.csv` pair
#' that `annotate()` consumes. Coverage layout mirrors [persist_path0()].
#'
#' @param out_dir directory to write into (the sample's assemble opts dir).
#' @param ID sample id.
#' @param seq joined sequence string.
#' @param depth_vec,gc_vec,err_vec per-position coverage vectors.
#' @param topology "linear" or "circular".
#' @noRd
write_joined_files <- function(out_dir, ID, seq, depth_vec, gc_vec, err_vec,
                               topology = "linear") {
  dna <- Biostrings::DNAStringSet(seq)
  names(dna) <- paste(paste(ID, 0, 0, sep = "."), topology)
  Biostrings::writeXStringSet(dna, file.path(out_dir, paste0(ID, "_assembly_0.fasta")))

  depth_i <- round(depth_vec); depth_i[is.na(depth_i)] <- 0
  err_i <- err_vec; err_i[is.na(err_i)] <- 0
  cov_in <- data.frame(
    SeqId     = paste(ID, 0, 0, sep = "."),
    Position  = seq_along(depth_vec),
    Call      = strsplit(seq, "", fixed = TRUE)[[1]],
    Depth     = depth_i,
    Correct   = depth_i,
    ErrorRate = err_i,
    stringsAsFactors = FALSE
  )
  cov <- .coverage_stats_to_output(.coverage_rolling_stats(cov_in))
  readr::write_csv(
    cov, file.path(out_dir, paste0(ID, "_assembly_0_coverageStats.csv")),
    quote = "none", na = ""
  )
  invisible(NULL)
}

#' Build the joined Path 0 row for the `assemblies` table
#'
#' @return one-row data.frame matching the joined-assembly columns; the caller
#'   adds blast columns and writes it.
#' @noRd
joined_assemblies_row <- function(ID, seq, depth_vec, gc_vec, err_vec,
                                  topology = "linear") {
  data.frame(
    ID = ID, path = 0, scaffold = 0, topology = topology,
    length = nchar(seq), length_raw = nchar(seq), sequence = seq,
    depth  = paste(round(depth_vec), collapse = " "),
    gc     = paste(round(gc_vec, 4), collapse = " "),
    errors = paste(err_vec, collapse = " "),
    ignore = 0, edited = 1, time_stamp = as.numeric(Sys.time()),
    stringsAsFactors = FALSE
  )
}

#' Nextflow entry point: build + persist a joined assembly (file outputs only)
#'
#' Reads the per-scaffold assembly FASTA + coverage CSVs + the reference FASTA,
#' joins, and writes the joined `{ID}_assembly_0.fasta`,
#' `{ID}_assembly_0_coverageStats.csv`, and a `{ID}_joined_row.csv` (one row of
#' `assemblies` columns) for the workflow to `sqlInsert`. No DB connection is
#' opened here; DB writes are done in Groovy (see scaffold_join_workflow.nf).
#'
#' Every exit also writes `join_status.txt` ("joined", "declined" when the join
#' ran and refused, or "skipped" when it is toggled off) and `join_note.txt` (the
#' join note, the reason for "declined", or empty for "skipped"), so the workflow can tell each of
#' those apart from a crashed task, which writes neither file.
#'
#' @param assembly_fasta path to the multi-scaffold assembly FASTA (headers
#'   `ID.path.scaffold [topology]`).
#' @param coverage_csvs character vector of per-scaffold coverageStats CSV paths.
#' @param ref_fasta path to the reference mitogenome FASTA.
#' @param ID sample id.
#' @param out_dir directory to write outputs into.
#' @param gap_len length of the placeholder N-run used at a junction the
#'   reference cannot size. It only acts as a trigger: any such junction
#'   declines the join, so these Ns are never written and the sample is left
#'   fragmented.
#' @param gap_len default N-gap length for unknown junctions.
#' @param circular whether to mark the joined molecule circular.
#' @param db optional DBI connection; unused for file-only outputs (DB writes
#'   are done in Groovy) and kept for call-site compatibility.
#' @param auto_join when TRUE (and the scaffolds' BLAST hits agree) build + write
#'   the joined Path 0. When FALSE (toggle off), when the hits disagree, or when
#'   a junction cannot be sized from the reference, only the precomputed
#'   scaffold->reference mappings are written, leaving the sample fragmented for
#'   manual review in the app.
#' @param scaffold_hits optional ';'-separated string of per-scaffold BLAST hits
#'   ("scaffold|accession|pident") passed from the workflow. Preferred over a DB
#'   read of `assemblies.blast_accession`, which is written by an async UPDATE
#'   with no happens-before relative to this step (so it can still be NULL here).
#' @export
run_scaffold_join <- function(assembly_fasta, coverage_csvs, ref_fasta, ID,
                              out_dir, gap_len = 100, circular = FALSE, db = NULL,
                              auto_join = TRUE, scaffold_hits = NULL) {
  asm <- Biostrings::readDNAStringSet(assembly_fasta)
  ids <- sub("\\s.*$", "", names(asm))
  scaffolds <- vapply(strsplit(ids, ".", fixed = TRUE),
                      function(p) p[length(p)], character(1))
  seqs <- as.character(asm)

  # Coverage: gather per-scaffold MeanDepth/GC/ErrorRate from the CSVs, keyed by
  # the scaffold field of SeqId (ID.path.scaffold).
  cov_tab <- do.call(rbind, lapply(coverage_csvs, function(f) {
    if (!file.exists(f)) return(NULL)
    utils::read.csv(f, stringsAsFactors = FALSE)
  }))
  cov_scaf <- if (!is.null(cov_tab)) {
    vapply(strsplit(cov_tab$SeqId, ".", fixed = TRUE),
           function(p) p[length(p)], character(1))
  } else character(0)

  cov_string <- function(scaf, col) {
    if (is.null(cov_tab) || !col %in% names(cov_tab)) return("")
    v <- cov_tab[[col]][cov_scaf == scaf]
    # strip any '#' outlier-mask prefix before numeric use
    v <- suppressWarnings(as.numeric(sub("^#", "", as.character(v))))
    paste(v, collapse = " ")
  }

  scaffolds_df <- data.frame(
    scaffold = scaffolds,
    sequence = seqs,
    depth  = vapply(scaffolds, cov_string, character(1), col = "MeanDepth"),
    gc     = vapply(scaffolds, cov_string, character(1), col = "GC"),
    errors = vapply(scaffolds, cov_string, character(1), col = "ErrorRate"),
    stringsAsFactors = FALSE
  )

  # Per-scaffold BLAST hits drive (a) the conflicting-hit check and (b) the set of
  # candidate references to map against. Prefer the workflow-supplied scaffold_hits
  # string (reliable) over a DB read of assemblies.blast_accession (racy).
  named_seqs <- stats::setNames(scaffolds_df$sequence, as.character(scaffolds_df$scaffold))
  ref_fasta_seq <- paste(as.character(Biostrings::readDNAStringSet(ref_fasta)), collapse = "")
  scaf_len <- stats::setNames(nchar(named_seqs), names(named_seqs))
  sc <- parse_scaffold_hits(scaffold_hits, scaf_len)
  if (is.null(sc) && !is.null(db) && nzchar(db) && file.exists(db)) {
    sc <- tryCatch({
      con <- DBI::dbConnect(RSQLite::SQLite(), db, flags = RSQLite::SQLITE_RO)
      on.exit(DBI::dbDisconnect(con), add = TRUE)
      DBI::dbGetQuery(con, sprintf(
        "SELECT scaffold, length, blast_accession, blast_pident FROM assemblies WHERE ID='%s' AND path>0", ID))
    }, error = function(e) NULL)
  }

  # Gather a candidate reference sequence per distinct accession from the cache.
  ref_seqs <- character(0)        # named accession -> sequence (candidate refs)
  accs <- if (!is.null(sc)) unique(sc$blast_accession[!is.na(sc$blast_accession) &
                                                      nzchar(sc$blast_accession) &
                                                      sc$blast_accession != "NO HIT"]) else character(0)
  if (length(accs) && !is.null(db) && nzchar(db) && file.exists(db)) {
    tryCatch({
      con <- DBI::dbConnect(RSQLite::SQLite(), db, flags = RSQLite::SQLITE_RO)
      on.exit(DBI::dbDisconnect(con), add = TRUE)
      for (acc in accs) {
        rs <- DBI::dbGetQuery(con, sprintf(
          "SELECT sequence FROM blast_ref_sequences WHERE accession='%s'", acc))$sequence
        if (length(rs) && !is.na(rs[1]) && nzchar(rs[1])) ref_seqs[[acc]] <- rs[1]
      }
    }, error = function(e) NULL)
  }

  # Reference selection for the auto-build: prefer the length x %identity weighted
  # choice across the scaffolds' BLAST hits (choose_reference) over the per-ID top
  # hit the ref-fetch passes in. Seed the chosen accession's sequence from the
  # fetched ref FASTA if it wasn't in the cache, so the mapping precompute always
  # covers at least the reference the join will use.
  acc <- if (!is.null(sc)) choose_reference(sc) else NA_character_
  # `ref_seqs` is an atomic named vector, so index by name membership (x[["miss"]]
  # errors on atomics, unlike lists).
  if (!is.na(acc) && !(acc %in% names(ref_seqs)) && nzchar(ref_fasta_seq)) {
    ref_seqs[[acc]] <- ref_fasta_seq
  }
  ref_seq <- if (!is.na(acc) && acc %in% names(ref_seqs)) ref_seqs[[acc]] else ref_fasta_seq

  # Precompute scaffold->reference mappings for ALL candidate references so the
  # in-app manual editor can build layouts with no minimap2 dependency.
  mappings <- compute_scaffold_mappings(named_seqs, ref_seqs)
  mappings$mapped <- as.integer(mappings$mapped)   # INTEGER column (0/1)
  if (nrow(mappings) > 0) mappings <- cbind(ID = ID, mappings, stringsAsFactors = FALSE)
  unlink(file.path(out_dir, paste0(ID, "_scaffold_mappings.csv")))
  readr::write_csv(mp_output_names(mappings), file.path(out_dir, paste0(ID, "_contig_mappings.csv")),
                   quote = "none", na = "")
  # Placeholder so the output exists on every path; replaced below if we join.
  write_scaffold_junctions(out_dir, ID, NULL)

  # Gate the automatic Path 0: only when enabled AND the scaffolds' BLAST hits
  # agree. Otherwise emit mappings only and leave the sample fragmented.
  if (!isTRUE(auto_join) || (!is.null(sc) && scaffold_hits_disagree(sc))) {
    # Toggled off is a user choice, not a finding, so it carries no note.
    outcome <- if (!isTRUE(auto_join)) "skipped" else "declined"
    note <- if (outcome == "declined") join_declined_note(sc) else ""
    write_join_outcome(out_dir, outcome, note)
    return(invisible(list(skipped = TRUE, mappings = mappings,
                          outcome = outcome, note = note)))
  }

  res <- build_joined_assembly(scaffolds_df, ref_seq, gap_len = gap_len,
                               circular = circular)

  # A junction the reference could not size would need a fabricated spacer, so
  # the sample is left fragmented rather than joined into something that cannot
  # be submitted.
  unsized <- unsized_gaps(res$gap_intervals)
  if (nrow(unsized) > 0) {
    note <- unsized_join_note(unsized, res$junction_info)
    write_scaffold_junctions(out_dir, ID, NULL)
    write_join_outcome(out_dir, "declined", note)
    return(invisible(list(skipped = TRUE, mappings = mappings,
                          outcome = "declined", note = note)))
  }

  write_scaffold_junctions(out_dir, ID, res$gap_intervals)
  write_joined_files(out_dir, ID, res$seq, res$depth, res$gc, res$errors,
                     res$topology)
  row <- joined_assemblies_row(ID, res$seq, res$depth, res$gc, res$errors,
                               res$topology)
  # Unquoted so the workflow's splitCsv(header:true) reads clean column names
  # (write.csv would quote the header -> '"ID"' and break the sqlInsert keys).
  readr::write_csv(row, file.path(out_dir, paste0(ID, "_joined_row.csv")),
                   quote = "none", na = "")
  write_join_outcome(out_dir, "joined", res$note)
  res$outcome <- "joined"
  invisible(res)
}

#' Junctions whose gap length the reference could not estimate
#'
#' GenBank expects the number of Ns to BE the estimated gap length, so a spacer
#' of fabricated length cannot be submitted. A sample with one of these is left
#' fragmented instead; NCBI accepts several sequences per BioSample.
#'
#' @param gap_intervals `gap_intervals` from [assemble_from_layout()]
#'
#' @return the unsized rows, empty when every gap was estimated
#'
#' @noRd
unsized_gaps <- function(gap_intervals) {
  if (is.null(gap_intervals) || nrow(gap_intervals) == 0L) {
    return(gap_intervals)
  }
  gap_intervals[!is.na(gap_intervals$size_known) & gap_intervals$size_known == 0L,
                , drop = FALSE]
}

#' Note explaining a join declined for unsized junctions
#'
#' @param unsized rows from [unsized_gaps()].
#' @param junction_info junction table from [join_scaffolds()], to name the contigs.
#' @param app TRUE for the app's refusal message, FALSE for the pipeline's stored note.
#' @noRd
unsized_join_note <- function(unsized, junction_info = NULL, app = FALSE) {
  j <- unique(unsized$junction)
  pairs <- if (!is.null(junction_info) && length(j) && all(j <= nrow(junction_info))) {
    sprintf("between contigs %s and %s", junction_info$from[j], junction_info$to[j])
  }
  n <- if (length(j)) length(j) else nrow(unsized)
  head <- if (n == 1L && length(pairs)) {
    sprintf("the gap %s could not be estimated, because at least one of them does not match the GenBank reference.", pairs)
  } else if (n == 1L) {
    "1 gap could not be estimated, because at least one contig beside it does not match the GenBank reference."
  } else {
    sprintf("%d gaps could not be estimated%s, because at least one contig in each does not match the GenBank reference.",
            n, if (length(pairs)) paste0(" (", paste0(paste(utils::head(pairs, -1), collapse = ", "),
                                                    ", and ", utils::tail(pairs, 1)), ")") else "")
  }
  if (app) {
    head <- sub("could not", "cannot", head, fixed = TRUE)
    return(paste0(toupper(substring(head, 1, 1)), substring(head, 2),
                  " GenBank needs each gap's Ns to match its estimated length. ",
                  if (n == 1L) "Untick the unmatched contig to join the rest."
                  else "Untick the unmatched contigs to join the rest."))
  }
  paste0("Not joined: ", head, "\n",
         "GenBank needs each gap's Ns to match its estimated length, so the contigs were left separate.\n",
         "They can be submitted as separate sequences under one BioSample, or joined without the ",
         "unmatched contig in the assembly details.")
}

#' Whether one sample can have its scaffold join re-run by the pipeline
#'
#' The toolbar button used to answer this for a whole selection and report
#' refusals in an alert. Per sample the reason can be shown next to the control
#' instead, so the same four guards return a message rather than a bare refusal.
#'
#' @param con database connection
#' @param dir_out project output directory
#' @param ID sample ID
#'
#' @return list(state, message) where state is "ready", "queued",
#'   "not_eligible", "search_queued", "missing_output", "join_off" or "no_ref"
#'
#' @noRd
redo_join_status <- function(con, dir_out, ID) {
  out <- function(state, message = NULL) list(state = state, message = message)
  q <- function(expr, otherwise = NULL) tryCatch(expr, error = function(e) otherwise)

  asmb <- q(DBI::dbGetQuery(
    con, "SELECT ID, path, scaffold FROM assemblies WHERE ID = ? AND path > 0",
    params = list(ID)
  ), data.frame())
  if (length(redo_join_eligible_ids(ID, asmb)) == 0L) {
    return(out("not_eligible",
               "This sample cannot be joined: a join needs more than one contig in a single path."))
  }
  # 2 on a finished sample is left over from a run that was cut off
  search <- q(DBI::dbGetQuery(con, "SELECT 1 FROM assemble WHERE ID = ? AND (blast_switch = 1 OR
                                    (blast_switch = 2 AND assemble_switch = 4))", params = list(ID)), data.frame())
  if (nrow(search) > 0) {
    return(out("search_queued",
               "A GenBank search is queued for this sample; its contigs are joined again after the search."))
  }

  row <- q(DBI::dbGetQuery(
    con,
    "SELECT a.ID, a.join_switch, a.blast_accession, o.join_scaffolds
       FROM assemble a
       JOIN assemble_opts o ON o.assemble_opts = a.assemble_opts
      WHERE a.ID = ?",
    params = list(ID)
  ), data.frame())

  stale <- q(stale_assemble_dirs(con, dir_out, ids = ID, pending_only = FALSE), NULL)
  if (!is.null(stale) && ID %in% stale$ID) {
    return(out("missing_output", paste(
      "This sample's assembly files are not on disk, so there is nothing to join.",
      "Run Assembly again instead."
    )))
  }
  if (nrow(row) > 0 && !isTRUE(as.integer(row$join_scaffolds[1]) == 1L)) {
    return(out("join_off", paste(
      "Joining contigs is turned off in this sample's assembly settings, so",
      "the pipeline would skip it. Turn it on first."
    )))
  }
  if (length(redo_join_no_ref_ids(ID, row)) > 0L) {
    return(out("no_ref", paste(
      "This sample has no GenBank reference recorded, and the join needs one",
      "to order the contigs. Use Search GenBank again to look for a reference."
    )))
  }
  if (nrow(row) > 0 && isTRUE(as.integer(row$join_switch[1]) == 1L)) {
    return(out("queued", "A join is queued; it runs on the next pipeline update."))
  }
  out("ready")
}

#' Replace a sample's recorded gap intervals in the database
#'
#' The app builds a Path 0 in-process, so it writes these rows itself rather
#' than through the pipeline's CSV loader. Always a delete followed by an
#' insert: a rebuilt (or deleted) consensus must not leave intervals behind
#' pointing into a sequence that no longer exists.
#'
#' @param con database connection
#' @param ID sample ID
#' @param gap_intervals `gap_intervals` from [assemble_from_layout()], or NULL
#'   to simply clear the sample
#'
#' @return (invisibly) the number of rows written
#'
#' @noRd
store_scaffold_junctions <- function(con, ID, gap_intervals = NULL) {
  ok <- tryCatch(DBI::dbExistsTable(con, "scaffold_junctions"),
                 error = function(e) FALSE)
  if (!isTRUE(ok)) {
    return(invisible(0L))
  }
  DBI::dbExecute(con, "DELETE FROM scaffold_junctions WHERE ID = ?",
                 params = list(ID))
  if (is.null(gap_intervals) || nrow(gap_intervals) == 0L) {
    return(invisible(0L))
  }
  rows <- data.frame(
    ID = ID,
    junction = as.integer(gap_intervals$junction),
    gap_index = seq_len(nrow(gap_intervals)),
    start = as.integer(gap_intervals$start),
    end = as.integer(gap_intervals$end),
    gap_bases = as.integer(gap_intervals$length),
    size_known = as.integer(gap_intervals$size_known),
    time_stamp = as.numeric(Sys.time())
  )
  DBI::dbAppendTable(con, "scaffold_junctions", rows)
  invisible(nrow(rows))
}

#' Write the gap CSV the pipeline loads into `scaffold_junctions`
#'
#' Always written, header included, so the Nextflow output path exists whether or
#' not a join happened. Positions are in FINAL coordinates: the spacer map is
#' reindexed alongside the coverage vectors by the circularization trim and the
#' rotation, so these survive both. Export matches a run of Ns by overlap with
#' these intervals rather than by length, which cannot tell a spacer from a run a
#' scaffold brought with it.
#'
#' @param out_dir output directory
#' @param ID sample ID
#' @param gap_intervals the `gap_intervals` data.frame from
#'   [assemble_from_layout()], or NULL when nothing was joined
#'
#' @noRd
write_scaffold_junctions <- function(out_dir, ID, gap_intervals = NULL) {
  cols <- c("ID", "junction", "gap_index", "start", "end", "gap_bases",
            "size_known")
  out <- if (is.null(gap_intervals) || nrow(gap_intervals) == 0L) {
    stats::setNames(
      data.frame(matrix(character(0), nrow = 0, ncol = length(cols))), cols
    )
  } else {
    data.frame(
      ID = ID,
      junction = as.integer(gap_intervals$junction),
      gap_index = seq_len(nrow(gap_intervals)),
      start = as.integer(gap_intervals$start),
      end = as.integer(gap_intervals$end),
      gap_bases = as.integer(gap_intervals$length),
      size_known = as.integer(gap_intervals$size_known),
      stringsAsFactors = FALSE
    )
  }
  readr::write_csv(out, file.path(out_dir, paste0(ID, "_scaffold_junctions.csv")),
                   quote = "none", na = "")
  invisible(out)
}

#' Plot scaffold placement against the reference mitogenome
#'
#' One horizontal track per INCLUDED scaffold positioned by its mapped reference
#' coordinates; arrow direction = strand (blue forward, red reverse-complement).
#' Excluded (poor/no mapping) scaffolds are listed under the title.
#'
#' @param layout layout data.frame from [derive_scaffold_layout()] (carries
#'   `ref_start`, `ref_end`, `rc`, `include`, `qcov`).
#' @param ref_len reference length (bp).
#' @param scaffold_len optional named numeric of scaffold lengths (for labels).
#' @noRd
plot_scaffold_mapping <- function(layout, ref_len, scaffold_len = NULL) {
  inc <- if ("include" %in% names(layout)) layout$include else !is.na(layout$ref_start)
  shown <- layout[inc & !is.na(layout$ref_start), , drop = FALSE]
  excluded <- layout[!inc, , drop = FALSE]
  # Included but with no reference placement: it goes into Path 0 yet has no bar
  # to draw, so without its own note it would be absent from the plot entirely.
  unplaced <- layout[inc & is.na(layout$ref_start), , drop = FALSE]
  ref_len <- max(ref_len, 1, shown$ref_end, na.rm = TRUE)

  # A bar spans the UNION extent of a scaffold's alignment blocks, so a sparse
  # placement is drawn solid over reference it does not actually cover - which is
  # what makes the base-pair zoom look like it disagrees with this plot. Hatch
  # those bars instead of filling them. Sparseness is judged relative to the
  # cohort, since match density falls with reference divergence.
  bar_span <- pmax(shown$ref_end - shown$ref_start, 1)
  bar_density <- if (!is.null(shown$nmatch)) shown$nmatch / bar_span else rep(NA_real_, nrow(shown))
  med_density <- suppressWarnings(stats::median(bar_density[is.finite(bar_density)]))
  sparse <- is.finite(bar_density) & is.finite(med_density) & bar_density < 0.5 * med_density

  # Extra top margin reserves a line per note so they never collide with the
  # x-axis title at the bottom.
  n_notes <- (nrow(excluded) > 0) + (nrow(unplaced) > 0) + any(sparse)
  top_mar <- if (n_notes > 0) 2.5 + 1.5 * n_notes else 2.5
  op <- graphics::par(mar = c(4.5, 1, top_mar, 1))
  on.exit(graphics::par(op), add = TRUE)
  n <- max(nrow(shown), 1)
  graphics::plot(NA, xlim = c(0, ref_len), ylim = c(0.3, n + 0.7),
                 xlab = "Reference position (bp)", ylab = "", yaxt = "n",
                 main = "Contigs placed on the GenBank reference")
  graphics::rect(0, 0.35, ref_len, 0.55, col = "grey85", border = NA)

  if (nrow(shown) > 0) for (i in seq_len(nrow(shown))) {
    y <- nrow(shown) - i + 1            # first (leftmost) scaffold on top
    rc <- isTRUE(shown$rc[i])
    col <- if (rc) "#d9534f" else "#4a90d9"
    x0 <- shown$ref_start[i]; x1 <- shown$ref_end[i]
    if (isTRUE(sparse[i])) {
      graphics::rect(x0, y - 0.25, x1, y + 0.25, col = col, border = "black",
                     density = 12, angle = 45)
    } else {
      graphics::rect(x0, y - 0.25, x1, y + 0.25, col = col, border = "black")
    }
    # orientation arrow along the block
    ax <- if (rc) c(x1, x0) else c(x0, x1)
    graphics::arrows(ax[1], y, ax[2], y, length = 0.08, col = "white", lwd = 2)
    lab <- paste0("contig ", shown$scaffold[i], if (rc) " (reversed)" else "")
    if (!is.null(scaffold_len)) {
      sl <- scaffold_len[[as.character(shown$scaffold[i])]]
      if (!is.null(sl) && !is.na(sl)) lab <- paste0(lab, ", ", fmt_n(sl), " bp")
    }
    graphics::text(mean(c(x0, x1)), y + 0.38, labels = lab, cex = 0.8)
  }
  # Notes stack upward from just under the title, away from the x-axis labels.
  note_line <- 0.3
  add_note <- function(txt, col) {
    graphics::mtext(txt, side = 3, line = note_line, col = col, cex = 0.85)
    note_line <<- note_line + 1.2
  }
  if (nrow(excluded) > 0) {
    lab <- if (!is.null(excluded$exclude_reason)) {
      paste(mapply(function(s, r) if (is.na(r)) paste("contig", s) else paste0("contig ", s, " (", r, ")"),
                   excluded$scaffold, excluded$exclude_reason), collapse = ", ")
    } else {
      paste("contig", excluded$scaffold, collapse = ", ")
    }
    add_note(paste("Left out:", lab), "#d9534f")
  }
  if (nrow(unplaced) > 0) {
    one <- nrow(unplaced) == 1
    add_note(paste0("Not placed on the GenBank reference: ", if (one) "contig " else "contigs ",
                    and_list(unplaced$scaffold), ". Untick ", if (one) "it" else "them",
                    " to build; ", if (one) "its gap cannot" else "their gaps cannot",
                    " be estimated."), "#e08a00")
  }
  if (any(sparse)) {
    add_note(paste("Hatched bars: the contig matches the reference in separate stretches,",
                   "not along the whole bar."), "#777777")
  }
  invisible(NULL)
}

#' Base-level alignment of one scaffold to its reference region
#'
#' Aligns the oriented scaffold to the reference subregion it maps to (padded),
#' for the base-pair zoom view. Returns the gapped aligned strings plus the
#' reference coordinate of the first aligned reference base.
#'
#' @param scaf_oriented scaffold sequence (already RC-applied if needed).
#' @param ref_seq full reference sequence.
#' @param ref_start,ref_end reference span (from minimap2) the scaffold maps to.
#' @param pad bp of reference context to include each side.
#' @return list(aln_scaf, aln_ref, ref_offset) or NULL on failure.
#' @noRd
align_scaffold_to_ref <- function(scaf_oriented, ref_seq, ref_start, ref_end, pad = 50L) {
  if (is.na(ref_start) || is.na(ref_end)) return(NULL)
  rs <- max(1L, as.integer(ref_start) - pad)
  re <- min(nchar(ref_seq), as.integer(ref_end) + pad)
  if (re <= rs) return(NULL)
  ref_sub <- substring(ref_seq, rs, re)
  mx <- pwalign::nucleotideSubstitutionMatrix(match = 1, mismatch = -1)
  aln <- tryCatch(
    pwalign::pairwiseAlignment(
      pattern = Biostrings::DNAString(scaf_oriented),
      subject = Biostrings::DNAString(ref_sub),
      substitutionMatrix = mx, gapOpening = 5, gapExtension = 2,
      type = "global-local"),
    error = function(e) NULL)
  if (is.null(aln)) return(NULL)
  list(
    aln_scaf = as.character(pwalign::alignedPattern(aln)),
    aln_ref  = as.character(pwalign::alignedSubject(aln)),
    ref_offset = rs + BiocGenerics::start(pwalign::subject(aln)@range) - 1L
  )
}

#' Map a pairwise alignment to per-reference-position scaffold bases
#'
#' @param aln_scaf,aln_ref gapped aligned strings (same length).
#' @param ref_offset reference coordinate of the first aligned reference base.
#' @return named character vector: names = reference positions, values = the
#'   scaffold base aligned there ("-" for a deletion). Insertions (scaffold bases
#'   between reference positions) are omitted.
#' @noRd
build_ref_base_map <- function(aln_scaf, aln_ref, ref_offset) {
  sc <- strsplit(aln_scaf, "", fixed = TRUE)[[1]]
  rf <- strsplit(aln_ref, "", fixed = TRUE)[[1]]
  consumes <- rf != "-"
  base_at_ref <- sc[consumes]
  stats::setNames(base_at_ref, ref_offset + seq_len(sum(consumes)) - 1L)
}

#' Per-base colour for a DNA character vector
#' @noRd
dna_base_color <- function(b) {
  u <- toupper(b)
  out <- rep("#666666", length(b))
  out[u == "A"] <- "#D9342B"; out[u == "C"] <- "#3878C5"
  out[u == "G"] <- "#E6A500"; out[u == "T"] <- "#2D9E3F"
  out[b == "-"] <- "#BBBBBB"
  out
}

#' Light per-base background tint (cell fill behind a base letter)
#' @noRd
dna_base_bg <- function(b) {
  u <- toupper(b)
  out <- rep("#EEEEEE", length(b))
  out[u == "A"] <- "#F8D5D2"; out[u == "C"] <- "#D3E0F2"
  out[u == "G"] <- "#FBEBC4"; out[u == "T"] <- "#CFE9D5"
  out[b == "-"] <- "#E4E4E4"
  out
}

#' Base-pair zoom view of scaffolds aligned to a reference window
#'
#' One row per included scaffold plus a reference row; each column is a reference
#' position in `[win_start, win_end]`. Every covered base sits in a cell tinted by
#' nucleotide with the (dark) base letter on top; mismatches to the reference get
#' a red cell outline, deletions show "-", and positions the scaffold does not
#' cover are left blank. Designed to render inside a horizontally scrollable
#' container (width ~ window x px_per_col).
#'
#' @param ref_seq reference sequence.
#' @param base_maps named list (by scaffold id) of [build_ref_base_map()] output.
#' @param scaffold_ids included scaffold ids, in layout order.
#' @param win_start,win_end reference window (bp).
#' @param draw_labels draw the row labels in the left margin. FALSE when the
#'   labels are rendered by [plot_scaffold_zoom_labels()] in a fixed panel
#'   beside the scrollable plot.
#' @noRd
plot_scaffold_zoom <- function(ref_seq, base_maps, scaffold_ids, win_start, win_end,
                               draw_labels = TRUE) {
  win_start <- max(1L, as.integer(win_start))
  win_end <- min(nchar(ref_seq), as.integer(win_end))
  pos <- win_start:win_end
  W <- length(pos)
  ref_chars <- strsplit(substring(ref_seq, win_start, win_end), "", fixed = TRUE)[[1]]
  ntr <- length(scaffold_ids)
  rows <- ntr + 1L
  x <- seq_len(W)
  hh <- 0.46                          # cell half-height
  cell <- function(xi, y, fill, border = NA, lwd = 1)
    graphics::rect(xi - 0.5, y - hh, xi + 0.5, y + hh, col = fill,
                   border = border, lwd = lwd)

  op <- graphics::par(mar = c(2.4, if (draw_labels) 6 else 0.4, 1.2, 1))
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(NA, xlim = c(0.5, W + 0.5), ylim = c(0.5, rows + 0.5),
                 xlab = "", ylab = "", axes = FALSE)

  # Reference row: tinted cells + dark letters.
  yref <- rows
  cell(x, yref, dna_base_bg(ref_chars))
  graphics::text(x, yref, ref_chars, col = "#222222", cex = 1.15,
                 font = 2, family = "mono")
  if (draw_labels)
    graphics::mtext("reference", side = 2, at = yref, las = 1, line = 0.4, cex = 0.8)

  for (j in seq_len(ntr)) {
    s <- as.character(scaffold_ids[j])
    y <- rows - j
    bm <- base_maps[[s]]
    sc <- if (is.null(bm)) rep(NA_character_, W) else unname(bm[as.character(pos)])
    cover <- !is.na(sc)
    if (any(cover)) {
      idx <- which(cover)
      cell(idx, y, dna_base_bg(sc[idx]))
      # Outline mismatches (covered, not a deletion, differs from reference).
      mm <- cover & sc != "-" & toupper(sc) != toupper(ref_chars)
      if (any(mm)) cell(which(mm), y, NA, border = "#C0392B", lwd = 1.6)
      graphics::text(idx, y, sc[idx], col = "#222222", cex = 1.15,
                     font = 2, family = "mono")
    } else {
      # An empty row otherwise reads as missing data. Say which it is: the
      # scaffold has no alignment the aligner would stand behind here.
      graphics::text(mean(x), y, "(no match in this window)",
                     col = "#999999", cex = 0.8)
    }
    if (draw_labels)
      graphics::mtext(paste("contig", s), side = 2, at = y, las = 1,
                      line = 0.4, cex = 0.8)
  }

  # Clean x axis: ~8-12 evenly spaced labels at real reference coordinates, short
  # ticks, no clutter.
  step <- max(1L, as.integer(ceiling(W / 10) ))
  at <- seq(1L, W, by = step)
  graphics::axis(1, at = at, labels = pos[at], cex.axis = 0.75,
                 tcl = -0.25, mgp = c(1, 0.25, 0), lwd = 0, lwd.ticks = 1)
  invisible(NULL)
}

#' Static row labels for the base-pair zoom view
#'
#' Draws only the y-axis labels of [plot_scaffold_zoom()], using the same row
#' geometry and margins so the two plots line up when placed side by side. The
#' zoom plot scrolls horizontally; this panel does not, keeping the scaffold
#' names visible at any scroll position.
#'
#' @param scaffold_ids included scaffold ids, in layout order.
#' @noRd
plot_scaffold_zoom_labels <- function(scaffold_ids) {
  ntr <- length(scaffold_ids)
  rows <- ntr + 1L
  op <- graphics::par(mar = c(2.4, 0.2, 1.2, 0.4))
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(NA, xlim = c(0, 1), ylim = c(0.5, rows + 0.5),
                 xlab = "", ylab = "", axes = FALSE)
  graphics::text(1, rows, "reference", adj = c(1, 0.5), cex = 0.8)
  for (j in seq_len(ntr))
    graphics::text(1, rows - j, paste("contig", scaffold_ids[j]),
                   adj = c(1, 0.5), cex = 0.8)
  invisible(NULL)
}

#' Summarise the continuity + overlap quality of a scaffold join
#'
#' A compact "report value" for the user: is the joined Path 0 gappy (N-spacers
#' between disjoint scaffolds) or continuous (scaffolds abut or overlap), and for
#' the continuous parts, how good the confirmed overlaps are (alignment identity).
#'
#' @param joined list from [join_scaffolds()] (needs `src_scaffold` and
#'   `junction_info`).
#' @param layout layout data.frame (for the included-scaffold count).
#' @return list:
#'   `continuity` - "single" (one scaffold, no joins), "continuous" (no N-gap
#'     junctions), or "gappy" (>= 1 N-gap junction);
#'   `n_scaffolds`, `n_junctions`;
#'   `n_gap_junctions`, `n_butt_junctions`, `n_overlap_junctions`,
#'     `n_unconfirmed_overlaps` (junction-type counts);
#'   `gap_bases` (inserted N-spacer bases), `gap_fraction` (of joined length);
#'   `min_overlap_identity`, `mean_overlap_identity` (over confirmed overlaps; NA
#'     when none).
#' @noRd
summarize_join_quality <- function(joined, layout) {
  inc <- if ("include" %in% names(layout)) layout[layout$include, , drop = FALSE] else layout
  ji <- joined$junction_info
  if (is.null(ji)) ji <- data.frame(type = character(0), identity = numeric(0),
                                    stringsAsFactors = FALSE)
  n_inc <- nrow(inc)
  seq_n <- length(joined$src_scaffold)
  gap_bases <- sum(is.na(joined$src_scaffold))
  n_gap_j   <- sum(ji$type == "gap")
  n_butt    <- sum(ji$type == "butt")
  n_ov_conf <- sum(ji$type == "overlap_confirmed")
  n_ov_unc  <- sum(ji$type == "overlap_unconfirmed")
  ov_id <- ji$identity[ji$type == "overlap_confirmed" & !is.na(ji$identity)]
  continuity <- if (n_inc <= 1) "single" else if (n_gap_j > 0) "gappy" else "continuous"
  list(
    continuity = continuity,
    n_scaffolds = n_inc,
    n_junctions = max(n_inc - 1L, 0L),
    n_gap_junctions = n_gap_j,
    n_butt_junctions = n_butt,
    n_overlap_junctions = n_ov_conf,
    n_unconfirmed_overlaps = n_ov_unc,
    gap_bases = as.integer(gap_bases),
    gap_fraction = if (seq_n > 0) gap_bases / seq_n else 0,
    min_overlap_identity = if (length(ov_id)) min(ov_id) else NA_real_,
    mean_overlap_identity = if (length(ov_id)) mean(ov_id) else NA_real_
  )
}

#' Closing gap sentence from [summarize_join_quality()]
#' @noRd
format_join_quality <- function(q) {
  if (q$n_gap_junctions == 0) return("The scaffold has no gaps.")
  pct <- sprintf("%.1f%% of the scaffold", 100 * q$gap_fraction)
  if (q$n_gap_junctions == 1) {
    sprintf("The scaffold has 1 gap, holding %s Ns (%s). Genes that fall in a gap cannot be annotated.",
            fmt_n(q$gap_bases), pct)
  } else {
    sprintf(paste("The scaffold has %d gaps, holding %s Ns in total (%s).",
                  "Genes that fall in a gap cannot be annotated."),
            q$n_gap_junctions, fmt_n(q$gap_bases), pct)
  }
}

#' Contigs that added sequence to a join, in join order
#' @noRd
join_contigs_used <- function(layout, joined) {
  inc <- if ("include" %in% names(layout)) layout[layout$include, , drop = FALSE] else layout
  inc$scaffold[!inc$scaffold %in% joined$dropped]
}

#' Copy the automatic layout's reasons for contigs a hand-edited layout also
#' leaves out
#'
#' A reason that rests on another contig is copied only while the contigs it
#' rests on are still in the join.
#' @noRd
carry_left_out <- function(layout, auto_layout) {
  if (is.null(auto_layout$exclude_reason) || is.null(layout$include)) return(layout)
  m <- match(layout$scaffold, auto_layout$scaffold)
  r <- auto_layout$exclude_reason[m]
  used <- layout$scaffold[layout$include]
  held <- startsWith(r, EXCLUDE_CONTAINED) & !sub(EXCLUDE_CONTAINED, "", r, fixed = TRUE) %in% used
  covered <- r == EXCLUDE_COVERED & !all(auto_layout$scaffold[auto_layout$include] %in% used)
  r[layout$include | held | covered] <- NA
  layout$exclude_reason <- r
  layout$qcov <- auto_layout$qcov[m]
  layout
}

#' Plain-language note describing a join, one sentence group per line
#'
#' Line order: join order, contigs left out, one line per junction, circle
#' lines, gap total. The first line keeps the "Joined <n> contigs" start that
#' [assemble_shape()] counts from.
#'
#' @param layout layout the join followed.
#' @param joined list from [join_scaffolds()].
#' @param q list from [summarize_join_quality()].
#' @param circ_note circle sentences from [assemble_from_layout()].
#' @noRd
compose_join_note <- function(layout, joined, q, circ_note = character(0)) {
  inc <- if ("include" %in% names(layout)) layout[layout$include, , drop = FALSE] else layout
  exc <- if ("include" %in% names(layout)) layout[!layout$include, , drop = FALSE] else layout[0, ]
  used <- inc[!inc$scaffold %in% joined$dropped, , drop = FALSE]
  first <- if (nrow(used) == 1) {
    sprintf("Only contig %s was used, so nothing was joined.", used$scaffold)
  } else {
    sprintf("Joined %d contigs in this order: %s.", nrow(used),
            paste0(used$scaffold, ifelse(used$rc %in% TRUE, " (reversed)", ""), collapse = ", "))
  }
  reason <- if (!is.null(exc$exclude_reason)) exc$exclude_reason else rep(NA_character_, nrow(exc))
  qcov <- if (!is.null(exc$qcov)) exc$qcov else rep(NA_real_, nrow(exc))
  plain <- exc$scaffold[is.na(reason)]
  left <- c(
    if (length(plain) == 1) sprintf("Contig %s was left out.", plain),
    if (length(plain) > 1) sprintf("Contigs %s were left out.", and_list(plain)),
    unlist(lapply(which(!is.na(reason)), function(i) {
      a <- exc$scaffold[i]; r <- reason[i]
      if (r == EXCLUDE_UNMAPPED) {
        sprintf("Contig %s was left out: it does not match the GenBank reference.", a)
      } else if (r == EXCLUDE_LOW_COVER) {
        sprintf("Contig %s was left out: only %s%% of it matches the GenBank reference.",
                a, fmt_pct(qcov[i]))
      } else if (startsWith(r, EXCLUDE_CONTAINED)) {
        sprintf("Contig %s was left out: its sequence is already contained in contig %s.",
                a, sub(EXCLUDE_CONTAINED, "", r, fixed = TRUE))
      } else {
        sprintf("Contig %s was left out: its sequence is already covered by a longer contig.", a)
      }
    })),
    if (any(reason %in% c(EXCLUDE_UNMAPPED, EXCLUDE_LOW_COVER)))
      "Check the BLAST hits of left-out contigs in the assembly details."
  )
  closing <- if (nrow(used) == 1) character(0) else format_join_quality(q)
  paste(c(first, left, joined$junctions, circ_note, closing), collapse = "\n")
}
