auto_repeat_blocks <- function(seq, circular = FALSE, k = 20L, min_block = 50L) {
  empty <- data.frame(start = integer(), end = integer())
  seq <- toupper(seq)
  n <- nchar(seq)
  if (n < k) {
    return(empty)
  }
  if (circular) {
    seq <- paste0(seq, substr(seq, 1, k - 1))
    m <- n
  } else {
    m <- n - k + 1L
  }
  w <- substring(seq, 1:m, k:(m + k - 1L))
  ok <- grepl("^[ACGT]+$", w)
  rcw <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(w)))
  cnt <- table(w[ok])
  fwd <- as.integer(cnt[w])
  rev_n <- as.integer(cnt[rcw]) - (rcw == w)
  flag <- ok & (fwd > 1 | (!is.na(rev_n) & rev_n > 0))
  s <- which(flag)
  if (!length(s)) {
    return(empty)
  }
  run <- cumsum(c(TRUE, diff(s) >= k))
  if (circular && s[1] == 1 && s[length(s)] == n && max(run) > 1) {
    s <- c(s[run > 1], s[run == 1] + n)
    run <- cumsum(c(TRUE, diff(s) >= k))
  }
  b <- data.frame(
    start = as.integer(tapply(s, run, min)),
    end = as.integer(tapply(s, run, max)) + as.integer(k) - 1L
  )
  b[b$end - b$start + 1L >= min_block, , drop = FALSE]
}

AUTO_CHECK <- list(
  k = 20L, min_block = 50L, repeat_note = 100L, spike = 1.5, len_ok = 0.05,
  len_bad = 0.20, cv = 0.5, low = 0.2, high = 3, err_pos = 0.05, err_mean = 0.01
)

auto_unit_checks <- function(seq, topology, depth, error, ref_length = NA, ref_topology = NA) {
  n <- nchar(seq)
  ref_length <- suppressWarnings(as.integer(ref_length))
  b <- auto_repeat_blocks(seq, identical(topology, "circular"), AUTO_CHECK$k, AUTO_CHECK$min_block)
  ok <- length(depth) == n && length(error) == n && !all(is.na(depth)) &&
    isTRUE(mean(depth, na.rm = TRUE) > 0)
  med <- if (ok) median(depth, na.rm = TRUE) else NA_real_
  bp <- 0L
  mx <- 0L
  spike <- 0
  if (nrow(b)) {
    len <- b$end - b$start + 1L
    mx <- min(max(len), n)
    covered <- logical(n)
    for (i in seq_len(nrow(b))) covered[((b$start[i]:b$end[i] - 1L) %% n) + 1L] <- TRUE
    bp <- sum(covered)
    if (ok && isTRUE(med > 0)) {
      for (i in which(len >= AUTO_CHECK$repeat_note)) {
        m <- median(depth[((b$start[i]:b$end[i] - 1L) %% n) + 1L], na.rm = TRUE)
        if (isTRUE(m > AUTO_CHECK$spike * med)) spike <- 1
      }
    }
  }
  data.frame(
    ref_length = ref_length,
    ref_complete = as.integer(identical(ref_topology, "circular")),
    length_diff = as.integer(n - ref_length),
    repeat_bp = as.integer(bp),
    repeat_max = as.integer(mx),
    repeat_blocks = paste(sprintf("%d-%d", b$start, b$end), collapse = ";"),
    repeat_spike = spike,
    depth_cv = if (ok) sd(depth, na.rm = TRUE) / mean(depth, na.rm = TRUE) else NA_real_,
    depth_low = if (ok) sum(depth < AUTO_CHECK$low * med, na.rm = TRUE) else NA_integer_,
    depth_high = if (ok) sum(depth > AUTO_CHECK$high * med, na.rm = TRUE) else NA_integer_,
    error_mean = if (ok) mean(error, na.rm = TRUE) else NA_real_,
    error_high = if (ok) sum(error > AUTO_CHECK$err_pos, na.rm = TRUE) else NA_integer_,
    stringsAsFactors = FALSE
  )
}

auto_seq_rotation <- function(sample_seq, ref_seq) {
  none <- list(rotation = 0L, sample_rotation = 0L)
  tryCatch({
    clean <- function(s) gsub("[^ACGTNacgtn]", "N", s)
    ref <- Biostrings::DNAString(clean(ref_seq))
    smp <- Biostrings::DNAString(clean(sample_seq))
    n <- length(ref)
    ns <- length(smp)
    w <- 200L
    for (o in seq(0L, max(ns - w, 0L), by = 500L)) {
      if (o + w > ns) break
      pat <- Biostrings::subseq(smp, o + 1L, o + w)
      for (strand in c("+", "-")) {
        p <- if (strand == "+") pat else Biostrings::reverseComplement(pat)
        h <- Biostrings::matchPattern(p, ref, max.mismatch = 20, with.indels = FALSE)
        if (length(h)) {
          s <- BiocGenerics::start(h)[1]
          r <- if (strand == "+") s - 1L - o else s - 1L - (ns - o - w)
          return(list(rotation = as.integer(r %% n), sample_rotation = 0L))
        }
      }
    }
    none
  }, error = function(e) none)
}

#' Compute quality checks and a reference alignment for one assembly unit
#'
#' Reads one scaffold from a path's FASTA and coverageStats CSV, writes a
#' one-row checks CSV and, when a reference is given, an alignment CSV. Always
#' writes the checks file, with NA values on any error.
#'
#' @param seq_id scaffold id, "<id>.<path>.<scaffold>"
#' @param fasta assembly FASTA for the path
#' @param coverage_csv coverageStats CSV for the path
#' @param ref_seq_file text file holding the reference sequence, or NULL
#' @param ref_topology topology of the reference record
#' @param checks_file output checks CSV
#' @param alignment_file output alignment CSV
#' @export
compute_auto_checks <- function(seq_id, fasta, coverage_csv, ref_seq_file = NULL,
                                ref_topology = NA, checks_file, alignment_file) {
  # ponytail: "complete relative" is judged by circular topology only; the
  # relative's title is not stored. Upgrade: store the GenBank definition line at fetch time.
  out <- NULL
  tryCatch({
    fa <- Biostrings::readDNAStringSet(fasta)
    hdr <- sub("\\s.*$", "", names(fa))
    i <- match(seq_id, hdr)
    if (is.na(i)) stop("seq_id not in fasta")
    seq <- as.character(fa[[i]])
    topology <- trimws(sub("^\\S+\\s*", "", names(fa)[i]))
    cv <- tryCatch({
      x <- suppressWarnings(read.csv(coverage_csv, stringsAsFactors = FALSE))
      x <- x[x$SeqId == seq_id, , drop = FALSE]
      x[order(x$Position), , drop = FALSE]
    }, error = function(e) data.frame(Depth = numeric(0), ErrorRate = numeric(0)))
    ref <- ""
    if (length(ref_seq_file) == 1 && !is.na(ref_seq_file) && nzchar(ref_seq_file) &&
        file.exists(ref_seq_file)) {
      ref <- gsub("\\s", "", paste(readLines(ref_seq_file, warn = FALSE), collapse = ""))
    }
    has_ref <- nzchar(ref)
    out <- auto_unit_checks(
      seq, topology, cv$Depth, cv$ErrorRate,
      ref_length = if (has_ref) nchar(ref) else NA, ref_topology = ref_topology
    )
    if (has_ref) {
      rot <- auto_seq_rotation(seq, ref)
      compute_blast_ref_alignment(seq, ref, rot$rotation, alignment_file, rot$sample_rotation)
    }
  }, error = function(e) message("compute_auto_checks error: ", e$message))
  if (is.null(out)) {
    out <- auto_unit_checks("", "linear", numeric(0), numeric(0))
    out[1, ] <- NA
  }
  write.csv(out, checks_file, row.names = FALSE)
  invisible(NULL)
}
