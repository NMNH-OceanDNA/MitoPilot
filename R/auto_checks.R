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

# Same side rule as alignment_rotations(), anchored on the first window of q
# with exactly one hit in t (both strands). all = TRUE: every distinct candidate
# (anchor less window offset, cut at the anchor hit, no rotation).
auto_seq_rotation <- function(sample_seq, ref_seq, sample_topology = "linear", ref_topology = "linear",
                              all = FALSE) {
  none <- list(rotation = 0L, sample_rotation = 0L)
  circ <- function(t) length(t) == 1L && !is.na(t) && t == "circular"
  pairs <- tryCatch({
    dna <- function(s) Biostrings::DNAString(gsub("[^ACGTNacgtn]", "N", s))
    anchor <- function(q, t, rot_ref) {
      nq <- length(q)
      w <- 200L
      for (o in seq(0L, max(nq - w, 0L), by = 500L)) {
        if (o + w > nq) break
        p <- Biostrings::subseq(q, o + 1L, o + w)
        hit <- function(x) BiocGenerics::start(Biostrings::matchPattern(x, t, max.mismatch = 20, with.indels = FALSE))
        f <- hit(p)
        r <- hit(Biostrings::reverseComplement(p))
        if (length(f) + length(r) == 1L) {
          k <- if (length(f)) f - 1L - c(o, 0L) else if (rot_ref) r - 1L - c(nq - o - w, 0L) else r + w - 1L + c(o, 0L)
          return(as.integer(k[seq_len(1L + (o > 0L))] %% length(t)))
        }
      }
      0L
    }
    if (circ(ref_topology)) {
      lapply(anchor(dna(sample_seq), dna(ref_seq), TRUE), function(k) list(rotation = k, sample_rotation = 0L))
    } else if (circ(sample_topology)) {
      lapply(anchor(dna(ref_seq), dna(sample_seq), FALSE), function(k) list(rotation = 0L, sample_rotation = k))
    } else {
      list(none)
    }
  }, error = function(e) list(none))
  if (all) unique(c(pairs, list(none))) else pairs[[1]]
}

# Columns where sample and reference carry the same base
auto_aln_matches <- function(a) {
  if (!NROW(a)) return(0L)
  s <- strsplit(a$aligned_sample[1], "")[[1]]
  sum(s == strsplit(a$aligned_ref[1], "")[[1]] & s != "-")
}

# Best one-row alignment over the rotation candidates, or NULL
auto_best_alignment <- function(seq, ref, topology, ref_topology) {
  if (!nzchar(ref)) return(NULL)
  best <- NULL
  bm <- -1L
  for (rot in auto_seq_rotation(seq, ref, topology, ref_topology, all = TRUE)) {
    tf <- tempfile(fileext = ".csv")
    compute_blast_ref_alignment(seq, ref, rot$rotation, tf, rot$sample_rotation)
    a <- tryCatch(utils::read.csv(tf, colClasses = "character"), error = function(e) NULL)
    unlink(tf)
    m <- auto_aln_matches(a)
    if (m > bm) {
      bm <- m
      best <- a
    }
    if (bm >= 0.99 * nchar(seq)) break
  }
  if (NROW(best)) best[1, , drop = FALSE] else NULL
}

#' Compute quality checks and a reference alignment for one assembly unit
#'
#' Reads one scaffold from a path's FASTA and coverageStats CSV, writes a
#' one-row checks CSV and, when a reference is given, an alignment CSV with one
#' row per aligned reference. Always writes the checks file, with NA values on
#' any error. Checks use the top reference only.
#'
#' @param seq_id scaffold id, "<id>.<path>.<scaffold>"
#' @param fasta assembly FASTA for the path
#' @param coverage_csv coverageStats CSV for the path
#' @param ref_seq_file text file holding the reference sequence, or NULL
#' @param ref_topology topology of the reference record
#' @param checks_file output checks CSV
#' @param alignment_file output alignment CSV
#' @param ref_accession accession of the top reference
#' @param alt_ref_files,alt_accessions,alt_topologies further references to
#'   align to, in the same order; a failed one is left out
#' @export
compute_auto_checks <- function(seq_id, fasta, coverage_csv, ref_seq_file = NULL,
                                ref_topology = NA, checks_file, alignment_file,
                                ref_accession = NA, alt_ref_files = character(),
                                alt_accessions = character(), alt_topologies = character()) {
  # ref_complete here is circular topology only; auto_candidate_units()
  # also counts a "complete genome" title (assemblies.blast_species).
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
      x <- x[order(x$Position), , drop = FALSE]
      num <- function(v) suppressWarnings(as.numeric(gsub("#", "", as.character(v))))
      data.frame(Depth = num(x$Depth), ErrorRate = num(x$ErrorRate))
    }, error = function(e) data.frame(Depth = numeric(0), ErrorRate = numeric(0)))
    read_ref <- function(f) {
      if (length(f) != 1 || is.na(f) || !nzchar(f) || !file.exists(f)) return("")
      gsub("\\s", "", paste(readLines(f, warn = FALSE), collapse = ""))
    }
    ref <- read_ref(ref_seq_file)
    has_ref <- nzchar(ref)
    out <- auto_unit_checks(
      seq, topology, cv$Depth, cv$ErrorRate,
      ref_length = if (has_ref) nchar(ref) else NA, ref_topology = ref_topology
    )
    accs <- c(ref_accession[has_ref], alt_accessions)
    files <- c(ref_seq_file[has_ref], alt_ref_files)
    topos <- c(ref_topology[has_ref], alt_topologies)
    aln <- lapply(seq_along(accs), function(i) tryCatch({
      a <- auto_best_alignment(seq, read_ref(files[i]), topology, topos[i])
      if (NROW(a)) cbind(accession = accs[i], a)
    }, error = function(e) message("compute_auto_checks alignment error: ", e$message)))
    aln <- do.call(rbind, aln)
    if (NROW(aln)) write.csv(aln, alignment_file, row.names = FALSE)
  }, error = function(e) message("compute_auto_checks error: ", e$message))
  if (is.null(out)) {
    out <- auto_unit_checks("", "linear", numeric(0), numeric(0))
    out[1, ] <- NA
  }
  write.csv(out, checks_file, row.names = FALSE)
  invisible(NULL)
}

# Summed length against the first relative, and whether that same piece's relative is complete
auto_len_ref <- function(d) {
  k <- which(!is.na(d$ref_length))[1]
  len <- sum(d$length)
  rl <- d$ref_length[k]
  list(len = len, rl = rl, pct = (len - rl) / rl, complete = !is.na(k) && d$ref_complete[k] %in% 1)
}

auto_rank <- function(units, shape = "circular", annot = NULL) {
  A <- AUTO_CHECK
  units <- auto_live(units)
  if (!nrow(units)) {
    return(data.frame(
      set = units$set, rank = integer(), suggested = logical(),
      path = units$path, shape_ok = logical(), len_band = character(),
      notes = character()
    ))
  }
  chk <- c("ref_length", "repeat_max", "repeat_spike", "depth_cv", "error_mean")
  key <- paste(units$set, units$path, sep = "\t")
  P <- lapply(unique(key), function(k) {
    d <- units[key == k, , drop = FALSE]
    n <- nrow(d)
    circ <- all(d$topology %in% "circular")
    lr <- auto_len_ref(d)
    pct <- lr$pct
    has_ref <- !is.na(lr$rl)
    complete <- lr$complete
    band <- if (!has_ref || is.na(pct)) {
      NA_character_
    } else if (complete) {
      if (abs(pct) <= A$len_ok) "ok" else if (abs(pct) <= A$len_bad) "caution" else "bad"
    } else if (pct < -A$len_bad) "bad" else if (pct < -A$len_ok) "caution" else "ok"
    rmax <- suppressWarnings(max(d$repeat_max, na.rm = TRUE))
    spike <- any(d$repeat_spike %in% 1)
    rep <- if (spike) 2L else if (is.finite(rmax) && rmax >= A$repeat_note) 1L else 0L
    cov <- any(d$depth_cv > A$cv, na.rm = TRUE)
    err <- any(d$error_mean > A$err_mean, na.rm = TRUE)
    none <- all(is.na(unlist(d[chk])))
    notes <- character()
    if (n > 1) notes <- c(notes, sprintf("in %d contigs", n))
    if (shape == "linear" && circ) notes <- c(notes, "circular, expected linear")
    if (none) {
      notes <- c(notes, "checks not available")
    } else if (!has_ref) {
      notes <- c(notes, "no GenBank reference to compare")
    } else if (!complete) {
      notes <- c(notes, "closest GenBank reference may be partial")
    }
    if (rep > 0L && is.finite(rmax)) {
      notes <- c(notes, paste(auto_fmt_bp(rmax), "repeat block"))
    }
    if (spike) notes <- c(notes, "repeat block with depth spike")
    if (cov) notes <- c(notes, "uneven coverage")
    if (err) notes <- c(notes, "high error rate")
    if (!is.na(band) && band != "ok") {
      notes <- c(notes, sprintf("%d%% %s than closest GenBank reference", as.integer(round(abs(pct) * 100)), if (pct > 0) "longer" else "shorter"))
    }
    list(
      set = d$set[1], path = d$path[1], band = band, notes = notes, none = none,
      shape_ok = if (shape == "circular") circ else !circ,
      s = c(shape == "circular" && !circ, match(band, c("ok", "caution", "bad"), nomatch = 1L) - 1L, rep, cov, err),
      ord = min(d$order)
    )
  })
  use_len <- all(vapply(P, function(p) p$none || !is.na(p$band), NA))
  S <- t(vapply(P, function(p) c(as.integer(p$s), p$ord), numeric(6)))
  if (!use_len) S[, 2] <- 0
  if (!is.null(annot)) {
    ps <- vapply(P, `[[`, "", "set")
    pp <- vapply(P, `[[`, 1L, "path")
    ak <- match(paste(ps, pp), paste(annot$set, annot$path))
    done <- !is.na(ak) & annot$status[ak] %in% "done"
    col <- function(v) {
      x <- as.numeric(v[ak])
      x[!done] <- NA
      if (any(is.na(x[done]))) x[] <- 0
      x[is.na(x)] <- 0
      x
    }
    S <- cbind(as.numeric(!done), S[, 1:2, drop = FALSE], col(annot$n_missing), col(annot$n_stops), S[, 3:5, drop = FALSE],
               col(annot$n_extra), col(annot$n_warn), S[, 6])
  }
  o <- do.call(order, unname(as.data.frame(S)))
  P <- P[o]
  S <- S[o, , drop = FALSE]
  keep <- !duplicated(vapply(P, `[[`, "", "set"))
  P <- P[keep]
  S <- S[keep, , drop = FALSE]
  out <- data.frame(
    set = vapply(P, `[[`, units$set[1], "set"),
    rank = seq_along(P),
    suggested = seq_along(P) == 1L,
    path = vapply(P, `[[`, units$path[1], "path"),
    shape_ok = vapply(P, `[[`, NA, "shape_ok"),
    len_band = vapply(P, function(p) p$band, ""),
    notes = vapply(P, function(p) paste(p$notes, collapse = "; "), ""),
    stringsAsFactors = FALSE
  )
  nk <- ncol(S) - 1L
  if (!is.null(annot)) out$suggested <- out$suggested & S[, 1] == 0
  if (nrow(out) > 1 && !P[[1]]$none && !P[[2]]$none && all(S[1, seq_len(nk)] == S[2, seq_len(nk)])) {
    out$notes[1] <- paste(c(if (nzchar(out$notes[1])) out$notes[1], paste("similar to", out$set[2])), collapse = "; ")
  }
  out
}
