AUTO_CROSS <- list(gap_max = 50L, ribbon_min = 200L)

auto_cross_cols <- c("path_a", "scaffold_a", "path_b", "scaffold_b", "block", "len_a", "len_b",
                     "a_start", "a_end", "b_start", "b_end", "strand", "matches", "cs")

auto_cross_parse <- function(paf, lens) {
  paf <- paf[nzchar(paf)]
  empty <- data.frame(
    path_a = integer(), scaffold_a = integer(), path_b = integer(), scaffold_b = integer(),
    block = integer(), len_a = integer(), len_b = integer(), a_start = integer(),
    a_end = integer(), b_start = integer(), b_end = integer(), strand = character(),
    matches = integer(), cs = character(), stringsAsFactors = FALSE
  )
  if (!length(paf)) {
    return(empty)
  }
  f <- strsplit(paf, "\t", fixed = TRUE)
  col <- function(i) vapply(f, function(x) x[i], "")
  q <- col(1)
  t <- col(6)
  keep <- q != t
  if (!any(keep)) {
    return(empty)
  }
  f <- f[keep]
  q <- q[keep]
  t <- t[keep]
  tail_field <- function(x, k) {
    p <- strsplit(x, ".", fixed = TRUE)
    as.integer(vapply(p, function(y) y[length(y) - k], ""))
  }
  len_b <- as.integer(lens[t])
  paf_tlen <- as.integer(col(7))
  b_start <- as.integer(col(8)) + 1L
  b_end <- as.integer(col(9))
  shift <- ifelse(paf_tlen == 2L * len_b & b_start > len_b, len_b, 0L)
  cs <- vapply(f, function(x) {
    z <- grep("^cs:Z:", x[-(1:12)], value = TRUE)
    if (length(z)) sub("^cs:Z:", "", z[1]) else NA_character_
  }, "")
  out <- data.frame(
    path_a = tail_field(q, 1), scaffold_a = tail_field(q, 0),
    path_b = tail_field(t, 1), scaffold_b = tail_field(t, 0),
    block = NA_integer_, len_a = as.integer(lens[q]), len_b = len_b,
    a_start = as.integer(col(3)) + 1L, a_end = as.integer(col(4)),
    b_start = b_start - shift, b_end = b_end - shift,
    strand = col(5), matches = as.integer(col(10)), cs = cs,
    stringsAsFactors = FALSE
  )
  key <- paste(q, t)
  out$block <- ave(seq_along(key), key, FUN = seq_along)
  rownames(out) <- NULL
  out[, auto_cross_cols]
}

#' Compare the contigs of a multi-method sample against each other
#'
#' Aligns every pair of contigs with minimap2 and writes the aligned blocks to a
#' CSV. In each pair the query is the linear contig, or the shorter one when both
#' are circular; a circular target is aligned as two copies end to end.
#'
#' @param fastas assembly FASTA files whose headers are
#'   ">ID.path.scaffold topology"
#' @param out_file output CSV
#' @param minimap2 minimap2 executable
#' @return The blocks, invisibly.
#' @export
compute_auto_cross <- function(fastas, out_file, minimap2 = "minimap2") {
  recs <- do.call(c, lapply(fastas, Biostrings::readDNAStringSet))
  hdr <- names(recs)
  nm <- sub(" .*$", "", hdr)
  topo <- ifelse(grepl(" ", hdr), sub("^[^ ]* +", "", hdr), "")
  seqs <- as.character(recs)
  lens <- stats::setNames(nchar(seqs), nm)
  parts <- strsplit(nm, ".", fixed = TRUE)
  pth <- as.integer(vapply(parts, function(y) y[length(y) - 1], ""))
  scf <- as.integer(vapply(parts, function(y) y[length(y)], ""))
  ord <- order(pth, scf)
  tmp <- tempfile("cross")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  write_one <- function(i, double) {
    f <- tempfile(tmpdir = tmp, fileext = ".fa")
    s <- if (double) paste0(seqs[i], seqs[i]) else seqs[i]
    writeLines(c(paste0(">", nm[i]), s), f)
    f
  }
  rows <- list()
  for (ia in seq_along(ord)) {
    for (ib in seq_along(ord)[seq_along(ord) > ia]) {
      a <- ord[ia]
      b <- ord[ib]
      ca <- identical(topo[a], "circular")
      cb <- identical(topo[b], "circular")
      if (ca && (!cb || nchar(seqs[a]) > nchar(seqs[b]))) {
        b <- a
        a <- ord[ib]
      }
      tf <- write_one(b, identical(topo[b], "circular"))
      qf <- write_one(a, FALSE)
      args <- c("-x", "asm5", "-c", "--cs", "--secondary=no", shQuote(tf), shQuote(qf))
      paf <- suppressWarnings(system2(minimap2, args, stdout = TRUE))
      if (!is.null(attr(paf, "status"))) {
        stop("minimap2 failed")
      }
      rows[[length(rows) + 1L]] <- auto_cross_parse(paf, lens)
    }
  }
  res <- if (length(rows)) do.call(rbind, rows) else auto_cross_parse(character(), lens)
  utils::write.csv(res, out_file, row.names = FALSE)
  invisible(res)
}

auto_cross_blocks <- function(con, id) {
  if (!DBI::dbExistsTable(con, "auto_cross")) {
    return(auto_cross_parse(character(), integer()))
  }
  x <- DBI::dbGetQuery(con, paste("SELECT", paste(auto_cross_cols, collapse = ", "),
                                  "FROM auto_cross WHERE ID = ?"), params = list(id))
  a <- DBI::dbGetQuery(con, "SELECT path, scaffold, sequence FROM assemblies WHERE ID = ?",
                       params = list(id))
  n <- stats::setNames(nchar(a$sequence), paste(a$path, a$scaffold))
  la <- n[paste(x$path_a, x$scaffold_a)]
  lb <- n[paste(x$path_b, x$scaffold_b)]
  x <- x[!is.na(la) & !is.na(lb) & la == x$len_a & lb == x$len_b, , drop = FALSE]
  f <- auto_rows_fresh(con, id, "auto_cross")
  stale <- paste(f$path, f$scaffold)[!f$fresh]
  x <- x[!paste(x$path_a, x$scaffold_a) %in% stale & !paste(x$path_b, x$scaffold_b) %in% stale, , drop = FALSE]
  rownames(x) <- NULL
  attr(x, "stale") <- stale
  x
}

# Per contig: whether its saved rows in `tab` (auto_checks or auto_cross) are at least
# as new as its sequence. No rows or no stamp counts as fresh.
auto_rows_fresh <- function(con, id, tab = "auto_checks") {
  a <- DBI::dbGetQuery(con, "SELECT path, scaffold, time_stamp FROM assemblies WHERE ID = ? AND path > 0
                             ORDER BY path, scaffold", params = list(id))
  r <- if (!DBI::dbExistsTable(con, tab)) {
    data.frame(path = integer(0), scaffold = integer(0), ts = numeric(0))
  } else if (tab == "auto_cross") {
    DBI::dbGetQuery(con, "SELECT path, scaffold, MIN(time_stamp) AS ts FROM (
                            SELECT path_a AS path, scaffold_a AS scaffold, time_stamp FROM auto_cross WHERE ID = ?
                            UNION ALL SELECT path_b, scaffold_b, time_stamp FROM auto_cross WHERE ID = ?)
                          GROUP BY path, scaffold", params = list(id, id))
  } else {
    DBI::dbGetQuery(con, "SELECT path, scaffold, time_stamp AS ts FROM auto_checks WHERE ID = ?", params = list(id))
  }
  k <- match(paste(a$path, a$scaffold), paste(r$path, r$scaffold))
  ts <- r$ts[k]
  fresh <- is.na(ts) | is.na(a$time_stamp) | ts >= a$time_stamp
  if (tab == "auto_cross" && DBI::dbExistsTable(con, tab)) {
    # A contig with no comparison rows was left out of the last comparison unless its
    # sequence dates from that same run (newest row stamp, or newest sequence if no rows)
    ref <- suppressWarnings(max(if (nrow(r)) r$ts else a$time_stamp, na.rm = TRUE))
    fresh[is.na(k) & !is.na(a$time_stamp) & is.finite(ref) & a$time_stamp != ref] <- FALSE
  }
  data.frame(path = a$path, scaffold = a$scaffold, fresh = fresh)
}

# After an ignore edit in one method: its saved comparisons go stale. Its contigs' checks
# depend only on their own sequence, depth and reference, which the edit leaves alone, so
# checks that were current stay current.
auto_method_edited <- function(con, id, block) {
  now <- as.integer(Sys.time())
  f <- auto_rows_fresh(con, id)
  keep <- f[f$fresh & f$path %/% 100 == block, , drop = FALSE]
  DBI::dbExecute(con, "UPDATE assemblies SET time_stamp = ? WHERE ID = ? AND path > 0 AND path / 100 = ?",
                 params = list(now, id, as.integer(block)))
  if (DBI::dbExistsTable(con, "auto_checks")) {
    for (i in seq_len(nrow(keep))) {
      DBI::dbExecute(con, "UPDATE auto_checks SET time_stamp = ? WHERE ID = ? AND path = ? AND scaffold = ?",
                     params = list(now, id, keep$path[i], keep$scaffold[i]))
    }
  }
  invisible()
}

auto_cross_pairs <- function(blk) {
  ops <- regmatches(blk$cs, gregexpr(":[0-9]+|\\*[A-Za-z]{2}|[-+][A-Za-z]+", blk$cs))[[1]]
  ty <- substr(ops, 1, 1)
  n <- nchar(ops) - 1L
  n[ty == "*"] <- 1L
  n[ty == ":"] <- as.integer(substring(ops[ty == ":"], 2))
  tl <- ifelse(ty == "+", 0L, n)
  ql <- ifelse(ty == "-", 0L, n)
  pr <- ty %in% c(":", "*")
  off <- sequence(n[pr]) - 1L
  tt <- rep((cumsum(tl) - tl)[pr], n[pr]) + off
  qq <- rep((cumsum(ql) - ql)[pr], n[pr]) + off
  a <- if (blk$strand == "+") blk$a_start + qq else blk$a_end - qq
  list(a = as.integer(a), b = as.integer((blk$b_start + tt - 1L) %% blk$len_b + 1L))
}

auto_cross_lis <- function(v) {
  n <- length(v)
  if (!is.unsorted(v, strictly = TRUE)) {
    return(rep(TRUE, n))
  }
  tv <- rep(Inf, n)
  ti <- integer(n)
  prev <- integer(n)
  len <- 0L
  for (i in seq_len(n)) {
    k <- findInterval(v[i], tv, left.open = TRUE, checkSorted = FALSE, checkNA = FALSE)
    prev[i] <- if (k) ti[k] else 0L
    tv[k + 1L] <- v[i]
    ti[k + 1L] <- i
    if (k >= len) len <- k + 1L
  }
  keep <- logical(n)
  i <- ti[len]
  while (i) {
    keep[i] <- TRUE
    i <- prev[i]
  }
  keep
}

auto_cross_layout <- function(blocks, pieces, guide = 1L) {
  np <- nrow(pieces)
  keys <- pieces$key
  seqs <- strsplit(toupper(pieces$sequence), "", fixed = TRUE)
  lens <- lengths(seqs)
  circ <- as.logical(pieces$circular)
  b <- blocks
  b$ka <- match(paste(b$path_a, b$scaffold_a, sep = "."), keys)
  b$kb <- match(paste(b$path_b, b$scaffold_b, sep = "."), keys)
  b <- b[!is.na(b$ka) & !is.na(b$kb) & b$ka != b$kb, , drop = FALSE]
  b <- b[b$len_a == lens[b$ka] & b$len_b == lens[b$kb], , drop = FALSE]
  col <- vector("list", np)
  dir <- rep(1L, np)
  placed <- logical(np)
  via <- rep(NA_character_, np)
  rib <- b[0, ]
  col[[guide]] <- seq_len(lens[guide])
  placed[guide] <- TRUE
  ncol <- lens[guide]
  shift_all <- function(f) {
    for (j in which(placed)) col[[j]] <<- f(col[[j]])
  }
  repeat {
    cand <- b[placed[b$ka] != placed[b$kb], , drop = FALSE]
    if (!nrow(cand)) {
      # contigs unrelated to the guide but matching each other: start a new group after the last column
      j <- suppressWarnings(min(b$ka, b$kb))
      if (!is.finite(j)) break
      col[[j]] <- ncol + seq_len(lens[j])
      ncol <- ncol + lens[j]
      placed[j] <- TRUE
      next
    }
    xs <- ifelse(placed[cand$ka], cand$kb, cand$ka)
    vs <- ifelse(placed[cand$ka], cand$ka, cand$kb)
    tot <- rowsum(cand$matches, xs * (np + 1) + vs)
    key <- as.numeric(rownames(tot))
    x <- key[which.max(tot)] %/% (np + 1)
    vv <- key[key %/% (np + 1) == x] %% (np + 1)
    vv <- vv[order(-tot[key %/% (np + 1) == x])]
    n <- lens[x]
    main <- function(w) {
      bw <- b[(b$ka == x & b$kb == w) | (b$ka == w & b$kb == x), , drop = FALSE]
      bw <- bw[order(-bw$matches), , drop = FALSE]
      cov_x <- logical(n)
      cov_w <- logical(lens[w])
      on <- logical(nrow(bw))
      px <- pw <- bid <- integer()
      for (i in seq_len(nrow(bw))) {
        if (bw$strand[i] != bw$strand[1]) next
        sa <- bw$a_start[i]:bw$a_end[i]
        sb <- (bw$b_start[i]:bw$b_end[i] - 1L) %% bw$len_b[i] + 1L
        xa <- bw$ka[i] == x
        if (any(cov_x[if (xa) sa else sb]) || any(cov_w[if (xa) sb else sa])) next
        cov_x[if (xa) sa else sb] <- TRUE
        cov_w[if (xa) sb else sa] <- TRUE
        on[i] <- TRUE
        pp <- auto_cross_pairs(bw[i, ])
        px <- c(px, if (xa) pp$a else pp$b)
        pw <- c(pw, if (xa) pp$b else pp$a)
        bid <- c(bid, rep(i, length(pp$a)))
      }
      list(bb = bw, on = on, px = px, cc = col[[w]][pw], bid = bid, npair = tabulate(bid, nrow(bw)),
           d = if (nrow(bw)) dir[w] * if (bw$strand[1] == "+") 1L else -1L else 0L)
    }
    plan <- function(v) {
      m <- main(v)
      d <- m$d
      px <- m$px
      cc <- m$cc
      k <- rep(TRUE, length(px))
      if (anyDuplicated(px) || anyDuplicated(cc)) {
        vote <- integer(length(px))
        amb <- px %in% px[duplicated(px)]
        if (any(amb)) {
          for (w in setdiff(which(placed), v)) {
            mw <- main(w)
            if (mw$d == d) vote <- vote + (px * (ncol + 1) + cc) %in% (mw$px * (ncol + 1) + mw$cc)
          }
        }
        ux <- logical(n)
        uc <- logical(ncol)
        k <- logical(length(px))
        for (i in order(-vote * amb, seq_along(px))) {
          if (!ux[px[i]] && !uc[cc[i]]) {
            k[i] <- TRUE
            ux[px[i]] <- TRUE
            uc[cc[i]] <- TRUE
          }
        }
      }
      cand_col <- rep(NA_integer_, n)
      cand_col[px[k]] <- cc[k]
      ord <- if (d == 1L) seq_len(n) else rev(seq_len(n))
      idx <- which(!is.na(cand_col[ord]))
      if (circ[x] && length(idx) > 1L) {
        cv <- cand_col[ord][idx]
        r <- idx[which.max(cv - c(cv[-1], cv[1])) %% length(idx) + 1L]
        ord <- ord[c(r:n, seq_len(r - 1L))]
        idx <- which(!is.na(cand_col[ord]))
      }
      cv <- cand_col[ord][idx]
      keep <- auto_cross_lis(cv)
      cut <- NA
      if (!circ[x] && length(idx) > 1L && any(diff(cv) < 0)) {
        i <- which.max(-diff(cv))
        aft <- seq_along(cv) > i
        k2 <- auto_cross_lis(cv + ncol * aft)
        f <- cv[which(k2 & !aft)[1]]
        k2 <- k2 & !(aft & cv >= f)
        l <- cv[max(c(which(k2), 1L))]
        if (!is.na(f) && sum(k2) > sum(keep) && l < f) {
          free <- rep(TRUE, ncol)
          for (j in which(placed & !circ)) {
            e <- col[[j]][if (dir[j] == 1L) c(1L, lens[j]) else c(lens[j], 1L)]
            free[(e[1] + seq_len((e[2] - e[1]) %% ncol) - 1L) %% ncol + 1L] <- FALSE
          }
          ct <- l + seq_len(f - l) - 1L
          ct <- ct[free[ct %% ncol + 1L]]
          if (length(ct)) {
            cut <- ct[which.min(pmin(ct, ncol - ct))]
            keep <- k2
          }
        }
      }
      list(v = v, m = m, d = d, ord = ord, idx = idx, cv = cv, keep = keep, cut = cut)
    }
    pl_all <- lapply(vv, plan)
    pn <- pl_all[[which.max(vapply(pl_all, function(z) sum(z$keep), 1L))]]
    v <- pn$v
    m <- pn$m
    bb <- m$bb
    d <- pn$d
    ord <- pn$ord
    idx <- pn$idx
    cv <- pn$cv
    keep <- pn$keep
    if (!is.na(pn$cut)) {
      rot <- function(z) (z - pn$cut - 1L) %% ncol + 1L
      shift_all(rot)
      cv <- rot(cv)
      m$cc <- rot(m$cc)
    }
    b <- b[!((b$ka == x & placed[b$kb]) | (b$kb == x & placed[b$ka])), , drop = FALSE]
    if (!any(keep)) next
    kidx <- idx[keep]
    cx <- rep(NA_integer_, n)
    cx[kidx] <- cv[keep]
    fin <- integer(n)
    fin[ord] <- cx
    kb <- tabulate(m$bid[which(fin[m$px] == m$cc)], nrow(bb))
    lo <- !m$on | kb < m$npair / 2
    span <- pmax(bb$a_end - bb$a_start, bb$b_end - bb$b_start) + 1L
    rib <- rbind(rib, bb[lo & span >= AUTO_CROSS$ribbon_min, , drop = FALSE])
    na <- which(is.na(cx))
    if (length(na)) {
      pk <- cummax(ifelse(is.na(cx), 0L, seq_len(n)))[na]
      aft <- ifelse(pk > 0L, cx[pmax(pk, 1L)], cx[kidx[1]] - 1L)
      o <- order(aft, ifelse(pk > 0L, na, na + n))
      na <- na[o]
      aft <- aft[o]
      grp <- rle(aft)
      ua <- grp$values
      cs_k <- c(0L, cumsum(grp$lengths))
      sh <- function(z) z + cs_k[findInterval(z - 1L, ua) + 1L]
      shift_all(sh)
      cx[kidx] <- sh(cx[kidx])
      cx[na] <- sh(aft) + sequence(grp$lengths)
      ncol <- ncol + length(na)
    }
    col[[x]] <- integer(n)
    col[[x]][ord] <- cx
    dir[x] <- d
    placed[x] <- TRUE
    via[x] <- keys[v]
  }
  pl <- placed
  for (j in which(!placed)) {
    col[[j]] <- ncol + seq_len(lens[j])
    ncol <- ncol + lens[j]
  }
  comp <- function(s) chartr("ACGTRYKMBDHV", "TGCAYRMKVHDB", s)
  aligned <- vapply(seq_len(np), function(j) {
    z <- rep("-", ncol)
    z[col[[j]]] <- if (dir[j] == 1L) seqs[[j]] else comp(seqs[[j]])
    paste(z, collapse = "")
  }, "")
  start <- vapply(seq_len(np), function(j) {
    if (circ[j]) which.min(col[[j]]) else if (dir[j] == 1L) 1L else lens[j]
  }, 1L)
  w <- function(r, p) vapply(seq_along(r), function(i) col[[r[i]]][(p[i] - 1L) %% lens[r[i]] + 1L], 1L)
  fw <- rib$strand == "+"
  ribbons <- data.frame(
    key_a = keys[rib$ka], col1_a = w(rib$ka, rib$a_start), col2_a = w(rib$ka, rib$a_end),
    key_b = keys[rib$kb], col1_b = w(rib$kb, ifelse(fw, rib$b_start, rib$b_end)),
    col2_b = w(rib$kb, ifelse(fw, rib$b_end, rib$b_start))
  )
  list(
    rows = data.frame(key = keys, aligned = aligned, start = start, dir = dir,
                      placed = pl, via = via),
    ribbons = ribbons, ncol = ncol
  )
}

auto_cross_diffs <- function(layout, pieces, gap_max = AUTO_CROSS$gap_max) {
  nc <- layout$ncol
  ch <- strsplit(layout$rows$aligned, "", fixed = TRUE)
  meth <- unique(pieces$method)
  fill <- function(a, z) ifelse(a == "-", z, a)
  m <- vapply(meth, function(mm) Reduce(fill, ch[pieces$method == mm]), character(nc))
  m <- matrix(m, nc)
  has <- m != "-"
  nh <- rowSums(has)
  ref <- Reduce(fill, lapply(seq_along(meth), function(i) m[, i]))
  pat <- as.integer(has %*% 2^(seq_along(meth) - 1L))
  multi <- length(meth) > 1L
  lack <- multi & nh > 0L & nh < length(meth)
  mism <- multi & rowSums(has & m != ref) > 0L
  runs <- function(on) {
    r <- rle(ifelse(on, pat, 0L))
    e <- cumsum(r$lengths)
    k <- r$values > 0L
    data.frame(col1 = (e - r$lengths + 1L)[k], col2 = e[k])
  }
  nm <- function(z, c1) vapply(c1, function(i) paste(meth[z[i, ]], collapse = ", "), "")
  g <- runs(lack)
  g$size <- g$col2 - g$col1 + 1L
  g$kind <- ifelse(g$size <= gap_max, "gap", "stretch")
  g$has <- nm(has, g$col1)
  g$lacks <- nm(!has, g$col1)
  s <- runs(mism)
  s$size <- s$col2 - s$col1 + 1L
  s$kind <- rep("base", nrow(s))
  s$has <- nm(has, s$col1)
  s$lacks <- rep("", nrow(s))
  out <- rbind(g, s)[, c("kind", "col1", "col2", "size", "has", "lacks")]
  out <- out[order(out$col1, out$kind == "base"), , drop = FALSE]
  rownames(out) <- NULL
  cl <- integer(nc)
  cl[lack] <- 2L
  st <- out$kind == "stretch"
  cl[unlist(Map(seq, out$col1[st], out$col2[st]))] <- 3L
  cl[mism] <- 1L
  attr(out, "cls") <- paste(cl, collapse = "")
  out
}

auto_cross_asm <- function(con, id) {
  DBI::dbGetQuery(con, "SELECT path, scaffold, sequence, topology, ignore, depth FROM assemblies
                        WHERE ID = ? AND path > 0 ORDER BY path, scaffold", params = list(id))
}

# Which repeat blocks of one contig are copies of each other: blocks sharing a k-mer
# (either strand) get the same family number
auto_repeat_families <- function(seq, circular, start, end, k = AUTO_CHECK$k) {
  d <- toupper(if (circular) paste0(seq, seq) else seq)
  km <- lapply(seq_along(start), function(i) {
    e <- min(end[i], nchar(d))
    if (e - start[i] + 1L < k) return(character(0))
    p <- start[i]:(e - k + 1L)
    w <- substring(d, p, p + k - 1L)
    w <- w[grepl("^[ACGT]+$", w)]
    if (!length(w)) return(character(0))
    unique(pmin(w, as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(w)))))
  })
  fam <- seq_along(start)
  for (g in split(rep(seq_along(km), lengths(km)), unlist(km))) {
    if (length(g) > 1) fam[fam %in% fam[g]] <- min(fam[g])
  }
  match(fam, unique(fam))
}

# Unit length of a tandem repeat block: the smallest shift at which the
# block matches itself; 0 when there is none
auto_repeat_period <- function(x, k = AUTO_CHECK$k) {
  n <- nchar(x)
  for (p in seq_len(max(0L, n - k))) if (substr(x, 1L, n - p) == substr(x, p + 1L, n)) return(p)
  0L
}

# Repeat blocks of each contig as list(c(start, end, family, unit), ...), from the saved checks
auto_cross_repeats <- function(con, id, path, scaffold, seq, circular) {
  if (!DBI::dbExistsTable(con, "auto_checks")) return(rep(list(list()), length(path)))
  chk <- DBI::dbGetQuery(con, "SELECT path, scaffold, repeat_blocks FROM auto_checks WHERE ID = ?", params = list(id))
  s <- chk$repeat_blocks[match(paste(path, scaffold), paste(chk$path, chk$scaffold))]
  f <- auto_rows_fresh(con, id)
  s[paste(path, scaffold) %in% paste(f$path, f$scaffold)[!f$fresh]] <- NA
  lapply(seq_along(s), function(i) {
    if (is.na(s[i]) || !nzchar(s[i])) return(list())
    b <- lapply(strsplit(strsplit(s[i], ";", fixed = TRUE)[[1]], "-", fixed = TRUE), as.integer)
    fam <- auto_repeat_families(seq[i], isTRUE(circular[i]), vapply(b, `[`, 1L, 1L), vapply(b, `[`, 1L, 2L))
    d <- if (isTRUE(circular[i])) paste0(seq[i], seq[i]) else seq[i]
    Map(c, b, fam, vapply(b, function(z) auto_repeat_period(toupper(substr(d, z[1], z[2]))), 1L))
  })
}

# Mean read depth in at most `bins` equal windows along a contig
auto_cross_depth <- function(x, bins = 2000L) {
  d <- if (is.na(x)) numeric(0) else auto_depth_num(x)
  d <- d[!is.na(d)]
  if (length(d) < 2) return(list(depth = NULL, bin = 1L))
  bin <- as.integer(ceiling(length(d) / bins))
  list(depth = as.integer(round(tapply(d, (seq_along(d) - 1L) %/% bin, mean))), bin = bin)
}

auto_cross_pieces <- function(a, method) {
  data.frame(key = paste(a$path, a$scaffold, sep = "."), method = rep_len(method, nrow(a)),
             path = a$path, scaffold = a$scaffold, sequence = a$sequence,
             circular = a$topology == "circular", stringsAsFactors = FALSE)
}

auto_cross_use <- function(s) which(s$status == "ok" & !is.na(s$path))

auto_cross_note_part <- function(n, one, many) {
  if (n > 0L) paste(n, if (n == 1L) one else many)
}

auto_cross_notes <- function(con, id, s) {
  out <- rep(NA_character_, nrow(s))
  blocks <- auto_cross_blocks(con, id)
  if (!nrow(blocks)) return(out)
  asm <- auto_cross_asm(con, id)
  asm <- asm[asm$ignore %in% 0, , drop = FALSE]
  use <- auto_cross_use(s)
  old <- paste(asm$path, asm$scaffold) %in% attr(blocks, "stale")
  use <- use[!s$path[use] %in% asm$path[old]]
  shown <- opts_shown(s$set, s$assembler)
  res_pieces <- function(i) auto_cross_pieces(asm[asm$path == s$path[i], , drop = FALSE], s$set[i])
  for (i in use) {
    cl <- character()
    for (j in setdiff(use, i)) {
      p <- rbind(res_pieces(i), res_pieces(j))
      if (!any(p$method == s$set[i]) || !any(p$method == s$set[j])) next
      d <- auto_cross_diffs(auto_cross_layout(blocks, p), p)
      mine <- function(x) s$set[i] %in% strsplit(x, ", ", fixed = TRUE)[[1]]
      theirs <- function(x) s$set[j] %in% strsplit(x, ", ", fixed = TRUE)[[1]]
      st <- d[d$kind == "stretch", , drop = FALSE]
      ex <- vapply(seq_len(nrow(st)), function(k) mine(st$has[k]) && !theirs(st$has[k]), TRUE)
      ms <- vapply(seq_len(nrow(st)), function(k) theirs(st$has[k]) && !mine(st$has[k]), TRUE)
      parts <- c(auto_cross_note_part(sum(d$kind == "base"), "base pair", "base pairs"),
                 auto_cross_note_part(sum(d$kind == "gap"), "small gap", "small gaps"),
                 if (any(ex)) paste(auto_fmt_bp(sum(st$size[ex])), "extra"),
                 if (any(ms)) paste(auto_fmt_bp(sum(st$size[ms])), "missing"))
      cl <- c(cl, paste0(shown[j], ": ", if (length(parts)) paste(parts, collapse = ", ") else "same"))
    }
    if (length(cl)) out[i] <- paste(cl, collapse = "; ")
  }
  out
}

auto_cross_payload <- function(con, id, shown, guide = NULL, version = 0L, annotated = FALSE) {
  blocks <- auto_cross_blocks(con, id)
  stale <- attr(blocks, "stale")
  if (!nrow(blocks) && !length(stale)) return(NULL)
  asm <- auto_cross_asm(con, id)
  a <- asm[match(paste(shown$path, shown$scaffold), paste(asm$path, asm$scaffold)), , drop = FALSE]
  p <- auto_cross_pieces(a, shown$set)
  keys <- p$key
  old <- paste(p$path, p$scaffold) %in% stale
  if (!length(guide) || !guide %in% keys) guide <- c(keys[!old], keys)[1]
  d <- data.frame(kind = character(0), col1 = integer(0), col2 = integer(0), size = integer(0),
                  has = character(0), lacks = character(0))
  if (!nrow(p)) {
    return(list(version = version, ncol = 0L, cls = "", guide = guide, rows = list(), ribbons = list(), diffs = d))
  }
  lay <- auto_cross_layout(blocks, p, match(guide, keys))
  if (any(!old)) {
    d <- auto_cross_diffs(list(rows = lay$rows[!old, , drop = FALSE], ncol = lay$ncol), p[!old, , drop = FALSE])
  } else {
    attr(d, "cls") <- strrep("0", lay$ncol)
  }
  meth <- unique(p$method)
  o <- DBI::dbGetQuery(con, "SELECT assemble_opts, assembler FROM assemble_opts")
  nm <- stats::setNames(opts_shown(meth, o$assembler[match(meth, o$assemble_opts)]), meth)
  rename <- function(x) vapply(strsplit(x, ", ", fixed = TRUE), function(z) paste(nm[z], collapse = ", "), "")
  d$has <- rename(d$has)
  d$lacks <- rename(d$lacks)
  b <- which(d$kind == "base")
  if (length(b)) {
    ch <- strsplit(lay$rows$aligned, "", fixed = TRUE)
    d$has[b] <- vapply(b, function(k) {
      cols <- d$col1[k]:d$col2[k]
      s <- vapply(meth, function(m) {
        z <- Reduce(function(x, y) ifelse(x == "-", y, x), lapply(ch[p$method == m], `[`, cols))
        z <- paste(z[z != "-"], collapse = "")
        if (nchar(z) > 10L) paste0(substr(z, 1L, 10L), "...") else z
      }, "")
      s <- s[nzchar(s)]
      g <- split(nm[names(s)], factor(s, levels = unique(s)))
      paste(paste0(vapply(g, paste, "", collapse = ", "), ": ", names(g)), collapse = "; ")
    }, "")
  }
  reps <- auto_cross_repeats(con, id, p$path, p$scaffold, p$sequence, p$circular)
  npath <- vapply(p$path, function(x) length(unique(asm$path[asm$path %/% 100 == x %/% 100])), 1L)
  npc <- vapply(p$path, function(x) sum(asm$path == x), 1L)
  lab <- paste0(nm[p$method], ifelse(npath > 1L, paste(" path", p$path), ""),
                ifelse(npc > 1L, paste(" contig", p$scaffold), ""), ifelse(a$ignore %in% 1, " (ignored)", ""))
  r <- lay$rows
  rows <- lapply(seq_len(nrow(p)), function(j) {
    dp <- auto_cross_depth(a$depth[j])
    c(list(key = keys[j], label = lab[j], method = match(p$method[j], meth) - 1L, length = nchar(p$sequence[j]),
           circular = p$circular[j], aligned = r$aligned[j], start = r$start[j], dir = r$dir[j],
           placed = r$placed[j] && !old[j], repeats = reps[[j]], depth = dp$depth, depthBin = dp$bin),
      if (old[j]) list(note = "comparison not available until the sample is run again"))
  })
  if (annotated) rows <- auto_rows_genes(con, id, rows)
  rb <- lay$ribbons
  ribbons <- lapply(seq_len(nrow(rb)), function(k) {
    list(a = match(rb$key_a[k], keys) - 1L, c1a = rb$col1_a[k], c2a = rb$col2_a[k],
         b = match(rb$key_b[k], keys) - 1L, c1b = rb$col1_b[k], c2b = rb$col2_b[k])
  })
  list(version = version, ncol = lay$ncol, cls = attr(d, "cls"), guide = guide, rows = rows,
       ribbons = ribbons, diffs = d)
}
