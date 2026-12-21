# Multi-method results lined up on one GenBank reference, for the compare window.
# Saved pairwise alignments (blast_ref_alignment) are merged on reference positions;
# the payload is drawn by crossview.js.

# One saved alignment as reference-anchored pieces. L is the reference length.
auto_ref_unit <- function(aln, L) {
  s <- strsplit(toupper(aln$aligned_sample), "", fixed = TRUE)[[1]]
  r <- strsplit(toupper(aln$aligned_ref), "", fixed = TRUE)[[1]]
  isref <- r != "-"
  k <- cumsum(isref)
  rot <- as.integer(aln$rotation)
  pos <- ((rot + pmax(k, 1L) - 1L) %% L) + 1L
  pos[k == 0L] <- ((rot - 1L) %% L) + 1L
  has <- s != "-"
  j <- cumsum(has)
  n <- sum(has)
  covered <- j >= 1L & (j < n | has)
  ins <- which(!isref & has)
  key <- ins + ifelse(k[ins] == 0L, length(s), 0L)
  list(s = s, r = r, isref = isref, pos = pos, j = j, n = n, covered = covered, ins = ins,
       ins_rank = if (length(ins)) stats::ave(key, pos[ins], FUN = rank) else integer(0),
       minus = identical(aln$strand, "-"), srot = as.integer(aln$sample_rotation %|NA|% 0L))
}

#' Viewer payload: the shown contigs lined up on GenBank reference `acc`
#' @param shown data frame set, path, scaffold (as for auto_cross_payload)
#' @noRd
auto_ref_payload <- function(con, id, shown, acc, version = 0L, annotated = FALSE) {
  empty <- list(version = version, ncol = 0L, cls = "", guide = "ref", rows = list(), ribbons = list(), genes = list())
  ref <- DBI::dbGetQuery(con, "SELECT sequence FROM blast_ref_sequences WHERE accession = ?", params = list(acc))$sequence
  if (!nrow(shown) || !length(ref) || is.na(ref[1])) return(empty)
  ref <- strsplit(toupper(ref[1]), "", fixed = TRUE)[[1]]
  L <- length(ref)
  asm <- auto_cross_asm(con, id)
  a <- asm[match(paste(shown$path, shown$scaffold), paste(asm$path, asm$scaffold)), , drop = FALSE]
  aln <- DBI::dbGetQuery(con, "SELECT * FROM blast_ref_alignment WHERE ID = ? AND accession = ?", params = list(id, acc))
  units <- lapply(seq_len(nrow(a)), function(i) {
    x <- aln[aln$path == a$path[i] & aln$scaffold == a$scaffold[i], , drop = FALSE]
    if (nrow(x) == 1 && isTRUE(x$ref_length == L)) auto_ref_unit(x, L)
  })
  inslen <- integer(L)
  for (u in units) if (length(u$ins)) {
    m <- tapply(u$ins_rank, u$pos[u$ins], max)
    p <- as.integer(names(m))
    inslen[p] <- pmax(inslen[p], as.integer(m))
  }
  colref <- seq_len(L) + c(0L, cumsum(inslen)[-L])
  ncol <- L + sum(inslen)
  so <- DBI::dbGetQuery(con, "SELECT assemble_opts, assembler FROM assemble_opts")
  meth <- unique(shown$set)
  nm <- stats::setNames(opts_shown(meth, so$assembler[match(meth, so$assemble_opts)]), meth)
  npath <- vapply(a$path, function(x) length(unique(asm$path[asm$path %/% 100 == x %/% 100])), 1L)
  npc <- vapply(a$path, function(x) sum(asm$path == x), 1L)
  lab <- paste0(nm[shown$set], ifelse(npath > 1L, paste(" path", a$path %% 100), ""),
                ifelse(npc > 1L, paste(" contig", a$scaffold), ""), ifelse(a$ignore %in% 1, " (ignored)", ""))
  reps <- auto_cross_repeats(con, id, a$path, a$scaffold, a$sequence, a$topology == "circular")
  hit <- if (DBI::dbExistsTable(con, "blast_ref_candidates")) {
    DBI::dbGetQuery(con, "SELECT path, scaffold, pident, qcovs FROM blast_ref_candidates WHERE ID = ? AND accession = ?",
                    params = list(id, acc))
  } else {
    data.frame(path = integer(0), scaffold = integer(0), pident = numeric(0), qcovs = numeric(0))
  }
  hit <- hit[match(paste(a$path, a$scaffold), paste(hit$path, hit$scaffold)), , drop = FALSE]
  org <- if (DBI::dbExistsTable(con, "blast_ref_candidates")) {
    DBI::dbGetQuery(con, "SELECT species FROM blast_ref_candidates WHERE accession = ? LIMIT 1", params = list(acc))$species
  }
  org <- sub(" (voucher|isolate|strain|mitochondri).*|,.*", "", org)
  stat <- ifelse(is.na(hit$pident), NA, paste0(hit$pident, "% ident, ", hit$qcovs, "% cov"))
  ref_row <- rep("-", ncol); ref_row[colref] <- ref
  ref_st <- rep("5", ncol); ref_st[colref] <- "0"
  base <- c("A", "C", "G", "T")
  rows <- c(list(list(
    key = "ref", label = acc, url = paste0("https://www.ncbi.nlm.nih.gov/nuccore/", acc), method = 0L, length = L, circular = FALSE, wrap = TRUE,
    aligned = paste(ref_row, collapse = ""), states = paste(ref_st, collapse = ""), start = 1L, dir = 1L, placed = TRUE,
    sub = if (length(org) && !is.na(org[1]) && nzchar(org[1])) org[1]
  )), lapply(seq_len(nrow(a)), function(i) {
    u <- units[[i]]
    dp <- auto_cross_depth(a$depth[i])
    out <- list(key = paste(a$path[i], a$scaffold[i], sep = "."), label = lab[i], method = match(shown$set[i], meth),
                length = nchar(a$sequence[i]), circular = a$topology[i] == "circular", wrap = TRUE,
                depth = dp$depth, depthBin = dp$bin, repeats = reps[[i]])
    if (!is.na(stat[i])) out$sub <- stat[i]
    if (is.null(u)) {
      return(c(out, list(aligned = strrep("-", ncol), states = strrep("5", ncol), start = 1L, dir = 1L, placed = FALSE,
                         note = "no alignment to this reference")))
    }
    ch <- rep("-", ncol); st <- rep("5", ncol); jj <- rep(NA_integer_, ncol)
    rc <- which(u$isref)
    cols <- colref[u$pos[rc]]
    ch[cols] <- u$s[rc]; jj[cols] <- u$j[rc]
    st[cols] <- ifelse(!u$covered[rc], "5", ifelse(
      u$s[rc] == "-", "3", ifelse(u$s[rc] != u$r[rc] & u$s[rc] %in% base & u$r[rc] %in% base, "1", "0")
    ))
    if (length(u$ins)) {
      cols <- colref[u$pos[u$ins]] + as.integer(u$ins_rank)
      ch[cols] <- u$s[u$ins]; st[cols] <- "4"; jj[cols] <- u$j[u$ins]
    }
    j0 <- jj[which(ch != "-")[1]]
    start <- if (u$minus) ((u$srot + u$n - j0) %% u$n) + 1L else ((u$srot + j0 - 1L) %% u$n) + 1L
    c(out, list(aligned = paste(ch, collapse = ""), states = paste(st, collapse = ""),
                start = as.integer(start), dir = if (u$minus) -1L else 1L, placed = TRUE))
  }))
  if (annotated) rows <- auto_rows_genes(con, id, rows)
  g <- DBI::dbGetQuery(con, "SELECT gene, type, pos1, pos2, direction FROM blast_ref_annotations WHERE accession = ?",
                       params = list(acc))
  g <- g[!is.na(g$pos1) & !is.na(g$pos2) & g$pos1 > 0, , drop = FALSE]
  genes <- lapply(seq_len(nrow(g)), function(i) {
    list(gene = g$gene[i], type = g$type[i], pos1 = as.integer(g$pos1[i]), pos2 = as.integer(g$pos2[i]), dir = g$direction[i])
  })
  list(version = version, ncol = ncol, cls = strrep("0", ncol), guide = "ref", rows = rows, ribbons = list(), genes = genes)
}

# GenBank references the shown contigs have saved alignments to, most contigs first
auto_ref_refs <- function(con, id, shown, first = NA) {
  if (!nrow(shown) || !DBI::dbExistsTable(con, "blast_ref_alignment")) return(NULL)
  a <- DBI::dbGetQuery(con, "SELECT path, scaffold, accession FROM blast_ref_alignment WHERE ID = ?", params = list(id))
  a <- a[paste(a$path, a$scaffold) %in% paste(shown$path, shown$scaffold), , drop = FALSE]
  if (!nrow(a)) return(NULL)
  n <- table(a$accession)
  n <- n[order(-as.integer(n), names(n) != (first %|NA|% ""), names(n))]
  sp <- if (DBI::dbExistsTable(con, "blast_ref_candidates")) {
    DBI::dbGetQuery(con, "SELECT accession, species FROM blast_ref_candidates WHERE ID = ?", params = list(id))
  }
  species <- sp$species[match(names(n), sp$accession)]
  stats::setNames(names(n), sprintf("%s%s | %d of %d contigs aligned", ifelse(is.na(species), "", paste0(species, " ")),
                                    paste0("(", names(n), ")"), as.integer(n), nrow(shown)))
}
