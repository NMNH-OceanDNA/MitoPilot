# One row per method of a multi-method sample that has a unit: annotation
# numbers for the method's first path, for comparing methods in Annotate
auto_annot_summary <- function(con, id) {
  m <- auto_sample_members(con, id, annotated = TRUE)
  asm <- DBI::dbGetQuery(con, "SELECT path, scaffold FROM assemblies WHERE ID = ? AND path > 0 AND ignore = 0",
                         params = list(id))
  an <- DBI::dbGetQuery(con, "SELECT path, scaffold, annotate_switch, missing, extra, warnings, curate_opts
                              FROM annotate WHERE ID = ?", params = list(id))
  an <- merge(an, asm, by = c("path", "scaffold"))
  ann <- DBI::dbGetQuery(con, "SELECT * FROM annotations WHERE ID = ? AND pos1 > 0", params = list(id))
  split_genes <- function(x) setdiff(trimws(unlist(strsplit(x[!is.na(x)], ";"))), "")
  rows <- lapply(seq_len(nrow(m)), function(i) {
    u <- an[an$path %/% 100 == m$block[i], , drop = FALSE]
    if (!nrow(u)) return(NULL)
    u <- u[u$path == min(u$path), , drop = FALSE]
    u <- u[order(u$scaffold), , drop = FALSE]
    st <- as.character(u$annotate_switch)
    miss <- Reduce(intersect, lapply(u$missing, split_genes))
    extra <- unique(unlist(lapply(u$extra, split_genes)))
    stops <- lapply(seq_len(nrow(u)), function(k) auto_unit_stops(con, id, u[k, ], ann))
    n <- vapply(stops, function(z) z$n, NA_integer_)
    cnt <- lapply(seq_len(nrow(u)), function(k) {
      a <- ann[ann$path == u$path[k] & ann$scaffold == u$scaffold[k] & !grepl("_DELETED_", ann$gene), , drop = FALSE]
      a$contig <- rep(u$scaffold[k], nrow(a))
      count_feature_types(a)
    })
    cs <- Reduce(`+`, cnt)
    data.frame(
      set = m$set[i], path = u$path[1], scaffold = u$scaffold[1],
      status = if (any(st == "3")) "failed" else if (any(st %in% c("0", "1", "4"))) "waiting" else "done",
      pcg = as.integer(cs[["PCG"]]), trna = as.integer(cs[["tRNA"]]), rrna = as.integer(cs[["rRNA"]]),
      missing = paste(miss, collapse = ";"), extra = paste(extra, collapse = ";"),
      n_missing = length(miss), n_extra = length(extra),
      n_stops = if (all(is.na(n))) NA_integer_ else sum(n, na.rm = TRUE),
      stop_genes = paste(unique(unlist(lapply(stops, `[[`, "genes"))), collapse = ", "),
      n_warn = as.integer(sum(u$warnings, na.rm = TRUE)),
      stringsAsFactors = FALSE
    )
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    return(data.frame(set = character(), path = integer(), scaffold = integer(), status = character(),
                      pcg = integer(), trna = integer(), rrna = integer(), missing = character(),
                      extra = character(), n_missing = integer(), n_extra = integer(), n_stops = integer(),
                      stop_genes = character(), n_warn = integer(), stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

# Internal stops of one unit, by the rule of internal_stop_records(), with
# joined genes (user join group or curation intron rule) judged on the spliced protein
auto_unit_stops <- function(con, id, u, ann) {
  a <- auto_unit_spliced(con, id, u, ann)
  if (is.null(a)) return(list(n = NA_integer_, genes = character(), keys = character()))
  n <- ifelse(is.na(a$translation), 0L, stringr::str_count(a$translation, "\\*"))
  bad <- n > 0
  for (k in attr(a, "spliced")) bad[k] <- bad[k[1]]
  # keys (gene, pos1) of the rows with a stop: every part of a joined copy, no other copy
  list(n = sum(n), genes = unique(a$gene[n > 0]), keys = paste(a$gene, a$pos1)[bad])
}

# Parsed curation params of an option set, NULL when unreadable
auto_curate_params <- function(con, curate_opts) {
  tryCatch(jsonlite::fromJSON(DBI::dbGetQuery(con, "SELECT params FROM curate_opts WHERE curate_opts = ?",
                                              params = list(curate_opts %|NA|% "default"))$params),
           error = function(e) NULL)
}

# Rows of one unit that form one joined copy: JOIN group, else the curation intron rule (PCGs only)
auto_join_sets <- function(a, params) {
  grp <- join_group_id(a$notes)
  sets <- if (any(!is.na(grp))) split(seq_len(nrow(a)), paste(a$gene, grp)) else list()
  sets <- sets[!grepl(" NA$", names(sets))]
  for (g in unique(a$gene[is.na(grp) & a$type %in% "PCG"])) {
    k <- which(a$gene == g & is.na(grp))
    on <- params$rules[[g]]$intron %||% params$default_rules$PCG$intron %||% FALSE
    if (length(k) > 1 && isTRUE(on)) sets[[paste0("intron ", g)]] <- k
  }
  Filter(function(k) length(k) > 1, sets)
}

# PCG rows of one unit, a joined copy's spliced translation on its first part (other parts NA);
# attr "spliced": the row sets spliced. NULL when the unit has no translations
auto_unit_spliced <- function(con, id, u, ann) {
  a <- ann[ann$path == u$path & ann$scaffold == u$scaffold & ann$type == "PCG" & !grepl("_DELETED_", ann$gene), ,
           drop = FALSE]
  a <- a[!is.na(a$gene), , drop = FALSE]
  if (!nrow(a) || all(is.na(a$translation))) return(NULL)
  sets <- auto_join_sets(a, auto_curate_params(con, u$curate_opts))
  spliced <- list()
  if (length(sets)) {
    seq <- get_assembly(id, u$path, u$scaffold, con)
    gcode <- Biostrings::getGeneticCode(as.character(DBI::dbGetQuery(
      con, "SELECT genetic_code FROM samples WHERE ID = ?", params = list(id))$genetic_code))
    for (k in sets) {
      ex <- a[k, , drop = FALSE]
      if (length(unique(ex$direction)) != 1L || !all(ex$direction %in% c("+", "-"))) next
      a$translation[k[1]] <- suppressWarnings(splice_join_cds(ex, seq, gcode)$translation)
      a$translation[k[-1]] <- NA
      spliced[[length(spliced) + 1L]] <- k
    }
  }
  attr(a, "spliced") <- spliced
  a
}

# Gene lane of one contig in viewer columns: list(a, b, name, type, bad, len, dir) per
# stretch, dir the arrow direction on screen; a gene broken by the viewer's column
# order (origin or display cut) gives two
auto_gene_lane <- function(ann, col_of, len, bad = logical(nrow(ann))) {
  out <- list()
  for (i in seq_len(nrow(ann))) {
    pos <- if (ann$pos1[i] <= ann$pos2[i]) ann$pos1[i]:ann$pos2[i] else c(ann$pos1[i]:len, seq_len(ann$pos2[i]))
    cc <- col_of(pos)
    cc <- cc[!is.na(cc)]
    d <- diff(cc)
    s <- sign(stats::median(d))
    brk <- which(sign(d) != s)
    fwd <- (ann$direction[i] %in% "-") == (s %in% -1)
    for (z in split(cc, findInterval(seq_along(cc), brk + 1L))) {
      out[[length(out) + 1L]] <- list(a = min(z), b = max(z), name = ann$gene[i], type = ann$type[i],
                                      bad = isTRUE(bad[i]), len = length(pos), dir = if (fwd) "+" else "-")
    }
  }
  out
}

# Contig position -> column of one viewer payload row (same rule as crossview.js colOf)
auto_row_col_of <- function(row) {
  cols <- which(strsplit(row$aligned, "", fixed = TRUE)[[1]] != "-")
  function(p) cols[(row$dir * (p - row$start)) %% row$length + 1L]
}

# Annotated mode: each lined-up contig row of a viewer payload gets its gene lane
auto_rows_genes <- function(con, id, rows) {
  ann <- DBI::dbGetQuery(con, "SELECT * FROM annotations WHERE ID = ? AND pos1 > 0", params = list(id))
  an <- DBI::dbGetQuery(con, "SELECT path, scaffold, curate_opts FROM annotate WHERE ID = ?", params = list(id))
  lapply(rows, function(r) {
    u <- an[paste(an$path, an$scaffold, sep = ".") == r$key, , drop = FALSE]
    if (!is.null(r$note) || isFALSE(r$placed) || nrow(u) != 1) return(r)
    a <- ann[ann$path == u$path & ann$scaffold == u$scaffold & ann$type %in% c("PCG", "rRNA", "tRNA") &
               !grepl("_DELETED_", ann$gene), , drop = FALSE]
    bad <- paste(a$gene, a$pos1) %in% auto_unit_stops(con, id, u, ann)$keys
    g <- auto_gene_lane(a, auto_row_col_of(r), r$length, bad)
    if (length(g)) r$genes <- g
    r
  })
}

# Side-by-side gene table of a multi-method sample: one row per gene, one cell per set.
# ann: annotation rows of the done units with a `set` column; sets: column order;
# joins: curation params per set (intron rule); done: sets whose annotation finished (others read
# "not annotated", or "annotation failed" when in failed, and are left out of the comparison).
# Gene names match whatever their case.
auto_gene_table <- function(ann, sets, joins = NULL, done = unique(ann$set), failed = character()) {
  ann <- ann[ann$type %in% c("PCG", "rRNA", "tRNA") & !is.na(ann$gene) & !grepl("_DELETED_", ann$gene), , drop = FALSE]
  ann <- ann[order(match(ann$set, sets), ann$scaffold, ann$pos1), , drop = FALSE]
  nz <- function(x) ifelse(is.na(x), "", as.character(x))
  len <- if (is.null(ann$length)) rep(NA_integer_, nrow(ann)) else ann$length
  ann$length <- as.integer(ifelse(is.na(len), abs(ann$pos2 - ann$pos1) + 1L, len))
  # one entry per copy: its rows in gene order
  copies <- list()
  key <- paste(ann$set, ann$path, ann$scaffold)
  for (k in split(seq_len(nrow(ann)), factor(key, unique(key)))) {
    a <- ann[k, , drop = FALSE]
    js <- auto_join_sets(a, joins[[a$set[1]]])
    single <- setdiff(seq_len(nrow(a)), unlist(js))
    for (z in c(js, as.list(single))) {
      z <- z[order(a$pos1[z])]
      if (a$direction[z[1]] %in% "-") z <- rev(z)
      copies[[length(copies) + 1L]] <- a[z, , drop = FALSE]
    }
  }
  cp <- data.frame(
    set = vapply(copies, function(x) x$set[1], ""),
    gene = vapply(copies, function(x) x$gene[1], ""),
    type = vapply(copies, function(x) x$type[1], ""),
    first = vapply(copies, function(x) min(match(paste(x$set, x$scaffold, x$pos1), paste(ann$set, ann$scaffold, ann$pos1))), 1L),
    parts = vapply(copies, nrow, 1L),
    len = vapply(copies, function(x) sum(x$length), 1L),
    stop = vapply(copies, function(x) any(grepl("*", x$translation, fixed = TRUE)), NA),
    warn = vapply(copies, function(x) {
      w <- trimws(unlist(strsplit(nz(x$warnings), ";")))
      w <- w[w != ""]
      if (!length(w)) "" else if (nchar(w[1]) > 30) paste0(substr(w[1], 1, 27), "...") else w[1]
    }, ""),
    stringsAsFactors = FALSE
  )
  cp$sig <- paste(cp$parts, cp$len, vapply(copies, function(x) {
    paste(nz(x$direction[1]), nz(x$start_codon[1]), nz(x$stop_codon[nrow(x)]))
  }, ""))
  cp$tag <- ifelse(cp$stop, "internal stop", cp$warn)
  cp$gene <- cp$gene[match(tolower(cp$gene), tolower(cp$gene))]
  done <- sets[sets %in% done]
  genes <- unique(cp$gene[order(match(cp$set, sets), cp$first)])
  rows <- lapply(genes, function(g) {
    i <- which(cp$gene == g)
    sig <- vapply(done, function(s) paste(sort(cp$sig[i][cp$set[i] == s]), collapse = ";"), "")
    differs <- length(unique(sig)) > 1 || any(cp$tag[i] != "")
    out <- list(gene = g, type = cp$type[i[1]], differs = differs)
    for (s in sets) {
      k <- i[cp$set[i] == s]
      k <- k[order(cp$len[k])]
      txt <- if (s %in% failed) "annotation failed" else if (!s %in% done) "not annotated"
             else if (!length(k)) "not found"
             else if (length(k) > 1) paste0(length(k), " copies: ", paste(cp$len[k], collapse = ", "), " bp")
             else paste0(cp$len[k], " bp", if (cp$parts[k] > 1) paste0(", ", cp$parts[k], " parts"))
      tag <- c(if (any(cp$stop[k])) "internal stop", cp$warn[k][cp$warn[k] != ""])[1]
      out[[s]] <- if (is.na(tag %||% NA)) txt else paste0(txt, "; ", tag)
      out[[paste0(s, "__cls")]] <- if (!s %in% done) "" else if (!length(k)) "miss" else if (any(cp$stop[k])) "bad"
                                   else if (differs) "diff" else ""
    }
    d <- do.call(rbind, lapply(i, function(k) {
      x <- copies[[k]]
      data.frame(set = x$set, copy = sum(cp$set[i] == cp$set[k] & cp$first[i] <= cp$first[k]), part = seq_len(nrow(x)),
                 pos1 = x$pos1, pos2 = x$pos2, length = x$length, direction = x$direction,
                 start_codon = nz(x$start_codon), stop_codon = nz(x$stop_codon), warnings = nz(x$warnings),
                 translation = x$translation, path = x$path, scaffold = x$scaffold, stringsAsFactors = FALSE)
    }))
    d <- d[order(match(d$set, sets), d$copy, d$part), , drop = FALSE]
    rownames(d) <- NULL
    out <- as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
    out$detail <- list(d)
    out
  })
  if (!length(rows)) {
    out <- data.frame(gene = character(), type = character(), differs = logical())
    for (s in sets) out[[s]] <- out[[paste0(s, "__cls")]] <- character()
    out$detail <- list()
    return(out)
  }
  do.call(rbind, rows)
}

# auto_gene_table() of a sample from the database: each done set's shown path, all its kept contigs,
# with joined copies' spliced translations
auto_gene_table_data <- function(con, id, s) {
  ann <- DBI::dbGetQuery(con, "SELECT * FROM annotations WHERE ID = ? AND pos1 > 0", params = list(id))
  an <- DBI::dbGetQuery(con, "SELECT a.path, a.scaffold, a.curate_opts FROM annotate a JOIN assemblies s
                              ON s.ID = a.ID AND s.path = a.path AND s.scaffold = a.scaffold
                              WHERE a.ID = ? AND s.ignore = 0", params = list(id))
  done <- which(s$annot_status %in% "done")
  rows <- list()
  joins <- list()
  for (i in done) {
    u <- an[an$path == s$path[i], , drop = FALSE]
    if (!nrow(u)) next
    joins[[s$set[i]]] <- auto_curate_params(con, u$curate_opts[1])
    for (k in seq_len(nrow(u))) {
      a <- ann[ann$path == u$path[k] & ann$scaffold == u$scaffold[k], , drop = FALSE]
      sp <- auto_unit_spliced(con, id, u[k, ], ann)
      if (!is.null(sp)) {
        m <- match(paste(a$gene, a$pos1), paste(sp$gene, sp$pos1))
        a$translation[!is.na(m)] <- sp$translation[m[!is.na(m)]]
      }
      a$set <- rep(s$set[i], nrow(a))
      rows[[length(rows) + 1L]] <- a
    }
  }
  ann <- do.call(rbind, c(list(cbind(ann[0, ], set = character())), rows))
  auto_gene_table(ann, s$set, joins, done = s$set[done], failed = s$set[s$annot_status %in% "failed"])
}

# Sequences for the gene alignment of one auto_gene_table() row: one per method copy (PCG: its
# stored translation, spliced for a joined copy; rRNA: cut from the contig), the references, the shown
# names of done methods without the gene (absent) and of copies that gave no sequence (skipped).
# shown: display names of the done sets, named by set
auto_gene_seqs <- function(con, id, gene, type, detail, shown = NULL) {
  if (!type %in% c("PCG", "rRNA")) stop("Alignments cover only PCGs and rRNAs")
  if (is.null(shown)) shown <- stats::setNames(unique(detail$set), unique(detail$set))
  rh <- DBI::dbGetQuery(con, "SELECT path, scaffold, pos1, refHits FROM annotations
                              WHERE ID = ? AND lower(gene) = lower(?)", params = list(id, gene))
  key <- paste(detail$set, detail$copy)
  methods <- character()
  skipped <- character()
  gb <- character()
  hits <- list()
  for (k in unique(key)) {
    d <- detail[key == k, , drop = FALSE]
    d <- d[order(d$pos1, decreasing = d$direction[1] %in% "-"), , drop = FALSE]
    nm <- paste0(shown[[d$set[1]]], if (d$copy[1] > 1) paste(" copy", d$copy[1]))
    m <- match(paste(d$path, d$scaffold, d$pos1), paste(rh$path, rh$scaffold, rh$pos1))
    h <- rh$refHits[m]
    h <- h[!is.na(h) & nzchar(h) & h != "[]"][1]
    h <- if (is.na(h)) NULL else tryCatch(json_parse(h, TRUE), error = function(e) NULL)
    if (is.data.frame(h) && nrow(h) && "target" %in% names(h)) {
      hits[[length(hits) + 1L]] <- data.frame(name = h$Taxon %||% h$acc %||% paste("reference", seq_len(nrow(h))),
                                              target = h$target, similarity = h$similarity %||% NA_real_)
    }
    sq <- if (type == "PCG") {
      d$translation[!is.na(d$translation) & nzchar(d$translation)][1]
    } else {
      tryCatch({
        asm <- get_assembly(id, d$path[1], d$scaffold[1], con)
        paste(vapply(seq_len(nrow(d)), function(i) as.character(feature_nt(asm, d$pos1[i], d$pos2[i], d$direction[i])), ""),
              collapse = "")
      }, error = function(e) NA_character_)
    }
    if (is.na(sq) || !nzchar(sq)) {
      skipped <- c(skipped, nm)
      next
    }
    methods[[nm]] <- sq
    if (type == "PCG") next
    acc <- resolve_unit_blast_ref(con, id, d$path[1], d$scaffold[1])
    if (is.na(acc) || paste(acc, "(GenBank ref)") %in% names(gb)) next
    r <- DBI::dbGetQuery(con, "SELECT pos1, pos2, direction FROM blast_ref_annotations
                               WHERE accession = ? AND type = 'rRNA' AND lower(gene) = lower(?)", params = list(acc, gene))
    rs <- DBI::dbGetQuery(con, "SELECT sequence FROM blast_ref_sequences WHERE accession = ?", params = list(acc))$sequence
    if (!nrow(r) || !length(rs)) next
    gb[[paste(acc, "(GenBank ref)")]] <- as.character(feature_nt(Biostrings::DNAString(rs[1]), r$pos1[1], r$pos2[1],
                                                                 r$direction[1]))
  }
  h <- do.call(rbind, c(list(data.frame(name = character(), target = character(), similarity = numeric())), hits))
  if (type == "PCG") h <- h[order(-h$similarity), , drop = FALSE]
  refs <- c(gb, stats::setNames(h$target, h$name))
  refs <- refs[!duplicated(unname(refs))]
  if (type == "PCG") refs <- utils::head(refs, 5)
  list(methods = methods, refs = refs, kind = if (type == "PCG") "protein" else "nucleotide",
       absent = unname(shown[!names(shown) %in% detail$set]), skipped = skipped)
}

# Cache key of a gene alignment: sample, gene, and where its copies sit
auto_ga_key <- function(id, gene, det) {
  paste(id, gene, paste(det$path, det$scaffold, det$pos1, det$pos2, collapse = ";"))
}

# Gene alignment: references aligned first, the method rows added by profile alignment.
# n_diff: columns where the method rows are not all equal (references ignored), NA with one
# method; diffs: runs of such columns with a label; marker: X at those columns
auto_gene_align <- function(seqs) {
  cls <- if (identical(seqs$kind, "nucleotide")) Biostrings::DNAStringSet else Biostrings::AAStringSet
  al <- function(x) if (length(x) > 1) DECIPHER::AlignSeqs(cls(x), verbose = FALSE) else cls(x)
  aln <- al(seqs$methods)
  if (length(seqs$refs)) aln <- DECIPHER::AlignProfiles(aln, al(seqs$refs))
  nm <- length(seqs$methods)
  mm <- as.matrix(aln)[seq_len(nm), , drop = FALSE]
  d <- if (nm > 1) apply(mm, 2, function(x) length(unique(x)) > 1) else logical(ncol(mm))
  r <- rle(d)
  to <- cumsum(r$lengths)
  from <- (to - r$lengths + 1L)[r$values]
  to <- to[r$values]
  lab <- vapply(seq_along(from), function(i) {
    if (from[i] == to[i]) paste0(from[i], ": ", paste(mm[, from[i]], collapse = " / ")) else paste0(from[i], "-", to[i])
  }, "")
  list(aln = aln, n_diff = if (nm > 1) sum(d) else NA_integer_,
       diffs = data.frame(from = as.integer(from), to = as.integer(to), label = lab, stringsAsFactors = FALSE),
       marker = paste(ifelse(d, "X", "-"), collapse = ""))
}
