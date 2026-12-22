auto_members_parse <- function(x) {
  if (length(x) != 1L || is.na(x) || !nzchar(x)) {
    return(data.frame(block = integer(0), set = character(0)))
  }
  p <- strsplit(strsplit(x, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
  data.frame(block = as.integer(vapply(p, `[`, "", 1)),
             set = vapply(p, `[`, "", 2))
}

auto_members_format <- function(df) {
  if (!nrow(df)) return("")
  paste0(df$block, "=", df$set, collapse = ";")
}

auto_members_set <- function(old, sets, next_block) {
  m <- auto_members_parse(old)
  m <- m[m$set %in% sets, , drop = FALSE]
  new <- setdiff(sets, m$set)
  m <- rbind(m, data.frame(block = as.integer(next_block) + seq_along(new) - 1L,
                           set = new))
  m <- m[order(m$block), , drop = FALSE]
  list(members = auto_members_format(m),
       next_block = as.integer(next_block) + length(new))
}

auto_sets_containing <- function(con, set) {
  o <- DBI::dbGetQuery(con, "SELECT assemble_opts, auto_members FROM assemble_opts WHERE assembler = 'Auto'")
  o$assemble_opts[vapply(o$auto_members, function(x) any(auto_members_parse(x)$set %in% set),
                         logical(1))]
}

auto_samples_using <- function(con, set) {
  a <- DBI::dbGetQuery(con, "SELECT ID, assemble_opts, auto_set FROM assemble")
  a$ID[a$assemble_opts %in% set | a$auto_set %in% c(set, auto_sets_containing(con, set))]
}

# Of ids, the Auto samples whose current set is `set` (saving it again reruns them as Auto)
auto_rerun_ids <- function(con, ids, set) {
  a <- DBI::dbGetQuery(con, "SELECT ID, assemble_opts, auto_set FROM assemble")
  a$ID[a$ID %in% ids & !is.na(a$auto_set) & a$assemble_opts %in% set]
}

# txn = FALSE: caller holds the transaction
auto_txn <- function(con, txn, code) if (txn) DBI::dbWithTransaction(con, code) else code

# ids get `set`, unless it is their current Auto set or pick; rerun ids go back to their Auto set.
# Both: pick cleared, ready to run. detach: ids leave their Auto set and lose its candidates.
auto_assign <- function(con, ids, set, rerun = character(0), detach = FALSE, txn = TRUE) {
  back <- if (detach) character(0) else auto_rerun_ids(con, ids, set)
  ids <- setdiff(ids, back)
  rerun <- c(rerun, back)
  auto_txn(con, txn, {
    for (id in ids) {
      DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = ? WHERE ID = ?", params = list(set, id))
      if (detach) {
        DBI::dbExecute(con, "UPDATE assemble SET auto_set = NULL, auto_pick = NULL, assemble_switch = 1 WHERE ID = ?",
                       params = list(id))
        DBI::dbExecute(con, "DELETE FROM auto_candidates WHERE ID = ?", params = list(id))
      }
    }
    for (id in rerun) {
      DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = COALESCE(auto_set, assemble_opts) WHERE ID = ?",
                     params = list(id))
    }
    for (id in c(if (!detach) ids, rerun)) {
      DBI::dbExecute(con, paste(
        "UPDATE assemble SET auto_pick = NULL, assemble_switch = 1, auto_set =",
        "(SELECT o.assemble_opts FROM assemble_opts o WHERE o.assembler = 'Auto'",
        "AND o.assemble_opts = assemble.assemble_opts) WHERE ID = ?"
      ), params = list(id))
      DBI::dbExecute(con, paste(
        "DELETE FROM auto_candidates WHERE ID = ?",
        "AND ID IN (SELECT ID FROM assemble WHERE auto_set IS NULL)"
      ), params = list(id))
    }
  })
}

# Upserts member rows, then the Auto row, in one transaction
auto_tabs_save <- function(con, auto_row, member_rows, txn = TRUE) {
  up <- function(r) {
    r <- as.list(r)
    n <- DBI::dbExecute(con, paste0("UPDATE assemble_opts SET ", paste0(names(r), " = ?", collapse = ", "),
                                    " WHERE assemble_opts = ?"), params = unname(c(r, r["assemble_opts"])))
    if (!n) {
      DBI::dbExecute(con, paste0("INSERT INTO assemble_opts (", paste(names(r), collapse = ", "),
                                 ") VALUES (", paste(rep("?", length(r)), collapse = ", "), ")"),
                     params = unname(r))
    }
  }
  auto_txn(con, txn, {
    for (i in seq_len(NROW(member_rows))) up(member_rows[i, , drop = FALSE])
    if (!is.null(auto_row)) up(auto_row[1, , drop = FALSE])
  })
  invisible()
}

# One Save: set rows and sample assignment in one transaction
opts_save_write <- function(con, plan, ids, rerun, detach) {
  DBI::dbWithTransaction(con, {
    auto_tabs_save(con, plan$auto, plan$rows, txn = FALSE)
    auto_assign(con, ids, plan$target, rerun = rerun, detach = detach, txn = FALSE)
  })
  invisible()
}

# Picked samples among ids; waiting = TRUE also counts unpicked ones with candidate rows
auto_picked_count <- function(con, ids, waiting = FALSE) {
  q <- "SELECT ID FROM assemble WHERE auto_pick IS NOT NULL"
  if (waiting) {
    q <- paste(q, "OR (auto_set IS NOT NULL AND assemble_opts = auto_set",
               "AND ID IN (SELECT ID FROM auto_candidates))")
  }
  sum(DBI::dbGetQuery(con, q)$ID %in% ids)
}

auto_picked_msg <- function(n) {
  paste0(mp_n(n, "sample"), " already picked from a multi-method run will run as multi-method again, ",
         "and changes made to the picked result will be lost.")
}

auto_has_cols <- function(con) {
  all(c("auto_set", "auto_pick") %in% DBI::dbListFields(con, "assemble"))
}

# Path number users see: a multi-method sample's paths are numbered within their method
shown_path <- function(path, auto_set) ifelse(is.na(rep_len(auto_set, length(path))), path, path %% 100)

# shown_path() for export units, looking up each sample's multi-method set
unit_path_shown <- function(con, ID, path) {
  a <- if (auto_has_cols(con)) DBI::dbGetQuery(con, "SELECT ID, auto_set FROM assemble") else data.frame(ID = character(0), auto_set = character(0))
  shown_path(path, a$auto_set[match(ID, a$ID)])
}

# What users read for a path: its shown number, or "scaffold" / "consensus" for the
# sequence built in MitoPilot (stored as path 0)
unit_path_label <- function(con, ID, path) {
  out <- unit_path_shown(con, ID, path)
  zero <- path %in% 0
  if (!any(zero)) return(out)
  a <- DBI::dbGetQuery(con, "SELECT ID, path FROM assemblies WHERE path > 0")
  a <- a[a$ID %in% ID[zero], , drop = FALSE]
  joined <- redo_join_eligible_ids(unique(ID[zero]), a)
  out[zero] <- ifelse(ID[zero] %in% joined, "scaffold", "consensus")
  out
}

# "path 1 contig 2", or "scaffold" / "consensus"
unit_words <- function(con, ID, path, scaffold) {
  p <- unit_path_label(con, ID, path)
  ifelse(path %in% 0, p, paste("path", p, "contig", scaffold))
}

# Copy for a table on screen: Path # sorts on the number shown, not the stored key,
# and reads .path_label. Files keep the number.
screen_paths <- function(con, d) {
  d$.path_label <- unit_path_label(con, d$ID, d$path)
  d$path <- d$path_shown
  d
}

# Of ids, the samples still on their Auto set with no pick
auto_unpicked <- function(con, ids) {
  if (!auto_has_cols(con) || !length(ids)) return(character(0))
  a <- DBI::dbGetQuery(con, "SELECT ID FROM assemble WHERE auto_set IS NOT NULL AND auto_pick IS NULL")
  ids[ids %in% a$ID]
}

# A method's contigs and paths: its non-ignored rows
auto_live <- function(r) if (is.null(r$ignore)) r else r[r$ignore %in% 0, , drop = FALSE]

# One row per method of the sample: can its result go to annotation (one path, one contig), and why not
auto_can_keep <- function(con, id) {
  m <- auto_sample_members(con, id)
  ok <- DBI::dbGetQuery(con, "SELECT block, assemble_opts FROM auto_candidates WHERE ID = ? AND status = 'ok'",
                        params = list(id))
  asm <- DBI::dbGetQuery(con, "SELECT path, ignore FROM assemblies WHERE ID = ? AND path > 0", params = list(id))
  reason <- vapply(seq_len(nrow(m)), function(i) {
    r <- auto_live(asm[asm$path %/% 100 == m$block[i], , drop = FALSE])
    np <- length(unique(r$path))
    nc <- nrow(r)
    if (!paste(m$block[i], m$set[i]) %in% paste(ok$block, ok$assemble_opts) || !nrow(r)) "no result"
    else if (np > 1L) paste(np, "paths, cannot be kept yet")
    else if (nc != 1L) paste(nc, "contigs, cannot be kept yet")
    else ""
  }, "")
  data.frame(block = m$block, assemble_opts = m$set, can_keep = !nzchar(reason), reason = reason)
}

# Methods of unpicked samples that go to annotation: the saved choice, else all when every method can be kept
auto_kept <- function(con, ids) {
  empty <- data.frame(ID = character(0), block = integer(0), assemble_opts = character(0))
  if (!DBI::dbExistsTable(con, "auto_candidates")) return(empty)
  out <- lapply(unique(auto_unpicked(con, ids)), function(id) {
    k <- auto_can_keep(con, id)
    saved <- DBI::dbGetQuery(con, "SELECT assemble_opts, keep FROM auto_candidates WHERE ID = ? AND keep IS NOT NULL",
                             params = list(id))
    use <- if (nrow(saved)) k$can_keep & k$assemble_opts %in% saved$assemble_opts[saved$keep == 1]
           else rep(nrow(k) > 0 && all(k$can_keep), nrow(k))
    data.frame(ID = rep(id, sum(use)), block = k$block[use], assemble_opts = k$assemble_opts[use])
  })
  do.call(rbind, c(list(empty), out))
}

auto_set_keep <- function(con, id, blocks) {
  if (!length(auto_unpicked(con, id))) stop("Sample ", id, " has no multi-method results waiting for a pick.")
  if (isTRUE(DBI::dbGetQuery(con, "SELECT assemble_lock FROM assemble WHERE ID = ?", params = list(id))$assemble_lock == 1)) {
    stop("Sample ", id, " is locked. Unlock it before changing which methods to keep.")
  }
  k <- auto_can_keep(con, id)
  bad <- setdiff(blocks, k$block[k$can_keep])
  if (length(bad)) {
    stop("These methods cannot be kept for annotation: ",
         paste(ifelse(bad %in% k$block, k$assemble_opts[match(bad, k$block)], bad), collapse = ", "), ".")
  }
  DBI::dbWithTransaction(con, {
    DBI::dbExecute(con, "UPDATE auto_candidates SET keep = 0 WHERE ID = ?", params = list(id))
    for (b in blocks) DBI::dbExecute(con, "UPDATE auto_candidates SET keep = 1 WHERE ID = ? AND block = ?",
                                     params = list(id, as.integer(b)))
  })
  invisible()
}

auto_keep_saved <- function(con, id) {
  DBI::dbGetQuery(con, "SELECT COUNT(*) FROM auto_candidates WHERE ID = ? AND keep IS NOT NULL", params = list(id))[[1]] > 0
}

# What the Assemble compare window shows: ticks (saved choice, else can_keep), counts, lock
auto_keep_state <- function(con, id) {
  k <- auto_can_keep(con, id)
  saved <- auto_keep_saved(con, id)
  kept <- auto_kept(con, id)$block
  k$ticked <- if (saved) k$block %in% kept else k$can_keep
  list(methods = k, saved = saved, n_kept = length(kept),
       locked = isTRUE(DBI::dbGetQuery(con, "SELECT assemble_lock FROM assemble WHERE ID = ?",
                                       params = list(id))$assemble_lock == 1))
}

auto_clear_keep <- function(con, id) {
  DBI::dbExecute(con, "UPDATE auto_candidates SET keep = NULL WHERE ID = ?", params = list(id))
  invisible()
}

# SQL condition on table alias t (ID, path): the unit's method is kept for annotation
# (keep = 1, or keep IS NULL). The annotation workflow's queries carry the same text.
auto_kept_sql <- function(t) {
  paste0("NOT EXISTS (SELECT 1 FROM auto_candidates k WHERE k.ID = ", t, ".ID AND k.block = ", t,
         ".path / 100 AND COALESCE(k.keep, 1) != 1)")
}

# Blocks of a sample left out of annotation
auto_left_out <- function(con, id) {
  DBI::dbGetQuery(con, "SELECT block FROM auto_candidates WHERE ID = ? AND COALESCE(keep, 1) != 1 ORDER BY block",
                  params = list(id))$block
}

# At lock: write the choice of every carried sample explicitly, 1 kept, 0 left out
auto_lock_keep <- function(con, ids) {
  k <- auto_kept(con, auto_carry_ok(con, ids))
  DBI::dbWithTransaction(con, for (id in unique(k$ID)) {
    DBI::dbExecute(con, "UPDATE auto_candidates SET keep = 0 WHERE ID = ?", params = list(id))
    DBI::dbExecute(con, paste0("UPDATE auto_candidates SET keep = 1 WHERE ID = ? AND block IN (",
                               paste(as.integer(k$block[k$ID == id]), collapse = ","), ")"), params = list(id))
  })
  invisible()
}

# Of ids, the unpicked samples with at least two methods kept for annotation
auto_carry_ok <- function(con, ids) {
  if (!auto_has_cols(con)) return(character(0))
  n <- table(auto_kept(con, ids)$ID)
  intersect(ids, names(n)[n >= 2L])
}

# Lock refusal for unpicked samples that cannot be carried, one sentence per reason
auto_lock_refusal <- function(con, ids) {
  why <- vapply(ids, function(id) {
    n_can <- sum(auto_can_keep(con, id)$can_keep)
    if (n_can == 1L) "one" else if (!auto_keep_saved(con, id) && n_can >= 2L) "choose" else "few"
  }, "")
  txt <- c(one = "Only one method gave a single contig. Open Compare and pick and select it.",
           choose = "Open Compare and pick and choose which methods to keep for annotation.",
           few = "Keep at least two methods for annotation, or select one.")
  w <- names(txt)[names(txt) %in% why]
  structure(paste0("Not locked: ", vapply(w, function(x) paste(ids[why == x], collapse = ", "), ""), ". ", txt[w], collapse = " "),
            title = if (all(w == "one")) "Pick a result first" else if (!"one" %in% w) "Choose methods to keep"
                    else "Pick a result or choose methods to keep")
}

# Usable candidates per unpicked Auto sample: ok, with paths still in the records
auto_unpicked_counts <- function(con) {
  if (!auto_has_cols(con)) return(data.frame(ID = character(0), auto_n = integer(0)))
  DBI::dbGetQuery(con, paste(
    "SELECT a.ID, COUNT(c.ID) AS auto_n FROM assemble a",
    "LEFT JOIN auto_candidates c ON c.ID = a.ID AND c.status = 'ok' AND EXISTS (SELECT 1 FROM assemblies s",
    "WHERE s.ID = c.ID AND s.path > 0 AND s.ignore = 0 AND s.path / 100 = c.block)",
    "WHERE a.auto_set IS NOT NULL AND a.auto_pick IS NULL GROUP BY a.ID"
  ))
}

auto_block_note <- function(rows) {
  l <- auto_live(rows)
  np <- length(unique(l$path))
  if (np > 1L) return(paste0("Assembler found ", np, " alternative versions of the genome (paths)",
                             if (any(table(l$path) > 1L)) ", some in several contigs", ". Review and keep one."))
  if (nrow(l) > 1L) return(paste0("Assembly is in ", nrow(l), " contigs."))
  if (nrow(l) == 1L && sum(rows$path == l$path) > 1L)
    return(paste0("Assembly is in ", sum(rows$path == l$path), " contigs; only 1 is long enough to keep."))
  NA_character_
}

auto_sample_set <- function(con, id) {
  a <- DBI::dbGetQuery(con, "SELECT auto_set FROM assemble WHERE ID = ?", params = list(id))
  if (nrow(a)) a$auto_set[1] else NA_character_
}

# annotated: without the methods left out of annotation
auto_sample_members <- function(con, id, annotated = FALSE) {
  set <- auto_sample_set(con, id)
  m <- auto_members_parse(if (is.na(set)) NA else
    DBI::dbGetQuery(con, "SELECT auto_members FROM assemble_opts WHERE assemble_opts = ?",
                    params = list(set))$auto_members)
  if (annotated) m[!m$block %in% auto_left_out(con, id), , drop = FALSE] else m
}

# "linear" or "circular" (default) for the sample's multi-method set
auto_shape_get <- function(con, id) {
  set <- auto_sample_set(con, id)
  if (is.na(set) || !"auto_shape" %in% DBI::dbListFields(con, "assemble_opts")) return("circular")
  s <- DBI::dbGetQuery(con, "SELECT auto_shape FROM assemble_opts WHERE assemble_opts = ?", params = list(set))$auto_shape
  if (identical(s, "linear")) "linear" else "circular"
}

auto_shape_set <- function(con, set, shape) {
  DBI::dbExecute(con, "UPDATE assemble_opts SET auto_shape = ? WHERE assemble_opts = ?",
                 params = list(if (identical(shape, "linear")) "linear" else NA_character_, set))
  invisible()
}

AUTO_CHECK_COLS <- c("accession", "ref_length", "ref_complete", "length_diff", "repeat_bp", "repeat_max",
                     "repeat_blocks", "repeat_spike", "depth_cv", "depth_low", "depth_high", "error_mean",
                     "error_high")

auto_depth_num <- function(x) suppressWarnings(as.numeric(gsub("#", "", unlist(strsplit(x, " ")))))

# One row per usable candidate unit, in the shape auto_rank() takes; annotated: kept methods only
auto_candidate_units <- function(con, id, annotated = FALSE) {
  m <- auto_sample_members(con, id, annotated)
  m$order <- seq_len(nrow(m))
  ok <- DBI::dbGetQuery(con, "SELECT assemble_opts AS \"set\", block FROM auto_candidates WHERE ID = ? AND status = 'ok'",
                        params = list(id))
  m <- merge(m, ok, by = c("block", "set"))
  asm <- DBI::dbGetQuery(con, "SELECT path, scaffold, topology, length, depth, blast_species, ignore FROM assemblies
                               WHERE ID = ? AND path > 0", params = list(id))
  asm$block <- asm$path %/% 100
  u <- merge(m, asm, by = "block")
  if (DBI::dbExistsTable(con, "auto_checks")) {
    chk <- DBI::dbGetQuery(con, paste("SELECT path, scaffold,", paste(AUTO_CHECK_COLS, collapse = ", "),
                                      "FROM auto_checks WHERE ID = ?"), params = list(id))
    u <- merge(u, chk, by = c("path", "scaffold"), all.x = TRUE)
  }
  for (k in setdiff(AUTO_CHECK_COLS, names(u))) u[[k]] <- rep(NA, nrow(u))
  f <- auto_rows_fresh(con, id)
  u[paste(u$path, u$scaffold) %in% paste(f$path, f$scaffold)[!f$fresh], AUTO_CHECK_COLS] <- NA
  u$ref_complete[!is.na(u$ref_length) & grepl("complete genome", u$blast_species, ignore.case = TRUE) &
                   !grepl("(in|nearly[ -]|near[ -]|almost |partial )complete genome", u$blast_species, ignore.case = TRUE)] <- 1
  u <- u[order(u$order, u$path, u$scaffold), c("set", "order", "path", "scaffold", "topology", "length", "depth", "ignore",
                                               AUTO_CHECK_COLS), drop = FALSE]
  rownames(u) <- NULL
  u
}

auto_downsample <- function(d, n = 40L) {
  d <- d[!is.na(d)]
  if (length(d) <= n) return(d)
  as.numeric(tapply(d, cut(seq_along(d), n, labels = FALSE), mean))
}

auto_fmt_bp <- function(x) if (x >= 1000) sprintf("%.1f kb", x / 1000) else sprintf("%d bp", as.integer(x))

# Rank columns for one usable set, from its representing path's units
auto_set_checks <- function(u) {
  lr <- auto_len_ref(u)
  rmax <- suppressWarnings(max(u$repeat_max, na.rm = TRUE))
  err <- suppressWarnings(max(u$error_mean, na.rm = TRUE))
  d <- unlist(lapply(u$depth, auto_depth_num))
  list(
    length_note = paste0(format(lr$len, big.mark = ","),
                         if (!is.na(lr$rl)) sprintf(" (%+.1f%%)", 100 * lr$pct)),
    repeats = if (!is.finite(rmax)) NA_character_ else if (rmax < AUTO_CHECK$repeat_note) "none" else auto_fmt_bp(rmax),
    error = if (is.finite(err)) round(100 * err, 1) else NA_real_,
    spark = auto_downsample(d),
    rep_depth = if (any(!is.na(d))) round(mean(d, na.rm = TRUE), 1) else NA_real_
  )
}

auto_candidates_summary <- function(con, id, shape = NULL, annotated = FALSE) {
  m <- auto_sample_members(con, id, annotated)
  o <- DBI::dbGetQuery(con, "SELECT assemble_opts, assembler FROM assemble_opts")
  cand <- DBI::dbGetQuery(con, "SELECT assemble_opts, block, status, notes FROM auto_candidates WHERE ID = ?",
                          params = list(id))
  asm <- DBI::dbGetQuery(con, "SELECT path, scaffold, length, topology, depth, ignore FROM assemblies
                               WHERE ID = ? AND path > 0 ORDER BY path, scaffold", params = list(id))
  hits <- DBI::dbGetQuery(con, "SELECT path, blast_species, blast_pident, blast_qcovs FROM assembly_blast WHERE ID = ?
                                ORDER BY blast_pident DESC, path", params = list(id))
  # lineage is kept per contig, not with the path's BLAST hit
  lin <- DBI::dbGetQuery(con, "SELECT path, blast_lineage FROM assemblies WHERE ID = ? AND path > 0 ORDER BY path, scaffold",
                         params = list(id))
  rows <- lapply(seq_len(nrow(m)), function(i) {
    all_r <- asm[asm$path %/% 100 == m$block[i], , drop = FALSE]
    r <- auto_live(all_r)
    k <- which(cand$assemble_opts == m$set[i] & cand$block %in% m$block[i])[1]
    status <- if (is.na(k)) "no result" else if (cand$status[k] == "ok" && nrow(r)) "ok" else
      if (cand$status[k] == "ok") "no result" else "failed"
    ok <- status == "ok"
    has_contigs <- !is.na(k) && cand$status[k] == "ok" && nrow(all_r) > 0
    h <- hits[hits$path %/% 100 == m$block[i], , drop = FALSE][1, ]
    d <- auto_depth_num(r$depth)
    data.frame(
      set = m$set[i],
      assembler = o$assembler[match(m$set[i], o$assemble_opts)],
      status = status,
      paths = if (ok) length(unique(r$path)) else NA_integer_,
      pieces = if (ok) max(table(r$path)) else NA_integer_,
      lengths = if (ok) paste(vapply(split(r$length, r$path), paste, "", collapse = "; "), collapse = " / ")
                else NA_character_,
      topology = if (ok) paste(sort(unique(r$topology)), collapse = "; ") else NA_character_,
      mean_depth = if (ok && any(!is.na(d))) round(mean(d, na.rm = TRUE), 1) else NA_real_,
      relative = if (ok) h$blast_species else NA_character_,
      pident = if (ok) h$blast_pident else NA_real_,
      notes = if (ok) auto_block_note(all_r) else if (status == "failed") cand$notes[k] %|NA|% "failed"
              else if (has_contigs) "Every contig is ignored." else "No result from the last run.",
      has_contigs = has_contigs
    )
  })
  s <- do.call(rbind, c(list(data.frame(set = character(0), assembler = character(0), status = character(0),
                                        paths = integer(0), pieces = integer(0), lengths = character(0), topology = character(0),
                                        mean_depth = numeric(0), relative = character(0), pident = numeric(0),
                                        notes = character(0), has_contigs = logical(0))), rows))
  units <- auto_candidate_units(con, id, annotated)
  annot <- if (annotated) auto_annot_summary(con, id)
  rk <- auto_rank(units, shape %||% auto_shape_get(con, id), annot)
  k <- match(s$set, rk$set)
  s$rank <- rk$rank[k]
  s$path <- rk$path[k]
  s$suggested <- rk$suggested[k] %in% TRUE
  s$length_note <- s$repeats <- s$len_acc <- s$lineage <- rep(NA_character_, nrow(s))
  s$qcovs <- rep(NA_real_, nrow(s))
  s$error <- s$rep_depth <- rep(NA_real_, nrow(s))
  s$spark <- rep(list(numeric(0)), nrow(s))
  for (i in which(!is.na(k))) {
    ui <- auto_live(units[units$set == s$set[i] & units$path == rk$path[k[i]], , drop = FALSE])
    ck <- auto_set_checks(ui)
    s$length_note[i] <- ck$length_note
    s$len_acc[i] <- stats::na.omit(ui$accession)[1]
    # BLAST columns follow the path the row stands for
    h <- hits[hits$path == rk$path[k[i]], , drop = FALSE][1, ]
    s$relative[i] <- h$blast_species
    s$pident[i] <- h$blast_pident
    s$qcovs[i] <- h$blast_qcovs
    s$lineage[i] <- stats::na.omit(lin$blast_lineage[lin$path == rk$path[k[i]]])[1]
    s$repeats[i] <- ck$repeats
    s$error[i] <- ck$error
    s$spark[[i]] <- ck$spark
    s$rep_depth[i] <- ck$rep_depth
    nt <- rk$notes[k[i]]
    j <- regexpr("similar to ", nt, fixed = TRUE)
    if (j > 0) {
      sim <- substring(nt, j + 11L)
      nt <- paste0(substr(nt, 1L, j + 10L), opts_shown(sim, o$assembler[match(sim, o$assemble_opts)]))
    }
    s$notes[i] <- paste(c(if (nzchar(nt)) nt,
                          stats::na.omit(s$notes[i])), collapse = "; ")
  }
  if (annotated) {
    a <- annot[match(s$set, annot$set), setdiff(names(annot), c("set", "path")), drop = FALSE]
    names(a)[names(a) == "status"] <- "annot_status"
    s <- cbind(s, a)
  }
  s$cross <- tryCatch(auto_cross_notes(con, id, s), error = function(e) rep(NA_character_, nrow(s)))
  s <- s[order(is.na(s$rank), s$rank, match(s$status, c("ok", "failed", "no result"))), , drop = FALSE]
  rownames(s) <- NULL
  attr(s, "units") <- units
  s
}

# Whole-sample tables a pick or later work can change, beside every table keyed by ID and path
AUTO_PICK_ID_TABS <- c("blast_ref_alignment", "auto_cross", "scaffold_junctions", "scaffold_mappings")

auto_pick_tabs <- function(con) {
  all_t <- DBI::dbListTables(con)
  whole <- intersect(AUTO_PICK_ID_TABS, all_t)
  by_path <- Filter(function(t) all(c("ID", "path") %in% DBI::dbListFields(con, t)), setdiff(all_t, whole))
  c(stats::setNames(rep("ID = ?", length(whole)), whole),
    stats::setNames(rep("ID = ? AND path > 0", length(by_path)), by_path))
}

# Save the sample's rows as they are before a pick, so the pick can be undone
auto_pick_backup <- function(con, id, assemble_row) {
  DBI::dbExecute(con, "CREATE TABLE IF NOT EXISTS auto_pick_backup (ID TEXT PRIMARY KEY, data BLOB, time_stamp INTEGER)")
  w <- auto_pick_tabs(con)
  rows <- lapply(stats::setNames(names(w), names(w)), function(t) {
    DBI::dbGetQuery(con, paste("SELECT * FROM", t, "WHERE", w[[t]]), params = list(id))
  })
  keep <- DBI::dbGetQuery(con, "SELECT block, keep FROM auto_candidates WHERE ID = ?", params = list(id))
  blob <- memCompress(serialize(list(assemble = assemble_row, rows = rows, keep = keep), NULL), "gzip")
  DBI::dbExecute(con, "INSERT OR REPLACE INTO auto_pick_backup VALUES (?, ?, ?)",
                 params = list(id, list(blob), as.integer(Sys.time())))
}

# Locked flag of each backup's saved assemble row, keyed by database, ID, time stamp, and size
auto_undo_cache <- new.env(parent = emptyenv())

# Picked samples whose pick can be undone; locked = TRUE keeps picks made while locked (in Annotate)
auto_undo_ids <- function(con, locked = FALSE) {
  if (!DBI::dbExistsTable(con, "auto_pick_backup") || !auto_has_cols(con)) return(character(0))
  b <- DBI::dbGetQuery(con, "SELECT b.ID, b.time_stamp, LENGTH(b.data) AS n FROM auto_pick_backup b
                             JOIN assemble a ON a.ID = b.ID
                             WHERE a.auto_pick IS NOT NULL AND a.assemble_opts = a.auto_pick")
  if (!locked || !nrow(b)) return(b$ID)
  key <- paste(con@dbname, b$ID, b$time_stamp, b$n, sep = "|")
  for (i in which(!vapply(key, exists, NA, envir = auto_undo_cache, inherits = FALSE))) {
    d <- DBI::dbGetQuery(con, "SELECT data FROM auto_pick_backup WHERE ID = ?", params = list(b$ID[i]))$data[[1]]
    assign(key[i], isTRUE(unserialize(memDecompress(d, "gzip"))$assemble$assemble_lock == 1), envir = auto_undo_cache)
  }
  b$ID[as.logical(unlist(mget(key, envir = auto_undo_cache)))]
}

# Whether anything was done to the sample after its pick
auto_pick_touched <- function(con, id) {
  n <- function(q) DBI::dbGetQuery(con, q, params = list(id))[[1]]
  b <- DBI::dbGetQuery(con, "SELECT data FROM auto_pick_backup WHERE ID = ?", params = list(id))$data
  had_annot <- length(b) > 0 &&
    NROW(unserialize(memDecompress(b[[1]], "gzip"))$rows$annotations) > 0
  if (!had_annot) {
    return(n("SELECT COUNT(*) FROM annotations WHERE ID = ?") > 0 ||
             n("SELECT COUNT(*) FROM assemblies WHERE ID = ? AND edited = 1") > 0 ||
             n("SELECT COUNT(*) FROM annotate WHERE ID = ? AND annotate_switch > 1") > 0)
  }
  n("SELECT COUNT(*) FROM annotations WHERE ID = ? AND edited = 1") > 0 ||
    n("SELECT COUNT(*) FROM assemblies WHERE ID = ? AND edited = 1") > 0 ||
    n("SELECT COUNT(*) FROM annotate WHERE ID = ? AND (annotate_lock = 1 OR COALESCE(reviewed, 'no') != 'no')") > 0
}

# Put a picked sample back to its state before the pick
auto_unpick <- function(con, id, allow_locked = FALSE) {
  if (!id %in% auto_undo_ids(con)) stop("Sample ", id, " has no pick that can be undone.")
  a <- DBI::dbGetQuery(con, "SELECT assemble_lock FROM assemble WHERE ID = ?", params = list(id))
  if (!allow_locked && isTRUE(a$assemble_lock == 1)) stop("Sample ", id, " is locked. Unlock it before undoing the pick.")
  b <- unserialize(memDecompress(
    DBI::dbGetQuery(con, "SELECT data FROM auto_pick_backup WHERE ID = ?", params = list(id))$data[[1]], "gzip"
  ))
  w <- auto_pick_tabs(con)
  DBI::dbWithTransaction(con, {
    for (t in names(w)) {
      DBI::dbExecute(con, paste("DELETE FROM", t, "WHERE", w[[t]]), params = list(id))
      old <- b$rows[[t]]
      if (NROW(old)) DBI::dbAppendTable(con, t, old[intersect(names(old), DBI::dbListFields(con, t))])
    }
    DBI::dbExecute(con, "DELETE FROM assemble WHERE ID = ?", params = list(id))
    DBI::dbAppendTable(con, "assemble", b$assemble[intersect(names(b$assemble), DBI::dbListFields(con, "assemble"))])
    DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = ? WHERE ID = ?", params = list(a$assemble_lock, id))
    for (i in seq_len(NROW(b$keep))) {
      DBI::dbExecute(con, "UPDATE auto_candidates SET keep = ? WHERE ID = ? AND block = ?",
                     params = list(b$keep$keep[i], id, b$keep$block[i]))
    }
    DBI::dbExecute(con, "DELETE FROM auto_pick_backup WHERE ID = ?", params = list(id))
    # a pick made before the project was upgraded was saved without hashes
    if ("contig_hash" %in% DBI::dbListFields(con, "assemblies")) fill_contig_hashes(con, id)
  })
  invisible(TRUE)
}

# A new note keeps the old note's [blast] or [ref] part (no GenBank reference) after it
keep_ref_note <- function(note, prev) {
  tag <- regmatches(prev %|NA|% "", regexpr("(?s)\\[(blast|ref)\\].*$", prev %|NA|% "", perl = TRUE))
  if (!length(tag)) return(note)
  if (nzchar(note)) paste0(note, "; ", tag) else tag
}

auto_pick_candidate <- function(con, dir_out, id, set, allow_locked = FALSE) {
  a <- DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID = ?", params = list(id))
  if (!allow_locked && isTRUE(a$assemble_lock == 1)) stop("Sample ", id, " is locked. Unlock it before picking a result.")
  if (!length(auto_unpicked(con, id)) || !identical(a$assemble_opts, a$auto_set)) {
    stop("Sample ", id, " has no multi-method results waiting for a pick.")
  }
  s <- auto_candidates_summary(con, id)
  if (!isTRUE(s$status[match(set, s$set)] == "ok")) {
    stop("The result of '", set, "' cannot be picked: it failed or is missing.")
  }
  block <- auto_members_parse(DBI::dbGetQuery(
    con, "SELECT auto_members FROM assemble_opts WHERE assemble_opts = ?", params = list(a$auto_set)
  )$auto_members)
  block <- block$block[block$set == set]
  if (isTRUE(a$assemble_lock == 1) && block %in% auto_left_out(con, id)) {
    stop("The result of '", set, "' was left out of annotation and cannot be picked here. ",
         "Unlock ", id, " in Assemble to use it.")
  }
  tabs <- Filter(function(t) all(c("ID", "path") %in% DBI::dbListFields(con, t)), DBI::dbListTables(con))
  DBI::dbWithTransaction(con, {
    auto_pick_backup(con, id, a)
    auto_clear_keep(con, id)
    for (t in tabs) {
      DBI::dbExecute(con, paste0("DELETE FROM ", t, " WHERE ID = ? AND path > 0 AND CAST(path AS INTEGER) / 100 != ?"),
                     params = list(id, block))
    }
    if (DBI::dbExistsTable(con, "blast_ref_alignment")) {
      DBI::dbExecute(con, "DELETE FROM blast_ref_alignment WHERE ID = ?", params = list(id))
    }
    if (DBI::dbExistsTable(con, "auto_cross")) {
      DBI::dbExecute(con, "DELETE FROM auto_cross WHERE ID = ?", params = list(id))
    }
    refresh_assemble_summary(con, id)
    r <- DBI::dbGetQuery(con, "SELECT path, topology, ignore FROM assemblies WHERE ID = ? AND path > 0",
                         params = list(id))
    l <- auto_live(r)
    DBI::dbExecute(con, "UPDATE assemble SET paths = ?, topology = ?, assemble_notes = ?,
                         assemble_opts = ?, auto_pick = ? WHERE ID = ?",
                   params = list(length(unique(l$path)), paste(sort(unique(l$topology)), collapse = ";"),
                                 keep_ref_note(auto_block_note(r) %|NA|% "", a$assemble_notes), set, set, id))
  })
  from <- file.path(dir_out, id, "assemble", a$auto_set)
  to <- file.path(dir_out, id, "assemble", set)
  accs <- unique(c(
    a$blast_accession,
    DBI::dbGetQuery(con, "SELECT accession FROM blast_ref_candidates WHERE ID = ?", params = list(id))$accession,
    DBI::dbGetQuery(con, "SELECT blast_accession FROM assemblies WHERE ID = ?", params = list(id))$blast_accession
  ))
  dir.create(to, recursive = TRUE, showWarnings = FALSE)
  items <- c(list.files(from, pattern = "^blast_genbank_|^blast_db_VERSION\\.txt$"),
             intersect(paste0("blast_ref_", accs[!is.na(accs)]), list.files(from)))
  failed <- items[!vapply(items, function(f) {
    isTRUE(suppressWarnings(file.copy(file.path(from, f), to, recursive = TRUE, overwrite = TRUE, copy.date = TRUE)))
  }, logical(1))]
  if (length(failed)) {
    warning("The pick was saved, but these search results and references could not be copied from ",
            from, " to ", to, ": ", paste(failed, collapse = ", "),
            ". Copy them by hand before annotating this sample.", call. = FALSE)
  }
  invisible(TRUE)
}

# Assemble table rows: an unpicked Auto sample that finished gets "Compare and pick"
# in place of details, output and BLAST hits; at state 2 its notes give the count.
auto_table_actions <- function(df) {
  pick <- !is.na(df$auto_n) & df$assemble_switch %in% c(2, 3)
  txt <- ifelse(df$auto_n %in% 0,
                "Multi: no usable result. Open Compare and pick to bring back an ignored contig, or assemble again.",
                paste0("Multi: ", df$auto_n, ifelse(df$auto_n %in% 1, " result", " results"), ", pick one"))
  st2 <- pick & df$assemble_switch %in% 2
  df$assemble_notes[st2] <- txt[st2]
  df$view[pick] <- "pick"
  df$output[pick & df$assemble_switch %in% 2] <- NA
  df$blast_hits[pick] <- "none"
  df
}

OPTS_METHODS <- c("GetOrganelle", "MitoFinder", "MitoZ", "MapToRef")

opts_kind <- function(assembler) ifelse(assembler %in% "Auto", "Multi", assembler)

opts_short <- function(stored, assembler) {
  pre <- paste0(opts_kind(assembler), "-")
  ifelse(!is.na(stored) & startsWith(stored, pre), substring(stored, nchar(pre) + 1L), stored)
}

opts_shown <- function(stored, assembler) {
  ifelse(is.na(stored) | is.na(assembler), stored,
         paste0(opts_kind(assembler), "-", opts_short(stored, assembler)))
}

opts_shorts <- function(opts, assembler) {
  o <- opts[opts$assembler %in% assembler, , drop = FALSE]
  opts_short(o$assemble_opts, o$assembler)
}

opts_stored <- function(short, assembler, opts) {
  o <- opts[opts$assembler %in% assembler, , drop = FALSE]
  hit <- o$assemble_opts[opts_short(o$assemble_opts, o$assembler) %in% short]
  if (length(hit)) hit[1] else paste0(opts_kind(assembler), "-", short)
}

opts_name_problem <- function(short, assembler, opts) {
  if (length(short) != 1L || is.na(short) || !nzchar(trimws(short))) {
    return(if (identical(assembler, "Auto")) "Name the multi-method set." else "Choose or name a parameter set.")
  }
  if (grepl("[;=]", short)) return("The set name cannot contain ; or =.")
  a <- opts$assembler[opts$assemble_opts == opts_stored(short, assembler, opts)]
  if (length(a) && !identical(a[1], assembler)) return("That name is taken. Choose another.")
  ""
}

auto_tab_fields <- function(method) {
  c("cpus", "memory", "max_paths", "max_scaffolds", "min_assembly_length", "join_scaffolds",
    if (method != "MapToRef") "keep_contigs",
    switch(method,
           GetOrganelle = c("getOrganelle", "seeds_db", "labels_db"),
           MitoFinder = c("mitofinder", "mitofinder_db"),
           MitoZ = c("mitoz", "mitoz_clade"),
           MapToRef = c("maptoref_mapper", "maptoref", "maptoref_consensus", "maptoref_iter")))
}

.auto_tab_labels <- c(cpus = "CPUs", memory = "Memory", max_paths = "Max assembly paths",
                      max_scaffolds = "Max contigs", min_assembly_length = "Min assembly length",
                      getOrganelle = "GetOrganelle options", seeds_db = "GetOrganelle seed database",
                      labels_db = "GetOrganelle label database", mitofinder = "MitoFinder options",
                      mitofinder_db = "MitoFinder database", maptoref_mapper = "MapToRef mapper",
                      maptoref_iter = "Maximum passes")

auto_tab_status <- function(method, use, short, vals, opts, n_on) {
  bad <- function(msg) list(state = "attention", reason = msg)
  if (!isTRUE(use)) return(list(state = "off", reason = ""))
  p <- opts_name_problem(short, method, opts)
  if (nzchar(p)) return(bad(p))
  mp <- suppressWarnings(as.numeric(vals$max_paths))
  skip <- c("mitoz", "mitoz_clade", "join_scaffolds", "keep_contigs", "maptoref", "maptoref_consensus")
  if (n_on >= 2) skip <- c(skip, "min_assembly_length")
  for (f in setdiff(auto_tab_fields(method), skip)) {
    x <- if (f == "max_paths") mp else vals[[f]]
    if (length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return(bad(paste0(.auto_tab_labels[[f]], " is not set.")))
  }
  stored <- opts_stored(short, method, opts)
  members <- unlist(lapply(opts$auto_members[opts$assembler %in% "Auto"], function(x) auto_members_parse(x)$set))
  if (mp > 99 && (n_on >= 2 || stored %in% members)) {
    return(bad("Max assembly paths must be 99 or less for multi-method runs."))
  }
  p <- mitoz_opts_problem(method, vals$mitoz_clade, vals$mitoz)
  if (!is.null(p)) return(bad(p))
  if (identical(method, "MapToRef") &&
      grepl(.mtr_bad_chars_re, paste(vals$maptoref %||% "", vals$maptoref_consensus %||% ""))) {
    return(bad(paste("The mapper and samtools consensus values",
                     "are passed through a shell call, so they cannot",
                     "contain a quote, dollar sign, backtick, or backslash.")))
  }
  list(state = "on", reason = "")
}

auto_tab_new_row <- function(opts, method, name) {
  r <- opts[opts$assemble_opts %in% "default", , drop = FALSE]
  r <- utils::head(if (nrow(r)) r else opts, 1)
  r$assemble_opts <- name
  r$assembler <- method
  na <- intersect(c("auto_members", "auto_next_block", "auto_shape", "maptoref_ref", "maptoref_topology"), names(r))
  r[na] <- NA
  r
}

auto_tab_changed <- function(vals, row) {
  if (!nrow(row)) return(TRUE)
  norm <- function(x, f) {
    x <- if (f %in% c("join_scaffolds", "keep_contigs")) as.integer(isTRUE(as.logical(x))) else trimws(as.character(x))
    if (length(x) != 1L || is.na(x)) return("")
    n <- suppressWarnings(as.numeric(x))
    if (is.na(n)) x else format(n, scientific = FALSE, trim = TRUE)
  }
  any(vapply(names(vals), function(f) norm(vals[[f]], f) != norm(row[[f]], f), logical(1)))
}

opts_window_state <- function(opts, set, auto_set = NA) {
  is_multi <- function(x) length(x) == 1L && !is.na(x) && any(opts$assemble_opts == x & opts$assembler %in% "Auto")
  multi <- if (is_multi(set)) set else if (is_multi(auto_set)) auto_set else NA_character_
  first <- vapply(OPTS_METHODS, function(m) c(opts$assemble_opts[opts$assembler %in% m], NA_character_)[1], "")
  on <- setNames(rep(FALSE, length(OPTS_METHODS)), OPTS_METHODS)
  sets <- first
  if (!is.na(multi)) {
    m <- auto_members_parse(opts$auto_members[opts$assemble_opts == multi][1])
    m <- m$set[order(m$block)]
    for (a in OPTS_METHODS) {
      s <- m[m %in% opts$assemble_opts[opts$assembler %in% a]]
      if (length(s)) { on[a] <- TRUE; sets[a] <- s[1] }
    }
  } else {
    a <- opts$assembler[opts$assemble_opts %in% set][1]
    if (!is.na(a) && a %in% OPTS_METHODS) { on[a] <- TRUE; sets[a] <- set }
  }
  list(on = on, sets = sets, multi = multi, picked = !is.na(multi) && !identical(multi, set))
}

opts_multi_changed <- function(opts, multi, members, min_len) {
  r <- opts[opts$assemble_opts %in% multi & opts$assembler %in% "Auto", , drop = FALSE]
  if (!nrow(r)) return(TRUE)
  !setequal(auto_members_parse(r$auto_members[1])$set, members) ||
    !isTRUE(as.numeric(r$min_assembly_length[1]) == as.numeric(min_len))
}

# What Save writes. tabs: list by method of list(short, vals) for the on tabs.
# Returns member rows to write, their stored names, the target set, the Auto row
# (NULL if unchanged), and whether that Auto set already existed.
opts_save_plan <- function(opts, tabs, multi = NA, min_len = NA) {
  many <- length(tabs) >= 2L
  stored <- vapply(names(tabs), function(m) opts_stored(tabs[[m]]$short, m, opts), "")
  rows <- NULL
  for (m in names(tabs)) {
    saved <- opts[opts$assemble_opts %in% stored[[m]], , drop = FALSE]
    vals <- tabs[[m]]$vals
    if (many) vals$min_assembly_length <- NULL
    if (!auto_tab_changed(vals, saved)) next
    r <- if (nrow(saved)) saved else auto_tab_new_row(opts, m, stored[[m]])
    vals$join_scaffolds <- as.integer(isTRUE(as.logical(vals$join_scaffolds)))
    if (m != "MapToRef") vals$keep_contigs <- as.integer(isTRUE(as.logical(vals$keep_contigs)))
    for (f in intersect(names(vals), c("cpus", "memory", "max_paths", "max_scaffolds",
                                       "min_assembly_length", "maptoref_iter"))) {
      vals[[f]] <- as.integer(vals[[f]] %||% NA)
    }
    blank <- function(f) !nzchar(trimws(vals[[f]] %||% NA %|NA|% ""))
    if (m == "MitoZ" && blank("mitoz")) vals$mitoz <- .mitoz_default
    if (m == "MapToRef") {
      if (blank("maptoref")) vals$maptoref <- .mtr_mapper_defaults[[vals$maptoref_mapper %||% "bowtie2"]]
      if (blank("maptoref_consensus")) vals$maptoref_consensus <- .mtr_default_consensus
    }
    for (f in names(vals)) r[[f]] <- vals[[f]] %||% NA
    rows <- rbind(rows, r[setdiff(names(r), "auto_shape")])
  }
  target <- if (many) opts_stored(multi, "Auto", opts) else unname(stored)
  old <- opts[opts$assemble_opts %in% target & opts$assembler %in% "Auto", , drop = FALSE]
  auto <- NULL
  if (many && opts_multi_changed(opts, target, unname(stored), min_len)) {
    auto <- if (nrow(old)) old else auto_tab_new_row(opts, "Auto", target)
    s <- auto_members_set(old$auto_members[1], unname(stored), old$auto_next_block[1] %|NA|% 1L)
    auto$auto_members <- s$members
    auto$auto_next_block <- s$next_block
    auto$min_assembly_length <- as.integer(min_len)
    auto <- auto[setdiff(names(auto), "auto_shape")]
  }
  list(rows = rows, changed = rows$assemble_opts, target = target, auto = auto,
       shared = !is.null(auto) && nrow(old) > 0L)
}
