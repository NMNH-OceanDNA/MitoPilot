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

# ids get `set`, unless it is their current Auto set or pick; rerun ids go back to their Auto set.
# Both: pick cleared, ready to run.
auto_assign <- function(con, ids, set, rerun = character(0)) {
  back <- auto_rerun_ids(con, ids, set)
  ids <- setdiff(ids, back)
  rerun <- c(rerun, back)
  DBI::dbWithTransaction(con, {
    for (id in ids) {
      DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = ? WHERE ID = ?", params = list(set, id))
    }
    for (id in rerun) {
      DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = COALESCE(auto_set, assemble_opts) WHERE ID = ?",
                     params = list(id))
    }
    for (id in c(ids, rerun)) {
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
auto_tabs_save <- function(con, auto_row, member_rows) {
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
  DBI::dbWithTransaction(con, {
    for (i in seq_len(NROW(member_rows))) up(member_rows[i, , drop = FALSE])
    up(auto_row[1, , drop = FALSE])
  })
  invisible()
}

# Picked samples among indirect, and among selected that saving `set` sends back to Auto
auto_picked_rerun <- function(con, selected, set, indirect = character(0)) {
  p <- DBI::dbGetQuery(con, "SELECT ID, auto_set FROM assemble WHERE auto_pick IS NOT NULL")
  back <- c(auto_rerun_ids(con, selected, set), selected[selected %in% p$ID[p$auto_set %in% set]])
  sum(p$ID %in% c(indirect, back))
}

auto_picked_msg <- function(n) {
  paste0(mp_n(n, "sample"), " already picked from an Auto run will run as Auto again, ",
         "and changes made to the picked result will be lost.")
}

auto_has_cols <- function(con) {
  all(c("auto_set", "auto_pick") %in% DBI::dbListFields(con, "assemble"))
}

# Of ids, the samples still on their Auto set with no pick
auto_unpicked <- function(con, ids) {
  if (!auto_has_cols(con) || !length(ids)) return(character(0))
  a <- DBI::dbGetQuery(con, "SELECT ID FROM assemble WHERE auto_set IS NOT NULL AND auto_pick IS NULL")
  ids[ids %in% a$ID]
}

# Usable candidates per unpicked Auto sample: ok, with paths still in the records
auto_unpicked_counts <- function(con) {
  if (!auto_has_cols(con)) return(data.frame(ID = character(0), auto_n = integer(0)))
  DBI::dbGetQuery(con, paste(
    "SELECT a.ID, COUNT(c.ID) AS auto_n FROM assemble a",
    "LEFT JOIN auto_candidates c ON c.ID = a.ID AND c.status = 'ok' AND EXISTS (SELECT 1 FROM assemblies s",
    "WHERE s.ID = c.ID AND s.path > 0 AND s.path / 100 = c.block)",
    "WHERE a.auto_set IS NOT NULL AND a.auto_pick IS NULL GROUP BY a.ID"
  ))
}

auto_block_note <- function(rows) {
  if (length(unique(rows$path)) > 1L) return("Unable to resolve single assembly from reads")
  if (nrow(rows) > 1L) {
    return(if (sum(rows$ignore %in% 0) == 1L) "Output contains disconnected contigs"
           else "Output contains disconnected contigs (fragmented)")
  }
  NA_character_
}

auto_candidates_summary <- function(con, id) {
  a <- DBI::dbGetQuery(con, "SELECT auto_set FROM assemble WHERE ID = ?", params = list(id))
  set <- if (nrow(a)) a$auto_set else NA
  m <- auto_members_parse(if (is.na(set)) NA else
    DBI::dbGetQuery(con, "SELECT auto_members FROM assemble_opts WHERE assemble_opts = ?",
                    params = list(set))$auto_members)
  o <- DBI::dbGetQuery(con, "SELECT assemble_opts, assembler FROM assemble_opts")
  cand <- DBI::dbGetQuery(con, "SELECT assemble_opts, block, status, notes FROM auto_candidates WHERE ID = ?",
                          params = list(id))
  asm <- DBI::dbGetQuery(con, "SELECT path, scaffold, length, topology, depth, ignore FROM assemblies
                               WHERE ID = ? AND path > 0 ORDER BY path, scaffold", params = list(id))
  hits <- DBI::dbGetQuery(con, "SELECT path, blast_species, blast_pident FROM assembly_blast WHERE ID = ?
                                ORDER BY blast_pident DESC, path", params = list(id))
  rows <- lapply(seq_len(nrow(m)), function(i) {
    r <- asm[asm$path %/% 100 == m$block[i], , drop = FALSE]
    k <- which(cand$assemble_opts == m$set[i] & cand$block %in% m$block[i])[1]
    status <- if (is.na(k)) "no result" else if (cand$status[k] == "ok" && nrow(r)) "ok" else
      if (cand$status[k] == "ok") "no result" else "failed"
    ok <- status == "ok"
    h <- hits[hits$path %/% 100 == m$block[i], , drop = FALSE][1, ]
    d <- suppressWarnings(as.numeric(gsub("#", "", unlist(strsplit(r$depth, " ")))))
    data.frame(
      set = m$set[i],
      assembler = o$assembler[match(m$set[i], o$assemble_opts)],
      status = status,
      pieces = if (ok) max(table(r$path)) else NA_integer_,
      lengths = if (ok) paste(vapply(split(r$length, r$path), paste, "", collapse = "; "), collapse = " / ")
                else NA_character_,
      topology = if (ok) paste(sort(unique(r$topology)), collapse = "; ") else NA_character_,
      mean_depth = if (ok && any(!is.na(d))) round(mean(d, na.rm = TRUE), 1) else NA_real_,
      relative = if (ok) h$blast_species else NA_character_,
      pident = if (ok) h$blast_pident else NA_real_,
      notes = if (ok) auto_block_note(r) else if (status == "failed") cand$notes[k] %|NA|% "failed"
              else "No result from the last run."
    )
  })
  do.call(rbind, c(list(data.frame(set = character(0), assembler = character(0), status = character(0),
                                   pieces = integer(0), lengths = character(0), topology = character(0),
                                   mean_depth = numeric(0), relative = character(0), pident = numeric(0),
                                   notes = character(0))), rows))
}

auto_pick_candidate <- function(con, dir_out, id, set) {
  a <- DBI::dbGetQuery(con, "SELECT * FROM assemble WHERE ID = ?", params = list(id))
  if (isTRUE(a$assemble_lock == 1)) stop("Sample ", id, " is locked. Unlock it before picking a result.")
  if (!length(auto_unpicked(con, id)) || !identical(a$assemble_opts, a$auto_set)) {
    stop("Sample ", id, " has no Auto results waiting for a pick.")
  }
  s <- auto_candidates_summary(con, id)
  if (!isTRUE(s$status[match(set, s$set)] == "ok")) {
    stop("The result of '", set, "' cannot be picked: it failed or is missing.")
  }
  block <- auto_members_parse(DBI::dbGetQuery(
    con, "SELECT auto_members FROM assemble_opts WHERE assemble_opts = ?", params = list(a$auto_set)
  )$auto_members)
  block <- block$block[block$set == set]
  tabs <- Filter(function(t) all(c("ID", "path") %in% DBI::dbListFields(con, t)), DBI::dbListTables(con))
  DBI::dbWithTransaction(con, {
    for (t in tabs) {
      DBI::dbExecute(con, paste0("DELETE FROM ", t, " WHERE ID = ? AND path > 0 AND CAST(path AS INTEGER) / 100 != ?"),
                     params = list(id, block))
    }
    refresh_assemble_summary(con, id)
    r <- DBI::dbGetQuery(con, "SELECT path, topology, ignore FROM assemblies WHERE ID = ? AND path > 0",
                         params = list(id))
    DBI::dbExecute(con, "UPDATE assemble SET paths = ?, topology = ?, assemble_notes = ?,
                         assemble_opts = ?, auto_pick = ? WHERE ID = ?",
                   params = list(length(unique(r$path)), paste(sort(unique(r$topology)), collapse = ";"),
                                 auto_block_note(r) %|NA|% "", set, set, id))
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
  txt <- paste0("Auto: ", df$auto_n, ifelse(df$auto_n %in% 1, " result", " results"), ", pick one")
  st2 <- pick & df$assemble_switch %in% 2
  df$assemble_notes[st2] <- txt[st2]
  df$view[pick] <- "pick"
  df$output[pick & df$assemble_switch %in% 2] <- NA
  df$blast_hits[pick] <- "none"
  df
}

auto_tab_fields <- function(method) {
  c("cpus", "memory", "max_paths", "max_scaffolds", "join_scaffolds",
    switch(method,
           GetOrganelle = c("getOrganelle", "seeds_db", "labels_db"),
           MitoFinder = c("mitofinder", "mitofinder_db"),
           MitoZ = c("mitoz", "mitoz_clade")))
}

.auto_tab_labels <- c(cpus = "CPUs", memory = "Memory", max_paths = "Max assembly paths",
                      max_scaffolds = "Max scaffolds",
                      getOrganelle = "GetOrganelle options", seeds_db = "GetOrganelle seed database",
                      labels_db = "GetOrganelle label database", mitofinder = "MitoFinder options",
                      mitofinder_db = "MitoFinder database")

auto_tab_status <- function(method, include, set, vals, opts, auto_name,
                            other_sets = character(0)) {
  bad <- function(msg) list(state = "attention", reason = msg)
  if (!isTRUE(include)) return(list(state = "off", reason = ""))
  if (length(set) != 1L || is.na(set) || !nzchar(set)) return(bad("Choose or name a parameter set."))
  if (grepl("[;=]", set)) return(bad("The set name cannot contain ; or =."))
  if (identical(set, auto_name)) return(bad("An Auto set cannot include itself."))
  a <- opts$assembler[opts$assemble_opts == set]
  if (length(a) && !identical(a[1], method)) return(bad(paste0("That name belongs to ", if (grepl("^[AEIOU]", a[1])) "an " else "a ", a[1], " set.")))
  if (set %in% other_sets) return(bad("Another tab uses the same set name."))
  mp <- suppressWarnings(as.numeric(vals$max_paths))
  for (f in setdiff(auto_tab_fields(method), c("mitoz", "mitoz_clade", "join_scaffolds"))) {
    x <- if (f == "max_paths") mp else vals[[f]]
    if (length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return(bad(paste0(.auto_tab_labels[[f]], " is not set.")))
  }
  if (mp > 99) return(bad("Max assembly paths must be 99 or less in Auto."))
  p <- mitoz_opts_problem(method, vals$mitoz_clade, vals$mitoz)
  if (!is.null(p)) return(bad(p))
  list(state = "ready", reason = "")
}

auto_tab_new_row <- function(opts, method, name) {
  r <- opts[opts$assemble_opts %in% "default", , drop = FALSE]
  r <- utils::head(if (nrow(r)) r else opts, 1)
  r$assemble_opts <- name
  r$assembler <- method
  na <- intersect(c("auto_members", "auto_next_block", "maptoref_ref", "maptoref_topology"), names(r))
  r[na] <- NA
  r
}

auto_tab_changed <- function(vals, row) {
  if (!nrow(row)) return(TRUE)
  norm <- function(x, f) {
    x <- if (f == "join_scaffolds") as.integer(x) else trimws(as.character(x))
    if (length(x) != 1L || is.na(x)) return("")
    n <- suppressWarnings(as.numeric(x))
    if (is.na(n)) x else format(n, scientific = FALSE, trim = TRUE)
  }
  any(vapply(names(vals), function(f) norm(vals[[f]], f) != norm(row[[f]], f), logical(1)))
}

auto_tab_sets <- function(opts, members = NA) {
  m <- auto_members_parse(members)
  m <- m$set[order(m$block)]
  out <- c(GetOrganelle = NA_character_, MitoFinder = NA_character_, MitoZ = NA_character_)
  dropped <- character(0)
  if (length(m)) {
    for (a in names(out)) {
      s <- m[m %in% opts$assemble_opts[opts$assembler %in% a]]
      if (length(s)) out[a] <- s[1]
      dropped <- c(dropped, s[-1])
    }
  } else {
    out["GetOrganelle"] <- c(opts$assemble_opts[opts$assembler %in% "GetOrganelle"], NA)[1]
  }
  attr(out, "dropped") <- dropped
  out
}
