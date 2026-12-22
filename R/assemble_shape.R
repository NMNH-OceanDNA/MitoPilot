# Classify each sample's assembly: single, fragmented, multi_path, both, or other.
# Counts non-ignored contigs only. Path 0 is a scaffold when the sample's own output is one
# path in several contigs, else a consensus of several paths (trim or resolve). joined_from is
# read from the stored join note (join_notes, or assemble_notes for an app-built join).
assemble_shape <- function(con, ids = NULL) {
  f <- DBI::dbListFields(con, "assemble")
  cols <- c("ID", "assemble_switch", intersect(c("join_notes", "assemble_notes", "auto_set"), f))
  a <- DBI::dbGetQuery(con, paste("SELECT", paste(cols, collapse = ", "), "FROM assemble"))
  if (!is.null(ids)) a <- a[a$ID %in% ids, , drop = FALSE]
  r <- DBI::dbGetQuery(con, "SELECT ID, path, ignore FROM assemblies")
  r <- r[r$ID %in% a$ID, , drop = FALSE]
  r$ignore <- ifelse(is.na(r$ignore), 0L, r$ignore)
  live <- r[r$ignore == 0, , drop = FALSE]
  pc <- unique(live[c("ID", "path")])
  pc$n <- as.integer(table(paste(live$ID, live$path))[paste(pc$ID, pc$path)])
  pc <- pc[order(pc$ID, pc$path), , drop = FALSE]
  by_id <- split(pc, pc$ID)
  raw <- r[r$path > 0, , drop = FALSE]
  raw_paths <- split(raw$path, raw$ID)
  note_n <- function(x) {
    if (is.na(x)) return(NA_integer_)
    m <- regmatches(x, regexpr("(^|\\[Assembly edited: )Joined [0-9]+ (scaffolds|contigs)", x))
    if (length(m)) as.integer(sub("^.*Joined ([0-9]+) .*$", "\\1", m)) else NA_integer_
  }
  unpicked <- auto_unpicked(con, a$ID)

  out <- lapply(seq_len(nrow(a)), function(i) {
    id <- a$ID[i]
    p <- by_id[[id]]
    if (is.null(p)) p <- data.frame(path = integer(0), n = integer(0))
    n_paths <- nrow(p)
    max_c <- if (n_paths) max(p$n) else 0L
    shown <- shown_path(p$path, if (is.null(a$auto_set)) NA else a$auto_set[i])
    rp <- raw_paths[[id]]
    p0 <- if (scaffold_join_eligible(data.frame(path = as.numeric(rp)))) "Scaffold" else "Consensus"
    per <- if (n_paths) paste0(ifelse(p$path == 0, p0, paste("Path", shown)), ": ", p$n,
                               ifelse(p$n == 1, " contig", " contigs"), collapse = "; ") else ""
    joined <- NA_integer_
    if (0 %in% p$path) {
      joined <- note_n(a$join_notes[i] %||% NA_character_)
      if (is.na(joined)) joined <- note_n(a$assemble_notes[i] %||% NA_character_)
    }
    shape <- if (n_paths == 0 || !isTRUE(a$assemble_switch[i] == 2) || id %in% unpicked) "other"
             else if (n_paths == 1) (if (max_c == 1) "single" else "fragmented")
             else (if (max_c == 1) "multi_path" else "both")
    list(ID = id, n_paths = as.integer(n_paths), max_contigs = as.integer(max_c),
         per_path = per, joined_from = joined, shape = shape)
  })
  if (!length(out)) {
    return(data.frame(ID = character(0), n_paths = integer(0), max_contigs = integer(0),
                      per_path = character(0), joined_from = integer(0), shape = character(0)))
  }
  as.data.frame(dplyr::bind_rows(out))
}

assemble_shape_tags <- function(shape_row, h = assemble_shape_help()) {
  pill <- function(txt, cls = "mp-pill-warning", title = NULL) {
    paste0("<span class='mp-pill ", cls, "'",
           if (!is.null(title)) paste0(" title=\"", htmltools::htmlEscape(title, attribute = TRUE), "\""), ">", txt, "</span>")
  }
  s <- shape_row$shape
  tags <- switch(s,
    fragmented = pill(paste(shape_row$max_contigs, "contigs"), title = h$contigs),
    multi_path = pill(paste(shape_row$n_paths, "paths"), title = h$paths),
    both = c(pill(paste(shape_row$n_paths, "paths"), title = h$paths), pill("fragmented", title = shape_row$per_path)),
    single = if (grepl("^Scaffold:", shape_row$per_path))
      pill(if (is.na(shape_row$joined_from)) "scaffold" else paste("scaffold of", shape_row$joined_from, "contigs"),
           "mp-pill-neutral", h$scaffold)
    else if (grepl("^Consensus:", shape_row$per_path))
      pill("consensus", "mp-pill-neutral", h$consensus),
    NULL)
  paste(tags, collapse = " ")
}

assemble_shape_classes <- function(shape) {
  switch(shape,
    single = "mp-shape-single",
    fragmented = "mp-shape-fragmented",
    multi_path = "mp-shape-multipath",
    both = "mp-shape-fragmented mp-shape-multipath",
    "mp-shape-other")
}

# Adds shape, shape_tags (html) and shape_class (row filter classes) to a table, beside length.
assemble_shape_join <- function(df, con) {
  s <- assemble_shape(con, df$ID)
  h <- assemble_shape_help()
  s$shape_tags <- vapply(seq_len(nrow(s)), function(i) assemble_shape_tags(s[i, ], h), "")
  s$shape_class <- vapply(s$shape, assemble_shape_classes, "", USE.NAMES = FALSE)
  out <- dplyr::left_join(df, s[c("ID", "shape", "shape_tags", "shape_class")], by = "ID")
  out$shape[is.na(out$shape)] <- "other"
  out$shape_tags[is.na(out$shape_tags)] <- ""
  out$shape_class[is.na(out$shape_class)] <- "mp-shape-other"
  q <- out[["blast_switch"]] %in% 1 & out[["assemble_switch"]] %in% c(2, 3)
  out$shape_tags[q] <- trimws(paste(out$shape_tags[q], paste0(
    "<span class='mp-pill mp-pill-neutral' title=\"Runs on the next update. Cancel it in the assembly details.\">",
    "GenBank search queued</span>")))
  dplyr::relocate(out, shape_tags, .after = length)
}

# TRUE for rows with at least one shape class among the picked filter values.
assemble_shape_keep <- function(shape_class, sel) {
  vapply(strsplit(shape_class, " ", fixed = TRUE),
         function(x) any(sub("mp-shape-", "", x, fixed = TRUE) %in% sel), logical(1))
}

# Remove the app's own "[Assembly edited: ...]" note from the Notes box
strip_edit_note <- function(x) stringr::str_remove_all(x, "\\[Assembly edited:[^\\]]*\\]\\s*")

strip_path_note <- function(x) {
  x <- stringr::str_remove(x, "Unable to resolve single assembly from reads")
  stringr::str_trim(stringr::str_remove(x, "Assembler found \\d+ alternative versions of the genome \\(paths\\)[^.]*\\. Review and keep one\\."))
}
