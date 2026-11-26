# Shiny-free reads and writes of the per-project settings sets, shared by the
# settings windows and the command line. Callers own transactions and lock checks.

.opts_stage_row <- function(con, stage) {
  st <- opts_stages(opts_project_type(list(con = con)))
  row <- st[st$stage == stage, , drop = FALSE]
  if (nrow(row) == 0) stop(sprintf("Unknown settings stage '%s' for this project.", stage), call. = FALSE)
  row
}

.opts_q <- function(con, x) as.character(DBI::dbQuoteIdentifier(con, x))

# Export settings shared by every header template, stored on the 'default' row
OPTS_EXPORT_SHARED <- c("start_aa", "stop_aa", "ident_pct", "aa_alignments", "gene_export")

#' @noRd
valid_opts_set_name <- function(x) {
  is.character(x) && length(x) == 1 && !is.na(x) && grepl("^[A-Za-z0-9._-]+$", x)
}

#' Sets of one stage with the number of samples (or units) using each
#' @return data.frame `set`, `n_samples`; for export `set`, `active`
#' @noRd
list_opts_sets <- function(con, stage, project_type) {
  st <- opts_stages(project_type)
  st <- st[st$stage == stage, , drop = FALSE]
  if (nrow(st) == 0) stop(sprintf("Unknown settings stage '%s' for this project.", stage), call. = FALSE)
  if (stage == "export") {
    sets <- list_export_templates(con)
    return(data.frame(set = sets, active = sets == export_last_template(con), stringsAsFactors = FALSE))
  }
  key <- .opts_q(con, st$table)
  DBI::dbGetQuery(con, sprintf(
    "SELECT t.%1$s AS \"set\", COUNT(s.ID) AS n_samples FROM %2$s t LEFT JOIN %3$s s ON s.%1$s = t.%1$s GROUP BY t.%1$s ORDER BY t.%1$s",
    key, key, .opts_q(con, st$sample_table)
  ))
}

#' Values of a stored set keyed by registry key, or NULL when it does not exist
#' @noRd
get_opts_set <- function(con, stage, name) {
  st <- .opts_stage_row(con, stage)
  reg <- opts_registry(opts_project_type(list(con = con)))
  reg <- reg[reg$stage == stage, ]
  if (stage == "export") {
    if (!name %in% list_export_templates(con)) return(NULL)
    h <- get_export_opts(con, name)
    o <- get_export_opts(con, "default")
    return(c(h[c("fasta_header", "fasta_header_gene")],
             o[OPTS_EXPORT_SHARED]))
  }
  row <- DBI::dbGetQuery(con, sprintf("SELECT * FROM %s WHERE %s = ?", .opts_q(con, st$table), .opts_q(con, st$table)),
                         params = list(name))
  if (nrow(row) == 0) return(NULL)
  out <- list()
  for (i in seq_len(nrow(reg))) {
    k <- reg$key[i]
    if (!is.na(reg$column[i])) out[k] <- list(row[[reg$column[i]]])
  }
  if (stage %in% c("annotate", "curate")) out$ref_dir <- row$ref_dir
  if (stage == "pre") out$dedup <- grepl("(^|\\s)--dedup(\\s|$)", row$fastp)
  if (stage == "curate") {
    out$genetic_code <- if (is.na(row$genetic_code)) "auto" else as.character(row$genetic_code)
    out$custom_db <- if (curate_db_is_custom(row$ref_db)) file.path(row$ref_dir, row$ref_db) else ""
  }
  out
}

#' Units or IDs using a set, with `locked` and `finished`
#' @noRd
opts_set_users <- function(con, stage, name) {
  st <- .opts_stage_row(con, stage)
  if (stage == "export") {
    return(data.frame(ID = character(), locked = logical(), finished = logical()))
  }
  key <- if (st$by_unit) "s.ID AS ID, s.path AS path, s.scaffold AS scaffold" else "s.ID AS ID"
  sw <- st$switch_stage
  join <- if (st$sample_table == sw) "" else sprintf("JOIN %s w ON w.ID = s.ID", .opts_q(con, sw))
  w <- if (st$sample_table == sw) "s" else "w"
  d <- DBI::dbGetQuery(con, sprintf(
    "SELECT %s, %s.%s AS sw, %s.%s AS lk FROM %s s %s WHERE s.%s = ?",
    key, w, .opts_q(con, paste0(sw, "_switch")), w, .opts_q(con, paste0(sw, "_lock")),
    .opts_q(con, st$sample_table), join, .opts_q(con, st$table)
  ), params = list(name))
  d$locked <- !is.na(d$lk) & d$lk == 1
  d$finished <- d$locked | (!is.na(d$sw) & d$sw == 2)
  d[setdiff(names(d), c("sw", "lk"))]
}

.opts_upsert <- function(con, table, name, cols) {
  q <- function(x) .opts_q(con, x)
  nm <- c(table, names(cols))
  sql <- sprintf(
    "INSERT INTO %s (%s) VALUES (%s) ON CONFLICT(%s) DO UPDATE SET %s",
    q(table), paste(q(nm), collapse = ", "), paste(rep("?", length(nm)), collapse = ", "),
    q(table), paste(sprintf("%1$s = excluded.%1$s", q(names(cols))), collapse = ", ")
  )
  DBI::dbExecute(con, sql, params = c(list(name), unname(cols)))
}

# TRUE when a curation set's stored thresholds are those of rule set `target`
.opts_params_current <- function(params, target) {
  if (!isTRUE(target %in% names(RULESET_MAP))) return(TRUE)
  p <- do.call(paste0("params_", target), list())
  isTRUE(params %in% c(as.character(jsonlite::toJSON(p)), as.character(jsonlite::toJSON(p, auto_unbox = TRUE))))
}

#' Save a set; `cols` is the output of `opts_derive()`. Returns the stored row.
#' @noRd
save_opts_set <- function(con, stage, name, cols) {
  st <- .opts_stage_row(con, stage)
  if (stage == "export") {
    .opts_upsert(con, "export_opts", name, cols[c("fasta_header", "fasta_header_gene")])
    .opts_upsert(con, "export_opts", "default",
                 cols[OPTS_EXPORT_SHARED])
    row <- DBI::dbGetQuery(con, "SELECT * FROM export_opts WHERE export_opts = ?", params = list(name))
    if (nrow(row) == 0) stop("Could not save export settings.", call. = FALSE)
    return(row)
  }
  cols <- cols[names(cols) != st$table]
  .opts_upsert(con, st$table, name, cols)
  if (stage == "curate") {
    params <- do.call(paste0("params_", cols$target), list())
    DBI::dbExecute(con, "UPDATE curate_opts SET params = ? WHERE curate_opts = ?",
                   params = list(as.character(jsonlite::toJSON(params, auto_unbox = TRUE)), name))
  }
  DBI::dbGetQuery(con, sprintf("SELECT * FROM %s WHERE %s = ?", .opts_q(con, st$table), .opts_q(con, st$table)),
                  params = list(name))
}

#' Point samples (or units) at a set and queue them
#'
#' `units`: character IDs or a data frame with `ID` for assemble-side stages;
#' a data frame `ID, path, scaffold` for annotate-side stages. Ignored for export.
#' @return list(assigned = data frame of the units updated, no_output = IDs)
#' @noRd
assign_opts_set <- function(con, stage, name, units, dir_out = NULL) {
  st <- .opts_stage_row(con, stage)
  if (stage == "export") {
    export_set_last_template(con, name)
    return(list(assigned = data.frame(ID = character()), no_output = character()))
  }
  if (is.character(units)) {
    if (st$by_unit) stop("Annotate-side stages need units with ID, path, and scaffold.", call. = FALSE)
    units <- data.frame(ID = units, stringsAsFactors = FALSE)
  }
  key <- if (st$by_unit) UNIT_KEY else "ID"
  units <- unique(as.data.frame(units)[key])
  none <- list(assigned = units, no_output = character())
  if (nrow(units) == 0) return(none)
  prior <- if (stage == "assemble") {
    p <- DBI::dbGetQuery(con, "SELECT ID, assemble_opts FROM assemble")
    p[p$ID %in% units$ID, , drop = FALSE]
  }
  upd <- units
  upd[[st$table]] <- name
  update_rows(con, st$sample_table, upd, key)
  set_unit_state(con, st$switch_stage, units, 1)
  if (stage == "curate") .sync_sample_genetic_codes(con, ids = units$ID)
  if (!is.null(prior) && length(dir_out) == 1L && !is.na(dir_out) && nzchar(dir_out)) {
    miss <- !is.na(prior$assemble_opts) & prior$assemble_opts != name & !dir.exists(assemble_out_dir(dir_out, prior$ID, name))
    none$no_output <- prior$ID[miss]
  }
  none
}
