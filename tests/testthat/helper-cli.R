local_test_db <- function(env = parent.frame()) {
  td <- withr::local_tempdir(.local_envir = env)
  mapping <- file.path(td, "mapping.csv")
  utils::write.csv(
    data.frame(ID = "S1", Taxon = "Danio rerio",
               R1 = "S1_R1.fastq.gz", R2 = "S1_R2.fastq.gz"),
    mapping, row.names = FALSE
  )
  db <- file.path(td, ".sqlite")
  new_db(db_path = db, mapping_fn = mapping,
         fetch_geome = FALSE, fetch_gbif = FALSE, fetch_ncbi = FALSE)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  withr::defer(DBI::dbDisconnect(con), envir = env)
  con
}

local_test_db_userasmb <- function(annot = FALSE, env = parent.frame()) {
  td <- withr::local_tempdir(.local_envir = env)
  mapping <- file.path(td, "mapping.csv")
  utils::write.csv(
    data.frame(ID = "S1", Taxon = "Danio rerio", R1 = "a", R2 = "b",
               Assembly = "s1.fasta", Topology = "linear"),
    mapping, row.names = FALSE
  )
  db <- file.path(td, ".sqlite")
  new_db_userAsmb(db_path = db, mapping_fn = mapping,
                  fetch_geome = FALSE, fetch_gbif = FALSE, fetch_ncbi = FALSE)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  withr::defer(DBI::dbDisconnect(con), envir = env)
  if (annot) {
    DBI::dbExecute(con, "CREATE TABLE gene_name_map (raw_name TEXT NOT NULL, feature_type TEXT NOT NULL DEFAULT '', PRIMARY KEY (raw_name, feature_type))")
    DBI::dbExecute(con, "UPDATE annotate_opts SET run_tools = 0, coverage_trim = 0, start_gene = NULL WHERE annotate_opts = 'default'")
  }
  con
}

local_userasmb_project <- function(annot = FALSE, env = parent.frame()) {
  con <- local_test_db_userasmb(annot, env)
  path <- dirname(con@dbname)
  writeLines(readLines(app_sys("config.local")), file.path(path, ".config"))
  list(con = con, path = path, dir_out = file.path(path, "out"))
}

local_project_fixture <- function(ids = "A", on_disk = character(),
                                  annotate_units = NULL, executor = "local",
                                  assembled = FALSE, depth = 80, topology = "circular",
                                  annotated = FALSE, warnings = 0,
                                  env = parent.frame()) {
  con <- local_test_db(env)
  path <- dirname(con@dbname)
  cfg <- sub("executor = 'local'", sprintf("executor = '%s'", executor),
             readLines(app_sys("config.local")), fixed = TRUE)
  writeLines(cfg, file.path(path, ".config"))
  dir_out <- file.path(path, "out")
  dir.create(dir_out)
  tmpl <- DBI::dbGetQuery(con, "SELECT * FROM assemble")
  ann <- DBI::dbGetQuery(con, "SELECT * FROM annotate")
  DBI::dbExecute(con, "DELETE FROM assemble")
  DBI::dbExecute(con, "DELETE FROM annotate")
  asm <- tmpl[rep(1, length(ids)), ]
  asm$ID <- ids
  if (annotated) assembled <- TRUE
  if (assembled) {
    asm$assemble_switch <- 2
    asm$topology <- rep_len(topology, length(ids))
  }
  if (annotated) asm$assemble_lock <- 1
  DBI::dbAppendTable(con, "assemble", asm)
  for (tb in c("preprocess", "samples")) {
    base <- DBI::dbGetQuery(con, paste("SELECT * FROM", tb))
    if (nrow(base) == 0 || identical(base$ID, ids)) next
    DBI::dbExecute(con, paste("DELETE FROM", tb))
    new <- base[rep(1, length(ids)), ]
    new$ID <- ids
    DBI::dbAppendTable(con, tb, new)
  }
  units <- annotate_units %||% data.frame(ID = ids, path = 1, scaffold = 1)
  asmbl <- data.frame(units, ignore = 0)
  if (assembled) {
    d <- rep_len(depth, nrow(units))
    asmbl$topology <- rep_len(topology, nrow(units))
    asmbl$depth <- ifelse(is.na(d), NA_character_, vapply(d, function(x) paste(rep(x, 5), collapse = " "), ""))
  }
  DBI::dbAppendTable(con, "assemblies", asmbl)
  if (annotated && is.null(annotate_units)) annotate_units <- units
  if (!is.null(annotate_units)) {
    a <- ann[rep(1, nrow(units)), ]
    a[c("ID", "path", "scaffold")] <- units[c("ID", "path", "scaffold")]
    if (annotated) {
      a$annotate_switch <- 2
      a$warnings <- rep_len(warnings, nrow(a))
      a$problematic <- "no"
      a$partial <- "no"
    }
    DBI::dbAppendTable(con, "annotate", a)
  }
  for (u in which(units$ID %in% on_disk)) {
    d <- file.path(dir_out, units$ID[u], "assemble", "default")
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    file.create(file.path(d, paste0(units$ID[u], "_assembly_", units$path[u], ".fasta")))
  }
  list(con = con, path = path, dir_out = dir_out)
}

local_export_fixture <- function(group = "g1", ids = "A", ..., env = parent.frame()) {
  f <- local_project_fixture(ids, annotated = TRUE, ..., env = env)
  DBI::dbExecute(f$con, "UPDATE annotate SET annotate_lock = 1")
  assign_export_group(f$con, DBI::dbGetQuery(f$con, "SELECT ID, path, scaffold FROM annotate"), group)
  f
}

db_dump <- function(con) {
  tb <- setdiff(DBI::dbListTables(con), "sqlite_sequence")
  lapply(stats::setNames(nm = tb), function(t) DBI::dbReadTable(con, t))
}

opts <- function(f, ...) invisible(suppressMessages(cli_cmd_opts(c(..., "--project", f$path))))

# Curation thresholds as projects made before 1.6.0 store them: no rule set version
old_curate_params <- function(target = "fish_mito") {
  p <- do.call(paste0("params_", target), list())
  p$ruleset_version <- NULL
  as.character(jsonlite::toJSON(p))
}

# A project whose settings tables predate most of today's columns, with old stored
# values, brought up to date by backwards_compatibility()
local_old_project <- function(env = parent.frame()) {
  f <- local_project_fixture("A", annotate_units = data.frame(ID = "A", path = 1, scaffold = 1), env = env)
  keep <- list(
    assemble_opts = c("assemble_opts", "params", "cpus", "memory", "getOrganelle", "seeds_db", "labels_db",
                      "assembler", "mitofinder_db", "mitofinder"),
    annotate_opts = c("annotate_opts", "params", "cpus", "memory", "mitos_opts", "ref_db", "ref_dir", "use_mitos",
                      "use_trnaScan", "trnaScan_opts", "use_arwen", "arwen_opts", "start_gene"),
    curate_opts = c("curate_opts", "params", "cpus", "memory", "max_blast_hits", "ref_db", "ref_dir", "target")
  )
  for (t in names(keep)) {
    for (c in setdiff(DBI::dbListFields(f$con, t), keep[[t]])) DBI::dbExecute(f$con, sprintf("ALTER TABLE %s DROP COLUMN %s", t, c))
  }
  for (t in c("blast_opts", "orf_opts")) DBI::dbExecute(f$con, paste("DROP TABLE", t))
  DBI::dbExecute(f$con, "UPDATE curate_opts SET params = ?", params = list(old_curate_params()))
  DBI::dbExecute(f$con, "UPDATE annotate_opts SET ref_db = 'Metazoa_RefSeq235'")
  DBI::dbExecute(f$con, "UPDATE pre_opts SET cpus = 6.5")
  suppressMessages(backwards_compatibility(f$path, executor = "local", update_config = FALSE))
  f
}
