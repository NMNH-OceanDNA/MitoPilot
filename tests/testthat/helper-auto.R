auto_test_db <- function(dir) {
  mapping <- file.path(dir, "mapping.csv")
  utils::write.csv(
    data.frame(ID = "S1", Taxon = "Danio rerio",
               R1 = "S1_R1.fastq.gz", R2 = "S1_R2.fastq.gz"),
    mapping, row.names = FALSE
  )
  db <- file.path(dir, ".sqlite")
  suppressWarnings(new_db(db_path = db, mapping_fn = mapping))
  db
}

auto_add_set <- function(con, name, assembler = "GetOrganelle", max_paths = 10L,
                         mitoz_clade = NA_character_) {
  DBI::dbExecute(con, "INSERT INTO assemble_opts (assemble_opts, assembler, max_paths, mitoz_clade)
                       VALUES (?, ?, ?, ?)",
                 params = list(name, assembler, max_paths, mitoz_clade))
}

auto_pick_db <- function(dir) {
  mapping <- file.path(dir, "mapping.csv")
  utils::write.csv(
    data.frame(ID = c("S1", "S2"), Taxon = "Danio rerio",
               R1 = c("S1_R1.fastq.gz", "S2_R1.fastq.gz"), R2 = c("S1_R2.fastq.gz", "S2_R2.fastq.gz")),
    mapping, row.names = FALSE
  )
  db <- file.path(dir, ".sqlite")
  suppressWarnings(new_db(db_path = db, mapping_fn = mapping))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  auto_add_set(con, "mf", "MitoFinder")
  auto_add_set(con, "mz", "MitoZ", mitoz_clade = "Chordata")
  auto_add_set(con, "go2", "GetOrganelle")
  auto_add_set(con, "auto1", "Auto")
  DBI::dbExecute(con, "UPDATE assemble_opts SET auto_members = '1=default;2=mf;3=mz;4=go2', auto_next_block = 5
                       WHERE assemble_opts = 'auto1'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 2, assemble_lock = 0, paths = 1,
                       topology = 'circular', blast_accession = 'ACCS'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = 'auto1', auto_set = 'auto1', paths = 3,
                       topology = 'circular;linear', assemble_notes = '' WHERE ID = 'S2'")
  asm <- data.frame(
    ID = c("S1", "S2", "S2", "S2", "S2"), path = c(1L, 101L, 102L, 201L, 201L),
    scaffold = c(1L, 1L, 1L, 1L, 2L), topology = c("circular", "circular", "circular", "linear", "linear"),
    length = c(16500L, 16500L, 16400L, 12000L, 4000L), ignore = 0L,
    depth = c("10 10", "100 200", "50 50", "#40 #60", "20 20"), sequence = "ACGT"
  )
  DBI::dbAppendTable(con, "assemblies", asm)
  fill_contig_hashes(con)
  DBI::dbAppendTable(con, "assembly_blast", data.frame(
    ID = c("S1", "S2", "S2", "S2"), path = c(1L, 101L, 102L, 201L),
    blast_accession = c("ACCS", "ACCS", "ACCS", "ACC2"),
    blast_species = c("Danio rerio", "Danio rerio", "Danio rerio", "Danio kyathit"),
    blast_pident = c(100, 99.5, 98, 97.2)
  ))
  DBI::dbExecute(con, "DELETE FROM annotate")
  DBI::dbAppendTable(con, "annotate", data.frame(
    ID = c("S1", "S2", "S2", "S2", "S2", "S2"), path = c(1L, 1L, 101L, 102L, 201L, 201L),
    scaffold = c(1L, 1L, 1L, 1L, 1L, 2L), annotate_switch = 1L, annotate_lock = 0L,
    annotate_opts = "default"
  ))
  DBI::dbAppendTable(con, "blast_ref_candidates", data.frame(
    ID = "S2", path = c(101L, 201L, 201L), scaffold = 1L, rank = c(1L, 1L, 2L),
    accession = c("ACCS", "ACC2", "ACC3")
  ))
  DBI::dbAppendTable(con, "export", data.frame(ID = "S2", path = 101L, scaffold = 1L))
  DBI::dbExecute(con, "INSERT INTO auto_candidates (ID, assemble_opts, block, status, notes)
                       VALUES ('S2', 'default', 1, 'ok', NULL), ('S2', 'mf', 2, 'ok', NULL),
                              ('S2', 'mz', 3, 'failed', 'failed assembly')")
  out <- file.path(dir, "out")
  auto_dir <- file.path(out, "S2", "assemble", "auto1")
  for (a in c("ACCS", "ACC2", "ACC3", "ACC9")) {
    dir.create(file.path(auto_dir, paste0("blast_ref_", a)), recursive = TRUE)
    writeLines("{}", file.path(auto_dir, paste0("blast_ref_", a), "remote_blast_ref.json"))
  }
  for (f in c("blast_db_VERSION.txt", "blast_genbank_101.txt", "blast_genbank_201.txt")) {
    writeLines("x", file.path(auto_dir, f))
  }
  for (p in c("default", "mf", "mz")) dir.create(file.path(out, "S2", "assemble", p), recursive = TRUE)
  for (f in c("S2_assembly_101.fasta", "S2_assembly_102.fasta")) {
    writeLines(">S2.101.1", file.path(out, "S2", "assemble", "default", f))
  }
  writeLines(">S2.201.1", file.path(out, "S2", "assemble", "mf", "S2_assembly_201.fasta"))
  # left by an earlier plain run of mf
  writeLines(">S2.1.1", file.path(out, "S2", "assemble", "mf", "S2_assembly_1.fasta"))
  dir.create(file.path(out, "S1", "assemble", "default"), recursive = TRUE)
  writeLines(">S1.1.1", file.path(out, "S1", "assemble", "default", "S1_assembly_1.fasta"))
  list(con = con, out = out)
}

# shapes: contigs per method (NA failed, 0 ok with no contigs); paths: paths per method (default 1)
auto_carry_db <- function(dir, shapes, annotated = FALSE, paths = list()) {
  ids <- names(shapes)
  mapping <- file.path(dir, "mapping.csv")
  utils::write.csv(
    data.frame(ID = ids, Taxon = "Danio rerio",
               R1 = paste0(ids, "_R1.fastq.gz"), R2 = paste0(ids, "_R2.fastq.gz")),
    mapping, row.names = FALSE
  )
  db <- file.path(dir, ".sqlite")
  suppressWarnings(new_db(db_path = db, mapping_fn = mapping))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  withr::defer(DBI::dbDisconnect(con), envir = parent.frame())
  n <- max(lengths(shapes))
  sets <- paste0("m", seq_len(n))
  for (s in sets) auto_add_set(con, s)
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 2, assemble_lock = 0")
  # one multi-method set per method count: auto1 has all n methods, auto<L>m the first L
  for (L in unique(lengths(shapes))) {
    nm <- if (L == n) "auto1" else paste0("auto", L, "m")
    auto_add_set(con, nm, "Auto")
    DBI::dbExecute(con, "UPDATE assemble_opts SET auto_members = ?, auto_next_block = ? WHERE assemble_opts = ?",
                   params = list(paste0(seq_len(L), "=", sets[seq_len(L)], collapse = ";"), L + 1L, nm))
    for (id in ids[lengths(shapes) == L]) {
      DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = ?, auto_set = ? WHERE ID = ?", params = list(nm, nm, id))
    }
  }
  DBI::dbExecute(con, "DELETE FROM annotate")
  for (id in ids) {
    for (b in seq_along(shapes[[id]])) {
      k <- shapes[[id]][b]
      DBI::dbExecute(con, "INSERT INTO auto_candidates (ID, assemble_opts, block, status, notes)
                           VALUES (?, ?, ?, ?, NULL)",
                     params = list(id, sets[b], b, if (is.na(k)) "failed" else "ok"))
      if (is.na(k) || k == 0) next
      np <- c(paths[[id]], rep(1L, n))[b]
      asm <- data.frame(ID = id, path = rep(b * 100L + seq_len(np), each = k), scaffold = rep(seq_len(k), np),
                        topology = "circular", length = 16000L, ignore = 0L, depth = "10 10", sequence = "ACGT")
      DBI::dbAppendTable(con, "assemblies", asm)
      fill_contig_hashes(con)
      DBI::dbAppendTable(con, "annotate", data.frame(
        ID = id, path = asm$path, scaffold = asm$scaffold, annotate_switch = 1L,
        annotate_lock = 0L, annotate_opts = "default"))
      if (annotated) {
        DBI::dbAppendTable(con, "annotations", data.frame(
          ID = id, path = rep(asm$path, each = 3), scaffold = rep(asm$scaffold, each = 3),
          gene = rep(c("COX1", "ND1", "rrnL"), nrow(asm)), pos1 = rep(c(1L, 2000L, 4000L), nrow(asm)),
          pos2 = rep(c(1500L, 3000L, 5000L), nrow(asm)), edited = 0L))
      }
    }
  }
  if (annotated) {
    DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
    DBI::dbExecute(con, "UPDATE annotate SET annotate_switch = 2, reviewed = 'no'")
  }
  con
}

# The SQL text of a Groovy `params.<name> = '...' + "..." + ...` assignment
nf_sql <- function(module, name) {
  nf <- readLines(app_sys("nextflow", "modules", module), warn = FALSE)
  i <- grep(paste0("^params\\.", name, "\\s*="), nf)
  j <- i
  while (grepl("\\+\\s*$", nf[j]) || grepl("^\\s*//", nf[j])) j <- j + 1
  body <- nf[i:j][!grepl("^\\s*//", nf[i:j])]
  lit <- unlist(regmatches(body, gregexpr("'[^']*'|\"[^\"]*\"", body)))
  paste(substr(lit, 2, nchar(lit) - 1), collapse = "")
}
