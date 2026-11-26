opts_proj_set <- function(env = parent.frame()) {
  list(
    reads = list(con = local_test_db(env)),
    userAsmb = list(con = local_test_db_userasmb(env = env)),
    userAnnot = list(con = local_test_db_userasmb(annot = TRUE, env = env))
  )
}

opts_excluded <- list(
  assemble_opts = c("maptoref_ref", "maptoref_topology"),
  annotate_opts = "ref_dir",
  curate_opts = c("params", "ref_dir", "ref_db")
)

test_that("registry matches the database", {
  projs <- opts_proj_set()
  for (pt in names(projs)) {
    con <- projs[[pt]]$con
    stages <- opts_stages(pt)
    reg <- opts_registry(pt)
    for (i in seq_len(nrow(stages))) {
      tbl <- stages$table[i]
      skip <- c(tbl, opts_excluded[[tbl]], if (tbl == "annotate_opts" && pt != "userAnnot") "run_tools")
      fields <- setdiff(DBI::dbListFields(con, tbl), skip)
      cols <- reg$column[reg$stage == stages$stage[i] & !is.na(reg$column)]
      expect_setequal(cols, fields)
    }
    expect_equal(opts_project_type(projs[[pt]]), pt)
  }
})

test_that("registry default equals seeded default row", {
  projs <- opts_proj_set()
  for (pt in names(projs)) {
    con <- projs[[pt]]$con
    stages <- opts_stages(pt)
    for (i in seq_len(nrow(stages))) {
      tbl <- stages$table[i]
      name <- if (pt != "reads" && tbl == "assemble_opts") "user" else "default"
      row <- DBI::dbGetQuery(con, sprintf("SELECT * FROM %s WHERE %s = '%s'", tbl, tbl, name))
      d <- opts_derive(stages$stage[i], list(), projs[[pt]])
      for (col in setdiff(names(d), "params")) {
        expect_identical(d[[col]], row[[col]], info = paste(pt, tbl, col))
      }
    }
  }
})

test_that("strict check refuses out of range", {
  proj <- list(con = local_test_db())
  r <- opts_check("blast", list(max_target_seqs = 500), proj)
  expect_length(r, 1)
  expect_match(r, "1 to 50")
  r <- opts_check("pre", list(cpus = 0), proj)
  expect_length(r, 1)
  expect_match(r, "at least 1")
  r <- opts_check("pre", list(cpus = "many"), proj)
  expect_length(r, 1)
  expect_match(r, "int")
  expect_length(opts_check("pre", list(cpus = 8, dedup = TRUE), proj), 0)
  expect_match(opts_check("curate", list(genetic_code = "7"), proj), "not a valid choice")
})

test_that("unknown key lists valid keys", {
  proj <- list(con = local_test_db())
  expect_match(opts_check("pre", list(cpu = 4), proj), "cpus")
  expect_match(opts_check("nope", list(), proj), "Unknown settings stage")
})

test_that("wrong project type", {
  expect_false("circularize" %in% opts_stages("reads")$stage)
  expect_true("circularize" %in% opts_stages("userAsmb")$stage)
  reg <- opts_registry("userAsmb")
  expect_setequal(reg$key[reg$stage == "assemble"], c("min_assembly_length", "join_scaffolds"))
  expect_false("run_tools" %in% opts_registry("userAsmb")$key)
  expect_true("run_tools" %in% opts_registry("userAnnot")$key)
})

test_that("app checks verbatim", {
  proj <- list(con = local_test_db())
  r <- opts_check("blast", list(taxids = "7711;x"), proj, strict = FALSE)
  expect_identical(r, paste0(
    "Enter comma-separated numeric NCBI taxon IDs (e.g. 7711 or ",
    "7711,6656), or leave the field blank. Look up IDs at ",
    "https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi"))
  r <- opts_check("assemble", list(assembler = "MapToRef", maptoref = "a'b"), proj, strict = FALSE)
  expect_match(r, "so they cannot contain a quote, dollar sign, backtick, or backslash.", fixed = TRUE)
  expect_length(opts_check("assemble", list(assembler = "GetOrganelle", maptoref = "a'b"), proj, strict = FALSE), 0)
  expect_match(opts_check("curate", list(target = "nope"), proj, strict = FALSE), "Select a curation ruleset")
  expect_match(opts_check("curate", list(custom_db = "/no/such/db"), proj, strict = FALSE),
               "not a curation database folder")
  expect_length(opts_check("pre", list(cpus = 0), proj, strict = FALSE), 0)
  expect_identical(opts_check("curate", list(custom_db = NA_character_), proj, strict = FALSE),
                   "'' is not a curation database folder (no featureProt folder found).")
  expect_length(opts_check("curate", list(custom_db = ""), proj, strict = FALSE), 0)
  na <- opts_derive("curate", list(custom_db = NA_character_), proj)
  expect_identical(na$ref_db, "Metazoa_RefSeq235")
  expect_false("custom_db" %in% names(na))
})

test_that("find-mito and user-annotation checks", {
  asmb <- list(con = local_test_db_userasmb())
  expect_match(opts_check("find-mito", list(attempt = 1, mitofinder_db = "/no/such.gb"), asmb, strict = FALSE),
               "MitoFinder, which needs")
  expect_length(opts_check("find-mito", list(attempt = 0), asmb, strict = FALSE), 0)
  annot <- list(con = local_test_db_userasmb(annot = TRUE))
  expect_match(opts_check("annotate", list(run_tools = 1, use_mitos = 0), annot, strict = FALSE),
               "at least one tool")
  expect_length(opts_check("annotate", list(run_tools = 1, use_mitos = 1), annot, strict = FALSE), 0)
  expect_length(opts_check("annotate", list(run_tools = 1, use_mitos = 0), asmb, strict = FALSE), 0)
})

test_that("derive", {
  proj <- list(con = local_test_db())
  f <- opts_derive("pre", list(fastp = "--a --dont_eval_duplication --dedup", dedup = TRUE), proj)$fastp
  expect_equal(lengths(regmatches(f, gregexpr("--dedup", f))), 1)
  expect_false(grepl("--dont_eval_duplication", f))
  expect_identical(opts_derive("blast", list(remote_blast = FALSE, entrez_query = "x"), proj)$entrez_query,
                   "mitochondrion[Location]")
  expect_identical(opts_derive("blast", list(remote_blast = TRUE, entrez_query = "x"), proj)$entrez_query, "x")
  expect_identical(opts_derive("curate", list(genetic_code = "auto"), proj)$genetic_code, NA_integer_)
  expect_identical(opts_derive("curate", list(genetic_code = 5), proj)$genetic_code, 5L)
  a <- opts_derive("assemble", list(maptoref = " ", maptoref_mapper = "bwa-aln", maptoref_consensus = ""), proj)
  expect_identical(a$maptoref, "-l 1024 -n 0.01 -o 2")
  expect_identical(a$maptoref_consensus, "-d 3 --min-BQ 20")
  expect_true(is.na(a$maptoref_ref))
  cur <- list(maptoref_mapper = "bowtie2", maptoref = "--very-sensitive-local")
  mtr <- function(mapper, flags = NULL, current = cur) {
    opts_derive("assemble", list(maptoref_mapper = mapper, maptoref = flags), proj, current)$maptoref
  }
  expect_identical(mtr("bwa-aln"), "-l 1024 -n 0.01 -o 2")
  expect_identical(mtr("bwa-aln", current = list(maptoref_mapper = "bowtie2", maptoref = "-k 19")), "-k 19")
  expect_identical(mtr("bwa-aln", "--very-sensitive-local"), "--very-sensitive-local")
  expect_identical(mtr("bowtie2", current = list(maptoref_mapper = "bowtie2", maptoref = "-l 1024 -n 0.01 -o 2")),
                   "-l 1024 -n 0.01 -o 2")
  expect_identical(mtr("bwa-aln", "--very-sensitive-local", NULL), "--very-sensitive-local")
  an <- opts_derive("annotate", list(start_gene = "", mitofinder_db = "", use_mitos = TRUE), proj)
  expect_true(is.na(an$start_gene) && is.na(an$mitofinder_db))
  expect_identical(an$use_mitos, 1L)
  expect_identical(an$run_tools, 1L)
  cur <- data.frame(cpus = 12L, memory = 16L)
  expect_identical(opts_derive("pre", list(memory = 20), proj, current = cur)$cpus, 12L)
  expect_identical(opts_derive("pre", list(memory = 20), proj, current = cur)$memory, 20L)
  c2 <- opts_derive("curate", list(custom_db = ""), proj)
  expect_identical(c2$ref_db, "Metazoa_RefSeq235")
  expect_error(opts_derive("curate", list(custom_db = "/no/such"), proj), "not a curation database")
})
