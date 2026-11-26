proj_of <- function(con) list(con = con)

roundtrip <- function(con, stage, name = "rt") {
  p <- proj_of(con)
  cols <- opts_derive(stage, list(), p)
  save_opts_set(con, stage, name, cols)
  got <- get_opts_set(con, stage, name)
  expect_equal(opts_derive(stage, got, p), cols, ignore_attr = TRUE)
}

test_that("save then get round-trips for every stage and project type", {
  con <- local_test_db()
  for (s in opts_stages("reads")$stage) roundtrip(con, s)
  con2 <- local_test_db_userasmb()
  for (s in opts_stages("userAsmb")$stage) roundtrip(con2, s)
  con3 <- local_test_db_userasmb(annot = TRUE)
  for (s in opts_stages("userAnnot")$stage) roundtrip(con3, s)
})

test_that("round trip keeps non-default values", {
  con <- local_test_db()
  p <- proj_of(con)
  cols <- opts_derive("pre", list(cpus = 9, dedup = TRUE), p)
  save_opts_set(con, "pre", "d", cols)
  expect_true(get_opts_set(con, "pre", "d")$dedup)
  cols <- opts_derive("curate", list(genetic_code = "5"), p)
  save_opts_set(con, "curate", "g", cols)
  expect_equal(get_opts_set(con, "curate", "g")$genetic_code, "5")
  expect_null(get_opts_set(con, "pre", "nope"))
})

test_that("curate params identical to app", {
  con <- local_test_db()
  p <- proj_of(con)
  for (nm in c("c1", "o'brien")) {
    save_opts_set(con, "curate", nm, opts_derive("curate", list(target = "fish_mito"), p))
    got <- DBI::dbGetQuery(con, "SELECT params FROM curate_opts WHERE curate_opts = ?", params = list(nm))$params
    expect_identical(got, as.character(jsonlite::toJSON(params_fish_mito(), auto_unbox = TRUE)))
  }
})

test_that("assign pre resets assemble switch", {
  f <- local_project_fixture(c("A", "B"))
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_switch = 2")
  DBI::dbExecute(f$con, "UPDATE annotate SET annotate_switch = 2")
  save_opts_set(f$con, "pre", "p2", opts_derive("pre", list(), proj_of(f$con)))
  r <- assign_opts_set(f$con, "pre", "p2", "A")
  expect_equal(nrow(r$assigned), 1)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT ID, pre_opts FROM preprocess ORDER BY ID")$pre_opts, c("p2", "default"))
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_switch FROM assemble ORDER BY ID")[[1]], c(1, 2))
  expect_true(all(DBI::dbGetQuery(f$con, "SELECT annotate_switch FROM annotate")[[1]] == 2))
})

test_that("assign annotate-side is per unit", {
  u <- data.frame(ID = c("A", "A"), path = c(1, 2), scaffold = c(1, 1))
  f <- local_project_fixture("A", annotate_units = u)
  save_opts_set(f$con, "orf", "o2", opts_derive("orf", list(), proj_of(f$con)))
  assign_opts_set(f$con, "orf", "o2", u[2, ])
  d <- DBI::dbGetQuery(f$con, "SELECT path, orf_opts, annotate_switch FROM annotate ORDER BY path")
  expect_equal(d$orf_opts, c("default", "o2"))
  expect_equal(d$annotate_switch[2], 1)
})

test_that("assign curate syncs genetic code", {
  f <- local_project_fixture("A", annotate_units = data.frame(ID = "A", path = 1, scaffold = 1))
  save_opts_set(f$con, "curate", "c5", opts_derive("curate", list(genetic_code = "5"), proj_of(f$con)))
  assign_opts_set(f$con, "curate", "c5", data.frame(ID = "A", path = 1, scaffold = 1))
  expect_equal(DBI::dbGetQuery(f$con, "SELECT genetic_code FROM samples WHERE ID = 'A'")[[1]], 5)
})

test_that("assign assemble reports missing output", {
  f <- local_project_fixture(c("A", "B"), on_disk = "A")
  save_opts_set(f$con, "assemble", "a2", opts_derive("assemble", list(), proj_of(f$con)))
  r <- assign_opts_set(f$con, "assemble", "a2", c("A", "B"), dir_out = f$dir_out)
  expect_setequal(r$no_output, c("A", "B"))
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_opts FROM assemble")[[1]], c("a2", "a2"))
})

test_that("export options stay on default row", {
  con <- local_test_db()
  save_opts_set(con, "export", "lab", opts_derive("export", list(start_aa = 7), proj_of(con)))
  expect_equal(DBI::dbGetQuery(con, "SELECT start_aa FROM export_opts WHERE export_opts = 'default'")[[1]], 7)
  lab <- DBI::dbGetQuery(con, "SELECT * FROM export_opts WHERE export_opts = 'lab'")
  expect_false(isTRUE(lab$start_aa == 7))
  assign_opts_set(con, "export", "lab", NULL)
  expect_true(list_opts_sets(con, "export", "reads")$active[list_opts_sets(con, "export", "reads")$set == "lab"])
})

test_that("opts_set_users flags locked and finished", {
  f <- local_project_fixture(c("A", "B", "C"))
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'A'")
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_switch = 2 WHERE ID = 'B'")
  u <- opts_set_users(f$con, "pre", "default")
  u <- u[order(u$ID), ]
  expect_equal(u$locked, c(TRUE, FALSE, FALSE))
  expect_equal(u$finished, c(TRUE, TRUE, FALSE))
  l <- list_opts_sets(f$con, "pre", "reads")
  expect_equal(l$n_samples[l$set == "default"], 3)
})

test_that("valid_opts_set_name", {
  expect_false(valid_opts_set_name("a b"))
  expect_false(valid_opts_set_name("a/b"))
  expect_false(valid_opts_set_name("o'b"))
  expect_true(valid_opts_set_name("fast_v2.1"))
})

test_that("blast taxids are normalised and find-mito blank db stored as empty", {
  con <- local_test_db()
  d <- opts_derive("blast", list(taxids = "7711, 6656 "), proj_of(con))
  expect_identical(d$taxids, "7711,6656")
  con2 <- local_test_db_userasmb()
  p2 <- proj_of(con2)
  expect_identical(opts_derive("find-mito", list(mitofinder_db = "  "), p2)$mitofinder_db, "")
  expect_true(is.na(opts_derive("find-mito", list(), p2)$mitofinder_db))
})

test_that("round trip keeps non-default ref_dir and ref_db", {
  con <- local_test_db()
  p <- proj_of(con)
  save_opts_set(con, "annotate", "a2", opts_derive("annotate", list(ref_db = "Metazoa_RefSeq89"), p))
  DBI::dbExecute(con, "UPDATE annotate_opts SET ref_dir = '/elsewhere' WHERE annotate_opts = 'a2'")
  got <- get_opts_set(con, "annotate", "a2")
  expect_equal(opts_derive("annotate", got, p)$ref_dir, "/elsewhere")
  expect_equal(opts_derive("annotate", got, p)$ref_db, "Metazoa_RefSeq89")

  save_opts_set(con, "curate", "c2", opts_derive("curate", list(), p))
  DBI::dbExecute(con, "UPDATE curate_opts SET ref_dir = '/bundled2' WHERE curate_opts = 'c2'")
  got <- get_opts_set(con, "curate", "c2")
  expect_equal(opts_derive("curate", got, p)$ref_dir, "/bundled2")

  db <- file.path(withr::local_tempdir(), "mydb")
  dir.create(file.path(db, "featureProt"), recursive = TRUE)
  save_opts_set(con, "curate", "c3", opts_derive("curate", list(custom_db = db), p))
  got <- get_opts_set(con, "curate", "c3")
  expect_equal(got$custom_db, db)
  r <- opts_derive("curate", got, p)
  expect_equal(r$ref_dir, dirname(db))
  expect_equal(r$ref_db, "mydb")
})

test_that("assign no_output ignores NA sets and works for many IDs", {
  f <- local_project_fixture(c("A", "B"))
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_opts = NULL WHERE ID = 'A'")
  save_opts_set(f$con, "assemble", "a2", opts_derive("assemble", list(), proj_of(f$con)))
  r <- assign_opts_set(f$con, "assemble", "a2", c("A", "B"), dir_out = f$dir_out)
  expect_identical(r$no_output, "B")
  expect_error(assign_opts_set(f$con, "orf", "default", "A"), "path")
})

# The calls each settings window's save observer makes, on what get_opts_set() returns
app_resave <- function(proj, stage, name) {
  con <- proj$con
  st <- .opts_stage_row(con, stage)
  reg <- opts_registry(opts_project_type(proj))
  keys <- c(reg$key[reg$stage == stage], if (stage == "annotate") "ref_dir")
  vals <- get_opts_set(con, stage, name)[keys]
  row <- DBI::dbGetQuery(con, sprintf("SELECT * FROM %s WHERE %s = ?", st$table, st$table), params = list(name))
  current <- if (stage %in% c("annotate", "curate", "orf", "circularize")) row
  expect_length(opts_check(stage, vals, list(con = con), strict = FALSE), 0)
  save_opts_set(con, stage, name, opts_derive(stage, vals, list(con = con), current))
  row
}

test_that("sets written from the command line survive an unchanged save in the app", {
  td <- withr::local_tempdir()
  cdb <- file.path(td, "cdb")
  dir.create(file.path(cdb, "featureProt"), recursive = TRUE)
  gb <- file.path(td, "ref.gb")
  file.create(gb)
  common <- list(
    pre = c("--cpus", "7", "--memory", "30", "--fastp=--trim_poly_g --dedup"),
    blast = c("--remote-blast", "--entrez-query", "Fish[Organism]", "--taxids", "7711, 6656", "--max-target-seqs", "9",
              "--no-remote-fallback", "--extra-opts=-evalue 1e-5"),
    annotate = c("--ref-db", "Metazoa_RefSeq89", "--start-gene=", "--use-mitofinder", "--mitofinder-db", gb,
                 "--use-arwen", "--cpus", "3", "--mitos-opts=--intron 0"),
    curate = c("--target", "bird_mito", "--genetic-code", "2", "--max-blast-hits", "20", "--linear-complete",
               "--custom-db", cdb),
    orf = c("--use-orffinder", "--orf-min-len", "120", "--orf-max-overlap", "0.2", "--orf-nested")
  )
  extra <- list(
    reads = list(assemble = c("--assembler", "MapToRef", "--maptoref-mapper", "bwa-mem", "--maptoref-iter", "9",
                              "--max-paths", "3", "--join-scaffolds", "--cpus", "3")),
    userAsmb = list(circularize = c("--attempt", "--min-overlap", "100", "--min-identity", "98.5"),
                    `find-mito` = c("--attempt", "--mitofinder-db", gb, "--min-identity", "75", "--cpus", "2")),
    userAnnot = list(annotate = c("--run-tools", "--use-trnascan", "--no-use-mitos", "--start-gene", "cox1"))
  )
  for (pt in names(extra)) {
    f <- if (pt == "reads") local_project_fixture("A") else local_userasmb_project(annot = pt == "userAnnot")
    if (pt != "reads") dir.create(f$dir_out, showWarnings = FALSE)
    sets <- utils::modifyList(common, extra[[pt]])
    for (s in names(sets)) {
      expect_equal(opts(f, "set", s, "cli", sets[[s]]), 0L, label = paste(pt, s))
      before <- app_resave(f, s, "cli")
      after <- DBI::dbGetQuery(f$con, sprintf("SELECT * FROM %1$s WHERE %1$s = 'cli'", .opts_stage_row(f$con, s)$table))
      expect_equal(after, before, label = paste(pt, s))
    }
  }
})
