mitoz_test_db <- function(dir, ...) {
  mapping <- file.path(dir, "mapping.csv")
  utils::write.csv(
    data.frame(ID = "S1", Taxon = "Danio rerio",
               R1 = "S1_R1.fastq.gz", R2 = "S1_R2.fastq.gz"),
    mapping, row.names = FALSE
  )
  db <- file.path(dir, ".sqlite")
  suppressWarnings(new_db(db_path = db, mapping_fn = mapping, ...))
  db
}

mitoz_default_row <- function(db) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  DBI::dbGetQuery(con, "SELECT * FROM assemble_opts WHERE assemble_opts = 'default'")
}

test_that("mitoz_taxon strips the clade suffix", {
  expect_equal(mitoz_taxon("Annelida-segmented-worms"), "Annelida")
  expect_equal(mitoz_taxon("Chordata"), "Chordata")
  expect_equal(mitoz_taxon("Porifera-sponges"), "Porifera")
})

test_that("mitoz constants match the supported clades", {
  expect_equal(.mitoz_default, "--assembler megahit")
  expect_equal(.mitoz_clades, c(
    "Chordata", "Arthropoda", "Echinodermata", "Annelida-segmented-worms",
    "Bryozoa", "Mollusca", "Nematoda", "Nemertea-ribbon-worms", "Porifera-sponges"
  ))
})

test_that("new_db accepts MitoZ only with a valid clade", {
  d <- withr::local_tempdir()
  row <- mitoz_default_row(mitoz_test_db(d, assembler = "MitoZ", mitoz_clade = "Mollusca"))
  expect_equal(row$assembler, "MitoZ")
  expect_equal(row$mitoz, "--assembler megahit")
  expect_equal(row$mitoz_clade, "Mollusca")

  d2 <- withr::local_tempdir()
  expect_error(mitoz_test_db(d2, assembler = "MitoZ"), "mitoz_clade")
  expect_error(mitoz_test_db(d2, assembler = "MitoZ", mitoz_clade = "Cnidaria"),
               "mitoz_clade")
  for (bad in c("--assembler megahit; rm -rf x", "a'b", "a\"b", "a$b", "a`b", "a\\b")) {
    expect_error(
      mitoz_test_db(d2, assembler = "MitoZ", mitoz_clade = "Mollusca", mitoz = bad),
      "mitoz"
    )
  }
})

test_that("new_db with another assembler stores NA clade and the default flags", {
  d <- withr::local_tempdir()
  row <- mitoz_default_row(mitoz_test_db(d))
  expect_equal(row$assembler, "GetOrganelle")
  expect_equal(row$mitoz, "--assembler megahit")
  expect_true(is.na(row$mitoz_clade))
})

test_that("backwards_compatibility adds mitoz and mitoz_clade to an old assemble_opts", {
  d <- withr::local_tempdir()
  db <- mitoz_test_db(d)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  DBI::dbExecute(con, "ALTER TABLE assemble_opts DROP COLUMN mitoz")
  DBI::dbExecute(con, "ALTER TABLE assemble_opts DROP COLUMN mitoz_clade")
  DBI::dbDisconnect(con)
  writeLines(paste0("process.container = 'macguigand/mitopilot:",
                    utils::packageVersion("MitoPilot"), "'"), file.path(d, ".config"))
  expect_false(any(c("mitoz", "mitoz_clade") %in% names(mitoz_default_row(db))))

  suppressMessages(backwards_compatibility(path = d, update_config = FALSE))
  row <- mitoz_default_row(db)
  expect_equal(row$mitoz, "--assembler megahit")
  expect_true(is.na(row$mitoz_clade))

  expect_no_message(backwards_compatibility(path = d, update_config = FALSE),
                    message = "added 'mitoz")
  expect_equal(mitoz_default_row(db), row)
})

test_that("schema_gaps flags assemble_opts without the MitoZ columns until migrated", {
  d <- withr::local_tempdir()
  db <- mitoz_test_db(d)
  gap <- "the assemble_opts table lacks the MitoZ option columns"
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  expect_false(gap %in% schema_gaps(con))
  DBI::dbExecute(con, "ALTER TABLE assemble_opts DROP COLUMN mitoz")
  DBI::dbExecute(con, "ALTER TABLE assemble_opts DROP COLUMN mitoz_clade")
  expect_true(gap %in% schema_gaps(con))
  DBI::dbDisconnect(con)
  writeLines(paste0("process.container = 'macguigand/mitopilot:",
                    utils::packageVersion("MitoPilot"), "'"), file.path(d, ".config"))

  suppressMessages(backwards_compatibility(path = d, update_config = FALSE))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  expect_false(gap %in% schema_gaps(con))
})

test_that("mitoz_missing_clade returns nothing when the MitoZ columns are absent", {
  d <- withr::local_tempdir()
  con <- DBI::dbConnect(RSQLite::SQLite(), mitoz_test_db(d))
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 1, assemble_lock = 0")
  DBI::dbExecute(con, "ALTER TABLE assemble_opts DROP COLUMN mitoz")
  DBI::dbExecute(con, "ALTER TABLE assemble_opts DROP COLUMN mitoz_clade")
  expect_identical(mitoz_missing_clade(con), character(0))
})

test_that("mitoz_opts_problem", {
  expect_null(mitoz_opts_problem("GetOrganelle", "", ""))
  expect_match(mitoz_opts_problem("MitoZ", "", "--assembler megahit"), "animal group")
  expect_match(mitoz_opts_problem("MitoZ", NA, "--assembler megahit"), "animal group")
  expect_match(mitoz_opts_problem("MitoZ", "Chordata", "--x `id`"), "cannot contain")
  expect_match(mitoz_opts_problem("MitoZ", "Chordata", "--x; ls"), "cannot contain")
  expect_null(mitoz_opts_problem("MitoZ", "Chordata", "--assembler megahit"))
  expect_null(mitoz_opts_problem("MitoZ", "Chordata", ""))
})

test_that("mitoz_missing_clade names admitted MitoZ sets without a group", {
  d <- withr::local_tempdir()
  con <- DBI::dbConnect(RSQLite::SQLite(), mitoz_test_db(d))
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 1, assemble_lock = 0")
  expect_identical(mitoz_missing_clade(con), character(0))

  tpl <- DBI::dbGetQuery(con, "SELECT * FROM assemble_opts WHERE assemble_opts = 'default'")
  add_set <- function(name, assembler, clade) {
    r <- tpl
    r$assemble_opts <- name
    r$assembler <- assembler
    r$mitoz_clade <- clade
    DBI::dbAppendTable(con, "assemble_opts", r)
  }
  add_set("mz_ok", "MitoZ", "Mollusca")
  add_set("mz_none", "MitoZ", NA_character_)
  add_set("mz_blank", "MitoZ", "  ")
  add_set("go_none", "GetOrganelle", NA_character_)

  use <- function(set, switch = 1, lock = 0) {
    DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = ?, assemble_switch = ?, assemble_lock = ?",
                   params = list(set, switch, lock))
  }
  use("mz_ok"); expect_identical(mitoz_missing_clade(con), character(0))
  use("go_none"); expect_identical(mitoz_missing_clade(con), character(0))
  use("mz_none"); expect_identical(mitoz_missing_clade(con), "mz_none")
  use("mz_blank", switch = 4); expect_identical(mitoz_missing_clade(con), "mz_blank")
  use("mz_none", lock = 1); expect_identical(mitoz_missing_clade(con), character(0))
  use("mz_none", switch = 0); expect_identical(mitoz_missing_clade(con), character(0))

  DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = 'mz_none', assemble_switch = 1, assemble_lock = 0")
  expect_identical(mitoz_missing_clade(con), "mz_none")
})
