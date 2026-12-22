test_that("auto_members_parse and format round-trip", {
  m <- auto_members_parse("1=a;3=b")
  expect_equal(m$block, c(1L, 3L))
  expect_equal(m$set, c("a", "b"))
  expect_equal(auto_members_format(m), "1=a;3=b")
  expect_equal(nrow(auto_members_parse("")), 0L)
  expect_equal(nrow(auto_members_parse(NA_character_)), 0L)
})

test_that("auto_members_set keeps blocks and never reuses them", {
  r <- auto_members_set("1=a;2=b", c("b", "c"), 3L)
  expect_equal(r$members, "2=b;3=c")
  expect_equal(r$next_block, 4L)
})

test_that("new databases carry the auto columns and table", {
  d <- withr::local_tempdir()
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(d))
  on.exit(DBI::dbDisconnect(con))
  expect_true(all(c("auto_members", "auto_next_block") %in% DBI::dbListFields(con, "assemble_opts")))
  expect_true(all(c("auto_set", "auto_pick") %in% DBI::dbListFields(con, "assemble")))
  expect_true("auto_candidates" %in% DBI::dbListTables(con))
  expect_equal(DBI::dbListFields(con, "auto_candidates"),
               c("ID", "assemble_opts", "block", "status", "notes", "time_stamp", "keep"))
  expect_true("auto_shape" %in% DBI::dbListFields(con, "assemble_opts"))
  expect_true("auto_checks" %in% DBI::dbListTables(con))
  expect_length(schema_gaps(con), 0L)
})

test_that("schema_gaps flags missing auto schema and backwards_compatibility adds it", {
  d <- withr::local_tempdir()
  db <- auto_test_db(d)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  DBI::dbExecute(con, "ALTER TABLE assemble_opts DROP COLUMN auto_members")
  DBI::dbExecute(con, "ALTER TABLE assemble_opts DROP COLUMN auto_next_block")
  DBI::dbExecute(con, "ALTER TABLE assemble DROP COLUMN auto_set")
  DBI::dbExecute(con, "ALTER TABLE assemble DROP COLUMN auto_pick")
  DBI::dbExecute(con, "DROP TABLE auto_candidates")
  DBI::dbExecute(con, "ALTER TABLE assemble_opts DROP COLUMN auto_shape")
  DBI::dbExecute(con, "DROP TABLE auto_checks")
  before_o <- DBI::dbReadTable(con, "assemble_opts")
  before_a <- DBI::dbReadTable(con, "assemble")
  expect_true(any(grepl("auto", schema_gaps(con))))
  DBI::dbDisconnect(con)
  writeLines(paste0("process.container = 'macguigand/mitopilot:",
                    utils::packageVersion("MitoPilot"), "'"), file.path(d, ".config"))

  suppressMessages(backwards_compatibility(path = d, update_config = FALSE))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con))
  expect_false(any(grepl("auto", schema_gaps(con))))
  expect_equal(DBI::dbReadTable(con, "assemble_opts")[names(before_o)], before_o)
  expect_equal(DBI::dbReadTable(con, "assemble")[names(before_a)], before_a)
  expect_true(all(is.na(DBI::dbReadTable(con, "assemble_opts")$auto_members)))
  expect_true("auto_candidates" %in% DBI::dbListTables(con))
  expect_true("auto_checks" %in% DBI::dbListTables(con))
  expect_true("auto_shape" %in% DBI::dbListFields(con, "assemble_opts"))
  expect_true(all(is.na(DBI::dbReadTable(con, "assemble_opts")$auto_shape)))
})

test_that("auto_members_format of no members is empty and round-trips", {
  none <- auto_members_parse("")
  expect_identical(auto_members_format(none), "")
  expect_equal(nrow(auto_members_parse(auto_members_format(none))), 0L)
})

auto_use_db <- function(dir) {
  mapping <- file.path(dir, "mapping.csv")
  utils::write.csv(
    data.frame(ID = paste0("S", 1:4), Taxon = "Danio rerio",
               R1 = paste0("S", 1:4, "_R1.fastq.gz"), R2 = paste0("S", 1:4, "_R2.fastq.gz")),
    mapping, row.names = FALSE
  )
  db <- file.path(dir, ".sqlite")
  suppressWarnings(new_db(db_path = db, mapping_fn = mapping))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  auto_add_set(con, "mf", "MitoFinder")
  auto_add_set(con, "other", "GetOrganelle")
  auto_add_set(con, "auto1", "Auto")
  DBI::dbExecute(con, "UPDATE assemble_opts SET auto_members = '1=default;2=mf', auto_next_block = 3
                       WHERE assemble_opts = 'auto1'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 2, assemble_lock = 0")
  # S1 ordinary on mf; S2 unpicked Auto; S3 picked Auto (mf); S4 ordinary on other
  DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = 'mf' WHERE ID = 'S1'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = 'auto1', auto_set = 'auto1' WHERE ID = 'S2'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = 'mf', auto_set = 'auto1', auto_pick = 'mf' WHERE ID = 'S3'")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_opts = 'other' WHERE ID = 'S4'")
  DBI::dbExecute(con, "INSERT INTO auto_candidates (ID, assemble_opts, block, status)
                       VALUES ('S2', 'default', 1, 'ok'), ('S2', 'mf', 2, 'ok'),
                              ('S3', 'default', 1, 'ok'), ('S3', 'mf', 2, 'ok')")
  con
}

auto_row <- function(con, id) {
  DBI::dbGetQuery(con, "SELECT assemble_opts, auto_set, auto_pick, assemble_switch FROM assemble WHERE ID = ?",
                  params = list(id))
}

test_that("auto_samples_using finds direct, unpicked Auto, and picked Auto samples", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  expect_setequal(auto_samples_using(con, "mf"), c("S1", "S2", "S3"))
  expect_setequal(auto_samples_using(con, "default"), c("S2", "S3"))
  expect_setequal(auto_samples_using(con, "auto1"), c("S2", "S3"))
  expect_setequal(auto_samples_using(con, "other"), "S4")
  expect_length(auto_samples_using(con, "nope"), 0L)
  expect_length(auto_samples_using(con, NULL), 0L)
  expect_identical(auto_sets_containing(con, "mf"), "auto1")
  expect_length(auto_sets_containing(con, "other"), 0L)
})

test_that("a locked picked sample is found as a user of a member edited through Auto", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'S3'")
  # Editing 'default' from S4's selection: S3 is reached only through auto1
  users <- setdiff(auto_samples_using(con, "default"), "S4")
  lock <- DBI::dbGetQuery(con, "SELECT ID, assemble_lock FROM assemble")
  expect_true("S3" %in% users)
  expect_true(any(lock$assemble_lock[lock$ID %in% users] == 1))
  expect_false(any(lock$assemble_lock[lock$ID %in% auto_samples_using(con, "other")] == 1))
})

test_that("auto_assign reruns Auto samples as Auto and handles set changes", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  # Edit of mf selected from S1: S2 and S3 are indirect
  auto_assign(con, "S1", "mf", rerun = c("S2", "S3"))
  expect_equal(auto_row(con, "S1"), data.frame(assemble_opts = "mf", auto_set = NA_character_,
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_equal(auto_row(con, "S2"), data.frame(assemble_opts = "auto1", auto_set = "auto1",
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_equal(auto_row(con, "S3"), data.frame(assemble_opts = "auto1", auto_set = "auto1",
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_equal(DBI::dbGetQuery(con, "SELECT COUNT(*) n FROM auto_candidates")$n, 4L)

  # Ordinary set onto an Auto sample: leaves Auto, its candidates go
  auto_assign(con, "S2", "other")
  expect_equal(auto_row(con, "S2"), data.frame(assemble_opts = "other", auto_set = NA_character_,
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_equal(DBI::dbGetQuery(con, "SELECT DISTINCT ID FROM auto_candidates")$ID, "S3")

  # Auto set onto an ordinary sample
  auto_assign(con, "S4", "auto1")
  expect_equal(auto_row(con, "S4"), data.frame(assemble_opts = "auto1", auto_set = "auto1",
                                               auto_pick = NA_character_, assemble_switch = 1L))
})

test_that("mitoz_missing_clade covers MitoZ members of Auto sets in use", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  auto_add_set(con, "mz_none", "MitoZ")
  DBI::dbExecute(con, "UPDATE assemble_opts SET auto_members = '1=default;3=mz_none' WHERE assemble_opts = 'auto1'")
  expect_length(mitoz_missing_clade(con), 0L)
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 1 WHERE ID = 'S2'")
  expect_identical(mitoz_missing_clade(con), "mz_none")
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'S2'")
  expect_length(mitoz_missing_clade(con), 0L)
})

test_that("Auto assembly steps sort with the assemble step on the progress board", {
  expect_identical(resolve_process_name("WF1:ASSEMBLE:assemble_auto_MitoFinder"),
                   "assemble_auto_MitoFinder")
  expect_identical(resolve_process_name("WF1\u2026GetOrganelle"), "assemble_auto_GetOrganelle")
  expect_identical(resolve_process_name("WF1:ASSEMBLE:assemble"), "assemble")
  board <- list(list(line = "pre", name = "preprocess"),
                list(line = "annot", name = "annotate"),
                list(line = "mz", name = resolve_process_name("WF1...e_auto_MitoZ")),
                list(line = "cov", name = "coverage"))
  expect_identical(render_progress_board(board), c("pre", "mz", "cov", "annot"))
})

test_that("saving a different member leaves Auto; saving the current set keeps or returns to Auto", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  # unpicked S2 chooses member mf: normal change of set
  auto_assign(con, "S2", "mf")
  expect_equal(auto_row(con, "S2"), data.frame(assemble_opts = "mf", auto_set = NA_character_,
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_equal(DBI::dbGetQuery(con, "SELECT COUNT(*) n FROM auto_candidates WHERE ID = 'S2'")$n, 0L)
  # picked S3 chooses a different member: leaves Auto on it
  auto_assign(con, "S3", "default")
  expect_equal(auto_row(con, "S3"), data.frame(assemble_opts = "default", auto_set = NA_character_,
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_equal(DBI::dbGetQuery(con, "SELECT COUNT(*) n FROM auto_candidates WHERE ID = 'S3'")$n, 0L)
})

test_that("an unpicked Auto sample saved with its own Auto set stays Auto", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  auto_assign(con, "S2", "auto1")
  expect_equal(auto_row(con, "S2"), data.frame(assemble_opts = "auto1", auto_set = "auto1",
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_equal(DBI::dbGetQuery(con, "SELECT COUNT(*) n FROM auto_candidates WHERE ID = 'S2'")$n, 2L)
})

test_that("a picked sample saved with its current member set goes back to Auto", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  auto_assign(con, c("S1", "S3"), "mf")
  expect_equal(auto_row(con, "S3"), data.frame(assemble_opts = "auto1", auto_set = "auto1",
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_equal(auto_row(con, "S1"), data.frame(assemble_opts = "mf", auto_set = NA_character_,
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_equal(DBI::dbGetQuery(con, "SELECT COUNT(*) n FROM auto_candidates WHERE ID = 'S3'")$n, 2L)
})

test_that("auto_rerun_ids picks selected samples whose current set is the saved set", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  expect_identical(auto_rerun_ids(con, c("S1", "S3", "S4"), "mf"), "S3")
  expect_length(auto_rerun_ids(con, c("S2", "S1"), "mf"), 0L)
  expect_identical(auto_rerun_ids(con, c("S2", "S3"), "auto1"), "S2")
  expect_length(auto_rerun_ids(con, c("S1", "S3"), "other"), 0L)
})

test_that("a selected picked sample saved with a set outside its Auto set leaves Auto", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  auto_assign(con, "S3", "other")
  expect_equal(auto_row(con, "S3"), data.frame(assemble_opts = "other", auto_set = NA_character_,
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_equal(DBI::dbGetQuery(con, "SELECT COUNT(*) n FROM auto_candidates WHERE ID = 'S3'")$n, 0L)
  expect_equal(DBI::dbGetQuery(con, "SELECT COUNT(*) n FROM auto_candidates WHERE ID = 'S2'")$n, 2L)
})

test_that("auto_picked_count counts picked samples among ids", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  expect_identical(auto_picked_count(con, "S3"), 1L)
  expect_identical(auto_picked_count(con, c("S1", "S4")), 0L)
  expect_identical(auto_picked_count(con, c("S2", "S3")), 1L)
  expect_identical(auto_picked_count(con, c("S2", "S3"), waiting = TRUE), 2L)
  expect_identical(auto_picked_count(con, c("S1", "S4"), waiting = TRUE), 0L)
  DBI::dbExecute(con, "DELETE FROM auto_candidates WHERE ID = 'S2'")
  expect_identical(auto_picked_count(con, c("S2", "S3"), waiting = TRUE), 1L)
  expect_match(auto_picked_msg(1L), "1 sample already picked from a multi-method run will run as multi-method again")
})

test_that("auto_candidates_summary survives a failing cross note", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  testthat::local_mocked_bindings(auto_cross_notes = function(...) stop("boom"))
  s <- auto_candidates_summary(f$con, "S2")
  expect_equal(nrow(s), 4L)
  expect_true(all(is.na(s$cross)))
})

test_that("auto_candidates_summary lists every member with its result", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  s <- auto_candidates_summary(f$con, "S2")
  expect_equal(s$set, c("default", "mf", "mz", "go2"))
  expect_equal(s$assembler, c("GetOrganelle", "MitoFinder", "MitoZ", "GetOrganelle"))
  expect_equal(s$status, c("ok", "ok", "failed", "no result"))
  expect_equal(s$pieces, c(1L, 2L, NA, NA))
  expect_equal(s$paths, c(2L, 1L, NA, NA))
  expect_equal(s$lengths[1:2], c("16500 / 16400", "12000; 4000"))
  expect_equal(s$topology[1:2], c("circular", "linear"))
  expect_equal(s$mean_depth[1:2], c(100, 35))
  expect_equal(s$relative[1:2], c("Danio rerio", "Danio kyathit"))
  expect_equal(s$pident[1:2], c(99.5, 97.2))
  expect_match(s$notes[1], "^checks not available; Assembler found 2 alternative versions of the genome \\(paths\\)\\. Review and keep one\\.$")
  expect_match(s$notes[2], "^in 2 contigs; checks not available; Assembly is in 2 contigs\\.$")
  expect_equal(s$notes[3], "failed assembly")
  expect_match(s$notes[4], "no result", ignore.case = TRUE)
  expect_equal(nrow(auto_candidates_summary(f$con, "S1")), 0L)
})

test_that("a candidate row from another block does not count for a member", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "UPDATE auto_candidates SET block = 7 WHERE ID = 'S2' AND assemble_opts = 'mf'")
  s <- auto_candidates_summary(f$con, "S2")
  expect_equal(s$status[s$set == "mf"], "no result")
  expect_equal(s$status[s$set == "default"], "ok")
})

# default (paths 101, 102) circular with a plain repeat block; mf two clean pieces
auto_checks_fill <- function(con) {
  DBI::dbExecute(con, "INSERT INTO auto_checks (ID, path, scaffold, accession, ref_length, ref_complete,
                         repeat_max, repeat_blocks, repeat_spike, depth_cv, error_mean) VALUES
                         ('S2', 101, 1, 'ACCS', 16400, 1, 1500, '100-1600', 0, 0.1, 0.001),
                         ('S2', 102, 1, 'ACCS', 16400, 1, 1500, '100-1600', 0, 0.1, 0.001),
                         ('S2', 201, 1, 'ACC2', 16400, 1, 0, '', 0, 0.1, 0.002),
                         ('S2', 201, 2, 'ACC2', 16400, 1, 0, '', 0, 0.1, 0.002)")
}

test_that("auto_candidate_units joins checks onto current units only", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  auto_checks_fill(f$con)
  DBI::dbExecute(f$con, "INSERT INTO auto_checks (ID, path, scaffold, repeat_max) VALUES ('S2', 103, 1, 9000)")
  u <- auto_candidate_units(f$con, "S2")
  expect_equal(u$set, c("default", "default", "mf", "mf"))
  expect_equal(u$order, c(1, 1, 2, 2))
  expect_equal(u$path, c(101, 102, 201, 201))
  expect_equal(u$scaffold, c(1, 1, 1, 2))
  expect_equal(u$repeat_max, c(1500, 1500, 0, 0))
  expect_true(all(c("topology", "length", "depth_cv", "error_mean", "repeat_blocks") %in% names(u)))
  DBI::dbExecute(f$con, "DROP TABLE auto_checks")
  u <- auto_candidate_units(f$con, "S2")
  expect_equal(nrow(u), 4L)
  expect_true(all(is.na(u$repeat_max)))
})

test_that("a complete genome title marks the relative complete", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "INSERT INTO auto_checks (ID, path, scaffold, ref_length, ref_complete) VALUES
                         ('S2', 101, 1, 16400, 0), ('S2', 102, 1, 16400, 0), ('S2', 201, 1, NULL, 0)")
  DBI::dbExecute(f$con, "UPDATE assemblies SET blast_species = CASE path
                           WHEN 101 THEN 'X y mitochondrion, Complete Genome'
                           WHEN 102 THEN 'X y mitochondrion, partial genome'
                           ELSE 'X y mitochondrion, complete genome' END WHERE ID = 'S2'")
  u <- auto_candidate_units(f$con, "S2")
  expect_equal(u$ref_complete[u$path == 101], 1)
  expect_equal(u$ref_complete[u$path == 102], 0)
  for (t in c("incomplete genome", "nearly complete genome", "near-complete genome", "nearly-complete genome")) {
    DBI::dbExecute(f$con, "UPDATE assemblies SET blast_species = ? WHERE ID = 'S2' AND path = 101",
                   params = list(paste("X y mitochondrion,", t)))
    expect_equal(auto_candidate_units(f$con, "S2")$ref_complete[1], 0)
  }
  expect_equal(u$ref_complete[u$path == 201 & u$scaffold == 1], 0)
  expect_true(is.na(u$ref_complete[u$path == 201 & u$scaffold == 2]))
})

test_that("summary ranks usable sets, marks the suggestion, keeps failed rows last", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  auto_checks_fill(f$con)
  s <- auto_candidates_summary(f$con, "S2")
  expect_equal(s$set, c("default", "mf", "mz", "go2"))
  expect_equal(s$rank, c(1L, 2L, NA, NA))
  expect_equal(s$suggested, c(TRUE, FALSE, FALSE, FALSE))
  expect_match(s$notes[1], "^1.5 kb repeat block")
  expect_match(s$notes[2], "in 2 contigs")
  expect_no_match(s$notes[2], "not circular")
  expect_equal(s$notes[3], "failed assembly")
  expect_equal(s$length_note[1:2], c("16,500 (+0.6%)", "16,000 (-2.4%)"))
  expect_equal(s$repeats[1:2], c("1.5 kb", "none"))
  expect_equal(s$error[1:2], c(0.1, 0.2))
  expect_equal(s$spark[[1]], c(100, 200))
  expect_equal(s$rep_depth[1], 150)
  expect_equal(s$mean_depth[1], 100)
  expect_true(all(is.na(s$rank[3:4])) && !any(s$suggested[3:4]))
  l <- auto_candidates_summary(f$con, "S2", shape = "linear")
  expect_equal(l$set, c("mf", "default", "mz", "go2"))
  expect_true(l$suggested[1])
  expect_match(l$notes[2], "circular, expected linear")
})

test_that("the similar-to note uses the shown option set name", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "INSERT INTO auto_checks (ID, path, scaffold, ref_length, ref_complete, repeat_max,
                         repeat_spike, depth_cv, error_mean) SELECT ID, path, scaffold, 16400, 1, 0, 0, 0.1, 0.001
                         FROM assemblies WHERE ID = 'S2'")
  l <- auto_candidates_summary(f$con, "S2", shape = "linear")
  expect_match(l$notes[1], "similar to MitoFinder-mf")
})

test_that("Use this picks the right set after the shape switch reorders the rows", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  auto_checks_fill(f$con)
  testthat::local_mocked_bindings(showModal = function(ui, ...) invisible())
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- f$con
  ms$userData$dir_out <- f$out
  suppressWarnings(shiny::testServer(assemble_server, args = list(id = "a"), session = ms, {
    session$flushReact()
    session$setInputs(compare_pick = which(filtered_data()$ID == "S2"))
    expect_equal(rv$auto_cmp$set, c("default", "mf", "mz", "go2"))
    session$setInputs(auto_shape = "linear")
    expect_equal(rv$auto_cmp$set, c("mf", "default", "mz", "go2"))
    expect_equal(rv$assemble_opts$auto_shape[rv$assemble_opts$assemble_opts == "auto1"], "linear")
    session$setInputs(auto_use = "default")
    expect_equal(rv$auto_use_set, "default")
    session$setInputs(auto_shape = "circular")
    session$setInputs(auto_use = "mf")
    expect_equal(rv$auto_use_set, "mf")
  }))
})

test_that("the GenBank panel has its own picker and follows the chosen reference", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  auto_checks_fill(f$con)
  DBI::dbExecute(f$con, "INSERT INTO blast_ref_alignment (ID, path, scaffold, accession, aligned_sample, aligned_ref,
                         ref_length) VALUES ('S2', 101, 1, 'ACCX', 'ACGT', 'ACGA', 4), ('S2', 101, 1, 'ACCS', 'ACGT', 'ACGT', 4),
                         ('S2', 201, 1, 'ACCS', 'ACGT', 'ACGT', 4)")
  testthat::local_mocked_bindings(showModal = function(ui, ...) invisible())
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- f$con
  ms$userData$dir_out <- f$out
  suppressWarnings(shiny::testServer(assemble_server, args = list(id = "a"), session = ms, {
    session$flushReact()
    session$setInputs(compare_pick = which(filtered_data()$ID == "S2"))
    cmp <- environment(auto_compare_open)
    html <- as.character(output$auto_cmp_detail$html)
    expect_match(html, "a-auto_r_show_1")
    expect_match(html, "a-auto_ref_canvas")
    expect_equal(unname(cmp$auto_r_refs()), c("ACCS", "ACCX"))
    expect_match(names(cmp$auto_r_refs())[1], "2 of 3 contigs aligned")
    expect_equal(cmp$auto_r_acc(), "ACCS")
    session$setInputs(auto_ref = "ACCX")
    expect_equal(cmp$auto_r_acc(), "ACCX")
    session$setInputs(auto_r_show_1 = FALSE)
    expect_equal(unique(cmp$auto_r_shown()$set), "mf")
    expect_equal(cmp$auto_r_acc(), "ACCS")
    expect_equal(sort(unique(cmp$auto_x_shown()$set)), c("default", "mf"))
  }))
})

test_that("summary works without saved checks", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "DROP TABLE auto_checks")
  s <- auto_candidates_summary(f$con, "S2")
  expect_equal(nrow(s), 4L)
  expect_true(all(grepl("checks not available", s$notes[s$status == "ok"])))
  expect_true(all(is.na(s$repeats)))
  expect_true(s$suggested[1])
})

test_that("auto_shape_set stores linear or NULL and the summary reads it", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  auto_checks_fill(f$con)
  shape <- function() DBI::dbGetQuery(f$con, "SELECT auto_shape FROM assemble_opts WHERE assemble_opts = 'auto1'")$auto_shape
  auto_shape_set(f$con, "auto1", "linear")
  expect_equal(shape(), "linear")
  expect_equal(auto_candidates_summary(f$con, "S2")$set[1], "mf")
  auto_shape_set(f$con, "auto1", "circular")
  expect_true(is.na(shape()))
  expect_equal(auto_candidates_summary(f$con, "S2")$set[1], "default")
})

test_that("a later options Save keeps the expected shape", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  opts <- DBI::dbGetQuery(f$con, "SELECT * FROM assemble_opts")
  auto_shape_set(f$con, "auto1", "linear")
  tab <- function(m, set) list(short = set, vals = as.list(opts[opts$assemble_opts == set, auto_tab_fields(m)]))
  p <- opts_save_plan(opts, list(GetOrganelle = tab("GetOrganelle", "default"), MitoFinder = tab("MitoFinder", "mf")),
                      "auto1", 500)
  expect_equal(p$target, "auto1")
  expect_false(is.null(p$auto))
  expect_false("auto_shape" %in% names(p$auto))
  opts_save_write(f$con, p, character(0), character(0), FALSE)
  expect_equal(auto_shape_get(f$con, "S2"), "linear")
})

test_that("check columns match the auto_checks table and the pipeline writer", {
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(withr::local_tempdir()))
  on.exit(DBI::dbDisconnect(con))
  cols <- names(auto_unit_checks("ACGT", "linear", numeric(0), numeric(0)))
  expect_equal(cols, setdiff(DBI::dbListFields(con, "auto_checks"), c("ID", "path", "scaffold", "accession", "time_stamp")))
  nf <- paste(readLines(app_sys("nextflow", "modules", "auto_checks.nf"), warn = FALSE), collapse = "\n")
  expect_equal(regmatches(nf, gregexpr("(?<=\\bc\\.)\\w+", nf, perl = TRUE))[[1]], cols)
})

test_that("compare window builds from a summary", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  auto_checks_fill(f$con)
  s <- auto_candidates_summary(f$con, "S2")
  testthat::local_mocked_bindings(showModal = function(ui, ...) ui)
  ses <- list(ns = shiny::NS("x"))
  html <- as.character(shiny::withReactiveDomain(ses, auto_compare_modal(s, "S2", "circular", session = ses)))
  expect_match(html, "Expected topology")
  expect_match(html, "x-auto_cmp_tbl")
  expect_match(html, "x-auto_cmp_detail")
  tbl <- as.character(htmltools::as.tags(auto_compare_table(s, session = ses)))
  expect_match(tbl, "Recommended")
  expect_match(tbl, "polyline")
  expect_match(tbl, "Length (vs BLAST hit)", fixed = TRUE)
  expect_match(tbl, "data-set='default'")
  expect_match(tbl, "150x")
  expect_equal(auto_spark_svg(numeric(0)), "")
})

test_that("the GenBank record link points at the accession", {
  expect_match(as.character(auto_ref_link("NC_1")), "nuccore/NC_1")
})

test_that("auto_unpicked and auto_unpicked_counts find unpicked Auto samples", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  expect_identical(auto_unpicked(f$con, c("S1", "S2")), "S2")
  expect_identical(auto_unpicked(f$con, "S1"), character(0))
  expect_equal(auto_unpicked_counts(f$con), data.frame(ID = "S2", auto_n = 2L))
  # a block whose rows are gone is not counted
  DBI::dbExecute(f$con, "DELETE FROM assemblies WHERE ID = 'S2' AND path = 201")
  expect_equal(auto_unpicked_counts(f$con)$auto_n, 1L)
  # all failed: still listed, with no usable result
  DBI::dbExecute(f$con, "UPDATE auto_candidates SET status = 'failed' WHERE ID = 'S2'")
  expect_equal(auto_unpicked_counts(f$con), data.frame(ID = "S2", auto_n = 0L))
  # projects without the Auto columns (user assemblies)
  DBI::dbExecute(f$con, "ALTER TABLE assemble DROP COLUMN auto_pick")
  expect_identical(auto_unpicked(f$con, c("S1", "S2")), character(0))
  expect_equal(nrow(auto_unpicked_counts(f$con)), 0L)
})

test_that("auto_pick_candidate keeps one block everywhere and points the sample at it", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  s1_before <- DBI::dbGetQuery(f$con, "SELECT * FROM assemblies WHERE ID = 'S1'")
  DBI::dbExecute(f$con, "INSERT INTO auto_checks (ID, path, scaffold) VALUES
                         ('S2', 101, 1), ('S2', 102, 1), ('S2', 201, 1), ('S2', 201, 2)")
  expect_true(auto_pick_candidate(f$con, f$out, "S2", "mf"))
  for (t in DBI::dbListTables(f$con)) {
    if (!all(c("ID", "path") %in% DBI::dbListFields(f$con, t))) next
    p <- DBI::dbGetQuery(f$con, paste0("SELECT path FROM ", t, " WHERE ID = 'S2'"))$path
    expect_true(all(p %/% 100 == 2), info = t)
  }
  expect_equal(DBI::dbGetQuery(f$con, "SELECT path, scaffold FROM annotate WHERE ID = 'S2' ORDER BY scaffold"),
               data.frame(path = c(201L, 201L), scaffold = 1:2))
  expect_equal(DBI::dbGetQuery(f$con, "SELECT path, scaffold FROM auto_checks WHERE ID = 'S2' ORDER BY scaffold"),
               data.frame(path = c(201L, 201L), scaffold = 1:2))
  expect_equal(DBI::dbGetQuery(f$con, "SELECT * FROM assemblies WHERE ID = 'S1'"), s1_before)
  expect_equal(nrow(DBI::dbGetQuery(f$con, "SELECT * FROM annotate WHERE ID = 'S1'")), 1L)
  a <- DBI::dbGetQuery(f$con, "SELECT assemble_opts, auto_set, auto_pick, paths, scaffolds, length,
                                      topology, assemble_notes FROM assemble WHERE ID = 'S2'")
  expect_equal(a, data.frame(assemble_opts = "mf", auto_set = "auto1", auto_pick = "mf", paths = 1L,
                             scaffolds = 2L, length = "12000;4000", topology = "linear",
                             assemble_notes = "Assembly is in 2 contigs."))
  mf <- file.path(f$out, "S2", "assemble", "mf")
  expect_true(all(file.exists(file.path(mf, c("blast_db_VERSION.txt", "blast_genbank_201.txt",
                                               "blast_ref_ACC2/remote_blast_ref.json",
                                               "blast_ref_ACC3/remote_blast_ref.json",
                                               "blast_ref_ACCS/remote_blast_ref.json")))))
  expect_false(dir.exists(file.path(mf, "blast_ref_ACC9")))
  expect_identical(auto_unpicked(f$con, "S2"), character(0))
  expect_equal(nrow(stale_assemble_dirs(f$con, f$out, ids = "S2", pending_only = FALSE)), 0L)
  # picked: no second pick
  expect_error(auto_pick_candidate(f$con, f$out, "S2", "default"))
})

test_that("a pick keeps the note that the sample has no GenBank reference", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_notes = 'Multi note.; [blast] No GenBank reference: none.' WHERE ID = 'S2'")
  auto_pick_candidate(f$con, f$out, "S2", "mf")
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_notes FROM assemble WHERE ID = 'S2'")$assemble_notes,
               "Assembly is in 2 contigs.; [blast] No GenBank reference: none.")
  expect_equal(keep_ref_note("", "x; [ref] No GenBank reference: y"), "[ref] No GenBank reference: y")
  expect_equal(keep_ref_note("Kept.", NA), "Kept.")
  expect_equal(keep_ref_note("Kept.", "plain note"), "Kept.")
})

test_that("the pick drops the sample's early alignment rows and keeps the kept block's checks", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "INSERT INTO auto_checks (ID, path, scaffold) VALUES ('S2', 201, 1), ('S2', 201, 2)")
  DBI::dbExecute(f$con, "INSERT INTO blast_ref_alignment (ID, path, scaffold, accession, aligned_sample, aligned_ref,
                         ref_length) VALUES ('S2', 201, 1, 'ACC2', 'A', 'A', 1), ('S2', 201, 1, 'ACC3', 'A', 'A', 1),
                         ('S2', 101, 1, 'ACCS', 'A', 'A', 1),
                         ('S1', 1, 1, 'ACCS', 'A', 'A', 1)")
  auto_pick_candidate(f$con, f$out, "S2", "mf")
  expect_equal(DBI::dbGetQuery(f$con, "SELECT ID FROM blast_ref_alignment")$ID, "S1")
  expect_equal(nrow(DBI::dbGetQuery(f$con, "SELECT * FROM auto_checks WHERE ID = 'S2' AND path = 201")), 2L)
})

test_that("auto_pick_candidate refuses failed, missing, and locked candidates", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  before <- DBI::dbGetQuery(f$con, "SELECT ID, path, scaffold FROM assemblies ORDER BY ID, path, scaffold")
  expect_error(auto_pick_candidate(f$con, f$out, "S2", "mz"), "cannot be picked")
  expect_error(auto_pick_candidate(f$con, f$out, "S2", "go2"), "cannot be picked")
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'S2'")
  expect_error(auto_pick_candidate(f$con, f$out, "S2", "mf"), "locked")
  expect_equal(DBI::dbGetQuery(f$con, "SELECT ID, path, scaffold FROM assemblies ORDER BY ID, path, scaffold"),
               before)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_opts FROM assemble WHERE ID = 'S2'")$assemble_opts, "auto1")
})

test_that("the pick creates a missing member folder and copies into it", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  mf <- file.path(f$out, "S2", "assemble", "mf")
  unlink(mf, recursive = TRUE)
  expect_no_warning(auto_pick_candidate(f$con, f$out, "S2", "mf"))
  expect_true(dir.exists(mf))
  expect_true(file.exists(file.path(mf, "blast_genbank_201.txt")))
  expect_true(file.exists(file.path(mf, "blast_ref_ACC2", "remote_blast_ref.json")))
})

test_that("a failed copy after the pick is reported and the pick stands", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  unlink(file.path(f$out, "S2", "assemble", "mf"), recursive = TRUE)
  file.create(file.path(f$out, "S2", "assemble", "mf"))
  expect_warning(auto_pick_candidate(f$con, f$out, "S2", "mf"), "could not be copied")
  expect_equal(DBI::dbGetQuery(f$con, "SELECT auto_pick FROM assemble WHERE ID = 'S2'")$auto_pick, "mf")
})

test_that("changing the pick sends the sample back to its Auto set", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  auto_pick_candidate(f$con, f$out, "S2", "mf")
  auto_assign(f$con, character(0), NA, rerun = "S2")
  expect_equal(auto_row(f$con, "S2"), data.frame(assemble_opts = "auto1", auto_set = "auto1",
                                                 auto_pick = NA_character_, assemble_switch = 1L))
  expect_identical(auto_unpicked(f$con, "S2"), "S2")
})

test_that("auto_table_actions swaps the row buttons only for finished unpicked Auto samples", {
  df <- data.frame(ID = c("S1", "S2", "S3", "S4"), assemble_switch = c(2, 2, 4, 3),
                   auto_n = c(NA, 2L, 2L, 0L), assemble_notes = c("note", "", "", "failed"),
                   output = "output", view = "details", blast_hits = "All BLAST Hits")
  out <- auto_table_actions(df)
  expect_equal(out[1, ], df[1, ])
  expect_equal(out$view, c("details", "pick", "details", "pick"))
  expect_equal(out$output, c("output", NA, "output", "output"))
  expect_equal(out$blast_hits, c("All BLAST Hits", "none", "All BLAST Hits", "none"))
  expect_equal(out$assemble_notes, c("note", "Multi: 2 results, pick one", "", "failed"))
  df$assemble_switch[4] <- 2
  expect_match(auto_table_actions(df)$assemble_notes[4], "^Multi: no usable result\\. Open Compare and pick")
})

test_that("the Auto member query is built from the start of sqlRead", {
  rd <- nf_sql("assemble_workflow.nf", "sqlRead")
  expect_true(startsWith(rd, "SELECT a.ID, a.assemble_opts,"))
  src <- paste(readLines(app_sys("nextflow", "modules", "assemble_workflow.nf"), warn = FALSE), collapse = "\n")
  expect_match(src, ".replace('SELECT a.ID, a.assemble_opts,', 'SELECT a.ID, opts.assemble_opts,')", fixed = TRUE)
})

test_that("annotation admits locked samples, picked or not, with or without the Auto columns", {
  q <- nf_sql("annotate_workflow.nf", "sqlRead")
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 1")
  expect_setequal(unique(DBI::dbGetQuery(f$con, q)$ID), c("S1", "S2"))
  # user-assembly projects carry no Auto columns
  DBI::dbExecute(f$con, "UPDATE assemble SET auto_pick = NULL")
  DBI::dbExecute(f$con, "ALTER TABLE assemble DROP COLUMN auto_pick")
  DBI::dbExecute(f$con, "ALTER TABLE assemble DROP COLUMN auto_set")
  expect_setequal(unique(DBI::dbGetQuery(f$con, q)$ID), c("S1", "S2"))
})

auto_tab_opts <- function() {
  cols <- c("assemble_opts", "cpus", "memory", "getOrganelle", "seeds_db", "labels_db",
            "assembler", "mitofinder_db", "mitofinder", "max_paths", "max_scaffolds",
            "min_assembly_length", "join_scaffolds", "keep_contigs", "maptoref_ref", "maptoref_mapper",
            "maptoref", "maptoref_consensus", "maptoref_iter", "maptoref_topology",
            "mitoz", "mitoz_clade", "auto_members", "auto_next_block")
  mk <- function(name, assembler, clade = NA_character_, members = NA_character_) {
    r <- data.frame(assemble_opts = name, cpus = 4L, memory = 16L, getOrganelle = "-R 10",
                    seeds_db = "seeds.fa", labels_db = "labels.fa", assembler = assembler,
                    mitofinder_db = "db.gb", mitofinder = "--override", max_paths = 5L,
                    max_scaffolds = 10L, min_assembly_length = 1000L, join_scaffolds = 1L, keep_contigs = 0L,
                    maptoref_ref = "r.gb", maptoref_mapper = "bwa", maptoref = NA_character_,
                    maptoref_consensus = NA_character_, maptoref_iter = 1L,
                    maptoref_topology = "circular", mitoz = "", mitoz_clade = clade,
                    auto_members = members, auto_next_block = NA_integer_,
                    stringsAsFactors = FALSE)
    r[cols]
  }
  o <- rbind(mk("default", "GetOrganelle"), mk("mf1", "MitoFinder"),
        mk("mz1", "MitoZ", clade = .mitoz_clades[1]), mk("map1", "MapToRef"),
        mk("auto1", "Auto", members = "1=default;2=mf1"),
        mk("MitoFinder-fast", "MitoFinder"),
        mk("Multi-trio", "Auto", members = "1=default;2=MitoFinder-fast;3=mz1"),
        mk("MitoZ-odd", "GetOrganelle"))
  o$min_assembly_length[o$assemble_opts == "Multi-trio"] <- 800L
  o
}

test_that("name helpers map stored, short, and shown", {
  opts <- auto_tab_opts()
  expect_equal(opts_kind(c("Auto", "MitoZ")), c("Multi", "MitoZ"))
  expect_equal(opts_short(c("default", "MitoFinder-fast", "MitoZ-odd"),
                          c("GetOrganelle", "MitoFinder", "GetOrganelle")),
               c("default", "fast", "MitoZ-odd"))
  expect_equal(opts_shown(c("default", "MitoFinder-fast", "auto1", "Multi-trio", NA),
                          c("GetOrganelle", "MitoFinder", "Auto", "Auto", NA)),
               c("GetOrganelle-default", "MitoFinder-fast", "Multi-auto1", "Multi-trio", NA))
  expect_equal(opts_shorts(opts, "MitoFinder"), c("mf1", "fast"))
  expect_equal(opts_shown("x", NA), "x")
  expect_equal(opts_stored("default", "GetOrganelle", opts), "default")
  expect_equal(opts_stored("fast", "MitoFinder", opts), "MitoFinder-fast")
  expect_equal(opts_stored("default", "MitoZ", opts), "MitoZ-default")
  expect_equal(opts_stored("trio", "Auto", opts), "Multi-trio")
  expect_equal(opts_stored("new", "Auto", opts), "Multi-new")
})

test_that("opts_name_problem flags empty, bad characters, and clashes", {
  opts <- auto_tab_opts()
  expect_equal(opts_name_problem("default", "MitoZ", opts), "")
  expect_equal(opts_name_problem("", "MitoZ", opts), "Choose or name a parameter set.")
  expect_equal(opts_name_problem(NA, "Auto", opts), "Name the multi-method set.")
  expect_equal(opts_name_problem("a;b", "MitoZ", opts), "The set name cannot contain ; or =.")
  expect_equal(opts_name_problem("odd", "MitoZ", opts), "That name is taken. Choose another.")
  expect_equal(opts_name_problem("mf1", "MitoFinder", opts), "")
})

test_that("auto_tab_status uses on/attention/off and the multi-only max paths rule", {
  opts <- auto_tab_opts()
  v <- as.list(opts[opts$assemble_opts == "default", auto_tab_fields("GetOrganelle")])
  st <- function(...) auto_tab_status(...)$state
  expect_equal(st("GetOrganelle", FALSE, "default", v, opts, 1), "off")
  expect_equal(st("GetOrganelle", TRUE, "default", v, opts, 1), "on")
  expect_equal(st("GetOrganelle", TRUE, "", v, opts, 1), "attention")
  expect_equal(st("MitoZ", TRUE, "odd", as.list(opts[opts$assemble_opts == "mz1", auto_tab_fields("MitoZ")]), opts, 1), "attention")
  big <- modifyList(v, list(max_paths = 150))
  expect_equal(st("GetOrganelle", TRUE, "brandnew", big, opts, 1), "on")
  expect_equal(st("GetOrganelle", TRUE, "brandnew", big, opts, 2), "attention")
  expect_equal(st("GetOrganelle", TRUE, "default", big, opts, 1), "attention")
  mp <- as.list(opts[opts$assemble_opts == "map1", auto_tab_fields("MapToRef")])
  expect_equal(st("MapToRef", TRUE, "map1", mp, opts, 1), "on")
  expect_equal(st("MapToRef", TRUE, "map1", modifyList(mp, list(maptoref = "a$b")), opts, 1), "attention")
  expect_equal(auto_tab_status("GetOrganelle", TRUE, "default", modifyList(v, list(seeds_db = "")), opts, 1)$reason,
               "GetOrganelle seed database is not set.")
  expect_equal(auto_tab_status("GetOrganelle", TRUE, "default", modifyList(v, list(min_assembly_length = NA)), opts, 1)$reason,
               "Min assembly length is not set.")
  expect_equal(auto_tab_status("GetOrganelle", TRUE, "default", big, opts, 2)$reason,
               "Max assembly paths must be 99 or less for multi-method runs.")
  expect_equal(auto_tab_status("GetOrganelle", TRUE, "default", v, opts, 1)$reason, "")
  expect_equal(st("GetOrganelle", TRUE, "default", modifyList(v, list(min_assembly_length = NA)), opts, 2), "on")
  abc <- auto_tab_status("GetOrganelle", TRUE, "default", modifyList(v, list(max_paths = "abc")), opts, 1)
  expect_equal(abc$state, "attention")
  expect_equal(abc$reason, "Max assembly paths is not set.")
  txt <- modifyList(v, list(max_paths = "100"))
  expect_equal(st("GetOrganelle", TRUE, "brandnew", txt, opts, 2), "attention")
  expect_equal(st("GetOrganelle", TRUE, "brandnew", txt, opts, 1), "on")
  expect_true("min_assembly_length" %in% auto_tab_fields("MitoZ"))
})

test_that("opts_window_state reads single, multi, and picked samples", {
  opts <- auto_tab_opts()
  s <- opts_window_state(opts, "mf1")
  expect_equal(names(s$on), OPTS_METHODS)
  expect_equal(unname(s$on), c(FALSE, TRUE, FALSE, FALSE))
  expect_equal(s$sets[["MitoFinder"]], "mf1")
  expect_equal(s$sets[["GetOrganelle"]], "default")
  expect_true(is.na(s$multi)); expect_false(s$picked)
  m <- opts_window_state(opts, "Multi-trio")
  expect_equal(unname(m$on), c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(unname(m$sets[1:3]), c("default", "MitoFinder-fast", "mz1"))
  expect_equal(m$multi, "Multi-trio")
  p <- opts_window_state(opts, "default", auto_set = "Multi-trio")
  expect_equal(unname(p$on), c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(p$multi, "Multi-trio"); expect_true(p$picked)
})

test_that("opts_window_state with no GetOrganelle rows leaves it unset", {
  opts <- auto_tab_opts()
  expect_true(is.na(opts_window_state(opts[opts$assembler != "GetOrganelle", ], "mf1")$sets[["GetOrganelle"]]))
})

test_that("opts_multi_changed detects new, member, and min length changes", {
  opts <- auto_tab_opts()
  expect_true(opts_multi_changed(opts, "Multi-new", c("default", "mf1"), 500))
  expect_false(opts_multi_changed(opts, "Multi-trio", c("mz1", "default", "MitoFinder-fast"), 800))
  expect_true(opts_multi_changed(opts, "Multi-trio", c("default", "mz1"), 800))
  expect_true(opts_multi_changed(opts, "Multi-trio", c("default", "MitoFinder-fast", "mz1"), 500))
})

test_that("auto_assign detach leaves the Auto set for good", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  auto_assign(con, "S3", "mf", detach = TRUE)
  expect_equal(auto_row(con, "S3"), data.frame(assemble_opts = "mf", auto_set = NA_character_,
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_false("S3" %in% DBI::dbGetQuery(con, "SELECT ID FROM auto_candidates")$ID)
  auto_assign(con, "S2", "auto1", detach = TRUE)
  expect_equal(auto_row(con, "S2")$auto_set, NA_character_)
  con2 <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con2), add = TRUE)
  auto_assign(con2, "S3", "mf")
  expect_equal(auto_row(con2, "S3")$assemble_opts, "auto1")
})

test_that("auto_tab_panel opens a new set editable and a saved set locked", {
  opts <- auto_tab_opts()
  html <- function(set) shiny::withReactiveDomain(shiny::MockShinySession$new(), {
    as.character(auto_tab_panel(shiny::NS("x"), opts, "MitoFinder", set, TRUE))
  })
  expect_false(grepl("shinyjs-disabled", html(NA)))
  expect_true(grepl("shinyjs-disabled", html("default")))
})

test_that("auto_tab_new_row copies default with new name and method", {
  opts <- auto_tab_opts()
  r <- auto_tab_new_row(opts, "MitoFinder", "mf_new")
  expect_equal(nrow(r), 1L)
  expect_equal(names(r), names(opts))
  expect_equal(r$assemble_opts, "mf_new")
  expect_equal(r$assembler, "MitoFinder")
  expect_equal(r$mitofinder_db, "db.gb")
  expect_true(is.na(r$auto_members))
  expect_true(is.na(r$maptoref_ref))
})

test_that("auto_tab_changed is TRUE only for new or different values", {
  opts <- auto_tab_opts()
  row <- opts[opts$assemble_opts == "default", ]
  v <- as.list(row[, auto_tab_fields("GetOrganelle")])
  expect_false(auto_tab_changed(v, row))
  expect_true(auto_tab_changed(modifyList(v, list(cpus = v$cpus + 1)), row))
  expect_true(auto_tab_changed(v, row[0, ]))
  expect_false(auto_tab_changed(modifyList(v, list(getOrganelle = paste0(v$getOrganelle, " "))), row))
  expect_false(auto_tab_changed(modifyList(v, list(join_scaffolds = TRUE)), row))
  expect_true(auto_tab_changed(modifyList(v, list(join_scaffolds = FALSE)), row))
})

test_that("auto_tab_changed compares numbers numerically", {
  opts <- auto_tab_opts()
  row <- opts[opts$assemble_opts == "default", ]
  row$cpus <- 100000L
  v <- as.list(row[, auto_tab_fields("GetOrganelle")])
  expect_false(auto_tab_changed(modifyList(v, list(cpus = 100000)), row))
  expect_false(auto_tab_changed(modifyList(v, list(memory = "16")), row))
  expect_true(auto_tab_changed(modifyList(v, list(cpus = 100001)), row))
})

test_that("a copied option set never inherits an expected shape", {
  o <- auto_tab_opts()
  o$auto_shape <- "linear"
  expect_true(is.na(auto_tab_new_row(o, "Auto", "auto2")$auto_shape))
})

test_that("auto_tab_new_row keeps opts columns when optional ones are missing", {
  o <- auto_tab_opts()[, c("assemble_opts", "assembler", "cpus")]
  expect_equal(names(auto_tab_new_row(o, "MitoZ", "x")), names(o))
})

test_that("auto_tabs_save writes new and changed members with the Auto set", {
  d <- withr::local_tempdir()
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(d))
  on.exit(DBI::dbDisconnect(con))
  o <- DBI::dbGetQuery(con, "SELECT * FROM assemble_opts")
  mz <- auto_tab_new_row(o, "MitoZ", "mz_new")
  mz$mitoz_clade <- "Chordata"
  a <- auto_tab_new_row(o, "Auto", "auto1")
  a$auto_members <- "1=default;2=mz_new"
  a$auto_next_block <- 3L
  auto_tabs_save(con, a, mz)
  o2 <- DBI::dbGetQuery(con, "SELECT * FROM assemble_opts")
  expect_equal(o2$assembler[o2$assemble_opts == "mz_new"], "MitoZ")
  expect_equal(o2$mitoz_clade[o2$assemble_opts == "mz_new"], "Chordata")
  expect_equal(o2$auto_members[o2$assemble_opts == "auto1"], "1=default;2=mz_new")
  def <- o[o$assemble_opts == "default", ]
  def$cpus <- 7L
  auto_tabs_save(con, a, def)
  auto_tabs_save(con, a, o[0, ])
  o3 <- DBI::dbGetQuery(con, "SELECT * FROM assemble_opts")
  expect_equal(nrow(o3), nrow(o2))
  expect_equal(o3$cpus[o3$assemble_opts == "default"], 7L)
})

test_that("auto_tabs_save writes nothing when a later row fails", {
  d <- withr::local_tempdir()
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(d))
  on.exit(DBI::dbDisconnect(con))
  o <- DBI::dbGetQuery(con, "SELECT * FROM assemble_opts")
  a <- auto_tab_new_row(o, "Auto", NA_character_)
  expect_error(auto_tabs_save(con, a, auto_tab_new_row(o, "MitoZ", "mz_new")))
  expect_false("mz_new" %in% DBI::dbGetQuery(con, "SELECT assemble_opts FROM assemble_opts")$assemble_opts)
})

test_that("auto_tabs_save with no Auto row writes only the member rows", {
  d <- withr::local_tempdir()
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(d))
  on.exit(DBI::dbDisconnect(con))
  o <- DBI::dbGetQuery(con, "SELECT * FROM assemble_opts")
  auto_tabs_save(con, NULL, auto_tab_new_row(o, "MitoFinder", "MitoFinder-default"))
  o2 <- DBI::dbGetQuery(con, "SELECT * FROM assemble_opts")
  expect_equal(nrow(o2), nrow(o) + 1L)
  expect_equal(o2$assembler[o2$assemble_opts == "MitoFinder-default"], "MitoFinder")
  auto_tabs_save(con, NULL, NULL)
  expect_equal(nrow(DBI::dbGetQuery(con, "SELECT * FROM assemble_opts")), nrow(o2))
})

test_that("opts_save_plan picks rows, target, and the Auto row", {
  opts <- auto_tab_opts()
  tab <- function(m, short, set = short, ...) {
    list(short = short, vals = modifyList(as.list(opts[opts$assemble_opts == set, auto_tab_fields(m)]), list(...)))
  }
  p <- opts_save_plan(opts, list(GetOrganelle = tab("GetOrganelle", "default")))
  expect_null(p$rows); expect_null(p$auto); expect_equal(p$target, "default"); expect_false(p$shared)
  p <- opts_save_plan(opts, list(MitoFinder = tab("MitoFinder", "default", "mf1")))
  expect_equal(p$rows$assemble_opts, "MitoFinder-default")
  expect_equal(p$rows$assembler, "MitoFinder")
  expect_equal(p$changed, "MitoFinder-default"); expect_equal(p$target, "MitoFinder-default")
  p <- opts_save_plan(opts, list(GetOrganelle = tab("GetOrganelle", "default", cpus = 3)))
  expect_identical(p$rows$cpus, 3L)
  # one method: min length is the tab's own; two or more: it is left out
  p <- opts_save_plan(opts, list(GetOrganelle = tab("GetOrganelle", "default", min_assembly_length = 1234)))
  expect_identical(p$rows$min_assembly_length, 1234L)
  two <- list(GetOrganelle = tab("GetOrganelle", "default", min_assembly_length = 1234),
              MitoFinder = tab("MitoFinder", "mf1"))
  p <- opts_save_plan(opts, two, "new", 700)
  expect_null(p$rows)
  expect_equal(p$target, "Multi-new")
  expect_equal(p$auto$assembler, "Auto")
  expect_equal(p$auto$auto_members, "1=default;2=mf1")
  expect_equal(p$auto$auto_next_block, 3L)
  expect_identical(p$auto$min_assembly_length, 700L)
  expect_false(p$shared)
  two$GetOrganelle <- tab("GetOrganelle", "default", cpus = 2, min_assembly_length = 1234)
  p <- opts_save_plan(opts, two, "new", 700)
  expect_equal(p$rows$assemble_opts, "default")
  expect_identical(p$rows$min_assembly_length, 1000L)
  trio <- list(GetOrganelle = tab("GetOrganelle", "default"), MitoFinder = tab("MitoFinder", "fast", "MitoFinder-fast"),
               MitoZ = tab("MitoZ", "mz1"))
  p <- opts_save_plan(opts, trio, "trio", 800)
  expect_null(p$auto); expect_null(p$rows); expect_equal(p$target, "Multi-trio")
  p <- opts_save_plan(opts, trio, "trio", 900)
  expect_equal(p$auto$auto_members, "1=default;2=MitoFinder-fast;3=mz1")
  expect_true(p$shared)
  p <- opts_save_plan(opts, trio[1:2], "trio", 800)
  expect_equal(p$auto$auto_members, "1=default;2=MitoFinder-fast")
  mp <- tab("MapToRef", "map1", maptoref_mapper = "bowtie2", maptoref = " ", maptoref_iter = 2)
  p <- opts_save_plan(opts, list(MapToRef = mp))
  expect_equal(p$rows$maptoref, .mtr_mapper_defaults[["bowtie2"]])
  expect_equal(p$rows$maptoref_consensus, .mtr_default_consensus)
  expect_identical(p$rows$maptoref_iter, 2L)
})

test_that("auto_assign detach still sends rerun samples back to their Auto set", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  auto_assign(con, "S3", "default", rerun = "S2", detach = TRUE)
  expect_equal(auto_row(con, "S3"), data.frame(assemble_opts = "default", auto_set = NA_character_,
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_equal(auto_row(con, "S2"), data.frame(assemble_opts = "auto1", auto_set = "auto1",
                                               auto_pick = NA_character_, assemble_switch = 1L))
  expect_true("S2" %in% DBI::dbGetQuery(con, "SELECT ID FROM auto_candidates")$ID)
})

test_that("opts_save_write writes nothing when the assignment fails after the set rows", {
  con <- auto_use_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(con))
  o <- DBI::dbGetQuery(con, "SELECT * FROM assemble_opts")
  a <- DBI::dbGetQuery(con, "SELECT * FROM assemble")
  DBI::dbExecute(con, "CREATE TRIGGER no_assign BEFORE UPDATE ON assemble BEGIN SELECT RAISE(ABORT, 'busy'); END")
  plan <- list(rows = auto_tab_new_row(o, "MitoFinder", "MitoFinder-new"), auto = NULL, target = "MitoFinder-new")
  expect_error(opts_save_write(con, plan, "S4", "S1", detach = TRUE), "busy")
  expect_equal(DBI::dbGetQuery(con, "SELECT * FROM assemble_opts"), o)
  expect_equal(DBI::dbGetQuery(con, "SELECT * FROM assemble"), a)
  DBI::dbExecute(con, "DROP TRIGGER no_assign")
  opts_save_write(con, plan, "S4", "S1", detach = TRUE)
  expect_true("MitoFinder-new" %in% DBI::dbGetQuery(con, "SELECT assemble_opts FROM assemble_opts")$assemble_opts)
  expect_equal(auto_row(con, "S4")$assemble_opts, "MitoFinder-new")
})

test_that("a pick can be undone, restoring every row and dropping later work", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  snap <- function() lapply(c("assemble", "assemblies", "annotate", "auto_candidates"), function(t) {
    d <- DBI::dbGetQuery(f$con, paste("SELECT * FROM", t, "WHERE ID = 'S2'"))
    d[do.call(order, unname(as.list(d[intersect(c("path", "scaffold", "assemble_opts"), names(d))]))), , drop = FALSE]
  })
  before <- snap()
  expect_equal(auto_undo_ids(f$con), character(0))
  suppressWarnings(auto_pick_candidate(f$con, f$out, "S2", "mf"))
  expect_equal(auto_undo_ids(f$con), "S2")
  expect_false(auto_pick_touched(f$con, "S2"))
  DBI::dbExecute(f$con, "UPDATE assemblies SET edited = 1, sequence = 'ACGT' WHERE ID = 'S2' AND path = 201")
  expect_true(auto_pick_touched(f$con, "S2"))
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'S2'")
  expect_error(auto_unpick(f$con, "S2"), "locked")
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 0 WHERE ID = 'S2'")
  auto_unpick(f$con, "S2")
  after <- snap()
  for (i in seq_along(before)) expect_equal(after[[i]], before[[i]], ignore_attr = TRUE)
  expect_equal(auto_unpicked(f$con, "S2"), "S2")
  expect_equal(auto_undo_ids(f$con), character(0))
  expect_error(auto_unpick(f$con, "S2"), "no pick")
})

test_that("depth for the compare viewer is binned to a fixed number of windows", {
  x <- auto_cross_depth(paste(rep(c(10, 30), 3000), collapse = " "), bins = 1000L)
  expect_equal(x$bin, 6L)
  expect_equal(length(x$depth), 1000L)
  expect_true(all(x$depth == 20L))
  expect_null(auto_cross_depth(NA_character_)$depth)
})

test_that("contigs line up on a GenBank reference with per-row states", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  ref <- "ACGTACGTAC"
  if (!DBI::dbExistsTable(f$con, "blast_ref_sequences")) {
    DBI::dbExecute(f$con, "CREATE TABLE blast_ref_sequences (accession TEXT, sequence TEXT)")
  }
  DBI::dbExecute(f$con, "INSERT INTO blast_ref_sequences (accession, sequence) VALUES ('R1', ?)", params = list(ref))
  # 101.1: reference rotated by 2, one base change, a 2-base insertion, plus strand
  # 201.1: minus strand, covers reference 1-6 only
  DBI::dbExecute(f$con, "UPDATE assemblies SET sequence = 'GTACTTTGTAC', topology = 'circular' WHERE ID = 'S2' AND path = 101")
  DBI::dbExecute(f$con, "UPDATE assemblies SET sequence = 'GTACGT' WHERE ID = 'S2' AND path = 201 AND scaffold = 1")
  DBI::dbExecute(f$con, "INSERT INTO blast_ref_alignment (ID, path, scaffold, accession, aligned_sample, aligned_ref,
                         rotation, ref_length, strand, sample_rotation) VALUES
                         ('S2', 101, 1, 'R1', 'GTACTTTGTA-C', 'GTAC--GTACAC', 2, 10, '+', 0),
                         ('S2', 201, 1, 'R1', 'ACGTAC----', 'ACGTACGTAC', 0, 10, '-', 0)")
  sh <- data.frame(set = c("default", "mf", "mf"), path = c(101L, 201L, 201L), scaffold = c(1L, 1L, 2L))
  p <- auto_ref_payload(f$con, "S2", sh, "R1")
  expect_equal(p$ncol, 12L)
  expect_equal(vapply(p$rows, function(r) r$key, ""), c("ref", "101.1", "201.1", "201.2"))
  expect_equal(p$rows[[1]]$aligned, "ACGTAC--GTAC")
  expect_equal(p$rows[[1]]$states, "000000550000")
  r <- p$rows[[2]]
  expect_equal(r$aligned, "-CGTACTTTGTA")
  expect_equal(c(r$start, r$dir), c(11L, 1L))
  expect_equal(substr(r$states, 7, 8), "44")
  expect_match(r$states, "3")
  r <- p$rows[[3]]
  expect_equal(r$aligned, "ACGTAC------")
  expect_equal(r$states, "000000555555")
  expect_equal(c(r$start, r$dir), c(6L, -1L))
  expect_false(p$rows[[4]]$placed)
  expect_equal(unname(auto_ref_refs(f$con, "S2", sh)), "R1")
})

test_that("assembly_files lists a sample's output files by parameter set, named by kind", {
  d <- withr::local_tempdir()
  mk <- function(...) {
    f <- file.path(d, "S1", "assemble", ...)
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    writeLines("x", f)
  }
  mk("mf", "S1_assembly_201.fasta"); mk("mf", "S1_all_contigs.fasta.gz"); mk("mf", "S1_all_contigs_info.txt")
  mk("mf", "blast_ref_ACC", "ref.json"); mk("go", "assembler.log.txt"); mk("go", "S1_assembly_101_coverage.csv")
  f <- assembly_files(d, "S1")
  expect_identical(f$folder, c("go", "go", "mf", "mf", "mf"))
  expect_setequal(f$kind, c("Assembler log", "Coverage", "All contigs", "All contigs: settings used", "Assembly"))
  expect_false("ref.json" %in% f$file)
  expect_true(all(file.exists(f$path)))
  expect_equal(nrow(assembly_files(d, "nope")), 0L)
})

test_that("stale_assemble_dirs reads an unpicked sample's files from each method's folder", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "UPDATE assemble SET assemble_lock = 1")
  expect_equal(nrow(stale_assemble_dirs(f$con, f$out, pending_only = FALSE)), 0L)
  expect_equal(nrow(stale_assemble_dirs(f$con, f$out)), 0L)
  file.remove(file.path(f$out, "S2", "assemble", "mf", "S2_assembly_201.fasta"))
  s <- stale_assemble_dirs(f$con, f$out, pending_only = FALSE)
  expect_equal(s$ID, "S2")
  expect_equal(s$assemble_opts, "mf")
  expect_equal(s$expected, file.path(f$out, "S2", "assemble", "mf"))
})
