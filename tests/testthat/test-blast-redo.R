# Search GenBank again: schema, plan, queue, cancel, lock, confirm text

br_db <- function(ids, env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  mapping <- file.path(d, "mapping.csv")
  utils::write.csv(data.frame(ID = ids, Taxon = "Danio rerio",
                              R1 = paste0(ids, "_R1.fastq.gz"), R2 = paste0(ids, "_R2.fastq.gz")),
                   mapping, row.names = FALSE)
  db <- file.path(d, ".sqlite")
  suppressWarnings(new_db(db_path = db, mapping_fn = mapping))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  withr::defer(DBI::dbDisconnect(con), envir = env)
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 2, assemble_lock = 0, assemble_opts = 'default',
                       paths = 1, scaffolds = 1")
  DBI::dbExecute(con, "DELETE FROM annotate")
  out <- file.path(d, "out")
  dir.create(out)
  list(con = con, out = out)
}

br_contigs <- function(db, id, n = 1L, len = 16000L, files = TRUE, ignore = 0L) {
  DBI::dbAppendTable(db$con, "assemblies", data.frame(
    ID = id, path = 1L, scaffold = seq_len(n), topology = "linear", length = len, length_raw = len,
    ignore = ignore, depth = "10 10", sequence = "ACGT"))
  if (files) {
    dir <- file.path(db$out, id, "assemble", "default")
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    writeLines(">x", file.path(dir, paste0(id, "_assembly_1.fasta")))
  }
}

br_x <- function(db, sql) DBI::dbExecute(db$con, sql)

BR_MSG <- c(
  locked = "This sample is locked, so the pipeline will not search for it. Unlock it first.",
  unpicked = "This multi-method sample has no result picked yet. Pick one with Compare and pick first; the search then uses the picked contigs.",
  not_finished = "This sample is Ready to run. Only finished samples (Success or Failed) can search again; otherwise the search runs as part of the assembly.",
  no_contigs = "This sample has no contigs to search. Set it to Ready to run to assemble it again.",
  missing_output = "This sample's assembly files are not on disk, so there is nothing to search. Set it to Ready to run to assemble it again.",
  blast_off = "BLAST is turned off in this sample's BLAST options, so the pipeline would not search. Turning it on sets the sample to Ready to run, and the next update assembles and searches it.",
  too_short = "None of this sample's contigs reaches the minimum assembly length, so there is nothing to search.",
  interrupted = "The last GenBank search for this sample was stopped before it finished. It runs again on the next update."
)

test_that("new projects have blast_switch, empty for every sample", {
  d <- withr::local_tempdir()
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(d))
  withr::defer(DBI::dbDisconnect(con))
  expect_true(all(is.na(DBI::dbGetQuery(con, "SELECT blast_switch FROM assemble")$blast_switch)))

  u <- withr::local_tempdir()
  mapping_fn <- file.path(u, "mapping.csv")
  utils::write.csv(data.frame(ID = c("s1", "s2"), Taxon = "Danio rerio", Assembly = c("s1.fasta", "s2.fasta"),
                              Topology = "linear"), mapping_fn, row.names = FALSE)
  new_db_userAsmb(db_path = file.path(u, ".sqlite"), mapping_fn = mapping_fn, no_raw_data = TRUE)
  con2 <- DBI::dbConnect(RSQLite::SQLite(), file.path(u, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con2))
  b <- DBI::dbGetQuery(con2, "SELECT blast_switch FROM assemble")$blast_switch
  expect_length(b, 2L)
  expect_true(all(is.na(b)))
})

test_that("blast_redo_plan classifies samples in the design's order", {
  ids <- c("R2", "R3", "LK", "QU", "IN", "UP", "NF", "NC", "MO", "BO", "TS")
  db <- br_db(ids)
  for (id in setdiff(ids, c("NC", "MO", "TS"))) br_contigs(db, id)
  br_contigs(db, "MO", files = FALSE)
  br_contigs(db, "TS", len = 100L)
  br_x(db, "UPDATE assemble SET assemble_switch = 3 WHERE ID = 'R3'")
  br_x(db, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'LK'")
  br_x(db, "UPDATE assemble SET blast_switch = 1 WHERE ID = 'QU'")
  br_x(db, "UPDATE assemble SET assemble_switch = 4, blast_switch = 2 WHERE ID = 'IN'")
  br_x(db, "UPDATE assemble SET auto_set = 'default' WHERE ID = 'UP'")
  br_x(db, "UPDATE assemble SET assemble_switch = 1 WHERE ID = 'NF'")
  br_x(db, "INSERT INTO blast_opts (blast_opts, run_blast) VALUES ('off', 0)")
  br_x(db, "UPDATE assemble SET blast_opts = 'off' WHERE ID = 'BO'")

  p <- blast_redo_plan(db$con, db$out, ids)
  expect_named(p, c("ID", "state", "message", "short"))
  expect_equal(p$ID, ids)
  expect_equal(p$state, c("ready", "ready", "locked", "queued", "interrupted", "unpicked",
                          "not_finished", "no_contigs", "missing_output", "blast_off", "too_short"))
  m <- stats::setNames(p$message, p$state)
  for (s in names(BR_MSG)) expect_identical(unname(m[s]), unname(BR_MSG[s]))
  expect_match(m[["not_finished"]], "Ready to run", fixed = TRUE)
  expect_equal(p$short[p$ID == "LK"], "locked; unlock first")
  expect_equal(p$short[p$ID == "QU"], "already queued")
  expect_true(all(is.na(p$message[p$state == "ready"])))

  # a sample with no blast_opts row counts as BLAST off
  br_x(db, "UPDATE assemble SET blast_opts = 'gone' WHERE ID = 'R2'")
  expect_equal(blast_redo_plan(db$con, db$out, "R2")$state, "blast_off")
})

test_that("blast_redo_plan on 600 samples takes under 2 s", {
  ids <- sprintf("S%03d", 1:600)
  db <- br_db(ids)
  DBI::dbAppendTable(db$con, "assemblies", data.frame(
    ID = rep(ids, each = 2), path = 1L, scaffold = 1:2, topology = "linear", length = 9000L,
    length_raw = 9000L, ignore = 0L, depth = "10 10", sequence = "ACGT"))
  for (id in ids[1:300]) {
    dir.create(file.path(db$out, id, "assemble", "default"), recursive = TRUE)
    writeLines(">x", file.path(db$out, id, "assemble", "default", paste0(id, "_assembly_1.fasta")))
  }
  t <- system.time(p <- blast_redo_plan(db$con, db$out, ids))[["elapsed"]]
  expect_lt(t, 2)
  expect_equal(nrow(p), 600L)
  expect_equal(sum(p$state == "ready"), 300L)
})

br_scaffold_db <- function(env = parent.frame()) {
  db <- br_db(c("SC", "LK"), env = env)
  br_contigs(db, "SC", n = 3L, ignore = 1L)
  br_contigs(db, "LK")
  DBI::dbAppendTable(db$con, "assemblies", data.frame(
    ID = "SC", path = 0L, scaffold = 0L, topology = "linear", length = 15000L, length_raw = 15000L,
    ignore = 0L, depth = "10 10", sequence = "ACGT"))
  dir <- file.path(db$out, "SC", "assemble", "default")
  writeLines(">x", file.path(dir, "SC_assembly_0.fasta"))
  writeLines("x", file.path(dir, "SC_assembly_0_coverageStats.csv"))
  DBI::dbAppendTable(db$con, "scaffold_junctions", data.frame(
    ID = "SC", junction = 1:2, gap_index = 1:2, start = c(100L, 200L), end = c(150L, 250L),
    gap_bases = 50L, size_known = 1L, time_stamp = 1))
  br_x(db, "UPDATE assemble SET paths = -1, scaffolds = 1, assemble_switch = 2, join_switch = 1,
            assemble_notes = '[Assembly edited: Joined 3 contigs into a scaffold.] Kept note.',
            join_notes = 'Joined 3 contigs.' WHERE ID = 'SC'")
  br_x(db, "UPDATE assemble SET assemble_lock = 1 WHERE ID = 'LK'")
  db
}

test_that("queue_blast_redo deletes the scaffold, sets the flag, and cancels a queued join", {
  db <- br_scaffold_db()
  before_lk <- DBI::dbGetQuery(db$con, "SELECT * FROM assemble WHERE ID = 'LK'")
  before_lk_asm <- DBI::dbGetQuery(db$con, "SELECT * FROM assemblies WHERE ID = 'LK'")

  queue_blast_redo(db$con, db$out, c("SC", "LK"))

  asm <- DBI::dbGetQuery(db$con, "SELECT path, ignore FROM assemblies WHERE ID = 'SC'")
  expect_false(any(asm$path == 0))
  expect_true(all(asm$ignore == 0))
  expect_equal(DBI::dbGetQuery(db$con, "SELECT COUNT(*) AS n FROM scaffold_junctions WHERE ID = 'SC'")$n, 0L)
  dir <- file.path(db$out, "SC", "assemble", "default")
  expect_false(any(file.exists(file.path(dir, c("SC_assembly_0.fasta", "SC_assembly_0_coverageStats.csv")))))
  expect_true(file.exists(file.path(dir, "SC_assembly_1.fasta")))
  a <- DBI::dbGetQuery(db$con, "SELECT * FROM assemble WHERE ID = 'SC'")
  expect_true(is.na(a$join_notes))
  expect_equal(a$blast_switch, 1L)
  expect_true(is.na(a$join_switch))
  expect_equal(a$paths, 1L)
  expect_equal(a$scaffolds, 3L)
  expect_equal(a$assemble_notes, "Kept note.")

  expect_identical(DBI::dbGetQuery(db$con, "SELECT * FROM assemble WHERE ID = 'LK'"), before_lk)
  expect_identical(DBI::dbGetQuery(db$con, "SELECT * FROM assemblies WHERE ID = 'LK'"), before_lk_asm)
})

test_that("cancel_blast_redo changes only blast_switch", {
  db <- br_scaffold_db()
  br_x(db, "UPDATE assemble SET blast_switch = 1 WHERE ID = 'SC'")
  before <- DBI::dbGetQuery(db$con, "SELECT * FROM assemble WHERE ID = 'SC'")
  cancel_blast_redo(db$con, "SC")
  after <- DBI::dbGetQuery(db$con, "SELECT * FROM assemble WHERE ID = 'SC'")
  expect_true(is.na(after$blast_switch))
  expect_identical(after[names(after) != "blast_switch"], before[names(before) != "blast_switch"])
})

test_that("cancelling or locking takes back the promise that a stopped search runs again", {
  note <- paste("[blast] The GenBank search was stopped before it finished, so this sample has no GenBank reference.",
                "It is queued again and runs on the next update.")
  left <- "[blast] The GenBank search was stopped before it finished, so this sample has no GenBank reference."
  db <- br_db(c("Q1", "Q2", "Q3"))
  for (id in c("Q1", "Q2", "Q3")) br_contigs(db, id)
  DBI::dbExecute(db$con, "UPDATE assemble SET blast_switch = 1, assemble_switch = 3, assemble_notes = ?",
                 params = list(paste(note, "Queued by me.")))
  cancel_blast_redo(db$con, "Q1")
  testthat::local_mocked_bindings(mp_alert = function(...) invisible(), trigger = function(...) invisible(),
                                  mp_toast = function(...) invisible())
  rv <- new.env()
  rv$data <- DBI::dbGetQuery(db$con, "SELECT * FROM assemble ORDER BY ID")
  apply_assemble_lock(rv, data.frame(ID = "Q2"), 1, list(userData = list(con = db$con)))
  want <- paste(c(left, left, note), "Queued by me.")
  expect_identical(DBI::dbGetQuery(db$con, "SELECT assemble_notes FROM assemble ORDER BY ID")$assemble_notes, want)
  expect_identical(rv$data$assemble_notes, want)
  nf <- paste(readLines(system.file("nextflow", "modules", "blast_redo_workflow.nf", package = "MitoPilot")), collapse = " ")
  expect_true(grepl(trimws(REQUEUE_SENTENCE), nf, fixed = TRUE))
})

test_that("locking a queued sample clears its search and says so", {
  db <- br_db(c("Q1", "Q2"))
  br_contigs(db, "Q1")
  br_contigs(db, "Q2")
  br_x(db, "UPDATE assemble SET blast_switch = 1 WHERE ID = 'Q1'")
  toasts <- character(0)
  testthat::local_mocked_bindings(
    mp_alert = function(...) invisible(), trigger = function(...) invisible(),
    mp_toast = function(text, ...) toasts <<- c(toasts, text)
  )
  ses <- list(userData = list(con = db$con, dir_out = db$out), ns = identity)
  rv <- new.env()
  rv$data <- DBI::dbGetQuery(db$con, "SELECT * FROM assemble ORDER BY ID")
  assemble_lock_begin(rv, 1:2, session = ses)
  a <- DBI::dbGetQuery(db$con, "SELECT assemble_lock, blast_switch FROM assemble ORDER BY ID")
  expect_equal(a$assemble_lock, c(1, 1))
  expect_true(all(is.na(a$blast_switch)))
  expect_true(all(is.na(rv$data$blast_switch)))
  expect_match(toasts, "A queued GenBank search was cancelled for 1 sample.", fixed = TRUE)
  expect_match(assemble_lock_message(1, 3, n_searches = 2),
               "A queued GenBank search was cancelled for 2 samples.$")
})

test_that("the join redo refuses while a search is queued", {
  db <- br_db("J1")
  br_contigs(db, "J1", n = 2L)
  br_x(db, "UPDATE assemble_opts SET join_scaffolds = 1")
  br_x(db, "UPDATE assemble SET blast_accession = 'NC_1', blast_switch = 1")
  st <- redo_join_status(db$con, db$out, "J1")
  expect_equal(st$state, "search_queued")
  expect_identical(st$message, "A GenBank search is queued for this sample; its contigs are joined again after the search.")
  br_x(db, "UPDATE assemble SET blast_switch = NULL")
  expect_equal(redo_join_status(db$con, db$out, "J1")$state, "ready")
})

test_that("blast_redo_context reads reference, scaffold, join, and annotation facts", {
  db <- br_scaffold_db()
  br_x(db, "UPDATE assemble SET assemble_lock = 0, blast_accession = 'MN1', blast_accession_auto = 'MN2' WHERE ID = 'SC'")
  br_x(db, "UPDATE assemble SET blast_accession = 'MN3', blast_accession_auto = 'MN3' WHERE ID = 'LK'")
  br_x(db, "UPDATE assemble_opts SET join_scaffolds = 1")
  DBI::dbAppendTable(db$con, "annotate", data.frame(ID = "LK", path = 1L, scaffold = 1L, annotate_switch = 2L,
                                                    annotate_lock = 0L, annotate_opts = "default"))
  cx <- blast_redo_context(db$con, c("SC", "LK"))
  expect_equal(cx$ID, c("SC", "LK"))
  expect_equal(cx$accession, c("MN1", "MN3"))
  expect_equal(cx$hand_ref, c("MN1", NA))
  DBI::dbExecute(db$con, "INSERT INTO blast_ref_override (ID, path, scaffold, accession) VALUES
    ('LK', 1, 1, 'H1'), ('LK', 1, 2, 'H2'), ('LK', 1, 3, 'H1')")
  br_x(db, "UPDATE assemble SET assemble_notes = '[ref] No GenBank reference: x' WHERE ID = 'LK'")
  cx2 <- blast_redo_context(db$con, c("SC", "LK"))
  expect_equal(cx2$hand_ref, c("MN1", "H1 and H2"))
  expect_equal(cx2$accession, c("MN1", NA))
  expect_equal(cx$has_scaffold, c(TRUE, FALSE))
  expect_equal(cx$join_on, c(TRUE, TRUE))
  expect_equal(cx$join_queued, c(TRUE, FALSE))
  expect_equal(cx$annotated, c(FALSE, TRUE))
})

br_plan <- function(ids, state = "ready") {
  data.frame(ID = ids, state = state, message = NA_character_,
             short = ifelse(state == "locked", "locked; unlock first", NA_character_))
}
br_ctx <- function(ids, accession = NA_character_, hand_ref = NA_character_, has_scaffold = FALSE,
                   join_on = TRUE, join_queued = FALSE, annotated = FALSE) {
  data.frame(ID = ids, accession = accession, hand_ref = hand_ref, has_scaffold = has_scaffold,
             join_on = join_on, join_queued = join_queued, annotated = annotated)
}
br_text <- function(res) gsub("\\s+", " ", as.character(res$text))

test_that("blast_redo_confirm: single sample texts", {
  base1 <- paste("On the next update, the pipeline searches GenBank again for the contigs of S1 and downloads",
                 "the best match as its GenBank reference. If the assembly is in several contigs and joining is on, it then joins",
                 "them using that reference. Nothing is assembled again: your contigs, edits, and ignore choices",
                 "are kept, unless the sample has a scaffold or is joined into one.")
  r <- blast_redo_confirm(br_plan("S1"), br_ctx("S1"))
  expect_equal(r$title, "Search GenBank again")
  expect_equal(r$ids, "S1")
  expect_false(r$danger)
  expect_match(br_text(r), base1, fixed = TRUE)
  expect_match(br_text(r), paste("When the search starts, the sample's current GenBank reference is cleared.",
                                 "If nothing is found, the sample is left with no reference."), fixed = TRUE)

  r <- blast_redo_confirm(br_plan("S1"), br_ctx("S1", accession = "MN123456"))
  expect_match(br_text(r), "current GenBank reference (MN123456) is cleared.", fixed = TRUE)
  expect_false(r$danger)

  r <- blast_redo_confirm(br_plan("S1"), br_ctx("S1", accession = "MN999999", hand_ref = "MN123456"))
  expect_match(br_text(r), paste("You chose MN123456 as this sample's reference by hand. It is cleared when",
                                 "the search starts, even if nothing is found."), fixed = TRUE)
  expect_true(r$danger)
  r <- blast_redo_confirm(br_plan("S1"), br_ctx("S1", hand_ref = "H1 and H2"))
  expect_match(br_text(r), paste("You chose H1 and H2 as this sample's references by hand. They are cleared when",
                                 "the search starts, even if nothing is found."), fixed = TRUE)

  on <- paste("This sample has a scaffold. It is deleted now, which brings back all of its contigs, including ones",
              "you had ignored. The pipeline builds a new one from the new GenBank reference. If no reference is found, or the contigs cannot be joined, they stay separate.",
              "Cancelling the search does not bring the scaffold back.")
  off <- paste("This sample has a scaffold. It is deleted now, because it was built on the current GenBank",
               "reference. This brings back all of its contigs, including ones you had ignored. Joining is turned off in this sample's assembly settings, so build a new scaffold by",
               "hand after the search. Cancelling the search does not bring the scaffold back.")
  r <- blast_redo_confirm(br_plan("S1"), br_ctx("S1", has_scaffold = TRUE))
  expect_match(br_text(r), on, fixed = TRUE)
  expect_false(grepl(off, br_text(r), fixed = TRUE))
  expect_true(r$danger)
  r <- blast_redo_confirm(br_plan("S1"), br_ctx("S1", has_scaffold = TRUE, join_on = FALSE))
  expect_match(br_text(r), off, fixed = TRUE)
  expect_false(grepl(on, br_text(r), fixed = TRUE))
  expect_true(r$danger)

  r <- blast_redo_confirm(br_plan("S1"), br_ctx("S1", join_queued = TRUE))
  expect_match(br_text(r), "The queued pipeline join is cancelled; the search joins the contigs itself.", fixed = TRUE)
  expect_false(r$danger)

  r <- blast_redo_confirm(br_plan("S1"), br_ctx("S1", annotated = TRUE))
  expect_match(br_text(r), paste("This sample was annotated before, using the earlier GenBank reference or none.",
                                 "Annotate it again after the search."), fixed = TRUE)
  expect_false(r$danger)
})

test_that("blast_redo_confirm: bulk texts and refusals", {
  ids <- c("S1", "S2", "S6", "S7", "S10")
  plan <- br_plan(ids, c("ready", "ready", "locked", "ready", "locked"))
  ctx <- br_ctx(c("S1", "S2", "S7"), hand_ref = c(NA, "H1", "H2"), has_scaffold = c(TRUE, FALSE, FALSE),
                join_queued = c(FALSE, FALSE, TRUE), annotated = c(TRUE, FALSE, TRUE))
  r <- blast_redo_confirm(plan, ctx)
  tx <- br_text(r)
  expect_equal(r$title, "Search GenBank again for 3 samples")
  expect_equal(r$ids, c("S1", "S2", "S7"))
  expect_true(r$danger)
  expect_match(tx, paste("On the next update, the pipeline searches GenBank again for the contigs of 3 samples",
                         "and downloads each best match as the sample's GenBank reference. Samples whose assembly",
                         "is in several contigs, and that have joining on, are then joined using that reference. Nothing is assembled again:",
                         "contigs, edits, and ignore choices are kept, unless a sample has a scaffold or is joined",
                         "into one."), fixed = TRUE)
  expect_match(tx, paste("When the search starts, each sample's current GenBank reference is cleared.",
                         "A sample with no match is left with no reference."), fixed = TRUE)
  expect_match(tx, paste("2 samples have a GenBank reference chosen by hand. These are cleared when the search",
                         "starts, even if nothing is found: S2, S7."), fixed = TRUE)
  expect_match(tx, "1 sample has a scaffold.", fixed = TRUE)
  expect_match(tx, ": S1.", fixed = TRUE)
  expect_match(tx, "1 sample had a queued pipeline join; it is cancelled, and the search joins the contigs itself: S7.",
               fixed = TRUE)
  expect_match(tx, "2 samples were annotated before. Annotate them again after the search: S1, S7.", fixed = TRUE)
  expect_match(tx, "Not queued:", fixed = TRUE)
  expect_match(tx, "S6, S10: locked; unlock first", fixed = TRUE)

  ctx3 <- br_ctx(c("S1", "S2", "S7"), has_scaffold = TRUE)
  expect_match(br_text(blast_redo_confirm(plan, ctx3)), paste(
    "3 samples have a scaffold. These scaffolds are deleted now, which brings back all of their contigs, including",
    "ones you had ignored. Where joining is on, the pipeline builds new ones if it can; otherwise the contigs stay",
    "separate. Where it is off, build them again by hand after the search. Cancelling the search does not bring them back:",
    "S1, S2, S7."), fixed = TRUE)

  expect_null(blast_redo_confirm(br_plan(c("S6", "S10"), "locked"), br_ctx(character(0))))
})
