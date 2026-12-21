shape_db <- function(env = parent.frame(), multi = TRUE) {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  withr::defer(DBI::dbDisconnect(con), envir = env)
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT, assemble_switch INTEGER)")
  if (multi) DBI::dbExecute(con, "ALTER TABLE assemble ADD COLUMN auto_set TEXT")
  if (multi) DBI::dbExecute(con, "ALTER TABLE assemble ADD COLUMN auto_pick TEXT")
  DBI::dbExecute(con, "ALTER TABLE assemble ADD COLUMN join_notes TEXT")
  DBI::dbExecute(con, "ALTER TABLE assemble ADD COLUMN assemble_notes TEXT")
  DBI::dbExecute(con, "CREATE TABLE assemblies (ID TEXT, path INTEGER, scaffold INTEGER, ignore INTEGER)")
  con
}

shape_add <- function(con, id, rows, state = 2L) {
  DBI::dbExecute(con, "INSERT INTO assemble (ID, assemble_switch) VALUES (?, ?)", params = list(id, state))
  if (nrow(rows)) {
    d <- data.frame(ID = id, path = rows$path, scaffold = rows$scaffold, ignore = rows$ignore %||% 0L)
    DBI::dbWriteTable(con, "assemblies", d, append = TRUE)
  }
}

test_that("assemble_shape classifies samples", {
  con <- shape_db()
  shape_add(con, "S1", data.frame(path = 1, scaffold = 1))
  shape_add(con, "F3", data.frame(path = 1, scaffold = 1:3))
  shape_add(con, "M2", data.frame(path = 1:2, scaffold = 1))
  shape_add(con, "B", data.frame(path = c(1, 1, 2), scaffold = c(1, 2, 1)))
  shape_add(con, "I", data.frame(path = 1, scaffold = 1:3, ignore = c(0, 1, 1)))
  shape_add(con, "ALL", data.frame(path = 1, scaffold = 1:2, ignore = 1L))
  shape_add(con, "NONE", data.frame(path = integer(0), scaffold = integer(0)), state = 1L)
  shape_add(con, "FAIL", data.frame(path = 1, scaffold = 1:2), state = 3L)
  shape_add(con, "SC", data.frame(path = c(0, 1, 1, 1), scaffold = c(0, 1, 2, 3), ignore = c(0, 1, 1, 1)))
  DBI::dbExecute(con, "UPDATE assemble SET join_notes = 'Joined 3 scaffolds: 1 -> 2 -> 3; 20 N gap bases.' WHERE ID = 'SC'")
  shape_add(con, "SC2", data.frame(path = c(0, 1, 1, 1), scaffold = c(0, 1, 2, 3), ignore = c(0, 0, 1, 1)))
  shape_add(con, "UP", data.frame(path = c(101, 102, 201), scaffold = c(1, 2, 1)))
  DBI::dbExecute(con, "UPDATE assemble SET auto_set = 'x' WHERE ID = 'UP'")
  shape_add(con, "CO", data.frame(path = 0:2, scaffold = c(0, 1, 1), ignore = c(0, 1, 1)))
  s <- assemble_shape(con)
  g <- function(id, col) s[[col]][s$ID == id]
  expect_equal(nrow(s), 12L)
  expect_equal(g("S1", "shape"), "single")
  expect_equal(g("F3", "shape"), "fragmented")
  expect_equal(g("F3", "max_contigs"), 3L)
  expect_equal(g("M2", "shape"), "multi_path")
  expect_equal(g("M2", "n_paths"), 2L)
  expect_equal(g("B", "shape"), "both")
  expect_equal(g("B", "per_path"), "Path 1: 2 contigs; Path 2: 1 contig")
  expect_equal(g("I", "shape"), "single")
  expect_equal(g("ALL", "shape"), "other")
  expect_equal(g("NONE", "shape"), "other")
  expect_equal(g("FAIL", "shape"), "other")
  expect_equal(g("SC", "shape"), "single")
  expect_equal(g("SC", "joined_from"), 3L)
  expect_equal(g("SC", "per_path"), "Scaffold: 1 contig")
  expect_true(is.na(g("S1", "joined_from")))
  expect_equal(g("CO", "shape"), "single")
  expect_equal(g("CO", "per_path"), "Consensus: 1 contig")
  expect_false(g("SC2", "shape") == "single")
  expect_equal(g("UP", "shape"), "other")
  expect_equal(nrow(assemble_shape(con, c("S1", "B"))), 2L)
})

test_that("assemble_shape runs without multi-method columns", {
  con <- shape_db(multi = FALSE)
  shape_add(con, "S1", data.frame(path = 1, scaffold = 1))
  expect_equal(assemble_shape(con)$shape, "single")
})

test_that("assemble_shape_tags and classes", {
  con <- shape_db()
  shape_add(con, "S1", data.frame(path = 1, scaffold = 1))
  shape_add(con, "F3", data.frame(path = 1, scaffold = 1:3))
  shape_add(con, "M2", data.frame(path = 1:2, scaffold = 1))
  shape_add(con, "B", data.frame(path = c(1, 1, 2), scaffold = c(1, 2, 1)))
  shape_add(con, "SC", data.frame(path = c(0, 1, 1, 1), scaffold = c(0, 1, 2, 3), ignore = c(0, 1, 1, 1)))
  DBI::dbExecute(con, "UPDATE assemble SET join_notes = 'Joined 3 scaffolds: 1 -> 2 -> 3; 0 N gap bases.' WHERE ID = 'SC'")
  shape_add(con, "FAIL", data.frame(path = 1, scaffold = 1:2), state = 3L)
  shape_add(con, "CO", data.frame(path = 0:2, scaffold = c(0, 1, 1), ignore = c(0, 1, 1)))
  s <- assemble_shape(con)
  tg <- function(id) assemble_shape_tags(s[s$ID == id, ])
  expect_equal(tg("S1"), "")
  expect_equal(tg("FAIL"), "")
  expect_match(tg("F3"), ">3 contigs<")
  expect_match(tg("F3"), "title=\"The assembly is in several contigs", fixed = TRUE)
  expect_match(tg("M2"), ">2 paths<")
  expect_match(tg("M2"), "title=\"The assembler gave several versions", fixed = TRUE)
  expect_match(tg("B"), ">2 paths<")
  expect_match(tg("B"), ">fragmented<")
  expect_match(tg("B"), "title=\"Path 1: 2 contigs; Path 2: 1 contig\"", fixed = TRUE)
  expect_match(tg("SC"), ">scaffold of 3 contigs<")
  expect_match(tg("SC"), "title=\"Scaffold built in MitoPilot by joining contigs\"", fixed = TRUE)
  expect_match(tg("CO"), ">consensus<")
  expect_false(grepl("scaffold", tg("CO")))
  expect_equal(assemble_shape_classes("single"), "mp-shape-single")
  expect_equal(assemble_shape_classes("both"), "mp-shape-fragmented mp-shape-multipath")
  expect_equal(assemble_shape_classes("other"), "mp-shape-other")
})

test_that("joined_from comes from the join note", {
  con <- shape_db()
  sc <- data.frame(path = c(0, 1, 1, 1, 1), scaffold = 0:4, ignore = c(0, 1, 1, 1, 1))
  ids <- c("OLD", "NEW", "APP", "NONE", "PIPE", "HAND", "DROP", "ONE")
  for (id in ids) shape_add(con, id, sc)
  up <- function(id, col, v) DBI::dbExecute(con, sprintf("UPDATE assemble SET %s = ? WHERE ID = ?", col), params = list(v, id))
  up("OLD", "join_notes", "Joined 3 scaffolds: 1 -> 2 -> 4; 0 N gap bases. Excluded from Path 0: 3.")
  up("NEW", "join_notes", "Joined 3 contigs: 1 -> 2 -> 4; 0 N gap bases.")
  up("APP", "assemble_notes", "[Assembly edited: Joined 2 scaffolds: 1 -> 2; 0 N gap bases.] ")
  up("PIPE", "join_notes", "Joined 4 contigs in this order: 1, 2 (reversed), 3, 4.\nThe scaffold has no gaps.")
  up("HAND", "join_notes", "Joined 2 contigs in this order: 2, 1.\nThe scaffold has no gaps.")
  up("HAND", "assemble_notes", "[Assembly edited: Joined 2 contigs into a scaffold.] Other note.")
  up("DROP", "join_notes", paste0("Joined 2 contigs in this order: 1, 3.\n",
                                  "Contig 2 adds no new sequence: all of it overlaps contig 1, so it was left out."))
  up("ONE", "join_notes", "Only contig 2 was used, so nothing was joined.")
  up("ONE", "assemble_notes", "[Assembly edited: Only contig 2 was used, so nothing was joined.]")
  s <- assemble_shape(con)
  expect_equal(s$joined_from[match(ids, s$ID)], c(3L, 3L, 2L, NA, 4L, 2L, 2L, NA))
  expect_match(assemble_shape_tags(s[s$ID == "OLD", ]), ">scaffold of 3 contigs<")
  expect_match(assemble_shape_tags(s[s$ID == "NONE", ]), ">scaffold<")
})

test_that("picked multi-method paths show their number within the method", {
  con <- shape_db()
  shape_add(con, "P", data.frame(path = c(201, 201, 202), scaffold = c(1, 2, 1)))
  shape_add(con, "BIG", data.frame(path = c(201, 201, 202), scaffold = c(1, 2, 1)))
  DBI::dbExecute(con, "UPDATE assemble SET auto_set = 'x', auto_pick = 'y' WHERE ID = 'P'")
  s <- assemble_shape(con)
  expect_equal(s$per_path[s$ID == "P"], "Path 1: 2 contigs; Path 2: 1 contig")
  expect_equal(s$per_path[s$ID == "BIG"], "Path 201: 2 contigs; Path 202: 1 contig")
})

test_that("NA ignore counts as not ignored and no contigs gives empty per_path", {
  con <- shape_db()
  shape_add(con, "N", data.frame(path = 1, scaffold = 1:2, ignore = c(NA, 1L)))
  shape_add(con, "E", data.frame(path = integer(0), scaffold = integer(0)))
  s <- assemble_shape(con)
  expect_equal(s$shape[s$ID == "N"], "single")
  expect_equal(s$per_path[s$ID == "E"], "")
})

fetch_db <- function(env = parent.frame()) {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  withr::defer(DBI::dbDisconnect(con), envir = env)
  ids <- c("one", "frag", "multi")
  DBI::dbWriteTable(con, "assemble", data.frame(
    ID = ids, assemble_lock = 0L, assemble_switch = 2L,
    assemble_opts = "d", blast_opts = "d", topology = NA_character_,
    length = "1000", paths = 1L, scaffolds = 1L,
    blast_accession = "NC_000001", blast_species = "sp", blast_pident = 99,
    blast_qcovs = 99, blast_evalue = 0, blast_lineage = "x",
    poor_blast_ref = "ok", time_stamp = 1L, assemble_notes = "",
    join_notes = NA_character_, join_switch = NA_integer_,
    maptoref_ref = NA_character_, maptoref_topology = NA_character_,
    pre_opts = "d", find_mito_opts = "d", circularize_opts = "d",
    circularize_notes = NA_character_, find_mito_notes = NA_character_,
    stringsAsFactors = FALSE))
  DBI::dbWriteTable(con, "preprocess", data.frame(
    ID = ids, reads = 100, trimmed_reads = 90, mean_length = 150, time_stamp = 1L,
    stringsAsFactors = FALSE))
  DBI::dbWriteTable(con, "samples", data.frame(
    ID = ids, Taxon = "T", topology = "linear", assembly = "in.fasta",
    stringsAsFactors = FALSE))
  DBI::dbWriteTable(con, "assemble_opts", data.frame(
    assemble_opts = "d", min_assembly_length = 10, assembler = "GetOrganelle",
    stringsAsFactors = FALSE))
  DBI::dbWriteTable(con, "assemblies", data.frame(
    ID = c("one", "frag", "frag", "multi", "multi"), path = c(1L, 1L, 1L, 1L, 2L),
    scaffold = c(1L, 1L, 2L, 1L, 1L), length = 1000, ignore = 0L,
    topology = "linear", sequence = "ACGT",
    blast_accession = "NC_000001", blast_species = "sp", blast_pident = 99,
    blast_qcovs = 99, blast_evalue = 0, blast_lineage = "x",
    stringsAsFactors = FALSE))
  con
}

test_that("both Assemble tables carry shape and tags", {
  con <- fetch_db()
  sess <- list(userData = list(con = con))
  for (out in list(fetch_assemble_data(sess), fetch_assemble_data_userAsmb(sess))) {
    g <- function(col) stats::setNames(out[[col]], out$ID)
    expect_equal(g("shape")[c("one", "frag", "multi")],
                 c(one = "single", frag = "fragmented", multi = "multi_path"))
    expect_equal(g("shape_tags")[["one"]], "")
    expect_match(g("shape_tags")[["frag"]], ">2 contigs<")
    expect_match(g("shape_tags")[["multi"]], ">2 paths<")
    expect_equal(names(out)[match("length", names(out)) + 1L], "shape_tags")
  }
})

test_that("assemble_shape_keep hides a row only when none of its classes is picked", {
  cls <- vapply(c("single", "fragmented", "multi_path", "both", "other"), assemble_shape_classes, "")
  expect_equal(unname(assemble_shape_keep(cls, "single")), c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(unname(assemble_shape_keep(cls, "fragmented")), c(FALSE, TRUE, FALSE, TRUE, FALSE))
  expect_equal(unname(assemble_shape_keep(cls, "multipath")), c(FALSE, FALSE, TRUE, TRUE, FALSE))
  expect_equal(unname(assemble_shape_keep(cls, character(0))), rep(FALSE, 5))
  expect_true(all(assemble_shape_keep(cls, unname(ASSEMBLE_SHAPE_CHOICES))))
})

test_that("assemble_shape_join builds the help text once for all rows", {
  con <- shape_db()
  for (id in c("A", "B", "C")) shape_add(con, id, data.frame(path = 1, scaffold = 1:2))
  n <- 0L
  real <- assemble_shape_help
  local_mocked_bindings(assemble_shape_help = function() {
    n <<- n + 1L
    real()
  })
  out <- assemble_shape_join(data.frame(ID = c("A", "B", "C"), length = 1), con)
  expect_equal(n, 1L)
  expect_match(out$shape_tags, "or keep them as separate records", fixed = TRUE)
})
