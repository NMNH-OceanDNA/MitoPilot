# Owner rule for user text: an assembled sequence is a "contig", an alternative
# assembly is a "path", and "scaffold" means only the result of joining contigs.
# This allow-list is the record of every string literal where "scaffold" survives.

term_files <- function() {
  r <- testthat::test_path("..", "..", "R")
  c(Sys.glob(file.path(r, "app_*.R")),
    file.path(r, c("constants.R", "help_utils.R", "scaffold_join.R", "run_reports.R",
                   "assemble_shape.R", "assembly_path_scoring.R")),
    Sys.glob(file.path(r, "auto_*.R")))
}

term_literals <- function(f) {
  pd <- utils::getParseData(parse(f, keep.source = TRUE))
  s <- pd[pd$token == "STR_CONST", ]
  data.frame(file = basename(f), line = s$line1,
             text = vapply(utils::getParseText(pd, s$id), function(t) gsub("\\s+", " ", eval(str2lang(t))), ""))
}

term_banned <- c("piece", "Path 0", "\\(rc\\)", "reverse-comp\\b", "[Ss]caffold")

# exact string = one-word reason
term_allow <- c(
  # db/identifier
  "scaffold" = "column", "scaffolds" = "column", "scaffold_a" = "column", "scaffold_b" = "column",
  "scaffolds_n" = "column", "scaffolds_ignored" = "column", "scaffold_name" = "column",
  "max_scaffolds" = "option", "join_scaffolds" = "option",
  "scaffold_junctions" = "table", "scaffold_mappings" = "table",
  "scaffold_join" = "process", "write_scaffold_mappings" = "process", "scaffold_join_div" = "output",
  "MitoPilot.scaffold_min_qcov" = "option", "MitoPilot.scaffold_origin_tol" = "option",
  "MitoPilot.scaffold_overlap_maxwin" = "option", "MitoPilot.scaffold_overlap_probe" = "option",
  "mp-col-scaffold" = "css", ".mp-col-scaffold { display: none !important; }" = "css",
  "pieces" = "input", "_pieces_" = "input",
  "(ID, path, scaffold, topology, partial, annotate_opts, curate_opts, " = "sql",
  "(ID, path, scaffold, scaffolds, topology, length, partial, " = "sql",
  "ON s.ID = a.ID AND s.path = a.path AND s.scaffold = a.scaffold " = "sql",
  "ID || '.' || path || '.' || scaffold" = "sql",
  # file pattern
  "_scaffold_junctions.csv" = "file", "_scaffold_mappings.csv" = "file",
  "^scaffold(s?)(_n|_ignored)?$" = "column",
  # joined-result text (scaffold = what joining contigs makes)
  "Single contig or scaffold" = "joined",
  "(^|\\[Assembly edited: )Joined [0-9]+ (scaffolds|contigs)" = "matcher",
  "Scaffold" = "joined", "^Scaffold:" = "joined", "scaffold of" = "joined",
  "Scaffold built in MitoPilot by joining contigs" = "joined",
  "Scaffold notes" = "joined",
  "Single contig or scaffold: one contig, a scaffold MitoPilot built by joining contigs, or a consensus built from several paths." = "joined",
  "The assembly is in several contigs. In Details, join them into a scaffold or ignore the ones you do not want, or keep them as separate records" = "joined",
  "(^|; )(Scaffold|Consensus):" = "matcher", "(^|; )Scaffold:" = "matcher",
  "The contigs were joined into a scaffold." = "joined",
  "Joined into a scaffold (sample | note):" = "joined",
  "Assembly path number for this contig, or \"scaffold\" (built in MitoPilot by joining contigs) or \"consensus\" (built from several paths). Downloads and exported files write 0 for these two" = "joined",
  "Contig number within the path; 0 for a scaffold or consensus built in MitoPilot" = "joined",
  "Flags assemblies in several contigs or paths, scaffolds joined from contigs, and consensus sequences built from paths; ignored contigs are not counted" = "joined",
  "What happened when MitoPilot tried to join this sample's contigs into a scaffold" = "joined",
  "Automatically join contigs into a scaffold" = "joined",
  "On: an assembly split into several contigs on one path is ordered against the reference and joined into a scaffold." = "joined",
  "Delete scaffold" = "joined",
  "Nothing is assembled again: contigs, edits, and ignore choices are kept, unless the sample has a scaffold or is joined into one." = "joined",
  "It runs on the next update. A scaffold the sample already has is deleted when you confirm. When the search starts, the sample's GenBank reference is cleared, even one you chose by hand; if nothing is found, the sample is left with no reference." = "joined",
  "Scaffold saved. The sample is now locked." = "joined",
  "Join contigs into a scaffold" = "joined",
  "Build scaffold" = "joined",
  "Building the scaffold, hold tight..." = "joined",
  "be submitted as an incomplete genome. Cancel and join the contigs into a " = "joined",
  "scaffold in Assemble, or 'ignore' all but one contig." = "joined",
  # join notes (dev/fragmented_ux/JOIN_NOTE_WORDING.md)
  "GenBank reference. Change the order or direction below, then build the scaffold." = "joined",
  "Joining them may give poor overlaps and an unreliable scaffold." = "joined",
  "Build the scaffold from the layout above and lock the sample." = "joined",
  "Builds the scaffold from the layout above, replacing any earlier" = "joined",
  "scaffold. The contigs themselves are kept; the sample is locked." = "joined",
  "Contig layout (only ticked contigs go into the scaffold)" = "joined",
  "Joining contigs with different BLAST hits can give a poor scaffold." = "joined",
  "Tick at least one contig to build the scaffold." = "joined",
  "Cannot build the scaffold" = "joined",
  "Joined %d contigs into a scaffold." = "joined",
  "Removes the scaffold, brings back its contigs, unlocks the sample, and clears the join note." = "joined",
  "This deletes the scaffold, brings back the contigs it was built from, unlocks the sample, and removes the join note. The contigs themselves are not changed." = "joined",
  "Scaffold deleted. The sample is unlocked and its " = "joined",
  "The scaffold's two ends overlap by %s bp (%s%% match), so it was closed into a" = "joined",
  "The scaffold's two ends overlap by %s bp (%s%% match), but Circular was not ticked," = "joined",
  "The scaffold has no gaps." = "joined",
  "Look at contig %s before trusting this scaffold." = "joined",
  "%.1f%% of the scaffold" = "joined",
  "The scaffold has 1 gap, holding %s Ns (%s). Genes that fall in a gap cannot be annotated." = "joined",
  "The scaffold has %d gaps, holding %s Ns in total (%s)." = "joined",
  " The scaffold contains Ns or ambiguity codes, which " = "joined"
  # third-party: none here (inst/tool_help is not scanned)
)

term_allow_re <- c(
  "\\b(SELECT|INSERT|UPDATE|DELETE FROM|CREATE TABLE|WHERE|ORDER BY)\\b" = "sql",
  "\\bJOIN \\w+ \\w+ ON\\b" = "sql",
  "scaffold: col\\('scaffold'\\)" = "js"
)

test_that("user text uses contig, path, and scaffold as the owner defined them", {
  files <- term_files()
  skip_if_not(all(file.exists(files)), "package source not available")
  lit <- do.call(rbind, lapply(files, term_literals))
  hit <- Reduce(`|`, lapply(term_banned, grepl, x = lit$text, perl = TRUE))
  ok <- lit$text %in% names(term_allow) |
    Reduce(`|`, lapply(names(term_allow_re), grepl, x = lit$text, perl = TRUE))
  bad <- lit[hit & !ok, ]
  bad <- paste0(bad$file, ":", bad$line, ": ", bad$text, recycle0 = TRUE)
  expect_identical(bad, character(0), info = paste(bad, collapse = "\n"))
})

test_that("every allow-list entry is still used", {
  files <- term_files()
  skip_if_not(all(file.exists(files)), "package source not available")
  lit <- do.call(rbind, lapply(files, term_literals))
  unused <- setdiff(names(term_allow), lit$text)
  expect_identical(unused, character(0), info = paste(unused, collapse = "\n"))
})
