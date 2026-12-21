# Multi-method results through Annotate: Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Let a qualifying unpicked multi-method sample be locked with all its results, annotated per result, compared in a new Annotate "Compare and pick" window, and picked there before any editing or export.

**Architecture:** Each method's result is already its own unit `(ID, path, scaffold)` with `path = block * 100 + n`, and the annotation workflow already runs per unit. The work is: open four gates, point WF2 at each method's own folder, fold a sample's units into one Annotate table row, reuse the Assemble compare window with an "annotated" mode (annotation columns, per-row gene lanes, side-by-side gene table, annotation-aware ranking), and keep unpicked samples out of editing and export.

**Tech Stack:** R (Shiny, reactable, DBI/RSQLite, dplyr, testthat), Nextflow (nf-sqldb, Groovy), plain JS canvas (`inst/app/www/crossview.js`).

**Spec:** `tools/annotate_multi_method_compare_design.md`. Read it first. Mockups: `dev/annotate_multi_method/mockups/*.png`.

## Global Constraints

- Branch `assembly-auto-mode`. Never push. **Never commit unless the owner asks**; each task ends with the suite run and a stop for review, not a commit.
- No Claude attribution anywhere.
- No non-ASCII characters in code. Minimal comments; do not narrate fixes.
- User text: "contig", "GenBank reference", "multi-method"; never "Auto", "piece", "relative".
- No schema change planned. If one is needed: `R/init_db.R`, `R/init_db_userAsmb.R`, and `R/backwards_compatibility.R` together.
- Never pool units of different methods in any computation.
- Viewer drawing: one Path2D per colour, never per-pixel `fillRect`.
- `uiOutput`-rendered canvases need the payload cache pattern the cross viewer uses.
- Unit tests: `Rscript -e 'devtools::test(filter = "<name>")'`. Full suite before each stop: `Rscript -e 'devtools::test()'`, expected FAIL 0.
- JS tests through chromote need `CHROMOTE_CHROME=dev/ui_review/chrome-wrap.sh`.
- Work records, harness scripts, screenshots: `dev/annotate_multi_method/` (gitignored).
- Subagents: Sonnet or Opus, not Fable, unless a task proves to need it.

## Review Focus

1. A method's annotation fails or never finishes: the other methods must still be comparable and pickable (Task 4, Task 6 tests).
2. Annotator without translations (MitoFinder-only sets): internal stops unknown must read blank, not 0, and must not rank that result as clean (Task 5 test).
3. Old and user-assembly projects (no `auto_set` / `auto_pick` columns, maybe no `auto_candidates` table): every new query and helper must run and return "nothing unpicked" (Task 1, Task 2 tests).
4. Undo after a pick made in Annotate, then edits: undo must warn about lost edits, but must not warn merely because annotations exist (Task 3 test).
5. An unpicked locked sample sitting in a project while the user exports, runs outlier review, or bulk-locks everything in Annotate: it is skipped everywhere with a message, never half-included (Task 7 tests).

## File Structure

| File | Role |
|---|---|
| `R/auto_assembly.R` (modify) | qualification helper, pick and undo while locked |
| `R/auto_annot.R` (create) | pure helpers: per-result annotation summary, gene table builder, gene lanes |
| `R/auto_checks.R` (modify) | `auto_rank()` gains annotation steps |
| `R/auto_compare_server.R` (create) | compare-window server logic lifted out of `R/app_assemble.R` so both modules share it |
| `R/app_assemble_utils.R` (modify) | lock gate, modal and table get `annotated` mode |
| `R/app_assemble.R` (modify) | calls the shared server |
| `R/app_annotate_utils.R`, `R/app_annotate.R` (modify) | folding, button, guards, shared server call |
| `R/app_run_pipline.R` (modify) | run gate |
| `R/app_export_utils.R`, `R/export.R`, others found by sweep (modify) | leave unpicked samples out |
| `inst/nextflow/modules/annotate_workflow.nf` (modify) | gate, member folder lookup |
| `inst/app/www/crossview.js` (modify) | per-row gene lane, Genes toggle |
| `tests/testthat/test-auto-carry*.R` (create), `tests/testthat/helper-auto.R` (extend) | tests |

---

### Task 1: Qualification helper and gates in R

**Files:** Modify `R/auto_assembly.R`, `R/app_assemble_utils.R` (~1357), `R/app_run_pipline.R` (~182). Test: `tests/testthat/test-auto-carry.R`, extend `tests/testthat/helper-auto.R`.

**Interfaces:**
- Produces: `auto_carry_ok(con, ids) -> character`: of `ids`, the unpicked samples where at least two candidates have status "ok" and every "ok" candidate's block holds exactly one path with exactly one `ignore = 0` contig. Returns `character(0)` when the auto columns or `auto_candidates` table are absent.
- Produces (helper-auto.R): `auto_carry_db(dir, shapes) -> con`, a fixture DB with one unpicked sample per entry of `shapes`, each entry a named list of per-method contig counts, for example `list(ok3 = c(1, 1, 1), frag = c(1, 2, 1), one = c(1, NA, NA))` (`NA` = failed method). Seeds `assemble`, `assemble_opts` (with `auto_members`), `auto_candidates`, `assemblies`, and `annotate` rows as the pipeline would.

- [ ] **Step 1: failing tests** in `test-auto-carry.R`:

```r
test_that("auto_carry_ok keeps only one-contig-per-method samples", {
  con <- auto_carry_db(withr::local_tempdir(),
    list(ok3 = c(1, 1, 1), frag = c(1, 2, 1), failed1 = c(1, NA, 1), one = c(1, NA, NA)))
  expect_setequal(auto_carry_ok(con, c("ok3", "frag", "failed1", "one")), c("ok3", "failed1"))
})
test_that("ignored contigs do not count", {
  con <- auto_carry_db(withr::local_tempdir(), list(frag = c(1, 2, 1)))
  DBI::dbExecute(con, "UPDATE assemblies SET ignore = 1 WHERE ID = 'frag' AND path / 100 = 2 AND scaffold = 2")
  expect_identical(auto_carry_ok(con, "frag"), "frag")
})
test_that("projects without multi-method tables have nothing to carry", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT)")
  expect_identical(auto_carry_ok(con, "x"), character(0))
})
```

- [ ] **Step 2:** run `devtools::test(filter = "auto-carry")`, expect failures "could not find function".
- [ ] **Step 3:** implement `auto_carry_db` and `auto_carry_ok`.
- [ ] **Step 4: lock gate.** In `assemble_lock_begin()`, `unpicked` becomes `setdiff(auto_unpicked(...), auto_carry_ok(...))`. Alert text for the rest: "Not locked: <ids>. These samples ran as multi-method and at least one method gave more than one path or contig. Use Compare and pick in the Assemble table, then lock." Lock toast for carried samples adds: "<n> multi-method sample(s) went to Annotate with all results; compare and pick there." Extend `assemble_lock_message()` with an optional `carried = 0L` argument and test its text.
- [ ] **Step 5: run gate.** Delete the `auto_unpicked` filter line in `R/app_run_pipline.R` (~182).
- [ ] **Step 6:** full suite, FAIL 0. Stop for review.

### Task 2: Workflow gate, member folder lookup, proof run

**Files:** Modify `inst/nextflow/modules/annotate_workflow.nf` (query ~13-30, path building ~45-80). Test: `tests/testthat/test-auto-carry-nf.R`. Records: `dev/annotate_multi_method/PROOF.md`.

**Interfaces:**
- Consumes: `auto_carry_db()` from Task 1.
- Produces: WF2 query column giving each unit's assembly folder: the `auto_candidates.assemble_opts` whose `block = path / 100` for that ID, else `assemble.assemble_opts`. FASTA and coverage CSV are read from that folder; `blast_ref_*` and search results keep coming from the `assemble.assemble_opts` folder.

- [ ] **Step 1: failing tests** (text checks in the style of `test-auto-pipeline-nf.R`, plus one executed query):

```r
test_that("WF2 no longer excludes unpicked multi-method samples", {
  wf <- paste(nf_text("annotate_workflow.nf"), collapse = "\n")
  expect_no_match(wf, "auto_pick IS NULL", fixed = TRUE)
})
test_that("WF2 query resolves each unit's own set folder", {
  con <- auto_carry_db(withr::local_tempdir(), list(ok3 = c(1, 1, 1)))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_lock = 1")
  r <- DBI::dbGetQuery(con, wf2_query_text())   # helper: extracts params.sqlRead from the .nf
  expect_setequal(r$asm_dir, DBI::dbGetQuery(con, "SELECT assemble_opts FROM auto_candidates")$assemble_opts)
  expect_identical(nrow(r), 3L)
})
test_that("the same query runs on a user-assembly project DB", {
  con <- <fresh new_db_userAsmb fixture>; expect_no_error(DBI::dbGetQuery(con, wf2_query_text()))
})
```

- [ ] **Step 2:** run, expect failures.
- [ ] **Step 3:** edit the query and the `.map` that builds `assemblyRel` and the coverage path to use `asm_dir`. If user-assembly DBs lack `auto_candidates`, keep the query valid there with the same inline-default trick the removed clause used; do not add a table unless that fails. Check `curate_workflow.nf`, `validate_workflow.nf`, `orf_workflow.nf`, `blast_ref_align_workflow.nf` for any lookup of assembly files through `assemble_opts`, and for any unpicked exclusion; apply the same rule.
- [ ] **Step 4:** tests pass; `nextflow -preview` builds the WF2 graph.
- [ ] **Step 5: proof run.** Copy `~/MitoPilot_scratch/auto_e2e/fan2` to `~/MitoPilot_scratch/annot_multi/fan2`. Build a thin image layer from the working tree on `mitopilot:auto-step4` (delete stale `MitoPilot_*.tar.gz` first), point the copy's `.config` at it. Pick two unpicked qualifying samples, set `assemble_lock = 1`, run annotation. Record in `PROOF.md`, per sample and per method: unit finished, PCG/tRNA/rRNA counts, missing, extra, warnings, and confirm (a) no unit's `annotations` rows carry another unit's path, (b) no "possible duplicate" warning that comes from another method, (c) files under `<ID>/annotate/` are named per unit and none overwritten.
- [ ] **Step 6:** if the proof fails, stop and report; do not continue to later tasks. Otherwise full suite, stop for review.

### Task 3: Pick and undo while locked

**Files:** Modify `R/auto_assembly.R` (`auto_pick_candidate`, `auto_unpick`, `auto_pick_touched`, `auto_undo_ids`). Test: `tests/testthat/test-auto-carry.R`.

**Interfaces:**
- Produces: `auto_pick_candidate(con, dir_out, id, set, allow_locked = FALSE)`, `auto_unpick(con, id, allow_locked = FALSE)`. With `allow_locked = TRUE` the lock check is skipped and `assemble_lock` is left as it is. Defaults keep today's behaviour.
- Produces: `auto_pick_touched(con, id)` returns `TRUE` only for work done after the pick: an `annotations.edited = 1` or `assemblies.edited = 1` row, `annotate_lock = 1`, or `reviewed != "no"`; for a pick whose backup held no annotations, the existing rule (annotations exist) still applies.

- [ ] **Step 1: failing tests:** fixture `ok3` locked, with `annotate` rows at `annotate_switch = 2` and three `annotations` rows per unit.

```r
expect_error(auto_pick_candidate(con, dir, "ok3", setB), "locked")
auto_pick_candidate(con, dir, "ok3", setB, allow_locked = TRUE)
expect_identical(q("SELECT assemble_lock, assemble_opts, auto_pick FROM assemble WHERE ID='ok3'"),
                 data.frame(assemble_lock = 1, assemble_opts = setB, auto_pick = setB))
expect_identical(q("SELECT DISTINCT path / 100 AS b FROM annotations WHERE ID='ok3'")$b, 2L)
expect_identical(q("SELECT COUNT(*) n FROM annotate WHERE ID='ok3'")$n, 1L)
expect_false(auto_pick_touched(con, "ok3"))
auto_unpick(con, "ok3", allow_locked = TRUE)
expect_identical(q("SELECT COUNT(*) n FROM annotations WHERE ID='ok3'")$n, 9L)
expect_identical(q("SELECT COUNT(*) n FROM annotate WHERE ID='ok3'")$n, 3L)
expect_identical(q("SELECT assemble_lock FROM assemble WHERE ID='ok3'")$assemble_lock, 1)
# touched after an edit
auto_pick_candidate(con, dir, "ok3", setB, allow_locked = TRUE)
DBI::dbExecute(con, "UPDATE annotations SET edited = 1 WHERE ID='ok3' AND gene = 'COX1'")
expect_true(auto_pick_touched(con, "ok3"))
```

- [ ] **Step 2:** run, fail. **Step 3:** implement. **Step 4:** pass.
- [ ] **Step 5: files after the pick.** Read `R/app_annotate_details.R` and `R/export.R` for every file path built from `assemble_opts` or the annotate folder; on the proof project, pick one sample with `allow_locked = TRUE` from an R session, open its Details in the app, and export it to a scratch folder. Add to the pick's file copy whatever is not reachable. Record what was checked in `PROOF.md`.
- [ ] **Step 6:** full suite, stop for review.

### Task 4: Fold units into one Annotate row, button, row actions

**Files:** Modify `R/app_annotate_utils.R` (`fetch_annotate_data`), `R/app_annotate.R`. Test: `tests/testthat/test-auto-carry-fold.R`.

**Interfaces:**
- Produces: `annotate_fold_unpicked(units, unpicked) -> data.frame`. `units` is the frame from `fetch_annotate_units()`; rows whose `ID` is in `unpicked` collapse to one row per ID; all other rows pass through untouched and keep their order.
  - Folded row: `path = NA`, `scaffold = NA`; per-contig columns `NA` (`length`, `topology`, `PCGCount`, `tRNACount`, `rRNACount`, `missing`, `extra`, `warnings`, `warnings_details`, `structure`, `ORFCount`, `toolCount`, `toolGenes`, per-contig BLAST columns, `reviewed`, `problematic`, `partial`, `export_group`).
  - `annotate_switch` = the least advanced state among units, using the module's existing state order (waiting and running before failed before done); `annotate_lock = 0`.
  - `annotate_opts`, `curate_opts`, `orf_opts` = the shared value, or "mixed" if units differ.
  - New columns on every row: `auto_n` (units folded, `NA` on ordinary rows), `view` (`"pick"` when folded and no unit is waiting or running and at least two units are done; `"wait"` when folded otherwise; `NA` on ordinary rows).
  - `annotate_notes` on a folded row: "Multi: <n> results, pick one" (or "... annotating" while `view == "wait"`).
- Consumes: `auto_unpicked()`.

- [ ] **Step 1: failing tests:** three-unit frame for one ID plus an ordinary two-contig sample:
  - result has 3 rows (1 folded + 2 untouched);
  - folded `view` is `"pick"` when states are done/done/failed, `"wait"` when one unit is running, `"wait"` when only one unit is done and two failed (then the notes say to unlock and pick in Assemble);
  - folded `PCGCount` is `NA`, never a sum;
  - `unpicked = character(0)` returns `units` plus the two `NA` columns, otherwise identical.
- [ ] **Step 2-3:** fail, implement, wire into `fetch_annotate_data()`.
- [ ] **Step 4: table.** In `R/app_annotate.R`: folded rows render "Compare and pick" in the Details cell with the same button markup as the Assemble table (see `auto_table_actions()` and the `view == "pick"` branch in `R/app_assemble.R`), nothing in the cell while `view == "wait"`. After a pick, the row shows Details plus the undo button (rotate-left icon), driven by `auto_undo_ids()`.
- [ ] **Step 5: row actions on a folded row.** Set state and option-set changes write to all units of the ID (`WHERE ID = ?`), not one `(ID, path, scaffold)`. Find every write in the module keyed on the unit and route folded rows through one helper `annotate_row_units(con, row) -> data.frame(ID, path, scaffold)`; test it returns three units for a folded row and one for an ordinary row.
- [ ] **Step 6:** full suite; app smoke on the proof project (row folds, button appears). Stop for review.

### Task 5: Annotation summary per result and annotation-aware ranking

**Files:** Create `R/auto_annot.R`. Modify `R/auto_checks.R` (`auto_rank`), `R/auto_assembly.R` (`auto_candidates_summary`). Test: `tests/testthat/test-auto-annot.R`, extend `test-auto-rank.R`.

**Interfaces:**
- Produces: `auto_annot_summary(con, id) -> data.frame`, one row per method that has a unit: `set`, `path`, `scaffold`, `status` (`"done"`, `"failed"`, `"waiting"`), `pcg`, `trna`, `rrna`, `missing` (text), `extra` (text), `n_missing`, `n_extra`, `n_stops` (integer, `NA` when no PCG of the unit has a translation), `stop_genes` (text), `n_warn`. Internal stops come from `internal_stop_records()` logic applied per unit, with joined genes judged on the spliced protein (`splice_join_cds()`).
- Produces: `auto_rank(units, shape = "circular", annot = NULL)`. With `annot` (the frame above, matched on `set`), the comparison order is: shape, length band, `n_missing`, `n_stops`, repeats, coverage, error, `n_extra`, `n_warn`. `NA` in an annotation step: that step is skipped for the whole sample (all results tie on it). A result whose annotation `status != "done"` ranks after every done result and is never `suggested`. `annot = NULL` gives today's output exactly.
- Produces: `auto_candidates_summary(con, id, shape = NULL, annotated = FALSE)`; with `annotated = TRUE` it adds the `auto_annot_summary` columns to each row and ranks with them.

- [ ] **Step 1: failing tests:**
  - two results identical on assembly checks, one with `n_missing = 1`: the clean one is `suggested`;
  - circular + right length + 1 missing gene beats linear + 0 missing (shape and length still first);
  - `n_missing` equal, `n_stops` 0 vs 1: 0 wins even when the other has cleaner coverage;
  - `n_stops = NA` for one result: stops step skipped, order falls to repeats;
  - result with `status = "failed"` is never suggested;
  - `auto_rank(units, shape)` output unchanged from current snapshot tests;
  - `auto_annot_summary`: a unit with a PCG whose translation is `"MK*LS*"` (trailing stop) and one with `"MK*LS"`... pin the existing `internal_stop_records()` rule, do not invent a new one; joined two-part gene counted once in `pcg`.
- [ ] **Step 2-4:** fail, implement, pass. Full suite, stop for review.

### Task 6: Shared compare window with annotated mode

**Files:** Create `R/auto_compare_server.R`. Modify `R/app_assemble.R` (~1400-1575, move out), `R/app_assemble_utils.R` (`auto_compare_modal`, `auto_compare_table`), `R/app_annotate.R`. Test: `tests/testthat/test-auto-carry-window.R` plus a click script under `dev/annotate_multi_method/`.

**Interfaces:**
- Produces: `auto_compare_server(input, output, session, rv, annotated = FALSE, on_change)`: everything the Assemble module does today for the window (open, table render, expected-topology switch, cross and reference viewers, "Select this method" with confirm, undo), parameterised only by `annotated`. `on_change()` is the module's own table refresh. Assemble behaviour and input ids must not change.
- Produces: `auto_compare_modal(s, id, shape, taxon, annotated = FALSE, session)`, `auto_compare_table(s, annotated = FALSE, session)`.
- Consumes: Task 3 (`allow_locked`), Task 5 (`annotated` summary).

- [ ] **Step 1: move, no behaviour change.** Lift the window's observers and outputs from `R/app_assemble.R` into `auto_compare_server()`; Assemble calls it with `annotated = FALSE`. Run the existing click checks (`dev/method_tabs/run_check.sh` and the step 3/4 harness scripts under `dev/auto_engine/`) and the full suite; both unchanged.
- [ ] **Step 2: failing tests** for the table: with `annotated = TRUE` the reactable data has columns `pcg`, `trna`, `rrna`, `missing`, `extra`, `stops`, `warn` after the existing ones; a failed-annotation row has `NA` in them and no button html in `use`; `stops` is `NA` (blank), not 0, when unknown; with `annotated = FALSE` the column set equals today's.
- [ ] **Step 3: implement.** Column names shown: PCGs, tRNAs, rRNAs, Missing, Extra, Internal stops, Warnings. Missing, Extra, Internal stops show the gene names when three or fewer, else the count. Cells worse than the best done row get the existing caution tint class. Intro line in annotated mode: "Review each method's assembly and annotation, then select one to keep for editing and export."
- [ ] **Step 4: Annotate wiring.** `R/app_annotate.R` opens the window from the folded row's button; pick calls `auto_pick_candidate(..., allow_locked = TRUE)`, undo calls `auto_unpick(..., allow_locked = TRUE)` with the existing "touched" warning; both then refresh the Annotate table. Confirm text for the pick: "Keep the result of '<set>' for <ID>? The other results and their annotations are removed. You can undo this."
- [ ] **Step 5: click script** on the proof project: open window, check seven new columns, pick, row becomes ordinary with Details and undo, undo, row folds again with all results. Screenshots to `dev/annotate_multi_method/shots/`.
- [ ] **Step 6:** full suite, stop for review.

### Task 7: Guards across the app

**Files:** Modify `R/app_annotate.R`, `R/app_annotate_details.R`, `R/app_export_utils.R` (`fetch_export_data`), `R/export.R`, plus whatever the sweep finds. Test: `tests/testthat/test-auto-carry-guards.R`.

**Interfaces:**
- Consumes: `auto_unpicked(con, ids)` as the single test of "unpicked". No other definition anywhere.

- [ ] **Step 1: sweep.** `grep -n 'tbl(.*"annotate"\|tbl(.*"annotations"\|FROM annotate\|FROM annotations' R/*.R inst/*.Rmd` and list every reader that spans samples in `dev/annotate_multi_method/GUARDS.md` with a verdict: filter unpicked, or safe as is (and why). The spec names export table and groups, outlier review, gene name review, bulk ready-for-export, liftover source lists, summaries; the list is a floor.
- [ ] **Step 2: failing tests:**
  - `fetch_export_data(con)` on a DB with one ordinary locked-annotated sample and one unpicked carried sample returns only the ordinary one;
  - the Annotate lock helper refuses an unpicked ID and returns a message containing "pick";
  - the Details opener refuses a folded row;
  - for each "filter unpicked" reader in `GUARDS.md` that is a plain function, one test that the unpicked ID is absent from its result.
- [ ] **Step 3:** implement the filters and messages. Annotate lock refusal: "Not locked: <ids>. Use Compare and pick in the Annotate table first." Export, when the user's selection held unpicked samples: "Skipped <n> multi-method sample(s) with no result picked yet."
- [ ] **Step 4:** pass; full suite; stop for review.

### Task 8: Gene lanes in the viewers

**Files:** Modify `R/auto_annot.R`, `R/auto_cross.R` and `R/auto_refview.R` (payload builders), `R/app_assemble_utils.R` (`auto_cross_ui`, `auto_ref_ui`: Genes button), `inst/app/www/crossview.js`. Test: `tests/testthat/test-auto-annot.R`, existing chromote viewer tests.

**Interfaces:**
- Produces: `auto_gene_lane(ann, col_of) -> list` for one unit: `ann` = that unit's annotation rows, `col_of` = function mapping a contig position to the viewer's lined-up column (each payload builder already has this mapping for its rows). Returns a list of `list(a, b, name, type, bad)` with `a <= b` in viewer columns, `type` in `"PCG"`, `"rRNA"`, `"tRNA"`, `bad = TRUE` for a gene with an internal stop. A gene that wraps the cut point of a circular contig yields two entries.
- Produces: payload rows gain optional `row.genes` (that list). `crossview.js` draws a gene lane under each row that has `row.genes` when the Genes toggle is on; rows without it draw as today. The shared reference-gene lane in the reference viewer stays.
- Genes toggle: button beside Depth, same markup, state remembered like Depth; default on in annotated mode; absent when no row has genes (so the Assemble window is unchanged).

- [ ] **Step 1: failing tests:** `auto_gene_lane` with an identity `col_of`: three genes give three entries with right `type`; a `direction = "-"` gene keeps `a <= b`; a gene spanning the wrap gives two entries whose lengths sum to the gene length; `bad` set only for the gene named in `stop_genes`.
- [ ] **Step 2-3:** implement R side; payloads carry `row.genes` only when `annotated`.
- [ ] **Step 4: JS.** Per-row lane: overlapping genes to the next free sub-lane (reuse the existing lane packing at `crossview.js` ~123-130); colours from the existing gene palette; red outline for `bad`; labels when the box is wide enough; hover text "name, length bp". Row height grows only when the lane is shown.
- [ ] **Step 5:** chromote test: payload with `row.genes` on two rows renders, toggling Genes off restores the old row height; payload without `row.genes` produces a canvas identical in size to today. Screenshot at overview zoom and at letter zoom to `dev/annotate_multi_method/shots/`.
- [ ] **Step 6:** full suite, stop for review.

### Task 9: Annotations side by side

**Files:** Modify `R/auto_annot.R`, `R/app_assemble_utils.R` (panel UI), `R/auto_compare_server.R`. Test: `tests/testthat/test-auto-annot.R`.

**Interfaces:**
- Produces: `auto_gene_table(ann, sets, joins = NULL) -> data.frame`, pure. `ann`: annotation rows of all done units with a `set` column. `sets`: method order for the columns (recommended result first). One row per gene name with: `gene`, `type`, `differs` (logical), one character column per set holding the cell text, one `<set>__cls` column per set (`""`, `"diff"`, `"bad"`, `"miss"`), and list-column `detail` (data.frame: `set`, `copy`, `part`, `pos1`, `pos2`, `length`, `direction`, `start_codon`, `stop_codon`, `warnings`, `translation`).
  - Cell text: `"<len> bp"`; several copies `"<n> copies: <len>, <len> bp"` (lengths ascending); joined gene `"<spliced len> bp, <k> parts"`; absent `"not found"`. A problem tag follows the text: `"internal stop"`, else the first warning shortened to 30 characters.
  - Joined pieces (same JOIN group note, or the clade intron rule as `get_export_PCG_annotations()` applies it) are one copy; start codon from the first part, stop codon from the last.
  - `differs` is `TRUE` when the sets disagree on presence, copy count, parts, sorted lengths, strand, start codon, stop codon, or any has a problem tag. `pos1` / `pos2` never enter the comparison.
  - Row order: gene order on the first set's contig, genes absent there appended in the order of the next set.
- Panel: collapsible "Annotations side by side", closed by default, state kept (`data-mp-panel`). Controls: "Differences only" (default) / "All genes (<n>)", and type checkboxes PCG, rRNA, tRNA. Reactable with one column per set (shown names via `opts_shown()`), cell classes from `__cls`, row expander showing `detail` as a nested table (Task 10 adds the gene alignment below it). Read-only. Shown only in annotated mode.

- [ ] **Step 1: failing tests** on small hand-made frames:
  - identical genes in three sets: `differs` all `FALSE`, even when `pos1` differs by thousands;
  - gene absent from one set: its cell `"not found"`, class `"miss"`, `differs` `TRUE`;
  - `trnS2` twice in one set (68 and 69): cell `"2 copies: 68, 69 bp"`, `differs` `TRUE`, `detail` has two lines for that set;
  - COX1 joined in two parts in one set (900 + 654) and intact 1551 in the others: cell `"1554 bp, 2 parts"`, counted as one copy, `differs` `TRUE`;
  - joined identically in all sets: `differs` `FALSE`;
  - length equal but stop codon `TAA` vs `TA-`: `differs` `TRUE`;
  - a gene with an internal stop in one set: class `"bad"`, tag `"internal stop"`;
  - a set with no translations at all: no `"internal stop"` tags and no error.
- [ ] **Step 2-4:** fail, implement, pass.
- [ ] **Step 5:** panel UI and server; click script: open panel, toggle to all genes, expand a gene. Screenshot.
- [ ] **Step 6:** full suite, stop for review.

### Task 10: Gene alignment in the opened gene row

**Files:** Modify `R/auto_annot.R`, `R/auto_compare_server.R`, `R/app_assemble_utils.R` (detail UI); read-only reference `R/app_annotate_details.R` ("MSA" section ~1098-1350, `build_rrna_alignment`). Test: `tests/testthat/test-auto-annot-align.R`.

**Interfaces:**
- Consumes: `detail` list-column of `auto_gene_table()` (Task 9), `splice_join_cds()`, `get_assembly()`.
- Produces: `auto_gene_seqs(con, id, gene, type, detail) -> list(methods = named character, refs = named character, kind = "protein" | "nucleotide", absent = character)`. `methods` names are the shown set names, with " copy <k>" appended from the second copy on. PCG: translations (spliced for joined genes). rRNA: nucleotide sequence from the unit's assembly, reverse-complemented on the minus strand. `refs`: PCG, targets from `refHits` of every method's copy, pooled, duplicates dropped, top five by similarity; rRNA, the same sources `build_rrna_alignment()` uses. `absent`: shown names of done methods with no copy.
- Produces: `auto_gene_align(seqs) -> list(aln, n_diff)`: reference-only alignment first, then method rows added by profile alignment (as the details window does); a single sequence is returned unaligned. `n_diff` = alignment columns where the method rows are not all equal (gaps count), references ignored; `NA` with fewer than two method rows. Also returns `diffs`: data.frame `from`, `to` (alignment columns, neighbouring differing columns merged into one run), `label` (`"<from>: <letters of each method row at from, joined by ' / '>"`, or `"<from>-<to>"` for a run longer than one column); and `marker`: a string as long as the alignment with `X` at differing columns and `-` elsewhere.
- Tests may fake `con` access by passing sequences straight to `auto_gene_align()`.

- [ ] **Step 1: failing tests:**
  - two identical method proteins plus two refs: `n_diff == 0`, alignment has 4 rows, row names carry the set names;
  - one method with a single substitution: `n_diff == 1`; with one residue deleted: `n_diff == 1`;
  - substitution at column 5 of rows "MKTLG", "MKTL*", "MKTLG": `diffs` has one row, `from == to == 5`, `label == "5: G / * / G"`, `marker == "----X"`;
  - differing columns 7, 8, 9 and 20: `diffs` has two rows, first `from = 7, to = 9`, label `"7-9"`;
  - references that differ from all methods at a column where the methods agree: no entry, marker `-` there;
  - a method protein with an internal `*` is kept as is and appears in the alignment;
  - one method row only: `n_diff` is `NA`, no error; no refs at all: methods still align;
  - `auto_gene_seqs` on the Task 9 fixture: a two-copy gene gives names "<set>" and "<set> copy 2"; a joined COX1 gives one spliced protein; a tRNA gene raises an error "only PCGs and rRNAs"; refs pooled from two methods with one shared target give that target once.
- [ ] **Step 2-4:** fail, implement, pass. Do not change the details window's behaviour; if helpers are lifted out of it, its existing tests and a manual open-and-walk of one PCG and one rRNA must be unchanged.
- [ ] **Step 5: UI.** In the opened gene row, below the detail lines, for PCG and rRNA only: a line "Methods identical" / "Methods differ at <n> positions" / "Not found in: <sets>", then the alignment in the same widget and colour scheme the details window uses (amino-acid scheme for PCG, nucleotide for rRNA), height by row count as there. The `marker` string goes in as the first row, named "Differences". Beside the summary line, the `diffs` labels as small buttons (first 20, then "+<n> more"); clicking one scrolls the alignment to that column. First check how the msaR widget's underlying viewer can be scrolled from JS (its htmlwidget instance); if it cannot, stop and report rather than drop the jump. No edit controls. Built when the row is first opened; results kept in a plain environment keyed by `id`, gene (not `reactiveValues`), cleared when the window closes. The "view" button from Task 9 is removed.
- [ ] **Step 6:** click script: open ND5 (PCG) and 12S (rRNA) rows, screenshot each; open a tRNA row and confirm no alignment area. Full suite, stop for review.

### Task 11: Whole-route check and notes

**Files:** `dev/annotate_multi_method/E2E.md`, `NEWS.md`, `R/help_utils.R` (help text for the new button, columns, and panel).

- [ ] **Step 1:** fresh scratch copy of fan2 with the final image layer. Through the app only: lock two qualifying unpicked samples and try to lock one non-qualifying (refused with the right text); run annotation; folded rows show waiting then "Compare and pick"; open window (columns, gene lanes in both viewers, gene table, gene alignment for one PCG and one rRNA); try Details, Annotate lock, and export on the unpicked sample (each refused or skipped with its message); pick; edit a gene in Details; undo (warning appears); pick again; lock in Annotate; export to a scratch folder and confirm one record for the sample. Then unlock another carried sample in Assemble before picking and confirm it leaves Annotate and its Assemble compare window works.
- [ ] **Step 2:** one sample whose method annotation is made to fail (for example by removing one unit's FASTA before the run): the others stay pickable, the failed one shows as failed.
- [ ] **Step 3:** open an old project and a user-assembly project in the app: Annotate table loads, nothing folded, no errors in the log.
- [ ] **Step 4:** NEWS entry under the development heading; help text. Full suite, FAIL 0. Report with `E2E.md` and screenshots. Stop for owner review; commit only if asked.

---

### Task 12: Fresh comparisons after annotation (added 2026-12-20; runs BEFORE Task 8)

Background: `dev/annotate_multi_method/STALE_COMPARISONS.md` and the design section "Fresh comparisons after annotation". WF2 rewrites `assemblies.sequence` (rotation, trim, reverse-complement) through `validate.nf`; `auto_cross` and `auto_checks` keep their WF1 rows and coordinates.

**Files:** Modify `inst/nextflow/modules/annotate_workflow.nf` or the WF2 entry in `inst/nextflow/main.nf` (wiring), reuse `inst/nextflow/modules/auto_checks.nf` and `auto_cross.nf` (include under aliases; change them only if an input cannot be supplied as is), `R/auto_cross.R` (`auto_cross_blocks`), `R/auto_assembly.R` (where `auto_checks` rows are read: `auto_candidate_units`), `R/auto_refview.R` if it reads repeat blocks. Test: `tests/testthat/test-auto-carry-fresh.R`, `tests/testthat/test-auto-carry-nf.R`. Record: `dev/annotate_multi_method/PROOF.md`.

**Interfaces:**
- Produces: `auto_rows_fresh(con, id) -> data.frame(path, scaffold, fresh)`: a unit's saved comparison rows are fresh when their `time_stamp` is not older than that unit's `assemblies.time_stamp` (equal counts as fresh). Used by every reader of `auto_cross` and `auto_checks`.
- Readers: a pair in `auto_cross` is used only when both units are fresh; `auto_checks` values of a stale unit read as `NA` (so the table shows blanks and the ranking skips those steps as it does for missing checks); the cross panel names results left out as "comparison not available yet".
- WF2: after the validate writer has committed a unit, for units whose sample is unpicked multi-method (`assemble.auto_set IS NOT NULL AND auto_pick IS NULL`), run the checks step on that unit's post-annotation FASTA and coverage file (the per-unit files under `<ID>/annotate/`), and, once ALL of the sample's units in this run are written, the pairwise comparison step on their post-annotation FASTAs. Rows replace the unit's old rows and carry the run's time stamp. Ordinary samples and picked samples run neither step.

- [ ] **Step 1: failing tests (app side).** Fixture with three units, `auto_cross` and `auto_checks` rows stamped before `assemblies.time_stamp` for one unit: `auto_rows_fresh` marks that unit stale; `auto_cross_blocks` returns no block for any pair containing it and keeps the pair of the two fresh units; `auto_candidates_summary(annotated = TRUE)` has `NA` checks for it and does not error; a sample never annotated (all stamps from WF1) is all fresh and its output is identical to today's (existing step 3/4 tests unchanged).
- [ ] **Step 2:** implement the freshness filter. Run the Assemble-window tests to confirm no change there.
- [ ] **Step 3: failing tests (workflow side).** Text and query checks in `test-auto-carry-nf.R`: the WF2 graph includes the two reused steps; the query that selects units for them returns the three units of an unpicked sample and nothing for an ordinary or picked sample; the steps are placed after the validate writer.
- [ ] **Step 4:** wire the steps. Known traps: `auto_checks` also writes `blast_ref_alignment` candidate rows while WF2's `blast_ref_align` writes the same table, so make sure only one of them writes per unit in WF2 (keep WF2's own, skip that write in the reused step); DB writes go through a driver-side JDBC process, not racing `sqlInsert` operators; `fromQuery` snapshots the DB at session start, so pass file paths through channels, not through a second query; `groupTuple(sort: true)` fails on file lists; per-sample steps need the per-unit outputs grouped by sample.
- [ ] **Step 5:** `nextflow -preview` builds. Build image `mitopilot:annot-multi2` as a thin layer (delete stale `MitoPilot_*.tar.gz` first).
- [ ] **Step 6: proof.** Fresh copy `~/MitoPilot_scratch/annot_multi/fan2_t12` from `~/MitoPilot_scratch/annot_multi/fan2` restored to its pre-pick state (`.sqlite.bak_task3_pre`), set the annotate units of both samples back to Ready to run, run WF2 on the new image. Then for SRR19434536: `auto_cross` and `auto_checks` rows carry the new time stamp; the GetOrganelle and MitoZ results (both 16,500 bp circles) now differ at only a handful of positions (record the count; it was 3,207 false differences before); the MitoFinder result lines up; open the Annotate compare window (chromote, as Task 6's click script does) and save `dev/annotate_multi_method/shots/t12_annot_window.png`. Record run time added per sample. Append all to `PROOF.md`.
- [ ] **Step 7:** rerun WF2 on the same project with nothing changed: cached, no duplicate rows, stamps consistent. Full suite. Stop for review.

---

### Task 13: Choose which methods to keep (Assemble side)

Design section "Keeping some methods for annotation". Runs after Task 11. No method count may be assumed anywhere; fixtures must include samples with 2, 3, 4, and 6 methods.

**Files:** `R/backwards_compatibility.R` and `R/init_db.R` / `R/init_db_userAsmb.R` (column), `R/auto_assembly.R`, `R/app_assemble_utils.R` (window table, lock gate and its messages), `R/auto_compare_server.R`. Test: `tests/testthat/test-auto-keep.R`, existing `test-auto-carry*.R`.

**Interfaces:**
- Storage: `auto_candidates.keep INTEGER` (`NULL` = no choice saved, `1` = kept, `0` = left out), added for existing projects on open.
- Produces: `auto_can_keep(con, id) -> data.frame(block, assemble_opts, can_keep, reason)`: one row per method of an unpicked sample; `can_keep` is `TRUE` when that method's block holds exactly one non-ignored contig on one path; `reason` is `""` or the text shown beside a disabled box: `"<n> contigs, cannot be kept yet"`, `"<n> paths, cannot be kept yet"`, `"no result"`.
- Produces: `auto_set_keep(con, id, blocks)`: saves the choice (`keep = 1` for `blocks`, `0` for the rest). Errors if any of `blocks` cannot be kept, or if the sample is locked or picked. `auto_clear_keep(con, id)` sets all back to `NULL`.
- Produces: `auto_kept(con, ids) -> data.frame(ID, block, assemble_opts)`: the methods that go to annotation. Saved choice if one exists; with no saved choice, all methods when every method can be kept, else none.
- Changes: `auto_carry_ok(con, ids)` returns the IDs with at least two rows in `auto_kept()`. Every existing caller keeps working.
- Lock refusal text, in this order of checks: only one method can be kept: `"Not locked: <ids>. Only one method gave a single contig. Open Compare and pick and select it."`; choice needed: `"Not locked: <ids>. Open Compare and pick and choose which methods to keep for annotation."`; fewer than two kept: `"Not locked: <ids>. Keep at least two methods for annotation, or select one."`.
- Window (non-annotated mode, unpicked and unlocked sample only): a "Keep for annotation" column of tick boxes as the first data column; boxes pre-ticked from `auto_kept()` when a choice is saved, else from `can_keep`; disabled boxes show `reason`; button `"Keep ticked methods for annotation"` under the table calls `auto_set_keep`; a status line `"Kept for annotation: <n> of <m> methods"` or `"No choice saved yet"`. Locked samples show the ticks read-only.
- Unlocking in Assemble leaves the saved choice in place (it can be changed again); re-assembling the sample clears it, as do pick and undo of a pick.

- [ ] **Step 1: failing tests** (fixture builder extended to n methods): `auto_can_keep` on a 3-method sample with one 4-contig method, one 2-path method, a 4-method sample with one empty method, a 6-method sample all single; `auto_set_keep` saves, refuses a method that cannot be kept, refuses on a locked sample; `auto_kept` with no choice (all-single gives all, mixed gives none), with a choice (2 of 3, 2 of 4, 4 of 6); `auto_carry_ok` true only with two or more kept; the three refusal texts from the lock gate, including the order when two conditions hold; a sample where all methods qualify still locks with no choice saved (today's test unchanged); re-assembly and pick clear the choice; an old project without the column opens and gets it.
- [ ] **Step 2-4:** fail, implement, pass.
- [ ] **Step 5:** window UI and server. `testServer` test: tick two of three, save, status line, reopen shows the saved ticks. Click script on a real project copy; screenshot `t13_keep_window.png`.
- [ ] **Step 6:** full suite; the Annotate-mode window and ordinary samples unchanged. Stop for review.

### Task 14: Kept methods through annotation and the Annotate module

**Files:** wherever lock creates the Annotate records for a sample's contigs (find it from the lock path in `R/app_assemble_utils.R`), `inst/nextflow/modules/annotate_workflow.nf` (unit query, and the Task 12 recompute query), `R/auto_assembly.R` (`auto_candidate_units`, `auto_candidates_summary`), `R/app_annotate_utils.R` (`annotate_fold_unpicked`, `annotate_row_units`), `R/auto_cross.R`, `R/auto_refview.R`, `R/auto_annot.R`. Test: `tests/testthat/test-auto-keep-annot.R`, `test-auto-carry-nf.R`. Record: `dev/annotate_multi_method/PROOF.md`.

**Interfaces:**
- Consumes: `auto_kept()`, `auto_candidates.keep`.
- Rule, one place: a left-out method's contigs are outside annotation. The annotation workflow's unit query and its recompute query select only contigs of kept methods (`keep = 1`, or `keep IS NULL` for samples with no saved choice); the same condition in SQL for both, tested by executing the real query text.
- Annotate module: every reader of an unpicked sample's contigs (`annotate_fold_unpicked`, `annotate_row_units`, `auto_candidate_units(annotated = TRUE)` or its equivalent, `auto_candidates_summary(annotated = TRUE)`, viewers' payloads, gene table, gene alignment) sees kept methods only. Folded row note: `"Multi: <kept> results, pick one"`. The annotated window never shows, names, or offers a left-out method. Non-annotated (Assemble) window still shows every method.
- Stale Annotate records: if a left-out method has Annotate records from an earlier run (choice changed after unlock), they are not shown and not run; say in the report how they are handled (filtered or removed at lock) and test it.
- Pick from Annotate: `auto_pick_candidate` refuses a left-out method (defensive; the window does not offer it).

- [ ] **Step 1: failing tests:** real query text returns 2 of 3, 2 of 4, 4 of 6 kept methods' contigs and nothing of the left-out ones; unchanged result for a sample with no saved choice and for ordinary and picked samples; folded row count and note; annotated summary, cross payload, reference payload, and gene table contain no left-out method while the non-annotated summary contains all; choice changed from 3 kept to 2 kept after an earlier annotation run leaves no trace of the third in Annotate; picking a left-out method errors.
- [ ] **Step 2-4:** fail, implement, pass. `nextflow -preview` builds.
- [ ] **Step 5: proof run.** Fresh image layer. Project copy with a sample where two methods gave one contig and a third is fragmented (take a real one from `~/MitoPilot_scratch/auto_e2e` if it exists, else make one in the copy by splitting one method's contig in the database and its FASTA, and say exactly how). Through the app: lock is refused with the choice-needed text; open the window, third method's box disabled with its reason, save 2 kept; lock; run annotation; only the two kept methods are annotated; Annotate row reads "Multi: 2 results, pick one"; window shows two methods, comparison among those two; pick one; export gives one record. Then on another sample with three single-contig methods: keep 2 of 3 by choice, same route, the unticked method is not annotated. Screenshots `t14_*.png`. Append to `PROOF.md`.
- [ ] **Step 6:** full suite. Stop for review. Then the final whole-branch review covers Tasks 1-14.

---

### Task 15: Assembly details per method, view only, with return

Design section "Assembly details per method"; evidence and line references in `dev/annotate_multi_method/DETAILS_PER_METHOD.md` (read it first). Runs after Task 14.

**Files:** `R/app_assemble_coverage_details.R`, `R/app_assemble.R`, `R/auto_compare_server.R`, `R/app_assemble_utils.R` (row button). Test: `tests/testthat/test-auto-details.R`.

**Interfaces:**
- Row button in the non-annotated window, every method row that has a result: label `"Details"`, same style as the Assemble table's Details button; input `auto_details` with value = block number. Absent in annotated mode and for locked samples.
- Details window gains a method mode: opened with `(ID, block)`. In that mode it reads files from the member set's folder (`auto_candidates.assemble_opts` for the block), shows only contigs with `path %/% 100 == block`, shows path numbers as the user-facing number within the method (`path %% 100`), and titles itself `"<ID>: <shown method name>"`. All editing controls are disabled or hidden in this task. The existing refusal "Pick a result first" stays for any open without a block.
- Return: closing the window in method mode reopens the comparison window for the same sample (copy the outlier-review "Back to Review" hand-off: a plain flag in `session$userData`, not a name already used as a gargoyle trigger). The comparison rebuilds from the database.
- Ordinary samples: no behaviour change; no method-mode code path runs.

- [ ] **Step 1: failing tests:** the unit filter returns only the block's contigs for blocks 1, 2, and 4 of a 4-method fixture; the folder resolves to the member set, not the multi set; shown path numbers; `testServer`: `auto_details` opens method mode, closing sets the return flag and reopens the comparison; an ordinary sample's open path is untouched (existing details tests unchanged).
- [ ] **Step 2-4:** fail, implement, pass.
- [ ] **Step 5:** click script on a real project copy with an unpicked sample: open details for each method, check coverage plot and contig table show that method only, close, comparison window is back. Open an ordinary sample's details before and after: screenshots match. Screenshots `t15_*.png`.
- [ ] **Step 6:** full suite. Stop for review.

### Task 16: Ignore contigs and settle paths per method

**Files:** `R/app_assemble_coverage_details.R`, `R/auto_assembly.R` (`auto_candidate_units`, `auto_candidates_summary`, `auto_can_keep`, `auto_block_note`), `R/auto_checks.R` (`auto_rank`), `R/auto_cross.R`. Test: `tests/testthat/test-auto-details-edit.R`, existing ranking and keep tests.

**Interfaces:**
- In method mode the ignore toggle and the path choice act on rows with `path %/% 100 == block` only, and write nothing at sample level: `assemble` state, lock, notes, and length summary are not touched; no Annotate record is created or removed. The join controls stay hidden, replaced by the line `"Joining contigs is not available for multi-method samples yet."`
- Counting rule, one helper used everywhere: a method's contigs and paths are its non-ignored rows. `auto_candidates_summary`, `auto_rank`, `auto_block_note`, `auto_can_keep`, and `auto_carry_ok` all count through it. A method with every contig ignored reads as "no result" and cannot be kept or selected.
- Saved choice: if an edit makes a kept method no longer keepable, its `keep` flag is cleared and the status line says the choice must be saved again.
- Staleness: an ignore or path change stamps the affected rows so `auto_rows_fresh` treats the method's saved comparisons as stale; per-contig checks and the GenBank reference alignment for the method's remaining contigs are recomputed in the app if `R/auto_checks.R` can do so without external tools (it is reported to be pure R; verify), else they read as not available; pairs involving the method in the comparison viewer read `"comparison not available until the sample is run again"`.
- Pick and undo: picking a method with ignored contigs carries the ignore flags to the renumbered paths; undo restores them; other methods' flags go with their rows.

- [ ] **Step 1: failing tests:** ignoring 3 of 4 contigs of method 2 leaves methods 1 and 3 untouched, leaves the `assemble` row byte-identical, makes method 2 keepable, and changes its row in the summary (1 contig, new length) and possibly the ranking; un-ignore restores; all contigs ignored gives "no result"; choosing one of two paths in a method makes it keepable; a kept method made unkeepable clears the saved choice; comparisons for the edited method read stale and nothing is drawn for it; pick after ignore keeps flags; fixtures with 3 and 5 methods.
- [ ] **Step 2-4:** fail, implement, pass.
- [ ] **Step 5:** real project copy with a fragmented method (reuse Task 14's): open its details from the comparison window, ignore all but one contig, return; the method's tick box is now enabled; keep it with another method, lock, and confirm the lock is accepted. Screenshots `t16_*.png`.
- [ ] **Step 6:** full suite. Stop for review. Final whole-branch review covers Tasks 1-16.
