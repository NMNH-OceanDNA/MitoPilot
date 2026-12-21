# Search GenBank Again (rerun only the GenBank search for a finished sample): Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A finished sample can rerun only the GenBank search, the download of the best match, and (for an assembly in several contigs) the scaffold join, from a details-window button or a bulk action, without being assembled again.

**Architecture:** A new flag `assemble.blast_switch` (1 queued, 2 started) set by the app. A new Nextflow module `BLAST_REDO`, called from WF1 and WF1_userAsmb, reads queued samples, rebuilds their inputs from the published assembly folder, puts each back at state 4 in a committed JDBC write, and mixes it into the normal BLAST, download, and join channels, so every existing outcome write applies unchanged. Fresh search by a run-stamped target folder; end-of-run JDBC step resolves interrupted searches; assembly gates skip interrupted searches.

**Tech Stack:** R (Shiny, reactable, DBI/RSQLite, testthat), Nextflow/Groovy with nf-sqldb.

**Spec:** `tools/blast_redo_design.md` (all user text is quoted there; use it verbatim). Background with file:line evidence: `dev/fragmented_ux/BLAST_REDO_FEASIBILITY.md`, `dev/fragmented_ux/NO_BLAST_HIT_TRACE.md`. Model to copy: the join-only redo (`redo_join_status()` in `R/scaffold_join.R`, `join_redo_ui` in `R/app_assemble_coverage_details.R`, the redo branch in `inst/nextflow/modules/assemble_workflow.nf` and `scaffold_join_workflow.nf`).

**Start condition:** (1) the no-reference change is built and reviewed: no hit and failed download end at Success with a note, crash stays Failed, the not-joined-for-lack-of-reference write is Success with a join note, the run report has a "No GenBank reference" section, `blast_ref_fetch` has `cache false`; (2) `tools/fragmented_wording_feedback_implementation_plan.md` is finished (same files: `scaffold_join_workflow.nf`, `run_reports.R`, the details window). Line numbers below are from 2026-12-21 and will have moved: find by the quoted text.

## Global Constraints

- Work in this checkout (branch `assembly-auto-mode`). NEVER commit, stash, push, switch branch, or touch git refs; report "no commits (by rule)".
- No Claude attribution anywhere. No non-ASCII characters in code. Minimal comments; do not narrate fixes.
- Laziest solution that works: reuse existing helpers, no speculative options, no new dependencies. Narrow scope: change only what the task needs.
- Schema: exactly one new column, `assemble.blast_switch INTEGER`. Nothing else in the schema changes; DB columns, file names, code identifiers keep their names.
- Terminology in user text: "contig" = any assembled sequence; "path" = an alternative assembly of the same sample; "scaffold" = ONLY the joined result. Never "piece", "fragment" (adjective "fragmented" is fine), "Path 0", "consensus" for a join, "rc", "unit", "Auto", "relative". Say "GenBank reference", "multi-method". No em dashes. Plain language for biologists.
- Applies to user-assembly projects (with and without reads) as well as reads projects.
- Nextflow: new DB writes are driver-side JDBC (no new `sqlInsert` operators). `fromQuery` snapshots the DB at session start. New SQL is written as plain string literals in `params.*` (no `${}` inside), so `nf_sql()` (`tests/testthat/helper-auto.R`) can read it and tests execute the real text on SQLite.
- Nextflow check for every pipeline task: from a scratch project copy, `NXF_VER=25.10.6 nextflow run /home/dmacguig/Documents/GitHub/MitoPilot/inst/nextflow -c .config -entry WF1 -preview` (and `-entry WF1_userAsmb` from a user-assembly copy) completes without a compile error. `NXF_VER=25.10.6 nextflow lint <changed .nf files>` reports nothing new.
- Large projects: `blast_redo_plan()` uses grouped queries, never one query per sample.
- Tests: `Rscript -e 'devtools::test(filter = "<name>")'` while iterating. Full suite once before reporting, with `CHROMOTE_CHROME=/home/dmacguig/Documents/GitHub/MitoPilot/dev/ui_review/chrome-wrap.sh` (absolute path); expected FAIL 0, WARN 5 (the usual five), SKIP 24. No new warnings.
- Anything to check in the app is checked with real clicks in the running app on a project copy (chromote; harness examples in `dev/annotate_multi_method/t15/`, `t16/`). DB edits only to manufacture a starting state; the report says exactly what was edited.
- Scratch records, harness scripts, screenshots: `dev/blast_redo/` (gitignored). Project copies: `~/MitoPilot_scratch/blast_redo/`. Never write to `~/MitoPilot_scratch/auto_e2e` or any benchmarking folder. Copies may need `MitoPilot::backwards_compatibility(update_config = FALSE)` once before the app opens them.
- Stop only processes you started, before you finish; poll with the bracket trick (`pgrep -f "[n]extflow"`).
- Implementers never dispatch subagents. Controller's subagents: Sonnet or Opus.
- Reports: plain language; full report to the file named in the dispatch, short status returned.

## Review Focus

1. **Cache replay.** A search redone with unchanged options must actually run BLAST and the download again: the log shows `blast_genbank` and `blast_ref_fetch` as submitted, not cached (Task 2 text test, Task 6 runs 1, 2). Ordinary samples must not lose their cache (Task 6 run 2 second half).
2. **Racing or mis-ordered state writes.** The start write must commit before any BLAST output for that sample; every later write is an existing guarded statement. No new `sqlInsert`. A sample at Success that skipped the start write would make every outcome write a silent no-op (Task 2 tests).
3. **Killed run.** A sample left at state 4 with flag 2 is never assembled again: both assembly gates exclude it; the end-of-run step turns it Failed and queued; after a hard kill the next run searches it (Task 2 tests, Task 6 run 6).
4. **Stale reference fields.** After a redo that finds nothing, no accession, species, lineage, or `poor_blast_ref` from before remains on the sample, and no stale `[ref]` note sits beside a new `[blast]` note (Task 2 start-write test, Task 6 run 2).
5. **Flag left set.** Every admitted row ends with the flag cleared or deliberately requeued: started, refused, moot, interrupted, and hard-killed cases (Task 2 tests); a stuck 1 would make every Update window count work that never happens.
6. **Scaffold deleted without warning.** No path deletes a scaffold except the confirmed queue action; the confirm text names it for every sample that has one, joining on or off, single and bulk (Task 1, Task 4).
7. **Joined twice.** A sample with a queued join-only redo and a queued search must reach the join once (queueing clears `join_switch`; the join redo refuses while a search is queued) (Task 1).

---

### Task 1: Schema, plan helper, queue and cancel

**Files:** Modify `R/init_db.R`, `R/init_db_userAsmb.R`, `R/backwards_compatibility.R` (~503-513 column, ~2491 gap check), `R/app_assemble_utils.R` (`apply_assemble_lock`, `assemble_lock_begin`, `assemble_lock_message`), `R/scaffold_join.R` (`redo_join_status`), `R/app_assemble_coverage_details.R` (extract the body of the `delete_consensus_confirm` handler for the join case only). Create `R/blast_redo.R`. Test: `tests/testthat/test-blast-redo.R`, `tests/testthat/test-backwards-compatibility.R`.

**Interfaces:**
- Produces: `blast_redo_plan(con, dir_out, ids) -> data.frame(ID, state, message, short)`. `state` is one of `"ready"`, `"queued"`, `"interrupted"`, `"locked"`, `"unpicked"`, `"not_finished"`, `"no_contigs"`, `"missing_output"`, `"blast_off"`, `"too_short"`, checked in the design's order. `message`/`short` are the design's section 4 texts (not_finished fills in the state label from `MP_STATE_META`). Rules: unpicked = `auto_unpicked()`; not_finished = state not 2 or 3 (state 4 with flag 2 is `interrupted`); no_contigs = no `assemblies` row with path > 0; missing_output = `stale_assemble_dirs(..., pending_only = FALSE)`; blast_off = the sample's `blast_opts` row missing or `run_blast` not 1; too_short = max `length_raw` over path > 0 below the set's `min_assembly_length`.
- Produces: `blast_redo_context(con, ids) -> data.frame(ID, accession, hand_ref, has_scaffold, join_on, join_queued, annotated)`. `hand_ref`: both accessions present and different; `has_scaffold`: a path 0 row on a sample `redo_join_eligible_ids()` accepts; `annotated`: any `annotate` row at state 2 or 3.
- Produces: `blast_redo_confirm(plan, context) -> list(title, text, danger, ids)`: pure; `text` is html built from the design's section 3 sentences (single form when one ready ID, bulk form otherwise); `ids` are the ready IDs; `NULL` when none is ready.
- Produces: `delete_scaffold(con, dir_out, ID)`: what "Delete scaffold" does today (path 0 row, the two `_assembly_0` files, junction rows via `store_scaffold_junctions(con, ID, NULL)`, `ignore = 0`, summary via `refresh_assemble_summary()`, `paths = abs(paths)`, edit note stripped, `join_notes = NULL`). The details handler calls it and keeps its own rv/toast code.
- Produces: `queue_blast_redo(con, dir_out, ids)` (scaffold deleted where present, then `blast_switch = 1, join_switch = NULL`); `cancel_blast_redo(con, ID)` (`blast_switch = NULL` only).
- Changes: lock sets `blast_switch = NA` beside `join_switch`; `assemble_lock_message(..., n_searches = 0)` appends "A queued GenBank search was cancelled for <n samples>."; `redo_join_status()` returns state `"search_queued"` with the design's message when `blast_switch` is 1 or 2.

- [ ] **Step 1: failing tests** (`test-blast-redo.R`, fixtures from `auto_test_db()` plus a temp `out/` folder):
  - `new_db()` and `new_db_userAsmb()` projects have `blast_switch`, NA for every sample.
  - `backwards_compatibility()` on a project without the column adds it once (second call adds nothing, no message), and the gap check names it when missing.
  - `blast_redo_plan()` on ten fixture samples returns exactly: ready (state 2, files present), ready (state 3 crash, files present), locked, queued (flag 1), interrupted (state 4, flag 2), unpicked, not_finished (state 1; message contains "Ready to run"), no_contigs, missing_output (folder absent), blast_off (`run_blast = 0`), too_short; each `message` equals the design text.
  - `blast_redo_plan()` on 600 generated samples finishes in under 2 s.
  - `queue_blast_redo()` on a sample with a scaffold: no path 0 row, every contig `ignore = 0`, no `scaffold_junctions` rows, both `_assembly_0` files gone, `join_notes` NA, `blast_switch` 1, a previously set `join_switch` NA. On a refused sample: nothing changes.
  - `cancel_blast_redo()` changes only `blast_switch`.
  - Locking a queued sample sets `blast_switch` NA; `assemble_lock_message(1, 3, n_searches = 2)` ends with "A queued GenBank search was cancelled for 2 samples."
  - `redo_join_status()` on a join-eligible sample with `blast_switch = 1` returns `"search_queued"`.
  - `blast_redo_confirm()`: single plain sample (text has the two base paragraphs, `danger` FALSE); hand-chosen reference (sentence present, `danger` TRUE); scaffold with joining on and with joining off (each its own sentence, `danger` TRUE); queued join; annotated; bulk of five with two refused (bulk paragraphs, "Not queued:" line "S6, S10: locked; unlock first"); all refused returns NULL.
- [ ] **Step 2:** run, expect failures for the missing column and functions.
- [ ] **Step 3:** implement. Delete-scaffold extraction must leave the details window's Delete scaffold behaviour identical (its existing tests pass unchanged).
- [ ] **Step 4:** pass; full suite. Stop for review.

### Task 2: Reads pipeline branch

**Files:** Create `inst/nextflow/modules/blast_redo_workflow.nf`, `inst/nextflow/lib/RedoInputs.groovy`. Modify `inst/nextflow/main.nf` (WF1 wiring, `workflow.onComplete`), `inst/nextflow/modules/blast_genbank_workflow.nf` (fresh targets), `inst/nextflow/modules/preprocess_workflow.nf` (`params.sqlRead` gate), `inst/nextflow/modules/scaffold_join_workflow.nf` (redo file lookup via the helper; stamp redo samples). Test: `tests/testthat/test-blast-redo-nf.R`, `tests/testthat/test-scaffold_join.R` (must pass unchanged).

**Interfaces:**
- `RedoInputs.files(String launchDir, String publishDir, String id, String opts, String paths) -> [fastas, covs]`, two sorted lists of `java.nio.file.Path`, assembly_0 excluded, filtered to `paths` when given; empty lists when the folder is missing. The join redo switches to it with no behaviour change.
- `params.sqlReadBlastRedo` (columns in this order): `ID, assemble_opts, assemble_switch, blast_switch, run_blast (NULL when no blast_opts row), join_scaffolds, assembler, min_assembly_length, paths`; `WHERE a.blast_switch IN (1, 2) AND a.assemble_lock = 0`.
- `params.sqlBlastRedoStart` (placeholders `time_stamp, ID`), `params.sqlBlastRedoLineage` (`ID`), `params.sqlBlastRedoClear` (`ID`), `params.sqlBlastRedoRefused` (`message, message, ID`), `params.sqlRedoStamp` (`time_stamp, ID`), `params.sqlBlastRedoInterrupted` (`time_stamp`), `params.sqlBlastRedoFinished` (none). Note stripping for `[blast]` and `[ref]` is plain literal SQL (truncate at the first of the two tags, `RTRIM(..., '; ')`), so `nf_sql()` reads it.
- Process `redo_db(tuple val(id), val(action))`, `executor 'local'`, `cache false`, `maxForks 1`, `errorStrategy 'ignore'`, JDBC through `AutoPick.connect`; actions `start` (start + lineage in one transaction; emits `tuple(id, started)` with `started` true only when the start update changed one row), `clear`, `refuse`, `stamp`.
- `workflow BLAST_REDO` (no `take`); `emit: blast_in` `(id, [fastas], opts_id, true)`, `join_eligible` `(id, fasta, opts_id, join_scaffolds)`, `cov_files` `(id, [csvs])`, `join_expected` `id`; all derived from started samples only.
- BLAST_GENBANK input becomes `(id, assembly_file_or_list, opts_id, fresh)`; both callers in `main.nf` pass `false`. When `fresh`, the searched copy of the target is written under `blast_select_targets/redo_${params.ts}/`; the base copy is still written for the parser.
- `main.nf` WF1: `BLAST_REDO()`; BLAST_GENBANK input mixes `BLAST_REDO.out.blast_in`; `join_eligible`, `COVERAGE.out.cov_files`, and `join_expected` (both of its uses) mix the redo channels. `workflow.onComplete`: one JDBC block that logs `Searched GenBank again: <IDs>` (flag 2 rows stamped with `params.ts`), then runs Interrupted and Finished in one transaction.
- Preprocess gate adds `AND NOT (a.assemble_switch = 4 AND COALESCE(a.blast_switch, 0) = 2)`.

- [ ] **Step 1: failing tests** (`test-blast-redo-nf.R`, real SQL via `nf_sql()` on in-memory SQLite with the columns each statement touches):
  - Start write, ts 500, on rows S2 (state 2, flag 1, accession, auto accession, species, pident, qcovs, evalue, lineage, `poor_blast_ref 'good'`, notes `"Assembly is in 3 contigs.; [ref] old"`), S3 (state 3, flag 1, notes `"[blast] old"`), S4 (state 4, flag 2), SL (locked, flag 1), S1 (state 1, flag 1), SN (state 2, flag NULL): S2, S3, S4 change to state 4, flag 2, `time_stamp` 500, all seven reference fields and `poor_blast_ref` NA, notes `"Assembly is in 3 contigs."`, `""`, `""` (S4 starts with NULL notes); `dbExecute` returns 1 for those and 0 for SL, S1, SN, which are untouched.
  - Lineage write clears `blast_lineage` on path 1 and 2 rows of the ID and leaves path 0 and other IDs.
  - Clear write changes only `blast_switch`.
  - Refused write on states 2, 3, 4: state 2 and 3 kept, 4 becomes 3; flag NA; notes end with the message after `"; "`, earlier text kept, an older `[blast]` segment replaced.
  - Interrupted write (ts 500): a flag-2 row at 4 stamped 500 becomes state 3, flag 1, note ending with the design's interrupted text; a flag-2 row at 4 stamped 400 is untouched. Finished write: flag-2 rows at 2 and 3 get flag NA; flag-1 rows untouched.
  - Redo query on a fixture returns queued and interrupted unlocked rows with `run_blast` NA when the sample has no `blast_opts` row, `assembler` 'Auto' for an unpicked multi-method sample, and `paths` "1,2" for two paths; locked and flag-NA rows absent.
  - Preprocess gate: state 4 with flag 2 not returned; state 4 with flag NA, and state 1 with flag 2, returned.
  - Text checks: `blast_redo_workflow.nf` contains no `.sqlInsert(`; `redo_db` declares `cache false`; `blast_ref_fetch.nf` declares `cache false`; `blast_genbank_workflow.nf` names the fresh folder with `params.ts`; WF1 in `main.nf` passes `BLAST_REDO.out.blast_in` into `BLAST_GENBANK` and mixes the other three redo channels; the join redo route sends its IDs to `redo_db` with action `stamp`.
  - The search/refused/moot split itself is Groovy channel code with no R test; Task 6 covers it. Say so in the report.
- [ ] **Step 2:** run, expect failures.
- [ ] **Step 3:** implement. The search/refused/moot split follows the design ("Pipeline branch" item 2); refused rows go to `redo_db` with `refuse` and the design's reason text; moot rows with `clear`.
- [ ] **Step 4:** `nextflow -preview` (WF1) builds; lint clean; `test-scaffold_join.R` and the full suite pass. Stop for review.

### Task 3: User-assembly pipeline

**Files:** Modify `inst/nextflow/main.nf` (WF1_userAsmb), `inst/nextflow/modules/coverage_userAsmb_workflow.nf` (`params.sqlRead` gate). Test: `tests/testthat/test-blast-redo-nf.R`.

**Interfaces:**
- Consumes: Task 2's `BLAST_REDO` unchanged (user assemblies resolve to `<ID>_assembly_1.fasta` and its coverage CSV through the same helper; `paths` is "1").
- WF1_userAsmb: `BLAST_REDO()`; `BLAST_GENBANK(cov.blast_in.map { ... false }.mix(BLAST_REDO.out.blast_in))`; `cov.join_eligible`, `cov.cov_files`, `cov.join_expected` mix the redo channels.
- `coverage_userAsmb_workflow.nf` `params.sqlRead` adds the same gate as preprocess (it feeds both the reads and the no-reads coverage paths).

- [ ] **Step 1: failing tests:** the user-assembly `sqlRead` (run on a `new_db_userAsmb()` fixture) skips state 4 with flag 2 and keeps state 1 with flag 2; text check that WF1_userAsmb mixes all four redo channels and passes `fresh = false` for `cov.blast_in`.
- [ ] **Step 2-3:** fail, implement.
- [ ] **Step 4:** `nextflow -preview -entry WF1_userAsmb` builds from a user-assembly copy with reads and from one without reads (`rawDir = 'NA'`); full suite. Stop for review.

### Task 4: App controls and Update window

**Files:** Modify `R/app_assemble_coverage_details.R` (new `blast_redo_ui` line above the table, queue/cancel handlers, the confirm), `R/app_ui.R` and `R/app_ui_userAsmb.R` (toolbar button), `R/app_assemble.R` and `R/app_assemble_userAsmb.R` (bulk handler), `R/app_assemble_utils.R` (queued tag in `fetch_assemble_data`; lock toast count), `R/app_run_pipline.R` and `R/app_run_pipline_userAsmb.R` (gate and count line). Test: `tests/testthat/test-blast-redo-app.R`; click script `dev/blast_redo/t4/`.

**Interfaces:**
- Consumes: Task 1 helpers. `mp_confirm()` for the confirm, `mp_alert()` for "Nothing to search".
- Produces: toolbar button id `search_again`, label "Search GenBank again", `needs_selection = TRUE`, title "Search GenBank again for the selected samples, without assembling them again"; details button ids `blast_redo` (label toggles "Search GenBank again" / "Cancel GenBank search"), confirm id `blast_redo_confirm`.
- Produces: `assemble_search_queued_ids(con) -> character` (unlocked; flag 1 at state 2 or 3, or flag 2 at state 4). Both Update gates add it to their sample list; the modal shows the design's count line when it is non-empty.
- Produces: `fetch_assemble_data()` rows carry the "GenBank search queued" tag html in the shape-tag cell when flag 1 and state 2 or 3.

- [ ] **Step 1: failing tests** (`testServer` in the style of `test-assemble-state-rule.R`, `mp_confirm`/`mp_alert`/`mp_toast` mocked to record their text):
  - Details window, ready sample: the line reads "No GenBank reference." (or "GenBank reference: <acc> (<species>)"); pressing `blast_redo` raises the confirm with the Task 1 text; answering TRUE writes `blast_switch = 1`; the button then reads "Cancel GenBank search"; pressing it clears the flag without a confirm.
  - Details window, locked sample: button disabled, the locked message shown; a refused sample shows its message.
  - `assemble_search_queued_ids()` returns the queued and interrupted samples of a fixture, not locked or NULL ones; the reads gate and the user-assembly gate both include a project whose only work is one queued search.
  - `fetch_assemble_data()`: flag 1 at state 2 carries the tag; flag 1 at state 1 does not.
- [ ] **Step 2-3:** fail, implement. The bulk handler: `blast_redo_plan()` on `selected()` rows, `blast_redo_confirm()`, then `queue_blast_redo()` on confirm, toast "GenBank search queued for <n samples>.", table refresh.
- [ ] **Step 4: click script** on a copy of the docs project (SCAFFJOIN, MULTISCAFF, a single-contig sample; `dev/docs_shots` records where it is), DB edits only to clear one sample's reference and to lock one: open details of the single-contig sample, queue, see the tag and the Cancel button, cancel; select four rows including the locked one and SCAFFJOIN after building its scaffold by hand, press the toolbar button, read the scaffold sentence and "Not queued:" line, confirm; open Update and read the count line (close without running); lock a queued sample and read the toast. Repeat the details part in a user-assembly project copy. Screenshots to `dev/blast_redo/shots/`.
- [ ] **Step 5:** full suite. Stop for review.

### Task 5: Notes, run report, docs, NEWS

**Files:** Modify `inst/nextflow/modules/blast_genbank_workflow.nf` (`params.blastNoOutputMsg` and the no-hit note's retry sentence), `inst/nextflow/modules/blast_ref_fetch_workflow.nf` (download-failed retry sentence), `inst/nextflow/modules/scaffold_join_workflow.nf` (not-joined-for-lack-of-reference note), `R/scaffold_join.R` (`redo_join_status` no_ref message), `R/app_assemble_coverage_details.R` ("Run BLAST first." alert), `R/run_reports.R` (new section), `R/help_utils.R` (help for the button and toolbar action), `vignettes/Troubleshooting.Rmd` (a short "Sample has no GenBank reference" entry), `vignettes/Difficult-Assemblies.Rmd` (one sentence where it describes the reference-guided join), `NEWS.md`. Test: `tests/testthat/test-blast-redo-notes.R`, `tests/testthat/test-run-reports.R`.

**Interfaces:**
- Produces: `run_search_samples(con, ids) -> data.frame(ID, note)`; `run_report()` reads IDs from the log line `Searched GenBank again: <IDs>` (via `nf_log_facts()` or its own grep) and prints the section "Searched GenBank again (sample | result):" with "GenBank reference <acc> (<species>)", "no GenBank reference", or "Failed; see Failed samples".

- [ ] **Step 1: failing tests:**
  - No note text or app message under `inst/nextflow/modules/` or `R/` tells the user to set a sample to Ready for a BLAST or reference retry (grep for "Ready to Assemble" and "set this sample back"); each of the five texts in the design's section 6 is present verbatim.
  - A run log holding "Searched GenBank again: S1, S2" with S1 at state 2 holding MN1 (Danio rerio) and S2 at state 2 with no accession gives the section with "S1 | GenBank reference MN1 (Danio rerio)" and "S2 | no GenBank reference"; a log without the line gives no section.
  - A join-only redo sample stamped with the run's time and joined appears under "Joined into a scaffold".
- [ ] **Step 2-3:** fail, implement. Docs: describe the button, the bulk action, what is kept, the scaffold warning, and that saving new BLAST options still sets Ready to run. Run `devtools::document()` if roxygen text changed.
- [ ] **Step 4:** NEWS entry under the development heading (one paragraph: what it does, both entry points, fresh search, scaffold replaced after a warning, new column added on first open). Full suite. Stop for review.

### Task 6: Six real runs

**Files:** none in the package. Records and harness: `dev/blast_redo/E2E.md`, `dev/blast_redo/t6/`. Project copies: `~/MitoPilot_scratch/blast_redo/`.

Every run is started from the app with real clicks (Update window, Resume ticked as by default). DB edits only to manufacture a starting state, each listed in `E2E.md`. For each run record: the run report text; that no assembly task was submitted (log: no `assemble`/`coverage_userAsmb` "Submitted" or "Cached" line for the sample, `assemblies.sequence` and `ignore` unchanged from before); `blast_genbank` and `blast_ref_fetch` submitted, not cached; the sample's final state, reference fields, notes, and `blast_switch` (must be NA unless the case says otherwise). If a task-side R function changed, build a thin dev image first (delete stale `MitoPilot_*.tar.gz` before the build).

- [ ] **Run 1, failed download, single contig.** First run with NCBI unreachable for the download only (e.g. an unroutable `https_proxy` for that run; record how), so the sample ends Success with the download note. Ignore one short contig and edit nothing else. Search GenBank again from the details window with network back: reference saved, `poor_blast_ref` good, notes free of `[ref]`, the ignore choice kept, sample in "Searched GenBank again".
- [ ] **Run 2, no hit after changing BLAST options.** First run with a `taxids` restriction to a clade the database lacks: no hit, Success with note. Fix the option (saving sets Ready to run; set the State back to Success, as the design's open point 7 describes), queue, run: hit found. Then queue again with unchanged options and run: the search is submitted again (not cached), result the same. In the same project, confirm a sample that was not queued shows its tasks cached on that run.
- [ ] **Run 3, fragmented sample, joining on.** SCAFFJOIN-like sample whose first run had no reference (taxid trick): Success, not joined, join note. Search again: joined scaffold, join note, listed under "Joined into a scaffold" and "Searched GenBank again". Then build a scaffold by hand in the app, search again from the toolbar: the confirm names the scaffold; after the run a new pipeline scaffold replaced it.
- [ ] **Run 4, user-assembly project.** One single-contig and one fragmented sample, in a project with reads and in a no-reads copy: same checks as runs 1 and 3; nothing re-circularized or re-searched for mitogenome contigs.
- [ ] **Run 5, picked multi-method sample.** Search again: new BLAST results published under the picked method's folder, reference saved, pick and kept method unchanged, the sample still locks and its Annotate row is as before.
- [ ] **Run 6, killed run.** Queue two samples, start Update, stop the run from the app while `blast_genbank` is running: after the run both are Failed, queued again (flag 1), with the interrupted note, and in the run report; the next Update searches them without assembling. Repeat with `kill -9` on the Nextflow process: the samples stay In progress with flag 2, the details window shows the interrupted message, and the next Update searches them without assembling.
- [ ] **Step 7:** stop every process started; write `E2E.md` (one section per run, pass or fail with evidence, and anything that surprised). Report. Stop for owner review; commit only if asked.
