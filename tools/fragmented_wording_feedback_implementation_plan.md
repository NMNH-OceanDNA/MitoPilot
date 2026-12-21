# Fragmented and Multi-path Assemblies (state rule, tags, filter, notes): Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make fragmented and multi-path assemblies honest and readable in the Assemble module: Success unless nothing assembled, visible tags, a table filter, and plain-language notes.

**Architecture:** One pure helper classifies every sample from its non-ignored paths and contigs in `assemblies`; tags and the filter both read it, nothing is stored. State flips in the app and the pipeline's join-failure write are removed. Note text is rewritten where it is produced (two workflow files, one R helper, the join note composer), and a vocabulary pass covers the remaining user text.

**Tech Stack:** R (Shiny, reactable, DBI/RSQLite, dplyr, testthat), Nextflow/Groovy.

**Spec:** `tools/fragmented_wording_feedback_design.md`. Background and file references: `dev/fragmented_ux/UX_AUDIT.md` (finding ids F01...), `dev/fragmented_ux/MODAL_MAP.md`.

**Start condition:** the multi-method Annotate build (`tools/annotate_multi_method_compare_implementation_plan.md`) is finished; both edit `R/app_assemble.R` and `R/app_assemble_utils.R`. Line numbers below are from 2026-12-20 and will have moved: find by the quoted text.

## Global Constraints

- Branch `assembly-auto-mode`. Never push. Never commit unless the owner asks.
- No Claude attribution anywhere. No non-ASCII characters in code. Minimal comments.
- No schema change. Tag and filter category are computed, not stored.
- DB columns, file names, and code identifiers keep their names; only user-visible text changes.
- Terminology (owner, 2026-12-20): "contig" = any assembled sequence; "path" = an alternative assembly of the same sample; "scaffold" = ONLY the result of joining a sample's fragmented contigs. Never "piece", "fragment" (the adjective "fragmented" is allowed), "Path 0", "consensus" (for a join), "rc", "unit" in user text. No em dashes.
- Applies to user-assembly projects as well.
- The classification is one grouped query for the whole table, never a per-sample loop.
- Tests: `Rscript -e 'devtools::test(filter = "<name>")'`; full suite before each stop, expected FAIL 0 WARN 5.
- Scratch records and screenshots: `dev/fragmented_ux/` (gitignored). Scratch projects: copies under `~/MitoPilot_scratch/fragmented/`.
- Subagents: Sonnet or Opus.

## Review Focus

1. A sample whose every contig is below the minimum assembly length: pipeline marks it Failed with contigs present. It must stay Failed, show under "Other", and get no tag (Task 1, Task 3 tests).
2. User ignores every contig of a sample: no error, sample reads as "Other", no tag, state unchanged (Task 1 test).
3. Sample with a scaffold where the user then un-ignores a source contig or deletes the join: tags and filter follow at once, state untouched (Task 1, Task 3 tests).
4. Existing projects carrying the OLD note strings and old join notes: nothing in the app may depend on matching the new strings only (Task 4 test with old strings in the DB).
5. A 550-sample project: classification adds no visible delay to table load (Task 2 timing check).

---

### Task 1: Classification helper

**Files:** Create `R/assemble_shape.R`. Test: `tests/testthat/test-assemble-shape.R`.

**Interfaces:**
- Produces: `assemble_shape(con, ids = NULL) -> data.frame`, one row per sample in `assemble` (or per id): `ID`, `n_paths` (non-ignored paths with `path > 0`, or the joined path alone when a non-ignored `path = 0` exists), `max_contigs` (largest non-ignored contig count in one such path), `per_path` (text, `"Path 1: 3 contigs; Path 2: 1 contig"`), `joined_from` (number of contigs that went into the scaffold, `NA` when there is none), `shape` (one of `"single"`, `"fragmented"`, `"multi_path"`, `"both"`, `"other"`).
  - `"single"`: one path, one contig (includes a scaffold).
  - `"fragmented"`: one path, more than one contig.
  - `"multi_path"`: more than one path, each one contig.
  - `"both"`: more than one path and at least one with more than one contig.
  - `"other"`: no non-ignored contig, `assemble_switch` not 2, or unpicked multi-method (`auto_unpicked()`).
- Produces: `assemble_shape_tags(shape_row) -> character` html for the tags, and `assemble_shape_classes(shape) -> character` giving the filter classes: `"single"` -> `mp-shape-single`; `"fragmented"` -> `mp-shape-fragmented`; `"multi_path"` -> `mp-shape-multipath`; `"both"` -> both of the last two; `"other"` -> `mp-shape-other`.
- Tag text: `"<n> contigs"`, `"<n> paths"`, `"fragmented"` (title = `per_path`), `"scaffold of <n> contigs"`.

- [ ] **Step 1: failing tests** on small in-memory DBs (`assemble`, `assemblies` with `ID, path, scaffold, ignore`, plus what the joined count needs): one path one contig -> `single`, no tags; one path three contigs -> `fragmented`, tag `"3 contigs"`; two paths one contig each -> `multi_path`, tag `"2 paths"`; two paths (2 and 1 contigs) -> `both`, tags `"2 paths"` and `"fragmented"` with title `"Path 1: 2 contigs; Path 2: 1 contig"`; three contigs with two ignored -> `single`; all ignored -> `other`; state 3 with contigs -> `other`; scaffold from three contigs -> `single`, `joined_from == 3`, tag `"scaffold of 3 contigs"`; scaffold plus one source contig un-ignored -> not `single`; unpicked multi-method -> `other`; DB without the multi-method columns runs.
- [ ] **Step 2:** run, expect "could not find function".
- [ ] **Step 3:** implement with one grouped query over `assemblies` joined to `assemble`. How "joined from" is counted (junction records, or source contigs of the joined path) is the builder's call; state it in the report.
- [ ] **Step 4:** pass. Full suite. Stop for review.

### Task 2: Tags and filter in the Assemble table

**Files:** Modify `R/app_assemble_utils.R` (`fetch_assemble_data`), `R/app_assemble.R` (filter row, `rowClass`, column def, visible-row logic), `inst/app/www/custom.css` (tag tones only if no existing class fits). Test: `tests/testthat/test-assemble-shape.R`, click script under `dev/fragmented_ux/`.

**Interfaces:**
- Consumes: Task 1 functions.
- Produces: `fetch_assemble_data()` rows carry `shape` and `shape_tags`; constant `ASSEMBLE_SHAPE_CHOICES <- c("Single contig or scaffold" = "single", "Fragmented" = "fragmented", "Multiple paths" = "multipath", "Other" = "other")`; picker input `shape_filter`, label "Assembly:".

- [ ] **Step 1:** failing test: `fetch_assemble_data` on a fixture returns `shape` for every row and tag html only for the non-single ones.
- [ ] **Step 2:** join `assemble_shape()` into `fetch_assemble_data()`.
- [ ] **Step 3: tags.** Show the tags in a column of the default-visible set, beside the length. Amber tone for `contigs`, `paths`, `fragmented`; neutral grey for `joined from`. Reuse existing tag/pill classes. The tags must also refresh after an ignore toggle, join, or join delete in the details window (the table already refreshes there; confirm the new columns come with it).
- [ ] **Step 4: filter.** Copy the Lock/State picker pattern exactly (`ASSEMBLE_LOCK_CHOICES`, `lock_filter_rv`, the scoped CSS rule block, the `visible` computations used by select-all, counts, and downloads). A row is hidden only when none of its shape classes is selected.
- [ ] **Step 5: click script** on a copy of the docs project that holds SCAFFJOIN, MULTISCAFF, and SRR21844202 (`dev/docs_shots` records where it lives): tags on the three rows; untick all but "Single contig or scaffold" and those three disappear; tick only "Fragmented" and "Multiple paths" and only they remain; ignore two of SCAFFJOIN's contigs and it moves to single. Screenshots to `dev/fragmented_ux/shots/`.
- [ ] **Step 6: timing.** On the 550-sample harness (`dev/perf550`), table load time before and after within noise; record both numbers.
- [ ] **Step 7:** full suite. Stop for review.

### Task 3: State rule

**Files:** Modify `R/app_assemble_coverage_details.R` (the two writes of `assemble_switch = 3L` near "State is now Failed", and the join-delete path that sets Failed), `inst/nextflow/modules/scaffold_join_workflow.nf` (`params.sqlWriteJoinFailed`), `R/backwards_compatibility.R`, `NEWS.md`. Test: `tests/testthat/test-assemble-state-rule.R`, `tests/testthat/test-scaffold_join.R`.

- [ ] **Step 1: failing tests:** text check that `scaffold_join_workflow.nf` has no statement setting `assemble_switch = 3`; a failed pipeline join leaves the state at 2 and writes its reason to `join_notes`; unit test of the extracted ignore-toggle state logic (extract the decision into a small pure function if it is inline) showing that ignoring one of three contigs, ignoring down to one, un-ignoring, and deleting a join all leave `assemble_switch` as it was.
- [ ] **Step 2:** implement. Toasts that said "State is now Failed" are removed, not reworded.
- [ ] **Step 3: existing projects.** Look for a reliable signature of an app-made demotion (state 3 with a non-ignored contig at or above the set's minimum assembly length, and notes that are not a pipeline error). If one exists, add an idempotent relabel to `backwards_compatibility()` with tests on both sides (app-demoted relabelled; "All scaffolds below min assembly length" and a hand-set Failed with an error note left alone). If none is reliable, relabel nothing and write one NEWS line telling users to set the state by hand. Report which.
- [ ] **Step 4:** full suite. Stop for review.

### Task 4: Assembly notes wording

**Files:** Modify `inst/nextflow/modules/assemble_workflow.nf` (~507-516), `inst/nextflow/modules/coverage_userAsmb_workflow.nf` (~176-181), `R/auto_assembly.R` (`auto_block_note`), plus every reader of the old strings. Test: `tests/testthat/test-assemble-notes.R`, existing tests that quote the strings.

**Exact text:**
- one path, n contigs, more than one passing the minimum length: `Assembly is in <n> contigs.`
- one path, n contigs, exactly one passing: `Assembly is in <n> contigs; only 1 is long enough to keep.`
- more than one path, each one contig: `Assembler found <n> alternative versions of the genome (paths). Review and keep one.`
- more than one path and some path in several contigs: `Assembler found <n> alternative versions of the genome (paths), some in several contigs. Review and keep one.`

- [ ] **Step 1:** `grep -rn "disconnected contigs\|Unable to resolve single assembly" R inst tests vignettes` and list every hit in the report as writer, reader, test, or doc.
- [ ] **Step 2: failing tests:** `auto_block_note()` returns the four strings for the four shapes; text checks that both workflow files contain the new strings and none of the old; for every reader found in Step 1, a test that it behaves the same on a row holding the OLD string and on a row holding the NEW one.
- [ ] **Step 3:** implement. Readers must not key on note text where a count from `assemblies` can answer; where they must, accept both old and new.
- [ ] **Step 4:** `nextflow -preview` builds; full suite. Stop for review.

### Task 5: Plain join notes

**Files:** Modify `R/scaffold_join.R` (junction messages ~1060-1110 and later, `compose_join_note` ~2226, `join_declined_note` ~213, `unsized_join_note` ~1735, "Single scaffold; no junctions." ~2202), `inst/nextflow/modules/scaffold_join_workflow.nf` (success write). Test: `tests/testthat/test-scaffold_join.R`, `tests/testthat/test-userasmb-scaffold-join.R`. Record: `dev/fragmented_ux/JOIN_NOTE_WORDING.md`.

- [ ] **Step 1: outcome list, then STOP for owner sign-off.** Enumerate every sentence the join code can emit (each junction type, the declined reasons, the unsized case, the summary line, the "gappy" qualifier, pipeline-only messages). For each: when it fires, today's text, proposed text. Style: full sentences, "contig", "reversed" not "rc", "between contigs 1 and 2" not "1|2", "the first contig's bases were kept" not "A's bases", no capitals for emphasis, no "(s)", numbers with thousands separators, "about" for estimates, and for anything the user should check, end with what to look at. Model:

```
Joined 3 contigs in this order: 1 (reversed), 2, 3.
Between contigs 1 and 2: 54 bp overlap (98% match), merged.
Between contigs 2 and 3: no overlap; gap of about 1,310 bp filled with Ns.
```

  Write the table to `JOIN_NOTE_WORDING.md` and report NEEDS_CONTEXT so the controller can put it to the owner. Do not build before the wording is approved.
- [ ] **Step 2: failing tests** for each approved sentence (one per outcome, asserting the exact text), and one that a successful pipeline join writes the same note the app would.
- [ ] **Step 3:** implement. Keep the structured facts (junction type, lengths, identity) where they are stored today; only the sentence changes. The junction CSV is unchanged.
- [ ] **Step 4:** anything that parses join notes (grep `join_notes` in `R/`) still works on old-format notes; test with one stored old note.
- [ ] **Step 5:** full suite. Stop for review.

### Task 6: Terminology pass, whole app

**Files:** every user-visible string in `R/app_*.R`, `R/constants.R` (`MP_COL_NAMES`, `MP_COL_TIPS`), `R/help_utils.R`, `R/scaffold_join.R` and `R/auto_*.R` (messages only), `R/run_reports.R`, `inst/nextflow/modules/*.nf` (notes written to the DB only), `inst/tool_help/` is exempt (third-party text). Test: `tests/testthat/test-terminology.R`. Record: `dev/fragmented_ux/TERMS_CHANGES.md`.

- [ ] **Step 1: change list.** From `UX_AUDIT.md` section C plus a scan of string literals for `caffold`, `Path 0`, `onsensus`, `piece`, `fragment`, `(rc)`, `reverse-comp`, `unit`. Classify each hit: user text (change), or identifier, DB column, file name, exported-file column, comment (leave). Decide each "scaffold" hit by meaning: an assembled sequence -> "contig"; the joined result -> "scaffold"; an alternative assembly -> "path". Write the list, with old and new text, to `TERMS_CHANGES.md`.
- [ ] **Step 2: failing test.** Scan the string literals of the files above (`utils::getParseData`) and fail on: any of `piece`, `Path 0`, `(rc)`, `reverse-comp`; and any `scaffold` literal not on an allow-list kept in the test (DB column and identifier names, file-name patterns, and the approved scaffold-means-joined-result strings). The allow-list is the reviewable record of every place "scaffold" survives.
- [ ] **Step 3: apply.** Fixed renames: column header "# Scaffolds" -> "# Contigs"; column header "Scaffold" -> "Contig"; "Scaffold Join Notes" -> "Scaffold notes"; "Build joined assembly (Path 0)" -> "Build scaffold"; "Delete consensus (Path 0)" -> "Delete scaffold"; "reverse-comp" -> "reversed"; option label "Automatically join multi-scaffold assemblies (Path 0)" -> "Automatically join contigs into a scaffold"; heading "Join scaffolds into one assembly" -> "Join contigs into a scaffold". Path # tooltip: "0 = scaffold built in MitoPilot by joining contigs". Lock toast and similar counts say "contigs" (for example "3 contigs will be annotated").
- [ ] **Step 4: not changed.** Database schema, code identifiers, Nextflow channel names. Outputs are handled in Task 6b.
- [ ] **Step 5:** full suite (tests quoting old labels are updated, not deleted). Stop for review.

### Task 6b: Rename outputs (sequence IDs, file columns, file names)

**Files:** `R/app_export_utils.R` (`export_seqid`), `R/export.R` and `R/app_export.R` (written tables, summary CSV), table download handlers in `R/app_assemble.R` / `R/app_annotate.R` / `R/app_export.R`, `R/scaffold_join.R` and `inst/nextflow/modules/scaffold_join*.nf` (mappings file), every reader of those outputs. Test: `tests/testthat/test-output-names.R`, existing export tests. Record: `dev/fragmented_ux/OUTPUT_RENAMES.md`.

**Interfaces:**
- Produces: `export_seqid(ID, path, scaffold, n_units)` returns `<ID>_p<path>_c<scaffold>` when `n_units > 1` (argument names unchanged).
- Produces: `mp_output_names(df) -> df`, the one place that renames columns for a written file: `scaffold` -> `contig`, `scaffolds` -> `contigs`, plus any other header found in Step 1. Applied at every write of a user-facing table.
- Produces: `mp_input_names(df) -> df`, the inverse, applied wherever MitoPilot reads such a file back, so old and new headers both load.
- Produces: `<ID>_contig_mappings.csv` written in place of `<ID>_scaffold_mappings.csv`; readers go through one helper that returns the new name if it exists, else the old.

- [ ] **Step 1: inventory.** List every user-facing file MitoPilot writes (downloads, export folder contents, summary CSV, run-report attachments, the join's CSVs) with its column names and file name, and every place one is read back. Mark each header and name: rename, keep (with reason), or third-party. Write to `OUTPUT_RENAMES.md`. `<ID>_scaffold_junctions.csv` keeps its name. Third-party outputs untouched.
- [ ] **Step 2: failing tests:** `export_seqid("S", 1, 2, 3) == "S_p1_c2"` and single-sequence samples still get the bare ID; a downloaded Assemble table and the export summary CSV have `contig` / `contigs` headers and no `scaffold`; a file with old headers and one with new headers both load through `mp_input_names`; the mappings reader finds an old-named file in a fixture project and a new-named one, preferring the new.
- [ ] **Step 3:** implement. Anything that stores or matches sequence IDs (the `export` table, outlier review keys, alignment report, GenBank/tbl writers, tests with `_s` in expected output) is updated or shown not to depend on the pattern; list each in the report.
- [ ] **Step 4: existing project check.** On a copy of a project that was exported before this change: export again to a scratch folder, diff against the old export, and confirm the only differences are the `_s` -> `_c` IDs and the renamed headers and file. Record the diff summary.
- [ ] **Step 5:** NEWS line: sequence IDs of multi-sequence samples now end `_c<n>`; previously exported records keep `_s<n>`. Full suite. Stop for review.

### Task 7: Run reports

**Files:** Modify `R/run_reports.R`, `R/app_run_reports.R`. Test: `tests/testthat/test-run-reports.R`.

- [ ] **Step 1: failing tests:** a run in which two samples were joined produces a "Joined" section listing each ID with the first line of its join note; a run with none has no such section; a sample whose join could not be completed is listed with its reason, read from `join_notes` (today the report reads the wrong notes column, F05).
- [ ] **Step 2:** implement in the existing section style.
- [ ] **Step 3:** full suite. Stop for review.

### Task 8: Docs, help, final check

**Files:** `vignettes/` (Difficult-Assemblies: "Trim to consensus" passage; Your-Own-Assemblies: join notes column passage; vocabulary in text), `R/help_utils.R` (help for the tags and the new filter), `NEWS.md`, `dev/fragmented_ux/E2E.md`.

- [ ] **Step 1: documentation terminology review.** Fix the two stale passages against what the code does now. Then go through every vignette, the README, and the roxygen help of exported functions users call, and apply the three definitions (contig, path, scaffold) sentence by sentence, by meaning, not by search-and-replace. Add a short "Terms" box to the Assemble vignette defining the three words. Do not re-shoot screenshots; list in `E2E.md` each figure that now shows an old label, with the label. Run `devtools::document()` if roxygen text changed and include the regenerated `man/` files.
- [ ] **Step 2:** help text for the "Assembly:" filter and a tooltip per tag.
- [ ] **Step 3: click-through** on the docs project copy: tags and filter; ignore a contig (state stays Success, no "Failed" toast); build a scaffold and read its note; delete it; open a user-assembly project and confirm tags, filter, and notes there; open a run report with a join in it. Screenshots to `dev/fragmented_ux/shots/`.
- [ ] **Step 4:** NEWS entry under the development heading. Full suite FAIL 0. Report. Stop for owner review; commit only if asked.
