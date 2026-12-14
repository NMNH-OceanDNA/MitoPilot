# Auto Assembly Engine Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A sample set to "Auto" runs several assembly option sets in parallel in one Nextflow run, carries every candidate through depth and GenBank search, and lets the user pick one.

**Architecture:** Candidates ride as paths of one sample. Each member set of an Auto set owns a path-number block (member block 2 gives paths 201, 202). A fan-out lane in the assemble workflow runs one assembly job per member, merges the usable results per sample, and hands the merged item to the unchanged later steps. The pick (app side, R) deletes the other candidates' records and points the sample at the picked member set.

**Tech Stack:** R (Shiny, DBI/RSQLite, testthat), Nextflow DSL2 with nf-sqldb, SQLite.

**Spec:** `tools/auto_assembly_engine_design.md`. Reviewer notes: `dev/auto_engine/builder_check_2.md`.

## Global Constraints

- Branch `assembly-auto-mode` (off `main`). Never push. Commit only when the owner asks; no Claude attribution in commits.
- ASCII only in code. Minimal comments. Laziest working solution.
- Ordinary (non-Auto) samples: records and published files identical to a run without this feature. Path offset is 0 for them.
- No mixing of methods: after a pick the sample's records hold one candidate only.
- The ignore flag is never used to hide candidates.
- Database writes during a run are driver-side (nf-sqldb or JDBC). No R on the launch host.
- Supported Nextflow: 24.10.x to 25.10.x.
- Block size 100. Path = block * 100 + n. A member's `max_paths` must be <= 99. Path 0 stays "joined result".
- Auto members: at least two; no MapToRef; no Auto set as a member. Short-read, non-user-assembly projects only.
- New project schema must be reported by `schema_gaps()` when missing.
- Tests: `devtools::test()` must stay at FAIL 0 (baseline on this branch: FAIL 0, WARN 5, SKIP 101, PASS 5222).

## Names fixed by this plan

- `assemble_opts.assembler = "Auto"`; new column `assemble_opts.auto_members` TEXT, format `"<block>=<set>;<block>=<set>"`, e.g. `"1=default;2=MitoFinder_default"`. Blocks are never renumbered or reused within a set; a removed member's block is retired by keeping the highest block ever used in new column `assemble_opts.auto_next_block` INTEGER.
- New columns on `assemble`: `auto_set` TEXT (the Auto set the sample belongs to, kept after a pick), `auto_pick` TEXT (picked member set, NULL until picked).
- New table `auto_candidates (ID TEXT, assemble_opts TEXT, block INTEGER, status TEXT, notes TEXT, time_stamp INTEGER, PRIMARY KEY (ID, assemble_opts))`; `status` is `"ok"` or `"failed"`.
- Sample state before a pick: `assemble.assemble_opts` = Auto set name, `auto_set` = same, `auto_pick` NULL. After a pick: `assemble_opts` = member set, `auto_set` unchanged, `auto_pick` = member set.
- New R file `R/auto_assembly.R`; new test file `tests/testthat/test-auto-assembly.R`; pipeline text tests in `tests/testthat/test-auto-pipeline-nf.R` (same style as `test-mitoz-pipeline-nf.R`).

## Review Focus

- A member job that crashes outright (no output at all): the sample must still finish with the other candidates, and must not wait for the end of the whole run.
- All members fail: sample ends at state 3 with one note, written once.
- A member folder that already holds files from an earlier plain run of that set (`<ID>_assembly_1.fasta`): pick, lock check, and join redo must use the block's files only.
- A project from 1.6.1 or from step 1 opened without updating: "needs updating" shown; after update, ordinary samples save, start, and run.
- An Auto set edited while one of its samples is locked, including a picked sample that now points at a member set: edit refused.

---

### Task 0: Proof spike (throwaway)

Not product code. Work under `dev/auto_engine/spike/` (git-ignored via `.git/info/exclude`; add the line). Use scratch copies of real projects; see memory notes "multi-scaffold test data" and "app E2E harness gotchas". Image: `mitopilot:mitoz-dev`.

- [ ] **Step 1:** Take a finished two-method scratch project. By hand, rename one sample's result to path 201 (file `<ID>_assembly_201.fasta`, headers `>ID.201.1`) and feed it through depth, GenBank search, and reference fetch with a hacked local copy of the workflow. Record whether every step and the app's assembly table, details window, annotation (WF2), and export accept path 201.
- [ ] **Step 2:** Feed the depth workflow two items with the same sample ID from two different set folders. Confirm both get depth rows and `cov_files` groups them.
- [ ] **Step 3:** On a sample whose records hold one block only (others deleted by hand), queue a join redo. Record what `redo_join_status` (R/scaffold_join.R:1765), the tools gate (R/app_assemble_coverage_details.R:76-79), and scaffold_join_workflow.nf:215-226 do, including with a stale `<ID>_assembly_1.fasta` in the folder.
- [ ] **Step 4:** Run a two-member fan-out twice with `-resume`, changing one member's options between runs. Confirm the unchanged member's assembly task is cached.
- [ ] **Step 5:** Write findings to `dev/auto_engine/SPIKE.md`: pass or fail per item, with evidence. Any fail is reported to the owner before Task 1; the plan is then amended.

### Task 1: Schema, update path, and member helpers

**Files:**
- Create: `R/auto_assembly.R`, `tests/testthat/test-auto-assembly.R`
- Modify: `R/init_db.R` (new columns and table for new projects), `R/backwards_compatibility.R` (add columns and table near the MitoZ block at ~1492; extend `schema_gaps()` near ~212)

**Interfaces (produces):**
- `auto_members_parse(x)` -> data.frame(block = integer, set = character); `""`/NA gives zero rows.
- `auto_members_format(df)` -> string.
- `auto_members_set(old, sets, next_block)` -> list(members = string, next_block = integer). Keeps existing blocks for sets still present, assigns `next_block`, `next_block + 1`, ... to new ones, never reuses.
- `auto_member_errors(con, sets)` -> character vector of human messages; empty when valid (rules: >= 2 members, each exists, none is MapToRef or Auto, `max_paths` <= 99 or NULL treated as needing 99 cap message, MitoZ member has a clade).

- [ ] **Step 1: Failing tests** in `test-auto-assembly.R`:
  - `auto_members_parse("1=a;3=b")` gives blocks `c(1L, 3L)`, sets `c("a", "b")`; round-trips through `auto_members_format`.
  - `auto_members_set("1=a;2=b", c("b", "c"), 3L)` gives members `"2=b;3=c"`, `next_block` 4 (block 1 retired, not reused).
  - `auto_member_errors` flags: one member; a MapToRef member; an Auto member; unknown set; `max_paths` 150.
  - A database built by `init_db` code has `assemble_opts.auto_members`, `assemble_opts.auto_next_block`, `assemble.auto_set`, `assemble.auto_pick`, and table `auto_candidates`.
  - A database without them is reported by `schema_gaps()`; after `backwards_compatibility()` it is not, and existing rows are untouched.
- [ ] **Step 2:** Run `devtools::test(filter = "auto-assembly")`; expect failures.
- [ ] **Step 3:** Implement the helpers, the init columns/table, the update, and the `schema_gaps()` check.
- [ ] **Step 4:** Run the filter again, then the full suite; expect FAIL 0.

### Task 2: Path-number offset in the assemblers

**Files:**
- Modify: `inst/nextflow/modules/assemble.nf` (GetOrganelle `{#}` naming, MitoFinder `.1.`/`{#}` naming, MitoZ call), `R/assemble_mitoz.R` (~98-99), `man/mitoz_assemble.Rd` (via `devtools::document()`)
- Test: `tests/testthat/test-assemble-mitoz.R`, `tests/testthat/test-auto-pipeline-nf.R`

**Interfaces (produces):**
- Process `assemble` reads `opts.path_offset` (integer, default 0 when absent) from its existing options map; files are `<id>_assembly_<offset + n>.fasta`, headers `><id>.<offset + n>.<scaffold>`. Empty result stays `<id>_assembly_0.fasta`.
- `mitoz_assemble(..., path_offset = 0L)`.

Note for the implementer: carry the offset inside the existing `opts` map, not as a new process input, and leave it out of the map entirely for ordinary samples, so the task hash of ordinary samples does not change (their resume cache survives the upgrade).

- [ ] **Step 1: Failing tests:** `mitoz_assemble` with `path_offset = 200L` on the existing stub writes `<id>_assembly_201.fasta` with header `>id.201.1`; with default it writes path 1 as before. Text test: `assemble.nf` contains no hard-coded `.1.` naming outside the offset expression.
- [ ] **Step 2:** Run; expect failures.
- [ ] **Step 3:** Implement in the three shell branches and the R function.
- [ ] **Step 4:** Run tests; full suite FAIL 0.

### Task 3: Fan-out lane, merge, and candidate writes in the pipeline

**Files:**
- Modify: `inst/nextflow/modules/assemble_workflow.nf`, `inst/nextflow/modules/coverage.nf`, `inst/nextflow/modules/coverage_workflow.nf`, `inst/nextflow/main.nf` only if the cov wiring needs it
- Test: `tests/testthat/test-auto-pipeline-nf.R` (text assertions), plus a stub-assembler pipeline run recorded in `dev/auto_engine/E2E.md` (pattern: step 1's `dev/mitoz/E2E.md`)

**Interfaces (consumes):** `auto_members` format, `auto_candidates` table, `opts.path_offset` (Tasks 1, 2).

**Behaviour to build:**
- `sqlRead` keeps returning Auto samples (their per-sample lookups: minimum length, run_blast, join toggle come from the Auto row). The `opts` channel that feeds the ordinary `.cross()` drops rows where assembler is `"Auto"`.
- New query: Auto samples joined to each member's option row (expand `auto_members` driver-side in Groovy from a query of the Auto rows plus a query of all option rows). One item per (sample, member) with `path_offset = block * 100` in the options map.
- Three aliased processes: `include { assemble as assemble_auto_GetOrganelle; assemble as assemble_auto_MitoFinder; assemble as assemble_auto_MitoZ }`, fed by branching on the member's assembler.
- Every assembler branch leaves `<id>_assembly_0.fasta` on failure where it can (MitoZ already does), so a failed member still emits.
- Per member, driver-side: apply that member's `max_paths`/`max_scaffolds`; classify ok/failed with a note; upsert one `auto_candidates` row (`INSERT ... ON CONFLICT(ID, assemble_opts) DO UPDATE`). No write to `assemble` here.
- Merge per sample with `groupTuple` keyed by a `groupKey(id, n_members)`. Build one item shaped like an ordinary `assemble_out[0]` item: all usable fasta files, `opts_id` = Auto set name, assembler `"Auto"`, limits `Integer.MAX_VALUE`. If no member is usable, emit the `assembly_0` shape so the existing "failed assembly" write fires once. Mix into the stream after the `assemble()` call.
- The existing pass-branch note "Unable to resolve single assembly from reads" is not written for Auto items (note stays empty).
- Stale `auto_candidates` rows for the sample: `DELETE FROM auto_candidates WHERE ID = ? AND time_stamp != ?`, same pattern as `sqlDeleteAssemblies`.
- Depth: `ASSEMBLE.out.cov` carries, for Auto samples, one item per usable member (not the merged item) with the trimmed read pair and assembler label `"AutoFull"`; `coverage.nf` gets a branch for that label that calls `MitoPilot::coverage(assembly, R1, R2, 'NA', ...)` on the pair directly. Published depth files land in the member's folder.
- `ASSEMBLE.out.blast` carries the merged item. `join_eligible` already excludes multi-path samples.

**Amendments after the Task 0 proof (dev/auto_engine/SPIKE.md):**
- Too few reads: the existing "insufficient depth" write crosses the options channel that now drops Auto rows. Auto samples below the read minimum need their own once-per-sample write (same state and note as ordinary samples), or they sit at state 1 silently.
- GenBank search after a member edit: the proof saw `cache 'lenient'` on `blast_genbank` reuse old hits for an edited member's new, same-length sequence. An edited member must be searched again. Make the search input change when the member's assembly changes (for example pass the member task's work-folder file, not a published path), and prove it in Step 3 by editing one member and checking its hits are rewritten while the run resumes.


- [ ] **Step 1: Failing text tests:** workflow file names the three aliases; contains the `auto_candidates` upsert and stale delete; coverage has the `AutoFull` branch; the ordinary `.cross()` input excludes `"Auto"`.
- [ ] **Step 2:** Implement.
- [ ] **Step 3:** Stub run in `mitopilot:mitoz-dev` (rebuild first; delete stale tarballs, see memory "docker tarball glob gotcha") on a scratch project with one ordinary sample and two Auto samples (GetOrganelle + MitoFinder members). Expected: exit 0; ordinary sample's rows and files identical to a baseline run on `2ca519b5`; each Auto sample has paths in two blocks in `assemblies`, depth filled, GenBank hits filled, two `auto_candidates` rows, state 2.
- [ ] **Step 4:** Failure runs: one member forced to fail (sample still state 2, one candidate `failed`); both fail (state 3, one note); one member process killed (sample finishes without waiting for the run to end).
- [ ] **Step 5:** Full suite FAIL 0.

### Task 4: Options window and guards

**Files:**
- Modify: `R/app_assemble.R` (assembler dropdown and set editor around 686-770, 899-1150, save path ~1110), `R/app_assemble_utils.R` (`assemble_opts_modal`), `R/app_run_pipline.R` (`mitoz_blocked` at 73 and its four call sites)
- Test: `tests/testthat/test-auto-assembly.R`

**Interfaces (produces):**
- `auto_samples_using(con, set)` -> IDs of samples where `assemble_opts == set`, or `auto_set` names an Auto set whose members include `set`, or `auto_set == set`.
- Saving an Auto set writes `auto_members`/`auto_next_block` through `auto_members_set`; assigning it to samples sets `assemble_opts` and `auto_set` to the Auto set name, clears `auto_pick`, sets `assemble_switch = 1`.

**Behaviour:**
- "Auto" in the assembler dropdown. Editor: one row per assembler (GetOrganelle, MitoFinder, MitoZ), each a dropdown of that assembler's sets plus "skip", and "add another". Defaults: the two default sets; MitoZ on "skip". Minimum assembly length field shown; other assembler fields hidden.
- Save refused with `auto_member_errors` messages.
- Editing any set: the existing "indirect samples" marking and locked-sample refusal use `auto_samples_using`. A marked Auto sample is pointed back at its Auto set and its pick cleared.
- Assigning an ordinary set to an Auto sample clears `auto_set` and `auto_pick`.
- Launch guard: the MitoZ animal-group check covers members of Auto sets in use.

- [ ] **Step 1: Failing tests** for `auto_samples_using` (direct, unpicked Auto, picked Auto), for the rerun reset (pointer back, pick cleared, switch 1), and for edit refusal when a picked, locked sample's Auto set contains the edited member.
- [ ] **Step 2:** Implement; run tests.
- [ ] **Step 3:** In the real app on a scratch project: create an Auto set, assign, edit a member, confirm marking and refusal. Record in `dev/auto_engine/E2E.md`.

### Task 5: Status, pick, and lock guard

**Files:**
- Modify: `R/auto_assembly.R`, `R/app_assemble.R`, `R/app_assemble_utils.R` (`fetch_assemble_data` 7-130, `assemble_lock_begin` 1010)
- Test: `tests/testthat/test-auto-assembly.R`

**Interfaces (produces):**
- `auto_candidates_summary(con, id)` -> data.frame, one row per member of the sample's Auto set: `set`, `assembler`, `status` (`"ok"`, `"failed"`, `"no result"` when no row), `pieces`, `lengths`, `topology`, `mean_depth`, `relative`, `pident`, `notes`.
- `auto_pick_candidate(con, dir_out, id, set)` -> invisible TRUE. In one transaction: delete rows of other blocks (`path > 0 AND path / 100 != block`) for the sample from every table with a `path` column (`assemblies`, `assembly_blast`, `annotate`, and any of `blast_ref_candidates`, `scaffold_mappings`, `scaffold_junctions` that have one); `refresh_assemble_summary(con, id)`; set `assemble_opts = set`, `auto_pick = set`. Then copy `blast_genbank_*`, `blast_db_VERSION.txt`, and the `blast_ref_<acc>` folders for the sample's reference candidates from `out/<ID>/assemble/<Auto set>/` to `out/<ID>/assemble/<set>/`. Errors if the candidate is not `"ok"` or the sample is locked.
- `auto_unpicked(con, ids)` -> IDs with `auto_set` set and `auto_pick` NULL.

**Behaviour:**
- Assembly table: an unpicked, finished Auto sample shows "Auto: n results, pick one"; its details, output, and reference buttons are replaced by "Compare and pick".
- "Compare and pick" window: the summary table with "Use this" on `"ok"` rows.
- Changing the pick: button on a picked sample; warns that edits are lost; resets the sample to its Auto set with `assemble_switch = 1` (it reruns, then is picked again).
- Lock refused for `auto_unpicked` samples, with a plain message. Unpicked Auto samples are not offered to annotation (no annotate rows usable: confirm against how Task 3 seeds them; if rows exist, WF2 admission must exclude samples with `auto_set` set and `auto_pick` NULL).

**Amendments after the Task 0 proof (dev/auto_engine/SPIKE.md):**
- Pick delete list: do not name tables. Delete from every table that has both an `ID` and a `path` column (read the schema at run time). `scaffold_mappings` and `scaffold_junctions` have no `path` column.
- Pick summary: `refresh_assemble_summary()` only rewrites length and scaffolds. `auto_pick_candidate()` must also set `assemble.paths`, `topology`, and `assemble_notes` from the picked candidate (the proof saw paths stay 2 and the note stay "Unable to resolve single assembly from reads").
- Details window: two actions there write `assemble_lock = 1` directly (Path 0 persist ~1638 and multi-path trim/consensus ~2464 in `R/app_assemble_coverage_details.R`). Do not rely on `assemble_lock_begin` alone: the details window must refuse to open for an `auto_unpicked` sample (one guard at its entry point), besides the button being replaced.
- Join redo (replaces the open wording in Step 3): in `inst/nextflow/modules/scaffold_join_workflow.nf` (~215-226) both the assembly glob and the coverage glob must be limited to the sample's current non-zero path numbers in `assemblies`, carried in the redo query (the pipeline cannot know the block otherwise). The proof showed that a stale `<ID>_assembly_1.fasta` is otherwise joined silently and the real 201 rows get ignored. Ordinary samples must behave as before. Text test plus the fixture test.


- [ ] **Step 1: Failing tests** on a fixture database with two blocks: summary rows; pick deletes block 2 everywhere and leaves block 1 intact; sample summary equals the picked candidate; `assemble_opts`/`auto_pick` set; files copied (temp dir); pick of a failed candidate errors; pick on a locked sample errors; `stale_assemble_dirs()` is clean after a pick even with a stale `<ID>_assembly_1.fasta` in the folder.
- [ ] **Step 2:** Implement; run tests; full suite FAIL 0.
- [ ] **Step 3:** Apply whatever Task 0 Step 3 found for join redo after a pick (use the picked block's file, not `fastas[0]`), with a test.

### Task 6: End to end, docs, and news

**Files:** `NEWS.md` (under the development heading), the assembly vignette and README section that list assemblers, `dev/auto_engine/E2E.md`.

- [ ] **Step 1:** Real-data run in the rebuilt image: one ordinary sample plus Auto samples with GetOrganelle, MitoFinder, and MitoZ members. Check each line of the spec's "How we will know it works".
- [ ] **Step 2:** Pick, lock, annotate, curate, export for one Auto sample. Compare the picked assembly sequence with a plain run of that member set, for a GetOrganelle or MitoFinder member (MitoZ output differs between runs in rotation and strand, so it cannot be compared byte for byte).
- [ ] **Step 3:** Edit one member; rerun with resume on; confirm only that member's assembly task executes.
- [ ] **Step 4:** Open a 1.6.1 project and a step 1 project: "needs updating" shown, update, run an ordinary sample.
- [ ] **Step 5:** Docs and NEWS. Full suite FAIL 0; `R CMD check` notes unchanged from step 1 (4 NOTEs).
