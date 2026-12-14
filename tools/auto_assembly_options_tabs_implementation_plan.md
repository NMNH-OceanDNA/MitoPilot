# Auto Assembly Options Method Tabs Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** With assembler "Auto", the assembly options window shows one tab per method (GetOrganelle, MitoFinder, MitoZ) where the user includes the method, picks or creates its shared parameter set, edits its fields, and sees a Ready / Needs attention / Off status.

**Architecture:** App-side only. Pure helpers in `R/auto_assembly.R` decide tab status, new-set defaults, and what changed. The window's per-method field block moves into one builder function used by the ordinary window (no prefix, ids unchanged) and by each Auto tab (prefixed ids). Save writes changed member sets plus the Auto set in one transaction and reuses `auto_assign` for sample state.

**Tech Stack:** R, Shiny, shinyjs, shinyWidgets, DBI/RSQLite, testthat. No pipeline, Nextflow, or schema change.

**Spec:** `tools/auto_assembly_options_tabs_design.md` (approved 2026-12-14). Read it with this plan; it is the authority where they differ.

## Global Constraints

- Branch `assembly-auto-mode`. **No git commits, no pushes.** The controller snapshots the tree between tasks. Steps below have no commit step on purpose.
- No non-ASCII characters in code. Minimal comments. Narrow scope: touch only what a step names.
- Reuse existing helpers: `mp_confirm`, `mp_alert`, `mp_checkbox`, `mp_help_label`, `mp_toast`, `mp_opts_saved_toast`, `mp_n`, `auto_member_errors`, `auto_members_set`, `auto_samples_using`, `auto_assign`, `auto_picked_rerun`, `auto_picked_msg`, `mitoz_opts_problem`.
- Member sets stay shared named rows in `assemble_opts`. One set per method in the window. MapToRef is never a member.
- A member set needs `max_paths` of 99 or less; its name cannot contain `;` or `=`.
- Status is shown as symbol plus word plus color, never color alone. Exact words: `Ready`, `Needs attention`, `Off`.
- The ordinary (non-Auto) window must look and behave exactly as before; its input ids must not change.
- Never write under `/media/dmacguig/Mockra/MitoPilot_benchmarking`. Live checks use scratch projects under `~/MitoPilot_scratch/auto_tabs/`. Evidence goes under git-ignored `dev/auto_tabs/` (controller adds it to `.git/info/exclude`).
- Test commands: focused `Rscript -e 'devtools::test(filter = "auto-assembly")'`; full `Rscript -e 'devtools::test()'`. Baseline full suite: FAIL 0, PASS 5413.
- User-facing text: plain words, no em dashes, Oxford commas.

## Review Focus

1. Same new set name typed in two tabs: both tabs must show Needs attention; Save blocked. (Task 1 test.)
2. Edit ticked on a shared set, nothing changed, Save: the set row is not rewritten and no other sample is set to run again. (Task 1 test for `auto_tab_changed`; Task 4 live check.)
3. Member set also used by a locked ordinary sample: tab Edit refused and unticked. (Task 3 live check.)
4. User types values in tab A, switches to tab B and back: A's unsaved values still there. (Task 3 live check.)
5. Ordinary window after the builder refactor: each of GetOrganelle, MitoFinder, MapToRef, MitoZ still shows only its own fields and saves the same row as before. (Task 2 live check.)

## File Structure

- `R/auto_assembly.R`: add `auto_tab_status`, `auto_tab_new_row`, `auto_tab_changed`. Remove `auto_member_picks` in Task 4 (replaced by `auto_tab_sets`).
- `R/app_assemble_utils.R`: add `assemble_method_fields()` builder; `assemble_opts_modal()` uses it; Auto tabs UI replaces the `auto_box` pickers; `auto_fields_toggle()` updated.
- `R/app_assemble.R`: server logic for tabs (load, include, picker, Edit warning, live status) and the Auto branch of Save.
- `tests/testthat/test-auto-assembly.R`: new unit tests.
- `NEWS.md`, `vignettes/Assembly-Methods.Rmd`: wording (Task 4).
- `dev/auto_tabs/`: live-check scripts and evidence (git-ignored).

---

### Task 1: Pure helpers for tab status, new-set defaults, and change detection

**Files:**
- Modify: `R/auto_assembly.R`
- Test: `tests/testthat/test-auto-assembly.R`

**Interfaces:**
- Produces:
  - `auto_tab_fields(method)` returns the character vector of `assemble_opts` column names a tab edits: always `c("cpus", "memory", "max_paths", "max_scaffolds", "min_assembly_length", "join_scaffolds")`, plus `c("getOrganelle", "seeds_db", "labels_db")` for GetOrganelle, `c("mitofinder", "mitofinder_db")` for MitoFinder, `c("mitoz", "mitoz_clade")` for MitoZ.
  - `auto_tab_status(method, include, set, vals, opts, auto_name, other_sets = character(0))` returns `list(state = "off" | "attention" | "ready", reason = character(1))`. `vals` is a named list of the tab's current field values keyed by `auto_tab_fields(method)`. `opts` is the collected `assemble_opts` data frame. `other_sets` is the set names chosen in the other two included tabs. `reason` is `""` unless state is `"attention"`.
  - `auto_tab_new_row(opts, method, name)` returns a one-row data frame with every column of `opts`: a copy of the row named `"default"` (or the first row if there is none), with `assemble_opts = name`, `assembler = method`, `auto_members = NA`, `auto_next_block = NA`, `maptoref_ref = NA`, `maptoref_topology = NA`.
  - `auto_tab_changed(vals, row)` returns `TRUE` when `row` has zero rows (new set) or any value in `vals` differs from the same column in `row` (compare as character after `trimws`, treating `NA` and `""` as equal; `join_scaffolds` compared as integer 0/1).
  - `auto_tab_sets(opts, members = NA)` returns a named character vector (names GetOrganelle, MitoFinder, MitoZ): for an existing Auto set, the lowest-block member of each method or `NA`; for `members` NA or empty, first GetOrganelle set for GetOrganelle and `NA` for the others. Attribute `"dropped"` holds names of extra same-method members, or `character(0)`.

- [ ] **Step 1: Write failing tests** in `tests/testthat/test-auto-assembly.R`. Build `opts` in the test as a small data frame with rows `default` (GetOrganelle, max_paths 5, mitofinder_db "db.gb", mitoz_clade NA), `mf1` (MitoFinder), `mz1` (MitoZ, mitoz_clade a valid entry of `.mitoz_clades`), `map1` (MapToRef), `auto1` (Auto, auto_members "1=default;2=mf1").

```r
test_that("auto_tab_status covers off, ready, and each attention reason", {
  v <- as.list(opts[opts$assemble_opts == "default", auto_tab_fields("GetOrganelle")])
  st <- function(...) auto_tab_status(...)$state
  expect_equal(st("GetOrganelle", FALSE, "default", v, opts, "auto1"), "off")
  expect_equal(st("GetOrganelle", TRUE, "default", v, opts, "auto1"), "ready")
  expect_equal(st("GetOrganelle", TRUE, "", v, opts, "auto1"), "attention")
  expect_equal(st("GetOrganelle", TRUE, NA, v, opts, "auto1"), "attention")
  expect_equal(st("GetOrganelle", TRUE, "a;b", v, opts, "auto1"), "attention")
  expect_equal(st("GetOrganelle", TRUE, "a=b", v, opts, "auto1"), "attention")
  expect_equal(st("GetOrganelle", TRUE, "auto1", v, opts, "auto1"), "attention")
  expect_equal(st("GetOrganelle", TRUE, "mf1", v, opts, "auto1"), "attention")   # other assembler
  expect_equal(st("GetOrganelle", TRUE, "new1", v, opts, "auto1", other_sets = "new1"), "attention")
  expect_equal(st("GetOrganelle", TRUE, "new1", v, opts, "auto1"), "ready")      # new name is fine
  expect_equal(st("GetOrganelle", TRUE, "default", modifyList(v, list(max_paths = 100)), opts, "auto1"), "attention")
  expect_equal(st("GetOrganelle", TRUE, "default", modifyList(v, list(max_paths = NA)), opts, "auto1"), "attention")
  expect_equal(st("GetOrganelle", TRUE, "default", modifyList(v, list(seeds_db = "")), opts, "auto1"), "attention")
  mf <- as.list(opts[opts$assemble_opts == "mf1", auto_tab_fields("MitoFinder")])
  expect_equal(st("MitoFinder", TRUE, "mf1", modifyList(mf, list(mitofinder_db = "")), opts, "auto1"), "attention")
  mz <- as.list(opts[opts$assemble_opts == "mz1", auto_tab_fields("MitoZ")])
  expect_equal(st("MitoZ", TRUE, "mz1", mz, opts, "auto1"), "ready")
  expect_equal(st("MitoZ", TRUE, "mz1", modifyList(mz, list(mitoz_clade = NA)), opts, "auto1"), "attention")
  r <- auto_tab_status("MitoFinder", TRUE, "mf1", modifyList(mf, list(mitofinder_db = "")), opts, "auto1")
  expect_true(nzchar(r$reason))
  expect_equal(auto_tab_status("GetOrganelle", TRUE, "default", v, opts, "auto1")$reason, "")
})

test_that("auto_tab_new_row copies default with new name and method", {
  r <- auto_tab_new_row(opts, "MitoFinder", "mf_new")
  expect_equal(nrow(r), 1L)
  expect_equal(names(r), names(opts))
  expect_equal(r$assemble_opts, "mf_new")
  expect_equal(r$assembler, "MitoFinder")
  expect_equal(r$mitofinder_db, "db.gb")
  expect_true(is.na(r$auto_members))
})

test_that("auto_tab_changed is TRUE only for new or different values", {
  row <- opts[opts$assemble_opts == "default", ]
  v <- as.list(row[, auto_tab_fields("GetOrganelle")])
  expect_false(auto_tab_changed(v, row))
  expect_true(auto_tab_changed(modifyList(v, list(cpus = v$cpus + 1)), row))
  expect_true(auto_tab_changed(v, row[0, ]))
  expect_false(auto_tab_changed(modifyList(v, list(getOrganelle = paste0(v$getOrganelle, " "))), row))
})

test_that("auto_tab_sets reads members and defaults", {
  expect_equal(unname(auto_tab_sets(opts, "1=default;2=mf1")), c("default", "mf1", NA))
  expect_equal(unname(auto_tab_sets(opts, NA)), c("default", NA, NA))
  o2 <- rbind(opts, transform(opts[opts$assemble_opts == "default", ], assemble_opts = "go2"))
  s <- auto_tab_sets(o2, "1=default;2=mf1;3=go2")
  expect_equal(unname(s[["GetOrganelle"]]), "default")
  expect_equal(attr(s, "dropped"), "go2")
})
```

- [ ] **Step 2: Run** `Rscript -e 'devtools::test(filter = "auto-assembly")'`. Expected: the four new tests fail with "could not find function".

- [ ] **Step 3: Implement the five functions** in `R/auto_assembly.R`. Rules for `auto_tab_status`, checked in this order, first hit gives the reason sentence:
  1. `include` not TRUE: `off`.
  2. `set` NA or empty: "Choose or name a parameter set."
  3. name has `;` or `=`: "The set name cannot contain ; or =."
  4. name equals `auto_name`: "An Auto set cannot include itself."
  5. name exists in `opts` with a different assembler: "That name belongs to a <assembler> set."
  6. name in `other_sets`: "Another tab uses the same set name."
  7. any of `auto_tab_fields(method)` except `mitoz` and `mitoz_clade` and `join_scaffolds` is NA or empty: "<label> is not set." Labels: cpus "CPUs", memory "Memory", max_paths "Max assembly paths", max_scaffolds "Max scaffolds", min_assembly_length "Min assembly length", getOrganelle "GetOrganelle options", seeds_db "Seeds database", labels_db "Labels database", mitofinder "MitoFinder options", mitofinder_db "Reference database".
  8. `max_paths` above 99: "Max assembly paths must be 99 or less in Auto."
  9. MitoZ: non-NULL `mitoz_opts_problem("MitoZ", vals$mitoz_clade, vals$mitoz)` is the reason.
  10. else `ready`.

- [ ] **Step 4: Run** the focused tests. Expected: FAIL 0.

- [ ] **Step 5: Run** the full suite. Expected: FAIL 0, PASS above 5413.

---

### Task 2: Shared field builder, ordinary window unchanged

**Files:**
- Modify: `R/app_assemble_utils.R` (`assemble_opts_modal`, the field block from the `mitofinder` text input through the `join_box` div, currently about lines 345 to 520)

**Interfaces:**
- Produces: `assemble_method_fields(ns, current, methods = c("GetOrganelle", "MitoFinder", "MapToRef", "MitoZ"), prefix = "", resources = FALSE)` returns a `tagList` of the method-specific inputs for `methods` followed by the shared rows (max paths, max scaffolds, min assembly length, join scaffolds). Every input id and container id is `ns(paste0(prefix, <existing id>))`; with `prefix = ""` ids are identical to today (`mitofinder`, `mf_db`, `mitoz_clade`, `mitoz`, `getOrganelle`, `seeds_db`, `labels_db`, `maptoref_mapper`, `maptoref`, `maptoref_consensus`, `maptoref_iter`, `max_row`, `max_paths`, `max_scaffolds`, `help_max`, `min_assembly_length`, `join_scaffolds`, `join_box`, and the `help_*` ids). All inputs start disabled, as today. With `resources = TRUE` it first emits a CPUs and Memory row with ids `<prefix>assemble_opts_cpus` and `<prefix>assemble_opts_memory`. `current` is a one-row data frame or empty list supplying values.

- [ ] **Step 1: Capture the before state.** Create scratch project `~/MitoPilot_scratch/auto_tabs/ord` (script pattern: `dev/auto_engine/harness/make_src.R`, container `mitopilot:auto-dev`, 2 samples, no pipeline run). Write `dev/auto_tabs/ordinary_check.R`: a chromote script (pattern: `dev/reorient_e2e`, run `backwards_compatibility` first, see memory note on the flatpak chromote wrapper) that opens the app, selects one sample, opens assembly options, ticks Edit, and for each assembler GetOrganelle, MitoFinder, MapToRef, MitoZ records the sorted list of visible input ids inside the modal, then for each creates a new set named `chk_<assembler>` (MitoZ: choose any clade) and saves. It then dumps `SELECT * FROM assemble_opts ORDER BY assemble_opts` to a text file. Run on the current code; save output as `dev/auto_tabs/ordinary_before.txt`.

- [ ] **Step 2: Extract the builder.** Move the field block into `assemble_method_fields()` and call it from `assemble_opts_modal()` with defaults (`prefix = ""`, `resources = FALSE`). Do not change the server code or the existing top CPUs/Memory row.

- [ ] **Step 3: Rerun** `ordinary_check.R` on a fresh copy of the scratch project; save as `dev/auto_tabs/ordinary_after.txt`. Expected: `diff ordinary_before.txt ordinary_after.txt` is empty (ignoring any timestamp column).

- [ ] **Step 4: Run** the full suite. Expected: FAIL 0.

---

### Task 3: Auto tabs in the window (display, include, picker, Edit warning, live status)

**Files:**
- Modify: `R/app_assemble_utils.R` (`assemble_opts_modal`, `auto_fields_toggle`)
- Modify: `R/app_assemble.R` (options-window observers, around lines 900 to 1080)

**Interfaces:**
- Consumes: `assemble_method_fields`, `auto_tab_fields`, `auto_tab_status`, `auto_tab_new_row`, `auto_tab_sets`, `auto_samples_using`.
- Produces (ids, all under the module `ns`, `<m>` is `GetOrganelle`, `MitoFinder`, or `MitoZ`):
  - `auto_box`: container shown only for assembler Auto (existing id, new contents).
  - `auto_tabs`: the tab control. `auto_tab_<m>`: each tab's label element, carrying status symbol, word, and class.
  - `auto_inc_<m>`: Include checkbox. `auto_set_<m>`: single-choice selectize with `create = TRUE` listing saved sets of that method. `auto_edit_<m>`: tab Edit checkbox.
  - Field ids: prefix `auto_<m>_` passed to `assemble_method_fields(methods = <m>, resources = TRUE)`.
  - `auto_reason_<m>`: the Needs attention sentence. `auto_note_<m>`: one-line note (dropped duplicate member).
  - Server helper inside the module: `auto_tab_vals(m)` returns the named list of that tab's current input values keyed by `auto_tab_fields(m)` (map `mf_db` input to `mitofinder_db`, `assemble_opts_cpus` to `cpus`, `assemble_opts_memory` to `memory`).
  - `rv$auto_tab_indirect`: named list by method of sample ids confirmed at Edit time.

- [ ] **Step 1: Build the UI.** Replace the three `auto_<m>` multi-select pickers inside `auto_box` with the tab control and three tab panels in the order GetOrganelle, MitoFinder, MitoZ. Each panel: Include checkbox labelled "Include <m> in Auto"; set picker labelled as the ordinary one (`mp_pset_label()`) with placeholder "type a new name to create"; Edit checkbox; the fields; the reason line; the note line. Under the tabs, one line: "Auto needs at least two methods." Initial selections from `auto_tab_sets(rv$assemble_opts, current$auto_members[1])`: a method with a set starts included. Field values come from that set's row. Styling: reuse existing app classes first; add at most one small CSS block for the three status colors (green, amber, grey).

- [ ] **Step 2: Wire enable/disable.** The top `edit_assemble_opts` toggles `auto_inc_<m>` and `auto_set_<m>` (replace the old `auto_<m>` ids in that loop). `auto_edit_<m>` toggles that tab's fields only. `auto_fields_toggle()` keeps hiding the ordinary field block and resource row for Auto.

- [ ] **Step 3: Set picker behavior.** On `auto_set_<m>` change: if the name is a saved set of that method, load its row into the tab's fields, untick `auto_edit_<m>`. If it is a new name, fill fields from `auto_tab_new_row(rv$assemble_opts, m, name)`, tick `auto_edit_<m>` (no warning; nobody uses a new set). When the top parameter set or assembler changes, reload all three tabs from the newly chosen set (same path as initial load).

- [ ] **Step 4: Tab Edit warning.** On `auto_edit_<m>` ticked for a saved set: `ind <- setdiff(auto_samples_using(con, set), rv$updating$ID)`. If any of `ind` has `assemble_lock == 1` in `rv$data`: show the same "Locked samples cannot be edited" alert the ordinary Edit shows, untick. Else if `length(ind)`: `mp_confirm` with id `auto_edit_confirm_<m>`, title "Edit a shared set", text "Set '<set>' is also used by <mp_n(n, "sample")> outside the current selection. Saving changes will set them to run again.", action "Continue"; cancel unticks. Store `ind` in `rv$auto_tab_indirect[[m]]`. On untick: reload the saved row into the fields (or, for a new name, clear the picker), and clear `rv$auto_tab_indirect[[m]]`.

- [ ] **Step 5: Live status.** One observer per method recomputes `auto_tab_status(m, input$auto_inc_<m>, input$auto_set_<m>, auto_tab_vals(m), rv$assemble_opts, input$assemble_opts, other_sets)` and updates `auto_tab_<m>` (symbol, word, class) and `auto_reason_<m>`. `other_sets` is the picker values of the other included tabs. Show `auto_note_<m>` as "This Auto set had more than one <m> set. Only '<set>' is kept when you save." when `attr(auto_tab_sets(...), "dropped")` has a set of that method.

- [ ] **Step 6: Live checks.** Write `dev/auto_tabs/tabs_check.R` (chromote, scratch project `~/MitoPilot_scratch/auto_tabs/tabs`, 3 samples, no pipeline run; set one sample's `assemble_lock = 1` and give it a second GetOrganelle set `go_locked` by direct SQL before launch). Assert and record to `dev/auto_tabs/tabs_check.txt`, one PASS/FAIL line each:
  1. Fresh Auto set (type new top name, tick Edit, choose Auto): GetOrganelle tab reads Ready, MitoFinder and MitoZ read Off.
  2. Tick Include on MitoZ: Needs attention, reason "Choose or name a parameter set."; type `mz_new`: fields unlock, reason becomes "Pick an animal group for MitoZ."; choose a clade: Ready.
  3. Type `mz_new` as the MitoFinder set too: both tabs Needs attention.
  4. In GetOrganelle tab tick Edit on `default` (used by the two unselected samples): confirm popup appears with count 2; cancel unticks Edit.
  5. Choose `go_locked` in GetOrganelle tab and tick Edit: locked alert, Edit unticked.
  6. Tick Edit on MitoZ tab, set CPUs to 7, switch to GetOrganelle tab and back: CPUs still 7.
  7. Screenshot of the window with one tab of each status saved to `dev/auto_tabs/tabs.png`.
  Save still uses old logic in this task; do not press it.

- [ ] **Step 7: Run** the full suite. Expected: FAIL 0.

---

### Task 4: Save, cleanup, and docs

**Files:**
- Modify: `R/app_assemble.R` (Save observer, Auto branch, around lines 1088 to 1200)
- Modify: `R/auto_assembly.R` (remove `auto_member_picks` and its tests if nothing else calls it)
- Modify: `NEWS.md`, `vignettes/Assembly-Methods.Rmd`
- Test: `tests/testthat/test-auto-assembly.R`

**Interfaces:**
- Consumes: everything Task 3 produces, plus `auto_tab_changed`, `auto_members_set`, `auto_assign`, `auto_member_errors`.
- Produces: `auto_tabs_save(con, auto_row, member_rows)` in `R/auto_assembly.R`: in one `DBI::dbWithTransaction`, upserts each row of `member_rows` (zero or more full `assemble_opts` rows) and then `auto_row` (one full row) by `assemble_opts`. Returns invisibly.

- [ ] **Step 1: Write failing test** for `auto_tabs_save`: on an in-memory DB made with the test file's existing setup helper, call with a new MitoZ member row and an Auto row whose `auto_members` is "1=default;2=mz_new"; expect both rows present and `auto_members` stored. Second test: pass a member row with an invalid column type that makes the second upsert fail (or wrap with a mocked failure) and expect neither row written.

- [ ] **Step 2: Run** focused tests; expect the new ones to fail. Implement `auto_tabs_save`; rerun; expect FAIL 0.

- [ ] **Step 3: Replace the Auto branch of Save.** When `input$assembler` is Auto and the top Edit is ticked:
  1. Compute status for all three tabs. If any is `attention`: `mp_alert(title = "Check Auto methods", text = "<m>: <reason>", type = "error")` naming each such tab; return. If fewer than two are `ready`: alert "Auto needs at least two methods that are ready."; return.
  2. For each ready tab: saved row is `rv$assemble_opts` where name matches. If `auto_tab_changed(auto_tab_vals(m), saved_row)`: member row is the saved row (or `auto_tab_new_row` for a new name) with the tab's values written in; add to `member_rows`; add `setdiff(auto_samples_using(con, set), rv$updating$ID)` to the rerun ids (recomputed now, not taken from Edit time). If any rerun id is locked, alert as in Task 3 Step 4 and return.
  3. `members` is the ready tabs' set names in tab order. `auto <- auto_members_set(old$auto_members[1], members, old$auto_next_block[1] %|NA|% 1L)`.
  4. Build `auto_row` exactly as the existing `opts_row` code does for an Auto set today (same columns and fallbacks), with `auto_members` and `auto_next_block` from `auto`. Auto-level fields that today's Auto window shows stay as they are.
  5. `auto_tabs_save(con, auto_row, member_rows)`, refresh `rv$assemble_opts`.
  6. Continue into the existing "Update Assembly Table" code with `rerun = c(rv$updating_indirect$ID, <rerun ids from 2>)`.
  The existing picked-sample confirms before this point stay. The non-Auto branch is untouched. Remove the old `members <- c(input$auto_GetOrganelle, ...)` code.

- [ ] **Step 4: Remove dead code.** Delete `auto_member_picks` and any reference to the old `auto_GetOrganelle`, `auto_MitoFinder`, `auto_MitoZ` multi-select ids. `grep -rn "auto_member_picks\|auto_GetOrganelle\b" R tests` returns nothing.

- [ ] **Step 5: Live checks.** Write `dev/auto_tabs/save_check.R` (chromote, fresh scratch project `~/MitoPilot_scratch/auto_tabs/save`, 4 samples, container `mitopilot:auto-dev`). Record PASS/FAIL lines to `dev/auto_tabs/save_check.txt`:
  1. Fresh project, select 2 samples, build Auto set `auto1` without leaving the window: GetOrganelle `default`, new MitoZ set `mz_new` with a clade. Save. DB: `mz_new` row exists with assembler MitoZ; `auto1.auto_members` is `1=default;2=mz_new`; both samples have `assemble_opts = auto1`, `auto_set = auto1`, `assemble_switch = 1`; the 2 other samples untouched.
  2. With MitoFinder tab included but set name empty: Save shows the alert naming MitoFinder; nothing written.
  3. Only one tab Ready: Save shows the two-methods alert.
  4. Reopen `auto1`, tick Edit on GetOrganelle tab (`default`, used by 2 other samples), accept the warning, change nothing, Save: `default` row unchanged and the 2 other samples' `assemble_switch` unchanged.
  5. Same, but change CPUs: `default.cpus` updated; the 2 other samples now `assemble_switch = 1`.
  6. Reopen `auto1`, turn MitoZ Off and include MitoFinder with new set `mf_new`, Save: members `1=default;3=mf_new`, `auto_next_block` 4.
  7. Ordinary window: `Rscript dev/auto_tabs/ordinary_check.R` output still equals `ordinary_before.txt`.
  8. Start a pipeline update on the 2 Auto samples from check 6 and confirm from the Nextflow log that both members' assembly processes are submitted; then stop that run (only the one this script started).

- [ ] **Step 6: Docs.** `NEWS.md` under `# MitoPilot (development version)`: revise the existing Auto entry so it says each method has its own tab where its parameter set is chosen, created, or edited, with a status of Ready, Needs attention, or Off. `vignettes/Assembly-Methods.Rmd`: rewrite the Auto setup paragraph to match (no screenshots). Do not rebuild README.

- [ ] **Step 7: Run** the full suite and `Rscript -e 'devtools::check(document = FALSE, args = "--no-tests")'`. Expected: suite FAIL 0; check shows the same 4 NOTEs as before, no new WARNING or ERROR.
