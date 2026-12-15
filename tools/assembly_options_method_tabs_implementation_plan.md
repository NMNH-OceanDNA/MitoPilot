# Assembly Options Method Tabs Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the assembly options window's assembler dropdown and top set name with one tab per assembler (GetOrganelle, MitoFinder, MitoZ, MapToRef); one tab on is a single-method run, two or more on is a multi-method run named in a block at the top; sets are listed per method and shown with a method prefix.

**Architecture:** App-side only. Pure helpers in `R/auto_assembly.R` handle names (stored, short, shown), window state, tab status, and sample assignment. `assemble_opts_modal()` is rebuilt around the existing prefixed field builder; the old un-prefixed block and its observers are removed. Save reuses `auto_tabs_save` and `auto_assign`. Internally a multi-method set is still an `assemble_opts` row with `assembler = 'Auto'`.

**Tech Stack:** R, Shiny, shinyjs, shinyWidgets, reactable, DBI/RSQLite, testthat. No pipeline, Nextflow, or schema change.

**Spec:** `tools/assembly_options_method_tabs_design.md`. Read it with this plan; it is the authority where they differ. Starting point is the uncommitted working tree holding the earlier tabs build (`tools/auto_assembly_options_tabs_design.md`).

## Global Constraints

- Branch `assembly-auto-mode`. **No git commits, no pushes, no stash.** The controller snapshots the tree between tasks; steps have no commit step on purpose.
- No non-ASCII characters in code. Minimal comments. Narrow scope. Reuse existing helpers (`mp_confirm`, `mp_alert`, `mp_checkbox`, `mp_help_label`, `mp_pset_label`, `mp_toast`, `mp_opts_saved_toast`, `mp_n`, `assemble_method_fields`, `auto_tab_new_row`, `auto_tab_changed`, `auto_members_set`, `auto_samples_using`, `auto_sets_containing`, `auto_assign`, `auto_tabs_save`, `auto_picked_rerun`, `auto_picked_msg`, `mitoz_opts_problem`).
- No database schema change, no rename of stored set names or folders, no migration. Database value `assembler = 'Auto'`, columns `auto_*`, and function names keep `auto`.
- Stored set names stay unique across `assemble_opts`. New sets are stored as `<Kind>-<short>`; kinds are exactly `GetOrganelle`, `MitoFinder`, `MitoZ`, `MapToRef`, `Multi`.
- Tab status words exactly: `On`, `Needs attention`, `Off`, each with symbol and color, never color alone.
- Exact user texts: "That name is taken. Choose another."; "Turn on at least one method."; "Turn on two or more methods to use a multi-method set."; tab switch label "Use <method>".
- Strict guards (owner decision): `auto_samples_using` is not narrowed. A picked sample counts as using every member set of its multi-method set.
- User-facing text: plain words, no em dashes, Oxford commas. Users never see the word "Auto" for this feature; they see "Multi" or "multi-method".
- Never write under `/media/dmacguig/Mockra/MitoPilot_benchmarking`. Scratch projects under `~/MitoPilot_scratch/method_tabs/`. Scripts and evidence under git-ignored `dev/method_tabs/` (controller adds the exclude). Existing harness to copy from: `dev/auto_tabs/*.R`.
- Tests: focused `Rscript -e 'devtools::test(filter = "auto-assembly")'`; full `Rscript -e 'devtools::test()'`. Baseline full suite: FAIL 0, PASS 5453.

## Review Focus

1. A project made before this change (sets named `default`, an Auto set, picked samples) opens with the right tabs and shown names, and saving unchanged options writes nothing and reruns nobody. (Task 4 live check.)
2. Legacy stored name that already equals `<OtherKind>-x`: typing `x` in that other kind's tab gives Needs attention, never overwrites the legacy row. (Task 1 test.)
3. Changing only Min assembly length of an existing multi-method set that other samples use: non-skippable confirm, others rerun; cancel writes nothing. (Task 3 live check.)
4. Picked sample saved with one method on becomes single-method (pick memory and candidate rows cleared) instead of going back to multi-method. (Task 1 test for `auto_assign(detach = TRUE)`; Task 3 live check.)
5. MapToRef on, then another method ticked: MapToRef goes off; a multi-method set can never be saved with MapToRef. (Task 2 live check.)

## File Structure

- `R/auto_assembly.R`: name helpers, window state, status rule changes, `auto_assign(detach=)`.
- `R/app_assemble_utils.R`: `assemble_opts_modal()` rebuilt; `assemble_method_fields()` loses the un-prefixed use and gains MapToRef help-id prefixing; `fetch_assemble_data()` gains the shown-name column; `auto_fields_toggle()` removed.
- `R/app_assemble.R`: options-window observers and Save rebuilt around tabs.
- `R/help_utils.R`: only if a MapToRef help helper needs a prefix argument.
- `tests/testthat/test-auto-assembly.R`.
- `NEWS.md`, `README.Rmd` (then knit `README.md` only if the repo's README is knit by hand today), `vignettes/Assembly-Methods.Rmd`.

---

### Task 1: Pure helpers for names, window state, status, and assignment

**Files:**
- Modify: `R/auto_assembly.R`
- Test: `tests/testthat/test-auto-assembly.R`

**Interfaces (produced):**
- `OPTS_METHODS <- c("GetOrganelle", "MitoFinder", "MitoZ", "MapToRef")` (constant in `R/auto_assembly.R`).
- `opts_kind(assembler)` -> `"Multi"` for `"Auto"`, else `assembler`. Vectorised.
- `opts_short(stored, assembler)` -> stored name with a leading `<kind>-` removed if present. Vectorised.
- `opts_shown(stored, assembler)` -> `paste0(opts_kind(assembler), "-", opts_short(stored, assembler))`. `NA` stored gives `NA`. Vectorised.
- `opts_shorts(opts, assembler)` -> short names of the sets of that assembler, in table order.
- `opts_stored(short, assembler, opts)` -> the stored name of the existing set of that assembler whose short name is `short`; else `paste0(opts_kind(assembler), "-", short)`. Length-1.
- `opts_name_problem(short, assembler, opts)` -> `""` or one reason: empty or NA -> "Choose or name a parameter set." (for `assembler == "Auto"`: "Name the multi-method set."); contains `;` or `=` -> "The set name cannot contain ; or =."; `opts_stored()` result is the stored name of a set of a different assembler -> "That name is taken. Choose another."
- `auto_tab_fields(method)` -> as today plus `min_assembly_length` again for every method, and for `"MapToRef"`: `c("maptoref_mapper", "maptoref", "maptoref_consensus", "maptoref_iter")`.
- `auto_tab_status(method, use, short, vals, opts, n_on)` -> `list(state = "off" | "attention" | "on", reason)`. Replaces the old signature (`auto_name`, `other_sets` are gone; state `"ready"` is renamed `"on"`).
- `opts_window_state(opts, set, auto_set = NA)` -> `list(on = <named logical, names OPTS_METHODS>, sets = <named character of stored names or NA>, multi = <stored multi-method name or NA>, picked = <logical>)`. `set` is the samples' stored `assemble_opts`; `auto_set` their remembered multi-method set.
- `opts_multi_changed(opts, multi, members, min_len)` -> `TRUE` when `multi` is not a saved Auto row, or its saved member set names (any order) differ from `members`, or its `min_assembly_length` differs from `min_len` (numeric compare).
- `auto_assign(con, ids, set, rerun = character(0), detach = FALSE)` -> with `detach = TRUE`, every id in `ids` gets `assemble_opts = set`, `auto_set = NULL`, `auto_pick = NULL`, `assemble_switch = 1`, and its `auto_candidates` rows deleted, even when `set` is its current pick or member. `detach = FALSE` is today's behavior, unchanged.
- Removed: `auto_tab_sets` (replaced by `opts_window_state`).

- [ ] **Step 1: Write failing tests.** Reuse the test file's existing `opts` fixture (rows `default` GetOrganelle, `mf1` MitoFinder, `mz1` MitoZ, `map1` MapToRef, `auto1` Auto with members `1=default;2=mf1`); add rows `MitoFinder-fast` (MitoFinder), `Multi-trio` (Auto, members `1=default;2=MitoFinder-fast;3=mz1`, min_assembly_length 800), and `MitoZ-odd` (GetOrganelle, a legacy odd name).

```r
test_that("name helpers map stored, short, and shown", {
  expect_equal(opts_kind(c("Auto", "MitoZ")), c("Multi", "MitoZ"))
  expect_equal(opts_short(c("default", "MitoFinder-fast", "MitoZ-odd"),
                          c("GetOrganelle", "MitoFinder", "GetOrganelle")),
               c("default", "fast", "MitoZ-odd"))
  expect_equal(opts_shown(c("default", "MitoFinder-fast", "auto1", "Multi-trio", NA),
                          c("GetOrganelle", "MitoFinder", "Auto", "Auto", NA)),
               c("GetOrganelle-default", "MitoFinder-fast", "Multi-auto1", "Multi-trio", NA))
  expect_equal(opts_shorts(opts, "MitoFinder"), c("mf1", "fast"))
  expect_equal(opts_stored("default", "GetOrganelle", opts), "default")
  expect_equal(opts_stored("fast", "MitoFinder", opts), "MitoFinder-fast")
  expect_equal(opts_stored("default", "MitoZ", opts), "MitoZ-default")
  expect_equal(opts_stored("trio", "Auto", opts), "Multi-trio")
  expect_equal(opts_stored("new", "Auto", opts), "Multi-new")
})

test_that("opts_name_problem flags empty, bad characters, and clashes", {
  expect_equal(opts_name_problem("default", "MitoZ", opts), "")
  expect_equal(opts_name_problem("", "MitoZ", opts), "Choose or name a parameter set.")
  expect_equal(opts_name_problem(NA, "Auto", opts), "Name the multi-method set.")
  expect_equal(opts_name_problem("a;b", "MitoZ", opts), "The set name cannot contain ; or =.")
  expect_equal(opts_name_problem("odd", "MitoZ", opts), "That name is taken. Choose another.")
  expect_equal(opts_name_problem("mf1", "MitoFinder", opts), "")
})

test_that("auto_tab_status uses on/attention/off and the multi-only max paths rule", {
  v <- as.list(opts[opts$assemble_opts == "default", auto_tab_fields("GetOrganelle")])
  st <- function(...) auto_tab_status(...)$state
  expect_equal(st("GetOrganelle", FALSE, "default", v, opts, 1), "off")
  expect_equal(st("GetOrganelle", TRUE, "default", v, opts, 1), "on")
  expect_equal(st("GetOrganelle", TRUE, "", v, opts, 1), "attention")
  expect_equal(st("MitoZ", TRUE, "odd", as.list(opts[opts$assemble_opts == "mz1", auto_tab_fields("MitoZ")]), opts, 1), "attention")
  big <- modifyList(v, list(max_paths = 150))
  expect_equal(st("GetOrganelle", TRUE, "brandnew", big, opts, 1), "on")        # alone, not a member
  expect_equal(st("GetOrganelle", TRUE, "brandnew", big, opts, 2), "attention") # multi-method run
  expect_equal(st("GetOrganelle", TRUE, "default", big, opts, 1), "attention")  # already a member of auto1
  mp <- as.list(opts[opts$assemble_opts == "map1", auto_tab_fields("MapToRef")])
  expect_equal(st("MapToRef", TRUE, "map1", mp, opts, 1), "on")
  expect_equal(st("MapToRef", TRUE, "map1", modifyList(mp, list(maptoref = "a$b")), opts, 1), "attention")
})

test_that("opts_window_state reads single, multi, and picked samples", {
  s <- opts_window_state(opts, "mf1")
  expect_equal(names(s$on), OPTS_METHODS)
  expect_equal(unname(s$on), c(FALSE, TRUE, FALSE, FALSE))
  expect_equal(s$sets[["MitoFinder"]], "mf1")
  expect_equal(s$sets[["GetOrganelle"]], "default")   # first set of an off method
  expect_true(is.na(s$multi)); expect_false(s$picked)
  m <- opts_window_state(opts, "Multi-trio")
  expect_equal(unname(m$on), c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(unname(m$sets[1:3]), c("default", "MitoFinder-fast", "mz1"))
  expect_equal(m$multi, "Multi-trio")
  p <- opts_window_state(opts, "default", auto_set = "Multi-trio")
  expect_equal(unname(p$on), c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(p$multi, "Multi-trio"); expect_true(p$picked)
})

test_that("opts_multi_changed detects new, member, and min length changes", {
  expect_true(opts_multi_changed(opts, "Multi-new", c("default", "mf1"), 500))
  expect_false(opts_multi_changed(opts, "Multi-trio", c("mz1", "default", "MitoFinder-fast"), 800))
  expect_true(opts_multi_changed(opts, "Multi-trio", c("default", "mz1"), 800))
  expect_true(opts_multi_changed(opts, "Multi-trio", c("default", "MitoFinder-fast", "mz1"), 500))
})
```

Also a DB test using the file's existing DB setup helper: sample `S1` with `assemble_opts = "default"`, `auto_set = "auto1"`, `auto_pick = "default"`, one `auto_candidates` row. `auto_assign(con, "S1", "default", detach = TRUE)` leaves `assemble_opts = "default"`, `auto_set` NULL, `auto_pick` NULL, `assemble_switch = 1`, zero candidate rows. Same start with `detach = FALSE` leaves `assemble_opts = "auto1"` (today's behavior; keep or add this as the control).

- [ ] **Step 2: Run** the focused tests. Expected: new tests fail (missing functions or old signature).

- [ ] **Step 3: Implement.** `auto_tab_status` rules in order: not `use` -> off; `opts_name_problem(short, method, opts)` non-empty -> attention with that reason; required fields (all of `auto_tab_fields(method)` except `mitoz`, `mitoz_clade`, `join_scaffolds`, `maptoref`, `maptoref_consensus`) empty -> "<label> is not set." with labels matching the on-screen field labels; `max_paths` above 99 when `n_on >= 2` or `opts_stored(short, method, opts)` is in any Auto row's members -> "Max assembly paths must be 99 or less for multi-method runs."; MitoZ -> `mitoz_opts_problem`; MapToRef -> the existing bad-characters rule on `maptoref` and `maptoref_consensus` (`.mtr_bad_chars_re`, existing message text from the Save observer); else on. Update existing tests that used the old signature, `"ready"`, `auto_tab_sets`, or the removed "cannot include itself" and "another tab" rules.

- [ ] **Step 4: Run** focused tests: FAIL 0. The app code still calls the old signatures; that is expected until Task 2, so do not run the app. Run the full suite and confirm the only failures, if any, are none (app code is not exercised by unit tests); report exact counts.

---

### Task 2: Rebuild the window (display and behavior, no Save yet)

**Files:**
- Modify: `R/app_assemble_utils.R` (`assemble_opts_modal`, `assemble_method_fields`, remove `auto_fields_toggle`, `auto_tab_panel` extended to four methods)
- Modify: `R/app_assemble.R` (options-window observers, currently about lines 800 to 1215; do not touch the Save observer `observeEvent(input$update_assemble_opts ...)` except to keep the file parsing)
- Modify: `R/help_utils.R` only if needed for MapToRef help-id prefixes

**Interfaces:**
- Consumes: Task 1 helpers; `assemble_method_fields(ns, current, methods, prefix, resources)`.
- Produces (ids under the module `ns`; `<m>` in `OPTS_METHODS`):
  - `multi_box` container; `multi_name` (single selectize, `create = TRUE`, choices `opts_shorts(opts, "Auto")`); `multi_min_len` numeric; `multi_hint` line; `multi_reason` line.
  - `picked_note` line above the tabs.
  - `opts_tabs` tab control; `opts_tab_<m>` tab label (symbol, word, class).
  - `opts_use_<m>` checkbox labelled "Use <m>"; `opts_set_<m>` single selectize of short names with `create = TRUE`; `opts_edit_<m>` Edit checkbox; fields with prefix `opts_<m>_`; `opts_reason_<m>`.
  - Server helpers inside the module: `tab_vals(m)` (named list keyed by `auto_tab_fields(m)`), `tab_state(m)` (calls `auto_tab_status` with `n_on`), `n_on()` (count of ticked Use boxes).
  - The old ids `assemble_opts` (top picker), `edit_assemble_opts`, `assembler`, un-prefixed field ids, `auto_box`, `auto_inc_*`, `auto_set_*`, `auto_edit_*`, `auto_<m>_*` no longer exist.

- [ ] **Step 1: Modal UI.** Title unchanged. Order: multi-method block; picked note; tabs; footer. Multi block: `multi_name` labelled "Multi-method set name" (placeholder "type a new name to create") and `multi_min_len` labelled "Min assembly length (bp):" side by side, then `multi_hint` "Turn on two or more methods to use a multi-method set." and `multi_reason`. Four tab panels built by one function from `opts_window_state(rv$assemble_opts, rv$updating$assemble_opts[1], auto_set)` where `auto_set` is the samples' shared `auto_set` when they have a pick (read from `rv$data`), else `NA`. Each panel: Use checkbox, set picker (`mp_pset_label()`), Edit checkbox, `assemble_method_fields(methods = m, prefix = paste0("opts_", m, "_"), resources = TRUE)` (emit Min assembly length again for prefixed copies; give its row a container id `<prefix>min_len_row`), reason line. A method with no saved set gets picker choice `"default"`, selected, with fields from `auto_tab_new_row` (it is created only if that tab is on at Save). MapToRef help ids must carry the prefix (fix `mtr_mapper_help` / `mtr_mapper_help_text` / the samtools-consensus icon with a prefix argument defaulting to `""`). Remove the assembler dropdown, top picker, top Edit, top CPUs/Memory row, the un-prefixed field block, and the old `auto_box`.
- [ ] **Step 2: Load and reload.** One server function sets every tab from an `opts_window_state` result (Use boxes, pickers by short name, fields from the set's row, Edit unticked, fields locked). Used on open and when `multi_name` changes to an existing multi-method set (then `multi_min_len` loads that set's value). For a new or empty multi name, tabs are left as they are and `multi_min_len` is the project `default` row's value unless the user already typed one.
- [ ] **Step 3: Use switches.** Ticking `opts_use_MapToRef` unticks the other three; ticking any other unticks MapToRef. `n_on() >= 2` enables `multi_name` and `multi_min_len` and hides `multi_hint`; otherwise they are disabled and the hint shows. With `n_on() >= 2` hide every `<prefix>min_len_row`; otherwise show them.
- [ ] **Step 4: Pickers and Edit.** As in the earlier build, by short name: existing short name loads the set and unticks Edit; a new short name fills from `auto_tab_new_row(opts, m, opts_stored(short, m, opts))` and ticks Edit. Tab Edit tick on a saved set: locked check and the "Edit a shared set" confirm with count and `auto_picked_msg`, using `auto_samples_using(con, <stored name>)`; texts show the set's shown name. Edit with an empty picker stays unticked. Edit no longer depends on any top Edit.
- [ ] **Step 5: Status and notes.** Per-tab observer updates `opts_tab_<m>` and `opts_reason_<m>` from `tab_state(m)`. `multi_reason` shows `opts_name_problem(input$multi_name, "Auto", opts)` when `n_on() >= 2`. `picked_note` (only when the state is `picked`): "This sample uses the <shown member> result picked from <shown multi>. Saving runs it as multi-method again and the pick is lost. To run one method only, turn the others off." (plural form "These samples use" when more than one is selected).
- [ ] **Step 6: Remove dead observers.** Delete observers and helpers that read removed ids (`input$assembler`, top `input$assemble_opts`, `input$edit_assemble_opts`, `editing_assemble_opts_indirect`, the assembler show/hide blocks, `maptoref_mapper` default swap must be kept but pointed at the prefixed MapToRef ids). `grep -n "input\$assembler\|edit_assemble_opts\|auto_inc_\|auto_box" R/` returns only lines inside the Save observer (Task 3 removes those).
- [ ] **Step 7: Live checks.** `dev/method_tabs/window_check.R` (chromote; start from `dev/auto_tabs/tabs_check.R`; fresh scratch project `~/MitoPilot_scratch/method_tabs/win`, 4 samples, one locked sample given set `go_locked` by SQL, no pipeline run). PASS/FAIL lines to `dev/method_tabs/window_check.txt`:
  1. Fresh project, one sample: tabs read GetOrganelle On, others Off; multi block disabled with hint; no assembler dropdown or top picker in the DOM.
  2. MitoFinder and MitoZ tabs offer `default`; ticking Use MitoFinder gives On at once; ticking Use MitoZ gives Needs attention "Pick an animal group for MitoZ." until a clade is chosen (fields unlocked because the set is new).
  3. With two on: multi block enabled, hint hidden, `multi_reason` "Name the multi-method set."; tab Min assembly length rows hidden; typing `trio` clears the reason. Back to one on: block disabled, tab rows shown.
  4. Tick Use MapToRef: other three unticked. Tick Use GetOrganelle: MapToRef unticked.
  5. Tab Edit on `default` (used by 2 unselected samples): confirm with count 2 naming `GetOrganelle-default`; cancel unticks.
  6. Picker `go_locked` then Edit: locked alert, unticked.
  7. Edit MitoZ CPUs to 7, switch tabs and back: still 7.
  8. No doubled module ids; no element id appears twice in the modal.
  9. Screenshot `dev/method_tabs/window.png` with On, Needs attention, and Off tabs and the multi block enabled.
  Do not press Save.
- [ ] **Step 8: Run** the full suite. Expected: FAIL 0.

---

### Task 3: Save, assignment, and guards

**Files:**
- Modify: `R/app_assemble.R` (Save observer and its confirm observers)
- Modify: `R/auto_assembly.R` only if a small pure helper is extracted
- Test: `tests/testthat/test-auto-assembly.R` (for any extracted helper)

**Interfaces:**
- Consumes: Task 2 ids and helpers; `opts_stored`, `opts_shown`, `opts_name_problem`, `opts_multi_changed`, `auto_tab_changed`, `auto_tab_new_row`, `auto_members_set`, `auto_tabs_save(con, auto_row, member_rows)`, `auto_assign(..., detach)`, `auto_samples_using`, `auto_picked_rerun`, `auto_picked_msg`.
- Produces: `auto_tabs_save` accepts `auto_row = NULL` (writes only member rows) if it does not already.

- [ ] **Step 1: Rewrite Save** as one flow replacing both old branches:
  1. `n_on() == 0`: alert "Turn on at least one method."; return.
  2. Any on tab with state attention: alert title "Check assembly methods", text "<m>: <reason>" per tab; return. With two or more on, non-empty `opts_name_problem(multi_name, "Auto", opts)` or empty `multi_min_len`: same alert with "Multi-method set: <reason>"; return.
  3. Member rows: for each on tab, stored name `opts_stored(short, m, opts)`; saved row or `auto_tab_new_row`; if `auto_tab_changed(tab_vals(m), saved_row)` build the row with the tab's values (whole-number fields as integers; when two or more are on, do not take `min_assembly_length` from the hidden tab input: keep the saved or default value) and collect `setdiff(auto_samples_using(con, stored), selected)` as rerun ids.
  4. One on: target set is that tab's stored name. Two or more on: target is `opts_stored(multi_name, "Auto", opts)`; when `opts_multi_changed(...)`, build the Auto row (existing multi-method row, or a copy of the project `default` row with `assembler = "Auto"`), set `min_assembly_length` from `multi_min_len`, members and next block from `auto_members_set(old_members, member_names, old_next_block %|NA|% 1L)`; if the multi-method set already existed, add `setdiff(auto_samples_using(con, target), selected)` to the rerun ids and mark `multi_others` as that count.
  5. Guards before writing: any rerun id locked -> the existing locked alert; return. If `multi_others > 0` and not yet confirmed: `mp_confirm` (not skippable), title "Change a shared multi-method set", text "<shown name> is also used by <mp_n(n, "sample")> outside the current selection. They will run again with the new settings." plus `auto_picked_msg` when any of them has a pick; on Continue re-enter Save; on Cancel return with nothing written.
  6. Picked samples in the selection (existing detection via `auto_picked_rerun` / `rv$data`): not-skippable confirm before writing. Two or more on: existing `auto_picked_msg` text. One on: "This sample will run again with this one method. Results from the other methods will no longer be offered." (plural for several).
  7. Write: `auto_tabs_save(con, auto_row_or_NULL, member_rows)`; refresh `rv$assemble_opts`.
  8. Assign: `auto_assign(con, selected, target, rerun = unique(rerun_ids), detach = (n_on() == 1))`.
  9. After: existing refresh, unpublished-output notice, toasts (shown names), and the "other samples set to run again" toast.
  Remove every remaining read of the old ids. `grep -rn "input\$assembler\|edit_assemble_opts\|auto_inc_\|auto_GetOrganelle" R/` returns nothing.
- [ ] **Step 2: Unit tests** for anything extracted, and for `auto_tabs_save(con, NULL, member_rows)`.
- [ ] **Step 3: Live checks.** `dev/method_tabs/save_check.R` (start from `dev/auto_tabs/save_check.R`; fresh project `~/MitoPilot_scratch/method_tabs/save`, 5 samples A to E, container `mitopilot:auto-dev`). PASS/FAIL lines to `dev/method_tabs/save_check.txt`; each asserts database rows before and after:
  1. Single method, existing set, nothing changed: Save writes nothing; A unchanged (`assemble_switch` as before).
  2. A to MitoFinder `default` (created in tab): row `MitoFinder-default` assembler MitoFinder; A on it; GetOrganelle `default` untouched.
  3. A to MitoZ new set `fast` with clade: row `MitoZ-fast`.
  4. A to MapToRef `default`: row `MapToRef-default`, assembler MapToRef; same columns as the old window wrote for a MapToRef set.
  5. No method on: alert "Turn on at least one method."; nothing written.
  6. A and B, GetOrganelle `default` plus MitoFinder `default`, multi name `trio`, min length 700: row `Multi-trio` assembler Auto, members `1=default;2=MitoFinder-default`, min length 700; A and B `assemble_opts = Multi-trio`, `auto_set = Multi-trio`, `assemble_switch = 1`.
  7. Reopen A only on `Multi-trio`, add MitoZ `fast`: confirm names `Multi-trio` and 1 sample; cancel writes nothing; continue: members gain block 3; B set to run again.
  8. Reopen A only, change only Min assembly length to 900: same confirm; continue: stored 900; B reruns.
  9. Reopen A only, turn off all but GetOrganelle, Save: A on `default`, `auto_set` NULL; `Multi-trio` row unchanged; B untouched.
  10. Picked sample: by SQL give C `assemble_opts = default`, `auto_set = Multi-trio`, `auto_pick = default`, one candidate row. Open C: picked note shown, three tabs on. Save unchanged: lost-pick confirm; continue: C `assemble_opts = Multi-trio`, pick NULL. Repeat the SQL, open C, turn off all but GetOrganelle, Save: one-method confirm text; continue: C `assemble_opts = default`, `auto_set` NULL, `auto_pick` NULL, no candidate rows, `assemble_switch = 1`.
  11. Shared member edit with a picked sample on another multi-method set: as `dev/auto_tabs` check 9 (strict guard: the picked sample is counted and warned whichever member it picked; make the picked member the OTHER method to prove it).
  12. Locked: lock D (single on `default`); from A tick Edit on GetOrganelle `default`: refused.
  13. Tab with max paths 150 on a brand-new GetOrganelle set `wide`: saves alone; turning on a second method makes that tab Needs attention.
  14. Start a pipeline update for the two samples of check 6 state (rebuild that state first) and confirm both member assembly processes are submitted and output goes to folders named by the stored names; stop only that run.
- [ ] **Step 4: Run** the full suite. Expected: FAIL 0.

---

### Task 4: Shown names, Multi wording, docs, and old-project check

**Files:**
- Modify: `R/app_assemble_utils.R` (`fetch_assemble_data`, `auto_compare_modal`, alerts), `R/app_assemble.R` (table column, messages), `R/auto_assembly.R` (`auto_table_actions`, `auto_picked_msg`, `auto_block_note`, summaries), `R/app_run_pipline.R`, `R/project_consistency.R`, `R/app_assemble_coverage_details.R` (user-visible "Auto" strings only)
- Modify: `NEWS.md`, `README.Rmd`, `vignettes/Assembly-Methods.Rmd`
- Test: `tests/testthat/test-auto-assembly.R` and any test asserting changed strings

- [ ] **Step 1: Shown names.** In `fetch_assemble_data()` keep the stored name in a column the server logic uses and add the shown name; the samples table's assembly options column displays, sorts, and filters by the shown name while every server lookup (`rv$data$assemble_opts`, `rv$updating$assemble_opts`) keeps the stored name. State in the report which column holds which. The compare-and-pick screen shows members by shown name. Toasts and confirms from the options window show shown names.
- [ ] **Step 2: Wording.** Every user-visible "Auto" for this feature becomes "Multi" or "multi-method" ("Auto: n results, pick one" -> "Multi: n results, pick one"; "Run as Auto again" -> "Run as multi-method again"; messages in the run-pipeline and consistency checks likewise). Do not rename identifiers, database values, Nextflow names, or the `auto_candidates` table. `grep -rn "\"[^\"]*Auto[^\"]*\"" R/` afterwards lists only internal values (`== "Auto"`, `'Auto'`, assembler constants); paste that list in the report. Update tests that assert old strings.
- [ ] **Step 3: Docs.** NEWS under `# MitoPilot (development version)`: replace the Auto entries with multi-method wording and describe the new window (tabs per assembler, Use switch, per-method sets shown with a method prefix, multi-method set name when two or more are on). README.Rmd and the vignette: same wording; rewrite the vignette's setup section for the new window. No screenshots. Knit README.md only if README.Rmd changed and the repo keeps them in step by hand (check git history of README.md).
- [ ] **Step 4: Old-project live check.** `dev/method_tabs/legacy_check.R`. Make the old project with the code at `HEAD` so it is truly pre-change: `git worktree` is not allowed; instead `git archive HEAD | tar -x -C <scratch dir>/pkg_head`, `pkgload::load_all` that copy to create project `~/MitoPilot_scratch/method_tabs/legacy` (3 samples), then by SQL add what an old user would have: a MitoFinder set `mf_old`, an Auto set `auto_old` with members `1=default;2=mf_old`, sample A on `auto_old` unpicked (`auto_set = auto_old`), sample B picked (`assemble_opts = default`, `auto_set = auto_old`, `auto_pick = default`), sample C on `default`. Then with the working-tree code, PASS/FAIL to `dev/method_tabs/legacy_check.txt`:
  1. Table shows `Multi-auto_old`, `GetOrganelle-default` for B and C; sorting by that column works.
  2. Open C: GetOrganelle On with `default`; Save unchanged: database byte-identical (dump before and after).
  3. Open A: GetOrganelle and MitoFinder On with `default` and `mf_old`; multi name `auto_old`; Save unchanged: `assemble_opts` table identical; A row identical.
  4. Open B: picked note names `GetOrganelle-default` and `Multi-auto_old`.
  5. In MitoFinder tab the picker lists `mf_old`; typing `mf_old` selects it (no `MitoFinder-mf_old` row is created on Save).
- [ ] **Step 5: Rerun** `dev/method_tabs/window_check.R` and `save_check.R` (texts changed) and fix the scripts' expected strings where wording changed; all PASS.
- [ ] **Step 6: Run** the full suite (FAIL 0) and `R CMD check` on a clean copy of the working tree (`git ls-files` plus untracked product files copied to a temp dir; the repo's `dev/` is too large to build in place): no new ERROR, WARNING, or NOTE compared with the same check on `git archive HEAD`.
