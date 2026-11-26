# MitoPilot CLI Mode, Stage 2 (`mitopilot opts`) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Every setting the app's "Opts" windows can change is changeable from the shell, three ways: one-line commands, a JSON file, and a guided terminal editor.

**Architecture:** One settings registry describes every setting (table, column, type, limits, when it applies, help text). Two Shiny-free writers (save a set, assign a set to samples) are extracted from the app's save observers; the observers and the new `cli_cmd_opts` both call them. The JSON file route and the guided editor are thin layers over the one-line route.

**Tech Stack:** R (>= 4.4), DBI/RSQLite, dplyr, jsonlite, testthat, chromote (app regression).

**Spec:** `tools/cli_mode_design.md` (sections "Command surface", "Shared core", "Settings", "Testing"). Factual map of today's app behaviour, with file and line references: `dev/cli_mode/stage2_settings_map.md` (git-ignored; read the section for the table you are touching).

## Global Constraints

- No new package dependencies. No non-ASCII characters in code. Minimal comments.
- App behaviour for users who never use the command line must not change: same rows written, same alerts, same toasts. Every task that edits an `app_*.R` file ends with the browser click-through of the windows it touched (protocol in `dev/cli_mode/README.md`), before and after, comparing database rows.
- Settings rules live once, in the registry and shared core. No rule may exist only in `cli_*.R`.
- Exit codes: 0 done; 1 error or refused; nothing in `opts` returns 2.
- Any change that makes finished units rerun prints the count and needs confirmation, or `--yes` when stdin is not a terminal (`cli_confirm`).
- Invalid stage, set, key, or value: stop with the valid choices listed, change nothing. All writes of one command happen in one database transaction.
- Refuse every `opts` write while a pipeline run is active on the project (`run_active`).
- User-facing words: "settings", "settings set", "quality checks". Stage names on the command line: `pre`, `assemble`, `blast`, `circularize`, `find-mito`, `annotate`, `curate`, `orf`, `export`.
- Work on branch `cli-mode`. Commit per task, brief messages, no attribution lines, never push.
- NEWS.md entries go under `# MitoPilot (development version)`.

## Review Focus

1. A value the app's widget would have blocked but nothing checks server-side (text where a number is needed, 0 CPUs, `max_target_seqs` 500, identity 150): refused with the allowed range, nothing written.
2. A setting that does not belong to this project (circularize in a reads project, `getOrganelle` in a user-assembly project): refused, valid settings listed. A setting hidden by the current choice (`--getOrganelle` while assembler is MitoFinder): saved, with a one-line note that it has no effect now.
3. A text value that starts with `--` (`fastp`, `mitofinder`, `mitos_opts`): `--fastp="--trim_poly_g --dedup"` works; `--fastp --trim_poly_g` fails with a message showing the `=` form.
4. Locked samples: editing a set used by any locked sample, or assigning a set to a locked sample, is refused naming the samples, and nothing is written for the unlocked ones either.
5. A settings file from another project type, an older version, or hand-edited with a typo: unknown stage or key is an error naming it; missing keys keep their current value; a failure halfway leaves the project untouched.

---

## File Structure

| File | Responsibility |
|---|---|
| `R/opts_registry.R` | `opts_stages()`, `opts_registry()`, `opts_check()`, `opts_derive()` |
| `R/opts_core.R` | `get_opts_set()`, `list_opts_sets()`, `opts_set_users()`, `save_opts_set()`, `assign_opts_set()` |
| `R/cli_opts.R` | `cli_cmd_opts` and its subcommands; file export and apply |
| `R/cli_opts_edit.R` | guided editor |
| `R/cli_commands.R` | `init --settings`, mapping-file set columns, usage text |
| `R/app_assemble.R`, `R/app_assemble_userAsmb.R`, `R/app_assemble_utils_userAsmb.R`, `R/app_annotate.R` | save observers call the shared core |
| `tests/testthat/test-opts-registry.R`, `test-opts-core.R`, `test-cli-opts.R`, `test-cli-opts-file.R`, `test-cli-opts-edit.R` | tests |

Types used throughout: `stage` is one of the nine command-line stage names; `units` is a data.frame `ID, path, scaffold` (annotate-side stages) and `ids` a character vector (assemble-side stages); `values` is a named list keyed by registry `key`.

---

### Task 1: Settings registry, checks, and derived values

**Files:** Create `R/opts_registry.R`, `tests/testthat/test-opts-registry.R`

**Interfaces, produces:**
- `opts_stages(project_type)` -> data.frame, one row per stage valid for `project_type` (`"reads"`, `"userAsmb"`, `"userAnnot"`): `stage`, `table`, `sample_table` (`preprocess`, `assemble`, `annotate`, or NA for export), `switch_stage` (`assemble` or `annotate`, NA for export), `by_unit` (TRUE for annotate, curate, orf).
- `opts_registry(project_type)` -> data.frame, one row per setting: `stage`, `key`, `column` (NA for virtual settings), `type` (`int`, `num`, `flag`, `text`, `choice`), `choices` (list column), `min`, `max`, `when` (R expression as text evaluated against `values`, NA when always shown), `help` (one or two plain sentences).
- `opts_project_type(proj)` -> one of the three type strings, from the object `open_project()` returns.
- `opts_check(stage, values, proj, strict = TRUE)` -> character vector of problems, empty when valid.
- `opts_derive(stage, values, proj, current = NULL)` -> named list of database column values ready to write.

Content rules:
- Registry rows cover every non-key column of every settings table in sections 1 to 9 of the settings map, except `assemble_opts.maptoref_ref`, `assemble_opts.maptoref_topology` (dead), `annotate_opts.ref_dir` (permanently disabled in the app), and `curate_opts.params` (always regenerated from the rule set).
- Virtual settings: `pre` `dedup` (flag); `curate` `custom_db` (text path, empty to turn off).
- `annotate` `run_tools` exists only for `userAnnot`. `assemble` in `userAsmb`/`userAnnot` has only `min_assembly_length` and `join_scaffolds`.
- `export` keys: `fasta_header`, `fasta_header_gene`, `start_aa`, `stop_aa`, `ident_pct`, `aa_alignments`, `gene_export`.
- `min`/`max`: copy the widget limits in the map; where the widget has none use `cpus >= 1`, `memory >= 1`, counts and lengths `>= 0`, percents 0 to 100, fractions 0 to 1.
- `choices`: `assembler`, `maptoref_mapper`, `start_gene` (`MITO_GENE_CHOICES` plus empty), `ref_db` for annotate (free text; no list), curate `target` (`names(RULESET_MAP)`), `genetic_code` (`gcode_choices()` values).
- `when`: the same show/hide conditions the windows use (assembler, mapper, `run_blast`, `remote_blast`, `attempt`, each `use_*` tool switch, `use_orffinder`, `gene_export`).
- `help`: reuse the wording of the window's help text, shortened to plain text. For tool-argument settings end with "See the tool's own help: `mitopilot opts help TOOL`" (tool names as in `inst/tool_help/`).
- `opts_check(strict = FALSE)` returns only the checks the app does today, with the app's current alert text verbatim: MapToRef forbidden characters, taxids pattern, curate target not known, custom curation database not found (`curate_db_fields`), MitoFinder database not found for `find-mito` when `attempt` is on, user-annotation "at least one tool". `strict = TRUE` adds type, range, choice, and unknown-key checks from the registry.
- `opts_derive` holds every rewrite the save observers do today: `dedup` into `fastp` (`.fastp_set_dedup`), `entrez_query` forced to the default unless `remote_blast` and non-blank, blank `maptoref` to the mapper default, blank `maptoref_consensus` to `"-d 3 --min-BQ 20"`, `maptoref_ref`/`maptoref_topology` NA, blank `mitofinder_db` and `start_gene` to NA, `run_tools = 1` outside `userAnnot`, `genetic_code` auto to NA, `custom_db` into `ref_dir`/`ref_db`, flags to integer 0/1. Keys absent from `values` take `current` (the stored row), else the registry default.

- [ ] **Step 1: Write failing tests** in `test-opts-registry.R`, using `local_test_db()` variants for each project type:
  - `registry matches the database`: for each project type and stage, `setdiff(DBI::dbListFields(con, table), c(table, excluded))` equals the non-virtual `column` values.
  - `registry default equals seeded default row`: `opts_derive(stage, list(), proj)` equals the `default` row (`user` for user-assembly `assemble`), column by column.
  - `strict check refuses out of range`: `opts_check("blast", list(max_target_seqs = 500), proj)` and `list(cpus = 0)` for `pre` each return one problem naming the allowed range; `list(cpus = "many")` names the type.
  - `unknown key lists valid keys`: `opts_check("pre", list(cpu = 4), proj)` mentions `cpus`.
  - `wrong project type`: `opts_stages("reads")$stage` has no `circularize`; `opts_registry("userAsmb")` `assemble` keys are exactly `min_assembly_length`, `join_scaffolds`.
  - `app checks verbatim`: taxids `"7711;x"` and MapToRef value containing `'` return the alert strings currently in `R/app_assemble.R`.
  - `derive`: `dedup = TRUE` leaves exactly one `--dedup` and no `--dont_eval_duplication`; `remote_blast = FALSE, entrez_query = "x"` gives `"mitochondrion[Location]"`; `genetic_code = "auto"` gives NA.
- [ ] **Step 2: Run** `Rscript -e 'devtools::test(filter = "opts-registry")'`. Expected: FAIL, functions not found.
- [ ] **Step 3: Implement** the five functions.
- [ ] **Step 4: Run** the same command. Expected: PASS.
- [ ] **Step 5: Commit** `opts: settings registry, checks, derived values`.

---

### Task 2: Shared writers

**Files:** Create `R/opts_core.R`, `tests/testthat/test-opts-core.R`

**Interfaces, consumes:** Task 1 functions; `set_unit_state()`, `stale_assemble_dirs()`, `assemble_out_dir()`, `.sync_sample_genetic_codes()`, `set_export_opts()`, `export_set_last_template()`.

**Interfaces, produces:**
- `list_opts_sets(con, stage, project_type)` -> data.frame `set`, `n_samples` (for export: `active` TRUE/FALSE in place of `n_samples`).
- `get_opts_set(con, stage, name)` -> named list keyed by registry `key` (virtual keys filled: `dedup`, `custom_db`), or NULL when the set does not exist.
- `opts_set_users(con, stage, name)` -> data.frame of the units or IDs using the set, with `locked` (logical) and `finished` (switch is 2 or locked).
- `save_opts_set(con, stage, name, cols)` -> the row written. `cols` is the output of `opts_derive`. Upserts by set name. For `curate`: also writes `params` as `jsonlite::toJSON(params_<target>(), auto_unbox = TRUE)` with a bound parameter (not string interpolation); stored text must be identical to what the app writes today. For `export`: headers go to row `name`; the five export options always go to row `default` (today's behaviour).
- `assign_opts_set(con, stage, name, units)` -> list `assigned` (rows updated) and `no_output` (IDs whose new assembly set has no output folder; assemble stage only). Sets the set column and the stage switch to 1 on exactly the rows the app updates today (map sections 1 to 8, "Save, exactly"), runs `.sync_sample_genetic_codes()` for `curate`. For `export`: sets the project's active template, `units` ignored. Does not check locks; callers do, with `opts_set_users()`.
- `valid_opts_set_name(x)` -> TRUE when `x` matches `^[A-Za-z0-9._-]+$`.

- [ ] **Step 1: Write failing tests** (fixtures from `helper-cli.R`):
  - `save then get round-trips` for every stage and project type.
  - `curate params identical to app`: after `save_opts_set` the `params` text equals `as.character(jsonlite::toJSON(params_fish_mito(), auto_unbox = TRUE))`; a set named `o'brien` saves without error.
  - `assign pre resets assemble switch`: `preprocess.pre_opts` changes, `assemble.assemble_switch` is 1, `annotate` untouched.
  - `assign annotate-side is per unit`: only the given `(ID, path, scaffold)` rows change.
  - `assign curate syncs genetic code`: sample moved to a set with `genetic_code = 5` gets `samples.genetic_code == 5`.
  - `assign assemble reports missing output`: ID with output under the old set name appears in `no_output`.
  - `export options stay on default row`: saving `start_aa = 7` under name `lab` changes row `default`, and row `lab` holds only headers.
  - `opts_set_users flags locked and finished`.
  - `valid_opts_set_name`: `"a b"`, `"a/b"`, `"o'b"` FALSE; `"fast_v2.1"` TRUE.
- [ ] **Step 2: Run** `Rscript -e 'devtools::test(filter = "opts-core")'`. Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run.** Expected: PASS.
- [ ] **Step 5: Commit** `opts: shared save and assign functions`.

---

### Task 3: Reads-project app windows call the shared core

**Files:** Modify `R/app_assemble.R` (save observers at about 724-782, 1031-1151, 1280-1352)

**Interfaces, consumes:** `opts_check(strict = FALSE)`, `opts_derive`, `save_opts_set`, `assign_opts_set`.

In each of the three save observers (pre-processing, assembly, reference search) replace the inline check, value rewrite, `rows_upsert`, and `rows_update` blocks with the shared calls. Keep unchanged: every `req()`, the "Edit" checkbox gate, the selection and lock guards, `rv` refresh, `removeModal()`, triggers, toasts, and the "No assembly output for this parameter set" alert (now fed by `no_output`).

- [ ] **Step 1: Baseline click-through** on the unmodified code. On a scratch copy of the reads test project (state: some samples assembled, one locked), for each of the three windows do: (a) reassign selected samples to an existing set without editing, (b) type a new set name, change two values, save, (c) tick Edit on a set shared with samples outside the selection, confirm, change one value, save, (d) the same with a locked outsider (expect the block), (e) one invalid entry per window that has a check (taxids `7711;x`; MapToRef text with a quote). Dump the settings table, `preprocess`, `assemble`, `annotate` after each action. Add the action script as `dev/cli_mode/actions_s2_reads.R`.
- [ ] **Step 2: Rewire** the three observers.
- [ ] **Step 3: Repeat the click-through**; diff dumps against baseline with `dev/cli_mode/diff.R`. Expected: no differences in rows; same alert and toast text.
- [ ] **Step 4: Run** `Rscript -e 'devtools::test()'`. Expected: no new failures.
- [ ] **Step 5: Commit** `app: assemble settings windows use shared save functions`.

---

### Task 4: User-assembly app windows call the shared core

**Files:** Modify `R/app_assemble_userAsmb.R` (748-806, 809-857, 974-1011, 1117-1176), `R/app_assemble_utils_userAsmb.R` (`opts_modal_server`, 162-249)

Same replacement as Task 3 for pre-processing, find mitogenome, circularize, and reference search. `opts_modal_server`'s shared reassign block calls `assign_opts_set`.

- [ ] **Step 1: Baseline click-through** on scratch copies of the user-assembly test project, once with raw reads and once created with no raw data: actions (a) to (d) of Task 3 for each window present, plus (e) find mitogenome turned on with a database path that does not exist (expect the block). Script: `dev/cli_mode/actions_s2_userasmb.R`.
- [ ] **Step 2: Rewire.**
- [ ] **Step 3: Repeat and diff.** Expected: no differences.
- [ ] **Step 4: Run** the whole suite. Expected: no new failures.
- [ ] **Step 5: Commit** `app: user-assembly settings windows use shared save functions`.

---

### Task 5: Annotation app windows call the shared core

**Files:** Modify `R/app_annotate.R` (1196-1270, 1435-1525, 1612-1653)

Same replacement for annotation, curation, and ORF finder windows. The curation observer's string-built `UPDATE` goes away (now inside `save_opts_set`).

- [ ] **Step 1: Baseline click-through** on a scratch reads project with annotated samples (one annotation locked, one sample with two units) and on a user-annotation project: actions (a) to (d) for each window, plus (e) curation: switch rule set, set genetic code to a number, save, and check `samples.genetic_code`; custom curation database with a bad path (expect the block); user-annotation project: run tools on with every tool off (expect the warning). Compare the stored curation `params` text byte for byte. Script: `dev/cli_mode/actions_s2_annotate.R`.
- [ ] **Step 2: Rewire.**
- [ ] **Step 3: Repeat and diff.** Expected: no differences.
- [ ] **Step 4: Run** the whole suite. Expected: no new failures.
- [ ] **Step 5: Commit** `app: annotation settings windows use shared save functions`.

---

### Task 6: One-line commands

**Files:** Create `R/cli_opts.R`, `tests/testthat/test-cli-opts.R`; modify `R/cli_main.R` (usage text, dispatch already generic)

**Interfaces, produces:** `cli_cmd_opts(args)` dispatching on the first positional argument:

```
mitopilot opts list [STAGE]
mitopilot opts show STAGE [SET] [--json]
mitopilot opts set STAGE SET [--from SET] [--KEY VALUE ...] [--yes]
mitopilot opts assign STAGE SET (--samples A,B,... | --all) [--yes]
mitopilot opts help TOOL
```

and internal `cli_opts_change(proj, stage, name, values, from = NULL, yes = FALSE)` and `cli_opts_assign(proj, stage, name, units, yes = FALSE)` used by Tasks 7 and 8. Both return invisibly the number of units requeued and do the lock, run-active, and confirmation handling.

Behaviour:
- `list`: one block per stage: set names and sample counts. `show` without SET shows the set most samples use. `show` prints key, value, default, and marks settings that have no effect under the current choices; `--json` prints the `get_opts_set` list.
- `set` flags are generated from the registry for that stage: `--KEY` matches registry keys ignoring case and treating `-` and `_` alike; `flag` settings accept `--KEY`, `--no-KEY`, `--KEY=yes|no`.
- `set` on a name that does not exist creates it from `--from` (default: `default`, or `user` for user-assembly `assemble`). New names must pass `valid_opts_set_name`. New `assemble` sets are refused in user-assembly projects.
- `set` on an existing set that samples use: refused if any user is locked, naming them and suggesting a copy (`opts set STAGE NEWNAME --from SET ...` then `opts assign`); otherwise all users are requeued, after confirmation when any is finished.
- `set` with no `--KEY` on an existing set prints it and changes nothing.
- `assign`: set must exist; refused if any target is locked (message names them and `mitopilot requeue`); confirmation when any target is finished; for `assemble`, lists samples that have no output under the new set. `assign export NAME` makes NAME the active header template and needs no samples.
- Curation: `--target X` refreshes the rule thresholds for X; the message says so.
- `help TOOL` prints `read_tool_help(TOOL)`; unknown tool lists the bundled names.

- [ ] **Step 1: Write failing tests** (call `cli_cmd_opts()` on fixtures; `withr::local_options` to force non-interactive):
  - `set creates a copy of default with one change`; `--from` an unknown set fails listing sets.
  - `set parses flag forms`: `--no-run-blast`, `--run-blast=no`, `--Run_Blast` all store 0.
  - `text starting with dashes`: `--fastp=--trim_poly_g` stores it; `c("--fastp", "--trim_poly_g")` fails and the message contains `--fastp="`.
  - Review Focus 1, 2, and 4 as written, each asserting the database is unchanged (compare table dumps).
  - `editing a used set requeues its users`: with `--yes`, users' switch is 1; without `--yes` non-interactive: `mitopilot_needs_confirm`, nothing changed.
  - `assign --all` and `assign --samples`: unknown sample fails naming it; annotate-side assign with a sample name covers all its units.
  - `assign export lab` sets the active template; `show export --json` parses and has seven keys.
  - `refused while a run is active`.
  - `show --json` output parses with `jsonlite::fromJSON`.
- [ ] **Step 2: Run** `Rscript -e 'devtools::test(filter = "cli-opts")'`. Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run.** Expected: PASS.
- [ ] **Step 5: Commit** `cli: opts list, show, set, assign`.

---

### Task 7: Settings file, `init --settings`, mapping-file columns

**Files:** Modify `R/cli_opts.R`, `R/cli_commands.R` (`cli_cmd_init`: replace the `--settings` stub at about lines 36 and 50); create `tests/testthat/test-cli-opts-file.R`

**Interfaces, produces:**

```
mitopilot opts export [FILE]          # stdout when FILE is omitted
mitopilot opts apply FILE [--dry-run] [--yes]
mitopilot init ... --settings FILE
```

File format (pretty-printed JSON):

```json
{
  "mitopilot": "<package version>",
  "project_type": "reads",
  "quality_checks": { "min_coverage": 10, "accept_linear": false },
  "export_template": "default",
  "sets": { "pre": { "default": { "cpus": 4, "memory": 16, "fastp": "..." } }, "assemble": { } },
  "assignments": [ { "ID": "S1", "pre": "default", "assemble": "default", "annotate": "default" } ]
}
```

- `sets` holds registry keys only (no virtual keys, no curation thresholds). `assignments` has one row per sample; a sample whose units use different annotate-side sets gets one row per unit with `path` and `scaffold` added.
- `apply`: validates the whole file first (`opts_check` strict, set names, stage and key names, assignment targets exist in the file or the project); prints the change list (sets added, per-set `key: old -> new`, samples reassigned, finished units that will rerun, samples in the file that are not in the project); `--dry-run` stops there with exit 0; otherwise confirms and applies everything in one transaction through `cli_opts_change` and `cli_opts_assign`. Sets and samples absent from the file are left alone; nothing is ever deleted. `project_type` mismatch is an error. Samples not in the project are skipped and listed.
- `init --settings FILE`: file is validated before the project is created; applied right after creation with no confirmation (nothing has run). `assignments` may be empty or absent.
- Mapping file at `init`: optional columns named `pre_opts`, `assemble_opts`, `blast_opts`, `circularize_opts`, `find_mito_opts`, `annotate_opts`, `curate_opts`, `orf_opts` assign sets per sample. Every named set must be `default` or defined in `--settings`, checked before the project is created. The implementer confirms `new_project*()` tolerates the extra columns and strips them before the call if it does not.

- [ ] **Step 1: Write failing tests:**
  - `export then apply on the same project is a no-op`: change list empty, exit 0, tables unchanged.
  - `export from A, apply to fresh B`: `opts export` of B afterwards equals A's file apart from samples not shared.
  - Review Focus 5: unknown stage `asemble`, unknown key `cpu`, `project_type` mismatch each fail naming the item; a file valid except for its last set leaves the database unchanged.
  - `--dry-run` prints `cpus: 4 -> 8` and writes nothing.
  - `apply` that edits a set with finished users needs `--yes` when non-interactive.
  - `init --test reads --n 2 --settings FILE` creates the project with the file's sets and quality checks.
  - `mapping column assigns a set`: mapping with `assemble_opts = fast` and a settings file defining `fast`; mapping naming an undefined set fails before any folder is created.
- [ ] **Step 2: Run** `Rscript -e 'devtools::test(filter = "cli-opts-file")'`. Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run.** Expected: PASS.
- [ ] **Step 5: Commit** `cli: settings file export and apply, init --settings`.

---

### Task 8: Guided editor

**Files:** Create `R/cli_opts_edit.R`, `tests/testthat/test-cli-opts-edit.R`; modify `R/cli_opts.R` (dispatch `edit`)

**Interfaces, consumes:** `cli_ask`, `cli_readline`, `cli_confirm`, `cli_opts_change`, `cli_opts_assign`, registry.

```
mitopilot opts edit [STAGE]
```

Flow, all through `cli_readline` so tests can script it:
1. Stage menu (numbered, only stages valid for the project; skipped when STAGE is given).
2. Set menu: existing sets with sample counts, plus "new set" (asks name, and which set to copy).
3. Settings list, numbered: name, current value, default. Settings whose `when` is false are not listed, and appear as soon as a pending change makes them apply. Pending changes are marked.
4. Picking a number: prints help, allowed choices or range, asks for the value. Empty input keeps the value. `?` reprints help. Invalid input prints the problem from `opts_check` and asks again. For tool-argument settings, `??` prints the tool's own help.
5. `s` save: prints the change list and the number of samples that will rerun, confirms, saves through `cli_opts_change`, then prints the equivalent one-line command. For a new set, asks whether to assign it to samples now (all, a typed list, or none).
6. `q` quit: confirms when changes are pending. Nothing is written before step 5.

Without a terminal (`!cli_is_interactive()`): exit 1 with a message pointing to `opts set` and `opts apply`.

- [ ] **Step 1: Write failing tests** with a scripted `cli_readline` (mock via `testthat::local_mocked_bindings`):
  - `edit pre, change cpus, save`: database updated; output contains `mitopilot opts set pre default --cpus 8`.
  - `hidden settings appear`: in `assemble`, `maptoref_mapper` is not listed until `assembler` is set to `MapToRef`.
  - `invalid value asks again`: `0` for cpus then `8`; one prompt repeat, final value 8.
  - `quit with pending changes writes nothing`.
  - `new set copied from default, assigned to typed samples`.
  - `refuses without a terminal`.
  - `printed command reproduces the edit`: run the printed command on a second fixture; `get_opts_set` equal.
- [ ] **Step 2: Run** `Rscript -e 'devtools::test(filter = "cli-opts-edit")'`. Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run.** Expected: PASS.
- [ ] **Step 5: Commit** `cli: guided settings editor`.

---

### Task 9: Real-run proof and docs

**Files:** Modify `vignettes/Command-Line.Rmd` (new "Settings" section: the three routes, stage names, the `=` form for values starting with `--`, what reruns), `NEWS.md`, `README.Rmd`/`README.md` only if they list commands; add `dev/cli_mode/e2e_s2.sh`

- [ ] **Step 1: End-to-end on a scratch reads test project** (`init --test reads --n 3`): `opts set pre lowmem --memory 8 --cpus 2`, `opts assign pre lowmem --samples <one sample>`, `opts set blast default --max-target-seqs 3 --yes`, `opts export s.json`, `mitopilot run assemble`. Expected: the pre-processing task for that sample ran with 2 CPUs and 8 GB (check its `.command.run` in `work/`), reference search kept at most 3 hits per assembly in the database, the other samples used defaults.
- [ ] **Step 2: Second project from the file:** `init --test reads --n 3 --settings s.json`; `opts export` equals `s.json` apart from sample names.
- [ ] **Step 3: Guided editor by hand** in a real terminal (`script -qc` session): change the assembler to MitoFinder on a new set, save, run the printed command on the second project, compare `opts show --json`.
- [ ] **Step 4: Open the app** on the first project: the three assembly settings windows show the sets and values the command line wrote; save one window unchanged and confirm no value drifts.
- [ ] **Step 5: Write docs and NEWS.** Run `Rscript -e 'devtools::test(reporter = "summary")'` and `Rscript -e 'devtools::document()'`. Expected: no new failures, no new warnings.
- [ ] **Step 6: Commit** `cli: settings docs`.
