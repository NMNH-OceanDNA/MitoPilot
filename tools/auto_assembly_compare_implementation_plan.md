# Multi-method Compare Checks and Suggested Pick Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Save quality checks and a reference alignment for every multi-method candidate in the pipeline, and use them in the "Compare and pick" window to show a suggested pick with caution notes.

**Architecture:** Pure R functions compute repeats, coverage, error, length, and a gene-free alignment per candidate unit. A new containerized pipeline step calls them per unit and a driver-side JDBC step writes the results in one transaction. A pure ranking function turns saved checks plus the expected shape into an ordered list; the compare window renders it and embeds the existing synteny viewer.

**Tech Stack:** R (Biostrings, pwalign, DBI/RSQLite, shiny, reactable), Nextflow DSL2 with nf-sqldb, SQLite, existing `inst/app/www/synteny.js`.

**Spec:** `tools/auto_assembly_compare_design.md`. Read it first; this plan argues from it.

## Global Constraints

- Branch `assembly-auto-mode`. Never push. Commit only where a step says so; brief titles, no attribution trailers of any kind.
- ASCII only in code. Minimal comments. Laziest working solution, narrow scope.
- Users see "Multi" or "multi-method", never "Auto". Internal names keep `auto_`.
- No automatic or bulk picking. No annotation or scaffold joining before a pick.
- Expected shape comes only from the compare-window switch (`assemble_opts.auto_shape`). Never from `curate_opts.linear_complete`; never guessed from the relative. No prompt when the relative is linear.
- A failed checks step must never fail or stall a sample.
- Pipeline DB writes: driver-side JDBC `exec` process, one transaction per unit, modeled on `record_assembly` in `inst/nextflow/modules/assemble_workflow.nf`. No paired `sqlInsert` operators.
- `channel.fromQuery` snapshots the database at session start and cannot see writes from the same run. Every input to the new step must arrive through channels and files.
- Old projects must open: schema changes go in `R/init_db.R`, `R/init_db_userAsmb.R` (if it creates `assemble_opts`), and `R/backwards_compatibility.R` (follow the `auto_candidates` block near line 1512 and the gap check near line 2453).
- Never write to the main benchmarking folder. Scratch project: `~/MitoPilot_scratch/auto_e2e/fan2`.
- Run tests with `Rscript -e 'devtools::test(filter = "<name>")'`.

## Review Focus

1. Sequence shorter than the word size, or all N: repeat finder returns zero blocks, no error. (Task 1)
2. Depth missing, all zero, or all NA: checks come back NA, ranking treats NA as "not available", never as a caution and never as an error. (Tasks 2, 4)
3. Project with no `auto_checks` table or rows (old project, or run made before this feature): compare window opens and works as it does today, with "checks not available". (Tasks 3, 6)
4. Candidate on the reverse strand, or starting at a different point of the circle than the reference: alignment still spans the genome and stores the right strand and rotation. (Task 2)
5. Fully cached rerun after the new step exists: sample ends at state 2, no "database is locked". (Task 7)

---

## File Structure

- Create `R/auto_checks.R`: repeat finder, unit checks, sequence rotation, pipeline entry point, cutoff constants, ranking.
- Create `inst/nextflow/modules/auto_checks.nf`: the two processes.
- Modify `inst/nextflow/main.nf`: wire the step into both assembly entry flows that run multi-method samples (see the two `BLAST_REF_FETCH` calls at lines 43 and 106; confirm which serve multi-method).
- Modify `R/init_db.R`, `R/backwards_compatibility.R`: table and column.
- Modify `R/auto_assembly.R`: summary gains checks.
- Modify `R/app_assemble_utils.R` (`auto_compare_modal`), `R/app_assemble.R` (lines about 1390 to 1410): window and wiring.
- Modify `R/app_run_pipline.R` (`MITOPILOT_PROCESS_ORDER`), `R/help_utils.R`, `NEWS.md`.
- Tests: `tests/testthat/test-auto-checks.R`, `test-auto-rank.R`, additions to `test-auto-assembly.R` and `test-auto-pipeline-nf.R`.

---

### Task 1: Repeat finder

**Files:**
- Create: `R/auto_checks.R`
- Test: `tests/testthat/test-auto-checks.R`

**Interfaces:**
- Produces: `auto_repeat_blocks(seq, circular = FALSE, k = 20L, min_block = 50L)` returning a data.frame with integer columns `start`, `end` (1-based, inclusive, on the given sequence; a block that crosses the origin of a circular sequence has `end > nchar(seq)`), zero rows when none. Rows sorted by `start`, non-overlapping.

- [ ] **Step 1: Write failing tests**

Build sequences with `set.seed(1)` and `paste(sample(c("A","C","G","T"), n, TRUE), collapse = "")`.

```r
test_that("random sequence has no repeat blocks", {
  expect_equal(nrow(auto_repeat_blocks(rnd(5000))), 0)
})
test_that("tandem repeat is found", {            # 3 copies of a 120 bp unit at 1001
  b <- auto_repeat_blocks(paste0(rnd(1000), strrep(u120, 3), rnd(1000)))
  expect_equal(nrow(b), 1); expect_lte(abs(b$start - 1001), 20); expect_gte(b$end - b$start + 1, 340)
})
test_that("dispersed copy gives two blocks", {   # same 200 bp at 501 and 3001
  expect_equal(nrow(auto_repeat_blocks(dispersed)), 2)
})
test_that("inverted copy is found", {            # 200 bp and its reverse complement
  expect_equal(nrow(auto_repeat_blocks(inverted)), 2)
})
test_that("origin-spanning repeat needs circular", {  # last 150 bp == first 150 bp region split across ends
  expect_equal(nrow(auto_repeat_blocks(wrap, circular = FALSE)), 0)
  expect_gte(nrow(auto_repeat_blocks(wrap, circular = TRUE)), 1)
})
test_that("short and all-N input are safe", {
  expect_equal(nrow(auto_repeat_blocks("ACGT")), 0)
  expect_equal(nrow(auto_repeat_blocks(strrep("N", 500))), 0)
})
```

Design `wrap` so the repeated word run exists only when the end is joined to the start (a 150 bp unit whose second copy is split 75/75 across the two ends, first copy in the middle).

- [ ] **Step 2: Run, expect fail** (`filter = "auto-checks"`, "could not find function").

- [ ] **Step 3: Implement `auto_repeat_blocks`**

Approach: for circular input append the first `k - 1` bases. Take all `k`-mers of the sequence and of its reverse complement (map reverse-complement positions back to forward coordinates), drop words containing N, flag positions whose word occurs more than once (`duplicated()` both directions on the forward set, plus forward words present in the reverse-complement set at a different location; a palindromic word matching only itself does not count). Merge flagged start positions closer than `k` into runs, extend each run's end by `k - 1`, drop runs shorter than `min_block`.

- [ ] **Step 4: Run, expect pass.**
- [ ] **Step 5: Commit** `Add repeat block finder for multi-method checks`.

---

### Task 2: Unit checks, gene-free rotation, pipeline entry point

**Files:**
- Modify: `R/auto_checks.R`
- Test: `tests/testthat/test-auto-checks.R`

**Interfaces:**
- Consumes: `auto_repeat_blocks()`; `compute_blast_ref_alignment(assembly_seq, ref_seq, rotation, output_file, sample_rotation)` in `R/blast_ref_utils.R` (writes a one-row CSV: aligned_sample, aligned_ref, rotation, ref_length, ref_start, strand, sample_rotation).
- Produces:
  - `AUTO_CHECK`: named list of cutoffs, `list(k = 20L, min_block = 50L, repeat_note = 100L, spike = 1.5, len_ok = 0.05, len_bad = 0.20, cv = 0.5, low = 0.2, high = 3, err_pos = 0.05, err_mean = 0.01)`.
  - `auto_unit_checks(seq, topology, depth, error, ref_length = NA, ref_topology = NA)` returning a one-row data.frame with columns `ref_length` (int), `ref_complete` (0/1, 1 when `ref_topology == "circular"`), `length_diff` (int, unit length minus ref length, NA without a ref), `repeat_bp`, `repeat_max` (int), `repeat_blocks` (chr, `"start-end;start-end"`, `""` when none), `repeat_spike` (0/1: any block of at least `repeat_note` bp whose median depth exceeds `spike` times the unit median), `depth_cv` (sd/mean), `depth_low` (positions under `low` times median), `depth_high` (positions over `high` times median), `error_mean`, `error_high` (positions over `err_pos`). `depth` and `error` are numeric vectors, one per base; NA, empty, or zero-mean depth gives NA for every depth and error column and `repeat_spike = 0`.
  - `auto_seq_rotation(sample_seq, ref_seq)` returning `list(rotation = <int>, sample_rotation = 0L)`: the 0-based offset to rotate the reference so it starts where the sample starts. 0 when no anchor is found.
  - `compute_auto_checks(fasta, coverage_csv, ref_seq_file = NULL, ref_topology = NA, checks_file, alignment_file)` (exported, roxygen `@export`): reads one unit's sequence and topology from `fasta` (header format `"<id>.<path>.<scaffold> <topology>"`), depth and error from the coverageStats CSV (`Position`, `Depth`, `ErrorRate`), writes `checks_file` (the one-row data.frame as CSV) and, when a reference is given, `alignment_file` via `compute_blast_ref_alignment`. Without a reference no alignment file is written. Wrapped so any error still writes a checks CSV with NA values.

  Known ceiling, mark with a `ponytail:` comment: "complete relative" is judged by circular topology only, because the relative's title is not stored. Upgrade path: store the GenBank definition line at fetch time.

- [ ] **Step 1: Write failing tests**

```r
test_that("unit checks report length, repeats, coverage, and error", {
  s <- paste0(rnd(1000), strrep(u120, 3), rnd(1000))
  d <- rep(100, nchar(s)); d[1001:1360] <- 300
  x <- auto_unit_checks(s, "circular", d, rep(0.001, nchar(s)), ref_length = 2300L, ref_topology = "circular")
  expect_equal(x$length_diff, nchar(s) - 2300L)
  expect_equal(x$ref_complete, 1); expect_gte(x$repeat_max, 340); expect_equal(x$repeat_spike, 1)
  expect_gt(x$depth_cv, 0); expect_equal(x$error_high, 0)
})
test_that("no reference and no depth are safe", {
  x <- auto_unit_checks(rnd(2000), "linear", numeric(0), numeric(0))
  expect_true(is.na(x$length_diff)); expect_true(is.na(x$depth_cv)); expect_equal(x$repeat_bp, 0)
})
test_that("rotation is found without genes, on either strand", {
  ref <- rnd(6000); k <- 2500
  smp <- paste0(substr(ref, k + 1, 6000), substr(ref, 1, k))
  expect_lte(abs(auto_seq_rotation(smp, ref)$rotation - k), 5)
  rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(smp)))
  expect_false(is.null(auto_seq_rotation(rc, ref)$rotation))
})
test_that("entry point writes checks, and an alignment only with a reference", {
  # write a FASTA + coverage CSV + ref file to tempdir, call compute_auto_checks twice
  # with ref: both files exist; alignment CSV has 1 row, strand "+", identity near 100%
  # without ref: checks file exists with NA length_diff; no alignment file
  # garbage fasta path: checks file still written, all NA
})
```

Write the fourth test in full with real temp files.

- [ ] **Step 2: Run, expect fail.**
- [ ] **Step 3: Implement.** Rotation approach: take the sample's first 200 bp (and, failing that, the first 200 bp of its reverse complement, then windows further in) and locate it in the reference with `Biostrings::matchPattern(..., max.mismatch = 20, with.indels = FALSE)`; the first hit's start minus 1 is `rotation` (for a reverse-strand hit, the offset that puts the hit's end at the reference start, so the strand-aware aligner sees a collinear pair). `compute_blast_ref_alignment` already tries both strands.
- [ ] **Step 4: Run, expect pass. Also run `filter = "blast-ref-alignment"` to confirm nothing moved.**
- [ ] **Step 5: `devtools::document()`, then commit** `Add per-unit checks and gene-free alignment for multi-method candidates`.

---

### Task 3: Schema

**Files:**
- Modify: `R/init_db.R` (next to `auto_candidates`, line about 367), `R/backwards_compatibility.R` (lines about 215, 1512 to 1535, 2453), `R/init_db_userAsmb.R` only if it defines `assemble_opts` columns for multi-method.
- Test: `tests/testthat/test-auto-assembly.R`

**Interfaces:**
- Produces: table `auto_checks (ID TEXT NOT NULL, path INTEGER NOT NULL, scaffold INTEGER NOT NULL, accession TEXT, ref_length INTEGER, ref_complete INTEGER, length_diff INTEGER, repeat_bp INTEGER, repeat_max INTEGER, repeat_blocks TEXT, repeat_spike INTEGER, depth_cv REAL, depth_low INTEGER, depth_high INTEGER, error_mean REAL, error_high INTEGER, time_stamp INTEGER, PRIMARY KEY (ID, path, scaffold))`; column `assemble_opts.auto_shape TEXT` (NULL means circular).

- [ ] **Step 1: Failing tests:** a new project has the table and the column; `backwards_compatibility()` on a project with both dropped adds them and reports the gap beforehand; `auto_pick_candidate()` on a sample with `auto_checks` rows for two blocks leaves only the picked block's rows (it already deletes from every table with `ID` and `path`; the test pins that).
- [ ] **Step 2: Run, expect fail.**
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run `filter = "auto-assembly"`, expect pass.**
- [ ] **Step 5: Commit** `Add auto_checks table and expected shape column`.

---

### Task 4: Ranking

**Files:**
- Modify: `R/auto_checks.R`
- Test: `tests/testthat/test-auto-rank.R`

**Interfaces:**
- Consumes: `AUTO_CHECK`.
- Produces: `auto_rank(units, shape = "circular")`. `units`: one row per usable unit with columns `set`, `order` (member order, 1 first), `path`, `scaffold`, `topology`, `length`, plus the `auto_checks` columns (all NA when a unit has no checks row). Returns one row per `set`, best first: `set`, `rank`, `suggested` (TRUE on row 1 only), `path` (the representing path), `shape_ok`, `len_band` (`"ok"`, `"caution"`, `"bad"`, or NA when skipped), `notes` (chr, phrases joined with `"; "`).

Rules (spec, "Ranking"), in comparison order: shape, length band, repeats (none, block of at least `repeat_note` bp, block with spike), coverage (`depth_cv > cv`), error (`error_mean > err_mean`), then `order`. Per path: scaffolds summed for length, never circular when more than one scaffold, note `"in N pieces"`, repeat and coverage and error taken as the worst across its scaffolds. Per set: the best path represents it. Length is skipped for the whole sample (all `len_band` NA) when any ranked unit's relative is missing or has `ref_complete != 1`; note `"closest relative may be partial"` or `"no relative to compare"`. NA checks never count as a caution; a set with no checks at all gets note `"checks not available"`. When rows 1 and 2 are equal on every check, row 1 gets `"similar to <set 2>"`.

Note phrases, exact: `"not circular"`, `"circular, expected linear"`, `"<p>% longer than closest relative"` / `"<p>% shorter than closest relative"` (band caution or bad, p rounded to whole percent), `"<x> kb repeat block"` (one decimal) or `"<n> bp repeat block"` under 1 kb, `"repeat block with depth spike"`, `"uneven coverage"`, `"high error rate"`.

- [ ] **Step 1: Failing tests, one per rule:**

```r
# helper u(set, order, topology = "circular", length = 16500, ...) builds a one-unit row with clean checks, ref 16500 complete
test_that("circular beats linear by default", { ... expect_equal(r$set[1], "b") })
test_that("linear expected: circular earns nothing and is flagged", {
  r <- auto_rank(rbind(u("a", 1, "circular"), u("b", 2, "linear")), shape = "linear")
  expect_equal(r$set[1], "a")                          # tie on shape, order decides
  expect_match(r$notes[r$set == "a"], "circular, expected linear")
})
test_that("length band beats exact difference", {      # a: +0.5% with spike repeat, b: +1% clean
  expect_equal(r$set[1], "b")
})
test_that("over 20 percent is bad and loses to a clean linear only on shape tie", { ... })
test_that("repeat with spike is worse than plain repeat is worse than none", { ... })
test_that("coverage then error break remaining ties", { ... })
test_that("partial relative skips length and says so", {
  expect_true(all(is.na(r$len_band))); expect_match(r$notes[1], "closest relative may be partial")
})
test_that("no relative skips length", { expect_match(r$notes[1], "no relative to compare") })
test_that("several paths: best path represents the set", { expect_equal(r$path[r$set == "a"], 102) })
test_that("several scaffolds: summed, not circular, noted", { expect_match(r$notes[1], "in 2 pieces") })
test_that("exact tie goes to earlier order with a similar note", { expect_match(r$notes[1], "similar to b") })
test_that("missing checks never count against a candidate", { expect_match(r$notes, "checks not available") })
test_that("one usable candidate is always suggested", { expect_true(r$suggested[1]) })
```

Fill each `...` with concrete `u()` rows and assertions on `set[1]` and `notes`.

- [ ] **Step 2: Run, expect fail.**
- [ ] **Step 3: Implement** (score each set as an integer vector, order with `do.call(order, ...)`).
- [ ] **Step 4: Run, expect pass.**
- [ ] **Step 5: Commit** `Add ranking for multi-method candidates`.

---

### Task 5: Pipeline step

**Files:**
- Create: `inst/nextflow/modules/auto_checks.nf`
- Modify: `inst/nextflow/main.nf`, `R/app_run_pipline.R`
- Test: `tests/testthat/test-auto-pipeline-nf.R`

**Interfaces:**
- Consumes: `MitoPilot::compute_auto_checks()` (Task 2), table `auto_checks` (Task 3), existing `blast_ref_alignment`.
- Produces: processes `auto_checks` and `write_auto_checks`; rows in `auto_checks` and `blast_ref_alignment` for every usable multi-method unit.

Read first: `assemble_workflow.nf` emits (lines about 669 to 700, `member_ok`, `recorded`), `coverage_workflow` emit `cov_files`, `BLAST_GENBANK.out.scaffold_map` (`id, path, scaffold, accession`), `BLAST_REF_FETCH` internals (`ref_out`, keyed `(id, accession)` with the sequence file), `blast_ref_align.nf` (directive pattern for a containerized R step without an `opts` input), and `record_assembly` (driver-side JDBC pattern).

- [ ] **Step 1: Failing static tests** in the style already used in `test-auto-pipeline-nf.R`: `auto_checks.nf` defines both processes; `write_auto_checks` has `executor 'local'`, `maxForks 1`, `errorStrategy 'ignore'`, and sets autocommit off with one commit; `main.nf` includes and calls them; `"auto_checks"` and `"write_auto_checks"` are in `MITOPILOT_PROCESS_ORDER`.
- [ ] **Step 2: Run, expect fail.**
- [ ] **Step 3: `auto_checks` process.** Container and resource directives copied from `blast_ref_align` (reuse `params.blast_ref_align.*`; no new config keys). `errorStrategy 'ignore'`. Input: `tuple val(id), val(path), val(scaffold), val(accession), path(fasta), path(coverage_csv), path(ref_seq), val(ref_topology)` where a missing reference is passed as an empty placeholder file and `accession` as `''`. Output: `tuple val(id), val(path), val(scaffold), val(accession), path("checks.csv"), path("alignment.csv", optional: true)`. Script: one `Rscript -e "MitoPilot::compute_auto_checks(...)"` call.
- [ ] **Step 4: `write_auto_checks` process.** Driver-side `exec`, same class loading and `busy_timeout=30000` as `record_assembly`. In one transaction: `INSERT OR REPLACE INTO auto_checks` from `checks.csv`, and, when `alignment.csv` exists and has a row, `INSERT OR REPLACE INTO blast_ref_alignment` (same column order the existing `BLAST_REF_ALIGN` workflow writes). Rollback on error.
- [ ] **Step 5: Wiring in `main.nf`.** Build the input for multi-method samples only: one item per unit from the coverage output joined with `scaffold_map` and the fetched reference by `(id, accession)`, using `remainder: true` so a unit without a hit still runs with the placeholder. The reference topology must come from the fetch output files, not from the database. The step hangs off the side of the flow: nothing downstream waits for it, and it does not touch `assemble_switch`. The `assemblies` row needs no gate, since `auto_checks` is a separate table. Apply to each entry flow that runs multi-method samples.
- [ ] **Step 6: Add both names to `MITOPILOT_PROCESS_ORDER`** after the reference fetch entries.
- [ ] **Step 7: Run `filter = "auto-pipeline-nf|run-progress|mitoz-pipeline-nf"`, expect pass.**
- [ ] **Step 8: Commit** `Add checks step for multi-method candidates`.

---

### Task 6: Compare window

**Files:**
- Modify: `R/auto_assembly.R`, `R/app_assemble_utils.R`, `R/app_assemble.R`, `R/help_utils.R`
- Test: `tests/testthat/test-auto-assembly.R`

**Interfaces:**
- Consumes: `auto_rank()`, `auto_checks`, `assemble_opts.auto_shape`, `synteny_viewer_ui(ns, user_annot = FALSE, prefix)` and `synteny_payload(...)` in `R/app_annotate_synteny.R` (see how `R/app_annotate_details.R` lines about 1101 and 2167 feed them).
- Produces:
  - `auto_candidate_units(con, id)`: one row per usable unit in the shape `auto_rank()` takes (join `assemblies`, `auto_candidates`, member order, left join `auto_checks`; tolerate a missing `auto_checks` table).
  - `auto_candidates_summary(con, id, shape = NULL)`: existing columns plus `rank`, `suggested`, `length_note` (for example `"16,702 (+0.4%)"`), `repeats` (`"none"` or `"2.1 kb"`), `error` (percent, one decimal), `spark` (list column: depth downsampled to 40 points for the representing unit), and `notes` now holding the rank notes joined to the existing block note. Rows ordered: ranked usable sets, then failed, then no result. `shape = NULL` reads `auto_shape` of the sample's multi-method set.
  - `auto_shape_set(con, set, shape)`: stores `"linear"` or NULL.

- [ ] **Step 1: Failing tests** on a temp project database: summary puts the circular clean candidate first with `suggested = TRUE`; `shape = "linear"` changes the order and notes; summary on a database without `auto_checks` still returns every row with `"checks not available"`; `auto_shape_set` round trip; failed members stay last and unranked.
- [ ] **Step 2: Run, expect fail.**
- [ ] **Step 3: Implement the three functions.**
- [ ] **Step 4: Run, expect pass.**
- [ ] **Step 5: Window.** In `auto_compare_modal`: add `radioButtons` "Expected shape" (Circular, Linear) above the table; columns become Option set, Assembler, Shape, Length vs relative, Repeats, Depth (inline SVG sparkline plus mean depth), Error, Notes, Use this; suggested row gets a marker and a row class; "Result" column is dropped in favor of the notes for failed rows. Row click fills a detail area under the table: larger depth plot with repeat blocks shaded (base or ggplot, as the app already does for coverage), closest relative and identity, a path and scaffold chooser when the candidate has several units, and the alignment viewer with `prefix = "auto_synteny"`, reference gene track only (`annotations` with zero rows). No alignment row: show "No alignment available for this result."
- [ ] **Step 6: Wiring in `app_assemble.R`.** Switch change calls `auto_shape_set`, recomputes `rv$auto_cmp`, and re-renders the table without closing the window. `input$auto_use` keeps indexing `rv$auto_cmp` rows, so confirm it reads the reordered table. Add help text for the switch and the new columns in `R/help_utils.R`.
- [ ] **Step 7: Run `filter = "auto-assembly|assemble"`; expect pass.**
- [ ] **Step 8: Commit** `Show checks and a suggested pick in the compare window`.

---

### Task 7: Real run, docs

**Files:**
- Modify: `NEWS.md`
- Scratch: `~/MitoPilot_scratch/auto_e2e/fan2`, harness `dev/auto_engine/harness/`

- [ ] **Step 1: Build a dev image with this branch's package.** Delete stale `MitoPilot_*.tar.gz` before building (the Dockerfile copies by glob). Point fan2 at the image.
- [ ] **Step 2: Reset fan2's multi-method samples to state 1 and run.** Expected: every usable unit has an `auto_checks` row and a `blast_ref_alignment` row; all samples end at state 2; `SRR21844202` shows blocks with several paths and several scaffolds.
- [ ] **Step 3: Census.** `dev/auto_engine/harness/census.sh` on fan2, 15 fully cached reruns. Expected: 15 of 15 exit 0, all states 2.
- [ ] **Step 4: Open the app on fan2**, open Compare and pick for `SRR21844202` and `SRR22396640`. Check: suggested row, notes read sensibly, switch re-ranks, detail area and viewer render, "Use this" on a non-suggested row still works, picked sample's other `auto_checks` rows are gone. Save screenshots under `dev/auto_engine/step3/shots/`.
- [ ] **Step 5: Full suite** `Rscript -e 'devtools::test()'`. Expected: 0 failures.
- [ ] **Step 6: NEWS entry** under `# MitoPilot (development version)`: checks, suggested pick, expected shape switch, new progress steps, container rebuild needed.
- [ ] **Step 7: Commit** `Document multi-method compare checks`.
