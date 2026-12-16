# Multi-method results compared against each other: Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Align every piece of a multi-method sample's results against every other piece in the first workflow, save the alignments, and show them in one zoomable viewer in the Compare and pick window with a differences list and a per-result note.

**Architecture:** A per-sample pipeline step runs `minimap2` pair by pair and a driver-side writer saves blocks to table `auto_cross`. In the app, pure R functions turn saved blocks plus the chosen pieces into a shared line-up (gapped rows on common columns) and a differences list; a new plain-JS canvas viewer only draws that line-up. Toggles recompute the line-up in R.

**Tech Stack:** R (Shiny, DBI, reactable, testthat, chromote for JS tests), Nextflow DSL2 with driver-side JDBC writes, plain JS canvas, `minimap2` 2.28 (container only).

**Spec:** `tools/auto_assembly_cross_compare_design.md` (read it first, including "Settled after the builder check").

## Global Constraints

- Branch `assembly-auto-mode`. Do not commit, push, or switch branches; the owner commits.
- ASCII only in code. Minimal comments; never describe a fix in a comment.
- User-facing words: "Multi" / "multi-method" (never "Auto"), "GenBank reference" (never "relative"), "Topology" (never "Shape"), "piece" for a scaffold, "path" for a path, "result" for one method's output.
- `auto_rank()` and the suggested pick are not changed.
- Pipeline database writes: driver-side JDBC, one transaction, modelled on `write_auto_checks` in `inst/nextflow/modules/auto_checks.nf`. No `sqlInsert`.
- A failure of the new step never fails the sample: `errorStrategy 'ignore'`.
- `minimap2` is not on the host. Host tests use saved PAF text; only the real run (Task 8) executes `minimap2`.
- Narrow scope: no GenBank reference row, gene tracks, or depth tracks in the new viewer.
- Run tests with `Rscript -e 'devtools::test(filter = "<name>")'`; full suite `Rscript -e 'devtools::test()'` must end FAIL 0 (baseline PASS 5828, WARN 5).
- Records (reports, screenshots, run logs) go under `dev/auto_engine/step4/` (gitignored `dev/`).

## Review Focus

1. A block longer than a short circular target (12,916 bp block on a 12,851 bp circle): the line-up must not place a base twice or crash. Test in Task 4.
2. Saved rows left from an earlier run whose piece changed or vanished: ignored, never drawn. Test in Task 4 (`auto_cross_blocks`).
3. A piece that matches nothing shown (contaminant contig, or its only partner is hidden): drawn at the right end as not lined up, no error. Test in Task 4.
4. Only one method shown, or every switch off: viewer shows the rows or an empty state, differences list empty, no error. Test in Task 7.
5. Sequence with N or IUPAC codes, and lower-case sequence: parsed, lined up, drawn; case never counts as a difference. Test in Task 4.

---

## File Structure

| File | Responsibility |
|---|---|
| `R/auto_cross.R` (new) | Constants, PAF parser, pipeline entry `compute_auto_cross`, block reader, line-up, differences, notes, viewer payload |
| `inst/nextflow/modules/auto_cross.nf` (new) | `auto_cross` container process and `write_auto_cross` driver-side writer |
| `inst/nextflow/main.nf` | Wire the step off the multi-method channel |
| `R/init_db.R`, `R/backwards_compatibility.R` | Table `auto_cross` |
| `R/auto_assembly.R` | Delete the sample's rows on a pick; note column in the summary |
| `R/app_run_pipline.R` | Process names in `MITOPILOT_PROCESS_ORDER` |
| `inst/app/www/crossview.js` (new) | Canvas viewer, `window.mpcross` |
| `R/app_assemble_utils.R` | Section UI, controls, compare-table column |
| `R/app_assemble.R` | Server wiring for the section |
| `tests/testthat/test-auto-cross.R` (new), `test-crossview-js.R` (new), `tests/testthat/crossview/index.html` (new) | Tests |
| `R/help_utils.R`, `NEWS.md` | Help text, news entry |

---

### Task 1: Table, migration, cleanup on pick

**Files:**
- Modify: `R/init_db.R` (next to the `auto_checks` CREATE, about line 379), `R/backwards_compatibility.R` (create block about line 1543; the all-present test about line 220; the gaps test about line 2485), `R/auto_assembly.R` (`auto_pick_candidate`, next to the `blast_ref_alignment` delete)
- Test: `tests/testthat/test-auto-cross.R` (create), plus the existing backwards-compatibility and pick tests if they enumerate tables

**Interfaces:**
- Produces: table

```sql
CREATE TABLE auto_cross (
  ID TEXT NOT NULL,
  path_a INTEGER NOT NULL, scaffold_a INTEGER NOT NULL,
  path_b INTEGER NOT NULL, scaffold_b INTEGER NOT NULL,
  block INTEGER NOT NULL,
  len_a INTEGER NOT NULL, len_b INTEGER NOT NULL,
  a_start INTEGER NOT NULL, a_end INTEGER NOT NULL,
  b_start INTEGER NOT NULL, b_end INTEGER NOT NULL,
  strand TEXT NOT NULL, matches INTEGER NOT NULL, cs TEXT NOT NULL,
  time_stamp INTEGER,
  PRIMARY KEY (ID, path_a, scaffold_a, path_b, scaffold_b, block)
);
```

  Meaning: piece a is the `minimap2` query, piece b the target; each pair is saved once. Roles (changed 2026-12-16 after a real-data run): the circular piece is the target; of two circular pieces the longer; two linear pieces in sort order. Positions are 1-based inclusive on the stored sequences. `b_start` is within 1..len_b; `b_end` may exceed `len_b` when the block runs past the end of a circular b (same convention as `auto_checks.repeat_blocks`). `cs` is the `minimap2` short `cs` string without the `cs:Z:` prefix, in target-forward orientation. The column is deliberately not named `path`, so the generic per-path delete in `auto_pick_candidate()` skips it.

- [ ] **Step 1: Write failing tests** in `test-auto-cross.R`: (a) a fresh project database (use the helper the neighbouring `test-auto-assembly.R` uses to build one) has table `auto_cross` with exactly the columns above; (b) a database with `auto_cross` dropped gets it back from `backwards_compatibility()`, and `backwards_compatibility()` reports a gap/needs-update for it the same way it does for a missing `auto_checks`; (c) after `auto_pick_candidate()` on a sample with rows in `auto_cross`, that sample has zero rows and another sample's rows are untouched.
- [ ] **Step 2: Run** `devtools::test(filter = "auto-cross")`; expect failures on the missing table.
- [ ] **Step 3: Implement** the CREATE in both files, add `"auto_cross" %in% DBI::dbListTables(con)` to the all-present test and `DBI::dbExistsTable(con, "auto_cross")` to the multi-method gaps test (extend its message to name the table), and `DELETE FROM auto_cross WHERE ID = ?` inside the pick transaction.
- [ ] **Step 4: Run** `devtools::test(filter = "auto-cross|auto-assembly|backwards")`; expect PASS.

### Task 2: Parser and pipeline entry function

**Files:**
- Create: `R/auto_cross.R`
- Modify: `NAMESPACE` via roxygen (`@export` on `compute_auto_cross`; run `devtools::document()`)
- Test: `tests/testthat/test-auto-cross.R`

**Interfaces:**
- Produces:
  - `AUTO_CROSS <- list(gap_max = 50L, ribbon_min = 200L)`
  - `auto_cross_parse(paf, lens)`: `paf` = character vector of PAF lines; `lens` = named integer vector of true piece lengths, names `"<ID>.<path>.<scaffold>"`. Returns a data.frame with the Task 1 columns minus `ID` and `time_stamp`, `block` numbered from 1 within each pair in file order. A target whose PAF length is twice its true length was doubled: report `len_b` as the true length and shift `b_start` back into 1..len_b. Rows where query and target are the same piece are dropped.
  - `compute_auto_cross(fastas, out_file, minimap2 = "minimap2")` (exported): reads every record of every FASTA (header `>ID.path.scaffold topology`), and for each pair of pieces (roles per the rule in Task 1) runs `minimap2 -x asm5 -c --cs --secondary=no <target> <query>` with the target sequence written twice end to end when its topology is `circular`; writes the parsed rows to `out_file` as CSV (header only when there are fewer than two pieces or no blocks). Returns the data.frame invisibly.

- [ ] **Step 1: Write failing tests.** Use these real lines (tab-separated; from SRR21844202, trimmed to 12 PAF columns plus `cs`) as the fixture:

```
SRR21844202.101.1	19332	0	12916	+	SRR21844202.301.1	25702	141	13057	12914	12916	0	cs:Z::5000*ga:7000*ct:914
SRR21844202.101.1	19332	0	12826	-	SRR21844202.201.1	12992	0	12826	12826	12826	0	cs:Z::12826
SRR21844202.101.1	19332	18537	19307	-	SRR21844202.201.1	12992	0	770	770	770	0	cs:Z::770
```

```r
test_that("auto_cross_parse reads blocks and undoes target doubling", {
  lens <- c(SRR21844202.101.1 = 19332L, SRR21844202.201.1 = 12992L, SRR21844202.301.1 = 12851L)
  x <- auto_cross_parse(paf, lens)
  expect_equal(nrow(x), 3)
  r <- x[x$path_b == 301, ]
  expect_equal(c(r$len_a, r$len_b, r$a_start, r$a_end, r$b_start, r$b_end), c(19332, 12851, 1, 12916, 142, 13057))
  expect_equal(r$cs, ":5000*ga:7000*ct:914")
  expect_equal(x$block[x$path_b == 201], 1:2)
  expect_equal(x$strand[x$path_b == 201], c("-", "-"))
})
test_that("a block starting in the second copy of a doubled target is shifted back", { ... b_start 12852 + 10 on a 12851 circle -> 11 ... })
test_that("self matches are dropped and an empty input gives a zero-row frame with all columns", { ... })
test_that("compute_auto_cross writes a header-only file for one piece", { # no minimap2 needed
  ... expect_equal(nrow(read.csv(out)), 0); expect_true(all(c("path_a", "cs") %in% names(read.csv(out))))
})
test_that("compute_auto_cross runs one minimap2 call per pair with doubled circular targets", {
  # pass a fake `minimap2` shell script that prints its arguments and the target's sequence length
  # 3 pieces -> 3 calls; args contain "-x asm5 -c --cs --secondary=no"; circular target file is twice as long
})
```

- [ ] **Step 2: Run** `devtools::test(filter = "auto-cross")`; expect "could not find function".
- [ ] **Step 3: Implement** the three objects. Read FASTA with `Biostrings::readDNAStringSet` (already a dependency) or base `readLines`; call the aligner with `system2(minimap2, args, stdout = TRUE)`.
- [ ] **Step 4: Run** the tests; expect PASS. Run `devtools::document()` and confirm `export(compute_auto_cross)` is in `NAMESPACE`.

### Task 3: Pipeline step

**Files:**
- Create: `inst/nextflow/modules/auto_cross.nf`
- Modify: `inst/nextflow/main.nf` (include line near line 29; wiring next to the `auto_fasta` channel, about line 94), `R/app_run_pipline.R` (`MITOPILOT_PROCESS_ORDER`: add `"auto_cross", "write_auto_cross"` after `"write_auto_checks"`)
- Test: `tests/testthat/test-auto-pipeline-nf.R`

**Interfaces:**
- Consumes: `MitoPilot::compute_auto_cross(fastas, out_file)` and the `auto_cross` table.
- Produces: process `auto_cross` (input `tuple val(id), path(fastas)`; output `tuple val(id), path("cross.csv")`), process `write_auto_cross` (input `tuple val(id), val(cross)`).

- [ ] **Step 1: Write failing text tests** in the file's existing style: the module declares both processes; `auto_cross` has `errorStrategy 'ignore'` and uses `params.blast_ref_align.container`; the writer has `executor 'local'`, `maxForks 1`, `cache false`, the statements `DELETE FROM auto_cross WHERE ID = ?` and `INSERT INTO auto_cross`, and a `conn.commit()`; `main.nf` includes the module and calls `write_auto_cross(auto_cross.out)`; both names are in `MITOPILOT_PROCESS_ORDER`.
- [ ] **Step 2: Run** `devtools::test(filter = "auto-pipeline-nf")`; expect FAIL.
- [ ] **Step 3: Implement.** `auto_cross`: copy the directive block of the `auto_checks` process (executor, container, cpus, memory, clusterOptions, error strategy), `tag "${id}"`, script `Rscript -e "MitoPilot::compute_auto_cross(strsplit('!{fastas}', ' ')[[1]], 'cross.csv')"`. `write_auto_cross`: copy `write_auto_checks` (driver loading, `PRAGMA busy_timeout=30000`, one transaction, rollback on error); delete the sample's rows, then insert every CSV row with `params.ts` as `time_stamp`. An empty CSV still runs the delete. Wiring: from `ASSEMBLE.out.cov` filtered on `it[7] == 'AutoFull'`, map each item to `tuple(id, [files matching /.*_assembly_[1-9]\d*\.fasta$/])` and feed `auto_cross`. It must not join on the GenBank search or the checks channels.
- [ ] **Step 4: Run** the tests; expect PASS. Also run the harness check for Nextflow syntax used in step 3: `nextflow run inst/nextflow/main.nf -preview` is not available for this project layout, so syntax is proven in Task 8; say so in the report.

### Task 4: Block reader, line-up, differences

**Files:**
- Modify: `R/auto_cross.R`
- Test: `tests/testthat/test-auto-cross.R`

**Interfaces:**
- Consumes: Task 1 table, Task 2 column layout.
- Produces:
  - `auto_cross_blocks(con, id)`: rows of `auto_cross` for the sample, minus any row whose piece a or b is not in `assemblies` (ID, path, scaffold) or whose `len_a` / `len_b` differs from `nchar(assemblies.sequence)`. Zero-row frame when the table is missing.
  - `auto_cross_layout(blocks, pieces, guide = 1L)`: `pieces` = data.frame, one row per shown piece in display order, columns `key` (`"<path>.<scaffold>"`), `method` (character; rows with equal `method` are one result), `path`, `scaffold`, `sequence`, `circular` (logical). Returns `list(rows, ribbons, ncol)`:
    - `rows`: data.frame in the same order with `key`, `aligned` (string over `ACGTN...-`, upper case, all of length `ncol`), `start` (own position of the first non-gap character), `dir` (`1L` or `-1L`), `placed` (FALSE = not lined up), `via` (key of the row it was lined up to, `NA` for the guide and unplaced rows).
    - `ribbons`: data.frame `key_a, col1_a, col2_a, key_b, col1_b, col2_b` (may have zero rows).
  - `auto_cross_diffs(layout, pieces, gap_max = AUTO_CROSS$gap_max)`: data.frame `kind` (`"base"`, `"gap"`, `"stretch"`), `col1`, `col2`, `size`, `has`, `lacks` (method names joined with `", "`; `lacks` is `""` for `"base"`), ordered by `col1`; attribute `"cls"` = one string of length `ncol`, digits `0` agree, `1` base, `2` gap, `3` stretch.

**Line-up rules** (the algorithm the signature does not determine):

1. The guide row is laid out as its own sequence from position 1, `dir = 1`.
2. Repeat until no unplaced row has a block to a placed row: take the unplaced row with the most `matches` summed over its blocks to any single placed row; that placed row is its `via`.
3. Between the row and its `via`, the main line is chosen greedily: blocks by `matches` descending; a block joins if it has the same strand as the first block and overlaps no joined block on either piece. Blocks left out, when at least `AUTO_CROSS$ribbon_min` long, become ribbons.
4. Walk each main-line block's `cs`: a matched or substituted base takes the column of the `via` base it pairs with; a base that would land on a column already used by this row is treated as unaligned. A row on the minus strand is drawn reverse-complemented (`dir = -1`).
5. Unaligned bases of the row (insertions in `cs`, stretches between or outside main-line blocks) get new columns directly after the column of the previous base in the row's drawn order (before the next base when there is no previous one). New columns are gaps in every other row.
6. Rows never placed are appended after the last column, in order, each on fresh columns, `placed = FALSE`.
7. Invariant: removing gaps from `aligned` gives the piece's sequence (or its reverse complement when `dir = -1`) rotated to begin at `start`; a linear piece is never rotated.

**Difference rules:** collapse rows to methods (a column holds a method's base if any of its rows has a base there). A column is a difference when at least two methods are shown and either some method lacks a base where another has one, or two methods have different bases (case-insensitive; `N` equals `N` only). Columns where exactly one row of a linear piece simply ended are still judged per method, so a result in two pieces is not penalised at the break. Neighbouring difference columns of the same type merge; a merged lacking run of at most `gap_max` is `"gap"`, longer is `"stretch"`; a base-mismatch run is `"base"`.

- [ ] **Step 1: Write failing tests.** Build tiny inputs with a helper `xb(a, b, a_start, a_end, b_start, b_end, strand, cs, len_a, len_b)` that returns one block row (keys like `"101.1"`), and a 60-base random sequence `G` fixed by `set.seed(1)`.

```r
test_that("same circle with a different start lines up with no differences", {
  R <- paste0(substr(G, 21, 60), substr(G, 1, 20))             # G rotated by 20
  p <- pieces(list("101.1", "A", G, TRUE), list("301.1", "B", R, TRUE))
  b <- xb("101.1", "301.1", 1, 60, 41, 100, "+", ":60", 60, 60) # wraps the circular target
  l <- auto_cross_layout(b, p)
  expect_equal(l$ncol, 60)
  expect_equal(l$rows$aligned[1], l$rows$aligned[2])
  expect_equal(l$rows$start, c(1L, 41L))
  expect_equal(nrow(auto_cross_diffs(l, p)), 0)
})
test_that("reverse strand lines up with no differences", { ... dir == c(1L, -1L); aligned strings equal ... })
test_that("a base change and a small gap are found", {
  ... cs ":10*ag:20-acg:27" ... kinds == c("base", "gap"); sizes c(1, 3); gap has "A" lacks "B"; attr cls has "1" at col 11 ...
})
test_that("a stretch only in one result opens columns in the guide and is listed", {
  # guide = short result B (40 bp), other = A (60 bp, 20 extra in the middle)
  ... l$ncol == 60; nchar(gsub("-", "", l$rows$aligned[1])) == 40; diffs kind "stretch", size 20, has "A", lacks "B" ...
})
test_that("a result in two pieces is judged as one", {
  # A whole (60), B piece 1 = 1..35, piece 2 = 36..60: no differences, both pieces placed
})
test_that("a piece is placed through another row when it does not match the guide", {
  # guide B (short), A (long), C = the stretch only A has; C has blocks to A only
  ... l$rows$via[3] == "A-key"; l$rows$placed[3]; C sits in the columns of A's extra stretch ...
})
test_that("a piece matching nothing is appended as not lined up", { ... !placed; ncol == 60 + nchar(C); no error ... })   # Review Focus 3
test_that("a block longer than a circular target places each base once", {                                              # Review Focus 1
  # target circle 50, query block of 55 wrapping onto itself: layout returns, invariant 7 holds for both rows
})
test_that("lower case and N do not create differences; N against a base does", { ... })                                   # Review Focus 5
test_that("blocks left off the main line become ribbons only at ribbon_min or longer", { ... })
test_that("auto_cross_blocks drops rows for a missing piece or a changed length", { ... })                               # Review Focus 2
test_that("every layout row keeps its sequence (invariant)", {
  # for each test layout above: gsub("-", "", aligned) equals the rotated / reverse-complemented sequence
})
```

- [ ] **Step 2: Run** `devtools::test(filter = "auto-cross")`; expect "could not find function".
- [ ] **Step 3: Implement** the three functions following the rules above. Keep each row as an integer vector of column numbers while building (shift columns greater than the insert point in all rows when columns are opened), and make the strings at the end.
- [ ] **Step 4: Run** the tests; expect PASS. Time `auto_cross_layout` on five 20 kb pieces built from one random sequence with 30 planted differences; report the time (target: under 1 s).

### Task 5: Note in the compare table

**Files:**
- Modify: `R/auto_cross.R`, `R/auto_assembly.R` (`auto_candidates_summary`: add column `cross`), `R/app_assemble_utils.R` (`auto_compare_table`: new column; `auto_compare_help`: one sentence)
- Test: `tests/testthat/test-auto-cross.R`, and the existing summary/table tests in `test-auto-assembly.R` if they pin column sets

**Interfaces:**
- Consumes: `auto_cross_blocks`, `auto_cross_layout`, `auto_cross_diffs`; `auto_candidate_units()` columns `set`, `path`, `scaffold`; `opts_shown()` for names.
- Produces: `auto_cross_notes(con, id, s)`: `s` = the summary data.frame (uses `set`, `status`, `path`, `assembler`). Returns a character vector, one per row of `s`: `NA` for a row that is not `"ok"` or when the sample has no usable saved rows; otherwise one clause per other usable result joined with `"; "`, each `"<shown name>: same"` or `"<shown name>: <parts>"` with parts from `"N base change(s)"`, `"N small gap(s)"`, `"<size> extra"`, `"<size> missing"` (sizes via `auto_fmt_bp`, extra = stretches this result has and the other lacks). Each comparison lines up this result's representing path (all its pieces with `ignore = 0`, guide = its first piece) with the other result's.
- Compare table column: `cross`, header `"Compared with other results"`, `minWidth = 220`, placed before `notes`.

- [ ] **Step 1: Write failing tests**: a two-result fixture database (reuse Task 4 sequences written into `assemblies`, `auto_candidates`, `assemble_opts`, `auto_cross`) gives `"<B shown>: same"` when identical; `"<B shown>: 1 base change, 20 bp extra"` for the planted case and the mirrored `"... 20 bp missing"` on the other row; a failed row gets `NA`; no saved rows gives all `NA`; ignored pieces are left out.
- [ ] **Step 2: Run**; expect FAIL.
- [ ] **Step 3: Implement**, call it from `auto_candidates_summary` (`s$cross <- auto_cross_notes(con, id, s)` before the final ordering), add the column to `auto_compare_table`.
- [ ] **Step 4: Run** `devtools::test(filter = "auto-cross|auto-assembly")`; expect PASS.

### Task 6: Canvas viewer

**Files:**
- Create: `inst/app/www/crossview.js`, `tests/testthat/crossview/index.html` (copy the shape of `tests/testthat/synteny/index.html`), `tests/testthat/test-crossview-js.R` (copy the page-loading helper from `test-synteny-js.R`)

**Interfaces:**
- Consumes: payload (built in Task 7):

```
{ id, version, ncol, cls: "<digit string>", guide: "<key>", guideInput: "<shiny input id>",
  rows: [{ key, label, method: <int index>, length, circular, aligned, start, dir, placed,
           repeats: [[s, e], ...] }],
  ribbons: [{ a: <row index>, c1a, c2a, b: <row index>, c1b, c2b }] }
```

- Produces: `window.mpcross` with
  - `geom.ownPos(row, col)`: own position of the base in column `col` (1-based), or `null` on a gap; `geom.colOf(row, pos)`: column of own position `pos`.
  - `geom.rowState(rows, cls, r, c1, c2)`: summary state of row `r` over columns `c1..c2` for the zoomed-out bar: `0` agrees, `1` base change, `2` small gap, `3` missing here (this row's method has no base in a difference column), `4` extra here (this row has bases in a class-3 column), `5` row absent and no difference. The highest of 4, 3, 2, 1 present in the span wins.
  - Viewer API mirroring `window.mpsyn`: `zoom(id, f)`, `whole(id)`, `pan(id, frac)`, `fitCols(id, c1, c2)`, `state(id)`, `hitTest(id, px, py)`, `tipAt(id, px, py)`, `click(id, px, py)`.
  - Shiny handlers `mpcross` (load a payload; cache the last payload per id and re-load when the canvas is re-created, as `synteny.js` does) and `mpcross_goto` (`{id, col1, col2}` calls `fitCols`).
  - Clicking a row label calls `Shiny.setInputValue(guideInput, key, {priority: 'event'})`.

Drawing rules: one lane per row with its label at the left (guide row marked); zoomed out, each pixel column of a lane is coloured by `rowState`; when a column is at least the letter width, draw letters with `window.mpseq` base shades (load `seqviewer.js` first), differing bases and gaps highlighted. Repeat blocks as a thin underline on their row. Ribbons as translucent bands between the two lanes. Position axis in the guide's own coordinates; the hover tip names each row's own position. Wheel zoom, drag pan, and the `data-mpcross` buttons (`zoom_in`, `zoom_out`, `whole`) behave as in `synteny.js`. Colours from the existing viewers and `custom.css` tokens.

- [ ] **Step 1: Write failing tests** (chromote, same pattern as `test-synteny-js.R`):

```r
test_that("own positions follow start, direction and wrap", {
  # row {aligned:"--ACG-T", start:3, dir:1, length:4, circular:true} -> cols 3,4,5,7 give 3,4,1,2; col 1 gives null
  # row dir:-1 start:2 length:4 -> 2,1,4,3 ; colOf inverts ownPos for every position
})
test_that("row state picks the strongest class in a span", {
  # cls "0012300", two rows of different methods; spans give 0, 1, 2, 3 for the lacking row, 4 for the having row, 5 outside a linear piece
})
test_that("a payload loads, fits the whole view and zooms to a column span", {
  # mpcross.state(id).c1 == 1 and c2 == ncol after load; after fitCols(id, 10, 20) the view contains 10..20 and is narrower than ncol
})
test_that("clicking a row label reports the key; an empty rows payload draws without error", { ... })   # Review Focus 4 (JS half)
```

- [ ] **Step 2: Run** `devtools::test(filter = "crossview-js")`; expect FAIL (page has no `mpcross`).
- [ ] **Step 3: Implement** `crossview.js` (single IIFE, pure `geom` object first, then a `Viewer` prototype, then the Shiny glue; follow `synteny.js` structure).
- [ ] **Step 4: Run** the tests; expect PASS.

### Task 7: Section in the Compare and pick window

**Files:**
- Modify: `R/auto_cross.R` (`auto_cross_payload`), `R/app_assemble_utils.R` (`auto_cross_ui`, `auto_cross_controls`, `auto_cross_diff_table`; call from `auto_compare_modal` between the table and `auto_cmp_detail`), `R/app_assemble.R` (server, after the existing compare block about line 1414), `R/help_utils.R`, `NEWS.md`
- Test: `tests/testthat/test-auto-cross.R`; click script under `dev/auto_engine/step4/steps/`

**Interfaces:**
- Consumes: Tasks 4 to 6.
- Produces:
  - `auto_cross_payload(con, id, shown, guide = NULL, version = 0L)`: `shown` = data.frame `set`, `path`, `scaffold` of the pieces to draw, display order. Returns `NULL` when the sample has no usable saved rows; otherwise the Task 6 payload (without `id` and `guideInput`), plus element `diffs` (the `auto_cross_diffs` frame with `has` / `lacks` as shown names). `guide` is a piece key; default the first shown piece of the suggested result. Row labels: shown option-set name, `"path N"` only when the result has several paths, `"piece N"` only when the path has several pieces, `"(ignored)"` when `ignore = 1`.
  - `auto_cross_ui(ns, units, s)`: section titled `"Compare results with each other"` with, per usable result `i` (order of the table): checkbox `auto_x_show_<i>` (on), `selectInput` `auto_x_path_<i>` only with several paths (selected = representing path), `checkboxGroupInput` `auto_x_pieces_<i>` only with several pieces (selected = pieces with `ignore = 0`); zoom buttons with `data-mpcross`; a canvas holder with id `ns("auto_cross_canvas")`; `reactableOutput(ns("auto_x_diffs"))`.
  - States: fewer than two usable results: `"Only one usable result, nothing to compare."`; two or more but no usable saved rows: `"No saved comparison for this sample. Run the sample again to compare its results with each other."`; nothing switched on: `"Switch on at least one result."`.
  - Server: a reactive builds `shown` from the inputs; an observer sends the payload with `session$sendCustomMessage("mpcross", p)` (`p$id <- ns("auto_cross_canvas")`, `p$guideInput <- ns("auto_x_guide")`, version counter like `auto_syn_version`); `input$auto_x_guide` sets the guide (reset to default when that piece is no longer shown); the differences table is a single-select reactable whose row click sends `mpcross_goto` with the row's `col1`, `col2` padded by 10% each side.
  - Differences table columns: `"Difference"` (`"Base change"`, `"Small gap"`, `"Stretch"`), `"Size"` (`auto_fmt_bp`), `"In"`, `"Not in"`, `"Position"` (own positions of the guide row for the span, or of the first row that has it when the guide lacks it, prefixed with that row's label).

- [ ] **Step 1: Write failing tests** for `auto_cross_payload` on the Task 5 fixture: rows count and labels; `nchar(cls) == ncol`; `diffs$has` uses shown names; hiding one result (only one method in `shown`) gives a payload with zero differences and no error (Review Focus 4); `shown` with zero rows returns a payload with empty `rows`; no saved rows returns `NULL`; an ignored piece is labelled.
- [ ] **Step 2: Run**; expect FAIL.
- [ ] **Step 3: Implement** payload, UI, server wiring, help text (one tip on the section title: what the colours mean, that the guide row can be changed by clicking a label, that results started at a different position or strand are lined up automatically), and a NEWS line under the development-version multi-method entries.
- [ ] **Step 4: Run** `devtools::test(filter = "auto-cross")`; expect PASS. Then the full suite; expect FAIL 0.
- [ ] **Step 5: Click check on saved data.** Copy `~/MitoPilot_scratch/auto_e2e/fan2` to `~/MitoPilot_scratch/auto_e2e/fan2_x`, fill its `auto_cross` table by running `compute_auto_cross` inside the `mitopilot:auto-step3d` container with this working tree mounted and loaded via `devtools::load_all`, then drive the app with chromote (pattern: `dev/auto_engine/step3/steps/`, see memory notes on the flatpak chromote wrapper and running `backwards_compatibility` first). Screenshot: default view of SRR21844202, GetOrganelle path switched, a MitoFinder piece off, MitoZ hidden, guide changed to MitoZ, zoomed to letters on a base change, a differences row clicked. Save under `dev/auto_engine/step4/shots/`.

### Task 8: Real run

**Files:**
- Create: `dev/auto_engine/step4/` records only

- [ ] **Step 1:** Build a thin test image `mitopilot:auto-step4` on `mitopilot:auto-dev` from the working tree, following `dev/auto_engine/step3/build_d/` and `dev/auto_engine/step3/sdd/task-7d-report.md` (delete stale `MitoPilot_*.tar.gz` first). Confirm inside it: `Rscript -e 'MitoPilot::compute_auto_cross'` prints a function and `minimap2 --version` prints 2.28.
- [ ] **Step 2:** Back up `~/MitoPilot_scratch/auto_e2e/fan2/.sqlite` as `.sqlite.bak_2026-12-16_step4_pre`, point its `.config` at the new image, run the first workflow through the existing harness (`dev/auto_engine/harness/run.R`). Expect exit 0, `auto_cross` and `write_auto_cross` in the trace once per multi-method sample, and for SRR21844202: 10 pairs present; MitoZ against GetOrganelle shows about 6.4 kb that GetOrganelle has and MitoZ lacks; the two GetOrganelle paths differ only inside the repeat-rich stretch (positions above about 12,900); MitoFinder piece 2 sits in that stretch.
- [ ] **Step 3:** Three cached reruns with `dev/auto_engine/harness/census.sh`; expect every sample to end in its finished state each time and `auto_cross` row counts unchanged.
- [ ] **Step 4:** Open the app on fan2, repeat the Task 7 click check on pipeline-written data, including a pick on a copy of the project to confirm the sample's `auto_cross` rows are gone afterwards.
- [ ] **Step 5:** Full suite; expect FAIL 0. Write `dev/auto_engine/step4/E2E.md` with commands, counts, timings (step time per sample), and screenshot names.
