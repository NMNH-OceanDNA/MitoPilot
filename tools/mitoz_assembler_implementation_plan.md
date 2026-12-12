# MitoZ Standalone Assembler Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Let a user pick "MitoZ" as the assembler for a standard short-read project, with results flowing through the rest of MitoPilot unchanged.

**Architecture:** All MitoZ logic lives in one R function, `mitoz_assemble()`, which the existing Nextflow `assemble` process calls in a new `elif` branch (the same way the MapToRef branch calls `MitoPilot::map_to_ref`). Two new text columns on `assemble_opts` carry the settings. MitoZ is installed in its own conda env in the Docker image and the native install.

**Tech Stack:** R (testthat, DBI/dplyr, Shiny + shinyjs), Nextflow DSL2 with nf-sqldb, Docker (mambaforge), conda/pixi, MitoZ 3.6.

**Spec:** `tools/mitoz_assembler_design.md` (read it first; this plan argues from it).

## Global Constraints

- Branch `assembly-auto-mode`. Never push. Commit steps run only if the owner has said commits are OK for this execution; otherwise leave changes staged-free in the working tree and skip the commit step. No Claude attribution in commits. Brief commit titles.
- ASCII only in code. Minimal comments. No em dashes in any user-facing text. Oxford commas.
- Do not change behaviour or output of GetOrganelle, MitoFinder, or MapToRef.
- No network access at run time (image build and native install may download).
- One Docker image; MitoZ in its own conda env named `mitoz`, pinned `mitoz=3.6`.
- Assembler name string is exactly `MitoZ`. Default flags string is exactly `--assembler megahit`.
- The nine clades, exact strings: `Chordata`, `Arthropoda`, `Echinodermata`, `Annelida-segmented-worms`, `Bryozoa`, `Mollusca`, `Nematoda`, `Nemertea-ribbon-worms`, `Porifera-sponges`.
- `--requiring_taxa` default is the clade with everything from the first `-` removed (`Annelida-segmented-worms` gives `Annelida`).
- Clade is never pre-filled or defaulted anywhere.
- Failure note for a missing clade, exact: `MitoZ animal group not set`.
- Missing install message, exact: `MitoZ is not installed in this image/environment`.
- New NEWS entries go under `# MitoPilot (development version)`.
- Run tests with `Rscript -e 'devtools::test(filter = "<name>")'` from the repo root.
- Scratch notes and harness scripts go under `dev/mitoz/` (gitignored). Never write to `/media/dmacguig/Mockra/MitoPilot_benchmarking`.

## Review Focus

1. User puts `--requiring_taxa X` or `--clade Y` in the extra flags box: theirs must win, exactly one of each reaches MitoZ (Task 3 test).
2. Extra flags contain shell metacharacters (quote, `$`, backtick, backslash): rejected at save and at `new_db`, never reach a shell (Tasks 2 and 4 tests).
3. MitoZ returns a record whose header has no `topology=` field: treated as linear, not a crash (Task 3 test).
4. A Nextflow retry or `-resume` finds a half-written MitoZ work directory from the earlier attempt: wiped and rerun, not `--resume_assembly` on stale state (Task 3 test).
5. Project opened in an older image without the `mitoz` env: sample fails with the exact missing-install message, other samples continue (Task 3 test, Task 8 check).

## File Structure

- Create `R/assemble_mitoz.R`: `.mitoz_clades`, `.mitoz_default`, `mitoz_taxon()`, `mitoz_args()`, `mitoz_format_assemblies()`, `mitoz_assemble()`, `mitoz_missing_clade()`.
- Create `tests/testthat/test-assemble-mitoz.R`, `tests/testthat/test-mitoz-opts.R`.
- Modify `R/init_db.R`, `R/init_checks.R`, `R/backwards_compatibility.R`, `R/app_assemble_utils.R`, `R/app_assemble.R`, `R/app_run_pipline.R`, `R/native_env.R`.
- Modify `inst/nextflow/modules/assemble.nf`, `inst/nextflow/modules/assemble_workflow.nf`, `inst/config.*` (add `mitoz_condaenv`).
- Modify `docker/Dockerfile`; create `inst/native/envs/mitoz.yml`; modify `inst/native/pixi.toml`, `inst/native/install_mitopilot_native.sh`, `inst/native/VERSIONS.md`, `tests/testthat/test-native-pins.R`.
- Modify `NEWS.md`, vignettes and help text that list assemblers.

---

### Task 1: Packaging spike and facts file

Everything later depends on facts only a real install can give. This task builds the image layer and writes the facts down. No package R code yet.

**Files:**
- Modify: `docker/Dockerfile` (the `mamba install` block, lines ~27-38)
- Create: `dev/mitoz/FACTS.md`, `dev/mitoz/smoke.sh`

**Interfaces:**
- Produces: a local image tag `mitopilot:mitoz-dev`; `dev/mitoz/FACTS.md` answering the numbered questions below. Later tasks read FACTS.md instead of guessing. Env var `MITOZ_ETE_DIR=/opt/etetoolkit` set in the image.

- [ ] **Step 1:** Fetch MitoZ's LICENSE from its upstream repo (github.com/linzhi2013/MitoZ) and record in FACTS.md the licence name and whether redistribution in a Docker image is allowed. If it is not a standard open licence, stop and report to the owner before continuing.
- [ ] **Step 2:** Add `mamba create -y -n mitoz -c conda-forge -c bioconda mitoz=3.6` to the Dockerfile in the style of the `mitos` env line. In the same layer build the ete3 NCBI taxonomy database once and move it to `/opt/etetoolkit` (world-readable); add `ENV MITOZ_ETE_DIR=/opt/etetoolkit`. Delete stale `docker/MitoPilot_*.tar.gz` before building (the Dockerfile globs them), build the current package tarball, and build with `docker/deploy-local.sh` or equivalent as tag `mitopilot:mitoz-dev`.
- [ ] **Step 3:** Write `dev/mitoz/smoke.sh`: inside the image, as a non-root user ID with network disabled (`--network none`), run `mitoz assemble` on one shipped fish test sample's reads (see `inst/` test data used by the Test-Project vignette) with `--clade Chordata --requiring_taxa Chordata --genetic_code 2 --assembler megahit`, with PATH set to the mitoz env `bin` followed by `/usr/bin:/bin` only.
- [ ] **Step 4:** Run it. Expected: exits 0 and a mitogenome FASTA of roughly 16-17 kb exists.
- [ ] **Step 5:** Record in FACTS.md, each with the evidence (command and output snippet):
  1. Exact relative path and filename pattern of the final mitogenome FASTA under `--workdir` for `mitoz assemble` (it may differ from `mitoz all`).
  2. Exact FASTA header format, including how topology is written, for a circular and (if obtainable) a linear record.
  3. How ete3 finds its database (which directory, which env var or HOME), and that a read-only copy works offline.
  4. Whether argparse lets a repeated `--requiring_taxa` / `--clade` win, or errors.
  5. Which `--genetic_code` integers MitoZ accepts, and its error text for one it rejects.
  6. How this repo's R code resolves and runs a named conda env (read `R/annotate_mitos2.R` around the `condaenv` argument) so `mitoz_assemble()` can do the same in Docker and native.
  7. Image size before and after (`docker image ls`), and the size of `/opt/etetoolkit`.
  8. Peak memory and wall time of the smoke run.
- [ ] **Step 6: Commit** `docker/Dockerfile` ("Docker: add MitoZ 3.6 env").

### Task 2: Settings in the database

**Files:**
- Create: `R/assemble_mitoz.R`, `tests/testthat/test-mitoz-opts.R`
- Modify: `R/init_db.R` (args ~L116-140, validation L178, DDL L380-401, seed L402-426), `R/init_checks.R:581`, `R/backwards_compatibility.R` (roxygen list L14-17, up-to-date test L202-210, add-column pattern L476-481)

**Interfaces:**
- Produces:
  - `.mitoz_clades` (character(9), exact strings from Global Constraints), `.mitoz_default <- "--assembler megahit"`.
  - `mitoz_taxon(clade)` -> character(1).
  - `assemble_opts` columns `mitoz TEXT`, `mitoz_clade TEXT`.
  - `new_db(..., mitoz = .mitoz_default, mitoz_clade = NULL)`.

- [ ] **Step 1: Write failing tests** in `test-mitoz-opts.R` (follow the project-fixture style of `test-init-checks.R` and `test-backwards-compatibility.R`):

```r
test_that("mitoz_taxon strips the clade suffix", {
  expect_equal(mitoz_taxon("Annelida-segmented-worms"), "Annelida")
  expect_equal(mitoz_taxon("Chordata"), "Chordata")
})
test_that("new_db accepts MitoZ only with a valid clade", {
  # build a minimal project with assembler = "MitoZ", mitoz_clade = "Mollusca"
  # expect assemble_opts default row: assembler "MitoZ", mitoz "--assembler megahit", mitoz_clade "Mollusca"
  # assembler = "MitoZ" with mitoz_clade = NULL        -> error matching "mitoz_clade"
  # assembler = "MitoZ" with mitoz_clade = "Cnidaria"  -> error matching "mitoz_clade"
  # mitoz = "--assembler megahit; rm -rf x" or containing ' " $ ` \ -> error
})
test_that("new_db with another assembler stores NA clade and the default flags", {})
test_that("backwards_compatibility adds mitoz and mitoz_clade to an old assemble_opts", {
  # drop both columns from a fixture db, run backwards_compatibility(), expect both present,
  # mitoz == "--assembler megahit" and mitoz_clade NA on existing rows; second run is a no-op
})
```

- [ ] **Step 2:** Run `devtools::test(filter = "mitoz-opts")`. Expected: FAIL (functions and columns missing).
- [ ] **Step 3:** Implement constants and `mitoz_taxon()` in `R/assemble_mitoz.R`. In `new_db()`: add the two args, add `"MitoZ"` to the assembler check and its message, validate clade only when `assembler == "MitoZ"`, reject flags matching the existing `.mtr_bad_chars_re`, add both columns to the DDL and the seeded default row. Mirror the assembler and clade checks in `init_checks.R`. In `backwards_compatibility()`: add both columns with the existing `ALTER TABLE assemble_opts ADD COLUMN` pattern (fill `mitoz` with the default), add both names to the up-to-date test and the roxygen list.
- [ ] **Step 4:** Run the filter again plus `filter = "backwards-compatibility"` and `filter = "init-checks"`. Expected: PASS.
- [ ] **Step 5: Commit** ("Add MitoZ assembler options to project database").

### Task 3: `mitoz_assemble()`

**Files:**
- Modify: `R/assemble_mitoz.R`
- Create: `tests/testthat/test-assemble-mitoz.R`

**Interfaces:**
- Consumes: `.mitoz_clades`, `mitoz_taxon()`; FACTS.md items 1-6.
- Produces:
  - `mitoz_args(clade, genetic_code, cpus, memory, read_length, extra)` -> character vector of CLI args (without fq/outprefix/workdir).
  - `mitoz_format_assemblies(mitoz_fa, id, out_dir)` -> invisibly the files written.
  - `mitoz_assemble(id, fq1, fq2, out_dir, clade, genetic_code, cpus, memory, extra = .mitoz_default, condaenv = "mitoz", ete_dir = Sys.getenv("MITOZ_ETE_DIR", "/opt/etetoolkit"), work_dir = file.path(dirname(out_dir), "mitoz_work"))`, exported, returns invisibly `out_dir`. Writes into `out_dir`: `<id>_assembly_<n>.fasta`, `<id>_summary.txt` (empty), `<id>_reads.tar.gz` (contains one small `README.txt`), `assembler.log.txt`, `opts.txt`.

- [ ] **Step 1: Write failing tests.** Use a fake `mitoz` executable (a shell script on a temp PATH that records its argv to a file and writes a canned FASTA at the FACTS.md path) so no real MitoZ is needed; inject it through the env-resolution seam chosen from FACTS item 6.

```r
test_that("mitoz_args builds defaults from the clade", {
  a <- mitoz_args("Annelida-segmented-worms", 5L, 6, 24, 150L, "--assembler megahit")
  # contains --clade Annelida-segmented-worms, --requiring_taxa Annelida, --genetic_code 5,
  # --thread_number 6, --memory 24, --fastq_read_length 150, --assembler megahit
})
test_that("user --requiring_taxa and --clade in extra win and appear once", {
  a <- mitoz_args("Chordata", 2L, 6, 24, 150L, "--assembler megahit --requiring_taxa Teleostei")
  expect_equal(sum(a == "--requiring_taxa"), 1L)
  expect_equal(a[which(a == "--requiring_taxa") + 1], "Teleostei")
})
test_that("format: no file or empty file gives the No-assembly placeholder", {
  # <id>_assembly_0.fasta with header ">No assembly found"
})
test_that("format: one circular record", {
  # <id>_assembly_1.fasta, header ">ID.1.1 circular"
})
test_that("format: several records keep their own topology, one path", {
  # one file <id>_assembly_1.fasta, headers ">ID.1.1 circular", ">ID.1.2 linear"
})
test_that("format: header without a topology field is linear", {})
test_that("mitoz_assemble fails clearly on empty clade", {
  # clade NA or "" -> error with exactly "MitoZ animal group not set"; fake mitoz never called
})
test_that("mitoz_assemble fails clearly when the env is missing", {
  # error with exactly "MitoZ is not installed in this image/environment"
})
test_that("mitoz_assemble writes the full output contract", {
  # all six kinds of file exist in out_dir; opts.txt holds the extra flags
})
test_that("a stale work_dir from an earlier attempt is removed before running", {
  # pre-create work_dir with a junk file; after the run the junk file is gone
})
test_that("read length is the longest of the first 10000 R1 reads", {})
```

- [ ] **Step 2:** Run `devtools::test(filter = "assemble-mitoz")`. Expected: FAIL.
- [ ] **Step 3:** Implement. Points the tests do not fully pin:
  - Run MitoZ with PATH = `<mitoz env>/bin` followed by `/usr/bin:/bin` only, and with ete3 pointed at `ete_dir` by the mechanism in FACTS item 3; pass args as a vector to `system2`/`processx` (no shell string).
  - Capture stdout and stderr to `assembler.log.txt` even on failure. A non-zero MitoZ exit with no mitogenome file is a "No assembly found" result, not an R error; the two guard conditions above are R errors.
  - Delete megahit intermediates and `work_dir` after formatting.
  - In `mitoz_format_assemblies`, only the first whitespace-delimited header token plus the topology field are read; sequence is copied unchanged.
- [ ] **Step 4:** Run the filter. Expected: PASS. Run `devtools::document()`; expect `mitoz_assemble` in NAMESPACE.
- [ ] **Step 5: Commit** ("Add mitoz_assemble").

### Task 4: Options window

**Files:**
- Modify: `R/app_assemble_utils.R` (`assemble_opts_modal`, assembler choices L302 and help text L284-297, new fields after the MitoFinder fields), `R/app_assemble.R` (populate-on-select block ~L838-905, edit toggles L929-943, show/hide L1010-1034, save L1037+)
- Test: `tests/testthat/test-mitoz-opts.R`

**Interfaces:**
- Consumes: `.mitoz_clades`, `.mitoz_default`, `.mtr_bad_chars_re`.
- Produces: inputs `mitoz` (textInput) and `mitoz_clade` (selectizeInput, choices `c("", .mitoz_clades)`, placeholder "Pick an animal group"); helper `mitoz_opts_problem(assembler, clade, flags)` -> `NULL` or a one-line message, in `R/assemble_mitoz.R`.

- [ ] **Step 1: Write failing tests** for the helper:

```r
test_that("mitoz_opts_problem", {
  expect_null(mitoz_opts_problem("GetOrganelle", "", ""))
  expect_match(mitoz_opts_problem("MitoZ", "", "--assembler megahit"), "animal group")
  expect_match(mitoz_opts_problem("MitoZ", NA, "--assembler megahit"), "animal group")
  expect_match(mitoz_opts_problem("MitoZ", "Chordata", "--x `id`"), "cannot contain")
  expect_null(mitoz_opts_problem("MitoZ", "Chordata", "--assembler megahit"))
})
```

- [ ] **Step 2:** Run the filter. Expected: FAIL.
- [ ] **Step 3:** Implement the helper. In the modal: add "MitoZ" to the assembler choices and a line plus link (github.com/linzhi2013/MitoZ) to the Assembler help bullets; add the two inputs with help text built like the MitoFinder fields. Help text for the group must say, in plain words: MitoZ only supports the listed groups (not cnidarians, ctenophores, or flatworms); a wrong group makes MitoZ discard the real genome; tunicates may assemble poorly. Help for the flags mentions `--slow_search` and `--min_abundance` as things to try when a sample fails. In the server: show both inputs only for MitoZ and hide them in every other branch (and hide all other assemblers' fields in the MitoZ branch); add both to the edit toggles and the populate-on-select block; in Save, call `mitoz_opts_problem()` before the upsert and on a message show `mp_alert(type = "error")` and `return()`; add `mitoz` (blank becomes `.mitoz_default`) and `mitoz_clade` (blank becomes `NA_character_`) to the upsert data frame.
- [ ] **Step 4:** Run the filter (PASS), then launch the app on a scratch copy of a test project (run `backwards_compatibility()` on it first) and check by hand: fields appear only for MitoZ; Save is refused with no group; a saved set reloads with its group; switching back to GetOrganelle saves fine. Note the result in `dev/mitoz/FACTS.md`.
- [ ] **Step 5: Commit** ("Assemble options: MitoZ fields and guard").

### Task 5: Pre-launch guard

**Files:**
- Modify: `R/assemble_mitoz.R`, `R/app_run_pipline.R`
- Test: `tests/testthat/test-mitoz-opts.R`

**Interfaces:**
- Produces: `mitoz_missing_clade(con)` -> character vector of `assemble_opts` names used by at least one sample with `assemble_switch IN (1, 4)` and `assemble_lock = 0` (same admission rule as `params.sqlRead`) whose set has `assembler = 'MitoZ'` and a NULL or blank `mitoz_clade`.

- [ ] **Step 1: Write failing test:** fixture db with three sets (MitoZ with clade, MitoZ without, GetOrganelle) and samples in mixed states; expect exactly the clade-less MitoZ set, and `character(0)` when its only sample is locked or on hold.
- [ ] **Step 2:** Run. Expected: FAIL.
- [ ] **Step 3:** Implement the query. In `R/app_run_pipline.R`, at the top of every observer that starts or submits an assemble-stage run (in-app and headless; find them via the callers of `make_nf_cmd()` and the headless submit handler), when the run mode covers assembly and `mitoz_missing_clade()` is non-empty, show an error alert naming the sets ("Pick an animal group for MitoZ in: <names>") and `return()` before anything launches.
- [ ] **Step 4:** Run the filter (PASS). By hand: blank a clade directly in a scratch project's sqlite, try to launch, confirm the run does not start.
- [ ] **Step 5: Commit** ("Block assembly launch when a MitoZ set has no group").

### Task 6: Pipeline branch

**Files:**
- Modify: `inst/nextflow/modules/assemble_workflow.nf` (`params.sqlRead` L13-31, the row-to-opts-map closure ending ~L156), `inst/nextflow/modules/assemble.nf` (new branch after MitoFinder, before MapToRef), `inst/config.local` and every other `inst/config.*` that sets `mitos_condaenv`
- Test: follow `tests/testthat/test-annotation-liftover-nf.R` for how this repo tests `.nf` text

**Interfaces:**
- Consumes: `MitoPilot::mitoz_assemble()` signature from Task 3.
- Produces: `opts.mitoz`, `opts.mitoz_clade` in the assemble opts map; `params.mitoz_condaenv = 'mitoz'`.

- [ ] **Step 1: Write failing test:** the `.nf` source contains a `MitoZ` branch calling `MitoPilot::mitoz_assemble`, and `sqlRead` selects `opts.mitoz` and `opts.mitoz_clade` **after** every existing column.
- [ ] **Step 2:** Run. Expected: FAIL.
- [ ] **Step 3:** Implement. The query's rows are read by position (`it[15]` and so on), so append the two columns at the very end of the SELECT and add them to the opts map by their new indexes; change no existing index. The new branch mirrors the MapToRef branch: `mkdir -p` the out dir, one `Rscript -e "MitoPilot::mitoz_assemble(...)"` call passing id, both read files, out dir, `opts.mitoz_clade`, `genetic_code.intValue()`, `opts.cpus`, `opts.memory`, `opts.mitoz`, and `params.mitoz_condaenv`, then write `NF_work_dir_assemble.txt` as the other branches do. If the Rscript call exits non-zero (guard errors), write the `>No assembly found` placeholder and the other contract files, with the R error text as `assembler.log.txt`, and exit 0 so the sample is recorded as failed with a readable log and others continue. Pass the flags string so that quotes cannot break the shell line (Task 2 and 4 already reject them; keep the R string single-quoted in the script).
- [ ] **Step 4:** Run the filter (PASS). Then `nextflow run` the assemble stage on a scratch test project inside `mitopilot:mitoz-dev` (rebuilt with the current package tarball; delete stale tarballs first) with one MitoZ sample and one GetOrganelle sample. Expected: both reach state 2 or 4-then-2, `assemblies` rows exist for both, GetOrganelle output unchanged from a baseline run.
- [ ] **Step 5: Commit** ("WF1: MitoZ assemble branch").

### Task 7: Native install

**Files:**
- Create: `inst/native/envs/mitoz.yml`
- Modify: `inst/native/pixi.toml` (feature + environment, as for `mitos` at L64 and L94), `inst/native/install_mitopilot_native.sh` (optional env list L193; build the ete3 database once after the env exists; export `MITOZ_ETE_DIR` from the generated `activate.sh`; honour `--no-optional`), `inst/native/VERSIONS.md`, `R/native_env.R` (`optional` vector L122, `version_flag`), `tests/testthat/test-native-pins.R` (spec list), `.github/workflows/native-env-check.yaml` only if it enumerates envs

**Interfaces:**
- Consumes: FACTS items 3 and 6.
- Produces: native prefix with a `mitoz` env that `mitoz_assemble(condaenv = "mitoz")` resolves the same way as in Docker.

- [ ] **Step 1:** Add `"mitoz=3.6"` to the spec vector in `test-native-pins.R`. Run `devtools::test(filter = "native-pins")`. Expected: FAIL.
- [ ] **Step 2:** Add the YAML (channels conda-forge, bioconda; `mitoz=3.6`), the matching pixi feature and environment, the VERSIONS.md row (MitoZ | 3.6 | mitoz | bioconda), `mitoz` as an optional tool with `--version` in `native_check()`, and the installer changes.
- [ ] **Step 3:** Run the filter. Expected: PASS.
- [ ] **Step 4:** Run the native installer into a scratch prefix (optional tools on), then `native_check(prefix)`; expected `mitoz` found. Run `dev/mitoz/smoke.sh` adapted to the native prefix with the network off (`unshare -n` or equivalent); expected a mitogenome FASTA. If a full native install is too slow, at minimum solve and create the `mitoz` env alone and run the smoke test against it; say which was done.
- [ ] **Step 5: Commit** ("Native install: MitoZ env").

### Task 8: Docs, then end to end

**Files:**
- Modify: `NEWS.md`, vignettes and help text that list the assemblers (grep for `MitoFinder` under `vignettes/`, `R/help_utils.R`, `README.md`), citation list wherever assembler citations appear
- Create: `dev/mitoz/E2E.md`

- [ ] **Step 1:** NEWS entry under the development heading: MitoZ as a new assembler choice, the animal-group requirement, unsupported groups, image size change (number from FACTS item 7). Update assembler lists and add the MitoZ citation (Meng et al. 2019, NAR 47:e63). Mention `--slow_search` and `--min_abundance` in the Difficult Assemblies article.
- [ ] **Step 2:** Rebuild `mitopilot:mitoz-dev` with the final package. On a scratch copy of the shipped fish test project (run `backwards_compatibility()` first), through the real app or driver script: set MitoZ + Chordata on one sample, run assembly, open the details window, lock, run annotation and curation. Expected: sample reaches a locked, annotated state with the same downstream screens working as for a GetOrganelle sample.
- [ ] **Step 3:** Multi-contig check (real MitoZ rarely returns several contigs on the fish test data, so manufacture one): feed `mitoz_format_assemblies()` a two-record FASTA (one circular, one linear) into a scratch project's assemble dir and run coverage, scaffold handling, and the details window on it. If anything downstream cannot cope with a circular scaffold inside a multi-scaffold path, switch `mitoz_format_assemblies()` to all-linear for multi-record results (as MitoFinder does), update its test, and record the decision in `dev/mitoz/E2E.md` and the spec.
- [ ] **Step 4:** Old-image check: run the same MitoZ sample in the released `macguigand/mitopilot:1.6.1` image with the new package mounted or installed. Expected: that sample fails with `MitoZ is not installed in this image/environment` in its log; a GetOrganelle sample in the same run succeeds.
- [ ] **Step 5:** Run the whole suite: `Rscript -e 'devtools::test()'` and `R CMD check`-level `devtools::check(document = FALSE)` if time allows. Expected: no new failures against a baseline taken on `main`. Write results, image size, and anything skipped in `dev/mitoz/E2E.md`.
- [ ] **Step 6: Commit** ("Docs: MitoZ assembler").
