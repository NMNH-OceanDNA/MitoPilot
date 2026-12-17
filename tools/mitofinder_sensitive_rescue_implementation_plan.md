# MitoFinder Sensitive-Search Rescue Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** When MitoFinder finishes an assembly but finds no mitochondrial contig, MitoPilot searches the contigs again in a sensitive mode, keeps only convincing contigs, and has MitoFinder finish them into a normal result.

**Architecture:** One new R file holds a pure picker (hit table in, contig names out) and a runner that does the search, writes the kept contigs, builds a stand-in BLAST folder, and reruns MitoFinder with `-a`. The MitoFinder branch of the `assemble` Nextflow process calls the runner only when the first pass left no result, then lets the existing "format assemblies" code read the rescue output. The user-facing note travels in the existing per-sample summary file.

**Tech Stack:** R (package code, testthat), bash inside a Nextflow `shell:` block, MitoFinder 1.4.2 and its bundled BLAST+, Docker image built with `docker/deploy-local.sh`.

**Spec:** `tools/mitofinder_sensitive_rescue_design.md`

## Global Constraints

- Branch `assembly-auto-mode`. Do not commit, push, or switch branches; leave all work in the working tree. The owner commits.
- No change to MitoFinder's own files, in the repo or in the image.
- No new user option, no new database column, no new Nextflow process.
- Rescue runs only when the first MitoFinder pass produced an assembly but no mitochondrial contig. Samples whose first pass found something must get byte-identical outputs and no extra run time.
- Rescue must never fail the job: any error inside it ends in today's "No assembly found" outcome with the reason in `assembler.log.txt`.
- Search: `blastn -task blastn`, e-value `1e-5`, query = MitoFinder's `contig_id_database.fasta`, subject = contigs of 1000 bp or longer.
- Filter: keep contigs with hits to at least 3 different standard genes, length 1000 to 25000 bp.
- Contig length is measured from the sequence, never parsed from the contig name.
- Note text, exact: `Found by sensitive search (MitoFinder's default search found no mitochondrial contig)`
- ASCII only in code. Minimal comments. No Claude attribution anywhere.
- NEWS entry goes under `# MitoPilot (development version)`.
- Test data from the real copepod sample lives in `dev/mitofinder_rescue/copepod/` (git-ignored): `blastn.tsv`, `contig_id_database.fasta`, `copepoda_ref.gb`, `scaffolds_1kb.fa.gz`, `expected.infos`.

## Review Focus

1. MEGAHIT contig headers carry extra words (`>k141_12 flag=1 multi=3.0 len=1234`): BLAST reports only the first word, so contig matching and extraction must key on the first word. (Task 1 and Task 2 tests.)
2. Reference gene names come in many spellings, and with `--ignore` the reference may hold non-standard genes: only the 15 standard genes (13 protein genes, rrnL, rrnS) count toward the threshold, each once however it is spelled. (Task 1 tests.)
3. A nuclear contig carrying one mitochondrial-like gene, hit by dozens of references: counts as one gene, is dropped. (Task 1 tests.)
4. First pass crashed before producing contigs ("MetaSPAdes didn't run well", killed job): rescue is skipped, outcome and log are the same as today. (Task 2 test, Task 4 check.)
5. Rescue itself breaks (BLAST missing, second MitoFinder run errors, kept contigs rejected): job still exits 0 with "No assembly found", and the log says what happened. (Task 2 tests, Task 3 text test.)

---

### Task 1: Picker

**Files:**
- Create: `R/mitofinder_rescue.R`
- Create: `tests/testthat/test-mitofinder-rescue-pick.R`
- Create: `tests/testthat/fixtures/mitofinder_rescue/copepod_blastn.tsv` (copy of `dev/mitofinder_rescue/copepod/blastn.tsv`)

**Interfaces:**
- Produces:
  - `mito_gene_key(x)`: character vector in, character vector out. Returns one of `COX1 COX2 COX3 CYTB ND1 ND2 ND3 ND4 ND4L ND5 ND6 ATP6 ATP8 rrnL rrnS`, or `NA` for anything else. Internal (`@noRd`).
  - `mitofinder_rescue_pick(hits, contig_lengths, min_genes = 3, min_length = 1000, max_length = 25000)`: `hits` is a data frame of BLAST tabular rows with at least `qseqid`, `sseqid`, `bitscore` (query ids look like `ACCESSION@GENE`); `contig_lengths` is a named integer vector, names = contig ids (first word of the FASTA header). Returns a data frame, one row per contig that had any hit, columns `contig`, `length`, `n_genes`, `genes` (sorted, `;`-joined), `best_bitscore`, `keep` (logical), sorted by `n_genes` then `best_bitscore`, both descending. Zero-row data frame with the same columns when `hits` is NULL or empty. Exported, documented.

- [ ] **Step 1: Write the failing tests**

```r
test_that("gene names fold to the 15 standard keys", {
  expect_equal(mito_gene_key(c("COI", "coxI", "CO1", "cox1")), rep("COX1", 4))
  expect_equal(mito_gene_key(c("COB", "cytb")), rep("CYTB", 2))
  expect_equal(mito_gene_key(c("NAD4L", "nd4l", "NADH4L")), rep("ND4L", 3))
  expect_equal(mito_gene_key(c("NAD4", "ND4")), rep("ND4", 2))
  expect_equal(mito_gene_key(c("ATPASE6", "atp6", "ATP8")), c("ATP6", "ATP6", "ATP8"))
  expect_equal(mito_gene_key(c("rrnL", "16SribosomalRNA", "l-rRNA")), rep("rrnL", 3))
  expect_equal(mito_gene_key(c("rrnS", "12SribosomalRNA", "s-rRNA")), rep("rrnS", 3))
  expect_true(all(is.na(mito_gene_key(c("orf314", "rps3", "")))))
})

test_that("real copepod hits keep only the mitogenome contig", {
  hits <- utils::read.delim(test_path("fixtures", "mitofinder_rescue", "copepod_blastn.tsv"),
                            header = FALSE)
  names(hits) <- c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
                   "qstart", "qend", "sstart", "send", "evalue", "bitscore")
  ids <- unique(hits$sseqid)
  lens <- stats::setNames(as.integer(sub(".*_length_([0-9]+)_cov.*", "\\1", ids)), ids)
  res <- mitofinder_rescue_pick(hits, lens)
  expect_equal(res$contig[res$keep], "NODE_384_length_15979_cov_35.893180")
  expect_equal(res$n_genes[1], 8L)
  expect_true(all(res$n_genes[-1] <= 2L))
})

test_that("one gene hit by many references counts once", {
  hits <- data.frame(qseqid = paste0("REF", 1:40, "@", rep(c("COI", "COX1", "CO1", "coxI"), 10)),
                     sseqid = "k141_7", bitscore = 200)
  res <- mitofinder_rescue_pick(hits, c(k141_7 = 5000L))
  expect_equal(res$n_genes, 1L)
  expect_false(res$keep)
})

test_that("non-standard genes do not count toward the threshold", {
  hits <- data.frame(qseqid = c("R@COX1", "R@CYTB", "R@orf314", "R@rps3"),
                     sseqid = "c1", bitscore = 100)
  expect_false(mitofinder_rescue_pick(hits, c(c1 = 5000L))$keep)
})

test_that("length limits and threshold are applied", {
  hits <- data.frame(qseqid = rep(c("R@COX1", "R@CYTB", "R@ND1"), 3),
                     sseqid = rep(c("short", "ok", "huge"), each = 3), bitscore = 100)
  res <- mitofinder_rescue_pick(hits, c(short = 999L, ok = 1000L, huge = 25001L))
  expect_equal(res$contig[res$keep], "ok")
  expect_false(any(mitofinder_rescue_pick(hits, c(short = 999L, ok = 1000L, huge = 25001L),
                                          min_genes = 4)$keep))
})

test_that("no hits gives an empty table with the full column set", {
  res <- mitofinder_rescue_pick(NULL, integer())
  expect_equal(nrow(res), 0L)
  expect_named(res, c("contig", "length", "n_genes", "genes", "best_bitscore", "keep"))
})
```

- [ ] **Step 2: Run to verify failure**

Run: `Rscript -e 'devtools::test(filter = "mitofinder-rescue-pick")'`
Expected: FAIL, `mito_gene_key` not found.

- [ ] **Step 3: Implement `mito_gene_key()` and `mitofinder_rescue_pick()` in `R/mitofinder_rescue.R`**

`mito_gene_key`: upper-case, strip spaces, hyphens, and underscores, then map. The spellings to accept are the ones MitoFinder itself accepts; copy its list from the `name.lower() == ...` chain in the `mitofinder` script (in the image at `/opt/MitoFinder/mitofinder`, around the "create a gene database" comment), plus `l-rRNA`/`s-rRNA`. The gene part of a query id is everything after the last `@`.

- [ ] **Step 4: Run to verify pass**

Run: `Rscript -e 'devtools::test(filter = "mitofinder-rescue-pick")'`
Expected: all pass.

---

### Task 2: Runner

**Files:**
- Modify: `R/mitofinder_rescue.R`
- Create: `tests/testthat/test-mitofinder-rescue-run.R`

**Interfaces:**
- Consumes: `mitofinder_rescue_pick()` from Task 1.
- Produces: `mitofinder_rescue(mf_dir, id, ref_gb, genetic_code, cpus = 1, memory = 8, min_genes = 3, mitofinder = Sys.which("mitofinder"))`, exported.
  - `mf_dir`: MitoFinder's per-sample output folder from the first pass (holds `<id>_link_*.scafSeq` and `contig_id_database.fasta`).
  - Works only inside `mf_dir/rescue/`: `hits.tsv`, `candidates.csv` (the picker table), `picked.fasta`, `blast_bin/`, `Mitofinder.config`, `rescue.log`, and the second MitoFinder run under job name `<id>` (so its files are named exactly like a first-pass result).
  - Returns, invisibly, a list: `status` (one of `"skipped"`, `"none_kept"`, `"finish_failed"`, `"rescued"`, `"error"`), `n_hit_contigs`, `n_kept`, `final_dir` (path to the rescue run's `*_Final_Results`, or `NA`).
  - Never throws: any unexpected failure (a tool missing, a command erroring) is caught, written to `rescue/rescue.log`, and returned as status `"error"`.
  - Internal helpers it must expose for tests (`@noRd`): `rescue_assembly_file(mf_dir, id)` returns the path the `_link_*.scafSeq` points at, or `NA` when no link exists or its target is missing; `rescue_blast_stub(dir, real_bin)` writes the stand-in folder and returns its path with a trailing slash.

Decisions the runner must follow:

- `"skipped"` when `rescue_assembly_file()` is `NA` or `contig_id_database.fasta` is missing or empty. Nothing else is run.
- Real BLAST folder: `file.path(dirname(mitofinder), "blast", "bin")`.
- Contig lengths and the 1000 bp cut are computed from the sequences; contig id = first word of the header. Short contigs are dropped before the search.
- Search: `makeblastdb -dbtype nucl` on the 1 kb contigs, then `blastn -task blastn -query contig_id_database.fasta -db <that database> -evalue 1e-5 -outfmt 6 -num_threads <cpus>`, output to `hits.tsv`.
- Stand-in folder: every file in the real BLAST folder linked by name, except `blastn`, which is this script:

```bash
#!/bin/bash
case " $* " in *" -task "*) exec REAL/blastn "$@";; *) exec REAL/blastn -task blastn "$@";; esac
```

  with `REAL` replaced by the real folder. Mode 755.
- Config: copy of `Mitofinder.config` from `dirname(mitofinder)` with the `blastfolder` line replaced by the stand-in path (trailing slash required; MitoFinder joins some program names without one).
- Finishing command, run with `rescue/` as working directory: `mitofinder --ignore -j <id> -a picked.fasta -r <ref_gb, absolute> -o <genetic_code> -p <cpus> -m <memory> -c Mitofinder.config`, output appended to `rescue.log`.
- `"rescued"` only if the finishing run left at least one `*mtDNA_contig*.fasta` (not `*genes*`) in its `*_Final_Results`; otherwise `"finish_failed"`.
- `rescue.log` always starts with one summary line: `Sensitive search: <n_hit_contigs> contigs with hits, <n_kept> kept (at least <min_genes> genes).`

- [ ] **Step 1: Write the failing tests**

```r
test_that("no first-pass assembly means skipped, and nothing is run", {
  d <- withr::local_tempdir()
  res <- mitofinder_rescue(d, "S1", ref_gb = "x.gb", genetic_code = 5,
                           mitofinder = "/nonexistent/mitofinder")
  expect_equal(res$status, "skipped")
  expect_true(is.na(res$final_dir))
})

test_that("assembly link is resolved for any assembler, dangling link is NA", {
  d <- withr::local_tempdir()
  expect_true(is.na(rescue_assembly_file(d, "S1")))
  fa <- file.path(d, "contigs.fa"); writeLines(c(">c1", "ACGT"), fa)
  for (a in c("megahit", "metaspades", "idba")) {
    lnk <- file.path(d, paste0("S1_link_", a, ".scafSeq"))
    file.symlink(fa, lnk)
    expect_equal(normalizePath(rescue_assembly_file(d, "S1")), normalizePath(fa))
    unlink(lnk)
  }
  file.symlink(file.path(d, "gone.fa"), file.path(d, "S1_link_megahit.scafSeq"))
  expect_true(is.na(rescue_assembly_file(d, "S1")))
})

test_that("stand-in blast folder forwards everything and adds the task only when absent", {
  real <- withr::local_tempdir(); out <- withr::local_tempdir()
  writeLines(c("#!/bin/bash", 'echo "$@"'), file.path(real, "blastn"))
  writeLines(c("#!/bin/bash", "echo mk"), file.path(real, "makeblastdb"))
  Sys.chmod(list.files(real, full.names = TRUE), "755")
  stub <- rescue_blast_stub(file.path(out, "blast_bin"), real)
  expect_match(stub, "/$")
  expect_equal(system2(file.path(stub, "blastn"), c("-db", "x"), stdout = TRUE),
               "-task blastn -db x")
  expect_equal(system2(file.path(stub, "blastn"), c("-task", "megablast", "-db", "x"), stdout = TRUE),
               "-task megablast -db x")
  expect_equal(system2(file.path(stub, "makeblastdb"), stdout = TRUE), "mk")
})

test_that("a broken toolchain is reported, not thrown", {
  d <- withr::local_tempdir()
  fa <- file.path(d, "contigs.fa")
  writeLines(c(">k141_1 flag=1 multi=3.0 len=1200", strrep("ACGT", 300)), fa)
  file.symlink(fa, file.path(d, "S1_link_megahit.scafSeq"))
  writeLines(c(">R@COX1", "ACGTACGT"), file.path(d, "contig_id_database.fasta"))
  res <- expect_no_error(mitofinder_rescue(d, "S1", ref_gb = "x.gb", genetic_code = 5,
                                           mitofinder = "/nonexistent/mitofinder"))
  expect_equal(res$status, "error")
  expect_true(file.exists(file.path(d, "rescue", "rescue.log")))
})
```

- [ ] **Step 2: Run to verify failure**

Run: `Rscript -e 'devtools::test(filter = "mitofinder-rescue-run")'`
Expected: FAIL, `mitofinder_rescue` not found.

- [ ] **Step 3: Implement the runner and its two helpers in `R/mitofinder_rescue.R`**, then `devtools::document()`.

- [ ] **Step 4: Run to verify pass**

Run: `Rscript -e 'devtools::test(filter = "mitofinder-rescue")'`
Expected: all pass (Task 1 tests included).

---

### Task 3: Wire into the pipeline, note, NEWS

**Files:**
- Modify: `inst/nextflow/modules/assemble.nf` (MitoFinder branch, between the first `mitofinder` call and "FORMAT ASSEMBLIES")
- Modify: `inst/nextflow/modules/assemble_workflow.nf` (the block that folds `note=` lines from the summary file into `notes`, near "MapToRef writes its warnings as note= lines")
- Modify: `NEWS.md`
- Create: `tests/testthat/test-mitofinder-rescue-nf.R`

**Interfaces:**
- Consumes: `mitofinder_rescue()` from Task 2 (its `status`, `final_dir`, and `rescue/rescue.log`).

Decisions:

- Trigger, in bash, after the first pass and after `cd ../..`: no file matching `*mtDNA_contig*.fasta` (excluding `*genes*`) under `!{workingDir}/!{id}/*_Final_Results`. Only then call the runner; samples with a first-pass result never start R.
- Call shape follows the MitoZ branch: `Rscript -e '...getExportedValue("MitoPilot", "mitofinder_rescue")...'` with arguments passed after the expression, wrapped so a non-zero exit is swallowed (`|| true`). `mf_dir` = `!{workingDir}/!{id}`, `ref_gb` = `!{mf_db}`, `genetic_code` = `!{genetic_code.intValue()}`, `cpus` = `!{opts.cpus}`, `memory` = `!{opts.memory}`.
- The existing "format assemblies" `find` must look in both places: first-pass `!{workingDir}/!{id}/*_Final_Results` and rescue `!{workingDir}/!{id}/rescue/!{id}/*_Final_Results`; same for the `.infos` file read for topology. Only one of the two can hold contigs.
- Guard the existing `find`: with `nullglob` on and no `*_Final_Results` folder, the pattern vanishes and `find` searches the whole work folder. Give `find` an explicit, always-present starting folder (`!{workingDir}/!{id}`) and match on path instead.
- When `rescue/rescue.log` exists, append it to `!{outDir}/assembler.log.txt` under a line `### MitoPilot sensitive search ###`.
- When rescue contigs were found, write `note=<exact note text from Global Constraints>` into `!{outDir}/!{id}_summary.txt` (the file is an empty placeholder for MitoFinder today).
- In `assemble_workflow.nf`, the `[maptoref] ` prefix is applied only when the assembler (`raw[7]`) is `MapToRef`; for any other assembler the `note=` text is used without a prefix. Everything else in that block stays as is.
- Before changing the summary file's content, check every reader of `_summary.txt` for MitoFinder runs (`grep -rn "_summary.txt\|summary_txt" R inst/nextflow`); if any reader would choke on a `note=` line for a non-MapToRef assembler, fix that reader in this task and say so in the report.
- Multi-method runs: add no extra plumbing. Find out by reading the workflow whether the note reaches the member's result there, and state the answer in the report.
- NEWS entry, under the development heading:
  `- **MitoFinder: second, more sensitive search when no mitogenome is found.** For groups far from every reference (copepods, many annelids), MitoFinder could assemble the mitogenome and still report "no mitochondrial contig". MitoPilot now looks again with a sensitive search, keeps only contigs matching at least 3 different mitochondrial genes, and lets MitoFinder finish them. Rescued samples carry the note "Found by sensitive search". Samples that already worked are unchanged.`

- [ ] **Step 1: Write the failing text tests** (same style as `tests/testthat/test-mitoz-pipeline-nf.R`, reusing its `nf_text()` helper pattern)

```r
test_that("MitoFinder branch calls the rescue only after an empty first pass", {
  nf <- nf_text("assemble.nf")
  mf <- grep('opts.assembler\\}" = "MitoFinder"', nf)[1]
  mz <- grep('opts.assembler\\}" = "MitoZ"', nf)[1]
  branch <- paste(nf[mf:(mz - 1)], collapse = "\n")
  expect_match(branch, 'getExportedValue("MitoPilot", "mitofinder_rescue")', fixed = TRUE)
  expect_match(branch, "|| true", fixed = TRUE)
  expect_match(branch, "### MitoPilot sensitive search ###", fixed = TRUE)
  expect_match(branch, "rescue/!{id}", fixed = TRUE)
  expect_match(branch,
    "note=Found by sensitive search (MitoFinder's default search found no mitochondrial contig)",
    fixed = TRUE)
  first_run <- regexpr("-1 ../../!{reads[0]}", branch, fixed = TRUE)
  rescue_at <- regexpr("mitofinder_rescue", branch, fixed = TRUE)
  format_at <- regexpr("### FORMAT ASSEMBLIES ###", branch, fixed = TRUE)
  expect_true(first_run < rescue_at && rescue_at < format_at)
})

test_that("summary notes get the maptoref tag only for MapToRef", {
  wf <- paste(nf_text("assemble_workflow.nf"), collapse = "\n")
  expect_match(wf, "raw\\[7\\] == 'MapToRef' \\? \"\\[maptoref\\] \"")
})
```

- [ ] **Step 2: Run to verify failure**

Run: `Rscript -e 'devtools::test(filter = "mitofinder-rescue-nf")'`
Expected: FAIL on the first `expect_match`.

- [ ] **Step 3: Make the three edits** (`assemble.nf`, `assemble_workflow.nf`, `NEWS.md`).

- [ ] **Step 4: Run to verify pass, then the whole suite**

Run: `Rscript -e 'devtools::test(filter = "mitofinder-rescue|mitoz-pipeline-nf|maptoref")'` then `Rscript -e 'devtools::test()'`
Expected: FAIL 0. Report the PASS count (was 6419 at the last full run on this branch; later commits may have moved it).

---

### Task 4: Real runs in the container

**Files:**
- Create (git-ignored): `dev/mitofinder_rescue/E2E.md`, plus any driver scripts under `dev/mitofinder_rescue/`

**Interfaces:**
- Consumes: everything above, installed in an image.

- [ ] **Step 1: Build the image**

Run: `bash docker/deploy-local.sh rescue-dev`
Expected: image `mitopilot:rescue-dev`. (The script deletes stale package tarballs itself.)

- [ ] **Step 2: Runner on the real copepod assembly (metaSPAdes names)**

In the image, build a first-pass folder from `dev/mitofinder_rescue/copepod/`: unzip `scaffolds_1kb.fa.gz`, link it as `<id>_link_metaspades.scafSeq`, copy `contig_id_database.fasta`; call `MitoPilot::mitofinder_rescue()` with `copepoda_ref.gb`, genetic code 5.
Expected: `status == "rescued"`, `n_kept == 1`, and the rescue `.infos` shows `Initial contig name: NODE_384_length_15979_cov_35.893180`, `Length: 15924`, `Circularization: Yes` (compare with `expected.infos`).

- [ ] **Step 3: Full pipeline run with MEGAHIT that needs the rescue**

Goal: a real WF1 run, `--megahit`, where the first pass reports no mitochondrial contig and the rescue recovers the mitogenome. Use one shipped fish test sample (see `inst/test_data`; work on a scratch copy of a test project under `~/MitoPilot_scratch/`, never the originals) with a MitoFinder reference file from a distant group, so the strict search misses and the sensitive one hits at least 3 genes. Try reference sets in this order and stop at the first that gives "0 hits strict, rescued": a lamprey plus a hagfish mitogenome; then a shark plus a ray; then amphioxus. Fetch the GenBank records from NCBI by accession. If none of the three behaves that way, stop and report the hit counts for each; do not loosen the filter to force a pass.
Expected, all of: Nextflow exit 0; sample has a real assembly (not `_assembly_0.fasta`); `assembler.log.txt` contains `### MitoPilot sensitive search ###` and the summary line; the sample's `assemble_notes` in `.sqlite` contains the exact note text; the rest of WF1 (coverage, GenBank search) completes for the sample.

- [ ] **Step 4: Controls**

a. Same sample, its normal fish reference: first pass succeeds. Expected: no `rescue/` folder in the work dir, no "sensitive search" text in `assembler.log.txt`, no note, assembly FASTA identical to a run on the pre-change image (`mitopilot:auto-step4` or the newest earlier image present; say which).
b. A sample that truly has nothing: Step 3's sample with a reference from an unrelated kingdom (a plant chloroplast gene set is fine), or reads subsampled to a few thousand pairs. Expected: `_assembly_0.fasta` with "No assembly found", Nextflow exit 0, log shows the sensitive search ran and kept 0.
c. Crash path: call the runner on a folder with no `_link_*.scafSeq`. Expected: `"skipped"`, no `rescue/` folder contents beyond the log, no error.

- [ ] **Step 5: Write `dev/mitofinder_rescue/E2E.md`**

One section per step above: exact commands, the observed values next to the expected ones, image tags used, and anything that did not match. Include the answer to Task 3's multi-method question if a multi-method run was cheap to add; otherwise say it was not run.
