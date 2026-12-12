# MitoZ as a standalone assembler: design

Date: 2026-12-11. Branch: `assembly-auto-mode` (off `main`).

## Where this sits

Step 1 of a four-step effort toward an "auto" assembly mode:

0. NOVOPlasty benchmark trial (throwaway, running separately; results in
   `/media/dmacguig/Mockra/MitoPilot_benchmarking_novoplasty`).
1. **New standalone assemblers (this doc).**
2. Auto mode engine: several methods per sample, results kept apart.
3. Comparison screen and conservative suggested pick.

Steps 2 and 3 get their own design docs. Nothing in this step should try to
solve them, but nothing here should make them harder either (see Anti-goals).

## Intent

Some samples fail both GetOrganelle and MitoFinder. The benchmark (40 genome
skims) shows MitoZ is the strongest assembler not already in MitoPilot: 36 of
40 assembled, mean 95.5% genome recovered, best tool on birds and molluscs, and
it needs no reference or seed. Users should be able to pick MitoZ from the
assembler list today, the same way they pick MitoFinder.

## Goals

- "MitoZ" is a choice in the assembler list for standard (short-read, paired)
  projects, in `new_db()` and in the Assemble options modal.
- A MitoZ run produces results in the same shape as existing assemblers, so
  coverage, GenBank BLAST, reference fetch, scaffold join, the details modal,
  locking, and annotation work with no changes.
- MitoZ is installed in the Docker image and in the no-container (native)
  install, with a version pin and an install check.
- Works offline at run time (HPC compute nodes often have no internet).

## Non-goals

- Auto mode, multiple results per sample, any comparison UI (steps 2 and 3).
- MitoZ annotation, visualization, or its read filter. MitoPilot's own
  preprocess (fastp) and annotation stay in charge.
- Custom MitoZ profiles for groups it does not ship (for example Cnidaria).
- userAsmb and long-read project types.
- NOVOPlasty. It is added in this step only if the trial recommends it, as a
  follow-up section to this doc, following the same pattern.

## Anti-goals

- Do not change how existing assemblers run or what they output.
- Do not add anything keyed on "one MitoZ result per sample" beyond what the
  shared assemble code already assumes; step 2 will lift that assumption once,
  for all assemblers.
- No network access at run time.

## Constraints and verified facts

Checked against `mitoz assemble --help` in `guanliangmeng/mitoz:3.6` and the
benchmark run script (`MitoPilot_benchmarking/scripts/26_run_mitoz_reads.sh`):

- `mitoz assemble` does assembly plus mito-contig finding in one call. Required:
  `--fq1`, `--outprefix`, `--requiring_taxa`. Relevant: `--fq2`,
  `--assembler {megahit,spades,mitoassemble}` (default megahit), `--clade`,
  `--genetic_code` (default auto from clade), `--thread_number`, `--memory`
  (GB limit for megahit/spades), `--fastq_read_length`, `--min_abundance`
  (default 10), `--slow_search`, `--workdir`.
- `--clade` is a fixed list: Chordata, Arthropoda, Echinodermata,
  Annelida-segmented-worms, Bryozoa, Mollusca, Nematoda, Nemertea-ribbon-worms,
  Porifera-sponges. **No Cnidaria.**
- The taxon filter (`--requiring_taxa`) uses the ete3 NCBI taxonomy database,
  which ete3 downloads on first use into `~/.etetoolkit`. The benchmark mounted
  a pre-built copy. MitoPilot must ship it pre-built.
- Benchmark output file:
  `<prefix>.result/<prefix>.megahit.result/<prefix>.megahit.mitogenome.fa`,
  one or more records, each header carrying `topology=circular|linear`.
- Benchmark settings: megahit, all reads, `--min_abundance` default,
  `--thread_number 4`. MitoZ default megahit k-mer list was used.
- The official image is 6.44 GB. MitoZ is on bioconda; the env is large.
- MitoZ's banner asks that it be credited and cited by downstream software and
  its users. Its licence terms must be confirmed from the upstream repo before
  the image is published (builder task; raise to the owner if it is not a
  standard open licence).

How MitoPilot assembles today (all on this branch):

- One Nextflow process `assemble` (`inst/nextflow/modules/assemble.nf`) with an
  if/elif on `opts.assembler`. Each branch must leave in
  `<ID>/assemble/<opts_id>/`: `<ID>_assembly_<n>.fasta` (headers
  `>ID.<path>.<scaffold> <topology>`), `<ID>_reads.tar.gz`,
  `<ID>_summary.txt`, `assembler.log.txt`, `NF_work_dir_assemble.txt`,
  `opts.txt`. "No assembly" is `<ID>_assembly_0.fasta` with header
  `>No assembly found`.
- Options live in the `assemble_opts` table (one text column of extra flags per
  assembler: `getOrganelle`, `mitofinder`), edited in `assemble_opts_modal`
  (`R/app_assemble_utils.R`) with per-assembler fields shown or hidden on
  `input$assembler` (`R/app_assemble.R`).
- `new_db()` validates `assembler` against a fixed list (`R/init_db.R`).
- Existing projects are upgraded by the backwards-compatibility routine, which
  adds missing columns.
- Tools reach the runtime through `docker/Dockerfile` (separate conda envs for
  heavy tools such as MITOS) and through `inst/native/` (pixi/conda env files,
  `VERSIONS.md`, `native_check()` in `R/native_env.R`, pin test in
  `tests/testthat/test-native-pins.R`).

## Approaches considered

1. **New branch in the existing `assemble` process, MitoZ in its own conda env
   inside the MitoPilot image (chosen).** Mirrors MitoFinder exactly; smallest
   change; all downstream steps untouched. Cost: bigger image.
2. Run MitoZ from its official container via a per-assembler container
   setting. Keeps the MitoPilot image small, but the owner wants one container,
   and the native install would still need MitoZ anyway.
3. A separate MitoZ process and workflow. Duplicates the downstream wiring for
   no benefit.

Owner picked 1.

## Design

### What the user sees

- Assembler dropdown gains "MitoZ".
- When MitoZ is selected, the options modal shows:
  - **Animal group** (`--clade`): dropdown of the nine MitoZ clades. Starts
    empty and is required; never pre-filled. (Curation rulesets are usually
    set after assembly, so at this point the ruleset is often still the
    project default and a guess from it would be wrong. A wrong group makes
    MitoZ discard the real genome as contamination.)
  - **MitoZ options**: free-text extra flags, default
    `--assembler megahit`.
  - A fixed note: MitoZ only supports the listed groups (not, for example,
    cnidarians).
- The group belongs to the options set, like `mitofinder_db` today. A
  mixed-taxa project uses one options set per group. The required dropdown
  plus the note is the only guard; nothing is keyed on curation rulesets.
- An empty group can never run silently. Three guards:
  1. The options modal refuses to save with MitoZ selected and no group,
     with an inline message at the dropdown.
  2. Before an assembly run launches, queued samples are checked; if any
     MitoZ options set has no group, the run does not start and the message
     names the options sets. (Builder: use the existing pre-launch check
     point if there is one; otherwise add the check where the app and
     `new_db`-driven runs both pass.)
  3. The MitoZ branch of the process checks the group first and fails that
     sample alone with the note "MitoZ animal group not set"; other samples
     continue (existing per-sample failure behaviour of `assemble`).
- `new_db(assembler = "MitoZ")` requires a `mitoz_clade` argument (no
  default) and errors if it is missing or not one of the nine.
- Genetic code is not asked for again; the sample's existing genetic code is
  passed through. If MitoZ rejects that code, the run fails with MitoZ's
  message in the log; the flag is never silently dropped.

### Data

- `assemble_opts` gains two text columns: `mitoz` (extra flags) and
  `mitoz_clade`. Added to new projects and, through the existing
  backwards-compatibility routine, to old ones.
- `--requiring_taxa` is set to the same value as the clade's taxon name
  (for example clade `Annelida-segmented-worms` gives taxon `Annelida`), which
  is how the benchmark ran it at the broadest level. A user who wants a
  narrower filter can add `--requiring_taxa <name>` in the extra flags, which
  then takes precedence. (Builder: confirm argparse lets the later flag win, or
  strip the default when the user supplies one.)

### Pipeline

New `elif [ opts.assembler = "MitoZ" ]` branch in `assemble.nf`:

- Run `mitoz assemble` from its conda env on the preprocessed paired reads,
  with `--clade`, `--requiring_taxa`, `--genetic_code` (sample value),
  `--thread_number` (opts cpus), `--memory` (opts memory), measured
  `--fastq_read_length`, and the extra flags.
- Uses all reads (no subsampling), as benchmarked.
- Output mapping, same rules as the MitoFinder branch:
  - no mitogenome file or empty: `>No assembly found`;
  - one record: one path, one scaffold, topology from MitoZ's header;
  - several records: one path with several scaffolds, each keeping MitoZ's own
    topology call, so a circular genome plus a stray fragment does not lose
    its circular call. Builder: confirm coverage, scaffold join, and the
    details modal tolerate a circular scaffold inside a multi-scaffold path;
    if not, fall back to all-linear as MitoFinder does and say so.
    Checked in Task 8 (`dev/mitoz/E2E.md`): tolerated, so per-record topology
    stays. Coverage extends only the circular scaffold, the details modal shows
    both badges, and scaffold join ignores input topology (it strips the FASTA
    description), so all-linear input would give the same joined Path 0. A
    joined Path 0 is linear unless its ends overlap, whatever the input.
- `--fastq_read_length`: longest read among the first 10,000 of R1 after
  preprocessing.
- MitoZ runs with its own env's `bin` first on a clean PATH so its bundled
  megahit, spades, and hmmer cannot mix with the main env's copies. One image
  is a hard requirement; do not fall back to a separate container.
- The branch starts by checking the MitoZ env exists and exits with a plain
  "MitoZ is not installed in this image/environment" message if not. This is
  the "fails early" mechanism for both Docker and native runs.
- Write the standard side files. `assembler.log.txt` is MitoZ's captured
  output. `<ID>_summary.txt` is an empty placeholder as for MitoFinder.
  `<ID>_reads.tar.gz`: the preprocessed read pair, same layout as the
  MitoFinder branch, because the coverage step maps those reads back to the
  assembly. (An earlier draft said a note file would do; the first real
  pipeline run showed coverage then fails for every MitoZ sample.) The
  coverage step treats MitoZ like MitoFinder and MapToRef.
- Clean up megahit intermediates before publishing.
- The assemble SQL read and opts map pass the two new columns through.

### Install

- Docker: MitoZ 3.6 in its own conda env (same pattern as MITOS), with the ete3
  taxonomy database downloaded and built at image build time (the build has
  network) into a fixed path readable by any user ID, and the process pointed
  at it so nothing is downloaded at run time. Report its size.
- Native: a `mitoz` env file under `inst/native/envs/`, an entry in
  `VERSIONS.md` and the pin test, MitoZ listed as an optional tool in
  `native_check()`, and the installer building the ete3 database once at
  install time.

### Docs and tests

- NEWS entry; assembler mentions in the vignettes and help text updated;
  MitoZ citation added wherever assembler citations are listed.
- Unit tests: options columns created and migrated; clade required and
  validated in the modal save path and in `new_db`.
- End-to-end: one shipped fish test sample assembled with MitoZ through
  assembly, coverage, BLAST, lock, and annotation in the rebuilt image.
  Check a multi-contig result (manufacture one if no test sample gives it).

## Known behaviours to accept, not fix here

- MitoZ's own filters can discard a correct genome (benchmark: a sheep contig
  labelled non-mitochondrial by the fast classifier; a snail contig just under
  the abundance cutoff). Standalone, this shows as a failed assembly. The help
  text should mention `--slow_search` and `--min_abundance` as things to try.
- Image size grows by several GB. Measure and report it.

## Left to the builder

- Exact env/packaging details, ete3 database location, and how the process
  finds it.
- Flag-precedence handling for user-supplied `--requiring_taxa`.
- Wording of messages and help text (plain language, no em dashes, ASCII in R).
