# MitoFinder sensitive-search rescue: design

Date: 2026-12-17. Branch: `assembly-auto-mode`. Size: small change.

## Why

MitoFinder picks mitochondrial contigs with a DNA search in BLAST's default
mode (megablast), which needs long exact matches. For groups far from every
reference (copepods, many annelids) a complete mitogenome can sit in the
assembly and get zero hits. Seen on a real sample: Harpacticoida
BMOO_18066_FRANKEN_04_E07, 5 h metaSPAdes assembly, "no mitochondrial contig",
yet contig NODE_384 (15,979 bp, 36x) is the mitogenome (best match 69%
identity on COX1).

## Goal

When MitoFinder finishes its assembly but reports no mitochondrial contig,
MitoPilot looks again with a sensitive search and, if it finds convincing
contigs, delivers them as a normal MitoFinder result.

## Not goals

- No change to MitoFinder's own code.
- No user switch or new option. Rescue is automatic and only runs after a
  first pass that found nothing.
- No rescue for crashed or killed assemblies (nothing to search).
- No change to samples where the first pass found something.

## Must not happen

- A clean failure turning into a junk multi-contig "result" from weak
  look-alike hits.
- Any extra run time or changed output for samples that already work.

## Approaches considered

1. **Inside the same assembly job (chosen by owner).** Right after
   MitoFinder reports nothing, same job runs the rescue on the contigs
   already on disk. About a minute extra on failed samples only; no new
   pipeline step; multi-method flow on this branch untouched.
2. Separate pipeline step after assembly. Own log and retry, but more
   plumbing, the multi-method flow must learn a new step, and a second queue
   wait for a one minute task.
3. Reuse the user-assembly mito finder as is. Dropped: it searches in the
   same strict mode, so it misses the same samples.

Who decides which contigs count (owner chose): MitoPilot filters first, then
MitoFinder finishes. Rejected: MitoFinder alone (its "any hit counts" rule
lets about 8 false contigs through on the test sample), and pruning after
MitoFinder (circularity and naming already done by then).

## How it works

All inside the MitoFinder branch of `inst/nextflow/modules/assemble.nf`,
after the first MitoFinder run:

1. **Trigger.** No `*mtDNA_contig*.fasta` in MitoFinder's Final_Results, and
   MitoFinder's assembly file exists (the `<id>_link_<assembler>.scafSeq`
   link it makes for megahit, metaspades, or idba). Otherwise skip.
2. **Sensitive search.** `blastn -task blastn`, e-value 1e-5, MitoFinder's
   own gene file (`contig_id_database.fasta`, already built from the user's
   reference) as query against contigs of 1 kb or longer. Uses MitoFinder's
   bundled `blastn`.
3. **Filter.** New exported R function (working name
   `mitofinder_rescue_pick()`), in a new `R/mitofinder_rescue.R`. Reads the
   hit table, folds gene-name spellings together (COI, COX1, CO1, and so
   on), keeps contigs with hits to **at least 3 different genes** and within
   MitoFinder's size limits (1 kb to 25 kb), writes them to a FASTA. Pure
   function on a data frame, unit tested.
4. **Finish with MitoFinder.** If anything was kept: run MitoFinder again on
   the kept contigs (`-a`), same reference, genetic code, and `--ignore`,
   in a separate sub-folder, with `-c` pointing at a config whose
   `blastfolder` holds a stand-in `blastn` (adds `-task blastn` when no task
   is given; every other BLAST program is a link to the real one). MitoFinder
   then does circularity, trimming, and its usual output files.
5. **Hand back.** The existing "format assemblies" code reads the rescue
   run's Final_Results in place of the empty first-pass one. Downstream sees
   an ordinary MitoFinder result.
6. **Tell the user.** Rescue's search summary and second MitoFinder log are
   appended to `assembler.log.txt`. Sample gets an assemble note saying the
   mitogenome was found by the sensitive search.
7. **Nothing kept, or rescue errors out:** "No assembly found", exactly as
   today. Rescue failure never fails the job.

## Assemblers

Works for every MitoFinder assembler (MEGAHIT, metaSPAdes, IDBA-UD): the
trigger looks for whichever `<id>_link_*.scafSeq` MitoFinder left. Contig
length must be measured from the sequence, never read from the contig name:
MEGAHIT and IDBA names differ from metaSPAdes's `NODE_x_length_y_cov_z`.
Testing must include a MEGAHIT run (the default assembler); the evidence
below is metaSPAdes only.

## Evidence (throwaway test, 2026-12-17)

On the copepod sample, in the 1.6.1 container:

- default search: 0 hits; `-task blastn`: 497 hits.
- Filter view: NODE_384 hits 8 different genes (best score 509); every other
  hit contig hits 1 or 2 (best score 81 or less). "At least 3 genes" keeps
  only NODE_384.
- MitoFinder `-a` on NODE_384 with the stand-in `blastn`: "Circularization:
  Yes", final length 15,924 bp, 82 seconds.

## My calls (not owner decisions)

- Search type is DNA `blastn` mode, not protein search: ships with
  MitoFinder, no new dependency.
- Threshold of 3 genes is fixed, not a user setting. Based on one sample;
  the plan includes trying it on the other failed copepod and annelid
  assemblies if their contigs can be fetched.
- Stand-in `blastn` folder and config are created at run time inside the
  job's work folder (no Dockerfile change beyond the usual package rebuild).
- Note wording: "Found by sensitive search (MitoFinder's default search
  found no mitochondrial contig)".

## Left to the builder

- Exact way the assemble note reaches the database (follow how existing
  assemble notes are set on this branch).
- Whether the rescue shell block is inline or a small script under
  `inst/nextflow/bin/`.
- Test fixtures: a tiny contig set with one multi-gene contig and decoys.

## Needs

Container rebuild for the change to reach a cluster. NEWS entry under the
development version.

## Contig size limits (added 2026-12-17)

The rescue honours `--min-contig-size` and `--max-contig-size` from the user's MitoFinder options, in both its own filter and the finishing run. Other user options are not carried over.
