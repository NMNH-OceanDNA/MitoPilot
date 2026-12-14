# Auto assembly engine: design

Step 2 of the Auto assembly feature. Step 1 (MitoZ as an assembler) is done.
Step 3 (comparison screen and suggested pick) has its own design later.

## Intent

A user who is not sure which assembler suits their data picks "Auto" for a
sample. MitoPilot runs several assembly methods on the same reads, side by
side, carries every result through the rest of the assembly workflow, and lets
the user pick one. Auto is a comparison tool chosen from the start, not a
rescue for failed samples.

## Goals

- All methods for a sample run at the same time, in one Nextflow run, next to
  ordinary samples.
- Every candidate gets the full treatment: depth and GenBank search.
- After the pick the sample behaves exactly like a single-method sample.
- As close to the current implementation as possible. Ordinary samples are
  not affected.

## Non-goals

- The comparison screen and suggested pick (step 3). Step 2 ships a plain
  table with a "Use this" button.
- MapToRef as an Auto member.
- User-assembly projects and long-read projects.
- NOVOPlasty.
- Reusing results when the Nextflow cache is not available (see "Reruns").

## Anti-goals

- Mixing pieces from different methods in one final genome. The user picks
  one method and only its results are used.
- Any change in results, records, or files for samples that do not use Auto.
- Locking or annotating an Auto sample before a pick.

## What exists today (measured)

- One result per sample. `assemble.assemble_opts` names both the options set
  and the result folder `out/<ID>/assemble/<set>/`.
- A sample may already hold several alternative assemblies ("paths").
  Sequence names are `<ID>.<path>.<scaffold>`, files are
  `<ID>_assembly_<path>.fasta`, and records are keyed (ID, path, scaffold).
  Depth runs once per assembly file. The GenBank search, reference fetch, and
  record writing take a list of files per sample.
- Everything after the assembly job is keyed by sample ID alone, and clears
  any record of that sample not written by the current run
  (`WHERE ID = ? AND time_stamp != ts`).
- Scaffold joining only runs for samples with exactly one path.
- `assemblies.ignore` hides a unit from annotation.
- Depth for GetOrganelle uses only the reads GetOrganelle recruited. Depth
  for MitoFinder, MitoZ, and MapToRef uses the full preprocessed reads.
- Editing an options set marks unlocked samples that use it as ready to
  rerun, and is refused if a locked sample uses it. Sets cannot be renamed or
  deleted.

## Approaches considered

**1. Candidates as paths of one sample (chosen; owner's idea).** Fan out to
one assembly job per set, give each set its own block of path numbers, merge
the results per sample, and run the unchanged later steps once per sample on
all of them. The pick removes the other candidates from the sample's records.
- For: runs in parallel in one run; full workflow on every candidate; later
  steps unchanged; no copies of results; no second run after the pick.
- Against: a rerun rewrites all candidates of the sample (the Nextflow cache
  makes unchanged ones instant); no scaffold joining before the pick;
  changing the pick needs a short rerun.

**2. One pass per method, one after another, results copied to a shelf.**
Rejected by owner: compute time adds up.

**3. Side-by-side full runs on scratch database copies.** No workflow change,
but several runs, logs, and reports per click, and repeated trimming.

**4. Separate Auto workflow that stops after assembly, then a short finishing
run after the pick.** Rejected by owner: all candidates should get the full
workflow.

**5. Rework every later step to key on sample plus set.** About 55 places in
code with a history of write-order bugs. Not needed given approach 1.

## Design

### Auto sets

- "Auto" is one more choice in the assembler dropdown of the options window.
- An Auto set is a named options set, like any other, whose content is a list
  of ordinary sets ("members"). It lives with the other sets and shares their
  name space.
- The window shows one row per assembler (GetOrganelle, MitoFinder, MitoZ),
  each with a dropdown of that assembler's sets plus "skip", and a way to add
  another set of the same assembler. The same assembler may appear more than
  once with different sets.
- Defaults: GetOrganelle and MitoFinder start on their default sets. MitoZ
  starts on "skip", because a MitoZ set needs an animal group.
- Rules: at least two members; no MapToRef members; no Auto set as a member.
- Each member gets a block number (1, 2, 3, ...) when it is added to the Auto
  set. A block number is never changed and never reused in that Auto set,
  even if a member is removed or the list is reordered.

### Running

- An Auto sample is a sample whose set is an Auto set. It is marked ready and
  admitted to a run exactly like any other sample.
- Reads are trimmed once per sample.
- The sample fans out to one assembly job per member. Jobs for all members
  and all samples run at the same time under the normal scheduler.
- Each assembler is its own named step in the run (GetOrganelle, MitoFinder,
  MitoZ), reusing the existing assembler commands so results match a normal
  run of that set.
- Each job writes to `out/<ID>/assemble/<member set name>/`, as today.
- Path numbers carry the block: member block 2 produces paths 201, 202, ...
  File names and sequence names use these numbers from the start
  (`<ID>_assembly_201.fasta`, `>ID.201.1`). Nothing is renamed later. This
  needs a number offset in each assembler's naming code (GetOrganelle,
  MitoFinder, and MitoZ); the offset is zero for ordinary samples.
- A member's own maximum paths and maximum scaffolds are applied to that
  member's result alone. A member that exceeds them, is empty, or crashes is
  a failed candidate; the others carry on.
- Minimum assembly length is one value per sample, set on the Auto set, and
  applies to every candidate. The members' own minimum lengths are not used
  (the later steps read one value per sample).
- The sample's status and notes are written once, after the merge. Failed
  members never write the sample's status themselves; their outcome goes to
  the candidates table.
- Depth runs per candidate from the full preprocessed reads for every
  assembler, including GetOrganelle, so depth is comparable across methods.
  Ordinary GetOrganelle samples keep today's behaviour.
- All usable candidates of a sample are then merged into one multi-path
  result and handed to the unchanged later steps: record writing, GenBank
  search, reference fetch. Files those steps publish per sample (search
  results, fetched references) go to `out/<ID>/assemble/<Auto set name>/`.
- The sample fails only if every candidate failed.
- Scaffold joining does not run before the pick (the sample has more than one
  path).

### Candidates table

One small new table, one row per (sample, member set): block number, status
(ok or failed), notes (failure reason), and time stamp. Written by the run.
Sequences, depth, and GenBank hits for a candidate are the ordinary records
of its paths.

### Until a pick

- The sample's status reads "Auto: n results, pick one".
- It cannot be locked, and it is not offered to annotation.
- Detail, output, and reference buttons are replaced by "Compare and pick".

### Picking (bare-bones in step 2)

- A plain table, one row per candidate: set, assembler, pieces, lengths,
  circular or linear, mean depth, closest GenBank relative with identity,
  notes. Failed candidates are listed but cannot be picked.
- "Use this" on a candidate:
  - removes the other candidates from the sample's records (sequences,
    search hits, annotation entries). Their files stay in their own folders.
    The ignore flag is not used for this: it already means "too short",
    "ignored by the user", and "replaced by the joined result".
  - rewrites the sample's summary (paths, pieces, length, topology, notes)
    from the picked candidate;
  - points the sample at the picked member set, and records the Auto set and
    the pick on the sample;
  - copies the per-sample search results and the sample's fetched references
    from the Auto folder into the picked set's folder, where curation, ORF
    review, liftover, and join redo look for them.
- The sample's reference stays the one the run chose across all candidates.
  The user can change it with the existing "Set as reference".
- From here the sample holds one method's results only and is a normal
  single-method sample: lock, annotate, curate, scaffold join redo. Mixing is
  impossible because the other candidates are no longer in its records.
- Changing the pick: the sample is rerun as Auto (see below), then picked
  again. With resume on, the assembly jobs come from the cache, so this
  takes minutes. Edits made to the earlier pick are lost; the app warns
  first. Refused while the sample is locked.

### Reruns and changed settings

- Editing a member set, or the Auto set's list, marks every unlocked Auto
  sample that uses it as ready to rerun, the same way a set edit works today.
  "Uses it" covers both a sample still pointing at the Auto set and a picked
  sample pointing at a member, found through the Auto set recorded on it.
  The edit is refused if a locked sample uses the set directly or through an
  Auto set.
- A rerun always runs the sample as Auto again: the sample is pointed back at
  its Auto set, the pick is cleared, and every candidate is rewritten.
- Unchanged members are not recomputed when resume is on: their assembly jobs
  come from the Nextflow cache. With resume off, a cleared work folder, or a
  change upstream (trimming, a MitoPilot update), all members rerun. Owner
  accepted this.
- Manual sequence edits on any candidate are overwritten by a rerun, as with
  any re-assembly today. The app warns before marking a picked sample for
  rerun.
- Single set to Auto: the sample reruns. Auto to single set: allowed after a
  pick by clearing the Auto set on the sample; before a pick it is a normal
  change of set and the sample reruns.

### Guards

- The MitoZ animal-group check at launch covers Auto members.
- Lock refused without a pick.
- A member's maximum paths cannot exceed 99 (block size).

### Existing projects

- The update adds the new table and columns. The "needs updating" check must
  report a project that lacks them (step 1 lesson).

## Left to the builder

- Names and storage: how an Auto set stores its members and block numbers,
  and the columns that record a sample's Auto set and pick.
- Whether the fan-out lives inside the existing assemble workflow or in a
  small new one in front of it. Either way the later steps stay as they are.
- The depth step needs a new branch that takes the trimmed reads directly
  for Auto candidates, plus the wiring to bring those reads to it.
- How the per-sample merge avoids waiting on a crashed job until the end of
  the run. Suggested: every assembler branch always leaves an empty-result
  placeholder, as MitoZ does.
- Whether annotation entries for all candidates are created by the run and
  trimmed at the pick, or created at the pick.
- Join redo after a pick must use the picked candidate's file, not the first
  assembly file it finds in the folder (older files from earlier runs of the
  same set may still be there).
- The app screens that count or score all paths of a sample (details window,
  join eligibility) only open after a pick, when one candidate remains.

## First build task: a small proof

Before anything else, prove on real samples:
- three-digit path numbers work through depth, GenBank search, reference
  fetch, the app's assembly screens, annotation, and export;
- the depth step accepts several results for one sample from different
  folders;
- scaffold join redo works after a pick;
- an unchanged member is a cache hit when another member's set is edited.

## Known costs

- Disk: one reads archive per member per sample.
- GenBank search time grows with the number of candidates.
- No scaffold joining before the pick; a fragmented candidate is compared
  unjoined.
- Path numbers look odd (201); screens show the set name beside them.

## How we will know it works

- A project with ordinary and Auto samples completes in one run, with all
  members of a sample running at the same time.
- Ordinary samples: records and files identical to the same run without the
  feature.
- For an Auto sample, the picked assembly is the same sequence as running
  that member set alone (GetOrganelle depth values differ by design).
  Annotation and curation match too when the reference is the same; the
  reference is chosen across all candidates, so it can differ.
- Editing one member reruns the sample; with resume on, only that member's
  assembly job executes.
- A member that fails leaves the other candidates usable.
- Projects from 1.6.1 and from step 1 open, update, and run.
