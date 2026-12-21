# Carry all multi-method results into Annotate, pick after annotation

Design, 2026-12-20. Branch `assembly-auto-mode`. Status: awaiting owner approval.
Mockups (made-up numbers): `dev/annotate_multi_method/mockups/` (`1_table_and_tracks.png`, `2_side_by_side.png`).

## Intent

Today a multi-method sample must be reduced to one result ("Compare and pick" in
Assemble) before it can be locked and annotated. But the annotation is itself
evidence about assembly quality: a weaker assembly loses genes or breaks
proteins with internal stop codons. The owner wants to be able to carry every
method's result through annotation, compare them with the annotation in hand,
and only then pick the one to keep.

## Goals

- A qualifying unpicked multi-method sample can be locked in Assemble with all
  its results, appears in the Annotate table, and runs through the annotation
  workflow like any other sample.
- After annotation, the user must pick exactly one method before editing,
  marking ready for export, or exporting.
- A "Compare and pick" window in Annotate that shows everything the Assemble
  one shows, plus annotation evidence.
- After the pick, the sample behaves as an ordinary single-method sample.

## Non-goals (this round)

- Samples where any working method gives more than one path or more than one
  non-ignored contig. Those must still be picked in Assemble. (Owner: "save
  that for later".)
- Editing annotations of any result before the pick.
- Pairing individual gene copies across methods.
- Bulk or automatic picking. The user always picks.

## Anti-goals

- Never pool contigs from different methods in annotation, curation,
  validation, or export. Each method's contig is its own unit end to end.
- Never let an unpicked sample reach export.
- Picking in Assemble before locking must keep working exactly as today.

## How it works today (verified in code, 2026-12-20)

- An unpicked multi-method sample keeps every method's result in `assemblies`
  as path blocks (`path = block * 100 + n`); `assemble.assemble_opts` equals
  `assemble.auto_set`, `auto_pick` is NULL. `auto_unpicked(con, ids)` returns
  such samples.
- Assembly already seeds one `annotate` row per non-ignored unit
  `(ID, path, scaffold)` (`inst/nextflow/modules/assemble_workflow.nf` ~642-674).
- The annotation workflow is per unit at every step: `annotate.nf`,
  `curate.nf`, `validate.nf` all take and emit `(id, path, scaffold)`; the
  writer in `validate.nf` deletes and writes only its own unit's rows.
  Validation (duplicates, missing, counts) is computed inside one unit.
- WF2 looks for a unit's FASTA and coverage file at
  `<dir_out>/<ID>/assemble/<assemble_opts>/<ID>_assembly_<path>.fasta`
  (`annotate_workflow.nf` ~52, ~76). For an unpicked sample `assemble_opts` is
  the multi set, but each method's FASTA and coverage file sit in that
  method's OWN set folder (seen in `~/MitoPilot_scratch/auto_e2e/fan2/out`:
  `default/..._101.fasta`, `MitoFinder_default/..._201.fasta`,
  `mitoz_chordata/..._301.fasta`). The multi set folder holds only the GenBank
  search results and fetched references (`blast_genbank_*`, `blast_ref_*`,
  `blast_db_VERSION.txt`). So WF2 as written would not find the files.
- Curation uses each contig's own closest GenBank reference
  (`assemblies.blast_accession`, `curate_workflow.nf` ~12) and reads fetched
  references from the sample's `assemble_opts` folder (~42-58).
- `auto_pick_candidate()` (`R/auto_assembly.R`) deletes the losing blocks from
  every table that has `ID` + `path` (so `annotate` and `annotations` too),
  saves a full backup first (`auto_pick_backup`), and `auto_unpick()` restores
  it. Pick also copies search results and references from the multi set folder
  to the picked set's folder.
- Four gates stop the flow today:
  1. Lock refuses unpicked samples ("Pick a result first",
     `R/app_assemble_utils.R` ~1357).
  2. The Annotate run step drops unpicked samples (`R/app_run_pipline.R` ~182).
  3. `auto_pick_candidate()` and `auto_unpick()` refuse locked samples.
  4. The WF2 sample query itself excludes unpicked samples
     (`annotate_workflow.nf` ~26-30, the `NOT EXISTS ... auto_set IS NOT NULL
     AND auto_pick IS NULL` clause). Check `curate_workflow.nf`,
     `validate_workflow.nf`, and `orf_workflow.nf` for the same clause.
- The Annotate table shows one row per unit (`fetch_annotate_units()` in
  `R/app_annotate_utils.R`).
- The Assemble compare window: `auto_compare_modal()`, `auto_compare_table()`,
  `auto_cross_ui()`, `auto_ref_ui()` in `R/app_assemble_utils.R`;
  ranking `auto_rank()` in `R/auto_checks.R`; viewer `crossview.js` (already
  has a gene lane, used for reference genes in the GenBank alignment panel).

## Approaches considered

1. **Let the results flow through as they are (chosen).** Open the three
   gates for qualifying samples, fold the per-unit rows into one sample row in
   the Annotate table, add an Annotate compare window, extend the ranking,
   guard editing and export until picked. No new storage, no workflow
   rewiring. Cost: annotation runs once per method.
2. **Annotate during assembly as one more check.** No lock changes, but the
   owner asked for the normal lock, Annotate table, WF2 route, and annotation
   settings live in the Annotate module, so this would be a throwaway preview
   redone after the pick. Rejected.
3. **Split the sample into one pretend sample per method.** Sample IDs run
   through files, metadata, and export; and the owner wants one row per
   sample. Rejected.

Owner picked approach 1 on 2026-12-20.

## Design

### Which samples qualify

An unpicked multi-method sample qualifies when every method that produced a
result has exactly one path with exactly one non-ignored contig. Failed
methods are simply absent. At least two results must remain (with one, the
user should just pick it).

### Locking in Assemble

- Lock accepts qualifying unpicked samples. The "Pick a result first" alert
  stays for unpicked samples that do not qualify, with wording that says why
  (a method gave more than one path or contig).
- Locking a qualifying unpicked sample is opt-in by the act of locking it
  without picking; the lock toast says the sample went to Annotate with N
  results to compare there.
- Unlocking an unpicked annotated sample behaves like any unlock: it leaves
  Annotate, its annotations are dropped the same way as for other samples, and
  the Assemble compare window is available again.

### Annotation workflow

- The run step no longer drops qualifying unpicked samples; every unit of the
  sample runs.
- The WF2 queries drop their "unpicked" exclusion for qualifying samples.
- Assembly inputs (FASTA, coverage file) are looked up in the member set's
  folder, resolved from the unit's path block through the multi set's
  `auto_members`. References and search results keep coming from the sample's
  `assemble_opts` folder (the multi set folder before the pick, the picked
  set's folder after, where the pick already copies them). No files are
  copied at lock time. After the pick `assemble_opts` is the member set, so
  the plain lookup works again, including for a later re-annotation.
  (Author's call after the reviewer found the folder mismatch.)
- Each method's contig is curated against its own closest GenBank reference,
  as any contig is today. Usually all methods share the same one; when they do
  not, the methods table already shows each result's reference, so the user
  can see it. No forcing of a shared reference. (Author's call.)
- Annotation, curation, and gene-search option sets are per sample for a
  folded row: a change applies to every unit. Per-method variation is out of
  scope.
- The per-unit steps themselves need no change. This must be proven by a real
  run first (see Build order).

### Keeping some methods for annotation (owner change, 2026-12-20)

Replaces the all-or-nothing rule ("every method must give exactly one
contig, or the sample cannot be carried"). The user chooses which methods'
results go to annotation. No method count is assumed anywhere: 2 of 3, 2 of
4, 4 of 6 all work.

- **Where:** the Assemble "Compare and pick" window. Each method row has a
  "Keep for annotation" tick box. Methods that gave exactly one contig start
  ticked. A method that did not (several contigs, several paths, or no
  result) has its box disabled with the reason beside it; it cannot be kept
  yet. The choice is saved with a button, "Keep ticked methods for
  annotation", and can be changed any time before locking.
- **By hand, per sample (owner):** nothing is chosen automatically. A sample
  in which some method cannot be kept is refused at lock until its choice has
  been saved in the window. A sample in which every method gave one contig
  keeps today's behaviour: locking carries all of them, no choice needed
  (confirmed by owner, 2026-12-20).
- **At least two kept.** With fewer than two methods kept, or only one
  method that can be kept, the sample cannot go to annotation unpicked; the
  user picks a method the usual way.
- **Left-out methods are kept in the project,** marked as left out, and are
  not annotated. Unlocking the sample in Assemble makes all methods
  available again and the choice can be redone.
- **Annotate module:** left-out methods do not exist there. They are not in
  the folded row's count, not in the compare window's table or viewers, not
  in the side-by-side table, and cannot be picked. To use one, unlock in
  Assemble first. The folded row reads "Multi: <kept> results, pick one".
  In the Annotate comparison window the Files on disk panel leaves out the
  folders of methods not kept for annotation.
- **After annotation,** comparisons and checks are recomputed among the kept
  methods only.
- **Picking** one of the kept methods removes the others, kept or left out,
  exactly as a pick does today.

### Assembly details per method (owner request, 2026-12-20)

From each method's row in the Assemble "Compare and pick" window (sample not
locked, not picked) the user can open the assembly details window for that
method's result, and is returned to the comparison window, refreshed, on
closing it. Study with code references:
`dev/annotate_multi_method/DETAILS_PER_METHOD.md`.

- **Stage 1, view:** coverage, contigs, and paths of that one method, read
  from that method's own folder. Other methods' contigs are not shown.
- **Stage 2, edit within the method:** ignore and un-ignore contigs, and
  settle alternative paths, acting on that method's contigs only. Nothing at
  sample level changes (state, lock, notes, length summary stay as they are).
  The comparison table, the "Recommended" ranking, and the keep-for-annotation
  rule count non-ignored contigs only, so a fragmented method reduced to one
  contig becomes keepable.
- **Not yet: joining contigs into a scaffold.** The join controls are hidden
  in this mode with one line saying joining is not available for multi-method
  samples yet. It needs a pipeline mapping step per method and a per-method
  slot for the scaffold; it is held until the fragmented-assembly review
  window is rebuilt (owner).
- **After an edit:** per-contig checks and the GenBank reference alignment of
  the edited method are recomputed in the app where possible; the
  method-vs-method comparison cannot be (pipeline only), so pairs involving
  an edited method read "comparison not available until the sample is run
  again". No false differences are ever drawn.
- The details window for ordinary samples is unchanged.

### Fresh comparisons after annotation (added 2026-12-20, found during the build)

Annotation changes the stored sequence of each contig: circular contigs are
rotated to the start gene (and may be reverse-complemented), linear contigs
are trimmed, curation may reverse-complement any contig. None of this is
recorded as an offset. The comparisons saved at assembly time (`auto_cross`,
`auto_checks`) are therefore in the old frame; laid over the new sequences
they produce false differences and "not lined up" results. The reference
alignments (`blast_ref_alignment`) and depth are already refreshed by the
annotation workflow. Details: `dev/annotate_multi_method/STALE_COMPARISONS.md`.

- At the end of the annotation workflow, for units of unpicked multi-method
  samples only, the checks and the pairwise comparisons are computed again on
  the post-annotation sequences, reusing the existing steps
  (`auto_checks.nf`, `auto_cross.nf`), and replace the old rows.
- Safety net in the app: comparison and check rows older than the unit's
  current sequence are never drawn. The window then says the comparison is
  not available for that result, instead of showing false differences.
- Consequence: in the Annotate window, lengths, repeats, and differences
  describe the sequences as annotated (rotated, trimmed), which is also the
  frame the gene positions are in.
- Converting old coordinates through rotation and trim was rejected: the
  offsets are not recorded and the arithmetic is fragile.
(Author's ruling during the build; owner informed.)

### Failed annotations marked Failed (owner approved, as built)

- A side step at the end of the annotation run marks every contig that was
  selected for the run but did not finish as Failed (state 3), with a note
  naming the step it stopped at. This applies to every sample, not only
  multi-method ones.
- It never touches contigs that finished. A cancelled run marks nothing.
- No automatic retry: as in Assemble, the user resets the contig to Ready to
  run by hand.
- A rerun of the assembly workflow (WF1) clears a saved keep choice.

### Annotate table

- One row per sample for an unpicked multi-method sample (the rows of its
  units are folded). Ordinary multi-contig samples keep one row per contig.
- Folded row: sample-level values shown (ID, taxon, lock, option sets);
  per-contig values blank (length, topology, gene counts, missing, extra,
  warnings, structure, BLAST hit, and the like). Assembly option set column
  shows the multi set as the Assemble table does. Notes cell says how many
  results wait for a pick.
- State rolls up: "Completed" only when every unit is done; otherwise the
  least advanced state among the units.
- Row actions on a folded row apply to all its units (set state, option sets,
  lock toggles that are allowed).
- "Compare and pick" button in the same place and style as in the Assemble
  table, shown once no unit is still waiting or running. A method whose
  annotation failed does not block the others: it is listed in the window as
  failed, with no annotation columns, no gene track, and no "Select this
  method" button. To keep such a result anyway, the user reruns it or unlocks
  and picks in Assemble. (Author's call.) Details button is absent on a folded
  row.
- After a pick made in Annotate: normal row, Details as usual, plus the
  undo-pick button (rotate-left icon). A sample picked in Assemble, then
  locked and annotated, shows Details only, as before this feature.

### Guards until picked

- Annotation details window cannot be opened for an unpicked sample.
- Cannot be locked in Annotate (ready for export). Message names the reason.
- Export never lists it; if a selection includes one, a message says it was
  skipped and why.
- Reference override, liftover, and any other per-contig action on the row are
  disabled the same way.
- Every project-wide view that reads `annotate` or `annotations` across
  samples (export table and groups, outlier review and its alignments, gene
  name review, bulk "ready for export", liftover source lists, summaries)
  leaves unpicked samples out. One shared helper decides "unpicked" (build on
  `auto_unpicked()`); no view rolls its own test. The builder must sweep for
  such readers rather than trust this list. (Author's call.)

### Compare and pick window (Annotate)

Same window as Assemble (reuse, do not fork: one modal builder with an
"annotated" mode), with these additions:

1. **Methods table**: all current columns, then annotation columns: PCGs,
   tRNAs, rRNAs, Missing, Extra, Internal stops, Warnings. Missing, Extra, and
   Internal stops name the genes when few. Missing, Extra, Internal stops, and Warnings cells worse than the best
   row are tinted; the gene counts are left plain. In the Annotate window
   the annotation columns sit directly after Length, ahead of the BLAST
   columns, so they are visible without scrolling sideways. (Owner,
   2026-12-20.)
2. **Gene tracks** in the "Results compared with each other" viewer and the
   "Alignment to GenBank reference" viewer: one gene lane under each method's
   contig, coloured by type (PCG, rRNA, tRNA), genes with an internal stop
   outlined in red. A "Genes" toggle button beside the existing "Depth"
   toggle, on by default in Annotate.
3. **Annotations side by side** (new collapsible panel, layout B in the
   mockup):
   - One row per gene name, one cell per method. Cell: length and a check
     mark, or a short problem tag ("internal stop", "incomplete stop"), or
     "not found".
   - Multiple copies: cell reads `2 copies: 68, 69 bp`. No pairing of copies
     across methods.
   - Joined genes (introns, frame shifts; JOIN note or the clade's intron
     rule): pieces count as one copy. Cell shows spliced length and
     `2 parts`. Start codon from the first part, stop from the last, internal
     stops judged on the spliced protein, as export does
     (`splice_join_cds()`).
   - A row is a "difference" when methods disagree on any of: presence, copy
     count, number of parts, length(s), strand, start codon, stop codon,
     checks. Raw start and end positions never count, since each assembler
     starts a circular contig at a different base.
   - Switch: "Differences only" / "All genes". Type filter (PCG, rRNA, tRNA).
   - Clicking a gene row opens a detail table underneath: one line per method
     per copy or part, with start, end, length, strand, start codon, stop
     codon, and full warning text; below it the gene alignment (item 4).
   - Read-only.
4. **Gene alignment** (added 2026-12-20 at owner request), inside the opened
   gene row of the side-by-side table, for PCGs and rRNAs only (no tRNAs):
   - Same kind of view as the gene alignment in the annotation details window,
     with no editing controls.
   - Rows: one per method (one per copy when a method has several, labelled
     "copy 2"), then the reference rows.
   - PCG: protein alignment. Joined genes use the spliced protein. Internal
     stops show as `*`. References: the reference proteins saved with each
     method's gene (`annotations.refHits`), pooled across methods, duplicates
     dropped, best five by similarity.
   - rRNA: nucleotide alignment. References: the matching rRNA region of the
     closest GenBank reference genome plus saved nucleotide hits, as the
     details window does.
   - A method that lacks the gene has no row; the line above the alignment
     says so.
   - Line above the alignment: "Methods identical" or "Methods differ at N
     positions" (counted between method rows only, references ignored).
   - Differences are highlighted two ways (owner chose this over drawing the
     alignment in our own viewer, 2026-12-20): a "Differences" row at the top
     of the alignment with a mark at every column where the method rows
     disagree; and a clickable list beside the summary line, one entry per
     difference, reading position and each method's letter (for example
     `402: G / * / G`), which scrolls the alignment to that column. Runs of
     neighbouring differing columns are one entry. Long lists show the first
     20 and a count of the rest.
   - Built on demand when the gene row is opened, in the app, with the same
     alignment calls the details window uses; kept for the life of the
     window so reopening a gene is instant. Not computed in the pipeline.
     (Author's call.)
   - This replaces the plain "view protein" button of the mockup.

### Recommended badge

In the Annotate window the order is:

1. Circular (expected topology)
2. Right length
3. Fewest missing genes
4. Fewest internal stops
5. No big repeats
6. Even coverage
7. Low error
8. Fewest extra genes, then fewest warnings, as tie-breakers

The Assemble window keeps its current order. Owner approved this order on
2026-12-20. As today, a suggestion is always made when anything is usable, and
agreement between methods is shown but not ranked.

### Picking in Annotate

- "Select this method" works on a locked sample when called from Annotate.
- Effect: losing results are removed from every table (Assemble and Annotate),
  the winner's annotation is kept as is with no rerun, the sample stays locked
  in Assemble and becomes an ordinary sample in Annotate with editing on.
- The backup taken before the pick includes the annotation rows of all
  results, so undo restores every result with its annotation, back to the
  unpicked, locked, annotated state.
- Undo from Annotate is allowed on a locked sample, with the existing warning
  when the sample was touched after the pick (edits would be lost).
- Undo never changes the Assemble lock: the sample keeps its current lock,
  so undo alone never moves a sample between Assemble and Annotate.
- The file copy the pick does today (search results and references into the
  picked set's folder) still happens. Annotation output files of the winner
  must remain reachable by the details window and export after
  `assemble_opts` changes from the multi set to the picked set; the builder
  must check where those lookups point and copy or keep files accordingly.

## Constraints

- Branch off-main work continues on `assembly-auto-mode`; no push.
- Old projects: no schema change is planned. If one turns out to be needed it
  goes through `backwards_compatibility.R`.
- User text says "contig", "GenBank reference", "multi-method", never "Auto",
  "piece", or "relative".
- No non-ASCII characters in code. Minimal comments.
- Viewer drawing: one Path2D per colour, never per-pixel fills.
- Viewers that re-render through `uiOutput` need the payload cache pattern
  already used by the cross viewer.

## Build order

1. **Proof run first.** Make the small WF2 changes (drop the exclusion, member
   folder lookup). Then on a scratch copy of a multi-method test project
   (`~/MitoPilot_scratch/auto_e2e/fan2` or similar), force-lock an unpicked
   qualifying sample and run annotation. Confirm each method's unit comes out
   with its own clean annotation, counts, and warnings, and nothing is pooled
   or overwritten. Stop and report if not.
2. Gates and guards (lock, run, pick and undo while locked, editing and export
   blocks).
3. Annotate table folding and the button.
4. Compare window: annotation columns, ranking.
5. Gene tracks.
6. Annotations side by side panel.
7. Gene alignment in the opened gene row.
8. Real-app click test of the whole route, including pick, undo, unlock, and
   export refusal.

## Left to the builder

- How internal stops are counted per result for the methods table and ranking
  (reuse `internal_stop_records()` in `R/export.R` if it fits; translations
  may be absent for non-MITOS annotators, in which case show blank, not 0, and
  skip that step of the ranking for the sample).
- Whether folding happens in `fetch_annotate_data()` or in a small wrapper.
- How the gene lane per row is fed to `crossview.js` (it has one shared gene
  lane today) and how gene positions are mapped onto the viewer's lined-up
  columns. The viewers already line the contigs up against each other, so
  genes ride on that line-up; no separate rotation step is wanted.
- Gene row order in the side-by-side table (suggest: order on the recommended
  result's contig, unmatched genes at the end).
- Whether the alignment builders inside the details window's server
  (`R/app_annotate_details.R`, "MSA" section) are lifted into shared pure
  functions or small new ones are written beside them. The details window
  must behave exactly as before either way.
- Exact wording of messages, within the rules above.
- Tests: unit tests for qualification, folding, ranking, and the gene table
  builder; the click test in step 7.

## Open with owner

None at time of writing.
