# Multi-method assembly, step 4: results compared against each other

Date: 2026-12-16. Branch: `assembly-auto-mode` (off `main`, HEAD `ad12ec66`).
Follows `tools/auto_assembly_compare_design.md` (step 3), which listed
"candidate-versus-candidate alignment" as a non-goal. This step adds it.

## Intent

A multi-method sample has several results (one per method, each with one or
more paths and one or more pieces). The Compare and pick window judges each
result on its own and against GenBank references. It cannot show where the
methods disagree with each other, which is what the owner looks for when
deciding whom to trust.

Step 4 aligns every piece of every result against every other piece during
the first workflow, saves the alignments, and adds one interactive viewer to
the Compare and pick window that highlights the stretches where methods
disagree, from whole-genome scale down to single bases.

## Goals

- Every pairing of pieces within a multi-method sample is aligned in the
  pipeline and saved: across methods, and between alternative paths of one
  method.
- One viewer in the Compare and pick window shows the chosen results stacked,
  with disagreement highlighted, and zooms continuously from the whole genome
  to letters.
- The user chooses which methods are shown, which path of each method, and
  which pieces. Exactly one path per method is shown at a time. Changing a
  choice is instant (no computing in the app beyond reading saved rows).
- A differences list for the chosen rows; clicking an entry zooms to it.
- A short "differs from X" note per result in the compare table.
- Two results that are the same genome started at a different position, or on
  the other strand, show no differences.

## Non-goals

- Agreement between methods does not affect the suggested pick or the ranking
  (`auto_rank()` is untouched). It is shown only.
- No multiple-sequence-alignment tool. Rows are lined up from the saved
  pairwise alignments.
- No GenBank reference row in this viewer. The existing reference view stays
  as it is.
- No gene tracks (results have no annotation before the pick).
- No depth or error tracks in this viewer.
- Nothing for ordinary (single-method) samples or user-assembly projects.
- No mixing of pieces across methods into a new result.
- No change to how a pick works.

## Anti-goals

- A rotation or strand difference must never be reported as a disagreement.
- A stretch that exists in only one result must never be hidden because of
  which row the others are lined up to.
- A failure in the new step must not fail the sample, block the checks step,
  or block picking.
- Do not reopen earlier decisions (see the step 2 and step 3 designs). Users
  see "Multi" or "multi-method", never "Auto"; "GenBank reference", never
  "relative"; "Topology", never "Shape".

## Constraints

- Results live in `assemblies` as rows (ID, path, scaffold) with
  `path = block * 100 + n`; `block` identifies the method's option set
  (`auto_sample_members()`), paths within a block are alternative versions,
  scaffolds within a path are pieces. `assemblies.sequence` and
  `assemblies.topology` hold each piece's sequence and topology.
- In `inst/nextflow/main.nf` the `auto_fasta` channel already carries
  (id, path, fasta) for multi-method samples; a FASTA holds all pieces of one
  path, headers `>ID.path.scaffold topology`.
- `minimap2` 2.28 is in the container. Measured on scratch sample
  SRR21844202 (3 methods, 4 paths, 5 pieces):
  `minimap2 -x asm5 -c --cs -X all.fa all.fa` takes 0.16 s and gives 30
  blocks. The app runs outside the container and cannot count on `minimap2`.
- Pipeline database writes go through a driver-side JDBC process with one
  transaction, as `write_auto_checks` does. Never paired `sqlInsert`
  operators.
- `auto_pick_candidate()` clears tables that carry columns `ID` and `path`
  automatically; a table keyed differently needs its own delete there (as
  `blast_ref_alignment` has).
- Old projects must keep opening: new tables come through
  `backwards_compatibility()`, and `init_db.R` for new projects.
- New process names go in `MITOPILOT_PROCESS_ORDER` (`R/app_run_pipline.R`).
- The new step needs a container that has this branch's R code; test images
  are thin layers on `mitopilot:auto-dev` (latest `mitopilot:auto-step3d`).
- ASCII only in code; minimal comments. Canvas viewers here are plain JS in
  `inst/app/www/` (`synteny.js`, `seqviewer.js`) with pure geometry functions
  tested from R (`tests/testthat/test-synteny-js.R`).

## Approaches

Where the alignments are computed:

1. **Precompute every pairing in the pipeline (chosen).** One small job per
   sample. 0.16 s measured for the worst sample at hand, so the number of
   pairings is not a cost. Results exist when the run ends, toggles in the
   window are instant, and later automation can read them.
2. **Compute on demand in the app.** No pipeline work, but the app has no
   `minimap2`, and the R aligner used for references costs about 15 s and 1
   to 2 GB per pair. Rejected.
3. **No new alignments, stack results over the shared GenBank reference.**
   Cheapest, but disagreement is only seen second-hand and stretches absent
   from the reference vanish. Rejected by the owner.

What the viewer is:

1. **One viewer, continuous zoom from stacked bars to letters (chosen by the
   owner).** New drawing code; rows have their own coordinates, start points,
   and strands, so lining rows up at letter level is the hard part.
2. **Overview on top, existing two-row letter viewer below for a clicked
   pair.** Cheaper and lower risk. Offered and declined.
3. **Baseline view or dot plot.** Declined.

## Design

### Pipeline step

One task per multi-method sample, fed by all of that sample's candidate
FASTA files. It does not wait for the GenBank search and does not depend on
the checks step.

- Concatenate all pieces, run `minimap2` all against all with per-base
  difference output, keep each pairing once, drop a piece against itself.
- An exported R function turns the output into rows, one per aligned block:
  the two pieces, start and end on each, strand, matching bases, block
  length, and the per-base difference string.
- Circular pieces: a block boundary that only reflects where a circular
  sequence happens to start must not create a difference, and short ends
  next to a start point must not be left unaligned. How this is achieved is
  left to the builder (for example aligning against a doubled copy, or
  joining blocks across the start point afterwards).
- A driver-side writer replaces all of the sample's rows in one transaction
  (delete for the ID, then insert), so a rerun never leaves rows from pieces
  that no longer exist.
- `errorStrategy 'ignore'`. Resources follow the `auto_checks` process
  (same container and executor settings).
- A sample with fewer than two pieces writes nothing.

New table, one row per aligned block, keyed by sample, the two pieces
(path and scaffold each), and a block number. `auto_pick_candidate()`
deletes the sample's rows on a pick (after a pick there is one result left
and nothing to compare; rows between the kept result's own paths are not
kept, for simplicity).

### Differences

Pure R functions: saved blocks plus the chosen pieces in, a shared line-up
out; then the line-up in, a list of differences out (see "Settled after the
builder check"). Kinds:

- base change (single positions; runs of neighbours merged),
- small gap (a few bases present in some methods, absent in others),
- stretch only in some methods.

Each has a column span, a size, and the methods that have and lack it. Named
constants in one place set the cutoff between "small gap" and "stretch only
in one" and the smallest unmatched stretch worth listing; the builder picks
starting values, the owner tunes them.

Compare table note, per result, against each other result, using the path
that represents each result in the ranking: for example
"differs from MitoZ: 2 base changes, 6.4 kb extra" or "same as MitoZ". For a
result in several pieces, pieces are judged together against the other
result. The note is display only.

### Viewer

A new canvas viewer in its own JS file, reusing base colours and helpers
from `seqviewer.js`. It sits in the Compare and pick window as a
sample-level section under the table, shown whenever the sample has saved
cross alignments. It is separate from the per-row detail area (depth plot
and GenBank reference view), which stays.

Controls:

- One entry per method that has a usable result: a show/hide switch, a path
  chooser when the result has more than one path (one path at a time), and
  piece switches when the path has more than one piece. Default: every
  method shown, each on the path that represents it in the ranking, all
  pieces on.
- Zoom in, zoom out, whole view, wheel zoom, drag to pan, as in the existing
  viewer.

Rows: one per shown piece, labelled with method, path when relevant, piece
when relevant, length, and topology.

Lining up (my call, to make continuous zoom possible; differs from the
ribbons-everywhere sketch the owner saw):

- One row is the guide row. Default: the suggested result's first piece.
  Clicking a row label makes it the guide.
- Every other row is drawn in the guide's frame: rotated and strand-flipped
  as needed, each aligned block under the guide stretch it matches. All rows
  therefore share columns, which is what lets the same view zoom down to
  letters.
- A stretch that a row has and the guide lacks opens a gap in the guide (and
  in every row that lacks it), so it stays visible.
- A row, or part of one, that does not match the guide but matches another
  shown row is placed through that row. A row that matches nothing shown is
  drawn at the right end, marked as not lined up.
- Ribbons are drawn only where a match is out of place: a stretch that
  matches somewhere other than directly above or below it (moved, reversed,
  or a repeat copy). Stretches that line up need no ribbon.

What is drawn:

- Zoomed out: each row as a bar. Agreement is plain. Disagreement is
  coloured by kind (base change and small gap as ticks, stretch missing in
  this row as an open gap, stretch only in this row as a highlighted block).
- Zoomed in: the same rows as letters, differing bases and gaps highlighted.
- Position ticks and the hover tip give positions in each row's own
  coordinates.
- Repeat blocks already saved by the checks step are marked on their rows
  (my call: disagreements cluster at repeats, and the data exists).

Differences list under the viewer for the rows shown: kind, size, which rows
disagree, positions. Clicking an entry zooms the viewer to it.

Text sketch, zoomed out, guide = GetOrganelle:

```
Compare results with each other
[x] GetOrganelle  path [1 v]      [x] MitoFinder  pieces [x]1 [x]2      [x] MitoZ
                                                          [-] [+] [whole]
GetOrganelle p1   19,332 circ  |=========================|=============|
MitoFinder  pc1   12,992 lin   |=========================|
MitoFinder  pc2    5,381 lin                               |==========|
MitoZ             12,851 circ  |=========================|.............|
                                                           ^ only in some results
Differences (3)
 6.4 kb stretch   in GetOrganelle, MitoFinder pc2; not in MitoZ   12,917-19,332
 ...
```

### Old projects and missing data

A multi-method sample run before this step has no saved cross alignments.
The section then shows one line saying the sample must be run again to
compare results with each other. A rerun computes them without redoing the
assemblies (existing cache).

## Settled after the builder check (2026-12-16, my calls)

- **Repeat copies.** Two results with the same repeats in the same places are
  the same. Differences come only from the shared lined-up view (a column
  where shown methods differ), never from the mere existence of an extra
  match between repeat copies. Only the best alignment per pair is saved
  (`--secondary=no`, one `minimap2` call per pair, target doubled when
  circular; 0.08 s for the 10 pairs of SRR21844202). The circular piece of
  a pair is always the target (of two circles, the longer): a circular
  query is cut at its first base, which left real matches across that
  point unaligned and showed them as false differences. A ribbon is drawn only
  for a saved block that is not part of the main line-up between a row and
  the row it is lined up to, and is at least a named minimum size.
- **Differences list.** Built in R from the shared line-up, grouped across
  all shown methods (a method's pieces count together), so it matches what
  is drawn. The line-up itself is also computed in R and sent to the viewer
  as gapped rows on shared columns; the viewer only draws. Toggling a
  control recomputes the line-up in R (no aligner involved).
- **Empty or stale rows.** Saved rows carry both pieces' lengths. The app
  ignores rows whose piece is gone or has a different length. With no usable
  rows and two or more results, the section shows the "run again" line; with
  one usable result it says there is nothing to compare. No status table.
- **Paths of one method.** One path per method is shown at a time, as the
  owner asked. Alignments between paths of one method are still saved (free,
  and useful for later automation) but not shown together. The real-run
  check is: switching the GetOrganelle path changes the view only inside the
  repeat-rich stretch.
- **Ignored pieces** (`assemblies.ignore = 1`): aligned and saved like any
  other, piece switch off by default, labelled "(ignored)", and left out of
  the compare table note.
- A block can be longer than a short circular target (seen: 12,916 bp block
  on a 12,851 bp circle, the tail re-matching a repeat). A base that would
  be placed twice keeps its first placement.

## Left to the builder

- Table, column, process, and function names; where the step attaches in the
  channel flow; `minimap2` preset and options (results from one read set
  differ very little, but paths can differ by a rearranged repeat).
- The method that keeps start-point and strand differences from showing as
  disagreement.
- The lining-up algorithm, within the rules above.
- Whether letters reach the viewer from `assemblies.sequence` or the FASTA
  files; the payload shape.
- Colours (follow the existing viewers and the app's design tokens), exact
  layout of the controls, label wording within the wording rules above.
- Starting cutoffs.
- Help text for the section, NEWS entry under the existing multi-method
  entries.

## Testing

- R unit tests for the parser and the differences function: planted base
  change, small gap, missing stretch, moved stretch; same circle with a
  different start gives no differences; reverse strand gives no differences;
  a result split in two pieces against a whole one.
- JS geometry tests (pure functions, run from R like the existing viewer
  tests): lining up, gap opening, placing through another row, row not lined
  up, coordinates back to each row's own positions.
- Pipeline test in the style of `test-auto-pipeline-nf.R`.
- Real run on `~/MitoPilot_scratch/auto_e2e/fan2` (back up `.sqlite` first)
  with a new thin test image, including cached reruns with the census
  harness (`dev/auto_engine/harness/census.sh`) to confirm reruns stay
  clean. Expected on SRR21844202: the two GetOrganelle paths differ only in
  the repeat-rich stretch; MitoZ lacks about 6.4 kb that GetOrganelle has;
  MitoFinder carries that stretch as a second piece.
- Browser click check of the window with screenshots: path switch, piece
  switch, hide a method, change guide row, zoom to letters, click a
  difference. Records under `dev/auto_engine/step4/`.
- Full suite stays at FAIL 0.
