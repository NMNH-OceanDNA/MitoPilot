# Multi-method assembly, step 3: comparison checks and suggested pick

Date: 2026-12-15. Branch: `assembly-auto-mode`. Follows
`tools/auto_assembly_engine_design.md` (step 2), which shipped the plain
"Compare and pick" table.

## Intent

A user who ran several assembly methods on one sample must choose one result.
Today the window shows a bare table and leaves all judgement to them. Step 3
gives each candidate the checks the project owner makes by hand, shows them
side by side, and highlights one candidate as the suggested pick with plain
reasons. The checks are computed in the pipeline and saved, so picks can be
automated later.

The owner's manual checks, in his order of trust:

1. Circular (unless the organism has a linear mitogenome).
2. About the right length.
3. No large blocks of repeated sequence.
4. Even read coverage.
5. Low sequencing error.

## Goals

- Per candidate, save: length versus the closest GenBank relative, repeat
  blocks, coverage evenness, error rate, and a sequence alignment against the
  closest relative.
- Compare window shows these, marks a suggested candidate, and lists caution
  notes in plain words.
- Compare window can show the candidate aligned to its closest relative, using
  the existing synteny viewer.
- User can say the expected shape is linear; ranking updates at once.
- Ranking is one pure function over saved checks, callable later without the
  app.

## Non-goals

- No automatic picking. The user always picks, one sample at a time.
- No bulk "accept suggestions".
- No annotation or scaffold joining before the pick (step 2 rules stand).
- No external repeat tool (RepeatMasker, TRF).
- No candidate-versus-candidate alignment.
- No checks for ordinary (single-method) samples.
- No suggestion shown in the main sample table.

## Anti-goals

- The suggestion must never hide a problem. A suggested candidate with issues
  shows its caution notes next to the suggestion.
- The expected shape must not be read from curation options (`linear_complete`):
  those are often set after assembly. It must not be guessed from the GenBank
  relative's topology either, and no prompt is shown when the relative is linear.
- Do not reopen step 2 decisions: methods run in parallel in one run, candidates
  are path-number blocks, no mixing across methods, Nextflow cache covers
  unchanged members. Users see "Multi" or "multi-method", never "Auto".

## Constraints

- Candidates live in `assemblies` as rows with `path = block * 100 + n`; one
  candidate may hold several paths and several scaffolds. `auto_candidates`
  holds one status row per (sample, member set).
- Per-base depth and error rate already exist per unit (`assemblies.depth`,
  `assemblies.errors`, and the `*_coverageStats.csv` files).
- The closest relative's sequence is in `blast_ref_sequences`; its accession is
  `assemblies.blast_accession` per unit.
- The existing alignment (`compute_blast_ref_alignment`, table
  `blast_ref_alignment`, keyed ID, path, scaffold, accession) runs only after
  annotation and takes its rotation from sample gene positions. Candidates
  have no genes, so the rotation must come from sequence.
- Database writes from the pipeline: use a driver-side JDBC process with one
  transaction per unit, not paired `sqlInsert` operators (commit order is not
  guaranteed; see `record_assembly` in `assemble_workflow.nf`).
- New R functions used by the pipeline run in the container, so the feature
  needs the container rebuild already planned.
- Old projects must keep opening: new tables and columns are added through
  `backwards_compatibility()`.
- ASCII only in code; minimal comments.

## Approaches

1. **Compute when the window opens, store nothing.** Smallest change, no
   pipeline work. Rejected by the owner: results are not available to a later
   automatic pick.
2. **Compute on first open, then save.** Same code as 1 plus a table. Needs
   stale-result rules, still tied to the app.
3. **Compute in the pipeline, save to the project (chosen).** A new step per
   candidate unit after the GenBank search. Costs a container rebuild and a new
   step, but the checks exist for every candidate as soon as the run ends, and
   automation can build on them.

The ranking itself stays outside the pipeline in all three: it depends on the
expected-shape switch, which the user can flip after the run.

## Design

### New pipeline step

Runs for multi-method samples only, once per candidate unit (ID, path,
scaffold), after the GenBank search and reference fetch for that unit have
finished (with or without a hit). Inputs:
sequence, topology, per-base depth and error, and, when one exists, the
reference sequence, length, topology, and title. It must be gated so a unit's `assemblies` row exists before
the step's write (same reason as `record_assembly`).

It produces, per unit:

- `ref_length`, and length difference in bp and percent.
- Repeats: total bp inside repeated blocks, largest block length, and block
  positions (start, end list). Method: exact repeated words of about 20 bp on
  either strand, neighbours merged into blocks, blocks under a minimum size
  dropped (builder picks the floor; start near 50 bp). Circular units wrap
  around the origin. Known ceiling: repeats under roughly 95% identity are
  missed; that is accepted.
- Coverage evenness: coefficient of variation of depth, plus count of
  positions under a low-depth fraction of the median and over a high multiple
  of it.
- Error: mean per-base error rate and count of positions above a threshold.
- Depth over each repeat block relative to the unit median (flags a collapsed
  repeat).
- Alignment against the closest relative, written to the existing
  `blast_ref_alignment` table with the same columns, so the viewer needs no
  new format. Rotation is found from sequence (for example, locating a short
  stretch of the reference start in the sample, or the reverse), not from
  genes. After a pick and annotation, the existing later step overwrites the
  row with its gene-anchored alignment; that is fine.

Checks go to a new table keyed (ID, path, scaffold). A failed or skipped step
must not fail the sample: the window then shows "checks not available" for
that unit and it is ranked on what exists.

The step appears in the progress window order list.

### Ranking

One pure R function: saved checks for a sample's candidates plus the expected
shape in, ordered candidates with caution notes and a suggested flag out.

- Only usable candidates (`status == "ok"`) are ranked. At least one usable
  candidate means there is always a suggestion.
- Candidates are compared check by check in this order; the first difference
  decides:
  1. Shape. Expected circular (default): circular beats linear. Expected
     linear: circular earns nothing and gets the note "circular, expected
     linear".
  2. Length band against the closest relative: within 5% is fine, 5 to 20% is
     a caution, over 20% is bad. Exact differences inside a band do not count.
  3. Repeats: none, then a repeat block, then a repeat block with a depth
     spike over it (worst).
  4. Coverage evenness: fine or caution.
  5. Error rate: fine or caution.
- Length is used for ranking only when the relative is a complete genome
  (its record is circular; the record title is not stored today, so a
  "complete genome" title check is left for later). Otherwise the
  length is still shown, the note "closest relative may be partial" is added,
  and the length check is skipped for that candidate set. The relative's shape
  is used for this purpose only, never to guess the sample's shape.
- No relative found for a unit: repeat, coverage, and error checks still run
  and are saved; length and alignment are missing, shown as "no relative to
  compare", and length is skipped in ranking. The step must therefore not be
  gated on a reference existing.
- Several paths in one candidate are alternative versions of the same genome:
  each is checked on its own and the candidate is represented by its best
  path. Several scaffolds are fragments: lengths are summed, the candidate
  never counts as circular, and it gets the note "in N pieces".
- Near tie means equal on every check above. Only then the member earlier in
  the user's method order wins, and the note says "similar to <other>".
- Caution notes are short plain phrases: "not circular", "12% longer than
  closest relative", "1.4 kb repeat block", "repeat block with depth spike",
  "uneven coverage", "high error rate".

All cutoffs (length bands, repeat size, coverage, error) are named
constants in one place with starting values chosen by the builder; the owner
will tune them on real data.

### Expected shape switch

A two-way control at the top of the compare window: circular or linear,
default circular. Stored on the multi-method option set (new column on
`assemble_opts`), so one flip covers every sample on that set. Changing it
re-ranks without a rerun.

### Compare window

Keep the table, extend it. Suggested candidate first, marked.

```
Compare and pick: SRR21844202        Expected shape: (o) circular  ( ) linear

   Method         Shape     Length vs relative  Repeats   Depth            Error  Notes
*  GetOrganelle   circular  16,702  (+0.4%)     none      ▁▂▂▂▂▂▂▂▂▁ 221x  0.1%   Suggested      [Use this]
   MitoFinder     linear    16,455  (-1.1%)     none      ▁▂▂▃▂▂▁▁▂▁  80x  0.2%   Not circular   [Use this]
   MitoZ          circular  18,930  (+13.8%)    2.1 kb    ▁▂▂▂█▂▂▂▂▁ 165x  0.1%   Long; repeat   [Use this]
                                                                                  block with depth spike
   MitoZ (set 2)  failed
```

- Small depth plot per row.
- Selecting a row opens a detail area: a larger depth plot with repeat blocks
  marked, closest relative and identity, and the alignment viewer
  (`synteny_viewer_ui` / `synteny_payload` with a new prefix) showing the
  reference gene track and no sample gene track. Multi-unit candidates get a
  unit chooser.
- Failed candidates stay listed and unpickable, as today.
- "Use this" behaves exactly as today on any usable row; the suggestion does
  not restrict the choice.

### After a pick

Check rows for the removed candidates are deleted with the other per-path
tables (the pick already clears every table carrying ID and path). Rows for
the kept candidate stay.

## Left to the builder

- Table and column names, process name, where in the Auto channel flow the
  step attaches.
- The sequence-based rotation method, provided strand and both rotation
  directions end up stored the way the viewer expects.
- Exact starting cutoffs, sparkline rendering, detail-area layout.
- Whether unit depth and error come from the database columns or the CSV.
- Tests: unit tests for repeats (planted tandem, dispersed, inverted, and
  origin-spanning repeats) and for ranking (each rule above); a pipeline run on
  the scratch project `~/MitoPilot_scratch/auto_e2e/fan2` with the stuck-rerun
  census harness to confirm reruns stay clean.
- NEWS entry and help text for the new columns and the switch.
