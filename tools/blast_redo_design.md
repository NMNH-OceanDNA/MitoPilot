# Search GenBank again: rerun only the GenBank search for a finished sample

Short design, 2026-12-21. Status: draft for owner review. Evidence:
`dev/fragmented_ux/BLAST_REDO_FEASIBILITY.md` (option A, risks, six real-run
cases) and `dev/fragmented_ux/NO_BLAST_HIT_TRACE.md` (how samples end without
a reference, and every write involved). Line numbers below are from the
working tree on 2026-12-21 and will move; find by the quoted text.

**Builds on** the no-reference change, made separately and treated here as in
place: a sample with contigs whose search finds no hit, or whose reference
download fails, ends at Success with a note; a crashed BLAST task stays Failed;
a fragmented sample with no reference is left unjoined at Success with a join
note; the run report gains a "No GenBank reference" section; the reference
download step (`blast_ref_fetch`) caches only a good download. This design reuses every one
of those writes unchanged.

## Intent

A sample can finish with contigs but no GenBank reference: nothing matched, or
NCBI could not be reached for the download. Today the only retry is to set the
sample to Ready to run. That assembles it again from the reads, wipes the
user's edits and ignore choices, and, with "Resume previous run?" ticked (the
default), replays the old search and the old failed download from the
pipeline's cache, so nothing changes. After an NCBI outage a whole batch is in
this state.

"Search GenBank again" reruns only what needs the network: the BLAST search of
the sample's existing contigs, the download of the best match, and, for an
assembly in several contigs, the scaffold join that needs that reference.

## Decisions (owner, 2026-12-21)

- Option A of the feasibility study: a per-sample flag in a new column
  `assemble.blast_switch` (added to old projects by `backwards_compatibility()`)
  and its own pipeline branch, modelled on the join-only redo, in both the reads
  pipeline (WF1) and the user-assembly pipeline (WF1_userAsmb).
- Asked for from a button in the assembly details window and from a bulk action
  in both Assemble tables. The Update window counts queued searches. Locking a
  sample clears the flag.
- Refused, each with a plain message: locked samples; BLAST switched off in the
  sample's BLAST options; multi-method samples before a method is picked;
  samples whose assembly files are no longer on disk.
- Always a fresh search and a fresh download, never a cache replay.
- A run killed partway must not leave the sample looking In progress so that
  the next run assembles it again.
- At the start of a search, the sample's previous reference fields are cleared,
  so a second no-hit cannot show a stale accession. A new hit replaces a
  reference the user chose by hand; the confirm window says so.
- A sample with a scaffold built by hand has it replaced when the search leads
  to a join; the confirm window warns before the search is queued.
- Searched samples appear in that run's report (stamped with the run's time).
  The join-only redo gets the same stamp, since it is the same small step.
- Notes for samples without a reference point to "Search GenBank again", not to
  setting the sample to Ready to run.

## Goals, non-goals, anti-goals

Goals: one click (or one bulk action) retries the search for finished samples;
contigs, edits, ignore choices, and multi-method picks survive; the outcome is
written by the same statements as a normal run, so every outcome (hit, no hit,
failed download, crash, join verdicts) looks the same as after a normal run.

Non-goals: BLAST inside the app; typing a reference accession by hand; changing
what saving new BLAST options does (today it sets samples to Ready to run; see
Open points); searching multi-method samples before a pick.

Anti-goals: no second copy of the BLAST parsing, ranking, or reference writers;
no new `sqlInsert` operators (project rule: new writes are driver-side JDBC);
no search that silently does nothing (every queued request ends in a result, a
note, or a moot clear that the user caused).

## What the user sees

### 1. Assembly details window

A line above the contig table, in the same muted style as the join redo
control (`join_redo_ui`):

- With a reference: "GenBank reference: MN123456 (Danio rerio)" and the button
  **Search GenBank again**.
- Without: "No GenBank reference." and the same button.
- Queued: "GenBank search queued. It runs on the next update." and the button
  **Cancel GenBank search** (a toggle, like "Cancel queued pipeline join").
- Refused: the button disabled, with the refusal message (section 4) beneath.

Shown for ordinary samples and picked multi-method samples; not in the
per-method view of an unpicked multi-method sample.

### 2. Bulk action

A toolbar button **Search GenBank again** in the Assemble toolbar of both
project types (`asmb_ctrls` in `R/app_ui.R` and `R/app_ui_userAsmb.R`), next
to State and Lock, enabled when rows are selected. It opens the confirm window
for the selection, listing the samples that will not be queued and why. If none
can be queued, an alert "Nothing to search" lists the reasons instead. Samples
already queued are counted as such and left alone; cancelling is done one
sample at a time in the details window, or by locking.

### 3. Confirm window

Title: **Search GenBank again** (one sample) or **Search GenBank again for 12
samples**. Action button: "Search GenBank again"; the other button: "Cancel".
Shown as a warning (danger style) when a scaffold will be deleted or a
hand-chosen reference will be cleared.

One sample, always:

> On the next update, the pipeline searches GenBank again for the contigs of
> S1 and downloads the best match as its GenBank reference. If the assembly is
> in several contigs and joining is on, it then joins them using that reference.
> Nothing is assembled again: your contigs, edits, and ignore choices are kept, unless the
> sample has a scaffold or is joined into one.
>
> When the search starts, the sample's current GenBank reference (MN123456) is
> cleared. If nothing is found, the sample is left with no reference.

("(MN123456)" is left out when there is none, or when its download failed.) Then, only when they apply:

- Hand-chosen reference: "You chose MN123456 as this sample's reference by
  hand. It is cleared when the search starts, even if nothing is found."
  (Several: "You chose MN1 and MN2 as this sample's references by hand. They are
  cleared when the search starts, even if nothing is found.")
- Scaffold, joining on: "This sample has a scaffold. It is deleted now, which
  brings back all of its contigs, including ones you had ignored. The pipeline
  builds a new one from the new GenBank reference. If no reference is found, or the contigs cannot be joined, they stay separate. Cancelling the
  search does not bring the scaffold back."
- Scaffold, joining off: "This sample has a scaffold. It is deleted now,
  because it was built on the current GenBank reference. This brings back all of
  its contigs, including ones you had ignored. Joining is turned off
  in this sample's assembly settings, so build a new scaffold by hand after the
  search. Cancelling the search does not bring the scaffold back."
- Join queued: "The queued pipeline join is cancelled; the search joins the
  contigs itself."
- Annotated before: "This sample was annotated before, using the earlier
  GenBank reference or none. Annotate it again after the search."

Several samples, always:

> On the next update, the pipeline searches GenBank again for the contigs of
> 12 samples and downloads each best match as the sample's GenBank reference.
> Samples whose assembly is in several contigs, and that have joining on, are
> then joined using that reference. Nothing is assembled again: contigs, edits, and ignore choices
> are kept, unless a sample has a scaffold or is joined into one.
>
> When the search starts, each sample's current GenBank reference is cleared.
> A sample with no match is left with no reference.

Then, only when they apply (IDs listed after each, comma-separated):

- "2 samples have a GenBank reference chosen by hand. These are cleared when the
  search starts, even if nothing is found: S4, S9."
- "3 samples have a scaffold. These scaffolds are deleted now, which brings back
  all of their contigs, including ones you had ignored. Where joining is on, the
  pipeline builds new ones if it can; otherwise the contigs stay separate. Where
  it is off, build them again by hand
  after the search. Cancelling the search does not bring them back: S2, S5,
  S7."
- "1 sample had a queued pipeline join; it is cancelled, and the search joins
  the contigs itself: S5."
- "4 samples were annotated before. Annotate them again after the search: S1,
  S3, S8, S11."
- "Not queued:" followed by one line per reason, "S6, S10: locked; unlock
  first" (short reasons in section 4).

### 4. Refusal messages

| Case | Details window (full) | Bulk list (short) |
|---|---|---|
| Locked | This sample is locked, so the pipeline will not search for it. Unlock it first. | locked; unlock first |
| Multi-method, no pick | This multi-method sample has no result picked yet. Pick one with Compare and pick first; the search then uses the picked contigs. | multi-method, no result picked yet |
| Not finished (On hold, Ready to run, In progress) | This sample is Ready to run. Only finished samples (Success or Failed) can search again; otherwise the search runs as part of the assembly. (state label filled in) | not finished; the search runs with its assembly |
| No contigs | This sample has no contigs to search. Set it to Ready to run to assemble it again. | no contigs |
| Files not on disk | This sample's assembly files are not on disk, so there is nothing to search. Set it to Ready to run to assemble it again. | assembly files not on disk |
| BLAST off | BLAST is turned off in this sample's BLAST options, so the pipeline would not search. Turning it on sets the sample to Ready to run, and the next update assembles and searches it. | BLAST turned off in its BLAST options |
| All contigs short | None of this sample's contigs reaches the minimum assembly length, so there is nothing to search. | no contig reaches the minimum assembly length |
| Already queued | (details shows the Cancel button) | already queued |
| Interrupted | The last GenBank search for this sample was stopped before it finished. It runs again on the next update. | search interrupted; runs again on the next update |

Checked in this order; the first that applies is shown.

### 5. While queued

- Assemble table: a grey tag "GenBank search queued" beside the shape tags
  (tooltip: "Runs on the next update. Cancel it in the assembly details."),
  shown only while the sample is Success or Failed with the flag at 1. State
  does not change until the run starts; during the run the sample shows In
  progress like any other.
- Update window: under the title "Assemble: updating 5 samples", the line
  "2 of these only search GenBank again; nothing is assembled again for them."
  (or "All of these only search GenBank again; ..." when all are, and "This only
  searches GenBank again; nothing is assembled again for it." when it is the only
  sample). The
  launch gate counts queued searches, so a project whose only work is a search
  does not report "nothing to update".
- Lock: the lock toast adds "A queued GenBank search was cancelled for 2
  samples." (same pattern as queued joins).

### 6. Notes

Notes are written by the pipeline and keep their tags (`[blast]`, `[ref]`).
Only the retry sentence of existing notes changes; the new notes are new.

- No hit (written by the no-reference change): its retry sentence becomes "To
  search again without assembling again, use Search GenBank again."
- Download failed (no-reference change): its retry sentence becomes "To try the
  download again, use Search GenBank again; the assembly is kept."
- BLAST crashed (`params.blastNoOutputMsg`): "To retry, set this sample back to
  'Ready to Assemble' (State button) and re-run the pipeline." becomes "To
  retry, use Search GenBank again; the assembly is kept."
- Not joined for lack of a reference (no-reference change, join note): append
  "Use Search GenBank again to look for a reference."
- New, search interrupted: "[blast] The GenBank search was stopped before it
  finished, so this sample has no GenBank reference. It is queued again and
  runs on the next update."
- New, search could not start (pipeline-side refusal, rare: the app already
  refuses these): "[blast] Search GenBank again did not run: <reason>. Nothing
  was changed." Reasons: "the assembly files are not on disk (looked in
  <folder>)", "no contig reaches the minimum assembly length", "BLAST is turned
  off in this sample's BLAST options", "this multi-method sample has no result
  picked".
- App text: the join panel alert "The chosen GenBank reference has no saved
  sequence. Run BLAST first." ends "Use Search GenBank again to get one."; the
  join redo refusal "This sample has no GenBank reference recorded, and the join
  needs one to order the contigs." gains "Use Search GenBank again to look for
  one."; a new join redo refusal while a search is queued: "A GenBank search is
  queued for this sample; its contigs are joined again after the search."

### 7. Run report

A new section after the join sections:

```
Searched GenBank again (sample | result):
S1 | GenBank reference MN123456 (Danio rerio)
S2 | no GenBank reference
S3 | Failed; see Failed samples
```

The searched samples also appear, as before, in whichever existing section fits
(Failed samples, Joined into a scaffold, Not joined, No GenBank reference),
because the search stamps them with the run's time.

## How it works

### Flag values and lifecycle (`assemble.blast_switch`, INTEGER)

| Value | Meaning | Set by | Cleared or moved by |
|---|---|---|---|
| NULL | nothing queued | default | |
| 1 | queued | app (button, bulk) | app cancel; lock; pipeline start (to 2); pipeline moot or refusal (to NULL); end of run after an interruption sets it back to 1 |
| 2 | search started in a run | pipeline start step | end of run: NULL when the sample reached Success or Failed; 1 (and state Failed) when it is still In progress. After a hard kill, the next run resumes it |

Queueing also sets `join_switch = NULL` (the search's own join supersedes a
queued join-only redo), and the join redo refuses while a search is queued, so
the two never meet in one run.

### App side

- `blast_redo_plan(con, dir_out, ids)` classifies samples with grouped queries
  (550-sample projects exist), in the order of section 4. The details line and
  the bulk action both use it.
- Queueing writes `blast_switch = 1, join_switch = NULL`. A sample with a
  scaffold (a `path = 0` row on a sample whose path > 0 rows form one path in
  several contigs) first has it deleted with exactly what "Delete scaffold"
  does today (row, files, junction rows, un-ignore, summary refresh, join note
  cleared), extracted from the details window into one helper so both callers
  share it. Deleting at queue time keeps the scaffold logic in R, where it
  already lives and is tested, rather than copying it into Groovy.
- Cancel writes `blast_switch = NULL` only. Lock writes it with `join_switch`.

### Pipeline branch

A new module `inst/nextflow/modules/blast_redo_workflow.nf`, workflow
`BLAST_REDO` (no inputs), called from both WF1 and WF1_userAsmb:

1. Reads, with its own `fromQuery` (session-start snapshot, so only flags set
   before launch count), every unlocked sample with `blast_switch IN (1, 2)`:
   ID, assemble_opts, state, flag, run_blast (from `blast_opts`, inner
   semantics: missing counts as off, because BLAST_GENBANK drops such samples),
   join toggle, assembler of the current set, minimum assembly length, and the
   current path numbers (`GROUP_CONCAT` over `assemblies` path > 0, as the join
   redo reads them, `assemble_workflow.nf` ~26).
2. Splits each row three ways:
   - **search**: flag 1 at Success or Failed, or flag 2 at In progress (an
     interrupted search), with files on disk, BLAST on, not an unpicked
     multi-method set (`assembler = 'Auto'`), and at least one contig at or
     above the minimum length;
   - **refused**: the same states, but one of those conditions fails: note
     (section 6), flag cleared, state kept (In progress becomes Failed);
   - **moot**: anything else (On hold or Ready to run: the assembly does the
     search; flag 2 at Success or Failed: a hard-killed run that had finished
     this sample): flag cleared, nothing else.
3. Inputs come from disk, as the join redo does (`scaffold_join_workflow.nf`
   ~219-280): `out/<ID>/assemble/<assemble_opts>/<ID>_assembly_<p>.fasta` and
   `..._coverageStats.csv`, assembly_0 excluded, filtered to the recorded path
   numbers (user assemblies: path 1). That file lookup moves into one Groovy
   helper in `inst/nextflow/lib/` used by both redos. Join eligibility is
   computed from the files exactly as a normal run does (one path, more than
   one contig).
4. **Start step**: a local JDBC process (one per sample, `cache false`,
   `maxForks 1`, like `record_assembly`) runs in one transaction:
   - `assemble`: state 4, flag 2, `time_stamp` = this run, reference fields
     cleared (`blast_accession`, `blast_accession_auto`, `blast_species`,
     `blast_pident`, `blast_qcovs`, `blast_evalue`, `blast_lineage`,
     `poor_blast_ref`, `join_notes`), `[blast]` and `[ref]` note segments stripped; guarded on
     unlocked and (flag 1 at 2 or 3, or flag 2 at 4);
   - `assemblies`: every `blast_*` column (`blast_accession`, `blast_species`,
     `blast_pident`, `blast_qcovs`, `blast_evalue`, `blast_lineage`) NULL on
     path > 0 rows, so a stopped or crashed search leaves no earlier hit for
     annotation or export to use; path 0 keeps the hit it inherited;
   - `blast_ref_candidates` and `blast_ref_override`: the sample's rows deleted.
   It emits the ID only when the guarded update changed one row, so a sample
   the user locked or reset after launch drops out cleanly.
5. Started samples are mixed into the normal route: BLAST_GENBANK's input; for
   join-eligible ones also `join_eligible`, the coverage CSV channel, and
   `join_expected` (which withholds the reference fetch's promotion so the join
   owns the final state). From there nothing can tell a searched sample from a
   freshly assembled one.

The same JDBC process carries the refusal and moot writes, and a time stamp
write for samples entering the join-only redo route (closes its report gap).

### State handling

The search outcome writes are guarded on state 4 (`= 4`, or `IN (3, 4)` for
the crash write); on a sample sitting at Success every one of them is a no-op.
That is why the start step must put the sample at 4, and commit, before BLAST
is released. After that, the existing outcome writes apply unchanged: hit and
download good (2), no hit (2 with note), download failed (2 with note), crash
(3), join joined, declined, skipped, or not joined for lack of a reference.

### Cache handling

- BLAST: `blast_genbank` uses `cache 'lenient'` (path and size of the target
  FASTA). BLAST_GENBANK's input gains a `fresh` flag; a fresh target is written
  under `blast_select_targets/redo_<run time stamp>/` (the folder trick already
  used for multi-method members, `blast_genbank_workflow.nf` ~184-192), so the
  task hash is new every run. The base copy that the result parser reads stays
  where it is. Ordinary samples are unchanged (no new cache misses).
- Download: a good download is cached, a failed one runs again on the next run
  or search. The task's cache key is this run's time stamp for a redo or a top
  hit with no stored copy, else the time the copy was first stored plus the last
  run whose download gave the sample nothing. A download that gives nothing is a
  normal, empty result (exit 0), not a failed task. Stamp and join tasks take
  the fresh download's files, so they rerun too.
- A sample left without a reference gets its "Not joined" note in the same
  per-sample transaction as its search or reference rows, before its Success.
- Start step: `cache false`.

### Killed runs

- Assembly gates: the reads pipeline admits samples to preprocessing at state
  1 or 4 (`preprocess_workflow.nf` ~7) and the user-assembly pipeline at 1 or 4
  (`coverage_userAsmb_workflow.nf` sqlRead). Both add "and not (state 4 with
  flag 2)", so a sample whose search was cut short is never assembled again.
  State 1 with flag 2 (user set it to Ready to run afterwards) is assembled, as
  asked.
- End of run (`workflow.onComplete`, `main.nf` ~13, JDBC through
  `AutoPick.connect` as the multi-method auto-pick does): logs "Searched
  GenBank again: S1, S2" (all flag-2 rows stamped with this run), then in one
  transaction sets flag-2 rows still at 4 and stamped with this run to Failed,
  flag 1, with the interrupted note; and clears the flag on flag-2 rows at
  Success or Failed.
- Hard kill (onComplete never runs): the sample stays at 4 with flag 2; the
  gates keep it from being assembled; the next run's BLAST_REDO picks it up as
  a search; the details window shows the "interrupted" message meanwhile.
- Stop / Interrupt in the Update window sends SIGTERM, so onComplete runs; the
  run is killed only if still alive after 30 s. Closing the window or the
  session is a hard kill.
- The start step also deletes the sample's `blast_ref_override` rows (references
  chosen by hand); queueing, cancelling, and refusals keep them.
- Building a scaffold or consensus by hand locks the sample, so it cancels a
  queued search, as locking does.
- `OutputTidy.cleanStale` only cleans folders whose assembly task ran this run,
  so a searched sample's files are safe (checked, `lib/OutputTidy.groovy`).

### Order of database writes

- nf-sqldb's `fromQuery` snapshots the database at session start: the redo
  query and BLAST_GENBANK's option queries read what the user set before
  launch, and nothing in this run reads the start step's write back.
- `sqlInsert` operators commit in batches in no fixed order. The start write is
  therefore a committed JDBC transaction upstream of every write for that
  sample (the `record_assembly` idiom), not a `sqlInsert`.
- An assembled sample is saved the same way (`record_assembly` in the reads
  pipeline, `record_summary` for user assemblies): its old contig rows are
  deleted, and its contigs, assemble row, and annotate rows written (for user
  assemblies also the depth), in one transaction. The search, the depth, and the
  join are released by it, and so is the "not joined" note: a sample whose save
  fails keeps its queued state and is assembled again on the next update.
  Searched-again and join-only samples never pass it.
- A contig lineage that finds no contig row fails the sample's transaction.
- Refusal, moot, and stamp writes are JDBC too (project rule), each a single
  statement on a sample no other writer touches in this run.
- The end-of-run step runs after every operator has finished.
- All new SQL is written as plain string literals in `params.*` so tests run
  the real text on SQLite, as `tests/testthat/test-scaffold_join.R` does.

### Old projects

`backwards_compatibility()` adds the column (pattern at
`R/backwards_compatibility.R` ~503-513) and lists it in the schema gap check
(~2491). `new_db()` and `new_db_userAsmb()` create it (user-annotation projects
are built by `new_db_userAsmb()`).

## Edge cases

| Case | Behaviour |
|---|---|
| Locked | Refused in the app; never admitted by the pipeline; locking clears the flag. |
| BLAST off in the sample's options | Refused; pipeline-side refusal note if the options were switched off after queueing. |
| Multi-method, no pick | Refused (files sit in each method's folder and the multi-method checks also used the reference). |
| Multi-method, after a pick | Searched like any sample: assemble_opts is the picked method's set and paths are 100 and up, which BLAST already handles; the pick is not undone. |
| Files not on disk (set renamed, folder moved) | Refused (same check as the join redo, `stale_assemble_dirs()`); pipeline-side refusal note if they vanish after queueing. |
| Ignored contigs | Searched like a normal run: every contig at or above the minimum length, ignored or not (see Open points). The ignore choice itself is kept. |
| Edited contigs | Searched as assembled (the file on disk), like the join redo; the hit is written to the edited contig's row. |
| Scaffold built by hand | Deleted when the search is queued, after the warning; with joining on the pipeline builds a new one. |
| Scaffold built by the pipeline | Same as built by hand. |
| Several paths, consensus built ("Trim to consensus") | Every path is searched; the consensus keeps the hit it inherited when it was built (rebuilding it picks up the new one). |
| Queued join-only redo | Cancelled by queueing the search; the search's own join replaces it. |
| Ready to run or On hold while queued | Moot: the assembly includes the search; the flag is cleared. |
| BLAST options changed while queued | Saving options sets Ready to run (moot). Options edited elsewhere before launch are used as they are at launch. |
| Search finds no hit or the download fails again | Success with the no-reference note, which points back to Search GenBank again. |
| BLAST crashes | Failed with the crash note (retry: Search GenBank again). |
| Keep all contigs | No effect: the saved contig set is only copied after a real assembly task. |
| Map-to-reference projects | Searched like any sample; the sample's mapping reference (`maptoref_ref`) is separate and untouched. |
| Unlocked sample annotated earlier | Allowed, with the confirm line; nothing in Annotate changes until it is locked and annotated again (a new scaffold arrives with its annotation state Ready to run, as after any join). |
| Run killed | See Killed runs. |

## Approaches considered

- **A. Flag plus redo branch (chosen).** Reuses BLAST, download, and join
  unchanged by putting the sample back at state 4 and mixing it into the normal
  route. About 15 files, 500 lines with tests, six real runs.
- **B. BLAST in front of the join-only redo.** The join redo reads the
  reference from the session-start snapshot and from disk; a fresh search would
  have to bypass both, so it collapses into A, and it would only cover
  fragmented samples, while most samples without a reference are one contig.
- **C. BLAST inside the app.** No R function runs a GenBank search; the local
  database lives in the container image, a remote search blocks Shiny for
  minutes, and the parsing, ranking, and writes would be a second copy of about
  500 lines. Rejected (also out of scope).
- **C2. Download-only retry in the app** (`fetch_blast_refs()` is plain R).
  Covers failed downloads only (not no-hit, not option changes), needs network
  on the app host, and duplicates the reference writers. A stopgap; rejected.
- **"Set to Ready to run with resume."** A trap: the assembly may come from
  cache, but the search (`cache 'lenient'`, no-hit exits 0) and, before the
  no-reference change, the failed download come from cache too, and the sample's
  edits are reset. Today's notes recommend it; they are rewritten here.
- **Reuse `join_switch = 2` instead of a new column.** Saves the migration but
  hides a search flag in a join column. Rejected.

## Constraints

- Applies to user-assembly projects (with and without reads) as well.
- One new column, `assemble.blast_switch`; no other schema change. Database
  and code names keep their style.
- No non-ASCII characters in code; minimal comments; no em dashes in user text;
  vocabulary: contig, path, scaffold, GenBank reference, multi-method.
- New pipeline writes are driver-side JDBC; no new `sqlInsert` operators.
- The plan helper is grouped queries, never a per-sample loop.

## Open points (recommended default in bold)

1. **Ignored contigs:** search every contig at or above the minimum length,
   **as a normal run does (parity)**, or skip ignored ones. Parity means an
   ignored nuclear contig can still provide the rank-1 hit, as today.
2. **When a scaffold is deleted:** **when the search is queued** (R, reuses
   Delete scaffold; cancelling does not restore it), or when the run starts
   (scaffold survives a cancel, but the delete must be rewritten in Groovy,
   including the summary refresh).
3. **How the report finds searched samples:** **the end-of-run log line**
   (no stored marker; a hard-killed run lists none, and its report already says
   killed), or a "searched" flag value kept until the next assembly (needs
   `sqlWriteAssemble` in both pipelines to clear it).
4. **Interrupted search:** **Failed, queued again, with a note**, or restore
   the previous state (would need the previous state stored; the reference was
   already cleared, so Success would overstate it).
5. **Pipeline-side refusal note tag:** **reuse `[blast]`** (replaces an older
   `[blast]` note on that sample; the start step strips it next time), or a new
   tag.
6. **Bulk cancel:** **none** (cancel per sample, or lock); add a toolbar
   toggle later if asked.
7. **Follow-up, not in scope:** saving new BLAST options could queue a search
   for finished samples instead of setting them to Ready to run
   (`R/app_assemble.R` ~1386-1390). Until then, a user who changes options and
   wants only a new search sets the State back to Success or Failed and uses
   Search GenBank again.
