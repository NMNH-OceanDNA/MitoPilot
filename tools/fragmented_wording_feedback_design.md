# Fragmented and multi-path assemblies: state rule, tags, filter, plain notes

Short design, 2026-12-20. Status: approved by owner 2026-12-20. First of three
pieces from the fragmented-assembly review (`dev/fragmented_ux/UX_AUDIT.md`,
finding ids in brackets). Build after the multi-method Annotate build
finishes, since both touch `R/app_assemble_utils.R`.

## Intent

A fragmented assembly (several contigs) is handled with unclear signals today:
it looks like a clean success in the Assemble table, turns "Failed" when the
user ignores a contig, and its join notes read like developer shorthand. Make
the status honest and the text readable for a biologist who knows genomics
basics.

## Decisions (owner, 2026-12-20)

- No new state. **Success** = the run produced an assembly, in one contig or
  several. **Failed** = nothing usable came out (no assembly, or the run
  errored). Owner first asked for a "Problematic" state, then withdrew it
  because a fragmented sample must stay lockable and annotatable as separate
  contigs.
- Join notes in plain language, for biologists who know genomics basics.
- Tags in the Assemble table for fragmented and for multi-path samples; both
  tags when a sample is both.
- A table filter on the same categories, including "single contig only".

## What changes

1. **State rule** [F02]. Ignoring a contig, building a scaffold, or
   deleting one never changes `assemble_switch`. Remove the app's flips to
   state 3 (`R/app_assemble_coverage_details.R` ~524-562, ~2315). Pipeline
   already leaves fragmented samples at Success. Existing projects
   (`R/backwards_compatibility.R`): relabel to Success only samples the app
   itself demoted, and only if those can be told apart reliably from real
   failures (the pipeline also sets Failed with contigs present, for "All
   scaffolds below min assembly length", and users can set Failed by hand).
   If no reliable signature exists, relabel nothing and say so in NEWS; the
   user can set the state by hand. (Author's call.)
2. **Tags** [F01]. Owner decision 2026-12-20: tags for both fragmented and
   multi-path samples. In the Assemble table, visible in the default column
   set, counting only non-ignored paths and contigs:
   - One path, more than one contig: amber tag "<n> contigs".
   - More than one path, each a single contig: amber tag "<n> paths".
   - Both (more than one path and at least one path in several contigs): both
     tags, "<n> paths" and "fragmented". Hover on "fragmented" lists each
     path: "Path 1: 3 contigs; Path 2: 2 contigs". No single contig count is
     shown, since it differs by path.
   - Tags update as the user ignores paths or contigs: down to one path, the
     paths tag goes and the contig tag reads "<n> contigs"; down to one
     contig, no tag.
   - After a join: neutral grey tag "scaffold of <n> contigs".
   - Unpicked multi-method samples get no tags (they have their own note and
     button).
   Today a Notes column carries a sentence for these cases (default-visible
   but far right), and when a sample has both several paths and several
   contigs the path note replaces the contig note. Placement and markup:
   builder's call, using the existing tag styles.
3. **Filter** (owner request 2026-12-20). A new picker in the Assemble
   table's filter row, "Assembly:", multi-select, built the same way as the
   Lock and State pickers (rows tagged with a class, hidden by CSS, all
   selected by default, clearing all shows nothing). Choices:
   - "Single contig or scaffold": one non-ignored path with one non-ignored
     contig, or a scaffold built from its contigs.
   - "Fragmented": at least one non-ignored path in several contigs.
   - "Multiple paths": more than one non-ignored path.
   - "Other": no assembly yet, failed, or multi-method with no result picked
     (owner accepted one lumped choice).
   A sample that is both fragmented and multi-path is shown when either
   choice is selected. The same rule decides tags and filter (one helper).
   Select-all checkbox, counts ("Showing x of y"), and downloads follow the
   filter as they do for Lock and State.
4. **Assembly notes wording.** The three pipeline notes
   (`assemble_workflow.nf` ~507-516, `coverage_userAsmb_workflow.nf` ~176-181,
   `auto_block_note()` in `R/auto_assembly.R`) become:
   - "Assembly is in <n> contigs."
   - "Assembly is in <n> contigs; only 1 is long enough to keep."
   - "Assembler found <n> alternative versions of the genome (paths). Review
     and keep one."
   - Both: "Assembler found <n> alternative versions of the genome (paths),
     some in several contigs. Review and keep one."
   Anything that matches on the old note text (search the three strings) is
   updated with it. Notes already stored in existing projects are left as
   they are.
5. **Join notes** [F24, F03]. One plain note format, used by app joins and
   pipeline joins alike:
   ```
   Joined 3 contigs in this order: 1 (reversed), 2, 3.
   Between contigs 1 and 2: 54 bp overlap (98% match), merged.
   Between contigs 2 and 3: no overlap; gap of about 1,310 bp filled with Ns.
   ```
   Every junction outcome the code can produce today gets a sentence in this
   style (the builder lists them from `compose_join_note` and friends in
   `R/scaffold_join.R` and proposes wording for owner sign-off before
   building). A successful pipeline join writes this note; today it writes
   none.
6. **Terminology, whole app and docs** [F30, F31]. Owner definitions,
   2026-12-20:
   - **contig**: any assembled sequence. Always "contig", never "scaffold",
     "piece", or "fragment" (the adjective "fragmented" is allowed).
   - **path**: an alternative assembly of the same sample (an assembler
     returning more than one version of the genome; GetOrganelle in practice).
   - **scaffold**: only the result of joining a sample's fragmented contigs.
     Nothing else is called a scaffold.
   Scope is every user-visible string in every module (Assemble, Annotate,
   Export, run reports, options windows, the multi-method Compare and pick
   window, alerts, toasts, tooltips, help text, notes the app or pipeline
   writes) and all documentation (vignettes, README, function help that users
   read). Also gone from user text: "Path 0", "consensus" for a join, "rc",
   "unit".
   Fixed renames: column header "# Scaffolds" -> "# Contigs"; column header
   "Scaffold" (the per-path sequence number) -> "Contig"; "Scaffold Join
   Notes" -> "Scaffold notes"; "Build joined assembly (Path 0)" -> "Build
   scaffold"; "Delete consensus (Path 0)" -> "Delete scaffold";
   "reverse-comp" -> "reversed"; option "Automatically join multi-scaffold
   assemblies (Path 0)" -> "Automatically join contigs into a scaffold";
   window heading "Join scaffolds into one assembly" -> "Join contigs into a
   scaffold". Path # column tooltip keeps the number: "0 = scaffold built in
   MitoPilot by joining contigs".
   **Outputs are renamed too** (owner, 2026-12-20):
   - Export sequence IDs for samples with more than one sequence:
     `<ID>_p<path>_c<contig>` (was `_s`). A sample re-exported after this
     change gets the new ID; records already exported or submitted keep the
     old one, and NEWS says so.
   - Column names in downloaded tables and in export files: `scaffold` ->
     `contig`, `scaffolds` -> `contigs`, and the same for any other header
     carrying the old word for an assembled sequence. Renamed where the file
     is written; anything in MitoPilot that reads such a file back accepts
     both old and new headers.
   - File names on disk that use "scaffold" for an assembled sequence are
     renamed (known: `<ID>_scaffold_mappings.csv` -> `<ID>_contig_mappings.csv`).
     `<ID>_scaffold_junctions.csv` keeps its name: it describes how the
     scaffold was built. Third-party outputs (for example an assembler's own
     `scaffolds.fasta`) are untouched. Every reader of a renamed file looks
     for the new name first, then the old, so existing projects keep working
     without moving files.
   **Not changed:** the database schema (tables `scaffold_mappings`,
   `scaffold_junctions`; column `scaffold` in about fifteen places, several
   inside primary keys; `scaffolds`), code identifiers, Nextflow channel
   names, and NEWS history. The database is not user-facing; renaming it
   would touch every query in R and Nextflow and need a key-rebuilding
   migration of every existing project for no visible gain. (Owner confirmed
   2026-12-20: keep the schema.)
7. **Run reports** [F05]. List the samples joined in the run, with the first
   line of each join note. Fix the failed-join message being read from the
   wrong notes column.
8. **Docs** [audit section D]. Fix the two stale passages (Difficult-Assemblies
   on "Trim to consensus"; Your-Own-Assemblies on the join notes column), and
   apply the vocabulary to vignette text. Screenshots are not re-shot here.

## Not in this piece

Interactive viewer, junction preview before build, confirm or lock behaviour
of Build, the editor traps, "keep contigs separate" choice, redo-in-pipeline
button, post-join layout. Those belong to the join window rebuild.

## Approaches

One sensible way: these are wording, one rule, one table tag, and one filter
built like its neighbours, each changed where it lives. A new "Problematic" state was considered and dropped by the
owner (see Decisions). A separate status column was considered for the tag and
dropped: a tag on the existing row needs no new column and no schema change.

## Constraints

- User-assembly projects have the same notes and table; changes apply there
  too.
- No schema change. Tag and filter category are computed from `assemblies`
  (non-ignored paths and contigs), not stored.
- No non-ASCII characters in code; minimal comments; no em dashes in user
  text.
- Large projects: the category computation must be one grouped query for the
  whole table, not a per-sample loop (550-sample projects exist).

## Left to the builder

- Tag placement and markup; helper names; test layout.
- The list of junction outcomes and their sentences (owner signs off the
  wording before it is built).

## Open with owner

None.


## Later piece, recorded 2026-12-20: joining per method in multi-method samples

Owner wants to join a fragmented method's contigs into a scaffold from the
multi-method comparison window (via the per-method assembly details window).
Held until the fragmented-assembly review window is rebuilt. Needs: a
pipeline mapping step per method (multi-method samples get no
`scaffold_mappings` today), a per-method scaffold slot (path `block*100`
works with every block calculation), join tables keyed per method, cleanup
of other methods' join records at pick, and the "changed after the pick"
check made aware of pre-pick joins. Evidence:
`dev/annotate_multi_method/DETAILS_PER_METHOD.md`.
