# Assembly options window: method tabs for everything (design)

Date: 2026-12-14. Branch: `assembly-auto-mode`.
Builds on `tools/auto_assembly_engine_design.md` (engine, committed 7708d1d3) and replaces the window described in `tools/auto_assembly_options_tabs_design.md` (tabs inside "Auto", built, uncommitted). The working tree already holds that tabs build; this design reshapes it.

## Intent

The tabs-inside-Auto window has two layers of names: a set name at the top and a set name in each tab. The owner hit "An Auto set cannot include itself." within minutes and judged the layering too confusing for users. The owner wants one place to turn assemblers on and off, with no assembler dropdown and no top-level set name. Running more than one method is simply "more than one tab is on".

## Goals

- The assembly options window has one tab per assembler: GetOrganelle, MitoFinder, MitoZ, MapToRef. No assembler dropdown. No top "Parameter set name". No top Edit box.
- Each tab has a "Use <method>" switch, a parameter set picker, an Edit box, and that method's fields.
- One method on: the samples run that method with that tab's set.
- Two or more on: a multi-method run. A "Multi-method set name" picker appears and must be filled.
- Each method has its own list of sets, so the same short name (for example `default`) can exist under each.
- Wherever the app shows a set to the user outside its own tab, it shows the method prefix: `GetOrganelle-default`, `MitoZ-default`, `Multi-fish_trio`.
- User-facing wording changes from "Auto" to "Multi" / "multi-method".

## Non-goals

- No pipeline, Nextflow, or database schema change. Internally the multi-method set is still an `assemble_opts` row with `assembler = 'Auto'`, `auto_members`, and `auto_next_block`; function and column names keep `auto`.
- No renaming of existing sets, rows, or output folders. No migration step.
- No set rename or delete feature.
- No more than one set per method in a multi-method set.
- No change to user-assembly (userAsmb) or user-annotation project windows.
- No docs screenshots.

## Anti-goals

- A user must never need to understand that a multi-method set "contains" other sets to get a run going.
- Editing a shared set, or the methods of a shared multi-method set, must never silently change other samples.
- Switching tabs must never lose unsaved edits.
- Existing projects must open and run with no update step and no reassembly caused by this change.

## Owner decisions

1. No assembler dropdown and no top set name; tabs are where methods are turned on and off.
2. A multi-method name is asked for only when two or more methods are on; it must be filled; a new name cannot match an existing multi-method set. Its box sits at the top of the window, above the tabs.
3. Each method has its own list of sets; the same name may be used under each.
4. Shown names carry a method prefix; multi-method sets carry `Multi-`.
5. Reopening samples on an existing multi-method set and changing which methods are on changes that set for every sample on it (with warning and count).
6. Naming approach 1 below.
7. Each method has its own Edit box, so edits to a method's settings must be intentional.
8. Strict guards stay: a sample that picked one method's result from a multi-method set still counts as using every member set of that multi-method set. Editing any member warns about it (it reruns as multi-method and loses its pick) and is refused while it is locked.

## Approaches considered (how to allow the same name under each method)

1. **Prefix stored for new sets, shown for all (chosen).** A new set typed as `default` in the MitoFinder tab is stored as `MitoFinder-default`. Existing sets keep their stored name; the app adds the prefix when showing them. No database or pipeline change, no migration, nothing reassembles. Cost: on disk, older sets have folder `default`, newer ones `MitoFinder-default`.
2. **Rename everything to prefixed form.** Consistent folders, but an update step must rename folders and records, and every sample reassembles once. Rejected: risk for little gain.
3. **True separate lists in the database and pipeline.** Cleanest inside, but touches the pipeline, folder layout, and every lookup. Rejected: much larger job.

## How it works

### Names

Three forms of a set's name:

- **Stored name:** the `assemble_opts` value, also the output folder name. Unique across the whole table, as today.
- **Kind:** the set's assembler, except that `Auto` is shown as `Multi`.
- **Short name:** what the user types and sees inside that kind's own picker. It is the stored name with a leading `<Kind>-` removed if present.
- **Shown name:** `<Kind>-<short name>`. Used in the samples table and anywhere else this design lists.

Rules:

- Creating a set from short name `s` under kind `K` stores it as `K-s`.
- Picking: a kind's picker lists the short names of that kind's sets. Typing a short name that already exists under that kind selects the existing set; it never creates a second one.
- If `K-s` is already the stored name of a set of a different kind (possible only with odd legacy names), the tab or the multi-method box shows Needs attention: "That name is taken. Choose another."
- Short names cannot contain `;` or `=` and cannot be empty.
- A set's kind never changes after creation (there is no assembler dropdown any more).

All of this lives in small pure functions (stored to short, stored to shown, short plus kind to stored, list of short names for a kind).

### Window layout

```
Assembly options for 3 samples

Multi-method set name: [ fish_trio v ]  (type a new name to create)    Min assembly length (bp): [ 500 ]
  (greyed, with hint "Turn on two or more methods to use a multi-method set." until two or more are on)

[ GetOrganelle  v On ] [ MitoFinder  o Off ] [ MitoZ  ! Needs attention ] [ MapToRef  o Off ]

  [x] Use MitoZ
  Parameter set: [ default v ]  (type a new name to create)   [ ] Edit
  CPUs, Memory, MitoZ fields, Max paths, Max scaffolds, Min assembly length, Join scaffolds
  ! Pick an animal group for MitoZ.
                                                          [ Cancel ] [ Save ]
```

- The multi-method block (name picker and its Min assembly length) sits at the top, above the tabs (owner decision). It is always visible so the window does not jump, but it is disabled and empty, with the hint line, until two or more methods are on. The picker lists existing multi-method short names; typing a new one creates.
- Tab status words: `On` (green), `Needs attention` (amber), `Off` (grey), each with a symbol. (`On` replaces `Ready` from the earlier build; owner may prefer `Ready`, trivial to switch.)
- The Use switch and the set picker are always enabled (unless the samples are locked, as today).
- Each method has its own Edit box in its own tab (owner decision): a tab's fields are read-only until that tab's Edit is ticked, so every change to a method's settings is deliberate. There is no window-wide Edit.
- MapToRef is exclusive: turning it on turns the other three off; turning any of the other three on turns MapToRef off.
- A tab with no saved set of its method offers the short name `default`, ready to create with project defaults (copied from the project's `default` row, as the earlier build does).
- Min assembly length, one box visible at a time (designer's call): with one method on, the box is in that method's tab (that set's own value). With two or more on, the tabs' Min assembly length boxes are hidden and only the one in the multi-method block shows, because multi-method runs use the multi-method set's value. Hidden tab values are not changed by Save.

### Opening the window

As today, the selected samples must share one set; otherwise the existing "Multiple assembly parameter sets selected" alert shows.

- Samples on a single-method set `S` of method `m`: tab `m` is on with `S`; other tabs are off, each pre-pointed at the first set of its method (or the `default` offer).
- Samples on a multi-method set `X` (not yet picked): each member's tab is on with its set; the multi-method picker shows `X`; Min assembly length shows `X`'s value.
- Samples that already had a result picked from multi-method set `X` (their set is the picked member, and they remember `X`): the window opens the same way as for `X`, with a note above the tabs: "This sample uses the <shown member name> result picked from <shown X>. Saving runs it as multi-method again and the pick is lost. To run one method only, turn the others off."

### Choosing an existing multi-method set in the picker

Loads that set: member tabs go on with its sets, other tabs go off, Min assembly length loads. Unsaved tab edits are dropped (same as changing the top set did before).

### Status per tab

- **Off:** Use is not ticked.
- **Needs attention:** Use is ticked and any of: no set chosen; name rule broken; name taken by another kind; a required field empty; MitoZ check fails; MapToRef option check fails (existing check); or, only when two or more methods are on, max paths missing or above 99.
- **On:** Use is ticked and none of the above.

The multi-method name box has its own check: empty, bad characters, or taken by another kind gives a plain reason line under it and blocks Save.

### Editing a shared set (tab Edit)

Unchanged from the earlier build: ticking a tab's Edit on a saved set that other samples use (directly or through a multi-method set) shows the confirm with count and the lost-pick warning; locked samples refuse it. "Edited" means values actually differ.

### Save

1. No method on: blocked, "Turn on at least one method."
2. Any on tab that Needs attention: blocked, naming the tab and reason.
3. **One method on.** Write that tab's set if new or changed. Assign the selected samples to it.
4. **Two or more on.** The multi-method name is required.
   - New name: create the multi-method set with the on tabs' sets as members.
   - Existing name, same members: nothing to write for the multi-method set.
   - Existing name, and its members or its Min assembly length differ from what is saved: update it. If other samples use it, confirm first (this confirm cannot be skipped): "<shown name> is also used by N samples outside the current selection. They will run again with the new methods." plus the lost-pick sentence when any of them had picked; refused if any is locked.
   - Min assembly length from the multi-method block is stored on the multi-method set.
   - Write member sets that are new or changed. Assign the selected samples to the multi-method set.
5. Everything for one Save is written in one database transaction (existing `auto_tabs_save`).
6. Other samples using a changed member set, or a multi-method set whose members changed, are set to run again (existing `auto_assign` rerun path). Toasts as in the earlier build.
7. Picked samples in the selection:
   - Saved with two or more methods on: they run as multi-method again; the existing non-skippable lost-pick confirm applies.
   - Saved with one method on: they become ordinary single-method samples on that set, the memory of the multi-method set and pick is cleared, and they are set to run again. (This needs a small change to how samples are assigned, since today saving the picked member's own set sends the sample back to multi-method.) The same lost-pick confirm applies, worded for this case: "The other multi-method results for this sample will be removed."

Existing guard kept: a set that is a member of a multi-method set cannot have max paths above 99 saved into it, whichever route edits it.

### Where shown names appear

- Samples table, assembly options column.
- This window's messages, confirms, and toasts.
- The compare-and-pick screen (member names).
- The "Multiple assembly parameter sets selected" alert if it names sets.

Other screens keep stored names for now (builder lists any it finds; not in scope to change).

### Wording: Auto to Multi

User-visible text changes: table status "Auto: n results, pick one" becomes "Multi: n results, pick one"; messages that say "Auto" say "multi-method"; NEWS, README, and the Assembly-Methods vignette are reworded. Code identifiers, database values, and Nextflow names are not renamed.

## Guard scenarios (checked with owner 2026-12-14)

"Other samples" always means samples outside the current selection.

| Scenario | Result |
|---|---|
| Edit a set used alone by another sample | Tab Edit confirm with count; they run again |
| Edit a set that is a member of a multi-method set other samples use | Same confirm, counts those samples |
| Set is a member of two multi-method sets | Samples on both are counted |
| A counted sample has a pick (whichever member it picked) | Confirm adds the lost-pick sentence; it reruns as multi-method |
| Any counted sample is locked | Edit refused, box unticks |
| Edit ticked, nothing changed, Save | Nothing written, nobody reruns |
| State changed between Edit and Save | Save recomputes affected samples and rechecks locks |
| Method turned on or off, or a different existing set chosen | Only the selected samples move; no set changes; no warning needed |
| Members or Min assembly length of an existing multi-method set changed | Non-skippable confirm at Save with count and lost-pick sentence; refused if any is locked; they run again |
| Two tabs' shared sets edited in one sitting | One confirm per tab |

## Settled details (designer's calls after builder check)

- **Odd legacy names.** Only a set's own kind prefix is stripped. A legacy GetOrganelle set named `MitoZ-fast` has short name `MitoZ-fast` and shows as `GetOrganelle-MitoZ-fast`. Accepted. If typing short name `x` under kind `K` would store `K-x` and that stored name belongs to another kind, the tab is Needs attention ("That name is taken. Choose another."), even though the user typed only `x`.
- **MapToRef reference.** The per-sample reference stays where it is (its own table column and window). This window does not check it: turning MapToRef on behaves exactly as choosing MapToRef in the dropdown does today, and whatever gate exists today for a missing reference stays the only gate.
- **MapToRef as a multi-method member** cannot exist (already forbidden); no defensive handling.
- **Picked sample saved with one method on.** Add an explicit option to the existing sample-assignment helper (builder names it) rather than a second function. For those samples: set = the chosen set, memory of multi-method set and pick cleared, their candidate rows deleted, set to run again (`assemble_switch = 1`). Files on disk are not touched. Confirm wording: "This sample will run again with this one method. Results from the other methods will no longer be offered."
- **Unpicked samples on multi-method set X saved with one method on** leave X and become single-method samples on that set. X itself is untouched for other samples.
- **Multi-method Min assembly length default.** Existing multi-method set: its stored value. New one: the project `default` row's value. Not seeded from a tab.
- **Max paths above 99.** Needs attention when two or more methods are on, or when the tab's set is already a member of any multi-method set (so the existing guard is visible in the tab instead of failing at Save).
- **Picking a different set in a tab** drops that tab's unsaved edits and unticks its Edit, as in the earlier build. The no-lost-edits rule is about switching tabs.
- **Old un-prefixed inputs.** Every reader of the old block's inputs (`input$assembler`, top `input$assemble_opts`, `input$edit_assemble_opts`, un-prefixed field ids) is removed or moved to the prefixed tab ids. Builder greps for all of them.
- **Table column.** The assembly options column's value is the shown name, so sort, filter, and search match what the user sees. Export files, run reports, and run folders keep stored names.
- **Default offer.** New-set defaults are copied from the project `default` row whatever its method, as in the earlier build; a MitoZ `default` is stored as `MitoZ-default`.

## What carries over from the earlier tabs build

Tab status function, new-set defaults, change detection, shared field builder with prefixes, tab Edit warning flow, single-transaction save, live-check scripts. What goes: the assembler dropdown, top set picker, top Edit box and its confirm, the un-prefixed field block, and the "Auto set cannot include itself" rule (it cannot happen any more). The field builder is then used only with a prefix; MapToRef joins as a fourth prefixed tab, so its help ids need the prefix too.

## Constraints

- Project rules: no non-ASCII in code, minimal comments, narrow scope, reuse existing helpers.
- Stored names stay unique and stay the folder name.
- Projects created before this change must behave the same after it with no update step: their sets show with a prefix, open in the right tab, and their samples are not set to run again by opening or saving unchanged options.
- Other code that reads the hidden un-prefixed inputs of the old block (if any outside the Save and set-change observers) must be found and updated.

## Checks expected

- Unit tests: name functions (legacy and prefixed forms, clash), tab status including the multi-only max paths rule, the save decision (which rows to write, which samples to assign or rerun) as a pure function where practical, and the picked-sample-to-single-method assignment.
- Existing suite stays at 0 failures.
- Live app on scratch projects: fresh project single-method save for each of the four methods; `default` offered in empty tabs; same short name under two methods; multi-method create, reopen, and member change with other samples on it (warning, count, rerun); drop to one method; MapToRef exclusivity; picked sample both ways; a project made before this change opens with correct tabs and shown names and saves unchanged options without rerunning anyone; tab switching keeps edits; one short pipeline start for a new prefixed set to confirm the folder name works.

## Left to the builder

- Markup and styling; exact helper names.
- How the save decision is factored for testing.
- Finding every user-visible "Auto" string.
- NEWS, README, and vignette wording.
