# Auto assembly options: method tabs (design)

Date: 2026-12-14. Branch: `assembly-auto-mode`. Follows `tools/auto_assembly_engine_design.md` (step 2, committed 7708d1d3).

## Intent

Today, choosing "Auto" in the assembly options window shows three pickers that only point at parameter sets made elsewhere. In a fresh project the owner must leave Auto, build a MitoZ or MitoFinder set in the ordinary window, come back, and pick it. The owner wants everything needed to set up Auto reachable from the Auto window itself, with a clear signal of which methods are ready and which need work.

## Goals

- With assembler "Auto", the window shows one tab per method: GetOrganelle, MitoFinder, MitoZ.
- Each tab lets the user include or exclude the method, choose or create its parameter set, and view or edit that set's normal fields.
- Each tab shows a status: Ready, Needs attention, or Off.
- A fresh project can be set up for Auto without leaving the window.

## Non-goals

- No pipeline, Nextflow, or database schema change. `auto_members`, `auto_next_block`, block numbering, and the pick flow stay as built.
- No change to how the comparison and pick screen works.
- No more than one set per method in the window (owner decision, "for now"). The engine keeps its support for more.
- MapToRef is not an Auto member.
- No docs screenshots (already owed separately).

## Anti-goals

- Auto must not get private copies of settings. Member sets stay shared, named sets (owner decision).
- Editing a shared set must never silently change other samples.
- Switching tabs must never lose or mix up unsaved edits.
- The ordinary (non-Auto) window must look and behave as before.

## Owner decisions

1. Layout: method tabs with status (option A).
2. Auto shares settings with ordinary sets. Trying to edit a set that other samples use pops up a warning.
3. One set per method for now.
4. Build approach 1 (below).

## Approaches considered

1. **Three real tabs, each with its own copy of the fields (chosen).** The field group comes from one shared builder that the ordinary window also uses, called with an id prefix. Each tab holds its own state. Cost: the ordinary window's field block moves into the builder, so the ordinary window must be re-verified.
2. **One field group, tabs swap its contents.** Smallest screen change, but needs remember-and-restore of unsaved edits on every tab click; fragile and hard to test. Rejected.
3. **Tabs show status and picker only; Edit opens the ordinary window on top.** Two windows deep, which is what the owner wants to leave. Rejected.

## How it works

### Window layout with assembler "Auto"

```
Parameter set: [ auto1 v ]   [ ] Edit          <- the Auto set, as today
Assembler:     [ Auto v ]
[ GetOrganelle  * Ready ] [ MitoFinder  ! Needs attention ] [ MitoZ  o Off ]

  [x] Include MitoFinder in Auto
  Parameter set: [ MitoFinder_fish v ]  (type a new name to create)   [ ] Edit
  CPUs, Memory, MitoFinder options, reference database,
  Max paths, Max scaffolds, Min assembly length, Join scaffolds
  ! Reference database is not set.
                                                          [ Save ]
```

- The top "Parameter set" and "Edit" are the Auto set's, as today. The top Edit unlocks the assembler choice, the per-tab Include switch, and the per-tab set picker.
- The three old `auto_<method>` multi-select pickers go away.
- Fields in a tab are the same ones the ordinary window shows for that method, plus the shared ones (CPUs, memory, max paths, max scaffolds, min assembly length, join scaffolds). They are read-only until that tab's Edit is ticked.
- The tab's set picker lists only sets of that method. Typing a new name creates a set of that method: its fields unlock at once and are pre-filled with the same defaults a fresh project gives that method (builder: reuse whatever `init_db`/existing defaults provide; leave a field empty where no default exists, for example the MitoFinder reference database).
- Choosing a different existing set in a tab loads its values, read-only, and unticks that tab's Edit.
- Auto-level fields that the Auto window shows today, other than the old pickers, stay as they are (builder's call, marked: do not add or remove any).

### Status per tab

Shown as a symbol plus a word on the tab, with color (green, amber, grey). Never color alone.

- **Off** (grey): Include is not ticked.
- **Needs attention** (amber): included, and any of: no set chosen; a required field is empty (for example MitoFinder reference database); MitoZ clade or options fail the existing MitoZ check; max paths is missing or above 99; the set name contains ";" or "=", equals the Auto set's own name, or belongs to a set of another assembler. The reason shows as a plain sentence inside the tab.
- **Ready** (green): included and none of the above.

Status updates live as the user types. The status rule should be one pure function (inputs: method, include flag, set name, field values, existing sets) so it can be unit tested; it reuses the existing member checks (`auto_member_errors`, `mitoz_opts_problem`) rather than restating them.

### Defaults

- New Auto set: GetOrganelle included with the first GetOrganelle set; MitoFinder and MitoZ Off. A line under the tabs says Auto needs at least two methods.
- Existing Auto set: tabs reflect its members. If a test project has two sets of one method, the tab shows the first (lowest block) and saving drops the other. No migration; Auto has not shipped.

### Editing a shared set

Ticking a tab's Edit on an existing set checks who else uses it: samples assigned to it directly, and samples on other Auto sets that include it (existing `auto_samples_using`), minus the selected samples.

- If any of those are locked: refuse, same message as the ordinary window, untick Edit.
- Else if there are any: confirm popup naming the set and the count, saying those samples will be set to run again. Cancel unticks Edit.
- Else: unlock quietly.

The existing top-level Edit confirm (other samples on this Auto set, picked samples going back to Auto) stays as is.

### Save

Save is one action.

1. Blocked with a message naming the tab if any tab is Needs attention, or fewer than two tabs are Ready.
2. The existing non-skippable picked-sample warning still runs first where it applies.
3. Writes, in one database transaction: each member set that was created or edited (an ordinary set row, assembler = that method), then the Auto set row with members from the Ready tabs. Block numbers come from the existing `auto_members_set`, so a kept member keeps its block and a removed-then-re-added one gets a fresh block, as today.
4. Samples: the selected samples are assigned to the Auto set through the existing `auto_assign`. Every other sample that uses an edited member set (the lists confirmed at Edit time) is set to run again the same way the ordinary window does it today.
5. Toasts as today.

Unedited member sets are not written.

### Ordinary window

Its field block moves into the shared builder, called with no prefix so every input id stays the same. No visible or behavioral change. Server code that reads those ids is untouched.

## Settled details (designer's calls after builder check)

- **Storage.** Every field, shared and method-specific, is a column on the set's own `assemble_opts` row. The shared builder takes the method and an id prefix and renders that method's fields plus the shared ones. Ordinary-window observers read un-prefixed ids only and are not touched by the prefixed copies.
- **New sets are pending until Save.** Nothing is written before the single Save transaction. The status function receives the other tabs' pending names, so the same new name typed in two tabs makes both Needs attention. A tab's picker lists only saved sets of its method.
- **"Edited" means changed.** A member set is written, and its other samples set to run again, only if it is new or its values differ from the saved row. Ticking Edit and changing nothing does nothing. The list of other samples is recomputed at Save; the count in the confirm popup is recomputed each time Edit is ticked.
- **Unticking a tab's Edit** reloads the saved values (discards that tab's changes), or clears a pending new set back to no set chosen.
- **Unticking the top Edit** locks Include switches and pickers and leaves tab contents as they are.
- **Changing the top Parameter set, or the assembler away from Auto,** reloads the window from the newly chosen set, as the ordinary window does today. Unsaved tab edits are dropped. The "never lose edits" rule is about switching tabs.
- **Required fields** are exactly those the ordinary window's save already requires for that method. New-set defaults come from the same place a fresh project's sets get theirs; the builder finds them. A new set is amber only where no default exists.
- **An included tab that Needs attention always blocks Save,** even when two other tabs are Ready. The user turns it Off or fixes it.
- **No saved set of a method** (for example no GetOrganelle set): that tab starts Off.
- **Two sets of one method in an old test Auto set:** the tab shows a one-line note that only the first is kept on save.
- **Locked refusal** reuses the ordinary window's existing message and check, fed with the tab's set name.
- **Live checks** reuse the existing click-test harness pattern under `dev/` (see `dev/auto_engine/harness`, `dev/reorient_e2e`).

## Constraints

- Project rules: no non-ASCII in code, minimal comments, narrow scope, reuse existing helpers (`mp_confirm`, `mp_alert`, `mp_checkbox`, `mp_help_label`, existing validators).
- Shiny module namespacing: nested ids have doubled at runtime before in this app; prefixed ids must be checked in the live app, not only in tests.
- A set in Auto cannot use MapToRef or Auto and needs max paths of 99 or less (existing rule, still enforced on the ordinary window too).

## Checks expected

- Unit tests for the status function, covering each amber reason, Off, and Ready.
- Existing test suite stays at 0 failures.
- Live app on a scratch copy of a fresh test project: build an Auto set from scratch without leaving the window (create MitoZ set in its tab), save, confirm database rows; edit a member set used by an ordinary sample and see the warning and the rerun; locked sample refusal; tab switching keeps unsaved edits; ordinary window still saves each of the four assemblers.
- No pipeline run needed (no pipeline change), beyond confirming a saved Auto set starts a run.

## Left to the builder

- Exact markup and styling of tab status (existing app styles first).
- Whether the tabs are a Shiny tabset or buttons plus show/hide.
- Names of the builder function and prefixes.
- NEWS and Assembly-Methods vignette wording update for the new window.
