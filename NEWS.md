# MitoPilot (development version)

- **New: Search GenBank again.** A finished sample can now search GenBank again without being assembled again, for example after BLAST found no match or the reference download from NCBI failed. Use the **Search GenBank again** button in the sample's **Details**, or select samples and click **Search GenBank again** in the Assemble toolbar, in projects MitoPilot assembles and in projects that start from your own assemblies. On the next update the pipeline runs a fresh search of the sample's contigs (never one replayed from the Nextflow cache), downloads the best match as its GenBank reference, and, when the assembly is in several contigs and the automatic join is on, joins them using that reference. The GenBank reference the sample had, even one chosen by hand, is cleared when the search starts. Contigs, edits, and ignore choices are kept, unless the sample has a scaffold or is joined into one. A scaffold the sample already has is deleted when the search is queued, after a warning in the confirm window; where joining is on, the pipeline builds a new one if it can. The notes of samples without a reference, and of a crashed search, now point to Search GenBank again instead of setting the sample back to Ready to run. The run report lists the searched samples in a new **Searched GenBank again** section, and samples sent back with **Redo join in pipeline** now also appear in that run's report. Saving new BLAST options still sets samples to Ready to run. Projects made with an earlier version need `MitoPilot::backwards_compatibility(update_config = FALSE)` once, which adds one column to the database; the app says so when the project is opened. See [searching GenBank again](https://nmnh-oceandna.github.io/MitoPilot/articles/Difficult-Assemblies.html#searching-genbank-again).
- **Large projects: samples no longer wait for each other.** A sample's contigs are now joined as soon as that sample's own earlier steps are done, not after every sample's, and in projects that start from your own assemblies with the mitogenome search on, a sample's mitogenome contig is picked as soon as its own search is done. A sample is also marked Success as soon as its own steps are done, not when the last sample's GenBank reference download finishes (a sample whose download step crashes is still marked after all the downloads), so a run that stops early keeps the samples that had finished, with their notes, instead of leaving them In progress to be assembled again.
- **Stop / Interrupt now lets a run shut down cleanly.** The button in the Update window asks Nextflow to stop, which also ends the tasks it is running and does the end-of-run steps, and ends it by force only if it is still running after 30 seconds. Before, the run was cut off at once, which could leave a task running in its container. Closing the Update window or the app during a run still cuts it off at once.
- **Fix: in projects that start from your own assemblies, a sample could stay "In progress" with no note after its run.** When the sample's GenBank search finished before its assembly summary was saved, the result was lost. Each sample's summary is now saved before its search starts.
- **Fix: in projects that start from your own assemblies, assembling an annotated sample again could leave its genes in the wrong places.** Annotation can rotate or flip the stored sequence; running the sample through Assemble again stored the original sequence but kept the old annotations and their Success state, so gene positions no longer matched. A contig whose sequence changed now goes back to Ready to run in Annotate, unlocked and not reviewed, and is annotated again on the next Annotate update. Its option sets are kept. A contig whose sequence did not change keeps its annotations, as before.
- **Fix: Redo join in pipeline could miss the sample's BLAST hits.** When the join ran inside a container that could not see the project database, it skipped the check for contigs that match different GenBank references. The pipeline now hands the stored hits to the join.
- **New: Keep all contigs, and a Files on disk section.** A **Keep all contigs** tick box in the GetOrganelle, MitoFinder, and MitoZ tabs of the Assembly options window saves every contig the assembler built, not only the mitochondrial ones, as `<ID>_all_contigs.fasta.gz` in the sample's assembly folder, with the settings used in `<ID>_all_contigs_info.txt`. MitoFinder and MitoZ save their assembly of all reads; GetOrganelle's file holds the contigs it built from the reads it recruited. It is off by default, the files can be large, and it is not offered for MapToRef. Saving a set with the box changed sets the samples that use it back to Ready to run (refused while a locked sample uses the set); with Resume on, a finished assembly is reused and only the saving step runs, but an assembly finished by an earlier version has nothing to save until it is assembled again. Once any sample has kept contigs, `out/all_contigs_index.csv` lists every saved file for all samples and is refreshed at the end of each run. When a parameter set is assembled again, its folder keeps only the new run's files. A new **Files on disk** section in the Assembly details window, and in the **Compare and pick** window, lists the files in each of the sample's parameter set folders, downloads the ticked files, copies or opens each folder, and links to the list. See [choosing an assembly method](https://nmnh-oceandna.github.io/MitoPilot/articles/Assembly-Methods.html#keeping-all-contigs).
- **A sample with contigs but no GenBank reference now ends at Success, with a note.** When BLAST finds no match for any of a sample's contigs, or finds one but its sequence cannot be downloaded from NCBI, the sample used to be marked Failed. It now ends at Success, and its **Notes** say which happened (naming the accession for a failed download) and what is skipped without a reference: joining contigs into a scaffold, and the comparison with a reference and orientation by a reference during annotation. The contigs can be locked and annotated as they are. A sample in several contigs is left unjoined, with "Not joined: this sample has no GenBank reference" in **Scaffold notes** when joining is turned on. A BLAST search that crashed still marks the sample Failed, as does a sample whose search crashed for some paths and found nothing for the others. The run report has a new section, **No GenBank reference**, listing every sample of the run that ended this way, so a batch hit by an NCBI outage is easy to spot. When a sample is assembled again and this time gets no reference, the GenBank reference of the earlier run is cleared. The assembly details window's join panel says "No GenBank reference for this sample." instead of showing an empty reference list, and **All BLAST Hits** says when the search found nothing.
- **Fix: a failed GenBank reference download is no longer replayed on the next run.** The download step was cached by Nextflow even when it failed, so running the pipeline again with "Resume previous run?" ticked repeated the failure without asking NCBI again. A download that failed is now tried again when the sample is next run or searched, while a reference that downloaded successfully is reused when a run is resumed. When a download fails but the project already holds that reference (downloaded for another sample or in an earlier run), the stored copy is used and the sample is treated as if the download had worked. A multi-method sample picked automatically at the end of a run keeps its "No GenBank reference" note. When none of a sample's references can be downloaded, for example during an NCBI outage, the step no longer counts as a failed task: it is not repeated three more times in the same run, and the run is no longer reported as Failed because of it.
- **Exported records are named with a contig hash.** Every exported record now has the SeqID `<ID>_<contig hash>`, for example `S1_3f9a`, also when a sample exports a single contig. The contig hash is a short code made from the assembled sequence. Before, a record was named with the plain sample ID, or with the path and contig numbers added (`_p<path>_s<n>`) when a sample exported more than one. The new name does not depend on the export group or on path and contig numbers: it stays the same when you edit the contig, and when annotation rotates or flips it. Assembling the sample again with the same result gives the same hash, and a different sequence almost always gives a new one. In the rare case that two contigs of one result start with the same 4 characters, one of them gets a longer hash. It is used in the FASTA, feature table, GFF, and gene files, their file names, the alignment report, and the summary CSV. Records already exported or submitted to GenBank keep their old names, so a re-exported record will not match an accepted one by name; the Export window says so under the header preview. A new **Contig hash** column in the Annotate and Export tables, their downloads, the export summary CSV, `export_db_to_csv()`, and the assembly details window shows which contig an exported sequence came from; it is blank in Annotate for a multi-method sample until a result is picked. Existing projects need `MitoPilot::backwards_compatibility(update_config = FALSE)` once, which makes the hashes from the sequences stored at that time. Annotation may have rotated or flipped those, so assembling such a sample again can change its hash once. When a sample is exported again, its outdated files in `out/<ID>/export/` are deleted first: files under the old names, and files of contigs that no longer exist or are ignored. Files of the sample's other contigs stay, for example those of another export group. The folder `out/<ID>/export/` belongs to MitoPilot: any file there that looks like a record of that sample is removed too, so keep your own files somewhere else. The **Fasta** copy button in the Assemble details window now uses the same name in its header (`>S1_a3f9 circular`, was `>S1.1.1 circular`).
- **Files MitoPilot writes now say "contig" too.** Column headers change from `scaffold`, `scaffolds`, `scaffolds_n`, and `scaffolds_ignored` to `contig`, `contigs`, `contigs_n`, and `contigs_ignored` in the Assemble, Annotate, and Export table downloads, the export summary CSV, `export_db_to_csv()`, and the validation summary. A mapping-file column that is itself named `contig` or `contigs` is written with `_mapfile` added (`contig_mapfile`, `contigs_mapfile`, with a number after it when that name is taken too), and a message names it. Header templates offer `{contig}`, the contig number, and `{contig_mapfile}` for a mapping-file column named `contig`; saved templates that use `{scaffold}` still work. The join's mappings file is now `<ID>_contig_mappings.csv` (with a `contig` column); the next join removes the old `<ID>_scaffold_mappings.csv`, and the pipeline reads either header. Coverage plots label each contig "Contig 2 (8412 bp)". Unchanged: `<ID>_scaffold_junctions.csv`, `<ID>_joined_row.csv`, the database, dotted IDs such as `S1.1.2`, and notes already stored.
- **Exports of a multi-method sample use the path number you see.** After a result is picked, its records export with path 1, not 101: `{path}`, the summary CSV, the Annotate and Export tables and their downloads, and the Assemble and Annotate details windows show the same number; the database keeps its internal numbers. The Annotate and Export tables show "scaffold" or "consensus" in **Path #** for a sequence built in MitoPilot, instead of 0. This is on screen only: files, headers, and `{path}` keep the number.
- **The app now says "contig" for every assembled sequence.** "Path" means one of several alternative assemblies of a sample, and "scaffold" means only what MitoPilot builds by joining a sample's contigs. Columns read **Contig #**, **# Contigs**, and **Scaffold notes**; the assembly option is **Max contigs**; the join panel reads **Join contigs into a scaffold**, **Build scaffold**, and **Delete scaffold** (or **Delete consensus** for a sequence made with **Trim to consensus**), and the Assemble table tags such a sequence "consensus". New runs write "All contigs below the minimum assembly length" and "N contigs, exceeds limit"; notes already stored keep their old wording. Database tables and columns are unchanged; the names in exported files change as described above.
- **The Assembly details window shows the GenBank reference and the scaffold notes.** A line at the top gives the sample's reference as accession and species, or says there is none, with the sample's **Scaffold notes** under it.
- **Building a scaffold or consensus by hand cancels what was queued for the sample.** It locks the sample, so a queued GenBank search and a queued **Redo join in pipeline** are cancelled, and the message says so.
- **The lock message counts only contigs still waiting for annotation.** Contigs that are already annotated do not run again and are no longer counted.
- **The pipeline waits longer for a busy project database.** A save now waits up to 60 seconds before it fails. Before, most saves waited 5 seconds. Existing projects keep the 5 seconds for part of the saves, because that limit is in the project's own `.config`; `MitoPilot::backwards_compatibility(executor = "<your executor>", update_config = TRUE)` writes a new `.config` with the new limit. It keeps the project's settings and saves the old file as a backup; copy over any changes you made by hand. The app now waits too: when the pipeline is saving at the moment you save something in the app, the app waits up to 10 seconds; before, it failed at once with "database is locked".
- **Join notes are written in plain sentences, and pipeline joins now keep theirs.** A joined sample's **Scaffold notes** read, one line each: the contigs in join order (for example "Joined 3 contigs in this order: 1 (reversed), 2, 3."), any contig left out and why, what happened between each pair of contigs (an overlap and how well it matched, a gap and its estimated size, or an end-to-end join, plus any bases where the contigs differed), the circle closing, and the gaps in the scaffold. A contig that adds no new sequence is named on its own line and not counted in the first line. Before, a pipeline join stored no note at all, so the Assemble table tag now reads "scaffold of 3 contigs" for those samples too, and the run report shows the note's first line. Notes for samples left unjoined start with "Not joined:", say "contigs" and "GenBank reference", and end with what to check; failed and missing-input join notes are reworded the same way. A scaffold built by hand in the assembly details window now writes its full note to **Scaffold notes** as well, and only "[Assembly edited: Joined 3 contigs into a scaffold.]" to **Notes**; deleting the scaffold clears both, and rebuilding replaces them. A scaffold built by hand keeps MitoPilot's own reasons for the contigs it had left out (for example, no match to the GenBank reference), as long as you leave them out too. The warning about Ns or ambiguity codes in a hand-built scaffold still appears whenever the scaffold has a gap. The join panel's messages, plot labels, and buttons' help use the same words. Notes already stored, including full notes of earlier hand-built joins in **Notes**, keep their old wording.
- **Fix: user-assembly samples no longer stay "In progress" when BLAST is turned off.** With BLAST off, nothing finished these samples after the run; they now end at Success (unless every contig is shorter than the minimum assembly length), as in projects MitoPilot assembles itself.
- **Assembly notes are clearer.** The Assemble table now says "Assembly is in 3 contigs.", "Assembly is in 3 contigs; only 1 is long enough to keep.", or "Assembler found 2 alternative versions of the genome (paths). Review and keep one." (with ", some in several contigs" when a path is in several contigs), in place of "Output contains disconnected contigs" and "Unable to resolve single assembly from reads". Samples already in a project keep their old notes.
- **Ignoring contigs or deleting a scaffold no longer marks a sample Failed.** A sample keeps its state when you ignore some of its contigs, ignore all but one, include them again, or delete a scaffold. Failed now means that nothing usable was assembled (no contigs, or every contig shorter than the minimum assembly length), that the sample went over your **Max assembly paths** or **Max contigs** limit, or that a pipeline step failed for it, for example the BLAST search crashed. A scaffold join redo that finds no assembly output on disk now also leaves the state as it was and says why in Scaffold notes. Projects made with an earlier version may have samples that were set to Failed this way; select them and use **State** in the Assemble toolbar to set them back to Success.
- **Failed annotations are now marked Failed with a note instead of staying Ready to run.** When a contig's annotation, curation, or validation does not finish, Annotate shows it as Failed with the step it stopped at, and the run report lists it. Set it back to Ready to run to try again. A Failed contig with no annotation result has no Details or output folder button in the Annotate table.
- **Multi-method samples can be annotated before you pick a result.** Lock a multi-method sample in Assemble without picking, and every method's contig goes through annotation and curation. Annotate shows the sample as one row with a **Compare and pick** button. The window adds annotation columns (PCGs, tRNAs, rRNAs, Missing, Extra, Internal stops, Warnings), gene lanes in both viewers (with a **Genes** switch), and an **Annotations side by side** section that lists each gene per method and, for PCGs and rRNAs, aligns the methods' sequences. Here **Recommended** weighs, in order: circular if expected, right length, fewest missing genes, fewest internal stops, then repeats, coverage, and error. The length, repeat, and difference checks are run again after annotation, on the annotated contigs. When a method gave several contigs, several paths, or no result, first choose which methods to keep (see the next item). A sample must be picked before its details window, locking in Annotate, or export; until then export skips it. **Undo the pick** brings back every result with its annotation.
- **Choose which methods' results go to annotation.** The Assemble **Compare and pick** window has a **Keep for annotation** tick box per method; tick two or more and press **Keep ticked methods for annotation**. Methods that gave one contig start ticked; a method that gave several contigs, several paths, or no result cannot be kept. A sample where every method gave one contig locks as before, with no choice needed; any other sample needs a saved choice before it can be locked. Methods left out are not annotated and do not appear in Annotate: they are not counted in the sample's row, not shown in its compare window, viewers, or side-by-side table, and cannot be picked there. To use one, unlock the sample in Assemble and change the choice.
- **A multi-method result with several contigs or paths can be fixed so it can be kept.** Each method in the Assemble **Compare and pick** window has a **Details** button that opens that method's result on its own. There you can ignore contigs or settle on one path; a method left with one contig can then be kept for annotation. Joining contigs is not available there yet. Such an edit clears the sample's saved keep choice, so choose again, and the comparisons involving that method show again after the next run.

- **Hydra: assembly and preprocessing jobs now ask for the medium queues.** They request `mThC.q`, or `mThM.q` for high memory, instead of landing in the short queues, where large assemblies were stopped at the 7 hour CPU limit. Existing projects keep their own `.config`; add `-q mThM.q` / `-q mThC.q` to the two `clusterOptions` lines there.
- **Run reports: a cluster job that ends cleanly but leaves no results, and reports no error, is now labelled as a likely scheduler time-limit stop.** Any other task that ends this way is listed as "the tool ended without writing its results".
- **Run reports show the R error of a failed task.** When a step that runs in R fails, the last error column now gives R's own error message instead of "Execution halted". A failed GenBank reference download step is listed with its sample's ID, and the number of samples no longer includes ones for which a queued GenBank search was only cleared or refused.

- **MitoFinder: second, more sensitive search when no mitogenome is found.** For groups far from every reference (copepods, many annelids), MitoFinder could assemble the mitogenome and still report "no mitochondrial contig". MitoPilot now looks again with a sensitive search, keeps only contigs matching at least 3 different mitochondrial genes, and lets MitoFinder finish them. Rescued samples carry the assembly note "[mitofinder] Found by sensitive search (MitoFinder's default search found no mitochondrial contig)". Samples that already worked are unchanged. Needs a container image built from this version.

- **Hydra: large container images no longer run out of memory while being built.** A job submitted from the app on Hydra now builds the Singularity image itself, with its memory capped at 8 GB, before Nextflow starts. Before, a large image could fail with "Failed to pull singularity image" ("Out of memory (cache_alloc)" in the Nextflow log). Projects with a saved submission script keep that script; delete it to get the new step.

- **Multi-method results now come with quality checks and a recommended pick.** During the run, each result of a multi-method sample is checked against its closest GenBank reference: its length compared with the reference's, repeated blocks in the sequence, how even the read coverage is, and the read error rate. Each result is also aligned to that reference. The **Compare and pick** window shows these checks as columns (with a small read depth plot), marks one result as Recommended and lists it first, and explains any concerns in plain notes, such as "32% shorter than closest GenBank reference", or "1.2 kb repeat block". The **Alignment to GenBank reference** section shows the results aligned to the reference, with their read depth and repeated blocks drawn along them. Each result is also aligned to its other GenBank references from the search, and a **GenBank reference** list in that section switches the alignment shown. An **Expected topology** switch (circular or linear) changes which result is recommended; it is saved per multi-method option set. The recommendation is only a hint: you still pick with **Select this method**. When GenBank marks the closest reference as partial, its length is only used to flag results that are much shorter than it. The progress window shows two new steps, `auto_checks` and `write_auto_checks`. The container image must be rebuilt for the checks to run; with an older image the run still finishes, and the window shows "checks not available".

- **Multi-method results are compared with each other.** The **Compare and pick** window has a new **Compare results with each other** section: every result is lined up on the first row, so base pair differences, small gaps, and large gaps show up in one zoomable view, down to the bases, with a list of the differences under it (click one to zoom to it). Results that start at a different position or run on the other strand are lined up automatically. Each result can be hidden, switched to another path, or shown without some of its contigs. A **Compared with other results** column sums up the differences in the table. Samples run before this change show a line asking to run them again; the rerun reuses the assemblies. The container image must be rebuilt for the comparison to run.
- **Compare and pick: picks can be undone, and all results are shown against the GenBank reference.** **Change assembly method** in a picked sample's details window brings back all multi-method results without rerunning the workflow. **Alignment to GenBank reference** now shows every result on one reference with its genes, with its own results picker, and read depth is drawn under each row in both comparison views.

- **New assembler: MitoZ.** [MitoZ](https://github.com/linzhi2013/MitoZ) has its own tab in the Assembly options window and in `new_project(assembler = "MitoZ", mitoz_clade = ...)`. It assembles all reads with MEGAHIT and needs no reference database, so it is another option to try for samples that GetOrganelle and MitoFinder both fail on. You must pick your animal group from MitoZ's list (Chordata, Arthropoda, Echinodermata, Annelida-segmented-worms, Bryozoa, Mollusca, Nematoda, Nemertea-ribbon-worms, or Porifera-sponges); it is never filled in for you, and an options set without one cannot be saved or run. Other groups, such as cnidarians, ctenophores, and flatworms, are not supported, and a wrong group makes MitoZ discard the real mitogenome. MitoZ is slow on real genome skims (an hour or more per sample). If its quick search finds nothing, MitoPilot retries with `--slow_search` automatically. Results continue through coverage, BLAST, annotation, and curation like any other assembler. See [choosing an assembly method](https://nmnh-oceandna.github.io/MitoPilot/articles/Assembly-Methods.html#mitoz). MitoZ is GPLv3; please cite Meng et al. (2019) *Nucleic Acids Research* 47(11):e63, <https://doi.org/10.1093/nar/gkz173>.

- **New: multi-method assembly.** For samples where you are not sure which assembler suits your data, a multi-method set runs two or more of GetOrganelle, MitoFinder, and MitoZ on the same reads and lets you keep one result. The Assembly options window is reworked around this: it has one tab per method (GetOrganelle, MitoFinder, MitoZ, and MapToRef), each with a **Use** switch, its own parameter set picker, and its own **Edit** box, and a status of On, Needs attention, or Off. There is no assembler dropdown any more. With one method on, Save assigns that method's set to the samples. With two or more on, the **Multi-method set name** box at the top comes into use; pick or name the multi-method set, and its Min assembly length applies to every result. MapToRef cannot be part of a multi-method set; turning it on turns the other methods off. New and edited sets are saved together in one step, and changing the methods of a multi-method set that other samples use asks first. Each method keeps its own set names, so `fast` can be both a GetOrganelle and a MitoZ set. The Assemble table and the window's messages show each set with its method in front (`GetOrganelle-default`, `MitoZ-fast`, `Multi-fish_trio`); new sets are stored, and get output folders, under that name, while sets in existing projects keep their names and folders and need no update. Each multi-method sample runs every chosen set at the same time in one run, and every result gets read depth and a GenBank search. The Assemble table then shows "Multi: n results, pick one" and a **Compare and pick** button; the window lists each result's contigs, lengths, topology, mean depth, closest GenBank reference, and notes, and **Select this method** keeps one result and removes the others from the sample's records. Before a pick, a sample can be locked and annotated only by keeping several methods' results for annotation (see the entries above). **Change assembly method** in the details window brings the other results back; for samples picked in an earlier version it reruns the sample as multi-method (quick with resume on; if it still shows "In progress", run the update again) and loses edits made to the earlier pick; saving a picked sample's options with one method on makes it an ordinary sample on that set. Editing a set that is part of a multi-method set also sends its samples back to Ready to run. Saving the Assembly options window with nothing changed no longer sets samples to run again. Costs: every set runs on every multi-method sample (time and disk), there is no scaffold joining before a pick, file names on disk carry a path number that shows the set's place in the multi-method set (for example `_assembly_201.fasta`), while screens and exports show the plain path number, and depth for multi-method results comes from all trimmed reads, so GetOrganelle depth differs from an ordinary GetOrganelle run. See [choosing an assembly method](https://nmnh-oceandna.github.io/MitoPilot/articles/Assembly-Methods.html#multi-method-sets).

- **Fix: read depth could go missing after a rerun.** Depth is now written only after the sample's assembly records are saved. Before, a rerun whose steps came from the Nextflow cache could leave depth empty for some samples, ordinary ones included, and so could any run of a project that starts from your own assemblies.

- **Fix: samples could stay "In progress" after a rerun.** A rerun whose steps all came from the Nextflow cache sometimes finished with samples still shown as in progress, and they needed another rerun to clear. Each sample's assembly record is now saved before its GenBank search starts, so the final state is always written last. The progress window shows this as a new `record_assembly` step. Reruns could also stop with "database is locked"; reference gene tables are now saved in one go, and the pipeline waits longer for the database (see above).

- **After updating, assembly steps run once more.** The first time you resume a rerun of existing samples after this update, their assembly steps run again instead of coming from the Nextflow cache. The results are the same.

- **Container image is larger.** Adding MitoZ and its offline taxonomy database grows the image from about 14.2 GB to about 19.6 GB. Images built before this change have no MitoZ; a MitoZ sample run in one fails with "MitoZ is not installed in this image/environment". The native install adds MitoZ as an optional tool (skipped with `--no-optional`).

- **Docs: reducing read depth.** The [Difficult Assemblies](https://nmnh-oceandna.github.io/MitoPilot/articles/Difficult-Assemblies.html) page has a new section on GetOrganelle's built-in 500x read subsampling, and on lowering it to fix samples that assemble into a NUMT or extra contigs.

# MitoPilot 1.6.1

Released 2026-12-08. Container: `macguigand/mitopilot:1.6.1`

- **Alignment panel: more reference sequences, and a similarity filter.** Curation decides gene boundaries from references scoring within 1% of the best match, so the Alignment panel often showed a single reference, or only the sample itself when a custom database included it. Curation now also saves the most similar references beyond that 1% for display, up to the "Max BLAST hits" curation option (10 by default). These extra references are shown in the panel only; automatic curation and validation warnings are unchanged. A new "Min similarity %" box in the panel hides references below a chosen similarity (empty shows all). Existing annotations get the extra references when curation is re-run. The rarely used Local BLAST checkbox in the panel is hidden for now.

- **Shift-click row selection is much faster.** Selecting a range of samples with shift-click in the Assemble, Annotate, and Export tables no longer freezes the app for several seconds on large projects.

- **Liftover: clearer messages when a gene cannot be lifted over.** Clicking the greyed-out Liftover button now says why it is unavailable (control region, split gene, or locked assembly). When no acceptable placement is found, a message reports the best match's identity and gap percentages; the empty Liftover window no longer opens.

- **Fix: the Annotate workflow failed when a reference database was a folder instead of a `.tar.gz` file.** A custom reference database supplied as a plain folder stopped the run at the `prepare_ref_db` step with "cp: ... are the same file". Folder databases now work again. No container rebuild is needed for this fix.

- **`custom_curation_db()` is more forgiving and gives clearer errors.** A relative `path` (such as `"."`) no longer fails with "cannot open file", and the function no longer changes your working directory. `path_to_makeblastdb` can be the program or the folder that holds it. A failed `makeblastdb` or download now stops with a message; before, a failed `makeblastdb` left a database that silently ignored your sequences. A CSV with a missing column, a missing FASTA file, or a gene name that is not in the base database is reported up front, and extra CSV columns are allowed. Nucleotide sequences are rejected, a trailing `*` is removed, and a failed build leaves no half-made folder behind. Gene names follow the base database, so `atp0`, `forf`, `horf`, and `orf314` are accepted and `atp9` is not.

- **Curation options: the custom database path is checked more closely.** A database with a missing BLAST index is refused when you save the options, not partway through a run, and a relative or `~` path is saved as a full path.

# MitoPilot 1.6.0

Released 2026-11-18. Container: `macguigand/mitopilot:1.6.0`

- **Fix: moving a gene end onto a valid start or stop codon now clears its partial flag.** In the Annotate details alignment editor, a 5' or 3' partial flag set by curation stayed on after the end was moved to a valid codon (or trimmed with poly-A stop), and had to be cleared by hand. The flag, the 5'/3' button, and the table badge now clear on the move. Moving an end onto a codon that is not valid for the gene (possible with "single codon" on) now sets the flag as well. Ends on the edge of a linear contig, and genes that start out of frame, keep their flag. Nudging an rRNA boundary no longer flags that end partial on every move; like curation, the editor now flags an rRNA end only when it sits on the edge of a linear contig (the 5'/3' buttons still flag it by hand). The feature table row now shows the new position, length, and partial badge after every move.

- **Fix: tick marks in the table filter dropdowns showed as empty squares on some servers.** In the Lock, State, and other filter dropdowns, the tick beside each selected choice used a font that did not load in some setups (seen with RStudio Server). The ticks now use the same icon font as the rest of the app.

- **User annotations: GFF files with no `ID` or `Parent` attributes import correctly.** Files such as Geneious exports, where features carry only a `Name`, had every feature named after the first row in the file. Each feature now keeps its own name. Recreate affected projects with `force = TRUE`. `vignette("Your-Own-Annotations")` gains an "Accepted gene names" table.

- **Export: FASTA headers are kept to one line and checked against GenBank format.** Line breaks and tabs in a header template or a metadata value are now turned into spaces, and stray spacing inside and between `[modifier=value]` blocks is tidied, both in the header box and in the exported files. Before, a line break in the template went into the FASTA and split the header. The header status line also reports new problems: unmatched or empty square brackets and brackets inside a metadata value (blocking), and a header that does not start with `{seqid}`, record names over 25 characters or with characters NCBI does not allow, modifier names NCBI does not list or has retired (such as `country`), title text placed before the last modifier, and non-ASCII characters (warnings). `{seqid}` at the start of a header is now locked in the header box, since the record name must match the feature table; a saved template that starts with anything else has its first word replaced by `{seqid}` when loaded.

- **Curation: badly truncated genes are now extended.** A protein-coding gene called far too short (for example from an internal start codon) scored below the hit threshold only because most of it was missing, so curation skipped it and left it flagged "low reference similarity", even with an identical reference. Curation now attempts the fix when the part that is present matches a reference and the reference extends past one end, and keeps the result only if the gene then clears the hit threshold. The "extending start" note is also no longer lost when a later step adjusts the same gene.

- **Setup: user assemblies are checked for non-DNA characters.** `new_project_userAsmb()` and the other user-assembly setup functions now stop with a clear message when an assembly FASTA contains anything other than DNA bases and ambiguity codes (stray text, gap dashes, line numbers), naming the file and the characters. Before, such a file passed setup and the Assemble workflow, then failed in the Annotate workflow with "object 'type' not found".

- **Shorter "Container version does not match" popup.** The startup warning was too tall for a standard screen. Same information, less text.

- **Fix: gene boundaries could not be edited from the Export outlier review.** Assemblies in Export are always locked, and the annotation details window treated them as read-only even when opened from the outlier review, so start/stop edits did nothing. The flagged gene can be edited there again; the assembly stays locked. Linearize, Rotate, Trim unannotated ends, Restore assembly, and the Partial flag stay off for a locked assembly in the review. Locked assemblies opened from the Annotate table are still read-only.

- **Fix: Assemble workflow crashed on scheduler executors after scaffold joining.** With the SLURM, PBS, LSF, SGE, AWS Batch, and NOAA_SEDNA executors, the run stopped with "Unknown method invocation `multiply` on ConfigObject type" at the step that saves scaffold mappings. The same error could stop the reference database and curation-saving steps of the Annotate workflow. These steps now set their own CPU and memory (1 CPU, 4 GB), and the config templates fall back to the same values for any step without per-sample options. Projects created before this version get the fix from the package update alone; no config change is needed.

- **Fix: "Also use ARAGORN for tRNA prediction" found nothing.** ARAGORN ran with options that search for tmRNA only, and its results were read in the wrong layout, so it never added a tRNA. The default options are now `-mtx` (metazoan mitochondrial tRNAs, low-scoring hits left out) and the results are read correctly. Existing parameter sets keep their saved ARAGORN options: change them to `-mtx` in the Annotation options to get the fix.

- **Curation rules: CGA start codon for COX1.** The Diptera, Malacostraca, Thecostraca, and Pycnogonida rulesets now accept CGA as a start codon for COX1 only. It is annotated as the COX1 start in a minority of RefSeq mitogenomes in these groups.

- **Annotate details: flag buttons.** The header of the annotation details window now shows each flag (ID verified, Reviewed, Problematic, Partial) once, as a button that is filled when the flag is set and flips it on click. The separate status pills and "Mark"/"Clear" buttons are gone.

- **Shorter help text behind "?" icons.** Across the options windows, the details windows, and Export Data, long explanations under fields now sit behind a "?" beside the label, as short bullet lists; click the icon to read them. One-line notes and anything that warns about a consequence stay visible. Where a field already had a "?" for a tool's own help, the short note is at the top of that panel. The Annotations window no longer repeats the lock explanation under its buttons, and the ORF finder checkbox is now just "Run ORF finder step".

- **Annotate details.** A gene the annotator missed can be copied from the reference. Click a gene on the reference track of the synteny viewer, then the **Liftover** button: the gene is mapped onto the open assembly and every good placement is listed with its position, strand, identity, gaps, and overlaps. Only placements of at least 85% identity and at most 5% gaps can be added (adjustable, never below 80% or above 10%). Below the list, the selected placement is shown aligned to the reference gene (as protein for a protein-coding gene with a valid start codon, with a warning for internal stop codons) and in a synteny view where every placement and the reference gene are outlined. The chosen placement is curated on its own, validated together with the assembly's other annotations (so it gets overlap and duplicate warnings, and any neighbor it newly clashes with gets the matching warning), and added with the tool `<accession>_liftover`; a large overlap or an existing gene of the same name asks first. tRNAs are curated in the app; protein-coding genes and rRNAs go through a short Nextflow run on this computer using the project's container or no-container setup, so they get the same reference hits and codon repairs as a pipeline run. That run can be cancelled, and if it fails the gene can still be added with a "curation skipped" warning. Control regions and split genes cannot be lifted over.

- **Curation uses one bundled reference database, with a checkbox for a custom one.** The curation options no longer have "reference folder" and "reference database" dropdowns. Curation uses the bundled `Metazoa_RefSeq235` database unless you tick "Use custom curation database" and enter the path to your database folder. `Metazoa_RefSeq89`, `Metazoa_RefSeq231`, and `Chordata` are no longer offered for curation (the first and last are still used for MITOS2 annotation). Existing projects set to one of those are moved to `Metazoa_RefSeq235` when the project is updated; re-run curation to apply, and expect small differences from earlier curation. `custom_curation_db()` now always builds on `Metazoa_RefSeq235`.

- **Fix: no reference sequences in the Alignment view when curating with `Metazoa_RefSeq89` or `Chordata`.** These older databases could not be searched together with a sample's own BLAST references, so every gene was saved with no reference hits and gene boundaries were left uncurated. Curation now also stops with an error if a reference search fails, instead of saving empty results.

- **Annotate details: Rotate.** A new "Rotate" button next to "Linearize" rotates a circular assembly so it starts on a feature you pick from a list. Picking a feature on the minus strand also reverse-complements the assembly, after a warning, so the chosen feature always starts at position 1 reading forward. Annotations, coverage, the sequence and synteny views, and exports all follow, and "Restore assembly" undoes it.

- **Fix: circular assemblies stay on their start gene after curation.** When curation moved the start of the start gene (for example, extending it to an earlier start codon), the gene ended up spanning the origin and the assembly no longer began on it. The assembly is now rotated again at the end of curation so the start gene begins at position 1.

- **Export: a group export writes only locked assemblies.** An assembly that was put in an export group and later unlocked or ignored used to be written anyway, without appearing in the Export table. It is now left out, and the Export Data window lists each assembly left out and why. Only assemblies that were written are marked as exported. Exporting by sample ID from R (`export_files(IDs = )`) is unchanged.

- **Curation rulesets are now versioned.** Each clade ruleset carries its own version (all start at v1.0), separate from the package version, and changes only when that clade's settings change. The version shows in the Ruleset Browser, in the ruleset picker of the curation options, and is saved with the project. The curation options also say when a project's saved rules differ from the package ruleset or when a newer version is available; editing and saving the options moves the project to the newer version.

- **Fix: `custom_assembly_db()` MitoFinder database rejected at project setup.** The database file could start with a blank line, and the project checks then reported "not a GenBank flat file (no LOCUS line)". The file is now written without blank lines, and the check accepts databases built by earlier versions.

- **Run Reports: output of failed tasks and failed samples.** Under each report, tables now list the run's failed tasks and failed samples. Click a row to read the full command output (for a failed sample, the output of the last step it reached), with buttons to copy the output or the work directory path. The output is saved with the report when it is written, so it stays readable after the work directory is cleaned up. Older reports get their tables the first time they are opened, as far as their work directories still exist.
- **Assemble: one killed sample no longer stops the run.** A sample whose assembly is killed by the scheduler (over its time or memory limit) more times than `maxRetries` allows is now skipped and listed under failed tasks, instead of aborting the run and leaving the other samples stuck "In progress".
- **Run reports name out-of-memory and out-of-disk crashes.** When a failed task's exit status says nothing specific, the report now checks the task's own log for memory and disk-space errors (for example a GetOrganelle `MemoryError`) before falling back to "the tool stopped with an error".
- **New projects no longer open an RStudio project by default.** `Rproj` now defaults to `FALSE` in `new_project()`, `new_project_userAsmb()`, `new_project_userAnnot()`, and the three `new_test_project*()` functions. Pass `Rproj = TRUE` to get the old behavior.
- **GFF3 export: poly-A stop codons.** A CDS whose stop codon is completed by the poly-A tail now carries `transl_except` in the exported GFF3, matching the feature table (minus-strand positions are written as `complement(low..high)`). Notes and `transl_except` values are percent-encoded, so a CDS with two notes no longer breaks the attribute column.
- **Annotate details.** The synteny viewer now lines up sample and reference by the first shared gene, in both directions. A circular BLAST reference is rotated to the first annotated gene of the sample unit instead of always to the `start_gene` option, so a linear user-supplied contig that starts at, say, cox1 lines up with its reference. Against a linear reference, a circular sample's alignment copy is rotated to the reference's first gene instead; the saved sequence and every coordinate stay at `start_gene`, each reference gets its own rotation, and a note under the viewer says where the drawn sample starts. When the shared gene sits on the opposite strand, the rotation puts it at the far end so the viewer's strand flip brings it back to the start. Existing alignments are kept; rerun the pipeline, or open a sample with a missing alignment, to recompute. Adds a `sample_rotation` column to the project database (migrated automatically).
- **Toolbar buttons.** Update, State, and Lock in the Annotate toolbar now respond to the first click after the same button was used in Assemble (the two toolbars share button ids, and the browser dropped a click whose count matched the one already sent).
- **User annotations: original track.** In the Annotate details window, the Sequence and BLAST Reference Synteny viewers show your imported annotation as a muted track above the curated one, with your own gene names. Features whose coordinates or strand curation changed, that curation dropped, or whose name was unmapped get an amber outline; hover for the reason and the file coordinates. The track follows Linearize and Trim edits (a feature cut by a trim is clipped and marked). Toggle it with the "Original" checkbox. New projects store each original contig in a `user_contigs` table; projects created on this branch before the change show a note instead of the track.
- **User annotations.** New project type `new_project_userAnnot()`: bring one assembled contig (one FASTA sequence per sample) and one annotation per sample, as GFF3 (`.gff`, `.gff3`), BED (`.bed`), or a GenBank 5-column feature table (`.tbl`, including MitoPilot's own export); reads are optional (`no_raw_data = TRUE`). MitoPilot guesses canonical gene names, and the app opens an "Imported gene names" window on launch (reopen it with the "Gene names" button) showing every raw name with its mapping. Pipeline runs are blocked until you Confirm; control-region names (D-loop, control region, OH) import as the D-loop feature, and unmapped names (for example ORFs) are dropped with a count. Until you confirm, the header shows a notice with a Review button and Update is blocked; the review table has status chips (All, Unmapped, Edited, Auto), a search box, per-column filters, and an expandable panel per name listing the samples and features that carry it. `MutS`/`mutS` now normalises to `msh1`, both in gene-name guessing and when parsing reference records, for every project type. Partial ends, `codon_start`, pseudogenes, ribosomal slippage and introns (as JOIN groups), notes, and anticodons are carried over; everything else is kept in the project database. Circularization, mitogenome finding, and scaffold joining are not available for this type, and coverage trimming and start-gene rotation are off by default. `new_test_project_userAnnot()` creates a seven-sample demo built from RefSeq records, including names that fail guessing on purpose and one sample with five genes left out for the tools to find. A "Run annotation tools" switch in the Annotate options (off by default) also runs the annotation tools and adds only the features your annotation lacks, never replacing or trimming yours; a "Found by MitoPilot" column in the Annotate table counts them per sample. See `vignette("Your-Own-Annotations")`.
- **Curation sets partial flags (all project types).** Curation now sets or clears each feature's 5' and 3' partial flags from the edge of a linear contig or from PCG start/stop codon evidence, overriding manual flags. When it changes a flag it adds a note such as `5' partial set by curation`. Because export already reads these flags, re-curated existing projects may now gain `<`/`>` markers and "end not determined"/"stop codon not determined" notes on CDS, rRNA, and tRNA features in the feature table.
- **JOIN groups in curation and validation (all project types).** Multi-segment CDS made in the Annotate window are now treated as one gene: no boundary edits on the segments, one BLAST of the spliced protein shared by all segments, and one count in the summary. Samples that already have joins may see `PCGCount` and structure change on their next run.
- **Annotations table.** New nullable `annotations.codon_start` column, added automatically to older projects when they are opened; the `.tbl` export writes `codon_start 2` or `3` for frame-offset partial CDS. Annotate has a new input, so the first `-resume` after upgrading re-runs unlocked annotate units. `annotate()` now stops with a clear error when every annotation tool is off and no imported annotation exists.
- **Browser support.** Opening the app in Safari now shows a warning on every launch that Safari has known display and interaction issues and suggests Chrome or Firefox.
- **Annotate.** The Export Group column now updates after groups are assigned without reloading the app; the Exported column shows only the status and date, and can be resized.
- **Export Data.** The "Available metadata" panel no longer lists GEOME_BCID, GBIF_ID, or BioSample under "Your mapfile columns" when no sample has a value for them.
- **Annotate details.** The rRNA nucleotide edit controls match the codon controls (labelled +/- buttons per end, a bases-per-click box for each end), the alignment stays scrolled to the 3' end after a 3' edit instead of jumping back to the start, and a boundary can no longer be extended past the contig or around a circular unit onto itself.
- **Details windows.** A locked sample or assembly can be unlocked from the Assemble and Annotate details windows with a new Unlock button (left of Close), behind the same warning the table shows. Shift+L locks or unlocks from there when hotkeys are on.
- **Keyboard shortcuts.** A "Hotkeys" switch at the bottom right of the window turns on keyboard shortcuts (off by default, remembered by the browser); press `?` for the list that applies to the window you are in. Arrow keys walk table rows, Space selects, Enter opens details; in the Annotate details window arrows move between annotations, Shift+Left/Right between samples, letters toggle panels and flags, and `,` `.` `<` `>` nudge a gene boundary by one codon or base in edit mode.
- **Annotate details.** Partial gene ends are dashed in the synteny viewer as in the Sequence viewer, for sample and reference genes alike; reference partial flags come from the GenBank record (new `partial_start`/`partial_stop` columns, filled for references fetched from now on) and show in the gene tooltip.
- **Annotate details.** The reference picker, "Set ... as best reference" button, and poor-reference flag sit on one line; the synteny section lines up with the Sequence panel; the nucleotide boundaries readout in the alignment editor is a single line.
- **Annotate details.** The BLAST Reference Synteny plot is now an interactive viewer: drag or scroll to pan, scroll or pinch to zoom from the whole alignment down to individual bases, with mismatches and gaps coloured. The separate click-to-zoom panel and window-size box are gone, and the viewer takes less space.
- **Annotate details.** The "single codon" box in the alignment editor no longer stays silently in effect after the window is reopened or you move to another sample; it starts unticked and behaves that way.
- **Annotate details.** The reference alignment no longer spills past the edge of the window after the browser window is resized; it redraws to fit.
- **Sequence viewer.** Coverage and error-rate bars no longer show vertical stripes when the browser is zoomed. The Sequence panel no longer opens itself when a gene is selected.
- **Annotate details.** The annotation table opens about twice as tall and can be dragged taller or shorter from its bottom edge.

# MitoPilot 1.5.10

Released 2026-10-20. Container: `macguigand/mitopilot:1.5.10`

- **Large projects load faster.** Opening the app, the Metadata picker, and saving it no longer stall on projects with hundreds of samples that carry GEOME, GBIF, or NCBI metadata. Field summaries, metadata columns, and specimen status were recomputed per sample with repeated table scans; they now use one pass each (app start on 550 samples with GBIF records: ~21s to ~5s).
- **Run reports.** A submitted job that the scheduler killed (out of time or memory, or cancelled) is now reported as "Killed / ended without finishing" once the scheduler no longer lists it, instead of staying at "Running / no finish recorded".
- **Hydra.** Loading the package now puts `~/bin` and Java on PATH even when `qsub` is already visible, so Nextflow is found in sessions that start with the scheduler but not the user's bin directory.
- **GitHub org.** The repository now lives at https://github.com/NMNH-OceanDNA/MitoPilot. Install with `BiocManager::install("NMNH-OceanDNA/MitoPilot")`; the old `Smithsonian/MitoPilot` address still redirects.

# MitoPilot 1.5.9

Released 2026-10-07. Container: `macguigand/mitopilot:1.5.9`

## Breaking changes

- **NCBI names.** The NCBI setup arguments are now `mapping_ncbi` and `fetch_ncbi` (were `mapping_biosample` and `fetch_biosample`), since they take SRA accessions as well as BioSamples. `fetch_biosample()` is now `fetch_ncbi()`, and its `biosamples` argument is now `ncbi_ids`. The mapping-file column still defaults to `BioSample`, and existing projects need no changes.

## New Features

- **Run reports.** After every Assemble or Annotate run, MitoPilot writes a plain-language report: the result, task counts, failed tasks with a likely cause (for example, out of memory), and samples that failed with their notes. This works for runs started in the app and for runs submitted to a cluster or run in the background from a saved script. A "New run reports available" message appears when new reports are ready, and the **Run Reports** button (next to **Work Dirs**) lists every run for the active panel. Click a run to read its report, copy it, or open its folder. Runs still in progress show live task progress read from the Nextflow log. While open, the window checks every 15 seconds for new runs and for runs that have finished; the run list fits its runs and scrolls past 10.
- **Tidier run files.** Each run's submission script, scheduler log, Nextflow log, and report now share one name and live under a hidden `.runs/` folder in the project, instead of loose files in the project folder. Older projects keep working; their existing logs stay where they are.
- **Test projects come with sample metadata.** `new_test_project()` and `new_test_project_userAsmb()` now fetch each sample's NCBI metadata from its SRA run and follow links to GBIF and GEOME.
- **One window for metadata fields.** The **Metadata** button now picks both which metadata fields show as table columns (**Show**) and which can be used at export (**Export**), replacing the separate **Set Export Metadata** button. **Tick both together** sets both with one click, header boxes tick every row in view, **GenBank-ready** and **Ticked only** narrow the list, sample counts show gaps, and a click copies a field's template text. **Choose fields** in Export Data opens the same window filtered to that source.
- **Copy sequence in the sequence viewers.** The Annotate sequence viewer and the MapToRef coverage viewer have a **Copy sequence** button that copies the bases currently in view as FASTA, at any zoom level. In MapToRef, the reference and consensus are copied as two records.
- **NMNH user switch in Export Data.** Adds the `[specimen_voucher=]` and `[voucherURI=]` modifiers NMNH requires on GenBank submissions, fills them per sample from your mapping file, GBIF, NCBI, or GEOME, checks the voucher codes and EZIDs (a tissue EZID is replaced with its parent specimen), and reports samples that are missing or wrong. Fix them in the report or with a CSV upload. See `vignette("Specimen-Metadata")`.
- **Sample metadata from the voucher report.** Click a sample ID in the NMNH voucher report to open its metadata, then return to the report. The metadata window now has a copy button on every value and **Export CSV** to save all of a sample's metadata.
- **Non-NMNH samples and chosen fields in the voucher report.** Tick **Not NMNH** for samples that are not NMNH specimens: their voucher and URI are used as found, without NMNH checks, and they stay in the report so you can untick them. For any sample, pick the mapping-file column or metadata field its `specimen_voucher` or `voucherURI` comes from (**Choose fields** adds more).
- **NMNH user is remembered per project.** Export Data opens with the switch as you last left it. The voucher report's field lists are sorted and offer **None** to leave a modifier out.
- **Hydra setup runs automatically.** On the NMNH Hydra cluster, `library(MitoPilot)` and opening the app with `MitoPilot::MitoPilot()` run `hydra_setup()` when the job scheduler is not yet on `PATH`, so you no longer need to call it yourself.
- **Empty source modifiers are left out of FASTA headers.** When a sample has no value for a `[modifier={field}]` in the header template, that modifier is dropped from its header instead of being written empty or as `NA`.
- **Redesigned Export Data window.** Header templates and the available metadata sit side by side, each column scrolling on its own (stacked, with metadata in a bottom drawer, on narrow screens). Fields missing for some samples are underlined, and a live preview shows a real header example. 
- **Header checks catch more problems.** Export warns when a header uses the same source modifier twice (NCBI accepts each once) and names header columns that are empty for some samples. Checks now look only at the chosen export group.
- **BioSample and BioProject in FASTA headers.** The NCBI BioSample and BioProject fields now insert `[BioSample=]` and `[BioProject=]` source modifiers. New `ncbi_biosample_sra` and `ncbi_bioproject_sra` fields hold the values from the SRA record when a sample was linked through an SRA accession.

## Changes

- **Linking to GBIF by voucher now follows Darwin Core standards.** When a GEOME or NCBI record has no Smithsonian EZID, MitoPilot searches GBIF for the specimen voucher in every field that can hold one (`specimen_voucher`, `genbankSpecimenVoucher`, `materialSampleID`, `voucherCatalogNumber`, `otherCatalogNumbers`, `bio_material`, or a bare catalog number with the institution code). It reads triplets, doublets, `urn:catalog:` prefixes, and `USNM 419933`-style spacing, no longer rejects the only match over a differing collection code, and skips GBIF occurrences copied from GenBank or BOLD.
- `geome_specimen_voucher` uses `genbankSpecimenVoucher` when GEOME has it, and `gbif_specimen_voucher` drops a catalog number's leading repeat of the institution code.
- In the metadata viewer's **Compare** tab, coordinates that match only within the 0.01 degree tolerance now show the status **agree (rounding)** instead of plain "agree". The values shown are always the original stored values.
- The export's `sample_info.csv` has a new `ref_accession` column holding just the GenBank reference accession (blank when the reference was flagged as poor). It replaces the `ref_comparison` column and its "compared sample ... to GenBank accession ..." sentence.

## Bug Fixes

- NCBI metadata fetches ignored the project's `ncbi_api_key` and the `NCBI_API_KEY` environment variable, reading only `ENTREZ_KEY`, so they ran at the slower keyless rate. They now use the same key as BLAST and reference fetches.
- Opening the app on a project with no extra mapping-file columns and no fetched GEOME, GBIF, or NCBI metadata (for example a fresh test project) failed with "replacement has 1 row, data has 0".

**Note**
Run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html) on older projects to move the `container` line in `.config` to `macguigand/mitopilot:1.5.9`. Scripts that call `fetch_biosample()` or pass `mapping_biosample` or `fetch_biosample` need the new names.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.5.8...1.5.9

# MitoPilot 1.5.8

Released 2026-09-29. Container: `macguigand/mitopilot:1.5.8`

## New Features

- **NCBI BioSample metadata.** Samples can now be linked to an NCBI BioSample, directly or through an SRA accession (SRR, ERR, DRR, SRX, or SRS), with `mapping_biosample` at setup, `fetch_biosample()`, or the new NCBI tab in the sample metadata viewer. MitoPilot stores every BioSample attribute plus the linked BioProjects, adds NCBI to the Compare tab and the export conflict warning, and offers GenBank-ready `ncbi_*` fields at export. See [Sample metadata](https://nmnh-oceandna.github.io/MitoPilot/articles/Specimen-Metadata.html).
- **Follow links between GEOME, GBIF, and NCBI.** With `link_sources = TRUE` at setup (or **Follow links between databases** in the sample metadata viewer), each fetched record is read for IDs of the other databases, and missing ones are added and fetched: BioSample to GEOME tissue and Smithsonian voucher, GEOME to BioSample and voucher, GBIF to BioSample. Other museums' vouchers are matched to GBIF by catalog number, and only linked when exactly one specimen of the right species is found. Your own IDs are never replaced, and every linked ID shows where it came from.
- **Remove fetched metadata.** **Remove fetched data...** in the sample metadata viewer, or `remove_metadata()`, deletes fetched GEOME, GBIF, or NCBI records for one sample or all. Mapping-file columns and the IDs you supplied are always kept.
- **Curation ruleset browser tweaks.** Each clade now shows a representative image from Wikipedia, credited to its author and license with links to the Wikimedia Commons file

## Bug Fixes

- **Assemblies keep their N gaps after annotation.** Bases with no read coverage, mostly the runs of N that map-to-reference assembly produces where no reads map, were dropped from the saved sequence when annotation finished. Gene coordinates stayed on the full sequence, so every feature after the first dropped run of Ns had incorrect annotation coordinates. The coverage table now has one row per base (depth 0 over gaps), the saved sequence comes from the curated assembly the annotations were built on, and annotation stops with an error instead of saving a sequence that does not match its coverage. Coverage files from earlier versions are completed automatically when annotation runs, so Assemble does not need to be re-run. Re-run annotation on affected samples and re-export them.

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.5.7...1.5.8

# MitoPilot 1.5.7

Released 2026-09-25. Container: `macguigand/mitopilot:1.5.7`

## New Features

### Sample metadata from GEOME and GBIF

- **Link samples to GEOME and GBIF records.** Add a column of GEOME BCIDs or GBIF occurrence IDs to the mapping file and name it with `mapping_geome` or `mapping_gbif` in `new_project()`, `new_project_userAsmb()`, `add_samples()`, or `update_sample_metadata()`. Records are fetched at setup, or later with `fetch_geome()` and `fetch_gbif()`. Smithsonian NMNH records can be linked by their EZID (an `ark:/65665/...` identifier or a `collections.nmnh.si.edu` link) in place of a gbifID. See the new article [Sample metadata: GEOME and GBIF](https://nmnh-oceandna.github.io/MitoPilot/articles/Specimen-Metadata.html).
- **Metadata column.** The Assemble, Annotate, and Export tables have a Metadata column with a GEOME or GBIF logo per linked source and a flag when sources disagree. Click it to open the sample metadata viewer: GEOME and GBIF tabs to view, add, or refresh records, and a Compare tab that checks your mapping file, GEOME, and GBIF against each other (coordinates, dates, country, voucher, taxon, and more). MitoPilot flags disagreements but never merges values. `set_metadata_columns()` or **Mapfile columns...** in the Compare tab picks which mapping-file columns are compared.
- **Show any metadata field as a table column.** A new **Metadata** button next to each table's Columns picker lists every field with data: your extra mapping-file columns, then GEOME and GBIF fields, searchable and with sample counts and examples. Ticked fields appear as columns in all three tables, with source logos in their headers, resizable widths, and an optional three-line text wrap. Mapping-file fields are shown by default; GEOME and GBIF fields are off. The choice is saved in the project, and the Metadata entry in the Columns picker hides them all at once.
- **Metadata in exported files.** **Set Export Metadata** in the Export toolbar picks which GEOME and GBIF fields can be used in header templates, including GenBank-ready `lat_lon`, `collection_date`, `geo_loc_name`, and `specimen_voucher`. Export warns when a template uses an item the sources disagree on.
- **Export Data window.** Usable columns are listed under **Available columns** (collapsed by default), grouped by type in one box (Basics, Your mapfile columns, GEOME, GBIF, Reference, Assembly and annotation), and insert at the cursor. A column turns orange when it is empty for some records in the chosen export group; hover it for the count. The summary of what will be written now sits at the top, the gene export options sit next to the headers, and each header's validity check sits just above its box. **Choose fields** returns to Export Data with everything as you left it.

### Tables and app

- **# Paths and # Scaffolds report ignored contigs**, for example "1 (2 ignored)", and sort on the kept count. Counts are read from the assembled contigs, so they no longer go stale. A joined scaffold assembly counts its fragments as ignored scaffolds; a multi-path consensus counts its source paths as ignored paths.
- **All BLAST Hits** sits next to Top BLAST Hit and belongs to the BLAST column group. The All BLAST Hits, Output, and Details buttons are icons only, with tooltips.
- The Columns picker groups the time stamp and note columns as **Notes**. In Export, the Exported column stays pinned beside Export Group.
- Pinned column groups on either side of every table have a soft edge shadow where content scrolls under them.
- **Row lock and state icons are clickable** in the Assemble and Annotate tables. Clicking a row's lock toggles that row's lock; clicking its state icon opens Set state for that row alone. Neither changes the current selection; the toolbar buttons still handle several rows at once.
- The Assemble and Annotate details windows have a **Lock** button that locks the sample and keeps the window open, now read-only.
- **Repeat confirmations can be skipped.** Unlocking, editing options beyond the selection, and marking a circular assembly as partial now offer "Don't ask again this session".
- Export rows are deselected after assigning an export group, and a "hold tight" message shows while the PCG outlier review is being prepared.

## Changes

- **Feature tables always use the SeqID.** The `.tbl` Feature header now always carries the record's SeqID; a `GenBankAccession` mapping-file column is no longer used there.

## Bug Fixes

- **Ignored contigs stay visible in user-assembly projects.** In the Assemble table, an ignored contig's length disappeared from Raw Length instead of being marked in red as in reads-based projects.
- **Circular user assemblies no longer gain a base.** In a no-reads user-assembly project, a circular assembly that already started at the start gene came out of annotation one base longer, with base 1 copied onto the end. The stored sequence, its length, and every export carried the extra base. Reads-based projects could hit the same bug when an assembly happened to start exactly at the start gene. Re-run annotation on affected samples to correct them.
- **The app launches from RStudio Server.** 1.5.6 stopped with `cannot coerce type 'closure' to vector of type 'character'` when `MitoPilot()` was run inside RStudio, which sets its own browser handler.

**Note**
Existing projects work as they are: the app creates the new sample metadata tables and columns the first time it opens a project. [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html) adds them too and moves the `container` line in `.config` to `macguigand/mitopilot:1.5.7`.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.5.6...1.5.7

# MitoPilot 1.5.6

Released 2026-09-23. Container: `macguigand/mitopilot:1.5.6`

## New Features

- **Install without containers.** `inst/native/install_mitopilot_native.sh` builds every pipeline tool into a user-owned install directory with micromamba, mamba, conda, or pixi, and `generate_config(container_engine = "none", native_prefix = ...)` writes a config whose tasks use it. `native_setup()` and `native_check()` wire up and verify an R session. Works for a single user or as a shared install by a cluster administrator. See the new article *Installing without containers*.
- The app opens a browser from a conda-built R, which has no browser setting, by falling back to `xdg-open`.

## Bug Fixes

- **`export_files()` summary CSV covers every exported unit.** The per-sample `sample_info` CSV was built from the Export tab's locked view, so a direct call that exported samples never locked in Annotate wrote the files but a header-only CSV. The summary now describes exactly the units written.
- **Mapping-file metadata is back in the Export table.** The 1.5.5 redesign hid every column it did not declare, which dropped the user's own mapping-file columns from the Export table. They now render as a **Metadata** column group, shown by default and toggled together from the Columns picker.

**Note**
Projects created with 1.5.5 need no migration; run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html) or edit the `container` line in `.config` to `macguigand/mitopilot:1.5.6`. Native-install configs are kept as they are by `backwards_compatibility()`.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.5.5...1.5.6

# MitoPilot 1.5.5

Released 2026-09-16. Container: `macguigand/mitopilot:1.5.5`

## New Features

This release adds a third assembler, **MapToRef**, a **redesigned app interface**, and a **sequence viewer** in the annotation window.

### Map-to-reference assembly

- **MapToRef** maps your reads to a reference mitogenome you supply and builds a consensus from the read pileup. The reference only places reads; every base in the result comes from your reads. The consensus is re-used as the reference and mapping repeats until the sequence stops changing.
- **One reference per sample.** Add a `Reference` column to the mapping file (a file path, a URL, or an NCBI accession, which is downloaded for you), set references later with `set_maptoref_refs()`, or click a sample's **MapToRef Ref** cell in the Assemble table. A FASTA reference also needs a `Reference_topology`. References are checked when they are set, and every problem is reported at once.
- **Choice of mapper.** bowtie2 (default), bwa-mem, or bwa-aln for short or damaged reads such as ancient DNA. The first pass against your reference uses relaxed settings so a distant reference still recruits reads.
- Uncovered sites are called `N` and mixed sites get IUPAC codes. A circular reference is only published as circular when reads span the junction; otherwise the assembly is linear and a note says so. A note also warns when the reference looks too divergent for the sample.
- The assembly details window opens a **sequence viewer on the reference**: read depth with uncovered positions marked, the reference's genes, the reference and consensus with differences outlined, and, zoomed in, the individual reads.
- See the new [Choosing an assembly method](https://nmnh-oceandna.github.io/MitoPilot/articles/Assembly-Methods.html) article for a comparison of GetOrganelle, MitoFinder, and MapToRef.

### Redesigned app interface

- The three modules are **numbered steps** (1 Assemble, 2 Annotate, 3 Export) in a header that names the project and version, with a **Help** link.
- **One vocabulary everywhere.** Pipeline states are On hold, Ready to run, In progress, Success, and Failed, with the same icons in every table and dialog. Lock and State are proper columns. Toolbar buttons are Lock, State, Update, Assign Group, Clear Group, and Export Data; table buttons are Output, Details, and View.
- Every table has the same **filter row** and a "Showing N of N" line; column headers are spelled out (Assembly Length (bp), # PCGs, Ambiguous Bases); topology, state, and review flags are colored pills; long notes wrap instead of clipping; table headers stay put while you scroll.
- Every **options window** uses one form layout with CPUs and Memory first, help beside each field, and a **Save** button that says it re-queues the sample. Options are read-only on locked rows.
- The **annotation details window** puts the review flags and their Mark buttons in the header, has one footer with Lock & Close, and honours the lock. The assembly details window explains what the lock blocks and keeps one primary action per panel.
- **Every action reports back**: locking, state changes, group writes, and exports confirm what they did; destructive actions ask first; errors are explained in plain language.
- Keyboard focus is visible, a skip link and screen-reader landmarks are in place, and motion is reduced when your system asks for it.
- Table downloads are **Download selected rows** and **Download all rows**.

### Sequence viewer in the annotation window

- The annotation details window has a **Sequence** section: read depth and error rate tracks, the annotated genes drawn in lanes, the nucleotides, and the translated amino acids of every protein-coding gene under their codons. Click a gene in the table to jump to it; drag, scroll, or zoom to move around; a circular assembly wraps through its origin. Edits in the window show immediately. It replaces the Coverage Map section.

### Export

- **Internal stop codons are flagged.** The PCG outlier review lists any protein-coding gene whose translation contains a stop codon before its end, the HTML report has an **Internal Stop Codons** section, and MitoPilot warns before writing files that would fail NCBI validation.
- The FASTA header no longer carries the `[note=annotation compared to GenBank accession ...]` field, which GenBank no longer wants. The reference is recorded in the export's `sample_info.csv` instead, in a new `ref_comparison` column.

### Project setup

- **Pre-flight checks.** `new_project()` and `new_project_userAsmb()` check the mapping file, read and assembly files, reference databases, and every parameter before creating anything, and report all problems together.
- The mapping file may be comma-, tab-, or semicolon-delimited; ragged rows, stray quotes, and Excel files are detected and explained. Sample IDs are capped at 40 characters, GenBank's limit for a SeqID.

### Preprocessing

- **Remove duplicate reads** checkbox in the Preprocess options runs fastp with `--dedup`. Off by default; it lowers depth and rarely changes calls.

### Container

- samtools upgraded to 1.24 and bwa 0.7.19 added for MapToRef.

## Bug Fixes

- **Annotate and curate tasks are back in the Work Dirs browser**; they were missing for any sample with more than one assembly.
- **Marking an assembly reviewed, problematic, or partial no longer clears your row selection** in the Annotate table.
- **A joined Path 0 sets the sample to Success** instead of leaving it Failed.
- **Annotate tasks no longer fail on Docker Desktop** with exit 125 when the project has no MitoFinder database.
- **Copying the nucleotide sequence of a minus-strand gene** gives the reverse complement, as it should.
- **Genes joined across scaffolds** are spliced correctly in the outlier review and the HTML report.
- The alignment editor lets you **override the segment-overlap block** when you know the overlap is real.

## Documentation

- Every app screenshot is refreshed for the new interface, and the walkthroughs use the new names for buttons, columns, and states.
- New article: [Choosing an assembly method](https://nmnh-oceandna.github.io/MitoPilot/articles/Assembly-Methods.html).
- The [Your Own Project](https://nmnh-oceandna.github.io/MitoPilot/articles/Your-Own-Project.html) arguments are grouped by topic, and the MapToRef reference columns are documented with the mapping file.

**Note**
Projects created with an earlier release should be updated with [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html), which adds the MapToRef columns; the app refuses to open an un-migrated project and tells you so. Pass `update_config = FALSE` to leave your `.config` alone, then change its `container` line to `macguigand/mitopilot:1.5.5` by hand. `Reference` is now a reserved mapping-file column; rename it if you used it for something else. The package has new R dependencies (`read.gb`, `Rsamtools`, `IRanges`), so reinstall rather than update in place.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.5.4...1.5.5

# MitoPilot 1.5.4

Released 2026-08-31. Container: `macguigand/mitopilot:1.5.4`

## New Features

This release is about **user-supplied assemblies**. MitoPilot can now take a whole draft genome rather than a finished mitogenome, find the mitochondrial contig(s) in it, and circularize them if evidence is present.

### Finding the mitogenome in a whole assembly

- Point MitoPilot at a FASTA holding a whole assembly, thousands or millions of contigs, and it will **locate the mitochondrial contigs before anything else runs**. Off by default; enable with `new_project_userAsmb(find_mitogenome = TRUE)`. You must also supply a MitoFinder database for your clade.
- Contigs are screened against a bundled metazoan mitogenome database, the best candidates are confirmed by annotating them, and only confirmed contigs continue through the pipeline. A sample with no confirmed mitochondrial contig is flagged and stops there; the rest of the batch carries on.
- **Nuclear insertions (NUMTs) are filtered out** by requiring the match to cover a large fraction of the contig.
- A sample carrying **more than one species' mitogenome** can return each mitogenome it finds, so you can review them and decide which to drop.
- A new **Mito Search** column reports the outcome, and the evidence behind each contig it kept or dropped.
- The search is built for large inputs: a full genome assembly of 1.4 million contigs reduces to its single mitochondrial contig in under four minutes.

### Circularizing user-supplied assemblies

- Assemblers often report a circular mitogenome as a linear contig whose end repeats its start. MitoPilot can now **trim that redundant overlap and circularize the sequence** during the Assemble module. Off by default; enable with `new_project_userAsmb(attempt_circularization = TRUE)`.
- When raw reads are available, **reads must span the new junction** before the assembly is called circular, so a repeat is not mistaken for a real circle.
- Circularization is attempted for each contig when a sample has multiple mitochondrial contigs.
- A new **Circularization** column reports the outcome. Clicking it shows the overlap alignment alongside the read depth across the seam.

### Scaffold joining for user-supplied assemblies

- A fragmented single-path assembly can now be **ordered against its BLAST reference into one joined sequence**, the same step the regular pipeline already had. Off by default; enable with `new_project_userAsmb(join_scaffolds = TRUE)`.
- Samples whose contigs match **different** reference mitogenomes are left separate for review, so a contaminated sample is never spliced together.
- A new **Scaffold Join Notes** column reports what the join did, or why it was refused.
- **Redo join in pipeline**, a button in a sample's assembly details window, queues a fresh join for the next pipeline update. It becomes **Cancel queued pipeline join** while one is waiting, and says why if a sample cannot be queued.
- Both the column and the button appear in every project, not just user-assembly ones.

### Fragmented assemblies are annotated contig by contig

- A user assembly split across several contigs could not be locked for annotation until you ignored all but one contig, and only that contig was ever annotated. **Every contig is now its own annotation unit** and is annotated, curated, and exported like any other sequence.

### Ambiguous bases are counted and shown

- The Assemble table of a user-assembly project has a new **Ambig. Bases** column, right after the assembly length, counting the bases that are not A, C, G, or T. It is filled in for samples with a single active contig; a sample with several contigs shows the count per contig in the assembly details window instead.
- The annotation alignment viewer warns when the gene on screen contains ambiguous bases, for protein-coding genes and rRNAs alike. The count updates as you nudge the gene ends with the +/- buttons.

### Topology is now optional

- The `Topology` column in the mapping file is **optional**. Leave it out, or leave a cell blank, and a single-contig assembly is treated as linear. An earlier release refused to build the project without the column.
- It applies only to single-contig assemblies. An assembly holding more than one contig is recorded as **`multi`** and whatever you declared is ignored; declaring such a sample `circular` prints a warning. Each contig then carries its own topology, which stays `unknown` unless circularization is switched on, and an `unknown` contig is handled as linear.
- The same rules apply to samples you add to an existing project.

### Test project for user assemblies

- **`new_test_project_userAsmb()`** builds a ready-to-run project from nine user-supplied assemblies cut from real data, with examples of linear, circular, not-yet-circularized, and multi-contig assemblies.

### Default MitoFinder reference database

- New projects now assemble against a **ten-species fish mitogenome sampler** rather than a single zebrafish record. This applies to every new project, regular and user-assembly alike. Existing projects keep the database they were created with. Pass `mitofinder_db` to use a database for your own clade.

## Bug Fixes

- **A gene containing ambiguous bases no longer kills the sample or the app.** A protein-coding gene holding bases that are not A, C, G, or T was refused outright by translation, so curation died partway through with an unreadable error, and clicking the +/- START or STOP codon buttons in the annotation editor hung the app behind a spinner that never cleared. Ambiguous bases arrive both from the `N` spacers MitoPilot inserts when joining scaffolds and from consensus assemblies called against a reference, which carry IUPAC codes at uncertain sites. Those codons are now translated to an amino acid where only one is possible and to `X` otherwise, and the gene is flagged with an `ambiguous bases in CDS` warning for review.
- **An error while editing codons no longer freezes the annotation window.** Anything that went wrong while walking the START or STOP codon left the "Updating alignment, hold tight..." overlay on screen forever and no other sample would open. The overlay now clears and the problem is reported.
- **The Assemble table reports the lengths of the contigs that are actually active.** The length and scaffold counts were a snapshot taken before any join, so a joined sample kept describing the fragments it replaced, and ignoring or restoring a contig afterwards changed nothing. They are now refreshed whenever a join, an edit, or an ignore toggle changes what is active, and equal-length fragments are listed individually rather than collapsed into one value that looks like a total.
- **Gaps in a joined assembly are declared on export.** Every run of `N`s that MitoPilot inserted when joining fragments is written as a `gap` feature carrying its estimated length, however short the run. Runs of `N`s that arrived with your own sequence are left alone, since they may be ambiguous base calls rather than gaps. Any coding feature containing unknown bases carries a note saying how many.
- **A junction that cannot be sized is no longer padded.** MitoPilot used to insert a fixed 100 `N`s where the reference could not estimate a gap. NCBI expects the number of `N`s to be the estimated length, so such a sample is now left fragmented with a note; its contigs can be submitted as several sequences under one BioSample. This applies to regular projects too, so a sample that joined under an earlier release may now be left in pieces, with the reason given in the **Scaffold Join Notes** column. If you joined a fragmented assembly under an earlier release, redo the join before exporting: MitoPilot cannot recognize the old fixed padding and will not declare those gaps.
- **A contig with no read coverage no longer stops annotation.** Every base of an uncovered contig looked masked, so coverage trimming cut the contig down to 50 bp and annotation then failed with an unreadable error that ended the run. Such contigs are now kept whole and carry a `no read coverage: trim skipped` note.
- **A contig with no genes no longer stops the run.** MITOS2 writes an empty result file for a contig it finds nothing on, and reading that file failed. Now that every contig is annotated on its own, a contig with no genes is normal and simply returns no annotations.
- **The combined export files are written by R rather than shell commands.** `cat` and `cp` are not available everywhere and broke on paths containing a space, so a submission group's combined FASTA and feature table could go missing with no error.
- **The redo scaffold join button is no longer blocked on every sample.** The check for a recorded BLAST reference was looking the sample up by an ID it never read, so it found nothing and reported that no sample had a reference.
- **Export reads each record's own topology** rather than applying one value across a mixed unit.
- **The Annotate update dialog counts sequences, not samples**, which is what it has always queued.

## Documentation

- User-assembly material now has its **own article**, covering the mitogenome search, circularization, and scaffold joining, with the FAQ and reference index updated to match.

**Note**
Projects created with an earlier release should be updated with [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). Give it your executor, for example `backwards_compatibility(executor = "slurm")`. It adds the new database fields and rebuilds your project `.config` from that executor's template, so re-apply any hand edits afterwards. The rebuild matters on a cluster: the new mitogenome-search and circularization steps have their own memory and scheduler settings, and a `.config` written by an earlier release does not have them. A project pinned to a custom container image is left alone by the update; run `backwards_compatibility()` first, then edit the `container` line in the project `.config` by hand. The new Assemble steps will not run until you do.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.5.3...1.5.4

# MitoPilot 1.5.3

Released 2026-08-21. Container: `macguigand/mitopilot:1.5.3`

## Bug Fixes

### Origin-spanning features on circular assemblies

A feature that runs across the origin of a circular assembly is stored with its start position after its end position. Nothing downstream expected that, so a single wrapping feature could stop a project outright.

- **Curation no longer crashes on a wrapping feature.** Every boundary adjustment handed those coordinates straight to a sequence-extraction call that refuses a start after an end, so the whole curation step exited with an error and the run stopped. Sequence extraction and length are now wrap-aware, and extension or trimming may cross the origin on a circular contig. Linear assemblies behave exactly as before.
- **Export writes a wrapping feature as two intervals** in the submission table. A single line spanning the origin does not mean "wraps" to table2asn, it means "minus strand", so the feature was being submitted backwards. Also fixed in export: the 3' end of a `transl_except`, minus-strand exon coordinates in the GFF, and a crash in the PCG outlier review when an exon wrapped.
- **Validation checks are circular-aware.** Overlap, containment, and length tests measured a wrapping feature as if it ran the long way around the genome, so genuine overlaps went unreported and non-overlapping features were flagged.
- **The control region keeps its extension when a neighbour wraps.** An origin-adjacent OH call is now bounded by the wrapping feature rather than by the contig edge. Three test samples were finishing with a stunted control region and a spurious "below minimum length" warning.
- **The annotation editor handles wrapping throughout**: nudging boundaries, copy FASTA, rRNA alignment, the boundary viewer, the zoom track, the linearize guard, and merge / un-merge.
- **Rotating an assembly now warns** when the requested start gene is not present, and when the new origin would cut through a feature.
- **MITOS2 annotations use the right contig length.** On a multi-contig unit the first contig's length was applied to every contig, which mis-placed wrap calculations on all the others.

### Database writes

- **Scaffold mappings could be wiped.** The delete and insert halves of a scaffold-mapping update were sent as two independent database operators with no guaranteed ordering, so the delete could land last and leave the table empty. Both now run inside a single transaction from the pipeline driver.

### HPC

- **NOAA SEDNA memory now scales with the retry attempt**, matching every other cluster profile. A retry was re-requesting the same memory that had just failed, so a step that ran out of memory would fail again identically.

### Container builds

- **A stale package archive can no longer be shipped in the image.** The Dockerfile picks up the package archive by name order, so a leftover build of an older version won out over the new one and the container quietly shipped the wrong MitoPilot. All three deploy scripts now clear old archives first.

## Documentation

- The website has been rewritten and reorganized: **Get Started is now a full tutorial** built around the bundled test project, the README is a landing page with installation moved to its own article, and the curation documentation is clade-neutral with the ruleset chosen in the app rather than hand-written.
- The article on handling difficult assemblies replaces the old multiple-assemblies page, the reference index is grouped by topic, screenshots are regenerated for the current app, and a citation file is included with the package.
- A maintainer guide for building the container was added, and the legacy GenBank download script was retired.

## Internal

- `run_app()` is no longer exported. `MitoPilot()` is the documented way to start the app and passes everything through, so nothing changes for users.
- The documentation build is capped at 20 minutes so a stalled runner fails fast instead of hanging for over an hour.

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.5.2...1.5.3

# MitoPilot 1.5.2

Released 2026-08-14. Container: `macguigand/mitopilot:1.5.2`

## New Features

### Local BLAST database

- MitoPilot now finds each sample's closest reference mitogenome by searching a **local BLAST database packaged in the container**, rather than querying NCBI over the network. The database holds **all annotated metazoan mitogenomes in GenBank** (134,560 sequences).
- The search takes **1-2 seconds per sample** instead of minutes, needs no internet connection and no NCBI API key, and is **reproducible**: a remote search returns whatever GenBank held that day, so the same project could pick a different reference on a re-run.
- Verified against saved remote results: accession, percent identity, and query coverage are **identical** for every sample in the test project.
- Annotations for the winning reference are still fetched from NCBI, so an internet connection is still required for that step.

### New BLAST options

- **Remote BLAST** searches NCBI over the network instead of the bundled database, for reaching sequences the local database does not contain.
- **Fall back to remote BLAST when no local hit** (on by default) retries a sample against NCBI when the local search finds nothing, which covers lineages with no mitogenome in the database. Turn it off for strictly offline, reproducible runs.
- **Restrict search to taxon IDs** limits the search to one or more numeric NCBI taxon IDs (for example `7711` for Chordata). The same restriction is applied if the remote fallback runs.
- The **Entrez query** field now applies only to remote searches and is shown only when Remote BLAST is ticked. Existing projects that set a custom Entrez query are switched to Remote BLAST when the project is upgraded, so they keep behaving as before.

### Version and database provenance

- The BLAST options window shows **when the bundled database was built** and how many sequences it holds, so it is clear which reference set produced a project's assignments. The build date is also recorded alongside each sample's results.
- Opening a project whose container version does not match the installed MitoPilot now shows a **warning** naming both versions. It does not block the app: the project still works, it simply runs the pipeline code baked into the older image.

### Scaffold-join editor

- The base-pair alignment zoom now opens windows up to **1000 bp**, up from the previous cap. This is the widest window that renders on every display.
- **Row labels stay in a fixed panel** in the base-pair zoom, so it remains clear which scaffold each row belongs to while the alignment scrolls sideways.
- **Build joined assembly** now shows a progress spinner while Path 0 is being built, instead of appearing to hang.

## Bug Fixes

### BLAST results

- **BLAST hits could be silently lost.** The assembly record and the BLAST result were written to the project database by two independent processes with no guaranteed ordering, so a hit could be overwritten moments after it was stored. The sample then showed a reference in the Assemble panel but a blank one in Annotate, with nothing reporting a problem. Observed on one sample of fourteen in a single run.
- **A path with no BLAST hit is now scored as one.** A missing hit was treated as missing information and simply left out of an assembly path's score, so a path that matched nothing was never penalized and could outrank a path with a genuine, if distant, match. For the same reason the "possible NUMT/contaminant" flag never fired for those paths, which is exactly where it is most useful.
- **Automatic scaffold joining is no longer cancelled by a no-hit scaffold.** A scaffold that matched nothing was counted as a second, disagreeing reference, so MitoPilot held back the join and left the sample fragmented without explanation.

### Annotation editing

- **The synteny plot no longer mis-registers after editing an assembly.** Linearize left the cached reference alignment untouched, so the plot was silently shifted by the rotation offset, and Trim deleted the alignment with nothing rebuilding it. Both operations now repair the cached alignment exactly, and an alignment that cannot be repaired is recomputed on demand when the window opens.
- **The Trim control re-measures after annotation edits.** Deleting, restoring, merging, or adjusting the boundaries of an annotation now updates the unannotated flanks shown in the Trim control and its confirmation dialog, which previously kept reporting the pre-edit measurement.
- **The PCG outlier review no longer shows the pre-edit alignment** after returning through Back to Review. The review now decides for itself what changed by comparing against the project database, and recomputes only the genes that actually moved.
- Mouse-wheel scrolling is no longer translated into horizontal scrolling on the coverage map and synteny views.

### App

- **Fixed a crash when opening annotation options.** Ignoring every scaffold of a sample and then un-ignoring one left that sample with no parameter sets assigned, showing "undefined" for the annotate, curate, and ORF sets; clicking one closed the app. Affected samples are repaired automatically.

### HPC

- **Fixed the reference fetch step being killed by scheduler memory limits.** On nodes with many cores, R reserved several GB of address space before doing any work, which schedulers that cap address space (such as SGE on Hydra) treated as an overrun, killing the task before it made a single request. Raising the memory request did not help, because the reservation grows with the node's core count. All R pipeline steps are now capped to a single compute thread.
- The NMNH Hydra profile now uses a fixed memory reservation for its annotation steps rather than one that scaled with the retry attempt.

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database (including the new `assembly_backup` table) and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.5.1...1.5.2

# MitoPilot 1.5.1

Released 2026-07-29. Container: `macguigand/mitopilot:1.5.1`

## New Features

### Trim unannotated assembly ends

- New **Trim unannotated ends** control in the annotate-details window cuts a linear assembly back to its outermost annotated feature. Export already performed this cut in memory for linear units; doing it in the app makes it **visible, undoable, and applied to everything the app shows** rather than only to what is submitted. Because the boundary is a feature boundary, no feature is ever dropped or truncated, so feature counts, spans, and gene order are unchanged.
- New **Restore assembly** control undoes every in-app assembly edit for a unit, returning the sequence, feature model, coverage track, and annotate-stage files to the pipeline's own output. **Linearize** is now covered by the same undo.
- Snapshots are stored in a new **`assembly_backup`** table; a row exists only while a unit carries an un-restored edit.
- Guarded throughout: circular assemblies must be linearized first, the coverage track must line up with the assembly or the trim is refused rather than desynchronizing them, user-supplied multi-contig units are refused outright, and soft-deleted annotations stay tombstoned at position zero. Any edit drops the unit's cached `blast_ref_alignment`, which WF1 regenerates on the next run, so the synteny view can never silently mis-register against an edited sequence.


### Stale assembly-output detection

- ASSEMBLE publishes to `out/<ID>/assemble/<assemble_opts>/`, so the option-set name doubles as a directory name and every downstream stage rebuilds that path. Reassigning a sample to a different parameter set **after** it has assembled left the published output under the old name, and nothing noticed: WF2 annotate / curate / ORF, the coverage viewer, and the output-folder button all pointed somewhere that was never created, so runs either failed obscurely or completed with **no reference hits at all**.
- MitoPilot now detects this and reports it at three points: **on app startup** (a warning, keeping the app open, since the fix requires the app), **at lock time** (the affected samples are held back, the rest are locked, and both remedies are spelled out), and **when the parameter set is reassigned**. The check mirrors the WF2 gate exactly and tests for the per-path assembly FASTA, not merely the directory, so an empty publish directory does not silence it.
- `ANNOTATE` additionally logs a warning naming the parameter-set directories that *do* exist for the sample. The unit is still emitted either way, so `annotate()` fails as loudly as it always has.
- Coverage-details reads and writes are checked **before** anything is written, so a missing output can no longer leave a half-written Path 0 behind. The check reports but never creates: a directory holding only the Path 0 files would look complete while the raw path assemblies stayed orphaned.

### Scaffold-join editor: live verification views

- The mapping plot and base-pair zoom now read a **live layout** that overlays your current reverse-complement and include choices, so manual edits are reflected immediately without re-running the reference mapping.
- **Exclusion reasons are surfaced** ("low reference coverage", "unmapped", "subsumed by scaffold N") in the editor, the mapping plot, and the join note, so it is clear why a scaffold was left out of Path 0.
- **Sparse placements are hatched** in the mapping plot. A bar spans the union extent of a scaffold's alignment blocks, so a sparse placement was previously drawn solid over reference it does not actually cover, which is what made the base-pair zoom look like it disagreed with the overview.
- Scaffolds that are included but have no reference placement are now called out ("appended with N gap") instead of being absent from the plot entirely, and empty zoom rows say *why* they are empty rather than reading as missing data.
- Switching the reference recomputes the layout and snaps back to the last good accession if the recompute fails, so the dropdown can never disagree with the layout the build step actually uses.

## Bug Fixes

### Scaffold placement and joining

- **Origin-wrap and repeat blocks no longer balloon a scaffold's placement.** A scaffold's alignment blocks are reduced to a single colinear chain before the reference extent is taken, so a block on the far side of the origin can no longer stretch the extent across the whole reference and manufacture a genome-scale negative gap at the next junction. Query coverage is still scored over all blocks, so a genuinely rearranged scaffold is not dropped.
- **The sparseness test is now relative to the sample's own scaffolds** rather than an absolute match-density floor. Match density falls with reference divergence, so the old fixed threshold was cleared by everything against a conspecific reference and by nothing against an ~83%-identity one, switching the guard off exactly where fragmented assemblies need it most.
- **Contained scaffolds are excluded from Path 0** instead of forcing a large negative gap that trimmed real bases out of the container. Guarded so a scaffold still carrying substantial unaligned sequence is never discarded, and a scaffold that is itself excluded cannot be cited as another's container.
- **Junction overlaps must now be genuine.** A confirmed overlap has to reach the 3' terminus of the preceding scaffold, have ungapped and near-identical terminal columns, and not be low-complexity. On real data a dragged alignment scored 5/10 at the terminus with 42 indel bases where a true junction scored 100%, so short AT-rich matches were previously confirming junctions that were not there and trimming real bases.
- **Overlap consensus no longer manufactures ambiguity codes.** The coverage-majority consensus pairs the two scaffolds by index, so it now runs only when the overlap is base-alignable (no indels, and the aligned length matches the trim taken). Otherwise the preceding scaffold's bases are kept and the junction note says so, instead of quoting an identity that does not describe what was written.
- **A scaffold fully consumed by overlap trimming is dropped** rather than appended as an empty piece, which previously desynchronized the source-position map. The following junction is re-measured against the scaffold actually present.
- **Origin rotation only happens when a block actually reaches reference position 0.** Extrapolating to the origin from a distant block is wrong across N gaps and non-colinear scaffolds, where the colinear offset is not constant.
- **An unticked Circular box no longer silently emits the origin region twice.** Redundant-end detection always runs; when trimming is not authorized, the join note warns that the duplication is present.
- **Coverage tracks stay in register.** Per-position strings now preserve their position count (empty cells become NA, outlier-mask prefixes are stripped) and are padded or truncated to the sequence length. Numeric mapping columns are also coerced back after SQLite returns them as text, which it does whenever unmapped scaffolds store empty strings.

### Base-pair zoom rendering blank

- The zoom's scaffold sub-region is estimated from a single anchor block, so its error grows with distance from that anchor and with every indel in between; scaffolds that showed a bar in the overview could render blank. The estimate now widens in proportion to the drift, candidate alignments are scored against the reference window and rejected below an identity floor, and a whole-scaffold realignment is tried when the estimate covers less than half the window. A drifted estimate now yields an honest blank instead of confidently wrong bases.

### BLAST reference synteny orientation

- The whole-genome aligner aligns on whichever strand scores higher, so a **sample stored on the opposite strand from its reference came back reverse-complemented**, putting the synteny view in a different frame from the coverage map and the sequence editor: the same sample, with gene order and orientation mirrored between two plots sitting side by side. Alignments are now normalized on load so the **sample is always drawn in its stored orientation** and the **reference** carries the flip, labelled *"shown reverse-complemented"*. Independent of the `ref_based_rc` curation option, which already flips the assembly before alignment.
- **Origin-wrapping features keep their gene label on both arcs.** Labelling only the longer arc left an unidentified arrow at the opposite edge of the linearized layout.

### Path 0 attribution in the join editor

- The joined assembly now inherits its BLAST hit from **the accession the layout was actually built from**, not the raw dropdown value, so a reference whose recompute failed can no longer mislabel Path 0.
- Manual layouts carry their reference coordinates and **recompute junction gaps** rather than blanking them. An all-empty gap vector switched off the overlap probe at *every* junction, turning each one into a blind 100-N spacer with the shared bases duplicated, including junctions the user never touched.
- Per-sample join state is cleared when the window opens, so a stale accession or orientation from a previously viewed sample cannot be stamped onto another sample's Path 0.

### Join-group ids in the annotation editor

- The next join-group id was derived from an unanchored `group=` search over the notes field, and applied a non-vectorized operator to a whole column. A free-text note mentioning `group=` anywhere could steal or inflate the id, and a notes column holding only NULLs raised an error instead of returning the first id. The id is now derived from the anchored `JOIN:` marker, matching the readers used by export and the un-join action.

### Cluster configuration

- **`memory` in `.config` is a plain number of gigabytes, but a bare number is interpreted as *bytes* by Nextflow.** `scaffold_join`, `coverage`, and `coverage_userAsmb` now convert it explicitly and scale the request with the retry attempt, so a scheduler memory kill self-heals on retry instead of failing identically.
- `scaffold_join.clusterOptions` accepts a closure, letting a site configuration grow its own reservation per attempt (schedulers such as SGE take memory from `clusterOptions` rather than the `memory` directive). Plain strings continue to work unchanged.
- Default `scaffold_join` memory raised from 4 GB to 8 GB, and the bundled **NMNH Hydra** configuration from 16 GB to 32 GB with per-attempt scaling.

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database (including the new `assembly_backup` table) and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.5.0...1.5.1

# MitoPilot 1.5.0

Released 2026-07-16. Container: `macguigand/mitopilot:1.5.0`

## New Features

### Annotate multiple paths/scaffolds per sample

- **A single sample can now carry more than one assembly into annotation.** The annotation unit is promoted from `(ID)` to `(ID, path, scaffold)`: a sample may have several **paths** (alternative graph resolutions) and/or several
**scaffolds** (fragments, separate molecules, or a multipartite mitogenome), and each unit is annotated and validated independently.
- **Annotate table shows one row per unit.** New **Path** and **Scaffold** columns auto-hide when every unit is `(1, 1)`, so single-assembly projects look unchanged. All row actions and the per-unit editor are keyed on the full `(ID, path, scaffold)`
unit.
- **Resolving competing paths**: either ignore the extra paths, or build a consensus **Path 0** (`(ID, 0, 0)`) that merges them. **Fragmented scaffolds**: join them into Path 0, or keep genuinely separate molecules apart.
- WF2 now runs per unit. `userAsmb` projects stay single-sequence and validate all contigs of a path together.
- Per-unit export: `{seqid}` is enforced for multi-unit FASTA headers so deflines match the `.tbl`; multi-path samples are blocked from export (competing resolutions of one genome would submit duplicate records).
- New documentation articles: **Multiple Paths and Scaffolds** (how to resolve, join, and export units) and **Troubleshooting** (error messages moved out of the FAQ).

### Performance

- Reference databases (MITOS + curation) are now extracted **once per run** and symlinked into each task instead of copied and re-extracted (~241 MB/task, now a symlink). Safe because the extracted DB is read-only.

## Bug Fixes

- **Fresh-project seeding**: WF1 seeded per-unit `annotate` rows from a `fromQuery` on the just-written `assemblies` table, but `fromQuery` snapshots the DB at session start, so on a fresh project every unit but `(1, 1)` was silently dropped by WF2's
inner join. Now seeded from the in-run channel.
- **Annotation persistence**: `persist_annotations()` re-inserted keyed on `ID` alone, so a save on a multi-unit sample deleted the unit's annotations and never restored them. Now keyed on the full primary key.
- **Migration fan-out**: migrated multi-scaffold projects only received one unit; now every non-ignored scaffold is seeded.
- **userAsmb multi-contig**: ANNOTATE / CURATE / ORF dropped all contigs but the first; now routed per the `params.userAsmb` contract.
- **Export robustness**: export errors now show an alert instead of crashing the session.
- **Curation remote hits**: split into a task-private DB searched alongside the read-only base (all nine `get_top_hits` sites), so the base database is no longer mutated per task.
- **Synteny on consensus**: `compute_blast_ref_alignment` used `baseOnly=TRUE`, which fails on the `N` gap-spacers in Path 0 assemblies; now `baseOnly=FALSE`.

**Warning**
**1.5.0 is a major database rework, not a routine update.** [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html) migrates existing projects **in place and irreversibly**: it re-keys the `annotate` table to `(ID, path, scaffold)`, rebuilds `blast_ref_alignment` (dropping legacy per-path alignment rows, which are recomputed on the next WF2 run), drops `samples.export_group`, and adds `export` and `blast_ref_override` tables. A migrated `.sqlite` **cannot be reopened by an older version of MitoPilot** (downgrade is not supported). The migration backs up your database to `.old_sqlite_dbs/` first, and the app now refuses to open an un-migrated project with an actionable message instead of a raw error. **Back up your projects before upgrading.**

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will migrate the SQL database to the new multi-unit schema and attempt to  update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.12...1.5.0


# MitoPilot 1.4.12

Released 2026-07-14. Container: `macguigand/mitopilot:1.4.12`

## New Features

### Run the user-assembly pipeline without raw reads

- **`new_project_userAsmb()` gains a `no_raw_data` mode** so user-supplied assemblies can be annotated with **no sequencing reads at all**. Read mapping and coverage calculation are skipped, and `RAW_DIR="NA"` is pinned in the project `.config`.
- `coverage()` gains a no-reads branch that **synthesizes a schema-identical `coverageStats.csv` straight from the assembly** (GC computed from the sequence; depth / error left empty), so all downstream WF2 machinery runs unchanged. WF1 branches on `params.noRawData` (derived from `rawDir == 'NA'`) to skip `PREPROCESS` via a new `coverage_userAsmb_noReads` process / workflow, and the assemblies / assemble DB writes are factored into a shared writer.
- In this mode, annotate **coverage trimming is disabled** (`coverage_trim = 0`) and the `R1` / `R2` mapping columns are optional (carried as `NA`).
- The **Assemble table hides the read-derived columns** (**Preprocess Opts.**, **Reads**, **Read Length**) when a project is opened in `no_raw_data` mode, since they carry no data without raw reads.

## Bug Fixes

### scaffold_join workflow stall

- `scaffold_join` now **retries a failed cluster submission before ignoring it**. An ignored SGE / qsub submission failure left the mandatory `mappings` output channel unclosed, hanging all downstream operators and stalling the head process after every task had finished; retrying first prevents transient submission rejections from triggering the stall.

### blast_genbank remote NCBI server errors

- `blastn -remote` can print a server-side error (e.g. an NCBI queue database failure) to stderr while still **exiting `0` with empty output**, which was misclassified as a genuine no-hit. The step now captures stderr and exits `1` to trigger a retry when the output is empty but stderr shows an error signature.

### userAsmb samples table R1/R2

- The `no_raw_data` R1/R2 backfill ran after the samples table was built, so samples lacked `R1` / `R2` and the app's `fetch_export_data()` crashed on open. The backfill now runs **before** the samples / preprocess tables are created, so both carry the columns as `NA`, matching the read-based schema.

### Cluster configuration

- Added a `himem` flag to `scaffold_join` in the bundled **NMNH Hydra** config, whose 16 GB/CPU request exceeds the 8 GB standard-queue threshold.

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.11...1.4.12

# MitoPilot 1.4.11

Released 2026-07-08. Container: `macguigand/mitopilot:1.4.11`

## New Features

### Scyphozoa curation ruleset

- New **`scyphozoa_mito`** ruleset for true jellyfish, drafted from a survey of 39 complete mitogenomes: translation table 4, the 13 standard PCGs, `rrnL`/`rrnS`, only `trnM` + `trnW`, and optional `dpo` / `orf314` terminal ORFs. Registered in the ruleset map and the curation ruleset browser.

### orf314 curation reference & dpo consolidation

- New **`orf314`** protein BLAST reference database built from cnidarian (Medusozoa) GenBank mitogenomes (RefSeq not required) and added to the bundled `Metazoa_RefSeq235` curation database, with provenance recorded in a tarball `MANIFEST.txt`.
- **`dpo` / `polB` / `dnaB` are treated as a single gene** (the medusozoan terminal DNA-polymerase-B ORF; the "replication helicase" label is a misannotation): `polB` and `dnaB` are normalized to `dpo` across annotation, curation, and the reference-DB build, and their reference sequences are merged into `dpo`.

### Reference-based reverse-complement (curation)

- New optional curation step that **reverse-complements a contig to match the orientation of its top BLAST reference**, aligning against the top hit with an ambiguity-aware substitution matrix and propagating the flip to the sequence, annotations, and coverage. Intended for taxa the rRNA / start-gene heuristics cannot orient (e.g. jellyfish with rRNAs on opposite strands). Off by default; toggled in the curation options.

### MITOS2 rRNA / PCG rescue

- New annotation option (**on by default**) that runs MITOS2 a **second pass with tRNA prediction disabled** and merges in any rRNAs / PCGs it uniquely recovers. MITOS2 discards rRNAs whose locus overlaps a predicted tRNA (e.g. a scyphozoan `rrnS` wedged against `nad5`); the tRNA-free pass recovers them (tRNAs still come from the full pass and tRNAscan-SE). The merge is additive, and a checkbox disables it to save runtime.

### Export tracking in the Annotate & Export tabs

- Samples now carry a persistent **`export_time_stamp`**, so you can see at a glance which samples have already been exported. The Annotate and Export tables show an **Exported** date column alongside the sample's **Export Group**, and the Export table **auto-refreshes when an export finishes** so the timestamp populates immediately.
- Both tabs gain an **Exported (yes / no) filter**; on the Export tab, filtered-out rows are pruned from the selection so bulk export only touches visible samples.

### Table filtering & readability

- New **"Updated between" date-range filter** on the Annotate and Assemble tabs, to narrow the table to samples touched in a given window.
- **5'/3' partial badges** now show in the annotation-details feature table **without entering alignment-edit mode**, and refresh live when partiality is toggled with the edit tools.
- The Export table was cleaned up: raw internal columns are hidden and every table header is normalized to readable Title Case (e.g. **Genetic Code**, **BLAST Hit**, **Export Group**, **# PCGs** / **# tRNAs** / **# rRNAs**).

## Bug Fixes

### BLAST reference synteny orientation

- Reference genomes are now **rotated to the start gene only when they are truly circular**. Topology is read from the reference record (`Is_circular`) and stored per reference, so **linear references (e.g. jellyfish mitogenomes) keep their native coordinates** in the whole-genome synteny alignment instead of being spuriously rotated.

### Genetic code

- Opening a project whose `samples.genetic_code` is empty or malformed no longer crashes the app; the value is coerced to a single valid translation-table id (falling back to `2`).

### add_samples

- Newly added samples now inherit **`blast_opts`** and the annotate status flags (`reviewed` / `problematic` / `partial` / `ID_verified`) like `init_db`, so opening the BLAST or annotation options windows for them no longer errors.

### backwards_compatibility

- Migrations add the new `blast_ref_sequences.topology`, `annotate_opts.ref_based_rc` / `rescue_no_trna`, and `samples.export_time_stamp` columns (and their entries in the "nothing to update" guard), so existing projects self-migrate on open.

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.10...1.4.11


# MitoPilot 1.4.10

Released 2026-07-06. Container: `macguigand/mitopilot:1.4.10`

## New Features

### Gene merging & spliced-gene editing

- Reworked gene merging with distinct **span** vs **joined-feature** modes, and join-aware multi-segment editing in the annotate-details window.
- Refined the **spliced-gene editor**: alignment view, junction handling, overlap and nucleotide controls, and a nucleotide junction viewer available for all PCGs.

### Multi-candidate BLAST references

- New schema and workflow for **multiple candidate reference genomes per sample**: the top-N BLAST candidate hits from GenBank are retained, each candidate reference (plus lineage) is fetched, and all are whole-genome-aligned to the sample.
- Candidates are kept **separate per scaffold/path** (never merged across divergent scaffolds), stored in accession-keyed reference tables, with per-sample streaming ref-fetch via a batched fetcher.
- New **"All BLAST Hits"** window shows one ranked candidate list per path/scaffold, and all candidate references are injected into the curation BLAST database to improve auto-curation.
- `max_target_seqs` is now an editable `blast_opts` value in the database.

### Reference genome picker & "Set as reference genome"

- New **synteny reference picker** in the annotate-details window (view-only), plus an explicit **"Set as reference genome"** button that overwrites `assemble.blast_accession` (and metadata) from the chosen candidate.

### Per-ruleset genetic code

- Genetic code now **auto-selects per sample from its curation ruleset** (`curate_opts.target`) instead of one project-wide value, so samples on different rulesets can carry different codes.
- Optional per-ruleset **override** in the curate-options window ("Auto (from ruleset)" or an explicit NCBI translation table); the resolved code flows into the annotate / curate / ORF steps and the annotation-details editor.
- The project-level `genetic_code` was removed from `.config`

### Curation database default

- **`Metazoa_RefSeq235`** is now the default curation reference database (the only bundled DB with rRNA BLAST references), decoupled from the default MITOS2 annotation database, which stays `Chordata`.

## Bug Fixes

### Nextflow progress panel

- The live progress board is now **reconstructed frame-by-frame**: Nextflow reprints the whole board on each redraw and truncates process names unpredictably when task tags are long, which previously piled up stale/garbled rows (and an empty key could clobber a real process). The panel now renders exactly Nextflow's latest board.

### Curation & assembly options UI

- Ruleset **"Target"** dropdown is ordered alphabetically by its displayed label.
- **Free-typing is disabled** on fixed-vocabulary pickers (`target`, `assembler`, `start_gene`) so invalid values cannot be entered or dispatched; a typed `target` previously crashed via `params_<typed>`.
- Fixed a synteny-section crash (NULL passed to `%|NA|%`) that left the BLAST Reference Synteny panel blank, and kept the assembler tool help lines in sync with the assembler selection.

### backwards_compatibility

- New signature `backwards_compatibility(path, executor = NULL, update_config = TRUE)`; the `.config` is regenerated wholesale from the executor template (porting project values and backing up the old config) instead of being patched line by line.
- `genetic_code` is stored as INTEGER (with a legacy TEXT rebuild) so `assemble.nf`'s `intValue()` works; migrations add the new per-scaffold candidate, `blast_accession_auto`, and `curate_opts.genetic_code` columns, guarding the scaffold-candidate seed so migrating an old project without an `assemblies` table no longer crashes.
- The `curate_opts.genetic_code` override is seeded from the project's current code, so migrated projects behave identically (no re-translation on re-run).

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.9...1.4.10

# MitoPilot 1.4.9

Released 2026-06-29. Container: `macguigand/mitopilot:1.4.9`

## New Features

### MitoFinder annotation

- New optional **MitoFinder** annotation tool in WF2, alongside MITOS2, with a new `annotate_mitofinder.R` and supporting Nextflow modules.
- **MITOS2 and tRNAscan-SE are now optional** (both on by default). The MITOS2 checkbox label describes the `--best` flag.
- MitoFinder gene naming normalized: the GFF gene comes from the reference qualifier, with descriptors carried in `Name`.
- Duplicate gene calls sharing the same start are collapsed, and origin-spanning intervals are handled in the overlap helpers.
- Non-standard MitoFinder genes are kept as non-standard PCGs (sanitized fallback name) rather than dropped, inherit the default PCG ruleset via `augment_rules_for_unknown_genes`, are renameable like ORFs in the window, and BLAST against the combined all-gene DB with gene-labeled hits and a non-standard badge.

### rRNA curation editor

- New **rRNA editor** in the annotate-details window, reusing the edit/save framework: a nucleotide-boundary editor with 5'/3' nudge buttons (no codon search). Editing auto-flags the rRNA as partial, partial flag is toggleable per end.
- **Nucleotide alignment view** for the focal rRNA. Alignment against new rRNA database (only available in the Metazoan RefSeq 235 curation database) plus the rRNAs from the best remote BLAST GenBank hit.
- rRNA features in the `.tbl` (group and per-gene) carry the 5'/3' partial markers set in the editor

### General RefSeq curation databases

- New general RefSeq curation-DB builder (`data-raw/build_curation_db.R`) covering PCGs and rRNAs, with non-standard mito gene capture and robust ORIGIN parsing.
- New **`Metazoa_RefSeq235`** curation DB offered in the UI (shipped under `ref_dbs/Mitos2/`), with rRNA availability noted.
- Combined ORF BLAST now works with gene-less curation DBs; the curation-DB header format matches the distributed databases.

### Work Dirs browser

- New **Work Dirs** button in the top control bar opens a popup listing every Nextflow task work directory for a chosen sample, so you can jump straight to a step's scratch dir to troubleshoot a failed process or inspect intermediate files.
- Popup has a searchable sample picker and a table of work dirs: Process | Status | Param set | Modified | Work directory | Copy / Open.
- Source is `.logs/nextflow.log*`, parsed for completed-task records (success **and** failure), so failed processes (never published to the output tree) are captured with **zero pipeline changes** on existing projects.
- Status icons come from the task exit code: green check (success) / red triangle (failed), so a failed attempt and its successful retry both show, distinctly.
- Rerun handling: dedup by path, filter to dirs still on disk, add a Modified timestamp, sort newest-first.
- Pre-selects the sample currently selected in the active table. Environment-aware Open: local OS file browser, RStudio Server Files pane, headless warning + path to copy, missing-dir warning.

### Sample table quality-of-life

- The Assemble, Annotate, and Export sample tables now auto-fit the window height and can be manually resized via a drag handle, replacing the fixed `height = 500`. On window resize the dragged height is cleared so the table re-fits the new window size.
- Added a live **"N selected"** counter beneath each sample table.
- Added an **"All"** option to the page-size dropdowns, re-applied via a MutationObserver after reactable re-renders.
- Add a **Clear Group** button to unassign export groups.

### Annotate details navigation

- **Mousewheel** now scrolls the coverage map, BLAST synteny plot, and MSA alignment horizontally; page scroll is suppressed while hovering these views.
- **Sticky gene-name labels** overlaid on the coverage map, synteny overview, and zoomed synteny plot: each visible annotation keeps its name pinned to the edge of the view while any part of its block is on screen, then hands off to the next gene as blocks scroll past.
- Labels include a directional arrow drawn as a CSS border-triangle, with strand-aware layout (`+` strand: name then right arrow, pinned left; `-` strand: left arrow then name, pinned right). The old in-plot gggenes labels were removed.

### RStudio Server file-open notification

- `open_path()` now shows a brief notification on RStudio Server explaining that the folder opened in the Files pane (bottom-right), since that is not obvious.
- The three "output folder" buttons (assemble, annotate, userAsmb assemble) route through `open_path()`, sharing this behavior plus headless / missing-dir handling, replacing duplicated server-vs-local blocks.

### Multi-scaffold assembly joining

- Scaffold joining reworked with a new `scaffold_join.R` and a dedicated Nextflow workflow, plus a join-quality report.
- Per-scaffold BLAST hits are passed into `scaffold_join` via channel; reference sequences are indexed by name membership rather than atomic `[[`.

## Bug Fixes


### rRNA export gene names

- At request of NCBI GenBank curation team, rRNA gene names are now written as **`rrn12`** (small subunit / s-rRNA / 12S) and **`rrn16`** (large subunit / l-rRNA / 16S) across all export artifacts: main `.tbl` gene qualifier, GFF `Name=`, and per-gene exports (file/directory names, per-gene `.tbl` gene qualifier, FASTA headers). 
- Export-only transformation: internal storage, annotation, curation, and display are unchanged, product fields (`12S/16S ribosomal RNA`) are unchanged, and re-import stays safe because `normalize_rrna()` already maps `rrn12`/`rrn16` back to `rrnS`/`rrnL`.

### User-assembly WF2 crashes from coverage NA/format

- `validate`: `na.rm` plus a zero-row guard on the coverage/error heuristics; strip the outlier `#` prefix and coerce `MeanDepth`/`ErrorRate` to numeric.
- `coverage_trim`: skip the trim when no position clears the depth threshold (avoids `Inf` indices).
- `coverage_userAsmb_workflow`: drop a stray `.take(2)` that truncated the per-position depth/gc/error series.

### BLAST reference fetching

- Deduplicate BLAST reference fetches across samples by accession, with clearer failure flagging when a fetch fails.
- **NCBI taxonomy 200-with-error-body retry:** EFetch can return HTTP 200 with an error payload inside `<TaxaSet>` when its backend times out, which previously wrote `organism`/`lineage` as null and exited successfully. The taxonomy body is now validated for `<ScientificName>`; if absent, the task `stop()`s so the existing Nextflow retry re-runs it. The expensive genome FASTA download happens after the taxonomy step, so it is not re-downloaded by these retries.

### User-assembly table UI

- Filter parity: the userAsmb assemble table gained the Lock / State / Show-columns filters present in normal assemble.
- Removed reactable `columnGroups` from the userAsmb table, which broke horizontal scrolling when combined with sticky columns.
- Scoped `col_css` `display:none` rules to each table's own DOM id, fixing a cross-table filter leak where a filter on one table hid matching rows/columns in the others.
- Shift-click range selection no longer picks up CSS-hidden rows: a read-time mask plus an observer prune hidden rows from reactable's selection.

### Other fixes

- Run the PCG outlier review **before** writing export files, not after.
- `isolate()` the reactive read in the deferred job-submit callback.
- Drop spurious NA warnings from `warnings_details`.
- Harden the work-dir browser for cluster executors.
- Show a "hold tight" message while submitting a cluster job.

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.8...1.4.9

# MitoPilot 1.4.8

Released 2026-06-23. Container: `macguigand/mitopilot:1.4.8`

## New Features

### Partial / incomplete mitogenome support for GenBank submission

- New per-sample **Partial** review flag to mark incomplete mitogenomes. Export titles switch from "complete genome" to "partial genome" via a new `{completeness}` template field.
- Completeness now **auto-derives from topology**: circular assemblies default to "complete", linear to "partial". New project-level **`linear_complete`** setting (in the curation-options window) forces linear assemblies to "complete" for taxa with genuinely linear mitogenomes. A per-sample partial flag always overrides.
- Marking a circular assembly as partial warns and steers users toward the Linearize button (override still allowed).
- Export window warns when an export group mixes complete + partial mitogenomes (not allowed in one GenBank submission), offering to split into `<name>-complete` / `<name>-partial`.

### Manual partial CDS start/stop controls

- New per-gene `partial_start` / `partial_stop` flags with controls to mark CDS ends as partial (exported as NCBI `<` / `>` markers, applied strand-independently).
- Poly-A stop trim: force trim a complete stop codon to "T" or "TA"
- Start/stop codons not in the gene-specific allowed list are highlighted on the 5'/3' partial buttons and flagged, matching export handling.

### CSV export

- New **Export Selected/All to CSV** buttons on the Export tab (matching Assemble/Annotate tabs).
- Every `export_files()` run auto-writes a per-sample summary CSV (`<group>_sample_info.csv`, or `sample_info_<date>.csv` for direct ID calls; gated by new `summary_csv` arg, default on). Now includes assembly length.

### Hydra HPC support

- New `hydra_setup()` replaces the [manual path modification](https://smithsonianworkshops.github.io/MitoPilot_workshop_2025/qmd/setup/05_load.html) required for Hydra R Studio server

## Bug Fixes

### WF2 atomic curate + validate writer

- Replaced four separate WF2 database writes with a **single driver-side JDBC transaction** (`write_curated_result`) that
commits the curated sequence, annotation coordinates, and partial flags together, rolling back on any error. Prevents
assembly and annotation coordinates ending up in different rotation frames (misaligned viewer, wrong exports).
CURATE/VALIDATE now emit files only, gated on the writer's commit.
- The writer runs as a native Nextflow `exec` process pinned to the **`local` executor** (it runs in the driver JVM, so it
is never dispatched to an HPC scheduler like SGE/SLURM), keeping all DB writes single-writer and NFS-safe.
- The SQLite JDBC driver is now loaded from the **`nf-sqldb` plugin classloader** (the plugin the pipeline already uses for
`fromQuery`/`sqlInsert`), instead of a vendored `sqlite-jdbc` jar shipped with the package. This removes the fragile `lib/`
jar (which `R CMD build` could silently strip), decouples the driver from the R package layout for headless cluster runs,
and keeps `write_curated_result` on the same driver version as the rest of the pipeline.

### Per-scaffold BLAST lineage

- Multi-scaffold samples whose scaffolds hit different taxa no longer all inherit the sample top-hit lineage. Lineage is now keyed on the full `(id, path, scaffold, accession)`.

### GUI lifecycle

- App now stops cleanly when the last browser session closes (unblocking the R console) but survives a page refresh via a grace-period idle check.

### Annotate edit gating

- Close / Lock&Close detect unsaved partial 5'/3' and poly-A stop edits (previously only checked translation).
- Partial toggle stores explicit `'no'` (not NA) when turned off and renders it in the table; "complete" badge shown as neutral.
- Auto-generated `EDITED:` notes (e.g. from manual linearization) are stripped on WF2 regeneration; user-typed notes preserved.

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.7..1.4.8

# MitoPilot 1.4.7

Released 2026-06-16. Container: `macguigand/mitopilot:1.4.7`

### Run MitoPilot headless on an HPC cluster

This release lets you run the MitoPilot app **headless** on a high-performance computing (HPC) cluster, without RStudio Server, an X11 display, or a web browser on the cluster itself.

"Headless" means the app runs as a plain web server on a cluster node, with no graphical desktop attached. The MitoPilot app is just a Shiny web server sitting on top of your project's SQLite database and Nextflow, so it does not need a screen of its own. You start the server on the cluster, open an SSH tunnel from your local computer, and use the full assemble / annotate / curate interface in your local browser at `http://localhost:<port>`. The computation still happens on the cluster; only the interface is forwarded to you.

See the documentation for the complete walkthrough: **[Running MitoPilot headless over an SSH tunnel](https://nmnh-oceandna.github.io/MitoPilot/articles/Custom-HPC.html)**.

#### New features

- **Headless / SSH-tunnel launch.** `MitoPilot()` now accepts `host`, `port`, and `launch.browser` so you can bind the app to a fixed host and port and tell it not to open a local browser (`launch.browser = FALSE`). On startup the server prints the exact `ssh -N -L <port>:NODE:<port> <user>@<cluster>` tunnel command using the live node hostname.
- **In-app cluster submission script.** When you start a workflow over a tunnel, MitoPilot does not run Nextflow on the app's node. Instead it shows a ready-to-edit cluster submission script, pre-filled with the correct scheduler directives (`#SBATCH`, `#$`, `#PBS`, or `#BSUB`) for your project's executor. Use **"Submit to Cluster"** to submit it directly (`sbatch` / `qsub` / `bsub`), or **"Save Script Only"** to write the script and submit it yourself from a normal cluster shell.
- **Persisted resource edits.** Edits to the submission script's resource block are remembered per project (saved to `.mitopilot_submit.template`) and pre-filled on the next run. Toggling the "Resume previous run?" checkbox adds or removes `-resume` without disturbing your edits.
- **Hydra submission format.** On the NMNH Hydra cluster the submission script is generated in Hydra's expected format automatically.

### Hydra setup helper function
 
- **`hydra_setup()` helper for NMNH Hydra.** RStudio Server sessions on Hydra start with a stripped `PATH` that omits the Univa Grid Engine binaries, so Nextflow cannot find `qsub` and job submission silently fails. Call `MitoPilot::hydra_setup()` once
per session, before launching the app, to prepend the UGE, Java, and `~/bin` directories to `PATH`. Has no effect (and warns) when not running on Hydra.

#### Documentation

- Expanded the HPC vignette with a full headless / SSH-tunnel section, an RStudio Server alternative, and an R-session-before-config setup order.

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.6...1.4.7

# MitoPilot 1.4.6

Released 2026-06-12. Container: `macguigand/mitopilot:1.4.6`

### New Features

#### 19 new invertebrate clade rulesets

Curation and validation support extended to 19 additional metazoan lineages.

New clades: Ascidiacea, Bivalvia, Bryozoa, Crinoidea, Demospongiae, Echinoidea, Gastropoda, Holothuroidea, Homoscleromorpha, Hydrozoa, Malacostraca, Nemertea, Ophiuroidea, Platyhelminthes, Polychaeta, Pycnogonida, Sipuncula, Thaliacea, Thecostraca.

- `curate_*/validate_*` bodies refactored into shared `curate_mito_core()` / `validate_mito_core()`; each clade is a thin wrapper
- Curate/annotate target dropdown now shows `Scientific name (Common name)` labels
- [Curation ruleset browser](https://nmnh-oceandna.github.io/MitoPilot/ruleset-browser.html) updated with all 19 new clades

#### Build assembly reference databases in R with `custom_assembly_db()`

New function builds GetOrganelle (seed + label) and/or MitoFinder reference databases for any valid clade name in the NCBI taxonomy, with no external tools required.

- Validates clade against NCBI Taxonomy; single GenBank download via NCBI E-utilities (httr2)
- CDS extracted locally from feature locations; length-based handling of unannotated sequences for seed DB
- MitoFinder DB restricted to complete mitochondrial genomes
- Dated output directory with README/manifest recording GenBank access; overwrite guard
- Documented in README and new `custom_dbs` vignette

#### Multi-path assembly review and consensus builder

New interactive workflow in the assembly coverage-details window for resolving multi-path assemblies.

- **Path scoring:** each assembly path scored on topology, length, coverage, and BLAST identity; paths ranked with a summary table
- **Conflict-block navigation:** guided step-through of alignment columns where paths disagree
- **Consensus builder:** position-by-position review panel shows base-pair level conflicts, allows user to decide how to resolve each conflict (mask with N, ambiguity code, majority rules consensus, or choose one path)
- **Finalize Consensus:** writes a resolved sequence + coverage CSV and records edit positions (JSON) and a human-readable summary in assemble notes

#### Optional ORF-finder annotation step

New optional workflow step after curation/validation finds open reading frames (ORFs) in unannotated regions.

- New `orf_opts` parameter set (window and DB table) with configurable CPUs, memory, min ORF length, max overlap fraction, strand, and nested-ORF toggle
- `orf_finder()`: runs NCBI ORFfinder, filters to unannotated regions (configurable overlap fraction), deduplicates by longest-per-region, names surviving ORFs `ORF.1..N`, and BLASTs each against the combined featureProt database with per-hit candidate gene labels
- Annotate-details window updated: "Assign gene name" button, "Edit/Remove assignment" for assigned ORFs, "Auto-assign ORFs" bulk action (assigns ORFs with >= 60% similarity to a standard PCG)
- `# ORFs` column added to Annotate and Export tables; blank (not 0) when ORF finding is disabled
- ORFs exported as hypothetical-protein CDS in `.tbl`/`.gff`; per-gene FASTA/tbl files skip ORFs
- Docker image updated with NCBI ORFfinder binary and runtime dependencies

#### Alignment-based protein-coding gene outlier review on export

New per-gene review step detects annotation outliers before export.

- Flags PCGs with start/stop codon offsets beyond a configurable amino-acid threshold (default ±10 aa) or low sequence identity
- Gene-by-gene review window with inline MSA, per-sample edit links that jump directly to the annotate-details window (auto-selecting the flagged gene), and a "Mark gene resolved" control
- "Back to Review" button in the details window returns to Export and recomputes only the edited gene's alignment (not all PCGs)
- Outlier flags + offsets included in the HTML alignment report
- Review is on by default; thresholds and toggle persisted across window opens

#### Save FASTA header templates for export

Saved FASTA header templates for mitogenome and gene sequences, persisted in a new `export_opts` table.

- Dropdown menu loads or saves a header pair
- Live validation: unbalanced braces, unknown `{column}` references, and empty templates are caught and blocked from saving
- Output path shown in a popup with a copy button after export completes

### Bug Fixes

#### MITOS2 crash on ambiguous bases in CDS

`Biostrings::translate()` with default `if.fuzzy.codon = "error"` crashed WF2 when MITOS2 annotated a CDS containing IUPAC ambiguity codes (e.g. from low-coverage regions). Fixed by passing `if.fuzzy.codon = "solve"`.

#### Circular wrap-around genes in annotation plots

Coverage map and BLAST-reference synteny plots now correctly render genes that cross the circular origin; such genes are split into two arcs via `split_wrapped_genes()` with the label placed on the longer arc.

#### Consensus assembly coverage format

The multi-path "Build resolved assembly" (Path 0) wrote a raw coverage CSV incompatible with `annotate()`, causing a crash when moving a consensus assembly to the Annotate step. Fixed by sharing the rolling-stats helpers between `coverage()` and `persist_path0()`.

#### Alignment-edit save performance

Per-hit stat recomputation (similarity, pct identity, end gaps) was running ~400 individual pairwise alignments and reloading BLOSUM80 on each call. Replaced with one vectorized `pwalign` call for similarity/pctid and one DECIPHER alignment per target. Result identical; substantially faster.

### Internal

- Default `max_blast_hits` reduced from 100 to 10 (speeds up in-app review and alignment-edit save; existing projects keep their stored value)
- `blast_genbank` workflow switched from `nt` to `core_nt` database
- `maxForks` throttle added to `blast_ref_fetch` Nextflow process

---

**Note**
To update older MitoPilot projects, please run [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.5...1.4.6

# MitoPilot 1.4.5

Released 2026-06-08. Container: `macguigand/mitopilot:1.4.5`

### New Features
#### Interactive curation ruleset browser

New `ruleset_browser()` function generates a self-contained interactive HTML visualization of MitoPilot's taxon-specific curation rulesets.

- **Left pane:** collapsible taxonomy tree rooted at Metazoa, built from NCBI Taxonomy lineages. Supports scroll, expand/collapse, and live filter. NCBI lineages cached locally; works offline after first run.
- **Right pane:** per-clade genetic code, global thresholds, and collapsible PCG/rRNA/tRNA/ctrl tables showing effective per-gene rules with type defaults overlaid by per-gene overrides. Parameter tooltips throughout.
- Wired into the pkgdown docs as a new **Curation Rulesets** article embedding a committed HTML snapshot (no build-time NCBI dependency).

#### Sample status filters on Assemble and Annotate tables

Lock and State picker dropdowns added to the Assemble and Annotate sample tables.

- Filter by Lock (Unlocked/Locked) and by workflow State without reloading or re-sorting the table.
- Uses CSS-hide so sort order, search, column filters, current page, and row selection survive toggling.

**Known tradeoff:** hidden rows still count toward pagination, so a page may show fewer rows than its page size while filters are active.

#### `transl_except` qualifier for poly-A-completed stop codons

GenBank feature table export now writes `/transl_except=(pos:..,aa:TERM)` alongside the existing poly-A note when a PCG stop codon is completed by 3' A-tail addition. Applies to intron, non-intron, and single-gene export tables.

#### Configurable codon step size

The fixed ±5/±10 step buttons on START and STOP codon controls are replaced by a single numeric step-size box per codon (default 1, max 50). Control layout collapsed to a single row: `START [−][+] [box]  STOP [−][+] [box]  [ ] single codon`.

### Bug Fixes

#### Alignment view not refreshing on repeated codon edits

The annotate-details MSA stopped updating when consecutive edits produced the same codon string. `reactiveValues` uses `identical()` to deduplicate assignments, which cannot detect content changes inside `XStringSet` S4 external pointers, so the rebuilt alignment compared equal and `msaR` never re-rendered. Fix: bump a monotonic `render_nonce` on each edit so the alignment always invalidates.

#### Codon edit handlers consolidated

The eight duplicated `*-simple-5`/`*-simple-10` handler sets are collapsed into one handler each, driven by the configurable step-size input. Manual edits now correctly honor gene-specific codon lists from the taxon-specific curation ruleset (fixed `modifyList` argument order so per-gene rules override type defaults).

#### Start/stop codon button order

The START `-`/`+` buttons were swapped; corrected so order is intuitive (left=decrease, right=increase).

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.4...1.4.5

# MitoPilot 1.4.4

Released 2026-05-29. Container: `macguigand/mitopilot:1.4.4`

### Bug Fixes

#### Issue with low-confidence tRNA annotations

Low-confidence tRNA calls from tRNAscan-SE/ARWEN/ARAGORN with an unresolved `NNN` anticodon could overlap a valid MITOS2 tRNA, suppress it via the overlap filter, and then be removed by the final `NNN` filter, leaving the gene unannotated. `NNN` calls are now excluded from overlap suppression, so valid MITOS2 tRNAs are retained.

### New Features

#### Option to retain low-confidence (`NNN`) tRNAs

A new **"Retain low-confidence (NNN anticodon) tRNAs"** toggle in the annotate-options modal (off by default) keeps `NNN`-anticodon tRNAs in the output when desired. When retained, each such tRNA is flagged during validation with a `low-confidence tRNA (NNN anticodon)` warning, surfaced in the Annotate table's warnings column.

Available as the `retain_low_conf_trna` parameter of `annotate()` and plumbed through the Nextflow annotate workflow. Existing projects gain the new option automatically via a database migration with  [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html) (default: off).

### Performance

#### Faster, higher-fidelity Annotate details figures

- Coverage map is rendered with `ragg::agg_png`, bypassing Cairo's surface-size limit that previously truncated the right edge of large mitogenome plots.
- Coverage, synteny, and alignment/codon views render substantially faster.
- Coverage and gene-track panels are aligned; synteny identity stripes added.
- The genetic-code lookup table is cached once per session instead of being recomputed on every codon edit.

#### Smoother Annotate details editing

- Editing the Notes field no longer reloads the figures on every keystroke.
- Toggling review state (ID verified / reviewed / problematic) no longer re-renders the coverage and synteny figures.

### Internal / Build

- Added `ragg` and `cowplot` to package dependencies.
- The Docker image now installs `r-ragg` from conda-forge (with its font/graphics dependencies); rebuild the image to pick up the new dependency and the annotation fix.



**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.3...1.4.4

# MitoPilot 1.4.3

Released 2026-05-27. Container: `macguigand/mitopilot:1.4.3`

## MitoPilot v1.4.3

### New Features

#### Generic HPC executor support

MitoPilot now ships built-in Nextflow config templates for generic job schedulers: `slurm`, `sge`, `pbs`, and `lsf`. A new `generate_config()` helper saves a named cluster profile (queue, account, container engine, etc.) to the user config directory
for reuse across projects:

```r
## configure once
MitoPilot::generate_config(
  name             = "my_cluster",
  scheduler        = "slurm",
  queue            = "general",
  account          = "my_allocation",
  container_engine = "apptainer"
)

## reuse for any project
MitoPilot::new_project(..., executor = "my_cluster")

## see all available configs
MitoPilot::list_configs()
```

Custom Nextflow configs can still be passed directly via config = "path/to/.config". 

See the new [Custom HPC vignette](https://nmnh-oceandna.github.io/MitoPilot/articles/Custom-HPC.html) for details.  

#### CSV export for Assemble and Annotate tables

"Export Selected to CSV" and "Export All to CSV" download buttons are now available at the bottom of the Assemble and Annotate modals. The selected-rows export is disabled when no rows are selected. Files download directly to the browser, including
when running via RStudio Server on a remote cluster.

#### Shift click to select multiple samples

Added ability to shift click and add a range of samples in the Shiny app tables. 

#### Alternating row shading

Subtle striped row shading added to the Assemble and Annotate sample tables for improved readability. Selection highlighting is preserved.

### Bug Fixes

#### `BLAST_REF_FETCH` silent failures

`fetch_blast_ref()` was calling `write_empty_ref()` and returning exitcode 0 on empty or malformed NCBI GFF3 responses. Nextflow's retry and failure-detection machinery therefore never fired, and affected samples were falsely advanced to
`assemble_switch = 2` (WF1 complete) with no reference data. All failure paths now call `stop()`, enabling proper retry behavior and correct terminal failure marking (`poor_blast_ref = 'failed'`, `assemble_switch = 3`).

#### Missing `blast_lineage` on Nextflow `-resume`

On `-resume`, re-running ASSEMBLE wipes `assemblies.blast_lineage` via `INSERT OR REPLACE`. If the cached `blast_ref_fetch` lineage UPDATE fired before `blast_genbank` had re-written `blast_accession`, the accession-matched lineage UPDATE was a no-op,  leaving `blast_lineage` blank in the app's Assemble modal. Fixed by propagating `blast_lineage` from the `assemble` table via a correlated subquery whenever `blast_genbank` writes scaffold BLAST hits, covering both task-ordering scenarios.

#### `ID Verified` column filter not matching `NULL` rows

`NULL` `ID_verified` values were displayed as `"no"` by the badge renderer but stored as `NULL` in the data, so filtering the column for `"no"` missed most rows. Fixed by coercing `NULL` to `"no"` in `fetch_annotate_data()`.


**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.2...1.4.3

# MitoPilot 1.4.2

Released 2026-05-26. Container: `macguigand/mitopilot:1.4.2`

### New Features

 ### Optional NCBI API key
- New `ncbi_api_key` argument on `new_project()` and `new_project_userAsmb()`, substituted into all config templates as `params.ncbi_api_key`.
- `blast_genbank` and `blast_ref_fetch` export `NCBI_API_KEY`, raising the remote BLAST and eutils rate limits. The key is redacted from logs. An empty key keeps the existing anonymous behavior, so no migration is needed for existing projects.

### Bug Fixes

#### WF1 state machine hardening
- **Terminal state no longer overwritten:** `state=3` from `ASSEMBLE` is now reserved for truly terminal outcomes (empty output, exceeds path/scaffold limits, all scaffolds below min length). Only `state=4` rows are emitted downstream, so
BLAST/ref-fetch can no longer flip a dead sample back to `state=2` or clobber its assembly warning.
- **Race that stranded `no_blast` samples fixed:** `ASSEMBLE` is now the sole writer for `run_blast=0` samples, finalizing `state=2` directly instead of racing with `BLAST_GENBANK`'s batched skip-write.
- **COVERAGE now runs for `no_blast` samples**, so WF2 ANNOTATE finds the expected `coverageStats.csv`.
- BLAST/ref-fetch notes use tag-and-replace append semantics, so warnings accumulate cleanly across stages and `-resume` retries stay idempotent. All downstream UPDATEs are guarded with `WHERE assemble_switch = 4`.
- `poor_blast_ref` now distinguishes failure source: NULL = assembly, `failed` = BLAST/ref-fetch, `good` = success.

#### BLAST robustness
- Empty BLAST output (genuine no-hit or silent connection failure) now exits non-zero and retries up to 3 times with backoff; exhausted retries write `state=3` with a note instead of silently completing.
- `state=2` is written only once the reference fetch also succeeds, matching the semantics that WF1 is complete only when both steps pass.
- Added `maxForks` to `blast_genbank` to limit concurrent remote calls and reduce NCBI timeouts.

### Other Changes
- Adjusted Hydra controller and SGE job memory requests.

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.1...1.4.2

# MitoPilot 1.4.1

Released 2026-05-20. Container: `macguigand/mitopilot:1.4.1`

**BLAST enhancements**
- Per-scaffold GenBank BLAST search and reference sequence fetching — each scaffold is evaluated independently rather than requiring a single-contig assembly
- BLAST reference alignment status badges in the Assembly table
- BLAST reference fetch timeouts are now surfaced as sample-level failures with a descriptive note rather than silently stalling

**Assembly QC**
- Scaffolds below the `min_assembly_length` threshold are colored and flagged `ignore = 1`
- Multi-scaffold samples with exactly one scaffold above the `min_assembly_length` threshold are now promoted to **Successful** rather than **Problematic** state. A "disconnected contigs" note is still
recorded.

**Multi-scaffold support**
- Fragmented-assembly details modal is now enabled, allowing scaffold-level review
- Scaffold `ignore` flags are now respected throughout the Annotate and Export modules
- Export hardened against multi-scaffold edge cases
- Assembly table auto-promotes to Successful when only one scaffold/path is active; auto-reverts to Problematic if multiple become active

**UI improvements**
- Column-group picker in Assembly and Annotate tables
- Compact status UI in the Annotate module
- BLAST reference alignment status column and badges in Assembly table

**In-app help documentation**
- Bundled `--help` text for getOrganelle, MitoFinder, MITOS2, BLASTN, tRNAscan-SE, ARAGORN, and ARWEN
- "?" icons throughout the UI open tool documentation inline

**Bug fixes**
- Fixed remote BLAST reference path resolution after per-accession subdirectory refactor
- Fixed Nextflow channel deadlock in the ASSEMBLE workflow that caused COVERAGE, BLAST_GENBANK, and BLAST_REF_FETCH process nodes to remain active indefinitely after all tasks completed

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.4.0...1.4.1

# MitoPilot 1.4.0

Released 2026-05-12. Container: `macguigand/mitopilot:1.4.0`

- **Remote GenBank BLAST tools**: new BLAST_REF_FETCH / BLAST_REF_ALIGN workflows execute during the Assemble module. For each sample, fetch the top BLAST hit directly from GenBank and compute pairwise mitgenome alignment against your assembly. Remote BLAST results are shown in MitoPilot app (with hyperlinks to GenBank). Best remote BLAST hit is used during the automatic curation of gene annotations. Remote BLAST hit it appended to FASTA header during export as `[note=annotation compared to GenBank accession XXXXX]` to facilitate review by GenBank staff.
- **Synteny/alignment visualization**: interactive 4-track synteny/alignment plot (overview + zoomed bp-level view) comparing sample assembly to remote BLAST reference; features include click-to-zoom, zoom-to-gene, rolling windows of % sequence similarity, and bp-level alignment
- **ARAGORN tRNA rescue**: integrate ARAGORN as an optional tool for tRNA detection 
- **Live per-sample assembly writes**: Assemble table in app updates per-sample as each job completes rather than at the end of the Assemble module; user must still click the `refresh` button
- **max_paths / max_scaffolds thresholds**: set in the `Assembly Opts` to cap ambiguous outputs and reduce the number of coverage stat calculations; samples exceeding thresholds fail gracefully with diagnostic notes
- `Merge` button in Details section of Annotate page can now combine PCGs or rRNAs
- Optimizations to improve execution on Smithsonian Hydra cluster and reduce number of Java OOM crashes
- UX improvements, including gene type and annotation tool column badge colors in annotation details table

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.3.10...1.4.0

# MitoPilot 1.3.10

Released 2026-04-28. Container: `macguigand/mitopilot:1.3.10`

- added option to use [ARWEN](https://doi.org/10.1093/bioinformatics/btm573) for tRNA prediction alongside tRNAScan and MITOS, may be helpful for samples missing tRNAs
- updated logic to better reconcile overlapping tRNA annotations between tRNAscan, MITOS, and ARWEN
- updated default options for tRNAscan to remove poor tRNA predictions
- added "Merge PCG" button to Details section of Annotate page, allows user to combine split annotations for the same gene
- added "Restore" button to Details section of Annotate page, can now easily restore annotations deleted by the user

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.3.9...1.3.10

# MitoPilot 1.3.9

Released 2025-12-17. Container: `macguigand/mitopilot:1.3.9`

- added curation parameter rules for annelids
- bugfix for validation step

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.3.8...1.3.9

# MitoPilot 1.3.8

Released 2025-12-15. Container: `macguigand/mitopilot:1.3.8`

- updated to MITOS v2.1.10 to fix issue with D-loop orientation (see https://gitlab.com/Bernt/MITOS/-/issues/58)
- updated Docker image R version to 4.5.2 
- added curation parameter rules for ctenophores and birds
- minor app bugfixes

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.3.7...1.3.8

# MitoPilot 1.3.7

Released 2025-12-03. Container: `macguigand/mitopilot:1.3.7`

- improved performance of start/stop codon editing buttons
- added new `tbl_to_gff3` function, converts GenBank feature table (generated by MitoPilot) to GFF3 format
- minor tweak to control region ID in GFF export
- bugfix for validating annotations with introns

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.3.6...1.3.7

# MitoPilot 1.3.6

Released 2025-11-21. Container: `macguigand/mitopilot:1.3.6`

- new curation ruleset for hexacorals, allows introns in ND5 and CO1
- handle annotation and export of genes with introns
- updated the NOAA SEDNA cluster documentation
 
**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.3.5...1.3.6

# MitoPilot 1.3.5

Released 2025-09-05. Container: `macguigand/mitopilot:1.3.5`

Changed Nextflow implementation to skip samples that fail during the pipeline, allowing good samples to continue running.

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.3.4...1.3.5

# MitoPilot 1.3.4

Released 2025-08-20. Container: `macguigand/mitopilot:1.3.4`

- added curation ruleset for turtles
- clarified help documentation for `new_project` argument `min_depth`
 
**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.3.3...1.3.4

# MitoPilot 1.3.3

Released 2025-08-15. Container: `macguigand/mitopilot:1.3.3`

- New function custom_curation_db generate a custom curation database from user-supplied table of translated (amino acid) mitochondrial gene sequences
- Bugfix for switching between curate option sets in Shiny app

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.3.2...1.3.3

# MitoPilot 1.3.2

Released 2025-08-08. Container: `macguigand/mitopilot:1.3.2`

- check for lowercase "circular" or "linear" values in Topology field when user supplies their own assemblies
- bugfix for "add_samples" function

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.3.1...1.3.2

# MitoPilot 1.3.1

Released 2025-07-31. Container: `macguigand/mitopilot:1.3.1`

- added curation ruleset for lepidosaurs
- fixed bug in curation rulesets and parameters for octocorals and copepods

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.3.0...1.3.1

# MitoPilot 1.3.0

Released 2025-07-22. Container: `macguigand/mitopilot:1.3.0`

- allow user to provide custom curation databases
- new metazoa RefSeq 231 database is included for curation (old metazoa database was RefSeq 89)
- NMNH users can submit MitoPilot Hydra jobs directly from the app

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.2.8...1.3.0

# MitoPilot 1.2.8

Released 2025-07-15. Container: `macguigand/mitopilot:1.2.8`

- new curation ruleset for octocorals
- bug fixes for start/stop codon manual editing
- new buttons to manually shift start/stop codon positions in increments of 1, 5, or 10
- "DELETED" message sent to notes instead of warnings field when removing gene annotations
- require sample IDs to only contain alphanumeric characters, dashes, underscores, or colons
- print sample IDs that violate rules when initializing a project
- fixed bug in init_db_userAsmb
- "problematic" field defaults to "no" when initializing a project

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.2.7...1.2.8

# MitoPilot 1.2.7

Released 2025-06-27. Container: `macguigand/mitopilot:1.2.7`

- adds preliminary curation ruleset for copepods
- fixes error in handling of tRNAs with undetermined anticodons
- fixes bug in curation script when correcting overextended negative strand gene start codon positions
- adds warnings filter to Annnotate GUI
- `warnings` field in the annotate table now reports the total number of warnings rather than the number of genes with warnings
- `extra` field in annotate table now lists duplicated genes by name rather than a count of total duplicated genes

**Important**
The `extra` field in the annotation table will not update unless you rerun the Annotate module.

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the Docker/Singularity container version in your project `.config` file.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.2.6...1.2.7

# MitoPilot 1.2.6

Released 2025-06-20. Container: `macguigand/mitopilot:1.2.6`

- Fixed a start/stop codon bug when MITOS2 annotation wraps around a circular assembly

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.2.5...1.2.6

**Note**
To update older MitoPilot projects, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database and attempt to update the container version in your project `.config` file.

# MitoPilot 1.2.5

Released 2025-06-17. Container: `macguigand/mitopilot:1.2.5`

- fixed bug with Nextflow progress output ANSI encoding in the Shiny app

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.2.4...1.2.5

**Note**
To update older MitoPilot projects for this release, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database. You should also make sure your project's `.config` file lists the matching container (`container = 'macguigand/mitopilot:1.2.5'`).

# MitoPilot 1.2.4

Released 2025-06-03. Container: `macguigand/mitopilot:1.2.4`

- reject stop codon auto-curation if it introduces an internal stop codon
- fixed bugs with Annotate details stop codon manual editing buttons

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.2.3...1.2.4

**Note**
To update older MitoPilot projects for this release, please run the R function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will add any missing fields to the SQL database. You should also make sure your project's `.config` file lists the matching container (`container = 'macguigand/mitopilot:1.2.4'`).

# MitoPilot 1.2.3

Released 2025-05-21. Container: `macguigand/mitopilot:1.2.3`

Added alternate start codons for NAD1, NAD3, and NAD4L to curation parameters in `params_starfish_mito.R` based on RefSeq starfish mitogenome annotations.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.2.2...1.2.3

**Note**
To use old projects with the latest MitoPilot release, please run the function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will update the SQL database with any missing fields (columns).

# MitoPilot 1.2.2

Released 2025-05-20. Container: `macguigand/mitopilot:1.2.2`

Changed coverage plotting in the Annotate details panel of the Shiny app.

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.2.1...1.2.2

**Note**
To use old projects with the latest MitoPilot release, please run the function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will update the SQL database with any missing fields (columns).

# MitoPilot 1.2.1

Released 2025-05-08. Container: `macguigand/mitopilot:1.2.1`

Fixed the following R functions to work with user-assembly projects
- `update_sample_metadata()`
- `update_sample_seqdata()`
- `add_samples()`
- `export_db_to_csv()`

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.2.0...1.2.1

**Note**
To use old projects with the latest MitoPilot release, please run the function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will update the SQL database with any missing fields (columns).

# MitoPilot 1.2.0

Released 2025-05-07. Container: `macguigand/mitopilot:1.2.0`

### What's Changed
* New R function `new_project_userAsmb()` allows users to create a project with their own mitogenome assemblies

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.1.0...1.2.0

**Note**
To use old projects with the latest MitoPilot release, please run the function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will update the SQL database with any missing fields (columns).

# MitoPilot 1.1.0

Released 2025-05-05. Container: `macguigand/mitopilot:1.1.0`

### What's Changed
* New assembler option: MitoFinder by @dmacguigan in https://github.com/Smithsonian/MitoPilot/pull/36

**Full Changelog**: https://github.com/Smithsonian/MitoPilot/compare/1.0.0...1.1.0

**Note**
To use old projects with the latest MitoPilot release, please run the function [`MitoPilot::backwards_compatibility()`](https://nmnh-oceandna.github.io/MitoPilot/reference/backwards_compatibility.html). This will update the SQL database with any missing fields (columns).

# MitoPilot 1.0.0

Released 2025-04-28. Container: `macguigand/mitopilot:1.0.0`

First release

