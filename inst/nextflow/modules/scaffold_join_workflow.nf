include { scaffold_join } from './scaffold_join.nf'
include { redo_db } from './blast_redo_workflow.nf'

// Upsert the joined Path 0 row; ignore the original scaffold rows; mirror the
// consensus metadata into the annotate row (as the app's persist_path0 does).
// The joined row inherits the BLAST hit of the reference used for the join (the
// per-ID top hit in `assemble`) via subqueries, but blanks %ident/%cov/evalue:
// those described a single scaffold and are meaningless for the joined assembly.
params.sqlUpsertJoined = '''INSERT OR REPLACE INTO assemblies
    (ID, path, scaffold, topology, length, length_raw, sequence, depth, gc, errors, ignore, edited, time_stamp,
     contig_hash, blast_accession, blast_species, blast_lineage, blast_pident, blast_qcovs, blast_evalue)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?,
     (SELECT blast_accession FROM assemble WHERE ID = ?),
     (SELECT blast_species FROM assemble WHERE ID = ?),
     (SELECT blast_lineage FROM assemble WHERE ID = ?),
     NULL, NULL, NULL)'''

params.sqlIgnoreOriginals = 'UPDATE assemblies SET ignore = 1 WHERE ID = ? AND path > 0'

// The sample's assemble summary was written before the join, from the scaffolds
// that have just been superseded, so it kept reporting fragment lengths. The
// list is de-duplicated, which is right for equal-length assembly PATHS but hid
// the staleness whenever the fragments were the same size. Rewrite it from the
// joined row: one scaffold, one length. `paths` is untouched because a sample is
// only join-eligible with a single path, so it is already 1.
params.sqlWriteJoinedSummary = 'UPDATE assemble SET length = ?, scaffolds = 1 WHERE ID = ?'

// annotate is keyed (ID, path, scaffold); the joined consensus is unit (ID,0,0).
// Upsert that unit (inheriting the sample's option sets from an existing row) so
// it becomes the single non-ignored annotation unit. The original path>0 units'
// annotate rows are left in place but never selected (their assemblies rows are
// set to ignore=1 above and the app filters children on ignore=0).
params.sqlSyncAnnotateJoin = '''INSERT OR REPLACE INTO annotate
    (ID, path, scaffold, scaffolds, topology, length, partial,
     annotate_opts, curate_opts, orf_opts, annotate_switch, annotate_lock, reviewed, time_stamp)
    VALUES (?, 0, 0, 1, ?, ?, ?,
     (SELECT annotate_opts FROM annotate WHERE ID = ? ORDER BY path, scaffold LIMIT 1),
     (SELECT curate_opts FROM annotate WHERE ID = ? ORDER BY path, scaffold LIMIT 1),
     (SELECT orf_opts FROM annotate WHERE ID = ? ORDER BY path, scaffold LIMIT 1),
     1, 0, "no", ?)'''

// Sample state written by the join itself. Before this existed the reference
// fetch promoted every sample to state 2 before the join had run, so a crashed
// join was reported as a success.
//   joined           -> state 2, the join note describing the scaffold.
//   declined         -> state 2, note explaining why nothing was joined.
//   skipped          -> see sqlWriteJoinSkipped below.
//   crashed / dropped without coverage -> state 3, note naming what went wrong.
//   dropped for lack of a reference     -> see sqlWriteJoinNoRef below.
// join_switch is cleared either way so a queued redo does not repeat forever.
// No assemble_switch guard: joined and declined are real verdicts from a task
// that ran, and a redo deliberately re-reports a sample at 2 or 3.
params.sqlWriteJoinDone   = 'UPDATE assemble SET assemble_switch = 2, join_notes = ?, join_switch = NULL WHERE ID = ?'
params.sqlWriteJoinFailed = 'UPDATE assemble SET assemble_switch = 3, join_notes = ?, join_switch = NULL WHERE ID = ?'

// "skipped" means the join_scaffolds toggle is off, so the task deliberately did
// no work and has NO opinion about the sample. It therefore may not overwrite an
// opinion something else already recorded:
//   assemble_switch - promoted 4 -> 2 exactly as before (a normal run reaching
//     this point with the toggle off is a success), but a sample already at 3
//     stays at 3. Without the CASE, a redo queued on a crashed sample whose
//     toggle happens to be off would silently promote it to done.
//   join_notes      - cleared only on that same 4 -> 2 promotion, so a normal
//     run with the toggle off finishes clean instead of wearing a stale note
//     from an earlier run. On any other state (a redo of a sample already at 3)
//     the note is left alone, so a toggled-off redo cannot launder a failure.
// join_switch is still cleared, so the redo resolves rather than looping.
params.sqlWriteJoinSkipped = 'UPDATE assemble SET ' +
    'assemble_switch = CASE WHEN assemble_switch = 4 THEN 2 ELSE assemble_switch END, ' +
    'join_notes = CASE WHEN assemble_switch = 4 THEN NULL ELSE join_notes END, ' +
    'join_switch = NULL WHERE ID = ?'

// Never reached the join only for lack of a GenBank reference: the BLAST
// no-hit, download-failed, or crash write owns the state, so this one records
// the note alone and commutes with them. With joining off the note is cleared,
// as for a skipped join.
params.sqlWriteJoinNoRef = 'UPDATE assemble SET join_notes = CASE WHEN ' +
    '(SELECT o.join_scaffolds FROM assemble_opts o WHERE o.assemble_opts = assemble.assemble_opts) = 1 ' +
    'THEN ? ELSE NULL END, join_switch = NULL WHERE ID = ?'
params.joinNoRefMsg = "Not joined: this sample has no GenBank reference, which the join needs to put the contigs in order.\n" +
    "The reason is in the sample's Notes. The contigs can be locked and annotated as they are. Use Search GenBank again to look for a reference."

// The same write, [statement, values], for the search to save with the sample's
// own rows, before its Success. Only while In progress: a sample already Failed
// for missing coverage keeps that note.
def joinNoRefWrite(String id) {
    [params.sqlWriteJoinNoRef + ' AND assemble_switch = 4', [params.joinNoRefMsg, id]]
}

// Per-contig hits of the path a join-only redo joins, read by the driver: the
// join task runs where the project database may not be mounted
params.sqlReadRedoHits = 'SELECT scaffold, blast_accession, blast_pident FROM assemblies ' +
    'WHERE ID = ? AND path = ? ORDER BY scaffold'

// A redo whose inputs are not on disk. Nothing ran, so the note is recorded
// and the state is left as it was.
params.sqlWriteJoinRedoMissing = 'UPDATE assemble SET join_notes = ?, join_switch = NULL WHERE ID = ?'

params.joinCrashedMsg = "Joining the contigs failed: the join task stopped without reporting a result.\n" +
    "Check .command.log in the task's work folder. If it holds only a signal message, the cluster stopped the task (exit 137 means out of memory, exit 140 means the SGE time limit).\n" +
    "To retry, use Redo join in pipeline in the assembly details."

// "a, b, and c" from the ', '-joined list of missing inputs
def andList(String s) {
    def x = s.split(', ') as List
    if (x.size() < 3) return x.join(' and ')
    return x[0..-2].join(', ') + ', and ' + x[-1]
}

// Precomputed scaffold->reference mappings (one row per ID/scaffold/ref) so the
// in-app manual join editor needs no minimap2. The clear + insert must run in
// one driver-side transaction: two independent sqlInsert operators batch and
// commit on separate connections with no ordering guarantee, so the DELETE
// batch can commit after the INSERT batch and empty the table.
process write_scaffold_mappings {

    executor 'local'
    // No `opts` input: set these so the config's opts-based defaults are not evaluated
    cpus 1
    memory 4.GB
    maxForks 1
    errorStrategy 'ignore'
    tag "${id}"

    input:
    tuple val(id), val(csv_fn), val(junc_fn)

    output:
    val(id)

    exec:
    def dbPath = "${workflow.launchDir}/.sqlite"
    // Resolve org.sqlite.JDBC from the nf-sqldb plugin classloader, falling back
    // to the app classpath (same approach as write_curated_result).
    def driverClass = null
    try {
        def pcl = nextflow.plugin.Plugins.manager?.getPluginClassLoader('nf-sqldb')
        if (pcl) driverClass = pcl.loadClass("org.sqlite.JDBC")
    } catch (Throwable ignored) {}
    if (driverClass == null) {
        try { driverClass = Class.forName("org.sqlite.JDBC") } catch (Throwable ignored) {}
    }
    if (driverClass == null)
        throw new RuntimeException("Could not load org.sqlite.JDBC from the nf-sqldb plugin or the classpath")
    def drv = driverClass.getDeclaredConstructor().newInstance()
    def conn = drv.connect("jdbc:sqlite:${dbPath}", new java.util.Properties())

    try {
        conn.autoCommit = false
        def pragma = conn.prepareStatement("PRAGMA busy_timeout=60000"); pragma.execute(); pragma.close()

        def del = conn.prepareStatement("DELETE FROM scaffold_mappings WHERE ID = ?")
        del.setString(1, id.toString()); del.executeUpdate(); del.close()

        def lines = new File(csv_fn.toString()).readLines()
        def hi = [:]; lines[0].split(',', -1).eachWithIndex { h, i -> hi[h.trim()] = i }
        if (!hi.containsKey('scaffold')) hi['scaffold'] = hi['contig']
        def cols = ['ID', 'ref_accession', 'scaffold', 'ref_start', 'ref_end',
                    'strand', 'nmatch', 'qcov', 'qstart', 'mapped']
        def ins = conn.prepareStatement(
            "INSERT OR REPLACE INTO scaffold_mappings (${cols.join(', ')}) " +
            "VALUES (${cols.collect { '?' }.join(', ')})")
        lines.drop(1).each { line ->
            if (line == null || line.length() == 0) return
            def f = line.split(',', -1)
            cols.eachWithIndex { c, k ->
                def v = f[hi[c]]
                if (v == null || v.length() == 0) ins.setNull(k + 1, java.sql.Types.VARCHAR)
                else ins.setString(k + 1, v)
            }
            ins.addBatch()
        }
        ins.executeBatch(); ins.close()

        // Junctions ride the same transaction: both describe one join, and a
        // half-written pair would let export mis-classify a sample's gaps.
        def jdel = conn.prepareStatement("DELETE FROM scaffold_junctions WHERE ID = ?")
        jdel.setString(1, id.toString()); jdel.executeUpdate(); jdel.close()

        def jlines = new File(junc_fn.toString()).readLines()
        if (jlines.size() > 1) {
            def jhi = [:]; jlines[0].split(',', -1).eachWithIndex { h, i -> jhi[h.trim()] = i }
            def jcols = ['ID', 'junction', 'gap_index', 'start', 'end',
                         'gap_bases', 'size_known']
            def jins = conn.prepareStatement(
                "INSERT OR REPLACE INTO scaffold_junctions (${jcols.join(', ')}, time_stamp) " +
                "VALUES (${jcols.collect { '?' }.join(', ')}, ${params.ts})")
            jlines.drop(1).each { line ->
                if (line == null || line.length() == 0) return
                def f = line.split(',', -1)
                jcols.eachWithIndex { c, k ->
                    def v = f[jhi[c]]
                    if (v == null || v.length() == 0) jins.setNull(k + 1, java.sql.Types.VARCHAR)
                    else jins.setString(k + 1, v)
                }
                jins.addBatch()
            }
            jins.executeBatch(); jins.close()
        }

        conn.commit()
        // the file's name before it became _contig_mappings.csv
        def opts = new File(csv_fn.toString()).parentFile.name
        new File("${workflow.launchDir}/${params.publishDir}/${id}/assemble/${opts}/${id}_scaffold_mappings.csv").delete()
    } catch (Exception e) {
        try { conn.rollback() } catch (Exception ignored) {}
        throw new RuntimeException("write_scaffold_mappings failed for ${id} (rolled back): ${e.message}", e)
    } finally {
        conn.close()
    }
}

workflow SCAFFOLD_JOIN {
    take:
        // tuple(id, assembly_fasta, opts_id, auto_join, cov_csvs, ref_seq_file, scaffold_hits)
        input
        // tuple(id, missing_inputs, no_coverage) - join-eligible samples that
        // never reached the join because an upstream step failed for them.
        dropped
        // tuple(id, assemble_opts, join_scaffolds, blast_accession[, paths]) - samples the
        // app queued for a join-only redo (assemble.join_switch = 1). paths: the
        // sample's current path numbers, comma-separated (absent for user assemblies).
        redo
        // IDs whose reference verdict from this run's search is saved
        // (BLAST_REF_FETCH held_saved); join-only redos have none
        held_saved

    main:
        // Redo path: rebuild the join's inputs from the PUBLISHED outputs of the
        // run that assembled the sample, never from the assembly channel (which
        // this sample is not in) and never from Nextflow's cache. -resume would
        // probably cache-hit the assembly, but that stops being true the moment
        // work/ is cleaned or the run is launched without -resume, whereas
        // out/<ID>/assemble/<assemble_opts>/ is the pipeline's durable record.
        //
        // assemble_opts doubles as that directory name, so a sample moved to a
        // different option set after it assembled has its output under the OLD
        // name and resolves to nothing here. That is reported below, not skipped.
        redo
            .map { row ->
                def (id, opts, join_scaffolds, blast_accession) = row
                def dir = "${workflow.launchDir}/${params.publishDir}/${id}/assemble/${opts}"
                def base = file(dir)
                // Only the recorded paths: older files of the same set may share
                // the folder. assembly_0 is a PREVIOUS join's output; the redo
                // re-joins the original fragmented assembly.
                def (fastas, covs) = RedoInputs.files(workflow.launchDir.toString(), params.publishDir.toString(),
                                                      id.toString(), "${opts}", row.size() > 4 ? row[4]?.toString() : null)
                def ref_fa = null
                def hits = ''
                if (base.exists()) {
                    // The published reference cache is the per-accession JSON
                    // bundle (blast_ref_sequence.txt never leaves the task work
                    // directory), so the reference FASTA the join wants is
                    // rebuilt from it here.
                    if (blast_accession) {
                        def json = file("${dir}/blast_ref_${blast_accession}/remote_blast_ref.json")
                        if (json.exists()) {
                            def seq = null
                            try {
                                seq = new groovy.json.JsonSlurper().parseText(json.text)?.sequence
                            } catch (Exception e) {
                                seq = null
                            }
                            if (seq) {
                                ref_fa = file("${workflow.workDir}/scaffold_join_redo/${id}_${blast_accession}_ref.fa")
                                ref_fa.parent.mkdirs()
                                ref_fa.text = ">${blast_accession}\n${seq}\n"
                            }
                        }
                    }
                }
                def missing = []
                if (fastas) {
                    def p = (fastas[0].fileName.toString() =~ /_assembly_(\d+)\.fasta$/)[0][1] as Integer
                    hits = RedoInputs.hits("${workflow.launchDir}/.sqlite".toString(), params.sqlReadRedoHits, id.toString(), p)
                } else missing << 'the assembly FASTA'
                if (!covs)   missing << 'the coverage statistics'
                // No accession is a different fault from an accession whose
                // cached reference is gone: nothing is missing from disk, the
                // sample simply never got a reference to join against.
                if (!ref_fa) {
                    missing << (blast_accession
                        ? 'the saved GenBank reference'
                        : 'a GenBank reference (none was ever chosen for this sample)')
                }
                // Hits committed by BLAST in an earlier run
                tuple(id, fastas ? fastas[0] : null, opts, join_scaffolds,
                      covs, ref_fa, hits, missing.join(', '), dir)
            }
            .branch { row ->
                ready:   row[7] == ''
                missing: true
            }
            .set { redo_rows }

        redo_rows.ready
            .map { id, fasta, opts, join_scaffolds, covs, ref_fa, hits, missing, dir ->
                tuple(id, fasta, opts, join_scaffolds, covs, ref_fa, hits) }
            .set { redo_input }

        // Missing published output is reported with a note, never dropped: a
        // redo request that silently disappears is the same bug this
        // workflow's state writes exist to fix. The write also clears
        // join_switch, so the request does not queue itself forever.
        redo_rows.missing
            .map { id, fasta, opts, join_scaffolds, covs, ref_fa, hits, missing, dir ->
                tuple('Redo join did not run because it is missing ' + andList(missing) +
                      ' (looked in ' + dir + ').\n' +
                      'The assembly settings may have been renamed or reassigned, ' +
                      'or the output folder moved.\nRun Assembly again for this sample.', id)
            }
            .sqlInsert(statement: params.sqlWriteJoinRedoMissing, db: 'sqlite')

        // Stamped with this run, so the run report lists them
        redo_db(redo.map { row -> tuple(row[0], 'stamp', '') })

        // One channel from here on, so nothing downstream (the join process, the
        // crash detection, the state writes) knows which route a sample took.
        input.mix(redo_input).set { join_in }

        scaffold_join(join_in)

        // A sample's search results are saved before its join outcome: the
        // normal route waits for its reference verdict, a join-only redo did
        // no search this run
        input
            .map { it -> tuple(it[0], true) }
            .join(held_saved.map { id -> tuple(id, true) })
            .map { id, a, b -> id }
            .mix(redo_input.map { it -> it[0] })
            .map { id -> tuple(id, true) }
            .set { search_saved }

        // Always-present mappings: clear stale rows and insert the fresh set
        // in one driver-side transaction (see write_scaffold_mappings).
        write_scaffold_mappings(
            scaffold_join.out.mappings
                .join(scaffold_join.out.junctions)
                .map { id, csv, junc -> tuple(id, csv.toString(), junc.toString()) }
        )
            .map { id -> tuple(id, true) }
            .set { mappings_saved }

        // Joined Path 0 row is emitted only when auto-join built it; the channel
        // is simply empty otherwise, so these branches are no-ops in that case.
        scaffold_join.out.row
            .map { id, row -> row }
            .splitCsv(header: true)
            .set { joined_rows }

        // waits for the search results: the row takes its reference from them
        joined_rows
            .map { r -> tuple(r.ID, r) }
            .join(search_saved)
            .map { id, r, saved -> tuple(r.ID, r.path, r.scaffold, r.topology, r.length, r.length_raw,
                              r.sequence, r.depth, r.gc, r.errors, r.ignore, r.edited, r.time_stamp,
                              SampleRows.contigHash(r.sequence, [] as Set),
                              r.ID, r.ID, r.ID) }
            .sqlInsert(statement: params.sqlUpsertJoined, db: 'sqlite', batchSize: 1)
            .map { r -> tuple(r[0], true) }
            .set { upsert_saved }

        // path>0 update never touches the path=0 joined row, so order vs the
        // upsert above does not matter. Driven off the (optional) joined row so
        // originals are ignored ONLY when a Path 0 was actually built.
        scaffold_join.out.row
            .map { id, row -> tuple(id) }
            .sqlInsert(statement: params.sqlIgnoreOriginals, db: 'sqlite', batchSize: 1)
            .map { r -> tuple(r[0], true) }
            .set { ignore_saved }

        // Independent of the state write below: disjoint columns on the same row.
        joined_rows
            .map { r -> tuple(r.length as Integer, r.ID) }
            .sqlInsert(statement: params.sqlWriteJoinedSummary, db: 'sqlite', batchSize: 1)
            .map { r -> tuple(r[1], true) }
            .set { summary_saved }

        // The joined unit's annotate row goes once the joined assembly rows, the
        // search results, and the contig mappings are saved; the joined state
        // goes after it
        upsert_saved
            .join(ignore_saved)
            .join(summary_saved)
            .join(mappings_saved)
            .map { id, a, b, c, d -> tuple(id, true) }
            .set { joined_companions }
        joined_rows
            .map { r -> tuple(r.ID, r) }
            .join(search_saved)
            .map { id, r, saved -> tuple(id, r) }
            .join(joined_companions, remainder: true)
            .filter { id, r, saved -> r != null }
            .map { id, r, saved -> tuple(r.ID, r.topology, r.length as Integer,
                                              (r.topology == 'circular') ? 'no' : 'yes',
                                              r.ID, r.ID, r.ID, params.ts) }
            .sqlInsert(statement: params.sqlSyncAnnotateJoin, db: 'sqlite', batchSize: 1)
            .map { r -> tuple(r[0], true) }
            .set { joined_saved }

        // Outcome -> state. Mapped by the status VALUE, never by the note text.
        scaffold_join.out.outcome
            .map { id, status_file, note_file ->
                def status = status_file.text.trim()
                def note   = note_file.text.trim()
                // joined and declined carry a note; an empty file clears any stale one.
                tuple(id, status, note ?: null)
            }
            .set { join_outcome }

        // "skipped" is split off because it is the one outcome that carries no
        // verdict about the sample, so it gets the non-destructive write.
        join_outcome
            .branch { id, status, note ->
                skipped: status == 'skipped'
                verdict: true
            }
            .set { outcome_ch }

        // Each outcome waits for what belongs with it; one whose companions
        // never arrive goes at the end of the stage, as before, but never
        // before its search results are saved
        outcome_ch.verdict
            .branch { id, status, note ->
                joined: status == 'joined'
                other:  true
            }
            .set { verdict_ch }

        // the note is wrapped so a null note is not read as a missing outcome
        verdict_ch.joined
            .map { id, status, note -> tuple(id, [note]) }
            .join(search_saved)
            .map { id, note, saved -> tuple(id, note) }
            .join(joined_saved, remainder: true)
            .mix(verdict_ch.other
                .map { id, status, note -> tuple(id, [note]) }
                .join(search_saved)
                .map { id, note, saved -> tuple(id, note) }
                .join(mappings_saved, remainder: true))
            .filter { id, note, saved -> note != null }
            .map { id, note, saved -> tuple(note[0], id) }
            .sqlInsert(statement: params.sqlWriteJoinDone, db: 'sqlite', batchSize: 1)

        outcome_ch.skipped
            .map { id, status, note -> tuple(id, true) }
            .join(search_saved)
            .map { id, skipped, saved -> tuple(id, true) }
            .join(mappings_saved, remainder: true)
            .filter { id, skipped, saved -> skipped }
            .map { id, skipped, saved -> tuple(id) }
            .sqlInsert(statement: params.sqlWriteJoinSkipped, db: 'sqlite', batchSize: 1)

        // Entered but produced no outcome file: the task crashed (errorStrategy
        // 'ignore' emits nothing). Same idiom as the ref-fetch failure detection.
        //
        // Unguarded on purpose. A redo arrives here mixed into the same channel
        // as a normal run, so this write CAN demote a sample that was at 2. That
        // is the intended outcome, not an oversight: the user asked for the join
        // to be redone, it crashed, and whatever is on disk for the sample may
        // now be inconsistent with what the database says. Reporting it as
        // failed is honest. Do not add a CASE guard here; sqlWriteJoinRedoMissing
        // leaves the state alone for a different reason (nothing ran, so nothing changed).
        join_in
            .map { it -> tuple(it[0], true) }
            .join(join_outcome.map { id, status, note -> tuple(id, true) }, remainder: true)
            .filter { id, entered, reported -> entered != null && reported == null }
            .map    { id, entered, reported -> tuple(params.joinCrashedMsg, id) }
            .sqlInsert(statement: params.sqlWriteJoinFailed, db: 'sqlite', batchSize: 1)

        // Never reached the join at all: an upstream step failed for the sample.
        // Without this the sample simply vanished from the channel and kept the
        // state 2 that the reference fetch had already written. Missing coverage
        // is Failed; a missing reference or hits only is noted.
        dropped
            .branch { id, missing, no_cov ->
                failed: no_cov
                no_ref: true
            }
            .set { dropped_by }

        // A searched sample's note was already saved before its Success
        // (joinNoRefWrite); this one covers the rest, such as a crashed search
        dropped_by.no_ref
            .map { id, missing, no_cov -> tuple(params.joinNoRefMsg, id) }
            .sqlInsert(statement: params.sqlWriteJoinNoRef, db: 'sqlite')

        dropped_by.failed
            .map { id, missing, no_cov ->
                tuple('Contigs were not joined: an earlier step failed, so the join was missing ' +
                      andList(missing) + '.\n' +
                      "Check this sample's assembly notes, then run the update again.", id)
            }
            .sqlInsert(statement: params.sqlWriteJoinFailed, db: 'sqlite', batchSize: 1)
}
