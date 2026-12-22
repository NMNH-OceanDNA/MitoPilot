import groovy.json.JsonSlurper

include {blast_ref_fetch; blast_ref_stamp} from './blast_ref_fetch.nf'
include {joinNoRefWrite} from './scaffold_join_workflow.nf'

// Strip BOTH [blast] and [ref] tagged segments from assemble_notes. Used on
// the success path so stale failure messages from prior -resume attempts are
// removed when a sample reaches state=2.
def stripBlastAndRefTagsSql() {
    def stripBlast = "RTRIM(" +
        "CASE WHEN INSTR(COALESCE(assemble_notes,''), '[blast]') > 0 " +
            "THEN SUBSTR(COALESCE(assemble_notes,''), 1, INSTR(COALESCE(assemble_notes,''), '[blast]') - 1) " +
            "ELSE COALESCE(assemble_notes,'') END" +
    ", '; ')"
    return "RTRIM(" +
        "CASE WHEN INSTR(${stripBlast}, '[ref]') > 0 " +
            "THEN SUBSTR(${stripBlast}, 1, INSTR(${stripBlast}, '[ref]') - 1) " +
            "ELSE ${stripBlast} END" +
    ", '; ')"
}

params.refFetchFailedMsg = "No GenBank reference: BLAST matched <accession>, but its sequence could not be downloaded from NCBI. Without a reference, the contigs are not joined into a scaffold, and annotation skips the comparison with a reference and the orientation by a reference. The contigs are kept and can be locked and annotated as they are. A failed download is often a short NCBI outage; the run report lists every sample it affected. To try the download again, use Search GenBank again; the assembly is kept."

params.sqlWriteBlastLineage = 'UPDATE assemble SET blast_lineage = ? WHERE ID = ?'
// Per-scaffold lineage: keyed on (ID, path, scaffold). The scaffold->accession
// map comes from BLAST_GENBANK in-memory, not from assemblies.blast_accession,
// which may not be saved yet. Each scaffold gets the lineage of the ref
// fetched for ITS OWN accession (not the sample top hit), so multi-scaffold
// samples with hits to different taxa keep distinct per-scaffold lineages.
params.sqlWriteBlastLineageScaffold = 'UPDATE assemblies SET blast_lineage = ? WHERE ID = ? AND path = ? AND scaffold = ?'

params.sqlWriteBlastRef = '''INSERT OR REPLACE INTO blast_ref_annotations
    (accession, gene, type, pos1, pos2, direction, ref_length, partial_start, partial_stop, time_stamp)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)'''

// time_stamp is the run that first stored the reference: it keys the cached
// download (BlastRefs.key), so a later write must not move it
params.sqlWriteRefSeq = 'INSERT INTO blast_ref_sequences ' +
    '(accession, sequence, ref_length, genetic_code, lineage, topology, time_stamp) ' +
    'VALUES (?, ?, ?, ?, ?, ?, ?) ' +
    'ON CONFLICT(accession) DO UPDATE SET sequence = excluded.sequence, ref_length = excluded.ref_length, ' +
    'genetic_code = excluded.genetic_code, lineage = excluded.lineage, topology = excluded.topology'

// Written when the top-hit reference could not be downloaded: Success with the
// [ref] note naming the accession (message, accession, ID bound), promoted from
// 4 only. Guarded WHERE assemble_switch IN (3, 4) so a row the scaffold join
// already set to 3 (coverage missing, either commit order) still gets the note.
// blast_lineage is the previous run's: only a good fetch writes it.
params.sqlWriteBlastRefFetchFailed = "UPDATE assemble SET " +
    "assemble_switch = CASE WHEN assemble_switch = 4 THEN 2 ELSE assemble_switch END, " +
    "assemble_notes = COALESCE(NULLIF(RTRIM(SUBSTR(COALESCE(assemble_notes, ''), 1, " +
    "INSTR(COALESCE(assemble_notes, '') || '[ref]', '[ref]') - 1), '; '), '') || '; ', '') || '[ref] ' || REPLACE(?, '<accession>', ?), " +
    "poor_blast_ref = 'failed', blast_lineage = NULL " +
    "WHERE ID = ? AND assemble_switch IN (3, 4)"

// Mark state=2 (WF1 complete), poor_blast_ref='good' on top-hit ref fetch success.
// Strips stale [blast]/[ref] failure note segments but preserves assembly warnings
// (e.g. 'Assembly is in 3 contigs.'). Guarded WHERE assemble_switch = 4.
params.sqlWriteBlastRefGood = "UPDATE assemble SET " +
    "assemble_switch = 2, " +
    "poor_blast_ref = 'good', " +
    "assemble_notes = ${stripBlastAndRefTagsSql()} " +
    "WHERE ID = ? AND assemble_switch = 4"

// Same, minus the state promotion, for IDs withheld because a later step (the
// scaffold join) owns their final state. NOT guarded on assemble_switch: this
// statement never writes assemble_switch, so it cannot resurrect a terminal row,
// and the scaffold join may already have written 2 or 3 for this sample by the
// time it lands. Guarding on 4 would silently drop the reference verdict in that
// ordering, which is the whole point of splitting the statement.
params.sqlWriteBlastRefGoodHeld = "UPDATE assemble SET " +
    "poor_blast_ref = 'good', " +
    "assemble_notes = ${stripBlastAndRefTagsSql()} " +
    "WHERE ID = ?"

def partialFlag(v) {
    return v?.isLong() ? v.toLong() : 0L
}

// One sample's reference rows in one transaction: sequences (sqlWriteRefSeq),
// top-hit lineage (sqlWriteBlastLineage), contig lineages
// (sqlWriteBlastLineageScaffold), and the join note of a sample left with no
// reference. Emits the ID once committed.
process write_ref_rows {

    executor 'local'
    cpus 1
    memory 1.GB
    maxForks 1
    cache false
    errorStrategy 'ignore'
    tag "${row[0]}"

    input:
    val(row)        // [id, sequence rows, top lineage rows, contig lineage rows, no reference to join with]

    output:
    val(id)

    exec:
    id = row[0]
    AutoPick.connect("${workflow.launchDir}/.sqlite".toString()).withCloseable { conn ->
        AutoPick.exec(conn, 'PRAGMA busy_timeout=60000')
        conn.autoCommit = false
        try {
            row[1].each { r -> AutoPick.exec(conn, params.sqlWriteRefSeq, r.collect { v -> v instanceof CharSequence ? v.toString() : v }) }
            row[2].each { r -> AutoPick.exec(conn, params.sqlWriteBlastLineage, r.collect { v -> v instanceof CharSequence ? v.toString() : v }) }
            row[3].each { r ->
                def n = AutoPick.exec(conn, params.sqlWriteBlastLineageScaffold, r.collect { v -> v instanceof CharSequence ? v.toString() : v })
                // the contig rows are saved before the search starts
                if (n == 0) throw new RuntimeException("contig ${r[1]}.${r[2]}.${r[3]} is not in the project database")
            }
            if (row[4]) {
                def w = joinNoRefWrite(id.toString())
                AutoPick.exec(conn, w[0], w[1])
            }
            conn.commit()
        } catch (Exception e) {
            conn.rollback()
            throw e
        }
    }
}

workflow BLAST_REF_FETCH {
    take:
        // input: tuple(id, blast_accession, blast_species, blast_evalue, opts_id, is_top)
        input
        // sample_scaffolds: tuple(id, [[path, scaffold, accession], ...]), every real
        // scaffold hit of a sample, once all its paths are searched
        sample_scaffolds
        // ref_batches: tuple(id, opts_id, [accessions], top, fresh) - one per-sample fetch batch
        ref_batches
        // join_flags: tuple(id, withheld) for every searched sample; withheld
        // samples' state 2 promotion is owned by a later step (the scaffold
        // join), so they stay at 4 here and the join reports the real outcome.
        // A sample with no flag is promoted at the end of the stage. Pass
        // channel.empty() when nothing follows the fetch.
        join_flags
        // hit_saved: IDs whose top hit is saved (BLAST_GENBANK)
        hit_saved

    main:
        // Each sample's top hit, named in the note when its download fails
        input
            .filter { id, accession, species, evalue, opts_id, is_top -> is_top }
            .map    { id, accession, species, evalue, opts_id, is_top -> tuple(id, accession) }
            .set { all_top_ids }

        // Per-sample reference fetch. ref_batches streams per sample from
        // BLAST_GENBANK, so a sample's fetch starts as soon as ITS blast finishes
        // and re-runs independently. Accessions are deduped WITHIN a sample; a
        // reference shared by two samples is fetched once per sample (idempotent
        // DB writes) - the trade for per-sample rerun.
        // Each task emits its per-accession ref_<accession>/ dirs, keyed by
        // (id, accession) so the stamp step fans back to the right sample.
        // The cache key: this run's time stamp for Search GenBank again or when
        // the top hit has no usable copy stored in the project (so a missed top
        // hit is tried again), else the time that copy was stored (so an
        // unchanged sample replays its download), plus the last run whose
        // download gave this sample nothing (so that is not replayed).
        def db = "${workflow.launchDir}/.sqlite".toString()
        def stored_base = "${workflow.workDir}/stored_refs".toString()
        def missed_base = "${workflow.workDir}/missed_refs".toString()
        ref_batches
            .map { id, opts_id, accs, top, fresh ->
                tuple(id, opts_id, accs, fresh ?: BlastRefs.key(db, top, stored_base, params.ts.toString()) +
                                               BlastRefs.missedIn(missed_base, id.toString())) }
            .set { fetch_batches }
        blast_ref_fetch(fetch_batches).set { fetched_dirs }

        // A reference the download missed falls back to the copy already stored
        // in the project (a crashed task's sample, once every fetch is done).
        // Looked up here, not at the start of the run.
        ref_batches
            .map { id, opts_id, accs, _top, _fresh -> tuple(id, opts_id, accs) }
            .join(fetched_dirs, remainder: true)
            .map { id, opts_id, accs, dirs ->
                def got = (dirs == null) ? [] : ((dirs instanceof List) ? dirs : [dirs])
                if (!got) BlastRefs.missed(missed_base, id.toString(), params.ts.toString())
                def list = BlastRefs.fill(db, accs, got, stored_base)
                if (list.size() > got.size())
                    log.info "[blast_ref_fetch] ${id}: download failed for " +
                        list.drop(got.size()).collect { it.fileName.toString() - 'ref_' }.join(', ') +
                        ", using the copy stored in the project"
                tuple(id, list)
            }
            .set { sample_dirs }
        sample_dirs
            .flatMap { id, list ->
                list.collect { d ->
                    def acc = d.name.replaceFirst(/^ref_/, '')
                    tuple(tuple(id, acc),
                          file("${d}/blast_ref_annotations.csv"),
                          file("${d}/blast_ref_sequence.txt"),
                          file("${d}/blast_ref_genetic_code.txt"),
                          file("${d}/remote_blast_ref.json"),
                          list.size())
                }
            }
            .set { fetched }
        // fetched: tuple([id, accession], csv_file, seq_file, gc_file, json_file, references of the sample)
        fetched.map { key, csv, seq, gc, json, n -> tuple(key[0], n) }.unique().set { n_refs }

        // Join each sample's fetched files back to its per-(sample, accession) BLAST
        // metadata (species, evalue, is_top) for blast_ref_stamp.
        input
            .map { id, accession, species, evalue, opts_id, is_top ->
                tuple(tuple(id, accession), species, evalue, opts_id, is_top) }
            .combine(fetched.map { key, csv, seq, gc, json, n -> tuple(key, csv, seq, gc, json) }, by: 0)
            .map { key, species, evalue, opts_id, is_top, csv_file, seq_file, gc_file, json_file ->
                tuple(key[0], key[1], species, evalue, opts_id, is_top, csv_file, seq_file, gc_file, json_file) }
            .set { stamp_input }

        blast_ref_stamp(stamp_input).set { ref_out }
        // ref_out: tuple(id, accession, is_top, csv_file, seq_file, gc_file, json_file)

        // Parse annotations CSV for EVERY fetched accession (not just the top hit),
        // keyed by accession. The picker in the annotate-details synteny plot loads
        // annotations for whichever candidate the user selects. Writes for the same
        // accession across samples are idempotent (INSERT OR REPLACE by accession).
        ref_out
            .flatMap { id, accession, is_top, csv_file, seq_file, gc_file, json_file ->
                def ts = java.time.Instant.now().getEpochSecond()
                csv_file.splitCsv(header: true, quote: '"')
                    .findAll { it.pos1?.isLong() && it.pos2?.isLong() && it.ref_length?.isLong() }
                    .collect { tuple(accession, it.gene, it.type, it.pos1.toLong(), it.pos2.toLong(), it.direction,
                                     it.ref_length.toLong(), partialFlag(it.partial_start), partialFlag(it.partial_stop), ts) }
            }
            // Large batch: at the default 10 rows this writer commits hundreds of
            // times back to back and starves the other writers past busy_timeout.
            .sqlInsert(statement: params.sqlWriteBlastRef, db: 'sqlite', batchSize: 1000)

        // Per reference: lineage, and its blast_ref_sequences row (sqlWriteRefSeq
        // placeholders) when the download has a sequence. Every candidate
        // accession keeps its lineage for the app's "All BLAST Hits" view.
        ref_out
            .map { id, accession, is_top, csv_file, seq_file, gc_file, json_file ->
                def seq = seq_file.text.trim()
                def lineage = null
                def topology = null
                try {
                    def j = new JsonSlurper().parse(json_file)
                    lineage = j?.lineage ?: null
                    topology = j?.topology ?: null
                } catch (ignored) { lineage = null; topology = null }
                def gc_str = gc_file.text.trim()
                def gc = gc_str.isInteger() ? gc_str.toInteger() : 2
                tuple(id, accession, is_top, lineage,
                      seq ? [accession, seq, seq.length() as Long, gc, lineage, topology, params.ts as Long] : null)
            }
            .set { ref_info }

        // Every reference of a sample, once all are stamped, at once when there
        // is none: (id, [[accession], [is_top], [lineage], [sequence row or null]])
        ref_info
            .combine(n_refs, by: 0)
            .map { id, accession, is_top, lineage, seq_row, n -> tuple(groupKey(id, n), accession, is_top, lineage, seq_row) }
            .groupTuple(remainder: true)
            .map { key, accs, tops, lins, seq_rows -> tuple(key.getGroupTarget(), [accs, tops, lins, seq_rows]) }
            .mix(sample_dirs
                .filter { id, list -> !list }
                .map { id, list -> tuple(id, [[], [], [], []]) })
            .set { some_refs }
        // Every sample once; one whose stamping failed throughout has no
        // references either, known when the stage ends
        sample_dirs
            .map { id, list -> tuple(id, true) }
            .join(some_refs, remainder: true)
            .filter { id, sent, refs -> sent }
            .map { id, sent, refs -> tuple(id, refs ?: [[], [], [], []]) }
            .set { sample_refs }

        // One transaction per sample: its reference sequences, the top-hit
        // lineage on the assemble row, and each contig's lineage from the
        // accession that contig hit (top or not), so contigs that hit
        // different taxa keep their own lineage. Every sample gets one, so its
        // final state can wait for it.
        sample_refs
            .combine(sample_scaffolds, by: 0)
            .map { id, refs, rows -> tuple(id, refs + [rows]) }
            .join(join_flags, remainder: true)
            .filter { id, refs, joinable -> refs != null }
            .map { id, refs, joinable ->
                def (accs, tops, lins, seq_rows, rows) = refs
                def lin = [:]
                accs.eachWithIndex { a, i -> if (lins[i]) lin[a] = lins[i] }
                def top = accs.indices.findAll { i -> tops[i] && lins[i] }.collect { i -> [lins[i], id] }
                [id, seq_rows.findAll { r -> r }, top,
                 rows.findAll { r -> lin[r[2]] }.collect { r -> [lin[r[2]], id, r[0], r[1]] },
                 joinable == true && !tops.any { t -> t }]
            }
            .set { ref_rows }
        write_ref_rows(ref_rows)
            .map { id -> tuple(id, true) }
            .set { ref_rows_saved }

        // A sample's Success needs its top hit, search rows, and reference rows saved
        hit_saved
            .map { id -> tuple(id, true) }
            .join(ref_rows_saved)
            .map { id, a, b -> tuple(id, true) }
            .set { companions_saved }

        ref_out
            .filter { id, accession, is_top, csv_file, seq_file, gc_file, json_file -> is_top }
            .map    { id, accession, is_top, csv_file, seq_file, gc_file, json_file -> tuple(id, true) }
            .set { succeeded_top_ids }

        // Mark poor_blast_ref = 'good' for IDs whose top-hit ref fetch succeeded.
        // Withheld IDs are skipped: for them WF1 is not finished when the
        // reference lands, and promoting here is what used to report a failed
        // scaffold join as a success.
        succeeded_top_ids
            .join(join_flags, remainder: true)
            .filter { id, success_flag, withhold_flag -> success_flag != null }
            .branch { id, success_flag, withhold_flag ->
                held:  withhold_flag == true
                ready: true
            }
            .set { ref_good }

        // Released once the sample's companions are saved; never without them
        ref_good.ready
            .map { id, success_flag, withhold_flag -> tuple(id, true) }
            .join(companions_saved)
            .map { id, ready, saved -> tuple(id) }
            .sqlInsert(statement: params.sqlWriteBlastRefGood, db: 'sqlite', batchSize: 1)

        // Withheld IDs still get poor_blast_ref and the note cleanup; only the
        // state promotion is left to the step that owns it. Same gate, so the
        // join's state write (which waits for this one) comes after them too.
        ref_good.held
            .map { id, success_flag, withhold_flag -> tuple(id, true) }
            .join(companions_saved)
            .map { id, held, saved -> tuple(id) }
            .sqlInsert(statement: params.sqlWriteBlastRefGoodHeld, db: 'sqlite', batchSize: 1)
            .map { r -> r[0] }
            .set { held_saved }

        // The top hit has no usable reference: released once the sample's
        // companions, its join note among them, are saved; never without them
        all_top_ids
            .join(sample_refs.filter { id, refs -> !refs[1].any { t -> t } })
            .join(companions_saved)
            .map    { id, accession, refs, saved -> tuple(params.refFetchFailedMsg, accession, id) }
            .sqlInsert(statement: params.sqlWriteBlastRefFetchFailed, db: 'sqlite', batchSize: 1)

    emit:
        // Per-ID top-hit reference sequence file, for reference-guided scaffold join.
        ref_seq = ref_out
            .filter { id, accession, is_top, csv_file, seq_file, gc_file, json_file -> is_top }
            .map    { id, accession, is_top, csv_file, seq_file, gc_file, json_file ->
                        tuple(id, seq_file) }
        // Every fetched reference: (id, accession, sequence file, JSON with topology).
        ref_files = ref_out
            .map    { id, accession, is_top, csv_file, seq_file, gc_file, json_file ->
                        tuple(id, accession, seq_file, json_file) }
        // IDs whose withheld reference verdict is saved, after their companions
        held_saved
}
