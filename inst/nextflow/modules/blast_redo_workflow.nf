// Search GenBank again: finished samples queued in the app (assemble.blast_switch
// = 1), and searches a killed run cut short (2, still In progress), are searched
// again from their published contigs without being assembled again.

// Columns by position: ID, assemble_opts, assemble_switch, blast_switch,
// run_blast (NULL with no blast_opts row), join_scaffolds, assembler,
// min_assembly_length, current path numbers
params.sqlReadBlastRedo = 'SELECT a.ID, a.assemble_opts, a.assemble_switch, a.blast_switch, b.run_blast, ' +
    'opts.join_scaffolds, opts.assembler, opts.min_assembly_length, ' +
    '(SELECT GROUP_CONCAT(DISTINCT p.path) FROM assemblies p WHERE p.ID = a.ID AND p.path > 0) ' +
    'FROM assemble a ' +
    'LEFT JOIN assemble_opts opts ON a.assemble_opts = opts.assemble_opts ' +
    'LEFT JOIN blast_opts b ON a.blast_opts = b.blast_opts ' +
    'WHERE a.blast_switch IN (1, 2) AND a.assemble_lock = 0'

// In progress, stamped with this run, with no reference and no [blast] or [ref]
// note. Every later outcome write is guarded on In progress, so this has to
// commit before the search starts.
params.sqlBlastRedoStart = "UPDATE assemble SET assemble_switch = 4, blast_switch = 2, time_stamp = ?, " +
    "blast_accession = NULL, blast_accession_auto = NULL, blast_species = NULL, blast_pident = NULL, " +
    "blast_qcovs = NULL, blast_evalue = NULL, blast_lineage = NULL, poor_blast_ref = NULL, join_notes = NULL, " +
    "assemble_notes = RTRIM(SUBSTR(COALESCE(assemble_notes, ''), 1, MIN(" +
    "INSTR(COALESCE(assemble_notes, '') || '[blast]', '[blast]'), " +
    "INSTR(COALESCE(assemble_notes, '') || '[ref]', '[ref]')) - 1), '; ') " +
    "WHERE ID = ? AND assemble_lock = 0 AND " +
    "((blast_switch = 1 AND assemble_switch IN (2, 3)) OR (blast_switch = 2 AND assemble_switch = 4))"

// The contigs' last hits and candidate references. A scaffold or consensus
// (path 0) keeps the hit it took over when it was built.
params.sqlBlastRedoContigs = 'UPDATE assemblies SET blast_accession = NULL, blast_species = NULL, ' +
    'blast_pident = NULL, blast_qcovs = NULL, blast_evalue = NULL, blast_lineage = NULL WHERE ID = ? AND path > 0'
params.sqlBlastRedoCandidates = 'DELETE FROM blast_ref_candidates WHERE ID = ?'

// The new hit replaces a reference chosen by hand
params.sqlBlastRedoOverride = 'DELETE FROM blast_ref_override WHERE ID = ?'

params.sqlBlastRedoClear = 'UPDATE assemble SET blast_switch = NULL WHERE ID = ?'

params.sqlBlastRedoRefused = "UPDATE assemble SET " +
    "assemble_switch = CASE WHEN assemble_switch = 4 THEN 3 ELSE assemble_switch END, blast_switch = NULL, " +
    "assemble_notes = CASE WHEN RTRIM(SUBSTR(COALESCE(assemble_notes, ''), 1, " +
    "INSTR(COALESCE(assemble_notes, '') || '[blast]', '[blast]') - 1), '; ') = '' THEN ? " +
    "ELSE RTRIM(SUBSTR(COALESCE(assemble_notes, ''), 1, " +
    "INSTR(COALESCE(assemble_notes, '') || '[blast]', '[blast]') - 1), '; ') || '; ' || ? END " +
    "WHERE ID = ? AND blast_switch IN (1, 2)"

params.blastRedoRefusedMsg = "[blast] Search GenBank again did not run: <reason>. Nothing was changed."

// Samples entering the join-only redo route, so the run report lists them
params.sqlRedoStamp = 'UPDATE assemble SET time_stamp = ? WHERE ID = ?'

params.sqlBlastRedoSearched = 'SELECT ID FROM assemble WHERE blast_switch = 2 AND time_stamp = ? ORDER BY ID'

params.sqlBlastRedoInterrupted = "UPDATE assemble SET assemble_switch = 3, blast_switch = 1, " +
    "assemble_notes = COALESCE(NULLIF(RTRIM(SUBSTR(COALESCE(assemble_notes, ''), 1, " +
    "INSTR(COALESCE(assemble_notes, '') || '[blast]', '[blast]') - 1), '; '), '') || '; ', '') || " +
    "'[blast] The GenBank search was stopped before it finished, so this sample has no GenBank reference. " +
    "It is queued again and runs on the next update.' " +
    "WHERE blast_switch = 2 AND assemble_switch = 4 AND time_stamp = ?"

params.sqlBlastRedoFinished = 'UPDATE assemble SET blast_switch = NULL WHERE blast_switch = 2 AND assemble_switch IN (2, 3)'

// Rows changed by one statement
def redoUpdate(conn, String sql, List args) {
    conn.prepareStatement(sql).withCloseable { st ->
        args.eachWithIndex { v, i -> st.setObject(i + 1, v instanceof CharSequence ? v.toString() : v) }
        st.executeUpdate()
    }
}

// One sample's write, committed before anything downstream of it runs.
// start: emits started = true only when the guarded update changed the row, so
// a sample locked or reset after launch drops out.
process redo_db {

    executor 'local'
    // No `opts` input: set these so the config's opts-based defaults are not evaluated
    cpus 1
    memory 1.GB
    maxForks 1
    cache false
    errorStrategy 'ignore'
    tag "${id}"

    input:
    tuple val(id), val(action), val(note)

    output:
    tuple val(id), val(started)

    exec:
    started = false
    AutoPick.connect("${workflow.launchDir}/.sqlite".toString()).withCloseable { conn ->
        AutoPick.exec(conn, 'PRAGMA busy_timeout=60000')
        conn.autoCommit = false
        def ts = params.ts as Long
        if (action == 'start') {
            started = redoUpdate(conn, params.sqlBlastRedoStart, [ts, id]) == 1
            if (started) {
                redoUpdate(conn, params.sqlBlastRedoContigs, [id])
                redoUpdate(conn, params.sqlBlastRedoCandidates, [id])
                redoUpdate(conn, params.sqlBlastRedoOverride, [id])
            }
        } else if (action == 'clear') {
            redoUpdate(conn, params.sqlBlastRedoClear, [id])
        } else if (action == 'refuse') {
            redoUpdate(conn, params.sqlBlastRedoRefused, [note, note, id])
        } else if (action == 'stamp') {
            redoUpdate(conn, params.sqlRedoStamp, [ts, id])
        }
        // closing without a commit rolls back
        conn.commit()
    }
}

// End of run: lists this run's searches, then puts an interrupted one back to
// Failed and queued, and clears the flag of finished ones
def blastRedoFinish(String db, long ts) {
    AutoPick.connect(db).withCloseable { conn ->
        AutoPick.exec(conn, 'PRAGMA busy_timeout=60000')
        def ids = AutoPick.rows(conn, params.sqlBlastRedoSearched, [ts]).collect { r -> r.ID }
        conn.autoCommit = false
        AutoPick.exec(conn, params.sqlBlastRedoInterrupted, [ts])
        AutoPick.exec(conn, params.sqlBlastRedoFinished)
        conn.commit()
        ids
    }
}

workflow BLAST_REDO {
    main:
        def out = "${workflow.launchDir}/${params.publishDir}"
        channel.fromQuery(params.sqlReadBlastRedo, db: 'sqlite')
            .map { row ->
                def (id, opts, state, flag, run_blast, join, assembler, min_len, paths) = row
                id = id.toString()
                // Searched: queued at Success or Failed, or cut short at In progress.
                // Anything else is moot (null): the assembly searches, or a killed
                // run had already finished it.
                def due = ((flag as Integer) == 1 && (state as Integer) in [2, 3]) ||
                          ((flag as Integer) == 2 && (state as Integer) == 4)
                def (fastas, covs) = due ? RedoInputs.files(workflow.launchDir.toString(), params.publishDir.toString(),
                                                            id, "${opts}", paths?.toString()) : [[], []]
                def lens = fastas.collect { f -> RedoInputs.lengths(f) }
                def min = (min_len == null) ? 500 : (min_len as Integer)
                def why = null
                if (due) {
                    why = ''
                    if (assembler == 'Auto') why = 'this multi-method sample has no result picked'
                    else if (!fastas) why = "the assembly files are not on disk (looked in ${out}/${id}/assemble/${opts})"
                    else if ((run_blast as Integer) != 1) why = "BLAST is turned off in this sample's BLAST options"
                    else if (!lens.flatten().any { n -> n >= min }) why = 'no contig reaches the minimum assembly length'
                }
                // join-eligible as in a normal run: one path in more than one contig
                tuple(id, "${opts}".toString(), join == null ? 0 : (join as Integer), fastas, covs,
                      fastas.size() == 1 && lens[0].size() > 1, why?.toString())
            }
            .branch { row ->
                moot:    row[6] == null
                refused: row[6]
                search:  true
            }
            .set { redo_rows }

        redo_rows.moot
            .map { row -> tuple(row[0], 'clear', '') }
            .mix(redo_rows.refused
                .map { row -> tuple(row[0], 'refuse', params.blastRedoRefusedMsg.replace('<reason>', row[6])) })
            .mix(redo_rows.search
                .map { row -> tuple(row[0], 'start', '') })
            .set { db_actions }

        redo_db(db_actions)

        // (id, opts, join_scaffolds, fastas, covs, joinable)
        redo_db.out
            .filter { _id, started -> started }
            .join(redo_rows.search.map { row -> row[0..5] })
            .map { row -> [row[0]] + row[2..6] }
            .set { started_ch }

        started_ch
            .filter { row -> row[5] }
            .set { join_ch }

    emit:
        blast_in      = started_ch.map { row -> tuple(row[0], row[3], row[1], true) }
        join_eligible = join_ch.map { row -> tuple(row[0], row[3][0], row[1], row[2]) }
        cov_files     = join_ch.filter { row -> row[4] }.map { row -> tuple(row[0], row[4]) }
        join_expected = join_ch.map { row -> row[0] }
        join_flag     = started_ch.map { row -> tuple(row[0], row[5]) }
}
