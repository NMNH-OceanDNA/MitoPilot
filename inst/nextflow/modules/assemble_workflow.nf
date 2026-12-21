include {assemble; archive_contigs} from './assemble.nf'
include { assemble as assemble_auto_GetOrganelle; assemble as assemble_auto_MitoFinder; assemble as assemble_auto_MitoZ } from './assemble.nf'

// An NCBI nucleotide accession is downloaded from GenBank inside the task, so
// it must not be staged as a file. Keep this pattern identical to .mtr_acc_re
// in R/map_to_ref_refs.R.
def isMaptorefAccession(v) {
    (v ?: '').toString().trim() ==~ '(?i)^[A-Z]{1,2}_?[0-9]{5,9}(\\.[0-9]{1,3})?$'
}

// LEFT JOIN so a missing/NULL blast_opts still flows through (coalesced to
// run_blast=1 below). ASSEMBLE uses run_blast to finalize state=2 directly
// for run_blast=0 samples.
params.sqlRead =  'SELECT a.ID, a.assemble_opts, opts.cpus, opts.memory, ' +
                  'opts.seeds_db, opts.labels_db, opts.getOrganelle, opts.assembler, ' +
                  'opts.mitofinder_db, opts.mitofinder, s.genetic_code, ' +
                  'opts.max_paths, opts.max_scaffolds, opts.min_assembly_length, ' +
                  'b.run_blast, opts.join_scaffolds, ' +
                  'a.join_switch, a.assemble_switch, a.blast_accession, ' +
                  // Per-sample reference; a value on the set is not read.
                  "NULLIF(TRIM(a.maptoref_ref), ''), " +
                  'opts.maptoref, opts.maptoref_consensus, ' +
                  'opts.maptoref_iter, a.maptoref_topology, opts.maptoref_mapper, ' +
                  'opts.mitoz, opts.mitoz_clade, ' +
                  // Current path numbers, so a join redo reads only these files
                  '(SELECT GROUP_CONCAT(DISTINCT p.path) FROM assemblies p WHERE p.ID = a.ID AND p.path > 0) ' +
                  'FROM assemble a ' +
                  'JOIN assemble_opts opts ' +
                  'ON a.assemble_opts = opts.assemble_opts ' +
                  'JOIN samples s ' +
                  'ON a.ID = s.ID ' +
                  'LEFT JOIN blast_opts b ' +
                  'ON a.blast_opts = b.blast_opts ' +
                  'WHERE (a.assemble_switch IN (1, 4) OR a.join_switch = 1) ' +
                  'AND a.assemble_lock = 0'

// A join-only redo the redo path deliberately does not service (the sample is
// being re-assembled by this same run, so the normal route runs its join). The
// flag has to be resolved anyway: nothing else clears it if the re-assembly ends
// single-scaffold or fails, and a stuck 1 makes every later run admit a no-op
// row and the app's Update modal report work that can never be done.
//
// This is NOT the second competing clearing write the spec warns against. That
// warning is about a second write racing the outcome write for the SAME sample:
// this statement touches one column, writes the same NULL that the outcome write
// would, is therefore order-independent and idempotent, and never touches
// assemble_switch or join_notes.
params.sqlClearJoinSwitch = 'UPDATE assemble SET join_switch = NULL WHERE ID = ?'

params.sqlDeleteAssemblies =  'DELETE FROM assemblies WHERE ID = ? AND time_stamp != ?'

// Upsert, NOT `INSERT OR REPLACE`: REPLACE is delete-then-insert, so every column
// missing from the list below is reset to NULL, including all six blast_* plus
// depth/gc/errors/edit_positions. That is a live data-loss race, not a
// theoretical one: nf-sqldb's InsertHandler batches (default 10 rows) and commits
// per batch with autocommit off, so this channel and the per-scaffold BLAST
// UPDATE in blast_genbank_workflow.nf commit in an order nothing guarantees. When
// a sample's assemblies row lands in a later batch than its BLAST update, the
// REPLACE silently wipes the committed hit. Observed on one sample of 14.
// DO UPDATE touches only the columns this channel owns, so commit order stops
// mattering. Same placeholder arity as before, so callers are unchanged.
// Column notes for the DO UPDATE below:
//   depth/gc/errors/edit_positions/blast_lineage describe the OLD sequence this
//   row is replacing, so they are cleared. INSERT OR REPLACE cleared them as a
//   side effect; an upsert has to say so. Stale edit_positions is the worst of
//   them, since the app would highlight edits at coordinates in a sequence that
//   no longer exists. depth/gc/errors are recomputed by coverage, and
//   blast_lineage is rewritten by BLAST_REF_FETCH later in the run.
//   The blast_* hit is kept ONLY when the existing row carries this run's
//   time_stamp, which is the point of the upsert: the BLAST channel may commit
//   first. A row still holding a previous run's time_stamp describes a
//   superseded assembly, so its hit is cleared exactly as REPLACE used to.
// No SQL `--` comments inside the statement: if the string is ever flattened,
// everything after one would be silently commented out.
params.sqlWriteAssemblies = '''INSERT INTO assemblies
    (ID, path, scaffold, length, length_raw, topology, time_stamp, sequence, ignore, edited)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, 0)
    ON CONFLICT(ID, path, scaffold) DO UPDATE SET
      length     = excluded.length,
      length_raw = excluded.length_raw,
      topology   = excluded.topology,
      time_stamp = excluded.time_stamp,
      sequence   = excluded.sequence,
      ignore     = excluded.ignore,
      edited     = 0,
      depth          = NULL,
      gc             = NULL,
      errors         = NULL,
      edit_positions = NULL,
      blast_lineage  = NULL,
      blast_accession = CASE WHEN assemblies.time_stamp = excluded.time_stamp
                             THEN assemblies.blast_accession ELSE NULL END,
      blast_species   = CASE WHEN assemblies.time_stamp = excluded.time_stamp
                             THEN assemblies.blast_species ELSE NULL END,
      blast_pident    = CASE WHEN assemblies.time_stamp = excluded.time_stamp
                             THEN assemblies.blast_pident ELSE NULL END,
      blast_qcovs     = CASE WHEN assemblies.time_stamp = excluded.time_stamp
                             THEN assemblies.blast_qcovs ELSE NULL END,
      blast_evalue    = CASE WHEN assemblies.time_stamp = excluded.time_stamp
                             THEN assemblies.blast_evalue ELSE NULL END'''

params.sqlWriteAssemble =   'UPDATE assemble SET paths=?, scaffolds=?, length=?, topology=?, ' +
                            'assemble_switch=?, assemble_notes=?, time_stamp=?, poor_blast_ref=NULL, join_notes=NULL WHERE ID=?'

// Auto samples: same columns as sqlRead, one row per (sample, non-Auto option
// set); it[1] is the option set, it[-2] the sample's Auto set, it[-1] its
// member list. Rows for sets that are not members are dropped in Groovy.
params.sqlReadAutoMembers = params.sqlRead.substring(0, params.sqlRead.indexOf('FROM assemble a'))
    .replace('SELECT a.ID, a.assemble_opts,', 'SELECT a.ID, opts.assemble_opts,') +
    ', auto.assemble_opts, auto.auto_members ' +
    'FROM assemble a ' +
    'JOIN assemble_opts auto ON a.assemble_opts = auto.assemble_opts ' +
    "JOIN assemble_opts opts ON opts.assembler IN ('GetOrganelle', 'MitoFinder', 'MitoZ') " +
    'JOIN samples s ON a.ID = s.ID ' +
    'LEFT JOIN blast_opts b ON a.blast_opts = b.blast_opts ' +
    "WHERE auto.assembler = 'Auto' AND a.assemble_switch IN (1, 4) AND a.assemble_lock = 0"

// Sets with "Keep all contigs" on: name, the options their assembler ran with, its databases
params.sqlReadKeepContigs = "SELECT assemble_opts, " +
    "CASE assembler WHEN 'GetOrganelle' THEN getOrganelle WHEN 'MitoFinder' THEN mitofinder ELSE mitoz END, " +
    "CASE assembler WHEN 'GetOrganelle' THEN seeds_db || '; ' || labels_db WHEN 'MitoFinder' THEN mitofinder_db ELSE '' END " +
    "FROM assemble_opts WHERE keep_contigs = 1"

params.sqlWriteAutoCandidate = 'INSERT INTO auto_candidates (ID, assemble_opts, block, status, notes, time_stamp) ' +
    'VALUES (?, ?, ?, ?, ?, ?) ON CONFLICT(ID, assemble_opts) DO UPDATE SET ' +
    'block = excluded.block, status = excluded.status, notes = excluded.notes, time_stamp = excluded.time_stamp, keep = NULL'

params.sqlDeleteAutoCandidates = 'DELETE FROM auto_candidates WHERE ID = ? AND time_stamp != ?'

// One assemble input tuple from a sqlRead-shaped row. path_offset is added only
// for Auto members, so an ordinary sample's options map is unchanged.
def asmOpts(it, maptoref_placeholder, path_offset = 0) {
    def opts = [
        cpus: it[2],                                            // cpus
        memory: it[3],                                          // memory
        getOrganelle: it[6],                                    // getOrganelle options
        mitofinder: it[9],                                      // mitofinder options
        assembler: it[7],                                       // assembler
        maptoref: (it[20] ?: ""),                               // MapToRef bowtie2 options
        maptoref_consensus: (it[21] ?: ""),                     // MapToRef samtools consensus options
        maptoref_iter: (it[22] == null ? 5 : (it[22] as Integer)), // MapToRef iteration cap
        maptoref_topology: (it[23] ?: ""),                      // MapToRef reference topology (per sample)
        maptoref_value: ((it[19] ?: "").toString().trim()),     // raw reference: path, URL, or accession
        maptoref_mapper: (it[24] ?: "bowtie2"),                 // MapToRef read mapper
        mitoz: (it[25] ?: ""),                                  // MitoZ options
        mitoz_clade: (it[26] ?: "")                             // MitoZ animal group
    ]
    if (path_offset) opts.path_offset = path_offset
    tuple(
        it[0],                                                      // ID
        it[1],                                                      // options id
        opts,                                                       // assembly options
        [
            it[4],                                                  // getOrganelle seeds_db
            it[5]                                                   // getOrganelle labels_db
        ],
        it[8],                                                      // mitofinder .gb reference database
        it[10],                                                     // genetic code
        (it[11] == null ? Integer.MAX_VALUE : (it[11] as Integer)), // max_paths
        (it[12] == null ? Integer.MAX_VALUE : (it[12] as Integer)), // max_scaffolds
        file((it[7] == 'MapToRef' && it[19] != null && it[19].toString().trim() && !isMaptorefAccession(it[19])) ? it[19].toString().trim() : maptoref_placeholder)  // MapToRef reference (accessions resolve in-task)
    )
}

// Writes one passing sample's assemble row and commits before the sample moves
// on. Later steps promote the state with their own writes (4 -> 2, or 3), and
// sqlInsert operators commit in no fixed order, so on a fully cached rerun the
// promotion could land first and this write then left the sample at 4.
process record_assembly {

    executor 'local'
    // No `opts` input: set these so the config's opts-based defaults are not evaluated
    cpus 1
    memory 4.GB
    maxForks 1
    cache false
    errorStrategy 'ignore'
    tag "${row[7]}"

    input:
    val(row)        // sqlWriteAssemble placeholders, ID last

    output:
    val(id)

    exec:
    id = row[7]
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
    def conn = driverClass.getDeclaredConstructor().newInstance()
        .connect("jdbc:sqlite:${workflow.launchDir}/.sqlite", new java.util.Properties())
    try {
        def pragma = conn.prepareStatement("PRAGMA busy_timeout=30000"); pragma.execute(); pragma.close()
        def st = conn.prepareStatement(params.sqlWriteAssemble)
        row.eachWithIndex { v, i -> st.setObject(i + 1, v instanceof CharSequence ? v.toString() : v) }
        st.executeUpdate(); st.close()
    } finally {
        conn.close()
    }
}

// "1=default;2=MitoFinder_default" -> [[1, 'default'], [2, 'MitoFinder_default']]
def autoMembers(s) {
    (s ?: '').tokenize(';').collect { m -> def kv = m.split('=', 2); [kv[0] as Integer, kv[1]] }
}

// Outcome of one Auto member against its own limits: null when usable,
// otherwise the reason it failed.
def autoMemberNote(files, max_paths, max_scaffolds, min_len) {
    def real = files.findAll { f -> !(f.name ==~ /.*assembly_0\.fasta$/) }
    if (!real) return 'failed assembly'
    def scaffolds = []
    def lengths = []
    real.each { f ->
        def n = 0
        f.eachLine { line ->
            if (line.startsWith('>')) { n++; lengths << 0 } else { lengths[-1] += line.trim().length() }
        }
        scaffolds << n
    }
    def msgs = []
    if (real.size() > max_paths) msgs << "${real.size()} assembly paths, exceeds limit (${max_paths})"
    if (scaffolds.max() > max_scaffolds) msgs << "${scaffolds.max()} contigs, exceeds limit (${max_scaffolds})"
    if (msgs) return msgs.join('; ')
    if (lengths.max() < min_len) return "All contigs below the minimum assembly length (${min_len} bp)"
    return null
}


workflow ASSEMBLE {
    // Placeholder for a sample without a MapToRef reference (0 bytes, which
    // map_to_ref() reads as "none"). Under launchDir so it adds no bind mount.
    def maptoref_placeholder = file("${launchDir}/.MitoPilot_NO_FILE")
    if (!maptoref_placeholder.exists()) { maptoref_placeholder.text = '' }

    take:
        input

    main:
        // Assembly Options Channel from DB (includes max_paths/max_scaffolds/min_assembly_length)
        channel.fromQuery(params.sqlRead, db: 'sqlite')
            .multiMap { it ->
                opts: asmOpts(it, maptoref_placeholder)
                min_len_scaffolds: tuple(it[0], it[13] == null ? 500 : (it[13] as Integer)) // ID, min_assembly_length (for per-scaffold ignore flag)
                min_len_summary:   tuple(it[0], it[13] == null ? 500 : (it[13] as Integer)) // ID, min_assembly_length (for per-sample all-short check)
                run_blast_lookup:  tuple(it[0], it[14] == null ? 1 : (it[14] as Integer))   // ID, run_blast (NULL -> 1, i.e. BLAST by default)
                join_lookup:       tuple(it[0], it[15] == null ? 0 : (it[15] as Integer))   // ID, join_scaffolds toggle (NULL -> 0, off)
                // Redo request: join_switch = 1 means "redo only the scaffold
                // join for this sample". Carried with the state it must be
                // filtered against below.
                join_redo:         tuple(
                    it[0],                                                                  // ID
                    it[1],                                                                  // assemble_opts (also the published directory name)
                    it[15] == null ? 0 : (it[15] as Integer),                               // join_scaffolds toggle
                    it[16] == null ? 0 : (it[16] as Integer),                               // join_switch
                    it[17] == null ? 0 : (it[17] as Integer),                               // assemble_switch
                    it[18],                                                                 // blast_accession (top hit)
                    it[27]                                                                  // current path numbers, comma-separated
                )
            }
            .set { query_ch }

        query_ch.opts.filter { it[2].assembler != 'Auto' }.set { assemble_opts }
        query_ch.min_len_scaffolds.set { min_len_lookup }
        query_ch.min_len_summary.set { min_len_summary }
        query_ch.run_blast_lookup.set { run_blast_lookup }
        query_ch.join_lookup.set { join_lookup }

        // Samples queued for a join-only redo. The WHERE clause above admits
        // them on join_switch alone, so they arrive here even at state 2 or 3.
        // States 1 and 4 are excluded deliberately: those samples are being
        // (re-)assembled by this same run and reach the join by the normal
        // route, so admitting them here would feed the join twice.
        query_ch.join_redo
            .filter { id, opts, join_scaffolds, join_switch, assemble_switch, blast_accession, paths ->
                join_switch == 1 }
            .branch { id, opts, join_scaffolds, join_switch, assemble_switch, blast_accession, paths ->
                // States 1 and 4 are being (re-)assembled by this same run and
                // reach the join by the normal route, so servicing them here
                // would feed the join twice for one sample.
                moot: assemble_switch == 1 || assemble_switch == 4
                redo: true
            }
            .set { redo_branch }

        redo_branch.redo
            .map { id, opts, join_scaffolds, join_switch, assemble_switch, blast_accession, paths ->
                tuple(id, opts, join_scaffolds, blast_accession, paths) }
            .set { join_redo_ch }

        // Resolve the flag for the requests this workflow will not service, so
        // it cannot stick at 1 forever.
        redo_branch.moot
            .map { id, opts, join_scaffolds, join_switch, assemble_switch, blast_accession, paths ->
                tuple(id) }
            .sqlInsert(statement: params.sqlClearJoinSwitch, db: 'sqlite')

        // Auto samples: one options tuple per member, with the member's block
        // as the path offset (block 2 -> paths 201, 202, ...).
        channel.fromQuery(params.sqlReadAutoMembers, db: 'sqlite').set { auto_rows }
        auto_rows
            .flatMap { it ->
                def m = autoMembers(it[-1]).find { b -> b[1] == it[1] }
                m ? [asmOpts(it, maptoref_placeholder, m[0] * 100)] : []
            }
            .set { member_opts }
        // (ID, Auto set, [[block, member set], ...]), one per Auto sample
        auto_rows
            .map { it -> tuple(it[0], it[-2], autoMembers(it[-1])) }
            .unique()
            .set { auto_meta }
        auto_meta
            .map { id, auto_set, members -> tuple(id, params.ts) }
            .sqlInsert(statement: params.sqlDeleteAutoCandidates, db: 'sqlite')

        // Assemble Input Channel
        input
            // filter on min seq depth
            .filter{
                try {
                    it[2].toInteger() >= params.minDepth
                } catch (Exception e) {
                    return false
                }
            }
            // cross with assembly options
            .cross(assemble_opts.mix(member_opts))
            .map{ it ->
                tuple(
                    it[0][0],                                                   // ID
                    it[1][1],                                                   // assembly options id
                    it[0][1],                                                   // trimmed reads in
                    it[1][2],                                                   // assembly options
                    it[1][3],                                                   // getOrganelle databases
                    it[1][4],                                                   // mitofinder .gb reference db
                    it[1][5],                                                   // genetic code
                    it[1][6],                                                   // max_paths
                    it[1][7],                                                   // max_scaffolds
                    it[1][8]                                                    // MapToRef reference
                )
            }
            .set { assemble_in_full }

        assemble_in_full
            .branch { it ->
                ord: !it[3].path_offset
                getorganelle: it[3].assembler == 'GetOrganelle'
                mitofinder: it[3].assembler == 'MitoFinder'
                mitoz: it[3].assembler == 'MitoZ'
            }
            .set { assemble_in }

        // Assemble
        assemble(assemble_in.ord).set { assemble_out }
        assemble_auto_GetOrganelle(assemble_in.getorganelle)
        assemble_auto_MitoFinder(assemble_in.mitofinder)
        assemble_auto_MitoZ(assemble_in.mitoz)

        // "Keep all contigs": the tickbox is read here and never reaches the assembly
        // task, so turning it on reuses a finished assembly and only runs the copy.
        channel.fromQuery(params.sqlReadKeepContigs, db: 'sqlite')
            .map { it -> tuple(it[0], (it[1] ?: '').toString(), (it[2] ?: '').toString()) }
            .set { keep_sets }
        assemble.out[2]
            .mix(assemble_auto_GetOrganelle.out[2], assemble_auto_MitoFinder.out[2], assemble_auto_MitoZ.out[2])
            .map { id, opts_id, assembler, raw -> tuple(opts_id, id, assembler, raw) }
            .combine(keep_sets, by: 0)
            .set { archive_in }
        archive_contigs(archive_in)

        // Each Auto member against its own limits.
        // (id, Auto set, members, member set, block, status, note, files, raw)
        assemble_auto_GetOrganelle.out[0]
            .mix(assemble_auto_MitoFinder.out[0], assemble_auto_MitoZ.out[0])
            .combine(auto_meta, by: 0)
            .combine(min_len_summary, by: 0)
            .map { it ->
                def files = (it[1] instanceof List) ? it[1] : [it[1]]
                def note = autoMemberNote(files, it[8], it[9], it[12])
                tuple(it[0], it[10], it[11], it[4], it[11].find { m -> m[1] == it[4] }[0],
                      note ? 'failed' : 'ok', note, files, it[0..9])
            }
            .set { member_res }

        // Depth items per usable member, on the full trimmed reads. Released
        // only after the sample's merged item passes (see emit cov), so depth
        // follows the record write as it does for ordinary samples.
        input.map { it -> tuple(it[0], it[1]) }.set { trimmed_reads }
        member_res
            .filter { it[5] == 'ok' }
            .map { it -> it[8] }
            .combine(trimmed_reads, by: 0)
            .map { r -> tuple(r[0], r[1], r[10], r[3], r[4], r[5], r[6], 'AutoFull', r[8], r[9]) }
            .set { member_ok }

        // Merge the members of a sample into one ordinary-shaped item. A member
        // task that died emits nothing; remainder lets its sample through at
        // the end of the assemble stage instead of dropping it.
        member_res
            .map { it -> tuple(groupKey(it[0], it[2].size()), it) }
            .groupTuple(remainder: true)
            .map { key, items ->
                def id = items[0][0]
                def ok = items.findAll { it[5] == 'ok' }
                def files = ok.collectMany { it[7] }
                    .sort { f -> (f.name =~ /assembly_(\d+)\.fasta$/)[0][1] as Integer }
                def raw = (ok ?: items)[0][8]
                def asm = files ? (files.size() == 1 ? files[0] : files)
                                : file("${workflow.workDir}/${id}_assembly_0.fasta")
                def missing = items[0][2].findAll { m -> !items.any { it[3] == m[1] } }
                    .collect { m -> tuple(id, m[1], m[0], 'failed', 'assembly task ended without a result', params.ts) }
                tuple(tuple(id, asm, raw[2], raw[3], items[0][1], raw[5], raw[6], 'Auto', Integer.MAX_VALUE, Integer.MAX_VALUE), missing)
            }
            .multiMap { merged, missing ->
                merged: merged
                missing: missing
            }
            .set { auto_merged }

        member_res
            .map { it -> tuple(it[0], it[3], it[4], it[5], it[6], params.ts) }
            .mix(auto_merged.missing.flatMap { it })
            .sqlInsert(statement: params.sqlWriteAutoCandidate, db: 'sqlite')

        assemble_out[0].mix(auto_merged.merged).set { asm_out }

        // Clear old assemblies from db (per-sample, fires as each completes)
        asm_out
          .map { it ->
            tuple(
              it[0],
              params.ts
            )
          }
          .sqlInsert( statement: params.sqlDeleteAssemblies, db: 'sqlite')

        // Per-sample summary: count paths, max scaffolds-per-path, lengths, topologies
        asm_out
            .filter{ it[1] ==~ /^(?!.*assembly_0\.fasta$).*$/ }    // exclude empty assemblies
            .map { it ->
                def files = (it[1] instanceof List) ? it[1] : [it[1]]
                def n_paths = files.size()
                def scaffold_counts = []
                def lengths = []
                def topologies = []
                files.each { f ->
                    def n = 0
                    def currentSeq = new StringBuilder()
                    def currentTopo = null
                    def closeSeq = {
                        if (currentTopo != null) {
                            lengths << currentSeq.length()
                            topologies << currentTopo
                        }
                    }
                    f.eachLine { line ->
                        if (line.startsWith('>')) {
                            closeSeq()
                            n++
                            def parts = line.substring(1).split(/\s+/, 2)
                            currentTopo = parts.size() > 1 ? parts[1] : ''
                            currentSeq = new StringBuilder()
                        } else {
                            currentSeq.append(line.trim())
                        }
                    }
                    closeSeq()
                    scaffold_counts << n
                }
                def n_scaffolds = scaffold_counts ? scaffold_counts.max() : 0
                // Every contig is listed: de-duplicating hid a fragmented
                // assembly whose pieces were the same size behind one
                // value that read like a total.
                def length_str  = lengths.sort().reverse().join(';')
                def lengths_all = lengths.sort().reverse().join(';')
                def topo_str    = topologies.unique().sort().join(';')
                tuple(it[0], n_paths, n_scaffolds, length_str, topo_str, lengths_all, it, it[8], it[9])
            }
            .set { summarized }

        // Apply user-configured thresholds: split into pass / fail branches.
        // Combine with min_len_summary (per-sample all-short check) and
        // run_blast_lookup (state=2 finalization for run_blast=0 samples).
        summarized
            .combine(min_len_summary, by: 0)
            .combine(run_blast_lookup, by: 0)
            .branch { id, n_paths, n_scaffolds, length_str, topo_str, lengths_all, raw, max_paths, max_scaffolds, min_assembly_length, run_blast ->
                fail: (n_paths > max_paths) || (n_scaffolds > max_scaffolds)
                pass: true
            }
            .set { branched }

        // PASS: classify each sample's status/notes and emit per channel.
        // Only state=4 propagates downstream; state=3 (failed) and state=2
        // (run_blast=0 success) are terminal here.
        branched.pass
            .map { id, n_paths, n_scaffolds, length_str, topo_str, lengths_all, raw, max_paths, max_scaffolds, min_assembly_length, run_blast ->
                def status = '4'
                def notes  = ''
                if (n_scaffolds > 1) {
                    def all_lengths_list = lengths_all ? lengths_all.split(';').collect { it as Integer } : []
                    def n_passing = all_lengths_list.count { it >= min_assembly_length }
                    notes = (n_passing == 1)
                        ? "Assembly is in ${n_scaffolds} contigs; only 1 is long enough to keep."
                        : "Assembly is in ${n_scaffolds} contigs."
                }
                if (n_paths > 1) {
                    notes = "Assembler found ${n_paths} alternative versions of the genome (paths)" +
                        (n_scaffolds > 1 ? ", some in several contigs" : "") + ". Review and keep one."
                }
                // Auto: several paths are the candidates, not a problem
                if (raw[7] == 'Auto') notes = ''
                def max_len = length_str ? length_str.split(';').collect { it as Integer }.max() : 0
                if (max_len < min_assembly_length) {
                    status = '3'
                    notes  = "All contigs below the minimum assembly length (${min_assembly_length} bp)"
                }
                // Assemblers write warnings as note= lines in the summary file.
                // MapToRef's get the [maptoref] tag per spec 5.3; a line that
                // brings its own [tag] keeps it. Folded into the same
                // notes string so there is only one write to assemble_notes.
                def summary = raw[3]
                if (summary && summary.exists()) {
                    def mtr = summary.readLines()
                        .findAll { it.startsWith('note=') && it.length() > 5 }
                        .collect { it.substring(5).trim() }
                        .collect { it.startsWith('[') ? it : "[maptoref] " + it }
                    if (mtr) {
                        def msg = mtr.join('; ')
                        notes = notes ? "${notes}; ${msg}" : msg
                    }
                }
                // no_blast samples: if assembly succeeded (status '4') and BLAST is
                // not requested, write state=2 directly here.
                if (status == '4' && (run_blast as Integer) == 0) {
                    status = '2'
                }
                tuple(id, n_paths, n_scaffolds, length_str, topo_str, raw, status, notes)
            }
            .multiMap { id, n_paths, n_scaffolds, length_str, topo_str, raw, status, notes ->
                db_write:   tuple(n_paths, n_scaffolds, length_str, topo_str, status, notes, params.ts, id)
                fasta:      tuple(id, raw[1])
                downstream: tuple(raw, status)
                join_meta:  tuple(id, n_paths, n_scaffolds, status, raw[1], raw[4], raw[7])
            }
            .set { pass_ch }

        // Live per-sample UPDATE of the assemble table
        record_assembly(pass_ch.db_write)
            .map { id -> tuple(id, true) }
            .set { recorded }

        // Per-scaffold rows (still live; no groupTuple). Kept in a channel because
        // the annotate seed below needs the same per-unit records: they are written
        // to assemblies by this run, and channel.fromQuery snapshots the database at
        // session start, so a query would not see them until the NEXT run.
        pass_ch.fasta
            .map { id, files -> files }
            .flatten()
            .splitFasta(record: [id: true, desc: true, seqString: true])
            .map { record ->
                tuple(
                    record.id.split('\\.'),             // ID, path, scaffold
                    record.seqString.length(),          // length
                    record.seqString.length(),          // length_raw (preserved; curate updates length only)
                    record.desc,                        // topology
                    params.ts,                          // time stamp
                    record.seqString                    // sequence
                ).flatten()
            }
            .combine(min_len_lookup, by: 0)             // append per-sample min_assembly_length
            .map { it ->                                // mark short assemblies
                def min_len = it[8] as Integer
                it[8] = (it[3] < min_len) ? 1 : 0     // replace min_len slot with ignore flag
                return it
            }
            .set { scaffold_rows }

        // INSERT into assemblies table. The output closes only after the final
        // commit, so depth writes (which this upsert clears) wait on rows_done.
        scaffold_rows
            .sqlInsert(statement: params.sqlWriteAssemblies, db: 'sqlite')
            .count()
            .set { rows_done }

        // FAIL (too many paths/scaffolds): write status=3 with reason, drop from downstream
        branched.fail
            .map { id, n_paths, n_scaffolds, length_str, topo_str, lengths_all, raw, max_paths, max_scaffolds, min_assembly_length, run_blast ->
                def msg
                if (n_paths > max_paths && n_scaffolds > max_scaffolds) {
                    msg = "${n_paths} assembly paths, exceeds limit (${max_paths}); ${n_scaffolds} contigs, exceeds limit (${max_scaffolds})"
                } else if (n_paths > max_paths) {
                    msg = "${n_paths} assembly paths, exceeds limit (${max_paths})"
                } else {
                    msg = "${n_scaffolds} contigs, exceeds limit (${max_scaffolds})"
                }
                tuple(n_paths, n_scaffolds, length_str, topo_str, '3', msg, params.ts, id)
            }
            .sqlInsert(statement: params.sqlWriteAssemble, db: 'sqlite')

        // Empty assemblies (assembly_0.fasta)
        asm_out
            .filter{ it[1] ==~ /(.*assembly_0\.fasta)$/ }
            .map { it ->
                tuple(
                    null, null, null, null,
                    '3',
                    'failed assembly',
                    params.ts,
                    it[0]
                )
            }
            .sqlInsert(statement: params.sqlWriteAssemble , db: 'sqlite')

        // Samples with too few reads
        input
            .filter{
                try {
                    it[2].toInteger() < params.minDepth
                } catch (Exception e) {
                    return false
                }
            }.cross(query_ch.opts)          // Auto rows included: once per sample
            .map { it ->
                tuple(
                    null, null, null, null,
                    '3',
                    'Insufficient sequencing depth',
                    params.ts,
                    it[0][0]
                )
            }
            .sqlInsert(statement: params.sqlWriteAssemble , db: 'sqlite')

        // Seed one annotate row PER non-ignored unit (ID, path, scaffold). Each
        // retained scaffold is its own annotation unit; topology/partial come
        // from that scaffold (partial rule matches validate: circular or
        // linear_complete -> "no", else "yes"). VALIDATE later recomputes
        // topology/partial per unit.
        //
        // The unit list comes from scaffold_rows (this run's own records), NOT from
        // a query on assemblies: fromQuery runs once at session ignition, before any
        // task, so a query cannot see rows this run writes and the seed would lag a
        // run behind, leaving every unit but the init-seeded (1,1) with no annotate
        // row and silently dropped by WF2's inner join.
        //
        // Options (annotate/curate/orf) and linear_complete ARE safe to query: they
        // are user-set before launch, so the session-start snapshot is current. They
        // are inherited from the sample's existing annotate rows (min-path row) so a
        // re-assembly preserves the user's option choices.
        channel.fromQuery(
                'SELECT an.ID, an.annotate_opts, an.curate_opts, an.orf_opts, ' +
                'COALESCE(co.linear_complete, 0) ' +
                'FROM (SELECT ID, annotate_opts, curate_opts, orf_opts, MIN(path) ' +
                      'FROM annotate GROUP BY ID) an ' +
                'LEFT JOIN curate_opts co ON co.curate_opts = an.curate_opts;', db: 'sqlite')
            .set { unit_opts }

        scaffold_rows
            .filter { it[8] == 0 }                          // non-ignored units only
            .map { tuple(it[0], it[1], it[2], it[5]) }      // ID, path, scaffold, topology
            .combine(unit_opts, by: 0)                      // + opts, linear_complete
            .map { id, path, scaffold, topology, annotate_opts, curate_opts, orf_opts, linear_complete ->
                def partial = (topology == 'circular' || (linear_complete as Integer) == 1) ? 'no' : 'yes'
                tuple(id, path, scaffold, topology, partial, annotate_opts, curate_opts, orf_opts)
            }
            .sqlInsert(statement: 'INSERT OR REPLACE INTO annotate (ID, path, scaffold, topology, partial, annotate_opts, curate_opts, orf_opts, annotate_switch, annotate_lock, reviewed) VALUES (?, ?, ?, ?, ?, ?, ?, ?, 1, 0, "no")', db: 'sqlite')

        // Single-path multi-scaffold samples eligible for scaffold joining,
        // carrying the per-sample join_scaffolds toggle. Built once here so the
        // two emits below cannot drift into two definitions of "eligible".
        // tuple(id, assembly_fasta, opts_id, status, join_scaffolds)
        // Auto samples never join before the pick.
        pass_ch.join_meta
            .filter { id, n_paths, n_scaffolds, status, fasta, opts, assembler ->
                (status == '4' || status == '2') && n_paths == 1 && n_scaffolds > 1 && assembler != 'Auto' }
            .map    { id, n_paths, n_scaffolds, status, fasta, opts, assembler ->
                tuple(id, fasta, opts, status) }
            .join(join_lookup)
            .set { join_eligible_meta }

    emit:
        // Two named channels with different gating:
        //   cov   - usable assemblies (status 4, or status 2 from run_blast=0).
        //           COVERAGE runs for no_blast samples too so depth/gc/errors and
        //           coverageStats.csv get populated for ANNOTATE.
        //   blast - status=4 only (excludes no_blast and failed assemblies).
        //           Auto samples: one item per usable member instead (AutoFull).
        cov   = pass_ch.downstream
                    .filter { raw, status -> (status == '4' || status == '2') && raw[7] != 'Auto' }
                    .map    { raw, status -> raw }
                    .mix(pass_ch.downstream
                        .filter { raw, status -> (status == '4' || status == '2') && raw[7] == 'Auto' }
                        .map    { raw, status -> tuple(raw[0]) }
                        .combine(member_ok, by: 0))
        //           Released only once the sample's assemble row is committed
        //           (recorded): every later state write sits downstream of here.
        blast = pass_ch.downstream
                    .filter { raw, status -> status == '4' }
                    .map    { raw, status -> tuple(raw[0], raw) }
                    .join(recorded)
                    .map    { id, raw, done -> raw }
        // Single-path multi-scaffold samples eligible for scaffold joining. The
        // mapping precompute runs for ALL eligible samples; the join_scaffolds
        // toggle (joined in here) only gates the automatic Path 0 BUILD downstream.
        // tuple(id, assembly_fasta, opts_id, join_scaffolds)
        join_eligible = join_eligible_meta
                    .map { id, fasta, opts, status, join_scaffolds ->
                        tuple(id, fasta, opts, join_scaffolds) }
        // IDs that are expected to reach the scaffold join in THIS run: eligible
        // and still heading through BLAST (status 4). status 2 samples are
        // run_blast = 0, already finalized by this workflow, and never get a
        // fetched reference, so they must not be withheld from state 2 nor
        // reported as missing an input.
        join_expected = join_eligible_meta
                    .filter { id, fasta, opts, status, join_scaffolds -> status == '4' }
                    .map    { id, fasta, opts, status, join_scaffolds -> id }
        // Join-only redo requests, for SCAFFOLD_JOIN to resolve against the
        // published outputs of the run that assembled the sample.
        // tuple(id, assemble_opts, join_scaffolds, blast_accession, paths)
        join_redo = join_redo_ch
        // Signal: this run's assemblies rows are committed.
        rows_done

}
