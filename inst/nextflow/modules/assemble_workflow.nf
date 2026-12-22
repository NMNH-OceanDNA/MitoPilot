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

// Runs right after sqlDeleteAssemblies in the same transaction. depth, gc,
// errors, edit_positions, and blast_* describe the sequence a row held before,
// so they are cleared, unless the row already carries this run's time stamp.
// No SQL `--` comments inside the statement: if the string is ever flattened,
// everything after one would be silently commented out.
params.sqlWriteAssemblies = '''INSERT INTO assemblies
    (ID, path, scaffold, length, length_raw, topology, time_stamp, sequence, ignore, contig_hash, edited)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 0)
    ON CONFLICT(ID, path, scaffold) DO UPDATE SET
      length     = excluded.length,
      length_raw = excluded.length_raw,
      topology   = excluded.topology,
      time_stamp = excluded.time_stamp,
      sequence   = excluded.sequence,
      ignore     = excluded.ignore,
      contig_hash = excluded.contig_hash,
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

// A re-assembly starts annotation of the contig over, keeping the option sets
params.sqlSeedAnnotate = '''INSERT OR REPLACE INTO annotate
    (ID, path, scaffold, topology, partial, annotate_opts, curate_opts, orf_opts,
     annotate_switch, annotate_lock, reviewed)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, 1, 0, 'no')'''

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

// Saves one assembled sample in one transaction: its last assembly's rows are
// deleted, then this run's contigs, assemble row, and annotate rows go in.
// Everything downstream (depth, search, join) is released by its output, so
// those later writes always find the rows and are never undone by these.
process record_assembly {

    executor 'local'
    // No `opts` input: set these so the config's opts-based defaults are not evaluated
    cpus 1
    memory 4.GB
    maxForks 1
    cache false
    errorStrategy 'ignore'
    tag "${row[0]}"

    input:
    val(row)        // [ID, sqlWriteAssemble values, contig rows, []]; no contig rows for a failed sample

    output:
    val(id)

    exec:
    id = row[0]
    SampleRows.save("${workflow.launchDir}/.sqlite".toString(), row,
        [delete: params.sqlDeleteAssemblies, contig: params.sqlWriteAssemblies,
         assemble: params.sqlWriteAssemble, annotate: params.sqlSeedAnnotate])
}

// One path in more than one contig: the scaffold join applies. Auto samples
// never join before the pick. The one test for both the join and its flag.
def joinable(n_paths, n_scaffolds, assembler) {
    n_paths == 1 && n_scaffolds > 1 && assembler != 'Auto'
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
                min_len_summary:   tuple(it[0], it[13] == null ? 500 : (it[13] as Integer)) // ID, min_assembly_length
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
        // Combine with min_len_summary (minimum contig length) and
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
                tuple(id, n_paths, n_scaffolds, length_str, topo_str, raw, status, notes,
                      SampleRows.contigs(id.toString(), raw[1], min_assembly_length, params.ts))
            }
            .multiMap { id, n_paths, n_scaffolds, length_str, topo_str, raw, status, notes, contigs ->
                db_write:   [id, [n_paths, n_scaffolds, length_str, topo_str, status, notes, params.ts, id], contigs, []]
                downstream: tuple(id, raw, status)
                join_meta:  tuple(id, n_paths, n_scaffolds, status, raw[1], raw[4], raw[7])
            }
            .set { pass_ch }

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
                [id, [n_paths, n_scaffolds, length_str, topo_str, '3', msg, params.ts, id], [], []]
            }
            .set { over_limit }

        // Empty assemblies (assembly_0.fasta)
        asm_out
            .filter{ it[1] ==~ /(.*assembly_0\.fasta)$/ }
            .map { it -> [it[0], [null, null, null, null, '3', 'failed assembly', params.ts, it[0]], [], []] }
            .set { empty_asm }

        // Every assembled sample, failed ones too (their old contigs go)
        record_assembly(pass_ch.db_write.mix(over_limit, empty_asm))
            .map { id -> tuple(id, true) }
            .set { recorded }

        // Usable assemblies whose rows are saved
        pass_ch.downstream
            .filter { id, raw, status -> status == '4' || status == '2' }
            .join(recorded)
            .map { id, raw, status, saved -> tuple(raw, status) }
            .set { saved_asm }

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
            .sqlInsert(statement: params.sqlWriteAssemble, db: 'sqlite', batchSize: 1)

        // Single-path multi-scaffold samples eligible for scaffold joining,
        // carrying the per-sample join_scaffolds toggle. Built once here so the
        // two emits below cannot drift into two definitions of "eligible".
        // tuple(id, assembly_fasta, opts_id, status, join_scaffolds)
        // Auto samples never join before the pick.
        pass_ch.join_meta
            .filter { id, n_paths, n_scaffolds, status, fasta, opts, assembler ->
                (status == '4' || status == '2') && joinable(n_paths, n_scaffolds, assembler) }
            .map    { id, n_paths, n_scaffolds, status, fasta, opts, assembler ->
                tuple(id, fasta, opts, status) }
            .join(join_lookup)
            .join(recorded)                 // only samples whose rows are saved
            .map { row -> row[0..4] }
            .set { join_eligible_meta }

    emit:
        // Two named channels with different gating:
        //   cov   - usable assemblies (status 4, or status 2 from run_blast=0).
        //           COVERAGE runs for no_blast samples too so depth/gc/errors and
        //           coverageStats.csv get populated for ANNOTATE.
        //   blast - status=4 only (excludes no_blast and failed assemblies).
        //           Auto samples: one item per usable member instead (AutoFull).
        // Both are released only once the sample's rows are committed: every
        // later write to them sits downstream of here.
        cov   = saved_asm
                    .filter { raw, status -> raw[7] != 'Auto' }
                    .map    { raw, status -> raw }
                    .mix(saved_asm
                        .filter { raw, status -> raw[7] == 'Auto' }
                        .map    { raw, status -> tuple(raw[0]) }
                        .combine(member_ok, by: 0))
        blast = saved_asm
                    .filter { raw, status -> status == '4' }
                    .map    { raw, status -> raw }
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
        // tuple(id, in join_expected) for every sample sent to the search, so
        // the reference fetch need not wait for the end of the stage to learn
        // a sample is not expected at the join
        join_flag = pass_ch.join_meta
                    .filter { id, n_paths, n_scaffolds, status, fasta, opts, assembler -> status == '4' }
                    .map    { id, n_paths, n_scaffolds, status, fasta, opts, assembler ->
                        tuple(id, joinable(n_paths, n_scaffolds, assembler)) }
        // Join-only redo requests, for SCAFFOLD_JOIN to resolve against the
        // published outputs of the run that assembled the sample.
        // tuple(id, assemble_opts, join_scaffolds, blast_accession, paths)
        join_redo = join_redo_ch

}
