include {coverage_userAsmb; coverage_userAsmb_noReads} from './coverage_userAsmb.nf'
include {CIRCULARIZE_userAsmb; CIRCULARIZE_userAsmb_noReads} from './circularize_workflow.nf'
include {FIND_MITO_userAsmb} from './find_mito_workflow.nf'

params.sqlRead =  'SELECT s.ID, s.assembly, s.topology, ' +
                  'a.assemble_opts, opts.min_assembly_length, ' +
                  'copts.attempt, copts.min_overlap, copts.min_identity, ' +
                  'copts.min_junction_reads, copts.min_overhang, copts.cpus, copts.memory, ' +
                  's.genetic_code, ' +
                  'fopts.attempt, fopts.mitofinder_db, fopts.min_contig_length, ' +
                  'fopts.min_identity, fopts.min_aligned_length, fopts.min_aligned_fraction, ' +
                  'fopts.max_candidates, fopts.min_genes, fopts.cpus, fopts.memory, ' +
                  'opts.join_scaffolds, bopts.run_blast ' +
                  'FROM samples s ' +
                  'JOIN assemble a ON s.ID = a.ID ' +
                  'JOIN assemble_opts opts ON a.assemble_opts = opts.assemble_opts ' +
                  'LEFT JOIN circularize_opts copts ON a.circularize_opts = copts.circularize_opts ' +
                  'LEFT JOIN find_mito_opts fopts ON a.find_mito_opts = fopts.find_mito_opts ' +
                  'LEFT JOIN blast_opts bopts ON a.blast_opts = bopts.blast_opts ' +
                  'WHERE a.assemble_switch IN (1, 4) AND a.assemble_lock = 0 ' +
                  // A search cut short by a killed run is searched again, never assembled again
                  'AND NOT (a.assemble_switch = 4 AND COALESCE(a.blast_switch, 0) = 2)'


params.sqlWrite =   'UPDATE assemblies SET depth = ?, gc = ?, errors = ?, time_stamp = ? ' +
                    'WHERE ID=? and path=? and scaffold=?'

params.sqlDeleteAssemblies =  'DELETE FROM assemblies WHERE ID = ? AND time_stamp != ?'

// As in assemble_workflow.nf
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

// Never sets back a sample that already reached Success or Failed
params.sqlWriteAssemble =   'UPDATE assemble SET paths=?, scaffolds=?, length=?, topology=?, ' +
                            'assemble_switch=?, assemble_notes=?, time_stamp=?, poor_blast_ref=NULL, join_notes=NULL ' +
                            'WHERE ID=? AND assemble_switch IN (1, 4)'

// An existing unit with an unchanged sequence keeps its row and all of its
// state. Only topology and partial are refreshed, and only on a unit nobody has worked on yet (still
// switch 1, unlocked): circularization can change a contig's topology.
params.sqlSeedAnnotate = '''INSERT INTO annotate
    (ID, path, scaffold, topology, partial, annotate_opts, curate_opts, orf_opts,
     annotate_switch, annotate_lock, reviewed)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, 1, 0, 'no')
    ON CONFLICT(ID, path, scaffold) DO UPDATE SET
      topology = excluded.topology,
      partial  = excluded.partial
    WHERE annotate.annotate_switch = 1 AND annotate.annotate_lock = 0'''

// A contig whose stored sequence differs from this run's (for example one that
// annotation rotated) starts annotation over; its old gene positions no longer fit.
params.sqlResetAnnotate = '''UPDATE annotate SET annotate_switch = 1, annotate_lock = 0, reviewed = 'no',
      annotate_notes = NULL, PCGCount = NULL, tRNACount = NULL, rRNACount = NULL, missing = NULL,
      extra = NULL, warnings = NULL, structure = NULL, length = NULL, time_stamp = NULL
    WHERE ID = ? AND path = ? AND scaffold = ?
      AND EXISTS (SELECT 1 FROM assemblies s
                  WHERE s.ID = annotate.ID AND s.path = annotate.path AND s.scaffold = annotate.scaffold
                    AND UPPER(s.sequence) != UPPER(?))'''

// Samples the app queued for a join-only redo (assemble.join_switch = 1). Read
// separately from params.sqlRead because a redo sample sits at state 2 or 3 and
// that query only admits 1 and 4.
params.sqlReadJoinRedoUserAsmb =
    'SELECT a.ID, a.assemble_opts, COALESCE(opts.join_scaffolds, 0), ' +
    'COALESCE(a.join_switch, 0), COALESCE(a.assemble_switch, 0), a.blast_accession ' +
    'FROM assemble a ' +
    'JOIN assemble_opts opts ON a.assemble_opts = opts.assemble_opts ' +
    'WHERE a.join_switch = 1 AND a.assemble_lock = 0'

// A redo this run will not service must not leave the request queued forever.
params.sqlClearJoinSwitchUserAsmb = 'UPDATE assemble SET join_switch = NULL WHERE ID = ?'


// Saves one sample in one transaction: its last contigs are deleted, then this
// run's contigs, their depth, the assemble row, and the annotate rows go in.
// Everything downstream is released by its output.
process record_summary {

    executor 'local'
    cpus 1
    memory 1.GB
    maxForks 1
    cache false
    errorStrategy 'ignore'
    tag "${row[0]}"

    input:
    val(row)        // [ID, sqlWriteAssemble values, contig rows, sqlWrite rows]

    output:
    val(id)

    exec:
    id = row[0]
    SampleRows.save("${workflow.launchDir}/.sqlite".toString(), row,
        [delete: params.sqlDeleteAssemblies, contig: params.sqlWriteAssemblies, depth: params.sqlWrite,
         assemble: params.sqlWriteAssemble, annotate: params.sqlSeedAnnotate,
         reset: params.sqlResetAnnotate])
}


// One path in more than one contig, still In progress (so BLAST is on): the
// scaffold join applies. The one test for both the join and its flag.
def joinableUserAsmb(status, n_paths, n_scaffolds) {
    status == '4' && n_paths == 1 && n_scaffolds > 1
}

// Shared writer: parse coverageStats -> assemblies/assemble DB writes + emit the
// BLAST input. Lives in one place so the (data-loss-sensitive) DB write logic is
// identical for the read-based and no-reads coverage workflows.
workflow COVERAGE_userAsmb_WRITE {
    take:
        coverage_out
        min_len_lookup
        min_len_summary
        join_lookup
        run_blast_lookup

    main:
        // (ID, contig rows, depth rows) from each sample's own coverage output
        coverage_out
            .map { files, wd, id, fasta, opts -> tuple(id, files, fasta) }
            .combine(min_len_lookup, by: 0)
            .map { id, files, fasta, min_len ->
                def depths = [files].flatten()
                    .findAll { f -> f.name ==~ /.*coverageStats\.csv/ }
                    .collectMany { f -> f.splitCsv(header: true, sep: ',') }
                    .groupBy { r -> r.SeqId }
                    .collect { unit, r ->
                        def u = unit.tokenize('.')
                        [r*.MeanDepth.join(' '), r*.GC.join(' '), r*.ErrorRate.join(' '), params.ts, id, u[-2], u[-1]]
                    }
                tuple(id, SampleRows.contigs(id.toString(), fasta, min_len, params.ts), depths)
            }
            .set { sample_rows }

        // The assemble row of each sample
        sample_rows
            .map { id, contigs, depths -> tuple(id, contigs*.getAt(1), contigs*.getAt(2), contigs*.getAt(3), contigs*.getAt(5)) }
            .combine(min_len_summary, by: 0)        // append per-sample min_assembly_length
            .combine(run_blast_lookup, by: 0)
            .map { id, paths_list, scaffolds_list, lengths_list, topos_list, min_assembly_length, run_blast ->
                def max_paths      = paths_list.max()
                def max_scaffolds  = scaffolds_list.max()
                // Every contig is listed: de-duplicating hid a fragmented
                // assembly whose pieces were the same size behind one
                // value that read like a total.
                def length_str     = lengths_list.sort().reverse().join(";")
                def topo_str       = topos_list.unique().sort().join(";")
                def max_len        = lengths_list.max() ?: 0
                def status         = '4'
                def notes          = ''
                // Fragmented assemblies are a normal outcome: each contig is its own
                // unit downstream, so note it and keep status 4 (matches
                // assemble_workflow.nf).
                if (max_scaffolds > 1) {
                    def n_passing = lengths_list.count { it >= (min_assembly_length as Integer) }
                    notes = (n_passing == 1)
                        ? "Assembly is in ${max_scaffolds} contigs; only 1 is long enough to keep."
                        : "Assembly is in ${max_scaffolds} contigs."
                }
                if (max_paths > 1) {
                    notes  = "Assembler found ${max_paths} alternative versions of the genome (paths)" +
                        (max_scaffolds > 1 ? ", some in several contigs" : "") + ". Review and keep one."
                }
                if (max_len < (min_assembly_length as Integer)) {
                    status = '3'
                    notes  = "All contigs below the minimum assembly length (${min_assembly_length} bp)"
                }
                // BLAST off: no reference fetch will promote the sample, so finish it here
                // (matches assemble_workflow.nf)
                if (status == '4' && (run_blast as Integer) == 0) status = '2'
                tuple(max_paths, max_scaffolds, length_str, topo_str, status, notes, params.ts, id)
            }
            .set { assemble_summary }

        record_summary(assemble_summary
            .map { row -> tuple(row[7], row as List) }
            .join(sample_rows)
            .map { id, row, contigs, depths -> [id, row, contigs, depths] })
            .set { recorded }

        // Join eligibility comes off the same summary the assemble row is built
        // from, so the table and the join can never disagree about how many
        // paths and scaffolds a sample has.
        assemble_summary
            .map { paths, scaffolds, length_str, topo_str, status, notes, ts, id ->
                tuple(id, paths as Integer, scaffolds as Integer, status)
            }
            .filter { id, n_paths, n_scaffolds, status -> joinableUserAsmb(status, n_paths, n_scaffolds) }
            .join(coverage_out.map { files, wd, id, fasta, opts -> tuple(id, fasta, opts) })
            .join(join_lookup)
            .join(run_blast_lookup)
            .join(recorded.map { id -> tuple(id, true) })   // only samples whose rows are saved
            .map { row -> row[0..7] }
            .set { join_eligible_meta }

        // Join-only redo requests. States 1 and 4 are being reprocessed by this
        // same run and reach the join by the normal route, so servicing them
        // here would feed the join twice for one sample.
        channel.fromQuery(params.sqlReadJoinRedoUserAsmb, db: 'sqlite')
            .filter { id, opts, join_scaffolds, join_switch, assemble_switch, blast_accession ->
                join_switch == 1
            }
            .branch { id, opts, join_scaffolds, join_switch, assemble_switch, blast_accession ->
                moot: assemble_switch == 1 || assemble_switch == 4
                redo: true
            }
            .set { redo_branch }

        redo_branch.moot
            .map { id, opts, join_scaffolds, join_switch, assemble_switch, blast_accession ->
                tuple(id)
            }
            .sqlInsert(statement: params.sqlClearJoinSwitchUserAsmb, db: 'sqlite')

    emit:
        // tuple(id, assembly, opts_id) for single-contig BLAST search, released
        // only once the sample's rows are committed
        blast_in = coverage_out.map{ it -> tuple(it[2], it[3], it[4]) }
            .join(recorded.map { id -> tuple(id, true) })
            .map { id, a, o, _done -> tuple(id, a, o) }

        // Per-ID coverageStats CSV files, for the scaffold join to stitch.
        cov_files = coverage_out
            .map { files, wd, id, fasta, opts ->
                def fl = (files instanceof List) ? files : [files]
                tuple(id, fl.findAll { it.name ==~ /.*coverageStats\.csv/ })
            }
            .filter { id, csvs -> csvs.size() > 0 }

        // Single-path multi-scaffold samples eligible for the join, carrying the
        // per-sample join_scaffolds toggle. The mapping precompute runs for ALL
        // eligible samples; the toggle only gates the automatic Path 0 build.
        join_eligible = join_eligible_meta
            .map { id, np, ns, status, fasta, opts, join_scaffolds, run_blast ->
                tuple(id, fasta, opts, join_scaffolds)
            }

        // IDs expected to reach the join in THIS run, withheld from the
        // reference fetch's 4 -> 2 promotion so the join owns their final state.
        // Samples with BLAST switched off never get a fetched reference, so they
        // are excluded: withholding them would strand them, and reporting them
        // would call a missing input a failure.
        join_expected = join_eligible_meta
            .filter { id, np, ns, status, fasta, opts, join_scaffolds, run_blast ->
                (run_blast == null ? 1 : (run_blast as Integer)) == 1
            }
            .map { id, np, ns, status, fasta, opts, join_scaffolds, run_blast -> id }

        // tuple(id, in join_expected) for every sample sent to the search
        // (status 4 already means BLAST is on)
        join_flag = assemble_summary
            .map { paths, scaffolds, length_str, topo_str, status, notes, ts, id ->
                tuple(id, joinableUserAsmb(status, paths as Integer, scaffolds as Integer))
            }

        // tuple(id, assemble_opts, join_scaffolds, blast_accession)
        join_redo = redo_branch.redo
            .map { id, opts, join_scaffolds, join_switch, assemble_switch, blast_accession ->
                tuple(id, opts, join_scaffolds, blast_accession)
            }
}


workflow COVERAGE_userAsmb {
    take:
        input

    main:
        // sample info channel from DB
        channel.fromQuery(params.sqlRead, db: 'sqlite')
            .multiMap { it ->
                info: tuple(
                    it[0],                                          // ID
                    file(params.asmbDir + "/" + it[1]),             // assembly
                    it[2],                                          // topology
                    it[3],                                          // assemble opts dummy var
                    [ attempt:            it[5],                    // circularization opts
                      min_overlap:        it[6],
                      min_identity:       it[7],
                      min_junction_reads: it[8],
                      min_overhang:       it[9],
                      cpus:               it[10],
                      memory:             it[11] ]
                )
                gcode: tuple(it[0], it[12] == null ? 2 : (it[12] as Integer))
                find_opts: tuple(it[0], [ attempt:              it[13],
                      mitofinder_db:        it[14],
                      min_contig_length:    it[15],
                      min_identity:         it[16],
                      min_aligned_length:   it[17],
                      min_aligned_fraction: it[18],
                      max_candidates:       it[19],
                      min_genes:            it[20],
                      cpus:                 it[21],
                      memory:               it[22] ])
                min_len_scaffolds: tuple(it[0], it[4] == null ? 500 : (it[4] as Integer)) // ID, min_assembly_length (for per-scaffold ignore flag)
                min_len_summary:   tuple(it[0], it[4] == null ? 500 : (it[4] as Integer)) // ID, min_assembly_length (for per-sample all-short check)
                join_lookup:       tuple(it[0], it[23] == null ? 0 : (it[23] as Integer))
                run_blast_lookup:  tuple(it[0], it[24] == null ? 1 : (it[24] as Integer))
            }
            .set { query_ch }

        // Optional mitogenome search runs first, so a multi-contig assembly is
        // cut down before anything is written to the database.
        query_ch.info
            .join(query_ch.gcode)
            .join(query_ch.find_opts)
            .set { find_in }
        FIND_MITO_userAsmb(find_in)
        FIND_MITO_userAsmb.out.sample_info.set { sample_info }
        query_ch.min_len_scaffolds.set { min_len_lookup }
        query_ch.min_len_summary.set { min_len_summary }

        // Coverage Input Channel
        input
            // cross with sample info
            .cross(sample_info)
            .map{ it ->
                tuple(
                    it[0][0],                                                   // ID
                    it[0][1],                                                   // trimmed reads in
                    it[1][1],                                                   // assembly
                    it[1][2],                                                   // topology
                    it[1][3],                                                   // assemble opts dummy var
                    it[1][4],                                                   // circularization opts
                )
            }
            .set { circ_in }

        // Optional circularization (pass-through when switched off)
        CIRCULARIZE_userAsmb(circ_in)
        CIRCULARIZE_userAsmb.out.coverage_in.set { coverage_in }

        // Coverage
        coverage_userAsmb(coverage_in).set { coverage_out }

        COVERAGE_userAsmb_WRITE(coverage_out, min_len_lookup, min_len_summary,
                                query_ch.join_lookup, query_ch.run_blast_lookup)

    emit:
        blast_in      = COVERAGE_userAsmb_WRITE.out.blast_in
        cov_files     = COVERAGE_userAsmb_WRITE.out.cov_files
        join_eligible = COVERAGE_userAsmb_WRITE.out.join_eligible
        join_expected = COVERAGE_userAsmb_WRITE.out.join_expected
        join_flag     = COVERAGE_userAsmb_WRITE.out.join_flag
        join_redo     = COVERAGE_userAsmb_WRITE.out.join_redo
}


// No-reads variant: user-provided assembly, no raw data. Samples come straight
// from the DB (no PREPROCESS) and coverage() runs in its no-reads mode, deriving
// GC from the sequence and leaving depth/error stats empty.
workflow COVERAGE_userAsmb_noReads {
    main:
        channel.fromQuery(params.sqlRead, db: 'sqlite')
            .multiMap { it ->
                info: tuple(
                    it[0],                                          // ID
                    file(params.asmbDir + "/" + it[1]),             // assembly
                    it[2],                                          // topology
                    it[3],                                          // assemble opts dummy var
                    [ attempt:            it[5],                    // circularization opts
                      min_overlap:        it[6],
                      min_identity:       it[7],
                      min_junction_reads: it[8],
                      min_overhang:       it[9],
                      cpus:               it[10],
                      memory:             it[11] ]
                )
                gcode: tuple(it[0], it[12] == null ? 2 : (it[12] as Integer))
                find_opts: tuple(it[0], [ attempt:              it[13],
                      mitofinder_db:        it[14],
                      min_contig_length:    it[15],
                      min_identity:         it[16],
                      min_aligned_length:   it[17],
                      min_aligned_fraction: it[18],
                      max_candidates:       it[19],
                      min_genes:            it[20],
                      cpus:                 it[21],
                      memory:               it[22] ])
                min_len_scaffolds: tuple(it[0], it[4] == null ? 500 : (it[4] as Integer))
                min_len_summary:   tuple(it[0], it[4] == null ? 500 : (it[4] as Integer))
                join_lookup:       tuple(it[0], it[23] == null ? 0 : (it[23] as Integer))
                run_blast_lookup:  tuple(it[0], it[24] == null ? 1 : (it[24] as Integer))
            }
            .set { query_ch }

        // Optional mitogenome search runs first, so a multi-contig assembly is
        // cut down before anything is written to the database.
        query_ch.info
            .join(query_ch.gcode)
            .join(query_ch.find_opts)
            .set { find_in }
        FIND_MITO_userAsmb(find_in)
        FIND_MITO_userAsmb.out.sample_info.set { sample_info }
        query_ch.min_len_scaffolds.set { min_len_lookup }
        query_ch.min_len_summary.set { min_len_summary }

        // No reads to cross in; feed the assembly straight to the no-reads process
        CIRCULARIZE_userAsmb_noReads(sample_info)
        CIRCULARIZE_userAsmb_noReads.out.coverage_in.set { coverage_in }

        coverage_userAsmb_noReads(coverage_in).set { coverage_out }

        COVERAGE_userAsmb_WRITE(coverage_out, min_len_lookup, min_len_summary,
                                query_ch.join_lookup, query_ch.run_blast_lookup)

    emit:
        blast_in      = COVERAGE_userAsmb_WRITE.out.blast_in
        cov_files     = COVERAGE_userAsmb_WRITE.out.cov_files
        join_eligible = COVERAGE_userAsmb_WRITE.out.join_eligible
        join_expected = COVERAGE_userAsmb_WRITE.out.join_expected
        join_flag     = COVERAGE_userAsmb_WRITE.out.join_flag
        join_redo     = COVERAGE_userAsmb_WRITE.out.join_redo
}
