nextflow.enable.dsl=2
include { fromQuery; sqlInsert } from 'plugin/nf-sqldb'
import groovy.transform.*
import groovy.util.*
import java.time.Instant

// Time stamp
params.ts = workflow.start.toInstant().getEpochSecond().toString()

// After every task and database write of the run has finished: old results of
// parameter sets assembled again are removed, multi-method samples whose methods
// all gave the same single contig are picked, and the kept-contigs list is rewritten.
workflow.onComplete {
    def db = "${workflow.launchDir}/.sqlite", out = "${workflow.launchDir}/${params.publishDir}"
    try {
        def cleaned = OutputTidy.cleanStale(out, workflow.start.toInstant().toEpochMilli())
        if (cleaned) log.info "Removed old results of ${cleaned.size()} re-assembled parameter set folder(s)"
    } catch (Throwable e) {
        log.warn "Old assembly results were not cleaned up: ${e.message}"
    }
    try {
        BlastRefs.drop("${workflow.workDir}/stored_refs".toString())
    } catch (Throwable e) {
        log.warn "Stored reference copies in the work folder were not removed: ${e.message}"
    }
    try {
        def searched = blastRedoFinish(db.toString(), params.ts as Long)
        if (searched) log.info "Searched GenBank again: ${searched.join(', ')}"
    } catch (Throwable e) {
        log.warn "Samples whose GenBank search was cut short were not queued again: ${e.message}"
    }
    try {
        def picked = AutoPick.run(db, out, params.ts as Long)
        if (picked) log.info "Identical multi-method results, one method selected automatically: ${picked.join(', ')}"
    } catch (Throwable e) {
        log.warn "Automatic selection of identical multi-method results was skipped: ${e.message}"
    }
    try {
        OutputTidy.writeIndex(db, out)
    } catch (Throwable e) {
        log.warn "The kept-contigs list (all_contigs_index.csv) was not updated: ${e.message}"
    }
}

// User-supplied-assembly projects with no raw reads: skip PREPROCESS + read
// mapping and derive coverage stats from the assembly itself. Signalled by the
// project .config setting rawDir = 'NA' (see new_project_userAsmb(no_raw_data)).
params.noRawData = (params.rawDir == 'NA')


// Modules
include {PREPROCESS} from './modules/preprocess_workflow.nf'
include {ASSEMBLE} from './modules/assemble_workflow.nf'
include {COVERAGE} from './modules/coverage_workflow.nf'
include {ANNOTATE; AUTO_FRESH} from './modules/annotate_workflow.nf'
include {CURATE} from './modules/curate_workflow.nf'
include {VALIDATE; ANNOTATE_FAILED} from './modules/validate_workflow.nf'
include {ORF} from './modules/orf_workflow.nf'
include {COVERAGE_userAsmb; COVERAGE_userAsmb_noReads} from './modules/coverage_userAsmb_workflow.nf'
include {BLAST_GENBANK} from './modules/blast_genbank_workflow.nf'
include {BLAST_REDO; blastRedoFinish} from './modules/blast_redo_workflow.nf'
include {BLAST_REF_FETCH} from './modules/blast_ref_fetch_workflow.nf'
include {BLAST_REF_ALIGN} from './modules/blast_ref_align_workflow.nf'
include {SCAFFOLD_JOIN} from './modules/scaffold_join_workflow.nf'
include {auto_checks; write_auto_checks} from './modules/auto_checks.nf'
include {auto_cross; write_auto_cross} from './modules/auto_cross.nf'

// ASSEMBLY WORKFLOW
workflow WF1 {

    PREPROCESS()
    ASSEMBLE(PREPROCESS.out[0])
    // COVERAGE runs for samples with a usable assembly regardless of whether
    // BLAST is requested; BLAST_GENBANK only runs for samples that still need
    // BLAST (status=4). See ASSEMBLE emit comments.
    COVERAGE(ASSEMBLE.out.cov)
    // Search GenBank again: finished samples searched from their published
    // contigs, mixed into the normal route from here on
    BLAST_REDO()
    BLAST_GENBANK(ASSEMBLE.out.blast.map{ it -> tuple(it[0], it[1], it[4], false) }.mix(BLAST_REDO.out.blast_in),
                  ASSEMBLE.out.join_flag.mix(BLAST_REDO.out.join_flag))
    // Join-eligible samples are withheld from the reference fetch's 4 -> 2
    // promotion: SCAFFOLD_JOIN owns their final state. Every other sample keeps
    // the old behaviour.
    BLAST_REF_FETCH(BLAST_GENBANK.out.ref_input, BLAST_GENBANK.out.sample_scaffolds, BLAST_GENBANK.out.ref_batches,
                    ASSEMBLE.out.join_flag.mix(BLAST_REDO.out.join_flag), BLAST_GENBANK.out.hit_saved)

    // Auto-join single-path multi-scaffold assemblies. Joined here (not just in
    // the app) so a reference-ordered Path 0 is ready before annotation. Gated to
    // eligible IDs that also have coverage + a fetched reference.
    //
    // remainder: true rather than plain inner joins, so a sample whose coverage
    // or reference fetch failed is reported instead of silently vanishing while
    // still counting as a success. Complete tuples are exactly what the inner
    // joins produced before.
    ASSEMBLE.out.join_eligible.mix(BLAST_REDO.out.join_eligible)
        .join(COVERAGE.out.cov_files.mix(BLAST_REDO.out.cov_files), remainder: true)
        .join(BLAST_REF_FETCH.out.ref_seq, remainder: true)
        .join(BLAST_GENBANK.out.scaffold_hits, remainder: true)
        .branch { row ->
            complete:   !row.contains(null)
            incomplete: true
        }
        .set { join_rows }

    // Incomplete rows include every sample that was never join-eligible at all
    // (COVERAGE and BLAST run for all of them), so restrict to the IDs that were
    // actually expected to reach the join before reporting anything as failed.
    // The filter comes FIRST: a remainder row for an ID with no left-hand entry
    // is emitted shorter than the full tuple, so the positions below are only
    // safe once the row is known to have come from join_eligible.
    join_rows.incomplete
        .join(ASSEMBLE.out.join_expected.mix(BLAST_REDO.out.join_expected).map { id -> tuple(id, true) })
        .map { row ->
            def missing = []
            if (row[4] == null) missing << 'the coverage statistics'
            if (row[5] == null) missing << 'the GenBank reference sequence'
            if (row[6] == null) missing << 'the BLAST hits for each contig'
            tuple(row[0], missing.join(', '), row[4] == null)
        }
        .set { join_dropped }

    // Third channel: samples the app queued for a join-only redo
    // (assemble.join_switch = 1). SCAFFOLD_JOIN rebuilds their inputs from the
    // published assembly output and mixes them into the same input channel, so
    // the join itself cannot tell the two routes apart.
    SCAFFOLD_JOIN(join_rows.complete, join_dropped, ASSEMBLE.out.join_redo, BLAST_REF_FETCH.out.held_saved)

    // Multi-method candidates: checks for every unit, on a side branch that
    // nothing waits on and that never writes a sample's state. Inputs come from
    // this run's channels only. A unit without coverage or a fetched reference
    // still runs, with the empty placeholder in place of the missing file.
    def no_file = file("${launchDir}/.MitoPilot_NO_FILE")
    if (!no_file.exists()) { no_file.text = '' }

    // (id, path, fasta) for each member path (AutoFull items only)
    ASSEMBLE.out.cov
        .filter { it[7] == 'AutoFull' }
        .flatMap { it ->
            def files = (it[1] instanceof List) ? it[1] : [it[1]]
            files.findAll { f -> f.name ==~ /.*_assembly_[1-9]\d*\.fasta$/ }
                 .collect { f -> tuple(it[0], (f.name =~ /_assembly_(\d+)\.fasta$/)[0][1] as Integer, f) }
        }
        .set { auto_fasta }

    // All member paths of a sample, compared against each other
    ASSEMBLE.out.cov
        .filter { it[7] == 'AutoFull' }
        .map { it ->
            def files = (it[1] instanceof List) ? it[1] : [it[1]]
            tuple(it[0], files.findAll { f -> f.name ==~ /.*_assembly_[1-9]\d*\.fasta$/ })
        }
        .filter { it[1] }
        .groupTuple()
        .map { id, fl -> tuple(id, fl.flatten()) }
        .set { auto_cross_in }

    auto_cross(auto_cross_in)
    write_auto_cross(auto_cross.out)

    COVERAGE.out.cov_files
        .flatMap { id, csvs ->
            csvs.findAll { f -> f.name ==~ /.*_assembly_\d+_coverageStats\.csv$/ }
                .collect { f -> tuple(id, (f.name =~ /_assembly_(\d+)_coverageStats\.csv$/)[0][1] as Integer, f) }
        }
        .set { path_cov }

    // One item per scaffold: (id, path, scaffold, fasta, coverage csv)
    auto_fasta
        .join(path_cov, by: [0, 1], remainder: true)
        .filter { row -> row[2] != null }
        .flatMap { id, path, fasta, csv ->
            // A header not ending in .<scaffold> is skipped, not fatal
            fasta.readLines().collectMany { h ->
                def m = h =~ /^>\S*\.(\d{1,9})(\s.*)?$/
                m.matches() ? [tuple(id, path, m.group(1) as Integer, fasta, csv ?: no_file)] : []
            }
        }
        .set { auto_units }

    // (id, accession) -> (sequence file, topology) for every fetched GenBank reference
    BLAST_REF_FETCH.out.ref_files
        .map { id, accession, seq_file, json_file ->
            def topology = ''
            try { topology = new groovy.json.JsonSlurper().parse(json_file)?.topology ?: '' } catch (ignored) {}
            tuple(tuple(id, accession), seq_file, topology.toString())
        }
        .set { ref_by_acc }

    // Per unit: its top hit, then its other candidates by rank, whichever were fetched;
    // (id, path, scaffold, top accession, sequence file, topology, [accessions], [files], [topologies]).
    // groupKey lets a unit go as soon as all its references arrive.
    BLAST_GENBANK.out.scaffold_map
        .map { id, path, scaffold, accession -> tuple(tuple(id, path, scaffold), accession) }
        .join(BLAST_GENBANK.out.candidates.map { id, path, scaffold, accs -> tuple(tuple(id, path, scaffold), accs) },
              remainder: true)
        .filter { unit, top, accs -> top != null }
        .flatMap { unit, top, accs ->
            def all = ([top] + (accs ?: [])).unique()
            all.withIndex().collect { acc, i -> tuple(tuple(unit[0], acc), unit, i, all.size()) }
        }
        .combine(ref_by_acc, by: 0)
        .map { key, unit, i, n, seq_file, topology -> tuple(groupKey(unit, n), i, key[1], seq_file, topology) }
        .groupTuple(remainder: true)
        .map { unit, idx, accs, seqs, topos ->
            def o = (0..<idx.size()).toList().sort { idx[it] }
            def u = unit.getGroupTarget()
            def alt = o.findAll { idx[it] > 0 }
            idx[o[0]] == 0 ? tuple(u[0], u[1], u[2], accs[o[0]], seqs[o[0]], topos[o[0]],
                                   accs[alt], seqs[alt], topos[alt]) : null
        }
        .filter { it != null }
        .set { unit_refs }

    // A unit with no reference comes back from remainder padded with one null
    auto_units
        .join(unit_refs, by: [0, 1, 2], remainder: true)
        .filter { row -> row[3] != null }
        .map { row ->
            def ref = (row.size() == 11) ? row[5..10] : ['', no_file, '', [], [], []]
            tuple(row[0], row[1], row[2], ref[0], row[3], row[4], ref[1], ref[2], ref[3], ref[4], ref[5])
        }
        .set { auto_checks_in }

    auto_checks(auto_checks_in)
    write_auto_checks(auto_checks.out)

}

// ASSEMBLY WORKFLOW - user provided assemblies
workflow WF1_userAsmb {

    // No-reads projects skip PREPROCESS entirely and pull samples straight from
    // the DB; read-based projects preprocess then map reads for coverage. Either
    // path emits the same channels, so everything below is invoked once.
    if (params.noRawData) {
        COVERAGE_userAsmb_noReads()
        cov = COVERAGE_userAsmb_noReads.out
    } else {
        PREPROCESS()
        COVERAGE_userAsmb(PREPROCESS.out[0])
        cov = COVERAGE_userAsmb.out
    }

    // Search GenBank again, mixed into the normal route as in WF1
    BLAST_REDO()
    BLAST_GENBANK(cov.blast_in.map { id, a, o -> tuple(id, a, o, false) }.mix(BLAST_REDO.out.blast_in),
                  cov.join_flag.mix(BLAST_REDO.out.join_flag))
    // Join-eligible samples are withheld from the reference fetch's 4 -> 2
    // promotion: SCAFFOLD_JOIN owns their final state.
    BLAST_REF_FETCH(BLAST_GENBANK.out.ref_input, BLAST_GENBANK.out.sample_scaffolds,
                    BLAST_GENBANK.out.ref_batches, cov.join_flag.mix(BLAST_REDO.out.join_flag),
                    BLAST_GENBANK.out.hit_saved)

    // remainder: true rather than plain inner joins, so a sample whose coverage
    // or reference fetch failed is reported instead of silently vanishing while
    // still counting as a success.
    cov.join_eligible.mix(BLAST_REDO.out.join_eligible)
        .join(cov.cov_files.mix(BLAST_REDO.out.cov_files), remainder: true)
        .join(BLAST_REF_FETCH.out.ref_seq, remainder: true)
        .join(BLAST_GENBANK.out.scaffold_hits, remainder: true)
        .branch { row ->
            complete:   !row.contains(null)
            incomplete: true
        }
        .set { join_rows }

    // Restrict to IDs actually expected to reach the join before reporting
    // anything as failed. The filter comes FIRST: a remainder row for an ID with
    // no left-hand entry is emitted shorter than the full tuple, so the
    // positions below are only safe once the row is known to be join_eligible.
    join_rows.incomplete
        .join(cov.join_expected.mix(BLAST_REDO.out.join_expected).map { id -> tuple(id, true) })
        .map { row ->
            def missing = []
            if (row[4] == null) missing << 'the coverage statistics'
            if (row[5] == null) missing << 'the GenBank reference sequence'
            if (row[6] == null) missing << 'the BLAST hits for each contig'
            tuple(row[0], missing.join(', '), row[4] == null)
        }
        .set { join_dropped }

    SCAFFOLD_JOIN(join_rows.complete, join_dropped, cov.join_redo, BLAST_REF_FETCH.out.held_saved)

}

// ANNOTATION WORKFLOW
workflow WF2 {

   ANNOTATE()
   CURATE(ANNOTATE.out[0])
   VALIDATE(CURATE.out[0])
   // Optional ORF-finder step: runs after validation on the finalized gene
   // models and appends any ORFs (in still-unannotated regions) to the db.
   ORF(VALIDATE.out.annotations, CURATE.out[0])
   BLAST_REF_ALIGN(VALIDATE.out.validated, CURATE.out[0])
   AUTO_FRESH(VALIDATE.out.validated, CURATE.out[0])
   ANNOTATE_FAILED(ANNOTATE.out.selected, ANNOTATE.out.ch, CURATE.out[0], VALIDATE.out.checked, VALIDATE.out.validated)

}
