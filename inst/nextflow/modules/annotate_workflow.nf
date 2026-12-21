include {annotate} from './annotate.nf'
include {prepare_ref_db} from './prepare_ref_db.nf'
include {auto_checks as auto_checks_annotated; write_auto_checks as write_auto_checks_annotated} from './auto_checks.nf'
include {auto_cross as auto_cross_annotated; write_auto_cross as write_auto_cross_annotated} from './auto_cross.nf'

// ANNOTATE runs per (ID, path, scaffold): each non-ignored scaffold is its own
// annotation unit, annotated independently through the original MitoPilot flow
// (its own MITOS/tRNAscan run + its own output files ID_annotations_<path>_<scaffold>.csv).
// annotate() processes only this unit's scaffold by ignoring every OTHER scaffold
// of the path (ignore_scaffolds subquery). annotate_opts is the unit's own set;
// the unit is gated on annotate_switch=1 AND annotate_lock=0. User-supplied
// assemblies follow the same contract: each contig is its own unit, seeded by
// COVERAGE_userAsmb_WRITE. asm_dir is the folder holding the unit's FASTA and
// coverage file: an unpicked multi-method unit's own method set (auto_candidates
// block = path / 100), else assemble_opts.

params.sqlRead =    'SELECT DISTINCT a.ID, a.path, a.scaffold, b.assemble_opts, ' +
                        'd.cpus, d.memory, d.ref_db, d.ref_dir, d.mitos_opts, d.use_mitos_best, d.trnaScan_opts, d.start_gene, d.arwen_opts, d.use_arwen, d.aragorn_opts, d.use_aragorn, ' +
                        'd.use_mitofinder, d.mitofinder_db, d.mitofinder_new_genes, d.mitofinder_allow_introns, d.mitofinder_opts, ' +
                        "(SELECT GROUP_CONCAT(a2.scaffold, ',') FROM assemblies a2 WHERE a2.ID = a.ID AND a2.path = a.path AND a2.scaffold != a.scaffold) AS ignore_scaffolds, " +
                        'd.coverage_trim, d.retain_low_conf_trna, d.use_mitos, d.use_trnaScan, f.genetic_code, d.rescue_no_trna, d.run_tools, ' +
                        'COALESCE((SELECT c.assemble_opts FROM auto_candidates c WHERE c.ID = a.ID AND c.block = a.path / 100), ' +
                        'b.assemble_opts) AS asm_dir ' +
                    'FROM assemblies a ' +
                    'JOIN assemble b ON a.ID = b.ID ' +
                    'JOIN annotate an ON an.ID = a.ID AND an.path = a.path AND an.scaffold = a.scaffold ' +
                    'JOIN annotate_opts d ON d.annotate_opts = an.annotate_opts ' +
                    'JOIN samples f ON a.ID = f.ID ' +
                    'WHERE b.assemble_lock = 1 ' +
                    'AND a.ignore = 0 ' +
                    'AND an.annotate_switch = 1 AND an.annotate_lock = 0 ' +
                    // a multi-method result left out of annotation (keep = 0) is never run
                    'AND NOT EXISTS (SELECT 1 FROM auto_candidates k WHERE k.ID = a.ID AND k.block = a.path / 100 AND COALESCE(k.keep, 1) != 1)'

workflow ANNOTATE {
    // Placeholder for the optional MitoFinder reference. It lives under launchDir,
    // which every task already mounts; the pipeline's own directory is the
    // installed R library, which Docker Desktop does not share (docker exit 125).
    def mitofinder_placeholder = file("${launchDir}/.MitoPilot_NO_FILE")
    if (!mitofinder_placeholder.exists()) { mitofinder_placeholder.text = '' }


    channel.fromQuery(params.sqlRead, db: 'sqlite')
        .map{ it ->

            // Check if refDir is a GitHub link
            if (it[7]?.contains('githubusercontent')) {
                if (!it[6].endsWith('.tar.gz')) {
                    it[6] = it[6] + '.tar.gz'
                }
            }

            // params.publishDir is relative, so resolve against launchDir (as CURATE does).
            def assembleRel = params.publishDir + '/' + it[0] + '/assemble/' + it[29]
            def assemblyRel = assembleRel + '/' + it[0] + '_assembly_' + it[1] + '.fasta'
            // Only judged when the project output tree is local; the unit is still
            // emitted either way so annotate() fails as loudly as it always has.
            def outRoot = new File(launchDir.toString(), params.publishDir)
            if (outRoot.isDirectory() && !new File(launchDir.toString(), assemblyRel).exists()) {
                def assembleBase = new File(outRoot, it[0] + '/assemble')
                def onDisk = assembleBase.isDirectory() ?
                    assembleBase.listFiles()?.findAll { d -> d.isDirectory() && !d.name.startsWith('.') }?.collect { d -> d.name }?.sort() : null
                log.warn "ANNOTATE: ${it[0]} (path ${it[1]}, scaffold ${it[2]}): expected assembly ${assemblyRel} not found. " +
                    (onDisk ?
                        "Assembly parameter set directories present for this sample: ${onDisk.join(', ')}. " +
                        "assemble_opts may have been changed after this sample was assembled, or the published output may have been moved or deleted." :
                        "No assembly output is present for this sample at all; it may have been moved or deleted.")
            }

            def userAnnot = file("${launchDir}/user_annotations/${it[0]}_annotations.csv")

            tuple(
                it[0],                                          // ID
                it[1],                                          // path
                it[2],                                          // scaffold
                file(assemblyRel),                              // Assembly (per-path; annotate() isolates this scaffold)
                file(                                           // Coverage (per-path; subset to this scaffold)
                    assembleRel + '/' +
                    it[0] + '_assembly_' + it[1] + '_coverageStats.csv'
                ),
                [
                    cpus:  it[4],                                      // cpus
                    memory: it[5],                                     // memory
                    ref_db: it[6],                                     // mitos_ref_db
                    ref_dir: it[7],                                    // mitos_ref_dir
                    mitos: it[8],                                      // mitos_opts
                    use_mitos_best: it[9],                             // use_mitos_best toggle
                    trnaScan: it[10],                                  // trnaScan_opts
                    start_gene: it[11],                                // starting gene for rotation
                    arwen: it[12],                                     // arwen_opts
                    use_arwen: it[13],                                 // use_arwen toggle
                    aragorn: it[14],                                   // aragorn_opts
                    use_aragorn: it[15],                               // use_aragorn toggle
                    use_mitofinder: it[16] != null ? it[16] as Integer : 0,  // use_mitofinder toggle (default off)
                    mitofinder_new_genes: it[18] != null ? it[18] as Integer : 0,   // --new-genes toggle
                    mitofinder_allow_introns: it[19] != null ? it[19] as Integer : 0, // --allow-intron toggle
                    mitofinder_opts: it[20] ?: '',                     // free-form MitoFinder options
                    ignore_scaffolds: it[21] ?: '',                    // every OTHER scaffold of the path (isolate this unit)
                    coverage_trim: it[22] != null ? it[22] as Integer : 1,  // coverage trimming toggle (default on)
                    retain_low_conf_trna: it[23] != null ? it[23] as Integer : 0,  // retain low-conf (NNN) tRNAs (default off)
                    use_mitos: it[24] != null ? it[24] as Integer : 1,      // use_mitos toggle (default on)
                    use_trnaScan: it[25] != null ? it[25] as Integer : 1,   // use_trnaScan toggle (default on)
                    genetic_code: it[26],                                   // per-sample genetic code (from samples table)
                    rescue_no_trna: it[27] != null ? it[27] as Integer : 1,  // second MITOS2 pass without tRNA prediction (default on)
                    run_tools: it[28] != null ? it[28] as Integer : 1       // run MITOS2/tRNAscan alongside imported features (default on)
                ],
                file(it[7] + "/" + it[6]),                              // MITOS ref dir + clade (tarball)
                it[6].replaceFirst(/\.tar\.gz$/, ''),               // ref_db without ".tar.gz"
                file((it[17] != null && it[17].toString().trim()) ? it[17] : mitofinder_placeholder),  // MitoFinder reference .gb (or placeholder)
                userAnnot.exists() ? userAnnot : []          // [] is Nextflow's optional-path idiom
            )
        }
        .set { annotate_pre }

    // Extract each unique MITOS ref DB tarball once (shared, read-only), then hand
    // every unit the extracted directory in place of the tarball.
    prepare_ref_db(
        annotate_pre.map { t -> tuple(t[7], t[6]) }.unique { it[0] }
    ).set { annotate_refdirs }

    annotate_pre
        .map { t -> tuple(t[7], t) }
        .combine(annotate_refdirs, by: 0)
        .map { clade, t, refdir ->
            tuple(t[0], t[1], t[2], t[3], t[4], t[5], refdir, t[7], t[8], t[9])
        }
        .set { annotate_in }

    annotate(annotate_in).set { annotate_out }

    emit:
           ch = annotate_out[0]
           selected = annotate_pre.map { t -> tuple(t[0], t[1], t[2]) }

}

// Units of unpicked multi-method samples in this run: the sample has candidates and its
// assemble_opts is none of them (assemble.auto_set is absent from user-assembly
// databases). Per unit: the top GenBank reference the checks use, and how many units
// the sample has in this run.
params.sqlReadAutoFresh = 'SELECT a.ID, a.path, a.scaffold, r.accession, r.sequence, ' +
                          "COALESCE(r.topology, '') AS topology, " +
                          '(SELECT COUNT(*) FROM assemblies a2 JOIN annotate n2 ON n2.ID = a2.ID AND n2.path = a2.path ' +
                          'AND n2.scaffold = a2.scaffold WHERE a2.ID = a.ID AND a2.path > 0 AND a2.ignore = 0 ' +
                          'AND n2.annotate_switch = 1 AND n2.annotate_lock = 0 ' +
                          'AND NOT EXISTS (SELECT 1 FROM auto_candidates k WHERE k.ID = a2.ID AND k.block = a2.path / 100 AND COALESCE(k.keep, 1) != 1)) AS n_units ' +
                      'FROM assemblies a ' +
                      'JOIN assemble b ON a.ID = b.ID ' +
                      'JOIN annotate an ON an.ID = a.ID AND an.path = a.path AND an.scaffold = a.scaffold ' +
                      'LEFT JOIN blast_ref_sequences r ON r.accession = (SELECT c.accession FROM blast_ref_candidates c ' +
                          'WHERE c.ID = a.ID AND c.path = a.path AND c.scaffold = a.scaffold ORDER BY c.rank LIMIT 1) ' +
                      'WHERE b.assemble_lock = 1 AND a.path > 0 AND a.ignore = 0 ' +
                      'AND an.annotate_switch = 1 AND an.annotate_lock = 0 ' +
                      'AND EXISTS (SELECT 1 FROM auto_candidates k WHERE k.ID = a.ID) ' +
                      'AND NOT EXISTS (SELECT 1 FROM auto_candidates k WHERE k.ID = a.ID AND k.assemble_opts = b.assemble_opts) ' +
                      'AND NOT EXISTS (SELECT 1 FROM auto_candidates k WHERE k.ID = a.ID AND k.block = a.path / 100 AND COALESCE(k.keep, 1) != 1) ' +
                      'ORDER BY a.ID, a.path, a.scaffold'

// Annotation rotates, trims and may reverse-complement each contig, so the checks and
// comparisons saved at assembly time no longer fit. Once the validate writer has
// committed a unit of an unpicked multi-method sample, its checks run again on the
// annotated FASTA and coverage; once all the sample's units of this run are in, the
// comparison of those FASTAs. Both replace the old rows with this run's time stamp.
workflow AUTO_FRESH {
    take:
        validated   // (id, path, scaffold), after the commit
        curate_out  // (id, path, scaffold, annotations, assembly_fasta, coverage, work_dir)

    main:
        def no_file = file("${launchDir}/.MitoPilot_NO_FILE")
        if (!no_file.exists()) { no_file.text = '' }

        // (id, path, scaffold, accession, reference sequence, reference topology, units of the sample)
        channel.fromQuery(params.sqlReadAutoFresh, db: 'sqlite').set { units }

        // One file per reference, as the checks step reads it; accession -> file
        units
            .filter { it[4] }
            .map { it -> tuple("${it[3]}.txt".toString(), it[4]) }
            .unique { it[0] }
            .collectFile()
            .toList()
            .map { fl -> fl.collectEntries { f -> [(f.name - ~/\.txt$/): f] } }
            .set { ref_files }

        validated
            .unique()
            .join(curate_out.map { it -> tuple(it[0], it[1], it[2], it[4], it[5]) }, by: [0, 1, 2])
            .join(units, by: [0, 1, 2])
            .set { done_units }  // (id, path, scaffold, fasta, coverage, accession, ref sequence, ref topology, units)

        done_units
            .combine(ref_files)
            .map { id, path, scaffold, fasta, cov, acc, ref, topo, n, refs ->
                tuple(id, path, scaffold, acc ?: '', fasta, cov, refs[acc] ?: no_file, ref ? topo : '', [], [], [])
            }
            | auto_checks_annotated
        // '' in place of the alignment file: this run's alignments belong to BLAST_REF_ALIGN
        auto_checks_annotated.out
            .map { id, path, scaffold, acc, checks, aln -> tuple(id, path, scaffold, acc, checks, '') }
            | write_auto_checks_annotated

        done_units
            .map { it -> tuple(groupKey(it[0], it[8] as Integer), it[3]) }
            .groupTuple(remainder: true)
            .map { key, fl -> tuple(key.getGroupTarget(), fl) }
            | auto_cross_annotated
        write_auto_cross_annotated(auto_cross_annotated.out)
}
