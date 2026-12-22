// Quality checks for one multi-method candidate unit (ID, path, scaffold).
process auto_checks {

    executor params.blast_ref_align.executor
    container params.blast_ref_align.container

    cpus { (params.blast_ref_align.cpus instanceof Integer) ? params.blast_ref_align.cpus : 1 }
    // Method-call form, NOT `memory = ...`: the assignment form is not a process
    // directive, and the generic process block in .config would win instead.
    memory { (params.blast_ref_align.memory instanceof Number) ? params.blast_ref_align.memory.GB : null }
    clusterOptions {
        def opts = [
            (params.blast_ref_align.executor == 'sge') ? '-S /bin/bash' : '',
            (params.blast_ref_align.clusterOptions instanceof String) ? params.blast_ref_align.clusterOptions : ''
        ].findAll { it }.join(' ')
        opts ?: null
    }

    errorStrategy 'ignore'

    tag "${id}.${path}.${scaffold}"

    input:
        // A missing coverage file or reference arrives as an empty placeholder;
        // fixed stage names keep two placeholders from colliding. The other
        // references all share one file name, so they are numbered.
        tuple val(id), val(path), val(scaffold), val(accession), path(fasta), path(coverage_csv, stageAs: 'coverage.csv'), path(ref_seq, stageAs: 'ref_seq.txt'), val(ref_topology), val(alt_accessions), path(alt_refs, stageAs: 'alt_ref_?.txt'), val(alt_topologies)

    output:
        // alignment.csv is always created (empty without a reference): an
        // optional path inside a tuple output fails the task when missing.
        tuple val(id), val(path), val(scaffold), val(accession), path("checks.csv"), path("alignment.csv")

    shell:
    '''
    export OMP_NUM_THREADS=1 # fix for OpenBLAS blas_thread_init error
    Rscript -e "MitoPilot::compute_auto_checks( \
        seq_id = '!{id}.!{path}.!{scaffold}', \
        fasta = '!{fasta}', \
        coverage_csv = 'coverage.csv', \
        ref_seq_file = 'ref_seq.txt', \
        ref_topology = '!{ref_topology}', \
        checks_file = 'checks.csv', \
        alignment_file = 'alignment.csv', \
        ref_accession = '!{accession}', \
        alt_ref_files = strsplit('!{alt_refs}', ' ')[[1]], \
        alt_accessions = strsplit('!{alt_accessions.join(',')}', ',')[[1]], \
        alt_topologies = strsplit('!{alt_topologies.collect { it ?: 'NA' }.join(',')}', ',')[[1]] \
    )"
    [ -f alignment.csv ] || : > alignment.csv
    '''
}

params.sqlWriteAutoChecks = '''INSERT OR REPLACE INTO auto_checks
    (ID, path, scaffold, accession, ref_length, ref_complete, length_diff, repeat_bp, repeat_max,
     repeat_blocks, repeat_spike, depth_cv, depth_low, depth_high, error_mean, error_high, time_stamp)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)'''

params.sqlDeleteAutoAlignment = 'DELETE FROM blast_ref_alignment WHERE ID = ? AND path = ? AND scaffold = ?'

params.sqlWriteAutoAlignment = '''INSERT OR REPLACE INTO blast_ref_alignment
    (ID, path, scaffold, accession, aligned_sample, aligned_ref, rotation, ref_length, ref_start, strand, sample_rotation, time_stamp)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)'''

// Driver-side write of one unit's checks (and alignments) in a single transaction.
process write_auto_checks {

    executor 'local'
    // No `opts` input: set these so the config's opts-based defaults are not evaluated
    cpus 1
    memory 4.GB
    maxForks 1
    cache false
    errorStrategy 'ignore'
    tag "${id}.${path}.${scaffold}"

    input:
    // val, not path: a native task sees a path input only by its staged name
    tuple val(id), val(path), val(scaffold), val(accession), val(checks), val(alignment)

    exec:
    def cell = { v -> (v == null || v.toString() in ['', 'NA', 'NaN', 'Inf', '-Inf']) ? null : v.toString() }
    def ts = params.ts as Long
    def chk = checks.splitCsv(header: true, quote: '"')
    if (!chk) throw new RuntimeException("Empty checks file")
    def c = chk[0]
    def key = [id.toString(), path, scaffold, cell(accession)]
    def check_row = key + [c.ref_length, c.ref_complete, c.length_diff, c.repeat_bp, c.repeat_max,
                           c.repeat_blocks, c.repeat_spike, c.depth_cv, c.depth_low, c.depth_high,
                           c.error_mean, c.error_high].collect(cell) + [ts]
    // Not a file (annotation workflow): the unit's alignments are left to BLAST_REF_ALIGN
    def own_aln = alignment instanceof java.nio.file.Path
    def aln = (own_aln && alignment.size() > 0) ? alignment.splitCsv(header: true, quote: '"') : []
    // An incomplete alignment would break NOT NULL and roll back the checks row
    def aln_rows = aln.collect { a ->
        key[0..2] + ['accession', 'aligned_sample', 'aligned_ref', 'rotation', 'ref_length', 'ref_start',
                     'strand', 'sample_rotation'].collect { k -> cell(a[k]) } + [ts]
    }.findAll { !it.contains(null) }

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
        def pragma = conn.prepareStatement("PRAGMA busy_timeout=60000"); pragma.execute(); pragma.close()
        conn.setAutoCommit(false)
        try {
            ((own_aln ? [[params.sqlDeleteAutoAlignment, key[0..2]]] : []) + [[params.sqlWriteAutoChecks, check_row]] +
             aln_rows.collect { [params.sqlWriteAutoAlignment, it] }).each { sql, row ->
                def st = conn.prepareStatement(sql)
                row.eachWithIndex { v, i -> st.setObject(i + 1, v) }
                st.executeUpdate(); st.close()
            }
            conn.commit()
        } catch (Throwable e) {
            conn.rollback()
            throw e
        }
    } finally {
        conn.close()
    }
}
