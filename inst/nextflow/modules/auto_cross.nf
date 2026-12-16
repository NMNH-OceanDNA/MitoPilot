// Multi-method results of one sample aligned against each other.
process auto_cross {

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

    tag "${id}"

    input:
        tuple val(id), path(fastas)

    output:
        tuple val(id), path("cross.csv")

    shell:
    '''
    export OMP_NUM_THREADS=1 # fix for OpenBLAS blas_thread_init error
    Rscript -e "MitoPilot::compute_auto_cross(strsplit('!{fastas}', ' ')[[1]], 'cross.csv')"
    '''
}

params.sqlDeleteAutoCross = 'DELETE FROM auto_cross WHERE ID = ?'

params.sqlWriteAutoCross = '''INSERT INTO auto_cross
    (ID, path_a, scaffold_a, path_b, scaffold_b, block, len_a, len_b,
     a_start, a_end, b_start, b_end, strand, matches, cs, time_stamp)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)'''

// Driver-side write of one sample's comparison in a single transaction.
process write_auto_cross {

    executor 'local'
    // No `opts` input: set these so the config's opts-based defaults are not evaluated
    cpus 1
    memory 4.GB
    maxForks 1
    cache false
    errorStrategy 'ignore'
    tag "${id}"

    input:
    // val, not path: a native task sees a path input only by its staged name
    tuple val(id), val(cross)

    exec:
    def cell = { v -> (v == null || v.toString() in ['', 'NA', 'NaN', 'Inf', '-Inf']) ? null : v.toString() }
    def ts = params.ts as Long
    def rows = ((cross.size() > 0) ? cross.splitCsv(header: true, quote: '"') : []).collect { r ->
        [id.toString()] + ['path_a', 'scaffold_a', 'path_b', 'scaffold_b', 'block', 'len_a', 'len_b',
                           'a_start', 'a_end', 'b_start', 'b_end', 'strand', 'matches', 'cs'].collect { k -> cell(r[k]) } + [ts]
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
        def pragma = conn.prepareStatement("PRAGMA busy_timeout=30000"); pragma.execute(); pragma.close()
        conn.setAutoCommit(false)
        try {
            ([[params.sqlDeleteAutoCross, [id.toString()]]] +
             rows.collect { [params.sqlWriteAutoCross, it] }).each { sql, row ->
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
