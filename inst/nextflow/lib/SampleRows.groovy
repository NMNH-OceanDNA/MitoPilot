// One assembled sample's database rows, saved in one transaction before
// anything downstream of the assembly runs for it
class SampleRows {

    // The option sets new annotate rows take over from the sample's first one
    static final String OPTS =
        'SELECT an.annotate_opts AS a, an.curate_opts AS c, an.orf_opts AS o, COALESCE(co.linear_complete, 0) AS lc ' +
        'FROM (SELECT annotate_opts, curate_opts, orf_opts, MIN(path) FROM annotate WHERE ID = ? GROUP BY ID) an ' +
        'LEFT JOIN curate_opts co ON co.curate_opts = an.curate_opts'

    // Contigs of the assembly files (">ID.path.contig topology"):
    // [ID, path, contig, length, length_raw, topology, time stamp, sequence, ignore, contig hash]
    static List contigs(String id, files, minLen, ts) {
        def out = []
        ((files instanceof List) ? files : [files]).each { f ->
            def head = null
            def seq = new StringBuilder()
            def close = {
                if (head != null) {
                    def h = head.split(/\s+/, 2)
                    def unit = h[0].tokenize('.')
                    int n = seq.length()
                    out << [id, unit[-2] as Integer, unit[-1] as Integer, n, n, h.size() > 1 ? h[1].trim() : null,
                            ts as Long, seq.toString(), n < (minLen as Integer) ? 1 : 0]
                }
            }
            f.eachLine { line ->
                if (line.startsWith('>')) { close(); head = line.substring(1); seq = new StringBuilder() }
                else seq.append(line.trim())
            }
            close()
        }
        // a longer hash only for a clash within one path
        def taken = [:].withDefault { [] as Set }
        out.sort(false) { a, b -> a[1] <=> b[1] ?: a[2] <=> b[2] }.each { it << contigHash(it[7], taken[it[1]]) }
        out
    }

    // Same result as contig_hashes() in R/contig_hash.R; adds the hash to `taken`
    static String contigHash(String seq, Set taken) {
        def md5 = seq.toUpperCase().md5()
        def h = (4..32).collect { md5.substring(0, it) }.find { !taken.contains(it) } ?: md5
        taken << h
        h
    }

    // row: [ID, assemble row values, contig rows, depth rows]
    // sql: delete, contig, depth, assemble, annotate, reset (optional)
    static void save(String db, List row, Map sql) {
        def run = { conn, s, args ->
            AutoPick.exec(conn, s.toString(), args.collect { v -> v instanceof CharSequence ? v.toString() : v })
        }
        AutoPick.connect(db).withCloseable { conn ->
            AutoPick.exec(conn, 'PRAGMA busy_timeout=60000')
            conn.autoCommit = false
            try {
                def (id, assemble, contigs, depths) = row
                // a write comes first: a transaction that starts by reading
                // fails at once, without waiting, when another write got in
                if (sql.reset) contigs.each { r -> run(conn, sql.reset, [id, r[1], r[2], r[7]]) }
                run(conn, sql.delete, [id, assemble[6]])
                contigs.each { r -> run(conn, sql.contig, r) }
                depths.each { r -> run(conn, sql.depth, r) }
                run(conn, sql.assemble, assemble)
                // one annotate row per contig that is not ignored
                AutoPick.rows(conn, OPTS, [id.toString()]).each { o ->
                    contigs.findAll { r -> r[8] == 0 }.each { r ->
                        def partial = (r[5] == 'circular' || (o.lc as Integer) == 1) ? 'no' : 'yes'
                        run(conn, sql.annotate, [id, r[1], r[2], r[5], partial, o.a, o.c, o.o])
                    }
                }
                conn.commit()
            } catch (Throwable e) {
                conn.rollback()
                throw e
            }
        }
    }
}
