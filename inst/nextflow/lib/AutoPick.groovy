// Multi-method samples whose methods all gave the same single contig get one
// result kept at the end of the run, so nothing waits on a manual pick.
// Mirrors auto_pick_candidate() in R/auto_assembly.R, minus the undo backup:
// the dropped results are the same sequence.
class AutoPick {

    static final List PREFER = ['GetOrganelle', 'MitoFinder', 'MitoZ']
    static final String FROM = 'ACGTURYSWKMBDHVN', TO = 'TGCAAYRSWMKVHDBN'

    static String revcomp(String s) {
        def sb = new StringBuilder(s.length())
        for (int i = s.length() - 1; i >= 0; i--) {
            int k = FROM.indexOf((int) s.charAt(i))
            sb.append(k < 0 ? s.charAt(i) : TO.charAt(k))
        }
        sb.toString()
    }

    // Same length is checked first, so a match inside the doubled circle is the same circle
    static boolean same(String a, String b, boolean circular) {
        if (a.length() != b.length()) return false
        def ref = circular ? a + a : a
        ref.contains(b) || ref.contains(revcomp(b))
    }

    static List rows(conn, String sql, List args = []) {
        def st = conn.prepareStatement(sql)
        try {
            args.eachWithIndex { v, i -> st.setObject(i + 1, v) }
            def rs = st.executeQuery(), md = rs.metaData, out = []
            while (rs.next()) out << (1..md.columnCount).collectEntries { [md.getColumnLabel(it), rs.getObject(it)] }
            out
        } finally { st.close() }
    }

    // Rows changed (-1 for a statement that changes none, such as a PRAGMA)
    static int exec(conn, String sql, List args = []) {
        def st = conn.prepareStatement(sql)
        try {
            args.eachWithIndex { v, i -> st.setObject(i + 1, v) }
            st.execute()
            return st.updateCount
        } finally { st.close() }
    }

    static connect(String db) {
        def cls = null
        try {
            def pcl = nextflow.plugin.Plugins.manager?.getPluginClassLoader('nf-sqldb')
            if (pcl) cls = pcl.loadClass('org.sqlite.JDBC')
        } catch (Throwable ignored) {}
        if (cls == null) cls = Class.forName('org.sqlite.JDBC')
        cls.getDeclaredConstructor().newInstance().connect("jdbc:sqlite:${db}", new Properties())
    }

    // The member to keep ([set, assembler, block, topology]) or null
    static Map choice(conn, String id, String autoSet, long ts) {
        def mem = rows(conn, 'SELECT auto_members FROM assemble_opts WHERE assemble_opts = ?', [autoSet])
        def members = (mem ? mem[0].auto_members ?: '' : '').toString().split(';').findAll { it.contains('=') }
            .collect { def p = it.split('=', 2); [block: p[0] as Integer, set: p[1]] }
        if (members.size() < 2) return null
        def ok = rows(conn, "SELECT assemble_opts, block FROM auto_candidates WHERE ID = ? AND status = 'ok' AND time_stamp = ?",
                      [id, ts]).collect { "${it.assemble_opts}\t${it.block}".toString() } as Set
        def asm = rows(conn, 'SELECT path, sequence, topology FROM assemblies WHERE ID = ? AND path > 0', [id])
        if (asm.size() != members.size()) return null
        for (m in members) {
            def a = asm.findAll { ((it.path as Integer).intdiv(100)) == m.block }
            if (a.size() != 1 || a[0].sequence == null || !ok.contains("${m.set}\t${m.block}".toString())) return null
            m.seq = a[0].sequence.toString().toUpperCase()
            m.topology = a[0].topology?.toString()
        }
        def first = members[0]
        if (members.any { it.topology != first.topology || !same(first.seq, it.seq, first.topology == 'circular') }) return null
        members.each { m ->
            def o = rows(conn, 'SELECT assembler FROM assemble_opts WHERE assemble_opts = ?', [m.set])
            m.assembler = o ? o[0].assembler?.toString() : null
            m.rank = PREFER.indexOf(m.assembler)
            if (m.rank < 0) m.rank = PREFER.size()
        }
        members.min { it.rank }
    }

    // The note's [blast] or [ref] part (the sample has no GenBank reference) is kept after it
    static String keepRefNote(String note, prev) {
        def p = prev?.toString() ?: ''
        def i = [p.indexOf('[blast]'), p.indexOf('[ref]')].findAll { it >= 0 }
        i ? (note ? note + '; ' : '') + p.substring(i.min()) : note
    }

    static void pick(conn, String id, Map m) {
        def tables = rows(conn, "SELECT name FROM sqlite_master WHERE type = 'table'").collect { it.name.toString() }
        def cols = { t -> rows(conn, "PRAGMA table_info(\"${t}\")").collect { it.name.toString() } }
        conn.setAutoCommit(false)
        try {
            tables.findAll { t -> cols(t).containsAll(['ID', 'path']) }.each { t ->
                exec(conn, "DELETE FROM \"${t}\" WHERE ID = ? AND path > 0 AND CAST(path AS INTEGER) / 100 != ?", [id, m.block])
            }
            // an older pick's undo data would bring back results from before this run
            ['blast_ref_alignment', 'auto_cross', 'auto_pick_backup'].findAll { it in tables }.each { t ->
                exec(conn, "DELETE FROM ${t} WHERE ID = ?", [id])
            }
            def lens = rows(conn, 'SELECT length FROM assemblies WHERE ID = ? AND ignore = 0', [id])
                .collect { it.length as Long }.sort().reverse()
            def prev = rows(conn, 'SELECT assemble_notes AS n FROM assemble WHERE ID = ?', [id])
            exec(conn, 'UPDATE assemble SET paths = 1, topology = ?, length = ?, scaffolds = ?, assemble_notes = ?, ' +
                       'assemble_opts = ?, auto_pick = ? WHERE ID = ?',
                 [m.topology, lens ? lens.join(';') : null, lens.size(),
                  keepRefNote("All methods gave identical results; ${m.assembler} selected automatically".toString(),
                              prev ? prev[0].n : null),
                  m.set, m.set, id])
            conn.commit()
        } catch (Throwable e) {
            conn.rollback()
            throw e
        } finally {
            conn.setAutoCommit(true)
        }
    }

    // BLAST results and fetched references sit under the multi-method set's folder; the
    // kept method's folder needs them for annotation
    static void copyRefs(conn, String id, String outDir, String autoSet, String set) {
        def from = new File("${outDir}/${id}/assemble/${autoSet}"), to = new File("${outDir}/${id}/assemble/${set}")
        if (!from.isDirectory()) return
        def accs = (rows(conn, 'SELECT blast_accession AS a FROM assemble WHERE ID = ?', [id]) +
                    rows(conn, 'SELECT accession AS a FROM blast_ref_candidates WHERE ID = ?', [id]) +
                    rows(conn, 'SELECT blast_accession AS a FROM assemblies WHERE ID = ?', [id]))
            .collect { it.a }.findAll { it != null }.collect { "blast_ref_${it}".toString() } as Set
        to.mkdirs()
        from.listFiles().findAll { it.name ==~ /^blast_genbank_.*/ || it.name == 'blast_db_VERSION.txt' || it.name in accs }.each { f ->
            def dst = new File(to, f.name).toPath()
            if (f.isDirectory()) {
                f.eachFileRecurse { x ->
                    def d = dst.resolve(f.toPath().relativize(x.toPath()).toString())
                    if (x.isDirectory()) d.toFile().mkdirs()
                    else { d.parent.toFile().mkdirs(); java.nio.file.Files.copy(x.toPath(), d, java.nio.file.StandardCopyOption.REPLACE_EXISTING, java.nio.file.StandardCopyOption.COPY_ATTRIBUTES) }
                }
            } else {
                java.nio.file.Files.copy(f.toPath(), dst, java.nio.file.StandardCopyOption.REPLACE_EXISTING, java.nio.file.StandardCopyOption.COPY_ATTRIBUTES)
            }
        }
    }

    // Returns the IDs picked. Only samples finished by the run stamped `ts` are looked at.
    static List run(String db, String outDir, long ts) {
        def picked = []
        def conn = connect(db)
        try {
            exec(conn, 'PRAGMA busy_timeout=60000')
            def tables = rows(conn, "SELECT name FROM sqlite_master WHERE type = 'table'").collect { it.name.toString() }
            if (!('auto_candidates' in tables)) return picked
            def ids = rows(conn, 'SELECT ID, auto_set FROM assemble WHERE auto_set IS NOT NULL AND auto_pick IS NULL ' +
                                 'AND assemble_opts = auto_set AND assemble_switch = 2 AND assemble_lock = 0')
            ids.each { r ->
                def id = r.ID.toString(), autoSet = r.auto_set.toString()
                try {
                    def m = choice(conn, id, autoSet, ts)
                    if (m == null) return
                    pick(conn, id, m)
                    picked << id
                    try { copyRefs(conn, id, outDir, autoSet, m.set.toString()) }
                    catch (Throwable e) {
                        System.err.println("AutoPick: ${id} picked, but its BLAST results could not be copied to ${m.set}: ${e.message}")
                    }
                } catch (Throwable e) {
                    System.err.println("AutoPick: skipped ${id}: ${e.message}")
                }
            }
        } finally {
            conn.close()
        }
        picked
    }
}
