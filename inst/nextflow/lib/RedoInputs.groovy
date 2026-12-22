import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths

// Inputs of a sample that is not assembled in this run, read from its
// published assembly folder: out/<ID>/assemble/<assemble_opts>/
class RedoInputs {

    // [fastas, covs]: sorted, assembly_0 (a scaffold) excluded, limited to the
    // recorded path numbers when given; empty when the folder is missing
    static List files(String launchDir, String publishDir, String id, String opts, String paths) {
        def dir = Paths.get(launchDir, publishDir, id, 'assemble', opts)
        if (!Files.isDirectory(dir)) return [[], []]
        def keep = paths?.toString()?.tokenize(',')
        def all = Files.list(dir).withCloseable { it.iterator().toList() }
        def pick = { String tail ->
            all.findAll { Path f ->
                def n = f.fileName.toString()
                if (!n.startsWith("${id}_assembly_") || !n.endsWith(tail)) return false
                def p = n.substring("${id}_assembly_".length(), n.length() - tail.length())
                p ==~ /\d+/ && p != '0' && (!keep || keep.contains(p))
            }.sort { it.fileName.toString() }
        }
        [pick('.fasta'), pick('_coverageStats.csv')]
    }

    // Contig lengths of a FASTA, in file order
    static List lengths(Path fasta) {
        def out = []
        int n = -1
        fasta.eachLine { l ->
            if (l.startsWith('>')) { if (n >= 0) out << n; n = 0 }
            else if (n >= 0) n += l.trim().length()
        }
        if (n >= 0) out << n
        out
    }

    // "scaffold|accession|pident;..." as BLAST_GENBANK passes it to the join;
    // empty when the project cannot be read
    static String hits(String db, String sql, String id, int path) {
        try {
            def conn = AutoPick.connect(db)
            try {
                AutoPick.exec(conn, 'PRAGMA busy_timeout=60000')
                AutoPick.rows(conn, sql, [id, path]).collect { r ->
                    r.values().collect { it == null ? '' : it.toString() }.join('|')
                }.join(';')
            } finally {
                conn.close()
            }
        } catch (Throwable e) {
            ''
        }
    }
}
