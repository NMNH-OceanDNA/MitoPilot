// GenBank references already stored in the project, written out the way the
// reference download writes them, so the download task can fall back to them.
class BlastRefs {

    static final String NUC = /^[ACGTNRYSWKMBDHVacgtnryswkmbdhv]+$/

    static String cell(v, boolean text) {
        if (v == null) return 'NA'
        text ? '"' + v.toString().replace('"', '""') + '"' : v.toString()
    }

    // Copies already written this run, by folder; shared by every sample
    static final Map written = [:]

    // One ref_<accession> folder for each accession whose stored copy is
    // complete: a nucleotide sequence and at least one annotated gene. Written
    // once per accession per run under base. Never throws; a copy that cannot
    // be read is simply not offered.
    static synchronized List stored(String db, List accs, String base) {
        def out = []
        if (!accs || !new File(db).isFile()) return out
        try {
            def conn = AutoPick.connect(db)
            try {
                AutoPick.exec(conn, 'PRAGMA busy_timeout=60000')
                accs.each { acc ->
                    def d = new File(new File(base, acc.toString()), "ref_${acc}".toString())
                    if (written.containsKey(d.path)) { out << written[d.path]; return }
                    def s = AutoPick.rows(conn, 'SELECT sequence, genetic_code, lineage, topology ' +
                                                'FROM blast_ref_sequences WHERE accession = ?', [acc])
                    def seq = s ? s[0].sequence?.toString()?.trim() : null
                    if (!seq || !(seq ==~ NUC)) return
                    def ann = AutoPick.rows(conn, 'SELECT gene, type, pos1, pos2, direction, ref_length, ' +
                                                  'partial_start, partial_stop FROM blast_ref_annotations ' +
                                                  'WHERE accession = ? ORDER BY pos1, gene', [acc])
                    if (!ann) return
                    d.mkdirs()
                    def cols = ['gene', 'type', 'pos1', 'pos2', 'direction', 'ref_length', 'partial_start', 'partial_stop']
                    def text = ['gene', 'type', 'direction']
                    new File(d, 'blast_ref_annotations.csv').text = ([cols.collect { cell(it, true) }.join(',')] +
                        ann.collect { r -> cols.collect { c -> cell(r[c], c in text) }.join(',') }).join('\n') + '\n'
                    new File(d, 'blast_ref_sequence.txt').text = seq + '\n'
                    def gc = s[0].genetic_code ?: 2
                    new File(d, 'blast_ref_genetic_code.txt').text = "${gc}\n"
                    new File(d, 'remote_blast_ref.json').text = groovy.json.JsonOutput.toJson([
                        accession: acc, blast_species: acc, blast_evalue: null, organism: null,
                        lineage: s[0].lineage?.toString(), sequence: seq, genetic_code: gc,
                        topology: s[0].topology?.toString() ?: 'linear',
                        pcg: ann.findAll { it.type == 'PCG' }.collect { [gene: it.gene, pos1: it.pos1, pos2: it.pos2, direction: it.direction] }
                    ])
                    written[d.path] = d.toPath()
                    out << d.toPath()
                }
            } finally {
                conn.close()
            }
        } catch (Throwable e) {
            return []
        }
        out
    }

    // When the top hit's usable stored copy was first stored, else ts
    static String key(String db, String top, String base, String ts) {
        if (!stored(db, [top], base)) return ts
        try {
            def conn = AutoPick.connect(db)
            try {
                def r = AutoPick.rows(conn, 'SELECT time_stamp FROM blast_ref_sequences WHERE accession = ?', [top])
                return r ? (r[0].time_stamp?.toString() ?: ts) : ts
            } finally {
                conn.close()
            }
        } catch (Throwable e) {
            return ts
        }
    }

    // A download that gave no reference at all: remembered in the work folder,
    // so its empty result is not reused
    static void missed(String base, String id, String ts) {
        new File(base).mkdirs()
        new File(base, id).text = ts
    }

    // The last run whose download gave this sample no reference, or ''
    static String missedIn(String base, String id) {
        def f = new File(base, id)
        f.isFile() ? f.text : ''
    }

    // The downloaded folders, then a stored copy for each accession the download missed
    static List fill(String db, List accs, List got, String base) {
        def have = got.collect { it.fileName.toString() }
        got + stored(db, accs.findAll { !have.contains("ref_${it}".toString()) }, base)
    }

    // End of run: the copies are staged into this run's tasks only
    static void drop(String base) {
        new File(base).deleteDir()
    }

    // A sample with no GenBank reference keeps no reference files from an earlier run
    static void clear(String dir) {
        new File(dir).listFiles()?.each { f ->
            if (f.isDirectory() && f.name.startsWith('blast_ref_')) f.deleteDir()
            else if (f.isFile() && f.name == 'remote_blast_ref.json') f.delete()
        }
    }
}
