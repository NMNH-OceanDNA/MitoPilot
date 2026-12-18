// End-of-run upkeep of the assembly output folders: old results of a parameter
// set that was assembled again are removed, and the list of kept contig files
// is rewritten from what is on disk.
class OutputTidy {

    static List setDirs(String outDir) {
        def out = []
        new File(outDir).listFiles()?.findAll { it.isDirectory() }?.each { s ->
            new File(s, 'assemble').listFiles()?.findAll { it.isDirectory() }?.each { out << [s.name, it] }
        }
        out
    }

    // A folder whose assembly was written by this run keeps only this run's files.
    // Every file the pipeline publishes is a fresh copy, cached tasks included, so
    // anything older than the run's start is left over from an earlier assembly.
    static List cleanStale(String outDir, long startMillis) {
        def cleaned = []
        setDirs(outDir).each { id, dir ->
            // the pointer file names the assembly task's work folder; a reused (cached)
            // task's folder is older than this run, and then nothing is cleaned
            def ptr = new File(dir, "NF_work_dir_assemble.txt")
            def work = ptr.isFile() ? ptr.readLines().findAll { it.trim() }.with { it ? it.last().trim() : '' } : ''
            def rerun = work && new File(work, ".command.begin").with { it.isFile() && it.lastModified() >= startMillis }
            if (!rerun) return
            def old = []
            dir.eachFileRecurse { f -> if (f.isFile() && f.lastModified() < startMillis) old << f }
            if (!old) return
            old.each { it.delete() }
            def dirs = []
            dir.eachDirRecurse { dirs << it }
            dirs.sort { -it.path.length() }.each { if (!it.list()) it.delete() }
            cleaned << "${id}/${dir.name}".toString()
        }
        cleaned
    }

    static String cell(v) {
        def s = (v == null ? '' : v.toString())
        (s.contains(',') || s.contains('"') || s.contains('\n')) ? '"' + s.replace('"', '""') + '"' : s
    }

    // One row per kept contig file found on disk; null when there are none and no index to refresh
    static File writeIndex(String db, String outDir) {
        def index = new File(outDir, 'all_contigs_index.csv')
        def found = []
        setDirs(outDir).each { id, dir ->
            dir.listFiles().findAll { it.isFile() && it.name.endsWith('_all_contigs.fasta.gz') }.each { found << [id, dir, it] }
        }
        if (!found && !index.exists()) return null
        // sets each sample is on now: its own, and the members of an unpicked multi-method set
        def current = [:].withDefault { [] as Set }
        try {
            def conn = AutoPick.connect(db)
            try {
                AutoPick.rows(conn, 'SELECT a.ID, a.assemble_opts, o.auto_members FROM assemble a ' +
                                    'LEFT JOIN assemble_opts o ON o.assemble_opts = a.assemble_opts').each { r ->
                    current[r.ID.toString()] << r.assemble_opts?.toString()
                    (r.auto_members ?: '').toString().split(';').findAll { it.contains('=') }
                        .each { current[r.ID.toString()] << it.split('=', 2)[1] }
                }
            } finally { conn.close() }
        } catch (Throwable ignored) {}
        def lines = ['sample,method,parameter_set,current,n_contigs,size_bytes,written,options,databases,path']
        found.sort { a, b -> a[0] <=> b[0] ?: a[1].name <=> b[1].name }.each { id, dir, f ->
            def info = [:]
            def note = new File(dir, f.name.replace('_all_contigs.fasta.gz', '_all_contigs_info.txt'))
            if (note.exists()) note.eachLine { l -> def i = l.indexOf('='); if (i > 0) info[l.substring(0, i)] = l.substring(i + 1) }
            lines << [id, info.method, dir.name, (dir.name in current[id]) ? 'yes' : 'no', info.n_contigs, f.length(),
                      new Date(f.lastModified()).format('yyyy-MM-dd HH:mm'), info.options, info.databases, f.absolutePath]
                .collect { cell(it) }.join(',')
        }
        index.text = lines.join('\n') + '\n'
        index
    }
}
