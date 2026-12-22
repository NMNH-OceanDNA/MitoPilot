include {coverage} from './coverage.nf'

params.sqlWrite =   'UPDATE assemblies SET depth = ?, gc = ?, errors = ?, time_stamp = ? ' +
                    'WHERE ID=? and path=? and scaffold=?'

workflow COVERAGE {
    take:
        // released once the sample's contig rows are saved (ASSEMBLE), so the
        // depth write below finds them
        input
    
    main:
        
        input
            .filter{ it[1] ==~ /(?!.*assembly_0\.fasta$).*$/ }      // skip empty assemblies
            .map{ it ->
                tuple( 
                    it[0],                                          // ID
                    it[4],                                          // assemble opt_id
                    it[2],                                          // reads
                    (it[1] instanceof List) ? it[1] : [it[1]],       // assembly
                    it[7]                                             // assembler
                )                      
            }
            .set { coverage_items }
        coverage_items
            .transpose( by: 3 )                                     // transpose by assembly (process each assembly separately)                                       
            .set { coverage_in }

        // Coverage tasks per sample, so each sample's files go on as soon as its
        // own are in. A multi-method sample arrives in one item per method, so
        // its total is not known here: it is grouped at the end of the stage.
        coverage_items
            .filter { it -> it[4] != 'AutoFull' }
            .map { it -> tuple(it[0], it[3].size()) }
            .mix(coverage_items
                .filter { it -> it[4] == 'AutoFull' }
                .map { it -> tuple(it[0], Integer.MAX_VALUE) }
                .unique())
            .set { n_cov }

        coverage(coverage_in).set { coverage_out }

        // Coverage
        coverage_out
            .flatten()
            .filter{ it =~ /(.*coverageStats.csv)$/ }
            .splitCsv(header: true, sep: ',')
            .set { coverage_rows }
        coverage_rows
            .map { it ->
                tuple(
                    it.SeqId,
                    it.MeanDepth,
                    it.GC,
                    it.ErrorRate
                )
            }
            .groupTuple()
            .map { it -> 
                tuple(
                    it[1].join(' '),                   // mean depth  
                    it[2].join(' '),                   // gc
                    it[3].join(' '),                   // error rate
                    params.ts,                         // timestamp
                    it[0].split('\\.'),                // id, path, scaffold
                ).flatten()
            }
            .sqlInsert(statement: params.sqlWrite, db: 'sqlite')

    emit:
        // Per-ID coverageStats CSV files, for the scaffold-join step to stitch.
        cov_files = coverage_out
            .map { id, files, wd ->
                def fl = (files instanceof List) ? files : [files]
                tuple(id, fl.findAll { it.name ==~ /.*coverageStats\.csv/ })
            }
            .filter { id, csvs -> csvs.size() > 0 }
            .combine(n_cov, by: 0)
            .map { id, csvs, n -> tuple(groupKey(id, n), csvs) }
            .groupTuple(remainder: true)
            .map { key, lists -> tuple(key.getGroupTarget(), lists.flatten()) }
}