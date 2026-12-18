params.mitoz_condaenv = 'mitoz'

process assemble {

    // debug true

    executor params.assemble.executor
    container params.assemble.container

    // raw_contigs.fa stays in the work folder; archive_contigs saves it when asked
    publishDir "${launchDir}/${params.publishDir}", overwrite: true, mode: 'copy',
        saveAs: { fn -> fn.endsWith('raw_contigs.fa') ? null : fn }

    // past maxRetries Nextflow turns 'retry' into a run abort; skip the sample instead
    errorStrategy { task.exitStatus in 137..140 && task.attempt <= params.assemble.maxRetries ? 'retry' : 'ignore' }
    maxRetries { params.assemble.maxRetries }

    tag "${id}"

    input:
    tuple val(id), val(opts_id), path(reads), val(opts), path(dbs), path(mf_db), val(genetic_code), val(max_paths), val(max_scaffolds), path(ref)

    output:
    tuple val("${id}"), path("${id}/assemble/${opts_id}/${id}_assembly_*.fasta"), path("${id}/assemble/${opts_id}/${id}_reads.tar.gz"), path("${id}/assemble/${opts_id}/${id}_summary.txt"), val("${opts_id}"), path("${id}/assemble/${opts_id}/assembler.log.txt"), path("${id}/assemble/${opts_id}/NF_work_dir_assemble.txt"), val("${opts.assembler}"), val(max_paths), val(max_scaffolds)
    path("${id}/assemble/${opts_id}/maptoref", optional: true)
    tuple val("${id}"), val("${opts_id}"), val("${opts.assembler}"), path("${id}/assemble/${opts_id}/raw_contigs.fa"), optional: true

    shell:
    workingDir = "${id}/assemble"
    outDir = "${workingDir}/${opts_id}"
    pathOffset = (opts.path_offset ?: 0) as int
    pathNum = pathOffset ? '{= $_ = $job->seq() + ' + pathOffset + ' =}' : '{#}'
    pathOne = 1 + pathOffset
    mitozArgs = [id, reads[0], reads[1], outDir, opts.mitoz_clade, genetic_code.intValue(), opts.cpus, opts.memory, opts.mitoz, params.mitoz_condaenv, pathOffset]
        .collect { "'" + (it == null ? '' : it.toString()).replace("'", "'\\''") + "'" }.join(' ')


    '''
    # The assembler's full contig set ($1) is left where the "Keep all contigs" step
    # can pick it up: a hard link, so nothing is stored twice.
    raw_contigs() {
        [ -n "${1:-}" ] && [ -s "$1" ] || return 0
        ln -f "$(readlink -f "$1")" !{outDir}/raw_contigs.fa 2>/dev/null || cp -L "$1" !{outDir}/raw_contigs.fa
    }
    if [ !{pathOffset} -gt 0 ]; then
        # Auto member: a failed assembler still leaves an empty result. A
        # signal death stays a task failure (retried, and never cached).
        top=$PWD
        auto_fail() {
            rc=$?
            [ "$rc" -eq 0 ] && return
            if [ "$rc" -ge 137 ] && [ "$rc" -le 140 ]; then exit "$rc"; fi
            cd "$top"
            mkdir -p !{outDir}
            rm -f !{outDir}/!{id}_assembly_*.fasta
            echo ">No assembly found" > !{outDir}/!{id}_assembly_0.fasta
            echo "MitoPilot: assembler exited with status $rc" >> !{outDir}/assembler.log.txt
            touch !{outDir}/!{id}_summary.txt !{outDir}/opts.txt
            [ -f !{outDir}/!{id}_reads.tar.gz ] || tar -czf !{outDir}/!{id}_reads.tar.gz -T /dev/null
            echo "Nextflow assemble working directory:" > !{outDir}/NF_work_dir_assemble.txt
            echo "$top" >> !{outDir}/NF_work_dir_assemble.txt
            exit 0
        }
        trap auto_fail EXIT
    fi
    mkdir -p !{workingDir}
    if [ "!{opts.assembler}" = "GetOrganelle" ]; then
        mkdir -p !{workingDir}
        get_organelle_from_reads.py \
            -1 !{reads[0]} \
            -2 !{reads[1]} \
            -o !{workingDir}/ --overwrite \
            -s !{dbs[0]} \
            --genes !{dbs[1]} \
            -t !{opts.cpus} \
            !{opts.getOrganelle}
        mkdir -p !{outDir}
        ### LOGS ####
        cp !{workingDir}/get_org.log.txt !{outDir}/assembler.log.txt
        echo "!{opts.getOrganelle}" > !{outDir}/opts.txt
        summary_get_organelle_output.py !{workingDir} -o !{outDir}/!{id}_summary.txt
        ### work dir info for troubleshooting ####
        echo "Nextflow assemble working directory:" > !{outDir}/NF_work_dir_assemble.txt
        echo "$PWD" >> !{outDir}/NF_work_dir_assemble.txt
        ### ARCHIVE READS ###
        tar -czvf !{outDir}/!{id}_reads.tar.gz !{workingDir}/extended*.fq
        # GetOrganelle only assembles the reads it recruited
        raw_contigs "$(ls !{workingDir}/*spades/scaffolds.fasta !{workingDir}/*spades/contigs.fasta 2>/dev/null | head -n 1)"
        ### FORMAT ASSEMBLIES ###
        export topology=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="circular"){col=i;break;}}} NR>1{if($col=="yes") print "circular"; else if($col=="no") print "linear";}' !{outDir}/!{id}_summary.txt)
        shopt -s nullglob
        files=(!{workingDir}/*.fasta)
        if [ ${#files[@]} -eq 0 ]; then
            echo ">No assembly found" > !{outDir}/!{id}_assembly_0.fasta
        else
            parallel -j !{opts.cpus} 'awk -v topo=$topology "/^>/ {print \\">!{id}.!{pathNum}.\\" ++count[\\">\\"] \\" \\" topo} !/^>/ {print}" {} > !{outDir}/!{id}_assembly_!{pathNum}.fasta' ::: "${files[@]}"
        fi
    elif [ "!{opts.assembler}" = "MitoFinder" ]; then
        cd !{workingDir}
        # run MitoFinder
        mitofinder \
            !{opts.mitofinder} \
            --ignore \
            -j !{id} \
            -1 ../../!{reads[0]} \
            -2 ../../!{reads[1]} \
            -r ../../!{mf_db} \
            -o !{genetic_code.intValue()} \
            -p !{opts.cpus} \
            -m !{opts.memory} 
        cd ../..
        mkdir -p !{outDir}
        ### LOGS ####
        cp !{workingDir}/*_MitoFinder.log !{outDir}/assembler.log.txt
        echo "!{opts.mitofinder}" > !{outDir}/opts.txt
        
        # TO DO - generate summary file for mitofinder
        #summary_get_organelle_output.py !{workingDir} -o !{outDir}/!{id}_summary.txt
        touch !{outDir}/!{id}_summary.txt # temporary placeholder summary file

        ### ARCHIVE READS ###
        tar -czvf !{outDir}/!{id}_reads.tar.gz *.fastq.gz

        ### work dir info for troubleshooting ####
        echo "Nextflow assemble working directory:" > !{outDir}/NF_work_dir_assemble.txt
        echo "$PWD" >> !{outDir}/NF_work_dir_assemble.txt
        
        ### SENSITIVE SEARCH when the first pass found no mitogenome ###
        mfDir=!{workingDir}/!{id}
        resDir=$mfDir
        # MitoFinder links its whole assembly here, whichever assembler ran
        raw_contigs "$(ls $mfDir/!{id}_link_*.scafSeq 2>/dev/null | head -n 1)"
        firstPass=$(find $mfDir -maxdepth 2 -type f -path "*_Final_Results/*mtDNA_contig*.fasta" ! -name "*genes*" 2>/dev/null | head -n 1 || true)
        if [ -z "$firstPass" ]; then
            OMP_NUM_THREADS=1 Rscript -e 'a <- commandArgs(TRUE); getExportedValue("MitoPilot", "mitofinder_rescue")(a[1], a[2], a[3], as.integer(a[4]), cpus = as.integer(a[5]), memory = as.numeric(a[6]), mitofinder_opts = a[7])' \
                $mfDir !{id} !{mf_db} !{genetic_code.intValue()} !{opts.cpus} !{opts.memory} "!{opts.mitofinder}" || true
            if [ -f $mfDir/rescue/rescue.log ]; then
                echo "### MitoPilot sensitive search ###" >> !{outDir}/assembler.log.txt
                cat $mfDir/rescue/rescue.log >> !{outDir}/assembler.log.txt
            fi
            resDir=$mfDir/rescue/!{id}
        fi

        ### FORMAT ASSEMBLIES ###
        shopt -s nullglob
        files=($(find $resDir -maxdepth 2 -type f -path "*_Final_Results/*mtDNA_contig*.fasta" ! -name "*genes*" 2>/dev/null || true))
        if [ ${#files[@]} -gt 0 ] && [ "$resDir" != "$mfDir" ]; then
            echo "note=[mitofinder] Found by sensitive search (MitoFinder's default search found no mitochondrial contig)" >> !{outDir}/!{id}_summary.txt
        fi
        if [ ${#files[@]} -eq 0 ]; then
            echo ">No assembly found" > !{outDir}/!{id}_assembly_0.fasta
        elif [ ${#files[@]} -gt 1 ]; then 
            export topology="linear"
            for file in "${files[@]}"; do
               cat "$file" >> !{outDir}/temp.fasta
            done
            awk -v topo="$topology" '/^>/ {print ">!{id}.!{pathOne}." ++count[">"] " " topo} !/^>/ {print}' !{outDir}/temp.fasta > !{outDir}/!{id}_assembly_!{pathOne}.fasta
            rm !{outDir}/temp.fasta
        else
            export topology=$(awk '/Circularization:/ {print ($2 == "Yes" ? "circular" : "linear")}' $resDir/*_Final_Results/!{id}.infos)   
            parallel -j !{opts.cpus} 'awk -v topo=$topology "/^>/ {print \\">!{id}.!{pathNum}.\\" ++count[\\">\\"] \\" \\" topo} !/^>/ {print}" {} > !{outDir}/!{id}_assembly_!{pathNum}.fasta' ::: "${files[@]}"
        fi
    elif [ "!{opts.assembler}" = "MitoZ" ]; then
        mkdir -p !{outDir}
        rc=0
        Rscript -e 'a <- commandArgs(TRUE); f <- tryCatch(getExportedValue("MitoPilot", "mitoz_assemble"), error = function(e) stop("MitoZ is not installed in this image/environment", call. = FALSE)); f(id = a[1], fq1 = a[2], fq2 = a[3], out_dir = a[4], clade = a[5], genetic_code = as.integer(a[6]), cpus = as.integer(a[7]), memory = as.numeric(a[8]), extra = a[9], condaenv = a[10], path_offset = as.integer(a[11]))' \
            !{mitozArgs} 2> mitoz_rscript.err || rc=$?
        cat mitoz_rscript.err >&2
        if [ "$rc" -eq 1 ]; then
            rm -f !{outDir}/!{id}_assembly_*.fasta
            echo ">No assembly found" > !{outDir}/!{id}_assembly_0.fasta
            cat mitoz_rscript.err >> !{outDir}/assembler.log.txt
            touch !{outDir}/!{id}_summary.txt
            tar -czf !{outDir}/!{id}_reads.tar.gz -T /dev/null
            touch !{outDir}/opts.txt
        elif [ "$rc" -ne 0 ]; then
            exit "$rc"
        fi
        ### work dir info for troubleshooting ####
        echo "Nextflow assemble working directory:" > !{outDir}/NF_work_dir_assemble.txt
        echo "$PWD" >> !{outDir}/NF_work_dir_assemble.txt
    elif [ "!{opts.assembler}" = "MapToRef" ]; then
        mkdir -p !{outDir}
        export NCBI_API_KEY='!{params.ncbi_api_key ?: ""}'
        Rscript -e "MitoPilot::map_to_ref('!{id}', '!{ref}', '!{reads[0]}', '!{reads[1]}', '!{opts.maptoref}', '!{opts.maptoref_consensus}', !{opts.maptoref_iter}, '!{opts.maptoref_topology}', !{genetic_code.intValue()}, !{opts.cpus}, '!{outDir}', '!{opts.maptoref_value}', mapper = '!{opts.maptoref_mapper}')"
        echo "!{opts.maptoref_mapper} !{opts.maptoref} | !{opts.maptoref_consensus} | iterate !{opts.maptoref_iter}" > !{outDir}/opts.txt
        ### ARCHIVE READS ###
        tar -czvf !{outDir}/!{id}_reads.tar.gz *.fastq.gz
        ### work dir info for troubleshooting ####
        echo "Nextflow assemble working directory:" > !{outDir}/NF_work_dir_assemble.txt
        echo "$PWD" >> !{outDir}/NF_work_dir_assemble.txt
    fi

    '''
}

// "Keep all contigs": compress one assembly's full contig set into its output
// folder, with a note of the settings that made it.
process archive_contigs {

    executor params.blast_ref_align.executor
    container params.blast_ref_align.container

    cpus 1
    // Method-call form, NOT `memory = ...` (see auto_checks.nf)
    memory { (params.blast_ref_align.memory instanceof Number) ? params.blast_ref_align.memory.GB : null }
    clusterOptions {
        def opts = [
            (params.blast_ref_align.executor == 'sge') ? '-S /bin/bash' : '',
            (params.blast_ref_align.clusterOptions instanceof String) ? params.blast_ref_align.clusterOptions : ''
        ].findAll { it }.join(' ')
        opts ?: null
    }

    publishDir "${launchDir}/${params.publishDir}", overwrite: true, mode: 'copy'
    errorStrategy 'ignore'
    tag "${id}.${opts_id}"

    input:
    tuple val(opts_id), val(id), val(assembler), path(raw, stageAs: 'raw_contigs.fa'), val(options), val(dbs)

    output:
    path("${id}/assemble/${opts_id}/${id}_all_contigs*")

    shell:
    outDir = "${id}/assemble/${opts_id}"
    optionsNote = options.replace("'", "'\\''")
    dbsNote = dbs.replace("'", "'\\''")
    '''
    mkdir -p !{outDir}
    gzip -c !{raw} > !{outDir}/!{id}_all_contigs.fasta.gz
    {
        echo "sample=!{id}"
        echo "method=!{assembler}"
        echo "parameter_set=!{opts_id}"
        echo 'options=!{optionsNote}'
        echo 'databases=!{dbsNote}'
        echo "n_contigs=$(grep -c '>' !{raw} || true)"
    } > !{outDir}/!{id}_all_contigs_info.txt
    '''
}
