nextflow.enable.dsl = 2

// Run one complete quantification in an isolated Nextflow task. The Python
// pipeline handles per-sample logging and matrix conservation. This workflow
// does not parallelize individual samples yet.
process QUANTIFY_MIRNAS {
    tag 'FASTQ to raw mature-miRNA counts'
    publishDir "${params.outdir}", mode: 'copy', overwrite: false

    input:
    path fastqs, stageAs: 'fastqs/*'
    path mature, stageAs: 'mirna/mature.fa'
    path hairpin, stageAs: 'mirna/hairpin.fa'
    path genome_or_index, stageAs: 'genome/*'
    path config, stageAs: 'config/pipeline.json'
    path scripts, stageAs: 'scripts/*'

    output:
    path 'results', emit: results

    script:
    def quote = { v -> "'" + v.toString().replace("'", "'\"'\"'") + "'" }
    def flags = []
    def names = [
      adapter_3prime: '--adapter-3prime',
      adapter_5prime: '--adapter-5prime',
      randomer_5prime: '--randomer-5prime',
      randomer_3prime: '--randomer-3prime',
      min_length: '--min-length',
      max_length: '--max-length',
      species: '--species',
      sample_regex: '--sample-regex',
      ids: '--ids'
    ]
    names.each { k, flag ->
      if (params[k] != null) flags << "${flag} ${quote(params[k])}"
    }
    if (task.container) {
        flags << "--container-reference ${quote(task.container)}"
    }
    if (params.fastqc) flags << '--fastqc'
    flags << "--threads ${task.cpus}"
    flags << "--fastq-pattern ${quote(params.fastq_pattern)}"
    flags << "--genome-assembly ${quote(params.genome_assembly)}"
    def ref_arg = params.genome_fasta ?
      "--genome-fasta ${quote('genome/' + new File(params.genome_fasta.toString()).getName())}" :
      "--bowtie-index ${quote('genome/' + new File(params.bowtie_index.toString()).getName())}"
    """
    python3 scripts/pipeline.py run \\
        --fastq-dir fastqs \\
        --output results \\
        --config config/pipeline.json \\
        --mature mirna/mature.fa \\
        --hairpin mirna/hairpin.fa \\
        --reference-cache bowtie_cache \\
        ${ref_arg} ${flags.join(' ')}
    """

    stub:
    """
    mkdir -p results
    printf 'STUB RUN ONLY - NO BIOLOGICAL COUNTS\n' > results/STUB_RUN.txt
    """
}

workflow {
    if (!params.mature || !params.hairpin) error 'Provide --mature and --hairpin FASTA reference files.'
    if ((params.genome_fasta ? 1 : 0) + (params.bowtie_index ? 1 : 0) != 1) {
        error 'Provide exactly one of --genome_fasta or --bowtie_index.'
    }
    if (!params.fastq_dir && !params.fastq_glob) error 'Provide --fastq_dir or --fastq_glob.'
    if (params.fastq_dir && params.fastq_glob) error 'Choose --fastq_dir OR --fastq_glob.'
    if (!(params.threads as Integer) || (params.threads as Integer) < 1) error '--threads must be positive.'

    def pattern = params.fastq_glob ?: "${params.fastq_dir}/*"
    def reads_ch = Channel.fromPath(pattern, checkIfExists: true)
        .filter { path -> path.name.toLowerCase() ==~ /.*\.(fastq|fq)(\.gz)?/ }
        .collect()
        .map { reads ->
            if (!reads) error "No FASTQ files found for: ${pattern}"
            reads
        }
    def index_parts = ['.1', '.2', '.3', '.4', '.rev.1', '.rev.2']
    def genome_ch
    if (params.genome_fasta) {
        genome_ch = Channel.value([file(params.genome_fasta, checkIfExists: true)])
    } else {
        def prefix = params.bowtie_index.toString()
        def small = index_parts.collect { file(prefix + it + '.ebwt') }
        def large = index_parts.collect { file(prefix + it + '.ebwtl') }
        def chosen = small.every { it.exists() } ? small : large.every { it.exists() } ? large : null
        if (!chosen) error 'Bowtie1 index prefix must have six .ebwt or six .ebwtl files.'
        genome_ch = Channel.value(chosen)
    }
    QUANTIFY_MIRNAS(
        reads_ch,
        Channel.value(file(params.mature, checkIfExists: true)),
        Channel.value(file(params.hairpin, checkIfExists: true)),
        genome_ch,
        Channel.value(file(params.config_file, checkIfExists: true)),
        Channel.fromPath("${projectDir}/scripts/*.py", checkIfExists: true).collect()
    )
}