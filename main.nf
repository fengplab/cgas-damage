// cGAS binding under chemotherapy: where cytosolic Flag-cGAS sits in drug-treated cells, compared with published
// maps of DNA damage and repair (GSE82213, through a confident hg19 -> T2T map) and between the samples themselves.
//
// Inputs made once by the setup steps (setup/): the sample sheet (explicit BAM / input BAM / peak paths), the
// confident liftover map, the blacklists and the downloaded bigWigs. The crossrun-style config (params.config)
// names the genome, annotation and model settings; every file it names is staged into the tasks that use it.

include { GENMAP_INDEX; GENMAP_MAP } from './modules/local/genmap'
include { PREPARE_INPUTS            } from './modules/local/prepare_inputs'
include { MAPPABILITY               } from './modules/local/mappability'
include { DESIGN                    } from './modules/local/design'
include { BIN_ANNOTATE; BIN_SIGNAL  } from './modules/local/bins'
include { TRACKS_TO_BINS            } from './modules/local/tracks_to_bins'
include { COMPARE_EXTERNAL          } from './modules/local/compare_external'
include { MOTIF_DISCOVERY; MOTIF_SCAN } from './modules/local/motifs'
include { COMPARE_PEAKS             } from './modules/local/compare_peaks'

// value of a dotted key in the parsed config ('qc.mappability_bedgraph'), or null
def cfgGet(cfg, String key) {
    return key.tokenize('.').inject(cfg) { v, k -> (v instanceof Map && v.containsKey(k)) ? v[k] : null }
}

// [ref_args, files]: '--ref key=refs/<name>' for task_config.py, and the files Nextflow stages into refs/.
// Companion files (the FASTA index) are staged without a key. File names must be unique within refs/.
def refSet(cfg, List keys) {
    def args = []
    def files = []
    keys.each { key ->
        def v = cfgGet(cfg, key)
        def list = v == null ? [] : (v instanceof List ? v : [v])
        list.findAll { p -> p }.each { p ->
            def f = file(p.toString(), checkIfExists: true)
            files << f
            args << "--ref ${key}=refs/${f.name}"
            if (key == 'genome_fasta') {
                files << file("${p}.fai", checkIfExists: true)
            }
        }
    }
    def dups = files.collect { f -> f.name }.countBy { n -> n }.findAll { _n, c -> c > 1 }.keySet()
    if (dups) {
        error "Config files share a file name, which would collide when staged: ${dups}"
    }
    return [args.join(' '), files]
}

// step 16's library name: BAM file name without .bam and nf-core's .mLb.clN[.sorted] suffix
def libName(String path) {
    return file(path).name.replaceFirst(/\.bam$/, '').replaceFirst(/\.mLb\.clN(\.sorted)?$/, '')
}

workflow {
    // ---- images: a name missing from docs/containers.tsv would leave `container` null and run the task outside
    // Singularity without any error, so stop before any task starts
    def required_containers = ['cgas-damage-r'] + (params.run_motifs ? ['cgas-damage-motifs'] : [])
    def missing_containers = required_containers.findAll { n -> !params.containers[n] }
    if (missing_containers) {
        error "No published image for ${missing_containers} in ${params.containers_tsv} (build and record it with scripts/build_containers.sh)"
    }
    if (!params.samplesheet) {
        error "Missing --samplesheet (make it with setup/make_samplesheet.sh)"
    }
    if (!params.publish_dir) {
        error "Missing --publish_dir (NFS publish directory; see conf/params_cluster.yaml)"
    }
    if (!params.skip_external) {
        ['bigwig_dir', 'lift_confident_src', 'lift_confident_t2t'].each { p ->
            if (!params[p]) {
                error "Missing --${p} (made once by the setup steps; or --skip_external true)"
            }
        }
    }

    // ---- the crossrun-style config
    def cfg_file = file(params.config, checkIfExists: true)
    def cfg = new groovy.yaml.YamlSlurper().parse(cfg_file)
    ['genome_fasta', 'chrom_sizes'].each { k ->
        if (!cfgGet(cfg, k)) {
            error "${params.config}: '${k}' is required"
        }
    }

    // bin size: --bin_size, else bins.size, else chosen_size of bins.tuning_record (the virus run's record)
    def bin_size = params.bin_size ?: cfgGet(cfg, 'bins.size')
    if (!bin_size && cfgGet(cfg, 'bins.tuning_record')) {
        def rec = file(cfgGet(cfg, 'bins.tuning_record').toString(), checkIfExists: true)
        def row = rec.readLines().find { l -> l.startsWith('chosen_size\t') }
        bin_size = row ? row.tokenize('\t')[1] : null
    }
    if (!bin_size || !(bin_size.toString() ==~ /\d+/)) {
        error "No bin size: set --bin_size, bins.size, or bins.tuning_record (with a chosen_size row) in ${params.config}"
    }
    bin_size = bin_size.toString() as Integer
    def unique_mapq = (cfgGet(cfg, 'bins.unique_mapq') ?: 255) as Integer
    def insert_max = (cfgGet(cfg, 'bins.insert_max') ?: 2000) as Integer
    def map_k = (cfgGet(cfg, 'qc.mappability_k') ?: 150) as Integer
    log.info "bin size ${bin_size} bp; unique reads: MAPQ >= ${unique_mapq}; mappability k = ${map_k}"

    def base_keys = ['genome_fasta', 'chrom_sizes', 'chrom_alias', 'exclude_bed', 'include_bed', 'genes_bed',
                     'repeatmasker', 'censat', 'qc.mappability_bedgraph']
    def refs = refSet(cfg, base_keys)
    ch_refs = channel.value(refs)
    def fasta = file(cfgGet(cfg, 'genome_fasta').toString(), checkIfExists: true)

    // ---- samples: identity from the sample sheet rows, never from file names or glob order
    def rows = file(params.samplesheet, checkIfExists: true).splitCsv(header: true, sep: '\t')
    if (!rows) {
        error "${params.samplesheet} has no rows"
    }
    def ids = rows.collect { r -> r.sample_id }
    def dup_ids = ids.countBy { i -> i }.findAll { _i, n -> n > 1 }.keySet()
    if (dup_ids) {
        error "Duplicate sample_id in ${params.samplesheet}: ${dup_ids}"
    }
    def peak_files = []
    def bam_paths = []
    rows.each { r ->
        ['sample_id', 'bam_file', 'peaks_file'].each { c ->
            if (!r[c]) {
                error "Sample sheet row missing '${c}': ${r}"
            }
        }
        peak_files << file(r.peaks_file, checkIfExists: true)
        bam_paths << r.bam_file
        if (r.control_bam) {
            bam_paths << r.control_bam
        }
    }
    // one library per name: the same input BAM often sits in several nf-core run folders under one file name.
    // Copies with the same name must be the same size, else they are different libraries and the sheet is wrong.
    def libs = [:]
    bam_paths.unique().each { p ->
        def n = libName(p)
        def f = file(p, checkIfExists: true)
        file("${p}.bai", checkIfExists: true)
        if (libs.containsKey(n)) {
            if (libs[n].size() != f.size()) {
                error "Two different BAMs share the library name ${n}: ${libs[n]} and ${f}"
            }
            log.warn "Library ${n}: ${f} is a copy of ${libs[n]} (same name and size); the first is used"
        }
        else {
            libs[n] = f
        }
    }
    log.info "${rows.size()} IP samples, ${libs.size()} distinct libraries (IP + input)"
    def lib_list = libs.collect { n, f -> [n, f, file("${f}.bai")] }
    def bam_files = lib_list.collect { l -> [l[1], l[2]] }.flatten()

    ch_config = channel.value(cfg_file)
    ch_samplesheet = channel.value(file(params.samplesheet))

    // ---- inputs, mappability, design, bin table
    PREPARE_INPUTS(ch_config, ch_samplesheet, ch_refs, channel.value(peak_files))
    ch_annot = PREPARE_INPUTS.out.annot
    ch_peaks = PREPARE_INPUTS.out.peaks

    if (cfgGet(cfg, 'qc.mappability_bedgraph')) {
        ch_bedgraph = channel.value([])
        ch_genmap_versions = channel.empty()
    }
    else {
        GENMAP_INDEX(fasta)
        GENMAP_MAP(GENMAP_INDEX.out.index, map_k)
        ch_bedgraph = GENMAP_MAP.out.bedgraph
        ch_genmap_versions = GENMAP_INDEX.out.versions.mix(GENMAP_MAP.out.versions)
    }
    MAPPABILITY(ch_config, ch_samplesheet, ch_refs, ch_annot, ch_peaks, ch_bedgraph)
    DESIGN(ch_config, ch_samplesheet, ch_refs)
    BIN_ANNOTATE(ch_refs, fasta.name, ch_annot, MAPPABILITY.out.qc, bin_size)
    BIN_SIGNAL(channel.fromList(lib_list), ch_annot, bin_size, unique_mapq, insert_max)

    ch_versions = PREPARE_INPUTS.out.versions
        .mix(ch_genmap_versions, MAPPABILITY.out.versions, DESIGN.out.versions, BIN_ANNOTATE.out.versions,
             BIN_SIGNAL.out.versions)

    // ---- external damage / repair tracks
    if (!params.skip_external) {
        def track_file = file(params.tracks, checkIfExists: true)
        def bw = []
        track_file.readLines().findAll { l -> l.trim() && !l.startsWith('#') }.each { l ->
            def f = l.tokenize('\t')
            if (f.size() < 2) {
                error "${params.tracks}: track line needs a name and bigWig(s): ${l}"
            }
            f[1].tokenize(',').each { b ->
                def p = b.trim()
                bw << file(p.startsWith('/') ? p : "${params.bigwig_dir}/${p}", checkIfExists: true)
            }
        }
        def blacklists = params.external_blacklists ?
            params.external_blacklists.toString().tokenize(',').collect { p -> file(p.trim(), checkIfExists: true) } : []
        TRACKS_TO_BINS(ch_annot, file(params.lift_confident_src, checkIfExists: true),
                       file(params.lift_confident_t2t, checkIfExists: true), channel.value(blacklists),
                       track_file, channel.value(bw.unique()), bin_size)
        COMPARE_EXTERNAL(ch_config, ch_samplesheet, ch_refs, ch_annot, DESIGN.out.models, BIN_ANNOTATE.out.annot,
                         BIN_SIGNAL.out.lib.collect(), TRACKS_TO_BINS.out.bins, bin_size)
        ch_versions = ch_versions.mix(TRACKS_TO_BINS.out.versions, COMPARE_EXTERNAL.out.versions)
    }

    // ---- optional motif steps
    if (params.run_motifs) {
        ch_refs_motif = channel.value(refSet(cfg, base_keys + ['known_motif_dbs', 'tf_class_table', 'repeat_consensus_fasta']))
        MOTIF_DISCOVERY(ch_config, ch_samplesheet, ch_refs_motif, ch_annot, ch_peaks, channel.value(bam_files))
        MOTIF_SCAN(ch_config, ch_samplesheet, ch_refs_motif, ch_annot, ch_peaks, MOTIF_DISCOVERY.out.seqs,
                   MOTIF_DISCOVERY.out.motifs)
        ch_scan = MOTIF_SCAN.out.scan
        ch_versions = ch_versions.mix(MOTIF_DISCOVERY.out.versions, MOTIF_SCAN.out.versions)
    }
    else {
        ch_scan = channel.value([])
    }

    // ---- peak comparisons between samples
    if (!params.skip_peaks) {
        def cmp = params.comparisons ? file(params.comparisons, checkIfExists: true) : []
        COMPARE_PEAKS(ch_config, ch_samplesheet, ch_refs, ch_annot, ch_peaks,
                      channel.value(params.peaks_signal ? bam_files : []), ch_scan, channel.value(cmp))
        ch_versions = ch_versions.mix(COMPARE_PEAKS.out.versions)
    }

    ch_versions
        .map { f -> f.text.trim() + '\n' }
        .unique()
        .collectFile(
            name: 'software_versions.yml',
            storeDir: "${params.publish_dir}/${params.run_name}/pipeline_info",
            sort: true,
        )
}
