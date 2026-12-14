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

// record library n -> BAM path p; a name may stand for only one file, and a file may carry only one name
def addLibrary(Map libs, Map lib_of_path, String n, String p) {
    if (!(n ==~ /[A-Za-z0-9._-]+/)) {
        error "Library name '${n}' may contain only letters, digits, _ . -"
    }
    if (libs.containsKey(n) && libs[n] != p) {
        error "Library ${n} names two different BAMs: ${libs[n]} and ${p}"
    }
    if (lib_of_path.containsKey(p) && lib_of_path[p] != n) {
        error "${p} has two library names: ${lib_of_path[p]} and ${n}"
    }
    libs[n] = p
    lib_of_path[p] = n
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
    // Libraries: one per BAM file, named by the sample sheet (bam_library / control_library, written by
    // setup/make_samplesheet.sh). nf-core writes a separate input BAM under the same file name in every run folder;
    // those are different libraries, so a name must never stand for two files, nor a file carry two names.
    if (!rows[0].containsKey('bam_library') || !rows[0].containsKey('control_library')) {
        error "${params.samplesheet} has no bam_library / control_library columns: rebuild it with setup/make_samplesheet.sh"
    }
    def peak_files = []
    def libs = [:]
    def lib_of_path = [:]
    rows.each { r ->
        ['sample_id', 'bam_file', 'peaks_file', 'bam_library'].each { c ->
            if (!r[c]) {
                error "Sample sheet row missing '${c}': ${r}"
            }
        }
        if (r.control_bam && !r.control_library) {
            error "Sample ${r.sample_id} has a control_bam but no control_library"
        }
        peak_files << file(r.peaks_file, checkIfExists: true)
        addLibrary(libs, lib_of_path, r.bam_library, r.bam_file)
        if (r.control_bam) {
            addLibrary(libs, lib_of_path, r.control_library, r.control_bam)
        }
    }
    // every BAM and its index must exist, and an index older than its BAM may point to the wrong place
    def lib_list = libs.collect { n, p ->
        def f = file(p, checkIfExists: true)
        def bai = file("${p}.bai", checkIfExists: true)
        if (bai.lastModified() < f.lastModified()) {
            error "The index of ${p} is older than the BAM (re-index it: samtools index ${p})"
        }
        [n, f, bai]
    }
    def n_inputs = rows.findAll { r -> r.control_library }.collect { r -> r.control_library }.unique().size()
    log.info "${rows.size()} IP samples, ${libs.size()} libraries (${n_inputs} inputs)"
    // the BAMs every library-reading task stages: names, BAMs and indexes in one order
    def bam_names = lib_list.collect { l -> l[0] }
    def bam_bams = lib_list.collect { l -> l[1] }
    def bam_bais = lib_list.collect { l -> l[2] }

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
        MOTIF_DISCOVERY(ch_config, ch_samplesheet, ch_refs_motif, ch_annot, ch_peaks,
                        channel.value([bam_names, bam_bams, bam_bais]))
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
                      channel.value(params.peaks_signal ? [bam_names, bam_bams, bam_bais] : [[], [], []]), ch_scan,
                      channel.value(cmp))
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
