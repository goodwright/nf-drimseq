#!/usr/bin/env nextflow
/*
 * nf-drimseq: differential poly(A) site usage with DRIMSeq + stageR.
 *
 * Runs bin/drimseq_apa.R once per contrast, so contrasts run in parallel and a failed
 * contrast can be retried on its own. Outputs have the same names and layout as running
 * the R script directly.
 *
 * Run:
 *   nextflow run main.nf -profile singularity,slurm -params-file params.yaml
 *
 * Counts come from per-sample count BEDs plus a PAS atlas (--counts_dir, --atlas), or from
 * one PAS x sample matrix (--count_matrix, the QuantSeq pipeline's pas_counts.tsv).
 * Contrasts come from a contrasts file (--contrasts), a list of treatment:control pairs
 * (--comparisons) or a control condition that every other condition is compared with
 * (--control_condition).
 */

nextflow.enable.dsl = 2

// ---- Process: one DRIMSeq run per contrast -------------------------------------
process DRIMSEQ {
    tag "${contrast}"

    // run_info.txt has the same name in every task, so give each a contrast suffix;
    // everything else is published with the R script's own file names
    publishDir params.outdir, mode: 'copy',
        saveAs: { fn -> fn == 'run_info.txt' ? "run_info/run_info_${contrast}.txt" : fn }

    input:
    tuple val(contrast), val(control), val(treatment)
    path metadata
    path atlas                           // [] when a count matrix is given
    path counts, stageAs: 'counts/*'     // all count BEDs, linked into counts/ in the task folder; [] with a count matrix
    path count_matrix                    // [] when count BEDs are given

    output:
    path "all_polyA_sites_${contrast}_with_change_in_usage.csv",               emit: all_sites
    path "sig_polyA_sites_${contrast}_with_change_in_usage.csv",               emit: sig_sites
    path "positional_info/top2_${contrast}_sites_with_positional_info.csv",   emit: positional
    path "run_info.txt",                                                        emit: run_info

    script:
    def utr3 = params.utr3_only ? '--utr3-only' : ''
    def count_args = params.count_matrix ?
        "--count-matrix ${count_matrix}" :
        "--atlas ${atlas} --counts-dir counts --count-suffix '${params.count_suffix}'"
    """
    # One-row contrasts file in the format the R script expects
    printf 'contrast\\tcontrol\\ttreatment\\n%s\\t%s\\t%s\\n' \\
        '${contrast}' '${control}' '${treatment}' > contrast.tsv

    drimseq_apa.R \\
        --metadata         ${metadata} \\
        ${count_args} \\
        --contrasts        contrast.tsv \\
        --outdir           . \\
        ${utr3} \\
        --min-gene-expr    ${params.min_gene_expr} \\
        --min-feature-expr ${params.min_feature_expr} \\
        --padj             ${params.padj} \\
        --min-change       ${params.min_change} \\
        --threads          ${task.cpus} \\
        --seed             ${params.seed}
    """

    // Used with -stub-run: creates empty output files instead of running DRIMSeq, to check
    // inputs, channels and outputs in seconds without a container or scheduler
    stub:
    """
    mkdir -p positional_info
    touch all_polyA_sites_${contrast}_with_change_in_usage.csv \\
          sig_polyA_sites_${contrast}_with_change_in_usage.csv \\
          positional_info/top2_${contrast}_sites_with_positional_info.csv \\
          run_info.txt
    """
}

// ---- Helpers ----------------------------------------------------------------------

// Sample sheet rows as maps. Tab- or comma-separated (Flow writes CSV), header required.
def readSampleSheet(f) {
    def lines = f.readLines().findAll { it.trim() }
    def sep   = lines[0].contains('\t') ? '\t' : ','
    def strip = { String x -> x.trim().replaceAll(/^"|"$/, '') }
    def head  = lines[0].split(sep, -1).collect { strip(it) }
    lines.drop(1).collect { line ->
        def cells = line.split(sep, -1).collect { strip(it) }
        [head, cells].transpose().collectEntries()
    }.findAll { it.SampleName }
}

// Contrast name used in output file names: letters, digits, '_', '.', '-'
def contrastName(String treatment, String control) {
    "${treatment}_vs_${control}".replaceAll(/[^A-Za-z0-9_.-]/, '_')
}

// ---- Workflow -------------------------------------------------------------------
workflow {
    // Stop early with a clear message if a required input is missing
    if (!params.metadata) error "Missing required parameter: --metadata"
    if (!params.count_matrix) {
        ['atlas', 'counts_dir'].each { p ->
            if (!params[p]) error "Missing required parameter: --${p} (or give --count_matrix)"
        }
    }
    if (!params.contrasts && !params.comparisons && !params.control_condition) {
        error "Give the contrasts to test: --contrasts, --comparisons or --control_condition"
    }

    // Single files are passed to every task
    def metadata_file = file(params.metadata, checkIfExists: true)
    def sheet = readSampleSheet(metadata_file)
    if (!sheet || !sheet[0].containsKey('Condition')) {
        error "The sample sheet ${params.metadata} needs columns 'SampleName' and 'Condition'"
    }
    def conditions = sheet.collect { it.Condition }.findAll { it }.unique()

    // Contrasts as [name, control, treatment]
    def contrasts
    if (params.contrasts) {
        contrasts = file(params.contrasts, checkIfExists: true)
            .splitCsv(header: true, sep: '\t')
            .collect { row -> [row.contrast, row.control, row.treatment] }
    } else if (params.comparisons) {
        contrasts = params.comparisons.toString().split(/[,;]/).collect { it.trim() }.findAll { it }.collect { pair ->
            def parts = pair.split(':', -1).collect { it.trim() }
            if (parts.size() != 2 || !parts[0] || !parts[1]) {
                error "Comparison '${pair}' is not of the form treatment:control"
            }
            [contrastName(parts[0], parts[1]), parts[1], parts[0]]
        }
    } else {
        def control = params.control_condition.toString().trim()
        contrasts = conditions.findAll { it != control }.collect { t -> [contrastName(t, control), control, t] }
    }
    if (!contrasts) error "No contrasts to test"
    def absent = contrasts.collect { [it[1], it[2]] }.flatten().unique().findAll { !(it in conditions) }
    if (absent) {
        error "Condition(s) not found in the sample sheet: ${absent.join(', ')}. Conditions there: ${conditions.join(', ')}"
    }
    def bad = contrasts.collect { it[0] }.findAll { !(it ==~ /[A-Za-z0-9_.-]+/) }
    if (bad) error "Contrast names may only contain letters, digits, '_', '.', '-': ${bad.join(', ')}"
    def dup = contrasts.countBy { it[0] }.findAll { it.value > 1 }.keySet()
    if (dup) error "Contrast names must be unique: ${dup.join(', ')}"

    def matrix_file, atlas_file, ch_counts
    if (params.count_matrix) {
        // Check every sample is a matrix column now, so a typo fails the run rather than
        // one contrast. Names are matched as the QuantSeq pipeline writes them.
        matrix_file = file(params.count_matrix, checkIfExists: true)
        def columns = matrix_file.withReader { it.readLine() }.split('\t').collect { it.trim() }
        def used    = contrasts.collect { [it[1], it[2]] }.flatten()
        def missing = sheet.findAll { it.Condition in used }
            .collect { it.SampleName }
            .findAll { !(it.replaceAll(/[^A-Za-z0-9_.-]/, '_') in columns) }
        if (missing) {
            error "Sample(s) not found in the count matrix: ${missing.join(', ')}. Matrix samples: ${columns.drop(9).join(', ')}"
        }
        atlas_file = []
        ch_counts  = Channel.value([])
    } else {
        matrix_file = []
        atlas_file  = file(params.atlas, checkIfExists: true)
        // All count files, gathered into one list so each task gets the full set.
        // The R script picks the ones it needs from the sample sheet.
        ch_counts = Channel
            .fromPath("${params.counts_dir}/*${params.count_suffix}", checkIfExists: true)
            .collect()
    }

    // One channel item per contrast -> one task per contrast
    log.info "Contrasts (treatment vs control): " + contrasts.collect { "${it[0]} = ${it[2]} vs ${it[1]}" }.join('; ')
    def ch_contrasts = Channel.fromList(contrasts)

    DRIMSEQ(ch_contrasts, metadata_file, atlas_file, ch_counts, matrix_file)

    // Report which contrasts failed: failed tasks are skipped so the others still finish,
    // matching the R script's own behaviour. The handler runs after the workflow has
    // finished, so it is given the run metadata and output folder up front.
    def run    = workflow
    def outdir = params.outdir
    workflow.onComplete {
        def n_failed = run.stats.ignoredCount
        if (!run.success)  log.info "Pipeline stopped with an error. See .nextflow.log."
        else if (n_failed > 0)  log.info "Done, but ${n_failed} contrast(s) failed and were skipped. Search .nextflow.log for 'Error is ignored'. Results in ${outdir}"
        else                    log.info "Done. Results in ${outdir}"
    }
}
