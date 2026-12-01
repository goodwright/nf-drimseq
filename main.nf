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
    path atlas
    path counts, stageAs: 'counts/*'     // all count BEDs, linked into counts/ in the task folder

    output:
    path "all_polyA_sites_${contrast}_with_change_in_usage.csv",               emit: all_sites
    path "sig_polyA_sites_${contrast}_with_change_in_usage.csv",               emit: sig_sites
    path "positional_info/top2_${contrast}_sites_with_positional_info.csv",   emit: positional
    path "run_info.txt",                                                        emit: run_info

    script:
    def utr3 = params.utr3_only ? '--utr3-only' : ''
    """
    # One-row contrasts file in the format the R script expects
    printf 'contrast\\tcontrol\\ttreatment\\n%s\\t%s\\t%s\\n' \\
        '${contrast}' '${control}' '${treatment}' > contrast.tsv

    drimseq_apa.R \\
        --metadata         ${metadata} \\
        --atlas            ${atlas} \\
        --counts-dir       counts \\
        --contrasts        contrast.tsv \\
        --count-suffix     '${params.count_suffix}' \\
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

// ---- Workflow -------------------------------------------------------------------
workflow {
    // Stop early with a clear message if a required input is missing
    ['metadata', 'atlas', 'counts_dir', 'contrasts'].each { p ->
        if (!params[p]) error "Missing required parameter: --${p}"
    }

    // Single files are passed to every task
    metadata = file(params.metadata, checkIfExists: true)
    atlas    = file(params.atlas,    checkIfExists: true)

    // All count files, gathered into one list so each task gets the full set.
    // The R script picks the ones it needs from the sample sheet.
    ch_counts = Channel
        .fromPath("${params.counts_dir}/*${params.count_suffix}", checkIfExists: true)
        .collect()

    // One channel item per row of the contrasts file -> one task per contrast
    ch_contrasts = Channel
        .fromPath(params.contrasts, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.contrast, row.control, row.treatment) }

    DRIMSEQ(ch_contrasts, metadata, atlas, ch_counts)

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
