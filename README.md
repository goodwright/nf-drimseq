# nf-drimseq

Differential poly(A) site usage from 3′-end count tables, with DRIMSeq and stageR.
The analysis is `bin/drimseq_apa.R`. Nextflow runs it once per contrast, in parallel, inside a container.

## Requirements

- Nextflow 24.04 or later (Java 17+)
- Singularity/Apptainer or Docker, or conda

## Quick start: test run

The repository includes a small example dataset in `test_data/`. To check that everything works on your system:

```bash
nextflow run ulelab/nf-drimseq -r v0.1.1 -profile test,singularity,local
```

Use `docker` instead of `singularity` if that is what your machine has, and `slurm` instead of `local` to submit the tasks to a cluster. Each contrast is a full genome-wide DRIMSeq run, so allow some time; results are written to `results/test/`.

To check your own inputs and settings in seconds before a full run, add `-stub-run`. Nextflow then finds the input files, sets up one task per contrast and creates empty output files, without running DRIMSeq or needing a container:

```bash
nextflow run ulelab/nf-drimseq -r v0.1.1 -params-file params.yaml -stub-run
```

## Inputs

Examples of every input file are in `test_data/`.

| Parameter | File |
|---|---|
| `--metadata` | Sample sheet, tab-separated, with columns `SampleName` and `Condition` |
| `--atlas` | PAS atlas BED with 9 columns: chr, start, end, id, score, strand, ensg, hgnc, region |
| `--counts_dir` | Folder of per-sample count BEDs, named `<SampleName><count_suffix>` |
| `--contrasts` | Tab-separated, with columns `contrast`, `control` and `treatment`. Control and treatment must match values in `Condition`. |

The sample sheet may also be comma-separated.

Instead of `--atlas` and `--counts_dir`, the counts can be given as one matrix:

| Parameter | File |
|---|---|
| `--count_matrix` | PAS x sample count matrix, the `apa.pas_counts.tsv` written by the QuantSeq pipeline ([goodwright/nf-quantseq](https://github.com/goodwright/nf-quantseq)): columns `pas_id`, `chr`, `start`, `end`, `strand`, `pas_pos`, `gene_id`, `gene_name`, `region`, then one column per sample. Sample names are matched after replacing every character other than letters, digits, `_`, `.` and `-` with `_`, as the QuantSeq pipeline does. |

Instead of `--contrasts`, the comparisons can be given on the command line:

| Option | Meaning |
|---|---|
| `--comparisons` | `treatment:control` pairs separated by commas, e.g. `KD:WT,OE:WT` |
| `--control_condition` | Compare every other condition in the sample sheet with this one |

`--contrasts` is used if given, then `--comparisons`, then `--control_condition`. Contrasts given these two ways are named `<treatment>_vs_<control>`. Unknown conditions, and samples absent from the count matrix, stop the run before any task starts.

| Option | Default | Meaning |
|---|---|---|
| `--outdir` | `results` | Output folder |
| `--count_suffix` | `_r1.polya_trimmed_window_merged_polya.bed` | Appended to `SampleName` to find each count file |
| `--utr3_only` | `false` | Restrict to PAS annotated as UTR3 in the atlas |
| `--min_gene_expr` | `10` | DRIMSeq `dmFilter` minimum gene count |
| `--min_feature_expr` | `5` | DRIMSeq `dmFilter` minimum PAS count |
| `--padj` | `0.05` | stageR two-stage adjusted p-value threshold |
| `--min_change` | `0.1` | Minimum absolute change in PAS usage for significance |
| `--seed` | `42` | Random seed |
| `--slurm_queue` | unset | SLURM partition for the `slurm` profile; unset uses the cluster's default partition |

## Run

Copy `params.yaml`, fill in the paths for your dataset, then:

```bash
nextflow run main.nf -profile singularity,slurm -params-file params.yaml -resume
```

Profiles combine one software option (`singularity`, `docker` or `conda`) with one executor (`slurm` or `local`), for example `-profile docker,local` on a workstation. The `slurm` profile submits to the cluster's default partition; set `--slurm_queue <name>` (or `slurm_queue:` in the params file) to choose one.

On a SLURM cluster, the head job can itself be submitted as a batch job: edit the settings at the top of `run_nf_drimseq.sbatch`, then `sbatch run_nf_drimseq.sbatch`.

## Outputs (in `outdir`)

- `all_polyA_sites_<contrast>_with_change_in_usage.csv`: all tested PAS, with two-stage adjusted p-values and usage in each condition
- `sig_polyA_sites_<contrast>_with_change_in_usage.csv`: PAS passing `--padj` and `--min_change`
- `positional_info/top2_<contrast>_sites_with_positional_info.csv`: the two most-used PAS per gene, labelled proximal/distal, with the proximal-to-distal shift
- `run_info/run_info_<contrast>.txt`: parameters and R sessionInfo
- `pipeline_info/`: Nextflow timeline, report and trace

## Running on Flow

The pipeline runs on [Flow](https://flow.bio) after the QuantSeq pipeline. The Flow form is `flow/schema.json`: pick a QuantSeq run (its `apa.pas_counts.tsv` is filled in), pick the samples to compare and give each a condition, and set the control condition. Register the version with path `main.nf`, schema path `flow/schema.json` and config paths `nextflow.config,flow/flow.config`. Flow's "Fileset Pipeline Versions" list only offers genome-preparation pipelines, so a QuantSeq run can't be set as the upstream there; users pick the run's `apa.pas_counts.tsv` with "Manually select files" (the picker only shows files of that name). `flow/flow.config` sets the Docker image and makes a failed contrast fail the run, after the other contrasts finish.

## Behaviour

- **Retries:** a contrast killed for exceeding memory or time is retried with double the resources, up to twice.
- **Failures:** a contrast that fails for any other reason is skipped, and the other contrasts still finish. The number of failed contrasts is reported at the end of the run; search `.nextflow.log` for `Error is ignored` to see which.
- **Resuming:** with `-resume`, completed contrasts are reused, so adding a row to the contrasts file runs only the new contrast.

## Test data

`test_data/` holds a 3′-end sequencing time course: cells treated with DMSO or with a combination of ADMA and SDMA inhibitors (`ADMAi_SDMAi`) for 24, 48, 72 and 96 h, in triplicate, genome-wide.

| File | Example of |
|---|---|
| `tso_seq_metadata.txt` | Sample sheet (`--metadata`) |
| `merged_polya.filteredunique.annotated.bed` | PAS atlas (`--atlas`) |
| `counts/` | Per-sample count BEDs (`--counts_dir`), named `<SampleName>_r1.polya_trimmed_window_merged_polya.bed` |
| `contrasts.tsv` | Contrasts file (`--contrasts`): ADMAi_SDMAi vs DMSO at each time point |

## Method

For each contrast, PAS counts for the two conditions are filtered with `dmFilter`, a Dirichlet-multinomial model is fitted with DRIMSeq (`dmPrecision`, `dmFit`, `dmTest`), and gene-level and PAS-level p-values are combined with stageR's two-stage procedure. Only genes with more than one PAS in the atlas, and PAS assigned to a gene, are tested.
