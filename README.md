# JuGNu

JuGNu (Junction-guided Neoantigen Uncoverer) is an automated Bash and Slurm pipeline that identifies neojunctions and retained introns from processed bulk RNA-seq data and prioritises the resulting neopeptides for predicted HLA class I presentation. Phase 1 uses STAR SJ.out.tab files, aligned BAMs and Salmon transcript abundances to detect and filter events, reconstruct coding sequences and generate candidate peptides 8–11 amino acids long. Phase 2 uses sample HLA types from OptiType to score peptides with NetMHCpan and MHCflurry and link each prioritised candidate to its source event, HLA allele and supporting samples.

<img width="17500" height="9843" alt="JUGNU_Pipeline_Cartoon" src="https://github.com/user-attachments/assets/f5ae4b66-1528-4eae-ab4e-ebd076e075e6" />

## JuGNu pipeline subway-

<img width="4667" height="2730" alt="jugnu_subway_workflow_page1" src="https://github.com/user-attachments/assets/0494ceaf-c7e1-4493-8ea7-41c753ffaa7c" />


**Edit the small `config.sh` inside your cohort folder.**

- `run_jugnu.sh`: shared master script; no per-cohort editing.
- `settings.sh`: shared references, software, analysis defaults and derived paths;
  configured once per installation.
- `KURA/config.sh`, `CR07/config.sh`, etc.: each cohort's actual input paths.

The name of your cohort folder does not need to match an RNA-seq output folder.
The cohort config points directly to the completed run you want to use.

## Cohort config: paths to edit

Example `KURA/config.sh`:

```bash
# REQUIRED for phase 1: completed RNA-seq output containing star_salmon/.
RNASEQ_OUTPUT_DIR="/path/to/your/project/nextflow_rnaseq/output_KURA"

# REQUIRED for phase 2: contains <sample>/<sample>_result.tsv.
OPTITYPE_OUTPUT_DIR="/path/to/your/project/nextflow_HLAtyping/output_KURA/optitype"

# Usually keep these. They are relative to THIS config file's folder.
SAMPLES_FILE="input/samples.txt"
RESULTS_DIR="results"

# Must match the library preparation: reverse, forward or unstranded.
IR_LIBRARY="reverse"

# If purity is supplied: 1=fractions, 100=percentages.
PURITY_SCALE=1
```

**For phase 1, check `RNASEQ_OUTPUT_DIR` and your sample list.**
For phase 2, also set `OPTITYPE_OUTPUT_DIR`. HLA typing can be left empty for
phase 1 only. The RNA-seq path must contain `star_salmon/`; the HLA path must
contain the sample subfolders with their OptiType results.

Relative paths are resolved from the folder containing the cohort config, even
when you launch from another directory or Slurm stages the script elsewhere.
The pipeline calculates SJ, BAM, TPM and result subfolders automatically. For
nonstandard RNA-seq output layouts, a cohort config can additionally set
`STAR_SJ_DIR`, `BAM_DIR`, and `SALMON_TPM_FILE` to their actual locations.

## Shared settings: set once

For a **new installation**, open `settings.sh` and edit the
**EDIT ONCE PER INSTALLATION** block near the top.
[`examples/settings.sh`](examples/settings.sh) shows the same block with generic
paths. Use it as a guide or paste the marked block over the corresponding block
in the main file. Keep the rest of the main `settings.sh`, which calculates
pipeline paths. On an existing shared installation, start with your cohort's
`config.sh` and samplesheet.

| Setting | What to provide |
|---|---|
| `REFERENCE_DIR` | Shared reference folder. Keep the default if it is `references/` beside the main settings file. |
| `CONDA_INIT` | Full path to your Conda installation's `etc/profile.d/conda.sh`. |
| `PIPELINE_CONDA_ENV` | Installed main analysis environment, by name or absolute path. Ensure `python3` is also on the launch shell's PATH for input checks. |
| `CONDA_ENVS_DIRS`, `CONDARC` | Your environment directory and custom Conda configuration file, if used. Use paths accessible from compute nodes. |
| `R_LIBS_USER` | Your R package library if you use a separate one. Remove the assignment to use R's normal library lookup. |
| `IRFINDER_CONDA_ENV`, `IRFINDER_CLI_STYLE` | IRFinder environment and command style for the intron retention steps. Set the style to `v1` for IRFinder 1.2.3. |
| `NETMHCPAN_BIN` | Full path to the executable for phase 2. The install directory is derived from it unless explicitly set. |
| `MHCFLURRY_CONDA_ENV` | Installed MHCflurry environment for phase 2. Have its presentation model files available to the account running the jobs. |
| Module and partition settings | Match your cluster's software modules and Slurm partitions. |

Once set up, run `bash ../run_jugnu.sh -phase1 --check` from a cohort folder
to validate its phase 1 inputs. Select `-phase2 --check` for a standalone phase 2
run with completed phase 1 results. These checks cover the configured inputs,
including the NetMHCpan executable for phase 2. Check R packages and MHCflurry
model availability as part of installation setup.

Shared references can be reused for cohorts using the same genome and annotation
settings. The genome FASTA must match the genome used to align the BAMs. Keep a
separate reference folder for different genome/reference configurations.

## Folder layout

```text
JuGNu/
├── run_jugnu.sh                    # Shared master
├── settings.sh                    # Shared settings and derived paths
├── references/
├── scripts/
├── examples/config.sh             # Copy this for a new cohort
├── KURA/
│   ├── config.sh                  # Edit KURA input paths here
│   ├── input/
│   │   ├── samples.txt            # User-provided; never overwritten
│   │   ├── sample_ids.txt         # Generated
│   │   ├── sample_metadata.tsv    # Generated
│   │   ├── transcript_tpm_matrix.tsv
│   │   ├── gene_tpm_matrix.tsv
│   │   ├── gene_tpm.tsv
│   │   └── input_sources.json
│   └── results/
│       ├── phase1/
│       ├── phase2/
│       ├── logs/
│       ├── .checkpoints/
│       └── .slurm_jobs/
└── CR07/
    ├── config.sh                  # Independent CR07 input paths
    ├── input/samples.txt
    └── results/
```

BAMs, junction tables and shared references stay in their existing locations.
Only the cohort's selected TPM tables and metadata are generated in its input
folder. Switching cohorts does not require changing the master or shared settings.

## Input checklist: files you must provide

### 1. Cohort samplesheet

Put a tab-separated samplesheet in `<cohort>/input/samples.txt`. `sample_id` is
required. Sample IDs must exactly match the STAR filenames, BAM identifiers,
TPM column names, and HLA typing sample folders. TSV and CSV sheets are accepted;
a legacy plain list with one sample ID per line is also accepted.

With measured purity values:

```text
sample_id	purity
Sample_A	0.85
Sample_B	0.72
```

Without purity:

```text
sample_id
Sample_A
Sample_B
```

If the `purity` column is present, every row must have a numeric value. The
configured `MIN_PURITY` filter is applied. Use fractions between 0 and 1;
set `PURITY_SCALE=100` in the cohort config if the supplied values are percentages.

If the column is absent, purity filtering is disabled and all listed samples
are kept. Missing purity is recorded as `NA`, never as an assumed purity of 1.
A partly filled purity column is rejected: supply all values or omit that column.
Additional metadata columns are preserved. Copyable examples are in `examples/`.

### 2. Existing RNA-seq outputs for phase 1 (steps 01-12)

| Required file | Typical location / config | Why it is needed |
|---|---|---|
| `<sample_id>.SJ.out.tab` for every listed sample | `STAR_SJ_DIR`, usually `star_salmon/log/` | Annotated/non-annotated splice-junction analysis |
| `salmon.merged.transcript_tpm.tsv` | `SALMON_TPM_FILE`, usually `star_salmon/` | Generate the cohort transcript TPM matrix and expression filters |
| Aligned BAM for each sample retained by step 01 | `BAM_DIR`, usually `star_salmon/` | NJ depth measurements and IRFinder/IR measurements |
| BAM index for each required BAM | `<bam>.bai` or the corresponding `.bai` | Indexed regional read access |

Accepted default BAM names are `<sample_id>.markdup.sorted.bam`,
`<sample_id>.sorted.bam`, and `<sample_id>.bam`. For other locations/names, set
`NJ_SAMPLE_MANIFEST` / `IR_SAMPLE_MANIFEST` as applicable in config. A manifest
uses `sample` (or `sample_id`) and `bam` columns; the IR manifest also needs
`library`. Manifest paths may be absolute or relative to the manifest folder.

The transcript TPM source must have transcript and gene ID columns followed
by sample columns. JuGNu writes `tx`, `gene_id`, and only the listed samples
into the cohort's `transcript_tpm_matrix.tsv`; it does not infer TPMs from SJ
counts. Gene TPM tables are generated by default (`GENERATE_GENE_TPM=1`).

Disabling IRFinder does not remove the BAM requirement: NJ depth still uses BAMs.
Set `IR_LIBRARY` to the actual library orientation when IRFinder is enabled.

### 3. Shared reference files

| Required reference | Config variable | Default filename / purpose |
|---|---|---|
| Uncompressed GTF annotation | `GTF_FILE` | `genome.gtf`; protein-coding annotation and junction models |
| Alignment genome FASTA | `GENOME_FASTA` | `Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa` |
| FASTA index | Alongside `GENOME_FASTA` | `<genome FASTA>.fai` |
| STAR annotated junction list from the matching reference/index | `STAR_ANNOTATED_SJ_FILE` | `sjdbList.fromGTF.out.tab` |
| Combined canonical and isoform protein FASTA | `UNIPROT_FASTA` | `UP000005640_9606_combined.fasta`; reference-proteome exclusion |
| GTEx junction matrix | `GTEX_JUNCTION_FILE` | `GTEx_Analysis_2025-08-22_v11_STARv2.7.11b_junctions.gct` or `.gct.gz` |
| Matching GTEx sample metadata | `GTEX_METADATA_FILE` | `GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt` |

These shared paths default to `REFERENCE_DIR` in `settings.sh`. Existing shared files can be used
directly; the removed `symlink_input.sh` is not required or recreated. A `.gtf.gz`
file alone does not replace `genome.gtf`, and separate canonical/additional
UniProt FASTAs do not replace the combined FASTA expected by this workflow.

For the GTEx v11 GCT, Step 08 matches chromosome, strand and intron boundaries.
It converts the 1-based GCT intron start to JuGNu's 0-based start without
changing the cohort's junction IDs. Step 08 excludes candidates or their
selected annotated comparators when read prevalence exceeds the configured
cutoff. The new `GTEx_Step08_Audit.tsv` records the matching IDs, prevalence
and the reason for each exclusion. The count file is
`GTEx_Junction_Read_Counts.tsv` and contains measured GCT counts for the
matched IDs. Step 09 computes PSR from those counts using the sample columns
in the GCT. `PSR_ALL_GTEx.tsv` distinguishes measured zero PSR from
`not_in_matrix`, which is retained as unassessed. Step 10 reads
`PSR_Retained_Passed_GTEx.tsv` as before.

The older placeholder GTEx count table and Step 09 count, depth, frequency
and judgement matrices are obsolete. Their presence does not affect the
corrected steps. Step 06 counts only samples selected by Step 01, and Step 07
checks that the count columns match that selection. For a run that used the
old Step 06, stop any active master and child jobs. Clear the old checkpoints
for Steps 06, 07, 09, 10, 10b, 10c, 11, 11c, 12 and any completed Phase 2
steps and phase gates before resuming. Keep Steps 01–05e, 08, 11b and 11d
if already complete.

When IRFinder is enabled, the additional shared reference settings are:

- `IRFINDER_GTF_GZ`: the pinned GENCODE annotation, default `gencode.v50.annotation.gtf.gz`.
- `IRFINDER_PREPARED_GTF`: the normalized IRFinder annotation.
- `IRFINDER_REF_DIR`: the compatible built IRFinder reference.

Existing compatible IRFinder references are reused. Step 05b already downloads
its configured GENCODE annotation and prepares/builds its reference when absent.
Per-sample IRFinder results stay inside the cohort results folder. Failed or
older reference directories are not selected automatically.

`canonical_junctions.txt`, `protein_coding.bed`, separate compressed genome
copies, and older/failed IRFinder references from the old input directory are
not additional required inputs for the active JuGNu scripts.

### 4. Additional phase 2 inputs (steps 13-15d)

- Completed phase 1 result files for this cohort.
- OptiType results for every sample retained by step 01:
  `${OPTITYPE_OUTPUT_DIR}/<sample_id>/<sample_id>_result.tsv`.
- Installed, executable NetMHCpan (`NETMHCPAN_BIN`).
- The configured MHCflurry environment and its installed prediction models.

HLA alleles are read only from the selected samples. JuGNu does not run HLA
typing or nf-core/rnaseq itself. Both are separate upstream workflows.

## Validate and submit

For the existing KURA cohort, edit and run from its folder:

```bash
cd /path/to/your/project/JuGNu/KURA
nano config.sh
bash ../run_jugnu.sh -phase1 --check   # Checks only; no jobs submitted
bash ../run_jugnu.sh -phase1           # Checks, then submits phase 1
```

For a new cohort, start from the JuGNu installation directory:

```bash
mkdir -p CR07/input
cp examples/config.sh CR07/config.sh
nano CR07/config.sh
# Fill RNASEQ_OUTPUT_DIR; fill OPTITYPE_OUTPUT_DIR if using phase 2.
# Create CR07/input/samples.txt with the real sample IDs and optional purity.
cd CR07
bash ../run_jugnu.sh -phase1 --check
bash ../run_jugnu.sh -phase1
```

Other modes, from inside the cohort folder:

```bash
bash ../run_jugnu.sh -phase2    # Use completed phase 1 results
bash ../run_jugnu.sh            # Run both phases
```

From the installation directory, you can select a cohort explicitly:

```bash
bash run_jugnu.sh --cohort KURA -phase1 --check
```

A cohort can also live outside JuGNu. Point directly to its config:

```bash
bash /path/to/JuGNu/run_jugnu.sh --config /path/to/cohort/config.sh -phase1 --check
```

The launcher checks the samplesheet, optional purity values, required reference
files, TPM sample columns, SJ files, BAMs/indexes, and phase-specific HLA inputs
before calling `sbatch`. TPM preparation runs inside the driver job before
step jobs are submitted. The launcher prints the master job ID and returns;
the master stays active on a compute node. It submits one step at a time using
`sbatch --wait`, checks its exit status, and submits the next step only after
success. A failed step stops the master without submitting later steps.
Slurm child jobs and validation callbacks reload the same cohort config via
the shared `settings.sh`.

The master uses `MASTER_PARTITION=master-worker` and requests 1 CPU and 8 GB by
default. Analysis steps use `CPU_PARTITION=compute` or `GPU_PARTITION=gpu` and
keep their existing resource requests. These partitions are set independently
in `settings.sh`. In that same file,
`MASTER_TIME` defaults to five days and must cover both queue waits and step
execution time. Set it within your cluster's allowed limit before a longer run.
If the master is cancelled or reaches its time limit, it cannot submit further
steps; an already submitted child job may continue running.

Direct submission is also supported from a cohort folder:

```bash
sbatch ../run_jugnu.sh -phase1
```

With direct `sbatch`, checks run when the driver starts. To check before the
driver is queued, use `--check` or the `bash ../run_jugnu.sh` launcher. On clusters
with a different driver partition, use the launcher (which reads `MASTER_PARTITION`
from shared settings) or supply the desired partition to `sbatch`.
Direct `sbatch` uses the resource defaults in the script header; use the Bash
launcher to apply `MASTER_CPUS`, `MASTER_MEM` and `MASTER_TIME` from settings.

Keep the original samplesheet. Reusing a run folder with a changed samplesheet
or RNA-seq source while completed checkpoints exist is rejected. Use a new run
folder for different inputs and set its own config. Use a fresh results path for
changed analysis/reference settings too. `bash ../run_jugnu.sh --help` lists options.

## Results

Phase 1 contains `neojunction/` (01-10c), `sequence_prediction/` (11 and its
supporting scripts), and `nmer_generation/` (12). NJ/IR models, WT peptides,
initial n-mers, complete candidates, filtered candidates, and binding inputs
remain in their agreed separate subfolders.

Phase 2 contains `netmhcpan/`, `mhcflurry/`, `cross_analysis/`, and
`final_results/`, with their respective figures. Step 13/14 read ALT binding
inputs from step 12 and WT reference peptides from step 11b.

Step 01 writes `Selected_Samples.tsv`, `selected_sample_ids.txt`, and
`sample_selection.tsv` under `results/phase1/neojunction/intermediate/`.
The selection report records whether purity filtering ran. IRFinder and HLA
prediction use that retained sample list. Purity-corrected measurements remain
`NA` when purity was not supplied.

Generated filenames have no run-date prefixes/suffixes. Reference release
identifiers and timestamps inside logs/provenance files are retained. The master
reports success only after all requested steps and their phase validation gates
have finished successfully. Existing completed checkpoints are still reused.

## Logs

Every run keeps these logs under the cohort's `results/logs/`:

```text
master_<master_job_id>.log              # Progress, input prep, all step output/errors
00_prepare_inputs_<master_job_id>.log   # Input preparation, including TPM generation
<step_name>_<step_job_id>.log           # Separate output/errors for each step
```

The master log includes each step's output after that step finishes, with its
name, job ID and log path. The individual step log updates while the step runs.
Only steps executed in this run are appended; checkpointed steps are reported
as already done. Phase 2 alone does not run input preparation.

From your cohort folder, follow the main log using the job ID printed at launch:

```bash
tail -f results/logs/master_<master_job_id>.log
```

Replace `<master_job_id>` with the actual numeric ID. For live output from an
active step, follow its separate log in the same folder. Direct `sbatch` also
creates `Jugnu_<master_job_id>.log` in the submission folder for the initial
checks before output switches to the combined master log.

## Validation and existing limitation

Local checks are listed in `VALIDATION.txt`. No real cluster jobs or full cohort
prediction runs were launched while editing this pipeline.

The source workflow's optional NJ BED export still requires peptide coordinate
map files in `STEP12_OUTPUT_DIR`; step 15d skips that export when those files
are absent. This update does not add coordinate-map generation.
