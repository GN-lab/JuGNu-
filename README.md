# JuGNu

JuGNu (Junction-guided Neoantigen Uncoverer) is an automated Bash and Slurm pipeline that identifies neojunctions and retained introns from processed bulk RNA-seq data and prioritises the resulting neopeptides for predicted HLA class I presentation. Phase 1 uses STAR SJ.out.tab files, aligned BAMs and Salmon transcript abundances to detect and filter events, reconstruct coding sequences and generate candidate peptides 8–11 amino acids long. Phase 2 uses sample HLA types from OptiType to score peptides with NetMHCpan and MHCflurry and link each prioritised candidate to its source event, HLA allele and supporting samples.

<img width="17500" height="9843" alt="JUGNU_Pipeline_Cartoon" src="https://github.com/user-attachments/assets/cd62e640-817e-4f60-bd31-3f272f439651" />

JuGNu (Junction-guided Neoantigen Uncoverer) is a Bash and Slurm pipeline for
finding splicing-derived neopeptide candidates from processed bulk RNA-seq.

- **Phase 1 (01–12)** detects neojunctions and retained introns, reconstructs coding
  sequences and generates candidate 8–11-mers.
- **Phase 2 (13–15d)** predicts HLA class I binding and presentation with NetMHCpan
  and MHCflurry, compares their scores and maps candidates to their source events.

<img width="4667" height="2730" alt="jugnu_subway_workflow_page1" src="https://github.com/user-attachments/assets/25159277-b252-434a-93e2-5aa42dd858e4" />

## Set up once

1. Edit the installation settings in [settings.sh](settings.sh). Use the
   [example settings](examples/settings.sh) for Conda, R, IRFinder, NetMHCpan and
   Slurm paths.
2. Run [the reference downloader](references/README.md) to prepare the shared
   references. Supply the genome, GTF and STAR junction list used for alignment.
3. For Phase 2, use a licensed NetMHCpan 4.2 installation or give the downloader
   your [DTU archive](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/).
   JuGNu sets up its pinned MHCflurry runtime and model cache on first use.

## Configure a cohort

Run RNA-seq processing and HLA typing upstream. JuGNu needs STAR
`SJ.out.tab` files, indexed BAMs and a Salmon transcript TPM matrix.
Phase 2 also needs OptiType result files for the selected samples.

~~~bash
mkdir -p my_cohort/input
cp examples/config.sh my_cohort/config.sh
~~~

Edit `my_cohort/config.sh` to point `RNASEQ_OUTPUT_DIR` at the completed
RNA-seq run and `OPTITYPE_OUTPUT_DIR` at the HLA typing output for Phase 2.
Set `IR_LIBRARY` to the library orientation. Create `my_cohort/input/samples.txt`
with the sample IDs. Tumour purity is optional. See the examples
[with purity](examples/samples_with_purity.tsv) and
[without purity](examples/samples_without_purity.tsv). JuGNu uses all listed
samples when purity is omitted.

## Check and run

From the JuGNu installation directory, check the inputs and launch either phase.

~~~bash
sbatch run_jugnu.sh --check
sbatch run_jugnu.sh -phase1
sbatch run_jugnu.sh -phase2
sbatch run_jugnu.sh (for full pipeline)
~~~

Phase 2 uses completed Phase 1 results. Omit the phase flag to run both phases.
The Slurm driver validates each step and reuses completed checkpoints when you
relaunch with the same cohort inputs.

## Results

Each cohort has its own `results/` directory.

| Path | Contents |
|---|---|
| `results/phase1/` | Neojunction and retained-intron calls, reconstructed sequences and candidate n-mers |
| `results/phase2/` | HLA predictions, concordance tables and, when Tier 1 neojunction peptides are present, a transcript-coordinate BED |
| `results/logs/` | Master log, input preparation log and per-step Slurm logs |
