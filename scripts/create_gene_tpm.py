#!/usr/bin/env python3
from collections import defaultdict
import os
from prepare_inputs import atomic_text

transcript_file = os.environ["TPM_FILE"]
gene_matrix_out = os.environ["GENE_TPM_MATRIX_FILE"]
gene_avg_out = os.environ["GENE_TPM_FILE"]

print("Reading transcript TPM matrix...")
gene_tpm = defaultdict(lambda: defaultdict(float))

with open(transcript_file, 'r') as f:
    header = f.readline().strip().split('\t')
    samples = header[2:]
    for i, line in enumerate(f, 1):
        parts = line.strip().split('\t')
        if len(parts) < 3:
            continue
        gene_id = parts[1]
        tpm_values = parts[2:]
        for j, s in enumerate(samples):
            try:
                gene_tpm[gene_id][s] += float(tpm_values[j])
            except ValueError:
                continue
        if i % 50000 == 0:
            print(f"Processed {i} transcripts...")

print(f"Total genes: {len(gene_tpm)}, Total samples: {len(samples)}")

# Write gene TPM matrix
print("Writing gene_tpm_matrix.tsv...")
with atomic_text(gene_matrix_out) as f:
    f.write("gene_id\t" + "\t".join(samples) + "\n")
    for gene_id in sorted(gene_tpm.keys()):
        vals = [str(round(gene_tpm[gene_id][s], 6)) for s in samples]
        f.write(f"{gene_id}\t" + "\t".join(vals) + "\n")

# Write averaged TPM
print("Writing gene_tpm.tsv...")
with atomic_text(gene_avg_out) as f:
    f.write("gene_id\tavg_tpm\n")
    for g in sorted(gene_tpm.keys()):
        vals = list(gene_tpm[g].values())
        avg = sum(vals) / len(vals)
        f.write(f"{g}\t{avg}\n")

print("Gene-level TPM generation complete.")
