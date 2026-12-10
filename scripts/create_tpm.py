#!/usr/bin/env python3
"""Select samples from the nf-core/rnaseq transcript TPM matrix."""
import csv
import math
import os
from pathlib import Path
from prepare_inputs import atomic_text, read_samples


def create_tpm():
    samples = read_samples(os.environ["SAMPLES_TXT"])
    source = Path(os.environ["SALMON_TPM_FILE"])
    output = Path(os.environ["TPM_FILE"])
    if not source.is_file():
        if not output.is_file():
            raise ValueError(f"Missing SALMON_TPM_FILE: {source}")
        source = output
    with source.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        if len(header) < 3 or len(header) != len(set(header)):
            raise ValueError("TPM header must have transcript, gene ID and unique sample columns")
        missing = [sample for sample in samples if sample not in header[2:]]
        if missing:
            raise ValueError("Selected samples missing from the TPM matrix: " + ", ".join(missing[:10]))
        if source.resolve() == output.resolve():
            if header != ["tx", "gene_id"] + samples:
                raise ValueError("Set SALMON_TPM_FILE to the source matrix to regenerate selected TPM columns")
            print(f"[INPUTS] Reusing the prepared TPM matrix: {output}")
            return
        indices = [header.index(sample) for sample in samples]
        seen = set()
        with atomic_text(output) as target:
            writer = csv.writer(target, delimiter="\t", lineterminator="\n")
            writer.writerow(["tx", "gene_id"] + samples)
            for line_number, row in enumerate(reader, 2):
                if len(row) != len(header) or not row[0] or not row[1]:
                    raise ValueError(f"Malformed TPM row {line_number}")
                if row[0] in seen:
                    raise ValueError(f"Duplicate transcript in TPM matrix: {row[0]}")
                seen.add(row[0])
                values = [row[index] for index in indices]
                if any(not math.isfinite(float(value)) or float(value) < 0 for value in values):
                    raise ValueError(f"Invalid TPM value in row {line_number}")
                writer.writerow(row[:2] + values)
    print(f"[INPUTS] Written {len(seen)} transcripts for {len(samples)} selected samples: {output}")


if __name__ == "__main__":
    try:
        create_tpm()
    except (OSError, ValueError, KeyError, StopIteration) as error:
        raise SystemExit(f"[ERROR] {error}")
