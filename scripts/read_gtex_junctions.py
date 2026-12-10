#!/usr/bin/env python3
"""Stream GTEx GCT counts for the junctions in JuGNu's overlap table."""

import csv
import gzip
import re
import sys
from pathlib import Path

from prepare_inputs import atomic_text

JUGNU_ID = re.compile(r"([^:]+):([+-]):(\d+)-(\d+)")
GTEX_ID = re.compile(rb"[^:\t]+:[1-9]\d*-[1-9]\d*:[+?\-.]")


def gtex_id(junction):
    match = JUGNU_ID.fullmatch(junction)
    if not match:
        raise ValueError(f"Invalid JuGNu junction ID: {junction}")
    chrom, strand, start, end = match.groups()
    if int(start) >= int(end):
        raise ValueError(f"Invalid JuGNu junction interval: {junction}")
    # JuGNu uses a zero-based start and GTEx's STAR table uses a one-based start.
    return f"{chrom}:{int(start) + 1}-{end}:{strand}"


def extract_counts(gct_path, pairs_path, output_dir):
    with pairs_path.open(newline="") as source:
        pairs = csv.DictReader(source, delimiter="\t")
        ids = dict.fromkeys(
            row[column] for row in pairs for column in ("junc.id", "junc.id.overlap")
            if row[column] not in ("", "NA")
        )
    targets = {gtex_id(junction).encode(): junction for junction in ids}
    observed = {}
    opener = gzip.open if gct_path.suffix == ".gz" else open
    counts_path = output_dir / "GTEx_Junction_Read_Counts.tsv"
    with opener(gct_path, "rb") as source, atomic_text(counts_path) as counts_file:
        if source.readline().strip() != b"#1.2":
            raise ValueError("Expected a GTEx GCT #1.2 file")
        expected_rows, n_samples = map(int, source.readline().split())
        header = source.readline().rstrip(b"\r\n").decode().split("\t")
        samples = header[2:]
        if (header[:2] != ["Name", "Description"] or n_samples < 1
                or len(samples) != n_samples or len(set(samples)) != n_samples
                or any(not sample for sample in samples)):
            raise ValueError("GTEx GCT header does not match its declared sample columns")
        print(f"[GTEx] Scanning {expected_rows:,} junctions across {n_samples:,} sample columns.",
              flush=True)
        counts_file.write("\t".join(["junc.id", *samples]) + "\n")
        n_rows = 0
        for n_rows, line in enumerate(source, 1):
            if n_rows % 100_000 == 0:
                print(f"[GTEx] Scanned {n_rows:,} rows; matched {len(observed):,} IDs so far.", flush=True)
            raw_id, sep, rest = line.partition(b"\t")
            if not sep or not GTEX_ID.fullmatch(raw_id):
                raise ValueError(f"Invalid GTEx junction ID on GCT data row {n_rows}: {raw_id[:100]!r}")
            junction = targets.get(raw_id)
            if junction is None:
                continue
            if junction in observed:
                raise ValueError(f"Duplicate GTEx junction ID: {raw_id.decode()}")
            _, sep, data = rest.partition(b"\t")
            values = data.rstrip(b"\r\n").split(b"\t")
            if not sep or len(values) != n_samples or not all(value.isdigit() for value in values):
                raise ValueError(f"Invalid GTEx read counts for {raw_id.decode()}")
            observed[junction] = sum(int(value) > 0 for value in values)
            counts_file.write(junction + "\t" + b"\t".join(values).decode() + "\n")
        if n_rows != expected_rows:
            raise ValueError(f"GTEx GCT has {n_rows} rows, expected {expected_rows}")
        if ids and not observed:
            raise ValueError("No candidate or comparison junction IDs matched GTEx. Check build and coordinates.")

    with atomic_text(output_dir / "GTEx_Junction_Support.tsv") as audit:
        writer = csv.writer(audit, delimiter="\t", lineterminator="\n")
        writer.writerow(["junc.id", "gtex_id", "gtex_samples", "samples_with_reads",
                         "read_prevalence", "gtex_status"])
        for junction in ids:
            positive = observed.get(junction)
            writer.writerow([
                junction, gtex_id(junction), n_samples,
                positive if positive is not None else "NA",
                positive / n_samples if positive is not None else "NA",
                "observed" if positive is not None else "not_in_matrix",
            ])
    print(f"[GTEx] Read {n_rows:,} junction rows and {n_samples:,} sample columns. "
          f"Matched {len(observed):,} of {len(ids):,} requested junction IDs.")


if __name__ == "__main__":
    try:
        extract_counts(*(Path(argument) for argument in sys.argv[1:]))
    except (OSError, ValueError, KeyError) as error:
        raise SystemExit(f"[ERROR] {error}")
