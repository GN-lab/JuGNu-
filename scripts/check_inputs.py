#!/usr/bin/env python3
"""Read-only input checks before submitting a JuGNu driver job."""
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
from prepare_inputs import read_samplesheet, normalize_purity


def required(path, label):
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"Missing/empty {label}: {path}")
    return path


def check(phase):
    selection = required(os.environ["SAMPLE_SELECTION_FILE"], "samplesheet")
    fields, rows = read_samplesheet(selection)
    has_purity = normalize_purity(fields, rows)
    samples = [row["sample_id"] for row in rows]
    selected = [row["sample_id"] for row in rows
                if not has_purity or float(row["purity"]) >= float(os.environ["MIN_PURITY"])]
    if not selected:
        raise ValueError("No samples pass MIN_PURITY")
    state = Path(os.environ["INPUT_DIR"]) / "input_sources.json"
    if state.is_file() and any(Path(os.environ["CHECKPOINT_DIR"]).glob("*.done")):
        if json.loads(state.read_text())["samplesheet_sha256"] != hashlib.sha256(selection.read_bytes()).hexdigest():
            raise ValueError("Samplesheet changed after analysis started; use --run with a new run name")
    if phase != "phase2":
        if not os.environ.get("RNASEQ_OUTPUT_DIR"):
            raise ValueError("Set RNASEQ_OUTPUT_DIR in your cohort config.sh")
        for key in ["GTF_FILE", "GENOME_FASTA", "STAR_ANNOTATED_SJ_FILE", "UNIPROT_FASTA",
                    "GTEX_JUNCTION_FILE", "GTEX_METADATA_FILE"]:
            required(os.environ[key], key)
        required(os.environ["GENOME_FASTA"] + ".fai", "genome FASTA index")
        for sample in samples:
            required(Path(os.environ["STAR_SJ_DIR"]) / f"{sample}.SJ.out.tab", "STAR junction table")
        tpm = Path(os.environ["SALMON_TPM_FILE"])
        if not tpm.is_file():
            tpm = Path(os.environ["TPM_FILE"])
        required(tpm, "Salmon transcript TPM matrix")
        with tpm.open(newline="") as handle:
            header = next(csv.reader(handle, delimiter="\t"))
        if len(header) < 3 or len(header) != len(set(header)):
            raise ValueError("TPM matrix needs two annotation columns and unique sample columns")
        missing = [sample for sample in samples if sample not in header[2:]]
        if missing:
            raise ValueError("Samples missing from TPM matrix: " + ", ".join(missing[:10]))
        manifest = os.environ.get("NJ_SAMPLE_MANIFEST") or os.environ.get("IR_SAMPLE_MANIFEST")
        bams = {}
        if manifest:
            manifest = required(manifest, "BAM manifest")
            with manifest.open(newline="") as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    sample = row.get("sample", row.get("sample_id", ""))
                    if sample in selected:
                        if sample in bams or not row.get("bam"):
                            raise ValueError(f"Duplicate/missing BAM manifest value for {sample}")
                        bam = Path(row["bam"])
                        bams[sample] = bam if bam.is_absolute() else manifest.parent / bam
        else:
            for sample in selected:
                for suffix in (".markdup.sorted.bam", ".sorted.bam", ".bam"):
                    bam = Path(os.environ["BAM_DIR"]) / (sample + suffix)
                    if bam.is_file():
                        bams[sample] = bam
                        break
        for sample in selected:
            if sample not in bams:
                raise ValueError(f"BAM missing for selected sample: {sample}")
            bam = required(bams[sample], "aligned BAM")
            indexes = [Path(str(bam) + ".bai"), bam.with_suffix(".bai")]
            if not any(path.is_file() and path.stat().st_size > 0 for path in indexes):
                raise ValueError(f"BAM index missing: {bam}")
    if phase != "phase1":
        if not os.environ.get("OPTITYPE_OUTPUT_DIR"):
            raise ValueError("Set OPTITYPE_OUTPUT_DIR in your cohort config.sh for phase 2")
        binary = required(os.environ["NETMHCPAN_BIN"], "NetMHCpan executable")
        if not os.access(binary, os.X_OK):
            raise ValueError(f"NetMHCpan is not executable: {binary}")
        for sample in selected:
            required(Path(os.environ["OPTITYPE_OUTPUT_DIR"]) / sample / f"{sample}_result.tsv", "OptiType result")
    print(f"[CHECK] {os.environ['RUN_NAME']}: {len(samples)} listed, {len(selected)} selected; "
          f"purity filter {'enabled' if has_purity else 'disabled'}; {phase} input files passed")


if __name__ == "__main__":
    try:
        check(sys.argv[1] if len(sys.argv) > 1 else "all")
    except (OSError, ValueError, KeyError, StopIteration) as error:
        raise SystemExit(f"[ERROR] {error}")
