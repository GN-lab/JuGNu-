#!/usr/bin/env python3
"""Prepare the selected samples and measured purity metadata for one run."""
from contextlib import contextmanager
import csv
import math
import os
from pathlib import Path
import tempfile


@contextmanager
def atomic_text(path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, newline="", delete=False) as handle:
            temporary = Path(handle.name)
            yield handle
        os.replace(temporary, path)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()


def read_samples(path):
    with open(path) as handle:
        samples = [line.strip() for line in handle if line.strip()]
    if not samples:
        raise ValueError(f"Sample list is empty: {path}")
    if len(samples) != len(set(samples)):
        raise ValueError(f"Duplicate sample IDs in {path}")
    if any("\t" in sample or "/" in sample or "\\" in sample for sample in samples):
        raise ValueError("Use one sample ID per line, without a header or file paths")
    return samples


def read_samplesheet(path):
    with open(path, newline="") as handle:
        first = handle.readline().strip()
        handle.seek(0)
        delimiter = "\t" if "\t" in first else ","
        if first.split(delimiter)[0] != "sample_id":
            return ["sample_id"], [{"sample_id": sample} for sample in read_samples(path)]
        reader = csv.DictReader(handle, delimiter=delimiter)
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)):
            raise ValueError("Duplicate samplesheet column names")
        rows = []
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError("Samplesheet row does not match its header")
            rows.append({key: value.strip() for key, value in row.items()})
    ids = [row["sample_id"] for row in rows]
    if not ids or any(not sample for sample in ids) or len(ids) != len(set(ids)):
        raise ValueError("Samplesheet must contain nonempty, unique sample_id values")
    if any(any(c in sample for c in "/\\\t\r\n") for sample in ids):
        raise ValueError("Sample IDs cannot contain paths or tabs/newlines")
    return fields, rows


def normalize_purity(fields, rows):
    if "purity" in fields:
        scale = float(os.environ.get("PURITY_SCALE", "1"))
        if scale not in (1, 100):
            raise ValueError("PURITY_SCALE must be 1 for fractions or 100 for percentages")
        for row in rows:
            if not row["purity"] or row["purity"].upper() in ("NA", "NAN"):
                raise ValueError("The purity column needs a value for every sample. "
                                 "Omit the column to keep all samples without purity filtering.")
            purity = float(row["purity"]) / scale
            if not math.isfinite(purity) or not 0 <= purity <= 1:
                raise ValueError(f"Purity outside 0-1 for {row['sample_id']}; check PURITY_SCALE")
            row["purity"] = str(purity)
    return "purity" in fields


def prepare():
    selection = os.environ["SAMPLE_SELECTION_FILE"]
    fields, rows = read_samplesheet(selection)
    samples = [row["sample_id"] for row in rows]
    sj_dir = Path(os.environ["STAR_SJ_DIR"])
    missing = [sample for sample in samples if not (sj_dir / f"{sample}.SJ.out.tab").is_file()]
    if missing:
        raise ValueError("Selected samples missing from STAR_SJ_DIR: " + ", ".join(missing[:10]))
    has_purity = normalize_purity(fields, rows)
    # Refuse to mix changed selection/source data with completed analysis checkpoints.
    import hashlib
    import json
    source = Path(os.environ["SALMON_TPM_FILE"])
    signature = {
        "samplesheet_sha256": hashlib.sha256(Path(selection).read_bytes()).hexdigest(),
        "rnaseq_output_dir": os.environ["RNASEQ_OUTPUT_DIR"],
        "salmon_tpm_file": str(source),
        "salmon_size": source.stat().st_size if source.is_file() else None,
        "salmon_mtime_ns": source.stat().st_mtime_ns if source.is_file() else None,
        "reference_dir": os.environ["REFERENCE_DIR"],
        "purity_scale": os.environ.get("PURITY_SCALE", "1"),
    }
    state = Path(os.environ["INPUT_DIR"]) / "input_sources.json"
    checkpoints = Path(os.environ["CHECKPOINT_DIR"])
    if checkpoints.is_dir() and any(checkpoints.glob("*.done")):
        if not state.is_file() or json.loads(state.read_text()) != signature:
            raise ValueError("This run has completed checkpoints for different inputs. "
                             "Use --run with a new name for the changed samplesheet or source data.")
    with atomic_text(os.environ["SAMPLES_TXT"]) as handle:
        handle.write("\n".join(samples) + "\n")
    with atomic_text(os.environ["METADATA_FILE"]) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with atomic_text(state) as handle:
        json.dump(signature, handle, indent=2)
        handle.write("\n")
    print(f"[INPUTS] Prepared {len(samples)} samples; purity filtering: {'enabled' if has_purity else 'disabled'}")


if __name__ == "__main__":
    try:
        prepare()
    except (OSError, ValueError, KeyError) as error:
        raise SystemExit(f"[ERROR] {error}")
