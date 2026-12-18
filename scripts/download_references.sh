#!/usr/bin/env bash
# Prepare JuGNu shared references and, optionally, install a local DTU archive.
set -euo pipefail

project_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
reference_dir="${REFERENCE_DIR:-$project_dir/references}"
netmhcpan_dir="$project_dir/tools/netMHCpan-4.2"
genome_fasta= genome_gtf= star_junctions= ensembl_release= netmhcpan_archive=
public_only=0

usage() {
    cat <<'HELP'
Usage: bash scripts/download_references.sh [options]

Downloads missing GTEx v11, GENCODE v50 and UniProt references.
Use the genome, GTF and STAR annotated junctions from your RNA-seq alignment.

  --reference-dir DIR       Shared reference folder (default: references/)
  --genome-fasta FILE       Alignment FASTA, optionally gzipped
  --genome-gtf FILE         Alignment GTF, optionally gzipped
  --star-junctions FILE     sjdbList.fromGTF.out.tab from that STAR index
  --ensembl-release NUMBER   Download missing FASTA/GTF from this Ensembl release
                             Use only the release that matches your alignment
  --public-only             Download common public data without checking alignment files
  --netmhcpan-archive FILE  Install your licensed DTU NetMHCpan 4.2 archive
  --netmhcpan-dir DIR       Install the licensed archive here instead of tools/netMHCpan-4.2
  --help                    Show this help

Request NetMHCpan from DTU or use a licensed installation at your institution.
https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/
HELP
}

die() { printf '[ERROR] %s\n' "$*" >&2; exit 1; }

while (( $# )); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --public-only) public_only=1; shift; continue ;;
        --reference-dir|--genome-fasta|--genome-gtf|--star-junctions|--ensembl-release|--netmhcpan-archive|--netmhcpan-dir)
            (( $# >= 2 )) && [[ "$2" != --* ]] || die "Missing value for $1"
            case "$1" in
                --reference-dir) reference_dir="$2" ;;
                --genome-fasta) genome_fasta="$2" ;;
                --genome-gtf) genome_gtf="$2" ;;
                --star-junctions) star_junctions="$2" ;;
                --ensembl-release) ensembl_release="$2" ;;
                --netmhcpan-archive) netmhcpan_archive="$2" ;;
                --netmhcpan-dir) netmhcpan_dir="$2" ;;
            esac
            shift 2 ;;
        *) die "Unknown option $1 (use --help)" ;;
    esac
done
[[ -z "$ensembl_release" || "$ensembl_release" =~ ^[0-9]+$ ]] || die "Use a numeric Ensembl release."
for supplied in "$genome_fasta" "$genome_gtf" "$star_junctions" "$netmhcpan_archive"; do
    [[ -z "$supplied" || -s "$supplied" ]] || die "File missing or empty: $supplied"
done

mkdir -p -- "$reference_dir"
reference_dir=$(cd "$reference_dir" && pwd)
exec 9>"$reference_dir/.download.lock"
flock -x 9
stage=$(mktemp -d "$reference_dir/.download.XXXXXX")
trap 'rm -rf -- "$stage"' EXIT

download() {
    local url="$1" out="$2"
    [[ ! -s "$out" ]] || return 0
    printf '[DOWNLOAD] %s\n' "${out##*/}" >&2
    curl --fail --show-error --location --retry 3 --continue-at - --output "$out.part" "$url"
    [[ -s "$out.part" ]] || die "Empty download: $url"
    mv -- "$out.part" "$out"
}

copy_reference() {
    local source="$1" out="$2"
    [[ -n "$source" && ! -s "$out" ]] || return 0
    case "$source" in
        *.gz) gzip -dc -- "$source" > "$stage/prepared" ;;
        *) cp -- "$source" "$stage/prepared" ;;
    esac
    [[ -s "$stage/prepared" ]] || die "Empty reference: $source"
    mv -- "$stage/prepared" "$out"
}

fasta="$reference_dir/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa"
gtf="$reference_dir/genome.gtf"
sj="$reference_dir/sjdbList.fromGTF.out.tab"
copy_reference "$genome_fasta" "$fasta"
copy_reference "$genome_gtf" "$gtf"
copy_reference "$star_junctions" "$sj"

if [[ -n "$ensembl_release" ]]; then
    ensembl="https://ftp.ensembl.org/pub/release-$ensembl_release"
    if [[ ! -s "$fasta" ]]; then
        download "$ensembl/fasta/homo_sapiens/dna/${fasta##*/}.gz" "$stage/genome.fa.gz"
        copy_reference "$stage/genome.fa.gz" "$fasta"
    fi
    if [[ ! -s "$gtf" ]]; then
        download "$ensembl/gtf/homo_sapiens/Homo_sapiens.GRCh38.$ensembl_release.gtf.gz" "$stage/genome.gtf.gz"
        copy_reference "$stage/genome.gtf.gz" "$gtf"
    fi
fi

gtex="https://storage.googleapis.com/adult-gtex"
junctions="GTEx_Analysis_2025-08-22_v11_STARv2.7.11b_junctions.gct"
metadata="GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt"
if [[ ! -s "$reference_dir/$junctions" ]]; then
    download "$gtex/bulk-gex/v11/rna-seq/$junctions.gz" "$reference_dir/$junctions.gz"
fi
download "$gtex/annotations/v11/metadata-files/$metadata" "$reference_dir/$metadata"
download "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz" \
    "$reference_dir/gencode.v50.annotation.gtf.gz"

uniprot="https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640"
if [[ ! -s "$reference_dir/UP000005640_9606_combined.fasta" ]]; then
    for part in UP000005640_9606.fasta UP000005640_9606_additional.fasta; do
        if [[ -s "$reference_dir/$part" ]]; then
            cat -- "$reference_dir/$part"
        else
            download "$uniprot/$part.gz" "$stage/$part.gz"
            gzip -dc -- "$stage/$part.gz"
        fi
    done > "$stage/proteome.fasta"
    mv -- "$stage/proteome.fasta" "$reference_dir/UP000005640_9606_combined.fasta"
fi

install_netmhcpan() (
    mkdir -p -- "$(dirname "$netmhcpan_dir")"
    netmhcpan_dir="$(cd "$(dirname "$netmhcpan_dir")" && pwd)/$(basename "$netmhcpan_dir")"
    if [[ ! -x "$netmhcpan_dir/netMHCpan" ]]; then
        [[ ! -e "$netmhcpan_dir" ]] || die "Choose a clean NetMHCpan install directory: $netmhcpan_dir"
        unpack=$(mktemp -d "$(dirname "$netmhcpan_dir")/.netmhcpan.XXXXXX")
        trap 'rm -rf -- "$unpack"' EXIT
        tar --no-same-owner -xf "$netmhcpan_archive" -C "$unpack"
        package="$unpack/netMHCpan-4.2"
        platform="$(uname -s)_$(uname -m)"
        [[ -x "$package/$platform/bin/netMHCpan-4.2" ]] ||
            die "This archive does not contain a NetMHCpan 4.2 executable for $platform."
        [[ -x /bin/tcsh ]] || die "NetMHCpan requires /bin/tcsh. Ask your cluster administrator or use a licensed system installation."
        python3 - "$package/netMHCpan" "$netmhcpan_dir" <<'PYTHON'
from pathlib import Path
import re
import sys

launcher = Path(sys.argv[1])
install_path = sys.argv[2]
if not re.fullmatch(r"[A-Za-z0-9_./+-]+", install_path):
    raise SystemExit("Choose a NetMHCpan install path without spaces or shell metacharacters.")
text, matches = re.subn(
    r"^(\s*setenv[ \t]+NMHOME[ \t]+).*$",
    lambda match: match[1] + install_path,
    launcher.read_text(),
    flags=re.MULTILINE,
)
if matches != 1:
    raise SystemExit("The archive does not have the standard NetMHCpan 4.2 launcher.")
launcher.write_text(text)
PYTHON
        chmod +x "$package/netMHCpan"
        mv -T -- "$package" "$netmhcpan_dir"
    fi
    printf 'NetMHCpan is available at %s\n' "$netmhcpan_dir/netMHCpan"
    printf 'Set this in settings.sh if using a custom location:\nexport NETMHCPAN_BIN=%q\n' "$netmhcpan_dir/netMHCpan"
)
if [[ -n "$netmhcpan_archive" ]]; then install_netmhcpan; fi

if [[ -s "$fasta" && ! -s "$fasta.fai" ]]; then
    ln -s -- "$fasta" "$stage/genome.fa"
    samtools faidx "$stage/genome.fa"
    mv -- "$stage/genome.fa.fai" "$fasta.fai"
fi

if (( ! public_only )); then
    complete=1
    for source in "$fasta" "$fasta.fai" "$gtf" "$sj"; do
        if [[ ! -s "$source" ]]; then
            printf '[MISSING] %s\n' "$source" >&2
            complete=0
        fi
    done
    (( complete )) || die "Supply the missing alignment references from the matching STAR run. See --help."
fi
printf 'Reference files are in %s\n' "$reference_dir"
