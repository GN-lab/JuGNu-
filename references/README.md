# JuGNu shared references

Set up these files once per installation. All cohorts can point at the same
directory through `REFERENCE_DIR` in `settings.sh`.

## Download missing references

From the JuGNu installation directory, run the setup script on a Linux login
node with network access and enough storage.

~~~bash
bash scripts/download_references.sh \
  --genome-fasta /path/to/alignment/genome.fa.gz \
  --genome-gtf /path/to/alignment/genes.gtf.gz \
  --star-junctions /path/to/alignment/star_index/sjdbList.fromGTF.out.tab
~~~

The script accepts compressed or uncompressed alignment inputs and creates the
FASTA index with `samtools faidx` when needed. Existing nonempty reference
files are reused. To fetch just the public datasets first, run
`bash scripts/download_references.sh --public-only`.

| Files | Source |
|---|---|
| `Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa`, its `.fai` and `genome.gtf` | Use the FASTA and annotation used by the upstream alignment. `--ensembl-release NUMBER` can fetch them from the [Ensembl archive](https://ftp.ensembl.org/pub/) if that exact release was used. |
| `sjdbList.fromGTF.out.tab` | Use the annotated junction list from the same [STAR genome index](https://github.com/alexdobin/STAR) that generated the cohort junction calls. |
| `GTEx_Analysis_2025-08-22_v11_STARv2.7.11b_junctions.gct.gz` and `GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt` | [Open-access GTEx v11 downloads](https://gtexportal.org/home/downloads/adult-gtex). JuGNu accepts the compressed junction matrix directly. |
| `UP000005640_9606_combined.fasta` | [UniProt human reference proteome](https://www.uniprot.org/proteomes/UP000005640). The script combines the canonical and additional FASTAs. Retain the combined file or record the UniProt release to reproduce a run. |
| `gencode.v50.annotation.gtf.gz` | [GENCODE human release 50](https://www.gencodegenes.org/human/release_50.html), used by the IRFinder route. JuGNu builds its IRFinder reference as needed. |
| `mhcflurry/` | JuGNu fetches the compatible [MHCflurry presentation model bundle](https://www.openvax.org/mhcflurry/model_downloads.html) on the first Phase 2 launch. |

The FASTA, GTF and STAR index should come from the same alignment reference.
Treat the separately versioned GENCODE v50 annotation as an IRFinder input.
Use the older pinned GTEx filename above when reproducing this workflow.

## NetMHCpan for Phase 2

Request the NetMHCpan 4.2 package from [DTU Health Tech](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/)
under the appropriate licence, or use an installation licensed for your
institution. Select the package for your Linux compute architecture. The
archive stays on your own system.

With the shared references in place, pass your downloaded archive to the
setup script. For example, on x86-64 Linux run the following command.

~~~bash
bash scripts/download_references.sh \
  --netmhcpan-archive /path/to/netMHCpan-4.2e.Linux.tar
~~~

The helper requires `/bin/tcsh` and installs the licensed local archive in
`tools/netMHCpan-4.2/` by default. For an existing installation or a custom
destination, set `NETMHCPAN_BIN` in `settings.sh` to its `netMHCpan` launcher.
