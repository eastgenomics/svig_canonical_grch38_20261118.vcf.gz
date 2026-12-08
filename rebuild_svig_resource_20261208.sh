#!/usr/bin/env bash
# Rebuild svig_canonical_grch38_20261118.vcf.gz and its index from source inputs stored on DNAnexus,
# step by step, in an empty folder, and check the result is byte-identical to the released files.
#
# Usage: bash rebuild_svig_resource_20261208.sh <empty_output_dir>
# Runs from any directory. Needs bcftools/tabix (1.24), ~/claude/.venv (python with
# openpyxl, dx) and access to ftp.ncbi.nlm.nih.gov and DNAnexus.
set -euo pipefail
export PATH=~/claude/.venv/bin:/usr/local/bin:$PATH
OUT=$1
[[ -d $OUT && -z $(ls -A "$OUT") ]] || { echo "need an empty output folder"; exit 1; }

P=project-JFyvvYj43P6XQy0Gj5V3ypjg                 # 004_261118_svig_msh6_custom_annotations
XLSX=file-JGFGkXj43P6kQBjk3b10jP8x                 # Cancer analysis additional information v5.4.2.xlsx (GEL source list)
CURATION=file-JGFGkYQ43P6k7zFZFV8gqf65             # svig_curation_20261118.tsv (hand-curated splits/corrections)
VV_TAR=file-JGFGkZ043P6Yz1z4qZv6ZXp9               # svig_variantvalidator_responses_20261207.tar.gz (saved VariantValidator responses)
BUILD=file-JGFGkZ843P6jXpyKb2J42Pyj                # build_svig_vcf_vv.py
VCF=file-JFyvx6043P6Qb2QXJ5Pxf28K                  # released VCF
TBI=file-JFyvx7843P6gF19j3kbzpYBf                  # released index

dxget() { dx download -f "$@" 2>&1 | grep -v HTTPS_PROXY || true; }

W=$OUT/final_filter_20261118
mkdir -p $W/dnanexus
cd $W

echo "== 1. Download the inputs from DNAnexus"
dxget -o .. $P:$XLSX
dxget $P:$CURATION $P:$VV_TAR $P:$BUILD
tar -xzf svig_variantvalidator_responses_20261207.tar.gz
ls rest/variantvalidator | wc -l
sha256sum "../Cancer analysis additional information v5.4.2.xlsx" svig_curation_20261118.tsv build_svig_vcf_vv.py

echo "== 2. Download RefSeq RS_2024_08 and check the MD5s"
B=https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_000001405.40-RS_2024_08
mkdir -p refseq && cd refseq
curl -s -O $B/GCF_000001405.40_GRCh38.p14_genomic.gff.gz -O $B/GCF_000001405.40_GRCh38.p14_assembly_report.txt -O $B/md5checksums.txt
grep -E 'genomic.gff.gz$|assembly_report.txt$' md5checksums.txt | md5sum -c
cd ..

echo "== 3. Export the SVIG tab of the workbook"
python -I -c '
import openpyxl, csv
wb = openpyxl.load_workbook("../Cancer analysis additional information v5.4.2.xlsx", read_only=True, data_only=True)
rows = list(wb["SVIG_CANONICAL_VARIANT_LIST"].iter_rows(values_only=True))
w = csv.writer(open("svig_sheet_export_20261118_1411.tsv", "w", newline=""), delimiter="\t", lineterminator="\n")
w.writerow(["sheet_row"] + list(rows[0]))
for i, r in enumerate(rows[1:], start=2):
    w.writerow([i] + ["" if v is None else v for v in r])'
wc -l < svig_sheet_export_20261118_1411.tsv

echo "== 4. Build the VCF and index"
python -I build_svig_vcf_vv.py "../Cancer analysis additional information v5.4.2.xlsx" 20261118_1411 \
  refseq/GCF_000001405.40_GRCh38.p14_genomic.gff.gz refseq/GCF_000001405.40_GRCh38.p14_assembly_report.txt > /dev/null
mv svig_canonical_grch38_20261118_1411.vcf.gz svig_canonical_grch38_20261118.vcf.gz
mv svig_canonical_grch38_20261118_1411.vcf.gz.tbi svig_canonical_grch38_20261118.vcf.gz.tbi

echo "== 5. Compare with the released files on DNAnexus"
dxget -o dnanexus/ $P:$VCF $P:$TBI
sha256sum svig_canonical_grch38_20261118.vcf.gz* dnanexus/*
cmp svig_canonical_grch38_20261118.vcf.gz dnanexus/svig_canonical_grch38_20261118.vcf.gz \
 && cmp svig_canonical_grch38_20261118.vcf.gz.tbi dnanexus/svig_canonical_grch38_20261118.vcf.gz.tbi \
 && echo "IDENTICAL: rebuilt VCF and index match DNAnexus byte for byte"
