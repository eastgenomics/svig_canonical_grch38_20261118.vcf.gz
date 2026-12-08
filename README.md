# svig_canonical_grch38_20261118.vcf.gz

SVIG-UK canonical variants (ACGS somatic oncogenicity guidelines v1.1, Supplementary Table 3) as a GRCh38 VCF for VEP custom annotation in the Atlas CGP pipeline.

The released files are in DNAnexus project `004_261118_svig_msh6_custom_annotations` (`project-JFyvvYj43P6XQy0Gj5V3ypjg`):

| File | ID | SHA-256 |
|---|---|---|
| `svig_canonical_grch38_20261118.vcf.gz` | `file-JFyvx6043P6Qb2QXJ5Pxf28K` | `364f860deef5bff66c586a7bdea8acaa97f87f1c62601dd12d60614847c34087` |
| `svig_canonical_grch38_20261118.vcf.gz.tbi` | `file-JFyvx7843P6gF19j3kbzpYBf` | `39289ed37d588729761fc2e45ee8a81e0d21434990c288ab2c4bc3a092806402` |

## Build script

`build_svig_vcf_vv.py` builds the VCF and index. It is byte-identical to the copy on DNAnexus (`file-JGFGkZ843P6jXpyKb2J42Pyj`, SHA-256 `01853da2a514724cf89f92dea1bdc72ff0146c4d84f897986cf4cfab127034df`).

It reads:
- the exported sheet;
- `svig_curation_20261118.tsv`;
- the RefSeq RS_2024_08 GFF and assembly report;
- the saved VariantValidator responses in `rest/variantvalidator/`.

It does not read the NPM1 table. The 29 NPM1 types are written into curation row 99.

## Provenance by code

`rebuild_svig_resource_20261207_1515.sh` rebuilds the VCF and index from their source inputs and checks that the result is byte-identical to the released files.

It downloads every input by file ID from `/svig_build_inputs/` in the same project:

| File | ID | Role |
|---|---|---|
| `Cancer analysis additional information v5.4.2.xlsx` | `file-JGFGkXj43P6kQBjk3b10jP8x` | GEL source list |
| `svig_curation_20261118.tsv` | `file-JGFGkYQ43P6k7zFZFV8gqf65` | curated splits and corrections |
| `alpermann_2016_npm1_supplement_20261118.pdf` | `file-JGFGkYj43P6j5GKbv1YG8vG0` | NPM1 types (Alpermann et al. 2016) |
| `svig_variantvalidator_responses_20261207.tar.gz` | `file-JGFGkZ043P6Yz1z4qZv6ZXp9` | saved VariantValidator responses (225 files) |
| `build_svig_vcf_vv.py` | `file-JGFGkZ843P6jXpyKb2J42Pyj` | build script |
| `check_npm1_types.py` | `file-JGFGkZQ43P6zVyQj3PKy89VX` | NPM1 script |
| `npm1_alpermann_types_20261118.tsv` | `file-JGFGkjQ43P6Q4X7V8FVY07v7` | cited NPM1 table, used only for comparison |

RefSeq RS_2024_08 (GFF and assembly report) is downloaded from NCBI and checked against NCBI's MD5 file.

The script runs these steps:
1. Download the inputs and print their SHA-256s.
2. Download RefSeq RS_2024_08 and check the MD5s.
3. Export the `SVIG_CANONICAL_VARIANT_LIST` tab of the workbook.
4. Regenerate the NPM1 table and `cmp` it with the cited one.
5. Build the VCF and index.
6. Download the released files and `cmp` them with the rebuild.

VariantValidator is not queried again: its saved responses are an input.

### Run

```bash
O=$(mktemp -d) && bash rebuild_svig_resource_20261207_1515.sh $O 2>&1 | grep -v HTTPS_PROXY | tee rebuild.log
```

The script needs:
- bcftools/tabix 1.24 and `pdftotext`;
- a Python venv at `~/claude/.venv` with `openpyxl` and `dxpy`, logged in to DNAnexus;
- network access to `ftp.ncbi.nlm.nih.gov` and DNAnexus.

`svig_rebuild_20261207_1515.log` is the run from 2026-12-07. It ends with `IDENTICAL: rebuilt VCF and index match DNAnexus byte for byte`.

Documentation: Confluence page `svig_canonical_grch38_20261118.vcf.gz` (DV space), test T6.
