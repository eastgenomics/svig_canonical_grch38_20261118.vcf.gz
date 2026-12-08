#!/usr/bin/env python3
"""Build the SVIG-UK canonical variants VCF using VariantValidator for every conversion.

The script does no coordinate arithmetic of its own. For each variant on the list it asks
VariantValidator (https://rest.variantvalidator.org, GRCh38) for the GRCh38 VCF fields
(CHROM, POS, REF, ALT; left-aligned), the MANE Select status of the transcript and the predicted
protein, then writes them out. ``bcftools sort`` and ``tabix`` finish the file.

Steps
-----
1. Read the exported sheet and the hand-curation file (splits, corrections, exclusions).
2. Check each transcript version is in the RefSeq release behind the VEP 115 cache
   (``zgrep`` on the RS_2024_08 GFF).
3. Query VariantValidator for each ``NM_…:c.…``. If it says a description is not HGVS-compliant
   and names one to "re-submit" (the TERT promoter changes), query that description instead.
4. Collect the answers in a table (``svig_checks_<stamp>.tsv``, with the checks as columns).
5. Build the eight VCF columns from that table, write the ``##`` header lines and then the table,
   and finish with ``bcftools sort -Oz`` and ``tabix -p vcf``.

Responses are cached in ``rest/variantvalidator/`` (one JSON per description), so a rerun is offline
and gives the same file.

Usage
-----
``~/claude/.venv/bin/python -I build_svig_vcf_vv.py <workbook.xlsx> <stamp> <rs_2024_08_genomic.gff.gz> <assembly_report.txt>``

The sheet must first be exported to ``svig_sheet_export_<stamp>.tsv`` (COMMANDS.md, step 1).
"""
import csv
import hashlib
import json
import re
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
CURATION = HERE / "svig_curation_20261118.tsv"
CACHE = HERE / "rest" / "variantvalidator"
VV = "https://rest.variantvalidator.org/VariantValidator/variantvalidator/GRCh38"
RELEASE = "GCF_000001405.40-RS_2024_08"


def read(path):
    """Read a TSV into a list of dicts.

    Parameters
    ----------
    path : pathlib.Path
        Tab-separated file with a header.

    Returns
    -------
    list of dict
        Rows keyed by column name.
    """
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def variants(sheet, curation):
    """List the variants to convert: the sheet's ``CDS.change``, unless the curation file says otherwise.

    Parameters
    ----------
    sheet : list of dict
        The exported sheet.
    curation : list of dict
        ``svig_curation_20261118.tsv``; ``split`` and ``replace`` give the variants to use,
        ``exclude`` drops the row, ``fix_gene`` only tidies the gene name.

    Returns
    -------
    list of dict
        sheet_row, gene, transcript, hgvsc, sheet_protein, curation.
    """
    cur = {}
    for c in curation:
        if c["action"] != "fix_gene":
            cur[c["sheet_row"]] = c
    out = []
    for r in sheet:
        c = cur.get(r["sheet_row"])
        if c and c["action"] == "exclude":
            continue
        for ch in (c["alleles"].split(";") if c else [r["CDS.change"]]):
            out.append({"sheet_row": r["sheet_row"], "gene": r["Gene"].strip(),
                        "transcript": r["Reference.Transcript"].strip(), "hgvsc": ch.strip(),
                        "sheet_protein": r["Protein.Change"].strip(),
                        "curation": (c["action"] + (" (review)" if c["needs_review"] == "yes" else "")) if c else ""})
    return out


def variantvalidator(description, transcript):
    """Ask VariantValidator about one variant description, using the cache when present.

    Parameters
    ----------
    description : str
        e.g. ``"NM_004333.6:c.1799T>A"`` or ``"NC_000005.10:g.1295113G>A"``.
    transcript : str
        Transcript to report on.

    Returns
    -------
    dict
        The raw JSON response.
    """
    CACHE.mkdir(parents=True, exist_ok=True)
    cache = CACHE / (re.sub(r"[^A-Za-z0-9_.-]", "_", description) + ".json")
    if not cache.exists():
        url = f"{VV}/{urllib.parse.quote(description, safe='')}/{transcript}?content-type=application/json"
        for attempt in range(5):
            try:
                with urllib.request.urlopen(url, timeout=180) as r:
                    cache.write_text(r.read().decode())
                break
            except (urllib.error.URLError, OSError):
                if attempt == 4:
                    raise
                time.sleep(15 * (attempt + 1))
        time.sleep(1)  # the public API asks for spaced requests
    return json.loads(cache.read_text())


def answer(resp):
    """Pick VariantValidator's answer out of its response.

    Parameters
    ----------
    resp : dict
        Raw JSON from :func:`variantvalidator`.

    Returns
    -------
    dict
        vv_hgvsc, vv_protein, mane_select, chrom, pos, ref, alt (empty if no GRCh38 locus),
        warnings, resubmit (the description VariantValidator says to use instead, if any).
    """
    out = {"vv_hgvsc": "", "vv_protein": "", "mane_select": "", "chrom": "", "pos": "", "ref": "", "alt": "",
           "warnings": "", "resubmit": "", "metadata": json.dumps(resp.get("metadata", {}))}
    warns = []
    for v in resp.values():
        if not isinstance(v, dict) or "validation_warnings" not in v:
            continue
        warns += [w for w in v["validation_warnings"] if not w.startswith("Lovd")]
        if v.get("hgvs_transcript_variant"):
            out["vv_hgvsc"] = v["hgvs_transcript_variant"]
            out["vv_protein"] = v["hgvs_predicted_protein_consequence"]["tlr"]
            out["mane_select"] = str(v.get("annotations", {}).get("mane_select", ""))
        locus = (v.get("primary_assembly_loci") or {}).get("grch38", {}).get("vcf")
        if locus:
            out.update(chrom=locus["chr"].replace("chr", ""), pos=locus["pos"], ref=locus["ref"], alt=locus["alt"])
    out["warnings"] = " | ".join(warns)
    m = re.search(r"re-submit (\S+)", out["warnings"])
    out["resubmit"] = m.group(1) if m else ""
    return out


def cdot_to_coordinates(variant):
    """Convert one variant's c. description to GRCh38 coordinates with VariantValidator.

    Parameters
    ----------
    variant : dict
        One row from :func:`variants`.

    Returns
    -------
    dict
        The variant plus ``submitted`` and VariantValidator's answer (see :func:`answer`).

    Notes
    -----
    If VariantValidator gives no GRCh38 locus but names a description to "re-submit" (the TERT
    promoter changes, which lie upstream of the transcript), that description is submitted instead.
    """
    # The description VariantValidator is asked about, e.g. "NM_004333.6:c.1799T>A".
    submitted = f"{variant['transcript']}:{variant['hgvsc']}"

    # Ask VariantValidator (cached on disk) and keep the fields we need: GRCh38 CHROM/POS/REF/ALT,
    # protein, MANE flag and warnings.
    res = answer(variantvalidator(submitted, variant["transcript"]))

    # TERT c.-124C>T and c.-146C>T lie upstream of the transcript, so VariantValidator gives no GRCh38
    # position. Its warning names the genomic description to use instead (e.g.
    # "NC_000005.10:g.1295113G>A"); submit that and take the position from the second answer.
    if not res["chrom"] and res["resubmit"]:
        again = answer(variantvalidator(res["resubmit"], variant["transcript"]))
        res.update({k: again[k] for k in ("chrom", "pos", "ref", "alt")})

    # One row for the results table: the sheet's variant, what was submitted, and the answer.
    return {**variant, "submitted": submitted, **res}


def add_checks(results, in_cache):
    """Add the check columns to the table of VariantValidator answers.

    Parameters
    ----------
    results : polars.DataFrame
        One row per variant, from :func:`cdot_to_coordinates`.
    in_cache : set of str
        ``transcript_id=NM_…`` strings present in the RS_2024_08 GFF.

    Returns
    -------
    polars.DataFrame
        ``results`` plus ``in_vep_cache_release``, ``has_grch38_locus`` and ``protein_match``
        (sheet ``Protein.Change`` against VariantValidator's protein; ``n/a`` where either is missing).
    """
    p_sheet = pl.col("sheet_protein").str.replace(r"^p\.\(?", "").str.replace(r"\)$", "")
    p_vv = pl.col("vv_protein").str.replace(r"^.*p\.\(?", "").str.replace(r"\)$", "")
    return results.with_columns(
        ("transcript_id=" + pl.col("transcript")).is_in(list(in_cache)).alias("in_vep_cache_release"),
        (pl.col("chrom") != "").alias("has_grch38_locus"),
        pl.when(p_sheet.is_in(["", "NA"]) | (p_vv == "")).then(pl.lit("n/a"))
        .otherwise((p_sheet == p_vv).cast(pl.Utf8)).alias("protein_match"))


def vcf_records(results):
    """Turn the answers into the eight VCF columns.

    Parameters
    ----------
    results : polars.DataFrame
        Output of :func:`add_checks`.

    Returns
    -------
    polars.DataFrame
        Columns ``#CHROM POS ID REF ALT QUAL FILTER INFO``, one row per variant with a GRCh38 locus.
    """
    return (results.filter(pl.col("has_grch38_locus"))
            .select(pl.col("chrom").alias("#CHROM"), pl.col("pos").alias("POS"), pl.lit(".").alias("ID"),
                    pl.col("ref").alias("REF"), pl.col("alt").alias("ALT"), pl.lit(".").alias("QUAL"),
                    pl.lit(".").alias("FILTER"),
                    pl.concat_str([pl.lit("SVIG=SVIG;SVIG_GENE="), pl.col("gene"),
                                   pl.lit(";SVIG_HGVSC="), pl.col("submitted"),
                                   pl.lit(";SVIG_HGVSP="), pl.col("vv_protein").str.split(":").list.last().replace("", "."),
                                   pl.lit(";SVIG_ROW="), pl.col("sheet_row")]).alias("INFO")))


def vcf_header(workbook, stamp, report, metadata):
    """Write the ``##`` meta-information lines.

    Parameters
    ----------
    workbook : str
        Source workbook (name and SHA-256 recorded).
    stamp : str
        Build stamp; its first 8 characters are the file date.
    report : str
        RS_2024_08 assembly report, for contig names and lengths.
    metadata : str
        VariantValidator version metadata (JSON).

    Returns
    -------
    list of str
        Header lines, without the ``#CHROM`` column line (that comes from the table).
    """
    contigs = [line.split("\t") for line in open(report)
               if not line.startswith("#") and "assembled-molecule" in line]
    sha = lambda f: hashlib.sha256(Path(f).read_bytes()).hexdigest()  # noqa: E731
    return ["##fileformat=VCFv4.2", f"##fileDate={stamp[:8]}", "##reference=GRCh38",
            f"##source=SVIG-UK canonical variants list; {Path(workbook).name} tab SVIG_CANONICAL_VARIANT_LIST (sha256 {sha(workbook)})",
            f"##source_curation={CURATION.name} (sha256 {sha(CURATION)})",
            f"##conversion=VariantValidator {metadata}",
            f"##transcripts=MANE Select RefSeq; versions checked against {RELEASE} (VEP 115 RefSeq cache)",
            *[f"##contig=<ID={c[0]},length={c[8]}>" for c in contigs],
            '##INFO=<ID=SVIG,Number=1,Type=String,Description="SVIG-UK canonical variant (value SVIG)">',
            '##INFO=<ID=SVIG_GENE,Number=1,Type=String,Description="Gene symbol">',
            '##INFO=<ID=SVIG_HGVSC,Number=1,Type=String,Description="Coding change on the MANE Select RefSeq transcript">',
            '##INFO=<ID=SVIG_HGVSP,Number=1,Type=String,Description="Protein change (VariantValidator)">',
            '##INFO=<ID=SVIG_ROW,Number=1,Type=String,Description="Row in the source sheet">']


def main(workbook, stamp, gff, report):
    """Build the VCF. See the module docstring.

    Parameters
    ----------
    workbook : str
        The source workbook (for its name and SHA-256 in the VCF header).
    stamp : str
        Output-name stamp, e.g. ``20261118_0937``.
    gff : str
        RS_2024_08 ``GCF_000001405.40_GRCh38.p14_genomic.gff.gz``.
    report : str
        RS_2024_08 assembly report (contig lengths for the header).
    """
    # 1. Inputs.
    #    todo: one dict per variant to convert (sheet rows, with the curation file's splits and corrections).
    todo = variants(read(HERE / f"svig_sheet_export_{stamp}.tsv"), read(CURATION))
    #    in_cache: every "transcript_id=NM_x.y" in the RefSeq release the VEP cache was built from, so we can
    #    check each sheet transcript version exists there.
    in_cache = set(subprocess.run(f"zgrep -oE 'transcript_id=NM_[0-9]+\\.[0-9]+' {gff} | sort -u",
                                  shell=True, check=True, capture_output=True, text=True).stdout.split())

    # 2. Convert every variant's c. description to GRCh38 coordinates with VariantValidator, and collect
    #    the answers as rows of a table.
    answers = []
    for v in todo:
        answers.append(cdot_to_coordinates(v))
    #    VariantValidator's version information is the same in every answer: keep it once for the VCF
    #    header and drop it from the rows.
    metadata = answers[0]["metadata"]
    rows = [{k: v for k, v in r.items() if k != "metadata"} for r in answers]
    #    Add the check columns (transcript in cache release, has GRCh38 locus, protein matches sheet) and
    #    save the full table for review.
    results = add_checks(pl.DataFrame(rows), in_cache)
    results.write_csv(HERE / f"svig_checks_{stamp}.tsv", separator="\t")

    # 3. Write the VCF: the "##" header lines first, then the eight VCF columns from the table
    #    (writing the table's column names gives the "#CHROM POS ID ..." line). Then sort, bgzip and index.
    vcf = HERE / f"svig_canonical_grch38_{stamp}.vcf"
    with open(vcf, "w") as fh:
        fh.write("\n".join(vcf_header(workbook, stamp, report, metadata)) + "\n")
        vcf_records(results).write_csv(fh, separator="\t")
    subprocess.run(["bcftools", "sort", "-Oz", "-o", f"{vcf}.gz", str(vcf)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", f"{vcf}.gz"], check=True)

    # 4. Print a one-line summary of the checks, then any variant that needs a look.
    print(results.select(pl.len().alias("variants"), pl.col("has_grch38_locus").sum().alias("with_locus"),
                         (~pl.col("in_vep_cache_release")).sum().alias("not_in_cache_release"),
                         (pl.col("mane_select") != "True").sum().alias("not_mane_flagged"),
                         (pl.col("protein_match") == "false").sum().alias("protein_mismatch")))
    needs_look = ~pl.col("has_grch38_locus") | (pl.col("protein_match") == "false") | (pl.col("mane_select") != "True")
    print(results.filter(needs_look).select("sheet_row", "submitted", "vv_protein", "sheet_protein", "warnings"))


if __name__ == "__main__":
    main(*sys.argv[1:5])
