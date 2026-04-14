"""
Script Name: plot_peptides_to_tx.py
Description: Plot peptides to the transcripts structures
Author: Lingyu Guan
Affiliation: Children's Hospital of Philadelphia (CHOP), Xing Lab
Email: guanl@chop.com
Date: 2026-04-14
"""

import os,argparse
import sys

def unquote(s):
    """
    Decode URL-encoded strings (GFF3 percent-encoded values).
    Replaces %XX with the corresponding byte value.
    """
    if not isinstance(s, str):
        return s
    result = []
    i = 0
    while i < len(s):
        if s[i] == '%' and i + 2 < len(s):
            try:
                hex_str = s[i+1:i+3]
                char = chr(int(hex_str, 16))
                result.append(char)
                i += 3
            except (ValueError, OverflowError):
                result.append(s[i])
                i += 1
        else:
            result.append(s[i])
            i += 1
    return ''.join(result)


GENE_FEATURES = {
    "gene",
    "pseudogene",
}

TRANSCRIPT_FEATURES = {
    "transcript",
    "mRNA",
    "ncRNA",
    "lnc_RNA",
    "miRNA",
    "snRNA",
    "snoRNA",
    "rRNA",
    "tRNA",
    "pseudogenic_transcript",
    "primary_transcript",
}

FEATURE_MAP = {
    "mRNA": "transcript",
    "transcript": "transcript",
    "five_prime_UTR": "UTR",
    "three_prime_UTR": "UTR",
    "CDS": "CDS",
    "exon": "exon",
}


def parse_attributes(attr_str):
    """
    Parse GFF3 attributes into a dict: key -> list[str]
    Example:
        ID=tx1;Parent=gene1;Name=ABC
    """
    attrs = {}
    attr_str = attr_str.strip()
    if not attr_str or attr_str == ".":
        return attrs

    for field in attr_str.split(";"):
        field = field.strip()
        if not field:
            continue
        if "=" in field:
            key, value = field.split("=", 1)
            key = key.strip()
            values = [unquote(v.strip()) for v in value.split(",") if v.strip()]
            attrs[key] = values
        else:
            # Rare malformed case; keep the raw field
            attrs[field] = []
    return attrs


def get_first(attrs, key, default=None):
    vals = attrs.get(key)
    if vals:
        return vals[0]
    return default


def format_gtf_attributes(attr_dict):
    """
    Format attributes as GTF:
        gene_id "GENE1"; transcript_id "TX1"; gene_name "ABC";
    """
    ordered_keys = [
        "gene_id",
        "transcript_id",
        "gene_name",
        "transcript_name",
        "exon_number",
        "original_id",
    ]

    parts = []
    used = set()

    for key in ordered_keys:
        value = attr_dict.get(key)
        if value is not None and value != "":
            value = str(value).replace('"', '\\"')
            parts.append(f'{key} "{value}";')
            used.add(key)

    for key in sorted(attr_dict):
        if key in used:
            continue
        value = attr_dict[key]
        if value is not None and value != "":
            value = str(value).replace('"', '\\"')
            parts.append(f'{key} "{value}";')

    return " ".join(parts)


def normalize_feature(feature):
    return FEATURE_MAP.get(feature, feature)


def first_pass_collect_ids(gff3_path):
    """
    First pass:
    - collect gene IDs and names
    - collect transcript IDs, parent gene IDs, and names
    """
    gene_info = {}        # gene_id -> {"name": ...}
    transcript_info = {}  # tx_id -> {"gene_id": ..., "name": ..., "feature": ...}

    with open(gff3_path, "r", encoding="utf-8") as fh:
        for line_num, line in enumerate(fh, start=1):
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue

            cols = line.split("\t")
            if len(cols) != 9:
                print(
                    f"Warning: skipping malformed line {line_num} (expected 9 columns).",
                    file=sys.stderr,
                )
                continue

            seqid, source, feature, start, end, score, strand, phase, attributes = cols
            attrs = parse_attributes(attributes)

            if feature in GENE_FEATURES:
                gene_id = get_first(attrs, "ID") or get_first(attrs, "gene_id") or get_first(attrs, "Name")
                if gene_id is None:
                    print(
                        f"Warning: gene feature without ID at line {line_num}; skipped.",
                        file=sys.stderr,
                    )
                    continue
                gene_name = get_first(attrs, "Name") or get_first(attrs, "gene_name")
                gene_info[gene_id] = {"name": gene_name}

            elif feature in TRANSCRIPT_FEATURES:
                tx_id = get_first(attrs, "ID") or get_first(attrs, "transcript_id") or get_first(attrs, "Name")
                parent_gene = get_first(attrs, "Parent") or get_first(attrs, "gene_id")
                if tx_id is None:
                    print(
                        f"Warning: transcript feature without ID at line {line_num}; skipped.",
                        file=sys.stderr,
                    )
                    continue
                tx_name = get_first(attrs, "Name") or get_first(attrs, "transcript_name")
                transcript_info[tx_id] = {
                    "gene_id": parent_gene,
                    "name": tx_name,
                    "feature": feature,
                }

    return gene_info, transcript_info


def convert_gff3_to_gtf(gff3_path, gtf_path):
    gene_info, transcript_info = first_pass_collect_ids(gff3_path)

    kept_feature_count = 0
    skipped_feature_count = 0

    with open(gff3_path, "r", encoding="utf-8") as fin, open(gtf_path, "w", encoding="utf-8") as fout:
        for line_num, line in enumerate(fin, start=1):
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue

            cols = line.split("\t")
            if len(cols) != 9:
                skipped_feature_count += 1
                continue

            seqid, source, feature, start, end, score, strand, phase, attributes = cols
            attrs = parse_attributes(attributes)
            out_feature = normalize_feature(feature)

            # Gene features
            if feature in GENE_FEATURES:
                gene_id = get_first(attrs, "ID") or get_first(attrs, "gene_id") or get_first(attrs, "Name")
                if gene_id is None:
                    skipped_feature_count += 1
                    continue

                out_attrs = {
                    "gene_id": gene_id,
                    "gene_name": gene_info.get(gene_id, {}).get("name"),
                    "original_id": get_first(attrs, "ID"),
                }

                fout.write(
                    "\t".join([
                        seqid, source, "gene", start, end, score, strand, phase,
                        format_gtf_attributes(out_attrs)
                    ]) + "\n"
                )
                kept_feature_count += 1
                continue

            # Transcript features
            if feature in TRANSCRIPT_FEATURES:
                tx_id = get_first(attrs, "ID") or get_first(attrs, "transcript_id") or get_first(attrs, "Name")
                gene_id = (
                    transcript_info.get(tx_id, {}).get("gene_id")
                    or get_first(attrs, "Parent")
                    or get_first(attrs, "gene_id")
                )

                if tx_id is None or gene_id is None:
                    skipped_feature_count += 1
                    print(
                        f"Warning: transcript feature missing transcript ID or gene parent at line {line_num}; skipped.",
                        file=sys.stderr,
                    )
                    continue

                out_attrs = {
                    "gene_id": gene_id,
                    "transcript_id": tx_id,
                    "gene_name": gene_info.get(gene_id, {}).get("name"),
                    "transcript_name": transcript_info.get(tx_id, {}).get("name"),
                    "original_id": get_first(attrs, "ID"),
                }

                fout.write(
                    "\t".join([
                        seqid, source, "transcript", start, end, score, strand, phase,
                        format_gtf_attributes(out_attrs)
                    ]) + "\n"
                )
                kept_feature_count += 1
                continue

            # Child features such as exon/CDS/UTR
            parent_ids = attrs.get("Parent", [])

            if not parent_ids:
                skipped_feature_count += 1
                continue

            # Write one line per transcript parent
            wrote_any = False
            for parent_id in parent_ids:
                tx = transcript_info.get(parent_id)
                if tx is None:
                    # Skip children whose parent is not a transcript
                    continue

                gene_id = tx.get("gene_id")
                if gene_id is None:
                    continue

                out_attrs = {
                    "gene_id": gene_id,
                    "transcript_id": parent_id,
                    "gene_name": gene_info.get(gene_id, {}).get("name"),
                    "transcript_name": tx.get("name"),
                    "original_id": get_first(attrs, "ID"),
                }

                exon_number = get_first(attrs, "exon_number")
                if exon_number is not None:
                    out_attrs["exon_number"] = exon_number

                fout.write(
                    "\t".join([
                        seqid, source, out_feature, start, end, score, strand, phase,
                        format_gtf_attributes(out_attrs)
                    ]) + "\n"
                )
                kept_feature_count += 1
                wrote_any = True

            if not wrote_any:
                skipped_feature_count += 1

    print(f"Done. Wrote {kept_feature_count} GTF records to: {gtf_path}", file=sys.stderr)
    print(f"Skipped {skipped_feature_count} records.", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description='Convert a GFF3 file to a GTF file.')
    parser.add_argument('-i', '--input_gff3', help='Input GFF3 file. Required', type=str, required=True)
    parser.add_argument('-o', '--output_gtf', help='Output GTF file. Required', type=str, required=True)
    args = parser.parse_args()
    input_gff3 = args.input_gff3
    output_gtf = args.output_gtf
    convert_gff3_to_gtf(input_gff3, output_gtf)


if __name__ == "__main__":
    main()

