#!/usr/bin/env python3
"""Transcript annotation pipeline.

Converts CSV input → transcript HGVS → genomic HGVS (via VariantValidator)
→ VCF → VEP annotation (REVEL, AlphaMissense, BayesDel, SpliceAI, etc.),
with optional UV form data extraction (ACMG classification and codes).

Produces three annotated outputs:
    * main CSV (clean, user-facing)
    * diagnostics CSV (status flags, anchor row, transcript drift)
    * Excel (.xlsx) with red highlighting on 'pathogenic' predictions
"""
import logging
import argparse
import shutil

import pandas as pd

from modules.parser import (
    csv_to_variants, csv_annotation, csv_to_uv_links, read_variants,
    normalise_c_nomenclature,
)
from modules.transcript_to_genomic import hgvs_vv, genomic_to_vcf
from modules.vep_wrapper import vep_wrapper
from modules.uv_form_parser import add_uv_data
from modules.output_writer import write_outputs


# Hint shown to operators when VariantValidator returns no successful
# annotations; lets them quickly probe the service from the command line.
_VV_HEALTHCHECK_HINT = (
    "curl -m 10 -w 'HTTP %{http_code}\\n' "
    "'https://rest.variantvalidator.org/VariantValidator/variantvalidator/"
    "grch38/NM_001009944.2:c.965C%3ET/refseq_select"
    "?content-type=application%2Fjson'"
)


logging.basicConfig(
    level=logging.DEBUG,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()
    ]
)


def _safe_merge_uv_links(annotated, uv_links):
    """Merge UV form links onto the annotated dataframe by transcript:c key.

    To ensure the row count of ``annotated`` is preserved by the merge,
    raises RuntimeError if it changes. Logs the number of matched and
    unmatched variants, listing up to ten unmatched keys for inspection.

    Args:
        annotated: DataFrame with a ``transcript_input`` column used as
            the merge key.
        uv_links: DataFrame with a ``variant_key`` column and a
            ``uv_link`` column. Must be deduplicated on ``variant_key``.

    Returns:
        DataFrame with the original columns plus ``uv_link``. Same row
        count as ``annotated``.

    Raises:
        RuntimeError: if the merge changes the row count (indicating
            duplicate keys on the right side).
    """
    if uv_links is None or uv_links.empty:
        annotated["uv_link"] = ""
        return annotated

    n_in = len(annotated)
    annotated = annotated.copy()
    annotated["variant_key"] = annotated["transcript_input"].astype(str)

    merged = annotated.merge(uv_links, on="variant_key", how="left")
    n_out = len(merged)

    if n_out != n_in:
        logging.error(
            f"UV link merge changed row count from {n_in} to {n_out} — "
            "this should never happen with a deduplicated right side. "
            "Investigate before trusting the output."
        )
        raise RuntimeError(
            f"UV link merge inflated/shrank rows ({n_in} -> {n_out})"
        )

    matched = merged["uv_link"].notna().sum()
    unmatched = n_out - matched
    logging.info(
        f"UV link merge: {matched}/{n_out} variants matched a UV form. "
        f"{unmatched} unmatched."
    )
    if unmatched > 0:
        unmatched_keys = merged.loc[merged["uv_link"].isna(), "variant_key"].tolist()
        logging.warning(
            "Unmatched variants (no UV link found): "
            + ", ".join(unmatched_keys[:10])
            + (f" ... ({len(unmatched_keys) - 10} more)" if len(unmatched_keys) > 10 else "")
        )

    return merged.drop(columns=["variant_key"])


def _safe_merge_c_p_nomenclature(final_df, input_file):
    """Re-attach c. and p. nomenclature from the original input CSV.

    Builds the merge key using ``normalise_c_nomenclature`` so the same
    canonical form is used on both sides of the join. To ensure the row
    count of ``final_df`` is preserved by the merge, raises RuntimeError
    if it changes.

    Args:
        final_df: DataFrame with a ``transcript_input`` column used as
            the merge key.
        input_file: Path to the original input CSV containing a
            transcript column and a "c. nomenclature" column (and
            optionally a "p. nomenclature" column).

    Returns:
        DataFrame with ``c_nomenclature`` (and ``p_nomenclature`` if
        available) appended. Same row count as ``final_df``. If the
        input CSV is missing the required columns, returns ``final_df``
        unchanged with a warning logged.

    Raises:
        RuntimeError: if the merge changes the row count.
    """
    src = pd.read_csv(input_file, sep=None, engine="python")
    c_col = next((c for c in src.columns if "c. nomenclature" in c.lower()), None)
    p_col = next((c for c in src.columns if "p. nomenclature" in c.lower()), None)
    t_col = next((c for c in src.columns if "transcript" in c.lower()), None)

    if not (c_col and t_col):
        logging.warning("Input CSV is missing transcript or c. nomenclature column")
        return final_df

    src = src.copy()
    src["variant_key"] = (
        src[t_col].astype(str).str.strip()
        + ":"
        + src[c_col].astype(str).str.strip().apply(normalise_c_nomenclature)
    )

    keep_cols = ["variant_key", c_col]
    rename = {c_col: "c_nomenclature"}
    if p_col:
        keep_cols.append(p_col)
        rename[p_col] = "p_nomenclature"

    src_keep = src[keep_cols].rename(columns=rename)
    src_keep = src_keep.drop_duplicates(subset=["variant_key"], keep="first")

    n_in = len(final_df)
    final_df = final_df.copy()
    final_df["variant_key"] = final_df["transcript_input"].astype(str)
    merged = final_df.merge(src_keep, on="variant_key", how="left")

    if len(merged) != n_in:
        logging.error(
            f"c./p. nomenclature merge changed row count from {n_in} to {len(merged)}"
        )
        raise RuntimeError(
            f"c./p. nomenclature merge inflated/shrank rows ({n_in} -> {len(merged)})"
        )

    return merged.drop(columns=["variant_key"])


def run_vep_pipeline(
    input_file,
    output_file_path,
    unannotated_file_path,
    plugins=None,
    no_parser=False,
    keep_tmp=False,
    uv_base="/mnt/L/Genetics Ops",
    skip_uv=False,
    gene_info=False,
    no_xlsx=False,
):
    """Run the full annotation pipeline end-to-end.

    Orchestrates the steps: extract transcript HGVS → resolve genomic
    coordinates via VariantValidator → write VCF → run VEP → merge
    annotations → (optionally) attach UV form data → write final outputs.

    Args:
        input_file: Path to the input CSV (or plain HGVS list if
            ``no_parser`` is True).
        output_file_path: Path for the main annotated CSV. The .xlsx
            and _summary.csv files are written alongside.
        unannotated_file_path: Path for the CSV listing variants that
            failed annotation.
        plugins: List of VEP plugin names to enable (e.g. ``["revel",
            "alphamissense"]``). Defaults to ``None`` (no plugins).
        no_parser: If True, treat ``input_file`` as a plain HGVS list
            rather than a CSV. UV form extraction is skipped in this
            mode. Defaults to False.
        keep_tmp: If True, retain the temporary working directory after
            the run; otherwise it is deleted. Defaults to False.
        uv_base: Filesystem mount point for the share containing UV
            forms. Defaults to ``"/mnt/L/Genetics Ops"``.
        skip_uv: If True, skip UV form ACMG data extraction even when a
            UV link column is present in the input. Defaults to False.
        gene_info: If True, include gene_symbol, genomic_location,
            chrom, pos, ref, alt as the first columns of the main
            output. Defaults to False.
        no_xlsx: If True, skip writing the formatted .xlsx file.
            Defaults to False.

    Returns:
        Path to the main annotated CSV on success, or ``None`` if
        VariantValidator returned no successful annotations.
    """
    # Coerce default mutable args.
    if plugins is None:
        plugins = []

    # Step 0: extract transcript-level HGVS
    if no_parser:
        transcript_list = read_variants(input_file)
    else:
        transcript_list = csv_to_variants(input_file)
        logging.info("Transcript-level HGVS extracted")

    # Step 1: VariantValidator -> genomic coordinates
    vv_hgvs_df_output = hgvs_vv(transcript_list)
    logging.info("VariantValidator results loaded into dataframe")

    # Fail fast if VV returned nothing useful (e.g. service outage)
    if vv_hgvs_df_output is None or vv_hgvs_df_output.empty:
        logging.error(
            f"VariantValidator returned no successful annotations for any of "
            f"the {len(transcript_list)} input variants. This usually means "
            f"VariantValidator is experiencing an outage. Test with: "
            f"{_VV_HEALTHCHECK_HINT}"
        )
        return None

    # Step 2: write VCF
    vcf_file = genomic_to_vcf(vv_hgvs_df_output)
    logging.info(f"VCF written to {vcf_file}")

    # Step 3: run VEP
    vep_file_path = vep_wrapper(vcf_file, plugins, unannotated_file_path)
    logging.info(f"VEP run complete for {vcf_file}")

    # Step 4: merge VEP annotations onto the variant dataframe
    csv_annotation(vep_file_path, vv_hgvs_df_output, plugins, output_file_path)

    # Step 5 (optional): append UV form data
    if not skip_uv and not no_parser:
        try:
            uv_links = csv_to_uv_links(input_file)
        except Exception as e:
            logging.error(f"Failed to read UV link mapping from input CSV: {e}")
            uv_links = None

        if uv_links is not None:
            logging.info("Merging UV form data into annotated output")

            try:
                annotated = pd.read_csv(output_file_path)

                # Row count must be preserved here — _safe_merge_uv_links
                # enforces this so per-row UV form data downstream stays
                # aligned with the variant it was looked up from.
                annotated = _safe_merge_uv_links(annotated, uv_links)

                # add_uv_data builds rows positionally from df.iterrows();
                # because the row count is locked above, each parsed UV
                # form aligns with the variant in the same row index.
                annotated = add_uv_data(annotated, uv_base_linux=uv_base)

                annotated.to_csv(output_file_path, index=False)
                logging.info(f"UV form data merged into {output_file_path}")
            except Exception as e:
                logging.error(f"UV form extraction failed: {e}")
        else:
            logging.info("No UV link column found — skipping UV form extraction")
    elif skip_uv:
        logging.info("UV form extraction skipped by user (--skip_uv)")
    elif no_parser:
        logging.info("UV form extraction skipped (input was a plain HGVS list)")

    # Step 6: re-format the working CSV into the final outputs
    try:
        final_df = pd.read_csv(output_file_path)

        # Pull c. and p. nomenclature back from the input CSV.
        if not no_parser:
            try:
                final_df = _safe_merge_c_p_nomenclature(final_df, input_file)
            except Exception as e:
                logging.warning(f"Could not re-attach c./p. nomenclature: {e}")

        write_outputs(
            final_df,
            output_csv_path=output_file_path,
            include_gene_info=gene_info,
            write_xlsx=not no_xlsx,
        )
    except Exception as e:
        logging.error(f"Failed to write final outputs: {e}")

    # Cleanup
    if not keep_tmp:
        shutil.rmtree("tmp_dir", ignore_errors=True)

    return output_file_path


def main():
    """Parse command-line arguments and invoke the pipeline."""
    parser = argparse.ArgumentParser(prog="variant_annotation.py")

    parser.add_argument("-i", "--input", type=str, required=True,
                        help="Input CSV or list of HGVS variants")
    parser.add_argument("-n", "--no_parser", action="store_true",
                        help="Skip CSV parser if HGVS variants already provided")
    parser.add_argument("-p", "--plugins", nargs="+", type=str, default=[],
                        help="VEP plugins (revel, bayesdel, spliceai, maxentscan, dbsc_snv, alphamissense)")
    parser.add_argument("-o", "--output", type=str, required=True,
                        help="Output annotated CSV file (xlsx and _summary.csv written alongside)")
    parser.add_argument("-u", "--unannotated_file", type=str, required=True,
                        help="Output unannotated CSV file")
    parser.add_argument("-k", "--keep_tmp", action="store_true",
                        help="Keep temporary directory")
    parser.add_argument("--uv_base", type=str, default="/mnt/L/Genetics Ops",
                        help="Linux mount point for the O: drive containing UV forms "
                             "(default: '/mnt/L/Genetics Ops')")
    parser.add_argument("--skip_uv", action="store_true",
                        help="Skip UV form ACMG data extraction (in-silico annotation only)")
    parser.add_argument("--gene_info", action="store_true",
                        help="Include gene_symbol, genomic_location, chrom, pos, ref, alt "
                             "as the first columns in the main output (off by default)")
    parser.add_argument("--no_xlsx", action="store_true",
                        help="Skip writing the formatted .xlsx file")

    args = parser.parse_args()

    run_vep_pipeline(
        input_file=args.input,
        output_file_path=args.output,
        unannotated_file_path=args.unannotated_file,
        plugins=args.plugins,
        no_parser=args.no_parser,
        keep_tmp=args.keep_tmp,
        uv_base=args.uv_base,
        skip_uv=args.skip_uv,
        gene_info=args.gene_info,
        no_xlsx=args.no_xlsx,
    )


if __name__ == "__main__":
    main()