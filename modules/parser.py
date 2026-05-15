"""Variant processing and annotation utilities.

Functions for handling HGVS variants and processing Variant Effect
Predictor (VEP) outputs. Supports extracting variants, cleaning VEP
result files, and annotating variant data for downstream analysis.

Functions
---------
csv_to_variants
    Extract HGVS variants (e.g. NM_XXXX:c.X_X) from an input CSV file
    and return them as a list of variant strings.

csv_to_uv_links
    Extract UV form filepaths from an input CSV, returning a dataframe
    keyed by transcript + c. nomenclature (in the same canonical form
    csv_to_variants produces) so the downstream merge aligns row-for-row.

vep_parser
    Clean a VEP output TSV file by removing metadata lines (those
    starting with ``##``). Modifies the file in place.

csv_annotation
    Parse a cleaned VEP TSV file and annotate a dataframe with REVEL,
    AlphaMissense, BayesDel, SpliceAI, etc.

splice_ai_parser
    Expand SpliceAI predictions from VEP output into separate columns.

Notes
-----
- Designed to integrate with the HGVS → VCF → VEP pipeline.
- In-silico classifiers (REVEL, AlphaMissense, BayesDel) live in
  ``modules/insilico_classifiers.py`` and are applied here via
  ``.apply()``.
- Final output layout (CSV / diagnostics CSV / xlsx) is handled by
  ``modules/output_writer.py``, not in this file.

Dependencies
------------
- pandas
"""

import re
import logging
import pandas as pd

from modules.insilico_classifiers import (
    revel_classification,
    am_classification,
    bayesdel_classification,
)


logging.basicConfig(
    level=logging.DEBUG,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()
    ]
)


# Single source of truth for converting "c.965C_T" -> "c.965C>T" while
# leaving delins/del/dup/ins position ranges (e.g. "c.5213_5214delinsAA")
# untouched. Used by BOTH csv_to_variants and csv_to_uv_links so that the
# variant keys they produce match.
_NUCLEOTIDE_UNDERSCORE_RE = re.compile(r"([ACGTacgt])_([ACGTacgt])$")


def normalise_c_nomenclature(change):
    """Convert "c.965C_T" notation to canonical HGVS "c.965C>T".

    Preserves underscores that act as position separators in
    delins/del/dup/ins variants like "c.5213_5214delinsAA". The
    substitution is anchored to the END of the string and only fires
    between two nucleotide letters, so position-range underscores in the
    middle of the string are never touched.

    Args:
        change: The c. nomenclature string to normalise. ``None`` is
            returned unchanged.

    Returns:
        The normalised string, or the original input if it was ``None``.
    """
    if change is None:
        return change
    return _NUCLEOTIDE_UNDERSCORE_RE.sub(r"\1>\2", str(change))


def csv_to_variants(file_path):
    """Extract transcript HGVS variants from a CSV/TSV file.

    The file must contain column headers containing "transcript" and
    "c. nomenclature". Variants are returned in ``transcript:change``
    format, with c. nomenclature normalised via
    :func:`normalise_c_nomenclature`.

    Args:
        file_path: Path to the input CSV or TSV. The separator is
            auto-detected.

    Returns:
        list[str]: HGVS variant strings in ``transcript:change`` format.

    Raises:
        Exception: Re-raises any error encountered while reading or
            parsing the file, after logging it.
    """
    variants = []
    try:
        logging.info(f"Starting processing file: {file_path}")
        csv_file = pd.read_csv(file_path, sep=None, engine="python")

        values = csv_file.loc[:,
            csv_file.columns.str.contains("transcript") |
            (csv_file.columns == "c. nomenclature")
        ]

        transcript_col = values.columns[values.columns.str.contains("transcript")][0]
        c_col = values.columns[values.columns.str.contains("c. nomenclature")][0]

        logging.info(f"Using transcript column: {transcript_col}")
        logging.info(f"Using HGVS c. nomenclature column: {c_col}")

        for _, row in values.iterrows():
            transcript = str(row.loc[transcript_col]).strip()
            change = str(row.loc[c_col]).strip()
            hgvs_fixed = normalise_c_nomenclature(change)
            variants.append(transcript + ":" + hgvs_fixed)

    except Exception as e:
        logging.error(f"Error reading variants file: {e}")
        raise

    logging.info(f"Number of variants found: {len(variants)}")
    return variants


def csv_to_uv_links(file_path):
    """Extract UV form filepaths from the input CSV.

    The returned variant_key uses the same canonical conversion as
    :func:`csv_to_variants`, so that the downstream merge in
    ``variant_annotation.py`` matches every row — including delins
    variants whose c. nomenclature contains underscores as position
    separators. Duplicates on ``variant_key`` are removed so duplicate
    input rows cannot inflate the merged output.

    Args:
        file_path: Path to the input CSV. The separator is auto-detected.

    Returns:
        pandas.DataFrame | None: A dataframe with columns
        ``["variant_key", "uv_link"]``, deduplicated on ``variant_key``.
        Returns ``None`` if the file cannot be read, or if the UV link
        column or transcript / c. nomenclature columns are missing.
    """
    try:
        df = pd.read_csv(file_path, sep=None, engine="python")
    except Exception as e:
        logging.error(f"Could not read input CSV for UV link extraction: {e}")
        return None

    transcript_col = next((c for c in df.columns if "transcript" in c.lower()), None)
    c_col = next((c for c in df.columns if "c. nomenclature" in c.lower()), None)
    uv_col = next((c for c in df.columns if "uv" in c.lower() and "link" in c.lower()), None)

    if uv_col is None:
        logging.info("No UV link column found in input CSV — skipping UV mapping")
        return None

    if transcript_col is None or c_col is None:
        logging.warning("Could not locate transcript / c. nomenclature columns for UV link mapping")
        return None

    logging.info(f"Building UV link mapping from column: {uv_col}")

    df["variant_key"] = (
        df[transcript_col].astype(str).str.strip()
        + ":"
        + df[c_col].astype(str).str.strip().apply(normalise_c_nomenclature)
    )

    out = df[["variant_key", uv_col]].rename(columns={uv_col: "uv_link"})
    # Deduplicate so duplicate input rows do not multiply downstream rows.
    out = out.drop_duplicates(subset=["variant_key"], keep="first")
    return out


def read_variants(file_path):
    """Read a plain-text file of HGVS variants, one per line.

    Args:
        file_path: Path to a text file with one HGVS variant per line.
            Blank lines are skipped.

    Returns:
        list[str]: The non-empty, stripped lines from the file.
    """
    with open(file_path, "r") as f:
        variants = [line.strip() for line in f if line.strip()]
    return variants


def vep_parser(vep_file_path):
    """Remove metadata rows starting with "##" from a VEP output file.

    The file is rewritten in place. If no non-metadata lines remain,
    a ValueError is raised and the file is left untouched.

    Args:
        vep_file_path: Path to the VEP output TSV.

    Returns:
        str: The same path that was passed in, for convenient chaining.

    Raises:
        ValueError: If the file contains no lines after stripping
            metadata rows.
        Exception: Re-raises any other error encountered while reading
            or writing the file, after logging it.
    """
    logging.info(f"vep file path: {vep_file_path}")
    output_file = vep_file_path.split("/")[-1]
    lines = []

    try:
        with open(vep_file_path, "r") as vep_file:
            for line in vep_file:
                if not line.startswith("##"):
                    lines.append(line)

        if not lines:
            raise ValueError(f"No valid lines found in {vep_file_path} after removing metadata.")

        with open(vep_file_path, "w") as f:
            f.writelines(lines)

        logging.info(f"Cleaned VEP file with only headers saved to {output_file}")
        return vep_file_path

    except Exception as e:
        logging.error(f"Error processing file {vep_file_path}: {e}")
        raise


def csv_annotation(vep_output_path, vv_df, plugins, output):
    """Annotate variant data with scores extracted from VEP output.

    Reads the VEP TSV at ``vep_output_path`` (cleaning metadata lines
    first via :func:`vep_parser`), applies in-silico classifications
    for the requested plugins, merges the resulting columns onto
    ``vv_df`` by stripped HGVSc, flags transcript-version drift between
    the input and what VEP used, and writes the result to ``output``.

    The final user-facing layout (column order, diagnostics split,
    .xlsx formatting) is applied later by
    ``modules.output_writer.write_outputs``.

    Args:
        vep_output_path: Path to the VEP output TSV. The file is
            modified in place by :func:`vep_parser` to strip metadata.
        vv_df: DataFrame of VariantValidator results, must contain a
            ``transcript`` column. Mutated: this function adds and then
            removes helper columns and merges VEP columns onto it.
        plugins: Iterable of VEP plugin names to apply. Recognised
            values: ``"revel"``, ``"alphamissense"``, ``"bayesdel"``,
            ``"spliceai"``, ``"maxentscan"``, ``"dbsc_snv"``. Unknown
            values are ignored.
        output: Path to write the annotated CSV.

    Returns:
        None. Errors are logged rather than raised, so the caller
        should check that ``output`` was actually written.
    """
    logging.info(f"Loading VEP output from {vep_output_path}")

    try:
        vep_file_path = vep_parser(vep_output_path)
        df_vep = pd.read_csv(vep_file_path, sep="\t")
        logging.info(f"VEP output loaded. Shape: {df_vep.shape}")

        vv_df["transcript_original"] = vv_df["transcript"].str.replace(r"\.\d+:", ":", regex=True)
        df_vep["HGVSc_stripped"] = df_vep["HGVSc"].str.replace(r"\.\d+:", ":", regex=True)
        df_vep = df_vep.drop_duplicates(subset="HGVSc_stripped")

        if "spliceai" in plugins and "SpliceAI_pred" in df_vep.columns:
            df_vep = splice_ai_parser(df_vep)

        # Apply in-silico score classifications
        if "revel" in plugins and "REVEL" in df_vep.columns:
            df_vep["REVEL_prediction"] = df_vep["REVEL"].apply(revel_classification)

        if "alphamissense" in plugins and "am_pathogenicity" in df_vep.columns:
            df_vep["AlphaMissense"] = df_vep["am_pathogenicity"]
            df_vep["AlphaMissense_prediction"] = df_vep["AlphaMissense"].apply(am_classification)

        if "bayesdel" in plugins and "BayesDel" in df_vep.columns:
            df_vep["BayesDel_prediction"] = df_vep["BayesDel"].apply(bayesdel_classification)

        # Build the list of columns to bring across in the merge.
        cols_to_merge = ["HGVSc_stripped"]

        if "revel" in plugins:
            if "REVEL" in df_vep.columns:
                cols_to_merge += ["REVEL", "REVEL_prediction"]
            else:
                logging.warning("REVEL column not found")

        if "alphamissense" in plugins:
            if "AlphaMissense" in df_vep.columns:
                cols_to_merge += ["AlphaMissense", "AlphaMissense_prediction"]
            else:
                logging.warning("alphamissense column not found")

        if "bayesdel" in plugins:
            if "BayesDel" in df_vep.columns:
                cols_to_merge += ["BayesDel", "BayesDel_prediction"]
            else:
                logging.warning("BayesDel column not found")

        if "spliceai" in plugins:
            splice_cols = [
                "Splice_AI_DS_acceptor_gain", "Splice_AI_DS_acceptor_loss",
                "Splice_AI_DS_donor_gain", "Splice_AI_DS_donor_loss",
                "Splice_AI_DP_acceptor_gain", "Splice_AI_DP_acceptor_loss",
                "Splice_AI_DP_donor_gain", "Splice_AI_DP_donor_loss",
            ]
            if set(splice_cols).issubset(df_vep.columns):
                cols_to_merge += splice_cols
            else:
                logging.warning("SpliceAI column not found")

        if "maxentscan" in plugins:
            if {"MaxEntScan_alt", "MaxEntScan_ref"}.issubset(df_vep.columns):
                cols_to_merge += ["MaxEntScan_alt", "MaxEntScan_ref"]
            else:
                logging.warning("MaxEntScan column not found")

        if "dbsc_snv" in plugins:
            if {"ada_score", "rf_score"}.issubset(df_vep.columns):
                cols_to_merge += ["ada_score", "rf_score"]
            else:
                logging.warning("dbsc_snv column not found")

        # Merge VEP annotations onto the variant dataframe.
        cols_to_merge = cols_to_merge + ["HGVSc"]
        vv_df = vv_df.merge(
            df_vep[cols_to_merge],
            left_on="transcript_original",
            right_on="HGVSc_stripped",
            how="left"
        )
        vv_df = vv_df.rename(columns={
            "transcript": "transcript_input",
            "HGVSc": "transcript_used_by_vep"
        })

        def _classify_transcript(row):
            """Categorise whether VEP used the input transcript verbatim.

            Returns one of: ``"no_match"`` (VEP returned no row),
            ``"identical"`` (input == used), ``"version_changed"``
            (same accession, different version), or
            ``"transcript_changed"`` (different accession entirely).
            """
            if pd.isna(row["transcript_used_by_vep"]):
                return "no_match"
            if row["transcript_input"] == row["transcript_used_by_vep"]:
                return "identical"
            in_acc = row["transcript_input"].split(".")[0]
            vep_acc = row["transcript_used_by_vep"].split(".")[0]
            if in_acc == vep_acc:
                return "version_changed"
            return "transcript_changed"

        vv_df["transcript_match_status"] = vv_df.apply(_classify_transcript, axis=1)

        vv_df = vv_df.drop(columns=["transcript_original", "HGVSc_stripped"])
        logging.info("Annotation merge complete")

    except Exception as e:
        logging.error(f"Failed to process VEP output: {e}")
        return

    try:
        vv_df.to_csv(output, index=False)
        logging.info(f"Working annotated CSV saved to {output} (final layout applied later)")
    except Exception as e:
        logging.error(f"Failed to save working CSV: {e}")


def splice_ai_parser(vep_df):
    """Expand SpliceAI predictions into separate columns.

    Splits the pipe-delimited ``SpliceAI_pred`` column into the
    individual delta-score (DS) and delta-position (DP) columns for
    acceptor/donor gain and loss. The input dataframe is mutated in
    place and also returned.

    Args:
        vep_df: VEP output dataframe. If the ``SpliceAI_pred`` column
            is absent, the dataframe is returned unchanged.

    Returns:
        pandas.DataFrame: The same dataframe, with the expanded columns
        added when ``SpliceAI_pred`` was present.
    """
    cols = [
        "SYMBOL",
        "Splice_AI_DS_acceptor_gain", "Splice_AI_DS_acceptor_loss",
        "Splice_AI_DS_donor_gain", "Splice_AI_DS_donor_loss",
        "Splice_AI_DP_acceptor_gain", "Splice_AI_DP_acceptor_loss",
        "Splice_AI_DP_donor_gain", "Splice_AI_DP_donor_loss",
    ]
    if "SpliceAI_pred" in vep_df.columns:
        try:
            logging.info("Splitting SpliceAI_pred into separate columns")
            vep_df[cols] = vep_df["SpliceAI_pred"].str.split(r"\|", expand=True)
        except Exception as e:
            logging.warning(f"SpliceAI_pred column could not be split: {e}")
    return vep_df