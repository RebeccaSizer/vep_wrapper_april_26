"""HGVS transcript-to-genomic conversion and VCF generation.

Converts HGVS variants from transcript-level notation (e.g.
``NM_XXXX:c.X>X``) to genomic coordinates using the VariantValidator
REST API, and formats the results into Variant Call Format (VCF) for
downstream tools.

The workflow consists of two main steps:

1. :func:`hgvs_vv`
    Queries the VariantValidator API to normalise HGVS variants and
    retrieve genomic coordinates (chromosome, position, reference and
    alternate alleles).

2. :func:`genomic_to_vcf`
    Converts the resulting dataframe of genomic variants into a sorted,
    properly formatted VCF file.

Features
--------
- Supports both transcript-level (NM_*) and genomic-level (NC_*) HGVS
  inputs.
- Handles API retries on rate-limit (HTTP 429) and server-error (5xx)
  responses.
- Produces VCF output compatible with Ensembl VEP.
- Logs processing steps and errors for traceability.

Notes
-----
- Requires an active internet connection to query VariantValidator.
- Output coordinates correspond to the genome assembly specified in
  ``settings.ASSEMBLY``.
- Variants that fail API validation are skipped (with an error logged)
  rather than raising.

Dependencies
------------
- pandas
- requests
"""

import os
import time
import logging

import requests
import pandas as pd

from modules import settings


logging.basicConfig(
    level=logging.DEBUG,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()
    ]
)


def hgvs_vv(variants: list):
    """Convert HGVS variants to VCF fields via the VariantValidator API.

    Accepts transcript- or genomic-level HGVS variants (e.g.
    ``NM_001009944.3:c.2968_2969delinsCT`` or
    ``NC_000016.10:g.2113177_2113178delinsAG``) and queries the
    VariantValidator REST API for the corresponding genomic
    description. Each successful response is parsed into a row
    containing the chromosome, position, reference and alternate
    alleles needed to build a VCF record.

    Each variant is retried up to three times on HTTP 429 (rate limit)
    and 5xx (server error) responses; other failures are logged and the
    variant is skipped.

    Args:
        variants: List of HGVS variant strings, either transcript-level
            (``NM_...``) or genomic-level (``NC_...``).

    Returns:
        pandas.DataFrame: One row per successfully validated variant,
        with columns:

        - ``gene_symbol`` (str): Gene identifier.
        - ``transcript`` (str): HGVS transcript nomenclature.
        - ``genomic_location`` (str): HGVS genomic nomenclature.
        - ``chrom`` (str): Chromosome identifier.
        - ``pos`` (str): Genomic position of the variant.
        - ``ref`` (str): Reference allele.
        - ``alt`` (str): Alternate allele.

        Variants that fail validation or extraction are omitted from
        the returned dataframe.

    Notes
    -----
    Returned coordinates correspond to the assembly configured in
    ``settings.ASSEMBLY`` (e.g. GRCh38).
    """
    df = pd.DataFrame(
        columns=["gene_symbol", "transcript", "genomic_location",
                 "chrom", "pos", "ref", "alt"]
    )
    logging.info("Creating dataframe to store results")

    assembly_build = settings.ASSEMBLY.lower()
    base_url_vv = (
        f"https://rest.variantvalidator.org/VariantValidator/"
        f"variantvalidator/{assembly_build}/"
    )

    for var in variants:

        url = f"{base_url_vv}{var}/refseq_select?content-type=application%2Fjson"
        logging.info(f"Querying VariantValidator for {var}. Requested URL: {url}")

        # Up to three attempts: VV rate-limits clients and occasionally
        # returns transient 5xx errors. The for/else clause runs if the
        # loop exits without break (i.e. all attempts failed).
        try:
            for attempt in range(1, 4):

                logging.debug(f"{var} - Attempt {attempt} requesting URL")
                r = requests.get(url)
                logging.debug(f"{var} - Status code: {r.status_code}")

                if r.status_code == 429:
                    logging.warning(f"{var} - Rate limit hit (429). Retrying in 5 seconds...")
                    time.sleep(5)
                    continue

                if r.status_code >= 500:
                    # Server error — VV is overloaded. Back off and retry.
                    logging.warning(f"{var} - Server error {r.status_code}. Retrying in 10 seconds...")
                    time.sleep(10)
                    continue

                r.raise_for_status()
                break

            else:
                # All three attempts exhausted without a successful response.
                logging.error(f"{var} - Failed after 3 retry attempts")
                logging.error(f"{var} - NOT ANNOTATED")
                continue

        except requests.exceptions.RequestException as e:
            logging.error(f"Request failed for {var}: {e}")
            logging.error(f"{var} - NOT ANNOTATED")
            continue

        logging.debug(f"{var} - Parsing JSON response")
        data = r.json()
        logging.info(f"{var} - Successfully retrieved API response")

        # Extract the VCF fields from the VariantValidator response. The
        # top-level key in `data` is the normalised variant description.
        try:
            variant_key = list(data.keys())[0]
            gene_symbol = data[variant_key]["gene_symbol"]
            chrom = data[variant_key]["primary_assembly_loci"][assembly_build]["vcf"]["chr"]
            pos = data[variant_key]["primary_assembly_loci"][assembly_build]["vcf"]["pos"]
            ref = data[variant_key]["primary_assembly_loci"][assembly_build]["vcf"]["ref"]
            alt = data[variant_key]["primary_assembly_loci"][assembly_build]["vcf"]["alt"]

            if var.startswith("NM"):
                transcript = var
                genomic = data[variant_key]["primary_assembly_loci"][assembly_build]["hgvs_genomic_description"]

            elif var.startswith("NC"):
                # For genomic input, the normalised key is the transcript.
                transcript = list(data.keys())[0]
                genomic = var

            current_row = {
                "gene_symbol": gene_symbol,
                "transcript": transcript,
                "genomic_location": genomic,
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
            }
            df = pd.concat([df, pd.DataFrame([current_row])], ignore_index=True)

        except Exception as e:
            logging.error(f"{var} - Failed to extract genomic variant: {e}")

    return df


def genomic_to_vcf(variants):
    """Write a sorted minimal VCF from a dataframe of genomic variants.

    Reads a dataframe produced by :func:`hgvs_vv` (containing chromosome,
    position, reference and alternate alleles per variant) and writes
    a VCF v4.2 file with the standard eight columns:

        ``CHROM POS ID REF ALT QUAL FILTER INFO``

    Variants are sorted by chromosome (numeric) and position before
    writing. The output file is suitable as input to tools such as
    Ensembl VEP.

    Args:
        variants: DataFrame with at least the columns ``transcript``,
            ``chrom``, ``pos``, ``ref`` and ``alt`` — i.e. the output of
            :func:`hgvs_vv`.

    Returns:
        str: Filesystem path to the written VCF, located inside a
        ``tmp_dir`` directory created in the current working directory.

    Notes
    -----
    SNPs, insertions, deletions, duplications, and complex variants
    are all handled.
    """
    cwd = os.getcwd()
    tmp_dir = os.path.join(cwd, "tmp_dir")
    os.makedirs(tmp_dir, exist_ok=True)
    logging.info(f"Temporary directory created at: {tmp_dir}")

    tmp_file_loc = os.path.join(tmp_dir, "sorted_vcf.vcf")

    record = []
    for index, row in variants.iterrows():
        transcript = row["transcript"]
        pos = row["pos"]
        chrom = row["chrom"]
        ref = row["ref"]
        alt = row["alt"]

        logging.info(f"Starting processing of {index} : {row} into vcf")
        record.append((transcript, chrom, pos, ref, alt))

    # Sort by chromosome (numeric) and then position.
    record.sort(key=lambda x: (int(x[1]), x[2]))

    try:
        with open(tmp_file_loc, "w") as new_file:
            new_file.write("##fileformat=VCFv4.2\n")
            new_file.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

            for var in record:
                new_file.write(f"{var[1]}\t{var[2]}\t.\t{var[3]}\t{var[4]}\t.\t.\t.\n")
                logging.debug(f"Successfully converted {var[0]} → {var[1]}:{var[2]} {var[3]}>{var[4]}")

    except Exception as e:
        logging.error(f"Error processing {transcript}: {e}")

    return tmp_file_loc


if __name__ == "__main__":
    HGVS_list = ["NM_001009944.2:c.965C>T"]
    genomic_df = hgvs_vv(HGVS_list)
    genomic_to_vcf(genomic_df)