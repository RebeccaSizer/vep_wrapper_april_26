#!/usr/bin/env python3
"""
Transcript annotation pipeline:

"""
import os
import logging
import re

from tools.utils.parser import csv_to_variants, csv_annotation
from tools.utils.transcript_to_genomic import convert_hgvs_to_genomic, genomic_to_vcf
from tools.modules.vep_wrapper import vep_wrapper

logging.basicConfig(
    level=logging.DEBUG,  # Change to DEBUG for more detail
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()  # prints to console as well
    ]
)

def run_vep_pipeline(csv_file_path, genome_build):
    """
    Full pipeline: CSV -> transcript HGVS -> genomic HGVS -> VCF -> VEP annotation -> CSV + annotation
    """

    # Step 0: extract transcript-level HGVS from CSV
    transcript_file = csv_to_variants(csv_file_path)
    logging.info(f"Transcript-level HGVS extracted to {transcript_file}")

    # Step 1: convert transcript HGVS -> genomic HGVS
    genomic_variants, unnanotated_variants = convert_hgvs_to_genomic(transcript_file, genome_build)
    logging.info(f"Genomic variants written to {genomic_variants}")
    logging.info(f"Unnanotated variants written {unnanotated_variants}")

    vcf_file = genomic_to_vcf(genomic_variants)
    logging.info(f"VCF written to {vcf_file}")

    # Step 3: run VEP
    result, vep_file_path = vep_wrapper(vcf_file, genome_build)
    logging.info(f"vep command ran for {vcf_file}")

    #Step 4: annotate the CSV file 
    csv_annotated_output = csv_annotation(vep_file_path, csv_file_path)
    logging.info(f"Annotating Original CSV {csv_file_path}")
    
    return csv_annotated_output


if __name__=="__main__":
    cvs_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv.csv"
    main_process = run_vep_pipeline(cvs_file, "GRCh38")