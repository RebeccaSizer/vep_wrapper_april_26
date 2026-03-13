#!/usr/bin/env python3
"""
Transcript annotation pipeline:

"""
import os
import logging
import re
import argparse 

from modules.parser import csv_to_variants
from modules.utils.transcript_to_genomic import hgvs_to_vcf, genomic_to_vcf
from modules.vep_wrapper import vep_wrapper


logging.basicConfig(
    level=logging.DEBUG,  # Change to DEBUG for more detail
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()  # prints to console as well
    ]
)

def run_vep_pipeline(input, no_parser, plugins, output):
    """
    Full pipeline: CSV -> transcript HGVS -> genomic HGVS -> VCF -> VEP annotation -> CSV + annotation
    """
    # Step 0: extract transcript-level HGVS from CSV
    transcript_list = csv_to_variants(csv_file_path)
    logging.info(f"Transcript-level HGVS extracted to {transcript_list}")

    # Step 1: convert transcript HGVS -> genomic HGVS
    vv_hgvs_output = hgvs_to_vcf(transcript_list)
    logging.info(f"Genomic variants written to {vv_hgvs_output}")

    vcf_file = genomic_to_vcf(vv_hgvs_output)
    logging.info(f"VCF written to {vcf_file}")

    # Step 3: run VEP
    result, vep_file_path = vep_wrapper(vcf_file, plugins)
    logging.info(f"vep command ran for {vcf_file}")
    
    #Step 4: annotate the CSV file 
    csv_annotated_output = csv_annotation(vep_file_path, csv_file_path)
    logging.info(f"Annotating Original CSV {csv_file_path}")
    
    return csv_annotated_output

if __name__=="__main__":
    cvs_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv.csv"
    
    parser = argparse.ArgumentParser(prog="variant_annotation.py")
    parser.add_argument("-i", "--input", type=str, help="input.csv")
    parser.add_argument("-np", "--no_parser", type=bool, help="Parser not required if HGVS variants already in list")
    parser.add_argument("-p", "--plugins", nargs="+", type=str help="List of plugins for VEP. Available options include: revel, bayesdel, spliceai, maxentscan, dbsc_snv")
    parser.add_argument("-o", "--output", type=str, help="list of sample IDs from SampleSheet that you wish to REMOVE from processing", required=False)

    args = parser.parse_args()
