#!/usr/bin/env python3
"""
Transcript annotation pipeline:

"""
import os
import logging
import re
import argparse 
import shutil

from modules.parser import csv_to_variants, csv_annotation, read_variants
from modules.transcript_to_genomic import hgvs_vv, genomic_to_vcf
from modules.vep_wrapper import vep_wrapper


logging.basicConfig(
    level=logging.DEBUG,  # Change to DEBUG for more detail
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()  # prints to console as well
    ]
)

def run_vep_pipeline(input_file,
                     output_file_path,
                     unannotated_file_path,
                     plugins,
                     no_parser,
                     keep_tmp):
    """
    Full pipeline: CSV -> transcript HGVS -> genomic HGVS -> VCF -> VEP annotation -> CSV + annotation
    """
    # Step 0: extract transcript-level HGVS from CSV
    if no_parser:
        transcript_list = read_variants(input_file)
    
    else:
        transcript_list = csv_to_variants(input_file)
        logging.info(f"Transcript-level HGVS extracted to {transcript_list}")

    # Step 1: Create dataframe with genomic coordinates, transcript, gene symbol etc using variant validator
    print(transcript_list)
    vv_hgvs_df_output = hgvs_vv(transcript_list)
    logging.info(f"Variant information written to dataframe")

    vcf_file = genomic_to_vcf(vv_hgvs_df_output)
    logging.info(f"VCF written to {vcf_file}")

    # Step 3: run VEP
    vep_file_path = vep_wrapper(vcf_file, plugins, unannotated_file_path)
    logging.info(f"vep command ran for {vcf_file}")
    
    #Step 4: annotate the CSV file 
    csv_annotated_output = csv_annotation(vep_file_path, vv_hgvs_df_output, plugins, output_file_path)
    logging.info(f"Annotated CSV saved at location: {output_file_path}") 

    #Step 5: Delete tmp_dir unless stated otherwise
    if not keep_tmp:
        shutil.rmtree("tmp_dir")

    return csv_annotated_output

def main():

    parser = argparse.ArgumentParser(prog="variant_annotation.py")

    parser.add_argument(
        "-i", "--input",
        type=str,
        required=True,
        help="Input CSV or list of HGVS variants"
    )

    parser.add_argument(
        "-n", "--no_parser",
        action="store_true",
        help="Skip CSV parser if HGVS variants already provided"
    )

    parser.add_argument(
        "-p", "--plugins",
        nargs="+",
        type=str,
        default=[],
        help="VEP plugins (revel, bayesdel, spliceai, maxentscan, dbsc_snv, alphamissense)"
    )

    parser.add_argument(
        "-o", "--output",
        type=str,
        required=True,
        help="Output annotated CSV file"
    )

    parser.add_argument(
        "-u", "--unannotated_file",
        type=str,
        required=True,
        help="Output unannotated CSV file"
    )

    parser.add_argument(
        "-k", "--keep_tmp",
        action="store_true",
        help="Keep temporary directory"
    )

    args = parser.parse_args()

    run_vep_pipeline(
        input_file=args.input,
        output_file_path=args.output,
        unannotated_file_path=args.unannotated_file,
        plugins=args.plugins,
        no_parser=args.no_parser,
        keep_tmp=args.keep_tmp
    )

if __name__ == "__main__":
    main()