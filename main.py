#!/usr/bin/env python3
"""
Transcript annotation pipeline:


"""
import os
import logging
from tools.utils.parser import csv_to_variants
from tools.utils.transcript_to_genomic import convert_hgvs_to_genomic, genomic_to_vcf
from tools.modules.vep_wrapper import vep_wrapper

def run_vep_pipeline(transcript_file, genome_build="GRCh38"):
    """
    Full pipeline: CSV -> transcript HGVS -> genomic HGVS -> VCF -> VEP annotation -> CSV + annotation
    """

    # Step 0: extract transcript-level HGVS from CSV
    transcript_file = csv_to_transcript_hgvs(csv_file, column_name=hgvs_column)
    logging.info(f"Transcript-level HGVS extracted to {transcript_file}")

    # Step 1: convert transcript HGVS -> genomic HGVS
    genomic_file = "data/genomic_variants.txt"
    unannotated_file_1 = "data/unannotated_transcripts.txt"
    
    convert_hgvs_to_genomic(transcript_file, genome_build, 
                            output_genomic=genomic_file,
                            output_unannotated=unannotated_file_1)
    logging.info(f"Genomic variants written to {genomic_file}")

    # Step 2: convert genomic HGVS -> VCF
    vcf_file = "/data/VEP.vcf"  # must be inside Docker mount
    unannotated_file_2 = "data/unannotated_genomic.txt"
    genomic_to_vcf(genomic_file, vcf_file, unannotated_file_2)
    logging.info(f"VCF written to {vcf_file}")

    # Step 3: run VEP
    output_annotated = "data/output_annotated.vcf"
    output_unannotated = "data/output_unannotated.txt"
    result = vep_wrapper(vcf_file, output_annotated, output_unannotated, genome_build)
    
    if result.returncode != 0:
        logging.error(f"VEP failed: {result.stderr}")
    else:
        logging.info(f"VEP completed successfully: {output_annotated}")

    return output_annotated, output_unannotated