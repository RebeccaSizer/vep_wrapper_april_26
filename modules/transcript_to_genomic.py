"""
HGVS transcript-to-genomic conversion and VCF generation.

This module provides functionality to convert HGVS variants from
transcript-level notation (e.g. NM_XXXX:c.X>X) to genomic coordinates
using the VariantValidator REST API, and to subsequently format the
results into Variant Call Format (VCF) for downstream analysis.

The workflow consists of two main steps:
    1. hgvs_vv:
        Queries the VariantValidator API to normalise HGVS variants and
        retrieve genomic coordinates, including chromosome, position,
        reference allele, and alternate allele.

    2. genomic_to_vcf:
        Converts the resulting dataframe of genomic variants into a
        properly formatted VCF file, including sorting and header generation.

Key Features
------------
- Supports both transcript-level (NM_*) and genomic-level (NC_*) HGVS inputs
- Handles API retries and rate-limiting
- Produces VCF output compatible with tools such as Ensembl VEP
- Logs processing steps and errors for traceability

Notes
-----
- Requires an active internet connection to query the VariantValidator API
- Output coordinates correspond to the genome assembly specified in settings
- Variants that fail API validation are skipped but logged

Dependencies
------------
- pandas
- requests
- regex
- tempfile
- logging
- time
- os

"""

############################################
# import packages needed to run the script #
############################################
import requests
import re
import time
import logging
import os
import tempfile
import pandas as pd

from modules import settings

###################################################
# set up the logging configuration to track files #
###################################################
logging.basicConfig(
    level=logging.DEBUG, 
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()
    ]
)

############################################################################
# Call VariantValidator to get VCF info for transcript or genomic variants #
############################################################################
def hgvs_vv(variants: list):

    """
    Convert an HGVS variant to VCF fields using the VariantValidator API.

    This function takes a list of transcript- or genomic-level HGVS variant 
    (e.g. NM_001009944.3:c.2968_2969delinsCT or 
    NC_000016.10:g.2113177_2113178delinsAG) and queries the 
    VariantValidator REST API to retrieve the corresponding genomic 
    variant information.

    The API response is parsed to extract the information required to 
    construct a Variant Call Format (VCF) record, including chromosome, 
    genomic position, reference allele, and alternate allele.

    Parameters
    ----------
    hgvs_variant : list
        HGVS-formatted variant description at either transcript level 
        (e.g. NM_...) or genomic level (e.g. NC_...).

    Returns
    -------
    dataframe
        A dataframe containing the VCF fields:
        - gene symbol (str): Gene identifier
        - transcript (str): HGVS transcript nomenclature
        - genomic_location (str): HGVS genomic nomenclature
        - chrom (str): Chromosome identifier
        - pos (int): Genomic position of the variant
        - ref (str): Reference allele
        - alt (str): Alternate allele

    Notes
    -----
    - The function relies on the VariantValidator REST API for HGVS 
      normalization and transcript-to-genomic conversion.
    - Returned coordinates correspond to the selected genome assembly 
      used by the API (e.g. GRCh38).
    - The extracted fields can be used to construct a valid VCF entry 
      for downstream tools such as Ensembl VEP.
    """ 
    
    #set up the file path and name the file
    df = pd.DataFrame(columns=["gene_symbol", "transcript", "genomic_location", "chrom", "pos", "ref", "alt"])

    logging.info(f"Creating dataframe to store results")
    
    #normalise the assembly build, and set the base url
    assembly_build = settings.ASSEMBLY.lower()
    
    base_url_vv = f"https://rest.variantvalidator.org/VariantValidator/variantvalidator/{assembly_build}/"
    
    for var in variants:

        #generate the URL for variant validator requests
        url = f"{base_url_vv}{var}/refseq_select?content-type=application%2Fjson"
        logging.info(f"Querying VariantValidator for {var}. Requested URL: {url}")
        
        #request URL - have multiple attempts as VV limits attempts per minute
        try:
            for attempt in range(1,4):
                            
                logging.debug(f"{var} - Attempt {attempt} requesting URL")
                r = requests.get(url)
                logging.debug(f"{var} - Status code: {r.status_code}")

                if r.status_code == 429:
                    logging.warning(f"{var} - Rate limit hit (429). Retrying in 2 seconds...")
                    time.sleep(2)
                    continue
                            
                r.raise_for_status()
                break
            
            #log any errors for variants that are not annotated after 3 attempts.
            else:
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

        
        # Extract information from the returned dictionary 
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
            
            elif var.startswith('NC'):
                transcript = list(data.keys())[0]
                genomic = var
            
            #add variant to dataframe
            current_row = {"gene_symbol": gene_symbol, "transcript" : transcript, "genomic_location": genomic, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt}
            df = pd.concat([df, pd.DataFrame([current_row])], ignore_index=True)
        
        except Exception as e:
            logging.error(f"{var} - Failed to extract genomic variant: {e}")
    
    #return the dataframe
    return df

######################################################################
# Take dataframe VaraintValidator response and creates a minimal fcv #
######################################################################
def genomic_to_vcf(variants):
    """
    Convert genomic HGVS variants to VCF format.

    This function reads a dataframe containing the transcript and genomic-level HGVS variant 
    descriptions (e.g. NM_001009944.3:c.5150C>T and NC_000013.11:g.32316461C>T), chromosome, position, reference and alternate bases and converts each 
    variant into Variant Call Format (VCF) fields suitable for 
    downstream tools such as Ensembl VEP.

    The function parses chromosome accession, genomic position, 
    reference allele, and alternate allele from the HGVS string and 
    writes a properly formatted VCF file including required columns:

        CHROM  POS  ID  REF  ALT  QUAL  FILTER  INFO
    
    The sorts the variants into order by genomic location.

    Parameters
    ----------
    variants : dataframe
        A dataframe that contains the transcript and genomic-level HGVS variants

    Returns
    -------
    tmp_file_loc: file path
        A VCF-formatted file is written to disk in a temp folder. 
        The function returns the path to that file.

    Notes
    -----
    - SNPs Insertions, deletions, duplications, and complex variants 
      are handled.
    - Output is intended for compatibility with tools such as VEP.
    """
    # Current working directory
    cwd = os.getcwd()

    # Path for temp directory inside cwd
    tmp_dir = os.path.join(cwd, "tmp_dir")

    # Create the directory if it doesn't exist
    os.makedirs(tmp_dir, exist_ok=True)

    logging.info(f"Temporary directory created at: {tmp_dir}")

    tmp_file_loc = os.path.join(tmp_dir, "sorted_vcf.vcf")

    record = []

    #loop through the variants in the dataframe
    for index, row in variants.iterrows():

        transcript = row["transcript"]
        pos = row["pos"]
        chrom = row["chrom"]
        ref = row["ref"]
        alt = row["alt"]
                    
        logging.info(f"Starting processing of {index} : {row} into vcf")
    
        #append the record list with the variant details needed for the vcf
        record.append((transcript, chrom, pos, ref, alt))

    # Sort the VCF (after writing all variants)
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

    # Return the path to the vcf file
    return tmp_file_loc


###############
# For testing #
###############
if __name__=="__main__":
    
    HGVS_list = ['NM_001009944.2:c.965C>T']

    genomic_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv_genomic_variants.txt"
    
    genomic_df = hgvs_vv(HGVS_list) 
    genomic_to_vcf(genomic_df)

