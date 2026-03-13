#first create a function that takes the text file and converts it to a minimal vcf file

#import packages needed to run the script 
import pandas as pd 
import numpy as np
import logging
import os
from modules import settings
from modules.transcript_to_genomic import hgvs_to_vcf

#set up the logging configuration to track files
logging.basicConfig(
    level=logging.DEBUG,  # Change to DEBUG for more detail
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()  # prints to console as well
    ]
)

#This script will parse a CSV and create a list that contains variants in HGVS nomenclature. 
def csv_to_variants(file_path, run_parse=True):

    """
    Extract transcript HGVS variants from a CSV/TSV file and write them
    to a list in transcript:change format. File must contain column headers
    containing 'transcript' and 'c. nomenclature'.

    Parameters
    ----------
    file_path : str
        Path to the input TSV file containing transcript and c. nomenclature columns.

    Returns
    -------
    variants: list
        A list containing variants from the CSV in transcript:change format.
        example: [NM_001009944.2:c.965C>T, NM_001009944.2:c.290A>G, NM_001009944.2:c.301A>G]

    """
    #create a list object to store the variants from the CSV
    variants = []

    # Load your variants file (tab-separated, no header)
    try:
        
        logging.info(f"Starting processing file: {file_path}")

        #read the CSV using pandas as a dataframe 
        csv_file = pd.read_csv(file_path, sep="\t")
        
        #.loc allows you to access a column by the label. : selects all rows. | means OR  
        values = csv_file.loc[:, 
            csv_file.columns.str.contains("transcript") | 
            (csv_file.columns == "c. nomenclature")
        ]

        logging.debug(f"Detected columns: {list(values.columns)}")

        #set the column names to variables
        transcript_col = values.columns[values.columns.str.contains("transcript")][0]
        c_col = values.columns[values.columns.str.contains("c. nomenclature")][0]

        logging.info(f"Using transcript column: {transcript_col}")
        logging.info(f"Using HGVS c. nomenclature column: {c_col}")


        #create a loop to iterate through the rows in the values df
        for index, row in values.iterrows():

            transcript = row.loc[transcript_col]
            change = row.loc[c_col]
            
            type_of_var = ["delins", "del", "dup", "ins"]

            for x in type_of_var:
                if x in change:
                    hgvs_fixed = change

            else:
                hgvs_fixed = change.replace("_", ">")

            variant = transcript + ":" + hgvs_fixed
            variants.append(variant)
            
    except Exception as e:
        logging.error(f"Error writing output variants file: {e}")
        raise
    
    no_of_variants = len(variants)
    
    logging.info(f"Number of variants found: {no_of_variants}")
    
    return variants 


#This function takes the file provided by VEP and parses the information back into a usable CSV format
def vep_parser(vep_file_path):

    print(f"vep file path: {vep_file_path}")

    output_file = vep_file_path.split("/")[-1]
    lines = []

    with open(vep_file_path, "r") as vep_file:
        
        for line in vep_file:
            # Skip metadata lines starting with ##
            if not line.startswith("##"):
                lines.append(line)
            
            # Overwrite original file
    with open(vep_file_path, "w") as f:
        f.writelines(lines)

    print(f"Cleaned VEP file with only headers saved to {output_file}")

    return vep_file_path

def csv_annotation(vep_output_path, vv_df, plugins, output):
    """Parse VEP tab-delimited output and extract REVEL, BayesDel, and AlphaMissense scores."""

    # Load VEP output
    logging.info(f"Loading VEP output from {vep_output_path}")
    
    try:
        # read VEP file
        vep_file_path = vep_parser(vep_output_path)
        df_vep = pd.read_csv(vep_file_path, sep="\t")

        #set the look up column to the HGVSc column and filter out variants
        df_vep = df_vep[df_vep["CANONICAL"] == "YES"]
        df_vep = df_vep.drop_duplicates(subset="HGVSc")
        df_vep = df_vep.set_index("HGVSc")

        # read variant validator output
        df_variants = pd.read_csv(vv_df)
        

        logging.info(f"VEP output loaded. Shape: {df_vep.shape}")

        # map annotations

        if "revel" in plugins:
            df_variants["REVEL"] = df_variants["transcript"].map(df_vep["REVEL"])
        
        if "alphamissense" in plugins:
            df_variants["AlphaMissense_class"] = df_variants["transcript"].map(df_vep["am_class"])
            df_variants["AlphaMissense_pathogenicity"] = df_variants["transcript"].map(df_vep["am_pathogenicity"])

        if "bayesdel" in plugins:
            df_variants["BayesDel"] = df_variants["transcript"].map(df_vep["BayesDel"]) 

        if "splice_ai" in plugins:
            df_variants["Splice_AI_SNV"] = df_variants["transcript"].map(df_vep["Splice_AI_SNV"])
            df_variants["Splice_AI_INDEL"] = df_variants["transcript"].map(df_vep["Splice_AI_INDEL"])
        
        if "maxentscan" in plugins:
            df_variants["MaxEntScan"] = df_variants["transcript"].map(df_vep["MaxEntScan"])

        if "dbsc_snv" in plugins:
            df_variants["DBSC_SNV"] = df_variants["transcript"].map(df_vep["DBSC_SNV"])

    except Exception as e:
        logging.error(f"Failed to load VEP output: {e}")
        return

    
    try:
        df_variants.to_csv(output, index=False)
        logging.info(f"Annotated CSV saved to {output}")
        
    except Exception as e:
        logging.error(f"Failed to save annotated CSV: {e}")

if __name__ =="__main__":

    file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv.csv"
    vep_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv_vep_output_annotated.tsv"
    HGVS_list = ['NM_001009944.2:c.965C>T', 'NM_001009944.2:c.290A>G', 'NM_001009944.2:c.301A>G', 'NC_000016.10:g.2114537G>A']
    plugins = ["revel", "alphamissense", "bayesdel"]
    #create the dataframe 
    genomic_df = hgvs_to_vcf(HGVS_list)
    
    result = csv_annotation(vep_file, genomic_df, plugins, "tmp_dir/testfile.csv")
    


    