#first create a function that takes the text file and converts it to a minimal vcf file

#import packages needed to run the script 
import pandas as pd 
import numpy as np
import logging
import os
from modules import settings
from modules.transcript_to_genomic import hgvs_vv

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
def csv_to_variants(file_path):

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
                    print(hgvs_fixed)
                    break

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
    try:
        with open(vep_file_path, "r") as vep_file:
            
            for line in vep_file:
                # Skip metadata lines starting with ##
                if not line.startswith("##"):
                    lines.append(line)
                
        if not lines:
            raise ValueError(f"No valid lines found in {vep_file_path} after removing metadata.")
                
                # Overwrite original file
        with open(vep_file_path, "w") as f:
            f.writelines(lines)

        print(f"Cleaned VEP file with only headers saved to {output_file}")

        return vep_file_path

    except Exception as e:
        logging.error(f"Error processing file {vep_file_path}: {e}")
        raise
        


def csv_annotation(vep_output_path, vv_df, plugins, output):
    """Parse VEP tab-delimited output and extract REVEL, BayesDel, and AlphaMissense scores."""

    # Load VEP output
    logging.info(f"Loading VEP output from {vep_output_path}")
    
    try:
        # Load VEP file
        vep_file_path = vep_parser(vep_output_path)
        df_vep = pd.read_csv(vep_file_path, sep="\t")

        logging.info(f"VEP output loaded. Shape: {df_vep.shape}")


        # Remove transcript version from vv_df
        vv_df["transcript_clean"] = vv_df["transcript"].str.replace(r"\.\d+:", ":", regex=True)

        # Clean VEP dataframe
        #df_vep = df_vep[df_vep["CANONICAL"] == "YES"]

        # remove transcript version from vep output
        df_vep["HGVSc_clean"] = df_vep["HGVSc"].str.replace(r"\.\d+:", ":", regex=True)
        df_vep = df_vep.drop_duplicates(subset="HGVSc_clean")


        if "spliceai" in plugins and "SpliceAI_pred" in df_vep.columns:
            df_vep = splice_ai_parser(df_vep)

        cols_to_merge = ["HGVSc_clean"]

        if "revel" in plugins:
            if "REVEL" in df_vep.columns:
                cols_to_merge.append("REVEL")
            else:
                logging.warning("REVEL column not found")

        if "alphamissense" in plugins:
            if {"am_class", "am_pathogenicity"}.issubset(df_vep.columns):
                cols_to_merge += ["am_class", "am_pathogenicity"]
            else:
                logging.warning("alphamissense column not found")

        if "bayesdel" in plugins:
            if "BayesDel" in df_vep.columns:
                cols_to_merge.append("BayesDel")
            else:
                logging.warning("BayesDel column not found")

        if "spliceai" in plugins:
            if {"Splice_AI_DS_acceptor_gain",
                "Splice_AI_DS_acceptor_loss",
                "Splice_AI_DS_donor_gain",
                "Splice_AI_DS_donor_loss",
                "Splice_AI_DP_acceptor_gain",
                "Splice_AI_DP_acceptor_loss",
                "Splice_AI_DP_donor_gain",
                "Splice_AI_DP_donor_loss"}.issubset(df_vep.columns):

                splice_cols = [
                    "Splice_AI_DS_acceptor_gain",
                    "Splice_AI_DS_acceptor_loss",
                    "Splice_AI_DS_donor_gain",
                    "Splice_AI_DS_donor_loss",
                    "Splice_AI_DP_acceptor_gain",
                    "Splice_AI_DP_acceptor_loss",
                    "Splice_AI_DP_donor_gain",
                    "Splice_AI_DP_donor_loss"
                ]
                cols_to_merge += [c for c in splice_cols if c in df_vep.columns]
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

        vv_df = vv_df.merge(
            df_vep[cols_to_merge],
            left_on="transcript_clean",
            right_on="HGVSc_clean",
            how="left"
        )

        logging.info("Annotation merge complete")

    except Exception as e:
        logging.error(f"Failed to process VEP output: {e}")
        return

    try:
        vv_df.to_csv(output, index=False)
        logging.info(f"Annotated CSV saved to {output}")

    except Exception as e:
        logging.error(f"Failed to save annotated CSV: {e}")



def splice_ai_parser(vep_df):
    
    cols = [
    "SYMBOL",
    "Splice_AI_DS_acceptor_gain",
    "Splice_AI_DS_acceptor_loss",
    "Splice_AI_DS_donor_gain",
    "Splice_AI_DS_donor_loss",
    "Splice_AI_DP_acceptor_gain",
    "Splice_AI_DP_acceptor_loss",
    "Splice_AI_DP_donor_gain",
    "Splice_AI_DP_donor_loss"
    ]

    if "SpliceAI_pred" in vep_df.columns:
        try:

            logging.info("Splitting SpliceAI_pred into separate columns")
            vep_df[cols] = vep_df["SpliceAI_pred"].str.split(r"\|", expand=True)
            logging.info(f"Successfully split column. Sample:\n{vep_df[cols].head()}")
        
        except:
            logging.warning("SpliceAI_pred column not found in dataframe")
        
    return vep_df

if __name__ =="__main__":

    file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/test_file.csv"
    vep_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv_vep_output_annotated.tsv"
    HGVS_list = ['NM_001009944.2:c.965C>T', 'NM_001009944.2:c.290A>G', 'NM_001009944.2:c.301A>G', 'NC_000016.10:g.2114537G>A']
    plugins = ["revel", "alphamissense", "bayesdel"]
    #create the dataframe
    result = csv_to_variants(file)
    print(result) 
    #genomic_df = hgvs_vv(HGVS_list)
    #result = csv_annotation(vep_file, genomic_df, plugins, "tmp_dir/testfile.csv")
    


    