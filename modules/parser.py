"""
Variant processing and annotation utilities.

This module contains functions for handling HGVS variants and processing
Variant Effect Predictor (VEP) outputs. It supports extracting variants,
cleaning VEP result files, and annotating variant data for downstream analysis.

Functions
---------
csv_to_variants:
    Extracts HGVS variants (e.g. NM_XXXX:c.X_X) from an input CSV file
    and returns them as a list of variant strings.

vep_parser:
    Cleans a VEP output TSV file by removing metadata/header lines and
    returning a file path or dataframe suitable for parsing.

csv_annotation:
    Parses a cleaned VEP TSV file and annotates a dataframe (typically
    generated from hgvs_vv) with additional variant effect information
    such as REVEL, AlphaMissense, SpliceAI, etc.

Notes
-----
- Designed to integrate with HGVS → VCF → VEP pipeline.
- Assumes input data follows HGVS nomenclature conventions.
- Output dataframes are structured for downstream analysis.
- Logging is used throughout for traceability and debugging.

Dependencies
------------
- pandas
- logging

"""

############################################
# import packages needed to run the script #
############################################
import os
import logging
import pandas as pd 

from modules import settings
from modules.transcript_to_genomic import hgvs_vv

###################################################
# set up the logging configuration to track files #
###################################################
logging.basicConfig(
    level=logging.DEBUG,  # Change to DEBUG for more detail
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_annotation.log"),
        logging.StreamHandler()  # prints to console as well
    ]
)

#############################################################################
# Parse a CSV and create a list that contains variants in HGVS nomenclature #
#############################################################################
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
    #Create a list object to store the variants from the CSV
    variants = []

    # Load your variants file (tab-separated, no header)
    try:
        
        logging.info(f"Starting processing file: {file_path}")

        #read the CSV using pandas as a dataframe 
        csv_file = pd.read_csv(file_path, sep=None, engine="python")
        
        #.loc allows you to access a column by the label. : selects all rows. | means OR  
        values = csv_file.loc[:, 
            csv_file.columns.str.contains("transcript") | 
            (csv_file.columns == "c. nomenclature")
        ]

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

            #treat delins, del, dup, and ins differently (do not change "_" to ">")
            for x in type_of_var:
                if x in change:
                    hgvs_fixed = change
                    break

                else:
                    hgvs_fixed = change.replace("_", ">")

            variant = transcript + ":" + hgvs_fixed
            variants.append(variant)

    #Raise error if CSV file not read.    
    except Exception as e:
        logging.error(f"Error reading variants file: {e}")
        raise
    
    #check how many variants were found - for audit purposes
    no_of_variants = len(variants)
    logging.info(f"Number of variants found: {no_of_variants}")
    
    #returns a list of variants
    return variants 

def read_variants(file_path):
    with open(file_path, "r") as f:
        variants = [line.strip() for line in f if line.strip()]
        length = len(variants)
        logging.info(f"Number of variants found: {length}")
    return variants

######################################
# Remove meta data from VEP response #
######################################
def vep_parser(vep_file_path):
    """
    This function takes the output file from vep and removes the metadata
    rows that start with "##"

    Parameters
    ----------
    file_path : str
        file path to the output vep tsv file. 

    Returns
    -------
    file_path: str
        returns same file path after meta data removal

    """
    logging.info(f"vep file path: {vep_file_path}")

    # get the file name
    output_file = vep_file_path.split("/")[-1]

    lines = []

    #remove the metadata from the file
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

        logging.info(f"Cleaned VEP file with only headers saved to {output_file}")

        return vep_file_path

    # error handling 
    except Exception as e:
        logging.error(f"Error processing file {vep_file_path}: {e}")
        raise
        

########################################################################################
# Parse VEP tab-delimited output and extract REVEL, BayesDel, and AlphaMissense scores #
# Write to CSV with all information                                                    #
########################################################################################
def csv_annotation(vep_output_path, vv_df, plugins, output):
    """
    Annotate variant data with scores extracted from VEP output.

    This function parses a tab-delimited Variant Effect Predictor (VEP) output file,
    extracts selected annotation scores (e.g. REVEL, AlphaMissense, BayesDel,
    SpliceAI, MaxEntScan, dbscSNV), and merges them with an existing dataframe
    of variants (typically generated from hgvs_vv).

    The function supports optional plugins and dynamically selects relevant
    columns based on the plugins specified. The annotated dataframe is then
    written to a CSV file.

    Parameters
    ----------
    vep_output_path : str
        Path to the VEP output file (TSV format).

    vv_df : pandas.DataFrame
        DataFrame containing variant information (e.g. transcript-level HGVS
        identifiers) to be annotated. Must contain a 'transcript' column.

    plugins : list of str
        List of annotation plugins to extract from the VEP output.
        Supported plugins include:
        - "revel"
        - "alphamissense"
        - "bayesdel"
        - "spliceai"
        - "maxentscan"
        - "dbsc_snv"

    output : str
        Path to the output CSV file where the annotated dataframe will be saved.

    Returns
    -------
    None
        The annotated dataframe is written to disk. No value is returned.
    
    """

    # Load VEP output
    logging.info(f"Loading VEP output from {vep_output_path}")
    
    try:
        # Remove metadata from the vep file
        vep_file_path = vep_parser(vep_output_path)
        df_vep = pd.read_csv(vep_file_path, sep="\t")

        logging.info(f"VEP output loaded. Shape: {df_vep.shape}")

        # Remove transcript version from vv_df
        vv_df["transcript_clean"] = vv_df["transcript"].str.replace(r"\.\d+:", ":", regex=True)


        # remove transcript version from vep output
        # This needs to be completed as VEP only returns annotations for the most recent transcript
        df_vep["HGVSc_clean"] = df_vep["HGVSc"].str.replace(r"\.\d+:", ":", regex=True)
        
        #remove duplicates of the same transcript
        df_vep = df_vep.drop_duplicates(subset="HGVSc_clean")

        #splice_ai in plugins, process the splice_ai output with splice_ai_parser
        if "spliceai" in plugins and "SpliceAI_pred" in df_vep.columns:
            df_vep = splice_ai_parser(df_vep)
        
        if "revel" in plugins and "REVEL" in df_vep.columns:
            df_vep = revel_classification(df_vep)
            
        if "alphamissense" in plugins and "am_pathogenicity" in df_vep.columns:
            df_vep = am_classification(df_vep)
        
        if "bayesdel" in plugins and "BayesDel" in df_vep.columns:
            df_vep = bayesdel_classification(df_vep)

        #create a list of columns that will be merged
        cols_to_merge = ["HGVSc_clean"]
        cols_to_merge.append("Feature")

        #add to the merge list depending on what plugins are selected
        if "revel" in plugins:
            if "REVEL" in df_vep.columns:
                cols_to_merge += ["REVEL", "REVEL Pathogenicity"]

            else:
                logging.warning("REVEL column not found")

        if "alphamissense" in plugins:
            if {"am_classification", "am_pathogenicity"}.issubset(df_vep.columns):
                cols_to_merge += ["am_pathogenicity", "am_classification"]
            else:
                logging.warning("alphamissense column not found")

        if "bayesdel" in plugins:
            if "BayesDel" in df_vep.columns:
                cols_to_merge += ("BayesDel", "BayesDel Classification")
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
        

        #merge the columns from VEP into the variant dataframe produced by hgvs_vv
        vv_df = vv_df.merge(
            df_vep[cols_to_merge],
            left_on="transcript_clean",
            right_on="HGVSc_clean",
            how="left"
        )

        vv_df = vv_df.rename(columns={"Feature": "Updated transcript (used for VEP)"})
        vv_df = vv_df.drop(columns=["transcript_clean", "HGVSc_clean"])
        logging.info("Annotation merge complete")

    #raie exception if fail to process VEP output 
    except Exception as e:
        logging.error(f"Failed to process VEP output: {e}")
        return

    #write to a csv file at the output destination
    try:
        vv_df.to_csv(output, index=False)
        logging.info(f"Annotated CSV saved to {output}")

    except Exception as e:
        logging.error(f"Failed to save annotated CSV: {e}")


######################################################
# Process Splice_AI VEP output into separate columns #
######################################################
def splice_ai_parser(vep_df):
    """
    Parse and expand SpliceAI predictions from VEP output.

    This function extracts SpliceAI prediction values from the
    'SpliceAI_pred' column in a VEP dataframe and splits them into
    separate columns representing delta scores (DS) and delta positions (DP)
    for acceptor and donor gain/loss events.

    The SpliceAI output is expected to be a pipe-delimited string
    containing multiple fields, which are expanded into the following columns:

        - SYMBOL
        - Splice_AI_DS_acceptor_gain
        - Splice_AI_DS_acceptor_loss
        - Splice_AI_DS_donor_gain
        - Splice_AI_DS_donor_loss
        - Splice_AI_DP_acceptor_gain
        - Splice_AI_DP_acceptor_loss
        - Splice_AI_DP_donor_gain
        - Splice_AI_DP_donor_loss

    Parameters
    ----------
    vep_df : pandas.DataFrame
        DataFrame containing VEP output. Must include the column
        'SpliceAI_pred' for parsing to occur.

    Returns
    -------
    pandas.DataFrame
        The input dataframe with additional columns for each parsed
        SpliceAI field. If 'SpliceAI_pred' is not present, the original
        dataframe is returned unchanged.

    Notes
    -----
    - The function assumes the 'SpliceAI_pred' column follows the standard
      VEP plugin format with pipe-separated values.
    - If splitting fails, a warning is logged and the dataframe is returned
      without modification.
    - Existing columns with the same names may be overwritten.

    """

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

            #split the output by | into cols
            vep_df[cols] = vep_df["SpliceAI_pred"].str.split(r"\|", expand=True)
            logging.info(f"Successfully split column. Sample:\n{vep_df[cols].head()}")
        
        except:
            logging.warning("SpliceAI_pred column not found in dataframe")
        
    return vep_df

def revel_classification(vep_df):
    
    # Ensure REVEL is numeric
    vep_df["REVEL"] = pd.to_numeric(vep_df["REVEL"], errors="coerce")
    
    # Initialise column
    vep_df["REVEL Pathogenicity"] = " - "
    
    # Apply thresholds
    vep_df.loc[vep_df["REVEL"] >= 0.7, "REVEL Pathogenicity"] = "pathogenic"
    vep_df.loc[vep_df["REVEL"] < 0.7,  "REVEL Pathogenicity"] = "uncertain"
    vep_df.loc[vep_df["REVEL"] <= 0.4, "REVEL Pathogenicity"] = "benign"
    
    return vep_df

def am_classification(vep_df):
    
    # Ensure numeric
    vep_df["am_pathogenicity"] = pd.to_numeric(vep_df["am_pathogenicity"], errors="coerce")
    
    # Initialise column
    vep_df["am_classification"] = " - "
    
    # Apply thresholds
    vep_df.loc[vep_df["am_pathogenicity"] >= 0.564, "am_classification"] = "pathogenic"
    vep_df.loc[vep_df["am_pathogenicity"] < 0.564, "am_classification"] = "uncertian"
    vep_df.loc[vep_df["am_pathogenicity"] <= 0.34, "am_classification"] = "benign"
    
    return vep_df

def bayesdel_classification(vep_df):

    vep_df["BayesDel"] = pd.to_numeric(vep_df["BayesDel"], errors="coerce")
    vep_df["BayesDel Classification"] = " - "

    vep_df.loc[vep_df["BayesDel"] >= 0.5, "BayesDel Classification"] = "pathogenic"
    vep_df.loc[vep_df["BayesDel"] < 0.5, "BayesDel Classification"] = "uncertian"
    vep_df.loc[vep_df["BayesDel"] <= -0.18, "BayesDel Classification"] = "benign"

    return vep_df
###############
# for testing #
###############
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
    


    