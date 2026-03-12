#first create a function that takes the text file and converts it to a minimal vcf file
#import packages
import pandas as pd 
import numpy as np
import logging
import os

logging.basicConfig(
    level=logging.DEBUG,  # Change to DEBUG for more detail
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()  # prints to console as well
    ]
)
import logging
import os

logging.basicConfig(
    level=logging.DEBUG,  # Change to DEBUG for more detail
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()  # prints to console as well
    ]
)

def csv_to_variants(file_path):

    """
    Extract transcript HGVS variants from a CSV/TSV file and write them
    to a text file in transcript:change format.

    Parameters
    ----------
    file_path : str
        Path to the input TSV file containing transcript and c. nomenclature columns.

    Returns
    -------
    str
        Path to the output file containing transcript-level HGVS variants.
    """
    #set the path to a subdirectory data, with the name of the file + an extension
    path_to_file = os.path.dirname(file_path)
    logging.info(f"output path location: {path_to_file}")
    new_file_name = file_path.split("/")[-1] 
    new_file_name = new_file_name.split(".")[0] 
    new_file_name = new_file_name + "_HGVS_variant.txt"
    new_file_path = f"{path_to_file}/{new_file_name}"

    # Load your variants file (tab-separated, no header)
    try:
        
        logging.info(f"Starting processing file: {file_path}")

        csv_file = pd.read_csv(file_path, sep="\t")
        values = csv_file.loc[:, 
            csv_file.columns.str.contains("transcript") | 
            (csv_file.columns == "c. nomenclature")
        ]

        logging.debug(f"Detected columns: {list(values.columns)}")

        transcript_col = values.columns[values.columns.str.contains("transcript")][0]
        logging.info(f"Using transcript column: {transcript_col}")

        with open(new_file_path, "w") as new_file:
            for index, row in values.iterrows():

                transcript = row.loc[transcript_col]
                change = row.loc["c. nomenclature"]

                if "delins" in change:
                    hgvs_fixed = change 

                else:
                    hgvs_fixed = change.replace("_", ">")

                variant = transcript + ":" + hgvs_fixed
                
                new_file.write(variant + "\n")
            
    except Exception as e:
        logging.error(f"Error writing output variants file: {e}")
        raise
    
        new_file.close()

    return f"{path_to_file}/{new_file_name}"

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

def csv_annotation(vep_output_path, csv_file_path):
    """Parse VEP tab-delimited output and extract REVEL, BayesDel, and AlphaMissense scores."""

    logging.info(f"Loading CSV file from {csv_file_path}")
    output_file_path = f"{os.path.dirname(csv_file_path)}/annotated_csv.csv"

    try:
        csv_df = pd.read_csv(csv_file_path, sep="\t")
        csv_df.columns = csv_df.columns.str.strip()
        logging.info(f"CSV loaded. Shape: {csv_df.shape}")
    except Exception as e:
        logging.error(f"Failed to load CSV: {e}")
        return

    # Ensure score columns exist and have correct types
    for col in ["REVEL", "BayesDel", "AlphaMissense"]:
        if col not in csv_df.columns:
            logging.warning(f"Column {col} not found in CSV. Creating it.")
            if col in ["REVEL", "BayesDel"]:
                csv_df[col] = np.nan  # numeric
            else:
                csv_df[col] = ""      # string
        else:
            # Safely convert numeric columns
            if col in ["REVEL", "BayesDel"]:
                csv_df[col] = pd.to_numeric(csv_df[col], errors="coerce")
            else:
                csv_df[col] = csv_df[col].astype(str)

    # Load VEP output
    logging.info(f"Loading VEP output from {vep_output_path}")
    try:
        vep_file_path = vep_parser(vep_output_path)
        vep_df = pd.read_csv(vep_file_path, sep="\t")
        logging.info(f"VEP output loaded. Shape: {vep_df.shape}")
    except Exception as e:
        logging.error(f"Failed to load VEP output: {e}")
        return

    # Iterate over CSV rows and annotate
    logging.info("Starting annotation of CSV rows")
    for idx, row in csv_df.iterrows():
        transcript = row.get("PKD1 transcript")
        c_nomen = row.get("c. nomenclature")

        if pd.isna(transcript) or pd.isna(c_nomen):
            logging.warning(f"Row {idx} missing transcript or c. nomenclature. Skipping.")
            continue

        c_nomen = c_nomen.replace("_", ">")
        variant_id = f"{transcript}:{c_nomen}"
        logging.info(f"Processing variant: {variant_id}")

        # Find exact match in VEP
        matches = vep_df[vep_df["HGVSc"] == variant_id]
        logging.debug(f"Row {idx}: Found {matches.shape[0]} matches in VEP output")

        if not matches.empty:
            # Assign numeric columns safely
            csv_df.at[idx, "REVEL"] = pd.to_numeric(matches.iloc[0]["REVEL"], errors="coerce")
            csv_df.at[idx, "BayesDel"] = pd.to_numeric(matches.iloc[0]["BayesDel"], errors="coerce")

            # AlphaMissense as string
            am_class = matches.iloc[0]["am_class"]
            am_path = matches.iloc[0]["am_pathogenicity"]
            csv_df.at[idx, "AlphaMissense"] = f"{am_path} ({am_class})" if am_class else am_path

            logging.debug(
                f"Row {idx}: Using match with Feature {matches.iloc[0]['Feature']} and HGVSc {matches.iloc[0]['HGVSc']}"
            )
        else:
            csv_df.at[idx, "REVEL"] = np.nan
            csv_df.at[idx, "BayesDel"] = np.nan
            csv_df.at[idx, "AlphaMissense"] = ""
            logging.warning(
                f"Row {idx}: No matching VEP entry found for transcript {transcript}, c. nomenclature {c_nomen}"
            )

    # Save annotated CSV
    try:
        csv_df.to_csv(output_file_path, index=False)
        logging.info(f"Annotated CSV saved to {output_file_path}")
    except Exception as e:
        logging.error(f"Failed to save annotated CSV: {e}")

if __name__ =="__main__":

    file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv.csv"
    vep_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv_vep_output_annotated.tsv"
    #vep_parse = vep_parser(vep_file)
    result = csv_annotation(vep_file, file)
    


    