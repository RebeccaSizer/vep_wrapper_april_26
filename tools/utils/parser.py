#first create a function that takes the text file and converts it to a minimal vcf file
#import packages
import pandas as pd 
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



import pandas as pd

def csv_annotation(csv_file_path, vep_file_path):

    # Find VEP header
    with open(vep_file_path, "r") as f:
        for line in f:
            if line.startswith("#") and not line.startswith("##"):
                header = line.strip().lstrip("#").split("\t")
                print(header)
                break

    # Load VEP dataframe
    vep_df = pd.read_csv(
        vep_file_path,
        sep="\t",
        comment="#",
        names=header,
        dtype=str
    )

    df = pd.read_csv(csv_file_path)

    # Keep only needed columns
    vep_subset = vep_df[["Feature", "REVEL", "BayesDel", "am_pathogenicity"]]

    # Remove duplicates
    vep_subset = vep_subset.drop_duplicates(subset="Feature")

    # Convert to dictionary indexed by transcript
    vep_dict = vep_subset.set_index("Feature").to_dict("index")

    # Fill existing columns
    for i, row in df.iterrows():
        transcript = row["transcript"]

        if transcript in vep_dict:
            df.at[i, "REVEL"] = vep_dict[transcript]["REVEL"]
            df.at[i, "BayesDel"] = vep_dict[transcript]["BayesDel"]
            df.at[i, "am_pathogenicity"] = vep_dict[transcript]["am_pathogenicity"]

    # Save file
    df.to_csv("annotated_variants.csv", index=False)

    return df

if __name__ =="__main__":

    file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv.csv"
    vep_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv_vep_output_annotated.tsv"
    result = csv_annotation(file, vep_file)
    


    