#first create a function that takes the text file and converts it to a minimal vcf file
#import packages
import pandas as pd 

def csv_to_variants(file_path):
    
    # Load your variants file (tab-separated, no header)
    csv_file = pd.read_csv(file_path, sep="\t")
    values = csv_file.loc[:, 
        csv_file.columns.str.contains("transcript") | 
        (csv_file.columns == "c. nomenclature")
    ]

    transcript_col = values.columns[values.columns.str.contains("transcript")][0]

    with open("data/variantsRS.txt", "w") as new_file:
        for index, row in values.iterrows():
            print(row)

            transcript = row.loc[transcript_col]
            change = row.loc["c. nomenclature"]

            hgvs_fixed = change.replace("_", ">")

            variant = transcript + ":" + hgvs_fixed
            
            new_file.write(variant + "\n")
    
        new_file.close()

if __name__ =="__main__":

    file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/input/PKD1_variants_with_codes_from_uv.csv"
    result = csv_to_variants(file)
    