#first create a function that takes the text file and converts it to a minimal vcf file
#import packages
import pandas as pd 


def excel_to_vcf(file_path):
    
    # Load your variants file (tab-separated, no header)
    csv_file = pd.read_csv("variants.vcf", sep="\t", header=None)

def sort_vcf(input_vcf: str, output_vcf: str) -> None:
    """
    Sort a VCF file using bcftools.

    Parameters
    ----------
    input_vcf : str
        Path to unsorted VCF file.
    output_vcf : str
        Path to sorted VCF file.
    """
    cmd = [
        "bcftools",
        "sort",
        input_vcf,
        "-o",
        output_vcf
    ]


    subprocess.run(cmd, check=True)

if __name__ =="__main__":

    file_path = "C:/Users/nb28589/OneDrive - North Bristol NHS Trust/NHS_STP_Year_1/MODULES/North Bristol Trust/Module S-BG-S2-0 - Software Engineering/Project/test_variant.txt"
    