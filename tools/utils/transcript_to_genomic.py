import requests
import re


def convert_hgvs_to_genomic(file_path, genome_build):

    vcf_lines = []
    base_url_vv = f"https://rest.variantvalidator.org/VariantValidator/variantvalidator/{genome_build}/"
    snp_pattern = r"[A-Z]{2}_[0-9]+\.\d+:c\.\d+[ACGT]>[ACGT]$"
    genome_build = genome_build.lower()

    
    with open (file_path) as transcript_file:

        with open ("data/genomic_variants", "w") as new_file, \
            open ("data/unannotated variants", "w") as unannotated:
        
            for var in transcript_file:
                var = var.strip()
                
                if re.search(snp_pattern, var):
                    
                    vv_var = var.replace(":", "%3A")
                    vv_var = var.replace(">", "%3E")
                    print(vv_var)

                    url = f"{base_url_vv}{var}/mane?content-type=application%2Fjson"
            
                    r = requests.get(url)
                    data = r.json()
                
                    # Extract genomic variant

                    genomic = data[var]["primary_assembly_loci"][genome_build]["hgvs_genomic_description"]
                    print(genomic)
                    new_file.write(var + "\t" + genomic + "\n")

                else:
                
                    print(var)
                    unannotated.write(f"Variant {var} not a SNP and cannot be annotated")
            
        new_file.close()
        unannotated.close()
    transcript_file.close()

if __name__=="__main__":
    variant_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/variantsRS.txt"
    convert_hgvs_to_genomic(variant_file, "GRCh38")

