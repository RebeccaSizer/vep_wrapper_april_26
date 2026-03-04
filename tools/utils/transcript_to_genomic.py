import requests
import re
import time


def convert_hgvs_to_genomic(file_path, genome_build):

    vcf_lines = []
    base_url_vv = f"https://rest.variantvalidator.org/VariantValidator/variantvalidator/{genome_build}/"
    snp_pattern = r"[A-Z]{2}_[0-9]+\.\d+:c\.\d+[ACGT]>[ACGT]$"
    genome_build = genome_build.lower()

    with open (file_path) as transcript_file:

        with open ("data/genomic_variants", "w") as new_file, \
            open ("data/unannotated_variants", "w") as unannotated:

            new_file.write("original_variant" + "\t" + "VV_variant_key" + "\t" + "genomic_variant" + "\n")
            unannotated.write("unannotated_variants:" + "\n")

            for var in transcript_file:
                time.sleep(0.5)
                var = var.strip()
                
                if re.search(snp_pattern, var):

                    url = f"{base_url_vv}{var}/mane?content-type=application%2Fjson"
            
                    r = requests.get(url)
                    print(f"requested adress: {r}")
                    data = r.json()
                    #print(data)
                
                    # Extract genomic variant
                    variant_key = list(data.keys())[0]
                    print(variant_key)
                    genomic = data[variant_key]["primary_assembly_loci"][genome_build]["hgvs_genomic_description"]
                    print(genomic)
                    new_file.write(var + "\t" + variant_key + "\t" + genomic + "\n")

                else:
                
                    print(var)
                    unannotated.write(f"Variant {var} not a SNP and cannot be annotated \n")
            
        new_file.close()
        unannotated.close()
    transcript_file.close()

if __name__=="__main__":
    variant_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/variantsRS.txt"
    #variant_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/input/test_data.txt"
    convert_hgvs_to_genomic(variant_file, "GRCh38")

