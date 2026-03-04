import requests
import re
import time
import logging

logging.basicConfig(
    level=logging.DEBUG,  # Change to DEBUG for more detail
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()  # prints to console as well
    ]
)

def convert_hgvs_to_genomic(file_path, genome_build):

    """
    Convert transcript-level HGVS c. variants to genomic HGVS descriptions 
    using the VariantValidator REST API.

    This function reads a file containing transcript-level variants 
    (e.g. NM_000059.4:c.7790G>A), filters for simple SNPs using a regex 
    pattern, and queries the VariantValidator API to retrieve the 
    corresponding genomic HGVS description for the specified genome build 
    (e.g. GRCh37 or GRCh38).

    Annotated variants are written to:
        data/genomic_variants
    with the columns:
        original_variant, VV_variant_key, genomic_variant

    Variants that do not match the SNP pattern are written to:
        data/unannotated_variants

    Parameters
    ----------
    file_path : str
        Path to a text file containing one transcript-level HGVS variant per line.

    genome_build : str
        Genome build to query against (e.g. "GRCh37" or "GRCh38").
        Case-insensitive. Used to extract the appropriate assembly locus 
        from the VariantValidator response.

    Returns
    -------
    None
        Results are written to output files; nothing is returned.

    Notes
    -----
    - Only simple SNPs matching the pattern:
        NM_xxxxx.x:c.positionREF>ALT
      are processed.
    - 3 attempts are made to make the API call. This should help reduce the number of 429 errors
        caused by too many API requests
    """
    assembly_build = genome_build.lower()
    vcf_lines = []
    base_url_vv = f"https://rest.variantvalidator.org/VariantValidator/variantvalidator/{genome_build}/"
    snp_pattern = r"[A-Z]{2}_[0-9]+\.\d+:c\.\d+[ACGT]>[ACGT]$"

    with open (file_path) as transcript_file:

        with open ("data/genomic_variants", "w") as new_file, \
            open ("data/unannotated_variants", "w") as unannotated:

            new_file.write("original_variant" + "\t" + "VV_variant_key" + "\t" + "genomic_variant" + "\n")
            unannotated.write("unannotated_variants:" + "\n")

            for var in transcript_file:
                var = var.strip()
                
                if re.search(snp_pattern, var):

                    url = f"{base_url_vv}{var}/mane?content-type=application%2Fjson"
                    logging.info(f"Querying VariantValidator for {var}. Requested URL: {url}")
            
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
                    
                        else:
                            logging.error(f"{var} - Failed after 3 retry attempts")
                            unannotated.write(f"{var} - API retry limit exceeded\n")
                            continue

                    except requests.exceptions.RequestException as e:
                        logging.error(f"Request failed for {var}: {e}")
                        unannotated.write(f"{var} - API request failed\n")
                        continue
                    
                    logging.debug(f"{var} - Parsing JSON response")
                    data = r.json()
                    logging.info(f"{var} - Successfully retrieved API response")
                
                    # Extract genomic variant
                    try:
                        variant_key = list(data.keys())[0]
                        genomic = data[variant_key]["primary_assembly_loci"][assembly_build]["hgvs_genomic_description"]
                        new_file.write(var + "\t" + variant_key + "\t" + genomic + "\n")
                    
                    except Exception as e:
                        logging.error(f"{var} - Failed to extract genomic variant: {e}")
                        unannotated.write(f"{var} - Genomic extraction failed\n")

                else:
                    unannotated.write(f"Variant {var} not a SNP and cannot be annotated \n")
            

if __name__=="__main__":
    variant_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/variantsRS.txt"
    #variant_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/input/test_data.txt"
    convert_hgvs_to_genomic(variant_file, "GRCh38")

