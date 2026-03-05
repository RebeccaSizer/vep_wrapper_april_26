import requests
import re
import time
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
    
    path_to_file = os.path.dirname(file_path)

    new_file_name = file_path.split("/")[-1]

    annotated_file_name = new_file_name.replace("_HGVS_variant", "_genomic_variants")
    unannotated_file_name = new_file_name.replace("_HGVS_variant", "_unannotated_variants")

    # Join directory and new names
    annotated_file_path = os.path.join(path_to_file, annotated_file_name)
    unannotated_file_path = os.path.join(path_to_file, unannotated_file_name)

    logging.info(f"output path location: {annotated_file_path}")
    
    assembly_build = genome_build.lower()
    vcf_lines = []
    base_url_vv = f"https://rest.variantvalidator.org/VariantValidator/variantvalidator/{genome_build}/"
    snp_pattern = r"[A-Z]{2}_[0-9]+\.\d+:c\.\d+[ACGT]>[ACGT]$"

    with open (file_path) as transcript_file:

        with open (annotated_file_path, "w") as new_file, \
            open (unannotated_file_path, "w") as unannotated:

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
        
    return annotated_file_path, unannotated_file_path
            
def genomic_to_vcf(file_path):
    """
    Convert genomic HGVS variants to VCF format.

    This function reads a file containing genomic-level HGVS variant 
    descriptions (e.g. NC_000013.11:g.32316461C>T) and converts each 
    variant into Variant Call Format (VCF) fields suitable for 
    downstream tools such as Ensembl VEP.

    The function parses chromosome accession, genomic position, 
    reference allele, and alternate allele from the HGVS string and 
    writes a properly formatted VCF file including required columns:

        CHROM  POS  ID  REF  ALT  QUAL  FILTER  INFO

    Parameters
    ----------
    file_path : str
        Path to a file containing genomic HGVS variants. 
        The file is expected to contain one variant per line.

    Returns
    -------
    None
        A VCF-formatted file is written to disk. The function does not 
        return any value.

    Notes
    -----
    - Only simple SNPs (e.g. g.123A>T) are supported.
    - Insertions, deletions, duplications, and complex variants 
      are not currently handled.
    - Chromosome accession numbers (e.g. NC_000013.11) must correspond 
      to the appropriate reference genome assembly.
    - Output is intended for compatibility with tools such as VEP.
    """

    chrom_map = { 
    "NC_000001": "1", "NC_000002" : "2", "NC_000003": "3", 
    "NC_000004": "4", "NC_000005" : "5", "NC_000006": "6", 
    "NC_000007": "7", "NC_000008": "8", "NC_000009": "9", 
    "NC_000010": "10", "NC_000011": "11", "NC_000012": "12", 
    "NC_000013": "13", "NC_000014": "14", "NC_000015": "15", 
    "NC_000016": "16", "NC_000017": "17", "NC_000018": "18", 
    "NC_000019": "19", "NC_000020": "20", "NC_000021": "21", 
    "NC_000022": "22", "NC_000023": "X", "NC_000024": "Y", 
    "NC_012920": "MT", 
    } 


    path_to_file = os.path.dirname(file_path)

    new_file_name = file_path.split("/")[-1]

    vcf_file_name = new_file_name.replace("_genomic_variants.txt","_minimal_vcf.vcf")
    
    # Join directory and new names
    vcf_file_path = os.path.join(path_to_file, vcf_file_name)

    with open (vcf_file_path, "w") as new_file, \
        open(file_path, "r") as genomic_variants:

        new_file.write("##fileformat=VCFv4.2")

        new_file.write("#CHROM" + "\t" +  "POS" + "\t" + "ID" 
                        + "\t" + "REF" + "\t" + "ALT" + "\t" + 
                        "QUAL" + "\t" + "FILTER" + "\t" + "INFO" + "\n")

        for line in genomic_variants:
            line = line.strip()
            parts = line.split("\t")
        
            if "NC" not in line:
                logging.warning(f"Line does not contain a RefSeq accession: {line}")
                continue

            for part in parts:

                if part.startswith("NC"):
                    
                    logging.info(f"Starting processing of {part} into vcf")
                    
                    try:

                        accession, hgvs_part = part.split(":g.")
                        base_accession = accession.split(".")[0]
                        chromosome = chrom_map.get(base_accession)
                        
                        if not chromosome:
                            logging.error(f"Unknown chromosome accession: {accession}")
                            continue

                        match = re.match(r"(\d+)([ACGT])>([ACGT])", hgvs_part)

                        if match:
                            position = match.group(1)
                            ref = match.group(2)
                            alt = match.group(3)
                        else:
                            logging.warning(f"Could not parse HGVS string: {hgvs_part}")
                            continue

                        new_file.write(f"{chromosome}\t{position}\t.\t{ref}\t{alt}\t.\t.\t.\n")
                        logging.debug(f"Successfully converted {part} → {chromosome}:{position} {ref}>{alt}")
                    
                    except Exception as e:
                        logging.error(f"Error processing {part}: {e}")
    
    # Step 2: sort the VCF (after writing all variants)
    # Read back the variants
    variants = []
    with open(vcf_file_path, "r") as f:
        headers = []
        for line in f:
            if line.startswith("#"):
                headers.append(line)
                continue
            chrom, pos, vid, ref, alt, qual, filt, info = line.strip().split("\t")
            variants.append((chrom, int(pos), ref, alt))

    # Sort by chromosome, then position
    variants.sort(key=lambda x: (x[0], x[1]))

    # Write sorted VCF back
    with open(vcf_file_path, "w") as f:
        for h in headers:
            f.write(h)
        for chrom, pos, ref, alt in variants:
            f.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\n")

    logging.info(f"VCF sorted and saved: {vcf_file_path}")

    return vcf_file_path

if __name__=="__main__":
    
    HGVS_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv_HGVS_variant.txt"
    genomic_file = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv_genomic_variants.txt"
    #genomic_file, unannotated = convert_hgvs_to_genomic(HGVS_file, "GRCh38")
    genomic_to_vcf(genomic_file)

