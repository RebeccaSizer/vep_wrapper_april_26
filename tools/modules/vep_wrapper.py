import os 
import subprocess
import logging

logging.basicConfig(
    level=logging.DEBUG,  # Change to DEBUG for more detail
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()  # prints to console as well
    ]
)

def vep_wrapper(input_path, genome_build: str):

    logging.info("Starting VEP wrapper")
    logging.info(f"Input path: {input_path}")
    logging.info(f"Genome build: {genome_build}")

    path_to_file = os.path.dirname(input_path)
    vcf_file_name = os.path.basename(input_path)

    logging.info(f"Resolved directory: {path_to_file}")
    logging.info(f"VCF file name: {vcf_file_name}")

    vep_file_annotated = vcf_file_name.replace("_minimal_vcf.vcf", "_vep_output_annotated.tsv")
    vep_file_unannotated = vcf_file_name.replace("_minimal_vcf.vcf", "_vep_output_unannotated.tsv")

    vep_file_path = os.path.join(path_to_file, vep_file_annotated)

    logging.info(f"Annotated output file: {vep_file_path}")
    logging.info(f"Unannotated output file: {vep_file_unannotated}")

    try:

        if "38" in genome_build:

            vep_path = "/data/resources/vep/"
            ref_path = "/data/resources/GRCh38_masked_v2_decoy_excludes_GPRIN2_DUSP22_FANCD2/"

            vep_abs_path = os.path.abspath(vep_path)
            ref_abs_path = os.path.abspath(ref_path)

            logging.info(f"VEP cache path: {vep_abs_path}")
            logging.info(f"Reference path: {ref_abs_path}")

            logging.info("Building Docker command for VEP execution")

            docker_command = [
                "docker", "run", "--rm",
                "-v", f"{path_to_file}:/data/",
                "-v", f"{vep_abs_path}:/vep/",
                "-v", f"{ref_abs_path}:/ref/",
                "swglh/ensembl-vep:86",
                "vep",
                "--tab",
                "-i", f"/data/{vcf_file_name}",
                "-o", f"/data/{vep_file_annotated}",
                "--format", "vcf",
                "--skipped_variants_file", f"/data/{vep_file_unannotated}",
                "--assembly", f"{genome_build}",
                "--refseq",
                "--offline",
                "--cache",
                "--dir_cache", "/vep/",
                "--cache_version", "111",
                "--fork", "16",
                "--fasta", "/ref/GRCh38_masked_v2_decoy_excludes_GPRIN2_DUSP22_FANCD2.fa",
                "--exclude_predicted",
                "--canonical",
                "--hgvsg",
                "--show_ref_allele",
                "--uploaded_allele",
                "--check_existing",
                "--transcript_version",
                "--plugin", "AlphaMissense,file=/vep/resources/alphamissense/AlphaMissense_hg38.tsv.gz",
                "--plugin", "REVEL,file=/vep/resources/revel/new_tabbed_revel_grch38.tsv.gz,no_match=1",
                "--plugin", "BayesDel,file=/vep/resources/bayesdel/BayesDel_170824_noAF.GRCh38.gz",
                "--force_overwrite"
            ]

            logging.info("Docker command successfully built")

        elif "37" in genome_build:

            logging.error("GRCh37 not currently supported")
            print("This tool is currently only supporting GRCh38 assembly")
            return

        else:

            logging.error(f"Invalid genome build provided: {genome_build}")
            print(f"Error: genome build not valid {genome_build}")
            return

    except Exception as e:

        logging.exception("Error while constructing Docker command")
        print(f"There was an error: {e}")
        return

    try:

        logging.info("Running VEP Docker command")

        logging.info("Full command:")
        logging.info(" ".join(docker_command))

        result = subprocess.run(
            docker_command,
            text=True,
            capture_output=True
        )

        logging.info(f"VEP finished with return code: {result.returncode}")

        logging.info("----- VEP STDOUT -----")
        logging.info(result.stdout)

        logging.info("----- VEP STDERR -----")
        logging.error(result.stderr)

        if result.returncode != 0:
            logging.error("VEP execution failed")

    except Exception:

        logging.exception("Error occurred while running VEP subprocess")
        raise

    return result, vep_file_path

if __name__ == "__main__":
    #results = vep_wrapper("/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv_minimal_vcf.vcf", 
                            #"GRCh38")
    
    results_test, file_path = vep_wrapper("/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv_minimal_vcf.vcf", 
                            "GRCh38")
    
    
        