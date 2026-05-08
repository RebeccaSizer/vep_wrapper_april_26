"""
Variant Effect Predictor (VEP) wrapper for automated annotation.

This module provides functionality to run Ensembl’s Variant Effect Predictor (VEP)
within a Docker container and generate annotated variant outputs. It constructs
and executes a VEP command based on the specified genome assembly and selected
annotation plugins, enabling reproducible and configurable variant annotation.

The wrapper handles:
    - Input VCF file preparation and path resolution
    - Dynamic construction of the VEP Docker command
    - Optional inclusion of annotation plugins (e.g. REVEL, AlphaMissense,
      BayesDel, SpliceAI, MaxEntScan, dbscSNV)
    - Execution of VEP and capture of stdout/stderr logs
    - Generation of annotated and unannotated output files

Outputs
-------
- Annotated VEP output file (TSV)

Notes
-----
- Requires Docker to be installed and accessible
- Requires local VEP cache and plugin files to be configured in settings
- Designed to integrate with upstream HGVS → VCF pipelines and downstream
  annotation processing steps

Dependencies
------------
- subprocess
- os
- logging
- project-specific settings module

"""

############################################
# import packages needed to run the script #
############################################
import os 
import subprocess
import logging

from modules import settings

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
##############################
# build and call VEP command #
##############################
def vep_wrapper(input_path, plugins, unannotated_file_path):

    logging.info("Starting VEP wrapper")
    logging.info(f"Input path: {input_path}")
    logging.info(f"Genome build: {settings.ASSEMBLY}")
    logging.info(f"Pluggins: {plugins}")

    path_to_file = os.path.dirname(input_path)
    vcf_file_name = os.path.basename(input_path)

    logging.info(f"Resolved directory: {path_to_file}")
    logging.info(f"VCF file name: {vcf_file_name}")

    vep_file_annotated = vcf_file_name.replace(".vcf", "_vep_output_annotated.tsv")
    unannotated_dir = os.path.dirname(unannotated_file_path)
    vep_file_unannotated = os.path.basename(unannotated_file_path)

    vep_file_path_annotated = os.path.join(path_to_file, vep_file_annotated)

    logging.info(f"Annotated output file: {vep_file_annotated}")
    logging.info(f"Unannotated output file: {unannotated_file_path}")

    try:
        #build the docker command for GRCh38
        if "38" in settings.ASSEMBLY:

            logging.info("Building Docker command for VEP execution for build GRCh38")

            docker_command = [
                "docker", "run", "--rm",
                "-v", f"{path_to_file}:/data/",
                "-v", f"{unannotated_dir}:/unannotated/",
                "-v", f"{settings.VEP_BASE}:/vep/",
                "-v", f"{settings.REFERENCE_GRCH38_PATH}:/ref/",
                "swglh/ensembl-vep:86",
                "vep",
                "--tab",
                "-i", f"/data/{vcf_file_name}",
                "-o", f"/data/{vep_file_annotated}",
                "--format", "vcf",
                "--skipped_variants_file", f"/unannotated/{vep_file_unannotated}",
                "--assembly", f"{settings.ASSEMBLY}",
                "--refseq",
                "--offline",
                "--cache",
                "--dir_cache", "/vep/",
                "--cache_version", f"{settings.CACHE_VERSION}",
                "--fork", "16",
                "--fasta", f"/ref/{settings.REFERENCE_GRCH38}",
                "--exclude_predicted",
                "--canonical",
                "--hgvs",
                "--show_ref_allele",
                "--uploaded_allele",
                "--check_existing",
                "--transcript_version",
                "--force_overwrite"
            ]

            if "alphamissense" in plugins:
                docker_command.append("--plugin")
                docker_command.append(f"AlphaMissense,file=/vep/{settings.ALPHA_MISSENSE}")
                logging.info(f"Running alphamissense")

            if "revel" in plugins:
                docker_command.append("--plugin")
                docker_command.append(f"REVEL,file=/vep/{settings.REVEL},no_match=1")
                logging.info(f"Adding to docker command: revel")
                
            if "bayesdel" in plugins:
                docker_command.append("--plugin")
                docker_command.append(f"BayesDel,file=/vep/{settings.BAYESDEL}")
                logging.info(f"Adding to docker command: bayesdel")
                
            if "spliceai" in plugins:
                docker_command.append("--plugin")
                docker_command.append(f"SpliceAI,snv=/vep/{settings.SPLICE_AI_SNV},indel=/vep/{settings.SPLICE_AI_INDEL}")
                logging.info(f"Adding to docker command: spliceai")

            if "maxentscan" in plugins:
                docker_command.append("--plugin")
                docker_command.append(f"MaxEntScan,/vep/{settings.MAXENTSCAN}")
                logging.info(f"Adding to docker command: maxentscan")

            if "dbsc_snv" in plugins:
                docker_command.append("--plugin")
                docker_command.append(f"dbscSNV,/vep/{settings.DBSC_SNV}")
                logging.info(f"Adding to docker command: dbsc_snv")

            logging.info("Docker command successfully built")

        #State error as this software does not currently support GRCh37
        elif "37" in settings.ASSEMBLY:

            logging.error("GRCh37 not currently supported. If you want to run GRCh37, please contact the project contributors")
            return None

        else:

            logging.error(f"Invalid genome build provided: {settings.ASSEMBLY}")
            return None

    except Exception as e:

        logging.exception("Error while constructing Docker command")
        print(f"There was an error: {e}")
        return

    #Use subprocess run to run the docker command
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
    
    #return the path to the annotated file only
    return vep_file_path_annotated

###############
# for testing #
###############
if __name__ == "__main__":
    #results = vep_wrapper("/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv_minimal_vcf.vcf", 
                            #"GRCh38")
    plugins = []
    file_path = vep_wrapper("/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv_minimal_vcf.vcf", 
                            plugins)
