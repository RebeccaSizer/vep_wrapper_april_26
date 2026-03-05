import os 
import subprocess

def vep_wrapper(input_path, output_filename_annotated, output_filename_unnanotated, genome_build:str):

    input_abs_path = os.path.dirname(input_path) + "/"
    print(input_abs_path)
    input_path_file = os.path.abspath(input_path)
    input_file_name = input_path_file.split("/")[-1]
    print(input_file_name)
    
    try:
        if "38" in genome_build:
                
            vep_path = "/data/resources/vep/"
            vep_abs_path = os.path.abspath(vep_path)
            ref_path = "/data/resources/GRCh38_masked_v2_decoy_excludes_GPRIN2_DUSP22_FANCD2/"
            ref_abs_path = os.path.abspath(ref_path)

            #look at command - look for csv output 
            docker_command = ["docker", "run", "-it", "--rm",
                "-v", f"{input_abs_path}:/data/",
                "-v", f"{vep_abs_path}:/vep/",
                "-v", f"{ref_abs_path}:/ref/",
                "swglh/ensembl-vep:86",
                "vep",
                "--tab",
                "-i", f"/data/{input_file_name}", 
                "-o", f"/data/{output_filename_annotated}",
                "--format", "vcf", 
                "--skipped_variants_file", f"/data/{output_filename_unnanotated}",
                "--assembly", "GRCh38",
                "--refseq",
                "--offline",
                "--cache",
                "--dir_cache","/vep/","--cache_version","111", 
                "--fork", "16",
                "--fasta", "/ref/GRCh38_masked_v2_decoy_excludes_GPRIN2_DUSP22_FANCD2.fa",
                "--exclude_predicted",
                "--show_ref_allele", 
                "--uploaded_allele",
                "--check_existing",
                "--transcript_version",
                "--plugin", "AlphaMissense,file=/vep/resources/alphamissense/AlphaMissense_hg38.tsv.gz",
                "--plugin", "REVEL,file=/vep/resources/revel/new_tabbed_revel_grch38.tsv.gz,no_match=1",
                "--plugin", "BayesDel,file=/vep/resources/bayesdel/BayesDel_170824_noAF.GRCh38.gz"
                ]

        elif "37" in genome_build:
            print("genome 37 selected")

        else:
            print(f"Error: genome build not valid {genome_build}")
            return

    except Exception as e:
        print(f"There was an error: {e}")

    result = subprocess.run(docker_command, text=True, capture_output=True)
    return result

if __name__ == "__main__":
    results = vep_wrapper("/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/VEP.vcf", 
                        "output_annotate", "output_unannotate", "GRCh38")

    print(results.stderr)
    print(results.stdout)
    
    
        