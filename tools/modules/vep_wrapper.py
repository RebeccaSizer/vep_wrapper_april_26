import os 
import subprocess

def vep_commands(input_path, vep_path, ref_path, output_filename_annotated, output_filename_unnanotated):

    input_abs_path = os.path.dirname(input_path)
    print(input_abs_path)
    input_path_file = os.path.abspath(input_path)
    input_file_name = input_path_file.split("/")[-1]
    print(input_file_name)
    vep_abs_path = os.path.abspath(vep_path)
    print(vep_abs_path)
    ref_abs_path = os.path.abspath(ref_path)
    print(ref_abs_path)

    docker_command = ["docker", "run", "-it", "--rm",
        "-v", f"{input_abs_path}/:/data/",
        "-v", f"{vep_abs_path}/:/vep/",
        "-v", f"{ref_abs_path}/:/ref/",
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
        "--everything",
        "--hgvsg",
        "--show_ref_allele", 
        "--uploaded_allele",
        "--check_existing",
        "--transcript_version",
        "--plugin", "AlphaMissense,file=/vep/resources/alphamissense/AlphaMissense_hg38.tsv.gz",
        "--plugin", "REVEL,file=/vep/resources/revel/new_tabbed_revel_grch38.tsv.gz,no_match=1"
        ]

    return docker_command

def run_vep(docker_cmd):

    result = subprocess.run(docker_cmd, text=True, capture_output=True)
    return result

if __name__ == "__main__":
    commands = vep_commands("/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/aparamati/test_variant.txt", 
                        "/data/resources/vep/",
                        "/data/resources/GRCh38_masked_v2_decoy_excludes_GPRIN2_DUSP22_FANCD2/",
                        "output_annotate", "output_unannotate")

    terminal = run_vep(commands)
    print(terminal.stdout)
    print(terminal.stderr)


    
    
        