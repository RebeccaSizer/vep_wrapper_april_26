Here is the vep command I want to run within the docker: 

docker run -it --rm \
-v /data/resources/vep/:/data/ \
-v /data/resources/GRCh38_masked_v2_decoy_excludes_GPRIN2_DUSP22_FANCD2/:/ref/ \
swglh/ensembl-vep:86

vep \
--tab \
--input_file data/dummy.vcf \
--output_file /data/output.txt \
--format vcf \
--skipped_variants_file /data/unnanotated.txt \
--assembly GRCh38 \
--refseq \
--offline \
--cache \
--dir_cache /data --cache_version 111 \
--fork 16 \
--fasta /ref/GRCh38_masked_v2_decoy_excludes_GPRIN2_DUSP22_FANCD2.fa \
--exclude_predicted \
--everything \
--hgvsg \
--show_ref_allele \
--uploaded_allele \
--check_existing \
--transcript_version \
--plugin AlphaMissense,file=/data/resources/alphamissense/AlphaMissense_hg38.tsv.gz  \
--plugin REVEL,file=/data/resources/revel/new_tabbed_revel_grch38.tsv.gz,no_match=1 \
--plugin BayesDel,file=/data/resources/bayesdel/BayesDel_170824_noAF.GRCh38.gz 

This now works in a docker but get errors for revel, bayesdel and alphamissense saying cannot find 

Why can I not find them? - try the following to problem solve;

docker run -it --rm -v /data/resources/vep/:/vep/ swglh/ensembl-vep:86


Working command: 
docker_command = ["docker", "run", "-it", "--rm",
        "-v", f"{input_abs_path}:/data/",
        "-v", f"{vep_abs_path}:/vep/",
        "-v", f"{ref_abs_path}:/ref/",
        "swglh/ensembl-vep:86",
        "vep",
        "--tab",
        "-i", f"/data/{input_file_name}", 
        "-o", f"/data/output/{output_filename_annotated}",
        "--format", "vcf", 
        "--skipped_variants_file", f"/data/output/{output_filename_unnanotated}",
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
        "--plugin", "REVEL,file=/vep/resources/revel/new_tabbed_revel_grch38.tsv.gz,no_match=1",
        "--plugin", "BayesDel,file=/vep/resources/bayesdel/BayesDel_170824_noAF.GRCh38.gz"
        ]


## 04 March 2026
- Writing the VV command that turns the NM number and change to NC and c. 

Script:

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

                else:
                
                    print(var)
                    unannotated.write(f"Variant {var} not a SNP and cannot be annotated")
            
        new_file.close()
        unannotated.close()
    transcript_file.close()

# changes
- to make this script run successfully I needed to import a time module and sleep the 
process for 0.5 seconds per variant as the API has a limit on how many responses you can send per
second 

# script for creating a vcf
- wrote this script, it is located as a function within transcript_to_genomic.py


## 05 March 2026
- I added logging and error handling to parser script (csv_to_variants function)
- I added logging to the vep_wrapper script
- I added logging to the transcript_to genomic.py script 
- wrote a script that makes a minimal vcf from the genomic coordinates
- the function that writes to a minimal vcf now sorts the vcf too so that it can be used in vep 
- Wrote a script to take all the functions and run them together 
- Changed the scripts so that they return the file path so that can easily be passed between the functions 

# To-do
- I need to work out how to take the annotated vep file and use these annotations to add them back to the csv 
- there is a function in parser.py where I am working on this but its not currently working 
- I need to read into the sorting method I have used more
- I need to change the vep_wrapper function so that the output file name is a .tsv not a .vcf - DONE 09MARCH26


## 09 March 2026
