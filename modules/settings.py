#####################
# DOCKER CONTAINERS #
#####################
VEP_CONTAINER = "swglh/ensembl-vep:86"

########################################
# VEP RESOURCES - relative to VEP_BASE #
########################################
VEP_BASE = "/data/resources/vep/"
ASSEMBLY = "GRCh38"
CACHE_VERSION = "111"
ALPHA_MISSENSE = "resources/alphamissense/AlphaMissense_hg38.tsv.gz"
BAYESDEL = "resources/bayesdel/BayesDel_170824_noAF.GRCh38.gz"
REVEL = "resources/revel/new_tabbed_revel_grch38.tsv.gz"
SPLICE_AI_SNV = "resources/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICE_AI_INDEL = "resources/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"
MAXENTSCAN = "resources/maxentscan/fordownload"
DBSC_SNV = "resources/dbscsnv/dbscSNV1.1_GRCh38.txt.gz"
DUMMY_VCF = "dummy.vcf"

#####################
# GENOME REFERENCES #
#####################
REFERENCE_GRCH38_PATH = "/data/resources/GRCh38_masked_v2_decoy_excludes_GPRIN2_DUSP22_FANCD2/"
REFERENCE_GRCH38 = "GRCh38_masked_v2_decoy_excludes_GPRIN2_DUSP22_FANCD2.fa"

####################################
# PATH TO CSV FILE BEING ANNOTATED #
####################################
PATH_TO_FILE = "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/PKD1_variants_with_codes_from_uv.csv"



