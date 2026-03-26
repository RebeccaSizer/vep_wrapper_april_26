import pytest
from unittest.mock import patch, MagicMock
import pandas as pd
import os

from modules.transcript_to_genomic import hgvs_vv, genomic_to_vcf

@pytest.fixture
def make_list():
    variants = ["NM_001009944.2:c.965C>T"]  
    return variants 

@pytest.fixture
def make_vv_response():

    example_vv_response_df =pd.DataFrame({
        "gene_symbol":["PKD1"],
        "transcript": ["NM_001009944.2:c.965C>T"],
        "genomic_location":["NC_000016.10:g.2118027G>A"],
        "chrom": ["16"],
        "pos": ["2118027"],
        "ref": ["G"],
        "alt": ["A"]
    })
        
    return example_vv_response_df

@pytest.fixture 
def make_vcf():
    def make_vcf():
        fake_vcf = tmp_path / "sample.vcf"
        fake_vcf.write_text(f"##fake VCF content\n#CHROM\tPOS"
                            "\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
                            "\n16\t2118027\t.\tG\tA\t.\t.\t.\n")
        return fake_vcf
    return make_vcf


def test_hgvs_vv(make_vv_response, make_list):
    
    fake_vv_response = make_vv_response
    list_of_variants = make_list

    response = hgvs_vv(list_of_variants)
 
    pd.testing.assert_frame_equal(fake_vv_response, response, check_dtype=False)


def test_genomic_to_vcf(make_vv_response, tmp_path):

    response = genomic_to_vcf(make_vv_response)
    os.chdir(tmp_path)

    assert response.endswith("sorted_vcf.vcf")

    with open(response, "r") as f:
        lines = f.readlines()
    
    assert lines[0].strip() == "##fileformat=VCFv4.2"
    assert lines[1].strip() == "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"

    # Variant lines (should be sorted by chrom then pos)
    expected_line = ["16\t2118027\t.\tG\tA\t.\t.\t.\n"]
    assert lines[2:] == expected_line


def mock_vv_response():

    mock_api_response = {
        "NM_001009944.2:c.965C>T": {
            "gene_symbol": "PKD1",
            "primary_assembly_loci": {
                "grch38": {
                    "vcf": {"chr": "16", "pos": "2118027", "ref": "G", "alt": "A"},
                    "hgvs_genomic_description": "NC_000016.10:g.2118027G>A"
                }
            }
        }
    }

    mock_result = MagicMock()
    mock_result.returncode = 0
    mock_resp.json.return_value = mock_api_response
    mock_get.return_value = mock_resp

    df = hgvs_vv(["NM_001009944.2:c.965C>T"])
    assert df.shape[0] == 1
    assert list(df.columns) == ["gene_symbol", "transcript", "genomic_location", "chrom", "pos", "ref", "alt"]
    assert df["gene_symbol"].iloc[0] == "PKD1"