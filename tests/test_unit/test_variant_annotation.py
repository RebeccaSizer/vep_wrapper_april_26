import pytest
import pandas as pd
from unittest.mock import patch

from variant_annotation import run_vep_pipeline


@patch("variant_annotation.csv_annotation")
@patch("variant_annotation.vep_wrapper")
@patch("variant_annotation.genomic_to_vcf")
@patch("variant_annotation.hgvs_vv")
@patch("variant_annotation.read_variants")
def test_run_pipeline_no_parser_true(
    mock_read_variants,
    mock_hgvs_vv,
    mock_genomic_to_vcf,
    mock_vep_wrapper,
    mock_csv_annotation
):
    mock_read_variants.return_value = ["NM_1:c.1A>T"]
    # hgvs_vv returns a DataFrame; the orchestrator now checks .empty
    # to fail fast on VV outages, so the mock must mimic that contract.
    mock_hgvs_vv.return_value = pd.DataFrame({"transcript": ["NM_1:c.1A>T"]})
    mock_genomic_to_vcf.return_value = "file.vcf"
    mock_vep_wrapper.return_value = "vep.txt"
    mock_csv_annotation.return_value = "output.csv"

    result = run_vep_pipeline(
        input_file="data/test.txt",
        output_file_path="out.csv",
        unannotated_file_path="unannotated.csv",
        plugins=[],
        no_parser=True,
        keep_tmp=True,
        skip_uv=True,
    )

    mock_read_variants.assert_called_once_with("data/test.txt")
    mock_hgvs_vv.assert_called_once()
    assert result == "out.csv"


@patch("variant_annotation.csv_annotation")
@patch("variant_annotation.vep_wrapper")
@patch("variant_annotation.genomic_to_vcf")
@patch("variant_annotation.hgvs_vv")
@patch("variant_annotation.csv_to_variants")
def test_run_pipeline_with_parser(
    mock_csv_to_variants,
    mock_hgvs_vv,
    mock_genomic_to_vcf,
    mock_vep_wrapper,
    mock_csv_annotation
):
    mock_csv_to_variants.return_value = ["NM_1:c.1A>T"]
    mock_hgvs_vv.return_value = pd.DataFrame({"transcript": ["NM_1:c.1A>T"]})
    mock_genomic_to_vcf.return_value = "file.vcf"
    mock_vep_wrapper.return_value = "vep.txt"
    mock_csv_annotation.return_value = "output.csv"

    result = run_vep_pipeline(
        input_file="data/test_file.csv",
        output_file_path="out.csv",
        unannotated_file_path="unannotated.csv",
        plugins=[],
        no_parser=False,
        keep_tmp=True,
        skip_uv=True,
    )

    mock_csv_to_variants.assert_called_once()
    mock_hgvs_vv.assert_called_once()
    assert result == "out.csv"


@patch("variant_annotation.csv_annotation")
@patch("variant_annotation.vep_wrapper")
@patch("variant_annotation.genomic_to_vcf")
@patch("variant_annotation.hgvs_vv")
@patch("variant_annotation.csv_to_variants")
def test_run_pipeline_with_plugins(
    mock_csv_to_variants,
    mock_hgvs_vv,
    mock_genomic_to_vcf,
    mock_vep_wrapper,
    mock_csv_annotation
):
    mock_csv_to_variants.return_value = ["NM_1:c.1A>T"]
    mock_hgvs_vv.return_value = pd.DataFrame({"transcript": ["NM_1:c.1A>T"]})
    mock_genomic_to_vcf.return_value = "file.vcf"
    mock_vep_wrapper.return_value = "vep.txt"
    mock_csv_annotation.return_value = "output.csv"

    result = run_vep_pipeline(
        input_file="data/test_file.csv",
        output_file_path="out.csv",
        unannotated_file_path="unannotated.csv",
        plugins=["revel", "alphamissense", "bayesdel", "maxentscan", "spliceai", "dbsc_snv"],
        no_parser=False,
        keep_tmp=True,
        skip_uv=True,
    )

    mock_csv_to_variants.assert_called_once()
    mock_hgvs_vv.assert_called_once()
    assert result == "out.csv"