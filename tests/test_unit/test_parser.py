import pytest 
import pandas as pd
from unittest.mock import patch

from modules.parser import csv_to_variants, vep_parser, csv_annotation, splice_ai_parser

####################################
# tests for csv_to variant         #
####################################

@pytest.fixture
def make_tsv(tmp_path):
    def _make(dataframe):
        file_path = tmp_path / "test.tsv"
        dataframe.to_csv(file_path, sep="\t", index=False)
        return file_path
    return _make

class TestCsvToVariants:

    # test the basic function of the csv_to_variants function for missense variants 
    def test_basic_variants(self, make_tsv):
        # Create a fake TSV file
        data = pd.DataFrame({
            "transcript": ["NM_001", "NM_002"],
            "c. nomenclature": ["c.123A_T", "c.456G_C"]
        })

        file_path = make_tsv(data)
        result = csv_to_variants(file_path)

        assert result == ["NM_001:c.123A>T", "NM_002:c.456G>C"]

    #test a deletion variant
    def test_structural_variants(self, make_tsv):
        data = pd.DataFrame({
            "transcript": ["NM_001"],
            "c. nomenclature": ["c.123_125del"]
        })

        file_path = make_tsv(data)
        result = csv_to_variants(file_path)

        assert result == ["NM_001:c.123_125del"]

    #test that the _ is not modified to >, and that the function works for delins
    def test_delins_not_modified(self, make_tsv):
        data = pd.DataFrame({
            "transcript": ["NM_001"],
            "c. nomenclature": ["c.123_125delinsAA"]
        })

        file_path = make_tsv(data)
        result = csv_to_variants(file_path)

        assert result == ["NM_001:c.123_125delinsAA"]

    
    #check if the transcript name changes that it still works as long as it contains "transcript"
    def test_flexible_column_names(self, make_tsv):
        data = pd.DataFrame({
            "transcript_id": ["NM_001"],
            "c. nomenclature": ["c.123A_T"]
        })

        file_path = make_tsv(data)
        result = csv_to_variants(file_path)

        assert result == ["NM_001:c.123A>T"]

    # test that an exception is raised if one of the columns is missing 
    def test_missing_columns(self, make_tsv):
        data = pd.DataFrame({
            "wrong_col": ["NM_001"],
            "another_wrong": ["c.123A_T"]
        })

        file_path = make_tsv(data)
        data.to_csv(file_path, sep="\t", index=False)

        with pytest.raises(Exception):
            csv_to_variants(file_path)

    #test that an empty list is produced if no transcripts or nomenclature present
    def test_empty_file(self, tmp_path):
        data = pd.DataFrame(columns=["transcript", "c. nomenclature"])

        file_path = tmp_path / "test.tsv"
        data.to_csv(file_path, sep="\t", index=False)

        result = csv_to_variants(file_path)

        assert result == []
    
#############################
# test vep_parser           #
#############################

@pytest.fixture
def make_vcf(tmp_path):
    def _make_vcf(lines):
        file_path = tmp_path / "test.vep"
        file_path.write_text("\n".join(lines))
        return file_path
    return _make_vcf


class TestVepParser:
    def test_remove_meta_data(self, make_vcf):
        lines = [
            "##meta_data1",
            "##meta_data2",
            "#CHROM\tPOS\tID\tREF\tALT",
            "1\t12345\trs1\tA\tG",
            "1\t67890\trs2\tT\tC"
        ]

        file_path = make_vcf(lines)
        result_path = vep_parser(str(file_path))

        content_after = file_path.read_text().splitlines()

        expected = [
            "#CHROM\tPOS\tID\tREF\tALT",
            "1\t12345\trs1\tA\tG",
            "1\t67890\trs2\tT\tC"
        ]

        assert content_after == expected
        assert result_path == str(file_path)
    
    #test the exception if an empty vcf is provide
    def test_empty_vcf(self, make_vcf):
        lines = []

        file_path = make_vcf(lines)

        with pytest.raises(ValueError, match="No valid lines found"):
            vep_parser(str(file_path))


#########################################
# tests for csv_annotation
#########################################

@pytest.fixture
def make_vep_csv(tmp_path):
    def _make_vep_csv(columns, rows):
        file_path = tmp_path / "test_vep.csv"#
        df = pd.DataFrame(rows, columns=columns)
        df.to_csv(file_path, sep="\t", index=False)
        return file_path
    return _make_vep_csv

class TestCsvAnnotation():
    def test_csv_annotation_basic(self, tmp_path, make_vep_csv):

        columns = ["HGVSc", "REVEL", "BayesDel", "am_classification", "am_pathogenicity"]
        rows = [["NM_001:c.123A>G", 0.5, 0.2, "class1", 0.8],
        ["NM_001:c.456T>C", 0.7, 0.4, "class2", 0.6]
        ]

        vep_file = make_vep_csv(columns, rows)

        # Sample vv_df
        vv_df = pd.DataFrame({
            "transcript": ["NM_001:c.123A>G", "NM_001:c.456T>C"]
        })

        plugins = ["revel", "bayesdel", "alphamissense"]
        output_file = tmp_path / "annotated.csv"
        
        # Call the function
        csv_annotation(str(vep_file), vv_df, plugins, str(output_file))
        annotated = pd.read_csv(output_file)

        assert "REVEL" in annotated.columns
        assert "BayesDel" in annotated.columns
        # csv_annotation renames am_pathogenicity -> AlphaMissense and adds
        # a derived AlphaMissense_prediction column from the in-silico
        # classifier. The original am_classification column from the VEP
        # output is not carried through to the annotated CSV.
        assert "AlphaMissense" in annotated.columns
        assert "AlphaMissense_prediction" in annotated.columns

        # Check that rows match
        assert annotated.shape[0] == 2

    #test the splice AI parser for the vep output
    def test_splice_ai_parser(self):
        df = pd.DataFrame({
            "transcript": ["NM_123", "NM_456"],
            "SpliceAI_pred": ["GENE|0|0|0|0|0|0|0|0", "GENE|1|0|1|0|1|0|1|0"]
        })

        df_parsed = splice_ai_parser(df)

        expected_cols = [
            "SYMBOL",
            "Splice_AI_DS_acceptor_gain",
            "Splice_AI_DS_acceptor_loss",
            "Splice_AI_DS_donor_gain",
            "Splice_AI_DS_donor_loss",
            "Splice_AI_DP_acceptor_gain",
            "Splice_AI_DP_acceptor_loss",
            "Splice_AI_DP_donor_gain",
            "Splice_AI_DP_donor_loss"
        ]

        for col in expected_cols:
            assert col in df_parsed.columns

        # Check that splitting works correctly
        assert df_parsed.loc[0, "Splice_AI_DS_acceptor_gain"] == "0"
        assert df_parsed.loc[1, "Splice_AI_DP_donor_gain"] == "1"