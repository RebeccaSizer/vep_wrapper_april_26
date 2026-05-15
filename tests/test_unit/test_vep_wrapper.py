import pytest
from unittest.mock import patch, MagicMock
import os

from modules.vep_wrapper import vep_wrapper  # adjust import

@pytest.fixture
def make_vcf(tmp_path):
    def make_vcf():
        fake_vcf = tmp_path / "sample.vcf"
        fake_vcf.write_text(f"##fake VCF content\n#CHROM\tPOS"
                            "\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
                            "\n1\t1\t.\tA\tT\t.\t.\t.\n")
        return fake_vcf
    return make_vcf


def test_vep_wrapper_basic(tmp_path, make_vcf):
    # Input VCF
    input_vcf = make_vcf()

    # Plugins to test
    plugins = ["alphamissense", "revel"]

    # Patch subprocess.run so Docker never actually runs
    mock_result = MagicMock()
    mock_result.returncode = 0
    mock_result.stdout = "VEP completed"
    mock_result.stderr = ""

    with patch("subprocess.run", return_value=mock_result) as mock_run:
        annotated_path = vep_wrapper(str(input_vcf), plugins, "unnanotated")

    # Check the annotated path is correct
    expected_annotated_path = os.path.join(tmp_path, "sample_vep_output_annotated.tsv")
    assert annotated_path == expected_annotated_path

    # Check subprocess.run was called once
    assert mock_run.called
    docker_cmd = mock_run.call_args[0][0]  # first positional argument
    # Ensure plugins were added to the docker command
    docker_cmd_str = " ".join(docker_cmd)
    assert "AlphaMissense" in docker_cmd_str
    assert "REVEL" in docker_cmd_str

#test the genome build
def test_genome_build_is_38(make_vcf):
    vcf_file = make_vcf()

    mock_result = MagicMock()
    mock_result.returncode = 0
    mock_result.stdout = ""
    mock_result.stderr = ""

    # vep_wrapper reads settings.ASSEMBLY (and the other settings
    # constants) directly from modules.vep_wrapper.settings, so the
    # patch target must be that module's binding, not modules.parser.
    with patch("modules.vep_wrapper.settings") as mock_settings:
        mock_settings.ASSEMBLY = "GRCh38"
        mock_settings.VEP_BASE = "/vep"
        mock_settings.REFERENCE_GRCH38_PATH = "/ref"
        mock_settings.REFERENCE_GRCH38 = "ref.fa"
        mock_settings.CACHE_VERSION = "104"

        with patch("subprocess.run", return_value=mock_result) as mock_run:
            result = vep_wrapper(str(vcf_file), plugins=[], unannotated_file_path="unannotated")

    assert result.endswith("_vep_output_annotated.tsv")
    assert mock_run.called  # subprocess SHOULD run

def test_genome_build_37_error(make_vcf):
    
    vcf_file = make_vcf()

    mock_result = MagicMock()

    with patch("modules.vep_wrapper.settings") as mock_settings:
        mock_settings.ASSEMBLY = "GRCh37"

        with patch("subprocess.run", return_value=mock_result) as mock_run:
            result = vep_wrapper(str(vcf_file), plugins=[], unannotated_file_path="unnanotated")

    assert result is None
    assert not mock_run.called  # subprocess SHOULD NOT run

def test_genome_build_invalid_error(make_vcf):
    
    vcf_file = make_vcf()

    mock_result = MagicMock()
    
    with patch("modules.vep_wrapper.settings") as mock_settings:
        mock_settings.ASSEMBLY = "GRCh36"

        with patch("subprocess.run", return_value=mock_result) as mock_run:
            result  = vep_wrapper(str(vcf_file), plugins=[], unannotated_file_path="unnanotated")

    assert result is None
    assert not mock_run.called  # subprocess SHOULD NOT run

def test_plugins_in_vep_cmd(make_vcf):

    vcf_file = make_vcf()

    mock_result = MagicMock
    mock_result.returncode = 0
    mock_result.stdout = ""
    mock_result.stderr = ""

    plugins_to_test = ["alphamissense", "revel", "bayesdel", "spliceai", "maxentscan", "dbsc_snv"]

    with patch("subprocess.run", return_value=mock_result) as mock_run:
        vep_wrapper(str(vcf_file), plugins=plugins_to_test, unannotated_file_path="unannotated")

     # Grab the actual command used in subprocess.run
    actual_command = mock_run.call_args[0][0]

    # Now assert that each plugin is in the command
    assert "--plugin" in actual_command
    assert any("AlphaMissense" in arg for arg in actual_command)
    assert any("REVEL" in arg for arg in actual_command)
    assert any("BayesDel" in arg for arg in actual_command)
    assert any("SpliceAI" in arg for arg in actual_command)
    assert any("MaxEntScan" in arg for arg in actual_command)
    assert any("dbscSNV" in arg for arg in actual_command)