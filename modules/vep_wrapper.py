"""Variant Effect Predictor (VEP) wrapper for automated annotation.

Runs Ensembl's Variant Effect Predictor inside a Docker container and
produces annotated variant outputs. The wrapper constructs a VEP
command from the configured genome assembly and the selected plugins,
giving reproducible and configurable annotation.

The wrapper handles:

- Input VCF file preparation and path resolution.
- Dynamic construction of the VEP Docker command.
- Optional inclusion of annotation plugins (REVEL, AlphaMissense,
  BayesDel, SpliceAI, MaxEntScan, dbscSNV).
- Execution of VEP and capture of stdout/stderr to the log.
- Generation of annotated and unannotated output files.

Outputs
-------
- Annotated VEP output file (TSV).
- Unannotated (skipped) variants written to the path supplied by the
  caller.

Notes
-----
- Requires Docker installed and accessible from the host.
- Requires the local VEP cache and plugin files to be configured via
  the project ``settings`` module.
- Designed to integrate with upstream HGVS → VCF pipelines and
  downstream annotation processing.

Dependencies
------------
- project-specific ``settings`` module
"""

import os
import subprocess
import logging

from modules import settings


logging.basicConfig(
    level=logging.DEBUG,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("variant_conversion.log"),
        logging.StreamHandler()
    ]
)


def vep_wrapper(input_path, plugins, unannotated_file_path):
    """Run Ensembl VEP inside a Docker container against a VCF input.

    Builds a Docker invocation of ``swglh/ensembl-vep:86`` with the
    requested plugins enabled, runs it via :func:`subprocess.run`, and
    captures stdout / stderr to the log. The output TSV path is derived
    from ``input_path`` by replacing the ``.vcf`` extension with
    ``_vep_output_annotated.tsv``.

    GRCh37 is recognised but not supported: a call with a GRCh37
    assembly will log an error and return ``None``.

    Args:
        input_path: Path to the input VCF file. The containing
            directory is mounted into the container as ``/data/``.
        plugins: Iterable of plugin names to enable. Recognised values:
            ``"alphamissense"``, ``"revel"``, ``"bayesdel"``,
            ``"spliceai"``, ``"maxentscan"``, ``"dbsc_snv"``. Other
            values are ignored.
        unannotated_file_path: Path used in logging to identify where
            skipped variants will end up. (The actual file is written
            by VEP into the same directory as the annotated output, via
            the ``--skipped_variants_file`` option.)

    Returns:
        str | None: Path to the annotated TSV output file on success,
        or ``None`` if the configured assembly is unsupported or the
        Docker command could not be constructed.

    Raises:
        Exception: Re-raises any exception encountered while running
            the VEP subprocess, after logging it.
    """
    logging.info("Starting VEP wrapper")
    logging.info(f"Input path: {input_path}")
    logging.info(f"Genome build: {settings.ASSEMBLY}")
    logging.info(f"Plugins: {plugins}")

    path_to_file = os.path.dirname(input_path)
    vcf_file_name = os.path.basename(input_path)

    logging.info(f"Resolved directory: {path_to_file}")
    logging.info(f"VCF file name: {vcf_file_name}")

    vep_file_annotated = vcf_file_name.replace(".vcf", "_vep_output_annotated.tsv")
    vep_file_unannotated = vcf_file_name.replace(".vcf", "_vep_output_unannotated.tsv")

    vep_file_path_annotated = os.path.join(path_to_file, vep_file_annotated)

    logging.info(f"Annotated output file: {vep_file_annotated}")
    logging.info(f"Unannotated output file: {unannotated_file_path}")

    try:
        if "38" in settings.ASSEMBLY:

            logging.info("Building Docker command for VEP execution for build GRCh38")

            docker_command = [
                "docker", "run", "--rm",
                "-v", f"{path_to_file}:/data/",
                "-v", f"{settings.VEP_BASE}:/vep/",
                "-v", f"{settings.REFERENCE_GRCH38_PATH}:/ref/",
                "swglh/ensembl-vep:86",
                "vep",
                "--tab",
                "-i", f"/data/{vcf_file_name}",
                "-o", f"/data/{vep_file_annotated}",
                "--format", "vcf",
                "--skipped_variants_file", f"/data/{vep_file_unannotated}",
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

            # Append plugin flags for each requested plugin. Unknown
            # names are silently skipped.
            if "alphamissense" in plugins:
                docker_command.append("--plugin")
                docker_command.append(f"AlphaMissense,file=/vep/{settings.ALPHA_MISSENSE}")
                logging.info("Adding to docker command: alphamissense")

            if "revel" in plugins:
                docker_command.append("--plugin")
                docker_command.append(f"REVEL,file=/vep/{settings.REVEL},no_match=1")
                logging.info("Adding to docker command: revel")

            if "bayesdel" in plugins:
                docker_command.append("--plugin")
                docker_command.append(f"BayesDel,file=/vep/{settings.BAYESDEL}")
                logging.info("Adding to docker command: bayesdel")

            if "spliceai" in plugins:
                docker_command.append("--plugin")
                docker_command.append(
                    f"SpliceAI,snv=/vep/{settings.SPLICE_AI_SNV},"
                    f"indel=/vep/{settings.SPLICE_AI_INDEL}"
                )
                logging.info("Adding to docker command: spliceai")

            if "maxentscan" in plugins:
                docker_command.append("--plugin")
                docker_command.append(f"MaxEntScan,/vep/{settings.MAXENTSCAN}")
                logging.info("Adding to docker command: maxentscan")

            if "dbsc_snv" in plugins:
                docker_command.append("--plugin")
                docker_command.append(f"dbscSNV,/vep/{settings.DBSC_SNV}")
                logging.info("Adding to docker command: dbsc_snv")

            logging.info("Docker command successfully built")

        elif "37" in settings.ASSEMBLY:
            # GRCh37 is recognised but not currently supported.
            logging.error(
                "GRCh37 not currently supported. If you want to run "
                "GRCh37, please contact the project contributors"
            )
            return None

        else:
            logging.error(f"Invalid genome build provided: {settings.ASSEMBLY}")
            return None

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

    return vep_file_path_annotated


if __name__ == "__main__":
    plugins = []
    file_path = vep_wrapper(
        "/data/dev/beckys/beckys/software_engineering/vep_wrapper/data/"
        "PKD1_variants_with_codes_from_uv_minimal_vcf.vcf",
        plugins,
        unannotated_file_path="",
    )