# install packages

def parser(file_path,config):
    :
    """
    Parse and validate a VCF file for downstream VEP annotation.

    This function accepts the path to a Variant Call Format (VCF) file,
    performs structured validation at the file, header, and variant level,
    and returns a collection of validated variant records suitable for
    transformation into VEP-compatible input.

    Validation includes:
        - File existence and readability checks
        - Verification of required VCF header columns
        - Chromosome, position, REF, and ALT field validation
        - Optional genome build consistency checks
        - Detection of malformed or corrupted records

    Variants are streamed line-by-line to support large files without
    excessive memory usage. Invalid records will raise a descriptive
    exception (strict mode) or be logged and skipped (if configured).

    Parameters
    ----------
    file_path : str
        Absolute or relative path to the input VCF file. May be
        uncompressed (.vcf) or compressed (.vcf.gz).

    config : dict
        Configuration parameters controlling parsing behaviour,
        including genome build, strict/lenient mode, and
        multi-allelic handling.

    Returns
    -------
    list
        A list of validated and structured variant records ready
        for downstream processing or VEP command construction.

    Raises
    ------
    FileNotFoundError
        If the specified file does not exist.

    ValueError
        If the file format is invalid or required VCF fields
        are missing.

    RuntimeError
        If parsing fails due to corrupted content or
        unrecoverable validation errors.

    Notes
    -----
    - The original input file is never modified.
    - All parsing steps should be logged to support reproducibility
      and auditability in clinical workflows.
    - Deterministic processing ensures consistent outputs when
      executed on identical inputs and configuration.
      """

    variant_list = []
    line_number = 0
    skip_number = 0
    pased_number = 0 
    filename = file.split('/')[-1]

    