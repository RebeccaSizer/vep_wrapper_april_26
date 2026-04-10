# VEP Wrapper 
### Version 1.0
A Python-based pipeline for converting HGVS variants to genomic coordinates, generating VCF files, and annotating variants using Ensembl’s Variant Effect Predictor (VEP).

## Description
This project provides an end-to-end workflow for variant annotation:

### HGVS → Genomic conversion (optional)
Uses the VariantValidator API to convert transcript-level HGVS variants (e.g. NM_...:c.) into genomic coordinates. 

### Genomic → VCF
Formats variants into a valid VCF file.

### VEP Annotation
Runs Ensembl VEP in a Docker container to annotate variants with functional and predictive scores.

### Post-processing
Parses VEP output and merges annotations into a structured dataframe.

## Features
- Supports transcript (NM_*) and genomic (NC_*) HGVS variants
- Automated VCF generation
- Docker-based VEP execution for reproducibility
- Plugin support:
    - REVEL
    - AlphaMissense
    - BayesDel
    - SpliceAI
    - MaxEntScan
    - dbscSNV
- Robust logging and error handling
- Modular design for testing and extension

## Project Structure

```
vep_wrapper/
│
├── modules/
│   ├── settings.py            # Configuration (paths, assembly, plugins)
│   ├── parser.py              # CSV parsing + annotation logic
│   ├── transcript_to_genomic.py  # HGVS → genomic + VCF
│   └── vep_wrapper.py         # VEP execution
│
├── tests/
│   └── test_unit/             # Pytest unit tests
│
├── data/                      # Example input/output files
├── tmp_dir/                   # Temporary VCF output     
├── variant_annotation.py      # Main script running all steps.        
└── README.md
```

## Installation
### Clone the Repository

```bash
git clone https://gitlab.com/RebeccaSizer/vep_wrapper
cd vep_wrapper
```

### Create Environment
```bash
python3 -m venv venv
source venv/bin/activate
```

### Install dependencies
```bash
pip install requirements.txt
```

### Ensure Docker is installed
```bash
docker --version
```

## Usage
The pipeline is executed via the main script:

```bash
python variant_annotation.py [OPTIONS]
```

### Required arguments
```

Flag                        | Description
-----------------------------------------------------------------------------------------------------------
-i, --input                 | Input file containing HGVS variants (CSV or list format)
-o, --output                | Output file path for annotated variants
-u, --unannotated_file      | Output file for unannotated/failed variants

### Optional arguments

Flag                        | Description
-----------------------------------------------------------------------------------------------------------
-p, --plugins               | VEP plugins to include (e.g. revel, bayesdel, spliceai, maxentscan, dbsc_snv)
-n, --no_parser             | Skip CSV parsing if input already contains list of HGVS variants
-k, --keep_tmp              | Keep temporary files generated during the pipeline
```
### Basic run

```bash
python variant_annotation.py \
    -i variants.csv \
    -o annotated_variants.csv \
    -u failed_variants.csv
```

### With plugins 

```bash
python variant_annotation.py \
    -i variants.csv \
    -o annotated_variants.csv \
    -u failed_variants.csv \
    -p revel spliceai
```
### Help

```bash
python variant_annotation.py --help
```
## Testing 
vep_wrapper includes a comprehensive suite of unit tests to ensure reliability and correctness.

`pytest` and `pytest-cov` are installed as part of the environment setup. Pytest conducts unit tests while pytest-cov calculates the percentage of code that is being tested by the pytests.

To run all tests with coverage:

```bash
pytest tests --cov=.
```
The output from pytest-cov is shown below:
```bash
Name                                            Stmts   Miss  Cover
-------------------------------------------------------------------
modules/__init__.py                                 0      0   100%
modules/parser.py                                 136     32    76%
modules/settings.py                                15      0   100%
modules/transcript_to_genomic.py                   87     21    76%
modules/vep_wrapper.py                             76     10    87%
variant_annotation.py                              38     38     0%
-------------------------------------------------------------------
TOTAL                                             571    115    80%
-------------------------------------------------------------------

========================= 17 passed in 1.04s ======================
```

## Support
If you encounter any issues or have questions about the pipeline, please:
- Open an issue in the repository issue tracker
- Contact the author directly if this is part of an internal project or assessment

When reporting an issue, please include:
- A description of the problem
- Input data (if possible)
- Full error message/log output

## Roadmap
Planned improvements for furture development:
- Support for GRCh37 genome assembly
- Improved handling of multi-transcript variants
- Selection of canonical transcripts or highest-impact annotations
- Parallelisation of VariantValidator API requests for improved performance
- Enhanced filtering and prioritisation of annotation scores
- Improved handling of non-numeric chromosomes (e.g. X, Y, MT)
- Packaging the tool as an installable CLI (e.g. via pip)

## Contributing
Contributions are welcome, particularly for:
- Bug fixes
- Performance improvements
- Additional annotation support
- Code refactoring and test coverage

## Authors and acknowledgment
### Rebecca Sizer
This project was completed as part of the Software Engineering module at the NBT SWGLH during the NHS Scientist Training Programme.

Special thanks to:
- Colleges and mentors, especially Egle Girdenyte for supervising this project
- The developers of:
    - VariantValidator
    - Ensembl VEP
    - Associated annotation plugins 

## License
This project is currently not licensed for external distribution

## Project status
This project is under active development as part of a training programme.

Future improvements and refinements are ongoing, particularly in:
- Performance optimisation
- Annotation accuracy
- Pipeline robustness