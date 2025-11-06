# REGENIE to ldsc .sumstats Converter

A Python tool to convert REGENIE GWAS output files to the ldsc (LD Score regression) `.sumstats` format with RSid annotation from dbSNP.

## Table of Contents
- [Overview](#overview)
- [Features](#features)
- [Requirements](#requirements)
- [Installation](#installation)
- [Usage](#usage)
- [Input Files](#input-files)
- [Output Files](#output-files)
- [Examples](#examples)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)

## Overview

This tool processes REGENIE association results and annotates variants with RSids from dbSNP, then converts the data to the standardized ldsc `.sumstats` format required for LD Score regression analysis.

Developed at McGill University's Audrey Lab for streamlining GWAS analysis workflows.

The ldsc `.sumstats` format requires six essential pieces of information for each SNP:
1. **SNP** - Unique identifier (rs number)
2. **A1** - Allele 1 (effect allele)
3. **A2** - Allele 2 (non-effect allele)
4. **N** - Sample size
5. **P** - P-value
6. **BETA** - Signed summary statistic

## Features

- ✅ Annotates variants with RSids from dbSNP using Chr:Pos:Ref:Alt matching
- ✅ Converts NCBI chromosome names (NC_000001.11) to standard format (1, 2, ..., X, Y, MT)
- ✅ Handles multiple file formats (.txt, .gz, .tar.gz)
- ✅ Generates three output formats: TSV, CSV, and gzipped (for ldsc)
- ✅ Filters variants without RSid annotation
- ✅ Provides detailed statistics and progress reporting
- ✅ Optimized for large-scale GWAS data

## Requirements

- Python 3.6 or higher
- pandas
- gzip (standard library)
- tarfile (standard library)
- argparse (standard library)

### Installing pandas

```bash
# Using pip
pip install pandas

# Using conda
conda install pandas

# On Compute Canada clusters
module load python/3.11
pip install --no-index pandas
```

## Installation

1. Download the script:
```bash
wget https://your-repo/collecte_rs_id2.py
# or
curl -O https://your-repo/collecte_rs_id2.py
```

2. Make it executable (optional):
```bash
chmod +x collecte_rs_id2.py
```

## Usage

### Basic Syntax

```bash
python3 collecte_rs_id2.py --dbsnp <dbsnp_file> --input <regenie_file> [--prefix-output <prefix>]
```

### Command-line Arguments

| Argument | Short | Required | Description |
|----------|-------|----------|-------------|
| `--dbsnp` | `-d` | Yes | dbSNP file in VCF format (.txt, .gz, .tar.gz) |
| `--input` | `-i` | Yes | REGENIE input file (.txt, .tsv, .gz, .tar.gz) |
| `--prefix-output` | `-p` | No | Output file prefix (default: input filename) |
| `--help` | `-h` | No | Show help message |
| `--version` | `-v` | No | Show version number |

### Quick Start

```bash
# Minimal command (uses default prefix)
python3 collecte_rs_id2.py -d dbsnp.txt -i regenie_results.txt

# With custom output prefix
python3 collecte_rs_id2.py -d dbsnp.txt -i regenie_results.txt -p my_study
```

## Input Files

### 1. dbSNP File (--dbsnp)

VCF-like format with the following columns:
```
CHROM           POS     ID              REF  ALT    ...
NC_000001.11    10001   rs1570391677    T    A,C    ...
NC_000001.11    10002   rs1570391692    A    C      ...
```

- **CHROM**: Chromosome (NCBI format: NC_000001.11, NC_000023.11, etc.)
- **POS**: Position (GRCh38)
- **ID**: RSid (rs number)
- **REF**: Reference allele
- **ALT**: Alternate allele(s), comma-separated

**Supported formats**: `.txt`, `.gz`, `.tar.gz`

#### Downloading dbSNP

```bash
# GRCh38 (latest)
wget https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz

# Or download with aria2c (faster)
aria2c -x 16 https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz
```

### 2. REGENIE File (--input)

Tab-separated file with REGENIE association results:
```
Name            Chr  Pos    Ref  Alt  Pval      Effect   Num_Cases  Num_Controls  ...
chr1:54490:G:A  1    54490  G    A    0.657932  1.21511  481        5730          ...
```

**Required columns**:
- `Name`: Variant identifier
- `Chr`: Chromosome
- `Pos`: Position
- `Ref`: Reference allele
- `Alt`: Alternate allele
- `Pval`: P-value
- `Effect`: Effect size (beta/OR)
- `Num_Cases`: Number of cases
- `Num_Controls`: Number of controls

**Supported formats**: `.txt`, `.tsv`, `.gz`, `.tar.gz`

## Output Files

The tool generates **three output files** with the specified prefix:

### 1. `{prefix}.tsv` - Tab-Separated Values
Human-readable format for inspection and analysis.

### 2. `{prefix}.csv` - Comma-Separated Values
Excel-compatible format.

### 3. `{prefix}.gz` - Gzipped TSV
Compressed format optimized for ldsc (LD Score regression).

### Output Format (ldsc .sumstats)

```
SNP           A1  A2  N     P         BETA
rs141149254   A   G   6211  0.657932  1.21511
rs368347679   A   G   6211  0.638277  1.2896
rs114979547   A   G   6211  0.486052  1.18851
```

**Columns**:
- **SNP**: RSid from dbSNP
- **A1**: Effect allele (Alt from REGENIE)
- **A2**: Reference allele (Ref from REGENIE)
- **N**: Total sample size (Num_Cases + Num_Controls)
- **P**: P-value
- **BETA**: Effect size

## Examples

### Example 1: Basic Usage

```bash
python3 collecte_rs_id2.py \
  --dbsnp GCF_000001405.40.txt \
  --input Step2_BMI_filtered.regenie.tsv.gz \
  --prefix-output BMI_GWAS_2024
```

**Output**:
- `BMI_GWAS_2024.tsv`
- `BMI_GWAS_2024.csv`
- `BMI_GWAS_2024.gz`

### Example 2: Short Flags

```bash
python3 collecte_rs_id2.py \
  -d dbsnp.txt.gz \
  -i regenie_results.txt \
  -p my_phenotype
```

### Example 3: Multiple Phenotypes

```bash
# Process multiple phenotypes
for pheno in BMI HEIGHT WEIGHT; do
  python3 collecte_rs_id2.py \
    -d dbsnp_grch38.vcf.gz \
    -i Step2_${pheno}.regenie.tsv.gz \
    -p CLSA_${pheno}_2024
done
```

### Example 4: On Compute Canada (SLURM)

```bash
#!/bin/bash
#SBATCH --job-name=ldsc_convert
#SBATCH --account=def-yourpi
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G

module load python/3.11
module load scipy-stack

python3 collecte_rs_id2.py \
  --dbsnp $SCRATCH/dbsnp/GCF_000001405.40.txt \
  --input $SCRATCH/regenie/Step2_results.tsv.gz \
  --prefix-output $SCRATCH/ldsc/my_study
```

### Example 5: Verify Output

```bash
# Check TSV output
head BMI_GWAS_2024.tsv

# Check gzipped output
zcat BMI_GWAS_2024.gz | head

# Count variants
wc -l BMI_GWAS_2024.tsv
zcat BMI_GWAS_2024.gz | wc -l

# View statistics
tail -n 20 slurm-*.out  # If running on SLURM
```

## Output Statistics

The tool provides detailed statistics:

```
======================================================================
SUMMARY
======================================================================
Total variants in REGENIE:                10,000,000
Annotated with RSid:                       9,500,000 ( 95.0%)
Excluded (no RSid):                          500,000 (  5.0%)
Variants in output files:                  9,500,000
======================================================================
```

## Troubleshooting

### Issue: "Module 'pandas' not found"
**Solution**:
```bash
pip install pandas
# or on Compute Canada
module load scipy-stack
```

### Issue: "File not found" error
**Solution**: Check file paths and ensure files exist:
```bash
ls -lh your_dbsnp_file.txt
ls -lh your_regenie_file.txt
```

### Issue: Low annotation rate (<90%)
**Possible causes**:
- Genome build mismatch (GRCh37 vs GRCh38)
- Different variant naming conventions
- Indels not matching between files

**Solution**: Ensure both files use the same genome build (GRCh38 recommended)

### Issue: Out of memory error
**Solution**: 
- Increase memory allocation in SLURM: `#SBATCH --mem=64G`
- Process chromosome-by-chromosome
- Use smaller dbSNP file (common variants only)

### Issue: Wrong chromosome format in output
**Solution**: The script automatically converts NCBI format (NC_000001.11) to standard (1). Verify your dbSNP file format.

## Performance Tips

1. **Use compressed files** (.gz) to save disk space
2. **Pre-filter REGENIE results** by P-value if memory is limited:
   ```bash
   zcat regenie.tsv.gz | awk '$12 < 0.05' | gzip > regenie_filtered.tsv.gz
   ```
3. **Use faster download tools** for dbSNP (aria2c instead of wget)
4. **Run on compute nodes** rather than login nodes for large files

## File Size Estimates

| Dataset | dbSNP | REGENIE | Output | Time |
|---------|-------|---------|--------|------|
| Small (100K variants) | 27 GB | 10 MB | 5 MB | 2 min |
| Medium (1M variants) | 27 GB | 100 MB | 50 MB | 5 min |
| Large (10M variants) | 27 GB | 1 GB | 500 MB | 15 min |
| Whole genome | 27 GB | 5 GB | 2 GB | 30 min |

## Using with ldsc

After generating the `.sumstats.gz` file, use it with ldsc:

```bash
# Munge sumstats (if needed)
python ldsc.py \
  --sumstats my_study.gz \
  --merge-alleles w_hm3.snplist \
  --out my_study_munged

# Run LD Score regression
python ldsc.py \
  --h2 my_study_munged.sumstats.gz \
  --ref-ld-chr eur_w_ld_chr/ \
  --w-ld-chr eur_w_ld_chr/ \
  --out my_study_h2
```

## Citation

If you use this tool in your research, please cite:

1. **REGENIE**:
   Mbatchou et al. (2021) Nature Genetics. https://doi.org/10.1038/s41588-021-00870-7

2. **ldsc**:
   Bulik-Sullivan et al. (2015) Nature Genetics. https://doi.org/10.1038/ng.3211

3. **dbSNP**:
   Sherry et al. (2001) Nucleic Acids Research. https://doi.org/10.1093/nar/29.1.308

## References

- REGENIE documentation: https://rgcgithub.github.io/regenie/
- ldsc documentation: https://github.com/bulik/ldsc
- dbSNP: https://www.ncbi.nlm.nih.gov/snp/
- GRCh38 reference: https://www.ncbi.nlm.nih.gov/assembly/GCF_000001405.40

## License

This tool is released under the MIT License.

## Support

For issues and questions:
- Open an issue on GitHub
- Contact: etienne.kabongo@mcgill.ca

## Version History

- **v1.0** (2024): Initial release
  - dbSNP annotation
  - ldsc format conversion
  - Multiple output formats

---

**Author**: Etienne Ntumba Kabongo  
**Institution**: McGill University, Audrey Lab  
**Last Updated**: November 2024
