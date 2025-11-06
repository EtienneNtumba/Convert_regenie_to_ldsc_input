#!/usr/bin/env python3
import pandas as pd
import gzip
import sys
import os
import tarfile
import argparse

def open_file(filepath):
    """Ouvrir un fichier selon son extension (.txt, .gz, .tar.gz)"""
    if filepath.endswith('.tar.gz') or filepath.endswith('.tgz'):
        tar = tarfile.open(filepath, 'r:gz')
        members = tar.getmembers()
        if len(members) == 0:
            raise ValueError(f"No files found in {filepath}")
        f = tar.extractfile(members[0])
        return f, tar
    elif filepath.endswith('.gz'):
        return gzip.open(filepath, 'rt'), None
    else:
        return open(filepath, 'r'), None

def convert_ncbi_chr_to_number(ncbi_chr):
    """Convertir NC_000001.11 → 1, NC_000023.11 → X, etc."""
    if not ncbi_chr.startswith('NC_'):
        return ncbi_chr
    
    chr_code = ncbi_chr.split('.')[0].replace('NC_', '')
    
    chr_map = {
        '000001': '1', '000002': '2', '000003': '3', '000004': '4',
        '000005': '5', '000006': '6', '000007': '7', '000008': '8',
        '000009': '9', '000010': '10', '000011': '11', '000012': '12',
        '000013': '13', '000014': '14', '000015': '15', '000016': '16',
        '000017': '17', '000018': '18', '000019': '19', '000020': '20',
        '000021': '21', '000022': '22', '000023': 'X', '000024': 'Y',
        '012920': 'MT'
    }
    
    return chr_map.get(chr_code, chr_code)

def main():
    parser = argparse.ArgumentParser(
        description='Convert REGENIE output to ldsc .sumstats format with dbSNP RSid annotation',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Examples:
  %(prog)s --dbsnp reduce_sum_stat.txt --input regenie.txt
  %(prog)s --dbsnp dbsnp.vcf.gz --input results.tsv.gz --prefix-output my_study
  %(prog)s -d dbsnp.txt -i regenie.txt -p CLSA_GWAS

The ldsc .sumstats format contains six columns:
  SNP  - Unique identifier (rs number from dbSNP)
  A1   - Allele 1 (effect allele)
  A2   - Allele 2 (non-effect allele)
  N    - Sample size (Num_Cases + Num_Controls)
  P    - P-value
  BETA - Signed summary statistic (effect size)

Output files generated:
  {prefix}.tsv - Tab-separated values
  {prefix}.csv - Comma-separated values
  {prefix}.gz  - Gzipped tab-separated (for ldsc)
        '''
    )
    
    parser.add_argument(
        '--dbsnp', '-d',
        required=True,
        metavar='FILE',
        help='dbSNP file in VCF format (.txt, .gz, or .tar.gz)'
    )
    
    parser.add_argument(
        '--input', '-i',
        required=True,
        metavar='FILE',
        help='REGENIE input file (.txt, .tsv, .gz, or .tar.gz)'
    )
    
    parser.add_argument(
        '--prefix-output', '-p',
        metavar='PREFIX',
        help='Output file prefix (default: input filename without extension)'
    )
    
    parser.add_argument(
        '--version', '-v',
        action='version',
        version='%(prog)s 1.0'
    )
    
    args = parser.parse_args()
    
    dbsnp_file = args.dbsnp
    regenie_file = args.input
    
    # Prefix par défaut si non fourni
    if args.prefix_output:
        prefix = args.prefix_output
    else:
        prefix = os.path.splitext(os.path.splitext(regenie_file)[0])[0]
    
    # Vérifier que les fichiers existent
    if not os.path.exists(dbsnp_file):
        print(f"Error: dbSNP file not found: {dbsnp_file}")
        sys.exit(1)
    if not os.path.exists(regenie_file):
        print(f"Error: REGENIE file not found: {regenie_file}")
        sys.exit(1)
    
    print("="*70)
    print("REGENIE to ldsc .sumstats format converter")
    print("="*70)
    print(f"Input files:")
    print(f"  dbSNP:   {dbsnp_file}")
    print(f"  REGENIE: {regenie_file}")
    print(f"  Prefix:  {prefix}")
    print("="*70)
    
    print("\nStep 1: Building dbSNP lookup dictionary...")
    print(f"  Reading {dbsnp_file}...")
    
    dbsnp_dict = {}
    n_variants = 0
    
    f_dbsnp, tar_dbsnp = open_file(dbsnp_file)
    
    try:
        for line in f_dbsnp:
            if line.startswith('#'):
                continue
            
            fields = line.strip().split('\t')
            
            if len(fields) < 5:
                continue
            
            ncbi_chr = fields[0]
            pos = fields[1]
            rsid = fields[2]
            ref = fields[3]
            alts = fields[4]
            
            chrom = convert_ncbi_chr_to_number(ncbi_chr)
            
            for alt in alts.split(','):
                key = f"{chrom}:{pos}:{ref}:{alt}"
                dbsnp_dict[key] = rsid
                n_variants += 1
            
            if n_variants % 5000000 == 0:
                print(f"    Loaded {n_variants:,} variant combinations...")
    
    finally:
        f_dbsnp.close()
        if tar_dbsnp:
            tar_dbsnp.close()
    
    print(f"  ✓ Loaded {n_variants:,} variant combinations from dbSNP")
    print(f"  ✓ Unique Chr:Pos:Ref:Alt keys: {len(dbsnp_dict):,}\n")
    
    print("Step 2: Loading REGENIE results...")
    
    if regenie_file.endswith('.gz'):
        regenie_df = pd.read_csv(regenie_file, sep='\t', compression='gzip')
    elif regenie_file.endswith('.tar.gz') or regenie_file.endswith('.tgz'):
        tar = tarfile.open(regenie_file, 'r:gz')
        members = tar.getmembers()
        f_regenie = tar.extractfile(members[0])
        regenie_df = pd.read_csv(f_regenie, sep='\t')
        tar.close()
    else:
        regenie_df = pd.read_csv(regenie_file, sep='\t')
    
    print(f"  ✓ Loaded {len(regenie_df):,} variants from REGENIE file\n")
    
    print("Step 3: Annotating with RSids from dbSNP...")
    
    def get_rsid(row):
        chrom = str(row['Chr'])
        pos = str(row['Pos'])
        ref = row['Ref']
        alt = row['Alt']
        key = f"{chrom}:{pos}:{ref}:{alt}"
        return dbsnp_dict.get(key, '.')
    
    regenie_df['RSid'] = regenie_df.apply(get_rsid, axis=1)
    
    # Filtrer les variants sans RSid
    df_with_rsid = regenie_df[regenie_df['RSid'] != '.'].copy()
    
    n_annotated = len(df_with_rsid)
    n_missing = len(regenie_df) - n_annotated
    
    print(f"  ✓ {n_annotated:,} variants annotated with RSid")
    print(f"  ✓ {n_missing:,} variants without RSid (will be excluded)\n")
    
    print("Step 4: Creating ldsc .sumstats format...")
    
    # Calculer N (sample size)
    df_with_rsid['N'] = df_with_rsid['Num_Cases'] + df_with_rsid['Num_Controls']
    
    # Créer le format ldsc avec les 6 colonnes requises
    ldsc_df = pd.DataFrame({
        'SNP': df_with_rsid['RSid'],
        'A1': df_with_rsid['Alt'],
        'A2': df_with_rsid['Ref'],
        'N': df_with_rsid['N'],
        'P': df_with_rsid['Pval'],
        'BETA': df_with_rsid['Effect']
    })
    
    print(f"  ✓ Created ldsc format with {len(ldsc_df):,} variants\n")
    
    print("Step 5: Saving output files...")
    
    # Générer les 3 fichiers de sortie
    output_tsv = f"{prefix}.tsv"
    output_csv = f"{prefix}.csv"
    output_gz = f"{prefix}.gz"
    
    # Sauvegarder en TSV
    ldsc_df.to_csv(output_tsv, sep='\t', index=False)
    print(f"  ✓ Saved TSV: {output_tsv}")
    
    # Sauvegarder en CSV
    ldsc_df.to_csv(output_csv, sep=',', index=False)
    print(f"  ✓ Saved CSV: {output_csv}")
    
    # Sauvegarder en GZ (pour ldsc)
    ldsc_df.to_csv(output_gz, sep='\t', index=False, compression='gzip')
    print(f"  ✓ Saved GZ:  {output_gz}")
    
    print()
    
    print("="*70)
    print("SUMMARY")
    print("="*70)
    print(f"Total variants in REGENIE:     {len(regenie_df):>12,}")
    print(f"Annotated with RSid:           {n_annotated:>12,} ({100*n_annotated/len(regenie_df):>5.1f}%)")
    print(f"Excluded (no RSid):            {n_missing:>12,} ({100*n_missing/len(regenie_df):>5.1f}%)")
    print(f"Variants in output files:      {len(ldsc_df):>12,}")
    print("="*70)
    
    print("\nldsc .sumstats format columns:")
    print("  SNP  = RSid from dbSNP (unique identifier)")
    print("  A1   = Alt from REGENIE (effect allele)")
    print("  A2   = Ref from REGENIE (non-effect allele)")
    print("  N    = Num_Cases + Num_Controls (sample size)")
    print("  P    = Pval (p-value)")
    print("  BETA = Effect (signed summary statistic)")
    
    print("\nOutput files generated:")
    print(f"  {output_tsv} (tab-separated)")
    print(f"  {output_csv} (comma-separated)")
    print(f"  {output_gz} (gzipped, for ldsc)")
    
    print("\nFirst 10 rows of output:")
    print(ldsc_df.head(10).to_string(index=False))
    
    print(f"\n✓ Done!")

if __name__ == "__main__":
    main()
