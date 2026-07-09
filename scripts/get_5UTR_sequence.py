# import packages
import pandas as pd
import gffpandas.gffpandas as gffpd

# import functions
import sys
sys.path.append("scripts/functions.py")
from functions import *


# initialise paths
gene_name = snakemake.params['GENE_NAME']
genome_path = snakemake.params['GENOME_PATH']
MANE_path = snakemake.params['MANE_PATH']
target_exon = snakemake.params['TARET_EXON']
output_file = snakemake.output[0]  # Output file path

# get MANE annotations
MANE_df = gffpd.read_gff3(MANE_path)
# expand attributes and save the resulting dataframe
MANE_df = MANE_df.attributes_to_columns()

# get strand
strand = get_strand(gene_name, MANE_df)

print("target exon: " + str(target_exon))

# get 5'UTR string
if strand == "-":
    string_5UTR = reverse_compliment(
                        get_full_seq(
                            skip_an_exon(
                                get_seq_of_5UTR_exons(gene_name, MANE_df, genome_path), target_exon)))

elif strand == "+":
    string_5UTR = get_full_seq(
                    skip_an_exon(
                        get_seq_of_5UTR_exons(gene_name, MANE_df, genome_path), target_exon))


# Write the result to the output file
with open(output_file, "w") as f:
    f.write(string_5UTR)
