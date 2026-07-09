# import packages
import pandas as pd
import gffpandas.gffpandas as gffpd

# import functions
import sys
sys.path.append("scripts")
from functions import *

# initialise paths
gene_name = snakemake.params['GENE_NAME']
genome_path = snakemake.params['GENOME_PATH']
MANE_path = snakemake.params['MANE_PATH']
target_exon = snakemake.params['TARGET_EXON']
sequence_output_file = snakemake.output['SEQUENCE'] 
five_prime_UTR_length_output_file = snakemake.output['FIVE_PRIME_UTR_LENGTH']
print("target exon: " + str(target_exon))

# get MANE annotations
MANE_df = gffpd.read_gff3(MANE_path)
# expand attributes
MANE_df = MANE_df.attributes_to_columns()
# set exon number to float (so exons are ordered numerically 1,2,3 not alphabetically 1,10,11)
MANE_df['exon_number'] = MANE_df['exon_number'].astype(float)
# get strand
strand = get_strand(gene_name, MANE_df)
# get length of the 5'UTR
mask = (
    (MANE_df["gene_name"] == gene_name) &
    (MANE_df["type"] == "five_prime_UTR")
)
five_prime_UTR_length = (
    MANE_df.loc[mask]
           .assign(length=lambda df: df["end"] - df["start"] + 1)
           ["length"]
           .sum()
)
# get mRNA string
if strand == "-":
    string_mRNA = reverse_compliment(
                        get_full_seq(
                            skip_an_exon(
                                get_seq_of_mRNA_exons(gene_name, MANE_df, genome_path), target_exon)))
    # save df of exons and sequences
    exons_seq_df = skip_an_exon(get_seq_of_mRNA_exons(gene_name, MANE_df, genome_path), target_exon)
    exons_seq_df['ref_seq'] = exons_seq_df['ref_seq'].apply(reverse_compliment)
elif strand == "+":
    string_mRNA = get_full_seq(
                    skip_an_exon(
                        get_seq_of_mRNA_exons(gene_name, MANE_df, genome_path), target_exon))
    # save df of exons and sequences
    exons_seq_df = skip_an_exon(get_seq_of_mRNA_exons(gene_name, MANE_df, genome_path), target_exon)
# add length column    
exons_seq_df['length'] =  exons_seq_df['ref_seq'].apply(len)
# Write to outputs
with open(sequence_output_file, "w") as f:
    f.write(string_mRNA)
with open(five_prime_UTR_length_output_file, "w") as f:
    f.write(str(five_prime_UTR_length))
exons_seq_df.to_csv(snakemake.output['EXON_SEQ'], index=False)