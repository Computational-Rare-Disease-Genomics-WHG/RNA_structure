import pandas as pd
from pyfaidx import Fasta
import pyranges as pr
import re

# parse uORF data
def get_range_end(value):
    # check it is a range
    if "-" in value:
        return max(map(int, value.split('-')))
    else:
        return int(value)

def get_range_start(value):
    # check it is a range
    if "-" in value:
        return(min(map(int, value.split('-'))))
    else:
        return int(value)

def parse_uORF_data(uORFs_path):
    """
    This function takes uORF dataset of start sites,
    and uses functions to parse ranges in start and end into a single integer
    """
    uORFs_df = pd.read_csv(uORFs_path, sep="\t")
    
    # fix bug in dataset_count
    uORFs_df['source'] = uORFs_df['source'].str.split(',')
    uORFs_df['dataset_count'] = uORFs_df['source'].apply(lambda x: len(set(x)))

    # get the minimum start value and set as min_start
    uORFs_df['min_start'] = uORFs_df['start'].apply(get_range_start)
    # get the maximum end value and set as max_end
    uORFs_df['max_end'] = uORFs_df['end'].apply(get_range_end)

    return uORFs_df


def get_strand(gene_name, MANE_df):
 
    strand = str(MANE_df[
        (MANE_df['gene_name'] ==  gene_name) &
        (MANE_df['type'] == "gene")
        ].loc[:, 'strand'].values[0])
    return strand


def get_seq_of_5UTR_exons(gene_name, MANE_df, genome_path):
    """
    This function takes a gene name, mane annotations, and genome sequence
    MANE annotations are filtered for the gene name
    The genomic co-ordinates of each annotation are used to find the sequence from the genome reference
    """

    # Get 5'UTR positions from MANE
    annotations = MANE_df[
        (MANE_df['gene_name'] == gene_name) &
        (MANE_df['type'] == 'five_prime_UTR')
    ]
    # Reset index
    annotations = annotations.reset_index(drop=True)
   
    # load human reference genome
    fasta = Fasta(genome_path, rebuild=False)
    
    # build annotations df with sequence 
    for row_idx in range (annotations.shape[0]): # 0, 1, 2, 3, 4
         # Get the row by index 
        row = annotations.iloc[[row_idx]]
        # create coordinates from chromosome and position
        chr = str(row["seq_id"].values[0])
        start = int(row['start']-1)
        end = int(row['end'])
        # Find and record the sequence
        seq2 = fasta[chr][start:end].seq
        # store it in row: row_idx, under column: ref_seq, in dataframe: annotations
        annotations.loc[[row_idx], "ref_seq"] = seq2

    return annotations[['seq_id', 'start', 'end', 'type', 'strand', 'exon_number', 'gene_name', 'ref_seq']]


def get_seq_of_mRNA_exons(gene_name, MANE_df, genome_path):
    """
    This function takes a gene name, mane annotations, and genome sequence
    MANE annotations are filtered for the gene name
    The genomic co-ordinates of each annotation are used to find the sequence from the genome reference
    """

    # Get 5'UTR positions from MANE
    annotations = MANE_df[
        (MANE_df['gene_name'] == gene_name) &
        (MANE_df['type'] == 'exon')
    ]
    # Reset index
    annotations = annotations.reset_index(drop=True)
   
    # load human reference genome
    fasta = Fasta(genome_path, rebuild=False)
    
    # build annotations df with sequence 
    for row_idx in range (annotations.shape[0]): # 0, 1, 2, 3, 4
         # Get the row by index 
        row = annotations.iloc[[row_idx]]
        # create coordinates from chromosome and position
        chr = str(row["seq_id"].values[0])
        start = int(row['start']-1)
        end = int(row['end'])
        # Find and record the sequence
        seq2 = fasta[chr][start:end].seq
        # store it in row: row_idx, under column: ref_seq, in dataframe: annotations
        annotations.loc[[row_idx], "ref_seq"] = seq2

    return annotations[['seq_id', 'start', 'end', 'type', 'strand', 'exon_number', 'gene_name', 'ref_seq']]



def skip_an_exon(annotations, target_exon_number):
    """
    This function takes the output of get_seq_of_5UTR_exons, and skips a specified exon
    """
    # if target exon is none (i.e. Wildtype), return the annotations with no exon filter
    if target_exon_number in ["None", None]:
        return annotations

    else:
        # ensure exon number is type float
        annotations['exon_number'] = annotations['exon_number'].astype(float)
        # ensure target exon number is type float
        target_exon_number = float(target_exon_number)

        annotations = annotations[annotations['exon_number'] != target_exon_number]
        return annotations


def calculate_length_of_exons(annotations):
    """
    This function takes the output of get_seq_of_5UTR_exons, or skip_an_exon, which is a dataframe containing 5'UTR annotations with their sequences,
    And calcualtes the length of the 5'UTR
    """
    # calculate length of exon
    annotations['exon_length'] = annotations['end'] - annotations['start'] + 1
    # calcualte length of preceeding exons
    annotations['cumulative_preceeding_exon_length'] = annotations.sort_values(by='exon_number', ascending=True)['exon_length'].cumsum().shift(fill_value=0)

    return annotations[['seq_id', 'start', 'end', 'type', 'strand', 'exon_number', 'gene_name', 'ref_seq', 'exon_length', 'cumulative_preceeding_exon_length']]


def get_full_seq(annotations):
    """
    This function takes the output of get_seq_of_5UTR_exons, which is a dataframe containing 5'UTR annotations with their sequences
    It joins the sequences of 5'UTRs 
    In a strand aware manner
    """
    
    # join sequences of each exon
    five_prime_UTR_seq = []
    # get strand from annotations df
    strand = list(set(annotations['strand']))[0]
    if strand == "+":
        # 1 -> 2 -> 3
        annotations_sorted = annotations.sort_values(by='exon_number', ascending=True)
    if strand == "-":
        # 3 -> 2 -> 1
        annotations_sorted = annotations.sort_values(by='exon_number', ascending=False)
    for n, row in annotations_sorted.iterrows():
        five_prime_UTR_seq.append(row["ref_seq"])

    return "".join(five_prime_UTR_seq)



def reverse_compliment(seq):
    """
    This function takes a sequence and returns the reverse compliment
    For use with -ve strands
    """
    #get the reverse reverse_compliment for negative strand sequences
    complement = {
        'A' : 'T',
        'T' : 'A',
        'C' : 'G',
        'G' : 'C'
    }
    # generate compliment for each base
    complement_seq = ''.join(complement[base] for base in seq.upper())
    # reverse it
    reverse_complement_seq = complement_seq[::-1]
    return reverse_complement_seq



def find_uAUGs(string_5UTR):
    """
    base 0
    "cccccATGccccccccccccATGcccc" returns [5, 20]
    "ccccccccccccccccccc" returns []
    """
    positions=[]
    for i in range(len(string_5UTR) - 2): # don't look at the last two bases, as I am finding a triplet code
        if string_5UTR[i:i+3].upper() == "ATG":
            positions.append(i)

    return positions



# given a string and the position of A in ATG, where is the first stop codon?
def find_inframe_stop_codon(string_5UTR, list_of_uAUG_positions):
    """
    This function takes: 
        string 5UTR "nnnnATGnnnATGnnTAAnnn"
        and a list of uAUG postitions [4, 10]
    
    For each start position:
    It trims the 5'UTR string to the start position
     "ATGnnnATGnnTAAnnn"
    It finds inframe stop codons (length of uAUG_uORF)
        [13]
    It finds position of stop codon in the 5'UTR string
        [17]
    
    If there is no inframe stop codon, as with "ATGnnTAAnnn"
    It returns ['None']
    This indicates that the uORF is a ouORF.
    
    It returns:
        a list of uAUG_uORF_lengths
        [13, None]
        a list of uAUG_inframe_stop positions
        [17, None]
    """

    list_of_stops = []
    list_of_lengths = []

    for n in list_of_uAUG_positions:
        # trim the 5'UTR
        trim_5UTR = string_5UTR[n:]
       
        # find positions of all in frame stop codons 
        in_frame_stops = [match.start() for match in re.finditer("TAA|TAG|TGA", trim_5UTR) if match.start() % 3 == 0]
        
        # return the minimum in frame stop codon position 
        # + 2 for the 3rd base of the codon
        # if no stop codon is inframe, returns None (ouORF)
        list_of_lengths.append((min(in_frame_stops) + 2) if in_frame_stops else None)
        list_of_stops.append((min(in_frame_stops) + n + 2) if in_frame_stops else None)


    return list_of_stops, list_of_lengths


def start_sites_within_exons(uORFs_df, exons_seq_df):
    """
    This function takes the parsed uORF dataset, and the output of get_seq_of_5UTR_exons, which is a dataframe containing 5'UTR annotations with their sequences
    
    #It adds 1 to the end value as pyranges consideres the end position to be 'exclusive'
    It identifies the uORF start sites within the gene of interest
    It calculates the position of the start site within the exon
    """
    # Add 1 to 'end', as pyranges considers end value as exclusive
    uORFs_df['max_end_+1'] = uORFs_df['max_end'] + 1
    exons_seq_df['end_+1'] = exons_seq_df['end'] + 1

    # make into pyranges object
    uORFs_df= uORFs_df.rename(columns={"min_start":"Start", "max_end_+1":"End", "chr":"Chromosome"})
    exons_seq_df = exons_seq_df.rename(columns={"start":"Start", "end_+1":"End", "seq_id":"Chromosome"})

    # convert to PyRanges object
    exons_seq_pr = pr.PyRanges(exons_seq_df)
    uORF_starts_pr = pr.PyRanges(uORFs_df)

    join_pr = exons_seq_pr.join(uORF_starts_pr, report_overlap=True)
    
    if join_pr.df.empty: # if there are no uORFs overlapping with the exons of the gene
        return pd.DataFrame() # return None

    else: 
        join_df = join_pr.df

        # filter for overlap < 3
        join_df = join_df[join_df['Overlap'] <= 3]

        join_df=join_df.rename(columns={
            'Start':'exon_start',
            'End':'exon_end',
            'Start_b':'uORF-SC_start',
            'End_b':'uORF-SC_end'
            }
            ) # uORF-SC = upstream open reading frame start codon
        
        return join_df


def nucleotides_to_exon_5_prime_end(row):
    # for + strand: difference between exon start and uORF-SC start
    if row['strand'] == "+":
        return (row['uORF-SC_start'] - row['exon_start']) #+ row['cumulative_preceeding_exon_length']
    # for - strand: difference between exon end and uORF-SC end
    if row['strand'] == "-":
        return (row['exon_end'] - row['uORF-SC_end']) #+ row['cumulative_preceeding_exon_length']


def get_position_within_5UTR(row):
    # if position_relative_to_5_prime_of_exon is positive, add this to preceeding exon length
    if row['position_relative_to_5_prime_of_exon'] > 0:
        return row['position_relative_to_5_prime_of_exon'] + row['cumulative_preceeding_exon_length']
    # negative results are returned if the start codon is across a splice junction upstream of the exon
    # if overlap is 2, the A of ATG will begin -1 upstream
    elif row['Overlap'] == 2:
        return row['cumulative_preceeding_exon_length'] - 1
    # if overlap is 1, AT of ATG will begin -2 upstream
    elif['Overlap'] == 1:
        return row['cumulative_preceeding_exon_length'] - 2