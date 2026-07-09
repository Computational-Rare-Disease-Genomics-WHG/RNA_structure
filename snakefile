configfile: "config.yaml"

# Shared configuration
GENOME_PATH = config["genome_path"]
MANE_PATH = config["MANE_path"]
WINDOW_SIZE = config['window_size']
WINDOW_STEP = config['window_step']

# Iterate over the runs defined in the config file
runs = config["runs"]

rule all:
    input:
        "data/stemloops_all_genes.tsv",

rule get_mRNA_sequence:
    params:
        GENOME_PATH = GENOME_PATH,
        MANE_PATH = MANE_PATH,
        GENE_NAME = "{GENE_NAME}",
        TARGET_EXON = "{TARGET_EXON}"
    output:
        SEQUENCE = "data/{GENE_NAME}_{TARGET_EXON}_mRNA_sequence.txt",
        EXON_SEQ = "data/{GENE_NAME}_{TARGET_EXON}_exons.csv",
        FIVE_PRIME_UTR_LENGTH = "data/{GENE_NAME}_{TARGET_EXON}_5UTR_length.txt"
    threads: 1
    script:
        "scripts/get_sequence.py"

rule run_RNA_window:
    params:
        WINDOW_SIZE = WINDOW_SIZE,
        WINDOW_STEP = WINDOW_STEP,
        GENE_NAME = "{GENE_NAME}",
        TARGET_EXON = "{TARGET_EXON}"
    input:
        SEQUENCE = "data/{GENE_NAME}_{TARGET_EXON}_mRNA_sequence.txt",
        FIVE_PRIME_UTR_LENGTH = "data/{GENE_NAME}_{TARGET_EXON}_5UTR_length.txt"
    output:
        STEM_LOOPS = "data/{GENE_NAME}_{TARGET_EXON}_stemloops.tsv"
    threads: 1
    script:
        "scripts/RNA_window.py"

rule concat_all_stemloops:
    input:
        expand("data/{GENE_NAME}_{TARGET_EXON}_stemloops.tsv",
           zip,
           GENE_NAME=[run['gene_name'] for run in runs],
           TARGET_EXON=[run['target_exon'] for run in runs])
    output:
        STEM_LOOPS_CONCAT = "data/stemloops_all_genes.tsv"
    run:
        import pandas as pd
        df = pd.concat((pd.read_csv(p, sep="\t") for p in input), ignore_index=True)
        df.to_csv(output['STEM_LOOPS_CONCAT'], sep="\t", index=False)