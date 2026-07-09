import RNA
import re


# load inputs
print("Reading mRNA sequence, 5'UTR length, and params")

with open(snakemake.input.SEQUENCE) as f:
    sequence = f.read()

with open(snakemake.input.FIVE_PRIME_UTR_LENGTH) as f:
    utr_length = int(f.read())

gene_name = snakemake.params['GENE_NAME']
target_exon = snakemake.params['TARGET_EXON']
window_size = snakemake.params['WINDOW_SIZE']
window_step = snakemake.params['WINDOW_STEP']


print("Done")

## define functions ##

def predict_RNA_structure(sequence: str) -> tuple[str, str]:
    """
    Predicts RNA secondary structure (MFE) and returns dot-bracket and element strings.
    """
    if not sequence or 'N' in sequence.upper():
        return "", ""
    rna_sequence = sequence.replace('T', 'U') # RNAfold expects RNA (U)
    fc = RNA.fold_compound(rna_sequence)
    mfe_structure, _ = fc.mfe()
    element_string = RNA.db_to_element_string(mfe_structure)
    return mfe_structure, element_string


def compute_windows(length: int, window_size: int = 60, window_step: int = 30):
    """
    Computes sliding windows for RNA structural analysis.

        length (int): Length of the 5UTR sequence.
        window_size (int): Size of each window.
        window_step (int): Interval between window starts.

    Returns:
        list[[int, int]]: List of start, end coordinates (0-based inclusive).
    """
    length = int(length) + 50 # CDS extension
    windows = [
        [start, min(start + window_size - 1, length)]
        for start in range(0, length + 1, window_step)
    ]
    return windows


def stem_loop_position(element_string):
    """
    A stem loop is characterised by internally bonded bases, either side of a hairpin.
    Find the locations of these patterns

        h h
       h   h
        H-H
        I-I
        i i
        I-I
     eeeI-Ieee

    """
    _STEM_LOOP_RE = re.compile(r'([Ii]+)(H+)(h+)(H+)([Ii]+)')
    matches = []
    for m in _STEM_LOOP_RE.finditer(element_string):
        matches.append(m.span())
    return matches


def remove_contained_tuples(spans):
    """
    Remove (start, end) spans that are fully contained within another span.
    Intervals are 0-based, end-exclusive.
    """
    # Sort so longer intervals come first
    spans = sorted(spans, key=lambda span: -len(range(span[0], span[1])))

    kept_spans = []
    for current_start, current_end in spans:
        # Check if this span is within any kept spans
        if not any(current_start >= kept_start and current_end <= kept_end
                   for kept_start, kept_end in kept_spans):
            kept_spans.append((current_start, current_end))
    # sort by start
    kept_spans.sort(key=lambda span: (span[0], span[1]))
    return kept_spans


windows = compute_windows(utr_length, window_size, window_step)

stem_loop_positions = []  # store (start, end, element_substring)

for window in windows:
    window_seq = sequence[window[0]:window[1]]
    mfe_structure, element_string = predict_RNA_structure(window_seq)
    stem_loop_positions_within_window = stem_loop_position(element_string)

    for start, end in stem_loop_positions_within_window:
        mRNA_start = start + window[0]
        mRNA_end = end + window[0]
        element_substring = element_string[start:end]
        stem_loop_positions.append((mRNA_start, mRNA_end, element_substring))

# Filter out contained loops
unique_stem_loops = remove_contained_tuples([(s, e) for s, e, _ in stem_loop_positions])

# Map back element_string and sequence for unique loops
loop_records = []
for start, end in unique_stem_loops:
    subseq = sequence[start:end]
    element_substring = next(
        elem for (s, e, elem) in stem_loop_positions if s == start and e == end
    )
    loop_records.append((start, end, subseq, element_substring))

# Write TSV
with open(snakemake.output["STEM_LOOPS"], "w") as f:
    f.write("gene_name\ttarget_exon\tstart\tend\tsequence\telement_string\n")
    for start, end, subseq, elem_str in loop_records:
        f.write(f"{gene_name}\t{target_exon}\t{start}\t{end}\t{subseq}\t{elem_str}\n")

