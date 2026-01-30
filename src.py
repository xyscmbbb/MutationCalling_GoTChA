import gzip
import pandas as pd
from itertools import islice

def fastq_to_dataframe_optimized(fastq_file):
    """
    Optimized FASTQ parser with barcode extraction, 3-5x faster than Biopython version
    """
    barcodes = []
    sequences = []
    
    with gzip.open(fastq_file, "rt") as f:
        while True:
            # Read 4 lines at a time (one FASTQ record)
            record = list(islice(f, 4))
            if not record:
                break  # End of file
                
            header = record[0].strip()
            seq = record[1].strip()
            
            # Fast barcode extraction using partition instead of split
            _, r, remainder = header.partition('r')
            if r:
                # Get first part before space/whitespace
                barcode = remainder.split(None, 1)[0] if remainder else None
                if barcode:
                    barcodes.append(barcode)
                    sequences.append(seq)

    # Create DataFrame directly from arrays for better performance
    return pd.DataFrame({'sequence': sequences}, index=pd.Index(barcodes, name='barcode'))

from Bio.Seq import Seq
import numpy as np

def keep_primed_reads(df,primer):
    primed_df = df[df['sequence'].str.contains(primer)]
    primed_df.index = [str(Seq(barcode).reverse_complement()) for barcode in primed_df.index]
    #print(f"{primed_df.shape[0]} reads have primer.")
    
    return primed_df

def keep_primed_reads_allow_mismatch(df, primer, max_mismatches=3):
    primer_array = np.array(list(primer))  # Convert primer to a NumPy array

    # Function to calculate mismatches using NumPy
    def mismatches(sequence):
        sequence_array = np.array(list(sequence[:len(primer)]))
        return np.sum(primer_array != sequence_array)

    # Apply mismatch calculation for all sequences
    mismatches_array = df['sequence'].apply(lambda seq: mismatches(seq) <= max_mismatches)

    # Filter the DataFrame
    primed_df = df[mismatches_array]
    primed_df.index = [str(Seq(barcode).reverse_complement()) for barcode in primed_df.index]
    #print(f"{primed_df.shape[0]} reads have primer with ≤{max_mismatches} mismatches.")
    
    return primed_df

def match_cell_barcode(count_df, whitelist):
    # Create a mask for matching barcodes
    is_matched = count_df.index.isin(whitelist)
    
    # Separate matched and unmatched DataFrames
    match_df = count_df[is_matched].copy()  # Create a copy of the slice to avoid the warning
    match_df['barcode'] = match_df.index  # Add the new column

    not_match_df = count_df[~is_matched]
    
    # Print statistics
    print(f"{match_df.shape[0]} reads have exactly matched cell barcodes.")
    print(f"{not_match_df.shape[0]} reads do not have exactly matched cell barcodes.")
    
    return match_df, not_match_df

def generate_variants(barcode):
    variants = []
    for i, char in enumerate(barcode):
        for base in "ACGT":
            if char != base:
                variants.append(barcode[:i] + base + barcode[i + 1:])
    return variants

def calc_1bp_mismatch(match_df,not_match_df, whitelist):
    not_match_df = not_match_df.copy()
    whitelist_set = set(whitelist)
    #print(len(whitelist_set))
    whitelist_set.difference_update(set(match_df['barcode']))
    #print(len(whitelist_set))
    matched_barcodes = []

    for barcode in not_match_df.index:
        # Generate all 1bp mismatch variants
        variants = generate_variants(barcode)
        # Find intersection with whitelist
        matches = [variant for variant in variants if variant in whitelist_set]
        if len(matches) == 1:
            matched_barcodes.append(matches[0])
        else:
            matched_barcodes.append(None)
            
    not_match_df['barcode'] = matched_barcodes
    return not_match_df.dropna(subset=['barcode'])

def genotyping(primed_df,wt,mut,primer):
    print(f"WT sequence: {wt}")
    print(f"MUT sequence: {mut}")
    primed_df['mut'] = primed_df['sequence'].apply(lambda seq: seq[len(primer)-1:len(primer) + (len(wt) - 1)] 
                                                   if len(seq) > len(primer) else None)
    # Generate counts for each unique 'mut' grouped by the index
    count_df = (
        primed_df.groupby(primed_df['barcode'])['mut']
        .value_counts()  # Count occurrences of each 'mut'
        .unstack(fill_value=0)  # Pivot to make 'mut' values columns
    )
    
    #print(count_df.head)
    
    filtered_count_df = count_df[(count_df.drop(columns=[mut, wt]).eq(0).all(axis=1))  # All other columns == 0
    ][[mut, wt]]
    filtered_count_df['MUT_fraction'] = filtered_count_df[mut] / (filtered_count_df[wt] + filtered_count_df[mut])
    print(filtered_count_df.head)
    
    return filtered_count_df