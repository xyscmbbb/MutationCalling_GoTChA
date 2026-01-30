import os
import argparse
import pandas as pd
from multiprocessing import Pool
from functools import partial
import numpy as np
from src import *

def find_chunks(work_dir, chunk_prefix=""):
    """Discover chunk directories in the work directory"""
    chunks = []
    for item in os.listdir(work_dir):
        full_path = os.path.join(work_dir, item)
        if os.path.isdir(full_path) and item.startswith(chunk_prefix):
            chunks.append(item)
    return sorted(chunks)

def process_chunk(chunk, work_dir, read, primer,sample,max_mismatches):
    """Process a single chunk"""
    try:
        fastq_path = os.path.join(
            work_dir,
            chunk,
            f"filtered_Split_{chunk}_{sample}_{read}_001.fastq.gz"
        )
        
        if not os.path.exists(fastq_path):
            raise FileNotFoundError(f"FASTQ file not found: {fastq_path}")
        #print(f"Processing {chunk}...")    
        df = fastq_to_dataframe_optimized(fastq_path)
        if max_mismatches > 0:
            primed_df = keep_primed_reads(df, primer)
        else:
            primed_df = keep_primed_reads_allow_mismatch(df,primer,max_mismatches = max_mismatches)
        print(f"{primed_df.shape[0]} primed reads out of {df.shape[0]} were found in {chunk}.")

        return primed_df
    
    except Exception as e:
        print(f"Error processing chunk {chunk}: {str(e)}")
        return pd.DataFrame()

def main():
    parser = argparse.ArgumentParser(
        description="Process FASTQ chunks in parallel to find primed reads",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("-d", "--work_dir", required=True,
                        help="Root directory containing chunk folders")
    parser.add_argument("-r", "--read", required=True,
                        help="Read identifier (e.g., R1, R2)")
    parser.add_argument("-p", "--primer", required=True,
                        help="Primer sequence for filtering")
    parser.add_argument("-o", "--output", required=True,
                        help="Output TSV file path")
    parser.add_argument("-j", "--jobs", type=int, default=os.cpu_count(),
                        help="Number of parallel jobs")
    parser.add_argument("--chunk_prefix", default="",
                        help="Prefix for chunk directories")
    parser.add_argument("-s", "--sample", required=True,
                        help="Sample name")
    parser.add_argument("-m", "--max_mismatches", type=int, default=0,
                        help="Maximum mismatches")
    parser.add_argument("-w", "--whitelist", required=True,
                        help="Path to whitelist file (Barcodes)")
    parser.add_argument("--wt", required=True,
                        help="Wild type variants")
    parser.add_argument("--mut", required=True,
                        help="Mutated type variants")

    args = parser.parse_args()
    whitelist = pd.read_csv(args.whitelist,header=None)[0].tolist()
    print(f"{len(whitelist)} barcodes were found in the library.")
    
    # Discover chunks
    chunks = find_chunks(args.work_dir, args.chunk_prefix)
    if not chunks:
        raise ValueError(f"No chunk directories found in {args.work_dir} with prefix '{args.chunk_prefix}'")

    print(f"Found {len(chunks)} chunks to process:")
    print(", ".join(chunks))

    # Set up parallel processing
    process_fn = partial(process_chunk,
                        work_dir=args.work_dir,
                        read=args.read,
                        primer=args.primer,
                        sample=args.sample,
                        max_mismatches=args.max_mismatches)

    with Pool(processes=min(args.jobs, len(chunks))) as pool:
        results = pool.map(process_fn, chunks)

    # Combine results
    combined_primed_df = pd.concat(results)
    print(f"Successfully processed {len(combined_primed_df)} reads with primer.")
    print("Barcode mapping...")
    match_df,not_match_df = match_cell_barcode(combined_primed_df, whitelist)
    mismatch_1bp_df = calc_1bp_mismatch(match_df,not_match_df, whitelist)
    combine_df = pd.concat([match_df,mismatch_1bp_df])
    print(f"{combine_df.shape[0]} cells were sequenced.")
    print("Genotyping...")
    filtered_count_df = genotyping(combine_df,args.wt,args.mut,args.primer)
    # Save output
    filtered_count_df.to_csv(args.output, sep="\t")
    print(f"Results saved to: {args.output}")
    print(f"{sum(filtered_count_df[args.wt])} wild type {args.wt} copies were found.")
    print(f"{sum(filtered_count_df[args.mut])} mutation copies {args.wt} were found.")
    print(f"The average mutation fraction is: {np.mean(filtered_count_df['MUT_fraction'])}.")

if __name__ == "__main__":
    main()