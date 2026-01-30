import pandas as pd
import Levenshtein
from multiprocessing import Pool
import time
import logging

logger = logging.getLogger(__name__)
logging.basicConfig(level=logging.INFO)

# Function to calculate the minimum Hamming distance and find the best match
def calculate_min_distance(barcode, whitelist, min_score_threshold):
    matches = []

    for white in whitelist:
        dist = Levenshtein.hamming(barcode, white)
        if dist <= min_score_threshold:
            matches.append(white)
            if len(matches) > 2:
                return "Too many matches"

    if not matches:
        return "No Match"

    if len(matches) == 1:
        return matches[0]

    return "Too many matches"

# Function to match barcodes using Hamming distance for those without exact matches
def match_barcodes_hamming(args):
    barcodes, whitelist, min_score_threshold = args
    matches = []
    for barcode in barcodes:
        matches.append(calculate_min_distance(barcode, whitelist, min_score_threshold))
    return matches

# Function to process barcodes in chunks
def match_barcodes_chunked(barcodes, whitelist, chunk_size=1000, ncores=1, min_score_threshold=2):
    total_barcodes = len(barcodes)
    
    # Split the barcodes into chunks
    chunks = [barcodes[i:i + chunk_size] for i in range(0, total_barcodes, chunk_size)]
    logger.debug(f"{len(chunks)} chunks in total...")
    
    with Pool(ncores) as pool:
        chunk_matches_list = pool.map(match_barcodes_hamming, [(chunk, whitelist, min_score_threshold) for chunk in chunks])
    
    # Combine the results from all chunks
    matches = [match for sublist in chunk_matches_list for match in sublist]
    
    return matches

def main(genotype_df_file, input_whitelist_file, output_genotype_file, chunk_size, ncores, reverse, min_score_threshold):
    
    # Print all configurations
    print("Configurations:")
    print(f"genotype_df_file: {genotype_df_file}")
    print(f"input_whitelist_file: {input_whitelist_file}")
    print(f"output_genotype_file: {output_genotype_file}")
    print(f"chunk_size: {chunk_size}")
    print(f"ncores: {ncores}")
    print(f"reverse: {reverse}")
    print(f"min_score_threshold: {min_score_threshold}")
    
    # Read input files
    whitelist = pd.read_csv(input_whitelist_file, header=None)
    whitelist = whitelist.loc[:, 0].tolist()
    logger.info(f"{len(whitelist)} barcodes in whitelist file...")
    df = pd.read_csv(genotype_df_file)
    logger.info(f"Matching {df.shape[0]} barcodes...")

    #min_score_threshold = 2 
    logger.info("------- BARCODE MATCHING BEGINNING -------")

    start_time = time.time()

    df['WhiteListMatch'] = match_barcodes_chunked(df['ids'].tolist(), whitelist, chunk_size=chunk_size, ncores=ncores, min_score_threshold=min_score_threshold)

    end_time = time.time()

    # Calculate and print the elapsed time
    elapsed_time = end_time - start_time
    hours, remainder = divmod(elapsed_time, 3600)
    minutes, seconds = divmod(remainder, 60)
    logger.info(f"Time taken: {int(hours)} hours, {int(minutes)} minutes, and {seconds:.2f} seconds")

    filtered_df = df[(df['WhiteListMatch'] != "No Match") & (df['WhiteListMatch'] != "Too many matches")]

    if reverse == "TRUE":
        logger.info("------- WARNING: Cell barcodes (CB) have been reverse complemented due to sequencer used -------")
    #    filtered_df = filtered_df.rename(columns={'ids': 'ReverseComplement_CB'})
    #    filtered_df["CB"] = filtered_df['ReverseComplement_CB'].apply(lambda x: str(Seq(x).reverse_complement()))
    #else:
    
    filtered_df = filtered_df.rename(columns={'ids': 'CB'})

    logger.info(f"{filtered_df.shape[0]} cells have matched barcodes...")

    filtered_df.to_csv(output_genotype_file, index=False)
    logger.info(f"Output Data frame saved to {output_genotype_file}")

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Barcode Matching Script")
    parser.add_argument('--genotype_df_file', type=str, required=True, help="Path to the genotype dataframe CSV file")
    parser.add_argument('--input_whitelist_file', type=str, required=True, help="Path to the input whitelist file")
    parser.add_argument('--output_genotype_file', type=str, required=True, help="Path to the output genotype CSV file")
    parser.add_argument('--chunk_size', type=int, default=1000, help="Size of chunks for processing")
    parser.add_argument('--ncores', type=int, default=1, help="Number of cores to use for processing")
    parser.add_argument('--reverse', type=str, default="False", help="Whether to reverse complement the barcodes")
    parser.add_argument('--min_score_threshold', type=int, default=2, help="Threshold of hamming distance")

    args = parser.parse_args()

    main(args.genotype_df_file, args.input_whitelist_file, args.output_genotype_file, args.chunk_size, args.ncores, args.reverse, args.min_score_threshold)
