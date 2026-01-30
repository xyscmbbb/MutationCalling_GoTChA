import os
import gzip
import argparse
import multiprocessing as mp
from collections import namedtuple

# FASTQ processing components
Entry = namedtuple('Entry', 'header sequence quality')

def fastq_parser(file_handle):
    """Simplified FASTQ parser"""
    while True:
        header = file_handle.readline().strip()
        if not header: break
        sequence = file_handle.readline().strip()
        file_handle.readline()  # Skip +
        quality = file_handle.readline().strip()
        yield Entry(header.decode()[1:], sequence.decode(), quality.decode())

def filter_fastq_file(file_path, base_dir, min_quality=15, max_bad_bases=1, read_region=None):
    """Core filtering logic without timeouts"""
    try:
        file_name = os.path.basename(file_path)
        parts = file_name.split('_')
        chunk_id = parts[1] if len(parts) > 2 else 'unknown'
        output_dir = os.path.join(base_dir, "Filtered", chunk_id)
        os.makedirs(output_dir, exist_ok=True)
        output_file = os.path.join(output_dir, f"filtered_{file_name}")

        if os.path.exists(output_file):
            print(f"Skipping {file_name}")
            return

        print(f"Processing {file_name}")
        record_count = 0

        with gzip.open(file_path, 'rb') as f_in, \
             gzip.open(output_file, 'wb') as f_out:

            for entry in fastq_parser(f_in):
                # Convert quality scores
                q_scores = [ord(c) - 33 for c in entry.quality]
                
                # Apply region filter if specified
                if read_region:
                    q_scores = [q_scores[i] for i in read_region if i < len(q_scores)]
                    if not q_scores: continue
                
                # Apply quality filter
                bad_bases = sum(s <= min_quality for s in q_scores)
                if bad_bases < max_bad_bases:
                    f_out.write(f"@{entry.header}\n{entry.sequence}\n+\n{entry.quality}\n".encode())
                    record_count += 1

        print(f"Completed {file_name}: {record_count} reads")

    except Exception as e:
        print(f"Error processing {file_name}: {str(e)}")
        if os.path.exists(output_file):
            os.remove(output_file)

def main(base_dir, min_quality=15, max_bad_bases=1, read="R1", read_region=None, ncores=4):
    """Simplified main function with dynamic core allocation"""
    split_dir = os.path.join(base_dir, "Split")
    fastq_files = [
        os.path.join(split_dir, f) 
        for f in os.listdir(split_dir) 
        if f.endswith(".fastq.gz") and f"_{read}_" in f
    ]

    if not fastq_files:
        print("Error: No FASTQ files detected")
        return

    actual_cores = min(ncores, len(fastq_files))
    print(f"Processing {len(fastq_files)} files using {actual_cores} cores")

    try:
        with mp.Pool(processes=actual_cores) as pool:
            tasks = [(f, base_dir, min_quality, max_bad_bases, read_region) 
                    for f in fastq_files]
            pool.starmap(filter_fastq_file, tasks)

    except KeyboardInterrupt:
        print("Process interrupted by user")
    finally:
        print("Processing completed")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Simplified FASTQ Quality Filter")
    parser.add_argument("--base_dir", required=True, help="Base directory with Split/ folder")
    parser.add_argument("--min_quality", type=int, default=15, help="Minimum Phred quality score")
    parser.add_argument("--max_bad_bases", type=int, default=1, help="Max allowed low-quality bases")
    parser.add_argument("--read", choices=["R1", "R2"], default="R1", help="Read direction to process")
    parser.add_argument("--ncores", type=int, default=4, help="Max CPU cores to use")
    parser.add_argument("--read_region", nargs="+", type=int, help="0-based positions to evaluate")

    args = parser.parse_args()
    
    # Input validation
    if args.read_region and any(i < 0 for i in args.read_region):
        raise ValueError("Read positions must be ≥0")

    main(
        base_dir=args.base_dir,
        min_quality=args.min_quality,
        max_bad_bases=args.max_bad_bases,
        read=args.read,
        read_region=args.read_region,
        ncores=args.ncores
    )
