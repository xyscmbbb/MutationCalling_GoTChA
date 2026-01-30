#!/bin/bash

# Function to split a single FASTQ file
split_fastq_file() {
    local file_path="$1"
    local output_dir="$2"
    local reads_per_chunk="$3"

    local file_name=$(basename "$file_path")
    local original_name="${file_name%.fastq.gz}"  # Remove .fastq.gz extension
    local chunk_prefix="${output_dir}/Split_"     # Prefix now ends with "Split_"

    # Export variables needed in the --filter command
    export output_dir
    export original_name

    mkdir -p "$output_dir"

    echo "DEBUG: Output directory is $output_dir"
    echo "DEBUG: Chunk prefix is $chunk_prefix"
    echo "Processing $file_name..."

    # Split the input and compress chunks directly with desired naming
    pigz -dc "$file_path" | \
    split -l $((reads_per_chunk * 4)) - \
          --filter 'suffix=$(basename "$FILE"); suffix=${suffix#Split_}; \
                    pigz > "$output_dir/Split_${suffix}_${original_name}.fastq.gz"' \
          "$chunk_prefix"

    echo "Finished splitting and compressing $file_name"
}

export -f split_fastq_file  # Export the function for parallel execution

# Main script logic
if [[ $# -lt 4 ]]; then
    echo "Usage: $0 <input_file_or_dir> <output_dir> <reads_per_chunk> <num_cores>"
    exit 1
fi

input_path="$1"
output_dir="$2"
reads_per_chunk="$3"
num_cores="$4"

# Check if input is a file or directory
if [[ -f "$input_path" ]]; then
    # Single file specified
    fastq_files=("$input_path")
elif [[ -d "$input_path" ]]; then
    # Directory specified, find all FASTQ files
    fastq_files=$(find "$input_path" -name "*.fastq.gz")
else
    echo "Error: Input path is neither a valid file nor directory."
    exit 1
fi

# Check if any FASTQ files were found or specified
if [[ -z "$fastq_files" ]]; then
    echo "Error: No FASTQ files detected."
    exit 1
fi

# Create the output directory for split files
mkdir -p "$output_dir/Split"

echo "FASTQ files to be processed:"
echo "$fastq_files"

# Use GNU parallel to run the splitting in parallel
echo "$fastq_files" | parallel -j "$num_cores" split_fastq_file {} "$output_dir/Split" "$reads_per_chunk"

echo "------- DONE! -------"
