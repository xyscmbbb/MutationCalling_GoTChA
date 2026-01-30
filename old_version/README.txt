First, run 01 script to split the large fastq.gz files and filter out sequences with low quality.
#######################################################
Then start mutation calling. Here is one example script:
#######################################################

#!/bin/bash

# Get all folder names under the specified directory
mut_name="BRCC3"
base_dir="/home/xuyushan/Gotcha/JS_184/Split/Filtered"
output_dir="/home/xuyushan/Gotcha/JS_184/${mut_name}"
ncores=4
reverse="TRUE"
chunk_size=2000

# Function to process each directory
process_dir() {
    dir=$1
    dir_name=$(basename "$dir")
    log_file="$output_dir/logs/${dir_name}.log"
    
    echo "Processing directory: $dir_name" | tee -a "$log_file"

    # Run the R script
    Rscript 02_PrimedReads_Genotyping.R \
    --input.dir="$base_dir/$dir_name/" \
    --reverse.complement=${reverse} \
    --testing=FALSE \
    --which.read="R1" \
    --primer.sequence="GCGGTTCATCTCGAGTCTGACGCTTTCCTCGTTTGTCTCAACCACGCTCTGAGCACAGAGAAGGAGGAAGTAATGGGGCTGTGCATAGGGGAGG" \
    --wt.sequence="GTG" \
    --mut.sequence="GGG" \
    --mutation.start=94 \
    --mutation.end=97 \
    --chunk.size=${chunk_size} \
    --out.file.path="$output_dir/genotyped_$dir_name.csv" \
    --ncores=${ncores} \
    | tee -a "$log_file"

    echo "Matching barcodes using hamming distance..." | tee -a "$log_file"
    # Run the Python script
    python 03_MatchBarcodes.py \
    --genotype_df_file "$output_dir/genotyped_$dir_name.csv" \
    --input_whitelist_file "/home/xuyushan/Gotcha/737K-cratac-v1.txt" \
    --output_genotype_file "${output_dir}/cb_matched_genotyped_${dir_name}_outs.csv" \
    --chunk_size ${chunk_size} --ncores ${ncores} --reverse ${reverse} \
    | tee -a "$log_file"
}

export -f process_dir

# Create logs directory if it doesn't exist
mkdir -p "$output_dir/logs"

# Iterate over each folder in the base directory and run process_dir in parallel
for dir in "$base_dir"/*/; do
    process_dir "$dir" &
done

# Wait for all background processes to complete
wait

# Merge all the output files into one
python 04_MergeCalls.py \
--input_dir "${output_dir}" \
--output_file "${output_dir}/cb_matched_genotyped_outs_agg.csv" \
| tee -a "$output_dir/logs/merge.log"

echo "All files have been processed and combined into ${output_dir}/cb_matched_genotyped_outs_agg.csv" | tee -a "$output_dir/logs/merge.log"
echo "Copying the table into Terra workspace..."
gsutil cp ${output_dir}/cb_matched_genotyped_outs_agg.csv gs://fc-2ff175b6-ebcb-4268-8aed-ff992838a63a/JS_184/gotcha_outs/${mut_name}_CB_matched_genotyped_outs.csv


