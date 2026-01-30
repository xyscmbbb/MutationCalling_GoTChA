import pandas as pd
import argparse
import glob
import os

# Function to aggregate the genotyped outputs

def aggregate_genotyped_output(input_dir, output_file):
    # Find all CSV files matching the pattern
    csv_files = glob.glob(os.path.join(input_dir, '*outs.csv'))
    print("Load in csv files...")
    
    # Check if there are any matching files
    if not csv_files:
        print(f"No CSV files found in {input_dir} matching the pattern '*outs.csv'")
        return

    # Read and concatenate all CSV files
    df_list = [pd.read_csv(file) for file in csv_files]
    df = pd.concat(df_list, ignore_index=True)
    print(df.head)

    # Drop rows with NaN values before groupby
    df = df.dropna()

    # Define aggregation functions
    
    agg_funcs_1 = {
        'sequences': lambda x: "|".join(x.dropna().astype(str)),
        'WT': 'sum',
        'MUT': 'sum'
    }
    
    agg_funcs_2 = {
        'sequences': lambda x: ";".join(x.dropna().astype(str)),
        'CB': lambda x: ";".join(x.dropna().astype(str)),
        'WT': 'sum',
        'MUT': 'sum'
    }
    
    # Aggregate the data
    # group same CB from different Filtered files
    df_tmp = df.groupby(['CB', 'WhiteListMatch'], as_index=False).agg(agg_funcs_1)
    # group CB that match the same whitelist
    df_agg = df_tmp.groupby('WhiteListMatch', as_index=False).agg(agg_funcs_2)

    # Calculate MUTfraction
    df_agg['MUTfraction'] = df_agg['MUT'] / (df_agg['WT'] + df_agg['MUT'])
    
    # Rename columns
    df_agg = df_agg.rename(columns={'WT': 'WTcount', 'MUT': 'MUTcount'})
    
    num_rows_with_nan = ((df_agg['WTcount'] == 0) & (df_agg['MUTcount'] == 0)).sum()
    print(f"Number of cells that have primer sequence and matched barcode but not have either WT or MUT: {num_rows_with_nan}")
    print(f"% of these cells: {num_rows_with_nan/df_agg.shape[0] * 100:.2f}%")
    
    mean_mutation_fraction = df_agg["MUTfraction"].mean()
    print(f"The average of mutation fraction: {mean_mutation_fraction}")

    # Save the aggregated data to a CSV file
    df_agg.to_csv(output_file, index=False)

    # Print the number of remaining cells
    print(f"{len(df_agg)} cells remained.")
    print(f"Data frame saved to {output_file}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Cell genotyping aggregation")
    parser.add_argument('--input_dir', type=str, required=True, help="Path to the directory containing the input CSV files")
    parser.add_argument('--output_file', type=str, required=True, help="Path to the output CSV file")
    
    args = parser.parse_args()

    aggregate_genotyped_output(args.input_dir, args.output_file)

