import pandas as pd

def outliers(row, mut_thre, wt_thre, frac_thre):
    row['transf_WT'] = row['WTcount']
    row['transf_MUT'] = row['MUTcount']
    min_thre = min(wt_thre,mut_thre)
    if row['WTcount'] == 0 and row['MUTcount'] == 0:
        row['quadrant_class'] = row['genotype_pred'] = 'NA'
    elif row['WTcount'] == 0 and row['MUTcount'] >= mut_thre:
        row['quadrant_class'] = row['genotype_pred'] = 'MUT'
    elif row['WTcount'] >= wt_thre and row['MUTcount'] == 0:
        row['quadrant_class'] = row['genotype_pred'] = 'WT'

    elif max(row['WTcount'],row['MUTcount']) >= min_thre and row['MUTfraction'] >= frac_thre:
        row['quadrant_class'] = row['genotype_pred'] = 'MUT'
    elif max(row['WTcount'],row['MUTcount']) >= min_thre and (1-row['MUTfraction']) >= frac_thre:
        row['quadrant_class'] = row['genotype_pred'] = 'WT'   

    elif row['WTcount'] >= min_thre and row['MUTcount'] >= min_thre and 0.4<=row['MUTfraction']<=0.6:
        row['quadrant_class'] = row['genotype_pred'] = 'HET'
    else:
        row['quadrant_class'] = row['genotype_pred'] = 'NA'
    return row

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Noise Correction Script")
    parser.add_argument('--input_file', type=str, required=True, help="Path to the MutationCalling output CSV file")
    parser.add_argument('--mutation', type=str, required=True, help="The mutated gene name")
    parser.add_argument('--output_dir', type=str, required=True, help="Path to the output files (need '/')")
    parser.add_argument('--noise_thre', type=int, required=False, help="The threshold of defining cells as with low counts")
    parser.add_argument('--mut_thre', type=int, required=True, help="The threshold of MUTcount for mutated cells")
    parser.add_argument('--wt_thre', type=int, required=True, help="The threshold of WTcount for wild type cells")
    parser.add_argument('--frac_thre', type=float, required=True, help="The threshold of WTfraction for distinguishing wild type or mutated cells")

    args = parser.parse_args()

    input_file = args.input_file
    mutation = args.mutation
    output_dir = args.output_dir
    noise_thre = args.noise_thre
    wt_thre = args.wt_thre
    mut_thre = args.mut_thre
    frac_thre = args.frac_thre


    print("Reading in file.")
    genotyping = pd.read_csv(input_file)
    print("Number of cells: "+str(genotyping.shape[0]))
    # Filter based on threshold
    typing = genotyping[(genotyping['WTcount'] > noise_thre) & (genotyping['MUTcount'] > noise_thre)].copy()
    remaining = genotyping[~((genotyping['WTcount'] > noise_thre) & (genotyping['MUTcount'] > noise_thre))].copy()

    print("Saving cells that need noise correction...")
    typing.to_csv(output_dir+mutation+'_genotype_need_corr.csv')
    
    print(f"Handling {remaining.shape[0]} cells with low MUTcount and WTcount...")
    remaining = remaining.apply(outliers, axis=1, args=(mut_thre, wt_thre,frac_thre))
    remaining = remaining.drop(['CB','sequences'],axis =1)
    remaining = remaining.set_index("WhiteListMatch")
    index = remaining[['WTcount', 'MUTcount']].dropna().index
    remaining = remaining.loc[index,:]
    #print("Number of cells: "+str(remaining.shape[0]))
    print(f"{sum(remaining['genotype_pred'] == 'WT')} WT cells were found.")
    print(f"{sum(remaining['genotype_pred'] == 'MUT')} MUT cells were found.")
    print(f"{sum(remaining['genotype_pred'] == 'HET')} HET cells were found.")
    output_file = output_dir+mutation+'_genotype_labels_low_counts.csv'
    remaining.to_csv(output_file)
    print(f"Results are saved in: {output_file}")

    print("Done!")