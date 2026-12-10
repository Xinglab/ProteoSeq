import os,sys,argparse
import pandas as pd
import numpy as np


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Apply median normalization on peptide/protein intensity.')
    parser.add_argument('-i', '--input_file', help='Input intensity table', type=str, required=True)
    parser.add_argument('-o', '--output_file', help='Output normalized table', type=str, required=True)
    parser.add_argument('--skipped_columns', help='Skipped columns, comma splitted. default=1', default='1', type=str)
    parser.add_argument('--input_log2', help='Set to true to if the input is log2 transformed', action='store_true')
    args = parser.parse_args()

    input_file = args.input_file
    output_file = args.output_file
    skipped_idx = [int(x) - 1 for x in args.skipped_columns.split(',') if x.strip()] if args.skipped_columns else []

    df = pd.read_csv(input_file, sep='\t', header=0)
    skipped_cols = set(df.columns[skipped_idx])
    value_cols = [c for c in df.columns if c not in skipped_cols]

    values = df[value_cols].apply(pd.to_numeric, errors='coerce').replace(0, np.nan)
    if args.input_log2:
        print('Input is log2 transformed, will apply median normalization in raw value.')
        values = 2 ** values - 1  # convert log2 to raw values

    median_values = values.median(axis=0)        # one median per column
    global_median = median_values.median()
    normalized = values - (median_values - global_median)
    normalized = normalized.fillna(0)
    output = df.copy()
    output[value_cols] = normalized

    output.to_csv(output_file, sep='\t', index=False)