"""
Script Name: filter_significant_psms.py
Description: Select significant PSMs in Percolator output.
Author: Lingyu Guan
Affiliation: Children's Hospital of Philadelphia (CHOP), Xing Lab
Email: guanl@chop.com
Date: 2025-06-19
"""

import os,argparse

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Select significant PSMs in Percolator output.')
    parser.add_argument('-i', '--input_file', help='Input file from Percolator. Required', type=str, required=True)
    parser.add_argument('-o', '--output_file', help='Output file', type=str)
    parser.add_argument('-c', '--qvalue_column', help='Column name for FDR threshold, default=q-value', type=str, default='q-value')
    parser.add_argument('-f', '--fdr', help='FDR threshold, default=0.05', type=float, default='0.05')
    args = parser.parse_args()

    input_file = args.input_file
    output_file = args.output_file
    fdr_thred = float(args.fdr)
    qvalue_column = args.qvalue_column

    output = open(output_file, 'w')
    header_dict = {}
    for line in open(input_file, 'r'):
        arr = line.rstrip('\n').split('\t')
        if len(header_dict)==0:
            for i in range(len(arr)):
                header_dict[arr[i]] = i
            output.write(line)
            continue
        qvalue = float(arr[header_dict[qvalue_column]])
        if qvalue >= fdr_thred:
            continue
        output.write(line)

    output.close()



