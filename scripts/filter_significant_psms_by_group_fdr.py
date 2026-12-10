"""
Script Name: filter_significant_psms.py
Description: Select significant PSMs in Percolator output.
Author: Lingyu Guan
Affiliation: Children's Hospital of Philadelphia (CHOP), Xing Lab
Email: guanl@chop.com
Date: 2026-10-07
"""

import os,argparse

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Select significant PSMs in Percolator output.')
    parser.add_argument('-i', '--input_file', help='Input file from Percolator. Required', type=str, required=True)
    parser.add_argument('-o', '--output_file', help='Output file', type=str)
    parser.add_argument('-q', '--qvalue_column', help='Column name for FDR threshold, default=group_q_value', type=str, default='group_q_value')
    parser.add_argument('-g', '--group_column', help='Column name for group assignment, default=group', type=str, default='group')
    parser.add_argument('--groups', help='Groups for filtering', type=str, nargs='+', required=True)
    parser.add_argument('--cutoffs', help='FDR cutoffs for each group, in the same order as groups', type=float, nargs='+', required=True)
    args = parser.parse_args()

    input_file = args.input_file
    output_file = args.output_file
    qvalue_column = args.qvalue_column
    group_column = args.group_column
    groups = args.groups
    cutoffs = args.cutoffs
    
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
        group = arr[header_dict[group_column]]
        if group not in groups:
            continue
        cutoff = cutoffs[groups.index(group)]
        if qvalue >= cutoff:
            continue
        output.write(line)

    output.close()



