"""
Script Name: group_fdr.py
Description: Calculate group FDR for PSMs mapping to reference or non-reference proteins.
Author: Lingyu Guan
Affiliation: Children's Hospital of Philadelphia (CHOP), Xing Lab
Email: guanl@chop.com
Date: 2026-10-07
"""

import os,argparse,re
import numpy as np
import pandas as pd
from scipy import stats

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Calculate group FDR for PSMs mapping to reference or non-reference proteins.')
    parser.add_argument('-r', '--reference', help='Protein reference index file', type=str, required=True)
    parser.add_argument('-t', '--target_psms', help='Target PSMs. Required', type=str, required=True)
    parser.add_argument('-d', '--decoy_psms', help='Decoy PSMs. Required', type=str, required=True)
    parser.add_argument('-o', '--output_file', help='Output PSMs with group-specific q-values', type=str, required=True)
    args = parser.parse_args()
    
    target_psms = args.target_psms
    decoy_psms = args.decoy_psms
    output_file = args.output_file
    protein_ref_file = args.reference

    protein_all_orf_type_dict = {}
    for line in open(protein_ref_file, 'r'):
        arr = line.rstrip('\n').split('\t')
        if line.startswith('#'):
            continue
        protein_all_orf_type_dict.setdefault(arr[0], set()).add(arr[2])

    protein_orf_type_dict = {}
    for protein_idx, orf_set in protein_all_orf_type_dict.items():
        if 'UniProt' in orf_set:
            protein_orf_type_dict[protein_idx] = 'Annotated'
        else:
            protein_orf_type_dict[protein_idx] = 'Novel'

    protein_decoy_orf_type_dict = {}
    for protein_idx, orf_type in protein_orf_type_dict.items():
        random_idx = protein_idx.replace('Protein_', 'Random_')
        protein_decoy_orf_type_dict[random_idx] = orf_type

    protein_orf_type_dict.update(protein_decoy_orf_type_dict)

    row_i = 0
    psm_anno_dict = {}
    for line in open(target_psms, 'r'):
        arr = line.rstrip('\n').split('\t')
        if arr[0] == 'PSMId':
            continue
        psm_anno_dict[row_i] = arr[:5]
        orf_list = []
        for protein_idx in arr[5:]:
            orf_list.append(protein_orf_type_dict[protein_idx])
        if 'Annotated' in orf_list:
            psm_anno_dict[row_i].append('Annotated')
        else:
            psm_anno_dict[row_i].append('Novel')
        psm_anno_dict[row_i].append(False)
        row_i += 1

    for line in open(decoy_psms, 'r'):
        arr = line.rstrip('\n').split('\t')
        if arr[0] == 'PSMId':
            continue
        psm_anno_dict[row_i] = arr[:5]
        orf_list = []
        for protein_idx in arr[5:]:
            orf_list.append(protein_orf_type_dict[protein_idx])
        if 'Annotated' in orf_list:
            psm_anno_dict[row_i].append('Annotated')
        else:
            psm_anno_dict[row_i].append('Novel')
        psm_anno_dict[row_i].append(True)
        row_i += 1

    df = pd.DataFrame.from_dict(
        psm_anno_dict,
        orient="index",
        columns=["PSMId", "score", "q-value", "posterior_error_prob", "peptide", "orf_type", "is_decoy"]
    )
    df["score"] = df["score"].astype(float)
    df["posterior_error_prob"] = df["posterior_error_prob"].astype(float)
    df["q-value"] = df["q-value"].astype(float)

    out = []
    for g, sub in df.groupby('orf_type'):
        sub = sub.sort_values('score', ascending=False).reset_index(drop=True)
        sub['cum_decoys'] = sub['is_decoy'].cumsum()
        sub['cum_targets'] = (~sub['is_decoy']).cumsum()
        sub['group_fdr'] = (sub['cum_decoys'] / sub['cum_targets']).replace([float('inf')], 1.0)
        sub['group_fdr'] = sub['group_fdr'].clip(upper=1.0)
        sub['group_q_value'] = sub['group_fdr'][::-1].cummin()[::-1]
        out.append(sub)

    result = pd.concat(out)
    result = result[~result['is_decoy']]
    
    psm_orf_type_dict = dict(zip(result['PSMId'], result['orf_type']))
    psm_grouped_q_value_dict = dict(zip(result['PSMId'], result['group_q_value']))
    
    output = open(output_file, 'w')
    for line in open(target_psms, 'r'):
        arr = line.rstrip('\n').split('\t')
        if arr[0] == 'PSMId':
            output.write('%s\t%s\t%s\t%s\n'%('\t'.join(arr[:5]), 'orf_type', 'group_q_value', '\t'.join(arr[5:])))
            continue
        psm_id = arr[0]
        orf_type = psm_orf_type_dict[psm_id]
        group_q_value = psm_grouped_q_value_dict[psm_id]
        output.write('%s\t%s\t%s\t%s\n'%('\t'.join(arr[:5]), orf_type, str(group_q_value), '\t'.join(arr[5:])))

    output.close()
