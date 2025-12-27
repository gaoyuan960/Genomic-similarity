# -*- coding: utf-8 -*-
"""
Created on Tue Nov 11 18:10:02 2025

@author: dnt
"""

import numpy as np
import pandas as pd
import os


nt_table = ['t','c', 'a', 'g']
dnt_table = [nt1+nt2 for nt1 in nt_table for nt2 in nt_table]
dnts_table = [dnt1+dnt2 for dnt1 in dnt_table for dnt2 in dnt_table]
codon_table = [nt1+nt2+nt3 for nt1 in nt_table for nt2 in nt_table for nt3 in nt_table]
codon_table1 = codon_table.copy()

stop_codon = ['taa', 'tag', 'tga']
stop_codonpair = [i+j for i in stop_codon for j in stop_codon]

codonpair_table0 = [codon0 + codon1 for codon0 in codon_table1 for codon1 in codon_table1]
codonpair_table = []
for cp in codonpair_table0:
    if cp not in stop_codonpair:
        codonpair_table.append(cp)


print(len(codonpair_table0))
dnt_category = ['n12', 'n23','n31']
dntpair_category = ['n12m12', 'n23m23','n31m31','n12n31','n23m12','n31m23']
dntpair_cols_list = ['Freq_'+ dnts + '_' + dnts_cat for dnts_cat in dntpair_category for dnts in dnts_table]


def distance(vec1, vec2):
    dot_product = np.dot(vec1, vec2)
    norm_vec1 = np.linalg.norm(vec1)
    norm_vec2 = np.linalg.norm(vec2)
    cos_similarity = dot_product / (norm_vec1 * norm_vec2)
    euc_distance = np.sqrt(np.sum((vec1-vec2) **2))
    return dot_product, cos_similarity, euc_distance

path_h7n9 = '../counting/'

# 调整片段列表，包含MP和NS
seglst = ['PB2', 'PB1', 'PA', 'HA', 'NP', 'NA', 'MP', 'NS']
# 调整参考文件列表，对应以H7N9_orf.csv结尾的文件
reffiles = [
    'df_dcrcp_counting_PB2_H7N9_orf.csv',
    'df_dcrcp_counting_PB1_H7N9_orf.csv',
    'df_dcrcp_counting_PA_H7N9_orf.csv',
    'df_dcrcp_counting_HA_H7N9_orf.csv',
    'df_dcrcp_counting_NP_H7N9_orf.csv',
    'df_dcrcp_counting_NA_H7N9_orf.csv',
    'df_dcrcp_counting_MP_H7N9_orf.csv',
    'df_dcrcp_counting_NS_H7N9_orf.csv'
]

# 建立片段映射关系：参考片段 -> labels文件中的对应片段
segment_map = {
    'PB2': 'PB2',
    'PB1': 'PB1',
    'PA': 'PA',
    'HA': 'HA',
    'NP': 'NP',
    'NA': 'NA',
    'MP': 'M1',
    'NS': 'NS1'
}

for i in range(8):
    reffile = reffiles[i]
    ref_seg = seglst[i]
    label_seg = segment_map[ref_seg]  # 获取对应的labels片段
    genename = 'ref_h7n9_' + ref_seg
    label = '_' + label_seg + '_'  # 构建labels文件的匹配标识
    
    # 读取当前参考文件（H7N9_orf.csv结尾）
    df_ref = pd.read_csv(path_h7n9 + reffile, index_col='seqID')
    print(df_ref.shape)
    array_refs = np.array(df_ref[dntpair_cols_list])
    print(array_refs.shape)
    indexrefs = df_ref.index.tolist()
    
    # 遍历目录下文件，寻找匹配的labels_98787.csv文件
    for file in os.listdir(path_h7n9):
        if file.endswith('labels_98787.csv') and file.count(label) == 1:
            print(file)
            
            df_H7N9 = pd.read_csv(path_h7n9 + file, index_col='seqID')
            indexlst = df_H7N9.index.tolist()
            
            df_dcr = df_H7N9[dntpair_cols_list]
            
            dp_all, cs_all, ed_all = [], [], []
            
            for j in range(df_dcr.shape[0]):
                dp_ref, cs_ref, ed_ref = [], [], []
                vecj = np.array(df_dcr.iloc[j,:])
                
                for k in range(array_refs.shape[0]):
                    veck = array_refs[k, :]
                    distanceV = distance(vecj, veck)
                    dp_ref.append(distanceV[0])
                    cs_ref.append(distanceV[1])
                    ed_ref.append(distanceV[2])
                
                dp_all.append(dp_ref)
                cs_all.append(cs_ref)
                ed_all.append(ed_ref)
            
            arr_dp = np.array(dp_all)
            arr_cs = np.array(cs_all)
            arr_ed = np.array(ed_all)
            
            df_dp = pd.DataFrame(data=arr_dp, columns=indexrefs, index=indexlst)
            df_cs = pd.DataFrame(data=arr_cs, columns=indexrefs, index=indexlst)
            df_ed = pd.DataFrame(data=arr_ed, columns=indexrefs, index=indexlst)
            print(file, df_dp.shape)
            
            df_dp.to_csv('df_dot_product_to_' + genename + file[17:-4] + '.csv')
            df_cs.to_csv('df_cos_similarity_to_' + genename + file[17:-4] + '.csv')
            df_ed.to_csv('df_euc_distance_to_'+ genename + file[17:-4] + '.csv')