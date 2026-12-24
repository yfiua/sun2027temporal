#!/usr/bin/env python3
# coding: utf-8

import sys
import pandas as pd
import numpy as np
from tqdm import tqdm
from scipy import sparse

# main
def main(f_input_tij, f_input_metadata, f_output):
    # load data
    df_tij = pd.read_csv(f_input_tij, sep=' |\t', header=None, names=['t', 'i', 'j', 'class_i', 'class_j'])
    df_metadata = pd.read_csv(f_input_metadata, sep='\t', header=None, names=['sensorID', 'class', 'gender'])

    # Map node IDs to 0, 1, 2, ...
    node_ids = np.sort(np.unique(df_tij[['i', 'j']].values))
    node_id_mapping = { node_id : i for i, node_id in enumerate(node_ids) }

    # gender mapping
    gender_mapping = { 'M': 1, 'F': 2 }

    # replace node IDs
    df_tij[['i', 'j']] = df_tij[['i', 'j']].replace(node_id_mapping)

    # replace node IDs after removing non-existing IDs in the contact data
    df_metadata = df_metadata[df_metadata['sensorID'].isin(node_ids)]
    df_metadata['sensorID'] = df_metadata['sensorID'].replace(node_id_mapping)
    df_metadata['gender'] = df_metadata['gender'].replace(gender_mapping)
    df_metadata = df_metadata[df_metadata['gender'].isin([1, 2])]

    # make it undirected
    df_tij = pd.concat([df_tij, df_tij.rename(columns={'i': 'j', 'j': 'i'})], ignore_index=True)

    # Compute contact duration distribution
    min_t, max_t = df_tij['t'].min(), df_tij['t'].max()
    max_id = df_tij['j'].max() + 1

    ## triangle age matrix
    tau = {}
    tau_history, i_history, j_history, k_history = [], [], [], []

    ## function to get triangles, assuming i < j < k
    def get_triangles(A):
        B = A @ A
        B = np.logical_and(A, B)
        i, j = np.where(B)

        for i_, j_ in zip(i, j):
            if i_ < j_:
                k = np.where(np.logical_and(A[i_, :], A[j_, :]))[0]
                for k_ in k:
                    if j_ < k_:
                        yield i_, j_, k_

    t_interval = 20
    for t in tqdm(np.arange(min_t, max_t + t_interval, t_interval)):
        df_cursor = df_tij[np.logical_and(df_tij['t'] >= t, df_tij['t'] < (t + t_interval))]

        # overall
        A = np.zeros([max_id, max_id])
        A[df_cursor['i'].values, df_cursor['j'].values] = 1

        # set for the triangles
        A_3 = {(i, j, k) for i, j, k in get_triangles(A)}

        ## triangles to disappear, i.e., tau > 0 and not in A_3
        triangles_disappear = {k: tau[k] for k in tau.keys() if k not in A_3}

        ## get indices for the triangles to disappear
        if len(triangles_disappear) > 0:
            i_disappear, j_disappear, k_disappear = zip(*triangles_disappear.keys())

            ## record ages, i, j, k, and set ages as 0, for the triangles to disappear
            tau_history = np.append(tau_history, list(triangles_disappear.values()))
            i_history = np.append(i_history, i_disappear)
            j_history = np.append(j_history, j_disappear)
            k_history = np.append(k_history, k_disappear)

            # remove the triangles to disappear
            for k in triangles_disappear.keys():
                del tau[k]

        ## update triangle age
        for k in A_3:
            if k in tau:
                tau[k] += 1
            else:
                tau[k] = 1

    # Save data as CSV
    df_triangles = pd.DataFrame({'i': i_history, 'j': j_history, 'k': k_history, 'tau': tau_history}).astype(int)

    ## add unique group IDs
    df_triangles['group_id'] = df_triangles.groupby(['i', 'j', 'k']).ngroup()

    ## merge metadata
    df_triangles = pd.merge(df_triangles, df_metadata, how='left', left_on='i', right_on='sensorID')
    df_triangles = pd.merge(df_triangles, df_metadata, how='left', left_on='j', right_on='sensorID', suffixes=['_i', '_j'])
    df_triangles = pd.merge(df_triangles, df_metadata, how='left', left_on='k', right_on='sensorID').rename(columns={'gender': 'gender_k'})
    df_triangles = df_triangles[['i', 'j', 'k', 'gender_i', 'gender_j', 'gender_k', 'group_id', 'tau']].fillna(0).astype(int)

    # save data as CSV
    df_triangles.to_csv(f_output, index=False)

if __name__ == '__main__':
    f_input_tij = sys.argv[1]
    f_input_metadata = sys.argv[2]
    f_output = sys.argv[3]

    main(f_input_tij, f_input_metadata, f_output)
