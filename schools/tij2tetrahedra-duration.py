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

    # get boundaries for t and node IDs
    min_t, max_t = df_tij['t'].min(), df_tij['t'].max()
    max_id = df_tij['j'].max() + 1

    ## tetrahedra age matrix
    tau = {}
    tau_history, i_history, j_history, k_history, l_history = [], [], [], [], []

    ## function to get triangles, assuming i < j < k
    def get_triangles(A):
        # get triangles (i, j are connected by an edge and a 2-hop path)
        B = np.logical_and(A, A @ A)
        i, j = np.where(B)

        for i_, j_ in zip(i, j):
            if i_ < j_:
                k = np.where(np.logical_and(A[i_, :], A[j_, :]))[0]
                for k_ in k:
                    if j_ < k_:
                        yield i_, j_, k_

    ## function to get tetrahedra
    def get_tetrahedra(A):
        # get triangles first
        i, j, k = zip(*get_triangles(A))

        for i_, j_, k_ in zip(i, j, k):
            # l is the fourth node that forms a tetrahedron with i, j, k
            l = np.where(A[i_, :] * A[j_, :] * A[k_, :])[0]
            for l_ in l:
                if k_ < l_:
                    yield i_, j_, k_, l_

    t_interval = 20
    for t in tqdm(np.arange(min_t, max_t + t_interval, t_interval)):
        df_cursor = df_tij[np.logical_and(df_tij['t'] >= t, df_tij['t'] < (t + t_interval))]

        # overall
        A = np.zeros([max_id, max_id])
        A[df_cursor['i'].values, df_cursor['j'].values] = 1

        # set for all tetrahedra
        try:
            set_tetrahedra = {(i, j, k, l) for i, j, k, l in get_tetrahedra(A)}
        except ValueError:
            # if no tetrahedra found, continue
            set_tetrahedra = set()

        ## tetrahedra to disappear, i.e., tau > 0 and not in set_tetrahedra
        tetrahedra_disappear = {k: tau[k] for k in tau.keys() if k not in set_tetrahedra}

        ## get indices for the tetrahedra to disappear
        if len(tetrahedra_disappear) > 0:
            i_disappear, j_disappear, k_disappear, l_disappear = zip(*tetrahedra_disappear.keys())

            ## record ages, i, j, k, l, and set ages as 0, for the edges to disappear
            tau_history = np.append(tau_history, list(tetrahedra_disappear.values()))
            i_history = np.append(i_history, i_disappear)
            j_history = np.append(j_history, j_disappear)
            k_history = np.append(k_history, k_disappear)
            l_history = np.append(l_history, l_disappear)

            # remove the tetrahedra to disappear
            for k in tetrahedra_disappear.keys():
                del tau[k]

        ## update tetrahedra age
        for k in set_tetrahedra:
            if k in tau:
                tau[k] += 1
            else:
                tau[k] = 1

    # Save data as CSV
    df_tetrahedra =  pd.DataFrame({'i': i_history, 'j': j_history, 'k': k_history, 'l': l_history, 'tau': tau_history}).astype(int)

    ## add unique group IDs
    df_tetrahedra['group_id'] = df_tetrahedra.groupby(['i', 'j', 'k', 'l']).ngroup()

    ## merge metadata
    df_tetrahedra = pd.merge(df_tetrahedra, df_metadata, how='left', left_on='i', right_on='sensorID')
    df_tetrahedra = pd.merge(df_tetrahedra, df_metadata, how='left', left_on='j', right_on='sensorID', suffixes=['_i', '_j'])
    df_tetrahedra = pd.merge(df_tetrahedra, df_metadata, how='left', left_on='k', right_on='sensorID')
    df_tetrahedra = pd.merge(df_tetrahedra, df_metadata, how='left', left_on='l', right_on='sensorID', suffixes=['_k', '_l'])
    df_tetrahedra = df_tetrahedra[['i', 'j', 'k', 'l', 'gender_i', 'gender_j', 'gender_k', 'gender_l', 'group_id', 'tau']].fillna(0).astype(int)

    # save data as CSV
    df_tetrahedra.to_csv(f_output, index=False)

if __name__ == '__main__':
    f_input_tij = sys.argv[1]
    f_input_metadata = sys.argv[2]
    f_output = sys.argv[3]

    main(f_input_tij, f_input_metadata, f_output)
