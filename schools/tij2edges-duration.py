#!/usr/bin/env python3
# coding: utf-8

import sys
import pandas as pd
import numpy as np
from tqdm import tqdm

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

    ## enforce i < j
    cond = (df_tij['i'] > df_tij['j'])
    df_tij.loc[cond, ['i', 'j']] = df_tij.loc[cond, ['j', 'i']].values

    # Compute contact duration distribution
    min_t, max_t = df_tij['t'].min(), df_tij['t'].max()
    max_id = df_tij['j'].max() + 1

    ## edge age matrix
    tau = np.zeros([max_id, max_id])
    tau_history, i_history, j_history = [], [], []

    t_interval = 20
    for t in tqdm(np.arange(min_t, max_t + t_interval, t_interval)):
        df_cursor = df_tij[np.logical_and(df_tij['t'] >= t, df_tij['t'] < (t + t_interval))]

        # overall
        A = np.zeros([max_id, max_id])
        A[df_cursor['i'].values, df_cursor['j'].values] = 1

        ## edges to disappear
        edge_disappear = np.logical_and(tau != 0, A == 0)

        ## get i and j for the edges to disappear
        i_disappear, j_disappear = np.where(edge_disappear)

        ## record ages, i, j, and set ages as 0, for the edges to disappear
        tau_history = np.append(tau_history, tau[edge_disappear])
        i_history = np.append(i_history, i_disappear)
        j_history = np.append(j_history, j_disappear)
        tau[edge_disappear] = 0

        ## update edge age
        tau += A

    # construct DataFrame
    df_contact_duration = pd.DataFrame({'i': i_history, 'j': j_history, 'tau': tau_history}).astype(int)

    ## add unique group IDs
    df_contact_duration['group_id'] = df_contact_duration.groupby(['i', 'j']).ngroup()

    ## merge metadata
    df_contact_duration = pd.merge(df_contact_duration, df_metadata, how='left', left_on='i', right_on='sensorID')
    df_contact_duration = pd.merge(df_contact_duration, df_metadata, how='left', left_on='j', right_on='sensorID', suffixes=['_i', '_j'])
    df_contact_duration = df_contact_duration[['i', 'j', 'gender_i', 'gender_j', 'group_id', 'tau']].fillna(0).astype(int)

    # save data as CSV
    df_contact_duration.to_csv(f_output, index=False)

if __name__ == '__main__':
    f_input_tij = sys.argv[1]
    f_input_metadata = sys.argv[2]
    f_output = sys.argv[3]

    main(f_input_tij, f_input_metadata, f_output)
