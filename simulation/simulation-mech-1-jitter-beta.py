#!/usr/bin/env python
# coding: utf-8

import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.spatial import distance_matrix

# main
def main(kappa, f_output):
    # params
    v = 2
    d = 1
    L = 100
    N = 20
    num_iter = 1e5

    # attractiveness - uniform eta
    eta_base = np.linspace(0.05, 0.95, N)
    eta = np.random.beta(eta_base * kappa, (1 - eta_base) * kappa)

    # edge age matrix
    tau = np.zeros([N, N])
    tau_history = []

    # position
    pos = np.random.rand(N, 2) * L

    ## data frame to store edge ages and indices
    df_tau = pd.DataFrame()

    for i in np.arange(num_iter):
        # distance matrix
        dist = distance_matrix(pos, pos)

        # adjacency matrix
        A = 1 * (dist < d)
        np.fill_diagonal(A, 0)

        # edges to disappear
        edge_disappear = np.logical_and(tau != 0, A == 0)

        x, y = np.where(edge_disappear)
        if len(x) > 0:
            x, y = x[x<y], y[x<y]
            df_tau_cursor = pd.DataFrame({'i': x, 'j': y, 'tau': tau[x, y].astype(int)})
            df_tau = pd.concat([df_tau, df_tau_cursor])

        # record ages, and set ages as 0, for the edges to disappear
        tau_history = np.append(tau_history, tau[edge_disappear])
        tau[edge_disappear] = 0

        ## update edge age
        tau += A

        # will move or not?
        will_move = (np.random.rand(N) > np.max(A.dot(np.diag(eta)), 1))

        # resample eta for agents who will move
        eta[will_move] = np.random.beta(eta_base[will_move] * kappa, (1 - eta_base[will_move]) * kappa)

        # move
        angle = np.random.rand(N) * np.pi * 2
        d_pos = np.array([np.cos(angle), np.sin(angle)]).T * np.array([will_move, will_move]).T * v

        pos += d_pos
        pos = np.abs(pos)
        pos[pos > L] = 2 * L - pos[pos > L]

        if not i % 1000:
            print('Iteration: ', i, ', No. triangles: ', np.trace(np.linalg.matrix_power(A, 3)) / 6)


    # add unique group IDs
    df_tau['group_id'] = df_tau.groupby(['i', 'j']).ngroup()

    # convert to 1-based index
    df_tau[['i', 'j', 'group_id']] += 1

    # save data
    df_tau.to_csv(f_output, index=False)

# entrance
if __name__ == '__main__':
    kappa = float(sys.argv[1])
    f_output = sys.argv[2]

    main(kappa, f_output)
