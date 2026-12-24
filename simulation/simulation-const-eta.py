#!/usr/bin/env python3
# coding: utf-8

import sys
import pandas as pd
import numpy as np
from scipy.spatial.distance import cdist

# main
# d: diameter
# f_output: output file
def main(d, f_output):
    # params
    v = 1
    L = 100
    N = 200
    num_iter = 1e5
    eta_consts = [ .0, .5 ]

    np.random.seed(20261126)

    ## data frame to store edge ages and eta values
    df_tau = pd.DataFrame()

    # loop all eta values
    for eta_const in eta_consts:
        # attractiveness - constant eta
        eta = np.ones(N) * eta_const

        ## matrix: pairwise products of eta
        z = np.outer(eta, eta)
        np.fill_diagonal(z, 0)

        # edge age matrix
        tau = np.zeros([N, N])
        tau_history = []

        # position
        pos = np.random.rand(N, 2) * L

        for i in np.arange(num_iter):
            # distance matrix
            dist = cdist(pos, pos)

            # adjacency matrix
            A = 1 * (dist < d)
            np.fill_diagonal(A, 0)

            # edges to disappear
            edge_disappear = np.logical_and(tau != 0, A == 0)
            # record ages, and set ages as 0, for the edges to disappear
            tau_history = np.append(tau_history, tau[edge_disappear])
            tau[edge_disappear] = 0

            ## update edge age
            tau += A

            # will move or not?
            will_move = (np.random.rand(N) > np.max(A.dot(np.diag(eta)), 1))

            # move
            angle = np.random.rand(N) * np.pi * 2
            d_pos = np.array([np.cos(angle), np.sin(angle)]).T * np.array([will_move, will_move]).T * v

            pos += d_pos
            pos = np.abs(pos)
            pos[pos > L] = 2 * L - pos[pos > L]

            if not i % 1000:
                print('Iteration: ', i, ', No. triangles: ', np.trace(np.linalg.matrix_power(A, 3)) / 6)

        # record taus
        df_tau_cursor = pd.DataFrame({'tau': np.int32(tau_history), 'eta': eta_const})
        df_tau = pd.concat([df_tau, df_tau_cursor])

    # save data
    df_tau.to_csv(f_output, index=False)

# entrance
if __name__ == '__main__':
    d = float(sys.argv[1])
    f_output = sys.argv[2]

    main(d, f_output)
