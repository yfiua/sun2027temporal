#!/usr/bin/env python3
# coding: utf-8

import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import tqdm
from scipy.spatial import distance_matrix

# params
v = 2
d = 1
L = 200
N = 200
num_iter = 2e4

lambd = 1
offset = .25

# edge age matrix
tau = np.zeros([N, N])
tau_history = []

# position
pos = np.random.rand(N, 2) * L

## data frame to store edge ages and indices
df_tau = pd.DataFrame()

for i in tqdm.tqdm(range(int(num_iter))):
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

    # record ages, IDs, and set ages as 0, for the edges to disappear
    tau_history = np.append(tau_history, tau[edge_disappear])
    tau[edge_disappear] = 0

    ## update edge age
    tau += A

    # probability to continue
    p = np.exp(-lambd / (tau + offset))
    p[tau == 0] = 0

    # will move or not?
    will_move = (np.random.rand(N) > np.max(p, axis=1))

    # move
    angle = np.random.rand(N) * np.pi * 2
    d_pos = np.array([np.cos(angle), np.sin(angle)]).T * np.array([will_move, will_move]).T * v

    pos += d_pos
    pos = np.abs(pos)
    pos[pos > L] = 2 * L - pos[pos > L]

# save data
df_tau.to_csv('sim-result-mech-2.csv', index=False)
