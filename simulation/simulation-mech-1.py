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

# attractiveness - uniform eta
eta = np.linspace(0, 1, N)

## matrix: pairwise products of eta
z = np.outer(eta, eta)
np.fill_diagonal(z, 0)

# edge age matrix
tau = np.zeros([N, N])
tau_history = []

# position
pos = np.random.rand(N, 2) * L

for i in tqdm.tqdm(range(int(num_iter))):
    # distance matrix
    dist = distance_matrix(pos, pos)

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

# save data
df = pd.DataFrame({'tau': np.int32(tau_history)})
df.to_csv('sim-result-mech-1.csv', index=False)
