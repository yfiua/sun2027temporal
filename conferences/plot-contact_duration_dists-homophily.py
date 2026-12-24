#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Plot group contact duration distributions for edges, triangles, and tetrahedra
for groups with top-k contacts respectively from the four conference datasets.
"""

import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import matplotlib.patches as patches

# params
confs = ['WS16', 'ICCSS17', 'ECSS18', 'ECIR19']
markers = ['o', 'v', '^', 's', 'x', 'D']
row_colors = [
    (0.95, 0.85, 0.85, 0.3),  # soft red-pink
    (0.85, 0.95, 0.85, 0.3),  # soft green
    (0.85, 0.85, 0.95, 0.3),  # soft blue
    (0.95, 0.95, 0.85, 0.3),  # soft yellow
]

plt.rcParams.update({
    'font.size': 20,
    'axes.linewidth': 2,
    'axes.labelsize': 20,
    'legend.fontsize': 15,
    'xtick.labelsize': 20,
    'ytick.labelsize': 20
    })

# Plot CCDF in one figure
fig, axes = plt.subplots(len(confs), 3, figsize=(12, 18))

# edges
labels = [ 'All', 'MM', 'MF', 'FF' ]

for i, conf in enumerate(confs):
    # read data
    df_tau = pd.read_csv(f'preprocessed/edges-duration-{conf}.csv')

    # get homophily group id
    df_tau = df_tau[(df_tau["gender_i"].isin([1, 2])) & (df_tau["gender_j"].isin([1, 2]))]
    df_tau['group_id'] = df_tau['gender_i'] + df_tau['gender_j'] - 1

    taus = [0] * 4
    taus[0] = df_tau['tau'].values
    taus[1] = df_tau[df_tau['group_id'] == 1]['tau'].values
    taus[2] = df_tau[df_tau['group_id'] == 2]['tau'].values
    taus[3] = df_tau[df_tau['group_id'] == 3]['tau'].values

    for j in range(4):
        # tau distribution
        bins = np.unique(taus[j])
        hist, _ = np.histogram(taus[j], np.append(bins, max(bins)+1))

        # Calculate CCDF
        CCDF = np.cumsum(hist[::-1])[::-1] / np.sum(hist)    # read data

        # plot CCDF
        axes[i, 0].loglog(bins, CCDF, label=labels[j], marker=markers[j], markevery=0.1, lw=3.0, mfc='none')

# triadic
labels = [ 'All', '3M', '2M1F', '1M2F', '3F' ]

for i, conf in enumerate(confs):
    # read data
    df_tau = pd.read_csv(f'preprocessed/triangles-duration-{conf}.csv')

    # get homophily group id
    df_tau = df_tau[(df_tau["gender_i"].isin([1, 2])) & (df_tau["gender_j"].isin([1, 2])) & (df_tau["gender_k"].isin([1, 2]))]
    df_tau['group_id'] = df_tau['gender_i'] + df_tau['gender_j'] + df_tau['gender_k'] - 2

    taus = [0] * 5
    taus[0] = df_tau['tau'].values
    taus[1] = df_tau[df_tau['group_id'] == 1]['tau'].values
    taus[2] = df_tau[df_tau['group_id'] == 2]['tau'].values
    taus[3] = df_tau[df_tau['group_id'] == 3]['tau'].values
    taus[4] = df_tau[df_tau['group_id'] == 4]['tau'].values

    for j in range(5):
        # tau distribution
        bins = np.unique(taus[j])
        hist, _ = np.histogram(taus[j], np.append(bins, max(bins)+1))

        # Calculate CCDF
        CCDF = np.cumsum(hist[::-1])[::-1] / np.sum(hist)    # read data

        # plot CCDF
        axes[i, 1].loglog(bins, CCDF, label=labels[j], marker=markers[j], markevery=0.1, lw=3.0, mfc='none')

# tetradic
labels = [ 'All', '4M', '3M1F', '2M2F', '1M3F', '4F' ]
for i, conf in enumerate(confs):
    # read data
    df_tau = pd.read_csv(f'preprocessed/tetrahedra-duration-{conf}.csv')

    # get homophily group id
    df_tau =  df_tau[(df_tau["gender_i"].isin([1, 2])) & (df_tau["gender_j"].isin([1, 2])) & (df_tau["gender_k"].isin([1, 2])) & (df_tau["gender_j"].isin([1, 2]))]
    df_tau['group_id'] = df_tau['gender_i'] + df_tau['gender_j'] + df_tau['gender_k'] + df_tau['gender_l'] - 3

    taus = [0] * 6
    taus[0] = df_tau['tau'].values
    taus[1] = df_tau[df_tau['group_id'] == 1]['tau'].values
    taus[2] = df_tau[df_tau['group_id'] == 2]['tau'].values
    taus[3] = df_tau[df_tau['group_id'] == 3]['tau'].values
    taus[4] = df_tau[df_tau['group_id'] == 4]['tau'].values
    taus[5] = df_tau[df_tau['group_id'] == 5]['tau'].values

    for j in range(6):
        if len(taus[j]) == 0:
            continue

        # tau distribution
        bins = np.unique(taus[j])
        hist, _ = np.histogram(taus[j], np.append(bins, max(bins)+1))

        # Calculate CCDF
        CCDF = np.cumsum(hist[::-1])[::-1] / np.sum(hist)    # read data

        # plot CCDF
        axes[i, 2].loglog(bins, CCDF, label=labels[j], marker=markers[j], markevery=0.1, lw=3.0, mfc='none')

# styling
for i, conf in enumerate(confs):
    for j in range(3):
        ax = axes[i, j]

        # Remove top and right spines for clean look
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        # Tick formatting
        #ax.tick_params(which='both', direction='in', width=1.2)

# add labels
for i, conf in enumerate(confs):
    axes[i, 0].set_ylabel(r'$P(T \geq \tau)$')
    axes[i, -1].yaxis.set_label_position("right")

axes[-1, 1].set_xlabel(r'Timestep $\tau$')

for i in range(len(confs)):
    axes[i, 0].autoscale(enable=True, tight=True)
    axes[i, 1].autoscale(enable=True, tight=True)
    axes[i, 2].autoscale(enable=True, tight=True)

    for j in range(3):
        ax = axes[i, j]
        xmin, xmax = ax.get_xlim()
        ax.set_xlim(xmin, xmax * 1.08)  # expand x max a little

        ymin, ymax = ax.get_ylim()
        ax.set_ylim(ymin / 1.12, ymax)  # decrease y min a little

axes[0, 0].set_title('Pairwise', fontweight='bold', pad=15)
axes[0, 1].set_title('Triadic', fontweight='bold', pad=15)
axes[0, 2].set_title('Tetradic', fontweight='bold', pad=15)

# add legends
for i, conf in enumerate(confs):
    for j in range(3):
        axes[i, j].legend(loc=3, frameon=False)

# add labels for conferences
for i, conf in enumerate(confs):
    axes[i, -1].text(.8, .95, confs[i], transform=axes[i, -1].transAxes, ha='center', va='center', fontweight='bold')


fig.tight_layout()
plt.subplots_adjust(wspace=0.25, hspace=0.25)

plt.savefig('plots/plot-contact_duration_distribution-homophily.pdf')
