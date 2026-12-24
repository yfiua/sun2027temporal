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

# params
k = 5
confs = ['WS16', 'ICCSS17', 'ECSS18', 'ECIR19']
markers = ['o', 'v', '^', 's', 'x']
plt.rcParams.update({
    'font.size': 20,
    'axes.linewidth': 2,
    'axes.labelsize': 20,
    'legend.fontsize': 15,
    'xtick.labelsize': 20,
    'ytick.labelsize': 20,
    'lines.linewidth': 3
    })

# Plot CCDF in one figure
fig, axes = plt.subplots(len(confs), 3, figsize=(12, 18))

# edges
for i, conf in enumerate(confs):
    # read data
    df_tau = pd.read_csv(f'preprocessed/edges-duration-{conf}.csv')

    # get the group with top number of contacts
    top = df_tau.groupby('group_id').size().reset_index(name='count').sort_values(by='count', ascending=False).head(k)

    for j in range(k):
        # get tau of the top group
        tau = df_tau[df_tau['group_id'] == top['group_id'].values[j]]['tau'].values

        # tau distribution
        bins = np.unique(tau)
        hist, _ = np.histogram(tau, np.append(bins, max(bins)+1))

        # Calculate CCDF
        CCDF = np.cumsum(hist[::-1])[::-1] / np.sum(hist)

        # plot CCDF
        axes[i, 0].loglog(bins, CCDF, label=conf, marker=markers[j], markevery=0.1, mfc='none')

# triangles
for i, conf in enumerate(confs):
    # read data
    df_tau = pd.read_csv(f'preprocessed/triangles-duration-{conf}.csv')

    # get the group with top number of contacts
    top = df_tau.groupby('group_id').size().reset_index(name='count').sort_values(by='count', ascending=False).head(k)

    for j in range(k):
        # get tau of the top group
        tau = df_tau[df_tau['group_id'] == top['group_id'].values[j]]['tau'].values

        # tau distribution
        bins = np.unique(tau)
        hist, _ = np.histogram(tau, np.append(bins, max(bins)+1))

        # Calculate CCDF
        CCDF = np.cumsum(hist[::-1])[::-1] / np.sum(hist)

        # plot CCDF
        axes[i, 1].loglog(bins, CCDF, label=conf, marker=markers[j], markevery=0.1, mfc='none')

# tetrahedra
for i, conf in enumerate(confs):
    # read data
    df_tau = pd.read_csv(f'preprocessed/tetrahedra-duration-{conf}.csv')

    # get the group with top number of contacts
    top = df_tau.groupby('group_id').size().reset_index(name='count').sort_values(by='count', ascending=False).head(k)

    for j in range(k):
        # get tau of the top group
        tau = df_tau[df_tau['group_id'] == top['group_id'].values[j]]['tau'].values

        # tau distribution
        bins = np.unique(tau)
        hist, _ = np.histogram(tau, np.append(bins, max(bins)+1))

        # Calculate CCDF
        CCDF = np.cumsum(hist[::-1])[::-1] / np.sum(hist)

        # plot CCDF
        axes[i, 2].loglog(bins, CCDF, label=conf, marker=markers[j], markevery=0.1, mfc='none')

    # when max of x is very smaller:
    _, x_max = axes[i, 2].get_xlim()
    if x_max < 11:
        axes[i, 2].xaxis.set_minor_formatter(mticker.ScalarFormatter())
        axes[i, 2].xaxis.set_minor_locator(mticker.MaxNLocator(nbins=3, integer=True))

# styling
for i, conf in enumerate(confs):
    for j in range(3):
        ax = axes[i, j]

        # Remove top and right spines for clean look
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

# add labels
for i, conf in enumerate(confs):
    axes[i, 0].set_ylabel(r'$P(T \geq \tau)$')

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

# add labels for conferences
for i, conf in enumerate(confs):
    axes[i, -1].text(.8, .95, confs[i], transform=axes[i, -1].transAxes, ha='center', va='center', fontweight='bold')

fig.tight_layout()
plt.subplots_adjust(wspace=0.25, hspace=0.25)

plt.savefig('plots/group-top_k-contact_duration_distribution-all.pdf')
