#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# params
confs = ['WS16', 'ICCSS17', 'ECSS18', 'ECIR19']
markers = ['o', 'v', '^', 's']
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
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12, 5.8))

# edges
for i, conf in enumerate(confs):
    # read data
    df_tau = pd.read_csv(f'preprocessed/edges-duration-{conf}.csv')

    # get the group with top number of contacts
    top = df_tau.groupby('group_id').size().reset_index(name='count').sort_values(by='count', ascending=False).head(1)

    # get tau of the top group
    tau = df_tau[df_tau['group_id'] == top['group_id'].values[0]]['tau'].values

    # tau distribution
    bins = np.unique(tau)
    hist, _ = np.histogram(tau, np.append(bins, max(bins)+1))

    # Calculate CCDF
    CCDF = np.cumsum(hist[::-1])[::-1] / np.sum(hist)

    # plot CCDF
    ax1.loglog(bins, CCDF, label=conf, marker=markers[i], markevery=0.1, mfc='none')

ax1.set_ylabel(r'$P(T \geq \tau)$')
ax1.autoscale(enable=True, tight=True)
#ax1.text(-0.2, 1.05, '(a)', transform=plt.gca().transAxes, ha='center', va='center', fontweight='bold')

for i, conf in enumerate(confs):
    # read data
    df_tau = pd.read_csv(f'preprocessed/triangles-duration-{conf}.csv')

    # get the group with top number of contacts
    top = df_tau.groupby('group_id').size().reset_index(name='count').sort_values(by='count', ascending=False).head(1)

    # get tau of the top group
    tau = df_tau[df_tau['group_id'] == top['group_id'].values[0]]['tau'].values

    # tau distribution
    bins = np.unique(tau)
    hist, _ = np.histogram(tau, np.append(bins, max(bins)+1))

    # Calculate CCDF
    CCDF = np.cumsum(hist[::-1])[::-1] / np.sum(hist)

    # plot CCDF
    ax2.loglog(bins, CCDF, label=conf, marker=markers[i], markevery=0.1, mfc='none')

ax2.set_xlabel(r'Timestep $\tau$')
ax2.autoscale(enable=True, tight=True)

for i, conf in enumerate(confs):
    # read data
    df_tau = pd.read_csv(f'preprocessed/tetrahedra-duration-{conf}.csv')

    # get the group with top number of contacts
    top = df_tau.groupby('group_id').size().reset_index(name='count').sort_values(by='count', ascending=False).head(1)

    # get tau of the top group
    tau = df_tau[df_tau['group_id'] == top['group_id'].values[0]]['tau'].values

    # tau distribution
    bins = np.unique(tau)
    hist, _ = np.histogram(tau, np.append(bins, max(bins)+1))

    # Calculate CCDF
    CCDF = np.cumsum(hist[::-1])[::-1] / np.sum(hist)

    # plot CCDF
    ax3.loglog(bins, CCDF, label=conf, marker=markers[i], markevery=0.1, mfc='none')

ax3.autoscale(enable=True, tight=True)
ax1.legend(loc=3, frameon=False)

# styling
## Remove top and right spines for clean look
ax1.spines['top'].set_visible(False)
ax1.spines['right'].set_visible(False)

ax2.spines['top'].set_visible(False)
ax2.spines['right'].set_visible(False)

ax3.spines['top'].set_visible(False)
ax3.spines['right'].set_visible(False)

# expand axes a little
xmin, xmax = ax1.get_xlim()
ax1.set_xlim(xmin, xmax * 1.08)  # expand x max a little

ymin, ymax = ax1.get_ylim()
ax1.set_ylim(ymin / 1.12, ymax)  # decrease y min a little

xmin, xmax = ax2.get_xlim()
ax2.set_xlim(xmin, xmax * 1.08)  # expand x max a little

ymin, ymax = ax2.get_ylim()
ax2.set_ylim(ymin / 1.12, ymax)  # decrease y min a little

xmin, xmax = ax3.get_xlim()
ax3.set_xlim(xmin, xmax * 1.08)  # expand x max a little

ymin, ymax = ax3.get_ylim()
ax3.set_ylim(ymin / 1.12, ymax)  # decrease y min a little

#ax1.text(-.2, 1.1, 'd', transform=ax1.transAxes, ha='center', va='center', fontweight='bold', fontsize=20)

ax1.set_title('Pairwise', fontweight='bold')
ax2.set_title('Triadic', fontweight='bold')
ax3.set_title('Tetradic', fontweight='bold')

fig.tight_layout()

plt.savefig('plots/group-contact_duration_distribution-all.pdf')
