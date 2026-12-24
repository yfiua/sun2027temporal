#!/usr/bin/env python3
# coding: utf-8

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# params
confs = ['HS', 'PS']
plt.rcParams.update({
    'font.size': 16,
    'axes.linewidth': 2,
    'axes.labelsize': 16,
    'legend.fontsize': 14,
    'xtick.labelsize': 16,
    'ytick.labelsize': 16
    })

# plot in one figure
fig, (ax1, ax2, ax3, arrow_ax) = plt.subplots(1, 4, figsize=(12, 6), gridspec_kw={'width_ratios': [1, 1, 1, 0.05]})

dfs, dfs_null = {}, {}

ymin = -8
ymax = 8

# pairwise
for conf in confs:
    dfs[conf] = pd.read_csv(f'results/homophily-edges-{conf}')
    dfs_null[conf] = pd.read_csv(f'results/homophily-edges-{conf}-null', header=None)

# get Bayes factors
BFs = [ np.exp(dfs[conf]['logml'].values[0] - dfs[conf]['logml'].values[1]) for conf in confs ]
BFs_null = [ dfs_null[conf].values[:,0] for conf in confs ]

# plot

# Boxplot of null distributions
bp = ax1.boxplot(np.log(BFs_null).T, tick_labels=confs, patch_artist=True, showfliers=False, whis=(2.5, 97.5), widths=(.3, .3))

# Style boxplots
for patch in bp['boxes']:
    patch.set(facecolor='lightblue', alpha=0.7)

# Overlay observed Bayes factors
log_BFs = np.log(BFs)
x = np.arange(1, len(confs) + 1)

# Mask for points within visible range
mask_in = log_BFs >= ymin

# Normal points
ax1.scatter(
    x[mask_in],
    log_BFs[mask_in],
    color="red",
    marker="x",
    s=100,
    label=r"Observation"
)

# Points below ymin → plot at ymin with downward arrow
mask_low = log_BFs < ymin

ax1.scatter(
    x[mask_low],
    np.full(np.sum(mask_low), ymin + .2),
    color="red",
    marker="v",  # downward triangle
    s=120
)

ax1.set_ylabel(r"$\log \mathit{BF}$")


# triadic
for conf in confs:
    dfs[conf] = pd.read_csv(f'results/homophily-triangles-{conf}')
    dfs_null[conf] = pd.read_csv(f'results/homophily-triangles-{conf}-null', header=None)

# get Bayes factors
BFs = [ np.exp(dfs[conf]['logml'].values[0] - dfs[conf]['logml'].values[1]) for conf in confs ]
BFs_null = [ dfs_null[conf].values[:,0] for conf in confs ]

# plot

# Boxplot of null distributions
bp = ax2.boxplot(np.log(BFs_null).T, tick_labels=confs, patch_artist=True, showfliers=False, whis=(2.5, 97.5), widths=(.3, .3))

# Style boxplots
for patch in bp['boxes']:
    patch.set(facecolor='lightblue', alpha=0.7)

# Overlay observed Bayes factors; arrows for extremely low values
log_BFs = np.log(BFs)
x = np.arange(1, len(confs) + 1)

# Mask for points within visible range
mask_in = log_BFs >= ymin

# Normal points
ax2.scatter(
    x[mask_in],
    log_BFs[mask_in],
    color="red",
    marker="x",
    s=100,
    label=r"Observation"
)

# Points below ymin → plot at ymin with downward arrow
mask_low = log_BFs < ymin

ax2.scatter(
    x[mask_low],
    np.full(np.sum(mask_low), ymin + .2),
    color="red",
    marker="v",  # downward triangle
    s=120
)

# tetradic
for conf in confs:
    dfs[conf] = pd.read_csv(f'results/homophily-tetrahedra-{conf}')
    dfs_null[conf] = pd.read_csv(f'results/homophily-tetrahedra-{conf}-null', header=None)

# get Bayes factors
BFs = [ np.exp(dfs[conf]['logml'].values[0] - dfs[conf]['logml'].values[1]) for conf in confs ]
BFs_null = [ dfs_null[conf].values[:,0] for conf in confs ]

# plot

# Boxplot of null distributions
bp = ax3.boxplot(np.log(BFs_null).T, tick_labels=confs, patch_artist=True, showfliers=False, whis=(2.5, 97.5), widths=(.3, .3))

# Style boxplots
for patch in bp['boxes']:
    patch.set(facecolor='lightblue', alpha=0.7)

# Overlay observed Bayes factors
log_BFs = np.log(BFs)
x = np.arange(1, len(confs) + 1)

# Mask for points within visible range
mask_in = log_BFs >= ymin

# Normal points
ax3.scatter(
    x[mask_in],
    log_BFs[mask_in],
    color="red",
    marker="x",
    s=100,
    label=r"Observation"
)

# Points below ymin → plot at ymin with downward arrow
mask_low = log_BFs < ymin

ax3.scatter(
    x[mask_low],
    np.full(np.sum(mask_low), ymin + .2),
    color="red",
    marker="v",  # downward triangle
    s=120
)

# add labels and legend
ax1.set_title('Pairwise', fontweight='bold')
ax2.set_title('Triadic', fontweight='bold')
ax3.set_title('Tetradic', fontweight='bold')

ax1.tick_params(axis='x')
ax2.tick_params(axis='x')
ax3.tick_params(axis='x')

# add horizontal lines at y=0
ax1.axhline(y=0, color='grey', linestyle='--')
ax2.axhline(y=0, color='grey', linestyle='--')
ax3.axhline(y=0, color='grey', linestyle='--', label=r"$\log \mathit{BF} = 0$")

# set y limits
#ymins = [ax1.get_ylim()[0], ax2.get_ylim()[0], ax3.get_ylim()[0]]
#ymaxs = [ax1.get_ylim()[1], ax2.get_ylim()[1], ax3.get_ylim()[1]]

for ax in [ax1, ax2, ax3]:
    ax.set_ylim(ymin, ymax)

# add legend
n = len(BFs_null[0])

legend_elements = [
    Line2D([0], [0], marker='x', color='red', linestyle='None',
           markersize=9, markeredgewidth=2, label='Observation'),
    Line2D([0], [0], color='grey', linestyle='--',
           linewidth=1.5, label=r'$\log \mathit{BF}=0$'),
    Patch(facecolor='lightblue', edgecolor='black', alpha=0.7,
          label="Null dist.")
]

ax3.legend(handles=legend_elements, loc=1)

# add gutter
# Hide all spines and ticks
arrow_ax.axis("off")

# Draw vertical double arrow (in axis coords)
arrow_ax.annotate(
    "",
    xy=(-3.4, 1.02),     # arrow up end   (axis coords: 0–1)
    xytext=(-3.4, -0.02), # arrow down end
    xycoords="axes fraction",
    textcoords="axes fraction",
    arrowprops=dict(arrowstyle="<->", linewidth=2)
)

# Add vertical text
arrow_ax.text(
    -2.6, 0.64,
    "No intergroup \n  difference",
    rotation=90,
    va="bottom",
    ha="left"
)

arrow_ax.text(
    -2.6, 0.32,
    "Intergroup \ndifference",
    rotation=90,
    va="top",
    ha="left"
)

fig.tight_layout()

plt.savefig('results/plot-results-homophily-schools.pdf', bbox_inches='tight')
