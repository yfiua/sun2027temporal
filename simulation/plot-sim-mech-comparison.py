#!/usr/bin/env python3
# coding: utf-8

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# params
plt.rcParams.update({
    'font.size': 20,
    'axes.linewidth': 2,
    'axes.labelsize': 20,
    'legend.fontsize': 20,
    'xtick.labelsize': 20,
    'ytick.labelsize': 20,
    'lines.linewidth': 3
    })

# diamension
fig, ax = plt.subplots(figsize=(6, 6.2))

# load data
df_mech_1 = pd.read_csv('sim-result-mech-1.csv')
df_mech_2 = pd.read_csv('sim-result-mech-2.csv')

tau_1 = df_mech_1['tau'].values
tau_2 = df_mech_2['tau'].values

# plot
bins_1 = np.unique(tau_1)
hist_1, _ = np.histogram(tau_1, np.append(bins_1, max(bins_1)+1))
pi_sim_1 = hist_1 / len(tau_1)

bins_2 = np.unique(tau_2)
hist_2, _ = np.histogram(tau_2, np.append(bins_2, max(bins_2)+1))
pi_sim_2 = hist_2 / len(tau_2)

Delta_t = np.arange(1000) + 1
pi = np.power(1/Delta_t, 2) - np.power(1/(Delta_t+1), 2)
pi /= np.sum(pi)

# plot - cumulative
plt.loglog(bins_1, np.cumsum(pi_sim_1[::-1])[::-1], label='Mechanism I')
plt.loglog(bins_2, np.cumsum(pi_sim_2[::-1])[::-1], label='Mechanism II')
plt.loglog(Delta_t, np.cumsum(pi[::-1])[::-1], '--', label='Theoretical')
plt.legend(frameon=False)

plt.autoscale(enable=True, tight=True)
plt.ylim(bottom=np.min(pi_sim_1))
plt.xlim(right=300)

#plt.title('Contact duration distribution')
plt.xlabel(r'Number of turns $\tau$')
plt.ylabel(r'$P(T \geq \tau)$')

# add text box (b)
plt.text(-0.25, 1.05, 'b', fontweight='bold', transform=plt.gca().transAxes)

# styling
## Remove top and right spines for clean look
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.tight_layout()

plt.savefig('sim-mech-comparison.pdf', bbox_inches='tight')
