#!/usr/bin/env python3
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import beta, truncnorm
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable


# In[2]:


# params
eta = .4
sigmas = [ .15, .12, .10, .05 ]
kappas = [ 10, 15, 20, 100 ]

plt.rcParams.update({
    'font.size': 16,
    'axes.linewidth': 2,
    'axes.labelsize': 16,
    'legend.fontsize': 13,
    'xtick.labelsize': 15,
    'ytick.labelsize': 15,
    'lines.linewidth': 3
    })

# In[3]:


x = np.linspace(0, 1, 1000)
nd = [0.2, 0.4, 0.7, 0.9]


# In[4]:


plt.axvline(x=eta, label=fr'$\bar\eta={eta}$', color='black', dashes=(2, 2))

for idx, kappa in enumerate(kappas):

    plt.plot(
        x,
        beta.pdf(x, eta * kappa, (1 - eta) * kappa),
        color = plt.cm.Blues(0.08 + nd[idx]),
        label=fr'$\kappa={kappa}$'
    )

# add text box
plt.text(-0.15, 1.05, 'a', fontweight='bold', transform=plt.gca().transAxes)

plt.title(r'$\eta \sim \operatorname {Beta} (\bar\eta \cdot \kappa, (1 - \bar\eta) \cdot \kappa)$')
plt.xlabel(r'$\eta$')
plt.ylabel(r'Density $\rho(\eta)$')
plt.legend()
plt.savefig('illustration-beta.pdf', bbox_inches='tight')

plt.clf()
# In[5]:


plt.axvline(x=eta, label=fr'$\bar\eta={eta}$', color='black', dashes=(2, 2))

for idx, sigma in enumerate(sigmas):
    # Truncate Normal distribution to [0, 1]
    a = (0 - eta) / sigma
    b = (1 - eta) / sigma

    pdf = truncnorm.pdf(
        x,
        a,
        b,
        loc=eta,
        scale=sigma
    )

    plt.plot(
        x,
        pdf,
        color=plt.cm.Oranges(0.08 + nd[idx]),
        label=fr'$\sigma={sigma:.2f}$'
    )

# add text box
plt.text(-0.15, 1.05, 'b', fontweight='bold', transform=plt.gca().transAxes)

plt.title(r'$\eta \sim \mathcal{N}_{\text{Tr}} (\bar\eta, \sigma, 0, 1) $')
plt.xlabel(r'$\eta$')
plt.ylabel(r'Density $\rho(\eta)$')
plt.legend()
plt.savefig('illustration-truncnorm.pdf', bbox_inches='tight')

