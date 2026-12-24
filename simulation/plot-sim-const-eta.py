#!/usr/bin/env python3
# coding: utf-8

import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


# empirical CCDF P(T >= x) of `sample`, evaluated at the points `xs`
def ccdf_at(sample, xs):
    s = np.sort(sample)
    return 1.0 - np.searchsorted(s, xs, side='left') / len(s)


# bootstrap percentile confidence interval of the CCDF at the points `xs`
# n_boot: number of bootstrap resampling iterations
# alpha: 1 - confidence level
def bootstrap_ccdf_ci(sample, xs, n_boot=500, alpha=0.05, rng=None):
    rng = np.random.default_rng() if rng is None else rng
    n = len(sample)
    boot = np.empty((n_boot, len(xs)))
    for b in range(n_boot):
        resample = rng.choice(sample, size=n, replace=True)
        boot[b] = ccdf_at(resample, xs)
    lo = np.percentile(boot, 100 * alpha / 2, axis=0)
    hi = np.percentile(boot, 100 * (1 - alpha / 2), axis=0)
    return lo, hi


# main
# d: diameter
# f_input: input file
# f_output: output file
def main(d, f_input, f_output):
    # params
    eta_consts = [ .0, .5 ]
    n_boot = 500        # bootstrap resampling iterations
    alpha = 0.05        # 95% confidence intervals
    rng = np.random.default_rng(20261126)

    plt.rcParams.update({
        'figure.figsize': (5, 6),
        'font.size': 20,
        'axes.linewidth': 2,
        'lines.linewidth': 3,
        'legend.frameon': False
        })

    # read data
    df = pd.read_csv(f_input)

    min_ccdf = 1

    # loop all eta values
    for eta_const in eta_consts:
        taus = df[df['eta'] == eta_const]['tau'].values

        # plot CCDF
        bins = np.unique(taus)
        hist, _ = np.histogram(taus, np.append(bins, max(bins)+1))
        pmf = hist / len(taus)
        ccdf = np.cumsum(pmf[::-1])[::-1]

        line, = plt.semilogy(bins, ccdf, label=rf'$\eta_c = {eta_const}$')

        # 95% bootstrap confidence intervals (vertical error bars)
        lo, hi = bootstrap_ccdf_ci(taus, bins, n_boot=n_boot, alpha=alpha, rng=rng)
        lo = np.maximum(lo, 1e-12)  # keep lower bounds positive on the log axis
        yerr = np.vstack([np.clip(ccdf - lo, 0, None),
                          np.clip(hi - ccdf, 0, None)])
        plt.errorbar(bins, ccdf, yerr=yerr, fmt='none',
                     ecolor=line.get_color(), elinewidth=1.5, capsize=3)

        min_ccdf = min(min_ccdf, np.min(ccdf))

    plt.xlim(left=1)
    plt.ylim(top=1, bottom=min_ccdf)
    plt.legend()
    plt.title(rf'$d = {d}$')
    plt.xlabel(r'$\tau$')
    plt.ylabel(r'$P(T \geq \tau)$')

    # save figure
    plt.savefig(f_output, bbox_inches='tight')

# entrance
if __name__ == '__main__':
    d = float(sys.argv[1])
    f_input = sys.argv[2]
    f_output = sys.argv[3]

    main(d, f_input, f_output)
