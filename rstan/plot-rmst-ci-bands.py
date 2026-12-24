#!/usr/bin/env python3
"""Tailored script to plot RMST ratio CI bands for 4F/1M3F (tetrahedra) for WS16 and ECSS18."""

from __future__ import annotations

import re
from pathlib import Path

import matplotlib.pyplot as plt

RESULTS_DIR = Path(__file__).parent / "results"
OUT_PDF = Path(__file__).parent / "results/plot-rmst-ci-bands.pdf"

DATASETS = ["WS16", "ECSS18"]
COMPARISON = "0: 3F-1M, 1: 4F"  # 4F/1M3F
COLORS = {"WS16": "tab:blue", "ECSS18": "tab:orange"}

SECTION_RE = re.compile(r"^===== RMST summary ====== (.*) =====$")


def parse_comparison(path: Path, target_header: str) -> list[tuple[float, float, float, float]]:
    """Return [(tau, ratio_est, ratio_lower, ratio_upper), ...]."""
    text = path.read_text()
    current_header: str | None = None
    rows: list[tuple[float, float, float, float]] = []

    for line in text.splitlines():
        m = SECTION_RE.match(line)
        if m:
            current_header = m.group(1).strip()
            continue
        if current_header == target_header:
            tokens = line.split()
            if len(tokens) >= 9 and tokens[0].isdigit():
                rows.append(
                    (
                        float(tokens[1]),  # tau
                        float(tokens[6]),  # ratio_est
                        float(tokens[7]),  # ratio_lower
                        float(tokens[8]),  # ratio_upper
                    )
                )

    return rows


def main() -> None:
    fig, ax = plt.subplots(figsize=(7, 4.5))

    for dataset in DATASETS:
        path = RESULTS_DIR / f"rmst-tetrahedra-{dataset}"
        rows = parse_comparison(path, COMPARISON)
        if not rows:
            print(f"No data for {dataset} ({COMPARISON})")
            continue

        tau = [r[0] for r in rows]
        est = [r[1] for r in rows]
        lo = [r[2] for r in rows]
        hi = [r[3] for r in rows]

        print(f"{dataset}: {[(t, e, l, u) for t, e, l, u in rows]}")

        color = COLORS[dataset]
        ax.plot(tau, est, marker="o", ms=4, lw=1.5, color=color, label="4F/1M3F " + dataset)
        ax.fill_between(tau, lo, hi, alpha=0.2, color=color, linewidth=0)

    ax.axhline(1.0, color="0.4", lw=0.8, ls="--")
    ax.set_xscale('log')
    ax.set_xticks([5, 10, 15, 20, 35], labels=['5', '10', '15', '20', '35'])
    ax.minorticks_off()
    ax.set_xlabel(r"Truncation time $\tau_{\mathtt{RMST}}$")
    ax.set_ylabel("RMST ratio (95% CI)")
    ax.legend(frameon=False)

    fig.savefig(OUT_PDF, bbox_inches="tight")

if __name__ == "__main__":
    main()
