#!/usr/bin/env python3
"""Forest plot of hazard ratios with posterior intervals, N and log BFs.

Parses:
  - results/beta-interval-*  : N, beta, beta_lower, beta_upper (log HR scale)
  - results/cox-*            : raw Bayes factors (BF_-0 and BF_+0 per comparison)

Note:
    N should appear as M in the output to be consistent with the rest of the paper.

"""

from __future__ import annotations

import math
import re
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

RESULTS_DIR = Path(__file__).parent / "results"
OUT_PDF = Path(__file__).parent / "results/plot-cox-bf-hr.pdf"

DATASETS = ["WS16", "ICCSS17", "ECSS18", "ECIR19"]
DATASET_COLORS = {
    "WS16": "tab:blue",
    "ICCSS17": "tab:orange",
    "ECSS18": "tab:green",
    "ECIR19": "tab:red",
}

# topology -> (title, ordered comparison labels)
TOPOLOGIES = {
    "edges": ("Pairwise", ["MM/MF", "FF/MF"]),
    "triangles": ("Triadic", ["3M/2M1F", "3F/1M2F"]),
    "tetrahedra": (
        "Tetradic",
        ["4M/3M1F", "3M1F/2M2F", "1M3F/2M2F", "4F/1M3F"],
    ),
}

# (group 0, group 1) -> comparison label
COMPARISON_LABELS = {
    ("1M-1F", "2M"): "MM/MF",
    ("1F-1M", "2F"): "FF/MF",
    ("2M-1F", "3M"): "3M/2M1F",
    ("2F-1M", "3F"): "3F/1M2F",
    ("3M-1F", "4M"): "4M/3M1F",
    ("2M-2F", "3M-1F"): "3M1F/2M2F",
    ("2F-2M", "3F-1M"): "1M3F/2M2F",
    ("3F-1M", "4F"): "4F/1M3F",
}

BETA_FILE_RE = re.compile(r"beta-interval-(edges|triangles|tetrahedra)-(.+)$")
COX_FILE_RE = re.compile(r"cox-(edges|triangles|tetrahedra)-(.+)$")
SECTION_RE = re.compile(r"^===== N and beta interval ====== (.*) =====$")


def parse_header(header: str) -> tuple[str, str] | None:
    if ", 1:" not in header:
        return None
    left, right = header.split(", 1:", 1)
    group0 = re.sub(r"^(0:\s*)+", "", left).strip()
    group1 = right.strip()
    return group0, group1


def parse_beta_file(path: Path) -> tuple[str, str, dict[str, tuple[int, float, float, float] | None]]:
    """Return (topology, dataset, {label: (N, beta, lower, upper) | None})."""
    m = BETA_FILE_RE.match(path.stem)
    if not m:
        raise ValueError(f"Unexpected result filename: {path.name}")
    topology, dataset = m.groups()

    text = path.read_text()

    sections: dict[str, str] = {}
    current_header: str | None = None
    current_lines: list[str] = []
    for line in text.splitlines():
        m = SECTION_RE.match(line)
        if m:
            if current_header is not None:
                sections[current_header] = "\n".join(current_lines)
            current_header = m.group(1).strip()
            current_lines = []
        else:
            current_lines.append(line)
    if current_header is not None:
        sections[current_header] = "\n".join(current_lines)

    parsed: dict[str, tuple[int, float, float, float] | None] = {}
    for header, block in sections.items():
        groups = parse_header(header)
        label = COMPARISON_LABELS.get(groups)
        if label is None:
            continue

        block = block.strip()
        if not block or block == "N/A":
            parsed[label] = None
            continue

        tokens = block.split()
        if len(tokens) < 4:
            parsed[label] = None
            continue

        parsed[label] = (
            int(tokens[0]),      # N
            float(tokens[1]),    # beta (log HR)
            float(tokens[2]),    # beta lower
            float(tokens[3]),    # beta upper
        )

    return topology, dataset, parsed


def parse_cox_file(path: Path) -> tuple[str, str, list[tuple[float, float]]]:
    """Return (topology, dataset, [(logBF_plus, logBF_minus), ...]).

    Mirrors plot-results-cox*.ipynb: the file holds one column of raw Bayes
    factors; each comparison contributes three consecutive values.
    """
    m = COX_FILE_RE.match(path.stem)
    if not m:
        raise ValueError(f"Unexpected result filename: {path.name}")
    topology, dataset = m.groups()

    values = [float(x) for x in path.read_text().split()]
    pairs = []
    for j in range(len(values) // 3):
        log_bf_plus = math.log(values[3 * j + 2])
        log_bf_minus = math.log(values[3 * j + 1])
        pairs.append((log_bf_plus, log_bf_minus))
    return topology, dataset, pairs


def format_logbf_plus(value: float | None) -> str:
    """Format log BF_+0 with evidence styling.

    Underline anecdotal evidence (0 < log BF < 1.1) and bold substantial or
    stronger evidence (log BF > 1.1).
    """
    if value is None:
        return "N/A"
    s = f"{value:+.2f}"
    if value > 1.1:
        return rf"$\mathbf{{{s}}}$"
    if 0 < value < 1.1:
        return rf"$\underline{{{s}}}$"
    return s


def main() -> None:
    # data[topology][dataset][label] = (N, beta, lower, upper) | None
    data: dict[str, dict[str, dict[str, tuple[int, float, float, float] | None]]] = {
        topology: {dataset: {} for dataset in DATASETS} for topology in TOPOLOGIES
    }
    # cox[topology][dataset] = [(logBF_plus, logBF_minus), ...] per comparison
    cox: dict[str, dict[str, list[tuple[float, float]]]] = {
        topology: {} for topology in TOPOLOGIES
    }

    for path in sorted(RESULTS_DIR.glob("beta-interval-*")):
        topology, dataset, parsed = parse_beta_file(path)
        data[topology][dataset].update(parsed)

    for path in sorted(RESULTS_DIR.glob("cox-*")):
        topology, dataset, pairs = parse_cox_file(path)
        cox[topology][dataset] = pairs

    # -------- build rows --------
    # row: (kind, dataset/title, comparison, N, logBF_plus, logBF_minus,
    #       HR, HR_lower, HR_upper)
    rows: list[tuple] = []
    for topology in ("edges", "triangles", "tetrahedra"):
        title, comps = TOPOLOGIES[topology]
        rows.append(("header", title, None, None, None, None, None, None, None))
        for j, comp in enumerate(comps):
            for dataset in DATASETS:
                entry = data[topology][dataset].get(comp)
                bf_plus, bf_minus = cox[topology][dataset][j]
                if entry is None:
                    rows.append(
                        ("data", dataset, comp, None, None, None, None, None, None)
                    )
                    continue
                n, beta, beta_lo, beta_hi = entry
                rows.append(
                    (
                        "data",
                        dataset,
                        comp,
                        n,
                        bf_plus,
                        bf_minus,
                        math.exp(beta),
                        math.exp(beta_lo),
                        math.exp(beta_hi),
                    )
                )

    # -------- concise text summary --------
    print(
        f"{'Comparison':10s} {'Dataset':8s} {'M':>7s} {'HR':>7s} "
        f"{'CI low':>7s} {'CI high':>7s} {'logBF+':>8s} {'logBF-':>8s}"
    )
    for row in rows:
        if row[0] == "header":
            print(f"\n[{row[1]}]")
            continue
        _, dataset, comp, n, bf_plus, bf_minus, hr, lo, hi = row
        if hr is None:
            print(
                f"{comp:10s} {dataset:8s} {'N/A':>7s} {'N/A':>7s} "
                f"{'N/A':>7s} {'N/A':>7s} {'N/A':>8s} {'N/A':>8s}"
            )
            continue
        print(
            f"{comp:10s} {dataset:8s} {n:>7,d} {hr:>7.3f} "
            f"{lo:>7.3f} {hi:>7.3f} {bf_plus:>+8.2f} {bf_minus:>+8.2f}"
        )

    # -------- forest plot --------
    n_rows = len(rows)
    fig = plt.figure(figsize=(8, 1.0 + 0.24 * n_rows))
    gs = fig.add_gridspec(
        1, 6, width_ratios=[0.9, 1.0, 0.7, 0.9, 0.9, 2.8], wspace=0.06
    )
    ax_ds = fig.add_subplot(gs[0, 0])
    ax_comp = fig.add_subplot(gs[0, 1])
    ax_n = fig.add_subplot(gs[0, 2])
    ax_bfp = fig.add_subplot(gs[0, 3])
    ax_bfm = fig.add_subplot(gs[0, 4])
    ax_forest = fig.add_subplot(gs[0, 5])

    for ax in (ax_ds, ax_comp, ax_n, ax_bfp, ax_bfm, ax_forest):
        ax.set_ylim(-0.5, n_rows - 0.5)
        ax.invert_yaxis()
        ax.set_yticks([])

    for ax in (ax_ds, ax_comp, ax_n, ax_bfp, ax_bfm):
        ax.set_xlim(0, 1)
        ax.axis("off")

    ax_ds.set_title("Dataset", fontsize=10)
    ax_comp.set_title("Comparison", fontsize=10)
    ax_n.set_title(r"$M$", fontsize=10)
    ax_bfp.set_title(r"$\log \mathit{BF}_{+0}$", fontsize=10)
    ax_bfm.set_title(r"$\log \mathit{BF}_{-0}$", fontsize=10)

    hr_values = []
    for i, row in enumerate(rows):
        kind = row[0]
        if kind == "header":
            ax_ds.text(-0.2, i, row[1], fontweight="bold", va="center",
                       ha="left", fontsize=10)
            ax_forest.axhline(i - 0.5, color="0.85", lw=0.6, zorder=0)
            continue

        _, dataset, comp, n, bf_plus, bf_minus, hr, lo, hi = row
        ax_ds.text(0.5, i, dataset, va="center", ha="center", fontsize=9)
        ax_comp.text(0.5, i, comp, va="center", ha="center", fontsize=9)
        ax_n.text(0.5, i, "N/A" if n is None else f"{n:,}", ha="center", va="center", fontsize=9)
        ax_bfp.text(0.5, i, format_logbf_plus(bf_plus),
                    ha="center", va="center", fontsize=9)
        ax_bfm.text(0.5, i, "N/A" if bf_minus is None else f"{bf_minus:+.2f}",
                    ha="center", va="center", fontsize=9)

        if hr is None:
            ax_forest.text(1.0, i, "N/A", ha="center", va="center",
                           fontsize=9, color="0.4")
            continue

        hr_values.extend([lo, hi])
        significant = lo > 1.0 or hi < 1.0
        color = DATASET_COLORS[dataset]
        ax_forest.errorbar(
            hr,
            i,
            xerr=[[hr - lo], [hi - hr]],
            fmt="o",
            color=color,
            mec=color,
            mfc=color if significant else "none",
            ms=5,
            lw=1.2,
            zorder=3,
        )

    ax_forest.set_xscale("log")
    ax_forest.set_xlim(0.45, 1.7)
    ax_forest.axvline(1.0, color="0.4", lw=0.8, ls="--", zorder=2)
    ax_forest.set_xlabel("Hazard ratio (95% CrI)")
    ax_forest.set_title("Hazard ratio (95% CrI)", fontsize=10)
    ax_forest.tick_params(axis="x", labelsize=9)
    ax_forest.set_xticks([0.5, 0.7, 1.0, 1.2, 1.5])
    ax_forest.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x:g}"))
    ax_forest.minorticks_off()
    ax_forest.grid(axis="y", color="0.9", lw=0.4, zorder=1)

    handles = [
        Line2D([], [], marker="o", ls="", color=c, mfc=c, ms=6, label=ds)
        for ds, c in DATASET_COLORS.items()
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        ncol=len(DATASETS),
        frameon=False,
        bbox_to_anchor=(0.5, 0.95),
        fontsize=9,
    )

    fig.savefig(OUT_PDF, bbox_inches="tight")

if __name__ == "__main__":
    main()
