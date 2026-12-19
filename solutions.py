import numpy as np
import os
import matplotlib.pyplot as plt

def powers_mod(k, p):
    """
    Computes all the k-th powers in F_p
    """
    x = np.arange(0, p, dtype=np.int64)
    xk = np.ones_like(x)
    for _ in range(k):
        xk = (xk * x) % p
    return xk

def solutions(k, p):
    """
    Computes the (x, y) solutions of x^k + y^k = 1 in F_p
    """
    xk = powers_mod(k, p)
    mask = np.add.outer(xk, xk) % p == 1
    return np.nonzero(mask)

def plot_solutions(k, p, path="figures", width=2.4):
    """
    Plots the solutions of x^k + y^k = 1 in F_p and saves the figure as a PDF.
    width is in inches. amsart's \\textwidth is about 5 in, so 2.4 lets two
    figures sit side by side at their natural size.
    """
    xs, ys = solutions(k, p)
    n_points = len(xs)

    style = {
        "text.usetex": True,
        "text.latex.preamble": r"\usepackage{amsmath,amssymb}",
        "font.family": "serif",          # Computer Modern, exactly as in amsart
        "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
        "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.direction": "out", "ytick.direction": "out",
        "pdf.fonttype": 42,                       # embed real fonts, not Type 3
    }

    with plt.rc_context(style):                   # style applies to this figure only
        fig, ax = plt.subplots(figsize=(width, width))

        # marker size scales with p: one grid cell is width*72/p points wide
        cell_pt = width * 72 / p
        d = min(max(0.8 * cell_pt, 0.8), 3.5)     # diameter in pt, clamped
        ax.scatter(xs, ys, s=d**2, color="black", linewidths=0)   # s is an area (pt²)

        pad = max(1, 0.03 * p)                    # keep points off the frame
        ax.set_xlim(-pad, p - 1 + pad)
        ax.set_ylim(-pad, p - 1 + pad)
        ticks = [0, (p - 1) // 2, p - 1]
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
        ax.set_aspect("equal")

        ax.set_xlabel(r"$x$")
        ax.set_ylabel(r"$y$", rotation=0, labelpad=6)
        ax.set_title(rf"$x^{{{k}}} + y^{{{k}}} = 1$ over $\mathbb{{F}}_{{{p}}}$" "\n"
                     rf"$N = {n_points}$ points", pad=5)

        os.makedirs(path, exist_ok=True)
        fig.savefig(f"{path}/solutions_{k}_{p}.pdf", bbox_inches="tight", pad_inches=0.02)
    return fig

if __name__ == "__main__":
    plot_solutions(2, 101)
    plot_solutions(3, 101)
    plot_solutions(4, 101)
    plot_solutions(5, 101)
    plot_solutions(2, 103)
    plot_solutions(3, 103)
    plot_solutions(4, 103)
    plot_solutions(5, 103)