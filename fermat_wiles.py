import numpy as np
import os
import matplotlib.pyplot as plt
from solutions import powers_mod
from quadratic_discrepancies import convolve_mod_p, all_primes_less_than_n
from spectrum import kth_powers

def has_nontrivial_solution(k, p):
    """
    Decides whether x^k + y^k = z^k has a solution in F_p with xyz != 0.
    This is the case iff there are u, v in H_k with u + v in H_k. With f the indicator
    of H_k, (f * f)[r] counts the pairs (u, v) in H_k^2 with u + v = r.
    """
    H = kth_powers(k, p)
    f = np.zeros(p, dtype=np.int64)
    f[H] = 1
    sums = convolve_mod_p(f, f)
    return bool(np.any(sums[H] > 0))

def exceptional_primes(k):
    """
    Computes the primes p for which x^k + y^k = z^k has no solution in F_p with xyz != 0.
    By Theorem B there are none with p >= k^4 + 4, so searching below k^4 + 4 is complete.
    """
    return [int(p) for p in all_primes_less_than_n(k**4 + 4) if not has_nontrivial_solution(k, p)]


def plot_threshold(k_max, path="figures", width=3.2):
    """
    For 2 <= k <= k_max, plots the exceptional primes (grey) and the largest one (black)
    against the bound k^4 + 4 of Theorem B, on a log scale
    """
    ks = np.arange(2, k_max + 1)
    exc = {k: exceptional_primes(k) for k in ks}
    largest = np.array([max(exc[k]) for k in ks])
    t = np.linspace(2, k_max, 200)

    style = {
    "text.usetex": True,
    "text.latex.preamble": r"\usepackage{amsmath,amssymb}",
    "font.family": "serif",
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "xtick.direction": "out", "ytick.direction": "out",
    "axes.spines.top": False, "axes.spines.right": False,
    }

    blue, grey = "#1f4e79", "0.6"

    with plt.rc_context(style):
        fig, ax = plt.subplots(figsize=(width, 0.75*width))

        ax.plot(t, t**4 + 4, color=blue, lw=0.8, zorder=1)
        for k in ks:
            ax.plot(np.full(len(exc[k]), k), exc[k], "o", ms=2.2, color=grey, mew=0, zorder=2)
        ax.plot(ks, largest, "o", ms=3.6, color="black", mew=0, zorder=3)

        ax.set_yscale("log")
        ax.set_xlim(1.6, k_max + 0.4)
        ax.set_ylim(1.4, 1.6*(k_max**4 + 4))
        ax.set_xticks(ks)

        # direct labels: the curve, the largest exceptional prime, the others
        i_top = int(np.argmax(largest))
        ax.text(6.0, 1.9*(6**4 + 4), r"$k^4+4$", ha="right", va="bottom", fontsize=8, color=blue)
        ax.text(ks[i_top] + 0.15, largest[i_top], "largest", ha="left", va="center", fontsize=8)
        ax.text(ks[-1] - 0.15, 3.0, "all", ha="right", va="center", fontsize=8, color="0.45")

        ax.set_xlabel(r"$k$")
        ax.set_ylabel(r"exceptional primes $p$")

        os.makedirs(path, exist_ok=True)
        fig.savefig(f"{path}/threshold_kmax{k_max}.pdf", bbox_inches="tight", pad_inches=0.02)
    return fig

if __name__ == "__main__":
    plot_threshold(8)