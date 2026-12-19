import numpy as np
import os
import matplotlib.pyplot as plt
from solutions import powers_mod
from quadratic_discrepancies import convolve_mod_p, all_primes_less_than_n

def nb_kth_roots(k, p):
    """
    Computes c, where c[r] = card({x in F_p, x^k = r})
    """
    xk = powers_mod(k, p)
    return np.bincount(xk, minlength=p)

def nb_of_solutions(k, n, p):
    """
    Computes the number of solutions of x_1^k + ... + x_n^k = 0 mod p.
    Generally, the number of solutions of x_1^k + ... + x_n^k = r mod p is given by:
        c[r] when n = 1
        c_n[r] = (c_{n - 1} * c)[r] when n >= 2
    """
    c = nb_kth_roots(k, p)
    acc = c
    for _ in range(n - 1):
        acc = convolve_mod_p(acc, c)
    return acc[0]

def sharp_constant(delta, n):
    """
    Number of n-tuples of nontrivial characters of order dividing delta whose product
    is trivial: the sharp constant M in |N - p^(n-1)| <= M (p - 1) p^(n/2 - 1).
    """
    return ((delta - 1)**n + (-1)**n * (delta - 1)) // delta

def plot_diagonal_error(k, n, bound=2000, path="figures", width=4.6,
                        theorem_band=True, sharp_band=True):
    """
    Scatter of E(p) = (N(F, p) - p^(n-1)) / ((p - 1) p^(n/2 - 1)) for F = X_1^k + ... + X_n^k
    and the odd primes p < bound, coloured by delta = gcd(k, p - 1).
    theorem_band: dashed lines at ±(delta_max - 1)^n (Theorem 4.7).
    sharp_band:   dotted lines at ±M(delta, n) for each class, in the class colour.
    """
    primes = all_primes_less_than_n(bound)
    primes = primes[primes > 2].astype(np.int64)
    N = np.array([nb_of_solutions(k, n, p) for p in primes], dtype=np.int64)
    E = (N - primes**(n - 1)) / ((primes - 1) * primes**(n / 2 - 1))
    delta = np.gcd(k, primes - 1)
    classes = np.unique(delta)

    style = {
        "text.usetex": True,
        "text.latex.preamble": r"\usepackage{amsmath,amssymb}",
        "font.family": "serif",
        "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.direction": "out", "ytick.direction": "out",
        "axes.spines.top": False, "axes.spines.right": False,
    }
    colors = ["#b35900", "#1f4e79", "#6a3d9a", "#00796b", "#5d4037", "#455a64"]
    markers = ["o", "s", "^", "D", "v", "P"]

    with plt.rc_context(style):
        fig, ax = plt.subplots(figsize=(width, 0.45 * width))
        ax.axhline(0, color="0.85", lw=0.4, zorder=0)
        ymax = max(np.abs(E).max(), 1.0)

        if theorem_band:
            T = (classes.max() - 1)**n
            for s in (1, -1):
                ax.axhline(s * T, color="0.45", lw=0.6, ls=(0, (4, 2)), zorder=1)
            ax.text(0.99 * bound, T, rf"$({classes.max()}-1)^{{{n}}} = {T}$",
                    ha="right", va="bottom", fontsize=8, color="0.35")
            ymax = max(ymax, T)

        for i, d in enumerate(classes):
            col, mk = colors[i % len(colors)], markers[i % len(markers)]
            sel = delta == d
            if d == 1:     # x -> x^k is a bijection: E = 0 exactly, drawn open
                ax.plot(primes[sel], E[sel], mk, ms=2.2, mfc="white", mec=col, mew=0.6,
                        zorder=2, label=rf"$\delta = {d}$")
            else:
                ax.plot(primes[sel], E[sel], mk, ms=2.2, color=col, mew=0, zorder=3,
                        label=rf"$\delta = {d}$")
                M = sharp_constant(d, n)
                if sharp_band and M > 0:
                    for s in (1, -1):
                        ax.axhline(s * M, color=col, lw=0.5, ls=(0, (1, 1.5)),
                                   alpha=0.8, zorder=1)
                        
        ax.set_xlim(0, bound)
        ax.set_ylim(-1.18 * ymax, 1.18 * ymax)
        ax.set_xlabel(r"$p$")
        ax.set_ylabel(r"$E(p)$")
        ax.set_title(rf"$F = X_1^{{{k}}} + \cdots + X_{{{n}}}^{{{k}}}$", pad=3)
        ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False,
                  handletextpad=0.3, borderaxespad=0.0, markerscale=1.6)

        os.makedirs(path, exist_ok=True)
        fig.savefig(f"{path}/diagonal_error_k{k}_n{n}_{bound}.pdf",
                    bbox_inches="tight", pad_inches=0.02)

if __name__ == "__main__":
    for k in [3, 4, 5]:
        plot_diagonal_error(k, 3)