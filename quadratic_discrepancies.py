import numpy as np
import os
import matplotlib.pyplot as plt

def nb_square_roots(p):
    """
    Computes c, where c[r] = card({x in F_p, x^2 = r})
    """
    x = np.arange(p, dtype=np.int64)
    return np.bincount(x*x % p, minlength=p)

def convolve_mod_p(c1, c2):
    """
    Given two arrays of size p c1 and c2, computes c1 * c2 where (c1 * c2)[i] = sum_s c1[s] c2[i - s mod p]
    """
    p = len(c1)
    full_conv = np.convolve(c1, c2)
    head = full_conv[:p]
    tail = full_conv[p:]
    head[:p - 1] += tail
    return head

def nb_of_solutions(n, p):
    """
    Computes the number of solutions of x_1^2 + ... + x_n^2 = 0 mod p.
    Generally, the number of solutions of x_1^2 + ... + x_n^2 = r mod p is given by:
        c[r] when n = 1
        c_n[r] = (c_{n - 1} * c)[r] when n >= 2
    """
    c = nb_square_roots(p)
    acc = c
    for _ in range(n - 1):
        acc = convolve_mod_p(acc, c)
    return acc[0]

def all_primes_less_than_n(n):
    """
    Computes all the primes < n via a sieve, where n >= 2
    """
    is_prime = np.ones(n, dtype=bool)
    is_prime[0] = is_prime[1] = 0
    for i in range(2, int(np.sqrt(n)) + 1):
        if is_prime[i] and i*i < n:
            is_prime[i*i::i] = 0
    return np.flatnonzero(is_prime)

def plot_discrepancy(n, bound=200, path="figures", width=2.0):
    """
    Scatter of D_n(p) = (N(F, p) - p^(n-1)) / p^(n/2 - 1) against p, for the odd primes
    p < bound and F = X_1^2 + ... + X_n^2, with the reference lines ±(p - 1).
    """
    primes = all_primes_less_than_n(bound)
    primes = primes[primes > 2]
    D = np.array([(nb_of_solutions(n, p) - p**(n - 1)) / p**(n / 2 - 1) for p in primes])

    style = {
        "text.usetex": True,
        "text.latex.preamble": r"\usepackage{amsmath,amssymb}",
        "font.family": "serif",
        "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
        "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.direction": "out", "ytick.direction": "out",
        "axes.spines.top": False, "axes.spines.right": False,
    }

    t = np.array([0, bound])
    with plt.rc_context(style):
        fig, ax = plt.subplots(figsize=(width, 0.9 * width))

        ax.axhline(0, color="0.85", lw=0.4, zorder=0)
        ax.plot(t, t - 1, color="0.6", lw=0.6, ls=(0, (3, 2)), zorder=1)
        ax.plot(t, -(t - 1), color="0.6", lw=0.6, ls=(0, (3, 2)), zorder=1)

        if n % 4 == 2:   # the sign of D_n depends on p mod 4: split the two classes
            one = primes % 4 == 1
            ax.plot(primes[one], D[one], "o", ms=2.6, color="black", mew=0, zorder=3)
            ax.plot(primes[~one], D[~one], "o", ms=2.6, mfc="white", mec="black",
                    mew=0.6, zorder=3)
            ax.text(0.28 * bound, 0.7 * bound, r"$p \equiv 1 \ (4)$",
                    ha="center", va="center", fontsize=8)
            ax.text(0.28 * bound, -0.7 * bound, r"$p \equiv 3 \ (4)$",
                    ha="center", va="center", fontsize=8)
        else:            # one class: label the reference lines instead
            ax.plot(primes, D, "o", ms=2.6, color="black", mew=0, zorder=3)
            ax.text(0.3 * bound, 0.62 * bound, r"$p-1$", ha="center", va="center",
                    fontsize=8, color="0.35")
            ax.text(0.3 * bound, -0.62 * bound, r"$-(p-1)$", ha="center", va="center",
                    fontsize=8, color="0.35")

        ax.set_title(rf"$n = {n}$", pad=3)
        ax.set_xlim(0, bound)
        ax.set_ylim(-1.1 * bound, 1.1 * bound)
        ax.set_xticks([0, bound // 2, bound])
        ax.set_yticks([-bound, -bound // 2, 0, bound // 2, bound])
        ax.set_xlabel(r"$p$")
        ax.set_ylabel(r"$D_n(p)$")

        os.makedirs(path, exist_ok=True)
        fig.savefig(f"{path}/discrepancy_{n}_{bound}.pdf", bbox_inches="tight",
                    pad_inches=0.02)
    return fig

if __name__ == "__main__":
    for n in [2, 3, 4, 5, 6, 7]:
        plot_discrepancy(n)