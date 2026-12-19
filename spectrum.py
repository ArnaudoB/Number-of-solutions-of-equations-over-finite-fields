import numpy as np
import os
import matplotlib.pyplot as plt
from solutions import powers_mod

STYLE = {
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
BLUE, GREY = "#1f4e79", "0.55"


def kth_powers(k, p):
    """
    Computes the kth powers in F_p^*
    """
    xk = powers_mod(k, p)
    return np.unique(xk[1:])


def fourier_coefficients(A, p):
    """
    Computes hat{f}_A(psi_a) = sum_{x in A} e^{2ipiax/p} for 1 <= a <= p - 1,
    where A is an array of elements of F_p
    """
    a = np.arange(1, p, dtype=np.int64)
    return np.exp(2j*np.pi*(np.outer(a, A) % p)/p).sum(axis=1)


def divisors(n, d_max):
    """
    Computes the divisors d of n with 2 <= d <= d_max
    """
    return [d for d in range(2, d_max + 1) if n % d == 0]


def gauss_periods(d, p):
    """
    Computes the d distinct values of hat{f}_{H_d}(psi_a), a in F_p^*, where d divides p - 1
    (hat{f}_{H_d}(psi_a) only depends on the coset a H_d)
    """
    return np.unique(np.round(fourier_coefficients(kth_powers(d, p), p), 8))


def plot_spectrum(k, p, path="figures", width=2.5):
    """
    Plots |hat{f}_A(psi_a)| against a, on a log scale, for A = H_k and for the interval
    {1, ..., |H_k|} of the same size, with the lines sqrt(p) and the bound of proposition 5.3
    """
    H = kth_powers(k, p)
    I = np.arange(1, len(H) + 1)
    a = np.arange(1, p)
    abs_H = np.abs(fourier_coefficients(H, p))
    abs_I = np.abs(fourier_coefficients(I, p))
    r = np.sqrt(p)

    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(width, 0.85*width))

        # the interval first (grey), the k-th powers on top (blue)
        ax.plot(a, abs_I, "o", ms=1.0, color=GREY, mew=0, zorder=2)
        ax.plot(a, abs_H, "o", ms=1.0, color=BLUE, mew=0, zorder=3)
        ax.axhline(r, color="black", lw=0.6, ls=(0, (4, 2)), zorder=1)

        ax.set_yscale("log")
        ax.set_xlim(0, p)
        ax.set_ylim(0.6*abs_I.min(), 2.2*abs_I.max())
        ax.set_xticks([0, 500, 1000])

        # direct labels: sqrt(p) above its line, "bound" between the two lines,
        # H_k between its two lowest levels, the interval above its spike
        levels = np.sort(np.unique(np.round(abs_H, 8)))
        ax.text(0.5*p, 1.12*r, r"$\sqrt{p}$", ha="center", va="bottom", fontsize=8)
        ax.text(0.5*p, np.sqrt(levels[:2].prod()), rf"$H_{{{k}}}$", ha="center",
                va="center", fontsize=8, color=BLUE)
        ax.text(0.5*p, 1.35*abs_I.max(), rf"interval $\{{1,\dots,{len(H)}\}}$",
                ha="center", va="center", fontsize=8, color="0.35")

        ax.set_xlabel(r"$a$")
        ax.set_ylabel(r"$|\hat f_A(\psi_a)|$")

        os.makedirs(path, exist_ok=True)
        fig.savefig(f"{path}/spectrum_sets_k{k}_p{p}.pdf", bbox_inches="tight", pad_inches=0.02)
    return fig


def plot_gauss_periods(p, d_max=24, path="figures", width=2.5):
    """
    For each divisor d of p - 1 with d <= d_max, plots the moduli of the d Gauss periods
    against d, with sqrt(p), the bound (1 + (d - 1) sqrt(p))/d of Proposition 5.3 and the
    root-mean-square sqrt((p - (p - 1)/d)/d) given by Parseval
    """
    ds = divisors(p - 1, d_max)
    r = np.sqrt(p)
    t = np.linspace(2, d_max, 300)

    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(width, 0.85*width))

        ax.axhline(r, color="black", lw=0.6, ls=(0, (4, 2)), zorder=1)
        ax.plot(t, (1 + (t - 1)*r)/t, color=BLUE, lw=0.6, ls=(0, (1, 1.5)), zorder=1)
        ax.plot(t, np.sqrt((p - (p - 1)/t)/t), color=GREY, lw=0.7, zorder=1)

        for d in ds:
            eta = gauss_periods(d, p)
            assert len(eta) == d, f"expected {d} Gauss periods, got {len(eta)}"
            ax.plot(np.full(d, d), np.abs(eta), "o", ms=2.0, color="black", mew=0, zorder=3)

        ax.text(d_max, 1.04*r, r"$\sqrt{p}$", ha="right", va="bottom", fontsize=8)
        ax.text(6.5, (1 + 5.5*r)/6.5 + 0.5, "bound", ha="right", va="bottom",
                fontsize=8, color=BLUE)
        ax.text(4.0, 10.5, "rms", ha="center", va="center", fontsize=8, color="0.35")

        ax.set_xlim(0.5, d_max + 1)
        ax.set_ylim(0, 1.15*r)
        ax.set_xticks([2, 6, 12, 18, 24])
        ax.set_xlabel(r"$d$")
        ax.set_ylabel(r"$|\eta|$")

        os.makedirs(path, exist_ok=True)
        fig.savefig(f"{path}/spectrum_periods_p{p}.pdf", bbox_inches="tight", pad_inches=0.02)
    return fig

if __name__ == "__main__":
    plot_spectrum(3, 1009)
    plot_gauss_periods(1009)