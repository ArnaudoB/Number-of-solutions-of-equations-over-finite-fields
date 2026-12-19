import numpy as np
import os
import matplotlib.pyplot as plt

def legendre(p):
    """
    Computes (x/p) (the Legendre symbol) for each x in F_p:
        (x/p) =  1 if x is a non-zero square mod p
        (x/p) =  0 if x = 0
        (x/p) = -1 otherwise
    We use Euler's criterion: (x/p) = x^{(p - 1)/2}
    """
    x = np.arange(0, p, dtype=np.int64)
    if p == 2:
        return x
    acc = np.ones_like(x)
    exp = (p - 1)//2
    while exp > 0:
        if exp % 2:
            acc = acc * x % p
        x = (x*x) % p
        exp = exp // 2
    acc[acc == p - 1] = -1
    return acc

def quadratic_gauss_sum_terms(p):
    """
    Computes the partial sums of the Gauss sum between (./p) and the character psi : x -> exp(2ix*pi/p)
    """
    chi = legendre(p)
    x = np.arange(0, p, dtype=np.int64)
    psi = np.exp(2j * np.pi * x / p)    
    return np.cumsum(chi*psi)

def plot_gauss_walk(p, path="figures", width=2.3):
    """
    Plots the walk of partial sums S_t of the quadratic Gauss sum in the complex plane,
    with the circle |z| = sqrt(p), and saves it as a PDF.
    """
    S = quadratic_gauss_sum_terms(p)
    r = np.sqrt(p)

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
    }

    with plt.rc_context(style):
        fig, ax = plt.subplots(figsize=(width, width))

        # thin light axes through 0, then the circle |z| = sqrt(p), dashed
        ax.axhline(0, color="0.8", lw=0.4, zorder=0)
        ax.axvline(0, color="0.8", lw=0.4, zorder=0)
        circle = r * np.exp(1j * np.linspace(0, 2 * np.pi, 400))
        ax.plot(circle.real, circle.imag, color="0.55", lw=0.6, ls=(0, (3, 2)), zorder=1)

        # the walk, its start (open dot at 0) and its end (filled dot)
        ax.plot(S.real, S.imag, color="black", lw=0.6, zorder=2)
        ax.plot(0, 0, "o", ms=3, mfc="white", mec="black", mew=0.6, zorder=3)
        end = S[-1]
        ax.plot(end.real, end.imag, "o", ms=3, color="black", zorder=3)

        # label the end point with a thin leader, placed in the empty part of the disc
        if p % 4 == 1:
            label, text_xy = rf"$\sqrt{{{p}}}$", (0.6 * r, -0.45 * r)
        else:
            label, text_xy = rf"$i\sqrt{{{p}}}$", (-0.55 * r, 0.45 * r)
        ax.annotate(label, (end.real, end.imag), xytext=text_xy, fontsize=8,
                    ha="center", va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.4, color="0.3",
                                    shrinkA=2, shrinkB=2.5))

        # square, symmetric window big enough for both the circle and the walk
        lim = 1.15 * max(r, np.abs(S.real).max(), np.abs(S.imag).max())
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")

        ax.set_xlabel(r"$\operatorname{Re} S_t$")
        ax.set_ylabel(r"$\operatorname{Im} S_t$")
        ax.set_title(rf"$p = {p}$", pad=5)

        os.makedirs(path, exist_ok=True)
        fig.savefig(f"{path}/gauss_walk_{p}.pdf", bbox_inches="tight", pad_inches=0.02)
    return fig

if __name__ == "__main__":
    plot_gauss_walk(101)
    plot_gauss_walk(103)
