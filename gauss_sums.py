import numpy as np
import os
import matplotlib.pyplot as plt

def find_generator(p):
    """
    Finds a generator of F_p^* and returns the table of logarithms (namely, the i-th entry of the table is the smallest l such that i = theta^l mod p)
    """
    if p == 2:
        return 1, np.array([1])
    for theta in range(2, p):
        acc = theta
        cnt = 1
        table_logs = np.zeros(p - 1, dtype=np.int64)
        while acc != 1:
            table_logs[acc - 1] = cnt
            acc = acc*theta % p
            cnt += 1
        if cnt == p - 1:
            return theta, table_logs

def all_gauss_sums(p):
    """
    Computes all the gauss sums on F_p.
    Returns G such that G[k, j] = G(chi_k, psi_l), with psi_l(x) = exp(2ilxpi/p) and chi_k(x) = exp(2ikpilog(x)/p), where log(x) is such that
    x = theta^log(x) for theta a generator of F_p^*
    """
    _, table_logs = find_generator(p)
    x = np.arange(1, p, dtype=np.int64)
    l = np.arange(1, p, dtype=np.int64)
    arg_psi = np.outer(l, x)
    psi = np.exp(2j*np.pi*arg_psi/p)
    k = np.arange(p - 1)
    arg_chi = np.outer(k, table_logs)
    chi = np.exp(2j*np.pi*arg_chi/(p - 1))
    return chi @ psi.T

def plot_gauss_polygons(p, path="figures", orders_to_show=(2, 3, 4, 5, 6, 12),
                        ncols=3, width=4.9):
    """
    One panel per order m in orders_to_show: the circle |z| = sqrt(p), the m-gon
    of one character of order m (the smallest k), and in light grey the vertices
    of the other characters of the same order.
    """
    G = all_gauss_sums(p)
    orders = (p - 1) // np.gcd(np.arange(p - 1), p - 1)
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

    nrows = int(np.ceil(len(orders_to_show) / ncols))
    panel = width / ncols
    with plt.rc_context(style):
        fig, axes = plt.subplots(nrows, ncols, figsize=(width, 1.02 * panel * nrows),
                                 sharex=True, sharey=True, squeeze=False)
        circle = r * np.exp(1j * np.linspace(0, 2 * np.pi, 400))
        lim = 1.18 * r

        for ax in axes.flat[len(orders_to_show):]:     # hide unused panels
            ax.set_visible(False)

        for ax, m in zip(axes.flat, orders_to_show):
            rows = np.flatnonzero(orders == m)           # all characters of order m
            assert rows.size > 0, f"no character of order {m}: m must divide p - 1 = {p - 1}"

            ax.axhline(0, color="0.85", lw=0.4, zorder=0)
            ax.axvline(0, color="0.85", lw=0.4, zorder=0)
            ax.plot(circle.real, circle.imag, color="0.6", lw=0.5, ls=(0, (3, 2)), zorder=1)

            # other characters of order m: distinct vertices, light grey
            if rows.size > 1:
                others = np.unique(np.round(G[rows[1:]].ravel(), 8))
                ax.plot(others.real, others.imag, "o", ms=1.6, color="0.7", mew=0, zorder=2)

            # representative: distinct vertices, sorted by angle, polygon closed
            v = np.unique(np.round(G[rows[0]], 8))
            v = v[np.argsort(np.angle(v))]
            closed = np.append(v, v[0])
            ax.plot(closed.real, closed.imag, color="black", lw=0.7, zorder=3)
            ax.plot(v.real, v.imag, "o", ms=2.4, color="black", mew=0, zorder=4)

            ax.set_title(rf"order $m = {m}$", pad=3)
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
            ax.set_aspect("equal")
            ax.set_xticks([-5, 0, 5])
            ax.set_yticks([-5, 0, 5])

        for ax in axes[-1, :]:
            ax.set_xlabel(r"$\operatorname{Re} G$")
        for ax in axes[:, 0]:
            ax.set_ylabel(r"$\operatorname{Im} G$")

        fig.subplots_adjust(wspace=0.08, hspace=0.25)
        os.makedirs(path, exist_ok=True)
        fig.savefig(f"{path}/gauss_polygons_{p}.pdf", bbox_inches="tight", pad_inches=0.02)
    return fig

if __name__ == "__main__":
    plot_gauss_polygons(61)