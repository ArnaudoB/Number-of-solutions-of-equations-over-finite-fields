import os
import re
import subprocess
import tempfile

# Display equations of the README, rendered by LaTeX as SVG images.
# GitHub's own math rendering depends on the reader's browser fonts and is often
# poorly aligned, so the README shows these images instead.
EQUATIONS = {
    "walk": r"S_t = \sum_{x=1}^{t} \left(\frac{x}{p}\right) e^{2i\pi x/p}, \qquad 0 \le t \le p-1",
    "gauss_modulus": r"|G(\chi,\psi)| = \sqrt{p}, \qquad G(\chi,\psi_a) = \overline{\chi(a)}\, G(\chi,\psi_1)",
    "quadric": r"N = \begin{cases} p^{n-1} & \text{if $n$ is odd,} \\[4pt]"
               r" p^{n-1} + \left(\dfrac{(-1)^{n/2}}{p}\right)(p-1)\,p^{n/2-1} & \text{if $n$ is even.} \end{cases}",
    "weil": r"\bigl|N - p^{n-1}\bigr| \le \prod_{i=1}^{n} (\delta_i - 1)\,(p-1)\,p^{n/2-1}",
    "spectrum_bound": r"\bigl|\hat f_{H_k}(\psi)\bigr| \le \frac{1+(k-1)\sqrt{q}}{k} < \sqrt{q}"
                      r" \qquad (\psi \neq \psi_0)",
    "indicator": r"\frac{1}{|G|}\sum_{\chi \in \widehat{G}} \chi(x) ="
                 r" \begin{cases} 1 & \text{if } x = 0, \\ 0 & \text{otherwise.} \end{cases}",
    "root_counts": r"\hat c(\psi_a) = 1 + \sum_{\substack{\chi \neq \chi_0 \\ \chi^{\delta} = \chi_0}}"
                   r" G(\chi,\psi_a) \qquad (a \neq 0)",
}

# Text colours of GitHub's light and dark themes
COLORS = {"light": "1F2328", "dark": "E6EDF3"}

TEMPLATE = r"""\documentclass[12pt,border=1.5pt]{standalone}
\usepackage{amsmath,amssymb}
\usepackage{xcolor}
\begin{document}
\color[HTML]{%s}$\displaystyle %s$
\end{document}
"""


def render_equation(name, latex, color, out_dir):
    """
    Renders one equation to out_dir/{name}_{color}.svg with pdflatex and pdftocairo
    """
    with tempfile.TemporaryDirectory() as tmp:
        tex_path = os.path.join(tmp, "eq.tex")
        with open(tex_path, "w") as f:
            f.write(TEMPLATE % (COLORS[color], latex))
        subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "eq.tex"],
                       cwd=tmp, check=True, stdout=subprocess.DEVNULL)
        subprocess.run(["pdftocairo", "-svg", "eq.pdf", "eq.svg"], cwd=tmp, check=True)
        with open(os.path.join(tmp, "eq.svg")) as f:
            svg = f.read()
    # pdftocairo writes sizes in points as plain numbers, which browsers read as pixels:
    # scale by 4/3 so that 12pt LaTeX matches GitHub's 16px body text (the viewBox keeps the drawing)
    for attr in ("width", "height"):
        svg = re.sub(rf'{attr}="([\d.]+)"', lambda m: f'{attr}="{4 * float(m.group(1)) / 3:.3f}"', svg, count=1)
    with open(os.path.join(out_dir, f"{name}_{color}.svg"), "w") as f:
        f.write(svg)


def render_all(out_dir="figures/equations"):
    """
    Renders every equation of the README, in a light-theme and a dark-theme version
    """
    os.makedirs(out_dir, exist_ok=True)
    for name, latex in EQUATIONS.items():
        for color in COLORS:
            render_equation(name, latex, color, out_dir)


if __name__ == "__main__":
    render_all()
