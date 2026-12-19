# Number of solutions of equations over finite fields

An expository note on counting the solutions of polynomial equations over finite fields with characters and the discrete Fourier transform. It shows how to estimate, and in some cases compute exactly, the number of solutions of a<sub>1</sub>x<sub>1</sub><sup>r<sub>1</sub></sup> + ⋯ + a<sub>n</sub>x<sub>n</sub><sup>r<sub>n</sub></sup> = 0 over 𝔽<sub>p</sub>, which gives the affine form of Weil's theorem on diagonal equations. It then presents a second, more flexible method, due to Babai, which shows that for every k ≥ 1 the Fermat equation x<sup>k</sup> + y<sup>k</sup> = z<sup>k</sup> has a solution with xyz ≠ 0 in every finite field 𝔽<sub>q</sub> with q ≥ k<sup>4</sup> + 4.

**📄 Read the note: [paper/paper.pdf](paper/paper.pdf)**

This repository holds the LaTeX source and the Python scripts that compute and draw every figure in the note.

---

## Gallery

### Solution sets look random, but their size does not

<p align="center">
  <img src="figures/png/solutions_2_103.png" width="40%" alt="Solutions of x^2 + y^2 = 1 over F_103">
  &nbsp;&nbsp;
  <img src="figures/png/solutions_3_103.png" width="40%" alt="Solutions of x^3 + y^3 = 1 over F_103">
</p>

The solutions of x<sup>2</sup> + y<sup>2</sup> = 1 and x<sup>3</sup> + y<sup>3</sup> = 1 in 𝔽<sub>103</sub><sup>2</sup>: N = 104 and N = 114 points, both close to p = 103.

### A Gauss sum as a walk

<p align="center">
  <img src="figures/png/gauss_walk_101.png" width="40%" alt="Quadratic Gauss sum walk, p = 101">
  &nbsp;&nbsp;
  <img src="figures/png/gauss_walk_103.png" width="40%" alt="Quadratic Gauss sum walk, p = 103">
</p>

The partial sums

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/equations/walk_dark.svg">
    <img src="figures/equations/walk_light.svg" alt="S_t = sum over x from 1 to t of (x/p) e^(2 i pi x/p), for 0 <= t <= p - 1">
  </picture>
</p>

add up p − 1 unit vectors, yet the walk ends exactly on the circle |z| = √p: at √101 and at i√103.

### Every Gauss sum has modulus √p

<p align="center">
  <img src="figures/png/gauss_polygons_61.png" width="80%" alt="Gauss sums over F_61, one panel per character order">
</p>

For nontrivial characters χ and ψ,

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/equations/gauss_modulus_dark.svg">
    <img src="figures/equations/gauss_modulus_light.svg" alt="|G(chi, psi)| = sqrt(p), and G(chi, psi_a) = conj(chi(a)) G(chi, psi_1)">
  </picture>
</p>

So for a character χ of order m, the values G(χ, ψ<sub>a</sub>), a ∈ 𝔽<sub>61</sub><sup>×</sup>, form a regular m-gon on the circle of radius √61.

### Sums of squares: an exact formula

<p align="center">
  <img src="figures/png/discrepancy_2_200.png" width="31%" alt="Discrepancy for n = 2">
  <img src="figures/png/discrepancy_3_200.png" width="31%" alt="Discrepancy for n = 3">
  <img src="figures/png/discrepancy_4_200.png" width="31%" alt="Discrepancy for n = 4">
</p>

For x<sub>1</sub><sup>2</sup> + ⋯ + x<sub>n</sub><sup>2</sup> = 0 over 𝔽<sub>p</sub>,

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/equations/quadric_dark.svg">
    <img src="figures/equations/quadric_light.svg" alt="N = p^(n-1) if n is odd, and N = p^(n-1) + ((-1)^(n/2) / p) (p - 1) p^(n/2 - 1) if n is even">
  </picture>
</p>

The plots show the normalised discrepancy D<sub>n</sub>(p) = (N − p<sup>n−1</sup>) / p<sup>n/2−1</sup>, computed by a direct count.

### The Weil bound for diagonal equations

<p align="center">
  <img src="figures/png/diagonal_error_k3_n3_2000.png" width="85%" alt="Normalised error for x^3 + y^3 + z^3 = 0">
</p>

With δ<sub>i</sub> = gcd(r<sub>i</sub>, p − 1),

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/equations/weil_dark.svg">
    <img src="figures/equations/weil_light.svg" alt="|N - p^(n-1)| <= product over i of (delta_i - 1), times (p - 1) p^(n/2 - 1)">
  </picture>
</p>

For x<sup>3</sup> + y<sup>3</sup> + z<sup>3</sup> = 0 this gives |E(p)| ≤ 8 (dashed); the computed values for p < 2000 stay within 2 (dotted).

### Flat Fourier spectra: k-th powers and Gauss periods

<p align="center">
  <img src="figures/png/spectrum_sets_k3_p1009.png" width="42%" alt="Fourier coefficients of the cubes and of an interval in F_1009">
  &nbsp;&nbsp;
  <img src="figures/png/spectrum_periods_p1009.png" width="40%" alt="Gauss periods for the divisors d of 1008">
</p>

The Fourier coefficients of the set H<sub>k</sub> of k-th powers are the Gauss periods, and when k divides q − 1,

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/equations/spectrum_bound_dark.svg">
    <img src="figures/equations/spectrum_bound_light.svg" alt="|hat f_{H_k}(psi)| <= (1 + (k - 1) sqrt(q)) / k < sqrt(q) for psi nontrivial">
  </picture>
</p>

An interval of the same size, by contrast, reaches about 8.75 √p.

### Fermat's equation over finite fields

<p align="center">
  <img src="figures/png/threshold_kmax8.png" width="55%" alt="Exceptional primes for Fermat's equation against k^4 + 4">
</p>

For every k, x<sup>k</sup> + y<sup>k</sup> = z<sup>k</sup> has a solution with xyz ≠ 0 in 𝔽<sub>q</sub> whenever q ≥ k<sup>4</sup> + 4. The grey dots are the primes with no such solution, and the largest for each k is drawn in black, far below k<sup>4</sup> + 4.

---

## Repository structure

```
.
├── paper/
│   ├── paper.tex          # the note (amsart)
│   └── paper.pdf          # compiled version
├── figures/               # PDFs written by the scripts (used by the paper)
│   ├── png/               # PNG copies for this README
│   └── equations/         # the README's displayed equations, as SVG
├── solutions.py
├── quadratic_gauss_sums.py
├── gauss_sums.py
├── quadratic_discrepancies.py
├── diagonal_forms.py
├── spectrum.py
├── fermat_wiles.py
├── make_equations.py      # renders figures/equations/ with LaTeX
└── requirements.txt
```

| Script | What it computes | Output in `figures/` | Figure in the note |
|---|---|---|---|
| `solutions.py` | solutions of x<sup>k</sup> + y<sup>k</sup> = 1 in 𝔽<sub>p</sub><sup>2</sup> | `solutions_{k}_{p}.pdf`, k = 2, …, 5, p = 101, 103 | Fig. 1 (`solutions_2_103`, `solutions_3_103`) |
| `quadratic_gauss_sums.py` | Legendre symbol, partial sums of the quadratic Gauss sum | `gauss_walk_101.pdf`, `gauss_walk_103.pdf` | Fig. 2 |
| `gauss_sums.py` | all Gauss sums G(χ<sub>k</sub>, ψ<sub>l</sub>) over 𝔽<sub>p</sub> via a discrete log table | `gauss_polygons_61.pdf` | Fig. 3 |
| `quadratic_discrepancies.py` | N for sums of n squares, by convolving square-root counts | `discrepancy_{n}_200.pdf`, n = 2, …, 7 | Fig. 4 (n = 2, 3, 4) |
| `diagonal_forms.py` | N for x<sub>1</sub><sup>k</sup> + ⋯ + x<sub>n</sub><sup>k</sup> = 0, normalised error vs. the Weil bound | `diagonal_error_k{3,4,5}_n3_2000.pdf` | Fig. 5 (`k3`) |
| `spectrum.py` | Fourier coefficients of H<sub>k</sub> and of an interval, Gauss periods | `spectrum_sets_k3_p1009.pdf`, `spectrum_periods_p1009.pdf` | Fig. 6 |
| `fermat_wiles.py` | primes p < k<sup>4</sup> + 4 where x<sup>k</sup> + y<sup>k</sup> = z<sup>k</sup> has no solution with xyz ≠ 0 | `threshold_kmax8.pdf` | Fig. 7 |

The scripts share a few helpers: `powers_mod` (from `solutions.py`), `convolve_mod_p` and `all_primes_less_than_n` (from `quadratic_discrepancies.py`), and `kth_powers` (from `spectrum.py`).

---

## How to reproduce

**1. Python environment.**

```bash
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt      # numpy, matplotlib
```

**2. LaTeX.** The plots use matplotlib's `text.usetex` so that their fonts match the paper. This needs a working LaTeX install with `cm-super`. On Ubuntu/Debian:

```bash
sudo apt install texlive-latex-extra cm-super dvipng latexmk poppler-utils
```

**3. Figures.** Run the scripts from the repository root, since they write to `figures/`:

```bash
python solutions.py
python quadratic_gauss_sums.py
python gauss_sums.py
python quadratic_discrepancies.py
python diagonal_forms.py
python spectrum.py
python fermat_wiles.py
```

To refresh the PNGs and the equation images shown in this README (`pdftoppm` and `pdftocairo` are in `poppler-utils`):

```bash
mkdir -p figures/png
for f in solutions_2_103 solutions_3_103 gauss_walk_101 gauss_walk_103 gauss_polygons_61 \
         discrepancy_2_200 discrepancy_3_200 discrepancy_4_200 diagonal_error_k3_n3_2000 \
         spectrum_sets_k3_p1009 spectrum_periods_p1009 threshold_kmax8; do
  pdftoppm -png -r 200 -singlefile "figures/$f.pdf" "figures/png/$f"
done
python make_equations.py
```

**4. The note.**

```bash
cd paper
latexmk -pdf paper.tex
```

---

## The method in a few lines

A *character* of a finite abelian group G is a homomorphism χ : G → ℂ<sup>×</sup>. The characters form an orthonormal basis of the functions on G, so every function has a Fourier expansion, and averaging all the characters gives the indicator of the identity:

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/equations/indicator_dark.svg">
    <img src="figures/equations/indicator_light.svg" alt="(1/|G|) sum over characters chi of chi(x) = 1 if x = 0, and 0 otherwise">
  </picture>
</p>

Applied to (𝔽<sub>p</sub>, +), this turns the number of solutions of F(x<sub>1</sub>, …, x<sub>n</sub>) = 0 into a sum of exponential sums, which for diagonal equations factor into Gauss sums G(χ, ψ) = Σ<sub>x</sub> χ(x) ψ(x). Each Gauss sum has modulus exactly √p, and that is the whole source of the error term.

The scripts count the same quantities directly. If c[r] = #{x : x<sup>k</sup> = r} is the root-count vector, then the number of solutions of x<sub>1</sub><sup>k</sup> + ⋯ + x<sub>n</sub><sup>k</sup> = r is the n-fold cyclic convolution c<sup>∗n</sup>[r]. The Fourier transform diagonalises this convolution, and with δ = gcd(k, p − 1) it brings back the Gauss sums:

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/equations/root_counts_dark.svg">
    <img src="figures/equations/root_counts_light.svg" alt="hat c(psi_a) = 1 + sum over nontrivial chi with chi^delta trivial of G(chi, psi_a), for a nonzero">
  </picture>
</p>

Babai's method for Fermat's equation applies the same idea to x + y = u with x, y, u in prescribed sets: it bounds the error term by the largest nontrivial Fourier coefficient of one set, through Cauchy–Schwarz and Parseval.

## References

- A. Weil, *Numbers of solutions of equations in finite fields*, Bull. Amer. Math. Soc. **55** (1949), 497–508. [doi:10.1090/S0002-9904-1949-09219-4](https://doi.org/10.1090/S0002-9904-1949-09219-4)
- K. Ireland and M. Rosen, *A Classical Introduction to Modern Number Theory*, 2nd ed., GTM 84, Springer, 1990 (Chapters 8 and 10).
- L. Babai, *The Fourier Transform and Equations over Finite Abelian Groups: An Introduction to the Method of Trigonometric Sums*, lecture notes, University of Chicago, 1989. [PDF](https://people.cs.uchicago.edu/~laci/reu02/fourier.pdf)

The full bibliography is in the note.
