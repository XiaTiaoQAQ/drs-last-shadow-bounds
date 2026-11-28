# Sharp Bounds and Counterexamples for the Last Douglas–Rachford Shadow

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24632906.svg)](https://doi.org/10.5281/zenodo.24632906)
[![Verify Exact Certificates & Lean Kernel](https://github.com/XiaTiaoQAQ/drs-last-shadow-bounds/actions/workflows/verify.yml/badge.svg)](https://github.com/XiaTiaoQAQ/drs-last-shadow-bounds/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Complete resolution of Conjectures 5.1, 5.6, and 5.7 in Section 5 of Abbaszadehpeivasti & Zamani ([arXiv:2509.06676v2](https://arxiv.org/abs/2509.06676v2))**

**Author:** Yifan Wang ([`@XiaTiaoQAQ`](https://github.com/XiaTiaoQAQ)) · `wangyifan@404.fan`  
**Zenodo Archive:** v1.0.0 [`10.5281/zenodo.24632906`](https://doi.org/10.5281/zenodo.24632906) · All versions (Concept DOI) [`10.5281/zenodo.24632905`](https://doi.org/10.5281/zenodo.24632905)  
**Manuscript:** [paper/extensions.pdf](paper/extensions.pdf) ([LaTeX source](paper/extensions.tex))  
**Companion work:** [`XiaTiaoQAQ/silver-drs-counterexample`](https://github.com/XiaTiaoQAQ/silver-drs-counterexample) (Zenodo v1.0.0 [`10.5281/zenodo.24619665`](https://doi.org/10.5281/zenodo.24619665), v1.1.0 [`10.5281/zenodo.24621076`](https://doi.org/10.5281/zenodo.24621076))

[中文说明 (README.zh-CN.md)](README.zh-CN.md)

---

## Executive Summary

Abbaszadehpeivasti and Zamani ([arXiv:2509.06676v2](https://arxiv.org/abs/2509.06676v2), Section 5) formulated three open conjectures governing the worst-case last-shadow composite objective gap $F(y^N) - \min F$ ($F = f + g$) of Douglas–Rachford splitting (DRS) under Assumption 5 ($f$ is convex and $L$-smooth, $g$ is closed proper convex, step size $\gamma > 0$, initial distance $\|w^1 - w^\star\|$).

This repository provides a **complete, machine-verified resolution of all three conjectures**, with exact rational/quadratic-field certificates verified solely by the Python standard library (`python3 -B -S verify.py`) and independent `Std`-only Lean 4.14.0 kernel audits (`lean --trust=0`, zero `sorry`, zero custom axioms):

| Conjecture | Algorithm | Resolution | Key Quantitative Result | Primary Verification |
| :--- | :--- | :--- | :--- | :--- |
| **Conjecture 5.1** | Constant-relaxation DRS (Alg. 2) | **PROVED TRUE & SHARP** | Holds for all finite dimensions, all $N \ge 1$, all $0 < \lambda \le \frac{1+\sqrt{5}}{2}$, and all $0 < \gamma L \le 2\sqrt{2}-1$ (including both upper endpoints) | `constant_complete.py`, `constant_physical.py`, `constant_range.py`, `constant_two.py`, `constant_finite_range.py` |
| **Conjecture 5.6** | Silver-relaxed DRS (Alg. 2) | **UNIVERSALLY FALSE** (for every $\gamma L > 0$) | For **every** admissible $C = \gamma L > 0$, a single fixed finite-dimensional everywhere-finite convex pair has $\lim_{k\to\infty}[F(y^{2^k}) - \min F] = +\infty$ (explicit witnesses down to $C = 1/100$: $>1.16\times 10^9\times$ bound) | `family.py`, `independent_family.py`, `construction.py`, `direct.py`, `lean/Universal.lean` |
| **Conjecture 5.6** (Critical Horizon) | Silver-relaxed DRS (Alg. 2) | **EXACT THRESHOLD $N = 128$** | Sharp for $N \in \{2,4,8,16,32,64\}$ across the full interval; **first fails at $N = 128$** in $d = 10$ ($\gamma L = 457/250$, $1.0059\times$) and $d = 36$ ($\gamma L = 9/5$, $1.1076\times$) | `compact_horizon.py`, `finite.py`, `lean/Horizon128.lean`, `prior/` |
| **Conjecture 5.6** (Fixed Low-Dim) | Silver-relaxed DRS (Alg. 2) | **FIXED 12D CYCLING + DIVERGENCE** | Single fixed 12D everywhere-finite pair ($\gamma L = 457/250$): $y^{128m} \equiv y_e$ ($F(y_e) - \min F = 496153852377 / 5\times 10^{21}$, fails every $2^k \ge 2^{25}$), while $F(y^{2^k+1}) \to +\infty$; fixed 230D pair has $F(y^{2^k}) \to +\infty$ | `fixed_twelve.py`, `independent_twelve.py`, `colored_ring.py`, `bounded_orbit.py`, `lean/FixedTwelve.lean`, `lean/TwelveSupports.lean` |
| **Conjecture 5.7** | Momentum Accelerated DRS (Alg. 3) | **DISPROVED IN 2D** | Explicit closed-form planar pair ($\gamma = L = 1, \lambda = 1/64, u^1 = w^1 = (1,0), N = 1600$): **$2.00313\times$** bound (everywhere-finite quadratic $g(z) = \frac{63}{2}z_2^2$) and **$2.19214\times$** bound ($g = \iota_{\{z_2=0\}}$) | `momentum_witness.py`, `momentum_intervals.py`, `lean/Momentum.lean` |

---

## Visual Overview

### 1. Exact Critical Horizon ($N = 64$ vs. $N = 128$) and Fixed 12-Dimensional Instability (Conjecture 5.6)

![Exact critical dyadic horizon and fixed 12-dimensional silver-step instability](figures/silver_critical_horizon_and_12d.png)

* **(a)** Universal upper certificates prove Conjecture 5.6 sharp through $N = 64$ across all $0 < \gamma L \le 2\sqrt{2}-1$. At $N = 128$, explicit unit-radius counterexamples emerge in dimension $36$ ($\gamma L = 9/5$, ratio $1.1076\times$) and dimension $10$ ($\gamma L = 457/250$, ratio $1.0059\times$).
* **(b)** On a single fixed 12-dimensional convex pair ($\gamma L = 457/250$), the first silver step $h_1 = \sqrt{2}$ cancels arbitrary incoming bridge overflow along a quadratic hinge. Every dyadic shadow $y^{2^k}$ ($k \ge 7$) returns to the same nonoptimal point $y_e$, crossing the conjectured bound at $k = 25$ ($1.4726\times$) and violating it for all $k \ge 25$, while the post-bridge shadow $y^{2^k+1}$ escapes as $\Theta(\rho^{2k})$—matching the necessity established by the bounded-orbit theorem.

### 2. Planar Counterexample to Momentum Accelerated DRS (Conjecture 5.7)

![Planar counterexample to Conjecture 5.7](figures/conjecture_5_7_planar.png)

* For $\gamma = L = 1$, $\lambda = 1/64$, $u^1 = w^1 = (1,0)$, and
  $$f(z) = \frac{(\max\{3z_1+4z_2, 0\})^2 / 15 + (\min\{3z_1+4z_2, 0\})^2}{50}, \qquad g(z) = \frac{63}{2}z_2^2 \text{ (or } \iota_{\{z_2=0\}}\text{)},$$
  the asymmetric Hessian curvature across $3z_1 + 4z_2 = 0$ amplifies Nesterov momentum oscillations. The ratio $R_g(k) = F(y^k) / [2/((k^2+7k-8)\lambda + 8)]$ crosses $1$ at $k = 1371$ and reaches **$2.00313181\times$** (finite quadratic $g$) and **$2.19213505\times$** (line indicator $g$) at $N = 1600$.

### 3. Complete Proof Atlas for Conjecture 5.1 and Section 5 Resolution Summary

![Conjecture 5.1 complete proof atlas and Section 5 summary](figures/section5_resolution_atlas.png)

* **(a)** Exact decomposition of the full Conjecture 5.1 parameter rectangle $(0, (1+\sqrt{5})/2] \times (0, 2\sqrt{2}-1]$ into certified regimes: short total relaxation ($h = (N-1)\lambda \le 3/5$), five physical-time tensor-Bernstein slices ($\lambda \le 1/8$), and the moderate-to-large relaxation regime ($\lambda \in [1/8, 1/4] \cup [1/4, (1+\sqrt{5})/2]$ covering $N=2$ via golden-field isolation, $3 \le N \le 22$ via 127 cubic Bernstein cells, and $N \ge 23$ via $2\times 210$ transient and half-line certificates).
* **(b)** Quantitative comparison across all three conjectures, spanning exact sharpness ($1.00\times$) for Conjecture 5.1 to $>1.16\times 10^9\times$ violations of Conjecture 5.6 at $\gamma L = 1/100$.

---

## Main Mathematical Results

1. **Complete Proof of Conjecture 5.1 (`paper/constant-*.tex`, Theorem `th:complete`)**  
   For every pair $(f,g)$ satisfying Assumption 5 in arbitrary finite dimension, every $N \ge 1$, every $0 < \lambda \le (1+\sqrt{5})/2$, and every $0 < \gamma L \le 2\sqrt{2}-1$, Algorithm 2 satisfies the sharp bound
   $$f(y^N) + g(y^N) - \min(f+g) \le \frac{\|w^1 - w^\star\|^2}{4\gamma[1 + (N-1)\lambda]}.$$
   All inequalities are certified in exact rational and $\mathbb{Q}(\sqrt{5})$ arithmetic via fraction-free Bareiss Schur-complement pivots and tensor Bernstein decompositions.

2. **Universal Failure of Conjecture 5.6 for Every $C = \gamma L > 0$ (`paper/universal.tex`, Theorem `th:universal`)**  
   No smaller positive threshold on $\gamma L$ rescues Conjecture 5.6. A single parametric 8-query block in $\mathbb{Q}(\sqrt{2})$ (certified in `lean/Universal.lean`) produces, for **every** $C > 0$, a fixed finite-dimensional everywhere-finite convex pair with exact minimal Lipschitz constant $L$ whose dyadic objective gaps $F(y^{2^k}) - \min F$ tend to $+\infty$. In addition, explicit finite-horizon direct constructions verify violations at $C \in \{1/2, 1/4, 1/10, 1/100\}$ exceeding the bound by $2.35\times 10^8\times$ to $1.16\times 10^9\times$.

3. **Exact First Failing Dyadic Horizon $N = 128$ (`paper/horizons.tex`, Theorem `th:first`)**  
   Combining the certified upper bounds through $N = 64$ (re-verified under `prior/`) with explicit unit-radius counterexamples at $N = 128$ ($d = 10$ at $\gamma L = 457/250$, ratio $1.005906\times$; $d = 36$ at $\gamma L = 9/5$, ratio $1.107571\times$, audited in `lean/Horizon128.lean`) establishes $N = 128$ as the exact critical dyadic horizon.

4. **Fixed Low-Dimensional Instability and Escape Necessity (`paper/fixed-twelve.tex`, `paper/colored-ring.tex`, `paper/bounded-orbit.tex`)**  
   - **Fixed $d = 12$ pair** ($\gamma L = 457/250$): 128 planes plus one axial quadratic hinge produce a periodic nonoptimal shadow $y^{128m} \equiv y_e$ failing Conjecture 5.6 for every $N = 2^k \ge 2^{25}$, while $F(y^{2^k+1}) \to +\infty$ (audited in `lean/FixedTwelve.lean` and `lean/TwelveSupports.lean`).
   - **Fixed $d = 230$ (and $d = 363, 1028$) pairs**: single everywhere-finite convex pairs whose dyadic shadows themselves diverge ($F(y^{2^k}) \to +\infty$).
   - **Bounded-orbit criterion**: any trajectory whose pre-bridge and post-bridge states remain bounded along a subsequence satisfies $F(y^{2^k}) - \min F = o(\rho^{-k})$, explaining why unbounded escape after long bridges is structurally necessary for any fixed-function failure.

5. **Two-Dimensional Disproof of Conjecture 5.7 (`paper/momentum-counterexample.tex`, Theorem `th:momentum-no`)**  
   A closed-form planar piecewise-quadratic pair disproves Conjecture 5.7 for Algorithm 3 at $N = 1600$ ($\gamma = L = 1$, $\lambda = 1/64$), verified by exact integer recurrence, outward-rounded dyadic interval arithmetic, and Lean 4 kernel reduction (`lean/Momentum.lean`).

---

## Reproducible Verification

### 1. Complete Python Standard-Library Verification (Zero External Dependencies)

Runs all certificate checks across all 46 JSON files, SHA-256 integrity verification, exact $\mathbb{Q}(\sqrt{2})$ / $\mathbb{Q}(\sqrt{5})$ arithmetic, Bareiss Schur pivots, and tensor Bernstein proofs:

```bash
python3 -B -S verify.py
```

Additional standalone cross-checks (independent implementations and arbitrary positive parameter testing):

```bash
python3 -B -S independent_family.py
python3 -B -S independent_twelve.py
python3 -B -S construction.py 1/100000000
```

### 2. Lean 4.14.0 Kernel Audit (`Std`-only, Zero Custom Axioms)

Every Lean file under [`lean/`](lean/) uses only the Lean 4.14.0 standard library (`Std`), with zero `sorry`, zero `admit`, zero custom axioms, and zero `native_decide`:

```bash
# Run the complete cross-format literal check + all 5 Lean 4.14.0 kernel files (23 axiom-free declarations)
python3 -B -S lean/audit.py --lean lean

# Or invoke individual files directly:
lean --trust=0 lean/Universal.lean
lean --trust=0 lean/Horizon128.lean
lean --trust=0 lean/FixedTwelve.lean
lean --trust=0 -s 131072 lean/TwelveSupports.lean
lean --trust=0 -s 262144 lean/Momentum.lean
```

### 3. Regenerating Figures and Compiling the Manuscript

```bash
# Regenerate all three publication figures (PNG + vector PDF)
uv run --with matplotlib --with numpy python3 scripts/generate_figures.py

# Compile manuscript PDF
tectonic -X compile paper/extensions.tex
```

---

## Trust Boundary

All finite algebraic checks (interpolation support inequalities, proximal inclusions, exact rational/quadratic-field trajectories, fraction-free Bareiss Schur pivots, and tensor Bernstein positivity certificates) are verified mechanically by both standard-library Python code (`verify.py`) and independent Lean 4.14.0 kernel checks (`lean/*.lean`). The Moreau-envelope convex interpolation lemma, local finiteness of countable suprema, continuous smoothness bounds, and infinite-horizon telescoping arguments are proved in full mathematical detail in [`paper/extensions.pdf`](paper/extensions.pdf).

---

## Repository Structure

```text
.
├── paper/                      # LaTeX manuscript (extensions.tex, section files, compiled extensions.pdf)
├── certificates/               # 46 exact rational / algebraic JSON certificates & SHA-256 manifest
├── lean/                       # 5 Std-only Lean 4.14.0 kernel-verified audit files (0 custom axioms)
├── prior/                      # Prior N <= 64 upper certificates and replay verifiers from companion repo
├── figures/                    # Publication-grade figures (300 DPI PNG + vector PDF)
├── scripts/generate_figures.py # Exact figure generation script
├── verify.py                   # Master standard-library verification harness
├── independent_family.py       # Independent replay of parametric universal counterexample
├── independent_twelve.py       # Independent replay of fixed 12D periodic-shadow counterexample
├── construction.py             # Arbitrary positive parameter C = gamma*L witness generator
├── verification.txt            # Recorded verification output log
├── literature.md               # Literature cross-check notes
├── CITATION.cff                # Citation metadata
├── .zenodo.json                # Zenodo archival metadata
└── LICENSE                     # MIT License
```

---

## Citation

If you use these results, proofs, or verification artifacts, please cite:

```bibtex
@software{wang2026drslastshadow,
  author       = {Wang, Yifan},
  title        = {Sharp Bounds and Counterexamples for the Last Douglas--Rachford Shadow},
  year         = {2026},
  month        = nov,
  version      = {v1.0.0},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24632906},
  url          = {https://doi.org/10.5281/zenodo.24632906}
}
```

See [`CITATION.cff`](CITATION.cff) for structured citation metadata.

---

## Acknowledgments

AI tools were used to assist with exploration and verification.
