# Finite-Horizon Invariance Loss in Cyclic Combinatorial Designs over Binary Finite Fields

Verification code for the paper by **Joonas Pääkkönen** (Dalarna University).

## Overview

Cyclic constructions over GF(2^k) give a family of M = 2^k − 1 designs (for example, Lambers–Pendavingh–Spieksma (LPS) knockout tournament schedules) that is perfectly balanced over the full cycle. The paper quantifies how much of that invariance is lost when only r < M designs are used, establishing Theorems 1–5, Proposition 1, and Corollary 1.

### Theorem 1: sharp finite-horizon bounds for arbitrary subsets

For any subset S of r distinct LPS tournaments, with w and S(r) as defined in the paper,

$$\frac{2^{k-1}-1}{rM} \le \frac{(2^w-1)(2^{k-w}-1)}{rM} \le \frac{S(r)}{rM} \le \mathrm{TV}(p_S, q) \le 1 - \frac{r}{M}.$$

Both outer bounds are attained: the minimum over r-subsets is exactly S(r)/(rM), and the maximum 1 − r/M is attained uniquely by a union of degree fibers. Equality in the chain is characterised by the cyclic run structure, and there is a dimension-free floor

$$\mathrm{TV}(p_S, q) \ge \frac{1}{3r}.$$

### Theorem 2: Fourier / Gauss-sum upper bound for contiguous orbit fragments

For r consecutive elements of the multiplicative orbit (k ≥ 4, 2 ≤ r ≤ M − 2, r′ = min(r, M − r)), discrete Fourier inversion and Gauss-sum duality give

$$D_{\max}(k, r) \le \frac{k \cdot 2^{k/2}}{4r}\left(\frac{2}{\pi}\ln(2r') + \frac{2}{3}\right),$$

an interior upper bound that improves exponentially on 1 − r/M starting from k = 13.

### Theorem 3: Parseval bounds and minimax impossibility for arbitrary subsets

Applying Parseval's identity on ℤ/Mℤ to the same Gauss-sum duality requires no contiguity at all—the non-DC energy of any r-element subset indicator depends only on |Z| = r. For **every** r-element subset $Z \subseteq F^\times$ (1 ≤ r < M), with multiplicative shifts $\delta Z = \{\delta z : z \in Z\}$:

- **Upper bound on $D_{\min}(Z)$ and $\overline{D}(Z)$ (k ≥ 4):**

$$D_{\min}(Z) \le \overline{D}(Z) \le \frac{k \cdot 2^{k/2}}{4M}\sqrt{\frac{M - r}{r}} < \frac{k}{4\sqrt{r}},$$

giving $r\,D_{\min}(Z) \le r\,\overline{D}(Z) \le \frac{k}{8}\,2^{k/2}$ (even for the worst-case subset $Z = S^{**}$ whose discrepancy at $\delta = 1$ is $1 - r/M$).

- **Exact top-fiber variance and universal minimax impossibility bound on $D_{\max}(Z)$:** the top degree fiber j = k − 1 has constant Fourier spectrum $|\hat{g}_{k-1}(m)| = 2^{k/2 - 1}$ for all 1 ≤ m < M, giving the subset-independent exact variance

$$\frac{1}{M}\sum_{\delta \in F^\times} \bigl(C_{k-1,\delta Z} - r\,q(k-1)\bigr)^2 = \frac{M+1}{4M^2}\,r(M - r)$$

and the universal minimax impossibility bound

$$\min_{\substack{Z \subseteq F^\times \\ |Z| = r}} \max_{\delta \in F^\times} \mathrm{TV}(p_{\delta Z}, q) \ge \frac{2^{k/2}}{2M}\sqrt{\frac{M - r}{r}}.$$

No selection of r distinct LPS tournaments (in any order, contiguous or not) can keep every player pair below this floor. Taking $Z = \{\alpha^s : 0 \le s < r\}$ recovers the contiguous-orbit bounds for $D_{\min}(k, r)$, $\overline{D}(k, r)$, and $D_{\max}(k, r)$.

### Theorem 4: unconditional $L^2$–$L^\infty$ lower bound on average discrepancy $\overline{D}(k, r)$

Combining the exact top-fiber variance of Theorem 3(b) with the single-fiber Dirichlet-kernel $L^\infty$ bound from Theorem 2 gives, for all k ≥ 2, all 1 ≤ r < M (r′ = min(r, M − r)), every primitive element $\alpha \in F^\times$, and every fixed polynomial basis of GF(2^k) over $\mathbb{F}_2$,

$$\overline{D}(k, r) \ge \frac{2^{k/2}(M - r)}{2M^2\left(\frac{2}{\pi}\ln(2r') + \frac{2}{3}\right)}.$$

### Corollary 1: two-sided near-square-root brackets on both $D_{\max}$ and $\overline{D}$

Combining Theorems 2–4 brackets **both** the peak scaled worst-case discrepancy and the peak scaled average discrepancy unconditionally from both sides for all k ≥ 4:

$$\frac{1}{4}\,2^{k/2}\sqrt{1 - M^{-2}} \le \max_{1 \le r < M} r \min_{|Z|=r} D_{\max}(Z) \le \max_{1 \le r < M} r\,D_{\max}(k, r) \le O\!\left(k^2\,2^{k/2}\right),$$

and, setting $r_* = \lfloor M/2 \rfloor$,

$$\frac{2^{k/2}(1 - M^{-2})}{8\left(\frac{2\ln 2}{\pi}k + \frac{2}{3}\right)} \le r_*\,\overline{D}(k, r_*) \le \max_{1 \le r < M} r\,\overline{D}(k, r) \le \frac{k}{8}\,2^{k/2}.$$

### Theorem 5 & Proposition 1: $D_{\min}(k, r)$ sharpness and single-fiber obstruction

- **Theorem 5 (Universal equality on short and near-full horizons):** For any primitive polynomial $f(x) \in \mathbb{F}_2[x]$ of degree k ≥ 2 with $\alpha = x$ in the polynomial basis $\{1, x, \ldots, x^{k-1}\}$, exact equality $D_{\min}(k, r) = S(r)/(rM)$ holds for every horizon with $1 \le r \le k$ or $M - k \le r < M$. This hypothesis on $\alpha = x$ is sharp: for $k = 6$, $f(x) = x^6 + x + 1$, and $\alpha = x^{17}$ (or $x^{46}$), $D_{\min}(6, 6) = 1/7 > 5/42 = S(6)/(6 \cdot 63)$.
- **Proposition 1 (Single-fiber discrete IVT obstruction):** For every k ≥ 2, every 1 ≤ r < M, every primitive $\alpha \in F^\times$, and every individual degree fiber $j \in \{0, \ldots, k-1\}$, there exists $\delta \in F^\times$ such that $C_{j, \delta, r} = C_j^*$ (equivalently $|C_{j, \delta, r} - r q(j)| < 1/2$). Consequently, no single-fiber moment or Paley–Zygmund argument can push $D_{\min}(k, r)$ above $S(r)/(rM)$.

## Requirements

Python 3 only. The script imports just `math`, `cmath`, `random`, and `fractions` from the standard library, so nothing needs installing.

## Usage

    python3 verify_bounds.py

All arithmetic is exact (`fractions.Fraction`) except where Gauss sums or floating-point Parseval checks need complex/real values. The script prints one `[PASS]` line per check group and ends with `ALL VERIFICATION CHECKS PASSED.`

## Verification checks

1. **Theorem 1(a):** exhaustive check over all r-element subsets that min TV(p_S, q) = S(r)/(rM) and max TV(p_S, q) = 1 − r/M, including uniqueness of the maximizing fiber union, for k = 2–6 and every 1 ≤ r < 2^k − 1.
2. **Theorem 1(b)–(c):** the full lower-bound chain, its equality cases (c = 1 and w ∈ {1, k − 1}), and the ceiling S(r)/M < k/4 for k = 2–12.
3. **Theorem 1, Step 2:** the cyclic run-merging identity S(W) − S(W′) = (2^{m1} − 1)(2^{l2} − 1)(2^{l1}·val(D) − R(D)) across 466 words (k = 4–10).
4. **Theorems 2 & 3 (contiguous) and Corollary 1:** the Gauss-sum duality identity for degree fibers and |ĝ_j(m)| ≤ B_j = min(2^j, 2^{k/2} − 2^{j−k/2}) for k = 2–6; the identity (1/2) Σ B_j ≤ (k/4)·2^{k/2} for k = 4–30; exact and closed-form Fourier upper bounds against exhaustive contiguous D_max(k, r) for k = 4, 6, 8; exact top-fiber spectrum |ĝ_{k-1}(m)| = 2^{k/2 − 1} (k = 2–6) and exact variance ((M + 1)/(4M^2))·r(M − r) for k = 4, 6, 8 (all r); and Parseval upper bounds on D_min and D̄ and lower bound on D_max for k = 4, 6, 8 (all r).
5. **Theorem 3 (arbitrary non-contiguous subsets Z):** exact top-fiber variance, Parseval upper bound on D_min(Z) ≤ D̄(Z), and universal minimax lower bound on D_max(Z) across 216 non-contiguous subsets for k = 4, 6, 8 (worst-case S** attaining 1 − r/M at δ = 1, strided subsets, and seeded random subsets), plus the k = 19 midpoint minimax ratio (> 360×), k = 6, r = 10 minimax floor (0.1462), and k = 23, r = 10 minimax floor (0.1581).
6. **Worked examples and tables:** the periodic horizon r = M/3 (S(M/3) = (k/6)·M for even k = 2–16), Table 1 (k = 4), the strict-separation counts for k = 6 and k = 8 (156/254), the k = 6, r = 10 and k = 23, r = 10 examples, and Table 2 (primitivity of all seven defining polynomials for k = 6–19 and exact midpoints for k = 6, 8, 10, 13).
7. **Theorem 4 & Corollary 1 ($L^2$–$L^\infty$ lower bound on $\overline{D}$):** exact top-fiber $\|X_{k-1}\|_\infty$ upper bound and $\overline{D}(k, r)$ lower bound across k = 2–13 (544 (k, r) pairs, including all 1 ≤ r < M for k = 2–8), plus the two-sided midpoint $\overline{D}$ bracket for k = 4–13.
8. **Theorem 5 (short & near-full horizon equality):** $D_{\min}(k, r) = S(r)/(rM)$ for all $1 \le r \le k$ and $M - k \le r < M$ across all 35 primitive polynomials of degree k = 2–7 (414 checks), plus sharpness at k = 6, $f(x) = x^6 + x + 1$, $\alpha = x^{17}$ and $x^{46}$ ($D_{\min}(6, 6) = 1/7 > 5/42$).
9. **Proposition 1 (single-fiber discrete IVT obstruction):** $C_{j, \delta, r} = C_j^*$ attained for every individual fiber j and every $1 \le r < M$ across k = 2–7 (1,482 fiber-horizon pairs).

## Citation

    @misc{paakkonen2027finitehorizon,
      author = {P{\"a}{\"a}kk{\"o}nen, Joonas},
      title  = {Finite-Horizon Invariance Loss in Cyclic Combinatorial Designs over Binary Finite Fields},
      year   = {2027},
      note   = {arXiv preprint, January 2027}
    }

Companion paper:

    @misc{paakkonen2026sqrt,
      author = {P{\"a}{\"a}kk{\"o}nen, Joonas},
      title  = {An Empirical Square-Root Law for the Degree Discrepancy of Binary {$m$}-Sequences},
      year   = {2026},
      eprint = {2611.15635},
      archivePrefix = {arXiv}
    }

## License

MIT. See [LICENSE](LICENSE).
