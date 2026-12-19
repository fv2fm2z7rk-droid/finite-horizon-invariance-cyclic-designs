# Finite-Horizon Invariance Loss in Cyclic Discrete Designs over Binary Finite Fields

Verification code for the paper by **Joonas Pääkkönen** (Dalarna University).

## Overview

Cyclic constructions over GF(2^k) give a family of M = 2^k − 1 designs (for example, linear-polynomial-shift (LPS) knockout tournament schedules) that is perfectly balanced over the full cycle. The paper quantifies how much of that invariance is lost when only r < M designs are used, establishing Theorems 1–3 and Corollary 1.

### Theorem 1: sharp finite-horizon bounds for arbitrary subsets

For any subset S of r distinct LPS tournaments, with w and S(r) as defined in the paper,

$$\frac{2^{k-1}-1}{rM} \le \frac{(2^w-1)(2^{k-w}-1)}{rM} \le \frac{S(r)}{rM} \le \mathrm{TV}(p_S, q) \le 1 - \frac{r}{M}.$$

Both outer bounds are attained: the minimum over r-subsets is exactly S(r)/(rM), and the maximum 1 − r/M is attained uniquely by a union of degree fibers. Equality in the chain is characterised by the cyclic run structure, and there is a dimension-free floor

$$\mathrm{TV}(p_S, q) \ge \frac{1}{3r}.$$

### Theorem 2: Fourier / Gauss-sum upper bound for contiguous orbit fragments

For r consecutive elements of the multiplicative orbit (k ≥ 4, 2 ≤ r ≤ M − 2, r′ = min(r, M − r)), discrete Fourier inversion and Gauss-sum duality give

$$D_{\max}(k, r) \le \frac{k \cdot 2^{k/2}}{4r}\left(\frac{2}{\pi}\ln(2r') + \frac{2}{3}\right),$$

an interior upper bound that improves exponentially on 1 − r/M starting from k = 13.

### Theorem 3: Parseval bounds for minimum, orbit-averaged, and worst-case discrepancies

Applying Parseval's identity on ℤ/Mℤ to the same Gauss-sum duality yields logarithm-free bounds valid for all 1 ≤ r < M:

- **Upper bound on $D_{\min}$ and $\overline{D}$ (k ≥ 4):**

$$D_{\min}(k, r) \le \overline{D}(k, r) \le \frac{k \cdot 2^{k/2}}{4M}\sqrt{\frac{M - r}{r}} < \frac{k}{4\sqrt{r}},$$

giving $\max_r r\,D_{\min}(k, r) \le \max_r r\,\overline{D}(k, r) \le \frac{k}{8}\,2^{k/2}$.

- **Exact top-fiber variance and universal lower bound on $D_{\max}$:** the top degree fiber j = k − 1 has constant Fourier spectrum $|\hat{g}_{k-1}(m)| = 2^{k/2 - 1}$ for all 1 ≤ m < M, giving the exact variance

$$\frac{1}{M}\sum_{\delta \in F^\times} \bigl(C_{k-1,\delta,r} - r\,q(k-1)\bigr)^2 = \frac{M+1}{4M^2}\,r(M - r)$$

and the universal lower bound

$$D_{\max}(k, r) \ge \frac{2^{k/2}}{2M}\sqrt{\frac{M - r}{r}}.$$

### Corollary 1: two-sided near-square-root bracket

Combining Theorems 2 and 3 brackets the peak scaled worst-case discrepancy unconditionally from both sides for all k ≥ 4:

$$\frac{1}{4}\,2^{k/2}\sqrt{1 - M^{-2}} \le \max_{1 \le r < M} r\,D_{\max}(k, r) \le O\!\left(k^2\,2^{k/2}\right),$$

alongside $\max_{1 \le r < M} r\,D_{\min}(k, r) \le \max_{1 \le r < M} r\,\overline{D}(k, r) \le \frac{k}{8}\,2^{k/2}$.

## Requirements

Python 3 only. The script imports just `math`, `cmath` and `fractions` from the standard library, so nothing needs installing.

## Usage

    python3 verify_bounds.py

All arithmetic is exact (`fractions.Fraction`) except where Gauss sums need complex values. The script prints one `[PASS]` line per check group and ends with `ALL VERIFICATION CHECKS PASSED.`

## Verification checks

1. **Theorem 1(a):** exhaustive check over all r-element subsets that min TV(p_S, q) = S(r)/(rM) and max TV(p_S, q) = 1 − r/M, including uniqueness of the maximizing fiber union, for k = 2–6 and every 1 ≤ r < 2^k − 1.
2. **Theorem 1(b)–(c):** the full lower-bound chain, its equality cases (c = 1 and w ∈ {1, k − 1}), and the ceiling S(r)/M < k/4 for k = 2–12.
3. **Theorem 1, Step 2:** the cyclic run-merging identity S(W) − S(W′) = (2^{m1} − 1)(2^{l2} − 1)(2^{l1}·val(D) − R(D)) across 466 words (k = 4–10).
4. **Theorems 2 & 3 and Corollary 1:** the Gauss-sum duality identity for degree fibers and |ĝ_j(m)| ≤ B_j = min(2^j, 2^{k/2} − 2^{j−k/2}) for k = 2–6; the identity (1/2) Σ B_j ≤ (k/4)·2^{k/2} for k = 4–30; exact and closed-form Fourier upper bounds against exhaustive contiguous D_max(k, r) for k = 4, 6, 8; exact top-fiber spectrum |ĝ_{k-1}(m)| = 2^{k/2 − 1} (k = 2–6) and exact variance ((M + 1)/(4M^2))·r(M − r) for k = 4, 6, 8 (all r); and Parseval upper bounds on D_min and D̄ and lower bound on D_max for k = 4, 6, 8 (all r).
5. **Worked examples and tables:** the periodic horizon r = M/3 (S(M/3) = (k/6)·M for even k = 2–16), Table 1 (k = 4), the strict-separation counts for k = 6 and k = 8 (156/254), the k = 6, r = 10 and k = 23, r = 10 examples, and Table 2 (primitivity of all seven defining polynomials for k = 6–19 and exact midpoints for k = 6, 8, 10, 13).

## Citation

    @misc{paakkonen2027finitehorizon,
      author = {P{\"a}{\"a}kk{\"o}nen, Joonas},
      title  = {Finite-Horizon Invariance Loss in Cyclic Discrete Designs over Binary Finite Fields},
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
