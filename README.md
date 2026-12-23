# Discrepancy of Complete Flags for Subsets and Cyclic Arcs in $`\mathrm{GF}(2^k)^\times`$

Verification code for the paper by **Joonas Pääkkönen** (Dalarna University; [ORCID: 0000-0002-0407-597X](https://orcid.org/0000-0002-0407-597X)).

Preprint on Zenodo (Version v5, published 23 December 2026): [10.5281/zenodo.25583027](https://doi.org/10.5281/zenodo.25583027) · all versions: [10.5281/zenodo.25580053](https://doi.org/10.5281/zenodo.25580053)

## Overview

Let $`F=\mathrm{GF}(2^k)`$ and write $`F^\times`$ for the multiplicative group of order $`M=2^k-1`$. A complete $`\mathbb{F}_2`$-flag is a chain of $`\mathbb{F}_2`$-subspaces $`\{0\}\subset V_1\subset\cdots\subset V_k=F`$ with $`\dim V_j=j`$. The associated strata $`F_j=V_{j+1}\setminus V_j`$ ($`j=0,\ldots,k-1`$) partition $`F^\times`$, with $`|F_j|=2^j`$. The polynomial-basis flag $`V_j=\mathrm{span}\{1,x,\ldots,x^{j-1}\}`$ recovers the classical degree fibers of binary $`m`$-sequences.

The paper studies the total-variation discrepancy between the empirical stratum occupancy of an $`r`$-element set $`Z\subseteq F^\times`$ and the Haar weights $`q(j)=2^j/M`$, both for arbitrary subsets and for cyclic arcs (contiguous multiplicative orbit fragments $`\{\alpha^s:0\le s<r\}`$). Over the full group the occupancy is exact; for $`r<M`$ the discrepancy is quantified by Theorems 1–6, Proposition 1, and Corollary 1.

### Theorem 1: sharp finite-horizon bounds for arbitrary subsets

For any subset $`S\subseteq F^\times`$ of $`r`$ distinct points, with $`w`$ and $`S(r)`$ as defined in the paper,

$$\frac{2^{k-1}-1}{rM} \le \frac{(2^w-1)(2^{k-w}-1)}{rM} \le \frac{S(r)}{rM} \le \mathrm{TV}(p_S, q) \le 1 - \frac{r}{M}.$$

Both $`S(r)/(rM)`$ and $`1-r/M`$ are attained: the minimum over $`r`$-subsets is exactly $`S(r)/(rM)`$, and the maximum $`1-r/M`$ is attained uniquely by a union of flag strata $`F_j=V_{j+1}\setminus V_j`$. Equality in the chain is characterised by the cyclic run structure, and there is a dimension-free floor

$$\mathrm{TV}(p_S, q) \ge \frac{1}{3r}.$$

### Theorem 2: Fourier / Gauss-sum upper bound for cyclic arcs

For $`r`$ consecutive elements of the multiplicative orbit (a cyclic arc; $`k\ge 4`$, $`2\le r\le M-2`$, $`r'=\min(r,M-r)`$), discrete Fourier inversion and Gauss-sum duality give

$$D_{\max}(k, r) \le \frac{k \cdot 2^{k/2}}{4r}\left(\frac{2}{\pi}\ln(2r') + \frac{2}{3}\right),$$

an interior upper bound that improves exponentially on $`1-r/M`$ starting from $`k=13`$.

### Theorem 3: Parseval bounds and minimax impossibility for arbitrary subsets

Applying Parseval's identity on $`\mathbb{Z}/M\mathbb{Z}`$ to the same Gauss-sum duality requires no contiguity at all—the non-DC energy of any $`r`$-element subset indicator depends only on $`|Z|=r`$. For **every** $`r`$-element subset $`Z\subseteq F^\times`$ ($`1\le r<M`$), with multiplicative shifts $`\delta Z=\{\delta z:z\in Z\}`$:

- **Upper bound on $`D_{\min}(Z)`$ and $`\overline{D}(Z)`$ ($`k\ge 4`$):**

$$D_{\min}(Z) \le \overline{D}(Z) \le \frac{k \cdot 2^{k/2}}{4M}\sqrt{\frac{M - r}{r}} < \frac{k}{4\sqrt{r}},$$

giving $`r\,D_{\min}(Z)\le r\,\overline{D}(Z)\le\frac{k}{8}\,2^{k/2}`$ (even for the worst-case subset $`Z=S^{**}`$ whose discrepancy at $`\delta=1`$ is $`1-r/M`$).

- **Exact top-stratum variance and universal minimax impossibility bound on $`D_{\max}(Z)`$:** the top flag stratum $`F_{k-1}`$ (a translate of the complement of a cyclic Singer difference set in $`\mathrm{PG}(k-1,2)`$) has constant Fourier spectrum $`|\hat{g}_{k-1}(m)|=2^{k/2-1}`$ for all $`1\le m<M`$, giving the subset-independent exact variance

$$\frac{1}{M}\sum_{\delta \in F^\times} \bigl(C_{k-1,\delta Z} - r\,q(k-1)\bigr)^2 = \frac{M+1}{4M^2}\,r(M - r)$$

and the universal minimax impossibility bound

$$\min_{\substack{Z \subseteq F^\times \\ |Z| = r}} \max_{\delta \in F^\times} \mathrm{TV}(p_{\delta Z}, q) \ge \frac{2^{k/2}}{2M}\sqrt{\frac{M - r}{r}}.$$

No selection of $`r`$ distinct points of $`F^\times`$ (in any order, contiguous or not) can keep every multiplicative shift below this floor. Taking $`Z=\{\alpha^s:0\le s<r\}`$ recovers the cyclic-arc bounds for $`D_{\min}(k,r)`$, $`\overline{D}(k,r)`$, and $`D_{\max}(k,r)`$.

### Theorem 4: unconditional $`L^2`$–$`L^\infty`$ lower bound on average discrepancy $`\overline{D}(k, r)`$

Combining the exact top-stratum variance of Theorem 3(b) with the single-stratum Dirichlet-kernel $`L^\infty`$ bound from Theorem 2 gives, for all $`k\ge 2`$, all $`1\le r<M`$ ($`r'=\min(r,M-r)`$), every primitive element $`\alpha\in F^\times`$, and every complete $`\mathbb{F}_2`$-flag on $`\mathrm{GF}(2^k)`$,

$$\overline{D}(k, r) \ge \frac{2^{k/2}(M - r)}{2M^2\left(\frac{2}{\pi}\ln(2r') + \frac{2}{3}\right)}.$$

### Corollary 1: two-sided near-square-root brackets on both $`D_{\max}`$ and $`\overline{D}`$

Combining Theorems 2–4 brackets **both** the peak scaled worst-case discrepancy and the peak scaled average discrepancy unconditionally from both sides for all $`k\ge 4`$:

$$\frac{1}{4}\,2^{k/2}\sqrt{1 - M^{-2}} \le \max_{1 \le r < M} r \min_{|Z|=r} D_{\max}(Z) \le \max_{1 \le r < M} r\,D_{\max}(k, r) \le O\!\left(k^2\,2^{k/2}\right),$$

and, setting $`r_* = \lfloor M/2 \rfloor`$,

$$\frac{2^{k/2}(1 - M^{-2})}{8\left(\frac{2\ln 2}{\pi}k + \frac{2}{3}\right)} \le r_*\,\overline{D}(k, r_*) \le \max_{1 \le r < M} r\,\overline{D}(k, r) \le \frac{k}{8}\,2^{k/2}.$$

### Theorem 5 & Proposition 1: $`D_{\min}(k, r)`$ sharpness and single-stratum obstruction

- **Theorem 5 (Universal equality on short and near-full horizons):** For any primitive polynomial $`f(x)\in\mathbb{F}_2[x]`$ of degree $`k\ge 2`$ with $`\alpha=x`$ in the polynomial basis $`\{1,x,\ldots,x^{k-1}\}`$, exact equality $`D_{\min}(k,r)=S(r)/(rM)`$ holds for every horizon with $`1\le r\le k`$ or $`M-k\le r<M`$. This hypothesis on $`\alpha=x`$ is sharp: for $`k=6`$, $`f(x)=x^6+x+1`$, and $`\alpha=x^{17}`$ (or $`x^{46}`$), $`D_{\min}(6,6)=1/7>5/42=S(6)/(6\cdot 63)`$.
- **Proposition 1 (Single-stratum discrete IVT obstruction):** For every $`k\ge 2`$, every $`1\le r<M`$, every primitive $`\alpha\in F^\times`$, and every individual flag stratum $`F_j`$ ($`j\in\{0,\ldots,k-1\}`$), there exists $`\delta\in F^\times`$ such that $`C_{j,\delta,r}=C_j^*`$ (equivalently $`|C_{j,\delta,r}-rq(j)|<1/2`$). Consequently, no single-stratum moment or Paley–Zygmund argument can push $`D_{\min}(k,r)`$ above $`S(r)/(rM)`$.

### Theorem 6: matching minimax upper bound via partial coloring

Applying the Lovett–Meka (2015) partial-coloring theorem iteratively over the flag strata and all multiplicative shifts, for every $`k\ge 2`$, every complete $`\mathbb{F}_2`$-flag, and every horizon $`1\le r<M`$ there exists an $`r`$-element subset $`Z\subseteq F^\times`$ satisfying

$$D_{\max}(Z) = \max_{\delta\in F^\times}\mathrm{TV}(p_{\delta Z}, q) \le \frac{C\sqrt{M}}{2r}$$

for an absolute constant $`C>0`$. In particular, for every fixed $`0<\varepsilon<1/2`$ and every interior horizon $`\varepsilon M\le r\le(1-\varepsilon)M`$, $`D_{\max}(Z)=\Theta_\varepsilon(M^{-1/2})`$, matching the universal minimax lower bound of Theorem 3(b) up to a constant depending only on $`\varepsilon`$. Theorem 6 is proved via iterated partial coloring (admitting a randomized polynomial-time construction in $`M`$), so it is not covered by `verify_bounds.py`.

## Requirements

- `verify_bounds.py` uses Python 3 only (`math`, `cmath`, `random`, `decimal`, and `fractions` from the standard library), so nothing needs installing.
- `generate_fig2.py` requires Python 3.8+, NumPy, and Matplotlib.

## Usage

    python3 verify_bounds.py

All arithmetic is exact (`fractions.Fraction`) except where Gauss sums or floating-point Parseval checks need complex/real values. The script prints one `[PASS]` line per check group and ends with `ALL VERIFICATION CHECKS PASSED.`

    python3 generate_fig2.py

Reproduces Figure 2 (`tv_bounds_vs_r.pdf`) and writes `k19_exact_horizons.csv`: exact $`D_{\min}`$, $`\overline{D}`$, $`D_{\max}`$ and analytic bounds for the 73 sampled $`k=19`$ horizons of panel (b). Optional `--outdir DIR` writes the outputs to another directory; `--check` additionally verifies the Table 3 midpoint row ($`k=19`$, $`r=\lfloor M/2\rfloor=262143`$).

The committed `k19_exact_horizons.csv` is that 73-row table (header plus 73 data rows). Columns: `r`, `D_min`, `D_bar`, `D_max`, `S_r_over_rM`, `univ_floor`, `parseval_ub`, `parseval_lb`, `fourier_ub`, `subset_max`.

## Verification checks

1. **Theorem 1(a):** exhaustive check over all $`r`$-element subsets that $`\min\mathrm{TV}(p_S,q)=S(r)/(rM)`$ and $`\max\mathrm{TV}(p_S,q)=1-r/M`$, including uniqueness of the maximizing stratum union, for $`k=2`$–$`6`$ and every $`1\le r<2^k-1`$.
2. **Theorem 1(b)–(c):** the full lower-bound chain, its equality cases ($`c=1`$ and $`w\in\{1,k-1\}`$), and the ceiling $`S(r)/M<k/4`$ for $`k=2`$–$`12`$.
3. **Theorem 1, Step 2:** the cyclic run-merging identity $`S(W)-S(W')=(2^{m_1}-1)(2^{l_2}-1)(2^{l_1}\cdot\mathrm{val}(D)-R(D))`$ across 466 words ($`k=4`$–$`10`$).
4. **Theorems 2 & 3 (cyclic arcs) and Corollary 1:** the Gauss-sum duality identity for flag strata $`F_j=V_{j+1}\setminus V_j`$ (in the polynomial-basis flag, where these coincide with degree fibers) and $`|\hat{g}_j(m)|\le B_j=\min(2^j,2^{k/2}-2^{j-k/2})`$ for $`k=2`$–$`7`$; the identity $`(1/2)\sum B_j\le(k/4)\cdot 2^{k/2}`$ for $`k=4`$–$`30`$; exact and closed-form Fourier upper bounds against exhaustive contiguous $`D_{\max}(k,r)`$ for $`k=4,5,6,7,8,9`$ (all $`r`$, including odd $`k`$); exact top-stratum spectrum $`|\hat{g}_{k-1}(m)|=2^{k/2-1}`$ ($`k=2`$–$`7`$) and exact variance $`((M+1)/(4M^2))\cdot r(M-r)`$ for $`k=4`$–$`9`$ (all $`r`$); and Parseval upper bounds on $`D_{\min}`$ and $`\overline{D}`$ and lower bound on $`D_{\max}`$ for $`k=4`$–$`9`$ (all $`r`$).
5. **Theorem 3 (arbitrary non-contiguous subsets $`Z`$):** exact top-stratum variance, Parseval upper bound on $`D_{\min}(Z)\le\overline{D}(Z)`$, and universal minimax lower bound on $`D_{\max}(Z)`$ across 216 non-contiguous subsets for $`k=4,6,8`$ (worst-case $`S^{**}`$ attaining $`1-r/M`$ at $`\delta=1`$, strided subsets, and seeded random subsets), plus the $`k=19`$ midpoint minimax ratio ($`>360\times`$), $`k=6`$, $`r=10`$ minimax floor ($`0.1462`$), and $`k=23`$, $`r=10`$ minimax floor ($`0.1581`$).
6. **Worked examples and tables:** the periodic horizon $`r=M/3`$ ($`S(M/3)=(k/6)\cdot M`$ for even $`k=2`$–$`16`$), Table 2 ($`k=4`$), the strict-separation counts for $`k=6`$ and $`k=8`$ ($`156/254`$), the $`k=6`$, $`r=10`$ and $`k=23`$, $`r=10`$ examples, and Table 3 (primitivity of all seven defining polynomials for $`k=6`$–$`19`$ and exact contiguous-arc midpoints $`D_{\min}`$, $`\overline{D}`$, $`D_{\max}`$ and analytic bounds for **all seven** rows $`k=6,8,10,13,15,17,19`$, checked at true half-ulp rounding: $`5\times 10^{-6}`$ for 5-decimal entries and $`5\times 10^{-5}`$ for 4-decimal entries, matching each reported decimal to the rounded exact value).
7. **Theorem 4 & Corollary 1 ($`L^2`$–$`L^\infty`$ lower bound on $`\overline{D}`$):** exact top-stratum $`\|X_{k-1}\|_\infty`$ upper bound and $`\overline{D}(k,r)`$ lower bound across $`k=2`$–$`13`$ ($`544`$ $`(k,r)`$ pairs, including all $`1\le r<M`$ for $`k=2`$–$`8`$), plus the two-sided midpoint $`\overline{D}`$ bracket for $`k=4`$–$`13`$, and the same identities on seeded random complete $`\mathbb{F}_2`$-flags and random primitive elements for $`k=4`$–$`8`$.
8. **Theorem 5 (short & near-full horizon equality):** $`D_{\min}(k,r)=S(r)/(rM)`$ for all $`1\le r\le k`$ and $`M-k\le r<M`$ across all $`35`$ primitive polynomials of degree $`k=2`$–$`7`$ ($`414`$ checks), plus sharpness at $`k=6`$, $`f(x)=x^6+x+1`$, $`\alpha=x^{17}`$ and $`x^{46}`$ ($`D_{\min}(6,6)=1/7>5/42`$).
9. **Proposition 1 (single-stratum discrete IVT obstruction):** $`C_{j,\delta,r}=C_j^*`$ attained for every individual stratum $`F_j`$ and every $`1\le r<M`$ across $`k=2`$–$`7`$ ($`1{,}482`$ stratum-horizon pairs) in the polynomial-basis flag, and for seeded random complete $`\mathbb{F}_2`$-flags and random primitive elements $`\alpha\in F^\times`$ at $`k=4`$–$`8`$.
10. **Section 6 thresholds and attaining shifts:** $`k=4`$, $`f(x)=x^4+x+1`$, $`\alpha=x`$, $`r=5`$ attains $`\mathrm{TV}=2/15=S(5)/(5\cdot 15)`$ at $`\delta=\alpha^3`$ and $`\mathrm{TV}=2/5=D_{\max}(4,5)`$ at $`\delta=1`$; the $`k=8`$ Parseval upper bound drops below $`1-r/M`$ precisely on $`5\le r\le 250`$ (and exceeds it on $`r\in\{1,\ldots,4,251,\ldots,254\}`$), with $`D_{\max}(8,r)=1-r/M`$ at $`r=1`$ and $`r=254`$; the $`k=19`$ closed-form Theorem 2 Fourier upper bound crosses below $`1-r/M`$ precisely on $`r\in[27666,496621]`$; and $`k=13`$ is the smallest $`k\ge 4`$ for which that closed-form bound drops below $`1-r/M`$ at some $`2\le r\le M-2`$.
11. **Random complete flags and generators:** seeded random complete $`\mathbb{F}_2`$-flags (random invertible $`k\times k`$ matrices over $`\mathbb{F}_2`$) and random primitive elements $`\alpha\in F^\times`$ for Theorems 2, 3, 4 and Proposition 1 at $`k=4,5,6,7,8`$, matching the flag- and generator-generality of those statements.

## Citation

    @misc{paakkonen2027flags,
      author = {P{\"a}{\"a}kk{\"o}nen, Joonas},
      title  = {Discrepancy of Complete Flags for Subsets and Cyclic Arcs in {$\mathrm{GF}(2^k)^\times$}},
      year   = {2026},
      doi    = {10.5281/zenodo.25583027},
      url    = {https://doi.org/10.5281/zenodo.25583027},
      note   = {Zenodo preprint, Version v5, 23 December 2026; all versions: 10.5281/zenodo.25580053; arXiv version planned, January 2027}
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
