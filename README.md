# Discrepancy of Complete Flags for Subsets and Cyclic Arcs in $\mathrm{GF}(q^k)^\times$: Projective Collapse, Zero-Discrepancy Horizons, and Hamilton Apportionment

Verification code and data for the paper by **Joonas Pääkkönen**, Department of Data and Information Management, School of Information and Engineering, Dalarna University, Borlänge, Sweden ([ORCID: 0000-0002-0407-597X](https://orcid.org/0000-0002-0407-597X)).

Archived on Zenodo: [10.5281/zenodo.25616351](https://doi.org/10.5281/zenodo.25616351) (concept DOI, all versions).

This unified manuscript supersedes the earlier binary preprint on complete flags in $\mathrm{GF}(2^k)^\times$, [10.5281/zenodo.25580053](https://doi.org/10.5281/zenodo.25580053). It builds on the empirical note [arXiv:2611.15635](https://arxiv.org/abs/2611.15635).

## Overview

The paper studies the total-variation discrepancy of complete $\mathbb{F}_q$-flags on $\mathrm{GF}(q^k)^\times$ for arbitrary $r$-element subsets and contiguous cyclic arcs, for every prime power $q \ge 2$. Its main results are projective collapse (strict period $N = (q^k-1)/(q-1)$ and $q-2$ exact zero-discrepancy horizons), Hamilton apportionment for the exact subset minimum, a closed form for the exact subset maximum, projective Gauss-sum and Singer-spectrum bounds, Parseval and minimax bounds via projective collision energy, short- and near-$N$-horizon equality, and a projective Lovett–Meka minimax upper bound.

## Files

| File | Purpose |
| --- | --- |
| `verify_gf_qk.py` | Main multi-$q$ verification suite. Checks all $19$ pairs $(q,k)$ with $q \in \{2,3,4,5,7\}$, $k \in \{2,3,4,5\}$ and $q^k \le 3125$, including genuine $\mathrm{GF}(4)$ arithmetic. Verifies Theorems 1–5, Lemma 4(iii) (binary refinement for $k = 4,\ldots,25$), Proposition 2, Tables 2 and 3, and reproduces Figure 2 (`gfqk_discrepancy_curves.pdf`). Requires Python 3 with `numpy` and `matplotlib`. |
| `verify_bounds.py` | Binary specialization $q = 2$, including large $k$ up to $k = 19$. Verifies the binary cases of Theorems 1–5, Proposition 1 (binary Hamming-weight bound and cyclic run-merging), Proposition 2, Table 4 (midpoint comparison), Figure 1 and the numerical examples of Sections 7.2 and 8, and checks seeded random complete flags and primitive generators. Python 3 standard library only. |
| `plot_tv_bounds.py` | Reproduces Figure 3 (`tv_bounds_vs_r.pdf`: exact bounds for $\mathrm{GF}(2^8)^\times$ and $\mathrm{GF}(2^{19})^\times$) and exports `k19_exact_horizons.csv`. Requires `numpy` and `matplotlib`. |
| `k19_exact_horizons.csv` | The $73$ exact sliding-window horizons at $k = 19$ plotted in Figure 3(b), with the exact discrepancy values and analytic bounds. |

Theorem 6 is an asymptotic existence result and lies outside the scope of these finite-horizon verification scripts.

## Running

```bash
python3 verify_gf_qk.py
python3 verify_bounds.py
python3 plot_tv_bounds.py
```

`verify_gf_qk.py` and `verify_bounds.py` exit with status 0 and report zero violations when every check passes. `plot_tv_bounds.py --check` additionally checks the $k = 19$ midpoint row of Table 4.

## Citation

```bibtex
@misc{paakkonen2026gfqkflags,
  author = {P{\"a}{\"a}kk{\"o}nen, Joonas},
  title  = {Discrepancy of Complete Flags for Subsets and Cyclic Arcs in {$\mathrm{GF}(q^k)^\times$}: Projective Collapse, Zero-Discrepancy Horizons, and Hamilton Apportionment},
  year   = {2026},
  doi    = {10.5281/zenodo.25616351},
  url    = {https://doi.org/10.5281/zenodo.25616351}
}
```

Companion empirical note:

```bibtex
@misc{paakkonen2026sqrt,
  author = {P{\"a}{\"a}kk{\"o}nen, Joonas},
  title  = {An Empirical Square-Root Law for the Degree Discrepancy of Binary {$m$}-Sequences},
  year   = {2026},
  eprint = {2611.15635},
  archivePrefix = {arXiv}
}
```

## License

MIT. See [LICENSE](LICENSE).
