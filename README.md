# Finite-Horizon Invariance Loss in Cyclic Discrete Designs over Binary Finite Fields

Verification code for the paper by **Joonas Pääkkönen** (Dalarna University).

## Overview

Cyclic constructions over GF(2^k) give a family of M = 2^k − 1 designs (for example knockout tournament schedules) that is perfectly balanced over the full cycle. The paper quantifies how much of that invariance is lost when only r < M consecutive designs are used. It proves the sharp, attained finite-horizon degree-discrepancy bounds

    S(r) / (rM)   ≤   discrepancy   ≤   1 − r/M,

together with the full inequality chain, equality conditions in terms of cyclic run structure, and a dimension-free total-variation bound TV ≥ 1/(3r).

## Usage

Requires Python 3 (standard library only):

    python3 verify_bounds.py

## Verification checks

The script runs five checks:

1. Sharpness of the lower bound S(r)/(rM) for k = 2–6.
2. The full inequality chain and S(r)/M < k/4 for k = 2–12.
3. Run-merging over all 466 test words.
4. Table 1 and the worked examples in the paper.
5. All 10 primitive polynomials in Table 2.

## Citation

    @misc{paakkonen2027finitehorizon,
      author = {Joonas P{\"a}{\"a}kk{\"o}nen},
      title  = {Finite-Horizon Invariance Loss in Cyclic Discrete Designs over Binary Finite Fields},
      year   = {2027},
      note   = {arXiv preprint (January 2027)}
    }

Companion paper: arXiv:2611.15635.

## License

MIT, see [LICENSE](LICENSE).
