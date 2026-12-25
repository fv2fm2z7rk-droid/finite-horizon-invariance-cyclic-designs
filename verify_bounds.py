#!/usr/bin/env python3
"""
Standalone verification script (Python 3 standard library only) for:
  "Discrepancy of Complete Flags for Subsets and Cyclic Arcs in GF(q^k)^x:
   Projective Collapse, Zero-Discrepancy Horizons, and Hamilton Apportionment"
  by Joonas Pääkkönen

This script checks the binary specialization q = 2 of the unified manuscript;
all result numbers below refer to the unified manuscript (Theorems 1-6,
Lemmas 1-5, Propositions 1-2, Corollary 1, Tables 1-4, Figures 1-3).

The script numerically verifies the polynomial-basis complete F_2-flag
in GF(2^k)^*, where the strata F_j = V_{j+1} \\ V_j coincide with the
degree fibers of binary m-sequences. Cyclic arcs are contiguous
multiplicative orbit fragments.

Verifies:
  1. Theorem 1(b), (e) at q = 2: Exact two-sided sharpness over arbitrary r-element subsets
     min_{|S|=r} TV(p_S, q) = S(r)/(rM) and max_{|S|=r} TV(p_S, q) = 1 - r/M
     (including uniqueness of the maximizing fiber union S** = union_{b_j=1} F_j)
     for k = 2..6 and all 1 <= r < 2^k - 1.
  2. Proposition 1: Full binary lower-bound chain, equality characterizations
     (c = 1 and w in {1, k-1}), and rounding ceiling S(r)/M < k/4 for k = 2..12.
  3. Proposition 1 (proof): Cyclic run-merging identity
     S(W) - S(W') = (2^{m1}-1)(2^{l2}-1)(2^{l1}*val(D) - R(D)) for k = 4..10.
  4. Theorem 2 & Corollary 1:
     - Direct verification of the Gauss-sum duality identity for flag strata
       and |hat{g_j}(m)| <= B_j = min(2^j, 2^{k/2} - 2^{j-k/2}) for k = 2..7
       (polynomial-basis flag) and for seeded random complete F_2-flags at
       k = 4..8.
     - Closed-form sum identity (1/2) sum B_j <= (k/4) 2^{k/2} for k = 4..30.
     - Verification of Theorem 2's exact and closed-form Fourier upper bounds
       against exhaustive contiguous D_max(k, r) for k = 4, 5, 6, 7, 8, 9 (all r).
  5. Theorem 3 & Corollary 1 (generalized to arbitrary r-element subsets Z):
     - Exact top-fiber spectrum |hat{g_{k-1}}(m)| = 2^{k/2 - 1} (k = 2..7) and
       exact variance E[(C_{k-1, delta Z} - r q(k-1))^2] = ((M+1)/(4 M^2)) r (M-r)
       for all contiguous orbits (k = 4..9, all r) AND arbitrary non-contiguous
       subsets Z (worst-case S**, strided subsets, and seeded random subsets).
     - Parseval upper bound on D_min(Z) and D_bar(Z), and universal minimax
       lower bound on D_max(Z), verified for contiguous and non-contiguous Z,
       including odd k and random flags / primitive generators.
  6. The k = 4 example of Section 7.2 and Figure 1, Table 4 (primitivity of all 7 defining polynomials for
     k = 6..19; exact midpoint D_min, D_bar, D_max and analytic bounds for ALL
     7 rows k = 6, 8, 10, 13, 15, 17, 19, at half-ulp rounding), and Section 7.2
     examples (periodic r = M/3; k = 4, r = 5 attaining shifts; k = 6, r = 10
     with minimax floor 0.1462; k = 8 Parseval threshold 5..250 and strict count
     156/254; k = 8 D_max(8,1)=D_max(8,254)=1-r/M; k = 19 Fourier threshold
     [27666, 496621]; Fourier onset at k = 13; k = 23, r = 10 with minimax
     floor 0.1581).
  7. Theorem 4 & Corollary 1 (L^2-L^inf lower bound on D_bar(k, r)):
     - Exact top-fiber ||X_{k-1}||_inf <= 2^{k/2 - 1}((2/pi) ln(2r') + 2/3)
       and D_bar(k, r) >= 2^{k/2}(M-r) / (2 M^2 ((2/pi) ln(2r') + 2/3)) across
       k = 2..13 (all 1 <= r < M for k = 2..8, sampled r for k = 9..13), plus
       Corollary 1's two-sided midpoint D_bar bracket for k = 4..13, and the
       same identities on seeded random complete flags and primitive elements
       for k = 4..8.
  8. Theorem 5 (Universal equality on short and near-full horizons):
     - D_min(k, r) = S(r)/(rM) for all 1 <= r <= k and M-k <= r < M across ALL
       primitive polynomials of degree k = 2..7 (35 polynomials total), plus the
       sharpness check at k = 6, f(x) = x^6 + x + 1, alpha = x^{17} and x^{46}
       showing D_min(6, 6) = 1/7 > 5/42 = S(6)/(6*63).
  9. Proposition 2 (Single-stratum discrete IVT obstruction):
     - Every individual stratum j in {0, ..., k-1} hits its nearest-integer count
       C_j* at some shift delta in F* for all 1 <= r < M, k = 2..7 (polynomial
       basis) and for seeded random complete F_2-flags and primitive elements
       at k = 4..8.
"""

import cmath
import math
import random
from decimal import Decimal, ROUND_HALF_EVEN
from fractions import Fraction


def cyclic_shift_sum(k: int, r: int) -> int:
    M = (1 << k) - 1
    assert 1 <= r < M
    s_lt = 0
    half_sum = 0
    for j in range(k):
        rj = (r << j) % M
        if rj < (1 << (k - 1)):
            s_lt += rj
        half_sum += min(rj, M - rj)
    assert 2 * s_lt == half_sum
    return s_lt


def hamming_weight(r: int) -> int:
    return bin(r).count("1")


def cyclic_run_count(k: int, r: int) -> int:
    bits = format(r, f"0{k}b")
    transitions = sum(bits[i] != bits[(i + 1) % k] for i in range(k))
    return transitions // 2


def brute_force_subset_extrema(k: int, r: int) -> tuple[Fraction, Fraction, list[list[int]]]:
    M = (1 << k) - 1
    best_min = None
    best_max = None
    max_vecs: list[list[int]] = []

    def dfs(j: int, rem: int, acc: Fraction, vec: list[int]) -> None:
        nonlocal best_min, best_max, max_vecs
        if j == k - 1:
            if 0 <= rem <= (1 << j):
                val = (acc + abs(Fraction(rem, r) - Fraction(1 << j, M))) / 2
                if best_min is None or val < best_min:
                    best_min = val
                if best_max is None or val > best_max:
                    best_max = val
                    max_vecs = [vec + [rem]]
                elif val == best_max:
                    max_vecs.append(vec + [rem])
            return
        max_after = ((1 << k) - 1) - ((1 << (j + 1)) - 1)
        lo = max(0, rem - max_after)
        hi = min(1 << j, rem)
        for c in range(lo, hi + 1):
            dfs(j + 1, rem - c, acc + abs(Fraction(c, r) - Fraction(1 << j, M)), vec + [c])

    dfs(0, r, Fraction(0), [])
    return best_min, best_max, max_vecs


def degree_sequence(k: int, poly_int: int) -> list[int]:
    M = (1 << k) - 1
    x = 1
    degs = []
    seen = set()
    for _ in range(M):
        assert x not in seen
        seen.add(x)
        degs.append(x.bit_length() - 1)
        x <<= 1
        if x & (1 << k):
            x ^= poly_int
    assert x == 1 and len(degs) == M
    return degs


def extremal_contiguous_tv_exact(k: int, poly_int: int, r: int) -> tuple[Fraction, Fraction]:
    M = (1 << k) - 1
    degs = degree_sequence(k, poly_int)
    counts = [0] * k
    for t in range(r):
        counts[degs[t]] += 1
    best = None
    worst = None
    for t in range(M):
        tv = sum(abs(Fraction(counts[j], r) - Fraction(1 << j, M)) for j in range(k)) / 2
        if best is None or tv < best:
            best = tv
        if worst is None or tv > worst:
            worst = tv
        counts[degs[t]] -= 1
        counts[degs[(t + r) % M]] += 1
    return best, worst


def _gf2_parity(x: int) -> int:
    return bin(x).count("1") & 1


def _gf2_apply(rows: list[int], vec: int) -> int:
    out = 0
    for i, row in enumerate(rows):
        if _gf2_parity(row & vec):
            out |= 1 << i
    return out


def _gf2_invert(rows: list[int], k: int) -> list[int] | None:
    a = rows[:]
    inv = [1 << i for i in range(k)]
    for col in range(k):
        pivot = None
        for r in range(col, k):
            if (a[r] >> col) & 1:
                pivot = r
                break
        if pivot is None:
            return None
        a[col], a[pivot] = a[pivot], a[col]
        inv[col], inv[pivot] = inv[pivot], inv[col]
        for r in range(k):
            if r != col and ((a[r] >> col) & 1):
                a[r] ^= a[col]
                inv[r] ^= inv[col]
    return inv


def _random_invertible_flag(k: int, rng: random.Random) -> list[int]:
    """Return P^{-1} rows for a random complete F_2-flag (P in GL(k, 2), not I)."""
    identity = [1 << i for i in range(k)]
    while True:
        rows = [rng.getrandbits(k) for _ in range(k)]
        if rows == identity:
            continue
        inv = _gf2_invert(rows, k)
        if inv is not None:
            return inv


def _random_primitive_step(k: int, rng: random.Random) -> int:
    M = (1 << k) - 1
    while True:
        step = rng.randrange(2, M)
        if math.gcd(step, M) == 1:
            return step


def stratum_sequence(
    k: int, poly: int, step: int = 1, basis_inv: list[int] | None = None
) -> list[int]:
    """Stratum of alpha^t under an optional change-of-basis complete flag."""
    M = (1 << k) - 1
    alpha = _poly_pow_mod(2, step, poly, k)
    seq = [0] * M
    x = 1
    for t in range(M):
        y = x if basis_inv is None else _gf2_apply(basis_inv, x)
        seq[t] = y.bit_length() - 1
        x = _poly_mul_mod(x, alpha, poly, k)
    return seq


def contiguous_stats_from_seq(k: int, degs: list[int], r: int) -> tuple[float, float, float, float]:
    """Return (D_min, D_bar, D_max, Var(C_{k-1})) over all M starting shifts."""
    M = (1 << k) - 1
    q = [(1 << j) / M for j in range(k)]
    counts = [0] * k
    for t in range(r):
        counts[degs[t]] += 1
    cur_l1 = sum(abs(counts[j] / r - q[j]) for j in range(k))
    best = cur_l1
    worst = cur_l1
    total_l1 = 0.0
    top_sq_sum = 0.0
    rq_top = r * q[k - 1]
    for t in range(M):
        total_l1 += cur_l1
        diff_top = counts[k - 1] - rq_top
        top_sq_sum += diff_top * diff_top
        if cur_l1 < best:
            best = cur_l1
        if cur_l1 > worst:
            worst = cur_l1
        out_d = degs[t]
        in_d = degs[(t + r) % M]
        if out_d != in_d:
            cur_l1 -= abs(counts[out_d] / r - q[out_d]) + abs(counts[in_d] / r - q[in_d])
            counts[out_d] -= 1
            counts[in_d] += 1
            cur_l1 += abs(counts[out_d] / r - q[out_d]) + abs(counts[in_d] / r - q[in_d])
    return 0.5 * best, 0.5 * (total_l1 / M), 0.5 * worst, top_sq_sum / M


def contiguous_tv_exact_from_seq(k: int, degs: list[int], r: int) -> tuple[Fraction, Fraction, Fraction]:
    """Exact (D_min, D_bar, D_max) via an O(M) integer sliding window."""
    M = (1 << k) - 1
    counts = [0] * k
    targets = [r << j for j in range(k)]
    for t in range(r):
        counts[degs[t]] += 1
    cur = sum(abs(counts[j] * M - targets[j]) for j in range(k))
    best = cur
    worst = cur
    total = 0
    for t in range(M):
        total += cur
        if cur < best:
            best = cur
        if cur > worst:
            worst = cur
        out_d = degs[t]
        in_d = degs[(t + r) % M]
        if out_d != in_d:
            cur -= abs(counts[out_d] * M - targets[out_d])
            cur -= abs(counts[in_d] * M - targets[in_d])
            counts[out_d] -= 1
            counts[in_d] += 1
            cur += abs(counts[out_d] * M - targets[out_d])
            cur += abs(counts[in_d] * M - targets[in_d])
    den = 2 * r * M
    return Fraction(best, den), Fraction(total, den * M), Fraction(worst, den)


def _assert_half_ulp_rounded(exact, reported: str, ndigits: int, label: str) -> None:
    """Require `reported` to be the ndigits-decimal rounding of `exact` (half-ulp)."""
    q = Decimal(10) ** -ndigits
    if isinstance(exact, Fraction):
        value = Decimal(exact.numerator) / Decimal(exact.denominator)
    else:
        value = Decimal.from_float(float(exact))
    rounded = value.quantize(q, rounding=ROUND_HALF_EVEN)
    reported_q = Decimal(reported).quantize(q)
    assert rounded == reported_q, f"{label}: rounded {rounded} != reported {reported} (exact={value})"
    assert abs(value - Decimal(reported)) <= q / 2, (
        f"{label}: |{value} - {reported}| exceeds half-ulp {q / 2}"
    )


def _flag_subspaces(k: int, basis_inv: list[int] | None) -> list[set[int]]:
    if basis_inv is None:
        return [set(range(1 << j)) for j in range(k + 1)]
    V: list[set[int]] = [set() for _ in range(k + 1)]
    for y in range(1 << k):
        c = _gf2_apply(basis_inv, y)
        for j in range(c.bit_length(), k + 1):
            V[j].add(y)
    return V


def _verify_gauss_sum_duality(k: int, poly: int, basis_inv: list[int] | None = None) -> None:
    M = (1 << k) - 1
    powers = [0] * M
    log_tbl: dict[int, int] = {}
    x = 1
    mask = 1 << k
    for t in range(M):
        powers[t] = x
        log_tbl[x] = t
        x <<= 1
        if x & mask:
            x ^= poly

    def mul(a: int, b: int) -> int:
        return 0 if (a == 0 or b == 0) else powers[(log_tbl[a] + log_tbl[b]) % M]

    tr = [0] * (1 << k)
    for a in range(1, 1 << k):
        s = 0
        cur = a
        for _ in range(k):
            s ^= cur
            cur = mul(cur, cur)
        tr[a] = s

    V = _flag_subspaces(k, basis_inv)
    V_perp = [
        {y for y in range(1 << k) if all(tr[mul(x, y)] == 0 for x in V[j])}
        for j in range(k + 1)
    ]
    psi = [1.0 if tr[a] == 0 else -1.0 for a in range(1 << k)]

    for m in range(1, M):
        chi = [0j] * (1 << k)
        for t in range(M):
            chi[powers[t]] = cmath.exp(2j * math.pi * m * t / M)
        G = sum(chi[z] * psi[z] for z in range(1, 1 << k))
        assert abs(abs(G) - 2 ** (k / 2)) < 1e-9
        for j in range(k):
            Fj = V[j + 1] - V[j]
            lhs = sum(chi[x] for x in Fj)
            s1 = sum(chi[y].conjugate() for y in (V_perp[j + 1] - {0}))
            s2 = sum(chi[y].conjugate() for y in (V_perp[j] - V_perp[j + 1]))
            rhs = (2 ** (j - k)) * G * (s1 - s2)
            assert abs(lhs - rhs) < 1e-9
            B_j = min(1 << j, (2 ** (k / 2)) - (2 ** (j - k / 2)))
            assert abs(lhs) <= B_j + 1e-9
            if j == k - 1:
                assert abs(abs(lhs) - 2 ** (k / 2 - 1)) < 1e-9


def _stratum_prefixes(k: int, degs: list[int]) -> list[list[int]]:
    M = len(degs)
    d2 = degs + degs
    pref = [[0] * (2 * M + 1) for _ in range(k)]
    for j in range(k):
        s = 0
        pj = pref[j]
        for i, d in enumerate(d2):
            if d == j:
                s += 1
            pj[i + 1] = s
    return pref


def _tv_at_offset_exact(k: int, degs: list[int], r: int, t0: int) -> Fraction:
    M = (1 << k) - 1
    counts = [0] * k
    for i in range(r):
        counts[degs[(t0 + i) % M]] += 1
    return sum(abs(Fraction(counts[j], r) - Fraction(1 << j, M)) for j in range(k)) / 2


def contiguous_stats_float(k: int, poly_int: int, r: int) -> tuple[float, float, float, float]:
    """Return (D_min, D_bar, D_max, Var(C_{k-1})) over all M starting shifts."""
    return contiguous_stats_from_seq(k, degree_sequence(k, poly_int), r)


def thm2_bounds(k: int, r: int) -> tuple[float, float]:
    M = (1 << k) - 1
    rp = min(r, M - r)
    sum_B_half = 0.5 * sum(min(1 << j, (2 ** (k / 2)) - (2 ** (j - k / 2))) for j in range(k))
    dir_int = (2 / math.pi) * (rp * math.asin(1.0 / rp) + math.log(rp + math.sqrt(rp * rp - 1)))
    exact_ub = (sum_B_half * dir_int) / r
    if rp == 1:
        closed_ub = ((k / 4) * (2 ** (k / 2))) / r
    else:
        closed_ub = ((k / 4) * (2 ** (k / 2)) * ((2 / math.pi) * math.log(2 * rp) + 2 / 3)) / r
    return exact_ub, closed_ub


def thm3_bounds(k: int, r: int) -> tuple[float, float, float]:
    """Return (parseval_ub_exact, parseval_ub_closed, dmax_lb)."""
    M = (1 << k) - 1
    sum_B_half = 0.5 * sum(min(1 << j, (2 ** (k / 2)) - (2 ** (j - k / 2))) for j in range(k))
    factor = math.sqrt((M - r) / r) / M
    pub_exact = sum_B_half * factor
    pub_closed = (k * (2 ** (k / 2)) / 4) * factor
    dmax_lb = ((2 ** (k / 2)) / 2) * factor
    return pub_exact, pub_closed, dmax_lb


def verify_theorem1_sharpness_and_uniqueness() -> None:
    for k in range(2, 7):
        M = (1 << k) - 1
        for r in range(1, M):
            mn, mx, max_vecs = brute_force_subset_extrema(k, r)
            assert mn == Fraction(cyclic_shift_sum(k, r), r * M)
            assert mx == Fraction(M - r, M)
            expected_max_vec = [(1 << j) if ((r >> j) & 1) else 0 for j in range(k)]
            assert max_vecs == [expected_max_vec], f"Non-unique maximizer at k={k}, r={r}"
    print("[PASS] Theorem 1(b), (e) at q = 2: Exact min = S(r)/(rM) and unique max = 1 - r/M verified for k=2..6 (all r).")


def verify_theorem1_inequalities() -> None:
    for k in range(2, 13):
        M = (1 << k) - 1
        univ = (1 << (k - 1)) - 1
        for r in range(1, M):
            s_val = cyclic_shift_sum(k, r)
            w = hamming_weight(r)
            hw = ((1 << w) - 1) * ((1 << (k - w)) - 1)
            c = cyclic_run_count(k, r)
            assert univ <= hw <= s_val
            assert (s_val == hw) == (c == 1)
            assert (s_val == univ) == (w in (1, k - 1))
            assert Fraction(s_val, M) < Fraction(k, 4)
    print("[PASS] Proposition 1: Inequality chain, equality conditions, and S(r)/M < k/4 verified for k=2..12.")


def verify_merge_identity() -> None:
    checked = 0
    for k in range(4, 11):
        for r in range(1, (1 << k) - 1):
            W = format(r, f"0{k}b")
            if W[0] != "0" or W[-1] != "1":
                continue
            i = 0
            while i < k and W[i] == "0":
                i += 1
            l1 = i
            while i < k and W[i] == "1":
                i += 1
            m1 = i - l1
            if i == k:
                continue
            j = i
            while j < k and W[j] == "0":
                j += 1
            l2 = j - i
            if j == k:
                continue
            D = W[j:]
            W_prime = "0" * (l1 + l2) + "1" * m1 + D
            s_W = cyclic_shift_sum(k, int(W, 2))
            s_Wp = cyclic_shift_sum(k, int(W_prime, 2))
            val_D = int(D, 2)
            R_D = int(D[::-1], 2)
            expected = ((1 << m1) - 1) * ((1 << l2) - 1) * ((1 << l1) * val_D - R_D)
            assert s_W - s_Wp == expected and expected > 0
            checked += 1
    print(f"[PASS] Proposition 1 (proof): Run-merging identity verified across {checked} words (k=4..10).")


def verify_theorems2_and_3() -> None:
    # 1. Exact Gauss-sum duality identity & constant top-fiber spectrum for k = 2..7
    small_polys = [
        (2, 0b111),
        (3, 0b1011),
        (4, 0b10011),
        (5, 0b100101),
        (6, 0b1000011),
        (7, 0b10000011),
    ]
    for k, poly in small_polys:
        _verify_gauss_sum_duality(k, poly)

    # 2. Closed-form sum identity for (1/2) sum B_j, k = 2..30
    for k in range(2, 31):
        exact = 0.5 * sum(min(1 << j, (2 ** (k / 2)) - (2 ** (j - k / 2))) for j in range(k))
        if k % 2 == 0:
            formula = (k / 4) * (2 ** (k / 2))
        else:
            formula = ((k - 3 + 2 * math.sqrt(2)) / 4) * (2 ** (k / 2)) + (math.sqrt(2) - 1) / 2
        assert abs(exact - formula) < 1e-9
        if k >= 4 or k == 2:
            assert exact <= (k / 4) * (2 ** (k / 2)) + 1e-12

    # 3. Exhaustive Theorem 2 & 3 bounds + top-fiber variance, including odd k
    configs = [
        (4, 0b10011),
        (5, 0b100101),
        (6, 0b1000011),
        (7, 0b10000011),
        (8, 0b100011101),
        (9, 0b1000010001),
    ]
    for k, poly in configs:
        degs = degree_sequence(k, poly)
        M = (1 << k) - 1
        for r in range(1, M):
            dmin, dbar, dmax, var_top = contiguous_stats_from_seq(k, degs, r)
            ub2_exact, ub2_closed = thm2_bounds(k, r)
            pub_exact, pub_closed, dmax_lb = thm3_bounds(k, r)
            expected_var_top = ((M + 1) / (4 * M * M)) * r * (M - r)
            assert abs(var_top - expected_var_top) < 1e-9
            assert dmin <= dbar + 1e-12 <= pub_exact + 1e-12 <= pub_closed + 1e-12 < k / (4 * math.sqrt(r))
            assert r * dbar <= (k / 8) * (2 ** (k / 2)) + 1e-12
            assert dmax_lb <= dmax + 1e-12 <= ub2_exact + 1e-12
            if 2 <= r <= M - 2:
                assert dmax <= ub2_closed + 1e-12
    print(
        "[PASS] Theorems 2 & 3 + Corollary 1: Gauss-sum duality, top-fiber spectrum/variance, "
        "Parseval & Fourier bounds verified (incl. odd k=5,7,9)."
    )


def verify_tables_and_examples() -> None:
    # Periodic example r = M/3 for even k = 2..16
    for k in range(2, 18, 2):
        M = (1 << k) - 1
        assert cyclic_shift_sum(k, M // 3) == (k * M) // 6

    # k = 4 example (Section 7.2, Figure 1): f(x) = x^4 + x + 1
    poly4 = 0b10011
    for r in range(1, 15):
        dmin, _ = extremal_contiguous_tv_exact(4, poly4, r)
        assert dmin == Fraction(cyclic_shift_sum(4, r), r * 15)

    expected_tab1 = {
        3: (Fraction(1, 5), Fraction(8, 15), Fraction(1, 3)),
        5: (Fraction(2, 15), Fraction(2, 5), Fraction(4, 15)),
        7: (Fraction(1, 15), Fraction(9, 35), Fraction(4, 21)),
        10: (Fraction(1, 15), Fraction(1, 5), Fraction(2, 15)),
    }
    for r, (e_min, e_max, e_del) in expected_tab1.items():
        dmin, dmax = extremal_contiguous_tv_exact(4, poly4, r)
        assert (dmin, dmax, dmax - dmin) == (e_min, e_max, e_del)

    # k = 6 strict count (32/62) and r = 10 darts example
    poly6 = 0b1000011
    strict6 = sum(
        1 for r in range(1, 63)
        if extremal_contiguous_tv_exact(6, poly6, r)[0] > Fraction(cyclic_shift_sum(6, r), r * 63)
    )
    assert strict6 == 32
    dmin6_10, dmax6_10 = extremal_contiguous_tv_exact(6, poly6, 10)
    assert dmin6_10 == Fraction(26, 315)
    assert dmax6_10 == Fraction(97, 210)
    assert dmax6_10 - dmin6_10 == Fraction(239, 630)

    # k = 8 strict count (156/254)
    poly8 = 0b100011101
    strict8 = sum(
        1 for r in range(1, 255)
        if contiguous_stats_float(8, poly8, r)[0] > cyclic_shift_sum(8, r) / (r * 255) + 1e-14
    )
    assert strict8 == 156

    # k = 23, r = 10 subset floor
    M23 = (1 << 23) - 1
    assert Fraction(cyclic_shift_sum(23, 10), 10 * M23) == Fraction(3670014, 41943035)

    # Table 4: primitivity of all 7 polynomials and exact midpoints for every row
    table3_polys = [
        (6,  (1 << 6) | (1 << 1) | 1),
        (8,  (1 << 8) | (1 << 4) | (1 << 3) | (1 << 2) | 1),
        (10, (1 << 10) | (1 << 3) | 1),
        (13, (1 << 13) | (1 << 4) | (1 << 3) | (1 << 1) | 1),
        (15, (1 << 15) | (1 << 1) | 1),
        (17, (1 << 17) | (1 << 3) | 1),
        (19, (1 << 19) | (1 << 5) | (1 << 2) | (1 << 1) | 1),
    ]
    for k, p in table3_polys:
        assert _is_primitive_poly(k, p)

    # Reported Table 4 midpoint decimals: 5 places except the last (Fourier UB, 4 places).
    expected_mid = {
        6:  ("0.04762", "0.09589", "0.19352", "0.06451", "0.15771", "1.2751"),
        8:  ("0.00392", "0.04207", "0.12598", "0.03150", "0.08170", "1.0562"),
        10: ("0.00489", "0.02249", "0.07828", "0.01566", "0.04232", "0.7950"),
        13: ("0.00300", "0.00717", "0.03592", "0.00553", "0.01450", "0.4599"),
        15: ("0.00149", "0.00443", "0.02072", "0.00276", "0.00870", "0.3019"),
        17: ("0.00084", "0.00223", "0.01174", "0.00138", "0.00350", "0.1918"),
        19: ("0.00025", "0.00073", "0.00656", "0.00069", "0.00137", "0.1187"),
    }
    for k, p in table3_polys:
        M = (1 << k) - 1
        r = M // 2
        degs = degree_sequence(k, p)
        dmin, dbar, dmax = contiguous_tv_exact_from_seq(k, degs, r)
        _, pub_closed, dmax_lb = thm3_bounds(k, r)
        _, ub2_closed = thm2_bounds(k, r)
        e_mn, e_bar, e_pub, e_lb, e_mx, e_ub2 = expected_mid[k]
        _assert_half_ulp_rounded(dmin, e_mn, 5, f"Table4 k={k} D_min")
        _assert_half_ulp_rounded(dbar, e_bar, 5, f"Table4 k={k} D_bar")
        _assert_half_ulp_rounded(pub_closed, e_pub, 5, f"Table4 k={k} Parseval")
        _assert_half_ulp_rounded(dmax_lb, e_lb, 5, f"Table4 k={k} D_max LB")
        _assert_half_ulp_rounded(dmax, e_mx, 5, f"Table4 k={k} D_max")
        _assert_half_ulp_rounded(ub2_closed, e_ub2, 4, f"Table4 k={k} Fourier UB")

    print(
        "[PASS] Periodic r=M/3, k=4 example (Section 7.2, Figure 1), k=6 & k=8 strict counts, k=23 example, "
        "and Table 4 polynomials/midpoints (all 7 rows, half-ulp rounding) verified."
    )




def subset_stats_float(k: int, poly_int: int, subset_indices: list[int]) -> tuple[float, float, float, float]:
    """Return (D_min(Z), D_bar(Z), D_max(Z), Var(C_{k-1, delta Z})) over all M shifts delta."""
    M = (1 << k) - 1
    r = len(subset_indices)
    assert 1 <= r < M and len(set(subset_indices)) == r
    degs = degree_sequence(k, poly_int)
    q = [(1 << j) / M for j in range(k)]
    rq_top = r * q[k - 1]
    best = float("inf")
    worst = -1.0
    total_tv = 0.0
    top_sq_sum = 0.0
    for t0 in range(M):
        counts = [0] * k
        for s in subset_indices:
            counts[degs[(t0 + s) % M]] += 1
        tv = 0.5 * sum(abs(counts[j] / r - q[j]) for j in range(k))
        if tv < best:
            best = tv
        if tv > worst:
            worst = tv
        total_tv += tv
        diff_top = counts[k - 1] - rq_top
        top_sq_sum += diff_top * diff_top
    return best, total_tv / M, worst, top_sq_sum / M


def verify_theorem3_arbitrary_subsets() -> None:
    rng = random.Random(20270101)
    configs = [
        (4, 0b10011, list(range(1, 15))),
        (6, 0b1000011, [2, 5, 10, 21, 31, 45, 55]),
        (8, 0b100011101, [3, 10, 32, 85, 127, 200]),
    ]
    tested_subsets = 0
    for k, poly, r_list in configs:
        M = (1 << k) - 1
        degs = degree_sequence(k, poly)
        fibers: list[list[int]] = [[] for _ in range(k)]
        for idx, d in enumerate(degs):
            fibers[d].append(idx)

        for r in r_list:
            pub_exact, pub_closed, dmax_lb = thm3_bounds(k, r)
            expected_var_top = ((M + 1) / (4 * M * M)) * r * (M - r)
            s_floor = cyclic_shift_sum(k, r) / (r * M)

            # 1. Worst-case subset Z = S** (union of fibers indexed by binary expansion of r)
            s_star_star = [idx for j in range(k) if (r >> j) & 1 for idx in fibers[j]]
            assert len(s_star_star) == r
            dmin_w, dbar_w, dmax_w, var_w = subset_stats_float(k, poly, s_star_star)
            assert abs(dmax_w - (1.0 - r / M)) < 1e-12
            assert abs(var_w - expected_var_top) < 1e-9
            assert s_floor - 1e-12 <= dmin_w <= dbar_w + 1e-12 <= pub_exact + 1e-12 <= pub_closed + 1e-12 < k / (4 * math.sqrt(r))
            assert r * dbar_w <= (k / 8) * (2 ** (k / 2)) + 1e-12
            assert dmax_w >= dmax_lb - 1e-12
            tested_subsets += 1

            # 2. Strided non-contiguous subsets (step coprime to M)
            for step in (2, 4):
                if math.gcd(step, M) == 1:
                    z_stride = [(i * step) % M for i in range(r)]
                    dmin, dbar, dmax, var_top = subset_stats_float(k, poly, z_stride)
                    assert abs(var_top - expected_var_top) < 1e-9
                    assert s_floor - 1e-12 <= dmin <= dbar + 1e-12 <= pub_exact + 1e-12 <= pub_closed + 1e-12 < k / (4 * math.sqrt(r))
                    assert r * dbar <= (k / 8) * (2 ** (k / 2)) + 1e-12
                    assert dmax >= dmax_lb - 1e-12
                    tested_subsets += 1

            # 3. Seeded random r-element subsets
            for _ in range(5):
                z_rand = rng.sample(range(M), r)
                dmin, dbar, dmax, var_top = subset_stats_float(k, poly, z_rand)
                assert abs(var_top - expected_var_top) < 1e-9
                assert s_floor - 1e-12 <= dmin <= dbar + 1e-12 <= pub_exact + 1e-12 <= pub_closed + 1e-12 < k / (4 * math.sqrt(r))
                assert r * dbar <= (k / 8) * (2 ** (k / 2)) + 1e-12
                assert dmax >= dmax_lb - 1e-12
                tested_subsets += 1

    # Section 7.2 (k=19 midpoint ratio) and Section 8.1 (k=6 r=10 and k=23 r=10 minimax floors)
    M19 = (1 << 19) - 1
    r19 = M19 // 2
    s19 = cyclic_shift_sum(19, r19) / (r19 * M19)
    _, _, lb19 = thm3_bounds(19, r19)
    assert abs(s19 - 1.91e-6) < 1e-8
    assert abs(lb19 - 6.91e-4) < 1e-6
    assert lb19 / s19 > 360.0

    _, _, lb6_10 = thm3_bounds(6, 10)
    assert abs(lb6_10 - (4 / 63) * math.sqrt(5.3)) < 1e-12
    assert abs(lb6_10 - 0.1462) < 5e-5

    _, _, lb23_10 = thm3_bounds(23, 10)
    assert abs(lb23_10 - 0.1581) < 5e-5

    print(
        f"[PASS] Theorem 3 (arbitrary subsets Z): Exact top-fiber variance, Parseval upper bound, "
        f"and minimax lower bound verified across {tested_subsets} non-contiguous subsets (incl. S**) "
        f"plus k=19/k=6/k=23 numerical examples."
    )

def _poly_mul_mod(a: int, b: int, poly: int, k: int) -> int:
    res = 0
    mask = 1 << k
    while b:
        if b & 1:
            res ^= a
        b >>= 1
        a <<= 1
        if a & mask:
            a ^= poly
    return res


def _poly_pow_mod(base: int, exp: int, poly: int, k: int) -> int:
    res = 1
    while exp:
        if exp & 1:
            res = _poly_mul_mod(res, base, poly, k)
        base = _poly_mul_mod(base, base, poly, k)
        exp >>= 1
    return res


def _prime_factors(n: int) -> set[int]:
    fs: set[int] = set()
    d = 2
    while d * d <= n:
        while n % d == 0:
            fs.add(d)
            n //= d
        d += 1
    if n > 1:
        fs.add(n)
    return fs


def _is_primitive_poly(k: int, poly: int) -> bool:
    M = (1 << k) - 1
    if _poly_pow_mod(2, M, poly, k) != 1:
        return False
    for q in _prime_factors(M):
        if _poly_pow_mod(2, M // q, poly, k) == 1:
            return False
    return True


def _all_primitive_polys(k: int) -> list[int]:
    return [(1 << k) | mask for mask in range(1, 1 << k, 2) if _is_primitive_poly(k, (1 << k) | mask)]


def _degree_sequence_step(k: int, poly: int, step: int = 1) -> list[int]:
    return stratum_sequence(k, poly, step=step)


def verify_theorem4_dbar_lb() -> None:
    polys = {
        2: 0b111,
        3: 0b1011,
        4: 0b10011,
        5: 0b100101,
        6: 0b1000011,
        7: 0b10000011,
        8: 0b100011101,
        9: 0b1000010001,
        10: 0b10000001001,
        11: 0b100000000101,
        12: (1 << 12) | (1 << 6) | (1 << 4) | (1 << 1) | 1,
        13: (1 << 13) | (1 << 4) | (1 << 3) | (1 << 1) | 1,
    }
    total_pairs = 0
    for k, poly in polys.items():
        assert _is_primitive_poly(k, poly)
        M = (1 << k) - 1
        degs = _degree_sequence_step(k, poly, step=1)
        d2 = degs + degs
        pref = [[0] * (2 * M + 1) for _ in range(k)]
        for j in range(k):
            s = 0
            pj = pref[j]
            for i, d in enumerate(d2):
                if d == j:
                    s += 1
                pj[i + 1] = s
        q = [(1 << j) / M for j in range(k)]
        if k <= 8:
            rs = list(range(1, M))
        else:
            rs = sorted(set([1, 2, 3, k, M // 4, M // 3, M // 2, M - k, M - 2, M - 1]))
        for r in rs:
            rp = min(r, M - r)
            log_term = (2.0 / math.pi) * math.log(2.0 * rp) + (2.0 / 3.0)
            xinf_ub = (2.0 ** (k / 2.0 - 1.0)) * log_term
            dbar_lb = (2.0 ** (k / 2.0) * (M - r)) / (2.0 * M * M * log_term)
            tv_sum = 0.0
            xinf = 0.0
            for t in range(M):
                s_abs = 0.0
                for j in range(k):
                    c = pref[j][t + r] - pref[j][t]
                    diff = abs(c - r * q[j])
                    s_abs += diff
                    if j == k - 1 and diff > xinf:
                        xinf = diff
                tv_sum += s_abs / (2.0 * r)
            dbar = tv_sum / M
            assert xinf <= xinf_ub + 1e-12, f"||X_{{k-1}}||_inf failed at k={k}, r={r}"
            assert dbar >= dbar_lb - 1e-12, f"Theorem 4 failed at k={k}, r={r}"
            if k >= 4 and r == M // 2:
                cor_lb = (2.0 ** (k / 2.0) * (1.0 - 1.0 / (M * M))) / (
                    8.0 * ((2.0 * math.log(2.0) / math.pi) * k + (2.0 / 3.0))
                )
                cor_ub = (k / 8.0) * (2.0 ** (k / 2.0))
                assert cor_lb - 1e-12 <= r * dbar <= cor_ub + 1e-12
            total_pairs += 1
    print(
        f"[PASS] Theorem 4 & Corollary 1 (L^2-L^inf D_bar lower bound): "
        f"Verified ||X_{{k-1}}||_inf and D_bar(k, r) across k=2..13 ({total_pairs} (k,r) pairs) "
        f"plus two-sided midpoint D_bar bracket for k=4..13."
    )


def verify_theorem5_short_equality() -> None:
    total_polys = 0
    total_checks = 0
    for k in range(2, 8):
        M = (1 << k) - 1
        polys = _all_primitive_polys(k)
        total_polys += len(polys)
        q = [(1 << j) / M for j in range(k)]
        rs = sorted(set(list(range(1, min(k + 1, M))) + list(range(max(1, M - k), M))))
        for poly in polys:
            degs = _degree_sequence_step(k, poly, step=1)
            d2 = degs + degs
            pref = [[0] * (2 * M + 1) for _ in range(k)]
            for j in range(k):
                s = 0
                pj = pref[j]
                for i, d in enumerate(d2):
                    if d == j:
                        s += 1
                    pj[i + 1] = s
            for r in rs:
                dmin = min(
                    sum(abs((pref[j][t + r] - pref[j][t]) - r * q[j]) for j in range(k)) / (2.0 * r)
                    for t in range(M)
                )
                floor = cyclic_shift_sum(k, r) / (r * M)
                assert abs(dmin - floor) < 1e-12, f"Theorem 5 failed at k={k}, poly={bin(poly)}, r={r}"
                total_checks += 1

    # Sharpness check: k=6, f(x)=x^6+x+1, alpha=x^17 and x^46 at r=6
    for step in (17, 46):
        k, M, r = 6, 63, 6
        assert math.gcd(step, M) == 1
        degs = _degree_sequence_step(k, 0b1000011, step=step)
        d2 = degs + degs
        q = [Fraction(1 << j, M) for j in range(k)]
        dmin_exact = min(
            sum(abs(Fraction(d2[t : t + r].count(j), r) - q[j]) for j in range(k)) / 2
            for t in range(M)
        )
        floor_exact = Fraction(cyclic_shift_sum(k, r), r * M)
        assert floor_exact == Fraction(5, 42)
        assert dmin_exact == Fraction(1, 7)
        assert dmin_exact > floor_exact

    print(
        f"[PASS] Theorem 5 (Short & near-full horizon equality): "
        f"Verified D_min(k, r) = S(r)/(rM) across all {total_polys} primitive polynomials "
        f"for k=2..7 ({total_checks} checks), plus sharpness at k=6, alpha=x^17, x^46 (1/7 > 5/42)."
    )


def verify_proposition1_single_fiber_ivt() -> None:
    polys = {2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011, 7: 0b10000011}
    total_checks = 0
    for k, poly in polys.items():
        M = (1 << k) - 1
        degs = _degree_sequence_step(k, poly, step=1)
        d2 = degs + degs
        pref = [[0] * (2 * M + 1) for _ in range(k)]
        for j in range(k):
            s = 0
            pj = pref[j]
            for i, d in enumerate(d2):
                if d == j:
                    s += 1
                pj[i + 1] = s
        for r in range(1, M):
            for j in range(k):
                c_star = ((r << j) + (M // 2)) // M
                assert abs(c_star - (r * (1 << j) / M)) < 0.5
                assert any((pref[j][t + r] - pref[j][t]) == c_star for t in range(M))
                total_checks += 1
    print(
        f"[PASS] Proposition 2 (Single-stratum discrete IVT obstruction): "
        f"Verified C_{{j,delta,r}} = C_j* attained for every stratum and every 1 <= r < M "
        f"across k=2..7 ({total_checks} stratum-horizon pairs)."
    )


def _assert_thm2_thm3_on_seq(k: int, degs: list[int], r: int) -> None:
    M = (1 << k) - 1
    dmin, dbar, dmax, var_top = contiguous_stats_from_seq(k, degs, r)
    ub2_exact, ub2_closed = thm2_bounds(k, r)
    pub_exact, pub_closed, dmax_lb = thm3_bounds(k, r)
    expected_var_top = ((M + 1) / (4 * M * M)) * r * (M - r)
    assert abs(var_top - expected_var_top) < 1e-9
    assert dmin <= dbar + 1e-12 <= pub_exact + 1e-12 <= pub_closed + 1e-12 < k / (4 * math.sqrt(r))
    assert r * dbar <= (k / 8) * (2 ** (k / 2)) + 1e-12
    assert dmax_lb <= dmax + 1e-12 <= ub2_exact + 1e-12
    if 2 <= r <= M - 2:
        assert dmax <= ub2_closed + 1e-12


def _assert_thm4_on_pref(k: int, pref: list[list[int]], r: int) -> None:
    M = (1 << k) - 1
    rp = min(r, M - r)
    log_term = (2.0 / math.pi) * math.log(2.0 * rp) + (2.0 / 3.0)
    xinf_ub = (2.0 ** (k / 2.0 - 1.0)) * log_term
    dbar_lb = (2.0 ** (k / 2.0) * (M - r)) / (2.0 * M * M * log_term)
    q = [(1 << j) / M for j in range(k)]
    tv_sum = 0.0
    xinf = 0.0
    for t in range(M):
        s_abs = 0.0
        for j in range(k):
            c = pref[j][t + r] - pref[j][t]
            diff = abs(c - r * q[j])
            s_abs += diff
            if j == k - 1 and diff > xinf:
                xinf = diff
        tv_sum += s_abs / (2.0 * r)
    dbar = tv_sum / M
    assert xinf <= xinf_ub + 1e-12, f"||X_{{k-1}}||_inf failed at k={k}, r={r}"
    assert dbar >= dbar_lb - 1e-12, f"Theorem 4 failed at k={k}, r={r}"
    if k >= 4 and r == M // 2:
        cor_lb = (2.0 ** (k / 2.0) * (1.0 - 1.0 / (M * M))) / (
            8.0 * ((2.0 * math.log(2.0) / math.pi) * k + (2.0 / 3.0))
        )
        cor_ub = (k / 8.0) * (2.0 ** (k / 2.0))
        assert cor_lb - 1e-12 <= r * dbar <= cor_ub + 1e-12


def _assert_prop1_on_pref(k: int, pref: list[list[int]], r: int) -> int:
    M = (1 << k) - 1
    n = 0
    for j in range(k):
        c_star = ((r << j) + (M // 2)) // M
        assert abs(c_star - (r * (1 << j) / M)) < 0.5
        assert any((pref[j][t + r] - pref[j][t]) == c_star for t in range(M))
        n += 1
    return n


def verify_section6_thresholds_and_examples() -> None:
    # k = 4, f(x) = x^4 + x + 1, alpha = x, r = 5 attaining shifts
    k, poly, r = 4, 0b10011, 5
    M = 15
    degs4 = degree_sequence(k, poly)
    floor = Fraction(cyclic_shift_sum(k, r), r * M)
    assert floor == Fraction(2, 15)
    assert _tv_at_offset_exact(k, degs4, r, 3) == Fraction(2, 15)  # delta = alpha^3
    assert _tv_at_offset_exact(k, degs4, r, 0) == Fraction(2, 5)  # delta = 1
    dmin4, dmax4 = extremal_contiguous_tv_exact(k, poly, r)
    assert dmin4 == floor and dmax4 == Fraction(2, 5)

    # Figure 3(a): k = 8 Parseval closed UB vs 1 - r/M, and endpoint D_max
    k, poly8 = 8, 0b100011101
    M8 = (1 << k) - 1
    below8: list[int] = []
    above8: list[int] = []
    for rr in range(1, M8):
        pub_closed = thm3_bounds(k, rr)[1]
        if pub_closed < 1.0 - rr / M8:
            below8.append(rr)
        else:
            above8.append(rr)
    assert below8 == list(range(5, 251))
    assert above8 == list(range(1, 5)) + list(range(251, 255))
    degs8 = degree_sequence(k, poly8)
    for rr in (1, 254):
        _, _, dmax8 = contiguous_tv_exact_from_seq(k, degs8, rr)
        assert dmax8 == Fraction(M8 - rr, M8)

    # Figure 3(b): k = 19 Fourier closed UB vs 1 - r/M
    k19, M19 = 19, (1 << 19) - 1
    below19 = [rr for rr in range(2, M19 - 1) if thm2_bounds(k19, rr)[1] < 1.0 - rr / M19]
    assert below19[0] == 27666 and below19[-1] == 496621
    assert len(below19) == 496621 - 27666 + 1
    assert below19[0] + len(below19) - 1 == below19[-1]

    # Fourier onset: smallest k >= 4 at which the closed-form Theorem 2 UB
    # drops below 1 - r/M for some 2 <= r <= M-2 is k = 13.
    onset = None
    for kk in range(4, 14):
        MM = (1 << kk) - 1
        hits = any(thm2_bounds(kk, rr)[1] < 1.0 - rr / MM for rr in range(2, MM - 1))
        if hits:
            assert onset is None and kk == 13
            onset = kk
        else:
            assert kk <= 12
    assert onset == 13

    print(
        "[PASS] Section 7.2: k=4 r=5 attaining shifts; k=8 Parseval threshold 5..250 "
        "and D_max(8,{1,254})=1-r/M; k=19 Fourier threshold [27666,496621]; "
        "Fourier onset at k=13."
    )


def verify_random_flags_and_primitive_elements() -> None:
    rng = random.Random(20261223)
    polys = {
        4: 0b10011,
        5: 0b100101,
        6: 0b1000011,
        7: 0b10000011,
        8: 0b100011101,
    }
    n_gauss = 0
    n_bounds = 0
    n_prop1 = 0
    for k, poly in polys.items():
        assert _is_primitive_poly(k, poly)
        basis_inv = _random_invertible_flag(k, rng)
        step = _random_primitive_step(k, rng)
        _verify_gauss_sum_duality(k, poly, basis_inv=basis_inv)
        n_gauss += 1

        degs = stratum_sequence(k, poly, step=step, basis_inv=basis_inv)
        M = (1 << k) - 1
        if k <= 7:
            rs = list(range(1, M))
        else:
            rs = sorted(
                set(
                    [1, 2, 3, k, M // 4, M // 3, M // 2, M - k, M - 2, M - 1]
                    + [rng.randrange(1, M) for _ in range(8)]
                )
            )
        pref = _stratum_prefixes(k, degs)
        for r in rs:
            _assert_thm2_thm3_on_seq(k, degs, r)
            _assert_thm4_on_pref(k, pref, r)
            n_bounds += 1
        for r in range(1, M):
            n_prop1 += _assert_prop1_on_pref(k, pref, r)

    print(
        f"[PASS] Random complete F_2-flags and primitive elements: Gauss-sum duality "
        f"({n_gauss} flags, k=4..8); Theorems 2-4 on {n_bounds} contiguous (k,r) pairs; "
        f"Proposition 2 on {n_prop1} stratum-horizon pairs."
    )


if __name__ == "__main__":
    verify_theorem1_sharpness_and_uniqueness()
    verify_theorem1_inequalities()
    verify_merge_identity()
    verify_theorems2_and_3()
    verify_theorem3_arbitrary_subsets()
    verify_tables_and_examples()
    verify_theorem4_dbar_lb()
    verify_theorem5_short_equality()
    verify_proposition1_single_fiber_ivt()
    verify_section6_thresholds_and_examples()
    verify_random_flags_and_primitive_elements()
    print("\nALL VERIFICATION CHECKS PASSED.")
