#!/usr/bin/env python3
"""
Standalone verification script for:
  "Finite-Horizon Invariance Loss in Cyclic Discrete Designs over Binary Finite Fields"
  by Joonas Pääkkönen

Verifies:
  1. Exact sharpness of min_{|S|=r} TV(p_S, q) = S(r)/(r*M) against brute-force
     optimization over all valid fiber-count vectors (k = 2..6, all 1 <= r < 2^k - 1).
  2. The full lower-bound chain (2^{k-1}-1)/(rM) <= (2^w-1)(2^{k-w}-1)/(rM) <= S(r)/(rM)
     and exact equality characterizations (c = 1 and w in {1, k-1}) for k = 2..12.
  3. The cyclic run-merging identity S(W) - S(W') = (2^{m1}-1)(2^{l2}-1)(2^{l1}*val(D) - R(D))
     across all eligible words for k = 4..10.
  4. Periodic horizon example r = M/3 for even k = 2..16 (S(M/3) = (k/6)*M).
  5. Table 1 (k = 4, f(x) = x^4 + x + 1) and Section 6 / 9.3 numerical examples
     (k = 6, r = 10 and k = 23, r = 10).
  6. Primitivity of all 10 defining polynomials listed in Table 2 (k = 6..23).
"""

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


def brute_force_min_tv(k: int, r: int) -> Fraction:
    M = (1 << k) - 1
    best = None

    def dfs(j: int, rem: int, acc: Fraction) -> None:
        nonlocal best
        if j == k - 1:
            if 0 <= rem <= (1 << j):
                val = acc + abs(Fraction(rem, r) - Fraction(1 << j, M))
                if best is None or val < best:
                    best = val
            return
        max_after = ((1 << k) - 1) - ((1 << (j + 1)) - 1)
        lo = max(0, rem - max_after)
        hi = min(1 << j, rem)
        for c in range(lo, hi + 1):
            dfs(j + 1, rem - c, acc + abs(Fraction(c, r) - Fraction(1 << j, M)))

    dfs(0, r, Fraction(0))
    return best / 2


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


def extremal_contiguous_tv(k: int, poly_int: int, r: int) -> tuple[Fraction, Fraction]:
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


def verify_exact_sharpness() -> None:
    for k in range(2, 7):
        M = (1 << k) - 1
        for r in range(1, M):
            formula = Fraction(cyclic_shift_sum(k, r), r * M)
            bf = brute_force_min_tv(k, r)
            assert formula == bf, f"Mismatch at k={k}, r={r}: {formula} != {bf}"
    print("[PASS] Exact sharpness min_{|S|=r} TV(p_S, q) = S(r)/(rM) verified for k=2..6 (all r).")


def verify_inequalities_and_equality() -> None:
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
    print("[PASS] Inequality chain, equality characterizations, and S(r)/M < k/4 verified for k=2..12.")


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
            assert s_W - s_Wp == expected
            assert expected > 0
            checked += 1
    print(f"[PASS] Run-merging identity verified across {checked} words (k=4..10).")


def verify_periodic_and_examples() -> None:
    for k in range(2, 18, 2):
        M = (1 << k) - 1
        r = M // 3
        assert cyclic_shift_sum(k, r) == (k * M) // 6

    # Table 1: k=4, f(x) = x^4 + x + 1
    poly4 = 0b10011
    for r in range(1, 15):
        dmin, _ = extremal_contiguous_tv(4, poly4, r)
        assert dmin == Fraction(cyclic_shift_sum(4, r), r * 15)

    expected_tab1 = {
        3: (Fraction(1, 5), Fraction(8, 15), Fraction(1, 3)),
        5: (Fraction(2, 15), Fraction(2, 5), Fraction(4, 15)),
        7: (Fraction(1, 15), Fraction(9, 35), Fraction(4, 21)),
        10: (Fraction(1, 15), Fraction(1, 5), Fraction(2, 15)),
    }
    for r, (e_min, e_max, e_del) in expected_tab1.items():
        dmin, dmax = extremal_contiguous_tv(4, poly4, r)
        assert (dmin, dmax, dmax - dmin) == (e_min, e_max, e_del)

    # k=6, f(x) = x^6 + x + 1
    poly6 = 0b1000011
    strict = 0
    for r in range(1, 63):
        dmin, _ = extremal_contiguous_tv(6, poly6, r)
        if dmin > Fraction(cyclic_shift_sum(6, r), r * 63):
            strict += 1
    assert strict == 32
    dmin6_10, dmax6_10 = extremal_contiguous_tv(6, poly6, 10)
    assert dmin6_10 == Fraction(26, 315)
    assert dmax6_10 == Fraction(97, 210)
    assert dmax6_10 - dmin6_10 == Fraction(239, 630)

    # k=23, r=10
    M23 = (1 << 23) - 1
    assert Fraction(cyclic_shift_sum(23, 10), 10 * M23) == Fraction(3670014, 41943035)
    print("[PASS] Periodic example r=M/3, Table 1, k=6 (32/62 strict, r=10), and k=23 (r=10) verified.")


def verify_table2_polynomials() -> None:
    polys = [
        (6, (1 << 6) | (1 << 1) | 1),
        (7, (1 << 7) | (1 << 1) | 1),
        (10, (1 << 10) | (1 << 3) | 1),
        (13, (1 << 13) | (1 << 4) | (1 << 3) | (1 << 1) | 1),
        (15, (1 << 15) | (1 << 1) | 1),
        (17, (1 << 17) | (1 << 3) | 1),
        (19, (1 << 19) | (1 << 5) | (1 << 2) | (1 << 1) | 1),
        (21, (1 << 21) | (1 << 2) | 1),
        (22, (1 << 22) | (1 << 1) | 1),
        (23, (1 << 23) | (1 << 5) | 1),
    ]

    def poly_mul(a: int, b: int, mod: int, k: int) -> int:
        res = 0
        while b:
            if b & 1:
                res ^= a
            b >>= 1
            a <<= 1
            if a & (1 << k):
                a ^= mod
        return res

    def poly_pow(base: int, exp: int, mod: int, k: int) -> int:
        res = 1
        while exp:
            if exp & 1:
                res = poly_mul(res, base, mod, k)
            base = poly_mul(base, base, mod, k)
            exp >>= 1
        return res

    def prime_factors(n: int) -> set[int]:
        fs = set()
        d = 2
        while d * d <= n:
            while n % d == 0:
                fs.add(d)
                n //= d
            d += 1
        if n > 1:
            fs.add(n)
        return fs

    for k, p in polys:
        M = (1 << k) - 1
        assert poly_pow(2, M, p, k) == 1
        for q in prime_factors(M):
            assert poly_pow(2, M // q, p, k) != 1
    print("[PASS] All 10 primitive polynomials in Table 2 verified primitive.")


if __name__ == "__main__":
    verify_exact_sharpness()
    verify_inequalities_and_equality()
    verify_merge_identity()
    verify_periodic_and_examples()
    verify_table2_polynomials()
    print("\nALL VERIFICATION CHECKS PASSED.")
