#!/usr/bin/env python3
"""
Verification and figure/table generation for:
  "Discrepancy of Complete Flags for Subsets and Cyclic Arcs in GF(q^k)^x"

Self-contained (numpy + matplotlib). Checks all 19 pairs (q, k) with
q in {2, 3, 4, 5, 7}, k in {2, 3, 4, 5}, q^k <= 3125, using exact integer /
Fraction arithmetic wherever a statement is exact:

  A. Field construction (including genuine GF(4) arithmetic) and polynomial-basis flag.
  B. Projective collapse: strict period N = (q^k-1)/(q-1) of the stratum sequence.
  C. Zero-discrepancy horizons r = mN (exactly q-2 proper ones) and per-shift scaling.
  D. Theorem 1: Hamilton apportionment minimum (exchange-certified), base-q digit-sum
     identity for Delta(r), explicit gap witnesses for all q>=3, k>=3, universal floor
     (q^{k-1}-1)/(r(q^k-1)) >= 1/((q+1)r) with equality set +-q^a mod N, and ceiling
     1 - r/M attainment iff r = (q-1) sum_{j in A} q^j, and the closed form
     max_{|S|=r} TV = max(u^-(r)(1/r - 1/M), 1 - u^+(r)/M) via the O(k) base-q rules
     for the neighbors u^-(r), u^+(r) of r in U = {(q-1) sum_{j in A} q^j} (all 19 pairs;
     cross-checked against the exact DP for M <= 350).
  E. Theorem 5: Monotonicity of every Hamilton-optimal vector for all 1 <= r < M,
     lookahead rule for q-ary m-sequences, and short/near-N attainment by cyclic arcs.
  F. Fourier & Singer spectrum: support on projective frequencies, flat amplitude
     q^{(k-2)/2} on Z/NZ, lower-strata Gauss-sum bounds Btilde_j, Parseval identities,
     and the closed-form sum bound (1/2) sum Btilde_j <= ((k+1)/2) q^{k/2-1} (exact
     k/2 * q^{k/2-1} for even k).
  G. Theorems 2-4 & Corollary 1: Sharp projective Dirichlet bound (with Btilde_j),
     Parseval average-case upper bounds, exact top-stratum variance, projective minimax
     lower bound, L^2-L^infty lower bound on Dbar, and two-sided peak scaled brackets.
  J. Theorem 3(a) arbitrary-Z Parseval average-case upper bounds (deterministic-seed random subsets).
  H. Theorem 6 projective stratum size inequalities q^{k-l} < 2N * 2^{-l}.

Also generates gfqk_discrepancy_curves.pdf (and PNG preview) and prints exact
table values used in the manuscript.

Exit code 0 iff there are zero violations.
"""
import os
import sys
import time
import math
import itertools
from fractions import Fraction

import numpy as np

T0 = time.time()
VIOL = []
SUMMARY = []


def viol(tag, q, k, msg):
    VIOL.append(f"[{tag}] q={q} k={k}: {msg}")


# ----------------------------------------------------------------------------
# A. Finite fields and polynomial-basis flag
# ----------------------------------------------------------------------------
class Fq:
    """Coefficient field F_q. Prime q: Z/qZ.
    q = 4: F_2[w]/(w^2 + w + 1), elements encoded as a0 + 2*a1."""

    def __init__(self, q):
        self.q = q
        if q == 4:
            def m(a, b):
                a0, a1, b0, b1 = a & 1, a >> 1, b & 1, b >> 1
                c0, c1, c2 = a0 * b0, (a0 * b1 + a1 * b0) % 2, a1 * b1
                c0 ^= c2
                c1 ^= c2
                return c0 | (c1 << 1)
            self.mul = [[m(a, b) for b in range(4)] for a in range(4)]
            self.add = [[a ^ b for b in range(4)] for a in range(4)]
        else:
            self.add = [[(a + b) % q for b in range(q)] for a in range(q)]
            self.mul = [[(a * b) % q for b in range(q)] for a in range(q)]
        self.neg = [next(b for b in range(q) if self.add[a][b] == 0) for a in range(q)]

    def check_axioms(self):
        q = self.q
        ok = True
        for a, b, c in itertools.product(range(q), repeat=3):
            ok &= self.mul[a][self.add[b][c]] == self.add[self.mul[a][b]][self.mul[a][c]]
            ok &= self.mul[self.mul[a][b]][c] == self.mul[a][self.mul[b][c]]
            ok &= self.add[self.add[a][b]][c] == self.add[a][self.add[b][c]]
        for a in range(1, q):
            ok &= any(self.mul[a][b] == 1 for b in range(q))
        return ok


def pmul_mod(F, a, b, f):
    k = len(f) - 1
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] = F.add[res[i + j]][F.mul[ai][bj]]
    for d in range(len(res) - 1, k - 1, -1):
        c = res[d]
        if c:
            for i in range(k + 1):
                res[d - k + i] = F.add[res[d - k + i]][F.neg[F.mul[c][f[i]]]]
    return tuple(res[:k])


def find_primitive(q, k):
    F = Fq(q)
    M = q ** k - 1
    x = (0, 1) + (0,) * (k - 2) if k >= 2 else (1,)
    for c0 in range(1, q):
        for mid in itertools.product(range(q), repeat=k - 1):
            f = (c0,) + mid + (1,)
            cur = (1,) + (0,) * (k - 1)
            seen = set()
            seq = []
            ok = True
            for _ in range(M):
                if cur in seen:
                    ok = False
                    break
                seen.add(cur)
                seq.append(cur)
                cur = pmul_mod(F, cur, x, f)
            if ok and cur == (1,) + (0,) * (k - 1):
                return F, f, seq
    raise RuntimeError(f"no primitive polynomial found for q={q}, k={k}")


def stratum_seq(seq):
    k = len(seq[0])
    nu = np.empty(len(seq), dtype=np.int64)
    for t, v in enumerate(seq):
        for j in range(k - 1, -1, -1):
            if v[j]:
                nu[t] = j
                break
    return nu


# ----------------------------------------------------------------------------
# Exact combinatorics
# ----------------------------------------------------------------------------
def s_q(n, q):
    s = 0
    while n:
        s += n % q
        n //= q
    return s


def hamilton(q, k, r):
    N = (q ** k - 1) // (q - 1)
    r0 = r % N
    rho = [(r * (q ** j)) % N for j in range(k)]
    D = s_q((q - 1) * r0, q) // (q - 1)
    floors = [(r * (q ** j)) // N for j in range(k)]
    order = sorted(range(k), key=lambda j: (rho[j], j), reverse=True)
    c = list(floors)
    for j in order[:D]:
        c[j] += 1
    rs = sorted(rho)
    num_low = sum(rs[:k - D])
    num_high = sum(N - x for x in rs[k - D:])
    return num_low, num_high, c, rho, D


def certified_min_cost(q, k, r):
    N = (q ** k - 1) // (q - 1)
    _, _, c, _, _ = hamilton(q, k, r)
    caps = [(q - 1) * (q ** j) for j in range(k)]
    if any(c[j] < 0 or c[j] > caps[j] for j in range(k)) or sum(c) != r:
        return None, False
    t = [r * (q ** j) for j in range(k)]
    base = sum(abs(c[j] * N - t[j]) for j in range(k))
    for i in range(k):
        if c[i] == 0:
            continue
        for j in range(k):
            if i == j or c[j] == caps[j]:
                continue
            delta = (abs((c[i] - 1) * N - t[i]) - abs(c[i] * N - t[i])
                     + abs((c[j] + 1) * N - t[j]) - abs(c[j] * N - t[j]))
            if delta < 0:
                return base, False
    return base, True


def dp_max_tv(q, k, r):
    N = (q ** k - 1) // (q - 1)
    caps = [(q - 1) * (q ** j) for j in range(k)]
    NEG = -10 ** 30
    dp = [NEG] * (r + 1)
    dp[0] = 0
    for j in range(k):
        cap = caps[j]
        target = r * (q ** j)
        ndp = [NEG] * (r + 1)
        for s in range(r + 1):
            if dp[s] < 0:
                continue
            v = dp[s]
            hi = min(cap, r - s)
            for c in range(hi + 1):
                nv = v + abs(c * N - target)
                if nv > ndp[s + c]:
                    ndp[s + c] = nv
        dp = ndp
    return Fraction(dp[r], 2 * r * N)


def _digits_base_q(n, q, k):
    d = []
    for _ in range(k):
        d.append(n % q)
        n //= q
    assert n == 0
    return d  # d[i] = digit of index i


def _from_digits(d, q):
    return sum(x * q ** i for i, x in enumerate(d))


def union_sizes(q, k):
    # Sorted U = {(q-1) sum_{j in A} q^j : A subset {0,...,k-1}}, 2^k elements.
    return sorted((q - 1) * sum(q ** j for j in range(k) if (mask >> j) & 1)
                  for mask in range(1 << k))


def closed_neighbors(q, k, r):
    # O(k) base-q rules for (u^-(r), u^+(r)), the neighbors of r in U.
    # Lower neighbor: w = floor(r/(q-1)).
    w = r // (q - 1)
    d = _digits_base_q(w, q, k)
    bad = [i for i in range(k) if d[i] >= 2]
    if not bad:
        bm = w
    else:
        js = max(bad)
        e = d[:]
        for i in range(js + 1):
            e[i] = 1
        bm = _from_digits(e, q)
    # Upper neighbor: w' = ceil(r/(q-1)).
    wp = -(-r // (q - 1))
    d = _digits_base_q(wp, q, k)
    bad = [i for i in range(k) if d[i] >= 2]
    if not bad:
        bp = wp
    else:
        js = max(bad)
        zeros = [i for i in range(js + 1, k) if d[i] == 0]
        if not zeros:
            raise AssertionError(f"no zero digit above j* for q={q} k={k} r={r}")
        j0 = min(zeros)
        e = d[:]
        e[j0] = 1
        for i in range(j0):
            e[i] = 0
        bp = _from_digits(e, q)
    return (q - 1) * bm, (q - 1) * bp


def closed_max_tv(q, k, r):
    # Closed form (Theorem 1(e)): max(u^-(r)(1/r - 1/M), 1 - u^+(r)/M), exact Fraction.
    M = q ** k - 1
    um, up = closed_neighbors(q, k, r)
    return max(um * (Fraction(1, r) - Fraction(1, M)), 1 - Fraction(up, M))


def arc_dev(nu, M, N, q, k, r):
    """Exact integer array 2*r*N*TV(t) = sum_j |N*C_j(t,r) - r*q^j| for t=0..M-1."""
    r0 = r % N
    if r0 == 0:
        return np.zeros(M, dtype=np.int64)
    # Period N: compute on 0..N-1 then tile (q-1) times? Wait: verify on full 0..M-1 directly!
    ext = np.concatenate([nu, nu[:r]])
    dev = np.zeros(M, dtype=np.int64)
    for j in range(k):
        ind = (ext == j).astype(np.int64)
        cs = np.empty(len(ext) + 1, dtype=np.int64)
        cs[0] = 0
        np.cumsum(ind, out=cs[1:])
        C = cs[r:r + M] - cs[:M]
        dev += np.abs(N * C - r * (q ** j))
    return dev


def Btilde(q, k, j):
    return min(float(q ** j), 2.0 * (q ** (k / 2.0 - 1.0)) - (q ** (j - k / 2.0)))


def closed_dirichlet(b):
    if b <= 0:
        return 0.0
    if b == 1:
        return 1.0
    return (2.0 / math.pi) * (b * math.asin(1.0 / b) + math.log(b + math.sqrt(b * b - 1.0)))


def closed_dirichlet_log(b):
    if b <= 0:
        return 0.0
    if b == 1:
        return 1.0
    return (2.0 / math.pi) * math.log(2.0 * b) + 2.0 / 3.0


# ----------------------------------------------------------------------------
# Per-(q, k) verification
# ----------------------------------------------------------------------------
PAIRS = [(q, k) for q in (2, 3, 4, 5, 7) for k in (2, 3, 4, 5) if q ** k <= 3125]
MAXTV_LIMIT = 350
naive_gap_by_q = {q: {} for q in (2, 3, 4, 5, 7)}
STORED = {}  # keep data for selected pairs for tables & figure


def verify_pair(q, k):
    M = q ** k - 1
    N = M // (q - 1)
    F, f, seq = find_primitive(q, k)
    nu = stratum_seq(seq)
    row = dict(q=q, k=k, M=M, N=N, f=f)

    # A. Field axioms & strata
    if not F.check_axioms():
        viol("A", q, k, "coefficient field axioms fail")
    if q == 4 and F.mul[2][2] != 3:
        viol("A", q, k, "GF(4): w^2 != w+1")
    sizes = [int(np.sum(nu == j)) for j in range(k)]
    if sizes != [(q - 1) * (q ** j) for j in range(k)]:
        viol("A", q, k, f"stratum sizes {sizes}")
    if not np.array_equal(nu, nu[(np.arange(M) + N) % M]):
        viol("A", q, k, "strata not F_q^x-invariant")

    # B. Projective collapse: strict period N
    period = min(p for p in range(1, M + 1) if M % p == 0 and
                 np.array_equal(nu, nu[(np.arange(M) + p) % M]))
    if period != N:
        viol("B", q, k, f"strict period {period} != N={N}")

    # C. Zero horizons and per-shift scaling
    devs = {}
    zero_bad = scale_bad = 0
    dmax_zero = []
    for r in range(1, M):
        dev = arc_dev(nu, M, N, q, k, r)
        devs[r] = dev
        is_zero = bool(dev.max() == 0)
        if is_zero != (r % N == 0):
            zero_bad += 1
        if is_zero:
            dmax_zero.append(r)
        r0 = r % N
        if r0 and r0 != r:
            if not np.array_equal(dev, devs[r0]):
                scale_bad += 1
    proper_zero = [r for r in dmax_zero if r < M]
    if len(proper_zero) != q - 2 or proper_zero != [m * N for m in range(1, q - 1)]:
        viol("C", q, k, f"zero horizons {proper_zero}, expected q-2={q-2}")
    if zero_bad:
        viol("C", q, k, f"{zero_bad} horizons violate D_max=0 <=> N|r")
    if scale_bad:
        viol("C", q, k, f"{scale_bad} horizons violate per-shift scaling")
    row["zero_horizons"] = len(proper_zero)

    # D. Theorem 1
    delta_bad = ham_bad = dp_bad = floor_bad = dimfree_bad = up_bad = mono_bad = 0
    naive_gap = []
    floor_eq = []
    for r in range(1, M):
        num_low, num_high, c, rho, D = hamilton(q, k, r)
        if sum(rho) != D * N:
            delta_bad += 1
        if num_low != num_high:
            up_bad += 1
        cost = sum(abs(c[j] * N - r * (q ** j)) for j in range(k))
        if cost != 2 * num_low or sum(c) != r:
            ham_bad += 1
        cert_cost, cert_ok = certified_min_cost(q, k, r)
        if not cert_ok or cert_cost != 2 * num_low:
            dp_bad += 1
        # Monotonicity of EVERY Hamilton-optimal vector (also check worst-case tie breaking: smaller j first)
        order_small = sorted(range(k), key=lambda j: (rho[j], -j), reverse=True)
        c_small = [(r * (q ** j)) // N for j in range(k)]
        for j in order_small[:D]:
            c_small[j] += 1
        if any(c[j] > c[j + 1] for j in range(k - 1)) or any(c_small[j] > c_small[j + 1] for j in range(k - 1)):
            mono_bad += 1

        darb = Fraction(num_low, r * N)
        S_q = Fraction(1, 2) * sum(min(x, N - x) for x in rho)
        if darb < S_q / (r * N):
            viol("D", q, k, f"darb < S_q/(rN) at r={r}")
        if darb != S_q / (r * N):
            naive_gap.append(r)
        if r % N:
            fl = Fraction(q ** (k - 1) - 1, r * (q ** k - 1))
            if darb < fl:
                floor_bad += 1
            if darb == fl:
                floor_eq.append(r % N)
            if fl < Fraction(1, (q + 1) * r):
                dimfree_bad += 1
    for tag, cnt, name in (("D", delta_bad, "Delta digit-sum identity"),
                           ("D", up_bad, "two numerator forms"),
                           ("D", ham_bad, "Hamilton vector cost/sum"),
                           ("D", dp_bad, "exchange-certified minimum"),
                           ("D", mono_bad, "Hamilton monotonicity"),
                           ("D", floor_bad, "universal floor"),
                           ("D", dimfree_bad, "dimension-free floor")):
        if cnt:
            viol(tag, q, k, f"{cnt} violations of {name}")
    U = sorted(set([pow(q, a, N) for a in range(k)] + [(-pow(q, a, N)) % N for a in range(k)]))
    if sorted(set(floor_eq)) != U:
        viol("D", q, k, f"floor equality residues {sorted(set(floor_eq))} != +-q^a {U}")
    gap_lt_N = [r for r in naive_gap if r < N]
    naive_gap_by_q[q][k] = len(gap_lt_N)
    row["naive_gap"] = (len(gap_lt_N), N - 1)

    # Explicit Theorem 1(c) gap witness for q >= 3, k >= 3
    if q >= 3 and k >= 3:
        if q % 2 == 1:
            d = (q - 1) // 2
            a_wit = d * (q ** (k - 1)) + d * (q ** (k - 2))
        else:
            d = q // 2 - 1
            a_wit = d * (q ** (k - 1)) + d * (q ** (k - 2)) + (q ** (k - 3))
        if a_wit % (q - 1) != 0:
            viol("D", q, k, "witness a not divisible by q-1")
        r_wit = a_wit // (q - 1)
        num_low, _, _, rho_w, D_w = hamilton(q, k, r_wit)
        darb_w = Fraction(num_low, r_wit * N)
        S_w = Fraction(1, 2) * sum(min(x, N - x) for x in rho_w)
        if D_w != 1 or any(2 * x >= N for x in rho_w) or darb_w <= S_w / (r_wit * N):
            viol("D", q, k, f"explicit gap witness failed at r={r_wit}")

    # Ceiling 1 - r/M attainment and closed-form subset maximum (Theorem 1(e)), all pairs
    U = union_sizes(q, k)
    Uset = set(U)
    union_sums = Uset - {0, M}
    if len(U) != 2 ** k or U[0] != 0 or U[-1] != M:
        viol("D", q, k, f"union-size set U malformed: {U}")
    att = ceil_bad = att_bad = nb_bad = cf_bad = dp_cmp = dp_bad_cf = 0
    for r in range(1, M):
        um_rule, up_rule = closed_neighbors(q, k, r)
        um_def = max(u for u in U if u <= r)
        up_def = min(u for u in U if u >= r)
        if (um_rule, up_rule) != (um_def, up_def):
            nb_bad += 1
        if q == 2 and (um_rule, up_rule) != (r, r):
            nb_bad += 1
        cf = closed_max_tv(q, k, r)
        brute = max(Fraction(min(r, u), r) - Fraction(u, M) for u in U)
        if cf != brute:
            cf_bad += 1
        if cf > 1 - Fraction(r, M):
            ceil_bad += 1
        attained = (cf == 1 - Fraction(r, M))
        att += attained
        if attained != (r in union_sums):
            att_bad += 1
        if M <= MAXTV_LIMIT:
            dp_cmp += 1
            if dp_max_tv(q, k, r) != cf:
                dp_bad_cf += 1
    row["max_attained"] = (att, M - 1)
    row["dp_checked"] = dp_cmp
    for cnt, name in ((nb_bad, "O(k) base-q neighbor rules u^-(r), u^+(r)"),
                      (cf_bad, "closed-form subset maximum vs max over U"),
                      (ceil_bad, "closed-form maximum exceeding ceiling"),
                      (att_bad, "ceiling attainment"),
                      (dp_bad_cf, "closed-form subset maximum vs exact DP")):
        if cnt:
            viol("D", q, k, f"{cnt} violations of {name}")
    if att != 2 ** k - 2:
        viol("D", q, k, f"ceiling attained on {att} horizons, expected 2^k-2={2 ** k - 2}")

    # E. Theorem 5: lookahead rule + short/near-N attainment
    b_seq = [v[k - 1] for v in seq]
    for t in range(M):
        L = 0
        while b_seq[(t + L) % M] == 0:
            L += 1
        if nu[t] != k - 1 - L:
            viol("E", q, k, f"lookahead rule failed at t={t}")
            break
    short_fail = []
    attain = nonmult = 0
    for r in range(1, M):
        if r % N == 0:
            continue
        nonmult += 1
        dmin = Fraction(int(devs[r].min()), 2 * r * N)
        darb = Fraction(hamilton(q, k, r)[0], r * N)
        if dmin < darb:
            viol("E", q, k, f"arc below darb at r={r}")
        eq = (dmin == darb)
        attain += eq
        r0 = r % N
        if (1 <= r0 <= k or N - k <= r0 <= N - 1) and not eq:
            short_fail.append(r)
    if short_fail:
        viol("E", q, k, f"short/near-N attainment failed at r={short_fail}")
    row["short_fail"] = len(short_fail)
    row["attain"] = (attain, nonmult)

    # F. Fourier & Singer spectrum
    sp = [np.abs(np.fft.fft((nu == j).astype(float))) for j in range(k)]
    Gp = [np.abs(np.fft.fft((nu[:N] == j).astype(float))) for j in range(k)]
    supp_bad = sum(1 for j in range(k) for m in range(1, M) if m % (q - 1) and sp[j][m] > 1e-8)
    scal_bad = sum(1 for j in range(k) for l in range(N)
                   if abs(sp[j][((q - 1) * l) % M] - (q - 1) * Gp[j][l]) > 1e-7)
    flat_err = max(abs(Gp[k - 1][l] - q ** ((k - 2) / 2.0)) for l in range(1, N))
    bound_bad = sum(1 for j in range(k) for l in range(1, N) if Gp[j][l] > Btilde(q, k, j) + 1e-8)
    pv = sum(Gp[k - 1][l] ** 2 for l in range(1, N)) / (N - 1)
    pv_bad = abs(pv - q ** (k - 2)) > 1e-7
    pvfull_bad = sum(1 for j in range(k)
                     if abs(np.sum(sp[j][1:] ** 2) - (M * sizes[j] - sizes[j] ** 2)) > 1e-6 * M * M)
    top = (nu[:N] == k - 1).astype(int)
    singer_bad = int(top.sum()) != q ** (k - 1)
    lam = q ** (k - 1) - q ** (k - 2)
    for d in range(1, N):
        if int(np.dot(top, np.roll(top, d))) != lam:
            singer_bad = True
            break
    for tag, bad, name in (("F", supp_bad, "non-projective frequencies vanish"),
                           ("F", scal_bad, "spectrum scaling q-1"),
                           ("F", flat_err > 1e-8, "flat projective top amplitude"),
                           ("F", bound_bad, "lower-strata Btilde_j bound"),
                           ("F", pv_bad, "projective Parseval"),
                           ("F", pvfull_bad, "full Parseval"),
                           ("F", singer_bad, "Singer parameters")):
        if bad:
            viol(tag, q, k, f"violation: {name}")

    # Closed-form sum bound on 0.5 * sum Btilde_j
    sumBt = sum(Btilde(q, k, j) for j in range(k))
    if k % 2 == 0:
        if abs(0.5 * sumBt - (k / 2.0) * (q ** (k / 2.0 - 1.0))) > 1e-9:
            viol("F", q, k, "even-k exact identity for 0.5*sum(Btilde_j) failed")
    if 0.5 * sumBt > ((k + 1) / 2.0) * (q ** (k / 2.0 - 1.0)) + 1e-9:
        viol("F", q, k, "0.5*sum(Btilde_j) > ((k+1)/2)*q^{k/2-1}")
    if q == 2 and k >= 4:
        if 0.5 * sumBt > (k / 4.0) * (2.0 ** (k / 2.0)) + 1e-9:
            viol("F", q, k, "Upgrade 2: q=2, k>=4 sharp bound 0.5*sum(Btilde_j) > (k/4)*2^{k/2}")

    # G. Sharp Dirichlet / Parseval / Variance / Minimax / L^2-L^infty bounds
    g = dict(dir=0, dir_closed=0, dir_log=0, dbar_up=0, dbar_up_exact=0,
             dbar_lb=0, var=0, minimax=0, ceil=0)
    max_r_dmax = 0.0
    max_r_dbar = 0.0
    A2 = (q - 1) ** 2 * (q ** (k - 2))
    ell = np.arange(1, N)
    sin_den = np.sin(np.pi * ell / N)
    for r in range(1, M):
        dev = devs[r]
        tv = dev / (2.0 * r * N)
        dmax, dbar = float(tv.max()), float(tv.mean())
        max_r_dmax = max(max_r_dmax, r * dmax)
        max_r_dbar = max(max_r_dbar, r * dbar)
        if dmax > 1.0 - r / M + 1e-12:
            g["ceil"] += 1
        r0 = r % N
        if r0 == 0:
            continue
        b = min(r0, N - r0)
        L1N = float(np.abs(np.sin(np.pi * ell * b / N) / sin_den).sum() / N)
        if dmax > 0.5 * sumBt * L1N / r + 1e-9:
            g["dir"] += 1
        if dmax > 0.5 * sumBt * closed_dirichlet(b) / r + 1e-9:
            g["dir_closed"] += 1
        if b >= 2 and dmax > 0.5 * sumBt * closed_dirichlet_log(b) / r + 1e-9:
            g["dir_log"] += 1
        sqE = math.sqrt(r0 * (N - r0))
        if dbar > 0.5 * sumBt * sqE / (r * N) + 1e-9:
            g["dbar_up"] += 1
        sharp = sqE * sum(math.sqrt(float(np.sum(Gp[j][1:] ** 2))) for j in range(k)) / (2.0 * r * N)
        if dbar > sharp + 1e-9:
            g["dbar_up_exact"] += 1
        # Exact top-stratum variance for the arc
        ext = np.concatenate([top, top[:r0]])
        cs = np.empty(len(ext) + 1, dtype=np.int64)
        cs[0] = 0
        np.cumsum(ext, out=cs[1:])
        Ctop = cs[r0:r0 + N] - cs[:N]
        var_emp = float(np.mean((Ctop - r0 * (q ** (k - 1)) / N) ** 2))
        var_th = A2 * r0 * (N - r0) / (M * M)
        if abs(var_emp - var_th) > 1e-7 * max(1.0, var_th):
            g["var"] += 1
        mm_lb = (q - 1) * (q ** ((k - 2) / 2.0)) * sqE / (r * M)
        if dmax + 1e-9 < mm_lb:
            g["minimax"] += 1
        dbar_lb = ((q - 1) ** 2) * (q ** ((k - 2) / 2.0)) * r0 * (N - r0) / (r * M * M * closed_dirichlet(b))
        if dbar + 1e-9 < dbar_lb:
            g["dbar_lb"] += 1

    for name, cnt in g.items():
        if cnt:
            viol("G", q, k, f"{cnt} violations of {name}")

    # Corollary 1 peak brackets
    pk_dmax_lb = (q ** (k / 2.0)) / (2.0 * q) * math.sqrt(1.0 - 1.0 / (N * N))
    pk_dmax_ub = ((k + 1) * (q ** (k / 2.0))) / (2.0 * q) * ((2.0 / math.pi) * math.log(2.0 * N) + 2.0 / 3.0)
    if max_r_dmax + 1e-9 < pk_dmax_lb or max_r_dmax > pk_dmax_ub + 1e-9:
        viol("G", q, k, f"peak r*D_max={max_r_dmax} outside [{pk_dmax_lb}, {pk_dmax_ub}]")
    pk_dbar_lb = (q ** (k / 2.0)) / (4.0 * q * closed_dirichlet(N // 2)) * (1.0 - 1.0 / (N * N))
    pk_dbar_ub = ((k + 1) * (q ** (k / 2.0))) / (4.0 * q)
    if max_r_dbar + 1e-9 < pk_dbar_lb or max_r_dbar > pk_dbar_ub + 1e-9:
        viol("G", q, k, f"peak r*D_bar={max_r_dbar} outside [{pk_dbar_lb}, {pk_dbar_ub}]")

    row["max_r_dmax"] = max_r_dmax
    row["max_r_dbar"] = max_r_dbar

    # I. Upgrade 3 (Proposition 2): Generalized single-stratum discrete IVT obstruction for all q >= 2
    ivt_bad = 0
    for j in range(k):
        ind_j = (nu[:N] == j).astype(np.int64)
        ext_j = np.concatenate([ind_j, ind_j])
        cs_j = np.empty(len(ext_j) + 1, dtype=np.int64)
        cs_j[0] = 0
        np.cumsum(ext_j, out=cs_j[1:])
        for r in range(1, M):
            m_blk, r0 = divmod(r, N)
            base_cnt = m_blk * (q ** j)
            if r0 == 0:
                if base_cnt != (r * (q ** j)) // N:
                    ivt_bad += 1
            else:
                cnts = cs_j[r0:r0 + N] - cs_j[:N] + base_cnt
                fl_val = (r * (q ** j)) // N
                cl_val = fl_val + 1
                if not (np.any(cnts == fl_val) and np.any(cnts == cl_val)):
                    ivt_bad += 1
    if ivt_bad:
        viol("I", q, k, f"Upgrade 3 (Proposition 2): {ivt_bad} stratum-horizon pairs missed floor or ceil")

    # H. Theorem 6 projective stratum size bound
    for l in range(1, k + 1):
        if q ** (k - l) >= 2 * N * (2.0 ** (-l)):
            viol("H", q, k, f"q^(k-l) >= 2N*2^(-l) at l={l}")
    if N < 16 and N + 0.5 >= 17.0 * math.sqrt(N):
        viol("H", q, k, "N + 0.5 >= 17*sqrt(N)")

    SUMMARY.append(row)
    if (q, k) in ((3, 3), (3, 4), (4, 4), (5, 3), (2, 4), (2, 5)):
        STORED[(q, k)] = dict(M=M, N=N, f=f, nu=nu, devs=devs, sumBt=sumBt)


for q, k in PAIRS:
    verify_pair(q, k)


# ----------------------------------------------------------------------------
# J. Theorem 3(a) for arbitrary r-subsets Z (deterministic-seed randomized test)
#    D_min(Z) <= D_bar(Z) <= (sum_j Btilde_j)/(2 r N) * sqrt(E(Z)),
#    D_bar(Z) <= sqrt(E(Z))/(2 r N) * sum_j sqrt(q^j (N - q^j)),
#    with E(Z) = N sum_u c_u(Z)^2 - r^2; 20 random r-subsets per horizon,
#    plus all contiguous arcs and (for q = 2) the check E(Z) = r(M - r).
# ----------------------------------------------------------------------------
ARB_SEED = 20261225
ARB_PER_HORIZON = 20
ARB_STATS = dict(random=0, contig=0, noncontig=0, q2_energy=0, bad=0)


def arbitrary_subset_thm3a(q, k):
    M = q ** k - 1
    N = M // (q - 1)
    _, f, seq = find_primitive(q, k)
    nu = stratum_seq(seq)
    rng = np.random.default_rng([ARB_SEED, q, k])
    shifts = np.arange(M)
    sumBt = sum(Btilde(q, k, j) for j in range(k))
    sumSq = sum(math.sqrt(q ** j * (N - q ** j)) for j in range(k))
    inds = [(nu == j).astype(np.int64) for j in range(k)]

    def check(Z, r, kind):
        indZ = np.zeros(M, dtype=np.int64)
        indZ[list(Z)] = 1
        tvs = np.zeros(M)
        for j in range(k):
            # C_{j, delta Z} for delta = alpha^d  <->  correlation of ind_j with indZ
            # FFT cross-correlation; sign convention checked to equal np.dot(inds[j], np.roll(indZ, -d))
            Cj = np.rint(np.fft.ifft(np.conj(np.fft.fft(inds[j])) * np.fft.fft(indZ)).real).astype(np.int64)
            tvs += np.abs(N * Cj - r * (q ** j))
        tvs = tvs / (2.0 * r * N)
        dmin, dbar = float(tvs.min()), float(tvs.mean())
        cu = np.bincount(np.array(sorted(Z)) % N, minlength=N)
        E = int(N * np.sum(cu ** 2) - r * r)
        sE = math.sqrt(E)
        bad = 0
        if dmin > dbar + 1e-12:
            bad += 1
        if dbar > sumBt * sE / (2.0 * r * N) + 1e-9:
            bad += 1
        if dbar > sE * sumSq / (2.0 * r * N) + 1e-9:
            bad += 1
        r0 = r % N
        if E < r0 * (N - r0):
            bad += 1
        if q == 2:
            ARB_STATS["q2_energy"] += 1
            if E != r * (M - r):
                bad += 1
        if kind == "contig" and E != r0 * (N - r0):
            bad += 1
        ARB_STATS[kind if kind == "contig" else "random"] += 1
        if kind == "random":
            zs = sorted(Z)
            gaps = [(zs[(i + 1) % r] - zs[i]) % M for i in range(r)] if r > 1 else [M]
            if not any(g == 1 for g in gaps):
                ARB_STATS["noncontig"] += 1
        if bad:
            ARB_STATS["bad"] += bad
            viol("J", q, k, f"Theorem 3(a) arbitrary-Z bound failed for {kind} Z={sorted(Z)}, r={r}")

    for r in range(1, M):
        for _ in range(ARB_PER_HORIZON):
            Z = rng.choice(M, size=r, replace=False)
            check([int(z) for z in Z], r, "random")
        check([(t) % M for t in range(r)], r, "contig")


for q, k in PAIRS:
    if q ** k - 1 <= 80:
        arbitrary_subset_thm3a(q, k)

# Check second uniqueness of q = 2
for q in (2, 3, 4, 5, 7):
    for k, cnt in naive_gap_by_q[q].items():
        if q == 2 and cnt != 0:
            viol("D", q, k, f"naive gap nonzero for q=2: {cnt}")
        if k == 2 and cnt != 0:
            viol("D", q, k, f"naive gap nonzero for k=2: {cnt}")
        if q >= 3 and k >= 3 and cnt == 0:
            viol("D", q, k, "naive gap zero for q>=3, k>=3")

# ----------------------------------------------------------------------------
# Generate publication-grade figure: gfqk_discrepancy_curves.pdf
# ----------------------------------------------------------------------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.5,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.85), dpi=300)

# Panel (a): GF(5^3)^x (M=124, N=31, 3 proper zero horizons at r=31, 62, 93)
d53 = STORED[(5, 3)]
M53, N53 = d53["M"], d53["N"]
rs = np.arange(1, M53)
xfrac = rs / M53
dmax_arr = np.array([d53["devs"][r].max() / (2.0 * r * N53) for r in rs])
dbar_arr = np.array([d53["devs"][r].mean() / (2.0 * r * N53) for r in rs])
dmin_arr = np.array([d53["devs"][r].min() / (2.0 * r * N53) for r in rs])
mm_arr = np.array([
    0.0 if r % N53 == 0 else (4 * (5 ** 0.5) * math.sqrt((r % N53) * (N53 - (r % N53))) / (r * M53))
    for r in rs
])
dir_arr = np.array([
    0.0 if r % N53 == 0 else min(1.0 - r / M53, 0.5 * d53["sumBt"] * closed_dirichlet(min(r % N53, N53 - (r % N53))) / r)
    for r in rs
])

ax1.plot(xfrac, dir_arr, color="#7f7f7f", lw=1.1, ls="--", label=r"Dirichlet upper bound (Thm. 2)")
ax1.plot(xfrac, dmax_arr, color="#1f4e79", lw=1.35, label=r"$D_{\max}(5,3,r)$")
ax1.plot(xfrac, dbar_arr, color="#2e8b57", lw=1.2, label=r"$\overline{D}(5,3,r)$")
ax1.plot(xfrac, mm_arr, color="#c0392b", lw=1.1, ls=":", label=r"Minimax lower bound (Thm. 3c)")
ax1.plot(xfrac, dmin_arr, color="#d97706", lw=1.0, alpha=0.9, label=r"$D_{\min}(5,3,r)$")
for m in (1, 2, 3):
    ax1.axvline(m * N53 / M53, color="#b0b0b0", lw=0.65, ls="-.", zorder=0)
    ax1.plot(m * N53 / M53, 0.0, marker="o", ms=4.2, color="#1f4e79", zorder=5)
ax1.set_title(r"(a) $\mathrm{GF}(5^3)^\times$ ($M=124$, $N=31$): $q-2=3$ zero horizons")
ax1.set_xlabel(r"Normalized horizon $r/M$")
ax1.set_ylabel(r"Total variation discrepancy")
ax1.set_xlim(0, 1)
ax1.set_ylim(-0.03, 1.02)
ax1.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#dddddd")
ax1.grid(True, alpha=0.22, lw=0.5)

# Panel (b): Scaled Hamilton apportionment gap r*(D_min^arb - S_q/(rN)) across r/N in (0,1)
for (q, k, col, ls, lbl) in [
    (2, 4, "#333333", "-",  r"$\mathrm{GF}(2^4)$ ($q=2$: gap $\equiv 0$)"),
    (3, 4, "#1f4e79", "-",  r"$\mathrm{GF}(3^4)$ ($N=40$, 20/39 nonzero)"),
    (5, 3, "#c0392b", "--", r"$\mathrm{GF}(5^3)$ ($N=31$, 12/30 nonzero)"),
]:
    N = (q ** k - 1) // (q - 1)
    r_list = np.arange(1, N)
    gaps = []
    for r in r_list:
        num_low, _, _, rho, _ = hamilton(q, k, r)
        Sq = 0.5 * sum(min(x, N - x) for x in rho)
        gaps.append((num_low - Sq) / N)
    ax2.plot(r_list / N, gaps, color=col, ls=ls, lw=1.3, marker="o" if q == 5 else None,
             ms=2.6, label=lbl)

ax2.set_title(r"(b) Scaled Hamilton gap $r\,(D_{\min}^{\mathrm{arb}} - S_q(r)/(rN))$")
ax2.set_xlabel(r"Projective horizon $r/N \in (0, 1)$")
ax2.set_ylabel(r"Scaled rounding gap")
ax2.set_xlim(0, 1)
ax2.set_ylim(-0.008, 0.205)
ax2.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#dddddd")
ax2.grid(True, alpha=0.22, lw=0.5)

fig.tight_layout(w_pad=1.8)
out_dir = os.path.dirname(os.path.abspath(__file__))
pdf_path = os.path.join(out_dir, "gfqk_discrepancy_curves.pdf")
png_path = os.path.join(out_dir, "gfqk_discrepancy_curves_preview.png")
fig.savefig(pdf_path, bbox_inches="tight")
fig.savefig(png_path, bbox_inches="tight", dpi=180)
plt.close(fig)

# ----------------------------------------------------------------------------
# Print verification summary & exact table values
# ----------------------------------------------------------------------------
print(f"Verified {len(PAIRS)} pairs in {time.time() - T0:.2f}s. Violations: {len(VIOL)}")
for v in VIOL[:20]:
    print("  VIOL:", v)

print("\n=== MASTER SUMMARY TABLE ===")
print(f"{'(q,k)':>6} {'M':>5} {'N':>4} {'zero':>4} {'gap':>8} {'att':>9} {'shF':>3} {'ceil':>8} {'pk_Dmax':>8} {'pk_Dbar':>8}")
for r in SUMMARY:
    g_s = f"{r['naive_gap'][0]}/{r['naive_gap'][1]}"
    a_s = f"{r['attain'][0]}/{r['attain'][1]}"
    c_s = f"{r['max_attained'][0]}/{r['max_attained'][1]}"
    print(f"({r['q']},{r['k']}) {r['M']:>5} {r['N']:>4} {r['zero_horizons']:>4} {g_s:>8} {a_s:>9} {r['short_fail']:>3} {c_s:>8} {r['max_r_dmax']:>8.3f} {r['max_r_dbar']:>8.3f}")

print("\n=== GF(3^3)^x DETAILED TABLE (M=26, N=13, f=" + str(STORED[(3, 3)]["f"]) + ") ===")
d33 = STORED[(3, 3)]
for r in range(1, 26):
    num_low, _, _, rho, D = hamilton(3, 3, r)
    darb = Fraction(num_low, r * 13)
    Sq = Fraction(1, 2) * sum(min(x, 13 - x) for x in rho)
    sfrac = Sq / (r * 13)
    dev = d33["devs"][r]
    dmin = Fraction(int(dev.min()), 2 * r * 13)
    dbar = Fraction(int(dev.sum()), 2 * r * 13 * 26)
    dmax = Fraction(int(dev.max()), 2 * r * 13)
    mt = dp_max_tv(3, 3, r)
    cf = closed_max_tv(3, 3, r)
    um, up = closed_neighbors(3, 3, r)
    if cf != mt:
        viol("D", 3, 3, f"Table 2: closed form != DP at r={r}")
    print(f"r={r:2d} | D={D} | Sq/rN={float(sfrac):.4f} ({sfrac}) | Darb={float(darb):.4f} ({darb}) | Dmin={float(dmin):.4f} | Dbar={float(dbar):.4f} | Dmax={float(dmax):.4f} | maxTV={float(mt):.4f} | closed={float(cf):.4f} ({cf}) [u-={um}, u+={up}] (1-r/M={float(1-Fraction(r,26)):.4f})")

print("\n=== THEOREM 1(e) CLOSED-FORM SUBSET MAXIMUM ===")
print(f"U for GF(3^3)^x: {union_sizes(3, 3)}")
dp_pairs = [r for r in SUMMARY if r["dp_checked"]]
print(f"Cross-check closed form vs exact DP (M <= {MAXTV_LIMIT}): {len(dp_pairs)} pairs, "
      f"{sum(r['dp_checked'] for r in dp_pairs)} horizons, "
      f"mismatches: {sum(1 for v in VIOL if 'vs exact DP' in v or 'Table 2' in v)}")
print(f"Closed form + O(k) neighbor rules + ceiling attainment on all {len(SUMMARY)} pairs, "
      f"{sum(r['M'] - 1 for r in SUMMARY)} horizons; violations: "
      f"{sum(1 for v in VIOL if any(t in v for t in ('neighbor', 'closed-form', 'ceiling', 'union-size')))}")
for r in SUMMARY:
    print(f"  ({r['q']},{r['k']}) M={r['M']:>4}: ceiling attained {r['max_attained'][0]}/{r['max_attained'][1]}"
          f"   DP cross-check: {str(r['dp_checked']) + ' horizons' if r['dp_checked'] else 'skipped (M > 350)'}")

# Standalone Upgrade 2 check for q=2, k=4..25
u2_bad = 0
for kk in range(4, 26):
    s_bt = sum(Btilde(2, kk, j) for j in range(kk))
    if 0.5 * s_bt > (kk / 4.0) * (2.0 ** (kk / 2.0)) + 1e-9:
        u2_bad += 1
        viol("F", 2, kk, "Upgrade 2 standalone check failed")
print(f"\n=== UPGRADE 2 (Lemma 4(iii) q=2, k>=4 refinement, k=4..25) ===")
print(f"Checked 22 field dimensions (even and odd k=4..25); violations: {u2_bad}")

print(f"\n=== THEOREM 3(a) ARBITRARY-Z PARSEVAL BOUNDS (seed {ARB_SEED}, {ARB_PER_HORIZON} random r-subsets per horizon) ===")
print(f"Random subsets checked: {ARB_STATS['random']} (of which non-contiguous: {ARB_STATS['noncontig']}); contiguous arcs checked: {ARB_STATS['contig']}; q=2 energy checks E(Z)=r(M-r): {ARB_STATS['q2_energy']}; violations: {ARB_STATS['bad']}")

print(f"\n=== UPGRADE 3 (Proposition 2: Single-stratum discrete IVT across all {len(SUMMARY)} pairs) ===")
ivt_v = sum(1 for v in VIOL if "[I]" in v)
print(f"Checked all {sum(r['k'] * (r['M'] - 1) for r in SUMMARY)} (q,k,j,r) stratum-horizon tuples; violations: {ivt_v}")

sys.exit(0 if not VIOL else 1)
