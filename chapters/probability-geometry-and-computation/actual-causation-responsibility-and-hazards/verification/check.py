#!/usr/bin/env python3
"""Exact rational and exhaustive verification for actual-causation-responsibility-and-hazards
(standard library only).
1. Quiet Boolean functions for k = 3 (n = 9) and k = 4 (n = 14), plus R0 * R1 < n at k = 7 (n = 74).
2. Balanced tribes m x m for m = 2, 3 (constant total responsibility m at every input).
3. Exhaustive check over all Boolean functions depending on n = 1..4 variables for:
   - least mean rho, bs, C equals 1 + (n-1)/2^n, attained iff 1-point function (which also
     certifies bs* via the pointwise sandwich bs <= bs* <= C with bs == C on 1-point functions);
   - R0(f) * R1(f) >= n across all full-dependency functions on n = 1..4 variables;
   - least blame of a relevant variable equals (n+3)/2^(n+1) and least cause count equals n+1.
4. Exact least-blame extremal family f_n for n = 1..7 attaining n+1 inputs and blame (n+3)/2^(n+1).
5. Sharp examples for Causes x Guarantees (r = 1..5, via threshold truth tables) and
   Original/Modified ratio (n+2)/3 (n = 3..6).
6. Three-valued Kleene hazard equivalence in wire-refined models M^ (300 deterministic seeded
   acyclic binary models, 2-3 inputs, 2-3 fan-in-2 internal gates, 10288 nonempty input-subset
   pairs: 0 disagreements for edge freezing vs 183 disagreements when freezing only nodes).
Replay: python3 check.py"""
from fractions import Fraction as F
from itertools import combinations, product
import random


def min_blocks(f, n, x):
    """Return all inclusion-minimal sensitive blocks (bitmasks) of f at x (exact)."""
    fx = f[x]
    # Fast exact pruning: first find all singleton blocks; no minimal block of size >= 2
    # can contain a singleton block.
    mins = []
    non_sing = []
    for i in range(n):
        m = 1 << i
        if f[x ^ m] != fx:
            mins.append(m)
        else:
            non_sing.append(i)
    k = len(non_sing)
    # Enumerate subsets of non_sing by increasing size, skipping supersets of found mins
    # (for n=14 quiet functions, at most k=10..11 non-singletons remain, <= 2048 subsets!).
    for sz in range(2, k + 1):
        for comb in combinations(non_sing, sz):
            b = 0
            for i in comb:
                b |= 1 << i
            if any((m & b) == m for m in mins):
                continue
            if f[x ^ b] != fx:
                mins.append(b)
    return mins


def rho_and_support(mins, n):
    """Return (total modified responsibility, number of variables in blocks, per-var least size)."""
    best = {}
    for b in mins:
        sz = b.bit_count()
        for i in range(n):
            if (b >> i) & 1:
                if i not in best or sz < best[i]:
                    best[i] = sz
    return sum((F(1, k) for k in best.values()), F(0)), len(best), best


def max_disjoint_blocks(mins):
    """Exact block sensitivity bs(f, x) by backtracking."""
    best = 0

    def rec(idx, used, cnt):
        nonlocal best
        if cnt > best:
            best = cnt
        if cnt + len(mins) - idx <= best:
            return
        for j in range(idx, len(mins)):
            b = mins[j]
            if (b & used) == 0:
                rec(j + 1, used | b, cnt + 1)

    rec(0, 0, 0)
    return best


def min_certificates(mins, n):
    """Minimal hitting sets (blocker) of mins on {0..n-1}."""
    if not mins:
        return [0]
    cands = [0]
    for b in mins:
        nxt = []
        for c in cands:
            if c & b:
                nxt.append(c)
            else:
                for i in range(n):
                    if (b >> i) & 1:
                        nxt.append(c | (1 << i))
        # Deduplicate and keep inclusion-minimal
        uniq = sorted(set(nxt), key=int.bit_count)
        kept = []
        for c in uniq:
            if not any((k & c) == k for k in kept):
                kept.append(c)
        cands = kept
    return cands


# 1. Quiet Boolean functions
def build_quiet(k):
    q = (k - 1).bit_length()
    even_as = [a for a in range(1 << k) if a.bit_count() % 2 == 0]
    even_idx = {a: idx for idx, a in enumerate(even_as)}
    n = len(even_as) + k + q
    # bit layout: 0..k-1 = a, k..k+q-1 = z, k+q..n-1 = y_a
    f = [0] * (1 << n)
    for x in range(1 << n):
        a = x & ((1 << k) - 1)
        if a.bit_count() % 2 == 1:
            f[x] = 0
        else:
            z = (x >> k) & ((1 << q) - 1)
            ea = 0
            for j in range(k):
                if (a >> j) & 1:
                    ea ^= j
            if z != ea:
                f[x] = 1
            else:
                f[x] = (x >> (k + q + even_idx[a])) & 1
    return f, n, q


for k in (3, 4):
    f, n, q = build_quiet(k)
    # Check all n variables are relevant
    N = 1 << n
    assert all(any(f[x] != f[x ^ (1 << i)] for x in range(N)) for i in range(n))
    r0 = r1 = F(0)
    max_vars = 0
    for x in range(N):
        mins = min_blocks(f, n, x)
        rho, nv, _ = rho_and_support(mins, n)
        if nv > max_vars:
            max_vars = nv
        if f[x] == 0:
            if rho > r0:
                r0 = rho
        else:
            if rho > r1:
                r1 = rho
    exp_r1 = F(k + 1)
    exp_r0 = max(F(k) + F(q, 2), F(k, 2) + q + 1)
    assert r1 == exp_r1 and r0 == exp_r0 and max_vars == k + q + 1
    print(f"quiet k={k} (n={n}, q={q}): max_vars={max_vars}, R0={r0}, R1={r1}")

# Formula check at k = 7: n = 64 + 7 + 3 = 74, R0 = 8.5, R1 = 8, R0*R1 = 68 < 74
k7, q7 = 7, 3
n7 = (1 << (k7 - 1)) + k7 + q7
r1_7 = F(k7 + 1)
r0_7 = max(F(k7) + F(q7, 2), F(k7, 2) + q7 + 1)
assert n7 == 74 and r0_7 * r1_7 == 68 and r0_7 * r1_7 < n7
print(f"quiet k=7 formula: n={n7}, R0={r0_7}, R1={r1_7}, R0*R1={r0_7 * r1_7} < {n7}")


# 2. Balanced tribes m x m for m = 2, 3
for m in (2, 3):
    n = m * m
    tribes = [((1 << m) - 1) << (m * t) for t in range(m)]
    f = [int(all((x & tr) != 0 for tr in tribes)) for x in range(1 << n)]
    rhos = {rho_and_support(min_blocks(f, n, x), n)[0] for x in range(1 << n)}
    assert rhos == {F(m)}
    print(f"tribes {m}x{m} (n={n}): total responsibility at every input = {next(iter(rhos))}")


# 3. Exhaustive check over all functions depending on all n = 1..4 variables
for n in range(1, 5):
    N = 1 << n
    min_mean_rho = min_mean_bs = min_mean_C = None
    eq_rho = eq_bs = eq_C = 0
    min_blame = None
    min_cnt = None
    min_r0r1 = None
    for code in range(1 << N):
        f = [(code >> x) & 1 for x in range(N)]
        if not all(any(f[x] != f[x ^ (1 << i)] for x in range(N)) for i in range(n)):
            continue
        sum_rho = F(0)
        sum_bs = 0
        sum_C = 0
        r0_f = r1_f = F(0)
        var_score = [F(0)] * n
        var_cnt = [0] * n
        for x in range(N):
            mins = min_blocks(f, n, x)
            rho, _, best = rho_and_support(mins, n)
            sum_rho += rho
            if f[x] == 0:
                if rho > r0_f:
                    r0_f = rho
            else:
                if rho > r1_f:
                    r1_f = rho
            bs_x = max_disjoint_blocks(mins)
            sum_bs += bs_x
            certs = min_certificates(mins, n)
            C_x = min(c.bit_count() for c in certs)
            sum_C += C_x
            assert bs_x <= C_x
            for i, sz in best.items():
                var_score[i] += F(1, sz)
                var_cnt[i] += 1
        r0r1 = r0_f * r1_f
        if min_r0r1 is None or r0r1 < min_r0r1:
            min_r0r1 = r0r1
        m_rho = sum_rho / N
        m_bs = F(sum_bs, N)
        m_C = F(sum_C, N)
        target_mean = F(1) + F(n - 1, N)
        if min_mean_rho is None or m_rho < min_mean_rho:
            min_mean_rho = m_rho
        if min_mean_bs is None or m_bs < min_mean_bs:
            min_mean_bs = m_bs
        if min_mean_C is None or m_C < min_mean_C:
            min_mean_C = m_C
        is_one_pt = (sum(f) == 1) or (sum(f) == N - 1)
        if is_one_pt:
            # Pointwise sandwich bs <= bs* <= C with bs == C certifies bs* == target_mean on 1-pt fns
            assert m_bs == m_C == target_mean
        if m_rho == target_mean:
            assert is_one_pt
            eq_rho += 1
        if m_bs == target_mean:
            assert is_one_pt
            eq_bs += 1
        if m_C == target_mean:
            assert is_one_pt
            eq_C += 1
        for i in range(n):
            b_i = var_score[i] / N
            if min_blame is None or b_i < min_blame:
                min_blame = b_i
            if min_cnt is None or var_cnt[i] < min_cnt:
                min_cnt = var_cnt[i]
    exp_mean = F(1) + F(n - 1, N)
    exp_blame = F(n + 3, 2 * N)
    expected_one_pt_count = 2 if n == 1 else 2 * N
    assert min_mean_rho == min_mean_bs == min_mean_C == exp_mean
    assert eq_rho == eq_bs == eq_C == expected_one_pt_count
    assert min_r0r1 == n
    assert min_blame == exp_blame and min_cnt == n + 1
    print(f"exhaustive n={n}: min_mean={exp_mean} (unique {eq_rho} 1-pt fns; bs* certified by bs<=bs*<=C), min_R0R1={min_r0r1}, min_blame={min_blame}, min_cnt={min_cnt}")


# 4. Exact least-blame extremal family for n = 1..7
for n in range(1, 8):
    N = 1 << n
    f = [1 if ((x >> 1).bit_count() >= 2 or ((x & 1) == 1 and (x >> 1) == 0)) else 0 for x in range(N)]
    assert all(any(f[x] != f[x ^ (1 << i)] for x in range(N)) for i in range(n))
    cnt0 = 0
    score0 = F(0)
    for x in range(N):
        _, _, best = rho_and_support(min_blocks(f, n, x), n)
        if 0 in best:
            cnt0 += 1
            score0 += F(1, best[0])
    assert cnt0 == n + 1 and score0 / N == F(n + 3, 2 * N)
print("least-blame extremal family verified for n=1..7: exact count n+1 and blame (n+3)/2^(n+1)")


# 5. Sharp examples for Causes x Guarantees (r = 1..5) and Original/Modified ratio (n = 3..6)
cg_vals = []
for r in range(1, 6):
    t = (r + 1) // 2
    # Evaluate threshold function f(y) = 1 iff wt(y) >= t directly via min_blocks at x = 0^r
    f_thr = [1 if y.bit_count() >= t else 0 for y in range(1 << r)]
    mins = min_blocks(f_thr, r, 0)
    certs = min_certificates(mins, r)
    rho_c, _, _ = rho_and_support(mins, r)
    rho_g, _, _ = rho_and_support(certs, r)
    prod_val = rho_c * rho_g
    exp_val = F(r * r, t * (r + 1 - t))
    assert prod_val == exp_val
    cg_vals.append(str(prod_val))
print(f"causes x guarantees sharp threshold values (r=1..5): {', '.join(cg_vals)}")

om_vals = []
for n in range(3, 7):
    # Relative to x = 0^n: f(y) = 1 iff y == {0} or (0 in y and |y| >= 3)
    N = 1 << n
    f = [1 if (y == 1 or ((y & 1) and y.bit_count() >= 3)) else 0 for y in range(N)]
    mins = min_blocks(f, n, 0)
    rho_mod, _, _ = rho_and_support(mins, n)
    # Original HP at x = 0^n: smallest T containing i with f(T)=1 and f(T\{i})=0
    rho_orig = F(0)
    for i in range(n):
        best_sz = None
        for T in range(1, N):
            if ((T >> i) & 1) and f[T] == 1 and f[T ^ (1 << i)] == 0:
                sz = T.bit_count()
                if best_sz is None or sz < best_sz:
                    best_sz = sz
        if best_sz is not None:
            rho_orig += F(1, best_sz)
    ratio = rho_orig / rho_mod
    assert rho_mod == 1 and ratio == F(n + 2, 3)
    om_vals.append(str(ratio))
print(f"original/modified ratio sharp witnesses (n=3..6): {', '.join(om_vals)}")


# 6. Three-valued Kleene hazard equivalence in edge-refined models M^
rng = random.Random(20261225)
total_cases = 0
edge_disagree = 0
node_only_disagree = 0
for _ in range(300):
    n_in = rng.choice([2, 3])
    n_int = rng.choice([2, 3])
    parents = []
    tables = []
    for g in range(n_int):
        avail = list(range(n_in + g))
        p = sorted(rng.sample(avail, 2))
        parents.append(p)
        tables.append([rng.randint(0, 1) for _ in range(4)])

    def eval_actual(x_bits):
        vals = list(x_bits)
        for p, tab in zip(parents, tables):
            vals.append(tab[(vals[p[0]] << 1) | vals[p[1]]])
        return vals

    def eval_kleene(x_bits, S_mask):
        # 0, 1, or 2 (unknown)
        vals = [2 if ((S_mask >> i) & 1) else x_bits[i] for i in range(n_in)]
        for p, tab in zip(parents, tables):
            a, b = vals[p[0]], vals[p[1]]
            a_opts = [0, 1] if a == 2 else [a]
            b_opts = [0, 1] if b == 2 else [b]
            outs = {tab[(ao << 1) | bo] for ao in a_opts for bo in b_opts}
            vals.append(next(iter(outs)) if len(outs) == 1 else 2)
        return vals[-1]

    def can_flip_edges(actual, S_mask):
        # Any subset of the 2*n_int edges frozen at actual values, any setting of S
        s_vars = [i for i in range(n_in) if (S_mask >> i) & 1]
        n_edges = 2 * n_int
        for s_assign in product([0, 1], repeat=len(s_vars)):
            base = list(actual[:n_in])
            for idx, bit in zip(s_vars, s_assign):
                base[idx] = bit
            for freeze in range(1 << n_edges):
                vals = list(base)
                for g, (p, tab) in enumerate(zip(parents, tables)):
                    e0 = actual[p[0]] if ((freeze >> (2 * g)) & 1) else vals[p[0]]
                    e1 = actual[p[1]] if ((freeze >> (2 * g + 1)) & 1) else vals[p[1]]
                    vals.append(tab[(e0 << 1) | e1])
                if vals[-1] != actual[-1]:
                    return True
        return False

    def can_flip_nodes_only(actual, S_mask):
        s_vars = [i for i in range(n_in) if (S_mask >> i) & 1]
        for s_assign in product([0, 1], repeat=len(s_vars)):
            base = list(actual[:n_in])
            for idx, bit in zip(s_vars, s_assign):
                base[idx] = bit
            for freeze in range(1 << (n_int - 1)):
                vals = list(base)
                for g, (p, tab) in enumerate(zip(parents, tables)):
                    if g < n_int - 1 and ((freeze >> g) & 1):
                        vals.append(actual[n_in + g])
                    else:
                        vals.append(tab[(vals[p[0]] << 1) | vals[p[1]]])
                if vals[-1] != actual[-1]:
                    return True
        return False

    for x_int in range(1 << n_in):
        x_bits = [(x_int >> i) & 1 for i in range(n_in)]
        actual = eval_actual(x_bits)
        for S_mask in range(1, 1 << n_in):
            total_cases += 1
            k_unk = (eval_kleene(x_bits, S_mask) == 2)
            e_flip = can_flip_edges(actual, S_mask)
            n_flip = can_flip_nodes_only(actual, S_mask)
            if k_unk != e_flip:
                edge_disagree += 1
            if k_unk != n_flip:
                node_only_disagree += 1

assert edge_disagree == 0 and node_only_disagree > 0
print(f"hazard equivalence: {total_cases} cases, edge-frozen disagreements={edge_disagree}, node-only disagreements={node_only_disagree}")
