#!/usr/bin/env python3
"""Finite rank and inequality certificates for complex Segre varieties.

Uses vector dimensions throughout.  No external data files.  A successful run
certifies the specified finite steps only.  The general arguments appear
in main.tex.  The full unequal-dimension classification remains open.
"""

from itertools import product
from math import gcd, isqrt, prod
from random import Random

if not __debug__:
    raise RuntimeError("run with assertions enabled")


def ceildiv(a, b):
    return (a + b - 1) // b


def critical(shape):
    e = 1 + sum(n - 1 for n in shape)
    N = prod(shape)
    return sorted({N // e, ceildiv(N, e)})


def matrix_test(a, b, d, s, widths, edges=None):
    """Check the matrix criterion for all widths and the requested ordered pairs."""
    assert 2 <= a <= b and d >= 2 and min(widths) >= 2
    P = a * b
    h = a + b - 2
    w = P - s
    N = max(widths)
    if not (h < w < P and N <= a):
        return False
    # Coin sums.  A nonnegative representation is enough because the
    # transfer tests cover all ordered pairs of widths, including repetitions.
    if edges is None:
        first = widths[0]
        if widths == (first, first+1):
            if d < (first+1)*(d % first):
                return False
            assert (d - (first+1)*(d % first)) % first == 0
        else:
            reachable = [True]
            for j in range(1, d+1):
                reachable.append(any(j >= u and reachable[j-u] for u in widths))
            if not reachable[d]:
                return False
    R = next(j for j in range(1, a) if j*(a+b-2-j) > s-1)
    if R <= N:
        return False
    capacity = [0, 0] + [n*min(a//2, (b-n+2)//2) for n in range(2, N+1)]
    low = [n*w//h for n in range(N+1)]
    high = [ceildiv(n*w, h) for n in range(N+1)]
    for n in range(2, N+1):
        if high[n] > min(s, capacity[n]):
            return False
        for r in range(1, n):
            j = low[n] - r*(n-r)
            if j < 0:
                return False
            if r == 1:
                u = min(j, a)
                if u*(a+b-u-1) < w:
                    return False
            elif j < high[r]:
                return False

    for m in widths:
        k = high[m]
        alpha = k*h - m*w
        if not alpha:
            continue
        for n in widths:
            if edges is not None and (m, n) not in edges:
                continue
            beta = n*w - low[n]*h
            if not beta:
                continue
            bad = (beta-1)//(2*(R-n+1))
            if n*(k-bad) < alpha+beta+n*m:
                return False
            if R < m+n:
                return False
            exceptions = low[n] + (beta-1)//(R-n-m+1)
            for r in range(1, m):
                t = r*(m-r)
                j = k-t
                if j < 0:
                    return False
                if r == 1:
                    u = min(j, a)
                    projected = u*(a+b-u)
                else:
                    projected = min(j, capacity[r])*(h+r)
                if projected <= r*(w+k+exceptions)+alpha+t:
                    return False
                exceptions += t//(R-(m-r)+1)
            if s-k-exceptions < alpha:
                return False
    return True


def find_assignment(a, b, d, s):
    """Try each distinguished axis and compatible low and high assignments."""
    for x, y, z in ((a, b, d), (a, d, b), (b, d, a)):
        h, w = x+y-2, x*y-s
        positive, negative, exact = [], [], []
        for width in range(2, 7):
            if not matrix_test(x, y, z, s, (width,), ()):
                continue
            k, rem = divmod(width*w, h)
            if rem:
                positive.append((width, k+1))
                negative.append((width, k))
            else:
                exact.append((width, k))

        def reachable(coins):
            counts = [set() for _ in range(z+1)]
            counts[0].add(0)
            for width, size in coins:
                for j in range(width, z+1):
                    counts[j].update(t+size for t in counts[j-width])
            return counts[z]

        if any(t >= s for t in reachable(negative+exact)):
            return True
        if any(t <= s for t in reachable(positive+exact)):
            return True
        edges = {(m, n) for m, _ in positive for n, _ in negative
                 if matrix_test(x, y, z, s, (m, n), ((m, n),))}
        for mask in range(1, 1 << len(positive)):
            high = [pair for j, pair in enumerate(positive) if (mask >> j) & 1]
            low = [(n, k) for n, k in negative if all((m, n) in edges for m, _ in high)]
            if low and s in reachable(high+low+exact):
                return True
    return False


def arithmetic():
    count = orders = alternative = 0
    for a in range(25, 96):
        for b in range(a, 2*a+1):
            for d in range(b, 2*a+1):
                shape = (a, b, d)
                if shape in ORBIT_DATA:
                    assert shape == (29, 29, 29)
                    continue
                for s in critical(shape):
                    if not matrix_test(a, b, d, s, (4, 5)):
                        assert find_assignment(a, b, d, s), (a, b, d, s)
                        alternative += 1
                    orders += 1
                count += 1
    print("Comparable triples by inequalities:", count, "formats,", orders, "orders")
    print("Orders using a separate allocation:", alternative)
    extra = 0
    for a in range(21, 25):
        for d in (a, a+1):
            shape = (a, a, d)
            if shape in ORBIT_DATA:
                continue
            for s in critical(shape):
                assert find_assignment(a, a, d, s), (a, a, d, s)
                extra += 1
    print("Additional transition orders by inequalities:", extra)
    assert (count, orders, alternative, extra) == (149170, 293573, 7720, 10)


def regression_checks():
    """Examples for the analytic ranges. These loops do not prove the tails."""
    for b in (10, 15, 41, 100):
        for shift in (2, 3):
            for s in critical((3, b, b+shift)):
                assert b+shift < s < 2*b-1
                assert not find_assignment(3, b, b+shift, s)
    for a in (200, 201, 499):
        for b in (a, a+1, 3*a, 500*a):
            for d in (b, b+1, b+a-64):
                for s in critical((a, b, d)):
                    assert matrix_test(b, d, a, s, (4, 5))
    for L in (2, 3, 9):
        a = 1000*(L+2)**2
        q = isqrt(16*(L+2)-1)+1
        for b in (a, a*L):
            for d in (b, a*L):
                for s in critical((a, b, d)):
                    assert matrix_test(a, b, d, s, (q, q+1))

    # Check the incidence count on the square and cube for both parities.
    for r in (2, 3):
        vertices = list(product((0, 1), repeat=r))
        for parity in (0, 1):
            side = [v for v in vertices if sum(v) % 2 == parity]
            other = set(vertices) - set(side)
            for mask in range(1, 1 << len(side)):
                chosen = [v for j, v in enumerate(side) if (mask >> j) & 1]
                neighbors = {v[:i]+(1-v[i],)+v[i+1:] for v in chosen for i in range(r)}
                if r == 2 or len(chosen) >= 2:
                    assert neighbors == other
                else:
                    assert len(neighbors) == 3 and neighbors <= other
    print("Analytic range examples and binary adjacency checks passed")


# Each base-2^20 digit is a separate entry over F_31. A pivot update can
# add at most 900. Reduction can be deferred for the entire row.
BITS = 20
MOD = 31
MASK = (1 << BITS)-1
LIMIT = 1100
UNITS = ((1 << (BITS*LIMIT))-1)//MASK
assert 30 + LIMIT*900 <= MASK
assert all(MOD % j for j in range(2, 6))


def normalize(x, n, f):
    """Reduce n packed digits modulo 31 and multiply by f modulo 31."""
    assert 0 <= f < MOD and x.bit_length() <= n*BITS
    u = UNITS & ((1 << (n*BITS))-1)
    low = 31*u
    half = 1023*u
    x = (x & half) + ((x >> 10) & half)         # <= 2046
    x = (x & low) + ((x >> 5) & (63*u))         # <= 94
    x = (x & low) + ((x >> 5) & (3*u))          # <= 33
    x -= 31*(((x+u) >> 5) & u)
    x *= f                                      # <= 900
    x = (x & low) + ((x >> 5) & low)
    x = (x & low) + ((x >> 5) & (3*u))
    return x-31*(((x+u) >> 5) & u)


def eliminate(rows, left, tail=0, quotient=False):
    """Pivot in the first left columns. Keep the same row operations on tail."""
    assert 0 <= left <= left+tail <= LIMIT
    pivots = [0]*left
    residual = []
    for x in rows:
        assert x.bit_length() <= BITS*(left+tail)
        for i, p in enumerate(pivots):
            c = (x & MASK) % MOD
            if c:
                if not p:
                    pivots[i] = normalize(x, left+tail-i, pow(c, -1, MOD))
                    assert (pivots[i] & MASK) == 1
                    break
                x += p*(MOD-c)
            x >>= BITS
        else:
            if quotient:
                residual.append(normalize(x, tail, 1))
    if quotient:
        assert all(pivots)
        return residual
    return sum(bool(p) for p in pivots)


def points(shape, num, seed):
    rng = Random(seed)
    return [[[1]+[rng.randrange(1, MOD) if rep else 1 for _ in range(1, n)]
             for n in shape] for rep in range(num)]


def packed_rows(indices, shape, data):
    e = 1 + sum(n-1 for n in shape)
    shift = 0
    masks = []
    for n in shape:
        masks.append([0]+[1 << ((shift+i)*BITS) for i in range(1, n)])
        shift += n-1
    for t in indices:
        pattern = 1+sum(b[i] for b, i in zip(masks, t))
        weights = sum((prod(y[i] for y, i in zip(v, t)) % MOD) << (a*BITS*e)
                      for a, v in enumerate(data))
        yield pattern*weights


def cyclic(shape, M, k, W, seed):
    """The same representatives and leftover points serve every character."""
    assert len(shape) == len(W) and M >= 2 and k >= 1
    N = prod(shape)
    e = 1 + sum(v-1 for v in shape)
    lo, hi = N//e, ceildiv(N, e)
    r = lo-k*M
    assert r >= 0
    incidence = 0
    for n, ws in zip(shape, W):
        assert len(ws) == n and ws[0] == 0 and all(0 <= w < M for w in ws)
        for w in ws[1:]:
            actual = sum(j*w % M == 0 for j in range(M))
            assert actual == gcd(M, w)
            if w:
                incidence = max(incidence, actual)
    data = points(shape, k+hi-k*M, seed)
    buckets = [[] for _ in range(M)]
    for t in product(*(range(v) for v in shape)):
        buckets[sum(w[i] for w, i in zip(W, t)) % M].append(t)
    L, H = k*e, (hi-k*M)*e
    residual = []
    for group in buckets:
        assert len(group) >= L
        residual.extend(eliminate(packed_rows(group, shape, data), L, H, True))
    assert len(residual) == N-M*L
    assert eliminate(residual, r*e, H-r*e) == r*e
    assert eliminate(residual, H) == len(residual)
    return M, max(map(len, buckets)), L, H, len(residual), incidence


def scalar_rank(rows):
    """Independent check on the small controls, without packed arithmetic."""
    basis = {}
    for row in rows:
        v = list(row)
        for j in range(len(v)):
            if v[j] % MOD:
                if j not in basis:
                    u = pow(v[j], -1, MOD)
                    basis[j] = [x*u % MOD for x in v]
                    break
                v = [(x-v[j]*y) % MOD for x, y in zip(v, basis[j])]
    return len(basis)


def controls():
    for start in range(0, 1 << BITS, 1024):
        x = sum((start+i) << (BITS*i) for i in range(1024))
        f = start//1024 % 30 + 1
        assert normalize(x, 1024, f) == sum(((start+i)*f % MOD) << (BITS*i)
                                             for i in range(1024))
    checks = {
        (3, 3, 3): {3: 21, 4: 26, 5: 27},
        (3, 4, 4): {4: 36, 5: 44, 6: 48},
        (3, 5, 5): {7: 74, 8: 75},
        (3, 5, 7): {8: 104, 9: 105},
        (3, 6, 6): {8: 104, 9: 108},
        (3, 6, 8): {9: 135, 10: 144},
        (3, 7, 9): {11: 187, 12: 189},
        (3, 8, 10): {12: 228, 13: 240},
        (3, 9, 11): {14: 294, 15: 297},
        (2, 2, 2, 2): {2: 10, 3: 14, 4: 16},
        (2, 2, 3, 3): {5: 34, 6: 36},
        (3, 4, 7): {7: 84},
        (3, 4, 8): {7: 91, 8: 96},
        (3, 4, 9): {8: 104, 9: 108},
    }
    for shape, targets in checks.items():
        tuples = list(product(*(range(v) for v in shape)))
        for s, expected in targets.items():
            e = 1 + sum(n-1 for n in shape)
            for seed in range(1, 9):
                data = points(shape, s, seed)
                words = list(packed_rows(tuples, shape, data))
                rank = eliminate(words, e*s)
                if rank == expected:
                    break
            assert rank == expected, (shape, s, rank)
            # Independent construction uses literal coordinate replacements,
            # including all radial duplications.
            cols = []
            for coeffs in data:
                for i, n in enumerate(shape):
                    for j in range(n):
                        cols.append([int(t[i] == j)*prod(v[t[l]] for l, v in
                                     enumerate(coeffs) if l != i) % MOD for t in tuples])
            assert scalar_rank(cols) == expected
    print("Packed arithmetic and ordinary tangent controls:", sum(map(len, checks.values())))


# (M, k, list of factor weights, coefficient seed)
ORBIT_DATA = {
    (3, 3, 4): (3, 1, [
        (0, 1, 2),
        (0, 1, 2),
        (0, 1, 2, 0),
    ], 1),
    (4, 4, 4): (6, 1, [
        (0, 4, 5, 1),
        (0, 4, 1, 3),
        (0, 3, 4, 2),
    ], 1),
    (4, 4, 5): (6, 1, [
        (0, 4, 3, 2),
        (0, 3, 5, 4),
        (0, 5, 1, 3, 4),
    ], 1),
    (5, 5, 5): (8, 1, [
        (0, 4, 6, 7, 5),
        (0, 5, 4, 7, 3),
        (0, 6, 2, 4, 5),
    ], 1),
    (5, 5, 6): (9, 1, [
        (0, 8, 3, 4, 7),
        (0, 6, 5, 8, 7),
        (0, 1, 6, 8, 3, 5),
    ], 1),
    (6, 6, 6): (11, 1, [
        (0, 5, 6, 1, 10, 8),
        (0, 2, 3, 6, 10, 5),
        (0, 2, 3, 4, 1, 7),
    ], 1),
    (6, 6, 7): (12, 1, [
        (0, 9, 3, 1, 11, 2),
        (0, 10, 7, 3, 5, 4),
        (0, 3, 4, 10, 9, 1, 8),
    ], 1),
    (7, 7, 7): (9, 2, [
        (0, 2, 6, 8, 7, 3, 1),
        (0, 1, 5, 6, 4, 8, 2),
        (0, 7, 4, 1, 2, 6, 8),
    ], 1),
    (7, 7, 8): (9, 2, [
        (0, 2, 1, 5, 6, 8, 7),
        (0, 5, 1, 3, 2, 4, 7),
        (0, 3, 6, 5, 8, 1, 7, 4),
    ], 1),
    (8, 8, 8): (11, 2, [
        (0, 10, 6, 2, 5, 1, 7, 9),
        (0, 8, 10, 6, 5, 4, 1, 9),
        (0, 1, 8, 10, 7, 6, 4, 3),
    ], 1),
    (8, 8, 9): (12, 2, [
        (0, 4, 10, 3, 8, 6, 7, 1),
        (0, 11, 5, 7, 3, 4, 8, 10),
        (0, 4, 5, 11, 6, 9, 3, 2, 1),
    ], 1),
    (9, 9, 9): (14, 2, [
        (0, 12, 8, 10, 9, 2, 1, 11, 7),
        (0, 1, 12, 2, 11, 6, 5, 8, 4),
        (0, 4, 12, 7, 3, 6, 2, 9, 10),
    ], 1),
    (9, 9, 10): (15, 2, [
        (0, 8, 2, 3, 10, 6, 1, 14, 13),
        (0, 9, 3, 4, 10, 11, 2, 6, 7),
        (0, 5, 12, 3, 6, 11, 8, 13, 2, 7),
    ], 1),
    (10, 10, 10): (17, 2, [
        (0, 9, 5, 15, 13, 4, 10, 7, 3, 8),
        (0, 9, 3, 1, 15, 13, 2, 12, 10, 11),
        (0, 14, 12, 15, 8, 11, 6, 7, 3, 1),
    ], 1),
    (10, 10, 11): (18, 2, [
        (0, 14, 12, 11, 13, 17, 1, 16, 2, 10),
        (0, 16, 17, 8, 12, 3, 5, 14, 13, 11),
        (0, 9, 5, 16, 15, 7, 11, 17, 6, 1, 8),
    ], 1),
    (11, 11, 11): (14, 3, [
        (0, 8, 12, 1, 5, 3, 6, 7, 10, 4, 9),
        (0, 9, 13, 3, 11, 7, 8, 12, 2, 6, 1),
        (0, 9, 7, 3, 6, 2, 5, 1, 8, 11, 12),
    ], 1),
    (11, 11, 12): (21, 2, [
        (0, 1, 8, 2, 14, 19, 9, 17, 20, 13, 6),
        (0, 11, 1, 18, 12, 17, 5, 6, 19, 8, 3),
        (0, 9, 14, 12, 5, 3, 17, 16, 11, 2, 13, 4),
    ], 1),
    (12, 12, 12): (24, 2, [
        (0, 18, 2, 16, 13, 7, 21, 14, 4, 19, 5, 6),
        (0, 2, 20, 12, 13, 16, 17, 4, 21, 3, 15, 7),
        (0, 9, 11, 7, 2, 1, 22, 17, 6, 3, 15, 21),
    ], 1),
    (12, 12, 13): (25, 2, [
        (0, 22, 12, 6, 10, 7, 8, 15, 17, 18, 5, 1),
        (0, 17, 6, 19, 16, 11, 15, 9, 2, 1, 12, 3),
        (0, 3, 7, 4, 10, 12, 21, 17, 20, 14, 18, 6, 24),
    ], 1),
    (13, 13, 13): (28, 2, [
        (0, 17, 18, 22, 15, 24, 11, 6, 4, 25, 23, 2, 1),
        (0, 15, 27, 9, 13, 19, 14, 12, 24, 17, 10, 11, 2),
        (0, 20, 23, 22, 21, 24, 5, 2, 11, 27, 17, 12, 15),
    ], 1),
    (13, 13, 14): (20, 3, [
        (0, 4, 7, 1, 12, 10, 9, 15, 14, 6, 2, 19, 11),
        (0, 19, 11, 16, 14, 8, 4, 10, 2, 9, 3, 18, 13),
        (0, 12, 1, 11, 16, 15, 9, 3, 13, 4, 5, 8, 7, 2),
    ], 1),
    (14, 14, 14): (17, 4, [
        (0, 9, 11, 16, 10, 6, 2, 12, 3, 4, 5, 15, 1, 8),
        (0, 6, 1, 4, 3, 13, 2, 16, 5, 11, 7, 15, 9, 8),
        (0, 12, 13, 2, 5, 14, 16, 9, 6, 8, 15, 1, 4, 10),
    ], 1),
    (14, 14, 15): (23, 3, [
        (0, 3, 8, 21, 1, 16, 22, 6, 4, 20, 5, 10, 17, 14),
        (0, 11, 4, 15, 2, 20, 3, 17, 22, 18, 1, 21, 10, 7),
        (0, 13, 2, 15, 12, 18, 1, 9, 4, 3, 10, 5, 19, 20, 17),
    ], 1),
    (15, 15, 15): (37, 2, [
        (0, 30, 10, 1, 36, 20, 28, 35, 26, 24, 23, 11, 19, 22, 7),
        (0, 14, 32, 28, 12, 3, 6, 34, 29, 31, 13, 24, 21, 19, 27),
        (0, 13, 10, 23, 16, 30, 17, 32, 3, 36, 20, 15, 34, 1, 21),
    ], 1),
    (15, 15, 16): (26, 3, [
        (0, 3, 24, 12, 13, 9, 5, 14, 1, 17, 10, 6, 16, 15, 21),
        (0, 17, 4, 15, 3, 24, 5, 22, 12, 2, 23, 16, 19, 11, 9),
        (0, 22, 9, 7, 19, 23, 14, 3, 12, 5, 13, 17, 2, 11, 1, 18),
    ], 1),
    (16, 16, 16): (22, 4, [
        (0, 11, 18, 16, 6, 1, 21, 2, 3, 17, 7, 5, 14, 4, 9, 8),
        (0, 16, 17, 11, 9, 10, 14, 4, 21, 3, 1, 7, 6, 20, 12, 13),
        (0, 6, 7, 20, 4, 5, 19, 12, 8, 2, 13, 15, 21, 17, 14, 10),
    ], 1),
    (16, 16, 17): (22, 4, [
        (0, 2, 21, 14, 18, 12, 11, 3, 8, 10, 16, 20, 6, 17, 13, 19),
        (0, 18, 11, 13, 9, 5, 16, 8, 21, 4, 10, 12, 14, 1, 7, 17),
        (0, 18, 2, 21, 3, 13, 6, 12, 19, 5, 14, 7, 16, 8, 15, 11, 17),
    ], 1),
    (17, 17, 17): (20, 5, [
        (0, 4, 19, 15, 17, 8, 11, 2, 1, 5, 6, 18, 10, 16, 9, 14, 3),
        (0, 17, 4, 19, 12, 15, 6, 10, 13, 18, 11, 1, 14, 5, 8, 7, 9),
        (0, 4, 1, 6, 15, 12, 10, 13, 9, 8, 17, 19, 18, 11, 2, 3, 7),
    ], 2),
    (17, 17, 18): (25, 4, [
        (0, 11, 4, 18, 10, 24, 1, 7, 23, 6, 12, 5, 15, 22, 8, 17, 2),
        (0, 23, 24, 12, 17, 20, 3, 15, 19, 5, 14, 8, 13, 22, 7, 16, 18),
        (0, 19, 15, 21, 13, 9, 1, 6, 20, 22, 18, 17, 12, 8, 3, 5, 14, 24),
    ], 1),
    (18, 18, 18): (36, 3, [
        (0, 25, 30, 20, 21, 32, 35, 8, 4, 24, 18, 5, 34, 13, 27, 33, 1, 17),
        (0, 9, 32, 34, 8, 28, 7, 13, 19, 22, 14, 18, 17, 3, 4, 6, 5, 10),
        (0, 11, 18, 32, 5, 25, 3, 30, 13, 15, 9, 24, 16, 4, 34, 27, 21, 29),
    ], 1),
    (18, 18, 19): (28, 4, [
        (0, 15, 16, 11, 23, 1, 14, 21, 7, 3, 4, 5, 2, 10, 19, 13, 25, 18),
        (0, 24, 26, 19, 27, 5, 2, 22, 7, 20, 16, 15, 13, 10, 21, 12, 14, 17),
        (0, 2, 18, 25, 13, 9, 12, 7, 1, 26, 6, 3, 16, 20, 22, 19, 27, 14, 24),
    ], 1),
    (19, 19, 19): (40, 3, [
        (0, 20, 13, 1, 4, 19, 27, 39, 26, 33, 23, 3, 38, 17, 7, 31, 25, 16, 36),
        (0, 21, 5, 13, 9, 23, 24, 8, 29, 16, 18, 2, 37, 26, 38, 35, 34, 10, 3),
        (0, 13, 39, 22, 36, 11, 24, 29, 6, 3, 10, 1, 31, 25, 2, 15, 28, 32, 26),
    ], 1),
    (19, 19, 20): (41, 3, [
        (0, 2, 6, 36, 17, 32, 23, 12, 22, 25, 31, 34, 37, 8, 10, 38, 24, 33, 39),
        (0, 26, 33, 40, 14, 16, 13, 5, 21, 35, 28, 20, 1, 38, 31, 10, 11, 27, 17),
        (0, 25, 27, 15, 17, 2, 19, 35, 3, 33, 11, 37, 38, 24, 16, 14, 4, 8, 12, 34),
    ], 1),
    (20, 20, 20): (27, 5, [
        (0, 15, 18, 16, 12, 1, 14, 10, 2, 7, 24, 23, 21, 6, 25, 20, 4, 13, 8, 17),
        (0, 10, 1, 7, 11, 9, 4, 2, 3, 8, 22, 25, 14, 13, 19, 6, 18, 20, 16, 15),
        (0, 12, 15, 4, 24, 7, 11, 2, 26, 8, 22, 14, 18, 6, 23, 21, 16, 19, 20, 3),
    ], 1),
    (20, 20, 21): (28, 5, [
        (0, 3, 1, 8, 9, 22, 6, 11, 19, 26, 12, 20, 15, 27, 13, 21, 14, 5, 18, 7),
        (0, 14, 21, 2, 27, 6, 9, 3, 4, 12, 16, 23, 19, 20, 22, 13, 26, 17, 11, 1),
        (0, 15, 17, 24, 3, 7, 1, 11, 5, 6, 21, 8, 26, 19, 12, 13, 14, 16, 22, 2, 9),
    ], 1),
    (21, 21, 21): (30, 5, [
        (0, 15, 6, 3, 14, 24, 26, 25, 22, 12, 4, 10, 29, 20, 17, 21, 5, 8, 28, 9, 11),
        (0, 10, 22, 5, 7, 26, 20, 11, 28, 21, 4, 13, 18, 6, 24, 15, 27, 25, 19, 14, 12),
        (0, 16, 3, 25, 20, 13, 7, 18, 22, 1, 29, 15, 19, 6, 2, 8, 5, 10, 14, 24, 23),
    ], 1),
    (23, 23, 23): (30, 6, [
        (0, 22, 29, 16, 8, 10, 14, 19, 2, 25, 26, 27, 17, 28, 7, 15, 23, 5, 4, 11, 12, 3, 20),
        (0, 29, 1, 27, 24, 13, 21, 12, 9, 6, 25, 23, 18, 10, 4, 15, 28, 8, 2, 22, 16, 11, 3),
        (0, 21, 24, 15, 2, 19, 25, 13, 23, 3, 27, 18, 4, 7, 11, 12, 26, 1, 29, 17, 8, 16, 22),
    ], 1),
    (24, 24, 24): (28, 7, [
        (0, 15, 18, 8, 23, 5, 16, 13, 20, 27, 17, 10, 9, 4, 2, 19, 21, 22, 6, 11, 25, 1, 14, 7),
        (0, 11, 25, 8, 14, 5, 6, 22, 23, 20, 7, 3, 9, 16, 19, 2, 27, 21, 10, 4, 1, 17, 26, 15),
        (0, 3, 10, 18, 25, 14, 20, 2, 27, 8, 7, 13, 16, 21, 24, 9, 22, 6, 11, 19, 12, 23, 5, 15),
    ], 1),
    (29, 29, 29): (47, 6, [
        (0, 3, 20, 6, 23, 27, 12, 24, 35, 44, 8, 13, 39, 14, 25, 2, 38, 37, 36, 22, 28, 41, 16, 31, 33, 29, 46, 30, 21),
        (0, 7, 36, 2, 8, 24, 22, 35, 45, 11, 14, 29, 21, 9, 3, 34, 4, 46, 42, 44, 5, 27, 28, 23, 20, 26, 15, 38, 41),
        (0, 7, 12, 43, 38, 27, 37, 20, 10, 32, 18, 5, 2, 14, 39, 21, 9, 6, 33, 29, 22, 30, 19, 46, 41, 3, 34, 11, 1),
    ], 1),
    (3, 3, 3, 3): (7, 1, [
        (0, 4, 1),
        (0, 1, 6),
        (0, 3, 5),
        (0, 6, 2),
    ], 1),
    (4, 4, 4, 4): (9, 2, [
        (0, 2, 6, 4),
        (0, 5, 6, 8),
        (0, 4, 5, 6),
        (0, 7, 5, 6),
    ], 1),
    (5, 5, 5, 5): (12, 3, [
        (0, 2, 3, 5, 4),
        (0, 2, 9, 11, 8),
        (0, 9, 2, 4, 8),
        (0, 1, 10, 4, 6),
    ], 1),
    (6, 6, 6, 6): (15, 4, [
        (0, 1, 11, 14, 2, 9),
        (0, 9, 4, 1, 10, 5),
        (0, 11, 2, 13, 14, 12),
        (0, 10, 3, 7, 8, 1),
    ], 1),
    (7, 7, 7, 7): (23, 4, [
        (0, 8, 22, 6, 2, 5, 21),
        (0, 3, 9, 10, 8, 2, 11),
        (0, 17, 14, 8, 13, 9, 1),
        (0, 19, 12, 7, 2, 16, 20),
    ], 1),
    (8, 8, 8, 8): (23, 6, [
        (0, 5, 20, 18, 16, 3, 17, 11),
        (0, 6, 12, 4, 11, 21, 15, 5),
        (0, 13, 21, 4, 14, 19, 18, 22),
        (0, 5, 10, 1, 17, 19, 12, 22),
    ], 1),
    (9, 9, 9, 9): (38, 5, [
        (0, 32, 7, 35, 27, 2, 10, 3, 20),
        (0, 19, 31, 14, 4, 16, 2, 25, 29),
        (0, 2, 25, 15, 8, 24, 4, 27, 14),
        (0, 29, 9, 6, 12, 8, 14, 26, 18),
    ], 1),
    (3, 3, 3, 3, 3): (10, 2, [
        (0, 3, 9),
        (0, 8, 2),
        (0, 6, 5),
        (0, 1, 7),
        (0, 3, 5),
    ], 1),
    (3, 3, 3, 3, 3, 3): (18, 3, [
        (0, 1, 9),
        (0, 6, 12),
        (0, 10, 6),
        (0, 10, 11),
        (0, 4, 2),
        (0, 15, 13),
    ], 2),
}


def orbit_checks():
    required = {(a, a, a+1) for a in range(3, 21)}
    required |= {(a,)*3 for a in range(4, 22)}
    required |= {(a,)*3 for a in (23, 24, 29)}
    required |= {(a,)*4 for a in range(3, 10)}
    required |= {(3,)*5, (3,)*6}
    assert set(ORBIT_DATA) == required
    stats = [cyclic(sh, *spec) for sh, spec in ORBIT_DATA.items()]
    assert max(x[-1] for x in stats) == 20
    assert len(stats) == 48 and sum(x[0] for x in stats) == 974
    assert sum(len(critical(sh)) for sh in required) == 95
    assert tuple(max(col) for col in list(zip(*stats))[1:]) == (525, 510, 425, 419, 20)
    print("Cyclic certificates:", len(stats), "formats,", sum(x[0] for x in stats),
          "characters,", sum(len(critical(sh)) for sh in required), "orders")
    print("Max character rows, orbit columns, tail columns, residual rows, incidence:",
          *(max(col) for col in list(zip(*stats))[1:]))


if __name__ == "__main__":
    controls()
    arithmetic()
    regression_checks()
    orbit_checks()
    print("PASS for the stated finite checks only")
    print("The unequal-dimension classification remains open.")
