#!/usr/bin/env python3
"""Strong universality for algebraic irrational parameters.

Run with python3 -I -B verify.py. All arithmetic is exact. The tests concern
finite identities, bounds and examples. The limiting assertions are analytic.
No files, network access, external modules or random samples are needed.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, isqrt, prod


def block_start(g):
    """Return the power of two M for which M < g <= 2M."""
    assert g >= 2
    return 1 << ((g - 1).bit_length() - 1)


def cubic(t):
    return t**3 + 2 * t + 1


def fourth_moment():
    """Count pairs with equal sums and equal reciprocal sums modulo p."""
    tests = 0
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        groups = {}
        for x, y in product(range(1, p), repeat=2):
            key = ((x + y) % p, (pow(x, -1, p) + pow(y, -1, p)) % p)
            groups[key] = groups.get(key, 0) + 1
        assert groups[0, 0] == p - 1
        assert all(v <= 2 for (a, b), v in groups.items() if a != 0)
        assert sum(v * v for v in groups.values()) <= 3 * (p - 1) ** 2
        tests += 1
    return tests


def quadratic():
    """Check the quadratic inverse formula and both types of local density."""
    pairs = local = 0
    for a, b, c in ((1, -1, -1), (2, 0, -1), (6, 5, -1), (3, 2, -3), (2, 1, -2)):
        for s in range(2, 55):
            if gcd(s, a) > 1:
                continue
            for r in range(2, 83):
                if gcd(r, s) > 1:
                    continue
                m = a * r * r + b * r * s + c * s * s
                if m <= 1:
                    continue
                assert gcd(m, s) == 1
                n = (r * pow(s, -1, m)) % m
                assert (a * n * n + b * n + c) % m == 0
                assert (F(n, m) - F(r, s * m) + F(pow(a * r, -1, s), s)) % 1 == 0
                pairs += 1
        for p in (2, 3, 5, 7, 11, 13, 17, 19):
            rho = sum((a * x * x + b * x + c) % p == 0 for x in range(p))
            points = [
                (x, y) for x in range(p) for y in range(p) if (x or y) and (a % p or y)
            ]
            hits = sum((a * x * x + b * x * y + c * y * y) % p == 0 for x, y in points)
            assert F(hits, len(points)) == F(rho, p + int(a % p != 0))
            local += 1
    return pairs, local


def sieve():
    """Exhaust triples of block counts and three even truncation schedules."""
    tests = 0
    for L in (0, 1, 2):
        for t in product(range(12), repeat=3):
            u, d = [], []
            for j, a in enumerate(t):
                b = 2 * L + 2 * j
                u.append(sum((-1) ** h * comb(a, h) for h in range(b + 1)))
                d.append(comb(a, b + 1))
                assert u[-1] - d[-1] <= int(a == 0) <= u[-1]
            lower = prod(u) - sum(v * prod(u[:i] + u[i + 1 :]) for i, v in enumerate(d))
            assert lower <= int(not any(t))
            tests += 1
    return tests


def field_mul(x, y):
    # alpha^2=1-alpha in Q(sqrt(5)), alpha positive.
    a, b = x
    c, d = y
    return a * c + b * d, a * d + b * c - b * d


def field_prod(terms):
    x = (1, 0)
    for n in terms:
        x = field_mul(x, (n, 1))
    return x


def factors(n):
    """Yield the prime factors of a positive integer with multiplicity."""
    assert n > 0
    p = 2
    while p * p <= n:
        while n % p == 0:
            yield p
            n //= p
        p += 1
    if n > 1:
        yield n


def correlations():
    """Enumerate the cross terms of a finite signed quadratic weight."""
    assert field_prod([4318, 4]) == field_prod([213, 5, 16])
    S = (4, 5, 16, 17, 21, 22)
    D = {
        g: prod(p for p in factors(g * g - g - 1) if p > 4 * block_start(g)) for g in S
    }
    assert all(D[g] > g for g in S)
    assert all((h - g) % p for g, h in combinations(S, 2) for p in factors(D[g]))
    c = {g: F((-1) ** g, g + 2) for g in S}
    v = {g: g for g in S}  # A finite Schur bound with these exact rational weights.
    indices = [m for m in range(4, 5001) if m not in S]
    vals = {m: F((m % 7) - 3, m + 1) for m in indices}
    gram = {}
    for eps in product((-1, 0, 1), repeat=len(S)):
        A = [g for g, sign in zip(S, eps) if sign == 1]
        B = [g for g, sign in zip(S, eps) if sign == -1]
        # Solve (m+alpha)*prod(B)=(n+alpha)*prod(A) by Cramer's rule.
        a, b = field_prod(A)
        r, t = field_prod(B)
        det = a * t - b * r
        if not det:
            if not A and not B:
                for m in indices:
                    gram[m, m] = F(1)
            else:
                assert (a, b) != (r, t)  # a nonunit rational ratio cannot work
            continue
        y, z = b - t, a - b - r + t
        x1, x2 = a * z - b * y, r * z - t * y
        if x1 % det or x2 % det:
            continue
        m, n = x1 // det, x2 // det
        if m not in vals or n not in vals:
            continue
        assert field_prod([m] + B) == field_prod([n] + A)
        assert all((m - g) % D[g] == 0 for g in A)
        assert all((n - g) % D[g] == 0 for g in B)
        assert (m, n) not in gram
        gram[m, n] = prod(c[g] for g in A + B)
    assert gram[4318, 213] == c[4] * c[5] * c[16]
    assert all(gram[n, m] == value for (m, n), value in gram.items())
    mass = sum(abs(value * vals[m] * vals[n]) for (m, n), value in gram.items())
    square = sum(value * vals[m] * vals[n] for (m, n), value in gram.items())
    bound = prod(1 + abs(c[g]) / v[g] for g in S)
    right = F(0)
    for m in indices:
        J = [g for g in S if (m - g) % D[g] == 0]
        assert all(gcd(D[g], D[h]) == 1 for g, h in combinations(J, 2))
        assert (m * m - m - 1) % prod(D[g] for g in J) == 0
        assert all(D[g] <= m for g in J)
        right += vals[m] ** 2 * prod(1 + abs(c[g]) * v[g] for g in J)
    assert 0 <= square <= mass <= bound * right
    return len(indices), len(gram) - len(indices)


def composite():
    """Keep every large prime with its full multiplicity in a cubic example."""
    found, power = 0, 0
    for g in range(6, 350):
        ps = [p for p in factors(cubic(g)) if p > 4 * block_start(g)]
        if len(ps) < 2:
            continue
        D = prod(ps)
        if len(set(ps)) > 1:
            found += 1
        if len(set(ps)) < len(ps):
            power += 1
        for i in range(1, 4):
            m = g + i * D
            assert cubic(m) % D == 0 and D <= m
    assert found and power
    return found, power


def adaptive():
    """Check ordered characters on an adaptive fourth-root grid."""
    # Four successive pairs of fourth roots. The control at each step after
    # the first depends on a previously sampled angle, including at step 4.
    # The frequencies tested have no wraparound in the moments in question.
    # v=(1,1), density numerator = 2 + cos(angle1+angle2-control).
    # Store complex values as integer pairs scaled by the denominator.
    unit = ((1, 0), (0, 1), (-1, 0), (0, -1))
    records = []
    total = 0
    for z in product(range(4), repeat=8):
        controls = (0, z[0], z[1] + z[2], z[0] + z[4] + z[5])
        weight = prod(
            2 + unit[(z[2 * i] + z[2 * i + 1] - a) % 4][0]
            for i, a in enumerate(controls)
        )
        assert 0 < weight <= 2**4 * 2**4
        records.append((z, weight))
        total += weight
    assert total == 4**8 * 2**4

    # Integrate a character by accumulating the four possible values.
    def moment(e):
        bins = [0] * 4
        support = [(i, a) for i, a in enumerate(e) if a]
        for z, wt in records:
            bins[sum(z[i] * a for i, a in support) % 4] += wt
        return F(bins[0] - bins[2], total), F(bins[1] - bins[3], total)

    zero, one = (F(0), F(0)), (F(1), F(0))
    tests = 0
    for cols in ((0,), (1,), (0, 1), (1, 0)):
        for i, k in product(combinations(range(3), len(cols)), repeat=2):
            e = [0] * 8
            for sign, indices in ((1, i), (-1, k)):
                for pos, col in zip(indices, cols):
                    e[2 * pos + col] += sign
                # A common complete occurrence whose mean depends on the past.
                e[6] += sign
                e[7] += sign
            assert moment(e) == (one if i == k else zero)
            tests += 1
    # Two partial vectors (2,1) and (1,0) with different types are correlated.
    assert moment([1, 1, 0, 0, 0, 0, 0, 0]) == (F(1, 4), F(0))
    # The later complete multiplier alone can correlate with an earlier partial.
    assert moment([-1, 0, 1, 1, 0, 0, 0, 0]) == (F(1, 4), F(0))
    return tests, len(records)


def correction():
    """Split exact rational moment data between two lists of nodes."""
    tests = 0
    for k in range(1, 15):
        wanted = [
            F((-1) ** degree * (degree * degree + 2), degree + 3) for degree in range(k)
        ]
        residual = wanted[:]
        for shift in (0, 1):
            xs = [F(3 * i + 1 + shift, 3 * k + 1) for i in range(k)]
            for i, x in enumerate(xs):
                q = [F(1)]
                for j, y in enumerate(xs):
                    if j == i:
                        continue
                    q = [(a - y * b) / (x - y) for a, b in zip([0] + q, q + [0])]
                assert all(
                    sum(a * z**degree for degree, a in enumerate(q)) == int(i == j)
                    for j, z in enumerate(xs)
                )
                phase = (-1) ** (i + shift)
                d = -phase * sum(a * t for a, t in zip(q, wanted)) / 2
                for degree in range(k):
                    residual[degree] += phase * d * x**degree
                tests += 1
        assert not any(residual)
    return tests


def subset_sum():
    """Double-count all subsets of simultaneous congruences in a cubic sample."""
    mods = {}
    for g in range(5, 65):
        D = prod(p for p in factors(cubic(g)) if p > 4 * block_start(g))
        if D > g and all(gcd(g - h, b) == 1 for h, b in mods.items()):
            mods[g] = D
    assert mods[8] == 23**2
    # Check the incidence identity using weight A_C instead of a
    # small power to keep it integral. No claim of a linear bound for c=1.
    counts, lhs, partial = {}, 0, 0
    for m in range(65, 12001):
        hits = [g for g, D in mods.items() if (m - g) % D == 0]
        assert cubic(m) % prod(mods[g] for g in hits) == 0
        assert all(gcd(mods[g], mods[h]) == 1 for g, h in combinations(hits, 2))
        lhs += prod(1 + g for g in hits)
        for k in range(len(hits) + 1):
            for C in combinations(hits, k):
                counts[C] = counts.get(C, 0) + 1
        if (m - 8) % 23 == 0 and 8 not in hits:
            partial += 1
    assert lhs == sum(prod(C) * n for C, n in counts.items())
    assert partial and counts[(8,)] and max(map(len, counts)) >= 2
    for C, number in counts.items():
        modulus = prod(mods[g] for g in C)
        assert abs(number * modulus - (12000 - 64)) <= modulus
    return len(counts), partial


def saving():
    """Compare the two powers of M at the point where their bounds agree."""
    tests = 0
    for d in range(2, 10):
        for eta in (F(1, 10000), F(1, 10), F(2, 3)):
            c = eta / (4 * d * (1 + eta))
            assert (1 + eta) * (1 - 3 * d * c) > 1
            for delta in (F(1, 100), F(1, 5), F(499, 1000)):
                eps = min(delta, c * (1 - 2 * delta)) / 8
                x = 1 / (1 + 2 * c)
                saving = (c * (1 - 2 * delta) - eps) / (1 + 2 * c)
                assert saving > 0
                assert F(1, 2) + x * (F(1, 2) - delta + eps) == 1 - delta - saving
                assert 1 - x * (c + delta - eps) == 1 - delta - saving
                tests += 1
    return tests


def arithmetic():
    """Check a quadratic relation, a shared prime and three lift valuations."""

    # Pair (a,b) stands for a+b*alpha with alpha**2 = 1-alpha.
    def expand(indices):
        a, b = 1, 0
        for n in indices:
            a, b = a * n + b, a + (n - 1) * b
        return a, b

    assert expand([0, 1]) == (1, 0)
    assert expand([4318, 4]) == expand([213, 5, 16]) == (17273, 4321)

    # The monic cubic has no rational root and has a root between -1 and 0.
    primes = {8: (23, 23), 47: (223, 233), 52: (223, 631)}
    D = {g: prod(ps) for g, ps in primes.items()}
    for g, ps in primes.items():
        lower = block_start(g)
        assert lower < g <= 2 * lower
        assert cubic(g) == D[g] * (2 if g == 47 else 1)
        for p in set(ps):
            assert p > 4 * lower
            assert all(p % k for k in range(2, isqrt(p) + 1))
            assert (3 * g * g + 2) % p
    assert all(gcd(h - g, D[g]) == 1 for g, h in combinations(primes, 2))
    assert gcd(D[47], D[52]) == 223
    assert not any((m - 47) % 223 == (m - 52) % 223 == 0 for m in range(223))
    for m, v in ((31, 1), (537, 2), (8472, 3)):
        assert (m - 8) % 23 == 0
        assert cubic(m) % 23**v == 0 and cubic(m) % 23 ** (v + 1)
        assert ((m - 8) % D[8] == 0) == (v >= 2)
    # Exponent 3 satisfies the congruence but is not a multiple of 2.
    return expand([4318, 4]), gcd(D[47], D[52]), D[8]


def ordered_types():
    """Integrate a scalar adaptive law by extracting Laurent coefficients."""
    # Six scalar v_i=2 steps with a_i = z**controls[i] / 4.
    controls = [(), (1,), (-1, 3), (3, -4, 1), (-2, 1, 2, -3), (1, 0, 3, 4, 1)]
    zero = (0,) * len(controls)
    coeff = {zero: F(1)}
    for i, ctrl in enumerate(controls):
        assert len(ctrl) == i
        mode = ctrl + (-2,) + (0,) * (5 - i)
        out = coeff.copy()
        for u, a in coeff.items():
            for sign in (-1, 1):
                t = tuple(x + sign * y for x, y in zip(u, mode))
                out[t] = out.get(t, 0) + a / 4
        coeff = out
    assert coeff[zero] == 1

    def gram(u, v):
        return coeff.get(tuple(b - a for a, b in zip(u, v)), 0)

    count = 0
    for k in range(1, 6):
        for pattern in product((1, 3), repeat=k):
            vectors = []
            for indices in combinations(range(5), k):
                vec = [0] * 5 + [2]  # common, later complete factor
                for i, entry in zip(indices, pattern):
                    vec[i] = entry
                vectors.append(tuple(vec))
            for u, v in product(vectors, repeat=2):
                assert gram(u, v) == int(u == v)
                count += 1
    # Same multiset {1,3}, different orders, different tuples.
    wrong = gram((1, 0, 3, 0, 0, 2), (0, 3, 1, 0, 0, 2))
    assert wrong == F(1, 4)
    return count, wrong


def holder_margins():
    """Rational samples including small exponent gaps and near-maximal c."""
    tests = 0
    for d, eta in product(range(2, 10), (F(1, 10000), F(1, 10), F(2, 3))):
        c = F(99, 100) * eta / (2 * d)
        nu = (2 * d * c + eta) / (2 * (1 + eta))
        assert 2 * d * c < (1 + eta) * nu < eta
        for high in (F(1, 100), F(1, 5), F(499, 1000)):
            eps = c * (1 - high) / 2
            rho = min((F(1, 2) - high) / 4, eps / (4 * (1 + c)))
            for delta in (high / 2, high):
                q = 1 - delta - 2 * rho
                a = (delta - eps + c * q) / (1 - q)
                assert F(1, 2) < q < 1 and a > 1
                assert c * q - a * (1 - q) == -delta + eps
                tests += 1
    return tests


def affine_rows():
    """Use theta=sqrt(2)-1. Pairs below are coefficients of 1 and theta."""
    tests = 0
    rows = [(2, 0), (2, 1), (-2, 1), (-2, 3), (1, 0),
            (F(-3, 2), F(5, 4)), (F(1, 2), F(1, 2))]
    for D in (2, 6, 12, 30):
        q = isqrt(2 * D * D) - D
        assert (q + D) ** 2 < 2 * D**2 < (q + D + 1) ** 2
        for A, B in (rows[:5] if D == 2 else rows):
            m = F(D) / abs(A)
            sign = 1 if A > 0 else -1
            r = m * B + sign * q
            assert m.denominator == r.denominator == 1
            m, r = int(m), int(r)
            start = int(sign < 0)
            assert r >= start
            # The deleted prefix consists exactly of these progression terms.
            prefix = [sign * t for t in range(start, r) if (t - r) % m == 0]
            actual = [sign * (m * n + r) for n in range(24)]
            full = [sign * t for t in range(start, r + 24 * m) if (t - r) % m == 0]
            assert full == prefix + actual
            if A == 2 and D == 2:
                # The exact bases of two tails differing by one initial term.
                assert m == 1 and q == 0 and r == B
                assert prefix == ([0] if B == 1 else [])
                assert (sign * (full[0] - q), sign * D) == (0, 2)
            for n, k in enumerate(actual):
                # alpha = D*theta - q and u_k = sign*(k + alpha).
                assert (m * (n + B), m * A) == (sign * (k - q), sign * D)
                assert F(sign * k - r, m) == n
                tests += 1
    # The indicators of all, even, and odd indices span exactly two rows.
    for k in range(48):
        assert 1 == int(k % 2 == 0) + int(k % 2 == 1)
    return tests


def marked_gram():
    """Check the adjoint formula with signs, two twists and rational nodes.

    The two twists are 1/4 and 3/4. In each column factor out i**n,
    leaving real factors 1 and (-1)**n. The conjugate column phase in
    the correction cancels it. Solve both parts of a complex RHS.
    """
    tests = 0
    for k in range(1, 6):
        nodes = [n for n in range(-2*k-3, 2*k+4) if n]
        rows = list(product((-1, 1), (0, 1), range(k)))
        # Full rank is needed separately on both sides and both parities.
        W = [
            [int(n * sign > 0) * (-1 if n * freq % 2 else 1)
             * F(abs(n), 2*k+4)**l for n in nodes]
            for sign, freq, l in rows
        ]
        A = [[sum(x*y for x, y in zip(u, v)) for v in W] for u in W]
        size = len(A)
        H = [[F(i+1, i+3), F(1-i, i+2)] for i in range(size)]
        aug = [a + b for a, b in zip(A, H)]
        for i in range(size):
            pivot = aug[i][i]
            assert pivot > 0
            aug[i] = [a / pivot for a in aug[i]]
            for j in range(size):
                if i != j:
                    mult = aug[j][i]
                    aug[j] = [a - mult*b for a, b in zip(aug[j], aug[i])]
        for part in (0, 1):
            correction = [-sum(x*u[size+part] for x, u in zip(col, aug))
                          for col in zip(*W)]
            for row, rhs in zip(W, H):
                assert sum(a*b for a, b in zip(row, correction)) == -rhs[part]
                tests += 1
    return tests


def signed_hits():
    """Check the signed geometry for two distinct roots of one prime."""
    roots = (47, 52)
    p = 223
    hits = 0
    for g in roots:
        assert p > 4 * block_start(g)
        assert [n for n in range(-64, 65) if (n-g) % p == 0] == [g]
        for t in range(-40, 41):
            n = g + t * p
            assert cubic(n) % p == 0
            assert sum((n-h) % p == 0 for h in roots) == 1
            if t > 0:
                assert n >= p
            hits += 1
    return hits


def paired_rotations():
    """Two marked conjugate pairs, with arithmetic in the Gaussian rationals."""
    def add(x, y):
        return x[0] + y[0], x[1] + y[1]

    def sub(x, y):
        return x[0] - y[0], x[1] - y[1]

    def conj(x):
        return x[0], -x[1]

    def mul(x, y):
        return x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0]

    def norm2(x):
        return x[0]**2 + x[1]**2

    roots = ((1, 0), (0, 1), (-1, 0), (0, -1))
    plus, minus = (F(1, 7), F(-1, 3)), (F(-2, 5), F(1, 6))
    regular = singular = cross = 0
    for r, s in product(roots, repeat=2):
        # W has rows (1,1) and (conj(r),conj(s)).
        det = 4 - norm2(add(r, s))
        assert det == norm2(sub(r, s))
        cross += norm2(add(r, s))
        if not det:
            assert r == s
            singular += 1
            continue
        # Solve the conjugated equations, then test the original ones.
        rhs = sub(conj(minus), mul(conj(s), plus))
        x = tuple(F(z, det) for z in mul(rhs, sub(r, s)))
        y = sub(plus, x)
        assert add(x, y) == plus
        assert add(mul(r, conj(x)), mul(s, conj(y))) == minus
        t = add(add(plus, mul(r, conj(minus))), x)
        assert mul(r, conj(t)) == add(minus, mul(r, conj(add(plus, x))))
        regular += 1
    return regular, singular, F(cross, len(roots)**2)


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled. Remove -O or -OO.")
    cases = (
        ("Quadratic residues and local densities", quadratic, (6446, 40)),
        ("Fourth moment, prime moduli", fourth_moment, 15),
        ("Lower sieve inequalities", sieve, 5184),
        ("Quadratic indices and ordered off-diagonals", correlations, (4991, 6)),
        ("Several large primes and repeated primes", composite, (31, 1)),
        (
            "Product coordinates, shared prime, prime power",
            arithmetic,
            ((17273, 4321), 223, 529),
        ),
        ("Congruence sets and partial hits", subset_sum, (81, 497)),
        ("Ordered Gram entries and weighted outcomes", adaptive, (36, 65536)),
        (
            "Laurent Gram entries and unordered cross moment",
            ordered_types,
            (1682, F(1, 4)),
        ),
        ("Earlier exponent comparisons", saving, 72),
        ("Incidence and Holder margins", holder_margins, 144),
        ("Affine changes of index", affine_rows, 624),
        ("Signed moment equations", marked_gram, 120),
        ("Signed prime hits", signed_hits, 162),
        ("Conjugate pairs and mean square cross term", paired_rotations, (12, 4, 2)),
        ("Interpolation weights", correction, 210),
    )
    for label, check, expected in cases:
        result = check()
        assert result == expected, (label, result, expected)
        values = result if isinstance(result, tuple) else (result,)
        print(f"{label:<50} {', '.join(map(str, values))}")
    print(f"All {len(cases)} finite checks passed.")


if __name__ == "__main__":
    main()
