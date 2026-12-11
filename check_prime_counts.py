from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, sqrt


SIZES = (16, 512, 8192, 65536, 262144)
IDENTITY_SIZES = (1, 2, 3, 4, 6, 12, 64, 513)
MODULI = (2, 3)


def prime_classes(limit):
    smallest = list(range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if smallest[p] == p:
            for multiple in range(p * p, limit + 1, p):
                if smallest[multiple] == multiple:
                    smallest[multiple] = p
    colors = {2: 2, 3: 3}
    next_color = 0
    for p in range(5, limit + 1):
        if smallest[p] == p:
            colors[p] = next_color
            next_color = 1 - next_color
    return smallest, colors


def build_counts(limit, smallest, colors):
    counts = [(0, 0, 0, 0)] * (limit + 1)
    for n in range(2, limit + 1):
        p = smallest[n]
        old = list(counts[n // p])
        old[colors[p]] += 1
        counts[n] = tuple(old)
    return counts


def trial_counts(n):
    counts = [0, 0, 0, 0]
    next_color = 0
    for p in range(2, n + 1):
        if any(p % k == 0 for k in range(2, isqrt(p) + 1)):
            continue
        if p in (2, 3):
            color = p
        else:
            color = next_color
            next_color = 1 - next_color
        while n % p == 0:
            counts[color] += 1
            n //= p
    assert n == 1
    return tuple(counts)


def check_inclusion_exclusion(counts):
    assert counts[1] == (0, 0, 0, 0)
    assert all(counts[n] == trial_counts(n) for n in range(1, 65))
    cases = 0
    for limit, (u, v) in product(IDENTITY_SIZES, product(range(4), repeat=2)):
        actual = Counter(
            (a, b) for a, b, k, l in counts[1:limit + 1] if (k, l) == (u, v)
        )
        proposed = Counter()
        for divisor, sign in ((1, 1), (2, -1), (3, -1), (6, 1)):
            cutoff = limit // (2**u * 3**v * divisor)
            for a, b, _, _ in counts[1:cutoff + 1]:
                proposed[a, b] += sign
        assert actual == proposed, (limit, u, v, actual, proposed)
        cases += 1
    print(f"Exact inclusion-exclusion identities passed: {cases}")


def multiply(x, y, modulus):
    a, b, c = x
    u, v, w = y
    return ((a + u) % modulus, (b + v) % modulus, (c + w + a * v) % modulus)


def inverse(x, modulus):
    a, b, c = x
    return (-a % modulus, -b % modulus, (a * b - c) % modulus)


def geometric_residue(p, residue, modulus):
    return Fraction(p - 1, p) * Fraction(1, p**residue) / (1 - Fraction(1, p**modulus))


def check_group(modulus):
    points = list(product(range(modulus), repeat=3))
    assert multiply((1, 0, 0), (0, 1, 0), modulus) != multiply(
        (0, 1, 0), (1, 0, 0), modulus
    )
    for x, y in product(points, repeat=2):
        commutator = multiply(
            multiply(multiply(x, y, modulus), inverse(x, modulus), modulus),
            inverse(y, modulus),
            modulus,
        )
        assert commutator[:2] == (0, 0)
        assert all(
            multiply(commutator, z, modulus) == multiply(z, commutator, modulus)
            for z in points
        )
    return points


def values_at(point, residues, modulus):
    a, b, u, v = residues
    x = multiply((a, 0, u), point, modulus)
    y = multiply((0, b, v), point, modulus)
    f = 2 * (x[2] == 0) + (x[0] == 0) - (x[1] == 0)
    g = 2 * (y[2] == 1) - (y[1] == 0)
    return f * g


def direct_values(n, point, modulus):
    a, b, u, v = trial_counts(n)
    x = point
    for _ in range(a):
        x = multiply((1, 0, 0), x, modulus)
    for _ in range(u):
        x = multiply((0, 0, 1), x, modulus)
    y = point
    for _ in range(b):
        y = multiply((0, 1, 0), y, modulus)
    for _ in range(v):
        y = multiply((0, 0, 1), y, modulus)
    return (2 * (x[2] == 0) + (x[0] == 0) - (x[1] == 0)) * (
        2 * (y[2] == 1) - (y[1] == 0)
    )


def mixed_model(modulus):
    residues = list(product(range(modulus), repeat=4))
    weights = {
        (a, b, u, v): geometric_residue(2, u, modulus)
        * geometric_residue(3, v, modulus) / modulus**2
        for a, b, u, v in residues
    }
    assert sum(weights.values()) == 1
    return weights


def norm_gap(points, empirical, model, modulus):
    square = Fraction()
    for point in points:
        value = sum(
            (empirical.get(residues, 0) - weight) * values_at(point, residues, modulus)
            for residues, weight in model.items()
        )
        square += value**2
    return sqrt(float(square / len(points)))


def coordinate_shift_l1(hist, coordinate):
    translated = Counter()
    for key, mass in hist.items():
        target = list(key)
        target[coordinate] += 1
        translated[tuple(target)] = mass
    return sum(abs(hist[key] - translated[key]) for key in hist.keys() | translated.keys())


def main():
    print(f"Sizes={SIZES}, identity sizes={IDENTITY_SIZES}, moduli={MODULI}, seed=none (exhaustive)")
    smallest, colors = prime_classes(max(SIZES))
    counts = build_counts(max(SIZES), smallest, colors)
    check_inclusion_exclusion(counts)

    for limit in SIZES:
        hist = Counter(counts[1:limit + 1])
        differences = [coordinate_shift_l1(hist, j) / limit for j in range(4)]
        assert differences[2] >= 2 * ((limit + 1) // 2) / limit
        print(f"N={limit:6d} empirical coordinate-shift l1 distances {differences}")

    for modulus in MODULI:
        points = check_group(modulus)
        model = mixed_model(modulus)
        for point, n in product(points, range(1, 65)):
            residues = tuple(count % modulus for count in counts[n])
            assert values_at(point, residues, modulus) == direct_values(n, point, modulus)
        print(f"UT(3,F_{modulus}) exact direct-product checks={64 * len(points)}")
        gaps = []
        for limit in SIZES:
            counts_mod = Counter(
                tuple(c % modulus for c in count) for count in counts[1:limit + 1]
            )
            empirical = {key: Fraction(value, limit) for key, value in counts_mod.items()}
            assert sum(empirical.values()) == 1
            gap = norm_gap(points, empirical, model, modulus)
            gaps.append(gap)
            print(f"UT(3,F_{modulus}) N={limit:6d} L2 distance to predicted limit={gap:.9f}")
        assert gaps[-1] < gaps[0]

    print("All checks passed.")


if __name__ == "__main__":
    main()
