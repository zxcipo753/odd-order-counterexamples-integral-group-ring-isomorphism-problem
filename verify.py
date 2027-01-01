#!/usr/bin/env python3
"""Finite checks for odd-order groups with isomorphic integral group rings.

F_25 is encoded as a+5*b for a+b*omega. Coefficients of M have the order
Y_A, Y_B, Z_A, Z_B, D. The checks use reductions proved in the text. They
do not enumerate the full groups or presume that local freeness is enough.
"""
from itertools import product
from math import gcd, isqrt


if not __debug__:
    raise RuntimeError("run with assertions enabled")

k = range(5)
E = range(25)
one, om = 1, 5
lam, mu, nu = one, 7, 8


def enc(a, b):
    return a % 5 + 5 * (b % 5)


add = [[enc(x % 5 + y % 5, x // 5 + y // 5) for y in E] for x in E]
neg = [enc(-(x % 5), -(x // 5)) for x in E]
sub = [[add[x][neg[y]] for y in E] for x in E]
mul = [[enc((x % 5) * (y % 5) + 2 * (x // 5) * (y // 5),
            (x % 5) * (y // 5) + (x // 5) * (y % 5)) for y in E] for x in E]
inv = {x: mul[x].index(1) for x in E if x}
fr = [enc(x % 5, -(x // 5)) for x in E]
tr = [add[x][fr[x]] for x in E]
pair = [[tr[mul[x][y]] for y in E] for x in E]
f = tuple(mul[om][fr[x]] for x in E)
identity = tuple(E)
zero_map = (0,) * 25
full = frozenset(E)
zero = frozenset([0])
lines = sorted({frozenset(mul[x][t] for t in k) for x in E if x},
               key=lambda L: sorted(L))
proper = [zero] + lines
spaces = proper + [full]
scalars = {tuple(mul[c]) for c in E}


def lin(a, b):
    return tuple(add[mul[x % 5][a]][mul[x // 5][b]] for x in E)


linear = [lin(a, b) for a, b in product(E, repeat=2)]


def minus(g, h):
    return tuple(sub[x][y] for x, y in zip(g, h))


def check_field():
    assert mul[om][om] == 2 and len(lines) == 6
    assert len(set(linear)) == 625 and f in linear and f not in scalars
    assert all(pair[x][x] != 0 for x in E if x)
    assert all(tr[x] < 5 and fr[x] == mul[mul[mul[mul[x][x]][x]][x]][x]
               for x in E)
    assert (pair[1][f[om]] - pair[om][f[1]]) % 5 == 2
    for x, y, z in product(E, repeat=3):
        assert mul[x][mul[y][z]] == mul[mul[x][y]][z]
        assert mul[x][add[y][z]] == add[mul[x][y]][mul[x][z]]


# Multiplication in P with the base-five carries from the power relation.
nil = (0, 0, 0, 0, 0)
mbasis = [tuple(a if i == j else 0 for j in range(5))
          for i in range(5) for a in ((1, 5) if i != 4 else (1,))]
carry = [[enc((x % 5 + y % 5) // 5, (x // 5 + y // 5) // 5)
          for y in E] for x in E]


def ma(m, n):
    return (add[m[0]][n[0]], add[m[1]][n[1]], add[m[2]][n[2]],
            add[m[3]][n[3]], (m[4] + n[4]) % 5)


def mn(m):
    return neg[m[0]], neg[m[1]], neg[m[2]], neg[m[3]], -m[4] % 5


def diag(z):
    return (0, 0, z, z, 0)


def action(x, m):
    a, b, z, w, d = m
    y, u = mul[x][a], mul[x][b]
    return (a, b, add[z][y], add[w][u],
            (d + pair[x][sub[z][w]] + 3 * pair[x][sub[y][u]]) % 5)


def pm(s, t):
    x, m = s
    y, n = t
    return (add[x][y], ma(diag(carry[x][y]), ma(action(neg[y], m), n)))


def pi(s):
    x, m = s
    return neg[x], mn(ma(action(x, m), diag(carry[x][neg[x]])))


def conj(s, t):
    return pm(pm(s, t), pi(s))


def ga(c):
    return (0, (neg[c], 0, 0, 0, 0))


def gb(c):
    return (0, (0, neg[c], 0, 0, 0))


def alpha(s):
    return s[0], ma(s[1], diag(f[s[0]]))


lifts = [(x, nil) for x in E]
unit = lifts[0]


def check_group():
    assert len(mbasis) == 9
    for x, y in product(E, repeat=2):
        for m in mbasis:
            assert action(x, action(y, m)) == action(add[x][y], m)
        for z in E:
            assert add[carry[x][y]][carry[add[x][y]][z]] == (
                add[carry[y][z]][carry[x][add[y][z]]])
        s, t = lifts[x], lifts[y]
        assert alpha(pm(s, t)) == pm(alpha(s), alpha(t))
        c = y
        h = (3 * pair[mul[x][x]][c]) % 5
        assert pm(pi(s), conj(ga(c), s)) == (0, (0, 0, mul[c][x], 0, -h % 5))
        assert pm(pi(s), conj(gb(c), s)) == (0, (0, 0, 0, mul[c][x], h))
    for x in E:
        c = mul[f[x]][inv[x]] if x else 0
        for m in [nil] + mbasis:
            s = (x, m)
            assert pm(s, pi(s)) == pm(pi(s), s) == unit
            assert conj(pm(ga(c), gb(c)), s) == alpha(s)
            power, image = unit, s
            for _ in k:
                power, image = pm(power, s), alpha(image)
            assert power == (0, diag(x)) and image == s
    print("P: carries, 9 basis directions, power map and both conjugations OK")


def ff_power(ell, d, u, n):
    # Square root j of d, over the indicated prime field.
    def times(v, w):
        a, b = v
        c, h = w
        return ((a*c + d*b*h) % ell, (a*h + b*c) % ell)
    out = (1, 0)
    while n:
        if n & 1:
            out = times(out, u)
        n //= 2
        u = times(u, u)
    return out


def tensor(u, v):
    return mul[inv[nu]][add[mul[lam][u]][mul[mu][v]]]


def check_representations():
    fields = [(149, 2, (10, 71), (54, 41)), (199, 3, (28, 96), (130, 85))]
    for ell, d, xi, zeta in fields:
        assert all(ell % i for i in range(2, isqrt(ell) + 1))
        assert pow(d, (ell-1)//2, ell) == ell-1
        assert ff_power(ell, d, xi, 5) == zeta != (1, 0)
        assert ff_power(ell, d, zeta, 5) == (1, 0)
        assert ff_power(ell, d, xi, ell) == (xi[0], -xi[1] % ell)
        assert gcd(ell-1, 5) == gcd(ell, 5) == 1
    # Work in exponents of xi for the lifts and of zeta for Y and Z.
    for a, b in product(range(25), repeat=2):
        x = enc(a, b)
        for rho, power in ((lam, 2*a), (mu, 4*a+4*b), (nu, 6*a+4*b)):
            assert power % 5 == pair[rho][x]
    assert len({(pair[lam][z], pair[mu][z]) for z in E}) == 25
    for rho in (lam, mu, nu):
        weights = [tuple(-pair[mul[rho][u]][y] % 5 for y in E) for u in E]
        assert len(set(weights)) == 25
        for x, y, u in product(E, repeat=3):
            assert (weights[u][y]-weights[add[u][x]][y]) % 5 == (
                pair[rho][mul[x][y]])
    assert {tensor(0, v) for v in E} == {tensor(u, 0) for u in E} == full
    for u, v, x in product(E, repeat=3):
        w = tensor(u, v)
        assert tensor(add[u][x], add[v][x]) == add[w][x]
        assert (pair[mul[lam][u]][x] + pair[mul[mu][v]][x]) % 5 == (
            pair[mul[nu][w]][x])
        assert tensor(neg[u], neg[v]) == neg[w]
    print("A,B: field roots, Q relations, distinct weights and tensor OK")


def check_nonisomorphism():
    invertible = [g for g in linear if len(set(g)) == 25]
    assert len(invertible) == 480
    semilinear = []
    normal = []
    label_vectors = {tuple(pair[rho]) for rho in (lam, neg[lam], mu, neg[mu])}
    for g in invertible:
        # The relation T(xy) = T(x)S(y) determines S at x = 1.
        s = [mul[inv[g[1]]][v] for v in g]
        if not all(g[mul[x][y]] == mul[g[x]][s[y]] for x, y in product(E, repeat=2)):
            continue
        semilinear.append(g)
        if {tuple(w[g[x]] for x in E) for w in label_vectors} == label_vectors:
            normal.append(g)
    assert len(semilinear) == 48
    assert set(normal) == {identity, tuple(neg)}
    for eps in (1, 4):
        possible = {g for g in linear if all(
            pair[mul[eps][x]][g[y]] == pair[mul[eps][mul[x][y]]][g[1]]
            for x, y in product(E, repeat=2))}
        assert possible == scalars
    symmetric = {g for g in linear if all(pair[x][g[y]] == pair[y][g[x]]
                                         for x, y in product(E, repeat=2))}
    assert len(symmetric) == 125 and f not in symmetric and tuple(fr) in symmetric
    # In the D-coordinate only the differences h_A-h_B and c_A-c_B matter.
    # Recompute [image(t(1)),image(t(omega))] in P for every difference.
    for eps, h, c in product((1, 4), linear, E):
        def lift(x):
            y = mul[c][x]
            z = sub[h[x]][mul[3*eps % 5][mul[x][y]]]
            return mul[eps][x], (y, 0, z, 0, 0)
        a, b = lift(1), lift(om)
        assert (pm(a, b) == pm(b, a)) == (h in symmetric)
    short_test = {h for h in linear if all(
        pair[lam][h[u]] == pair[nu][h[tensor(u, 0)]] for u in E)}
    assert short_test == scalars
    # Check the full tensor equality after division by the equality at (0,0).
    # This uses the quadratic term as well as the trace test on the odd part.
    passed = []
    labels = [(u, v, tensor(u, v)) for u, v in product(E, repeat=2)]
    for c, h in product(E, linear):
        exponent = [sub[h[x]][mul[3][mul[c][mul[x][x]]]] for x in E]
        if all((pair[lam][exponent[u]] + pair[mu][exponent[v]]) % 5 ==
               pair[nu][exponent[w]] for u, v, w in labels):
            passed.append((c, h))
    assert set(passed) == {(0, h) for h in scalars}

    def survivors(twist):
        # Invert the two membership constraints eps*h_A, eps*h_B+twist
        # in the space of multipliers. The b_i*c_i terms lie in that space.
        count = 0
        for eps, left, right in product((1, 4), short_test, short_test):
            ha = tuple(mul[eps][x] for x in left)
            hb = tuple(mul[eps][x] for x in minus(right, twist))
            count += minus(ha, hb) in symmetric
        return count

    counts = [survivors(t) for t in (zero_map, tuple(fr), f)]
    assert counts == [1250, 1250, 0]
    print("Nonisomorphism: 480 -> 48 -> 2 maps on X, 25/625 pass the trace test")
    print("Commutator tests: 31,250 generator pairs, 15,625 tensor tests")
    print("Survivors for zero, Frobenius, omega*Frobenius:", counts)


def check_twists():
    # For every twist difference, check t(x)t(y) against the
    # proposed lift, using the carries in P. The lift fixes all of M.
    def boundary(h):
        return (pair[1][h[om]] - pair[om][h[1]]) % 5

    sizes = [0]*5
    for h in linear:
        value = boundary(h)
        sizes[value] += 1
        images = [(x, (0, 0, 0, h[x], 3*pair[x][h[x]] % 5)) for x in E]
        hom = all(pm(images[x], images[y]) ==
                  (add[x][y], ma(images[add[x][y]][1], diag(carry[x][y])))
                  for x, y in product(E, repeat=2))
        assert hom == (value == 0)
    assert sizes == [125]*5
    assert {boundary(tuple(mul[a][x] for x in f)) for a in k} == set(k)
    print("Twist fibers:", sizes, "with exactly 125 liftable differences")


def section(L):
    if L == full:
        return [0]
    if L == zero:
        return list(E)
    return sorted(next(T for T in lines if T != L))


reps = {L: section(L) for L in spaces}
coset = {L: {add[u][y]: u for u in reps[L] for y in L} for L in spaces}
cs = {L: (0 if L == zero else mul[f[x]][inv[x]])
      for L in proper for x in [max(L)]}


def d(L, x):
    return 0 if L == full else sub[mul[cs[L]][x]][f[x]]


def sigma(L, i, s):
    if L == full:
        return alpha(s) if i == 0 else s
    return conj(gb(cs[L]), s)


def check_local():
    # All subspaces allowed by the fifth-power test are included, even if
    # only a subset can occur among the actual character idempotents.
    for L in spaces:
        assert len(reps[L]) * len(L) == len(coset[L]) == 25
        if L == full:
            continue
        assert all(d(L, x) == 0 for x in L)
        for u, x in product(E, repeat=2):
            v = coset[L][add[u][x]]
            assert d(L, v) == d(L, add[u][x])
            assert add[d(L, v)][f[x]] == add[d(L, u)][mul[cs[L]][x]]
            s = lifts[x]
            assert sigma(L, 0, s) == sigma(L, 1, s)
            assert pm(pi(s), sigma(L, 0, s))[1][:4] == (0, 0, 0, mul[cs[L]][x])
    print("Local maps: coefficient relation for all seven proper subspaces")


def check_comparison():
    # In the corner and transport equations keep the P-coordinate and the
    # label of the commuting rational unit separate. Its existence and
    # fifth-power relation are proved by the Fourier calculation in the paper.
    norb = ncell = corrected = ntr = 0
    for A, B in product(spaces, repeat=2):
        if A == B == full:
            continue
        a = {x: sigma(A, 0, lifts[x]) for x in E}
        b = {x: sigma(B, 1, lifts[x]) for x in E}
        J = A & B
        assert J in proper
        grid = set(product(reps[A], reps[B]))
        while grid:
            norb += 1
            u, v = min(grid)
            if full in (A, B):
                assert (u, v) == (0, 0)
            delta = sub[d(A, u)][d(B, v)]
            tag = 0
            if B == full:
                w0 = gb(cs[A])
            elif A == full:
                w0 = ga(cs[B])
            else:
                feasible = [y for y in J if all(
                    pair[x][add[delta][y]] == 0 for x in J)]
                assert len(feasible) == 1
                y = feasible[0]
                tag = neg[y]
                w0 = (0, (0, 0, 0, add[delta][y], 0))
                if y:
                    assert A == B == J
                    assert any(pair[x][delta] for x in J)
                    corrected += 1
            for x in J:
                assert pm(w0, b[x]) == pm(a[x], w0)
            # Transport by lifts of one linear complement of the intersection.
            orbit = {}
            total = unit
            for x in reps[J]:
                uv = (coset[A][add[u][x]], coset[B][add[v][x]])
                grid.remove(uv)
                s = lifts[x]
                w = pm(pm(a[x], w0), pi(b[x]))
                assert w[0] == 0
                orbit[uv] = w
                total = pm(total, conj(pi(s), w))
                ncell += 1
            assert total == unit and len(orbit) in (5, 25)
            assert mul[len(orbit) % 5][tag] == 0
            for (i, j), w in orbit.items():
                ya, yb, za, zb, _ = w[1]
                if A != full:
                    assert (ya, za) == (0, 0)
                if B != full:
                    assert tag in B and yb == 0
                    assert add[zb][tag] == sub[d(A, i)][d(B, j)]
                for x in E:
                    target = (coset[A][add[i][x]], coset[B][add[j][x]])
                    assert pm(orbit[target], b[x]) == pm(a[x], w)
                    ntr += 1
    assert (norb, ncell, corrected, ntr) == (159, 3135, 24, 78375)
    print("Comparison: 159 orbits, 3135 cells, 78375 transports, 24 corrections")


# In the last component use integer coefficient vectors in the group
# algebra of <g> x Z_Delta(E), in the order (power of g, central element).
small = range(125)
plus = [[25*((i//25+j//25) % 5) + add[i % 25][j % 25] for j in small]
        for i in small]


def times(a, b):
    result = [0] * 125
    nonzero = [(j, y) for j, y in enumerate(b) if y]
    for i, x in enumerate(a):
        if x:
            row = plus[i]
            for j, y in nonzero:
                result[row[j]] += x*y
    return result


def translate(a, i):
    out = [0] * 125
    for j, x in enumerate(a):
        out[plus[i][j]] = x
    return out


def sums(arrays):
    return [sum(column) for column in zip(*arrays)]


def scale(n, a):
    return [x*n for x in a]


def check_trivial():
    # The outer projectors are scaled by 25, and each of their 5
    # subprojectors by 125, to keep every convolution integral.
    trivial = [int(t < 25) for t in small]
    outer = [trivial]
    for L in lines:
        form = next(w for w in pair if {x for x in E if w[x] == 0} == L)
        z = form.index(1)
        choices = [c for c in E if all(form[mul[c][x]] == form[f[x]] for x in E)]
        assert len(choices) == 1 and choices[0] != 0
        c = choices[0]
        e = [5*int(t in L) - trivial[t] for t in small]
        outer.append(e)
        for x in E:
            assert translate(e, mul[c][x]) == translate(e, f[x])
        ej = []
        for j in k:
            subgroup = [0]*125
            for a in k:
                subgroup[25*a + mul[(-a*j) % 5][z]] = 1
            ej.append(times(e, subgroup))
        assert sums(ej) == scale(5, e)
        for i, j in product(k, repeat=2):
            assert times(ej[i], ej[j]) == scale(125 if i == j else 0, ej[i])
        for j in k:
            assert translate(ej[j], 25) == translate(ej[j], mul[j][z])
            targets = set()
            for x in E:
                out = [0]*125
                for t in small:
                    a, u = divmod(t, 25)
                    out[25*a + sub[u][mul[a][mul[c][x]]]] = ej[j][t]
                targets.add(ej.index(out))
            assert targets == set(k)
        # After transporting the entries, the product of z^j is 1.
        assert translate(ej[0], mul[sum(k) % 5][z]) == ej[0]
    assert sums(outer) == [25] + [0]*124
    for i, j in product(range(7), repeat=2):
        assert times(outer[i], outer[j]) == scale(25 if i == j else 0, outer[i])
    print("QP component: 7 central projectors, 30 subprojectors, conjugation OK")


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def elementary(n, i, j, a):
    out = eye(n)
    out[i][j] += a
    return out


def mp(factors):
    out = eye(len(factors[0]))
    for a in factors:
        out = matmul(out, a)
    return out


def check_factorization():
    # Noncommuting p, n with pn=n, np=0, embedded in 2 by 2 blocks.
    for b in (-7, 1, 4):
        assert mp([elementary(4, 0, 2, 1), elementary(4, 2, 1, b),
                   elementary(4, 0, 2, -1), elementary(4, 2, 1, -b)]) == (
                       elementary(4, 0, 1, b))
    # Exercise the direct approximation on elementary factors of a rational
    # diagonal matrix with bad primes 5, 149 and 199. This is just a control.
    from fractions import Fraction as F
    r = 199
    z = F(5*149, r)

    def factors(a):
        return [(0, 1, a), (1, 0, -1/a), (0, 1, a)]

    terms = factors(z) + factors(F(-1))

    def scaled(d):
        return mp([elementary(2, i, j, d*x) for i, j, x in terms])

    def invert(a):
        (u, v), (w, t) = a
        assert u*t-v*w == 1
        return [[t, -v], [-w, u]]

    def local_unit(a, l):
        return all(x.denominator % l for b in (a, invert(a)) for row in b for x in row)

    w = scaled(1)
    assert w == [[z, 0], [0, 1/z]]
    m = (5*149)**9
    d = m * pow(m, -1, r**9)
    u = scaled(d)
    assert all(local_unit(u, l) for l in (5, 149))
    assert local_unit(matmul(u, invert(w)), r)
    print("Stabilization and direct approximation controls OK")


def main():
    check_field()
    check_group()
    check_representations()
    check_nonisomorphism()
    check_twists()
    check_local()
    check_comparison()
    check_trivial()
    check_factorization()
    print("PASS: finite checks only. See main.tex for the algebraic proofs.")


if __name__ == '__main__':
    main()
