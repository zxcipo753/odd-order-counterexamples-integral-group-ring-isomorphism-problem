#!/usr/bin/env python3
"""Five groups of odd order and a central Picard class of their common integral group ring.

F_25 is encoded as a+5*b for a+b*omega. Coefficients of M have the order
Y_A, Y_B, Z_A, Z_B, D. The checks use reductions proved in the text. They
do not enumerate the full groups or prove integral descent. The orbit
and quotient checks use F=f. See main.tex for the comparison with Diego
Garc\u00eda-Lucas, odd_iso_family.tex (5 December 2026), Lemmas 2.3-2.4,
https://github.com/diegog-l/oddiso.
"""
from itertools import product
from math import gcd, isqrt, prod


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


# (ell, j^2, xi, zeta) in the two coefficient fields K.
fields = ((149, 2, (10, 71), (54, 41)), (199, 3, (28, 96), (130, 85)))


def ff_mul(ell, d, v, w):
    a, b = v
    c, h = w
    return ((a*c + d*b*h) % ell, (a*h + b*c) % ell)


def ff_power(ell, d, u, n):
    out = (1, 0)
    while n:
        if n & 1:
            out = ff_mul(ell, d, out, u)
        n //= 2
        u = ff_mul(ell, d, u, u)
    return out


def tensor(u, v):
    return mul[inv[nu]][add[mul[lam][u]][mul[mu][v]]]


def check_representations():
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
    values = [boundary(tuple(mul[t][x] for x in f)) for t in k]
    assert values == [0, 2, 4, 1, 3]
    assert all(values[i] != values[j] for i in k for j in range(i))
    print("Twist fibers:", sizes, "with exactly 125 liftable differences")


def section(L):
    if L == full:
        return [0]
    if L == zero:
        return list(E)
    return sorted(next(T for T in lines if T != L))


reps = {L: section(L) for L in spaces}
coset = {L: {add[u][y]: u for u in reps[L] for y in L} for L in spaces}
# All local maps and both comparison grids below use the twist F=f.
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
    print("Local maps for F=f: coefficient relation for all seven proper subspaces")


def kernel(rho):
    return frozenset(x for x in E if pair[rho][x] == 0)


def correction(J, delta):
    feasible = [y for y in J if all(pair[x][add[delta][y]] == 0 for x in J)]
    assert len(feasible) == 1
    return feasible[0]


def comparison_counts(subspaces):
    # In the corner and transport equations keep the P-coordinate and the
    # label of the commuting rational unit separate. Its existence and
    # fifth-power relation are proved by the Fourier calculation in the paper.
    norb = ncell = ntr = 0
    corrected = {L: 0 for L in subspaces if len(L) == 5}
    for A, B in product(subspaces, repeat=2):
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
                y = correction(J, delta)
                tag = neg[y]
                w0 = (0, (0, 0, 0, add[delta][y], 0))
                if y:
                    assert A == B == J
                    uncorrected = (0, (0, 0, 0, delta, 0))
                    assert any(pm(uncorrected, b[x]) != pm(a[x], uncorrected)
                               for x in J)
                    corrected[J] += 1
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
    assert all(count == 4 for count in corrected.values())
    return norb, ncell, ntr, sum(corrected.values())


def check_comparison():
    # One grid per ordered subspace pair, without Fourier multiplicities.
    label_lines = [kernel(rho) for rho in (lam, mu, nu)]
    assert len(set(label_lines)) == 3 and set(label_lines) <= set(lines)
    for name, subspaces, expected in (
            ("all six lines", spaces, (159, 3135, 78375, 24)),
            ("three realizable line types", [zero, *label_lines, full],
             (84, 1680, 42000, 12))):
        counts = comparison_counts(subspaces)
        assert counts == expected
        orbits, cells, transports, corrections = counts
        print(f"Comparison for F=f ({name}): {orbits} orbits, {cells} cells, "
              f"{transports} transports, {corrections} corrections")


def check_nonlinear():
    # phi(y) = Tr_{K/F_ell}(y_0). Check the matching indices of B_phi.
    matches = {(u, v) for u, v in product(E, repeat=2) if tensor(u, v) == 0}
    assert matches == {(u, mul[neg[lam]][mul[inv[mu]][u]]) for u in E}
    assert {v for _, v in matches} == full
    J = kernel(nu)
    x0 = enc(1, 1)
    assert J == {mul[t][x0] for t in k}
    delta = sub[d(J, 1)][d(J, 0)]
    assert (cs[J], delta) == (enc(4, 2), enc(4, 1))
    assert (pair[x0][delta], pair[x0][x0]) == (2, 1)
    k0 = correction(J, delta)
    assert k0 == enc(3, 3)
    assert [pair[rho][neg[k0]] for rho in (lam, mu, nu)] == [4, 1, 0]
    for ell, disc, _, zeta in fields:
        basis = ((1, 0), (0, 1))
        gram = [[2*ff_mul(ell, disc, a, b)[0] % ell for b in basis] for a in basis]
        assert gram == [[2, 0], [0, 2*disc]]
        # Test each nonidentity power of Z(-k0) on every field element
        # against both basis vectors of the other input. These are scalar
        # checks on the matched coordinates, not a list of all ell^50 indices.
        for t in range(1, 5):
            z = mul[t][neg[k0]]
            left = ff_power(ell, disc, zeta, pair[lam][z])
            right = ff_power(ell, disc, zeta, pair[mu][z])
            assert ff_mul(ell, disc, left, right) == (1, 0)
            assert pair[nu][z] == 0
            images = [ff_mul(ell, disc, right, b) for b in basis]
            for a in product(range(ell), repeat=2):
                image = ff_mul(ell, disc, left, a)
                assert (image == a) == (a == (0, 0))
                for b, other in zip(basis, images):
                    assert ff_mul(ell, disc, image, other) == ff_mul(ell, disc, a, b)
    print("Nonlinear correction for F=f: matching, trace pairing and reciprocal actions OK")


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
                assert out == ej[(j + form[mul[c][x]]) % 5]
                targets.add(ej.index(out))
            assert targets == set(k)
        # After transporting the entries, the product of z^j is 1.
        assert translate(ej[0], mul[sum(k) % 5][z]) == ej[0]
    assert sums(outer) == [25] + [0]*124
    for i, j in product(range(7), repeat=2):
        assert times(outer[i], outer[j]) == scale(25 if i == j else 0, outer[i])
    print("QP for F=f: 7 central projectors, 30 subprojectors, conjugation OK")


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


def quotient_product(terms, d):
    """Multiply the scaled transvections in a five-entry quotient block.

    Work over Z[C_5] before mapping the generator z to z e_0 in the
    corner. Entry (i,j) is a vector of coefficients of 1,z,...,z^4.
    """
    matrix = [[[int(i == j and h == 0) for h in k] for j in k] for i in k]
    for i, j, sign, power in terms:
        # Right multiplication adds sign*d*z^power times column i to j.
        assert i != j
        for row in matrix:
            for h, coeff in enumerate(row[i]):
                row[j][(h + power) % 5] += sign*d*coeff
    return matrix


def check_precision_150():
    # Section 9.1 for c_vartheta != 0, in increasing index order.
    # Each W(z^j)W(-1) uses the ordered positions (j,0).
    terms = []
    for j in range(1, 5):
        terms.extend([(j, 0, 1, j), (0, j, -1, -j), (j, 0, 1, j),
                      (j, 0, -1, 0), (0, j, 1, 0), (j, 0, -1, 0)])
    reverse = [(i, j, -s, h) for i, j, s, h in reversed(terms)]
    assert len(terms) == 24
    ident = quotient_product([], 0)
    for factors, sign in ((terms, 1), (reverse, -1)):
        w = quotient_product(factors, 1)
        for i, j, h in product(k, repeat=3):
            assert w[i][j][h] == int(i == j and h == sign*i % 5)

    primes = (5, 149, 199)
    a = 150
    modulus = prod(p**a for p in primes)
    for r in (199, 5):
        local_modulus = r**a
        m = modulus // local_modulus
        d = m * pow(m, -1, local_modulus)
        assert 0 <= d < modulus and len(str(d)) == 776
        assert all(d % p**a == int(p == r) for p in primes)
        for factors, inverse in ((terms, reverse), (reverse, terms)):
            u = quotient_product(factors, d)
            w = quotient_product(factors, 1)
            assert quotient_product(factors + inverse, d) == ident
            for i, j, h in product(k, repeat=3):
                coeff = u[i][j][h]
                assert (coeff - ident[i][j][h]) % m == 0
                assert (coeff - w[i][j][h]) % local_modulus == 0
        if r == 5:
            # The Picard class has order five. The unit need not.
            # z -> 3 mod 11 respects 1+z+...+z^4 = 0 on the corner.
            assert d % 11 == 6 and sum(3**h for h in k) % 11 == 0
            forward = quotient_product(terms, d)
            reduced = [[sum(c*3**h for h, c in enumerate(entry)) % 11
                        for entry in row] for row in forward]
            assert mp([reduced]*5)[0][0] % 11 == 8
        print(f"CRT precision {a}, r={r}: residues, 24 quotient factors, "
              "inverse and both congruences OK")


def main():
    check_field()
    check_group()
    check_representations()
    check_nonisomorphism()
    check_twists()
    check_local()
    check_comparison()
    check_nonlinear()
    check_trivial()
    check_factorization()
    check_precision_150()
    print("PASS: finite checks only. See main.tex for the algebraic proofs.")


if __name__ == '__main__':
    main()
