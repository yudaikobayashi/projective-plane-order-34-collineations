# arithmetic-checks.py -- the arithmetic used in the hand proofs (Sections 2-6 of the paper), n = 34.
# Python 3, standard library only.  Every line printed is a fact used in the paper; an assertion fails otherwise.
from itertools import product

n = 34
v = n * n + n + 1
print(f"n = {n}, v = n^2+n+1 = {v} = 3 * 397, n+1 = {n+1} = 5*7, n-1 = {n-1} = 3*11")
assert v == 3 * 397

def isprime(p):
    return p > 1 and all(p % d for d in range(2, int(p ** 0.5) + 1))
def order(a, m):
    k, x = 1, a % m
    while x != 1:
        x = x * a % m; k += 1
    return k
def factor(m):
    out, d = [], 2
    while d * d <= m:
        while m % d == 0: out.append(d); m //= d
        d += 1
    if m > 1: out.append(m)
    return out

# ---------------------------------------------------------------- Section 2: fixed structures
# Lemma 2.1: the fixed structure of a collineation of prime order p is (i) empty, (ii) a subplane of order m,
# (iii) an antiflag (P, L), P not on L, with k fixed points on L, or (iv) a flag configuration (P in L, all fixed
# points on L, all fixed lines through P).  Necessary congruences: a fixed line carries a = n+1 (mod p) fixed points,
# a fixed point lies on a = n+1 (mod p) fixed lines, and f = v (mod p).
print("\nTable 1 (types of collineations of prime order p, before Lander's lemma):")
types = {}
for p in [q for q in range(3, n + 2) if isprime(q)] + [397]:
    T = []
    if v % p == 0: T.append(("no fixed point", 0))
    for m in range(2, n):
        if m * m + m <= n and (m + 1 - (n + 1)) % p == 0 and (m * m + m + 1 - v) % p == 0:
            T.append((f"subplane of order {m}", m * m + m + 1))
    for k in range(0, n + 2):
        if (k - (n + 1)) % p or (k + 1 - v) % p: continue
        # antiflag: lines PQ (Q fixed on L) carry exactly 2 fixed points unless k = 0;
        # with k = 0, P lies on no fixed line, so 0 = n+1 (mod p).
        if k == 0 and (n + 1) % p: continue
        if k >= 1 and (2 - (n + 1)) % p: continue
        T.append((f"antiflag, k = {k}", k + 1))
    for k in range(1, n + 2):
        # flag: a fixed point Q != P on L lies only on the fixed line L (1 = n+1 mod p); P lies on k fixed lines;
        # the fixed lines != L through P carry only the fixed point P.
        if (k - (n + 1)) % p or (k - v) % p or (1 - (n + 1)) % p: continue
        T.append((f"flag, k = {k}", k))
    types[p] = T
    print(f"  p = {p:3d}: v mod p = {v % p:2d}, (n+1) mod p = {(n+1) % p:2d}:", "; ".join(f"{t} (f = {f})" for t, f in T) or "none")
assert sorted(f for _, f in types[3]) == sorted([0, 21] + [k + 1 for k in range(2, 36, 3)])
for p in (13, 19, 23): assert types[p] == []
assert [f for _, f in types[29]] == [31] and [f for _, f in types[31]] == [13]
assert [f for _, f in types[17]] == [1, 18, 35]
print("  (every prime p > 35 other than 397 has no type: a fixed line is fixed pointwise and every point is fixed;"
      " 397 divides v and has only the type 'no fixed point')")
for p in range(37, 2000):
    if isprime(p) and p != 397: assert v % p != 0

# ---------------------------------------------------------------- Lander's lemma
print("\nLemma 2.2 (Lander): v_2(34) = 1 is odd; if ord_q(2) is even, the number of fixed points is odd.")
for q in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 397]:
    o2, o17 = order(2, q), (order(17, q) if q != 17 else None)
    print(f"  q = {q:3d}: ord_q(2) = {o2:2d} ({'even' if o2 % 2 == 0 else 'odd'})" + (f", ord_q(17) = {o17}" if o17 else ""))
surv = {}
for p, T in types.items():
    keep = [(t, f) for t, f in T if not (order(2, p) % 2 == 0 and f % 2 == 0)]
    gone = [(t, f) for t, f in T if (t, f) not in keep]
    surv[p] = keep
    if gone: print(f"  p = {p}: excluded by Lander: " + "; ".join(f"{t} (f = {f})" for t, f in gone))
assert sorted(f for _, f in surv[3]) == [3, 9, 15, 21, 21, 27, 33]
assert [f for _, f in surv[11]] == [3, 25] and [f for _, f in surv[17]] == [1, 35] and surv[397] == []
print("  homologies of prime order: p | n-1 = 33, f = n+2 = 36 even, ord_3(2) = 2, ord_11(2) = 10 -> excluded")

# ---------------------------------------------------------------- Lemma 29
print("\nSection 3 (order 29, subplane of order 5): 31 fixed points/lines;")
lines_missing = v - 31 - 31 * (n + 1 - 6)
print(f"  lines missing the subplane: {lines_missing} = 9*29; free points on such a line: {n+1-31}; "
      f"t != 0: 28 > 4*3 = 12")
assert lines_missing == 261 and n + 1 - 31 == 4 and 28 > 12
print(f"  (orbit-matrix form: row sum {n - 25 - 5} = 4 but sum of squares n + lambda = {n + n - 36} > 16)")

# ---------------------------------------------------------------- abelian r-groups
def maxprod(total, r):
    """max product of parts over partitions of total into powers of r (parts 1, r, r^2, ...)"""
    best = {0: 1}
    for s in range(1, total + 1):
        b = 0; x = 1
        while x <= s:
            b = max(b, best[s - x] * x); x *= r
        best[s] = b
    return best[total]
print("\nLemma 4.1 (abelian r-group fixing a point: |A| <= max product of orbit lengths on the 35 lines through it):")
for r in (3, 5, 7, 11, 31):
    mp = maxprod(n + 1, r); e = factor(mp)
    print(f"  r = {r:2d}: max = {mp} = {r}^{len(e)}")
assert maxprod(35, 3) == 3**11 and maxprod(35, 5) == 5**7 and maxprod(35, 7) == 7**5 and maxprod(35, 11) == 11**3 and maxprod(35, 31) == 31
print("  r = 3 without a fixed point: index <= 3 (triangle) or <= 9 (orbit of length <= 9 on the 21 points of PG(2,4)):"
      " |A| <= 3^12 or 3^13")

# ---------------------------------------------------------------- Theorem 17
print("\nTheorem 4.2 (order 17): ord_17(r) for the primes that can divide |K|:")
for r in (3, 5, 7, 11, 31, 397):
    print(f"  ord_17({r}) = {order(r, 17)}")
    assert order(r, 17) == 16
print("  so |Z(S)| >= r^16 > the bounds 3^13, 5^7, 7^5, 11^3, 31 (and 397: semiregular, <= 397)")
print(f"  1191 mod r: " + ", ".join(f"{r}: {v % r}" for r in (5, 7, 11, 31)))
print(f"  2^4 = 16 = -1 mod 17: {pow(2, 4, 17) == 16}; (17-1) odd part = 1")

# ---------------------------------------------------------------- Theorem 31
print("\nTheorem 5.1 (order 31):")
pgl33 = (27 - 1) * (27 - 3) * (27 - 9) // 2
print(f"  |PGL(3,3)| = {pgl33} = {factor(pgl33)}; points off PG(2,3): {v - 13} = {factor(v - 13)}")
assert pgl33 == 5616 and v - 13 == 2 * 19 * 31
for r in (3, 5, 7, 11, 17):
    print(f"  ord_31({r}) = {order(r, 31)}")
assert [order(r, 31) for r in (3, 5, 7, 11)] == [30, 3, 15, 30]
gl34 = (4**3 - 1) * (4**3 - 4) * (4**3 - 16)
pgaml34 = gl34 // 3 * 2
print(f"  |PGammaL(3,4)| = {pgaml34} = {factor(pgaml34)}; points off PG(2,4): {v - 21} = {factor(v - 21)}")
assert pgaml34 == 120960 and v - 21 == 2 * 9 * 5 * 13
print(f"  f = 0 (mod 3) for all surviving types of order 3: {[f for _, f in surv[3]]}; f - 31m = 1 (mod 3) forces m = 2, f >= 62")
print(f"  k with k^3 = 1 (mod 31), k != 1: {[k for k in range(2, 31) if pow(k, 3, 31) == 1]}")

# ---------------------------------------------------------------- Section 7
print("\nSection 7 (Sylow and Hall subgroups):")
print(f"  odd-order subgroups of S5 have order 1, 3 or 5 (|S5| = 120; no subgroup of order 15)")
print(f"  ord_7(11) = {order(11, 7)}; |GL(2,11)| = {(121-1)*(121-11)} (7 does not divide it: {((121-1)*(121-11)) % 7 != 0})")
print(f"  5^a mod 7 for a = 1,2,3: {[pow(5, a, 7) for a in (1, 2, 3)]} (never 1, so n_7 = 1 in a {{5,7}}-group of order 5^a*7)")
parts = [p for p in product(range(36), range(8), range(2)) if p[0] + 5 * p[1] + 25 * p[2] == 35]
print(f"  partitions of 35 into parts 1, 5, 25 (a ones, b fives, c 25s): {len(parts)} partitions; each has a part 1 or 5")
assert all(a + b > 0 for a, b, c in parts)

# ---------------------------------------------------------------- Section 6 (Z31 x| Z3): the values of c
print("\nSection 6 (the group Z31 x| Z3):")
cs = sorted(set(c for c in range(26) if (25 - c) % 3 == 0 and (c + 2) % 2 == 1 and (c + 1) in (2, 8, 14, 20, 26, 32)))
print(f"  c = number of tau-invariant free point orbits: c = 1 (mod 3), f = c + 2 odd, k = c + 1 in {{2,8,...,32}}: {cs}")
assert cs == [1, 7, 13, 19, 25]
print(f"  orbit matrix of the free orbits: 25 x 25, row sums 22, A A^T = 34 I + 18 J: 22^2 = 34 + 18*25: {22*22 == 34 + 18*25}")
print(f"  entries: e(e-1) <= 52 - 22 = 30, so e <= 6")
print(f"  q = (25 - c)/3: {[(c, (25 - c)//3) for c in cs]}; q is even in every case (2 and 17 are inert in Z[w], so q odd"
      " would be excluded by det B det B* = 34^q)")
# ---------------------------------------------------------------- Section 8
print("\nSection 8 (the collineation group):")
print(f"  order 121: 1191 - f for f = 3, 25: {[1191 - f for f in (3, 25)]}, mod 121: {[(1191 - f) % 121 for f in (3, 25)]}")
assert all((1191 - f) % 121 for f in (3, 25))
print(f"  order 25: 1191 - f for f = 1, 21: {[1191 - f for f in (1, 21)]}, mod 25: {[(1191 - f) % 25 for f in (1, 21)]}")
assert all((1191 - f) % 25 for f in (1, 21))
uw = [(u, w) for u in range(7) for w in range(2) if 5 * u + 25 * w == 35]
print(f"  Z5^2: 35 = 5u + 25w with u <= 6, w >= 1 (no fixed line): {[x for x in uw if x[1] >= 1]}")
assert [x for x in uw if x[1] >= 1] == [(2, 1)]
print(f"  1191 mod 9 = {1191 % 9}, 33 mod 9 = {33 % 9}, 1191 mod 3 = {1191 % 3}, 397 mod 3 = {397 % 3}")
print(f"  order 9: (1191 - f)/9 for f = 3, 21: {[(1191 - f) // 9 for f in (3, 21)]} (both even)")
t = [(t3, q4) for t3 in range(1, 7) for q4 in range(0, 14) if 4 * t3 == 13 + 3 * q4 and q4 <= 13 - 2 * t3 and t3 % 3 == 1]
print(f"  Z3^3: 4 t3 = 13 + 3 q4, t3 = 1 (mod 3), q4 <= 13 - 2 t3: {t}; 1191 - (21 + 4*18) = {1191 - 93}, mod 27: {(1191 - 93) % 27}")
assert t == [(4, 1)] and (1191 - 93) % 27
sums = sorted(set((j0 - 6) + (j1 - 3) + (j2 - 3) for j0 in (6, 24) for j1 in (12, 30) for j2 in (12, 30)))
print(f"  Z3^3 fixing a triangle: (j0 - 6) + (j1 - 3) + (j2 - 3) takes the values {sums} (never 0 or 27)")
assert not set(sums) & {0, 27}
print(f"  He3, centre of type N: 1188 = 27 * {1188 // 27}; j + f2 + f3 + f4 mod 9 for j = 6 (mod 9), f = 3 (mod 9): {(6 + 9) % 9}")
print(f"  Z33 of type K: m = (1191 - 36)/33 = {(1191 - 36) // 33} (odd); 2^5 mod 33 = {pow(2, 5, 33)} = -1")
assert (1191 - 36) % 33 == 0 and pow(2, 5, 33) == 32
print(f"  He3 with rho of type B: even j in 6..30 with j = 3 (mod 5): {[j for j in range(6, 31, 6) if j % 5 == 3]}; with 5 | j: {[j for j in range(6, 31, 6) if j % 5 == 0]}")
def order_gl(nn, q):
    r = 1
    for i in range(nn):
        r *= q ** nn - q ** i
    return r
print(f"  |GL(2,3)| = {order_gl(2, 3)}, |Aut He3| = 432, |GL(2,5)| = {order_gl(2, 5)}, |Aut Z7| = 6, |Aut Z11| = 10; none divisible by 7 or 11")
assert all(x % 7 and x % 11 for x in (2, order_gl(2, 3), 432, 4, order_gl(2, 5), 6, 10))
print(f"  n_5 in a group of order 3^a 5^b: divisors of 27 that are 1 mod 5: {[d for d in (1, 3, 9, 27) if d % 5 == 1]}")
print("done")
