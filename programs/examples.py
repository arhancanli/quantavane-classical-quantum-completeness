"""Checks for "Classical and quantum completeness are not equivalent on closed manifolds" (A. Canli, version 1.0).
Part 1 uses exact integers and fractions only. Part 2 is a numerical illustration in floating point. The proofs of the paper do not use it.
Python 3.9 or newer, standard library only."""
import math, random, sys
from fractions import Fraction as Fr
random.seed(20261226)
bad = 0
def check(text, ok):
    global bad
    bad += not ok
    print(("ok      " if ok else "FAILED  ") + text)

# ---------- Part 1: exact ----------
def matmul(A, B): return [[sum(a * b for a, b in zip(r, c)) for c in zip(*B)] for r in A]
def charpoly(A):                       # Faddeev-LeVerrier: coefficients of x^n + c1 x^(n-1) + ...
    n = len(A); M = [[int(i == j) for j in range(n)] for i in range(n)]; c = [1]
    for k in range(1, n + 1):
        AM = matmul(A, M); t = -sum(AM[i][i] for i in range(n)); assert t % k == 0
        c.append(t // k); M = [[AM[i][j] + (c[-1] if i == j else 0) for j in range(n)] for i in range(n)]
    return c
def val(c, x):
    r = 0
    for a in c: r = r * x + a
    return r
def companion(t, u): return [[0, 0, 1], [1, 0, -u], [0, 1, t]]      # characteristic polynomial x^3 - t x^2 + u x - 1
def reduce3(p, t, u):                  # p = [p0, p1, ...] modulo x^3 = t x^2 - u x + 1
    p = list(p) + [0] * (3 - len(p))
    while len(p) > 3:
        a = p.pop(); k = len(p) - 3; p[k] += a; p[k + 1] -= a * u; p[k + 2] += a * t
    return p
def transpose(A): return [list(r) for r in zip(*A)]
def apply(A, l): return [sum(a * b for a, b in zip(r, l)) for r in A]

T1, T3 = companion(5, 6), companion(13, 26)
for name, A, t, u, br in (("Theorem 1", T1, 5, 6, [(0, 1), (1, 2), (2, 4)]), ("Theorem 3(b)", T3, 13, 26, [(0, 1), (2, 3), (10, 11)])):
    c = charpoly(A)
    check(f"{name}: characteristic polynomial x^3-{t}x^2+{u}x-1, determinant 1", c == [1, -t, u, -1])
    check(f"{name}: one root in each of the intervals {br}", all(val(c, a) * val(c, b) < 0 for a, b in br))
    check(f"{name}: 1 and -1 are not roots, so the cubic polynomial is irreducible over Q", val(c, 1) != 0 and val(c, -1) != 0)
    # eigenvector v(x) = (1, x^2 - t x, x) over Z[x]/(polynomial): A v = x v
    v = [[1], [0, -t, 1], [0, 1]]
    ok = True
    for row, vi in zip(A, v):
        lhs = [0] * 4
        for a, w in zip(row, v):
            for i, b in enumerate(w): lhs[i] += a * b
        ok &= reduce3(lhs, t, u) == reduce3([0] + vi, t, u)
    check(f"{name}: A v = lambda v for v = (1, lambda^2-{t} lambda, lambda), an identity for every root lambda", ok)
    # l.v is a polynomial of degree at most 2 in lambda with coefficients (l1, l3 - t l2, l2): zero only for l = 0
    # invariance: ((A^T)^k l).v = lambda^k (l.v), so W_{A^T l}(s) = W_l(s+1)
    At = transpose(A); ok = True; distinct = True
    for _ in range(50):
        l = [random.randint(-9, 9) for _ in range(3)]
        if l == [0, 0, 0]: continue
        lv = lambda m: reduce3([m[0], m[2] - t * m[1], m[1]], t, u)
        cur, target, seen = l, lv(l), set()
        for k in range(12):
            ok &= lv(cur) == target; seen.add(tuple(cur))
            cur = apply(At, cur); target = reduce3([0] + target, t, u)
        distinct &= len(seen) == 12 and math.gcd(*cur) == math.gcd(*l)
    check(f"{name}: ((A^T)^k l).v = lambda^k (l.v) for 50 random l and k < 12", ok)
    check(f"{name}: these 12 vectors are distinct and the greatest common divisor of l does not change", distinct)
    v[1][1] += 1; w = [0] * 4
    for a, q in zip(A[2], v):
        for i, b in enumerate(q): w[i] += a * b
    check(f"{name}: control, a changed vector is not an eigenvector", reduce3(w, t, u) != reduce3([0] + v[2], t, u))
check("Theorem 3(b): the matrix is conjugate to the square of the first one over Q (same irreducible polynomial)", charpoly(matmul(T1, T1)) == charpoly(T3))
check("Theorem 3(b): lambda_2^2 < 9 < 10 < lambda_1 and (1+sqrt 2)^2 = 3+sqrt 8 < 6 < lambda_1", 3 * 3 < 10 and 8 < 9)
check("Theorems 2 and 3(a): [[2,1],[1,1]] has polynomial x^2-3x+1, discriminant 5 is not a square", charpoly([[2, 1], [1, 1]]) == [1, -3, 1])
B = [[5, 3, 0, 0], [3, 2, 0, 0], [0, 0, 2, 1], [0, 0, 1, 1]]
check("Theorem 3(a): the first block is the square of the second", matmul([[2, 1], [1, 1]], [[2, 1], [1, 1]]) == [r[:2] for r in B[:2]])
def inv2(m): d = m[0][0] * m[1][1] - m[0][1] * m[1][0]; return [[m[1][1] / d, -m[0][1] / d], [-m[1][0] / d, m[0][0] / d]]
ok = True
for _ in range(50):
    f = Fr(random.randint(0, 99), random.randint(1, 99))
    ok &= inv2([[Fr(0), Fr(1)], [Fr(1), f]]) == [[-f, 1], [1, 0]]                                    # Theorem 2
    ok &= inv2([[-f, Fr(1)], [Fr(1), Fr(1)]]) == [[-1 / (1 + f), 1 / (1 + f)], [1 / (1 + f), f / (1 + f)]]  # Theorem 3(b)
check("metric and dual metric of Theorems 2 and 3(b) are inverse to each other (50 random values of f)", ok)

# ---------- Part 2: numerical illustration ----------
def root(c, a, b):
    for _ in range(200):
        m = (a + b) / 2
        if val(c, a) * val(c, m) <= 0: b = m
        else: a = m
    return (a + b) / 2
lam = [root([1, -5, 6, -1], a, b) for a, b in ((2, 4), (1, 2), (0, 1))]
def eta(l, t, lam): return [l[0] + l[1] * (x * x - t * x) + l[2] * x for x in lam]
l = [1, 0, 0]; e = eta(l, 5, lam)
W = lambda s: sum(sg * x ** (2 * s) * y * y for sg, x, y in zip((1, -1, 1), lam, e))
print("Theorem 1, one mode, l = (1,0,0): W(s) for s = -4,...,4:", " ".join("%.3g" % W(s) for s in range(-4, 5)))
check("Theorem 1: W is large at both ends (8, -8) although one term is negative", W(8) > 1e3 and W(-8) > 1e3)
W0 = lambda s: -lam[1] ** (2 * s)
tm = math.log(lam[1]); T = 0.0; s = 0.0; h = 1e-3
while s < 60: T += h / (2 * math.sqrt(-W0(s + h / 2))); s += h
print("Theorem 1, lightlike geodesic with eta = (0,1,0): time from s = 0 to infinity %.6f, exact 1/(2 mu_2) = %.6f" % (T, 1 / (2 * tm)))
check("Theorem 1: this geodesic reaches infinity at the finite time 1/(2 mu_2)", abs(T - 1 / (2 * tm)) < 1e-5)

def transfer(Q2, a, b):                # y'' + Q2 y = 0, Runge-Kutta of order four; columns (y, y') for data (1,0), (0,1)
    y = [1.0, 0.0, 0.0, 1.0]; x = a
    while x < b - 1e-13:
        h = min(0.05 / (3 + math.sqrt(max(Q2(x), Q2(min(b, x + 0.01)), 0.0))), b - x)
        q0, q1, q2 = Q2(x), Q2(x + h / 2), Q2(x + h)
        for i in (0, 2):
            p, v = y[i], y[i + 1]
            k1, m1 = v, -q0 * p
            k2, m2 = v + h / 2 * m1, -q1 * (p + h / 2 * k1)
            k3, m3 = v + h / 2 * m2, -q1 * (p + h / 2 * k2)
            k4, m4 = v + h * m3, -q2 * (p + h * k3)
            y[i] += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); y[i + 1] += h / 6 * (m1 + 2 * m2 + 2 * m3 + m4)
        x += h
    return y
def cellnorm(Q2, a, b):                # norm of the transfer matrix in the variables (Q^(1/2) y, Q^(-1/2) y')
    y = transfer(Q2, a, b); qa, qb = Q2(a) ** 0.25, Q2(b) ** 0.25
    m = [y[0] * qb / qa, y[2] * qb * qa, y[1] / qb / qa, y[3] * qa / qb]
    s = sum(t * t for t in m); d = m[0] * m[3] - m[1] * m[2]
    return math.sqrt((s + math.sqrt(max(s * s - 4 * d * d, 0.0))) / 2)

lam3 = [root([1, -13, 26, -1], a, b) for a, b in ((10, 11), (2, 3), (0, 1))]
e3 = eta([1, 0, 0], 13, lam3); fourpi2 = 4 * math.pi ** 2
def q3(s):
    f = math.sin(math.pi * s) ** 2; h1, h2, h3 = (x ** s * y for x, y in zip(lam3, e3))
    r = lambda z: (1 + math.sin(math.pi * z) ** 2) ** -0.25; d = 1e-3
    return -fourpi2 * (-f * h1 * h1 + h2 * h2 + 2 * h1 * h3 + h3 * h3) - (r(s + d) - 2 * r(s) + r(s - d)) / d / d / r(s)
print("Theorem 3(b), l = (1,0,0): norm of the transfer matrix of the cell k-1/2 < s < k+1/2, compared with sqrt(1+e^(pi d))+e^(pi d/2),")
print("  d = -q(k)/L_k -> 0 (the exact norm for w'' + (x^2-d) w = 0; it is 1+sqrt 2 = 2.4142 for d = 0)")
for k in (1, 2, 3):
    L = 2 * math.pi ** 2 * abs(e3[0]) * lam3[0] ** k; d = -q3(k) / L
    n = cellnorm(q3, k - 0.5, k + 0.5); m = math.sqrt(1 + math.exp(math.pi * d)) + math.exp(math.pi * d / 2)
    print("  k = %d: L = %.0f, d = %.4f, norm %.4f, compared with %.4f" % (k, L, d, n, m))
check("Theorem 3(b): the two numbers agree within 3 percent for k = 3", abs(n / m - 1) < 0.03)
print("  d for k = 5, 10, 15: " + " ".join("%.1e" % (-q3(k) / (2 * math.pi ** 2 * abs(e3[0]) * lam3[0] ** k)) for k in (5, 10, 15)))

psi = lambda x: math.exp(-abs(x) ** -0.5) if x else 0.0
rows = []
for L in (1e2, 1e3, 1e4, 1e5):
    a = 1e-9; b = 1.0
    for _ in range(200):
        m = (a + b) / 2
        if L * psi(m) < 0.5 * m ** -1.5: a = m
        else: b = m
    rows.append((L, cellnorm(lambda x: (L * psi(x)) ** 2, -0.25, 0.25), 0.5 * a ** -0.5))
for L, n, low in rows: print("Theorem 2, one zero of infinite order: Lambda = %.0e, norm %.3f, quantity a^(-1/2)/2 of Lemma 7: %.3f" % (L, n, low))
check("Theorem 2: the norm grows with ln Lambda", all(rows[i + 1][1] > rows[i][1] + 0.3 for i in range(3)))
check("Theorem 2: control, without a zero the norm stays 1", abs(cellnorm(lambda x: 1e6 * (1 + 0 * x), -0.25, 0.25) - 1) < 1e-3)
print("RESULT ALL CHECKS PASSED" if not bad else f"RESULT {bad} CHECKS FAILED")
sys.exit(bad > 0)
