"""Checks for Sections 5 and 6 of "Classical and quantum completeness on closed manifolds: neither implies the other"
(A. Canli, version 2.0). Part 1 uses exact fractions and numbers a + b sqrt(3). Part 2 is a numerical illustration in
floating point and proves nothing. The proofs of the paper do not use this program. Python 3.9 or newer, standard library only."""
import math, random, sys
from fractions import Fraction as Fr
random.seed(20261226)
bad = 0
def check(text, ok):
    global bad
    bad += not ok
    print(("ok      " if ok else "FAILED  ") + text, flush=True)
def mul(A, B): return [[sum((a * b for a, b in zip(r, c)), 0) for c in zip(*B)] for r in A]
def tr(A): return [list(r) for r in zip(*A)]

print("Part 1: exact")
# ---- Theorem 3: the metric
A = [[1, 0, 0], [2, 1, 0], [1, 1, 1]]
def theta(s): return [[1, 0, 0], [-2 * s, 1, 0], [s * s, -s, 1]]          # rows: theta_1, theta_2, theta_3 in dx_1, dx_2, dx_3
def h(e, s): return (e[0] + 2 * s * e[1] + s * s * e[2], e[1] + s * e[2], e[2])
ok = [True] * 5
for _ in range(200):
    s = Fr(random.randint(-99, 99), random.randint(1, 99)); f = Fr(random.randint(0, 99), 99)
    e = [Fr(random.randint(-9, 9), random.randint(1, 9)) for _ in range(3)]
    t = theta(s)
    ok[0] &= mul(theta(s + 1), A) == t
    G = [[0, 0, -2], [0, 1, 0], [-2, 0, f]]                                # theta_2^2 - 4 theta_1 theta_3 + f theta_3^2
    ok[1] &= mul(mul(tr(t), [[0, 0, -2], [0, 1, 0], [-2, 0, 0]]), t) == [[0, 0, -2], [0, 1, 0], [-2, 0, 0]]
    H = h(e, s); c = [sum(t[j][i] * H[j] for j in range(3)) for i in range(3)]
    ok[2] &= c == e                                                          # the h_i are the components with respect to theta_i
    dual = [[-f / 4, 0, Fr(-1, 2)], [0, 1, 0], [Fr(-1, 2), 0, 0]]
    ok[3] &= mul(G, dual) == [[int(i == j) for j in range(3)] for i in range(3)]
    q = sum(H[i] * dual[i][j] * H[j] for i in range(3) for j in range(3))
    ok[3] &= q == e[1] ** 2 - e[0] * e[2] - f * H[0] ** 2 / 4
    ok[4] &= H[1] ** 2 - H[0] * H[2] == e[1] ** 2 - e[0] * e[2]
check("Theorem 3: the forms theta_i are invariant under (x,s) -> (Ax,s+1), 200 random rational points", ok[0])
check("Theorem 3: theta_2^2 - 4 theta_1 theta_3 = dx_2^2 - 4 dx_1 dx_3", ok[1])
check("Theorem 3: h_1, h_2, h_3 are the values on the dual vector fields", ok[2])
check("Theorem 3: the dual metric is (eta_2^2 - eta_1 eta_3) - f h_1^2 / 4", ok[3])
check("Theorem 3: h_2^2 - h_1 h_3 does not depend on s", ok[4])
At = tr(A); ok = True
for a in range(-7, 8, 2):
    l = [a, 0, 1]
    for k in range(1, 30):
        l = [sum(x * y for x, y in zip(r, l)) for r in At]
        ok &= l == [a + k * k, k, 1]
        ok &= all(h(l, Fr(j, 7))[0] == h([a, 0, 1], Fr(j, 7) + k)[0] for j in range(7))
check("Theorem 3: (A^T)^k (a,0,1) = (a+k^2,k,1), and h_1 of it at s is h_1 of (a,0,1) at s+k", ok)
class S3:                                                                    # numbers p + q sqrt(3)
    def __init__(self, p, q=0): self.p, self.q = Fr(p), Fr(q)
    def __add__(self, o): o = o if isinstance(o, S3) else S3(o); return S3(self.p + o.p, self.q + o.q)
    __radd__ = __add__
    def __mul__(self, o): o = o if isinstance(o, S3) else S3(o); return S3(self.p * o.p + 3 * self.q * o.q, self.p * o.q + self.q * o.p)
    __rmul__ = __mul__
    def __eq__(self, o): o = o if isinstance(o, S3) else S3(o); return self.p == o.p and self.q == o.q
hf, r3 = S3(Fr(1, 2)), S3(0, Fr(1, 2)); neg = S3(-1)                         # 1/2 and sqrt(3)/2
cs = {30: (r3, hf), 60: (hf, r3)}                                            # cos and sin of 30 and 60 degrees
B = [[S3(2), S3(0, 1)], [S3(0, 1), S3(2)]]
def col(v): return [[v[0]], [v[1]]]
def e_(d, sign): c, s = cs[d]; return col((c, neg * s * sign))               # e(alpha) = (cos alpha, -sin alpha), alpha = sign d
check("Lemma 14: B e(pi/6) = e(-pi/6)", mul(B, e_(30, 1)) == e_(30, -1))
check("Lemma 14: B e(pi/3) = -e(-pi/3)", mul(B, e_(60, 1)) == [[neg * x[0]] for x in e_(60, -1)])
check("Lemma 14: det B = 1", B[0][0] * B[1][1] + neg * B[0][1] * B[1][0] == 1)
check("Lemma 13: k(k+1)+a-1 is even for odd a", all((k * (k + 1) + a - 1) % 2 == 0 for k in range(-20, 20) for a in range(-9, 10, 2)))
check("Lemma 13: control, for even a it is odd", all((k * (k + 1) + a - 1) % 2 == 1 for k in range(-20, 20) for a in range(-8, 10, 2)))
# ---- Theorem 4
lam, inv = S3(2, 1), S3(2, -1)
j, pw, qw, ok = [1, 1], lam, S3(1), True
for k in range(1, 40):                                                       # pw = lambda^k, qw = lambda^(1-k)
    ok &= pw + qw == (lam + 1) * j[k] and j[k] % 2 == 1
    pw, qw = pw * lam, qw * inv; j.append(4 * j[k] - j[k - 1])
check("Theorem 4: (lambda^k + lambda^(1-k))/(lambda+1) = 1, 3, 11, 41, ... is an odd integer for k < 40", ok and j[1:5] == [1, 3, 11, 41])
def halfstep(r, r2):
    K, Ki = [[Fr(1), Fr(0)], [Fr(1), Fr(r)]], [[Fr(1), Fr(0)], [Fr(-1, r2), Fr(1, r2)]]
    return mul([[0, 1], [1, 0]], mul(Ki, mul([[1, 0], [0, -1]], K)))         # exchange of u and d after the half step
E = mul(halfstep(2, 1), halfstep(1, 2))
check("Section 6.4: the limit of the period matrix is E = [[0,1],[-1,-1/2]], determinant 1, trace -1/2", E == [[0, 1], [-1, Fr(-1, 2)]])
P1 = halfstep(1, 1)
check("Section 6.4: control, with zeros of one kind (r = 1) the trace is -2", P1[0][0] + P1[1][1] == -2)

print("Part 2: numerical illustration")
def solve(Q, a, b, y, eps=0.04):
    """y'' + Q^2 y = 0 from a to b, Magnus steps of order four; y = [y1, y1', y2, y2'] at a. Returns these numbers at b and the integral of y1^2 + y2^2."""
    x = a; acc = 0.0; g = math.sqrt(3) / 6
    while x < b - 1e-13:
        s = min(eps / (1 + max(abs(Q(x)), abs(Q(min(b, x + 0.01))))), 0.01, b - x)
        q1, q2 = Q(x + s * (0.5 - g)) ** 2, Q(x + s * (0.5 + g)) ** 2
        m = (q1 + q2) / 2; d = s * s * (q2 - q1) * math.sqrt(3) / 12; D = s * s * m - d * d
        if D > 0: w = math.sqrt(D); c, n = math.cos(w), (math.sin(w) / w if w > 1e-9 else 1.0)
        else: w = math.sqrt(-D); c, n = math.cosh(w), (math.sinh(w) / w if w > 1e-9 else 1.0)
        m00, m01, m10, m11 = c + n * d, n * s, -n * s * m, c - n * d
        z = [m00 * y[0] + m01 * y[1], m10 * y[0] + m11 * y[1], m00 * y[2] + m01 * y[3], m10 * y[2] + m11 * y[3]]
        acc += s / 2 * (y[0] ** 2 + y[2] ** 2 + z[0] ** 2 + z[2] ** 2)
        y = z; x += s
    return y, acc
def transfer(Q, a, b):                                                       # the matrix (y,y')(a) -> (y,y')(b)
    y = solve(Q, a, b, [1.0, 0.0, 0.0, 1.0])[0]
    return [[y[0], y[2]], [y[1], y[3]]]
def QA(a): return lambda s: math.pi * (s * s + a) * math.sin(math.pi * s) ** 2
def intQ(a, s):                                                              # an antiderivative of QA(a)
    p = math.pi; w = 2 * p * s
    return p / 2 * (s ** 3 / 3 + a * s - ((s * s + a) * math.sin(w) / (2 * p) + s * math.cos(w) / (2 * p * p) - math.sin(w) / (4 * p ** 3)))
phi0 = 2 * math.pi / 3 - 1 / (4 * math.pi)
dev = max(abs(math.sin(intQ(a, k + 1) - intQ(a, k) - phi0)) for a in (-3, 1, 5) for k in range(-10, 20))
print("Lemma 13: phi_0 = %.6f, 4 cos(phi_0) = %.6f; largest deviation of 90 phases from phi_0 modulo pi: %.1e" % (phi0, 4 * math.cos(phi0), dev))
check("Lemma 13: the phases agree with phi_0 modulo pi, and -2 < 4 cos(phi_0) < 0", dev < 1e-9 and -2 < 4 * math.cos(phi0) < 0)
rho = lambda t: [[math.cos(t), math.sin(t)], [-math.sin(t), math.cos(t)]]
Bf = [[2, math.sqrt(3)], [math.sqrt(3), 2]]; rows = []
for k in (5, 10, 20, 40):
    a = 1; Q = QA(a); M = transfer(Q, k - 0.5, k + 0.5); qa, qb = math.sqrt(Q(k - 0.5)), math.sqrt(Q(k + 0.5))
    N = [[M[0][0] * qb / qa, M[0][1] * qb * qa], [M[1][0] / qb / qa, M[1][1] * qa / qb]]
    L = mul(rho(intQ(a, k + 0.5) - intQ(a, k)), mul(Bf, rho(intQ(a, k) - intQ(a, k - 0.5))))
    rows.append((k, math.sqrt(sum((N[i][j] - L[i][j]) ** 2 for i in range(2) for j in range(2)))))
print("Lemma 14, a = 1: distance of the transfer matrix from rho B rho, and distance times k^(4/3):")
for k, d in rows: print("  k = %2d: %.5f  %.3f" % (k, d, d * k ** (4 / 3)))
check("Lemma 14: the distance falls like k^(-4/3)", all(0.7 < rows[i + 1][1] / rows[i][1] * 2 ** (4 / 3) < 1.3 for i in range(3)))
def weber(n):                                                                # integral over R of |t| J_n(|t|^3/3)^2 = 2 3^(-1/3) * integral of z^(-1/3) J_n(z)^2 (Weber, Schafheitlin)
    G = math.gamma; return 2 * 3 ** (-1 / 3) * G(1 / 3) * G(n + 1 / 3) / (2 ** (1 / 3) * G(2 / 3) ** 2 * G(n + 2 / 3))
W1, W2 = weber(-1 / 6), weber(1 / 6)
def limit(a, k, y):                                                          # the integral of y1^2 + y2^2 over the cell k in the limit of Lemma 14, from the data at k-1/2
    q = math.sqrt(QA(a)(k - 0.5)); r = rho(intQ(a, k) - intQ(a, k - 0.5)); tot = 0.0
    for v in ((q * y[0], y[1] / q), (q * y[2], y[3] / q)):
        n = [r[0][0] * v[0] + r[0][1] * v[1], r[1][0] * v[0] + r[1][1] * v[1]]
        c1, c2 = math.sqrt(3) * n[0] + n[1], n[0] + math.sqrt(3) * n[1]      # n = c1 e(pi/6) - c2 e(pi/3)
        tot += c1 * c1 * W1 + c2 * c2 * W2
    return tot * math.pi / 6 * (math.pi ** 3 * (k * k + a)) ** (-2 / 3)
def run(a, K):                                                                # two solutions with unit data (4) at s = 1/2, through the zeros k = 1, ..., K
    Q = QA(a); q = math.sqrt(Q(0.5)); y = [1 / q, 0.0, 0.0, q]; tot = 0.0; out = []
    for k in range(1, K + 1):
        lim = limit(a, k, y); y, acc = solve(Q, k - 0.5, k + 0.5, y); q = Q(k + 0.5); tot += acc
        out.append((k, math.sqrt(q * (y[0] ** 2 + y[2] ** 2) + (y[1] ** 2 + y[3] ** 2) / q), acc, tot, acc / lim))
    return out
R1, R2 = run(1, 40), run(2, 12)
print("Theorem 3, a = 1: size |v| of two solutions at s = k+1/2, integral of y1^2 + y2^2 over the cell k times k^(4/3), its ratio to the limit formula, and the sum of the integrals")
for k in (5, 10, 20, 30, 40): print("  k = %2d: |v| = %.3f, %.3f, ratio %.3f, sum %.4f" % (k, R1[k - 1][1], R1[k - 1][2] * k ** (4 / 3), R1[k - 1][4], R1[k - 1][3]))
check("Theorem 3: for a = 1 the size |v| stays between 1 and 20 for k <= 40", all(1 < r[1] < 20 for r in R1))
check("Lemma 14: the integral over the cell agrees with its limit formula, a constant times |v|^2 k^(-4/3), within 10 percent for k = 20, ..., 40", all(abs(r[4] - 1) < 0.1 for r in R1[19:]))
print("  control, even a = 2: |v| = %.1e at k = 6 and %.1e at k = 12, factor per cell %.3f, predicted %.3f" % (R2[5][1], R2[11][1],
      (R2[11][1] / R2[5][1]) ** (1 / 6), 2 * math.cos(phi0 - math.pi / 2) + math.sqrt(4 * math.cos(phi0 - math.pi / 2) ** 2 - 1)))
check("Theorem 3: control, for a = 2 the solutions grow by a factor above 3 per cell", (R2[11][1] / R2[5][1]) ** (1 / 6) > 3)
print("Theorem 3, geodesic with e = 1, eta = (1,0,1): time for k-1/2 < s < k+1/2, times k")
for k in (10, 100, 1000):
    n = 200000; T = sum(1 / math.sqrt(4 + (math.sin(math.pi * x) ** 2 * (1 + (k + x) ** 2)) ** 2) for x in ((i + 0.5) / n - 0.5 for i in range(n))) / n
    print("  k = %4d: %.4f" % (k, k * T))
check("Theorem 3: this time is at least 0.5/k for k = 1000", k * T > 0.5)

def step(u):                                                                 # smooth step from 0 to 1
    if u <= 0: return 0.0
    if u >= 1: return 1.0
    p, q = math.exp(-1 / u), math.exp(-1 / (1 - u)); return p / (p + q)
def flat(r, x): return x ** (-1 - 1 / r) / r * math.exp(-x ** (-1 / r)) if x > 1e-3 else 0.0     # d/dx exp(-x^(-1/r))
def psi(x, r2=2):                                                            # on [0, 1/2]: r = 1 at 0 and r = r2 at 1/2
    c = step((x - 0.125) / 0.25); return flat(1, x) * (1 - c) + flat(r2, 0.5 - x) * c
def half(r2, Lam): return transfer(lambda x: Lam * psi(x, r2), 0.0, 0.5)
def integral(r2, n=20000): return sum(psi((i + 0.5) / n / 2, r2) for i in range(n)) / n / 2
def period(H):                                                               # y(1-x) solves the same equation: P = R H^(-1) R H
    R = [[1, 0], [0, -1]]; return mul(R, mul([[H[1][1], -H[0][1]], [-H[1][0], H[0][0]]], mul(R, H)))
I2, I1 = integral(2), integral(1); rows = []
print("Theorem 4: period matrix from one integer to the next, phase of the half period pi j/2; l = ln(Lambda)")
for jj in (11, 101, 1001, 10001):
    Lam = math.pi * jj / 2 / I2; l = math.log(Lam); P = period(half(2, Lam))
    T = [[l, 1], [l, -1]]; Ti = [[0.5 / l, 0.5 / l], [0.5, -0.5]]             # (u,d) = T (y, y') at an integer
    M = mul(T, mul(P, Ti)); s = 1 if M[0][1] > 0 else -1; M = [[s * x for x in r] for r in M]
    rows.append((jj, l, M[0][0] + M[1][1], max(abs(M[i][k] - float(E[i][k])) for i in range(2) for k in range(2))))
    print("  j = %5d: l = %5.2f, trace %.4f, largest difference to E %.4f" % rows[-1])
check("Theorem 4: trace and matrix approach E (trace -1/2)", all(rows[i + 1][3] < 0.7 * rows[i][3] for i in range(3)) and abs(rows[-1][2] + 0.5) < 0.05)
Lam = math.pi * 1001 / 2 / I1; P = period(half(1, Lam)); c1 = abs(P[0][0] + P[1][1])
Lam = (math.pi * 1001 / 2 + 0.3) / I2; P = period(half(2, Lam)); c2 = abs(P[0][0] + P[1][1])
print("  controls: zeros of one kind, |trace| %.4f (limit 2); phase changed by 0.3, |trace| %.2f" % (c1, c2))
check("Theorem 4: controls, trace near 2 for zeros of one kind, above 2 for a wrong phase", abs(c1 - 2) < 0.05 and c2 > 2)
print("RESULT ALL CHECKS PASSED" if not bad else f"RESULT {bad} CHECKS FAILED")
sys.exit(bad > 0)
