# Exact checks (rational numbers, truncated power series, Python only) of formulas in the paper. The proofs do not use them.
#  A  Section 3: values at the edge after the change of the conformal factor w = 1 - theta*rho.
#  B  Sections 3 and 5, n = 3: the order-0 part of the stationarity equation for the state at the edge.
#     B1  the terms with K_11, K_1i cancel exactly for the shift b_1 = -kappa*K_11/2, b_i = -kappa*K_1i.
#     B2  a lapse kappa*(X_1 + A_ab X_a X_b/2) and a potential p leave -(kappa/2*(tr A - A(e,e)) + p); this is 0 for all e
#         exactly if A = theta*delta and p = -theta*kappa.
#  C  examples: ball in a flat slice, ball in a hyperboloid, hemisphere, against the three edge values of Theorem 1.
#  D  Section 10: the kernel identity of the massless vacuum in a ball.
# Lines named "control" are wrong statements on purpose; a control that does not fail counts as a problem.
from fractions import Fraction as Fr
import random
random.seed(20261225)
ORD = 6
problems = 0


def report(name, ok):
    global problems
    problems += not ok
    print(("ok       " if ok else "PROBLEM  ") + name)


class C:
    """complex number with rational parts"""
    __slots__ = ("r", "i")

    def __init__(s, r, i=0):
        s.r, s.i = Fr(r), Fr(i)

    def __add__(s, o):
        return C(s.r + o.r, s.i + o.i)

    def __mul__(s, o):
        return C(s.r * o.r - s.i * o.i, s.r * o.i + s.i * o.r)


# a power series is a dictionary {exponents: coefficient}; variables 0,1,2 are X, variables 3,4,5 are k - k0
def clean(d):
    return {m: c for m, c in d.items() if c.r or c.i}


def add(*fs):
    h = {}
    for f in fs:
        for m, c in f.items():
            h[m] = h[m] + c if m in h else c
    return clean(h)


def mul(f, g):
    h = {}
    for m, c in f.items():
        for q, e in g.items():
            if sum(m) + sum(q) <= ORD:
                t = tuple(x + y for x, y in zip(m, q))
                v = c * e
                h[t] = h[t] + v if t in h else v
    return clean(h)


def sc(z, f):
    z = z if isinstance(z, C) else C(z)
    return clean({m: z * c for m, c in f.items()})


def der(f, j):
    h = {}
    for m, c in f.items():
        if m[j]:
            t = list(m)
            t[j] -= 1
            h[tuple(t)] = C(m[j]) * c
    return h


ZERO = (0,) * 6


def const(q):
    return clean({ZERO: C(q)})


def var(j, v=0):
    e = [0] * 6
    e[j] = 1
    return add({tuple(e): C(1)}, const(v))


I, mI = C(0, 1), C(0, -1)


def comp(f, g):
    """symbol of the product of two operators, up to second derivatives (enough here: the lapse is at most quadratic in X)"""
    s = mul(f, g)
    for i in range(3):
        s = add(s, sc(mI, mul(der(f, 3 + i), der(g, i))))
        for j in range(3):
            s = add(s, sc(Fr(-1, 2), mul(der(der(f, 3 + i), 3 + j), der(der(g, i), j))))
    return s


def val(f):
    return f.get(ZERO, C(0))


def nonzero(c):
    return c.r != 0 or c.i != 0


# ---------------------------------------------------------------- A
def edge_after(th, a, P, kap, n, w1):
    """N = kap(rho + a rho^2), k = th*h, potential P at the edge; w = 1 + w1*rho. Returns the changed (theta, a, P)."""
    # rho~ = rho + w1 rho^2/2, so rho = x - w1 x^2/2;  w N = kap(rho + (a + w1) rho^2) = kap(x + (a + w1/2) x^2)
    return th + w1, a + w1 / 2, P - kap * Fr(n - 1, 2) * w1


okA, ctrlA = True, 0
for _ in range(40):
    th, kap = Fr(random.choice([-7, -3, -1, 2, 5]), random.randint(1, 5)), Fr(random.randint(1, 9), 4)
    n = random.choice([2, 3, 4])
    data = (th, th / 2, -Fr(n - 1, 2) * th * kap, kap, n)
    okA &= edge_after(*data, -th) == (0, 0, 0)
    ctrlA += edge_after(*data, th) != (0, 0, 0)
report("A  k~ = 0, N~ = kappa*rho~ + O(rho~^3), P~ = 0 at the edge, 40 random cases", okA)
report("A  control: the factor with the wrong sign fails in 40 of 40 cases", ctrlA == 40)

# ---------------------------------------------------------------- B
points = [((1, 2, 2), 3), ((2, 3, 6), 7), ((6, -2, 3), 7), ((-1, 4, 8), 9), ((4, 4, -7), 9), ((2, -6, 9), 11)]
b1 = ctrl_shift = b2 = zero_ok = ctrl_p = 0
for k0, mod in points:                                          # |k0| = mod is an integer
    k = [var(3 + i, k0[i]) for i in range(3)]
    X = [var(i) for i in range(3)]
    k2 = add(*[mul(q, q) for q in k])
    u = add(sc(Fr(1, mod ** 2), k2), const(-1))                 # |k| = mod*(1+u)^(1/2), 1/|k|^2 = (1+u)^(-1)/mod^2
    ab, inv, pw, cb, ci = {}, {}, const(1), Fr(1), Fr(1)
    for j in range(ORD + 1):
        ab, inv = add(ab, sc(cb * mod, pw)), add(inv, sc(ci / mod ** 2, pw))
        pw, cb, ci = mul(pw, u), cb * (Fr(1, 2) - j) / (j + 1), -ci
    kap = Fr(random.randint(1, 5))
    K11, K12, K13 = [Fr(random.randint(1, 6)) for _ in range(3)]
    Kkk = add(sc(K11, mul(k[0], k[0])), sc(2, mul(k[0], add(sc(K12, k[1]), sc(K13, k[2])))))
    Om0 = sc(C(0, Fr(-1, 2)), add(const(K11), sc(-1, mul(Kkk, inv))))          # -(i/2)(tr K - K(e,e))
    N1 = sc(kap, X[0])
    T1 = add(comp(comp(ab, N1), Om0), comp(comp(Om0, N1), ab))

    def shift(b):
        bv = [sc(q, mul(X[0], X[0])) for q in b]
        s = sc(I, add(*[mul(bv[i], k[i]) for i in range(3)]))
        d = add(*[der(bv[i], i) for i in range(3)])
        return sc(mI, add(comp(add(s, d), ab), sc(-1, comp(ab, s))))

    b1 += nonzero(val(add(T1, shift([-kap * K11 / 2, -kap * K12, -kap * K13]))))
    ctrl_shift += nonzero(val(add(T1, shift([0, 0, 0]))))

    def rest(A, p):
        N2 = {}
        for i in range(3):
            for j in range(3):
                N2 = add(N2, sc(kap * A[i][j] / 2, mul(X[i], X[j])))
        lap = add(sc(-1, mul(N2, k2)), *[sc(I, mul(der(N2, i), k[i])) for i in range(3)])
        return val(add(comp(comp(ab, N2), ab), lap, const(-p)))

    A = [[Fr(random.randint(-4, 4)) for _ in range(3)] for _ in range(3)]
    A = [[A[i][j] + A[j][i] for j in range(3)] for i in range(3)]
    p = Fr(random.randint(-3, 3))
    e = [Fr(q, mod) for q in k0]
    trA = sum(A[i][i] for i in range(3))
    Aee = sum(A[i][j] * e[i] * e[j] for i in range(3) for j in range(3))
    r = rest(A, p)
    b2 += r.i != 0 or r.r != -(kap / 2 * (trA - Aee) + p)
    th = Fr(random.choice([-5, -2, 1, 3]), 2)
    umb = [[th * (i == j) for j in range(3)] for i in range(3)]
    zero_ok += not nonzero(rest(umb, -th * kap))
    ctrl_p += nonzero(rest(umb, th * kap))
m = len(points)
report("B1 extrinsic curvature and shift cancel at %d of %d directions" % (m - b1, m), b1 == 0)
report("B1 control: without the shift they do not cancel at %d of %d" % (ctrl_shift, m), ctrl_shift == m)
report("B2 formula for the rest right at %d of %d" % (m - b2, m), b2 == 0)
report("B2 umbilic edge with p = -theta*kappa: rest 0 at %d of %d" % (zero_ok, m), zero_ok == m)
report("B2 control: p = +theta*kappa leaves a rest at %d of %d" % (ctrl_p, m), ctrl_p == m)


# ---------------------------------------------------------------- C   (n = 3; theta, a = N''/2kappa, P with coupling 1/6)
def fits(theta, a, P, kap):
    return a == theta / 2 and P == -theta * kap


ok = ctrl = True
for R in (Fr(1), Fr(3, 2), Fr(7, 3)):                           # N = (R^2-r^2)/2R, kappa = 1, P = -(1/3) Lap N = 1/R
    ok &= fits(-1 / R, -1 / (2 * R), Fr(1) / R, 1)
    ctrl &= not fits(-1 / R, -1 / (2 * R), Fr(0), 1)
report("C  ball in a flat slice, improved tensor", ok)
report("C  control: the same ball with the minimal tensor (P = 0) fails", ctrl)
ok = True
for ch, sh in ((Fr(5, 4), Fr(3, 4)), (Fr(13, 12), Fr(5, 12)), (Fr(17, 8), Fr(15, 8))):
    for L in (Fr(1), Fr(5, 2)):                                 # N = kappa L (cosh c0 - cosh c)/sinh c0, r = L c
        kap = Fr(3, 7)
        Nrr = -kap * ch / (L * sh)
        lap = Nrr + 2 * (ch / sh) / L * (-kap)                  # N'' + 2 coth(c)/L N' at c = c0, N' = -kappa
        ok &= fits(-(ch / sh) / L, Nrr / (2 * kap), -lap / 3, kap)
report("C  ball in a hyperboloid (extrinsic curvature h/L), improved tensor", ok)
report("C  hemisphere, N = sin(rho), P = m^2 N", fits(Fr(0), Fr(0), Fr(0), 1))

# ---------------------------------------------------------------- D
okD = ctrlD = True
for _ in range(40):
    n = random.choice([2, 3, 4])
    R = Fr(random.randint(5, 9), random.randint(1, 3))
    x = [Fr(random.randint(-6, 6), 5) for _ in range(n)]
    y = [q + Fr(random.choice([-3, -2, -1, 1, 2, 3]), 7) for q in x]

    def lapse(z):
        return (R * R - sum(q * q for q in z)) / (2 * R)

    r2 = sum((p - q) ** 2 for p, q in zip(x, y))
    grad = sum(-p / R * (p - q) for p, q in zip(x, y))          # DN(x).(x-y)
    # (N(x)-N(y)) Lap G + DN(x).D_x G - P G for G = r^(1-n), divided by r^(-n-1)
    def identity(P):
        return (n - 1) * (lapse(x) - lapse(y)) - (n - 1) * grad - P * r2
    okD &= identity(Fr(n - 1, 2) / R) == 0
    ctrlD &= identity(Fr(n - 1) / R) != 0
report("D  massless vacuum, ball: kernel identity with P = (n-1)/2R, 40 random pairs", okD)
report("D  control: P = (n-1)/R fails for all pairs", ctrlD)
print("RESULT ALL CHECKS PASSED" if problems == 0 else "RESULT %d PROBLEMS" % problems)
