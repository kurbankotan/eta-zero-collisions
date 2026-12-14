"""Shared Arb (rigorous) and float64 (exploratory) evaluators for H(a,z); copied from the reproduction notebook."""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESDIR = _os.path.join(HERE, 'results')
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
import numpy as np
import flint
from flint import acb, arb, ctx, fmpq

ctx.prec = 320
I = acb(0, 1)
TAIL = arb(fmpq(1, 10**80))
TOL = arb(2) ** -300

def set_prec(bits):
    global TOL
    ctx.prec = bits
    TOL = arb(2) ** -(bits - 20)

def exact(text):
    q = Fraction(text)
    return arb(fmpq(q.numerator, q.denominator))

def _dec(x):
    return Decimal(arb(x).mid().str(40, radius=False))

def up(x, d=4):
    u = _dec(arb(x).upper()); u = u + abs(u) * Decimal("1e-30")
    return format(u.quantize(Decimal(1).scaleb(u.adjusted() - d + 1), rounding=ROUND_CEILING), "E")

def lo(x, d=4):
    l = _dec(arb(x).lower()); l = l - abs(l) * Decimal("1e-30")
    return format(l.quantize(Decimal(1).scaleb(l.adjusted() - d + 1), rounding=ROUND_FLOOR), "E")

def encl(x, d=7):
    return [lo(x, d), up(x, d)]

def integrand(a, z, j):
    ea = acb(a).exp(); eia = 1 / ea
    def f(w, analytic):
        ew = w.exp()
        t1, t2 = ew * ea, ew * eia
        if not (t1.real > 0 and t2.real > 0):
            return acb("nan")
        W = (w / 2).exp() * (I * t1).modular_eta() * (I * t2).modular_eta()
        zw = z * w
        return W * zw.cos() if j == 0 else (-w * W * zw.sin() if j == 1 else -w * w * W * zw.cos())
    return f

def H(a, z, j=0):
    val = acb.integral(integrand(a, acb(z), j), 0, 6, rel_tol=TOL, abs_tol=TOL)
    return val + acb(arb(0, TAIL), arb(0, TAIL))

def F_and_J(a, x, h=None):
    h = arb(fmpq(1, 10**15)) if h is None else h
    H0, H1, H2 = (H(a, x, j).real for j in range(3))
    ra, rax = h * h * 9216 / 6, h * h * 36864 / 6
    Ha = (H(a + h, x).real - H(a - h, x).real) / (2 * h) + arb(0, ra.mid() + ra.rad())
    Hax = (H(a + h, x, 1).real - H(a - h, x, 1).real) / (2 * h) + arb(0, rax.mid() + rax.rad())
    return (H0, H1), ((Ha, H1), (Hax, H2))

def krawczyk(A, X, M, r_exp):
    (f0, f1), J = F_and_J(A, X)
    M = [[arb(v) for v in row] for row in M]
    delta = max(abs(M[i][0] * f0 + M[i][1] * f1).upper() for i in range(2))
    IMJ = [[(1 if i == k else 0) - (M[i][0] * J[0][k] + M[i][1] * J[1][k]) for k in range(2)] for i in range(2)]
    nIMJ = max((abs(r[0]) + abs(r[1])).upper() for r in IMJ)
    nM = max((abs(r[0]) + abs(r[1])).upper() for r in M)
    rb = arb(fmpq(1, 10**r_exp))
    q = nIMJ + nM * 50000 * rb
    ok = bool(q < 1) and bool(delta + q * rb < rb)
    wid = arb(0, (50000 * rb).upper())
    return dict(ok=ok, delta=delta, q=q.upper(), dist=(delta / (1 - q)).upper(),
                Ha=J[0][0] + wid, Hxx=J[1][1] + wid, margin=(rb - delta - q * rb).lower())

# ---------------- float64 (exploratory) ----------------
g, gw = np.polynomial.legendre.leggauss(32)
edges = np.linspace(0.0, 6.0, 49)
U = np.concatenate([(e0 + e1) / 2 + (e1 - e0) / 2 * g for e0, e1 in zip(edges[:-1], edges[1:])])
WT = np.concatenate([(e1 - e0) / 2 * gw for e0, e1 in zip(edges[:-1], edges[1:])])

def eta_axis(v):
    y = np.exp(np.abs(v)); q = np.exp(-2 * np.pi * y)
    prod = np.ones_like(y)
    for n in range(1, 10):
        prod *= 1 - q ** n
    val = np.exp(-np.pi * y / 12) * prod
    return np.where(v < 0, val * np.exp(-v / 2), val)

def wcoef(a):
    return WT * np.exp(U / 2) * eta_axis(U + a) * eta_axis(U - a)

def newton(a, z, it=40):
    cc = wcoef(a)
    for _ in range(it):
        hh, dh = np.cos(z * U) @ cc, -(np.sin(z * U) * U) @ cc
        z = z - hh / dh
        if abs(hh / dh) < 1e-13:
            break
    return z

def trace(a0, z0, da=0.0005):
    z0 = newton(a0, z0); out = [(a0, z0.real, z0.imag)]
    for sgn in (-1, 1):
        a, z = a0, z0
        while True:
            z2 = newton(a + sgn * da, z)
            if abs(z2.imag) < 0.02 or abs(z2 - z) > 0.2 or z2.real > 20.5:
                break
            a, z = a + sgn * da, z2
            out.append((a, z.real, z.imag))
    return np.array(sorted(out))

SEEDS = {"A": (23 / 16, 14.6787 + 0.3111j), "B": (1.27, 12.53 + 0.2j), "C": (1.51, 16.17 + 0.37j),
         "D": (0.1775, 18.504 + 0.05j), "E": (0.525, 19.124 + 0.03j), "F": (0.7325, 18.802 + 0.03j),
         "G": (1.0345, 20.046 + 0.03j)}
