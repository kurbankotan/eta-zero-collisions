"""Item 2 toolkit: certified continuation of a nonreal zero of H(a,.) along an excursion.
Bivariate Taylor models in (a, z): coefficients of d^k/da^k d^j/dz^j H / (k! j!) for k <= 2 (central differences in a,
step ETA, with Cauchy error bounds) and j <= J (point integrals), remainders from M = sup |H| over a complex polydisk
(|a-a0| <= R_A, |z-zc| <= rho) bounded via the shifted contour (shifted.M_polydisk)."""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESDIR = _os.path.join(HERE, 'results')
import sys, math
sys.path.insert(0, HERE)
import etacore as E
from shifted import M_polydisk
from flint import acb, arb, fmpq, ctx

E.set_prec(256)
PI = arb.pi()
ETA = arb(fmpq(1, 10**8))
R_A, RHO, THETA, J = 0.1, 0.25, 1.3, 5
SEG = 0.05

def Hj(a, z, j):
    ea = acb(a).exp(); eia = 1 / ea
    shift = acb(j) * PI / 2; z = acb(z)
    def f(w, analytic):
        ew = w.exp(); t1, t2 = ew * ea, ew * eia
        if not (t1.real > 0 and t2.real > 0):
            return acb("nan")
        W = (w / 2).exp() * (E.I * t1).modular_eta() * (E.I * t2).modular_eta()
        return W * w ** j * (z * w + shift).cos()
    v = acb.integral(f, 0, 6, rel_tol=E.TOL, abs_tol=E.TOL)
    return v + acb(arb(0, E.TAIL), arb(0, E.TAIL))

def cball(r):
    r = arb(r).upper()
    return acb(arb(0, r), arb(0, r))

def taylor_data(a0, z0, M, kmax=2):
    """[(c0, c1, c2)] for j = 0..J at (a0, z0); c_k includes the central-difference error bound."""
    out = []
    q = (ETA / R_A) ** 2
    for j in range(J + 1):
        jf = math.factorial(j)
        f0 = Hj(a0, z0, j)
        if kmax == 0:
            out.append([f0 / jf]); continue
        fm, fp = Hj(a0 - ETA, z0, j), Hj(a0 + ETA, z0, j)
        e1 = M * ETA ** 2 / ((R_A - ETA) ** 3 * arb(RHO) ** j) / (1 - q)
        e2 = M * ETA ** 2 / ((R_A - ETA) ** 4 * arb(RHO) ** j) / (1 - q)
        c1 = (fp - fm) / (2 * ETA) / jf + cball(e1)
        c2 = (fp - 2 * f0 + fm) / (2 * ETA * ETA) / jf + cball(e2)
        out.append([f0 / jf, c1, c2])
    return out

def horner(c, w):
    s = acb(0)
    for cj in reversed(c):
        s = s * w + cj
    return s

def eps_point(M, h):
    qz = arb(h) / RHO
    return arb((M * qz ** (J + 1) / (1 - qz)).upper())

def eps_interval(M, h, alpha):
    qz, qa = arb(h) / RHO, arb(alpha) / R_A
    return arb((M * (qz ** (J + 1) / (1 - qz) / (1 - qa) + qa ** 3 / (1 - qa) / (1 - qz))).upper())

def nonvanishing(coef, eps, d, h, alpha, depth_max=14):
    """True if H(a, z0 + t d) != 0 for all a in [a0-alpha, a0+alpha] and t in [-h, h]."""
    al = arb(0, arb(alpha).upper())
    C = [c[0] + c[1] * al + c[2] * al * al for c in coef]
    stack = [(arb(-h), arb(h), 0)]
    while stack:
        t0, t1, dep = stack.pop()
        tm = (t0 + t1) / 2; tr = (t1 - t0) / 2
        V = horner(C, d * arb(tm, tr.upper())) + cball(eps)
        if not V.contains(0):
            continue
        if dep >= depth_max:
            return False
        stack.append((tm, t1, dep + 1)); stack.append((t0, tm, dep + 1))
    return True

def segment_arg(c, eps, d, h, depth_max=40):
    def val(t):
        return horner(c, d * t) + cball(eps)
    def encl(t0, t1):
        tm = (t0 + t1) / 2; tr = (t1 - t0) / 2
        return horner(c, d * arb(tm, tr.upper())) + cball(eps)
    total = arb(0); stack = [(arb(-h), arb(h), val(arb(-h)), val(arb(h)), 0)]
    while stack:
        t0, t1, v0, v1, dep = stack.pop()
        V = encl(t0, t1)
        q = v1 / v0
        ok = not V.contains(0) and not (q.real < 0)
        if ok:
            argq = q.arg()
            if argq.rad() < 0.05:
                total += argq
                continue
        if dep > depth_max:
            raise RuntimeError("subdivision depth exceeded")
        tm = (t0 + t1) / 2; vm = val(tm)
        stack.append((tm, t1, vm, v1, dep + 1)); stack.append((t0, tm, v0, vm, dep + 1))
    return total

def box_sides(box):
    x0, x1, y0, y1 = box
    return [(complex(x0, y0), complex(x1, y0)), (complex(x1, y0), complex(x1, y1)),
            (complex(x1, y1), complex(x0, y1)), (complex(x0, y1), complex(x0, y0))]

def certify_box(a0_txt, alpha_txt, box, kmax=2, Mcache=None):
    """For all a in [a0-alpha, a0+alpha]: H != 0 on the boundary of box (if kmax=2); count of zeros inside at a0.
    The four sides are tiled exactly: corners are the exact decimals of the box, segment centres and half-lengths
    are exact rationals, so consecutive segments meet without gaps. Returns dict(ok_boundary, count_ball, count)."""
    from fractions import Fraction
    a0 = E.exact(a0_txt); alpha = E.exact(alpha_txt)
    a0f = float(fmpq_from(a0_txt))
    x0, x1, y0, y1 = [Fraction(repr(float(v))) for v in box]
    corners = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    total = arb(0); ok_b = True; Ms = []
    for i in range(4):
        (px, py), (qx, qy) = corners[i], corners[(i + 1) % 4]
        L = abs(qx - px) + abs(qy - py)                      # sides are axis-parallel
        n = max(1, math.ceil(float(L) / SEG)); hq = L / (2 * n)
        d = acb(int((qx - px) / L), int((qy - py) / L))
        h = arb(fmpq(hq.numerator, hq.denominator))
        mid = complex(float((px + qx) / 2), float((py + qy) / 2))
        M = M_polydisk(a0f, R_A + 1e-6, acb(mid.real, mid.imag), float(L) / 2 + RHO, THETA)
        Ms.append(float(M.mid()))
        for k in range(n):
            cx = px + (qx - px) * (2 * k + 1) / (2 * n); cy = py + (qy - py) * (2 * k + 1) / (2 * n)
            z0 = acb(arb(fmpq(cx.numerator, cx.denominator)), arb(fmpq(cy.numerator, cy.denominator)))
            coef = taylor_data(a0, z0, M, kmax=kmax)
            if kmax == 2:
                if not nonvanishing(coef, eps_interval(M, h, alpha), d, h, alpha):
                    ok_b = False
            total += segment_arg([c[0] for c in coef], eps_point(M, h), d, h)
    N = total / (2 * PI)
    n_int = int(round(float(N.mid())))
    return dict(ok_boundary=ok_b, count_ball=N.str(5, radius=True), count=n_int if abs(N - n_int) < 0.25 else None,
                M_max=max(Ms))
def fmpq_from(txt):
    from fractions import Fraction
    return Fraction(txt)
