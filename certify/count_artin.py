"""Item 3: certified count of the zeros of H(a,.) in the half-rectangle 0<Re z<T, |Im z|<Y at an Artin point,
compared with certified sign changes on (0,T). Argument principle along P = [T, T+iY] + [T+iY, iY] with Taylor
models: H(z0+w) = sum_{j<=J} c_j w^j + R, |R| <= M (h/rho)^(J+1)/(1-h/rho) (Cauchy), M = sup_{|Im z|<=Y+rho} |H|.
Left edge (imaginary axis): H(iy) = int W cosh(yu) du > 0, so no argument change; the lower half mirrors P."""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESDIR = _os.path.join(HERE, 'results')
import sys, json, time, math
sys.path.insert(0, HERE)
import numpy as np
import etacore as E
from flint import acb, arb, fmpq, ctx

E.set_prec(256)
PI = arb.pi()

def deriv_integrand(a, z, j):
    ea = acb(a).exp(); eia = 1 / ea
    shift = acb(j) * PI / 2
    def f(w, analytic):
        ew = w.exp(); t1, t2 = ew * ea, ew * eia
        if not (t1.real > 0 and t2.real > 0):
            return acb("nan")
        W = (w / 2).exp() * (E.I * t1).modular_eta() * (E.I * t2).modular_eta()
        return W * w ** j * (z * w + shift).cos()
    return f

def Hj(a, z, j):
    v = acb.integral(deriv_integrand(a, acb(z), j), 0, 6, rel_tol=E.TOL, abs_tol=E.TOL)
    return v + acb(arb(0, E.TAIL), arb(0, E.TAIL))

def Mbound(a, Yp):
    ea = acb(a).exp(); eia = 1 / ea
    def f(w, analytic):
        ew = w.exp(); t1, t2 = ew * ea, ew * eia
        if not (t1.real > 0 and t2.real > 0):
            return acb("nan")
        W = (w / 2).exp() * (E.I * t1).modular_eta() * (E.I * t2).modular_eta()
        return W * (acb(Yp) * w).cosh()
    v = acb.integral(f, 0, 6, rel_tol=E.TOL, abs_tol=E.TOL)
    return (v.real + E.TAIL).upper() if False else arb((abs(v) + E.TAIL).upper())

def horner(c, w):
    s = acb(0)
    for cj in reversed(c):
        s = s * w + cj
    return s

def segment_arg(c, eps, d, h, depth_max=40):
    """continuous argument change of H(z0 + t d), t in [-h, h], certified; returns arb."""
    def val(t):
        return horner(c, d * t) + acb(arb(0, eps), arb(0, eps))
    def encl(t0, t1):
        tm = (t0 + t1) / 2; tr = (t1 - t0) / 2
        return horner(c, d * arb(tm, tr.upper())) + acb(arb(0, eps), arb(0, eps))
    total = arb(0); stack = [(arb(-h), arb(h), val(arb(-h)), val(arb(h)), 0)]
    while stack:
        t0, t1, v0, v1, dep = stack.pop()
        V = encl(t0, t1)
        q = v1 / v0
        ok = not V.contains(0) and not (q.real < 0) and bool(q.real > 0 or q.imag != 0)
        argq = q.arg() if ok else None
        if ok and argq.rad() < 0.05:
            total += argq
            continue
        if dep > depth_max:
            raise RuntimeError("subdivision depth exceeded")
        tm = (t0 + t1) / 2; vm = val(tm)
        stack.append((tm, t1, vm, v1, dep + 1)); stack.append((t0, tm, v0, vm, dep + 1))
    return total

def count_zeros(a, T, Y, L=0.05, J=17, rho=0.25, log=print):
    Mb = Mbound(a, Y + rho)
    h = L / 2
    eps = arb((Mb * (arb(h) / rho) ** (J + 1) / (1 - arb(h) / rho)).upper())
    # path P: vertical T -> T+iY, then horizontal T+iY -> iY
    segs = []
    nv = max(1, int(math.ceil(Y / L)))
    for k in range(nv):
        y0 = Y * (k + 0.5) / nv
        segs.append((acb(T, y0), acb(0, 1), Y / nv / 2))
    nh = int(math.ceil(T / L))
    for k in range(nh):
        x0 = T - T * (k + 0.5) / nh
        segs.append((acb(x0, Y), acb(-1, 0), T / nh / 2))
    total = arb(0); jfact = [math.factorial(j) for j in range(J + 1)]
    for (z0, d, hh) in segs:
        c = [Hj(a, z0, j) / jfact[j] for j in range(J + 1)]
        epsh = arb((Mb * (arb(hh) / rho) ** (J + 1) / (1 - arb(hh) / rho)).upper())
        total += segment_arg(c, epsh, d, arb(hh))
    N = total / PI
    return N, Mb, eps, len(segs)

def real_sign_changes(a_float, a, T):
    cc = E.wcoef(a_float)
    xs = np.arange(0.0005, T, 0.0005)
    hv = np.cos(np.multiply.outer(xs, E.U)) @ cc
    sc = np.nonzero(np.sign(hv[:-1]) != np.sign(hv[1:]))[0]
    zeros = list(xs[sc] - hv[sc] * (xs[sc + 1] - xs[sc]) / (hv[sc + 1] - hv[sc]))
    pts = [0.0] + [(zeros[i] + zeros[i + 1]) / 2 for i in range(len(zeros) - 1)] + [T]
    signs = []
    for p in pts:
        x = E.exact(repr(round(float(p), 6))) if p != T else E.exact(repr(float(T)))
        v = E.H(a, x).real
        s = 1 if v > 0 else (-1 if v < 0 else 0)
        signs.append(s)
    changes = sum(1 for i in range(len(signs) - 1) if signs[i] * signs[i + 1] == -1)
    certain = all(s != 0 for s in signs)
    return changes, certain, zeros

def choose_T(a_float, target=20.0):
    cc = E.wcoef(a_float)
    xs = np.arange(target - 1.0, target + 1.0, 0.0005)
    hv = np.cos(np.multiply.outer(xs, E.U)) @ cc
    sc = np.nonzero(np.sign(hv[:-1]) != np.sign(hv[1:]))[0]
    zz = xs[sc]
    below = zz[zz < target]; above = zz[zz >= target]
    lo_z = below[-1] if len(below) else target - 0.5
    hi_z = above[0] if len(above) else target + 0.5
    return round(float((lo_z + hi_z) / 2), 3)

if __name__ == "__main__":
    pairs = [(int(s.split(',')[0]), int(s.split(',')[1])) for s in sys.argv[1:]] or [(6, 18)]
    out = {}
    for A, B in pairs:
        t0 = time.time()
        a = (arb(B).log() - arb(A).log()) / 2
        a_f = 0.5 * math.log(B / A)
        T = choose_T(a_f)
        Y = 0.6
        S, certain, zeros = real_sign_changes(a_f, a, T)
        N, Mb, eps, nseg = count_zeros(a, T, Y)
        n_int = int(round(float(N.mid())))
        Nok = bool(abs(N - n_int) < arb("0.25"))
        res = dict(A=A, B=B, a=a_f, T=T, Y=Y, sign_changes=S, signs_certain=certain, argument_principle=N.str(6, radius=True),
                   N=n_int if Nok else None, all_real=bool(Nok and certain and n_int == S), M=Mb.str(6), eps=eps.str(3),
                   segments=nseg, seconds=round(time.time() - t0, 1), approx_zeros=[round(float(z), 6) for z in zeros])
        out[f"{A},{B}"] = res
        print(json.dumps({k: v for k, v in res.items() if k != "approx_zeros"}), flush=True)
    tag = "_".join(f"{A}-{B}" for A, B in pairs)
    json.dump(out, open(_os.path.join(RESDIR, f"count_{tag}.json"), "w"), indent=1)
