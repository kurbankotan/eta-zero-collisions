"""Rerun of the certified counts at the seven eigenform points with (i) a tail bound valid for derivatives up to
order 17 (Lemma 1: < 1e-80 for j <= 10 and < 1e-76 for j <= 17 when |Im z| <= 1) and (ii) the same exact rational
height T on the contour and in the sign test."""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESDIR = _os.path.join(HERE, 'results')
import sys, json, time, math
sys.path.insert(0, HERE)
import etacore as E
import count_artin as CA
from flint import acb, arb
E.set_prec(256)
PI = arb.pi()
TAIL_HI = arb("1e-76")

def Hj(a, z, j):
    v = acb.integral(CA.deriv_integrand(a, acb(z), j), 0, 6, rel_tol=E.TOL, abs_tol=E.TOL)
    t = E.TAIL if j <= 10 else TAIL_HI
    return v + acb(arb(0, t), arb(0, t))

def count_zeros(a, T_txt, Y, L=0.05, J=17, rho=0.25):
    Mb = CA.Mbound(a, Y + rho)
    T = E.exact(T_txt); Tf = float(T_txt)
    segs = []
    nv = max(1, int(math.ceil(Y / L)))
    for k in range(nv):
        y0 = E.exact(repr(round(Y * (k + 0.5) / nv, 12)))
        segs.append((acb(T, y0), acb(0, 1), arb(Y) / nv / 2))
    nh = int(math.ceil(Tf / L))
    for k in range(nh):
        x0 = T - T * (2 * k + 1) / (2 * nh)
        segs.append((acb(x0, arb(Y)), acb(-1, 0), T / nh / 2))
    total = arb(0); jfact = [math.factorial(j) for j in range(J + 1)]
    for (z0, d, hh) in segs:
        c = [Hj(a, z0, j) / jfact[j] for j in range(J + 1)]
        epsh = arb((Mb * (hh / rho) ** (J + 1) / (1 - hh / rho)).upper())
        total += CA.segment_arg(c, epsh, d, hh)
    return total / PI, Mb, len(segs)

HEIGHTS = {(12, 12): "20.075", (8, 16): "19.676", (6, 18): "19.928", (4, 20): "19.973",
           (3, 21): "19.66", (2, 22): "19.869", (1, 23): "19.706"}

if __name__ == "__main__":
    pairs = [(12, 12), (8, 16), (6, 18), (4, 20), (3, 21), (2, 22), (1, 23)]
    out = {}
    for A, B in pairs:
        t0 = time.time()
        a = (arb(B).log() - arb(A).log()) / 2
        a_f = 0.5 * math.log(B / A)
        T_txt = HEIGHTS[(A, B)]
        S, certain, zeros = CA.real_sign_changes(a_f, a, float(T_txt))
        N, Mb, nseg = count_zeros(a, T_txt, 0.6)
        n_int = int(round(float(N.mid())))
        Nok = bool(abs(N - n_int) < arb("0.25"))
        res = dict(A=A, B=B, a=a_f, T=T_txt, Y=0.6, sign_changes=S, signs_certain=certain,
                   argument_principle=N.str(6, radius=True), N=n_int if Nok else None,
                   all_real=bool(Nok and certain and n_int == S), M=Mb.str(6), segments=nseg,
                   seconds=round(time.time() - t0, 1), approx_zeros=[round(float(z), 6) for z in zeros])
        out[f"{A},{B}"] = res
        print(json.dumps({k: v for k, v in res.items() if k != "approx_zeros"}), flush=True)
        json.dump(out, open(_os.path.join(RESDIR, "count_v2_all.json"), "w"), indent=1)
