"""Item 1: certify both edge zeros (double zeros) of every excursion found by the float64 scan, and locate one
nonreal zero inside each excursion by a Rouche test. Writes edges_results.json and edges_log.txt."""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESDIR = _os.path.join(HERE, 'results')
import json, time, sys
sys.path.insert(0, HERE)
import numpy as np
import etacore as E
from flint import acb, arb, fmpq

E.set_prec(320)
LOG = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

def newton_double_zero(a0, x0, tol_exp=60, maxit=40):
    a, x = arb(a0), arb(x0)
    for it in range(maxit):
        (f0, f1), ((j00, j01), (j10, j11)) = E.F_and_J(a, x)
        det = j00 * j11 - j01 * j10
        da, dx = (j11 * f0 - j01 * f1) / det, (-j10 * f0 + j00 * f1) / det
        da, dx = da.mid(), dx.mid()
        lam = 1
        while abs(float(da)) * lam > 0.02 or abs(float(dx)) * lam > 0.3:   # damping for far starts
            lam /= 2
        a, x = arb(a.mid() - lam * da), arb(x.mid() - lam * dx)
        if lam == 1 and max(abs(da), abs(dx)) < arb(10) ** -tol_exp:
            return a, x, it + 1
    return a, x, maxit

def certify_edge(a0, x0):
    a, x, nit = newton_double_zero(a0, x0)
    A_txt, X_txt = a.mid().str(45, radius=False), x.mid().str(45, radius=False)
    Ac, Xc = E.exact(A_txt), E.exact(X_txt)
    (_, _), ((j00, j01), (j10, j11)) = E.F_and_J(Ac, Xc)
    det = (j00 * j11 - j01 * j10).mid()
    M = [[round(float(j11.mid() / det)), round(float(-j01.mid() / det))],
         [round(float(-j10.mid() / det)), round(float(j00.mid() / det))]]
    for r_exp in (30, 35, 25, 40):
        k = E.krawczyk(Ac, Xc, M, r_exp)
        if k["ok"]:
            break
    ha_pos, ha_neg = bool(k["Ha"] > 0), bool(k["Ha"] < 0)
    hxx_pos, hxx_neg = bool(k["Hxx"] > 0), bool(k["Hxx"] < 0)
    signs_ok = (ha_pos or ha_neg) and (hxx_pos or hxx_neg)
    kind = None
    if signs_ok:
        kind = "departure" if (ha_pos == hxx_pos) else "return"
    return dict(center=[A_txt, X_txt], M=M, newton_iterations=nit, box=f"1e-{r_exp}", contraction=k["ok"],
                delta_upper=E.up(k["delta"]), q_upper=E.up(k["q"]), dist_upper=E.up(k["dist"]),
                H_a=E.encl(k["Ha"]), H_xx=E.encl(k["Hxx"]), signs_ok=signs_ok, kind=kind)

def certify_nonreal_zero(a_txt, z0, r_exp=20):
    a = E.exact(a_txt)
    z = acb(arb(repr(float(z0.real))), arb(repr(float(z0.imag))))
    for it in range(40):
        h0, h1 = E.H(a, z, 0), E.H(a, z, 1)
        step = (h0 / h1)
        z = acb(z.real.mid() - step.real.mid(), z.imag.mid() - step.imag.mid())
        if abs(step).mid() < arb(10) ** -60:
            break
    re_txt, im_txt = z.real.mid().str(30, radius=False), z.imag.mid().str(30, radius=False)
    c = acb(E.exact(re_txt), E.exact(im_txt))
    Hc, Hpc = E.H(a, c, 0), E.H(a, c, 1)
    r = arb(fmpq(1, 10**r_exp))
    lhs, rhs = abs(Hc) + 10 * r * r, r * abs(Hpc)
    ok = bool(lhs < rhs) and bool(c.imag > r) and bool(c.imag + r < 1)
    return dict(a=a_txt, center=[re_txt, im_txt], radius=f"1e-{r_exp}", lhs_upper=E.up(lhs), rhs_lower=E.lo(rhs), ok=ok)

REP = {"A": "23/16", "B": "1.2525", "C": "1.5", "D": "0.1775", "E": "0.525", "F": "0.7325", "G": "1.0345"}
T0 = time.time()
tracks = {n: E.trace(a, z) for n, (a, z) in E.SEEDS.items()}
log(f"float64 tracks recomputed in {time.time() - T0:.1f} s")
OUT = {}
for n in ["D", "E", "F", "G", "B", "A", "C"]:
    t = tracks[n]
    res = {"track": dict(a_first=float(t[0, 0]), z_first=[float(t[0, 1]), float(t[0, 2])],
                         a_last=float(t[-1, 0]), z_last=[float(t[-1, 1]), float(t[-1, 2])])}
    for end, row in (("left", t[0]), ("right", t[-1])):
        t1 = time.time()
        e = certify_edge(repr(float(row[0])), repr(float(row[1])))
        e["offset_from_track_end_a"] = float(arb(e["center"][0]).mid()) - float(row[0])
        e["seconds"] = round(time.time() - t1, 1)
        res[end] = e
        log(f"{n} {end:5s}: a_c={e['center'][0][:16]} x_c={e['center'][1][:16]} box {e['box']} contraction {e['contraction']} "
            f"delta<={e['delta_upper']} q<={e['q_upper']} | H_a {e['H_a']} H_xx {e['H_xx']} -> {e['kind']} "
            f"({e['newton_iterations']} Newton steps, {e['seconds']} s)")
    # one located nonreal zero inside the excursion, at the Laguerre point of Table 6
    a_rep = REP[n]
    a_f = float(sum(map(float, a_rep.split('/'))) if '/' not in a_rep else 23 / 16)
    z_f = E.newton(a_f, E.SEEDS[n][1] if n != "A" else 14.6787 + 0.3111j)
    rz = certify_nonreal_zero(a_rep, z_f)
    res["rouche"] = rz
    log(f"{n} Rouche at a={a_rep}: zero within {rz['radius']} of {rz['center'][0][:14]}+{rz['center'][1][:12]}i : {rz['ok']} "
        f"(|H(c)|+10r^2 <= {rz['lhs_upper']} < r|H_z(c)| >= {rz['rhs_lower']})")
    OUT[n] = res
log(f"total {time.time() - T0:.1f} s")
json.dump(OUT, open(_os.path.join(RESDIR, 'edges_results.json'), 'w'), indent=1)
open(_os.path.join(RESDIR, 'edges_log.txt'), 'w').write("\n".join(LOG) + "\n")
