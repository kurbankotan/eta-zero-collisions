"""Exploratory float64 search for zeros of H(a_{A,B}, z) with Im z < -1/2 (Re s > 1) at the five non-multiplicative
pairs, |Re z| < 22: count zeros in boxes by the argument principle on a fine grid, then Newton."""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESDIR = _os.path.join(HERE, 'results')
import sys, numpy as np
sys.path.insert(0, HERE)
import etacore as E
U = E.U
def Hc(cc, z):
    return np.cos(np.multiply.outer(z, U)) @ cc
def Hz(cc, z):
    return -(np.sin(np.multiply.outer(z, U)) * U) @ cc
pairs = [(5,19),(7,17),(9,15),(10,14),(11,13)]
for A, B in pairs:
    a = 0.5*np.log(B/A); cc = E.wcoef(a)
    found = []
    # boxes [x0,x0+1] x [-1.6,-0.5]; winding number along the box boundary sampled finely
    for x0 in np.arange(0.0, 22.0, 1.0):
        n = 400
        xs = np.linspace(x0, x0+1, n); ys = np.linspace(-0.5, -1.6, n)
        path = np.concatenate([xs + 1j*(-0.5), (x0+1) + 1j*ys, xs[::-1] + 1j*(-1.6), x0 + 1j*ys[::-1]])
        h = Hc(cc, path)
        w = np.sum(np.angle(h[1:]/h[:-1])) + np.angle(h[0]/h[-1])
        k = int(round(w/(2*np.pi)))
        if k:
            # locate by Newton from grid minima
            X, Y = np.meshgrid(np.linspace(x0, x0+1, 60), np.linspace(-0.5, -1.6, 60))
            Z = (X + 1j*Y).ravel(); hv = np.abs(Hc(cc, Z))
            for z0 in Z[np.argsort(hv)[:40]]:
                z = z0
                for _ in range(50):
                    z = z - Hc(cc, np.array([z]))[0]/Hz(cc, np.array([z]))[0]
                if x0-0.01 <= z.real <= x0+1.01 and -1.61 <= z.imag <= -0.5 and abs(Hc(cc, np.array([z]))[0]) < 1e-14:
                    if all(abs(z - f) > 1e-6 for f in found):
                        found.append(z)
            print(f"  (A,B)=({A},{B}) box Re in [{x0:.0f},{x0+1:.0f}]: winding {k}")
    print(f"(A,B)=({A},{B}) a={a:.6f}: zeros with -1.6<Im z<-0.5, 0<Re z<22:", [f"{z.real:.6f}{z.imag:+.6f}i" for z in sorted(found, key=lambda t: t.real)])
