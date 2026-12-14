"""Certified nonreal zero of H(a,.) at the non-multiplicative point a = (1/2) log(14/10) (pair (10,14)),
inside excursion D: Newton in Arb, then the Rouche test |H(c)| + 10 r^2 < r |H'(c)| (|H''| < 20 for |Im z| < 1)."""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESDIR = _os.path.join(HERE, 'results')
import sys, json
sys.path.insert(0, HERE)
import etacore as E
from flint import arb, acb, fmpq
E.set_prec(320)
a = arb(fmpq(14, 10)).log() / 2
af = float(a.mid())
zf = 18.49009285905 + 0.1344707698j
for t in [i / 20 for i in range(21)]:
    zf = E.newton(0.1775 + (af - 0.1775) * t, zf)
print("float zero", zf); z = acb(arb(repr(float(zf.real))), arb(repr(float(zf.imag))))
for it in range(40):
    h0, h1 = E.H(a, z, 0), E.H(a, z, 1)
    st = h0 / h1
    z = acb(z.real.mid() - st.real.mid(), z.imag.mid() - st.imag.mid())
    if abs(st).mid() < arb(10) ** -60:
        break
re_t, im_t = z.real.mid().str(30, radius=False), z.imag.mid().str(30, radius=False)
c = acb(E.exact(re_t), E.exact(im_t))
Hc, Hpc = E.H(a, c, 0), E.H(a, c, 1)
r = arb(fmpq(1, 10**20))
lhs, rhs = abs(Hc) + 10 * r * r, r * abs(Hpc)
ok = bool(lhs < rhs) and bool(c.imag > r) and bool(c.imag + r < 1)
s_re = arb(1) / 2 - c.imag   # s = 1/2 + i z  ->  Re s = 1/2 - Im z, Im s = Re z
out = dict(pair=[10, 14], a="log(14/10)/2", a_float=af, center=[re_t, im_t], radius="1e-20", ok=ok,
           lhs_upper=E.up(lhs), rhs_lower=E.lo(rhs), s_conj_pair=[s_re.mid().str(20, radius=False), re_t[:22]])
print(json.dumps(out, indent=1))
json.dump(out, open(_os.path.join(RESDIR, 'zero_10_14.json'), 'w'), indent=1)
