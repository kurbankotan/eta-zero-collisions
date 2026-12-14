"""Rigorous upper bounds for |H(a,z)| on complex polydisks via the shifted contour u = t + i*theta:
   2H(a,z) = int_R W_a(t+i theta) exp(i z (t+i theta)) dt,  W_a(u) = e^{u/2} eta(i e^{u+a}) eta(i e^{u-a}).
Facts used: W_a(-u) = W_a(u) and W_conj(a)(conj u) = conj W_a(u), so for an a-disk symmetric under conjugation
sup_a |W_a(t+i theta)| is even in t; each eta factor is evaluated after inversion eta(i e^v) = e^{-v/2} eta(i e^{-v})
whenever Re v < 0, which keeps Im(tau) >= cos(theta + r) > 0.
|H(a,z)| <= e^{-theta (Re z)_min} * int_0^inf sup_a |W_a(t+i theta)| e^{(|Im z|)_max t} dt  (Riemann upper sum + tail)."""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESDIR = _os.path.join(HERE, 'results')
import math
from flint import acb, arb, ctx

I = acb(0, 1)

def cexp(v):
    """exp of a complex ball via real functions (tighter than acb.exp on wide balls)."""
    e = v.real.exp()
    return acb(e * v.imag.cos(), e * v.imag.sin())

def eta_ball(tau, nmax=6):
    """Dedekind eta on a complex ball in the upper half-plane with tight radius propagation:
    exact transformations eta(t+n) = e^{pi i n/12} eta(t), eta(-1/t) = sqrt(-i t) eta(t) chosen from the midpoint,
    then the pentagonal series with an explicit tail bound (Im tau >= 0.8 at that point)."""
    fac = acb(1)
    for _ in range(40):
        n = round(float(tau.real.mid()))
        if n:
            tau = tau - n
            fac = fac * cexp(acb(0, arb.pi() * n / 12))
        tm = tau.mid()
        if float(abs(tm).mid()) < 0.999:
            # eta(tau) = (-i tau)^(-1/2) eta(-1/tau)
            fac = fac / (-I * tau).sqrt()
            tau = -1 / tau
            continue
        break
    if not (tau.imag > 0.8):
        if not (tau.imag > 0.3):
            return acb("nan")
    q = cexp(2 * arb.pi() * I * tau)
    s = acb(0)
    for k in range(-nmax, nmax + 1):
        s += (-1) ** (k % 2) * q ** (k * (3 * k - 1) // 2)
    aq = abs(q).upper()
    if not (aq < 1):
        return acb("nan")
    e = (nmax + 1) * (3 * nmax + 2) // 2
    tail = 2 * aq ** e / (1 - aq)
    s += acb(arb(0, tail.upper()), arb(0, tail.upper()))
    return fac * cexp(arb.pi() * I * tau / 12) * s

def eta_exp(v):
    """eta(i e^v) for a complex ball v with |Im v| < pi/2, using the inversion when Re v < 0."""
    if v.real < 0:
        return cexp(-v / 2) * eta_ball(I * cexp(-v))
    return eta_ball(I * cexp(v))

def W_ball(u, a):
    return cexp(u / 2) * eta_exp(u + a) * eta_exp(u - a)

def tail_log_bound(T1, theta, r, ymax, re_a_abs_max):
    # for t >= T1 >= |Re a| + 1: both eta factors are used without inversion, Im tau_k >= e^{t-|Re a|} cos(theta+r),
    # |eta(tau)| <= exp(-pi Im tau/12) * exp(q/(1-q)) <= 1.01 exp(-pi Im tau/12) (Im tau >= 1), |e^{u/2}| = e^{t/2}
    # => |W| <= 1.02 e^{t/2} exp(-(pi/6) cos(theta+r) e^{t-|Re a|}).  int_{T1}^inf e^{(1/2+ymax)t} exp(-c e^t) dt
    c = math.pi / 6 * math.cos(theta + r) * math.exp(-re_a_abs_max)
    k = 0.5 + ymax
    v0 = math.exp(T1)
    assert v0 * math.cos(theta + r) * math.exp(-re_a_abs_max) >= 1.0
    denom = c - max(k - 1, 0) / v0
    assert denom > 0
    return (k - 1) * T1 - c * v0 - math.log(denom) + math.log(1.02)

def M_polydisk(a0, r, zc, rho, theta, T1=None, dt=0.02, na=10, prec=80):
    """upper bound of |H(a,z)| for complex a with |Re a - a0|<=r, |Im a|<=r and |z - zc| <= rho (z complex)."""
    old = ctx.prec; ctx.prec = prec
    try:
        assert theta + r < math.pi / 2
        zc = acb(zc)
        ymax = abs(float(zc.imag.mid())) + rho
        xmin = float(zc.real.mid()) - rho
        re_a_abs_max = abs(a0) + r
        if T1 is None:
            T1 = re_a_abs_max + 1.0
            while True:
                try:
                    if tail_log_bound(T1, theta, r, ymax, re_a_abs_max) < -230: break
                except AssertionError:
                    pass
                T1 += 0.5
        subs = []
        h = r / na
        for i in range(na):
            for j in range(na):
                subs.append(acb(arb(a0 - r + (2 * i + 1) * h, h), arb(-r + (2 * j + 1) * h, h)))
        n = int(math.ceil(T1 / dt)); s = arb(0)
        for k in range(n):
            tb = arb(k * dt + dt / 2, dt / 2)
            u = acb(tb, theta)
            sup = arb(0)
            for ab in subs:
                w = abs(W_ball(u, ab))
                if not w.is_finite():
                    raise ValueError(f"non-finite W at t={k*dt}")
                sup = max(sup, w.upper(), key=lambda x: float(x.upper()))
            s += arb(sup.upper()) * arb(ymax * (k + 1) * dt).exp().upper() * dt
        total = s + arb(tail_log_bound(T1, theta, r, ymax, re_a_abs_max)).exp()
        return arb((arb(-theta * xmin).exp() * total * arb("1.000001")).upper())   # (1/2)*2*...; tiny inflation
    finally:
        ctx.prec = old
