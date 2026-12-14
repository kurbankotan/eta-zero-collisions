"""Item 4: for each pair (A,B) with A+B=24, find a prime p not dividing AB and n coprime to p with
c(pn) != c(p) c(n), where f_{A,B} = eta(A tau) eta(B tau) = sum c(n) q^n. Such a pair shows that f is not an
eigenfunction of T_p (p not dividing the level), which is the hypothesis needed for Booker-Thorne, Thm 1.1."""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESDIR = _os.path.join(HERE, 'results')
from math import gcd, isqrt
NMAX = 4000
def chi12(k):
    r = k % 12
    return 1 if r in (1, 11) else (-1 if r in (5, 7) else 0)
def coeffs(A, B, nmax=NMAX):
    c = [0] * (nmax + 1)
    kmax = isqrt(24 * nmax // A) + 1
    for k in range(1, kmax + 1):
        ck = chi12(k)
        if not ck: continue
        rest = 24 * nmax - A * k * k
        if rest < 0: break
        for l in range(1, isqrt(max(rest, 0) // B) + 2):
            cl = chi12(l)
            if not cl: continue
            m = A * k * k + B * l * l
            if m % 24 == 0 and m // 24 <= nmax:
                c[m // 24] += ck * cl
    return c
def primes(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]
P = primes(NMAX)
for A in range(1, 13):
    B = 24 - A; N = A * B
    c = coeffs(A, B)
    assert c[1] == 1
    wit = None
    for pn_max in range(2, NMAX + 1):          # smallest p*n first
        for p in P:
            if p > pn_max: break
            if N % p == 0 or pn_max % p: continue
            n = pn_max // p
            if gcd(n, p) != 1: continue
            if c[p * n] != c[p] * c[n]:
                wit = (p, n, c[p * n], c[p], c[n]); break
        if wit: break
    print(f"A={A:2d} B={B:2d} N={N:3d}  " + (f"witness p={wit[0]}, n={wit[1]}: c({wit[0]*wit[1]})={wit[2]} but c(p)c(n)={wit[3]}*{wit[4]}={wit[3]*wit[4]}" if wit else "no witness up to 4000 (multiplicative at good primes)"))
