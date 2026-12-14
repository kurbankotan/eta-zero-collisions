"""Item 2: certified continuation along one excursion (default A). Chain of a-intervals with boxes in the upper
half-plane (one zero each, boundary nonvanishing for all a), links between consecutive boxes, and local analysis
at both certified edge zeros. Usage: python3 run_excursion.py A [n_jobs_part k]"""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESDIR = _os.path.join(HERE, 'results')
import sys, json, time, math
from fractions import Fraction
sys.path.insert(0, HERE)
import numpy as np
import etacore as Ef
import contlib as C
from contlib import certify_box, Hj, taylor_data, cball, horner, R_A, RHO, THETA
from shifted import M_polydisk
from flint import acb, arb, fmpq

name = sys.argv[1] if len(sys.argv) > 1 else "A"
part = sys.argv[2] if len(sys.argv) > 2 else "all"      # "chain0", "chain1", "edges", "all"
EDG = json.load(open(_os.path.join(RESDIR, 'edges_results.json')))[name]
aL_txt, xL_txt = EDG["left"]["center"]; aR_txt, xR_txt = EDG["right"]["center"]
aLf, xLf, aRf, xRf = float(aL_txt), float(xL_txt), float(aR_txt), float(xR_txt)
STEP = Fraction(sys.argv[4]) if len(sys.argv) > 4 else Fraction(3, 1000)
OFF = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0004
a_start = Fraction(math.ceil((aLf + OFF) * 10000), 10000)
a_end = Fraction(math.floor((aRf - OFF) * 10000), 10000)
nint = int(math.ceil((a_end - a_start) / STEP))
grid = [a_start + (a_end - a_start) * k / nint for k in range(nint + 1)]
seed = Ef.SEEDS[name]
import os
C.J = int(os.environ.get("JZ", "8" if name in ("D", "E", "F", "G") else "5"))   # z-Taylor degree (high excursions: 8)

def zeros_float(a_list, a_seed, z_seed):
    out = []; z = z_seed
    for a in np.linspace(a_seed, float(a_list[0]), 40):
        z = Ef.newton(a, z)
    for a in a_list:
        z = Ef.newton(float(a), z); out.append(z)
    return out

def fr(x):  # exact decimal text
    return str(Fraction(x).limit_denominator(10**12)) if isinstance(x, Fraction) else repr(round(float(x), 6))

boxes = []
for k in range(nint):
    lo, hi = grid[k], grid[k + 1]
    zs = zeros_float([lo + (hi - lo) * i / 6 for i in range(7)], seed[0], seed[1])
    re = [w.real for w in zs]; im = [w.imag for w in zs]
    boxes.append((round(min(re) - 0.06, 6), round(max(re) + 0.06, 6), round(max(min(im) - 0.06, 0.01), 6), round(max(im) + 0.06, 6)))
    assert min(im) - 0.02 > boxes[-1][2]

LOG = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

def robust_interval(lo, hi, box):
    for seg, splits in ((0.05, 1), (0.0125, 1), (0.0125, 3), (0.00625, 6)):
        C.SEG = seg; ok = True; subs = []
        for i in range(splits):
            s_lo = lo + (hi - lo) * i / splits; s_hi = lo + (hi - lo) * (i + 1) / splits
            try:
                r = certify_box(str((s_lo + s_hi) / 2), str((s_hi - s_lo) / 2), box)
            except RuntimeError:
                ok = False; break
            subs.append(dict(a=[str(s_lo), str(s_hi)], ok_boundary=r["ok_boundary"], count=r["count"], count_ball=r["count_ball"]))
            if not (r["ok_boundary"] and r["count"] == 1):
                ok = False; break
        C.SEG = 0.05
        if ok:
            return dict(ok=True, seg=seg, splits=splits, subs=subs)
    return dict(ok=False, subs=subs)

def robust_link(a, box):
    for seg in (0.05, 0.0125, 0.00625):
        C.SEG = seg
        try:
            rl = certify_box(str(a), "0", box, kmax=0)
        except RuntimeError:
            continue
        finally:
            C.SEG = 0.05
        if rl["count"] == 1:
            rl["seg"] = seg
            return rl
    return dict(count=None)

RES = dict(name=name, a_grid=[str(g) for g in grid], boxes=boxes, intervals=[], links=[], edges={})
t0 = time.time()
# checkpoint: the run can resume after an interruption; completed intervals, links and edges are kept
CKPT = _os.path.join(RESDIR, f"result_{name}_{part}.ckpt.json")
done = set()
try:
    ck = json.load(open(CKPT))
    if ck["a_grid"] == RES["a_grid"] and [list(map(float, b)) for b in ck["boxes"]] == [list(map(float, b)) for b in boxes]:
        RES["intervals"], RES["links"], RES["edges"] = ck["intervals"], ck["links"], ck["edges"]
        done = {d["k"] for d in RES["intervals"]}
        log(f"resumed from checkpoint: {len(done)} intervals, {len(RES['links'])} links, edges {sorted(RES['edges'])}")
except (FileNotFoundError, ValueError, KeyError):
    pass
def save_ckpt():
    json.dump(RES, open(CKPT + ".tmp", "w")); __import__("os").replace(CKPT + ".tmp", CKPT)
if part in ("all", "chain0", "chain1"):
    ks = range(nint) if part == "all" else (range(0, nint // 2) if part == "chain0" else range(nint // 2, nint))
    for k in ks:
        if k in done and (k + 1 >= nint or any(l["k"] == k for l in RES["links"])):
            continue
        RES["intervals"] = [d for d in RES["intervals"] if d["k"] != k]
        RES["links"] = [l for l in RES["links"] if l["k"] != k]
        lo, hi = grid[k], grid[k + 1]
        a0, al = (lo + hi) / 2, (hi - lo) / 2
        t1 = time.time()
        r = robust_interval(lo, hi, boxes[k])
        r.update(k=k, a=[str(lo), str(hi)], box=boxes[k], seconds=round(time.time() - t1, 1))
        RES["intervals"].append(r)
        log(f"interval {k}: a in [{float(lo):.4f},{float(hi):.4f}] box {boxes[k]} ok {r['ok']} (seg {r.get('seg')}, splits {r.get('splits')}) ({r['seconds']}s)")
        if k + 1 < nint:
            b, c = boxes[k], boxes[k + 1]
            bi = (max(b[0], c[0]), min(b[1], c[1]), max(b[2], c[2]), min(b[3], c[3]))
            t2 = time.time()
            rl = robust_link(hi, bi)
            rl.update(k=k, a=str(hi), box=bi, seconds=round(time.time() - t2, 1))
            RES["links"].append(rl)
            log(f"  link {k}->{k+1} at a={float(hi):.4f}: intersection {bi} count {rl['count']} (seg {rl.get('seg')})")
        save_ckpt()

# half-width of the edge box R0: H_a(a, .) changes sign within 0.1 of the edge for E and F (float64 scan)
W0 = float(__import__("os").environ.get("W0", {"E": "0.06", "F": "0.04"}.get(name, "0.1")))

def certify_R0(a_lo, a_hi, R0):
    """count 2 and boundary nonvanishing on R0 for all a in [a_lo, a_hi]; finer z-segments, then a-splitting"""
    last = None
    for nsplit, seg in ((1, 0.025), (1, 0.0125), (2, 0.0125), (4, 0.0125), (8, 0.00625)):
        ok = True; subs = []
        for i in range(nsplit):
            s_lo = a_lo + (a_hi - a_lo) * i / nsplit; s_hi = a_lo + (a_hi - a_lo) * (i + 1) / nsplit
            C.SEG = seg
            try:
                r = certify_box(str((s_lo + s_hi) / 2), str((s_hi - s_lo) / 2), R0)
            except RuntimeError:
                r = None
            C.SEG = 0.05
            if not (r and r["ok_boundary"] and r["count"] == 2):
                ok = False; last = r; break
            subs.append(dict(a=[str(s_lo), str(s_hi)], count=r["count"], count_ball=r["count_ball"]))
        if ok:
            return dict(ok_boundary=True, count=2, count_ball=subs[0]["count_ball"], seg=seg, nsplit=nsplit, subs=subs)
    return dict(ok_boundary=False, count=None if last is None else last.get("count"), count_ball=None)

def edge_local(side):
    """side 'left' or 'right': box R0 straddling the real axis about the edge zero, count 2 over the a-interval
    between the edge and the first/last chain value; no real zero on S = R0 n R for a strictly inside, by
    H(a_c*, x) >= 0 on S (H_xx > 0 on S and H = H_x = 0 at x_c*) and the sign of H_a on [a_lo, a_hi] x S."""
    if side == "left":
        ac_txt, xc_txt, a_link = aL_txt, xL_txt, grid[0]
        a_lo = Fraction(ac_txt) - Fraction(1, 10**30); a_hi = a_link
    else:
        ac_txt, xc_txt, a_link = aR_txt, xR_txt, grid[-1]
        a_lo = a_link; a_hi = Fraction(ac_txt) + Fraction(1, 10**30)
    xc = float(xc_txt); w0, h0 = W0, 0.12
    R0 = (round(xc - w0, 6), round(xc + w0, 6), -h0, h0)
    out = {}
    r = certify_R0(a_lo, a_hi, R0)
    out["R0"] = dict(box=R0, a=[str(a_lo), str(a_hi)], **r)
    M = M_polydisk(float(ac_txt), R_A + 1e-6, acb(xc, 0), w0 + RHO, THETA)
    npc = 10
    S_lo, S_hi = Fraction(repr(R0[0])), Fraction(repr(R0[1]))       # S = R0 n R, tiled exactly by npc pieces
    hwq = (S_hi - S_lo) / (2 * npc)
    hw = arb(fmpq(hwq.numerator, hwq.denominator))
    q = hw / RHO
    # (i) H_xx(a_c*, x) > 0 on S, piecewise Taylor in x about 10 centres (|a_c* - centre| <= 1e-30)
    J2 = 10
    a_ball = Ef.exact(ac_txt) + arb(0, arb(fmpq(1, 10**30)))
    s2 = sum(j * (j - 1) * q ** (j - 2) for j in range(2, J2 + 1))
    tail = (M / RHO ** 2) * (2 / (1 - q) ** 3 - s2)
    vxx = []
    xks = [Ef.exact(str(S_lo + (2 * i + 1) * hwq)) for i in range(npc)]
    for xk_b in xks:
        c = [Hj(a_ball, xk_b, j) / math.factorial(j) for j in range(J2 + 1)]
        cxx = [c[j + 2] * (j + 2) * (j + 1) for j in range(J2 - 1)]
        vxx.append(horner(cxx, acb(arb(0, hw.upper()))).real + arb(0, tail.upper()))
    # H(a_c*, x) has the sign s of H_xx on S (H = H_x = 0 at x_c*); on the chain side of the edge
    # H(a, x) = H(a_c*, x) + H_a(xi, x)(a - a_c*) keeps the strict sign s when H_a has sign s (left) or -s (right)
    sgn = 1 if all(v > 0 for v in vxx) else (-1 if all(v < 0 for v in vxx) else 0)
    want = sgn if side == "left" else -sgn
    # (ii) sign of H_a on [a_lo, a_hi] x S: a-interval split into nsa pieces (Taylor in a about each midpoint);
    # one M2 bounds |H| on the R_A-polydisks about every piece midpoint
    a_mid = (a_lo + a_hi) / 2; a_half = (a_hi - a_lo) / 2
    M2 = M_polydisk(float(a_mid), R_A + float(a_half) + 1e-6, acb(xc, 0), w0 + RHO, THETA)
    okHa = False; nsa_used = None
    for nsa in ((1, 4, 16, 64) if sgn != 0 else ()):
        good = True
        for m in range(nsa):
            s_lo = a_lo + (a_hi - a_lo) * m / nsa; s_hi = a_lo + (a_hi - a_lo) * (m + 1) / nsa
            a0 = (s_lo + s_hi) / 2; al = (s_hi - s_lo) / 2
            qa = arb(float(al) * (1 + 1e-9)) / R_A
            Ra = (M2 / R_A) * (q ** 9 / (1 - q) / (1 - qa) ** 2 + 1 / (1 - q) * (1 / (1 - qa) ** 2 - 1 - 2 * qa))
            alb = arb(0, arb(float(al) * (1 + 1e-9)).upper())
            for xk_b in xks:
                Jsave = C.J; C.J = 8
                coef = taylor_data(Ef.exact(str(a0)), xk_b, M2)
                C.J = Jsave
                Ca = [cf[1] + 2 * cf[2] * alb for cf in coef]
                va = horner(Ca, acb(arb(0, hw.upper()))).real + arb(0, Ra.upper())
                if not ((va > 0) if want > 0 else (va < 0)):
                    good = False; break
            if not good:
                break
        if good:
            okHa = True; nsa_used = nsa; break
    out["Ha_a_pieces"] = nsa_used
    out["Hxx_sign_on_S"] = {1: "+", -1: "-", 0: "indefinite"}[sgn]
    out["Hxx_definite_on_S"] = sgn != 0
    out["Ha_sign_on_region"] = okHa
    out["Ha_expected_sign"] = {1: "+", -1: "-", 0: "?"}[want]
    # (iii) link: the upper zero of R0 is the zero of the adjacent chain box at a_link
    b = boxes[0] if side == "left" else boxes[-1]
    bi = (max(b[0], R0[0]), min(b[1], R0[1]), max(b[2], R0[2]), min(b[3], R0[3]))
    rl = robust_link(a_link, bi)
    if rl.get("count") is None:
        rl = dict(count=None, count_ball=None)
    out["link"] = dict(a=str(a_link), box=bi, count=rl["count"], count_ball=rl["count_ball"])
    out["M"] = float(M.mid())
    return out

if part in ("all", "edges"):
    for side in ("left", "right"):
        if side in RES["edges"]:
            continue
        t1 = time.time()
        e = edge_local(side)
        e["seconds"] = round(time.time() - t1, 1)
        RES["edges"][side] = e
        log(f"edge {side}: {json.dumps(e)}")
        save_ckpt()
RES["intervals"].sort(key=lambda d: d["k"]); RES["links"].sort(key=lambda d: d["k"])
RES["seconds"] = round(time.time() - t0, 1)
json.dump(RES, open(_os.path.join(RESDIR, f"result_{name}_{part}.json"), "w"), indent=1)
open(_os.path.join(RESDIR, f"log_{name}_{part}.txt"), "w").write("\n".join(LOG) + "\n")
log(f"done in {RES['seconds']} s")
