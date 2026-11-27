"""Implementation B, lower side: independent acceptance test for beta_c > 631/1000.

Written separately from Implementation A, from the inequalities of the
bracket appendix. Run lower_two_tail_certificate.py beforehand: this program reads
its certificate JSON (only the rational tail constants a_i, q_i, beta, u, the
field and the step) and its two positive trial vectors. The trial vectors carry
no proof burden: Collatz bounds hold for any positive vector.
It re-checks (1) the quadrature conditions q_i <= exp(-x_i/kappa) and
a_i <= w_i e^{x_i} q_i^{R+1}/kappa^2, and K0(r) <= 1/r^2 exactly for R < r <= 400;
(2) that the field is at least 2 beta u times its own upper bound for the
missing mass; (3) the truncation constant delta; (4) the coefficient matrices,
built twice (closed formula and explicit polynomial products) and compared
exactly; (5) both Collatz bounds and the final exact comparison
U1/(L0(1-delta)) < exp(u/20000).
Arithmetic model (different from Implementation A): exact Fractions
for all parameters and exponents; decimal's correctly rounded exp, widened by
two units in the last place, for the scalar weights; the matrix action in IEEE
binary64 round-to-nearest without BLAS and without directed rounding, with the
error bounded a priori by the standard model fl(a op b) = (a op b)(1+t),
|t| <= 2^-53, for nonnegative data, applied in exact Fractions at the end.
Usage: python3 second_lower_engine.py   (requires numpy; ~20 s)
Writes second_lower_engine_result.json next to this file.
"""
import sys, os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')


import json, math, time
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal as Dec, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
import numpy as np

t0 = time.monotonic()
ROOT = Path(__file__).resolve().parent
REC = json.loads((ROOT / 'lower_two_R16_p20_q10_b631_1000_s20000_certificate.json').read_text())
PREC = 50
DN = Context(prec=PREC, rounding=ROUND_FLOOR)
UPc = Context(prec=PREC, rounding=ROUND_CEILING)
NE = Context(prec=PREC, rounding=ROUND_HALF_EVEN)
def lo(x):
    x = Q(x); return DN.divide(Dec(x.numerator), Dec(x.denominator))
def hi(x):
    x = Q(x); return UPc.divide(Dec(x.numerator), Dec(x.denominator))
def exp_lo(x): return NE.next_minus(NE.next_minus(NE.exp(x)))
def exp_hi(x): return NE.next_plus(NE.next_plus(NE.exp(x)))
def sqrt_lo(x): return NE.next_minus(NE.next_minus(NE.sqrt(x)))
def sqrt_hi(x): return NE.next_plus(NE.next_plus(NE.sqrt(x)))

out = {}
R = REC['R']; P1, P2 = REC['degrees']
beta = Q(REC['beta']); u = Q(REC['u']); step = Q(REC['step']); H = Q(REC['field'])
assert R == 16 and (P1, P2) == (20, 10) and beta == Q(631, 1000) and u == Q(890164, 1000000)
tails = [(Q(t['a']), Q(t['q'])) for t in REC['tails']]
NST = 1 << R; HALF = NST >> 1

# ---- 1. pointwise minorant K0 <= 1/r^2 via the quadrature conditions (T1) ----
tau = Q(5 * R, 2)
s3l, s3h = sqrt_lo(Dec(3)), sqrt_hi(Dec(3))
node_lo = [DN.subtract(Dec(3), s3h), DN.add(Dec(3), s3l)]
node_hi = [UPc.subtract(Dec(3), s3l), UPc.add(Dec(3), s3h)]
wt_lo = [DN.divide(DN.add(Dec(1), DN.divide(Dec(1), s3h)), Dec(2)),
         DN.divide(DN.subtract(Dec(1), UPc.divide(Dec(1), s3l)), Dec(2))]
for i, (a, q) in enumerate(tails):
    # q <= exp(-x_i/tau)
    assert hi(q) <= exp_lo(DN.minus(UPc.divide(node_hi[i], hi(tau))))
    # a <= w_i e^{x_i} q^{R+1} / tau^2
    rhs = DN.multiply(DN.multiply(wt_lo[i], exp_lo(node_lo[i])), lo(q ** (R + 1) / (tau * tau)))
    assert hi(a) <= rhs
# direct exact cross-check of K0(r) <= 1/r^2 for R < r <= 400; beyond the last
# individual peak each term is nonincreasing (ratio q(1+1/r)^2 <= 1)
peak = R + 1
for a, q in tails:
    p = R + 1
    while q * Q((p + 1) ** 2, p * p) > 1:
        p += 1
    peak = max(peak, p)
for rr in range(R + 1, max(peak, 400) + 1):
    assert rr * rr * sum((a * q ** (rr - R - 1) for a, q in tails), Q(0)) <= 1
out['minorant_peak'] = peak

# ---- 2. missing mass and field ------------------------------------------
Mz = 20000
zeta_up = UPc.divide(Dec(2), Dec(2 * Mz + 1))
for rr in range(Mz, 0, -1):
    zeta_up = UPc.add(zeta_up, UPc.divide(Dec(1), Dec(rr * rr)))
HR = sum((Q(1, rr * rr) for rr in range(1, R + 1)), Q(0))
tailmass = sum((a / (1 - q) for a, q in tails), Q(0))
missing_up = UPc.subtract(UPc.subtract(zeta_up, lo(HR)), lo(tailmass))
needed_field = UPc.multiply(hi(2 * beta * u), missing_up)
assert lo(H) >= needed_field, 'field too small'
out['field_minus_needed'] = str(DN.subtract(lo(H), needed_field))
assert 1 - 2 * beta * u * u > 0
out['jump_gap'] = str(1 - 2 * beta * u * u)

# ---- 3. cone constants ---------------------------------------------------
Bs = []; As = []; delta = Q(0)
for (a, q), deg in zip(tails, (P1, P2)):
    b = beta * a / (1 - q); A = 4 * b / (1 - q)
    assert A < deg + 2
    delta += A ** (deg + 1) / math.factorial(deg + 1) / (1 - A / Q(deg + 2))
    Bs.append(b); As.append(A)
assert 0 < delta < 1
out['delta_upper'] = float(delta)

# ---- 4. exact coefficient matrices, two independent constructions --------
def closed(q, A, s, c, size):
    M = [[Q(0)] * size for _ in range(size)]
    for i in range(size):
        for j in range(size):
            tot = Q(0)
            for k in range(min(i, j) + 1):
                tot += Q(math.comb(j, k)) * q ** k * c ** (j - k) * s ** (i - k) / math.factorial(i - k)
            M[i][j] = Q(math.factorial(i), math.factorial(j)) * A ** (j - i) * tot
    return M
def by_series(q, A, s, c, size):
    # coefficient i of exp(s y) * (q y + c)^j by explicit polynomial products
    M = [[Q(0)] * size for _ in range(size)]
    ex = [s ** t / math.factorial(t) for t in range(size)]
    for j in range(size):
        poly = [Q(1)]
        for _ in range(j):
            new = [Q(0)] * (len(poly) + 1)
            for t, x in enumerate(poly):
                new[t] += c * x; new[t + 1] += q * x
            poly = new
        for i in range(size):
            coef = sum((poly[t] * ex[i - t] for t in range(min(i, len(poly) - 1) + 1)), Q(0))
            M[i][j] = coef * Q(math.factorial(i), math.factorial(j)) * A ** (j - i)
    return M
CM = {}
for ti, ((a, q), deg) in enumerate(zip(tails, (P1, P2))):
    for dbit in (0, 1):
        for e in (1, -1):
            s = 4 * Bs[ti] if e == 1 else Q(0)
            c = (1 - q) * dbit
            M1 = closed(q, As[ti], s, c, deg + 1)
            if deg == P2:
                assert M1 == by_series(q, As[ti], s, c, deg + 1)
            else:
                M2 = by_series(q, As[ti], s, c, deg + 1)
                assert all(M1[i][j] == M2[i][j] for i in range(deg + 1) for j in range(deg + 1))
            assert all(x >= 0 for row in M1 for x in row)
            CM[(ti, dbit, e)] = M1
minC = min(float(x) for M in CM.values() for row in M for x in row if x > 0)

# ---- 5. scalar weights, exact exponents -----------------------------------
Lc = 1
for rr in range(1, R + 1):
    Lc = Lc * rr * rr // math.gcd(Lc, rr * rr)
coef = [Lc // (rr * rr) for rr in range(1, R + 1)]
states = np.arange(NST, dtype=np.int64)
core_num = np.zeros(NST, dtype=np.int64)
for rr in range(1, R + 1):
    core_num += coef[rr - 1] * (2 * ((states >> (rr - 1)) & 1) - 1)
dbits = (states >> (R - 1)) & 1
Bsum = sum(Bs, Q(0))
cache = {}
def weights(h):
    wl = {1: np.empty(NST), -1: np.empty(NST)}
    omega = Q(0)
    for e in (1, -1):
        for st in range(NST):
            key = (e, int(core_num[st]), int(dbits[st]))
            x = Q(e) * h + beta * e * Q(int(core_num[st]), Lc) - beta * HR - e * Bsum - 2 * Bsum * int(dbits[st])
            assert -4 < x < 4
            xl, xh = lo(x), hi(x)
            el, eh = exp_lo(xl), exp_hi(xh)
            wl[e][st] = float(eh)
            rel = Q(UPc.divide(UPc.subtract(eh, el), el))
            if rel > omega:
                omega = rel
    return wl, omega

# ---- 6. matrix action and a-priori error bound ----------------------------
def branch(v, wts, e, dbit, mask):
            ebit = 1 if e == 1 else 0
            sprime = ((states[mask] << 1) | ebit) & (NST - 1)
            assert np.all(dbits[mask] == dbit)
            V = v[sprime]                             # (n, P1+1, P2+1)
            C2 = [[float(x) for x in row] for row in CM[(1, dbit, e)]]
            C1 = [[float(x) for x in row] for row in CM[(0, dbit, e)]]
            T = np.zeros_like(V)
            for i2 in range(P2 + 1):
                acc = None
                for j2 in range(P2 + 1):
                    if C2[i2][j2] != 0.0:
                        term = V[:, :, j2] * C2[i2][j2]
                        acc = term if acc is None else acc + term
                T[:, :, i2] = acc
            Y = np.zeros_like(V)
            for i1 in range(P1 + 1):
                acc = None
                for j1 in range(P1 + 1):
                    if C1[i1][j1] != 0.0:
                        term = T[:, j1, :] * C1[i1][j1]
                        acc = term if acc is None else acc + term
                Y[:, i1, :] = acc
            Y *= wts[e][mask][:, None, None]
            return Y

def ratio_extremes(v, wts, chunk=4096):
    lo_r = math.inf; hi_r = 0.0
    for st0 in range(0, NST, chunk):
        mask = np.arange(st0, min(NST, st0 + chunk))
        dbit = int(dbits[st0])
        y = branch(v, wts, 1, dbit, mask)
        y += branch(v, wts, -1, dbit, mask)       # one rounding per entry
        y /= v[mask]
        lo_r = min(lo_r, float(y.min())); hi_r = max(hi_r, float(y.max()))
    return lo_r, hi_r

uu = Q(1, 1 << 53)
results = []
for idx, h in enumerate((H, H + step)):
    v = np.load(ROOT / f'lower_two_R16_p20_q10_b631_1000_s20000_field{idx}.npy', allow_pickle=False)
    assert v.shape == (NST, P1 + 1, P2 + 1) and v.dtype == np.float64
    assert np.all(np.isfinite(v)) and float(v.min()) > 0
    wts, omega = weights(h)
    tiny = float(v.min()) * minC * minC * min(float(wts[1].min()), float(wts[-1].min()))
    assert tiny > 2.0 ** -1000, 'possible underflow'
    rmin_f, rmax_f = ratio_extremes(v, wts)
    rmin = Q(rmin_f); rmax = Q(rmax_f)
    # per term: two converted matrix entries (u each), weight (omega+u),
    # <=11 + <=21 sequential sum roundings, 2 products, weight product,
    # branch sum: (1+u)^37 * (1+omega+u) covers all; division adds (1+u)
    omega2 = omega + uu * (1 + omega)
    E = (1 + uu) ** 36 * (1 + omega2) - 1
    Em = 1 - (1 - uu) ** 36 * (1 - omega2)
    lam_lo = rmin / ((1 + uu) * (1 + E))
    lam_hi = rmax / ((1 - uu) * (1 - Em))
    results.append((lam_lo, lam_hi))
    out[f'field{idx}'] = dict(lambda_low=float(lam_lo), lambda_high=float(lam_hi), width=float(lam_hi - lam_lo), omega=float(omega), error_bound=float(E))
    print(json.dumps(dict(field=idx, lam=[float(lam_lo), float(lam_hi)])), flush=True)
    del v

L0 = results[0][0]; U1 = results[1][1]
ratio_up = U1 / (L0 * (1 - delta))
thr = Q(exp_lo(lo(step * u)))
out['ratio_upper'] = float(ratio_up)
out['exp_su_lower'] = float(thr)
out['margin'] = float(thr - ratio_up)
out['success'] = bool(ratio_up < thr)
out['secant_upper'] = float((Q(NE.ln(hi(ratio_up))) ) / step)
(ROOT / 'second_lower_engine_result.json').write_text(json.dumps(out, indent=2) + '\n', encoding='utf-8', newline='\n')
print(json.dumps({k: out[k] for k in ('success', 'margin', 'ratio_upper', 'field_minus_needed')}), flush=True)
