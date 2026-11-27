"""Implementation B, upper side: independent acceptance test for beta_c < 11544/7225.

Written separately from Implementation A, from the inequalities
(U1)-(U7) of the bracket appendix. It re-derives every hypothesis of the
renormalization with the record's constants (gamma, gamma0, D, R_*, varrho, A_0,
eps, N), recomputes the residual run-length transfer bound with its own burn
length (1500), the tiled denominator with its own zeta(2) tail bound, and the
minority cost (closed form and exact end-segment sum), and compares with the
invariant threshold.
Arithmetic model: Python decimal with directed rounding contexts
(ROUND_FLOOR / ROUND_CEILING) for + - * /, and decimal's correctly rounded
exp and ln widened by two units in the last place; no floats, no numpy.
Usage: python3 second_upper_engine.py   (standard library only; ~10 s)
Writes second_upper_engine_result.json next to this file.
"""
import sys


import json, time
from fractions import Fraction as Q
from decimal import Decimal as Dec, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN

t0 = time.monotonic()
PREC = 60
DN = Context(prec=PREC, rounding=ROUND_FLOOR)
UP = Context(prec=PREC, rounding=ROUND_CEILING)
NE = Context(prec=PREC, rounding=ROUND_HALF_EVEN)

def lo(x):
    x = Q(x); return DN.divide(Dec(x.numerator), Dec(x.denominator))
def hi(x):
    x = Q(x); return UP.divide(Dec(x.numerator), Dec(x.denominator))
def exp_lo(x):  # x: Decimal, exact input; returns <= exp(x)
    return NE.next_minus(NE.next_minus(NE.exp(x)))
def exp_hi(x):
    return NE.next_plus(NE.next_plus(NE.exp(x)))
def ln_lo(x):
    assert x > 0
    return NE.next_minus(NE.next_minus(NE.ln(x)))
def ln_hi(x):
    assert x > 0
    return NE.next_plus(NE.next_plus(NE.ln(x)))
def ceil_q(x):
    x = Q(x); return -((-x.numerator) // x.denominator)

out = {}
# ---------------- parameters claimed by the record -----------------------
K = Q(11544, 7225); d = 88; g = Q(17, 20); g0 = Q(91, 100)
kmin = 4096; nmin = 100
Dd = 121; r = Q(7, 5); A0 = 3268; Rstar = 56
eps = Q(2589056032828385, 9007199254740992)
N = 497156
m0 = 1500           # own burn length (Implementation A used 1056); any m0 < N works
TILES = 16

# ---------------- (A) hypotheses of the renormalization --------------------
assert Q(3, 4) < g < g0 < 1
assert 2 * g0 ** 2 + g0 >= 2                       # case (c) of U4
k0 = N // 2
assert N % 2 == 0 and k0 >= kmin
m = ceil_q((1 - g0) * N / 2)
assert m == 22373 and m > d and 2 * m <= N - 1
s = 2 * K * g * g
assert s == Q(1443, 625) and s > 1
# bridge constant: a/(2h) >= n/F for k>=kmin, n>=nmin, g<=g'<=g0 (re-derived)
Fg = 2 * (g * (6 - 4 * g) + Q(5, kmin)) / (g * (1 - Q(4, nmin)) - Q(1, kmin * nmin))
assert Dd >= nmin
# density-loss constant: need Rstar >= 2*g0 (bridged case) and
# Rstar >= g0*(n+2)/2 for all n <= D-1 (unbridged long run)
assert Rstar >= 2 * g0 and Rstar >= g0 * (Dd + 1) / 2
total_loss = Q(Rstar) * r / (A0 * (r - 1))
assert total_loss < g0 - g
w = r + Q(1, A0)
# (U1): eps > 4 F^s (D-1)^(1-s)/(s-1), via rigorous logs
# log req = ln4 + s ln F - (s-1) ln(D-1) - ln(s-1)
t1 = UP.multiply(hi(s), ln_hi(hi(Fg)))
t2 = DN.multiply(lo(s - 1), ln_lo(Dec(Dd - 1)))
t3 = ln_lo(lo(s - 1))
log_req_hi = UP.subtract(UP.subtract(UP.add(ln_hi(Dec(4)), t1), t2), t3)
log_eps_lo = ln_lo(lo(eps))
assert log_eps_lo > log_req_hi
invariant = (1 / (w * w) - eps) / 2
assert invariant > 0
threshold = invariant / (A0 * A0)                 # C_0 = ceil(A0) = A0
log_thr_lo = ln_lo(lo(threshold))
out['U1_log_eps_minus_required'] = str(DN.subtract(log_eps_lo, log_req_hi))
out['total_density_loss'] = str(total_loss)
out['threshold_log_lower'] = str(log_thr_lo)

# ---------------- (B) residual transfer: upper bound on Z_l/2 --------------
l = [Q(0)] + [Q(1, rr * rr) - Q(1, (d + 1) ** 2) for rr in range(1, d + 1)]
cum = [Q(0)]
for x in l[1:]:
    cum.append(cum[-1] + x)
def idx(a, b):
    return (a - 1) * (d + 1) + b
count = d * (d + 1)
nxt_same = [0] * count; nxt_flip = [0] * count
w_same = [None] * count; w_flip = [None] * count
cache = {}
def wexp_hi(cost):   # upper bound of exp(-cost), cost >= 0 rational
    if cost == 0:
        return Dec(1)
    if cost not in cache:
        cache[cost] = exp_hi(-lo(cost))   # -cost <= -lo(cost)
    return cache[cost]
for a in range(1, d + 1):
    for b in range(0, d + 1):
        i = idx(a, b)
        nxt_same[i] = idx(min(d, a + 1), b)
        nxt_flip[i] = idx(1, a)
        w_same[i] = wexp_hi(2 * K * (cum[min(d, a + b)] - cum[a]))
        w_flip[i] = wexp_hi(2 * K * cum[a])
v = [Dec(1)] * count
mul = UP.multiply; add = UP.add
for it in range(m0):
    v = [add(mul(w_same[i], v[nxt_same[i]]), mul(w_flip[i], v[nxt_flip[i]])) for i in range(count)]
mv = [add(mul(w_same[i], v[nxt_same[i]]), mul(w_flip[i], v[nxt_flip[i]])) for i in range(count)]
lam_plus = max(UP.divide(mv[i], v[i]) for i in range(count))
x0 = idx(1, 0)
v0 = v[x0]
# log(Z_l/2) <= log v0 + (N-1-m0) log lam_plus
logZl_hi = UP.add(ln_hi(v0), UP.multiply(Dec(N - 1 - m0), ln_hi(lam_plus)))
out['lambda_plus_upper'] = str(lam_plus)
out['v0_upper'] = str(v0)
out['logZl_half_upper'] = str(logZl_hi)

# ---------------- (C) denominator: tiled isolated minus runs --------------
Mz = 20000
tail_after = [Dec(0)] * (Mz + 2)   # tail_after[j] >= sum_{r>j} r^-2
acc = UP.divide(Dec(2), Dec(2 * Mz + 1))           # sum_{r>Mz} r^-2 < 1/(Mz+1/2)
for rr in range(Mz, 0, -1):
    tail_after[rr] = acc
    acc = UP.add(acc, UP.divide(Dec(1), Dec(rr * rr)))
ww = []
for j in range(1, TILES + 1):
    Hj = sum((Q(1, i) for i in range(1, j + 1)), Q(0))
    c_up = UP.multiply(Dec(2), UP.add(hi(Hj), UP.multiply(Dec(j), tail_after[j])))
    cost_up = UP.multiply(hi(2 * K), c_up)
    ww.append(exp_lo(DN.minus(cost_up)))         # <= exp(-2K c_j)
Htile = Dec(1)
for x in ww:
    Htile = UP.add(Htile, x)
lam_minus = Dec(1)
for j, x in enumerate(ww, 1):
    hp = Dec(1)
    for _ in range(j):
        hp = UP.multiply(hp, Htile)
    lam_minus = DN.add(lam_minus, DN.divide(x, hp))
assert Dec(1) < lam_minus <= Htile
log_lam_minus_lo = ln_lo(lam_minus)
logZJ_half_lo = DN.multiply(Dec(N - TILES), log_lam_minus_lo)
out['tile_weights_lower'] = [str(x) for x in ww]
out['lambda_minus_lower'] = str(lam_minus)
# numerical check of the lemma W_n >= lam^(n-16) with the same weights
W = [Dec(1)]
pw = Dec(1)
for n in range(1, 3001):
    tot = W[n - 1]
    for j, x in enumerate(ww, 1):
        if n - j - 1 >= 0:
            tot = DN.add(tot, DN.multiply(x, W[n - j - 1]))
    W.append(tot)
    if n > TILES:
        pw = UP.multiply(pw, lam_minus)
    if n >= TILES:
        assert tot >= pw, n

# ---------------- (D) minority cost of the smooth part ---------------------
Cs_formula_lo = DN.add(DN.add(ln_lo(lo(Q(m + 1, d + 1))), lo(Q(d, 2 * (d + 1)))),
                       lo(Q(m, m + 1) - Q(m, N - m + 1)))
# direct lower bound of the exact end-segment cost f(m)=sum_r s_r * count_r
direct = Dec(0)
for rr in range(1, N):
    c = min(m, N - rr) - max(1, m + 1 - rr) + 1
    if c > 0:
        sr = Q(1, max(rr, d + 1) ** 2)
        direct = DN.add(direct, DN.multiply(Dec(c), lo(sr)))
assert direct >= Cs_formula_lo
out['Cs_formula_lower'] = str(Cs_formula_lo)
out['Cs_direct_lower'] = str(direct)

# ---------------- (E) final comparison (U7) vs (U3) ------------------------
def seed_upper(Cs_lo):
    x = UP.add(ln_hi(Dec(2)), UP.minus(DN.multiply(lo(2 * K), Cs_lo)))
    x = UP.add(x, logZl_hi)
    x = UP.subtract(x, logZJ_half_lo)
    return x
seed_formula = seed_upper(Cs_formula_lo)
seed_direct = seed_upper(direct)
margin_formula = DN.subtract(log_thr_lo, seed_formula)
margin_direct = DN.subtract(log_thr_lo, seed_direct)
out['log_seed_upper_formula'] = str(seed_formula)
out['log_seed_upper_direct'] = str(seed_direct)
out['margin_formula_Cs'] = str(margin_formula)
out['margin_direct_Cs'] = str(margin_direct)
out['success'] = bool(margin_formula > 0)
out['burn'] = m0
import os
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'second_upper_engine_result.json'), 'w', newline='\n') as f:
    json.dump(out, f, indent=2); f.write('\n')
print(json.dumps({k: out[k] for k in ('success', 'margin_formula_Cs', 'margin_direct_Cs', 'lambda_plus_upper', 'lambda_minus_lower', 'v0_upper', 'U1_log_eps_minus_required')}), flush=True)
