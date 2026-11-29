"""Exact rational checks for the displayed finite examples and constants.

Invoke through verify.py. Only Python's standard library is used.
Each block prints PASS or FAIL with the number of checks it exercised; a
failed check, or a block that exercises no checks, ends the run with FAIL and
a nonzero exit status. Checks are explicit calls, so they also run under
python -O.
"""
import sys
from fractions import Fraction as F

COUNT = [0]


class CheckFailure(Exception):
    pass


def check(condition):
    # One counted check.
    if not condition:
        raise CheckFailure(f"check {COUNT[0]+1} failed")
    COUNT[0] += 1


def endpoint():
    # The integral test bounds zeta(2) above by this rational number.
    n = 10000
    zeta_upper = sum((F(1, r*r) for r in range(1, n+1)), F()) + F(1, n)
    z = F(94113, 100000)
    # Positive atanh series, with no rounding or tail estimate needed below.
    atanh_lower = sum((z**(2*j+1)/F(2*j+1) for j in range(250)), F())
    check(z*atanh_lower > zeta_upper)
    a_lower = F(1, 2*z*z)
    check(a_lower > F(5645, 10000))
    print("endpoint: a_* > 0.5645 (rational series certificate)")


def coarse_chain():
    z, gamma, gamma0 = F(32), F(4, 5), F(9, 10)
    d, rstar, a0, delta, d1 = 512, 522, 20000, F(1, 10000), F(16)
    s = z*gamma*gamma
    check(s == F(512, 25))
    check(s > 20)
    # (128/511)^s < (128/511)^20, since the base is below one.
    bridge_upper = F(4*(d-1), 1)/(s-1)*F(128, d-1)**20
    check(bridge_upper < F(1, 1000))
    check(rstar == d+10)
    check(a0 > 2*rstar)
    check(F(2*rstar, a0) < gamma0-gamma)
    check(gamma*gamma*(1-delta) > F(3, 4)**2)
    exp_lower, term = F(1), F(1)
    for j in range(1, 101):
        term *= F(32, j)
        exp_lower += term
    check(F(6)/exp_lower < delta/F(a0*a0))
    check(F(16, 1000)+512*delta < 1)
    print("coarse chain: bridge, seed, density and induction tests pass")
    print("pure chain: beta_c < 16 with strict margins")


def peierls():
    # q >= 1 is enough for this upper bound on the bad-origin term.
    upper = F(1, 2**40) + 2*F(1, 16**4)/(1-F(1, 16))
    check(upper < F(1, 2))
    for m in range(4, 32):
        check((2*m+5)**2 <= 16**m)
    # Thereafter the polynomial ratio is smaller than 16.
    check(F((2*32+7)**2, (2*32+5)**2) < 16)
    print("Peierls: the stated geometric contour bound is below 1/2")


def series_mul(a, b, degree):
    out = [F() for _ in range(degree+1)]
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i+j <= degree:
                out[i+j] += x*y
    return out


def canonical():
    # Heat matrix [[3/4,1/4],[1/4,3/4]], eigenvalues 1 and 1/2.
    for count in range(1, 9):
        z = [sum((F(1, 2**j) for j in range(k+1)), F())
             for k in range(count+1)]
        returns = [F(1)] + [(1+F(1, 2**k))/2 for k in range(1, count+1)]
        first = [F() for _ in range(count+1)]
        for k in range(1, count+1):
            first[k] = returns[k]-sum((first[j]*returns[k-j]
                                      for j in range(1, k)), F())
        power = [F(1)] + [F() for _ in range(count)]
        renewal_law = []
        for k in range(count+1):
            next_power = series_mul(power, first, count)
            coeff = sum((z[count-j]*(power[j]-next_power[j])
                         for j in range(count+1)), F())
            renewal_law.append(coeff/z[count])
            power = next_power
        # Coefficient of u^N in 1/[1-(3/4)(1+t)u+(t/2)u^2].
        # Polynomial in t for Tr Gamma_N(A diag(t,1)).
        previous2 = [F(1)]
        previous1 = [F(3, 4), F(3, 4)]
        if count == 1:
            poly = previous1
        else:
            for k in range(2, count+1):
                poly = [F() for _ in range(k+1)]
                for j, value in enumerate(previous1):
                    poly[j] += F(3, 4)*value
                    poly[j+1] += F(3, 4)*value
                for j, value in enumerate(previous2):
                    poly[j+1] -= F(1, 2)*value
                previous2, previous1 = previous1, poly
        quantum_law = [value/z[count] for value in poly]
        check(renewal_law == quantum_law)
        check(sum(quantum_law, F()) == 1)
        for value in quantum_law:
            check(value >= 0)
        vacancy = F(3, 4)**count/z[count]
        check(vacancy == quantum_law[0])
        check(vacancy <= F(1, 1)/(1+F(count, 2)))
        check(vacancy >= F(1, 2)**count)
        if count == 2:
            check(vacancy == F(9, 28))
            print("canonical two-site N=2 vacancy: 9/28 (both exact methods)")
    print("return identity: all site probabilities agree for N=1,...,8")
    check(F(1, 1)/(1+F(1)) == F(1, 2))
    print("grand-canonical density-one vacancy: 1/2")


BLOCKS = (
    ("inverse-square endpoint estimate", endpoint),
    ("coarse inverse-square chain", coarse_chain),
    ("Peierls contour bound", peierls),
    ("canonical two-site vacancy and return identity", canonical),
)


def main():
    total = 0
    for label, block in BLOCKS:
        COUNT[0] = 0
        try:
            block()
        except CheckFailure as error:
            print(f"FAIL: {label} ({error})")
            sys.exit(1)
        if COUNT[0] == 0:
            print(f"FAIL: {label} (0 checks exercised)")
            sys.exit(1)
        print(f"PASS: {label} ({COUNT[0]:,} checks)")
        total += COUNT[0]
    print(f"checks exercised: {total:,} in {len(BLOCKS)} blocks")
    print("PASS: all finite arithmetic verifications")


if __name__ == "__main__":
    main()
