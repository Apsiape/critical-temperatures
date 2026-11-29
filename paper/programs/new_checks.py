"""Exact finite identities for the new hard-tile and finite-energy proofs.

Standard library only. From the source directory run:
    python programs/new_checks.py
(use python3 where that is the name of the Python 3 interpreter).
The calculations supplement, and do not replace, the all-size proofs.
Each block prints PASS or FAIL with the number of checks it exercised;
a failed check, or a block that exercises no checks, ends the run with FAIL
and a nonzero exit status. Checks are explicit calls, so they also run
under python -O.
"""
import sys
from fractions import Fraction as F
from itertools import product
from decimal import Decimal, localcontext

COUNT=[0]

class CheckFailure(Exception):
    pass

def check(condition):
    # One counted check.
    if not condition:raise CheckFailure(f'check {COUNT[0]+1} failed')
    COUNT[0]+=1

def require(condition):
    # An uncounted precondition of a rational certificate.
    if not condition:raise CheckFailure('certificate precondition failed')

def exp_bounds(x, terms=50):
    require(x>=0)
    term=F(1); partial=term
    for k in range(1,terms+1):
        term=term*x/k; partial+=term
    nxt=term*x/(terms+1)
    ratio=x/(terms+2)
    require(ratio<1)
    return partial,partial+nxt/(1-ratio)

def root_sign(beta,x):
    # exp(2 beta (2+x))-exp(2 beta (1+x))-exp(2 beta)-1
    a=exp_bounds(2*beta*(2+x));b=exp_bounds(2*beta*(1+x));c=exp_bounds(2*beta)
    lo=a[0]-b[1]-c[1]-1;hi=a[1]-b[0]-c[0]-1
    require(lo>0 or hi<0)
    return 1 if lo>0 else -1

def endpoints():
    den=10**12
    for x in (0,1):
        # Decimal locates candidates; rational Taylor bounds certify them.
        with localcontext() as ctx:
            ctx.prec=60
            lo=Decimal('0.25');hi=Decimal('0.5')
            for _ in range(120):
                mid=(lo+hi)/2
                value=(2*mid*(2+x)).exp()-(2*mid*(1+x)).exp()-(2*mid).exp()-1
                if value<0:lo=mid
                else:hi=mid
            lower=int(lo*den)
        a,b=F(lower,den),F(lower+1,den)
        check(root_sign(a,x)==-1);check(root_sign(b,x)==1)
        rounded=Decimal('0.440687') if x==0 else Decimal('0.304689')
        check(F(rounded)-F(1,2*10**6)<a<b<F(rounded)+F(1,2*10**6))
        check(root_sign(F(1,4),x)<0);check(root_sign(F(1,2),x)>0)
        print(f'b({x}) in [{a}, {b}]; six-place rounding {rounded}')

def reverse(n,k):
    n%=2**k
    return sum(((n>>j)&1)<<(k-1-j) for j in range(k))

def bits():
    for k in range(7):
        for n in range(-2**k,2**k):
            check(reverse(n,k+1)==2*reverse(n,k)+((n>>k)&1))
        for m in range(2**k+1):
            c=[int(reverse(n,k)<m) for n in range(2**k)]
            check(sum(c)==m)
            for n in range(-2**k,2**k):
                check((reverse(n,k)<m)==(reverse(n,k+1)<2*m))
        # Across all denominator levels, nesting reduces to thresholds at this level.
        for m in range(2**k):
            for n in range(2**k):
                check((reverse(n,k)<m)<=(reverse(n,k)<m+1))

def even_polynomial():
    subsets=0
    for p in range(1,7):
        s=[F(i+2,2*i+7) for i in range(p)]
        t=[F(i+1,3*i+8) for i in range(p)]
        signed=F(0)
        for mask in range(1<<(2*p)):
            subsets+=1
            h=[(mask>>i)&1 for i in range(p)]
            loops=[(mask>>(p+i))&1 for i in range(p)]
            if any((h[i-1]+h[i])%2 for i in range(p)):continue
            weight=F(1)
            for i in range(p):
                if h[i]:weight*=s[i]
                if loops[i]:weight*=t[i]
            trivial=not h[0] and sum(loops)%2==0
            signed+=weight if trivial else -weight
        minus=plus=hs=F(1)
        for i in range(p):minus*=1-t[i];plus*=1+t[i];hs*=s[i]
        check(signed==minus-hs*plus)
    return f'{subsets:,} subsets enumerated'

def flow_check(k,n,N):
    flow={};sizes=[n]*k;m=n
    while m<N:
        for axis in range(k):
            volume=1
            for v in sizes:volume*=v
            mass=F(1,2*volume)
            for point in product(*(range(v) for v in sizes)):
                for step in range(m):
                    p=list(point);p[axis]+=step
                    key=(tuple(p),axis)
                    flow[key]=flow.get(key,F(0))+mass
            sizes[axis]*=2
        m*=2
    div={}
    for (p,axis),value in flow.items():
        end=list(p);end[axis]+=1;end=tuple(end)
        div[p]=div.get(p,F(0))+value
        div[end]=div.get(end,F(0))-value
    for p in product(range(N),repeat=k):
        expected=(F(1,n**k) if all(v<n for v in p) else 0)-F(1,N**k)
        check(div.get(p,0)==expected)
    norm=sum(v*v for v in flow.values())
    check(norm<=F(16*k*k,n**(k-2)))
    return norm

def flows():
    check(F(1,2)<F(3,4)**2)
    # The geometric norm sum is <= k/sqrt(2)/(1-3/4), whose square is 8 k^2.
    check(F(1,2)/(1-F(3,4))**2==8<16)
    for k,n,N in ((3,1,4),(3,2,8),(4,1,4),(4,2,8)):
        flow_check(k,n,N)

def scores():
    for q in range(2,10):
        a=F(q,q-1)
        for z in (F(3,2),F(2),F(7,2)):
            p=1-1/z;r=(z-1)/(z-1+q)
            for J in (F(1),F(3,2),F(2)):
                c=F(1,10)
                mean_connected=-J/F(q-1)+(a*J/p-c)*p
                mean_disconnected=-J/F(q-1)+(a*J/p-c)*r
                check(mean_connected==J-c*p)
                check(mean_disconnected==(J-c)*r)
                check(mean_connected>=mean_disconnected)
        M=[F(q*int(i==0)-1,q-1) for i in range(q)]
        u=[F(int(i==0)-int(i==1)) for i in range(q)]
        check(sum(M)==sum(u)==0)
        check(sum(v*v for v in M)/q==F(1,q-1))
        check(sum(v*v for v in u)/q==F(2,q))

BLOCKS=(
    ('endpoint enclosures and six-place roundings of b(0), b(1)',endpoints),
    ('bit reversal, negative indices, representation and cross-level nesting',bits),
    ('signed even-subgraph identity, distinct loops and parallel edge orbits',even_polynomial),
    ('dyadic transport divergence and the conservative infrared coefficient 16',flows),
    ('annealed residual-score identities and centred-colour normalizations',scores),
)

def main():
    total=0
    for label,block in BLOCKS:
        COUNT[0]=0
        try:
            detail=block()
        except CheckFailure as error:
            print(f'FAIL: {label} ({error})');sys.exit(1)
        if COUNT[0]==0:
            print(f'FAIL: {label} (0 checks exercised)');sys.exit(1)
        extra=f'; {detail}' if isinstance(detail,str) else ''
        print(f'PASS: {label} ({COUNT[0]:,} checks{extra})')
        total+=COUNT[0]
    print(f'checks exercised: {total:,} in {len(BLOCKS)} blocks')
    print('PASS: all new finite arithmetic verifications')

if __name__=='__main__':main()
