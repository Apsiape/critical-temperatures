"""Implementation A, upper side: proves beta_c < 11544/7225 (appendix, upper certificate).

Bounds the free-seed failure probability p_seed of a block of N sites by spin
words, as in the seed lemma of the bracket appendix (colour factor, smooth
minority cost C_phi, residual run-length transfer matrix with an outward
Collatz bound, tiled denominator), and checks it against the invariant
threshold of the overlap recursion and iteration lemmas:
    log 2 - 2 beta C_phi + (v_0 - 1) + (N-1-n_0)(lambda_+ - 1) - (N-16) log lambda_-
        < log[(w^-2 - eps) / (2 A_0^2)].
Floating point only proposes constants and the seed size; exponentials are
Taylor-enclosed with outward binary64 steps; every acceptance sign, power and
logarithm bound is an exact Fraction.
Usage: python3 upper_refine_certificate.py 88 11544/7225 17/20 91/100
Writes upper_refine_d88_b11544_7225_g17_20_h91_100_certificate.json and a
63 KB trial vector next to this file. Requires numpy. OpenBLAS is limited to
one thread (memory only; no BLAS call is made).
"""
import sys,os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')

import math,json,time,hashlib
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import numpy as np

ROOT=Path(__file__).resolve().parent
K=F(sys.argv[2]) if len(sys.argv)>2 else F(462,289)
DRES=int(sys.argv[1]) if len(sys.argv)>1 else 88
GAMMA=F(sys.argv[3]) if len(sys.argv)>3 else F(17,20)
GAMMA0=F(sys.argv[4]) if len(sys.argv)>4 else F(91,100)
PREFIX=f'upper_refine_d{DRES}_b{K.numerator}_{K.denominator}_g{GAMMA.numerator}_{GAMMA.denominator}_h{GAMMA0.numerator}_{GAMMA0.denominator}'
KMIN=4096;NMIN=100;TILES=16
assert F(3,4)<GAMMA<GAMMA0<1
assert 2*GAMMA0**2+GAMMA0>=2
assert sys.float_info.mant_dig==53 and sys.float_info.radix==2
assert np.finfo(np.float64).nmant==52 and np.finfo(np.float64).maxexp==1024
start=time.monotonic()

def down(x):return np.nextafter(x,-np.inf)
def up(x):return np.nextafter(x,np.inf)
def box(x):
    y=float(x)
    return float(np.nextafter(y,-np.inf)),float(np.nextafter(y,np.inf))

def exp_penalty(exact):
    # All arguments are nonpositive rationals. Invert a positive Taylor
    # enclosure after reducing the positive argument by 64.
    xlo=np.array([box(-x)[0] if x else 0.0 for x in exact])
    xhi=np.array([box(-x)[1] if x else 0.0 for x in exact])
    assert np.min(xlo)>=0 and np.max(xhi)<32
    zl=down(xlo/64);zh=up(xhi/64)
    zl=np.maximum(zl,0)
    cl,ch=box(F(1,math.factorial(16)))
    lo=np.zeros_like(zl)+cl;hi=np.zeros_like(zh)+ch
    for j in range(15,-1,-1):
        cl,ch=box(F(1,math.factorial(j)))
        lo=down(down(lo*zl)+cl);hi=up(up(hi*zh)+ch)
    hi=up(hi+2.0**-60)
    for _ in range(6):lo=down(lo*lo);hi=up(hi*hi)
    resultlo=down(1/hi);resulthi=up(1/lo)
    for i,x in enumerate(exact):
        if not x: resultlo[i]=resulthi[i]=1.0
    return resultlo,resulthi

def atanh_log(z,terms=40):
    assert 0<=z<=F(1,3)
    term=z;total=F(0)
    for j in range(terms):
        total+=term/F(2*j+1);term*=z*z
    remainder=2*term/F(2*terms+1)/(1-z*z)
    return 2*total,2*total+remainder

LN2=atanh_log(F(1,3))
def dyadic_down(x,bits=120):return F((x.numerator*(1<<bits))//x.denominator,1<<bits)
def dyadic_up(x,bits=120):return -dyadic_down(-x,bits)
def log_box(x):
    x=F(x);assert x>0
    k=0
    while x>=2:x/=2;k+=1
    while x<1:x*=2;k-=1
    lo,hi=atanh_log((x-1)/(x+1))
    if k>=0:return dyadic_down(lo+k*LN2[0]),dyadic_up(hi+k*LN2[1])
    return dyadic_down(lo+k*LN2[1]),dyadic_up(hi+k*LN2[0])

def ceil(x):return -((-x.numerator)//x.denominator)

@lru_cache(None)
def root_upper(x,n,bits=55):
    # Exact bisection: the returned dyadic's nth power is >=x.
    scale=1<<bits;target=x*scale**n
    lo=0;hi=scale
    while F(hi**n)<target:hi*=2
    while hi-lo>1:
        mid=(hi+lo)//2
        if F(mid**n)>=target:hi=mid
        else:lo=mid
    ans=F(hi,scale)
    assert ans**n>=x
    return ans

d=DRES
l=[F(0)]+[F(1,r*r)-F(1,(d+1)**2) for r in range(1,d+1)]
cum=[F(0)]
for x in l[1:]:cum.append(cum[-1]+x)

# Exact checks against the pair definition, including run caps and sign flips.
checked_words=0
for dr in (4,d):
    lr=[F(0)]+[F(1,r*r)-F(1,(dr+1)**2) for r in range(1,dr+1)]
    cr=[F(0)]
    for x in lr[1:]:cr.append(cr[-1]+x)
    for length in range(1,10):
        for word in range(1<<length):
            spins=[(word>>i)&1 for i in range(length)]
            ids=[0]
            for i in range(1,length):ids.append(ids[-1]+int(spins[i]!=spins[i-1]))
            direct=sum((lr[j-i] for i in range(length) for j in range(i+1,min(length,i+dr+1)) if abs(ids[i]-ids[j])==1),F(0))
            aa=1;bb=0;seq=F(0)
            for i in range(1,length):
                if spins[i]==spins[i-1]:
                    seq+=cr[min(dr,aa+bb)]-cr[aa];aa=min(dr,aa+1)
                else:
                    seq+=cr[aa];bb=aa;aa=1
            assert seq==direct
            checked_words+=1

count=d*(d+1)
same_next=np.empty(count,dtype=np.int64);flip_next=np.empty(count,dtype=np.int64)
same_args=[];flip_args=[]
def state(a,b):return (a-1)*(d+1)+b
for aa in range(1,d+1):
    for bb in range(d+1):
        i=state(aa,bb)
        same_next[i]=state(min(d,aa+1),bb)
        flip_next[i]=state(1,aa)
        same_args.append(-2*K*(cum[min(d,aa+bb)]-cum[aa]))
        flip_args.append(-2*K*cum[aa])
sl,sh=exp_penalty(same_args);fl,fh=exp_penalty(flip_args)
v=np.ones(count)
burn=12*d
for _ in range(burn):v=up(up(sh*v[same_next])+up(fh*v[flip_next]))
mv=up(up(sh*v[same_next])+up(fh*v[flip_next]))
lambda_hi=float(np.max(up(mv/v)))
assert lambda_hi>1 and np.min(v)>0
LH=F(lambda_hi);V0=F(float(v[state(1,0)]))
trialpath=ROOT/f'{PREFIX}_trial.npy'
np.save(trialpath,v,allow_pickle=False)

# Independent denominator minorant from disjoint tiled words.
M=8192;scale=1<<90
zup=F(sum((scale+r*r-1)//(r*r) for r in range(1,M+1)),scale)+F(1,M)
tile_cost=[]
for j in range(1,TILES+1):
    hj=sum((F(1,r) for r in range(1,j+1)),F(0))
    h2=sum((F(1,r*r) for r in range(1,j+1)),F(0))
    cj=2*(hj+j*(zup-h2))
    tile_cost.append(-2*K*cj)
wl,wh=exp_penalty(tile_cost)
ww=[F(float(x)) for x in wl]
htile=1+sum(ww,F(0))
lambda_lo=dyadic_down(1+sum((w/htile**j for j,w in enumerate(ww,1)),F(0)),100)
log_den_lo=log_box(lambda_lo)[0]

# Pick proposed bootstrap constants in floating point, then certify every
# chosen quantity exactly. No floating-point sign is accepted as proof.
S=2*K*GAMMA**2
assert S>1
FACTOR=2*(GAMMA*(6-4*GAMMA)+F(5,KMIN))/(GAMMA*(1-F(4,NMIN))-F(1,KMIN*NMIN))
candidates=[]
for DD in range(NMIN,2501):
    rrstar=max(3,ceil(GAMMA0*(DD+2)/2))
    eps=4*float(FACTOR)**float(S)*(DD-1)**(1-float(S))/float(S-1)
    for rrnum in range(12,26):
        rr=rrnum/10
        AA=math.floor(rrstar*rr/((rr-1)*float(GAMMA0-GAMMA)))+1
        w=rr+1/AA
        target=(w**-2-eps)/(2*AA*AA)
        if target>0:candidates.append((target,DD,rrnum,AA))
candidates.sort(reverse=True)
best=None
for _,DD,rrnum,_ in candidates[:30]:
    rr=F(rrnum,10)
    rrstar=max(3,ceil(GAMMA0*(DD+2)/2))
    AA=ceil(F(rrstar)*rr/((rr-1)*(GAMMA0-GAMMA)))+1
    # Bound [4 F^s (D-1)^(1-s)/(s-1)] by a rational nth-root certificate.
    target_power=(4/(S-1))**S.denominator * FACTOR**S.numerator/F(DD-1)**(S.numerator-S.denominator)
    eps=root_upper(target_power,S.denominator)+F(1,1<<54)
    w=rr+F(1,AA)
    invariant=(1/w**2-eps)/2
    if invariant<=0:continue
    threshold=invariant/(AA*AA)
    assert F(rrstar)*rr/(AA*(rr-1))<GAMMA0-GAMMA
    assert eps**S.denominator>target_power
    if best is None or threshold>best['threshold']:
        best=dict(D=DD,r=rr,Rstar=rrstar,A0=AA,w=w,epsilon=eps,invariant=invariant,threshold=threshold,bridge_power=target_power)
assert best is not None

# Choose a finite seed size using evidence only; verify the resulting size with
# rational log bounds below. The cutoff is not simulated.
pressure_gap=float(LH-1)-float(log_den_lo)
assert pressure_gap>0
rough=max(2*KMIN,int(float(2*K)/pressure_gap))
proposed=[]
for NN in range(max(2*KMIN,rough//2),max(2*KMIN+2,rough*2),max(2,rough//1000)):
    NN+=NN%2
    mm=math.ceil(float(1-GAMMA0)*NN/2)
    if mm<=d:continue
    cs=math.log((mm+1)/(d+1))+d/(2*(d+1))+mm/(mm+1)-mm/(NN-mm+1)
    lp=math.log(2)-float(2*K)*cs+float(V0-1)+(NN-1-burn)*float(LH-1)-(NN-TILES)*float(log_den_lo)
    proposed.append((lp,NN))
_,N=min(proposed)
m=ceil((1-GAMMA0)*N/2)
assert N%2==0 and N//2>=KMIN and m>d and N>burn+1
cslo=log_box(F(m+1,d+1))[0]+F(d,2*(d+1))+F(m,m+1)-F(m,N-m+1)
log_seed_upper=LN2[1]-2*K*cslo+(V0-1)+(N-1-burn)*(LH-1)-(N-TILES)*log_den_lo
log_required_lower=log_box(best['threshold'])[0]
margin=log_required_lower-log_seed_upper
success=margin>0
result=dict(beta=str(K),residual_range=d,states=count,burn=burn,N=N,minority=m,gamma=str(GAMMA),gamma0=str(GAMMA0),k_min=KMIN,n_min=NMIN,bridge_factor=str(FACTOR),bridge_exponent=str(S),bootstrap={k:str(x) for k,x in best.items() if k!='bridge_power'},lambda_upper=str(LH),initial_vector_upper=str(V0),tile_count=TILES,tile_weights_lower=[str(x) for x in ww],lambda_denominator_lower=str(lambda_lo),long_cost_lower=str(cslo),log_seed_upper=str(log_seed_upper),log_required_lower=str(log_required_lower),log_margin=str(margin),log_margin_display=float(margin),success=success,word_identity_checks=checked_words,trial_file=trialpath.name,trial_sha256=hashlib.sha256(trialpath.read_bytes()).hexdigest(),program_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),arithmetic='Positive exponentials enclosed by Taylor with explicit remainder and outward elementary binary64 operations; all final powers, logarithm series bounds, and sign comparisons are exact Fractions. Rational log enclosures and denominator eigenvalue are rounded outward to dyadics only to keep records compact.')
dest=ROOT/f'{PREFIX}_certificate.json'
dest.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8',newline='\n')
print(json.dumps(dict(success=success,N=N,m=m,lambda_upper=float(LH),lambda_denominator_lower=float(lambda_lo),seed_log_upper=float(log_seed_upper),required_log_lower=float(log_required_lower),margin=float(margin),D=best['D'],A0=best['A0'],ratio=str(best['r']))),flush=True)
