"""Implementation A, lower side: proves beta_c > 631/1000 (appendix, lower certificate).

Builds the two-exponential reference interaction (two-node Gauss minorant), the
finite polynomial tensor transfer matrix at the fields H and H + 1/20000, picks
positive trial vectors by floating power iteration (BLAS used ONLY here), then
checks both Collatz inequalities with outward-rounded elementary binary64
operations and decides acceptance with exact Fractions:
    U1 / (L0 (1 - delta)) < sum_{k<=24} (u/20000)^k / k!   and   1 - 2 beta u^2 > 0.
Usage: python3 lower_two_tail_certificate.py 16 20 10 0.631 0.890164 1/20000
Writes lower_two_R16_p20_q10_b631_1000_s20000_certificate.json and two trial
vectors *_field0.npy, *_field1.npy (121 MB each) next to this file.
Requires numpy.
"""
import sys

import os
os.environ['OPENBLAS_NUM_THREADS']='4'
os.environ['OMP_NUM_THREADS']='4'
os.environ['MKL_NUM_THREADS']='4'
import math, json, time, hashlib
from pathlib import Path
from fractions import Fraction as F
import numpy as np

# Two-exponential reference derived from a proved two-node Gauss minorant.
# Trial selection uses BLAS. Every final matrix operation is outward elementary
# arithmetic. See the bracket appendix for the minorant, cone and tensor proof.
ROOT=Path(__file__).resolve().parent
R=int(sys.argv[1]) if len(sys.argv)>1 else 16
P=int(sys.argv[2]) if len(sys.argv)>2 else 20
QDEG=int(sys.argv[3]) if len(sys.argv)>3 else 10
BETA=F(sys.argv[4]) if len(sys.argv)>4 else F(63,100)
U=F(sys.argv[5]) if len(sys.argv)>5 else F(89087,100000)
STEP=F(sys.argv[6]) if len(sys.argv)>6 else F(1,20000)
assert R>=2 and 2*BETA*U*U<1
assert sys.float_info.mant_dig==53 and sys.float_info.radix==2
assert np.finfo(np.float64).nmant==52 and np.finfo(np.float64).maxexp==1024
assert F(2)*F(500000000000001,10**15)**17/math.factorial(17)<F(1,1<<60)
PREFIX=f'lower_two_R{R}_p{P}_q{QDEG}_b{BETA.numerator}_{BETA.denominator}_s{STEP.denominator}'
start=time.monotonic()

def floor_bits(x,bits=100):
    return F((x.numerator<<bits)//x.denominator,1<<bits)

def exp_rational(x,n=80):
    assert 0<=x<=5
    term=F(1);total=term
    for k in range(1,n+1):
        term*=x/k;total+=term
    tail=term*x/(n+1)/(1-x/F(n+2))
    return total,total+tail

# sqrt(3) is enclosed by an exact integer square-root test, not libm.
root_scale=1<<120
root_lo=F(math.isqrt(3*root_scale*root_scale),root_scale)
root_hi=root_lo+F(1,root_scale)
assert root_lo**2<3<root_hi**2
nodes=[(3-root_hi,3-root_lo),(3+root_lo,3+root_hi)]
weights_lower=[(1+1/root_hi)/2,(1-1/root_lo)/2]
TAU=F(5*R,2)
tails=[]
for (xl,xh),wl,degree in zip(nodes,weights_lower,(P,QDEG)):
    _,eq_upper=exp_rational(xh/TAU)
    q=floor_bits(1/eq_upper)
    ex_lower,_=exp_rational(xl)
    a=floor_bits(wl*ex_lower*q**(R+1)/(TAU*TAU))
    b=BETA*a/(1-q);A=4*b/(1-q)
    delta=A**(degree+1)/math.factorial(degree+1)/(1-A/F(degree+2))
    assert 0<q<1 and a>0 and 0<delta<1 and A<degree+2
    tails.append(dict(q=q,a=a,b=b,A=A,degree=degree,delta=delta))
DELTA=sum((t['delta'] for t in tails),F(0))
assert DELTA<1
HR=sum((F(1,r*r) for r in range(1,R+1)),F(0))
M=8192;ZSCALE=1<<90
zup=F(sum((ZSCALE+r*r-1)//(r*r) for r in range(1,M+1)),ZSCALE)+F(1,M)
missing=zup-HR-sum((t['a']/(1-t['q']) for t in tails),F(0))
assert missing>0
H=2*BETA*U*missing
BSUM=sum((t['b'] for t in tails),F(0))

# The conjugation identity is tested separately for each tail on every cyclic
# spin word of lengths 1..7. Summing the two exact identities checks the tensor.
cyclic_words=0
for length in range(1,8):
    for word in range(1<<length):
        spin=[1 if (word>>i)&1 else -1 for i in range(length)]
        for tail in tails:
            q=tail['q'];b=tail['b']
            yy=[]
            for i in range(length):
                xx=(1-q)/(1-q**length)*sum((q**j*spin[(i-R-1-j)%length] for j in range(length)),F(0))
                yy.append((1+xx)/2)
            for i in range(length):
                e=spin[i];d=(1+spin[(i-R)%length])//2
                assert yy[(i+1)%length]==q*yy[i]+(1-q)*d
                physical=b*e*(2*yy[i]-1)
                transformed=-b*e-2*b*d+(4*b if e==1 else 0)*yy[i]
                assert transformed-physical==2*b*(yy[i]-yy[(i+1)%length])/(1-q)
        cyclic_words+=1
assert cyclic_words==254

def down(x): return np.nextafter(x,-np.inf)
def up(x): return np.nextafter(x,np.inf)
def interval(x):
    v=float(x)
    assert math.isfinite(v)
    return float(np.nextafter(v,-np.inf)),float(np.nextafter(v,np.inf))

def exp_pos(lo,hi):
    zl=down(lo/16.0);zh=up(hi/16.0)
    assert np.min(zl)>=0 and np.max(zh)<=0.500000000000001
    cl,ch=interval(F(1,math.factorial(16)))
    vl=np.zeros_like(zl)+cl;vh=np.zeros_like(zh)+ch
    for k in range(15,-1,-1):
        cl,ch=interval(F(1,math.factorial(k)))
        vl=down(down(vl*zl)+cl);vh=up(up(vh*zh)+ch)
    vh=up(vh+2.0**-60)
    for _ in range(4):
        vl=down(vl*vl);vh=up(vh*vh)
    return vl,vh

E4LO,E4HI=exp_pos(np.float64(4),np.float64(4))
def exp_box(lo,hi):
    assert np.min(lo)>-4 and np.max(hi)<4
    el,eh=exp_pos(down(lo+4.0),up(hi+4.0))
    return down(el/E4HI),up(eh/E4LO)

def multiply(a,b):
    size=len(a)
    return [[sum((a[i][k]*b[k][j] for k in range(size)),F(0)) for j in range(size)] for i in range(size)]

CFLOAT=[];CBOUND=[];CEXACT=[]
for tail in tails:
    q=tail['q'];A=tail['A'];b=tail['b'];degree=tail['degree'];size=degree+1
    E=[[F(math.comb(i,j))*(1-q)**(i-j) if j<=i else F(0) for j in range(size)] for i in range(size)]
    S0=[[q**i if i==j else F(0) for j in range(size)] for i in range(size)]
    S1=[[q**i*(A*(1-q))**(j-i)/math.factorial(j-i) if j>=i else F(0) for j in range(size)] for i in range(size)]
    exact={(0,-1):S0,(1,-1):S1,(0,1):multiply(E,S0),(1,1):multiply(E,S1)}
    for (d,e),matrix in exact.items():
        shift=(1-q)*d;slope=4*b if e==1 else F(0)
        for i in range(size):
            for j in range(size):
                direct=F(math.factorial(i),math.factorial(j))*A**(j-i)*sum((F(math.comb(j,k))*q**k*shift**(j-k)*slope**(i-k)/math.factorial(i-k) for k in range(min(i,j)+1)),F(0))
                assert matrix[i][j]==direct
    CEXACT.append(exact)
    CFLOAT.append({key:np.array([[float(x) for x in row] for row in val]) for key,val in exact.items()})
    CBOUND.append({key:(np.array([[max(0.0,interval(x)[0]) if x else 0.0 for x in row] for row in val]),np.array([[interval(x)[1] if x else 0.0 for x in row] for row in val])) for key,val in exact.items()})

N=1<<R;HALF=N//2;SHAPE=(P+1,QDEG+1);CHUNK=512
states=np.arange(N,dtype=np.uint64)
bitsumlo=np.zeros(N);bitsumhi=np.zeros(N)
for r in range(1,R+1):
    cl,ch=interval(2*BETA/F(r*r));bit=((states>>(r-1))&1).astype(np.float64)
    bitsumlo=down(bitsumlo+cl*bit);bitsumhi=up(bitsumhi+ch*bit)
oldbit=((states>>(R-1))&1).astype(np.float64)

def scalar_weights(field):
    hl,hh=interval(field);bl,bh=interval(BSUM);tl,th=interval(2*BETA*HR)
    epl=down(down(down(bitsumlo-th)+hl)-bh)
    eph=up(up(up(bitsumhi-tl)+hh)-bl)
    eml=down(down(-bitsumhi-hh)+bl)
    emh=up(up(-bitsumlo-hl)+bh)
    epl=down(epl-up(2*bh*oldbit));eph=up(eph-down(2*bl*oldbit))
    eml=down(eml-up(2*bh*oldbit));emh=up(emh-down(2*bl*oldbit))
    pl,ph=exp_box(epl,eph);ml,mh=exp_box(eml,emh)
    return pl,ph,ml,mh

def trial_tensor(v,key):
    rows=v.shape[0]
    first=(v.transpose(0,2,1).reshape(-1,P+1)@CFLOAT[0][key].T).reshape(rows,QDEG+1,P+1).transpose(0,2,1)
    return (first.reshape(-1,QDEG+1)@CFLOAT[1][key].T).reshape(rows,*SHAPE)

def trial_apply(v,w):
    pl,ph,ml,mh=w;wp=(pl+ph)*0.5;wm=(ml+mh)*0.5
    out=np.empty_like(v)
    for d in (0,1):
        for first in range(0,HALF,CHUNK):
            last=min(first+CHUNK,HALF);sl=slice(d*HALF+first,d*HALF+last)
            plus=trial_tensor(v[2*first+1:2*last:2],(d,1))
            minus=trial_tensor(v[2*first:2*last:2],(d,-1))
            out[sl]=wp[sl,None,None]*plus+wm[sl,None,None]*minus
    return out

def checked_tensor(v,key):
    # Act first on the second polynomial coordinate, then on the first.
    cl,ch=CBOUND[1][key];exact=CEXACT[1][key]
    ll=np.zeros_like(v);hh=np.zeros_like(v)
    for i in range(QDEG+1):
        for j in range(QDEG+1):
            if exact[i][j]:
                ll[:,:,i]=down(ll[:,:,i]+down(v[:,:,j]*cl[i,j]))
                hh[:,:,i]=up(hh[:,:,i]+up(v[:,:,j]*ch[i,j]))
    cl,ch=CBOUND[0][key];exact=CEXACT[0][key]
    outl=np.zeros_like(v);outh=np.zeros_like(v)
    for i in range(P+1):
        for j in range(P+1):
            if exact[i][j]:
                outl[:,i,:]=down(outl[:,i,:]+down(ll[:,j,:]*cl[i,j]))
                outh[:,i,:]=up(outh[:,i,:]+up(hh[:,j,:]*ch[i,j]))
    return outl,outh

def checked_ratios(v,w):
    pl,ph,ml,mh=w;low=math.inf;high=0.0
    for d in (0,1):
        for first in range(0,HALF,CHUNK):
            last=min(first+CHUNK,HALF);sl=slice(d*HALF+first,d*HALF+last)
            lp,hp=checked_tensor(v[2*first+1:2*last:2],(d,1))
            lm,hm=checked_tensor(v[2*first:2*last:2],(d,-1))
            lo=down(down(pl[sl,None,None]*lp)+down(ml[sl,None,None]*lm))
            hi=up(up(ph[sl,None,None]*hp)+up(mh[sl,None,None]*hm))
            low=min(low,float(np.min(down(lo/v[sl]))))
            high=max(high,float(np.max(up(hi/v[sl]))))
    return low,high

print(json.dumps(dict(label='Starting two-tail outward certificate',R=R,degrees=[P,QDEG],beta=str(BETA),u=str(U),A=[float(t['A']) for t in tails],delta=float(DELTA),missing=float(missing),field=float(H))),flush=True)
v=None;records=[]
for index,field in enumerate((H,H+STEP)):
    w=scalar_weights(field)
    if v is None: v=np.ones((N,*SHAPE))
    for iteration in range(1,4001):
        out=trial_apply(v,w);low=math.inf;high=0.0
        for first in range(0,N,CHUNK):
            ratios=out[first:first+CHUNK]/v[first:first+CHUNK]
            low=min(low,float(np.min(ratios)));high=max(high,float(np.max(ratios)))
        out/=float(np.max(out));v=out
        del out,ratios
        if iteration%100==0:
            print(json.dumps(dict(field=index,iteration=iteration,width=high-low)),flush=True)
        if high-low<2e-12: break
    assert np.all(np.isfinite(v)) and np.min(v)>0
    trialpath=ROOT/f'{PREFIX}_field{index}.npy';np.save(trialpath,v,allow_pickle=False)
    low,high=checked_ratios(v,w)
    assert 0<low<=high and math.isfinite(high)
    records.append(dict(field=str(field),lambda_low=low,lambda_high=high,lambda_low_exact=str(F(low)),lambda_high_exact=str(F(high)),iterations=iteration,trial_file=trialpath.name,trial_sha256=hashlib.sha256(trialpath.read_bytes()).hexdigest()))
    print(json.dumps(dict(field=index,checked_lambda=[low,high])),flush=True)

ratio=F(records[1]['lambda_high'])/F(records[0]['lambda_low'])/(1-DELTA)
term=F(1);threshold=term
for k in range(1,25):
    term*=STEP*U/k;threshold+=term
result=dict(theorem='GHS/ACCN plus two-node Hermite-Gauss minorant, rectangular polynomial cone and tensor Collatz; bracket appendix',R=R,degrees=[P,QDEG],beta=str(BETA),u=str(U),tau=str(TAU),tails=[{key:str(value) for key,value in t.items()} for t in tails],delta=str(DELTA),missing_upper=str(missing),field=str(H),step=str(STEP),records=records,ratio_upper=str(ratio),exp_threshold_lower=str(threshold),ratio_margin=float(threshold-ratio),secant_upper_display=math.log(float(ratio))/float(STEP),jump_gap=str(1-2*BETA*U*U),success=bool(ratio<threshold),cyclic_words_checked=cyclic_words,program_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(ROOT/f'{PREFIX}_certificate.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8',newline='\n')
print(json.dumps({key:result[key] for key in ('success','ratio_margin','secant_upper_display','jump_gap')}),flush=True)
