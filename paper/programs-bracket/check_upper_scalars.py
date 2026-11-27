"""Checker for the upper record: exact scalar, bootstrap, tile-weight and log re-derivation.

Reads every successful upper*_certificate.json next to this file and re-derives
in exact rational arithmetic: the bridge factor F and exponent s = 2 beta gamma^2,
the rational-power test for eps (U1), the density-loss constant and total loss,
the invariant threshold (U3), the minority cutoff, the tiled denominator bound
(each stored tile weight certified <= exp(-2 beta c_j) by a separate 100-term
atanh logarithm), the minority cost C_s and the final log inequality (U7).
It does not repeat the transfer-matrix Collatz bound. Writes UPPER-CHECK.json.
Usage: python3 check_upper_scalars.py   (standard library only)
"""
import sys

from pathlib import Path
from fractions import Fraction as F
import hashlib,json

ROOT=Path(__file__).resolve().parent

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def ceil(x):return -((-x.numerator)//x.denominator)
def log_unit(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    power=z;total=F(0)
    for j in range(100):
        total+=power/(2*j+1)
        power*=z*z
    return 2*total,2*total+2*power/(201*(1-z*z))
L2,U2=log_unit(F(2))
def log_bounds(x):
    assert x>0
    exponent=0
    while x<1:x*=2;exponent-=1
    while x>2:x/=2;exponent+=1
    lo,hi=log_unit(x)
    if exponent>=0:return lo+exponent*L2,hi+exponent*U2
    return lo+exponent*U2,hi+exponent*L2

rows=[]
for path in sorted(ROOT.glob('upper*_certificate.json')):
    r=json.loads(path.read_text(encoding='utf-8'))
    if not r['success']:continue
    beta=F(r['beta']);g=F(r['gamma']);g0=F(r['gamma0'])
    assert F(3,4)<g<g0<1 and 2*g0*g0+g0>=2
    kmin=r['k_min'];nmin=r['n_min'];d=r['residual_range']
    n=r['N'];m=r['minority'];burn=r['burn']
    assert n%2==0 and n//2>=kmin and m==ceil((1-g0)*n/2)>d
    assert n>burn+1 and r['states']==d*(d+1)
    exponent=2*beta*g*g
    assert exponent==F(r['bridge_exponent'])>1
    factor=2*(g*(6-4*g)+F(5,kmin))/(g*(1-F(4,nmin))-F(1,kmin*nmin))
    assert factor==F(r['bridge_factor'])
    b={key:F(value) for key,value in r['bootstrap'].items()}
    dd=b['D'];rr=b['r'];aa=b['A0'];loss=b['Rstar'];eps=b['epsilon']
    assert dd.denominator==aa.denominator==loss.denominator==1
    assert dd>=nmin and rr>1 and aa>0
    target=(4/(exponent-1))**exponent.denominator*factor**exponent.numerator/(dd-1)**(exponent.numerator-exponent.denominator)
    assert eps**exponent.denominator>target
    assert loss>=3 and loss>=ceil(g0*(dd+2)/2)
    assert b['w']==rr+1/aa
    invariant=(1/b['w']**2-eps)/2
    assert invariant==b['invariant']>0
    threshold=invariant/aa**2
    assert threshold==b['threshold']>0
    assert loss*rr/(aa*(rr-1))<g0-g

    scale=1<<90;cutoff=8192
    zeta_upper=F(sum((scale+i*i-1)//(i*i) for i in range(1,cutoff+1)),scale)+F(1,cutoff)
    weights=[F(value) for value in r['tile_weights_lower']]
    assert len(weights)==r['tile_count']==16
    for j,w in enumerate(weights,1):
        assert 0<w<1
        harmonic=sum((F(1,i) for i in range(1,j+1)),F(0))
        square=sum((F(1,i*i) for i in range(1,j+1)),F(0))
        isolated_cost=2*(harmonic+j*(zeta_upper-square))
        # A lower logarithm bound suffices to prove w<=exp(-2 beta cost).
        assert log_bounds(1/w)[0]>=2*beta*isolated_cost
    h=1+sum(weights,F(0))
    lam_minus=F(r['lambda_denominator_lower'])
    assert 1<lam_minus<=1+sum((w/h**j for j,w in enumerate(weights,1)),F(0))
    lam_plus=F(r['lambda_upper']);v0=F(r['initial_vector_upper'])
    assert lam_plus>1 and v0>=1
    cost_lower=log_bounds(F(m+1,d+1))[0]+F(d,2*(d+1))+F(m,m+1)-F(m,n-m+1)
    assert F(r['long_cost_lower'])<=cost_lower
    seed_upper=U2-2*beta*cost_lower+v0-1+(n-1-burn)*(lam_plus-1)-(n-16)*log_bounds(lam_minus)[0]
    required_lower=log_bounds(threshold)[0]
    assert F(r['log_seed_upper'])>=seed_upper
    assert F(r['log_required_lower'])<=required_lower
    assert F(r['log_margin'])==F(r['log_required_lower'])-F(r['log_seed_upper'])>0
    rows.append(dict(certificate=path.name,certificate_sha256=sha(path),beta=str(beta),scalar_acceptance_rederived=True,tile_weights_certified_by_exact_logs=True))

assert len(rows)>=1
result=dict(success=True,checks=rows,program_sha256=sha(Path(__file__)),scope='Independent exact scalar/bootstrap/tile-weight/log check. Matrix Collatz enclosures are supplied by each outward engine and checked separately by source/trial provenance; no claim to rerun those matrix actions here.')
(ROOT/'UPPER-CHECK.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8',newline='\n')
print(json.dumps(dict(success=True,upper_records=len(rows),exact_log_terms=100,bootstrap_and_tile_weights=True)),flush=True)
