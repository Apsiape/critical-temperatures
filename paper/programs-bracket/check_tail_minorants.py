"""Checker for the lower record: all-distance minorant and exact acceptance re-derivation.

Reads every lower*_certificate.json next to this file. For each record it
(i) certifies K0(r) <= 1/r^2 at EVERY distance r > R: exact checks from R+1 to
the largest individual ratio peak, beyond which every geometric term is
nonincreasing; (ii) independently rebuilds the zeta(2) upper bound, missing
mass, field, truncation constant delta, spectral ratio, Taylor threshold and
jump gap from the record's rational constants and re-derives its success flag.
It does not repeat the matrix action. Writes TAIL-CHECK.json.
Usage: python3 check_tail_minorants.py   (standard library only)
"""
import sys

from pathlib import Path
from fractions import Fraction as F
import json,math,hashlib

ROOT=Path(__file__).resolve().parent
M=8192;scale=1<<90
zup=F(sum((scale+r*r-1)//(r*r) for r in range(1,M+1)),scale)+F(1,M)

def exp_lower(x):
    term=F(1);total=term
    for k in range(1,25):term*=x/k;total+=term
    return total

checks=[]
for path in sorted(ROOT.glob('lower*_certificate.json')):
    record=json.loads(path.read_text(encoding='utf-8'))
    R=record['R'];beta=F(record['beta']);u=F(record['u']);step=F(record['step'])
    assert beta>0 and 0<u<1 and step>0
    if 'tails' in record:
        tails=[(F(t['a']),F(t['q']),int(t['degree'])) for t in record['tails']]
    else:
        tails=[(F(record['a']),F(record['q']),record['P'])]
    peaks=[];delta=F(0)
    for a,q,degree in tails:
        assert a>0 and 0<q<1 and degree>=0
        peak=R+1
        while q*F((peak+1)**2,peak**2)>1:peak+=1
        assert q*F((peak+1)**2,peak**2)<=1
        peaks.append(peak)
        A=4*beta*a/(1-q)**2
        assert A<degree+2
        delta+=A**(degree+1)/math.factorial(degree+1)/(1-A/F(degree+2))
    last=max(peaks);maximum=F(0);where=None
    for r in range(R+1,last+1):
        value=r*r*sum((a*q**(r-R-1) for a,q,_ in tails),F(0))
        assert value<=1,'Pointwise minorant failed: '+path.name+' r='+str(r)
        if value>maximum:maximum=value;where=r
    # Every individual term is nonincreasing after its own peak; therefore the
    # preceding finite checks prove the minorant at ALL larger distances too.
    assert delta==F(record['delta']) and 0<delta<1
    core=sum((F(1,r*r) for r in range(1,R+1)),F(0))
    missing=zup-core-sum((a/(1-q) for a,q,_ in tails),F(0))
    assert missing==F(record['missing_upper'])>0
    assert F(record['field'])==2*beta*u*missing
    ratio=F(record['records'][1]['lambda_high_exact'])/(F(record['records'][0]['lambda_low_exact'])*(1-delta))
    assert ratio==F(record['ratio_upper'])
    assert exp_lower(step*u)==F(record['exp_threshold_lower'])
    assert F(record['jump_gap'])==1-2*beta*u*u>0
    assert bool(record['success'])==(ratio<exp_lower(step*u))
    gap=1-maximum
    gap_lower=F((gap.numerator<<256)//gap.denominator,1<<256)
    checks.append(dict(certificate=path.name,certificate_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),R=R,tail_count=len(tails),individual_peaks=peaks,last_checked=last,maximum_at=where,pointwise_gap_lower=str(gap_lower),all_distances_certified=True,parameters_and_acceptance_rederived=True,success=record['success']))

assert checks
result=dict(theorem='Finite individual ratio peaks certify every distance; bracket appendix',program_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),checks=checks,success=True)
(ROOT/'TAIL-CHECK.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8',newline='\n')
print(json.dumps(dict(success=True,records_checked=len(checks),all_distance_minorants=True,acceptance_parameters_rederived=True,maximum_peak=max(r['last_checked'] for r in checks))),flush=True)
