"""Exact finite checks supporting the seed inequalities of the upper certificate.

Standard library only, integer and Fraction arithmetic, no tolerance:
(a) colour factor U4: every component-size partition of n<=32 sites whose
    largest part is below 0.91 n gives probability >= 1/2 that the minority
    count reaches ceil(0.09 n / 2);
(b) minority cost U5: on all words of n<=12 sites, residual ranges 1..4, the
    unlike-pair smooth energy is at least the end-segment value of its
    minority size, and that value increases with the size;
(c) tiled denominator: the parse of ending-plus words into '+' and '-^j +'
    tiles is unique and exhaustive (runs <= 4, n<=14), and each word's cost is
    at most the sum of isolated-run costs. Writes seed_combinatorics_check.json.
These finite checks support, and do not replace, the general proofs.
Usage: python3 check_seed_combinatorics.py
"""
import sys

from pathlib import Path
from fractions import Fraction as F
from math import lcm
import hashlib,json

ROOT=Path(__file__).resolve().parent
GAMMA=F(91,100)

def partitions(n, maximum=None):
    if n==0:
        yield ()
        return
    if maximum is None:maximum=n
    for first in range(min(n,maximum),0,-1):
        for tail in partitions(n-first,first):
            yield (first,)+tail

colorings=0
for n in range(1,33):
    cutoff=(9*n+199)//200
    for parts in partitions(n):
        if 100*parts[0]>=91*n:continue
        counts=[1]+[0]*n
        for mass in parts:
            fresh=counts.copy()
            for i in range(mass,n+1):fresh[i]+=counts[i-mass]
            counts=fresh
        assert sum(counts)==1<<len(parts)
        middle=sum(counts[cutoff:n-cutoff+1])
        assert 2*middle>=1<<len(parts)
        colorings+=1

minority_cases=0
for d in range(1,5):
    for n in range(2,13):
        scale=lcm(*((max(r,d+1))**2 for r in range(1,n)))
        smooth=[0]+[scale//max(r,d+1)**2 for r in range(1,n)]
        costs=[]
        for j in range(n//2+1):
            costs.append(sum(smooth[y-x] for x in range(j) for y in range(j,n)))
        assert all(a<=b for a,b in zip(costs,costs[1:]))
        for word in range(1<<n):
            spins=[(word>>i)&1 for i in range(n)]
            minority=min(sum(spins),n-sum(spins))
            actual=sum(smooth[y-x] for x in range(n) for y in range(x+1,n) if spins[x]!=spins[y])
            assert actual>=costs[minority]
            minority_cases+=1

def tiled_words(n,max_run):
    if n==0:
        yield (),()
        return
    for prefix,runs in tiled_words(n-1,max_run):
        yield prefix+(1,),runs
    for j in range(1,min(max_run,n-1)+1):
        for prefix,runs in tiled_words(n-j-1,max_run):
            yield prefix+(0,)*j+(1,),runs+(j,)

tiles=0
for n in range(1,15):
    seen=set()
    for word,runs in tiled_words(n,4):
        assert len(word)==n and word[-1]==1 and word not in seen
        seen.add(word)
        for d in (1,4,8):
            coeff=[F(0)]+[F(1,r*r) for r in range(1,d+1)]
            actual=sum((coeff[y-x] for x in range(n) for y in range(x+1,min(n,x+d+1)) if word[x]!=word[y]),F(0))
            isolated=sum((2*sum((min(j,r)*coeff[r] for r in range(1,d+1)),F(0)) for j in runs),F(0))
            assert actual<=isolated
            tiles+=1
        # Each ending-plus word with all minus runs <=4 has this unique
        # parse; the above generation supplies it without multiplicity.
    expected=0
    for bits in range(1<<n):
        word=tuple((bits>>i)&1 for i in range(n))
        if word[-1]!=1:continue
        largest=run=0
        for spin in word:
            run=run+1 if spin==0 else 0
            largest=max(largest,run)
        if largest<=4:
            expected+=1
            assert word in seen
    assert len(seen)==expected

result=dict(success=True,component_partitions=colorings,minority_words=minority_cases,tile_cost_cases=tiles,component_n_max=32,minority_n_max=12,tile_n_max=14,program_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),scope='Exact finite checks supporting U4, U5 and unique tiled-word denominator of the bracket appendix; general proofs remain the mathematical justification.')
(ROOT/'seed_combinatorics_check.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8',newline='\n')
print(json.dumps(result),flush=True)
