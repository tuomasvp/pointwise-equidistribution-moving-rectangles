"""Finite implementation checks for the moving-window argument. Run without -O."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from math import ceil
if not __debug__: raise RuntimeError('Assertions required')
rows=0
for K,J in product(range(1,36), repeat=2):
    for start in [-2*(K+J),-J,1-J,0,K,K+J]:
        for sign in (-1,1):
            js=range(start,start+J)
            c=Counter(k+sign*j for j in js for k in range(1,K+1))
            assert sum(c.values())==K*J
            assert max(c.values())==min(K,J)
            a,b=min(c),max(c)
            assert sum(abs(c[i]-c[i-1]) for i in range(a,b+2))==2*min(K,J)
            assert (K+J)*max(c.values())<=2*K*J
            if J<=K: assert max(map(abs,js))<=4*K
            else: assert max(map(abs,js))<=4*J
            rows+=1
print('Moving intervals and both time orientations:',rows)
checks=0
for tau,k,j in product([Q(1,70), Q(3,8), Q(18,19)],range(1,81),range(-70,71)):
    # exact logarithms of diagonal entries
    T=lambda j: (-tau*j,tau*j,Q(0))
    B=(-tau*k/3,-tau*k/3,2*tau*k/3)
    A=tuple(b-t for b,t in zip(B,T(k)))
    assert A[0]==A[2] and sum(A)==0
    z=tuple(b+t for b,t in zip(B,T(j)))
    assert z==tuple(a+t for a,t in zip(A,T(k+j)))
    assert z[2]-z[0]==tau*(k+j) and z[2]-z[1]==tau*(k-j)
    checks+=1
print('Exact shear recentering and grid identities:',checks)
cases=0
for length in range(1,45):
    # At index k the conditional mean given k-b is zero. Its
    # last sigma field is k-b+length. Both index orientations work.
    for K in range(length+1, 200):
        step=length+1
        for r in range(1,step+1):
            indices=range(r,K+1,step)
            assert len(indices)*step<=2*K
            assert all(i+length<=nxt for i,nxt in zip(indices, indices[1:]))
            cases+=1
print('Martingale residue scheduling checks:',cases)
print('Finite checks only. No verification of almost-sure limits or measure rigidity.')
