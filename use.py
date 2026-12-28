# evaluates the series: use.kappa(n,J1,J2,J3,p) per site, and the entropy, energy, susceptibility per spin
import numpy as np
from math import factorial
def load(f): return [tuple(map(float,l.split())) for l in open(f)]
S2=load('series2.txt'); S3=load('series3.txt')
def kappa(n,J1,J2,J3,p,col=5):
    assert J3==0 or n<=5,'with J3 the series is known up to order 5'
    T=S2 if J3==0 else S3
    return sum(r[col]*J1**r[1]*J2**r[2]*J3**r[3]*p**r[4] for r in T if r[0]==n)
def energy(T,J1,J2,J3,p,N=7): # per spin, for sum J S.S , T in units of J
    b=1/T; return sum((-b)**n*(-n/b)*kappa(n,J1,J2,J3,p)/factorial(n) for n in range(2,N+1))/p
def entropy(T,J1,J2,J3,p,N=7): return np.log(2)-sum((n-1)*(-1/T)**n*kappa(n,J1,J2,J3,p)/factorial(n) for n in range(2,N+1))/p
def chi(T,J1,J2,J3,p,N=7): return 1+sum((-1/T)**n*kappa(n,J1,J2,J3,p,6)/factorial(n) for n in range(1,N+1))/p
