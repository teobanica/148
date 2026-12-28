# entropy and susceptibility of the diluted crystal, as series in p, with exact functions of T as coefficients
# usage: python3 clusters.py order ratio ; energies in units of |J1|, ferromagnetic, J2/J1=ratio ; output in clusters.txt, with 3 lines for each order: ln Z, energy, susceptibility
import numpy as np, sys, time
from functools import lru_cache
N=int(sys.argv[1]); rat=float(sys.argv[2]); sgn=-1
T=np.r_[np.arange(.05,1,.05),np.arange(1,3.01,.1),4,5,6,8]; be=1/T
def nbr(x):
    i,j,l,s=x; g=-1 if s==0 else 1; o=[(i+a,j+b,l,s) for a,b in ((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))]
    return o+[(i+g*a,j+g*b,l+k,1-s) for k in (0,g) for a,b in ((0,0),(1,0),(0,1))]
def bond(x,y): return 1 if x[3]==y[3] else 2
NB={}
def nb(x):
    if x not in NB: NB[x]=nbr(x)
    return NB[x]
assert all(x in nb(y) for x in [(0,0,0,0),(0,0,0,1)] for y in nb(x)) and all(len(set(nb(x)))==12 for x in [(0,0,0,0),(0,0,0,1)])
Sz={n:np.array([bin(k).count('1')-n/2 for k in range(2**n)]) for n in range(1,9)}
def lnZ(n,A):
    s=2**n; H=np.zeros((s,s)); K=np.arange(s)
    for i in range(n):
        for j in range(i):
            if A[i][j]:
                J=sgn*(1 if A[i][j]==1 else rat); b=((K>>i)^(K>>j))&1; H[K,K]+=J*(.25-.5*b); f=K[b==1]; H[f^(1<<i)^(1<<j),f]+=J/2
    E=[];M=[]
    for m in np.unique(Sz[n]):
        q=np.where(Sz[n]==m)[0]; w=np.linalg.eigvalsh(H[np.ix_(q,q)]); E.append(w);M.append(np.full(len(q),4*m*m))
    E=np.concatenate(E);M=np.concatenate(M); w=np.exp(-np.outer(be,E-E.min())); Z=w.sum(1)
    return np.array([np.log(Z)-be*E.min(),(w@E)/Z,(w@M)/Z]) # ln Z, energy, <(2Sz)^2>
def canon(n,A): # invariant of a small graph with 2 types of bonds
    h=[1]*n
    for _ in range(3): h=[hash((h[i],tuple(sorted((A[i][j],h[j]) for j in range(n) if A[i][j])))) for i in range(n)]
    o=sorted(range(n),key=lambda i:h[i]); return (n,tuple(A[o[i]][o[j]] for i in range(n) for j in range(i))),o
cache={}
def W(n,A):
    k,o=canon(n,A)
    if k in cache: return cache[k]
    r=lnZ(n,A)
    for S in range(1,2**n-1):
        v=[i for i in range(n) if S>>i&1]; seen={v[0]};st=[v[0]]
        while st:
            x=st.pop()
            for y in v:
                if A[x][y] and y not in seen: seen.add(y);st.append(y)
        if len(seen)==len(v): r=r-W(len(v),[[A[i][j] for j in v] for i in v])
    cache[k]=r; return r
R=np.zeros((N+1,3,len(T))); cnt=[0]*(N+1)
def rec(cl,un,seen):
    while un:
        x=un.pop(); c=cl+[x]; n=len(c); A=[[0]*n for _ in range(n)]
        for i in range(n):
            for j in range(i):
                if c[j] in nb(c[i]): A[i][j]=A[j][i]=bond(c[i],c[j])
        cnt[n]+=1; R[n]+=W(n,A)/n
        if n<N:
            new=[y for y in nb(x) if y not in seen]; rec(c,un+new,seen|set(new))
t0=time.time(); r=(0,0,0,0); rec([],[r],{r}); print('clusters containing an atom',cnt[1:],'graphs',len(cache),round(time.time()-t0),'s')
np.savetxt('clusters.txt',R.reshape(3*(N+1),-1),fmt='%.12g')
def S(p,n): X=sum(p**k*R[k] for k in range(1,n+1))/p; return X[0]+be*X[1], X[2]
if __name__=='__main__':
    for p in (.252,):
        for n in range(3,N+1): s,c=S(p,n); print(n,'S/ln2',[round(s[np.argmin(abs(T-x))]/np.log(2),4) for x in (.1,.2,.3,.5,.7,1,2)],'chi',[round(c[np.argmin(abs(T-x))],3) for x in (.2,.3,.5,.7,1,2)])
