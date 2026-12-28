# test of the comparison between the quantum spins and the Potts model with 4 states, in a field, on small random graphs
import numpy as np, itertools
rng=np.random.default_rng(3); X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1])
def op(a,i,n): return np.kron(np.kron(np.eye(2**i),a),np.eye(2**(n-1-i)))
def quantum(n,E,J,b): # J S.S with J<0, T=1, energy -b sum sigma^z
    H=sum(-w/4*sum(op(a,i,n)@op(a,j,n) for a in (X,Y,Z)) for (i,j),w in zip(E,J))-b*sum(op(Z,i,n) for i in range(n))
    e,v=np.linalg.eigh(H); p=np.exp(-(e-e.min())); p/=p.sum(); return [float(((np.abs(v)**2).T@np.diag(op(Z,i,n)).real)@p) for i in range(n)]
def cluster(n,E,J,b):
    N=np.zeros(n);D=0
    for A in itertools.product((0,1),repeat=len(E)):
        c=list(range(n))
        def f(x):
            while c[x]!=x: x=c[x]
            return x
        w=1.
        for o,(i,j),x in zip(A,E,J):
            if o: w*=np.expm1(x); c[f(i)]=f(j)
        r=[f(i) for i in range(n)]; s=[r.count(q) for q in r]
        for q in set(r): w*=4*np.cosh(b*r.count(q))
        D+=w; N+=w*np.tanh(b*np.array(s))
    return N/D
if __name__=='__main__':
    m=1e9
    for _ in range(200):
        n=rng.integers(2,6); E=[e for e in itertools.combinations(range(n),2) if rng.random()<.7] or [(0,1)]; J=rng.exponential(1.5,len(E)); b=rng.exponential(.7)
        d=cluster(n,E,J,b)-np.array(quantum(n,E,J,b)); m=min(m,d.min())
    print('smallest value of (Potts - quantum), over 200 random graphs:',m)
