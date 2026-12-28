# the entropy from thermo.py, with another passage from the box to the infinite crystal, using the exact contribution of the clusters of 3 atoms
# usage: python3 triples.py ; a few minutes
import numpy as np, itertools, thermo as h, lattice as w
nK=47.9924; s=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([1.,-1])/2]; I=np.eye(2)
K=[np.array([[np.kron(np.kron(*[(s[a],s[b],I),(s[a],I,s[b]),(I,s[a],s[b])][q][:2]),[(s[a],s[b],I),(s[a],I,s[b]),(I,s[a],s[b])][q][2]) for b in range(3)] for a in range(3)]) for q in range(3)]
P2=np.array([[np.kron(s[a],s[b]) for b in range(3)] for a in range(3)])
T=np.array([8,10,12,14,16,18,20,25,30,40,50,70,100.])
def M(d): # tensors of the couplings, in nK
    r=np.linalg.norm(d,axis=-1); return (w.Jf(np.minimum(r,60))*nK+.2074*nK*(w.a/r)**3)[:,None,None]*np.eye(3)-3*(.2074*nK*w.a**3/r**5)[:,None,None]*d[:,:,None]*d[:,None,:]
def S(E): # entropies for lists of energies
    x=np.exp(-(E-E.min(1)[:,None])[:,:,None]/T); Z=x.sum(1); return np.log(Z)+(x*(E-E.min(1)[:,None])[:,:,None]).sum(1)/Z/T
def W(d1,d2,d3): # sum of S(123)-S(12)-S(13)-S(23)+3 ln 2, for lists of triples given by the vectors 12, 13, 23
    t=0
    for i in range(0,len(d1),20000):
        m=[M(d[i:i+20000]) for d in (d1,d2,d3)]; H=sum(np.einsum('kab,abxy->kxy',x,k) for x,k in zip(m,K)); t=t+S(np.linalg.eigvalsh(H)).sum(0)+3*np.log(2)*len(H)
        for x in m: t=t-S(np.linalg.eigvalsh(np.einsum('kab,abxy->kxy',x,P2))).sum(0)
    return t
def bulk(R): X=w.lattice(R)[0]; j,k=np.triu_indices(len(X),1); return W(X[j],X[k],X[k]-X[j])/3
def box(L1,L2,Lz):
    a,c=w.a,w.c; X=np.array([[a*(g+j/2)+b*a/2,a*np.sqrt(3)/2*j+b*a/2/np.sqrt(3),c*l+b*c/2] for g in range(L1) for j in range(L2) for l in range(Lz) for b in (0,1)])
    G=np.array([[a*(L1*g+L2*q/2),a*L2*np.sqrt(3)/2*q,c*Lz*l] for g in range(-2,3) for q in range(-2,3) for l in (-1,0,1)])
    def image(d): z=d[:,None]+G; r=np.round((z**2).sum(-1),7); return z[np.arange(len(d)),r.argmin(1)] # as in typical.c
    j,k=np.triu_indices(len(X)-1,1); D=[X[0]+0*X[1:][j],X[1:][j],X[1:][k]]; t=0
    for p in itertools.permutations(range(3)): A,B,C=[D[q] for q in p]; t=t+W(image(B-A),image(C-A),image(C-B))/6
    return t/3
if __name__=='__main__':
    B=bulk(15.); print('infinite crystal, clusters of 3 atoms, at p=1/4:',(B/16).round(4))
    for N,L in ((54,(3,3,3)),(64,(4,4,2)),(80,(5,4,2))):
        b=box(*L); k=sorted(n for m,n in h.D if m==N); c=[(n-1)/(N-1) for n in k]; a=[1.] if len(k)==1 else [(c[1]-.25)/(c[1]-c[0]),(.25-c[0])/(c[1]-c[0])]; f=sum(x*(n-1)*(n-2)/(N-1)/(N-2) for x,n in zip(a,k))
        q=[]
        for u,t in enumerate(T): r=sum(x*h.D[N,n][1][t][0] for x,n in zip(a,k)); q.append((r+h.pinf(.25,t)+B[u]/16-f*b[u])/np.log(2))
        print(N,' '.join('%g:%.3f'%z for z in zip(T,q)))
