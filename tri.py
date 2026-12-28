# the triangles in kappa_3, with all the forces, in cubic nanokelvins and divided by p^3, for atoms at distance less than 15,...,27 from a given one
import numpy as np, lattice as w
nK=47.9924
for Rm in (15.,18.,21.,24.,27.):
    P,S,R=w.lattice(Rm); 
    def M(d):
        r=np.sqrt((d**2).sum(-1)); q=r<.1; r=np.where(q,1e9,r); J=np.where(q,0,w.Jf(np.minimum(r,60)))*nK; B=.2074*nK*(w.a/r)**3
        return (J+B)[...,None,None]*np.eye(3)-3*(B/r**2)[...,None,None]*d[...,:,None]*d[...,None,:]
    A=M(P); t=0
    for i in range(0,len(P),64):
        D=M(P[None]-P[i:i+64,None]); X=np.einsum('jab,jkbc->jkac',A[i:i+64],D,optimize=True); t+=np.einsum('jkac,kca->',X,A)
    print(Rm,len(P),'kappa3 triangles',round(t*3/32/6,1)) # each triangle is seen from 3 atoms, with 2 orders
