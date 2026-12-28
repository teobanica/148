# free magnons: the law of Bloch for the crystal, and its version for the diluted crystal, where the magnons are random walks on the occupied atoms
# usage: python3 magnons.py ; J1=1, J2=r, temperature in units of J1
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from scipy.special import zeta
from scipy.sparse.csgraph import connected_components as cc
A=1.;C=1.864
def bonds(L,r):
    g=np.arange(L); i,j,l=[x.ravel() for x in np.meshgrid(g,g,g,indexing='ij')]; ID=lambda i,j,l,b:2*((i%L*L+j%L)*L+l%L)+b
    B=[];h=np.sqrt(3)/2
    for b in (0,1):
        for u,v in ((1,0),(0,1),(-1,1)): B.append((ID(i,j,l,b),ID(i+u,j+v,l,b),1.,(u+v/2,h*v,0)))
    for up in (0,1):
        for u,v in ((0,0),(-1,0),(0,-1)): # from an atom of type 0 to the 3 atoms of type 1 above or below
            B.append((ID(i,j,l,0),ID(i+u,j+v,l-up,1),r,(u+v/2+.5,h*v+h/3,C*(.5-up))))
    a=np.concatenate([x[0] for x in B]);b=np.concatenate([x[1] for x in B]);w=np.concatenate([np.full(len(i),x[2]) for x in B]);d=np.concatenate([np.tile(x[3],(len(i),1)) for x in B])
    return a,b,w,d
def links(L): return bonds(L,1.)[0:3]
def crystal(L,p,r,rng,o=None): # o: the occupied atoms, random by default
    N=2*L**3; a,b,w,d=bonds(L,r)
    o=rng.random(N)<p if o is None else o; k=o[a]&o[b]; a,b,w,d=a[k],b[k],w[k],d[k]
    lab=cc(sp.coo_matrix((np.ones(len(a)),(a,b)),(N,N)))[1]; z=np.bincount(lab[o]).argmax(); keep=o&(lab==z); new=-np.ones(N,int);new[keep]=np.arange(keep.sum()); k=keep[a]
    return keep.sum(),o.sum(),new[a[k]],new[b[k]],w[k],d[k]
def lap(n,a,b,w): M=sp.coo_matrix((w,(a,b)),(n,n)); M=(M+M.T).tocsr(); return sp.diags(np.asarray(M.sum(1)).ravel())-M
def stiffness(L,p,r,rng): # D for the energy k.D.k of a magnon with spin 1/2, on the infinite cluster, by solving the equation for the correctors
    n,m,a,b,w,d=crystal(L,p,r,rng); H=lap(n,a,b,w); out=[]
    for e in (0,2):
        f=np.zeros(n);np.add.at(f,a,w*d[:,e]);np.add.at(f,b,-w*d[:,e]); x=sl.cg(H,f,rtol=1e-8,maxiter=20000,M=sp.diags(1/H.diagonal()))[0]
        out.append((w*(d[:,e]+x[b]-x[a])**2).sum()/n/2)
    return out+[n/m]
def square(L,r,T,o): # average of (total Sz/number of spins)^2, for free magnons on the big cluster, the other clusters being in their state of minimal energy
    n,m,a,b,w,d=crystal(L,1,r,None,o); E=np.linalg.eigvalsh(lap(n,a,b,w).toarray())[1:]/2; N=2*L**3
    i,j,q=links(L); k=o[i]&o[j]; lab=cc(sp.coo_matrix((np.ones(k.sum()),(i[k],j[k])),(N,N)))[1]; z=np.sort(np.bincount(lab[o]))[::-1][1:]; z=z[z>0]; v=[]
    for t in T: g=1/np.expm1(E/t); S=n/2-g.sum(); v.append(((S*S+S+(g*(1+g)).sum())/3+(z*(z+2)).sum()/12)/m**2)
    return v
def bloch(Dx,Dz,dens): return zeta(1.5)/(8*np.pi**1.5)/np.sqrt(Dx*Dx*Dz)/dens # coefficient of T^{3/2} in 1/2-m, dens = spins of the cluster per unit volume
V=np.sqrt(3)/4*C
if __name__=='__main__':
    r=.9; rng=np.random.default_rng(1); D=stiffness(4,1,r,rng); print('D at p=1',D,'formula',(3+r)/4,3*r*C*C/8,'coefficient',bloch(D[0],D[1],1/V),zeta(1.5)/(2*np.sqrt(2)*np.pi**1.5)/(3+r)/np.sqrt(r))
    for p,L,k in ((.7,16,6),(.5,20,8),(.35,26,10),(.25,34,16)):
        X=np.array([stiffness(L,p,r,rng) for _ in range(k)]); m=X.mean(0); print('p',p,'D/D(1) planes %.4f axis %.4f, error %.4f, part of the big cluster %.3f'%(m[0]/D[0],m[1]/D[1],X.std(0)[0]/D[0]/np.sqrt(k),m[2]),'coefficient %.3f'%bloch(m[0],m[1],p*m[2]/V))
