# the cumulants of order 2 and 3, with the far couplings and the magnetic forces, in nanokelvins
import numpy as np, lattice as w, use
nK=6.62607015e-34*1e3/1.380649e-23*1e9
def A(P,R,S,mode):
    J=w.Jf(R) if mode!='two' else np.where(R<3.1,-.457,np.where(R<3.4,-.41,0.)); B=0 if mode in('two','J') else .2074*(w.a/R)**3
    if mode=='B': J=J*0
    return nK*((J+B)[:,None,None]*np.eye(3)-3*np.einsum('i,ij,ik->ijk',B/R**2*np.ones_like(R),P,P))/4
def sums(mode,Rm):
    P,S,R=w.lattice(Rm); a=A(P,R,S,mode); k2=.5*np.einsum('ijk,ikj',a,a); k3b=-3*np.linalg.det(a).sum(); k3t=0
    for i in range(len(P)): # third side
        d=P-P[i]; r=np.linalg.norm(d,axis=1); q=(r>.1)&(r<Rm); b=A(d[q],r[q],S[q],mode); k3t+=np.einsum('jk,lkm,lmj',a[i],b,a[q])
    return k2,k3b,k3t
if __name__=='__main__':
    for m in ('two','J','B','all'):
        for Rm in ((5,) if m=='two' else (10,14,18)): print(m,Rm,np.round(sums(m,Rm),2))
    p=.2502; k2,k3b,k3t=sums('two',5); print('check with the counting',use.kappa(2,-.457*nK,-.41*nK,0,p),p*p*k2,use.kappa(3,-.457*nK,-.41*nK,0,p),p*p*k3b+p**3*k3t)
