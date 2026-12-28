# the full crystal and the far couplings: energy of the spirals and of the ferromagnet, with the magnetic forces included
import numpy as np
from lattice import a,c,Jf as f_,lattice
P,S,R=lattice(30.); Jf=f_(R)
def lam(q,Jv,B): # smallest eigenvalue of the 6x6 coupling matrix; energy per spin of the best state is >= lam/8
    ph=np.exp(1j*P@q); T=np.zeros((2,3,3),complex)
    for s in (0,1):
        w=ph[S==s]; T[s]=np.eye(3)*np.sum(Jv[S==s]*w)
        r=P[S==s];d=R[S==s];f=B*(a/d)**3; T[s]+=np.eye(3)*np.sum(f*w)-3*np.einsum('i,ij,ik->jk',f*w/d**2,r,r)
    M=np.block([[T[0],T[1]],[T[1].conj().T,T[0].T.conj()]]); M=(M+M.conj().T)/2; return np.linalg.eigvalsh(M)[0]
b1=2*np.pi/a*np.array([1,-1/np.sqrt(3),0]);b2=2*np.pi/a*np.array([0,2/np.sqrt(3),0]);b3=np.array([0,0,2*np.pi/c])
G=[(x,y,z) for x in np.linspace(0,.5,13) for y in np.linspace(0,.5,13) if y<=x+1e-9 for z in np.linspace(0,.5,7)]
two=np.where(R<3.1,-.457,np.where(R<3.4,-.41,0))
for n,Jv,B in (('J1,J2',two,0),('oscillation',Jf,0),('oscillation+magnetic',Jf,.2074)):
    v=[(lam(x*b1+y*b2+z*b3+1e-9,Jv,B),x,y,z) for x,y,z in G]; v.sort(); print(n,'q=0:',round(lam(1e-3*b1,Jv,B),3),round(lam(1e-3*b3,Jv,B),3),'best',[tuple(np.round(w,3)) for w in v[:4]])
