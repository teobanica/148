# the minimal energy of the classical spins in the full crystal, by the method of Luttinger and Tisza, for the 2 models with all the forces
# usage: python3 stripes.py ; J1 can be changed, keeping the other couplings
import numpy as np, ewald as w
def spectrum(L,Lz,t):
    T=t.reshape(2,L,L,Lz,3,3); F=np.fft.fftn(T,axes=(1,2,3)) # sum of T(d) exp(-iqd), d in cells
    A,C=F[0],F[1]; M=np.zeros((L,L,Lz,6,6),complex); M[...,:3,:3]=A;M[...,3:,3:]=A;M[...,:3,3:]=C;M[...,3:,:3]=np.conj(np.swapaxes(C,-1,-2)); return np.linalg.eigvalsh(M)[...,0]/2
def energy(L,Lz,t,S): # S[i,j,l,b,3]
    T=t.reshape(2,L,L,Lz,3,3); g=lambda x,y,T:np.einsum('ijlab,ijlab->',T,np.fft.ifftn(np.einsum('ijla,ijlb->ijlab',np.conj(np.fft.fftn(x,axes=(0,1,2))),np.fft.fftn(y,axes=(0,1,2))),axes=(0,1,2)).real)
    return (g(S[...,0,:],S[...,0,:],T[0])+g(S[...,1,:],S[...,1,:],T[0])+2*g(S[...,0,:],S[...,1,:],T[1]))/2/(2*L*L*Lz)
if __name__=='__main__':
    for L in (6,8,10,12):
        i,j,l,b=np.meshgrid(*[np.arange(x) for x in (L,L,L//2,2)],indexing='ij'); h=np.sqrt(3)/2
        st=[((-1.)**(j+b))[...,None]*np.array([1,0,0]),((-1.)**(i+b))[...,None]*np.array([.5,h,0]),((-1.)**(i+j))[...,None]*np.array([.5,-h,0])]
        for m in (2,3):
            t=w.table(L,L//2,m); s=spectrum(L,L//2,t); q=np.argwhere(s<s.min()+1e-9)
            print('L',L,'model',m-1,'lower bound %.6f at'%s.min(),q.tolist(),'parallel %.6f'%energy(L,L//2,t,np.ones(i.shape)[...,None]*np.array([1.,0,0])),'stripes',[round(energy(L,L//2,t,x),6) for x in st])
