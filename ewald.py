# couplings of the classical spins in a periodic box, all the images being included, the magnetic forces by the method of Ewald, in a sample with no surface poles
# usage: python3 ewald.py L Lz model file ; model 0: J1,J2 ; 1: all J ; 2: all J and magnetic forces ; 3: the couplings with J1>0, and magnetic forces
import numpy as np, sys
from math import erfc
from scipy.special import erfc as er
import lattice as w
def table(L,Lz,model):
    a,c=w.a,w.c; A=np.array([[a*L,0,0],[a*L/2,a*L*np.sqrt(3)/2,0],[0,0,c*Lz]]); V=np.linalg.det(A); G=2*np.pi*np.linalg.inv(A).T; B=.2074*a**3
    al=3.6/min(np.sqrt(3)/2*a*L,c*Lz); 
    r=range(-3,4); N=np.array([(i,j,k) for i in r for j in r for k in r])@A
    km=10; K=np.array([(i,j,k) for i in range(-km,km+1) for j in range(-km,km+1) for k in range(-km,km+1) if (i,j,k)!=(0,0,0)])@G; k2=(K**2).sum(1); q=k2<(2*al*4.2)**2; K=K[q];k2=k2[q]
    wt=4*np.pi/V*np.exp(-k2/4/al**2)/k2; KK=np.einsum('ki,kj,k->kij',K,K,wt)
    out=[]
    for s in (0,1):
        for i in range(L):
            for j in range(L):
                for l in range(Lz):
                    x=np.array([a*(i+j/2)+s*a/2,a*np.sqrt(3)/2*j+s*a/2/np.sqrt(3),c*l+s*c/2]); R=x+N; d=np.linalg.norm(R,axis=1); m=(d>.1); R=R[m];d=d[m]; T=np.zeros((3,3))
                    if model in (0,3):
                        J={0:(-.457,-.411,0,0,0),3:(.5403,-.2714,-.2714,.0911,.0911)}[model]; sh=(2.973,3.259,4.412,5.149,5.320); T+=np.eye(3)*sum(J[n]*np.sum(abs(d-sh[n])<.02) for n in range(5))
                    else: q=d<45; T+=np.eye(3)*np.sum(w.Jf(d[q]))
                    if model>=2:
                        e=er(al*d); g=2*al/np.sqrt(np.pi)*np.exp(-(al*d)**2); b=e/d**3+g/d**2; C=3*e/d**5+g*(3/d**4+2*al**2/d**2)
                        D=np.eye(3)*b.sum()-np.einsum('n,ni,nj->ij',C,R,R)+np.einsum('k,kij->ij',np.cos(K@x),KK)
                        if i==j==l==s==0: D-=np.eye(3)*4*al**3/3/np.sqrt(np.pi)
                        T+=B*D
                    out.append(T.ravel())
    return np.array(out)
if __name__=='__main__':
    L,Lz,m=map(int,sys.argv[1:4]); t=table(L,Lz,m); np.savetxt(sys.argv[4],t,fmt='%.9f')
    S=t.reshape(2,L*L*Lz,9).sum((0,1)).reshape(3,3); print('energy of the parallel state per spin, p=1, directions x,z: %.4f %.4f'%(S[0,0]/2,S[2,2]/2), 'self term',t[0].reshape(3,3).diagonal().round(4))
