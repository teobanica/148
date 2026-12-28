# entropy with all the forces: clusters for the first 2 couplings, exact pairs for the other forces, and triangles at order 3
import numpy as np, lattice as w, entropy as e
nK=47.9924; P,S,R=w.lattice(30.); J=w.Jf(R)*nK; B=.2074*nK*(w.a/R)**3; J0=np.where(R<3.1,-.457,np.where(R<3.4,-.411,0))*nK
def lz(J,B,b): # ln Z of a pair, minus 2 ln 2, and minus the energy times b
    E=np.array([-.75*J,.25*J-.5*B,.25*J-.5*B,.25*J+B]); m=E.min(0); x=np.exp(-b*(E-m)); Z=x.sum(0); return np.log(Z/4)-b*m, (x*E).sum(0)/Z
def S_all(p,T,n=7):
    b=1/T; l1,E1=lz(J,B,b); l0,E0=lz(J0,0*B,b); d=p/2*np.sum(l1+b*E1-l0-b*E0) # per spin
    X=sum(p**k*np.array([np.interp(T/e.J1,e.T,e.R[k][c]) for c in (0,1)]) for k in range(1,n+1))/p
    return X[0]+X[1]*e.J1/T+d+(e.k3t-e.l3t)*p*p/3/T**3
if __name__=='__main__':
    print('B/J check, pair coefficient',.5*np.sum(3/16*J**2+6/16*B**2),'should be 768')
    for p in (.2502,):
        for T in (12,14,16,18,20,25,30,35,40,50,60,80,100,150): s=S_all(p,T)/np.log(2); print(p,T,round(s,3),'order 6',round(S_all(p,T,6)/np.log(2),3))
        t=np.r_[np.arange(16,40,3),np.arange(40,121,10)];print(' '.join('(%.2f,%.2f)'%(x/12,4*S_all(p,x)/np.log(2)) for x in t))
        t2=np.arange(8,121,4.);print(' '.join('(%.2f,%.2f)'%(x/12,4*np.interp(x/e.J1,e.T,e.S(p)[0])/np.log(2)) for x in t2))
    from scipy.optimize import brentq
    for T in (20,30,50): s=S_all(.2502,T); print('T',T,'P',round(brentq(lambda P:e.SP(P)-s,1e-6,.999999),3),'formula',round(1/(.0721*T-.104),3))
