import numpy as np
from itertools import product
a=2.973;c=1.864*a;kF=(3*np.pi**2*2/(np.sqrt(3)/4*a*a*c))**(1/3); F=lambda x:(x*np.cos(x)-np.sin(x))/x**4
def Jf(R): return .374*F(2*kF*1.038*R)/abs(F(2*kF*a))*np.exp(-(R-a)/18.36)
def lattice(Rm):
    P=[];S=[];n=int(Rm/a*1.3)+3;m=int(Rm/c)+2
    for i,j,l in product(range(-n,n+1),range(-n,n+1),range(-m,m+1)):
        x=np.array([a*(i+j/2),a*np.sqrt(3)/2*j,c*l]);P+=[x,x+np.array([a/2,a/(2*np.sqrt(3)),c/2])];S+=[0,1]
    P=np.array(P);S=np.array(S);R=np.linalg.norm(P,axis=1);q=(R>.1)&(R<Rm);return P[q],S[q],R[q]
