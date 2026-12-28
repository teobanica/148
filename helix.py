# the order of the nuclei of cadmium inside the superconductor, for p=1 and for the first model: a helix along the axis
# the electrons which are paired do not transmit the couplings at small momentum ; energies in nanokelvins per spin, lengths in Angstroms
import numpy as np, lattice as w
from scipy.optimize import minimize_scalar
k=1.380649e-23; hb=1.0546e-34; muB=9.274e-24; muN=5.0507837e-27; mu0=4e-7*np.pi; nK=47.9924
a,c=w.a,w.c; V=a*a*np.sqrt(3)/2*c/2*1e-30; Tc=.517; gap=1.764*Tc
xi,lam=7600.,1100. # coherence length and penetration depth, from the table in the book of Kittel
r=range(-75,76); X=[]
for n in range(-44,45):
    i,j=np.meshgrid(r,r); s=n%2; x=a*(i+j/2)+s*a/2; y=a*np.sqrt(3)/2*j+s*a/2/np.sqrt(3); d=np.sqrt(x*x+y*y+(n*c/2)**2).ravel(); d=d[(d>.1)&(d<120)]; X.append((n,w.Jf(d).sum()))
X=np.array(X)
def exchange(q): return nK*np.sum(X[:,1]*(np.cos(q*c/2*X[:,0])-1))/8 # spins 1/2 in the planes, turning by the angle qc/2 from a plane to the next one
def lost(q): # part of the response of the electrons which is lost, theory of Bardeen-Cooper-Schrieffer at T=0
    if q<1e-9: return 1.
    x=np.linspace(0,1,20001)[1:]*q*xi*np.pi/2; return np.mean(np.arcsinh(x)/x/np.sqrt(1+x*x))
def pauli(p,T1T=.6): # the energy of the uniform order coming from the spins of the electrons
    K=np.sqrt(hb/4/np.pi/k*(28025/9.05)**2/T1T); N=3*.685e-3/(V*6.022e23)/(np.pi*k)**2; B=K/(mu0*muB**2*N)*mu0*p/V*.61*muN; return N/2*(muB*B)**2*V/p/k*1e9
def fromcouplings(): # the same energy, by integrating over the space the formula for the couplings, without damping
    l=1.038*w.kF; return w.Jf(a)/w.F(2*l*a)*np.pi/(2*l**3*V*1e30)/8*nK
def screening(p,q): M=mu0*p/V*.61*muN; return M*M/2/mu0*V/p/k*1e9/(1+(lam*q)**2)
if __name__=='__main__':
    A=exchange(.01)/1e-4; print('A %.0f'%A,'formula: q %.4f'%(np.pi*pauli(1)/4/A/xi)**(1/3)); print('sum of the couplings between planes at distance 1,2,3 (kHz)',X[X[:,0]>0][:3,1].round(3))
    for p in (1,.25): print('p',p,'electronic energy lost by the uniform order %.1f nK, magnetic %.1f nK'%(pauli(p),screening(p,0)))
    print('the same, from the couplings, %.1f nK'%fromcouplings(),'; for free electrons without lattice the period would be %.0f'%(2*np.pi/(3*np.pi*w.kF**2/xi)**(1/3)))
    for e in (pauli(1),fromcouplings()):
        m=minimize_scalar(lambda q:exchange(q)+e*lost(q)+screening(1,q),bounds=(.002,.5),method='bounded'); q=m.x
        print('e %.1f'%e,'period: formula %.0f,'%(2*np.pi/(np.pi*e/4/A/xi)**(1/3)),'exact %.0f'%(2*np.pi/q),'planes %.0f'%(4*np.pi/q/c),'angle %.1f degrees'%np.degrees(q*c/2),'energy lost %.2f nK'%m.fun,'q in units 2pi/c %.3f'%(q*c/2/np.pi))
