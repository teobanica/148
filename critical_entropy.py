# the entropy of the quantum spins at the ordering temperature, with the couplings J1,J2, by integrating the energies given by order.c
# and the temperature of the metal needed at 7 tesla for having this entropy ; temperatures of the spins in units of |J1|
import numpy as np
from scipy.interpolate import PchipInterpolator as P
from scipy.optimize import brentq
s=lambda p:(-(1+p)/2*np.log((1+p)/2)-(1-p)/2*np.log((1-p)/2))/np.log(2)
def entropy(f,Tc,step=1):
    A=np.array([[float(x) for x in l.split()] for l in open(f)]); b=1/A[:,2]; E=A[:,-1]; E0=np.polyfit(b[:3],E[:3],2)[2]
    b=np.r_[b[:-1][::step],b[-1]]; E=np.r_[E[:-1][::step],E[-1]]; F=P(np.r_[0,b],np.r_[E0,E]-E0); return 1+(F(1/Tc)/Tc-F.antiderivative()(1/Tc))/np.log(2)
if __name__=='__main__':
    for p,f,Tc,M in ((1,'results/energy_1.txt',1.91,1.83),(.25,'results/energy_025.txt',.075,.457)):
        S=entropy(f,Tc); q=brentq(lambda q:s(q)-S,1e-6,1-1e-9)
        print('p',p,'entropy/ln2 %.3f, with half of the points %.3f'%(S,entropy(f,Tc,2)),'polarization %.2f'%q,'metal %.2f mK'%(.61*5.0508e-27*7/1.380649e-23/np.arctanh(q)*1e3),'critical field %.2f'%(np.hypot(28,q*M)-q*M))
