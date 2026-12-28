# sound in the crystal, from the elastic constants extrapolated to 0 K, and the change of the distances under pressure
import numpy as np
c11,c33,c44,c12,c13=[.988*x for x in (13.08e10,5.737e10,2.449e10,4.048e10,4.145e10)] # the factor .988 is the correction from Phys. Rev. 127 (1962), 2287
c66=(c11-c12)/2
a=2.973e-10;c=1.864*a;V=np.sqrt(3)/4*a*a*c;rho=112.414*1.66053907e-27/V
def v(t):
    s,z=np.sin(t),np.cos(t);A=c11*s*s+c44*z*z;B=c44*s*s+c33*z*z;C=(c13+c44)*s*z;d=np.sqrt((A-B)**2+4*C*C)
    return np.array([np.sqrt((A+B+d)/2/rho),np.sqrt((A+B-d)/2/rho),np.sqrt((c66*s*s+c44*z*z)/rho)])
if __name__=='__main__':
    print('density',rho,'speeds',v(0).round(0),v(np.pi/2).round(0))
    t=np.linspace(0,np.pi/2,9001);w=v(t);i=np.argmin(w[1]);print('minimum of the slow wave',w[1][i],np.degrees(t[i]),'maximal ratio',w[0].max()/w[1].min())
    x,g=np.polynomial.legendre.leggauss(200);x=(x+1)/2;g=g/2;I=[(g*np.array([v(np.arccos(y))[k]**-3 for y in x])).sum() for k in range(3)]
    print('mean of v^-3',I,'closed formula',rho**1.5/(c66*np.sqrt(c44)),'shares',np.array(I)/sum(I))
    print('Debye temperature',6.62607015e-34/1.380649e-23*(3/(4*np.pi*V))**(1/3)*(sum(I)/3)**(-1/3))
    d=c33*(c11+c12)-2*c13**2;ka=(c33-c13)/d;kc=(c11+c12-2*c13)/d;print('linear compressibilities, per GPa',ka*1e9,kc*1e9)
    for P in (0,1e9): A=a*(1-ka*P);C=c*(1-kc*P);print(P,'c/a',C/A,'R2/R1',np.sqrt(1/3+(C/A)**2/4))
    print('curves',[(k,' '.join('(%.2f,%.2f)'%(w_*np.sin(q)/1000,w_*np.cos(q)/1000) for q in np.linspace(0,np.pi/2,16) for w_ in [v(q)[k]])) for k in range(3)])
