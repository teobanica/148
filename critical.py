# the critical field of a superconductor whose nuclei are magnetic, by comparing the free energies of the 2 states
# fields in gauss, temperatures in kelvins ; B0 = critical field without nuclei, M = field of the aligned nuclei
import numpy as np
from scipy.optimize import brentq
k=1.380649e-23; muN=5.0507837e-27; e=1.602e-19
def saturated(B0,M): return np.hypot(B0,M)-M
def nuclei(I,mu,b,T,Tc=0): # spins I with moment mu (nuclear magnetons), in mean field with ordering temperature Tc: magnetization, free energy per spin
    m=np.arange(-I,I+1)/I; h=mu*muN*1e-4/k*b; l=Tc*3*I/(I+1); x=1.
    for _ in range(100000):
        a=(h+l*x)/T; w=np.exp(a*m-abs(a)); y=(w*m).sum()/w.sum()
        if abs(y-x)<1e-13: break
        x=y
    return x,-T*(np.log(w.sum())+abs(a))+l*x*x/2
def critical(B0,M,I,mu,T,Tc=0): # constant temperature
    f0=nuclei(I,mu,1e-9,T,Tc)[1]; c=M/(mu*muN*1e-4/k)
    return brentq(lambda b:b*b/2+c*(f0-nuclei(I,mu,b,T,Tc)[1])-B0**2/2,0,B0)
if __name__=='__main__':
    V=21.2e-30; mu=.61; T1T=.6
    for p in (.25,1):
        M=4e-7*np.pi*p/V*mu*muN*1e4
        print('cadmium, p',p,'M %.2f'%M,'lowest critical field %.2f'%saturated(28,M),'after precooling at 3, 2, 1 mK, 7 T:',[round(float(np.hypot(28,P*M)-P*M),2) for P in np.tanh(mu*muN*7/k/np.array([3e-3,2e-3,1e-3]))])
        K=np.sqrt(1.0546e-34/4/np.pi/k*(28025/9.05)**2/T1T) # shift, from the relation of Korringa
        N=3*.685e-3/(V*6.022e23)/(np.pi*k)**2; chi=4e-7*np.pi*9.274e-24**2*N; h=9.274e-24*K/chi*M*1e-4/k; D=1.764*.517
        print('  hyperfine coupling: shift %.2f%%, energy %.1f mK, gap %.2f K, decrease at most %.4f gauss'%(100*K,1000*h,D,28*(h/D)**2))
    print('AuIn2, constant temperature, order at 37 microkelvins, measured points read from the figure of Rehmann, Herrmannsdorfer and Pobell')
    for T,B in ((24.9,8.7),(29.9,8.9),(31.1,9.2),(35.6,9.5),(35.6,10.0),(36.1,11.4),(37.5,11.9),(41.2,13.8),(41.4,14.2),(69.4,14.3)): print(T,'measured',B,'formula %.1f'%critical(14.5,10.1,4.5,5.5,T*1e-6,37e-6))
    print('all aligned %.1f'%saturated(14.5,10.1))
    print(' '.join('(%.2f,%.2f)'%((t-20)*.2,(critical(14.5,10.1,4.5,5.5,t*1e-6,37e-6)-8)*.6) for t in (20,22,24,26,28,30,32,34,35,36,37,38,39,40,42,44,47,50,55,60,65,70)))
