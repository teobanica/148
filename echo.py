# the spin echo of cadmium: product formula, and comparison with the points read from Figure 4 of the paper of Alloul and Deltour
import numpy as np
from itertools import product
from scipy.optimize import least_squares
px=[(156.2,90),(192.5,120),(208.7,140),(222.2,167.5),(235.7,178.7),(252.7,206),(271.5,230.5),(279.5,238.5),(298,261.5),(313,275),(325.7,289.2),(342.7,302),(356.7,314.7),(372,325.5),(389.5,336),(403.2,347),(419.2,353.7),(432.7,361.5),(447.7,366.2),(463.2,373.7),(478,377.5),(493,381.2),(508.2,387),(522.5,391.7),(538.7,397.5),(550.7,401.2),(566.7,410.7),(581.7,415.5),(597,428.5),(608.7,440.2),(626.7,452.2),(639.7,458.7),(656.5,470),(670.2,478),(687.7,481),(701.5,484.7),(717.5,491.2),(733,502.7),(747,510),(760.7,516.7),(775.2,526.7),(790.7,538),(821,552),(849.7,561.2),(879,573),(909,590)]
px=np.array(px); t=(px[:,0]-104)/149.4; lE=-(px[:,1]-72)/185.4
sig=np.where(t<3.8,.02,np.where(t<4.7,.05,.1))
a=2.973; c=1.864*a; cI=.1286
P=[]
for i,j,l in product(range(-14,15),range(-14,15),range(-8,9)):
    x=np.array([a*(i+j/2),a*np.sqrt(3)/2*j,c*l]); P.append(x); P.append(x+np.array([a/2,a/(2*np.sqrt(3)),c/2]))
P=np.array(P); R=np.linalg.norm(P,axis=1); m=(R>.1)&(R<14); P=P[m]; R=R[m]
sh=np.unique(R.round(4)); S=np.searchsorted(sh,R.round(4)); 
m=R<9.5; R0=R; R=R[m]; S=S[m]; P=P[m]; n=240
z=(np.arange(n)+.5)/n; ph=np.pi*(1+5**.5)*np.arange(n); u=np.c_[np.sqrt(1-z*z)*np.cos(ph),np.sqrt(1-z*z)*np.sin(ph),z] # directions, for powders
D=(sh[0]/R)**3*(1-3*(u@P.T/R)**2); c=cI; cS=.1234; g=(.6223/.5949)**2
zz=np.array([np.sum(abs(R0.round(4)-s)<1e-6) for s in sh]); S6=np.sum(zz*(sh[0]/sh)**6)
kF=(3*np.pi**2*2/(np.sqrt(3)/4*a*a*(1.864*a)))**(1/3); k=2*kF; F=lambda x:(x*np.cos(x)-np.sin(x))/x**4
def E(J,B,t=t): # the echo, by the product formula
    w=np.pi*(J[S]+B*D); return np.array([np.mean(np.prod(1-c+c*np.cos(w*x),axis=1)) for x in t])
def M2(J,B): return (9/20*c+cS*g/5)*S6*B*B+cS*g/4*np.sum(zz*J**2)
def fit(f,x0,lo,hi,mom=None):
    def r(v):
        J,B=f(v); q=(np.log10(np.abs(E(J,B)))-v[-1]*t/np.log(10)-lE)/sig
        return np.r_[q,(M2(J,B)-.15)/.01] if mom else q
    s=least_squares(r,x0,bounds=(lo,hi),x_scale=.1); J,B=f(s.x); return 2*np.sum((r(s.x)**2)/2)/len(t),s.x,M2(J,B)
Z=lambda *v:np.r_[v,np.zeros(len(sh)-len(v))]
def osc(v): return v[0]*F(k*v[1]*sh)/abs(F(k*sh[0]))*np.exp(-(sh-sh[0])/v[2]),B0
B0=.2074 # magnetic coupling of first neighbors, for the isotope 111, in kHz
BEST=[.374,1.038,18.36]
if __name__=='__main__':
    def show(name,q): print('%-34s error %.2f'%(name,q[0]),q[1].round(3),'second moment %.3f'%q[2])
    q=fit(lambda v:osc(v),BEST+[0.],[.1,.8,1,0],[1,1.3,500,2]); show('oscillation, J1<0',q); print('  couplings',osc(q[1])[0][:7].round(3))
    q=fit(lambda v:osc(v),[-.373,1.103,100,.4],[-1,.8,1,0],[0,1.3,500,2]); show('oscillation, J1>0',q); print('  couplings',osc(q[1])[0][:7].round(3))
    show('J1,J2, B free',fit(lambda v:(Z(v[0],v[1]),v[2]),[-.42,-.33,.21,.3],[-1,-1,-1,0],[1,1,1,2]))
    show('J1,J2, B free, starting from 1969',fit(lambda v:(Z(v[0],v[1]),v[2]),[-.51,-.38,-.21,.1],[-1,-1,-1,0],[1,1,1,2]))
    show('J1,J2,J3',fit(lambda v:(Z(*v[:3]),B0),[-.42,-.33,-.1,.2],[-1.5]*3+[0],[1.5]*3+[2]))
    show('J1,J2,J3, other sign',fit(lambda v:(Z(*v[:3]),B0),[.42,.33,.12,.2],[-1.5]*3+[0],[1.5]*3+[2]))
    show('J1,J2,J3, B free',fit(lambda v:(Z(*v[:3]),v[3]),[-.4,-.2,.2,-.3,.1],[-1.5]*4+[0],[1.5]*4+[2]))
    old=Z(-.51,-.38); print('1969: second moment %.3f, error without damping %.0f'%(M2(old,-.21),np.mean(((np.log10(np.abs(E(old,-.21)))-lE)/sig)**2)))
    x=np.linspace(.5,8,751)
    for o in (0,1):
        w=np.zeros(len(sh)); keep=S==o; full=1-c+c*np.cos(np.pi*(old[S]-.21*D)[:,keep][...,None]*x); y=np.prod(full,axis=1).mean(0)
        print('  period of the echo for the neighbors of type',o+1,':',x[1:-1][(y[1:-1]>y[:-2])&(y[1:-1]>y[2:])][0].round(2))
