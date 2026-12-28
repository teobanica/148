# the residual line of the rotated samples, with the lifetime of the spins included
import numpy as np, echo as e
sh=e.sh; zz=np.array([np.sum(abs(e.R0.round(4)-s)<1e-6) for s in sh])
J0=e.osc(e.BEST)[0]
g=.6223/.5949
t=np.linspace(0,30,6001)
def phi(J,T):
    a=1/(2*T); W=np.sqrt(complex(a*a-(np.pi*J)**2)); W=W if abs(W)>1e-9 else 1e-9
    return (np.exp(-a*t)*(np.cosh(W*t)+a*np.sinh(W*t)/W)).real
def width(J,c,Tself,Tother,sc,show=0):
    G=np.exp(-t/Tself)
    for s,n in zip(range(len(sh)),zz): G=G*(1-c+c*phi(J[s]*sc,Tother))**n
    f=np.linspace(0,2,4001); L=np.array([np.trapezoid(G*np.cos(2*np.pi*x*t),t) for x in f]); L/=L[0]
    return 2000*f[np.argmax(L<.5)],L
if __name__=='__main__':
    two=np.r_[-.51,-.38,np.zeros(len(sh)-2)]
    for n,J in (('1969',two),('new',J0),('new, J x 1.2',1.2*J0)):
        for T in ((1.65,1.40),(1e6,1e6)):
            print(n,'lifetimes',T,'width 111: %.0f Hz'%width(J,.1234,T[0],T[1],g)[0],' 113: %.0f Hz'%width(J,.1286,T[1],T[0],g)[0])
    print('measured 750+-80, 800+-100;  1/pi T1:',1000/np.pi/1.65,1000/np.pi/1.4)
