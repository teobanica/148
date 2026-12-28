# widths at half height, in Hz, of the lines computed by spinning.c ; usage: python3 width.py files
import numpy as np,sys,line as l
def width(t,G):
    x=np.linspace(0,2,2001); L=np.array([np.trapezoid(G*np.cos(2*np.pi*y*t),t) for y in x]); L/=L[0]; return 2000*x[np.argmax(L<.5)]
def exact(J,cc,Ts,To): # the product formula, at the times of the simulation
    t=np.arange(0,6.01,.05); G=np.exp(-t/Ts)
    l.t=t
    for s,n in zip(range(len(l.sh)),l.zz): G=G*(1-cc+cc*l.phi(J[s]*l.g,To))**n
    return t,G
if __name__=='__main__':
    for f in sys.argv[1:]: t,A,B=np.loadtxt(f).T; print(f,'111: %.0f  113: %.0f'%(width(t,A),width(t,B)))
