# the echo of a single crystal, with the field along the axis, for the 2 models which cannot be separated by the echo of a powder
import numpy as np, echo as e
GROUP=np.r_[.5403,-.2714,-.2714,.0911,.0911,np.zeros(len(e.sh)-5)] # the model with J1>0
def cr(J,u,t):
    f=J[e.S]+.2074*(e.sh[0]/e.R)**3*(1-3*(e.P@u/e.R)**2); return np.prod(1-e.c+e.c*np.cos(np.pi*f[:,None]*t),axis=0)
if __name__=='__main__':
    t=np.arange(0,5.51,.1); z=np.array([0,0,1.]); x=np.array([1.,0,0]); y=np.array([0,1.,0])
    A=e.osc(e.BEST)[0]
    for n,J in (('oscillation',A),('J1>0',GROUP)):
        print(n,'error',np.mean(((np.log10(np.abs(e.E(J,.2074)))-e.lE)/e.sig)**2).round(2),'moment',round(e.M2(J,.2074),3),'f for the 12 neighbors, field on the axis',(J[:2]+.2074*np.array([1,(e.sh[0]/e.sh[1])**3*(1-3*(.932*2.973/3.259)**2)])).round(3))
        for m,u in (('axis',z),('plane',x)):
            E=cr(J,u,t); print(m,E[::5].round(4))
            print(' '.join('(%.2f,%.3f)'%(2*a,max(6+2*np.log10(abs(b)),-.0)) for a,b in zip(t,E)))
        E=e.E(J,.2074,t); print('powder',' '.join('(%.2f,%.3f)'%(2*a,6+2*np.log10(abs(b))) for a,b in zip(t,E)))
