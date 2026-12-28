# entropy of the diluted spins: exact clusters for the 2 couplings, plus the orders 2 and 3 for the other forces; and the thermometer
import numpy as np
T=np.r_[np.arange(.05,1,.05),np.arange(1,3.01,.1),4,5,6,8];R=np.loadtxt('clusters.txt');R=R.reshape(len(R)//3,3,-1);J1=.457*47.9924;be=1/T
k2,k3b,k3t=768.1,3142.3,-25801.; l2,l3b,l3t=np.array([488.37,5109.99,-20264.56])
def S(p,n=7):
    X=sum(p**k*R[k] for k in range(1,n+1))/p; return X[0]+be*X[1],X[2]
def SP(P): return np.log(2)-.5*((1+P)*np.log(1+P)+(1-P)*np.log(1-P))
if __name__=='__main__':
    for p in (.2502,):
        s7,c7=S(p,7);s6,c6=S(p,6);s5=S(p,5)[0]
        for i,x in enumerate(T):
            t=x*J1; print('T/J1 %.2f T %.1f nK  S/ln2 order 5,6,7: %.4f %.4f %.4f  chi %.3f %.3f'%(x,t,s5[i]/np.log(2),s6[i]/np.log(2),s7[i]/np.log(2),c6[i],c7[i]))
    for p in (.2502,1):
        K2,K3=k2*p,k3b*p+k3t*p*p; print('p',p,'1/P = T*',round(K2**-.5,4),'+',round(K3/3/K2**1.5,3))
    x=.61*.36583
    for B,t in ((7,3),(7,2),(7,1),(7,.5)): P=np.tanh(x*B/t);print('field',B,'T start (mK)',t,'P',round(P,3),'S/ln2',round(SP(P)/np.log(2),3))
