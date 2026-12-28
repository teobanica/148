# entropy per spin of natural cadmium, with all the forces: random samples from typical.c, plus the exact pairs of the infinite crystal, and the triangles at order 3
# usage: python3 thermo.py ; the results of typical.c, for 54, 64, 80 atoms, are in samples.txt
import numpy as np, pairs as q, entropy as e
def pinf(p,T): l,E=q.lz(q.J,q.B,1/T); return p/2*np.sum(l+E/T)
K3=-26000. # triangles of the infinite crystal, per spin, divided by p^2, see tri.py
D={}
for l in open('samples.txt'):
    w=l.split()
    if w[0]=='#': N=2*int(w[4])*int(w[5])*int(w[6]); n=int(w[2]); D[N,n]=[float(w[10]),{}]
    else: D[N,n][1][float(w[1])]=(float(w[9]),float(w[11]))
def S(N,T,p=.25):
    k=sorted(n for M,n in D if M==N); c=[(n-1)/(N-1) for n in k]; a=[1.] if len(k)==1 else [(c[1]-p)/(c[1]-c[0]),(p-c[0])/(c[1]-c[0])]
    r=sum(x*D[N,n][1][T][0] for x,n in zip(a,k)); d=sum(x*x*D[N,n][1][T][1]**2 for x,n in zip(a,k))**.5; t=sum(x*D[N,n][0] for x,n in zip(a,k))
    return r+pinf(p,T)+(K3*p*p-t)/3/T**3, d
if __name__=='__main__':
    for T in (8,10,12,14,16,18,20,25,30,40,50,70,100): print(T,' '.join('%d: %.3f+-%.3f'%(N,S(N,T)[0]/np.log(2),S(N,T)[1]/np.log(2)) for N in (54,64,80)),'mean %.3f'%np.mean([S(N,T)[0]/np.log(2) for N in (54,64,80)]))
    for B,t in ((7,3),(7,2),(7,1)): P=np.tanh(.61*.36583*B/t); print('field',B,'start (mK)',t,'polarization %.2f, entropy %.3f'%(P,e.SP(P)/np.log(2)))
