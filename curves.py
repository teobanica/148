# the number R=<m^4>/<m^2>^2 and the magnetization m^2, for several sizes, interpolated between the temperatures used by classical.c ; the files with the same size are averaged
# usage: python3 curves.py file1 file2 ...
import sys,numpy as np
D={}
for f in sys.argv[1:]:
    A=[l.split() for l in open(f) if l[0]!='#']; h=[l for l in open(f) if l[0]=='#'][0].split()
    D.setdefault(int(A[0][0]),[]).append((np.array([[float(x[4]),float(x[6]),float(x[8])] for x in A]),float(h[7].strip(','))))
T=(.24,.28,.32,.38,.44); C={}
for L in sorted(D):
    t=D[L][0][0][:,0]; m2=np.mean([a[:,1] for a,_ in D[L]],0); m4=np.mean([a[:,1]**2*a[:,2] for a,_ in D[L]],0) # same temperatures in the files with the same size
    C[L]=(t,m4/m2**2,m2*L**1.036); print(L,'R',np.interp(T,t,C[L][1]).round(3),'minimal energy',np.mean([h for _,h in D[L]]).round(3))
x=np.linspace(.03,2.6,25701)
for q,n in ((1,'R'),(2,'m2 L^1.036')):
    for a in C:
        for b in C:
            if a<b:
                y=x[(x>max(C[a][0][0],C[b][0][0]))&(x<min(C[a][0][-1],C[b][0][-1]))]; d=np.interp(y,*C[a][::q] if q==2 else C[a][:2])-np.interp(y,*C[b][::q] if q==2 else C[b][:2]); z=y[1:][d[1:]*d[:-1]<0]; print(n,'crossing',a,b,z.round(3)[:3])
