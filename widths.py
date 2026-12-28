# widths of the lines, with the difference made by the couplings between like spins, computed by spinning.c
# usage: python3 widths.py 3 2 12000 0:1.2 1:1.3 2:1.2 ; box, samples, then model:factor, with 0 = first model, 1 = couplings from 1969, 2 = second model
import numpy as np, sys, width as w, echo as e, subprocess
from crystal import GROUP
A=e.osc(e.BEST)[0]; old=np.r_[-.51,-.38,np.zeros(len(e.sh)-2)]; M=(A,old,GROUP)
L,Lz,ns=sys.argv[1:4]
for a in sys.argv[4:]:
    m,sc=a.split(':'); m=int(m); d=[np.array([list(map(float,l.split())) for l in subprocess.run(['./spinning',L,Lz,str(m),sc,'1.65','1.40',ns,'5',str(x)],capture_output=True,text=True).stdout.split('\n') if l]) for x in (0,1)]
    r=[]
    for o,(c,t1,t2) in enumerate(((.1222,1.65,1.40),(.128,1.40,1.65))):
        t,G=w.exact(M[m]*float(sc),c,t1,t2); D=d[1][:,1+o]-d[0][:,1+o]; r+=[w.width(t,G),w.width(t,d[0][:,1+o]),w.width(t,d[1][:,1+o]),w.width(t,G+D)]
    print('model',m,'scale',sc,'111: formula %.0f, box without exchange %.0f, with %.0f, formula + difference %.0f ; 113: %.0f %.0f %.0f %.0f'%tuple(r),flush=True)
