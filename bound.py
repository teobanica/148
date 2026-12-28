# temperature below which the site-bond percolation starts, in units of J1, with J2/J1=.9
import subprocess, numpy as np
from math import exp
def s2(L,p,T,n):
    w=subprocess.run(['./perc',str(L),str(p),str(1-exp(-1/T)),str(1-exp(-.9/T)),str(n),'7'],capture_output=True,text=True).stdout.split(); return float(w[11])*L**1.044, float(w[13])
for p in (1,.7,.5,.35,.25,.22):
    lo,hi=.05,12*p
    for _ in range(11):
        T=(lo+hi)/2; a,b=s2(16,p,T,400)[0],s2(32,p,T,60)[0]
        if b>a: lo=T
        else: hi=T
    print(p,'bound',round((lo+hi)/2,3),'mean field',round(p*6*1.9/4,3),flush=True)
