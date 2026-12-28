# free magnons against the random permutations, for the same samples: average of the square of the total Sz, divided by the square of the number of spins, times 1000
# usage: python3 magnon_check.py L p file1 file2, the files being obtained with SITES=1 ./order L p 1 .9 samples sweeps seed T1 T2 T3 >file1 2>file2
import sys,numpy as np, magnons as g
L=int(sys.argv[1]); R=[l.split() for l in open(sys.argv[3])]; T=[float(x[2]) for x in R]
X=np.array([g.square(L,.9,T,np.array(list(l.strip()))=='1') for l in open(sys.argv[4])])*1000
for q,t in enumerate(T): print(sys.argv[2],t,'permutations %.1f, free magnons %.1f'%(1000*float(R[q][3]),X[:,q].mean()))
