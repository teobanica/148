# coordinates for the pictures
import numpy as np, echo as e, line, sys
def pts(x,y): return ' '.join('(%.2f,%.2f)'%q for q in zip(x,y))
t=np.linspace(0,5.4,37)
print('echo, new:',pts(2*t,6+2*np.log10(e.E(e.osc(e.BEST)[0],e.B0,t)))); print('echo, 1969:',pts(2*t,6+2*np.log10(e.E(e.Z(-.51,-.38),-.21,t))))
print('echo, measured:',pts(2*e.t,6+2*e.lE).replace(' ',','))
g=line.g; f=np.arange(0,1.21,.05)
for n,T in (('with lifetimes',(1.65,1.40)),('without',(1e6,1e6))):
    L=line.width(1.2*line.J0,.1234,T[0]if T[0]<9 else 20,T[1],g)[1]; L=np.interp(f,np.linspace(0,2,4001),L); print('line,',n,':',pts(np.r_[-f[:0:-1],f]*3.3,3.5*np.r_[L[:0:-1],L]))
rng=np.random.default_rng(12); nx,ny=26,9; occ=rng.random((nx,ny))<.25 # islands in one plane
X=lambda i,j:((i+j/2-ny/2*0)*.5,j*.433); S=[(i,j) for i in range(-ny//2,nx) for j in range(ny) if 0<=i+j/2<=nx-5]; O={s for s in S if rng.random()<.25}
nb=((1,0),(0,1),(-1,1)); print('sites',','.join('(%.2f,%.2f)'%X(*s) for s in S if s not in O)); print('spins',','.join('(%.2f,%.2f)'%X(*s) for s in S if s in O))
print('bonds',' '.join('(%.2f,%.2f)--(%.2f,%.2f)'%(X(*s)+X(s[0]+a,s[1]+b)) for s in S if s in O for a,b in nb if (s[0]+a,s[1]+b) in O))
