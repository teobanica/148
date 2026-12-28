// 4-state Potts model on the occupied atoms of the crystal, by cluster updates: bonds open with probability 1-exp(-1/T), and 1-exp(-r/T) between planes.
// Usage: ./potts L p r samples sweeps seed T1 T2 ... (T in units of |J1|) ; output L, p, T, <sum c^2>/n^2, ratio <m4>/<m2>^2, error of the first number
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s0=88172645463325252ull; static inline double U(){s0^=s0<<13;s0^=s0>>7;s0^=s0<<17;return (s0>>11)*0x1p-53;}
static int*par; static int f(int x){while(par[x]!=x){par[x]=par[par[x]];x=par[x];}return x;}
int main(int ac,char**v){int L=atoi(v[1]);double p=atof(v[2]),r=atof(v[3]);int ns=atoi(v[4]),sw=atoi(v[5]);s0^=(uint64_t)atoi(v[6])*0x9E3779B97F4A7C15ull;for(int i=0;i<20;i++)U();
 int N=2*L*L*L;int*id=malloc(4*N),*b=malloc(4*2*N*9),*sz=malloc(4*N),*col=malloc(4*N),*nc=malloc(4*N);char*ty=malloc(N*9);par=malloc(4*N);char*q=malloc(N);
 #define S(i,j,k,s) (2*((((i)+L)%L*L+((j)+L)%L)*L+((k)+L)%L)+(s))
 for(int t=7;t<ac;t++){double T=atof(v[t]),P1=1-exp(-1/T),P2=1-exp(-r/T),A2=0,A4=0,AA=0;
  for(int z=0;z<ns;z++){int n=0,m=0;for(int i=0;i<N;i++)id[i]=U()<p?n++:-1;if(n<2){z--;continue;}
   for(int i=0;i<L;i++)for(int j=0;j<L;j++)for(int k=0;k<L;k++)for(int s=0;s<2;s++){int x=id[S(i,j,k,s)];if(x<0)continue;
     int y[9],w[9],c=0;y[c]=S(i+1,j,k,s);w[c++]=0;y[c]=S(i,j+1,k,s);w[c++]=0;y[c]=S(i-1,j+1,k,s);w[c++]=0;
     if(s==1)for(int d=0;d<2;d++){y[c]=S(i,j,k+d,0);w[c++]=1;y[c]=S(i+1,j,k+d,0);w[c++]=1;y[c]=S(i,j+1,k+d,0);w[c++]=1;if(d==0){}}
     else c=3; // 3 bonds in the plane for each atom, and 6 between planes for the atoms of type 1
     for(int e=0;e<(s?9:3)&&e<c;e++){int g=id[y[e]];if(g>=0){b[2*m]=x;b[2*m+1]=g;ty[m++]=w[e];}}}
   for(int i=0;i<n;i++)q[i]=0;double a2=0,a4=0;
   for(int it=0;it<sw+sw/4;it++){for(int i=0;i<n;i++)par[i]=i;
     for(int e=0;e<m;e++){int x=b[2*e],y=b[2*e+1];if(q[x]==q[y]&&U()<(ty[e]?P2:P1)){x=f(x);y=f(y);if(x!=y)par[x]=y;}}
     for(int i=0;i<n;i++){sz[i]=0;nc[i]=U()*4;}for(int i=0;i<n;i++){int x=f(i);sz[x]++;q[i]=nc[x];}
     if(it>=sw/4){double c2=0,c4=0;for(int i=0;i<n;i++){double c=sz[i]/(double)n;c2+=c*c;c4+=c*c*c*c;}a2+=c2;a4+=c2*c2+2./3*(c2*c2-c4);}}
   a2/=sw;a4/=sw;A2+=a2;A4+=a4;AA+=a2*a2;}
  A2/=ns;A4/=ns;AA/=ns;printf("%d %g %g %.5f %.4f %.5f\n",L,p,T,A2,A4/A2/A2,ns>1?sqrt(fabs(AA-A2*A2)/(ns-1)):0);fflush(stdout);}}
