// Percolation of the occupied sites, with bonds open with probability q1 in the planes, and q2 between the planes.
// Usage: ./perc L p q1 q2 samples seed ; output: largest cluster / occupied, mean cluster size without the largest, mean of ln(n+1)/n per spin, wrapping ratio <s2^2>/<s2>^2
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint64_t s[2];static inline uint64_t nx(){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static double U(){return (nx()>>11)*0x1p-53;}
int*f;static int find(int x){while(f[x]!=x)x=f[x]=f[f[x]];return x;}
#define ID(i,j,l,b) ((((((i)+L)%L)*L+((j)+L)%L)*L+((l)+L)%L)*2+(b))
int main(int c,char**v){int L=atoi(v[1]);double p=atof(v[2]),q1=atof(v[3]),q2=atof(v[4]);int ns=atoi(v[5]);s[0]=atoi(v[6])*0x9E3779B97F4A7C15ull+1;s[1]=88172645463325252ull;for(int i=0;i<50;i++)nx();
  int N=2*L*L*L;f=malloc(N*4);int*z=malloc(N*4);double A=0,B=0,C=0,D=0,E=0;
  for(int q=0;q<ns;q++){int n=0;for(int i=0;i<N;i++){f[i]=U()<p?i:-1;n+=f[i]>=0;z[i]=0;}
    for(int i=0;i<L;i++)for(int j=0;j<L;j++)for(int l=0;l<L;l++)for(int b=0;b<2;b++){int u=ID(i,j,l,b);if(f[u]<0)continue;
      int w[3]={ID(i+1,j,l,b),ID(i,j+1,l,b),ID(i-1,j+1,l,b)};for(int x=0;x<3;x++)if(f[w[x]]>=0&&U()<q1){int g=find(u),h=find(w[x]);if(g!=h)f[g]=h;}
      if(b==0)for(int up=0;up<2;up++){int t[3]={ID(i,j,l-up,1),ID(i-1,j,l-up,1),ID(i,j-1,l-up,1)};for(int x=0;x<3;x++)if(f[t[x]]>=0&&U()<q2){int g=find(u),h=find(t[x]);if(g!=h)f[g]=h;}}}
    for(int i=0;i<N;i++)if(f[i]>=0)z[find(i)]++; double m=0,x2=0,e=0;for(int i=0;i<N;i++){if(z[i]>m)m=z[i];x2+=(double)z[i]*z[i];if(z[i])e+=log(z[i]+1.);}
    A+=m/n;B+=(x2-m*m)/n;C+=e/n;D+=x2/n/n;E+=x2*x2/n/n/n/n;}
  printf("%d %g %g %g largest %.4f mean %.3f ln %.4f s2 %.6g ratio %.4f\n",L,p,q1,q2,A/ns,B/ns,C/ns,D/ns,E/ns/(D/ns)/(D/ns));}
