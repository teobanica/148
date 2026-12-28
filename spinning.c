// The resonance line of the rotated samples, for all the spins of random samples: like spins with J S.S, different isotopes with J SzSz, and each spin relaxed by random rotations.
// Usage: ./spinning L Lz model scale T111 T113 samples seed exchange ; exchange 0: without the flips of like spins ; output: t in ms, and the signals of the isotopes 111, 113
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <stdint.h>
#include <string.h>
typedef float complex C; static uint64_t s0=88172645463325252ull; static inline double U(){s0^=s0<<13;s0^=s0>>7;s0^=s0<<17;return (s0>>11)*0x1p-53;}
static double a=2.973,c,kF; static double F(double x){return (x*cos(x)-sin(x))/(x*x*x*x);}
static double J_(int m,double r){double k=2*kF*1.038,A=.374/fabs(F(2*kF*a));if(m==0)return r<20?A*F(k*r)*exp(-(r-a)/18.36):0;
  int s=r<3.1?0:r<3.4?1:r<4.6?2:r<5.2?3:r<5.4?4:5;double u[2][6]={{-.51,-.38,0,0,0,0},{.5403,-.2714,-.2714,.0911,.0911,0}};return u[m-1][s];}
int main(int ac,char**v){int L=atoi(v[1]),Lz=atoi(v[2]),mod=atoi(v[3]);double sc=atof(v[4]),T1[2]={atof(v[5]),atof(v[6])};int ns=atoi(v[7]);s0^=(uint64_t)atoi(v[8])*0x9E3779B97F4A7C15ull;for(int i=0;i<20;i++)U();int ex=atoi(v[9]);
  c=1.864*a;kF=cbrt(3*M_PI*M_PI*2/(sqrt(3)/4*a*a*c));int sites=2*L*L*Lz,nt=120;double dt=.05,G[2][121]={{0}},N0[2]={0},g=.6223/.5949;
  for(int q=0;q<ns;){double X[24][3];int ty[24],n=0;for(int s=0;s<sites;s++){double u=U();if(u>=.2502)continue;if(n==22){n=99;break;}int b=s&1,l=(s>>1)%Lz,j=(s>>1)/Lz%L,h=(s>>1)/Lz/L;ty[n]=u<.1280?0:1;X[n][0]=a*(h+j/2.)+b*a/2;X[n][1]=a*sqrt(3)/2*j+b*a/2/sqrt(3);X[n][2]=c*l+b*c/2;n++;}
    if(n==99||n<2)continue;q++;size_t dim=(size_t)1<<n;C*A[3]={malloc(dim*sizeof(C)),calloc(dim,sizeof(C)),calloc(dim,sizeof(C))},*ph=malloc(dim*sizeof(C));double J[24][24];
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){J[i][j]=0;for(int x=-2;x<3;x++)for(int y=-2;y<3;y++)for(int z=-2;z<3;z++){double e0=X[i][0]-X[j][0]+a*L*(x+y/2.),e1=X[i][1]-X[j][1]+a*L*sqrt(3)/2*y,e2=X[i][2]-X[j][2]+c*Lz*z,r=sqrt(e0*e0+e1*e1+e2*e2);if(r<9.5)J[i][j]+=J_(mod,r);}J[i][j]*=sc*pow(g,ty[i]+ty[j])*2*M_PI;}
    double nn=0;for(size_t s=0;s<dim;s++){double u=sqrt(-log(1-U())),f=2*M_PI*U();A[0][s]=u*cos(f)+I*u*sin(f);nn+=u*u;}
    for(size_t s=0;s<dim;s++)for(int i=0;i<n;i++)if(!(s>>i&1))A[1+ty[i]][s|(size_t)1<<i]+=A[0][s]; // lowering operator, bit 1 = down
    for(size_t s=0;s<dim;s++){double e=0;for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(ex||ty[i]!=ty[j])e+=J[i][j]/4*(((s>>i^s>>j)&1)?-1:1);ph[s]=cexpf(-I*e*dt/2);}
    double w=1/nn;
    for(int t=0;t<=nt;t++){double S[2]={0};for(int i=0;i<n;i++){C*o=A[1+ty[i]];double z=0;size_t P=(size_t)1<<i;for(size_t u=0;u<dim;u+=2*P)for(size_t x=u;x<u+P;x++)z+=crealf(conjf(A[0][x])*o[x+P]);S[ty[i]]+=z;}for(int o=0;o<2;o++){G[o][t]+=S[o]*w;if(t==0)N0[o]+=S[o]*w;}
      for(int k=0;k<3;k++)for(size_t s=0;s<dim;s++)A[k][s]*=ph[s];
      if(ex)for(int o=0;o<2;o++)for(int i=0;i<n;i++)for(int j=0;j<i;j++){int i1=o?n-1-j:i,j1=o?n-1-i:j;if(ty[i1]!=ty[j1]||J[i1][j1]==0)continue;double f=J[i1][j1]/2*dt/2;float co=cos(f),si=sin(f);size_t P=(size_t)1<<i1,Q=(size_t)1<<j1; // exp(-i f (flip))
          for(int k=0;k<3;k++)for(size_t u=0;u<dim;u+=2*P)for(size_t z=u;z<u+P;z+=2*Q){C*y1=A[k]+z+Q,*y2=A[k]+z+P;for(size_t s=0;s<Q;s++){C p1=y1[s],p2=y2[s];y1[s]=co*p1-I*si*p2;y2[s]=co*p2-I*si*p1;}}}
      for(int k=0;k<3;k++)for(size_t s=0;s<dim;s++)A[k][s]*=ph[s];
      for(int i=0;i<n;i++)if(U()<1-exp(-dt/T1[ty[i]])){double z=2*U()-1,f1=2*M_PI*U(),f2=2*M_PI*U();C al=sqrt((1+z)/2)*cexp(I*f1),be=sqrt((1-z)/2)*cexp(I*f2);size_t P=(size_t)1<<i; // random rotation
        for(int k=0;k<3;k++)for(size_t u=0;u<dim;u+=2*P)for(size_t s=u;s<u+P;s++){C p1=A[k][s],p2=A[k][s+P];A[k][s]=al*p1-conjf(be)*p2;A[k][s+P]=be*p1+conjf(al)*p2;}}}
    free(A[0]);free(A[1]);free(A[2]);free(ph);}
  for(int t=0;t<=nt;t++)printf("%.3f %.5f %.5f\n",t*dt,G[0][t]/N0[0],G[1][t]/N0[1]);}
