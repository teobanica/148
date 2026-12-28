// Classical spins, unit vectors on the occupied atoms of a periodic box, with the couplings from a table made by ewald.py; copies at several temperatures, which are exchanged.
// Usage: ./classical L Lz p table sweeps samples seed Tmin Tmax copies ; output for each T: <m2>, <m4>/<m2>^2, error of m2, <m_q^2> for the smallest wave ; then the state of minimal energy, its magnetization, and the sum of the squares of its overlaps with the 3 stripes
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
static uint64_t s0=88172645463325252ull; static inline double U(){s0^=s0<<13;s0^=s0>>7;s0^=s0<<17;return (s0>>11)*0x1p-53;}
static int n; static float*T[9];
static void field(const float*S,int i,double*h){float a=0,b=0,c=0;const float*x=S,*y=S+n,*z=S+2*n;const float*t[9];for(int k=0;k<9;k++)t[k]=T[k]+(size_t)i*n;
  for(int j=0;j<n;j++){a+=t[0][j]*x[j]+t[1][j]*y[j]+t[2][j]*z[j];b+=t[3][j]*x[j]+t[4][j]*y[j]+t[5][j]*z[j];c+=t[6][j]*x[j]+t[7][j]*y[j]+t[8][j]*z[j];}h[0]=-a;h[1]=-b;h[2]=-c;}
static double sweep(float*S,double T0){double e=0;for(int i=0;i<n;i++){double h[3];field(S,i,h);double r=sqrt(h[0]*h[0]+h[1]*h[1]+h[2]*h[2]),z[3],s[3];if(r<1e-7){if(T0<=0)continue;double u=2*U()-1,g=sqrt(1-u*u),f=2*M_PI*U();S[i]=g*cos(f);S[n+i]=g*sin(f);S[2*n+i]=u;continue;}for(int y=0;y<3;y++)z[y]=h[y]/r;
   if(T0<=0){for(int y=0;y<3;y++)s[y]=z[y];}
   else{double x=r/T0,u=1+log(U()*(1-exp(-2*x))+exp(-2*x)+1e-300)/x;if(u<-1)u=-1;double f=2*M_PI*U(),g=sqrt(fmax(0,1-u*u)),w[3]={fabs(z[0])<.6,0,0};if(w[0]==0)w[1]=1;double pr=w[0]*z[0]+w[1]*z[1],nn=0;for(int y=0;y<3;y++){w[y]-=pr*z[y];nn+=w[y]*w[y];}nn=sqrt(nn);for(int y=0;y<3;y++)w[y]/=nn;
     double t2[3]={z[1]*w[2]-z[2]*w[1],z[2]*w[0]-z[0]*w[2],z[0]*w[1]-z[1]*w[0]};for(int y=0;y<3;y++)s[y]=u*z[y]+g*(cos(f)*w[y]+sin(f)*t2[y]);}
   S[i]=s[0];S[n+i]=s[1];S[2*n+i]=s[2];}
  for(int i=0;i<n;i++){double h[3];field(S,i,h);e-=(h[0]*S[i]+h[1]*S[n+i]+h[2]*S[2*n+i])/2;}return e;}
int main(int ac,char**v){int L=atoi(v[1]),Lz=atoi(v[2]);double p=atof(v[3]);int sw=atoi(v[5]),ns=atoi(v[6]);s0^=(uint64_t)atoi(v[7])*0x9E3779B97F4A7C15ull;for(int i=0;i<20;i++)U();
 double lo=atof(v[8]),hi=atof(v[9]);int nT=atoi(v[10]),M=L*L*Lz;float*tb=malloc(2*M*9*4);FILE*f=fopen(v[4],"r");for(int i=0;i<2*M*9;i++)if(fscanf(f,"%f",tb+i)!=1)return 1;fclose(f);
 double Te[64],M2[64]={0},M4[64]={0},MM[64]={0},MQ[64]={0},em=0,mm=0,qm=0,ex=0,um=0,uu=0,in=0;for(int k=0;k<nT;k++)Te[k]=nT>1?lo*pow(hi/lo,k/(nT-1.)):lo;
 for(int q=0;q<ns;q++){n=0;static int X[20000][4];for(int i=0;i<L;i++)for(int j=0;j<L;j++)for(int l=0;l<Lz;l++)for(int b=0;b<2;b++)if(U()<p){int x[4]={i,j,l,b};memcpy(X[n++],x,16);}
  for(int k=0;k<9;k++)T[k]=malloc((size_t)n*n*4);
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){int*x=X[i],*y=X[j];if(x[3]==1&&y[3]==0){int*t=x;x=y;y=t;}int d0=(y[0]-x[0]+L)%L,d1=(y[1]-x[1]+L)%L,d2=(y[2]-x[2]+Lz)%Lz,s=x[3]!=y[3];float*t=tb+9*(s*M+(d0*L+d1)*Lz+d2);for(int k=0;k<9;k++)T[k][(size_t)i*n+j]=i==j?0:t[k];}
  float*S=malloc(nT*3*n*4);int ord[64];double E[64],a2[64]={0},a4[64]={0},aq[64]={0};for(int k=0;k<nT;k++)ord[k]=k;
  for(int k=0;k<nT;k++)for(int i=0;i<n;i++){double z=2*U()-1,g=sqrt(1-z*z),h=2*M_PI*U();S[(3*k)*n+i]=g*cos(h);S[(3*k+1)*n+i]=g*sin(h);S[(3*k+2)*n+i]=z;}
  double be=1e9,bm=0,bq=0,bu=0;float*W=malloc(3*n*4);
  for(int it=0;it<sw+sw/2;it++){for(int k=0;k<nT;k++)E[k]=sweep(S+3*n*ord[k],Te[k]);
   for(int k=it&1;k+1<nT;k+=2)if(U()<exp((1/Te[k]-1/Te[k+1])*(E[k]-E[k+1]))){int t=ord[k];ord[k]=ord[k+1];ord[k+1]=t;double z=E[k];E[k]=E[k+1];E[k+1]=z;if(k==0)ex++;}
   if(it>=sw/2)for(int k=0;k<nT;k++){float*s=S+3*n*ord[k];double m=0,mq=0;for(int x=0;x<3;x++){double a=0,c[3]={0},d[3]={0};for(int i=0;i<n;i++)a+=s[x*n+i];m+=a*a;
       if(it%4==0){for(int g=0;g<3;g++){for(int i=0;i<n;i++){double ph=2*M_PI*(g<2?(X[i][g]+X[i][3]/3.)/L:(X[i][2]+X[i][3]*.5)/Lz);c[g]+=s[x*n+i]*cos(ph);d[g]+=s[x*n+i]*sin(ph);}mq+=(c[g]*c[g]+d[g]*d[g])/3;}}}
       m/=(double)n*n;a2[k]+=m;a4[k]+=m*m;if(it%4==0)aq[k]+=mq*4/n/n;}
   if(it>=sw/2&&it%(sw/10)==0){memcpy(W,S+3*n*ord[0],12*n);double e=0,eo=1e9;for(int z=0;z<3000;z++){e=sweep(W,0);if(fabs(e-eo)<1e-7*n)break;eo=e;}if(e<be){be=e;double m=0;bq=0;for(int x=0;x<3;x++){double a=0;for(int i=0;i<n;i++)a+=W[x*n+i];m+=a*a;}bm=sqrt(m)/n;double o[3]={0};for(int i=0;i<n;i++){int*g=X[i];double q=sqrt(3)/2;o[0]+=((g[1]+g[3])&1?-1:1)*W[i];o[1]+=((g[0]+g[3])&1?-1:1)*(W[i]/2+q*W[n+i]);o[2]+=((g[0]+g[1])&1?-1:1)*(W[i]/2-q*W[n+i]);}bu=(o[0]*o[0]+o[1]*o[1]+o[2]*o[2])/n/n;}}}
  for(int k=0;k<nT;k++){a2[k]/=sw;a4[k]/=sw;aq[k]/=sw;M2[k]+=a2[k];M4[k]+=a4[k];MM[k]+=a2[k]*a2[k];MQ[k]+=aq[k];}em+=be/n;um+=bu;uu+=bu*bu;in+=1./n;mm+=bm;qm+=bm*bm;for(int k=0;k<9;k++)free(T[k]);free(S);free(W);}
 for(int k=0;k<nT;k++){double m=M2[k]/ns;printf("%d %d %g T %.4f m2 %.5f ratio %.4f err %.5f mq2 %.5f\n",L,Lz,p,Te[k],m,M4[k]/ns/m/m,sqrt(fabs(MM[k]/ns-m*m)/(ns>1?ns-1:1)),MQ[k]/ns);}
 printf("# minimal energy per spin %.4f, magnetization %.3f +- %.3f, exchange rate %.2f\n",em/ns,mm/ns,sqrt(fabs(qm/ns-mm*mm/ns/ns)/(ns>1?ns-1:1)),ex/ns/sw/1.5*2); printf("# stripes: %.4f +- %.4f, random spins would give %.4f\n",um/ns,sqrt(fabs(uu/ns-um*um/ns/ns)/(ns>1?ns-1:1)),in/ns);}
