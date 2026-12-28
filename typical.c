// Entropy of random samples of quantum spins 1/2 with all the forces, by the Lanczos method with random vectors.
// Usage: ./typical L1 L2 Lz n samples vectors seed ; n spins in a periodic box of L1 x L2 x Lz cells ; output for each T (nK): entropy per spin, the part coming from the pairs, and the triangle sum
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <stdint.h>
#include <string.h>
typedef float complex C; static uint64_t s0=88172645463325252ull; static inline double U(){s0^=s0<<13;s0^=s0>>7;s0^=s0<<17;return (s0>>11)*0x1p-53;}
static double a=2.973,c,kF; static double F(double x){return (x*cos(x)-sin(x))/(x*x*x*x);}
static int n; static double M[32][32][3][3]; static float*D; static size_t dim;
static void apply(const C*x,C*y){ // y = H x
  for(size_t s=0;s<dim;s++)y[s]=D[s]*x[s];
  for(int i=0;i<n;i++)for(int j=0;j<i;j++){double(*m)[3]=M[i][j];size_t A=(size_t)1<<i,B=(size_t)1<<j; // sites i>j, bit 0 = up
    float pm=(m[0][0]+m[1][1])/4; C pp=(m[0][0]-m[1][1]-2*I*m[0][1])/4; // <up up|H|down down>
    for(size_t u=0;u<dim;u+=2*A)for(size_t w=u;w<u+A;w+=2*B){const C*x0=x+w,*x1=x+w+B,*x2=x+w+A,*x3=x+w+A+B;C*y0=y+w,*y1=y+w+B,*y2=y+w+A,*y3=y+w+A+B;C pc=conjf(pp);
      for(size_t s=0;s<B;s++){y1[s]+=pm*x2[s];y2[s]+=pm*x1[s];y0[s]+=pp*x3[s];y3[s]+=pc*x0[s];}}}
  for(int i=0;i<n;i++){size_t A=(size_t)1<<i;int h=n/2;size_t nl=(size_t)1<<h,nh=dim>>h;static C fl[1<<12],fh[1<<14]; // flips of one spin
    for(size_t s=0;s<nl;s++){fl[s]=0;for(int j=0;j<h;j++)if(j!=i)fl[s]+=(M[i][j][0][2]-I*M[i][j][1][2])/4*((s>>j&1)?-1:1);}
    for(size_t s=0;s<nh;s++){fh[s]=0;for(int j=h;j<n;j++)if(j!=i)fh[s]+=(M[i][j][0][2]-I*M[i][j][1][2])/4*((s>>(j-h)&1)?-1:1);}
    for(size_t u=0;u<dim;u+=2*A)for(size_t s=u;s<u+A;s++){C f=fl[s&(nl-1)]+fh[s>>h];y[s]+=f*x[s+A];y[s+A]+=conjf(f)*x[s];}}}
static void tql(int m,double*d,double*e,double*z){ // eigenvalues of a tridiagonal matrix, and first components of the eigenvectors
  for(int i=0;i<m;i++)z[i]=i==0;e[m-1]=0;for(int l=0;l<m;l++){int k;for(int it=0;it<200;it++){for(k=l;k<m-1;k++)if(fabs(e[k])<=1e-15*(fabs(d[k])+fabs(d[k+1])))break;if(k==l)break;
    double g=(d[l+1]-d[l])/(2*e[l]),r=hypot(g,1);g=d[k]-d[l]+e[l]/(g+copysign(r,g));double s=1,cc=1,p=0;int i;for(i=k-1;i>=l;i--){double f=s*e[i],b=cc*e[i];e[i+1]=r=hypot(f,g);if(r==0){d[i+1]-=p;e[k]=0;break;}s=f/r;cc=g/r;g=d[i+1]-p;r=(d[i]-g)*s+2*cc*b;d[i+1]=g+(p=s*r);g=cc*r-b;double t=z[i+1];z[i+1]=s*z[i]+cc*t;z[i]=cc*z[i]-s*t;}if(r==0&&i>=l)continue;d[l]-=p;e[l]=g;e[k]=0;}}}
int main(int ac,char**v){int L=atoi(v[1]),L2=atoi(v[2]),Lz=atoi(v[3]);n=atoi(v[4]);int ns=atoi(v[5]),nv=atoi(v[6]);s0^=(uint64_t)atoi(v[7])*0x9E3779B97F4A7C15ull;for(int i=0;i<20;i++)U();
  int nT=16;double Te[16]={5,6,7,8,10,12,14,16,18,20,25,30,40,50,70,100};
  c=1.864*a;kF=cbrt(3*M_PI*M_PI*2/(sqrt(3)/4*a*a*c));double k=2*kF*1.038,A=.374/fabs(F(2*kF*a)),nK=47.9924;dim=(size_t)1<<n;int m=60;
  C*x=malloc(dim*sizeof(C)),*y=malloc(dim*sizeof(C)),*z=malloc(dim*sizeof(C));D=malloc(dim*4);int sites=2*L*L2*Lz;double sS[16]={0},s2[16]={0},sP[16]={0},sR[16]={0},sr2[16]={0},tri=0;
  for(int q=0;q<ns;q++){double X[32][3];int used[4096]={0};for(int i=0;i<n;i++){int s;do s=U()*sites;while(used[s]);used[s]=1;int b=s&1,l=(s>>1)%Lz,j=(s>>1)/Lz%L2,g=(s>>1)/Lz/L2;X[i][0]=a*(g+j/2.)+b*a/2;X[i][1]=a*sqrt(3)/2*j+b*a/2/sqrt(3);X[i][2]=c*l+b*c/2;}
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){double best=1e9,d[3];for(int g=-2;g<3;g++)for(int h=-2;h<3;h++)for(int l=-1;l<2;l++){double e[3]={X[i][0]-X[j][0]+a*(L*g+L2*h/2.),X[i][1]-X[j][1]+a*L2*sqrt(3)/2*h,X[i][2]-X[j][2]+c*Lz*l};double r=e[0]*e[0]+e[1]*e[1]+e[2]*e[2];if(r<best-1e-9){best=r;memcpy(d,e,24);}}
      double r=sqrt(best),J=A*F(k*r)*exp(-(r-a)/18.36)*nK,B=.2074*pow(a/r,3)*nK;for(int g=0;g<3;g++)for(int h=0;h<3;h++)M[i][j][g][h]=M[j][i][g][h]=(g==h?J+B:0)-3*B*d[g]*d[h]/best;}
    double pr[16]={0},t3=0;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){double tr=M[i][j][0][0]+M[i][j][1][1]+M[i][j][2][2],J=tr/3,t2=0;for(int g=0;g<3;g++)for(int h=0;h<3;h++)t2+=M[i][j][g][h]*M[i][j][g][h];double B=sqrt(fmax(0,(t2-3*J*J)/6));
      double E[4]={-.75*J,.25*J-.5*B,.25*J+B,.25*J-.5*B};for(int u=0;u<nT;u++){double Z=0,Eb=0;for(int g=0;g<4;g++){double w=exp(-E[g]/Te[u]);Z+=w;Eb+=w*E[g];}pr[u]+=(log(Z/4)+Eb/Z/Te[u])/n;}
      for(int l=0;l<j;l++)for(int g=0;g<3;g++)for(int h=0;h<3;h++)for(int o=0;o<3;o++)t3+=M[i][j][g][h]*M[j][l][h][o]*M[l][i][o][g];}
    tri+=t3*3/32/n;
    for(size_t s=0;s<dim;s++){double e=0;for(int i=0;i<n;i++)for(int j=0;j<i;j++)e+=M[i][j][2][2]/4*(((s>>i^s>>j)&1)?-1:1);D[s]=e;}
    double Z[16]={0},En[16]={0},E0=0;
    for(int r=0;r<nv;r++){double N=0;for(size_t s=0;s<dim;s++){double u=sqrt(-log(1-U())),f=2*M_PI*U();x[s]=u*cos(f)+I*u*sin(f);N+=u*u;}float g=1/sqrt(N);for(size_t s=0;s<dim;s++){x[s]*=g;z[s]=0;}
      double d[64],e[64],w[64],b=0;int mm=m;for(int t=0;t<m;t++){apply(x,y);double al=0;for(size_t s=0;s<dim;s++)al+=crealf(conjf(x[s])*y[s]);d[t]=al;double nn=0;float A0=al,B0=b;for(size_t s=0;s<dim;s++){y[s]-=A0*x[s]+B0*z[s];nn+=crealf(y[s])*crealf(y[s])+cimagf(y[s])*cimagf(y[s]);}b=sqrt(nn);e[t]=b;if(b<1e-5){mm=t+1;break;}float g=1/b;C*o=z;z=x;x=y;y=o;for(size_t s=0;s<dim;s++)x[s]*=g;}
      tql(mm,d,e,w);if(r==0){E0=1e9;for(int t=0;t<mm;t++)if(d[t]<E0)E0=d[t];}
      for(int u=0;u<nT;u++)for(int t=0;t<mm;t++){double q=w[t]*w[t]*exp(-(d[t]-E0)/Te[u]);Z[u]+=q/nv;En[u]+=q*d[t]/nv;}}
    for(int u=0;u<nT;u++){double S=(n*log(2)+log(Z[u])-E0/Te[u]+En[u]/Z[u]/Te[u])/n;sS[u]+=S;s2[u]+=S*S;sP[u]+=pr[u];double R=S-pr[u];sR[u]+=R;sr2[u]+=R*R;}}
  printf("# n %d box %d %d %d samples %d, triangles %.1f (infinite crystal: %.1f)\n",n,L,L2,Lz,ns,tri/ns,-1625.);
  for(int u=0;u<nT;u++){double S=sS[u]/ns,R=sR[u]/ns;printf("%d %g S %.5f +- %.5f pairs %.5f rest %.5f +- %.5f\n",n,Te[u],S,sqrt(fabs(s2[u]/ns-S*S)/ns),sP[u]/ns,R,sqrt(fabs(sr2[u]/ns-R*R)/ns));}}
