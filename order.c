// Diluted ferromagnet with spins 1/2 on the lattice of cadmium, simulated by random permutations with weight 2 per cycle.
// Usage: ./order L p J1 J2 samples sweeps seed T1 T2 ...  (couplings S.S, energies in units of J)
// With SITES=1 in the environment, the occupied atoms of each sample are printed on the error output.
// Output: T, <m2>, <m4>, averages over samples, with errors for m2, for the magnetization m=M/n per occupied site.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
static uint64_t s[2];static inline uint64_t nx(){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double U(){return (nx()>>11)*0x1p-53;}
int main(int c,char**v){int L=atoi(v[1]);double p=atof(v[2]),J[2]={atof(v[3]),atof(v[4])};int ns=atoi(v[5]),sw=atoi(v[6]);s[0]=atoi(v[7])*0x9E3779B97F4A7C15ull+1;s[1]=88172645463325252ull;for(int i=0;i<50;i++)nx();
  int nT=c-8,N=2*L*L*L;int*id=malloc(N*4),*A=malloc(N*6*4),*Bt=malloc(N*6*4);char*ty=malloc(N*6);
  double*S2=calloc(nT,8),*S4=calloc(nT,8),*Q=calloc(nT,8),*En=calloc(nT,8);
  char*sp=malloc(N);int*pm=malloc(N*4),*nxt=malloc(N*4);
  #define ID(i,j,l,b) ((((((i)+L)%L)*L+((j)+L)%L)*L+((l)+L)%L)*2+(b))
  for(int q=0;q<ns;q++){int n=0,nb=0;for(int i=0;i<N;i++)id[i]=U()<p?n++:-1;if(n==0){q--;continue;}if(getenv("SITES")){for(int i=0;i<N;i++)fputc(id[i]<0?'0':'1',stderr);fputc('\n',stderr);}
    for(int i=0;i<L;i++)for(int j=0;j<L;j++)for(int l=0;l<L;l++)for(int b=0;b<2;b++){int u=id[ID(i,j,l,b)];if(u<0)continue;
      int w[6]={ID(i+1,j,l,b),ID(i,j+1,l,b),ID(i-1,j+1,l,b)};int m=3,t=0;
      for(int x=0;x<m;x++)if(id[w[x]]>=0){A[nb]=u;Bt[nb]=id[w[x]];ty[nb++]=0;}
      if(b==0)for(int up=0;up<2;up++){int z[3]={ID(i,j,l-up,1),ID(i-1,j,l-up,1),ID(i,j-1,l-up,1)};for(int x=0;x<3;x++)if(id[z[x]]>=0){A[nb]=u;Bt[nb]=id[z[x]];ty[nb++]=1;}}}
    double W=0,Jm=J[0]>J[1]?J[0]:J[1];W=nb*Jm/2; double f0=J[0]/Jm,f1=J[1]/Jm; // slots with thinning
    if(nb==0){q--;continue;}
    int LL=1000,no=0;int*op=malloc(LL*4);for(int i=0;i<LL;i++)op[i]=-1;for(int i=0;i<n;i++)sp[i]=nx()>>63;
    for(int it=0;it<nT;it++){double be=1/atof(v[8+it]);double a2=0,a4=0,ae=0;int th=sw/4;
      for(int k=0;k<sw+th;k++){for(int i=0;i<n;i++)pm[i]=i;
        for(int x=0;x<LL;x++){int o=op[x];if(o<0){int b=(int)(U()*nb);int i=A[b],j=Bt[b];if(sp[i]!=sp[j])continue;double f=ty[b]?f1:f0;if(U()*(LL-no)<be*W*f){op[x]=b;no++;int t=pm[i];pm[i]=pm[j];pm[j]=t;}}
          else{int i=A[o],j=Bt[o];if(sp[i]==sp[j]){double f=ty[o]?f1:f0;if(U()*be*W*f<LL-no+1){op[x]=-1;no--;continue;}}
            char t=sp[i];sp[i]=sp[j];sp[j]=t;int y=pm[i];pm[i]=pm[j];pm[j]=y;}}
        double c2=0,c4=0;for(int i=0;i<n;i++)nxt[i]=-1;
        for(int i=0;i<n;i++)if(nxt[i]<0){char z=nx()>>63;double l=0;int j=i;while(nxt[j]<0){nxt[j]=1;sp[j]=z;l++;j=pm[j];}c2+=l*l;c4+=l*l*l*l;}
        if(k>=th){double x=(double)n;a2+=c2/4/(x*x);a4+=(3*c2*c2-2*c4)/16/(x*x*x*x);ae+=no;}
        else if(no*1.3>LL){int M=no*1.5;op=realloc(op,M*4);for(int x=LL;x<M;x++)op[x]=-1;LL=M;
          for(int x=LL-1;x>0;x--){} }
      } a2/=sw;a4/=sw;S2[it]+=a2;S4[it]+=a4;Q[it]+=a2*a2;En[it]+=-ae/sw/be/n;}
    free(op);}
  for(int it=0;it<nT;it++){double m=S2[it]/ns;printf("%d %s %s %.6g %.6g %.2g %.5f\n",L,v[2],v[8+it],m,S4[it]/ns,sqrt(fabs(Q[it]/ns-m*m)/(ns>1?ns-1:1)),En[it]/ns);}}
