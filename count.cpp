// Cumulants of the energy of diluted spins 1/2 on the lattice of cadmium, by counting connected sets of bonds.
// H = J1*sum S.S (6 neighbors in the planes) + J2*sum S.S (6 between the planes) + J3*sum S.S (next 6), each site occupied with probability p.
// Usage: ./count order types, with types=2 or 3.
// Output: order, powers of J1,J2,J3,p, coefficient in the cumulant, and coefficient of h^2/2 in the cumulant with a field.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <map>
#include <unordered_map>
#include <algorithm>
#include <string>
using namespace std;
const int B=32; int ORD,TY;
struct V{int i,j,l,s;}; // cell and sublattice
static int id(int i,int j,int l,int s){return ((i*B+j)*B+l)*2+s;}
vector<int> nb[2],tb[2];  // neighbor offsets, from sublattice 0 and 1
struct D{double a,b;};
static D mul(D x,D y){return {x.a*y.a,x.a*y.b+x.b*y.a};}
static D tuple_(int n,const int (*p)[2],int m){ // cumulant of an ordered sequence of swaps, divided by 2^n
  static D w[256],k[256]; static unsigned char q[256][16]; for(int i=0;i<m;i++)q[0][i]=i; w[0]={1,0};
  for(int S=1;S<(1<<n);S++){int h=31-__builtin_clz(S),R=S^(1<<h);memcpy(q[S],q[R],m);swap(q[S][p[h][0]],q[S][p[h][1]]);
    int seen=0;double a=1,b=0;for(int i=0;i<m;i++)if(!(seen>>i&1)){int l=0,j=i;while(!(seen>>j&1)){seen|=1<<j;j=q[S][j];l++;}a/=(1<<(l-1));b+=l*(l-1);} w[S]={a,a*b};}
  for(int S=1;S<(1<<n);S++){int f=S&-S,R=S^f;D x=w[S];if(R)for(int T=(R-1)&R;;T=(T-1)&R){D y=mul(k[T|f],w[R^T]);x.a-=y.a;x.b-=y.b;if(!T)break;}k[S]=x;}
  return k[(1<<n)-1];}
vector<vector<int>> comps[9];
static void mk(int k){vector<int> m(k,1);while(1){int s=0;for(int x:m)s+=x;if(s<=ORD)comps[k].push_back(m);int i=0;while(i<k){m[i]++;int t=0;for(int x:m)t+=x;if(t<=ORD)break;m[i]=1;i++;}if(i==k)break;}}
static D val(const vector<int>&mu,const int (*e)[2],int m){ // sum over all distinct orders of the multiset
  vector<int> s;for(size_t i=0;i<mu.size();i++)for(int j=0;j<mu[i];j++)s.push_back(i); int n=s.size();D r={0,0};
  // cyclic invariance: first letter 0, weight n/mu0
  vector<int> t(s.begin()+1,s.end());int p[8][2];do{p[0][0]=e[0][0];p[0][1]=e[0][1];for(int i=1;i<n;i++){p[i][0]=e[t[i-1]][0];p[i][1]=e[t[i-1]][1];}D x=tuple_(n,p,m);r.a+=x.a;r.b+=x.b;}while(next_permutation(t.begin(),t.end()));
  double f=(double)n/mu[0]/(1<<n);r.a*=f;r.b*=f;return r;}
unordered_map<string,vector<D>> tab; map<vector<int>,D> res;
int eu[8],ev[8],et[8];
static uint64_t mx(uint64_t x){x^=x>>32;x*=0xd6e8feb86659fd93ull;x^=x>>32;x*=0xd6e8feb86659fd93ull;x^=x>>32;return x;}
static void eval_(int k,double wt){
  int si[16],m=0,a[8],b[8];auto lab=[&](int s){for(int i=0;i<m;i++)if(si[i]==s)return i;si[m]=s;return m++;};
  for(int i=0;i<k;i++){a[i]=lab(eu[i]);b[i]=lab(ev[i]);}
  uint64_t h[16],g[16];for(int i=0;i<m;i++)h[i]=1;for(int r=0;r<4;r++){for(int i=0;i<m;i++)g[i]=mx(h[i]);for(int i=0;i<k;i++){g[a[i]]+=mx(h[b[i]]*3+1);g[b[i]]+=mx(h[a[i]]*3+1);}for(int i=0;i<m;i++)h[i]=mx(g[i]);}
  int o[8];for(int i=0;i<k;i++)o[i]=i;sort(o,o+k,[&](int x,int y){return h[a[x]]+h[b[x]]<h[a[y]]+h[b[y]];});
  int nl[16];memset(nl,-1,sizeof nl);int M=0,e[8][2];string key;
  for(int u=0;u<k;u++){int x=a[o[u]],y=b[o[u]];if(h[x]>h[y]||(h[x]==h[y]&&nl[y]>=0&&(nl[x]<0||nl[y]<nl[x])))swap(x,y);if(nl[x]<0)nl[x]=M++;if(nl[y]<0)nl[y]=M++;e[u][0]=nl[x];e[u][1]=nl[y];key+=(char)(65+nl[x]);key+=(char)(65+nl[y]);}
  auto it=tab.find(key);if(it==tab.end()){vector<D> v;for(auto&mu:comps[k])v.push_back(val(mu,e,m));it=tab.emplace(key,v).first;}
  for(size_t c=0;c<comps[k].size();c++){vector<int> z(5,0);for(int i=0;i<k;i++){z[1+et[o[i]]]+=comps[k][c][i];z[0]+=comps[k][c][i];}z[4]=m;auto&r=res[z];r.a+=wt*it->second[c].a/k;r.b+=wt*it->second[c].b/k;}}
struct E_{int u,v,t;}; static unordered_map<uint64_t,char> seen; long long cnt[9];
static vector<char> S_; static inline long ek(int u,int d){return (long)u*18+d;}
static void nbr(int u,vector<E_>&out,vector<long>&mark){int s=u&1;for(size_t d=0;d<nb[s].size();d++){int v=u+nb[s][d];int lo=min(u,v),hi=max(u,v);int dd=-1;int sl=lo&1;for(size_t q=0;q<nb[sl].size();q++)if(lo+nb[sl][q]==hi)dd=q;long z=ek(lo,dd);if(!S_[z]){S_[z]=1;mark.push_back(z);out.push_back({lo,hi,tb[s][d]});}}}
static void rec(int k,vector<E_> un,double wt){while(!un.empty()){E_ x=un.back();un.pop_back();eu[k]=x.u;ev[k]=x.v;et[k]=x.t;cnt[k+1]++;eval_(k+1,wt);
    if(k+1<ORD){vector<E_> w=un;vector<long> mk_;nbr(x.u,w,mk_);nbr(x.v,w,mk_);rec(k+1,w,wt);for(long z:mk_)S_[z]=0;}}}
int main(int c,char**v){ORD=atoi(v[1]);TY=atoi(v[2]);
  int pl[6][2]={{1,0},{0,1},{-1,1},{-1,0},{0,-1},{1,-1}}; // B atom of cell 0 is above the triangle (0,0),(1,0),(0,1)
  for(int s=0;s<2;s++){for(auto&q:pl){nb[s].push_back(id(q[0],q[1],0,0));tb[s].push_back(0);}
    int g=s?1:-1; int n2[3][2]={{0,0},{1,0},{0,1}},n3[3][2]={{1,1},{1,-1},{-1,1}};
    for(int up=0;up<2;up++)for(auto&q:n2){nb[s].push_back(id(g*q[0],g*q[1],s?up:-up,0)+(s?-1:1));tb[s].push_back(1);}
    if(TY>2)for(int up=0;up<2;up++)for(auto&q:n3){nb[s].push_back(id(g*q[0],g*q[1],s?up:-up,0)+(s?-1:1));tb[s].push_back(2);}}
  for(int k=1;k<=ORD;k++)mk(k); S_.assign((long)B*B*B*2*18,0); int r=id(B/2,B/2,B/2,0);
  for(int t=0;t<TY;t++){int d=0;while(tb[0][d]!=t)d++;int u=r,w=r+nb[0][d];if(u>w)swap(u,w);S_.assign(S_.size(),0);
    int dd=0;while(u+nb[u&1][dd]!=w)dd++;S_[ek(u,dd)]=1;eu[0]=u;ev[0]=w;et[0]=t;cnt[1]++;eval_(1,3);vector<E_> un;vector<long> mk_;nbr(u,un,mk_);nbr(w,un,mk_);rec(1,un,3);}
  for(int k=1;k<=ORD;k++)fprintf(stderr,"%lld ",cnt[k]);fprintf(stderr,"sets, %zu patterns\n",tab.size());
  for(auto&q:res){auto&z=q.first;if(abs(q.second.a)>1e-12||abs(q.second.b)>1e-12)printf("%d %d %d %d %d %.12g %.12g\n",z[0],z[1],z[2],z[3],z[4],z[0]==1?0.:q.second.a,q.second.b);}}
