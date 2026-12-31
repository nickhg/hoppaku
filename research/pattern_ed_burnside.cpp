// Number of k-digit patterns (k templates, every pair fully entwined) up to the 3,359,232 symmetries, by Burnside.
// For each conjugacy class of symmetries, count the patterns it fixes as sets: unions of its template orbits.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef array<int,9> T; typedef array<int,9> LPm; vector<T> t; unordered_map<long,int> id;
long key(const T&a){long k=0;for(int x:a)k=k*9+x;return k;}
bool one(const T&a,const T&b){for(int r=0;r<9;r++)if(a[r]==b[r])return false;
 int br[9],bb[9];for(int r=0;r<9;r++){br[b[r]]=r;bb[r/3*3+b[r]/3]=r;}
 int ar[9],ab[9];for(int r=0;r<9;r++){ar[a[r]]=r;ab[r/3*3+a[r]/3]=r;}
 int s=1,st[9],n=0;st[n++]=0;while(n){int r=st[--n];int c=a[r];int nb[3]={r,br[c],bb[r/3*3+c/3]};
  for(int q:nb){int cq=b[q];for(int y:{q,ar[cq],ab[q/3*3+cq/3]})if(!(s>>y&1)){s|=1<<y;st[n++]=y;}}}
 return s==511;}
const int N=46656,GW=729;vector<uint64_t>G; // global adjacency
inline bool adj(int a,int b){return G[(size_t)a*GW+b/64]>>(b%64)&1;}
int n2,W2;vector<uint64_t>B;vector<int>wt;unsigned long long fixc[10];
void rec(const uint64_t*P,int top,int w){
  vector<uint64_t>Q(top);
  for(int x=0;x<top;x++){uint64_t m=P[x];while(m){int v=x*64+__builtin_ctzll(m);m&=m-1;int w2=w+wt[v];if(w2>9)continue;fixc[w2]++;if(w2==9)continue;
    const uint64_t*R=&B[(size_t)v*W2];uint64_t any=0;for(int k=0;k<=x;k++){Q[k]=P[k]&R[k];}Q[x]&=(1ull<<(v%64))-1;for(int k=0;k<=x;k++)any|=Q[k];
    if(any)rec(Q.data(),x+1,w2);}}}
int main(int argc,char**argv){
 T p;iota(p.begin(),p.end(),0);do{bool ok=1;for(int i=0;i<9&&ok;i+=3){int m=0;for(int j=0;j<3;j++)m|=1<<p[i+j]/3;ok=m==7;}if(ok){id[key(p)]=t.size();t.push_back(p);}}while(next_permutation(p.begin(),p.end()));
 G.assign((size_t)N*GW,0);
 #pragma omp parallel for schedule(dynamic,64)
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(j!=i&&one(t[i],t[j]))G[(size_t)i*GW+j/64]|=1ull<<(j%64);
 {long long e=0;for(int j=0;j<GW;j++)e+=__builtin_popcountll(G[j]);printf("degree of T0 %lld\n",e);fflush(stdout);}
 vector<LPm>LP;{int s3[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
  for(auto&b:s3)for(auto&x:s3)for(auto&y:s3)for(auto&z:s3){LPm q;int*in[3]={x,y,z};for(int i=0;i<9;i++)q[i]=3*b[i/3]+in[i/3][i%3];LP.push_back(q);}}
 map<LPm,int>lid;for(int i=0;i<1296;i++)lid[LP[i]]=i;
 // conjugacy classes of the line group
 vector<int>cls(1296,-1);vector<int>crep,csz;
 for(int x=0;x<1296;x++)if(cls[x]<0){int c=crep.size();crep.push_back(x);int sz=0;for(int h=0;h<1296;h++){LPm hi;for(int i=0;i<9;i++)hi[LP[h][i]]=i;LPm y;for(int i=0;i<9;i++)y[i]=LP[h][LP[x][hi[i]]];int j=lid[y];if(cls[j]<0){cls[j]=c;sz++;}}csz.push_back(sz);}
 int NC=crep.size();printf("classes of the line group %d\n",NC);
 int idc=cls[lid[LPm{0,1,2,3,4,5,6,7,8}]];
 struct El{int r,c,tr;double w;};vector<El>E;
 for(int a=0;a<NC;a++)for(int b=0;b<NC;b++)E.push_back({crep[a],crep[b],0,(double)csz[a]*csz[b]});
 for(int d=0;d<NC;d++)E.push_back({crep[d],crep[idc],1,1296.0*csz[d]});
 {double s=0;for(auto&e:E)s+=e.w;printf("elements to do %zu, weights sum %.0f\n",E.size(),s);}
 unsigned __int128 tot[10]={0};
 // identity term: N_k from the direct count
 unsigned long long ck[10]={0,0,11320ULL,12496700ULL,1179772704ULL,8447652780ULL,5638669272ULL,249744012ULL,1371504ULL,47160ULL};
 for(int k=2;k<=9;k++)tot[k]=(unsigned __int128)ck[k]*46656/k;
 vector<int>perm(N),orb(N);
 for(size_t ei=0;ei<E.size();ei++){auto&e=E[ei];const LPm&R=LP[e.r],&C=LP[e.c];
   bool isid=!e.tr&&e.r==crep[idc]&&e.c==crep[idc];if(isid)continue;
   double t0=omp_get_wtime();
   for(int i=0;i<N;i++){T b;for(int r=0;r<9;r++){int rr=R[r],cc=C[t[i][r]];if(e.tr)swap(rr,cc);b[rr]=cc;}perm[i]=id[key(b)];}
   // orbits that are cliques, of size at most 9
   vector<vector<int>>V;fill(orb.begin(),orb.end(),-1);
   for(int i=0;i<N;i++)if(orb[i]<0){vector<int>o;int x=i;do{orb[x]=1;o.push_back(x);x=perm[x];}while(x!=i);
     if(o.size()>9)continue;bool ok=true;for(size_t j=1;j<o.size()&&ok;j++)ok=adj(o[0],o[j]);if(ok)V.push_back(o);}
   n2=V.size();W2=(n2+63)/64;B.assign((size_t)n2*W2,0);wt.resize(n2);for(int v=0;v<n2;v++)wt[v]=V[v].size();
   vector<int>where(N,-1);for(int v=0;v<n2;v++)where[V[v][0]]=v;
   #pragma omp parallel for schedule(dynamic,16)
   for(int v=0;v<n2;v++){vector<uint64_t>A(GW,~0ull);for(int m:V[v]){const uint64_t*g=&G[(size_t)m*GW];for(int k=0;k<GW;k++)A[k]&=g[k];}
     for(int u=0;u<n2;u++)if(u!=v&&wt[u]+wt[v]<=9){int x=V[u][0];if(A[x/64]>>(x%64)&1)B[(size_t)v*W2+u/64]|=1ull<<(u%64);}}
   memset(fixc,0,sizeof fixc);
   // top-level split over first vertex in parallel
   unsigned long long acc[10]={0};
   #pragma omp parallel
   {unsigned long long loc[10]={0};
    #pragma omp for schedule(dynamic,1) nowait
    for(int v=0;v<n2;v++){
      // local recursion with thread-private counters
      struct L{static void go(const uint64_t*P,int top,int w,unsigned long long*f){vector<uint64_t>Q(top);
        for(int x=0;x<top;x++){uint64_t m=P[x];while(m){int u=x*64+__builtin_ctzll(m);m&=m-1;int w2=w+wt[u];if(w2>9)continue;f[w2]++;if(w2==9)continue;
          const uint64_t*R=&B[(size_t)u*W2];uint64_t any=0;for(int k=0;k<=x;k++)Q[k]=P[k]&R[k];Q[x]&=(1ull<<(u%64))-1;for(int k=0;k<=x;k++)any|=Q[k];
          if(any)go(Q.data(),x+1,w2,f);}}}};
      int w=wt[v];loc[w]++;if(w==9)continue;int x=v/64;vector<uint64_t>Q(x+1);const uint64_t*R=&B[(size_t)v*W2];uint64_t any=0;
      for(int k=0;k<=x;k++)Q[k]=R[k];Q[x]&=(1ull<<(v%64))-1;for(int k=0;k<=x;k++)any|=Q[k];if(any)L::go(Q.data(),x+1,w,loc);}
    #pragma omp critical
    for(int k=0;k<10;k++)acc[k]+=loc[k];}
   for(int k=2;k<=9;k++)tot[k]+=(unsigned __int128)acc[k]*(unsigned long long)e.w;
   int nf=0;for(int v=0;v<n2;v++)nf+=wt[v]==1;
   printf("el %zu tr %d w %.0f fixed %d orbits %d | fix",ei,e.tr,e.w,nf,n2);for(int k=2;k<=9;k++)printf(" %llu",acc[k]);printf(" | %.1fs\n",omp_get_wtime()-t0);fflush(stdout);}
 const unsigned long long GO=3359232ULL;
 for(int k=2;k<=9;k++){unsigned __int128 q=tot[k]/GO;printf("k=%d ED %llu remainder %llu\n",k,(unsigned long long)q,(unsigned long long)(tot[k]%GO));}
}
