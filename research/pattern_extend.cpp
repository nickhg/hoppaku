// How many k-digit patterns (every pair fully entwined) extend to a full grid: on the fixed board and up to symmetry.
// Part A: all patterns containing T0 (identity term). Part B: patterns fixed by each non-identity class (Burnside).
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
// can the empty cells (rm[r] = mask of empty columns in row r) be split into m templates?
static bool tmpl(uint16_t*rm,int m,int r,int used,int stk,int*ch);
static bool fillm(uint16_t*rm,int m){if(m==0)return true;int ch[9];return tmpl(rm,m,0,0,0,ch);}
static bool tmpl(uint16_t*rm,int m,int r,int used,int stk,int*ch){
  if(r==9){for(int i=0;i<9;i++)rm[i]^=1<<ch[i];bool ok=fillm(rm,m-1);for(int i=0;i<9;i++)rm[i]^=1<<ch[i];return ok;}
  if(r%3==0)stk=0;int cand=rm[r]&~used;
  for(int s=0;s<3;s++)if(stk>>s&1)cand&=~(7<<(3*s));
  if(r==0)cand&=-cand; // the first empty cell of row 0 lies in some template: take that one
  while(cand){int c=__builtin_ctz(cand);cand&=cand-1;ch[r]=c;if(tmpl(rm,m,r+1,used|1<<c,stk|1<<(c/3),ch))return true;}
  return false;}
const int N=46656,GW=729;vector<uint64_t>G;inline bool adj(int a,int b){return G[(size_t)a*GW+b/64]>>(b%64)&1;}
// ---- part A
struct CtxA{int W;vector<vector<uint64_t>>B;vector<int>tp;};
void recA(const CtxA&C,const uint64_t*P,int top,int k,const uint16_t*occ,bool dead,unsigned long long*cnt,unsigned long long*ext){ // k = size of the pattern so far
  uint64_t Q[180];uint16_t o2[9],rm[9];
  for(int w=0;w<top;w++){uint64_t x=P[w];while(x){int v=w*64+__builtin_ctzll(x);x&=x-1;int k2=k+1;const T&a=t[C.tp[v]];
    for(int r=0;r<9;r++)o2[r]=occ[r]|1<<a[r];cnt[k2]++;bool d2=dead;
    if(!d2){for(int r=0;r<9;r++)rm[r]=511&~o2[r];if(fillm(rm,9-k2))ext[k2]++;else d2=true;}
    if(k2==8)continue;
    uint64_t any=0;for(int q=0;q<=w;q++)Q[q]=P[q]&C.B[v][q];Q[w]&=(1ull<<(v%64))-1;for(int q=0;q<=w;q++)any|=Q[q];
    if(any)recA(C,Q,w+1,k2,o2,d2,cnt,ext);}}}
// ---- part B
int n2,W2;vector<uint64_t>B;vector<int>wt;vector<vector<int>>V;
void recB(const uint64_t*P,int top,int w,const uint16_t*occ,bool dead,unsigned long long*cnt,unsigned long long*ext){
  vector<uint64_t>Q(top);uint16_t o2[9],rm[9];
  for(int x=0;x<top;x++){uint64_t m=P[x];while(m){int u=x*64+__builtin_ctzll(m);m&=m-1;int w2=w+wt[u];if(w2>8)continue;
    for(int r=0;r<9;r++)o2[r]=occ[r];for(int tp:V[u])for(int r=0;r<9;r++)o2[r]|=1<<t[tp][r];cnt[w2]++;bool d2=dead;
    if(!d2){for(int r=0;r<9;r++)rm[r]=511&~o2[r];if(fillm(rm,9-w2))ext[w2]++;else d2=true;}
    if(w2==8)continue;
    const uint64_t*R=&B[(size_t)u*W2];uint64_t any=0;for(int k=0;k<=x;k++)Q[k]=P[k]&R[k];Q[x]&=(1ull<<(u%64))-1;for(int k=0;k<=x;k++)any|=Q[k];
    if(any)recB(Q.data(),x+1,w2,o2,d2,cnt,ext);}}}
int main(int argc,char**argv){int SAMPLE=argc>1?atoi(argv[1]):0; // SAMPLE>0: part A on that many orbit representatives only, for timing
 T p;iota(p.begin(),p.end(),0);do{bool ok=1;for(int i=0;i<9&&ok;i+=3){int m=0;for(int j=0;j<3;j++)m|=1<<p[i+j]/3;ok=m==7;}if(ok){id[key(p)]=t.size();t.push_back(p);}}while(next_permutation(p.begin(),p.end()));
 G.assign((size_t)N*GW,0);
 #pragma omp parallel for schedule(dynamic,64)
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(j!=i&&one(t[i],t[j]))G[(size_t)i*GW+j/64]|=1ull<<(j%64);
 vector<LPm>LP;{int s3[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
  for(auto&b:s3)for(auto&x:s3)for(auto&y:s3)for(auto&z:s3){LPm q;int*in[3]={x,y,z};for(int i=0;i<9;i++)q[i]=3*b[i/3]+in[i/3][i%3];LP.push_back(q);}}
 auto img=[&](int i,const LPm&R,const LPm&C,int tr){T b;for(int r=0;r<9;r++){int rr=R[r],cc=C[t[i][r]];if(tr)swap(rr,cc);b[rr]=cc;}return id[key(b)];};
 // ---- part A
 vector<int>v;for(int i=1;i<N;i++)if(adj(0,i))v.push_back(i);int n=v.size();vector<int>pos(N,-1);for(int i=0;i<n;i++)pos[v[i]]=i;
 vector<array<int,3>>St;for(int a=0;a<1296;a++)for(int b=0;b<1296;b++)for(int tr=0;tr<2;tr++)if(img(0,LP[a],LP[b],tr)==0)St.push_back({a,b,tr});
 vector<int>orb(n,-1),rep,osz;for(int i=0;i<n;i++)if(orb[i]<0){set<int>S;for(auto&s:St)S.insert(pos[img(v[i],LP[s[0]],LP[s[1]],s[2])]);for(int j:S)orb[j]=rep.size();rep.push_back(i);osz.push_back(S.size());}
 printf("partners %d, stabilizer %zu, orbits %zu\n",n,St.size(),rep.size());fflush(stdout);
 int NO=rep.size();if(SAMPLE>0){ // evenly spaced sample
   vector<int>r2,o2;for(int s=0;s<SAMPLE;s++){int o=(long long)s*NO/SAMPLE;r2.push_back(rep[o]);o2.push_back(osz[o]);}rep=r2;osz=o2;NO=SAMPLE;}
 vector<array<unsigned long long,10>>cA(NO),eA(NO);double t0=omp_get_wtime();
 #pragma omp parallel for schedule(dynamic,1)
 for(int o=0;o<NO;o++){int i=rep[o];vector<int>L;for(int j=0;j<n;j++)if(adj(v[i],v[j]))L.push_back(j);
   int m=L.size();CtxA C;C.W=(m+63)/64;C.B.assign(m,vector<uint64_t>(C.W,0));C.tp.resize(m);for(int a=0;a<m;a++)C.tp[a]=v[L[a]];
   for(int a=0;a<m;a++)for(int b=0;b<a;b++)if(adj(v[L[a]],v[L[b]])){C.B[a][b/64]|=1ull<<b%64;C.B[b][a/64]|=1ull<<a%64;}
   vector<uint64_t>P(C.W,~0ull);if(m%64)P[C.W-1]=(1ull<<m%64)-1;
   uint16_t occ[9];for(int r=0;r<9;r++)occ[r]=1<<t[0][r]|1<<t[v[i]][r];
   unsigned long long cnt[10]={0},ext[10]={0};if(m)recA(C,P.data(),C.W,2,occ,false,cnt,ext);
   for(int k=0;k<10;k++){cA[o][k]=cnt[k];eA[o][k]=ext[k];}}
 double secA=omp_get_wtime()-t0;
 unsigned __int128 totC[10]={0},totE[10]={0};unsigned long long visits=0;
 for(int k=3;k<=8;k++){unsigned __int128 a=0,b=0;for(int o=0;o<NO;o++){a+=(unsigned __int128)cA[o][k]*osz[o];b+=(unsigned __int128)eA[o][k]*osz[o];visits+=cA[o][k];}
   printf("A k=%d  c_k %llu%s  extending %llu%s\n",k,(unsigned long long)(a/(k-1)),a%(k-1)?"(!)":"",(unsigned long long)(b/(k-1)),b%(k-1)?"(!)":"");
   totC[k]=a/(k-1)*46656/k;totE[k]=b/(k-1)*46656/k;}
 printf("part A: %d representatives, %llu patterns tested, %.1f s wall\n",NO,visits,secA);fflush(stdout);
 if(SAMPLE>0)return 0;
 // ---- part B
 map<LPm,int>lid;for(int i=0;i<1296;i++)lid[LP[i]]=i;vector<int>cls(1296,-1),crep,csz;
 for(int x=0;x<1296;x++)if(cls[x]<0){int c=crep.size();crep.push_back(x);int sz=0;for(int h=0;h<1296;h++){LPm hi;for(int i=0;i<9;i++)hi[LP[h][i]]=i;LPm y;for(int i=0;i<9;i++)y[i]=LP[h][LP[x][hi[i]]];int j=lid[y];if(cls[j]<0){cls[j]=c;sz++;}}csz.push_back(sz);}
 int NC=crep.size(),idc=cls[lid[LPm{0,1,2,3,4,5,6,7,8}]];
 struct El{int r,c,tr;double w;};vector<El>E;for(int a=0;a<NC;a++)for(int b=0;b<NC;b++)E.push_back({crep[a],crep[b],0,(double)csz[a]*csz[b]});
 for(int d=0;d<NC;d++)E.push_back({crep[d],crep[idc],1,1296.0*csz[d]});
 vector<int>perm(N),ob(N);
 for(auto&e:E){if(!e.tr&&e.r==crep[idc]&&e.c==crep[idc])continue;
   for(int i=0;i<N;i++)perm[i]=img(i,LP[e.r],LP[e.c],e.tr);
   V.clear();fill(ob.begin(),ob.end(),-1);
   for(int i=0;i<N;i++)if(ob[i]<0){vector<int>o;int x=i;do{ob[x]=1;o.push_back(x);x=perm[x];}while(x!=i);if(o.size()>8)continue;bool ok=true;for(size_t j=1;j<o.size()&&ok;j++)ok=adj(o[0],o[j]);if(ok)V.push_back(o);}
   n2=V.size();if(!n2)continue;W2=(n2+63)/64;B.assign((size_t)n2*W2,0);wt.resize(n2);for(int u=0;u<n2;u++)wt[u]=V[u].size();
   for(int u=0;u<n2;u++){vector<uint64_t>A(GW,~0ull);for(int m:V[u]){const uint64_t*g=&G[(size_t)m*GW];for(int k=0;k<GW;k++)A[k]&=g[k];}
     for(int z=0;z<n2;z++)if(z!=u&&wt[z]+wt[u]<=8){int x=V[z][0];if(A[x/64]>>(x%64)&1)B[(size_t)u*W2+z/64]|=1ull<<(z%64);}}
   vector<uint64_t>P(W2,~0ull);if(n2%64)P[W2-1]=(1ull<<n2%64)-1;uint16_t occ[9]={0};unsigned long long cnt[10]={0},ext[10]={0};
   recB(P.data(),W2,0,occ,false,cnt,ext);
   for(int k=3;k<=8;k++){totC[k]+=(unsigned __int128)cnt[k]*(unsigned long long)e.w;totE[k]+=(unsigned __int128)ext[k]*(unsigned long long)e.w;}}
 const unsigned long long GO=3359232ULL;
 for(int k=3;k<=8;k++)printf("k=%d  ED all %llu (rem %llu)  ED extending %llu (rem %llu)  ED not extending %llu\n",k,(unsigned long long)(totC[k]/GO),(unsigned long long)(totC[k]%GO),(unsigned long long)(totE[k]/GO),(unsigned long long)(totE[k]%GO),(unsigned long long)((totC[k]-totE[k])/GO));
}
