// Exact numbers c_k of k-sets of pairwise fully entwined templates containing a fixed template T0, k=2..9.
// The 72 symmetries fixing T0 cut the work: one representative per orbit of the second template.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef array<int,9> T; vector<T> t; // t[r]=column of the cell in row r
bool one(const T&a,const T&b){for(int r=0;r<9;r++)if(a[r]==b[r])return false;
 int br[9],bb[9];for(int r=0;r<9;r++){br[b[r]]=r;bb[r/3*3+b[r]/3]=r;}
 int ar[9],ab[9];for(int r=0;r<9;r++){ar[a[r]]=r;ab[r/3*3+a[r]/3]=r;}
 int s=1,st[9],n=0;st[n++]=0;while(n){int r=st[--n];int c=a[r];int nb[3]={r,br[c],bb[r/3*3+c/3]};
  for(int q:nb){int cq=b[q];for(int y:{q,ar[cq],ab[q/3*3+cq/3]})if(!(s>>y&1)){s|=1<<y;st[n++]=y;}}}
 return s==511;}
struct Ctx{int W;vector<vector<uint64_t>>B;};
void rec(const Ctx&C,const uint64_t*P,int top,int d,int maxd,unsigned long long*cnt){ // top = number of words that may be nonzero
  if(d==maxd-1){int c=0;for(int w=0;w<top;w++)c+=__builtin_popcountll(P[w]);cnt[d]+=c;return;}
  uint64_t Q[180];
  for(int w=0;w<top;w++){uint64_t x=P[w];while(x){int v=w*64+__builtin_ctzll(x);x&=x-1;cnt[d]++;
    uint64_t any=0;for(int k=0;k<=w;k++){Q[k]=P[k]&C.B[v][k];}
    Q[w]&=(1ull<<(v%64))-1;for(int k=0;k<=w;k++)any|=Q[k];
    if(any)rec(C,Q,w+1,d+1,maxd,cnt);}}}
int main(){
 T p;iota(p.begin(),p.end(),0);do{bool ok=1;for(int i=0;i<9&&ok;i+=3){int m=0;for(int j=0;j<3;j++)m|=1<<p[i+j]/3;ok=m==7;}if(ok)t.push_back(p);}while(next_permutation(p.begin(),p.end()));
 map<T,int>id;for(int i=0;i<(int)t.size();i++)id[t[i]]=i;
 vector<int>v;for(int i=1;i<(int)t.size();i++)if(one(t[0],t[i]))v.push_back(i);int n=v.size();
 vector<int>pos(t.size(),-1);for(int i=0;i<n;i++)pos[v[i]]=i;
 // the line permutations: order of bands and order inside each band
 vector<array<int,9>>LP;{int s3[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
  for(auto&b:s3)for(auto&x:s3)for(auto&y:s3)for(auto&z:s3){array<int,9>q;int*in[3]={x,y,z};for(int i=0;i<9;i++)q[i]=3*b[i/3]+in[i/3][i%3];LP.push_back(q);}}
 // symmetry: cell (r,c) -> (R[r],C[c]), then optionally transposed
 auto img=[&](const T&a,const array<int,9>&R,const array<int,9>&C,int tr){T b;for(int r=0;r<9;r++){int rr=R[r],cc=C[a[r]];if(tr)swap(rr,cc);b[rr]=cc;}return b;};
 struct Sym{array<int,9>R,C;int tr;};vector<Sym>St;long long all=0;
 for(auto&R:LP)for(auto&C:LP)for(int tr=0;tr<2;tr++){all++;if(img(t[0],R,C,tr)==t[0])St.push_back({R,C,tr});}
 printf("templates %zu, partners of T0 %d, symmetries %lld, fixing T0 %zu\n",t.size(),n,all,St.size());
 // orbits of partners under the stabilizer
 vector<int>orb(n,-1);vector<int>rep,osz;
 for(int i=0;i<n;i++)if(orb[i]<0){int o=rep.size();rep.push_back(i);set<int>S;for(auto&s:St){int j=pos[id[img(t[v[i]],s.R,s.C,s.tr)]];if(j<0){puts("ERR");return 1;}S.insert(j);}
   for(int j:S)orb[j]=o;osz.push_back(S.size());}
 printf("orbits of partners %zu\n",rep.size());
 int MAXD=7; // cliques of up to 7 templates inside the common neighbourhood of T0 and the representative: k = d+3 up to 9
 vector<array<unsigned long long,8>>res(rep.size());
 #pragma omp parallel for schedule(dynamic)
 for(int o=0;o<(int)rep.size();o++){int i=rep[o];vector<int>L;for(int j=0;j<n;j++)if(j!=i&&one(t[v[i]],t[v[j]]))L.push_back(j);
   int m=L.size();Ctx C;C.W=(m+63)/64;if(C.W>180){puts("ERR W");exit(1);}C.B.assign(m,vector<uint64_t>(C.W,0));
   for(int a=0;a<m;a++)for(int b=0;b<a;b++)if(one(t[v[L[a]]],t[v[L[b]]])){C.B[a][b/64]|=1ull<<b%64;C.B[b][a/64]|=1ull<<a%64;}
   vector<uint64_t>P(C.W,~0ull);if(m%64)P[C.W-1]=(1ull<<m%64)-1;
   unsigned long long cnt[8]={0};if(m)rec(C,P.data(),C.W,0,MAXD,cnt);
   for(int d=0;d<8;d++)res[o][d]=cnt[d];}
 printf("k  c_k  N_k=46656*c_k/k  N_k/3359232\n");printf("2 %d %lld %.1f\n",n,46656LL*n/2,46656.0*n/2/3359232);
 for(int d=0;d<MAXD;d++){int k=d+3;unsigned __int128 tot=0;for(size_t o=0;o<rep.size();o++)tot+=(unsigned __int128)res[o][d]*osz[o];
   // each k-set containing T0 is counted once for each of its other k-1 templates
   if(tot%(k-1)){puts("ERR div");}unsigned long long ck=(unsigned long long)(tot/(k-1));unsigned __int128 Nk=(unsigned __int128)ck*46656;
   printf("%d %llu %s%llu %.1f\n",k,ck,(Nk%k)?"(not divisible) ":"",(unsigned long long)(Nk/k),(double)ck*46656/k/3359232);}
}
