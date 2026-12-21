// Handoff 57, Part C: measure canonicalised expansion on the 6x6 both-extreme type (profile (0,0)), free goal.
// State = (normalised grid, sigma_d : box -> color for the six symbols), colors relabeled so sigma_0 = id,
// packed in 60 bits (grid index, five permutation ranks).  Optional reduction by the board symmetries that
// preserve the profile.  Prints level sizes (to compare with the pilot run) and expansion rates on one core.
// Build: g++ -O3 -std=c++17 six_rate.cpp -o six_rate ; run: ./six_rate [maxdepth=4] [sym=0|1]
#include <bits/stdc++.h>
using namespace std;
const int N=6,P=2,Q=3,NN=36;
static inline int boxof(int i){return (i/N/P)*(N/Q)+(i%N)/Q;}
typedef array<uint8_t,NN> Grid;
vector<Grid> G; map<Grid,int> idx;
struct Move{uint16_t to;uint8_t a,b,n;uint8_t X[6],Y[6];uint8_t rel[6];};
vector<vector<Move>> MV;
static Grid normal(const Grid&h,uint8_t*rel){Grid o;for(int i=0;i<N;i++)rel[h[i]]=i;for(int i=0;i<NN;i++)o[i]=rel[h[i]];return o;}
static void enumGrids(vector<Grid>&out){Grid g;g.fill(255);int rm[N]={},cm[N]={},bm[N]={};
  for(int i=0;i<N;i++){g[i]=i;rm[0]|=1<<i;cm[i]|=1<<i;bm[boxof(i)]|=1<<i;}
  function<void(int)> rec=[&](int i){if(i==NN){out.push_back(g);return;}int r=i/N,c=i%N,b=boxof(i);
    for(int v=0;v<N;v++){int m=1<<v;if(rm[r]&m||cm[c]&m||bm[b]&m)continue;g[i]=v;rm[r]|=m;cm[c]|=m;bm[b]|=m;rec(i+1);rm[r]^=m;cm[c]^=m;bm[b]^=m;}};
  rec(N);}
static array<int,2> profile(const Grid&g){array<int,2> k{};for(int st=0;st<2;st++){int ev=0;for(int d=0;d<N;d++){int p[3]={0,0,0};
  for(int r=0;r<N;r++)for(int c=3*st;c<3*st+3;c++)if(g[r*N+c]==d)p[r/2]=c%3;ev+=(((p[0]>p[1])+(p[0]>p[2])+(p[1]>p[2]))%2==0);}k[st]=ev/3;}return k;}
struct State{uint16_t g;uint8_t s[6][6];};
static int FACT[7]={1,1,2,6,24,120,720};
static inline uint32_t rank6(const uint8_t*p){uint32_t r=0;for(int i=0;i<5;i++){int c=0;for(int j=i+1;j<6;j++)c+=p[j]<p[i];r+=c*FACT[5-i];}return r;}
static inline void colnorm(State&s){uint8_t inv[6];for(int X=0;X<6;X++)inv[s.s[0][X]]=X;for(int d=0;d<6;d++)for(int X=0;X<6;X++)s.s[d][X]=inv[s.s[d][X]];}
static inline uint64_t pack(const State&s){uint64_t k=s.g;for(int d=1;d<6;d++)k=k*720+rank6(s.s[d]);return k;}
static inline void unrank6(uint32_t r,uint8_t*p){uint8_t el[6]={0,1,2,3,4,5};int n=6;for(int i=0;i<6;i++){int f=FACT[5-i],c=r/f;r%=f;p[i]=el[c];for(int j=c;j<n-1;j++)el[j]=el[j+1];n--;}}
static State unpack(uint64_t k){State s;for(int d=5;d>=1;d--){unrank6(k%720,s.s[d]);k/=720;}s.g=k;for(int X=0;X<6;X++)s.s[0][X]=X;return s;}
static inline State doMove(const State&s,const Move&m){State t;t.g=m.to;uint8_t na[6],nb[6];memcpy(na,s.s[m.a],6);memcpy(nb,s.s[m.b],6);
  for(int i=0;i<m.n;i++){na[m.Y[i]]=s.s[m.a][m.X[i]];nb[m.X[i]]=s.s[m.b][m.Y[i]];}
  for(int d=0;d<6;d++){const uint8_t*src=d==m.a?na:d==m.b?nb:s.s[d];memcpy(t.s[m.rel[d]],src,6);}
  colnorm(t);return t;}
// symmetries: cell permutation; per grid: image grid index, symbol relabel, box permutation
struct SymImg{uint16_t to;uint8_t rel[6];};
vector<array<uint8_t,NN>> SYM; vector<array<uint8_t,6>> SYMBOX; vector<vector<SymImg>> IMG; vector<vector<int>> TOREP; // TOREP[g]=syms mapping g to its orbit representative
static inline State symApply(const State&s,int k){const SymImg&im=IMG[k][s.g];State t;t.g=im.to;const auto&rho=SYMBOX[k];
  for(int d=0;d<6;d++)for(int X=0;X<6;X++)t.s[im.rel[d]][rho[X]]=s.s[d][X];colnorm(t);return t;}
static inline uint64_t canon(const State&s,bool sym){if(!sym)return pack(s);uint64_t best=~0ull;for(int k:TOREP[s.g]){uint64_t v=pack(symApply(s,k));if(v<best)best=v;}return best;}
struct HSet{vector<uint64_t> t;size_t n=0,mask;HSet(size_t cap){size_t c=1;while(c<cap)c<<=1;t.assign(c,~0ull);mask=c-1;}
  bool insert(uint64_t k){size_t h=(k*0x9E3779B97F4A7C15ull)>>20&mask;while(t[h]!=~0ull){if(t[h]==k)return false;h=(h+1)&mask;}t[h]=k;n++;return true;}};
int main(int argc,char**argv){setvbuf(stdout,0,_IONBF,0);int maxd=argc>1?atoi(argv[1]):4;bool sym=argc>2&&atoi(argv[2]);
  vector<Grid> all;enumGrids(all);for(auto&g:all)if(profile(g)==array<int,2>{0,0}){idx[g]=G.size();G.push_back(g);}
  fprintf(stderr,"normalised grids %zu, profile (0,0): %zu\n",all.size(),G.size());
  // moves
  MV.resize(G.size());size_t nm=0,mxm=0;
  for(size_t gi=0;gi<G.size();gi++){const Grid&g=G[gi];
    for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){bool done[NN]={};
      for(int x0=0;x0<NN;x0++)if(g[x0]==a&&!done[x0]){vector<int> comp={x0};done[x0]=1;
        for(size_t j=0;j<comp.size();j++){int x=comp[j];for(int y=0;y<NN;y++)if(!done[y]&&(g[y]==a||g[y]==b)&&g[y]!=g[x]&&(y/N==x/N||y%N==x%N||boxof(y)==boxof(x))){done[y]=1;comp.push_back(y);}}
        Grid h=g;for(int x:comp)h[x]=a+b-g[x];Move m;Grid hn=normal(h,m.rel);auto it=idx.find(hn);if(it==idx.end()){fprintf(stderr,"move leaves the profile\n");return 1;}
        m.to=it->second;m.a=a;m.b=b;
        for(int mode=0;mode<3;mode++){m.n=0;for(int x:comp)if(g[x]==a)for(int y:comp)if(g[y]==b&&(mode==0?y/N==x/N:mode==1?y%N==x%N:boxof(y)==boxof(x))){m.X[m.n]=boxof(x);m.Y[m.n]=boxof(y);m.n++;}
          MV[gi].push_back(m);}}}
    nm+=MV[gi].size();mxm=max(mxm,MV[gi].size());}
  fprintf(stderr,"moves per grid: mean %.1f max %zu\n",(double)nm/G.size(),mxm);
  // symmetries preserving the profile
  {int rp[6],cp[6];vector<array<int,6>> rows,cols;
    int bp[3]={0,1,2};do{for(int m=0;m<8;m++){array<int,6> r;for(int b=0;b<3;b++)for(int j=0;j<2;j++)r[2*b+j]=2*bp[b]+((m>>b&1)?1-j:j);rows.push_back(r);}}while(next_permutation(bp,bp+3));
    int p1[3]={0,1,2};do{int p2[3]={0,1,2};do{for(int sw=0;sw<2;sw++){array<int,6> c;for(int j=0;j<3;j++){c[j]=3*sw+p1[j];c[3+j]=3*(1-sw)+p2[j];}cols.push_back(c);}}while(next_permutation(p2,p2+3));}while(next_permutation(p1,p1+3));
    int total=0;for(auto&r:rows)for(auto&c:cols){total++;array<uint8_t,NN> s;for(int i=0;i<NN;i++)s[i]=r[i/N]*N+c[i%N];
      Grid h;for(int i=0;i<NN;i++)h[s[i]]=G[0][i];uint8_t rel[6];Grid hn=normal(h,rel);if(!idx.count(hn))continue;
      bool ok=true;vector<SymImg> im(G.size());for(size_t gi=0;gi<G.size()&&ok;gi++){Grid h2;for(int i=0;i<NN;i++)h2[s[i]]=G[gi][i];Grid n2=normal(h2,im[gi].rel);auto it=idx.find(n2);if(it==idx.end())ok=false;else im[gi].to=it->second;}
      if(!ok){fprintf(stderr,"symmetry preserves the profile on one grid but not all\n");return 1;}
      array<uint8_t,6> rho;for(int i=0;i<NN;i++)rho[boxof(i)]=boxof(s[i]);SYM.push_back(s);SYMBOX.push_back(rho);IMG.push_back(im);(void)rp;(void)cp;}
    fprintf(stderr,"board symmetries %d, preserving profile (0,0): %zu\n",total,SYM.size());
    TOREP.resize(G.size());vector<int> rep(G.size());size_t orbits=0,stab=0;
    for(size_t gi=0;gi<G.size();gi++){int r=gi;for(size_t k=0;k<SYM.size();k++)r=min<int>(r,IMG[k][gi].to);rep[gi]=r;if(r==(int)gi)orbits++;
      for(size_t k=0;k<SYM.size();k++)if(IMG[k][gi].to==r)TOREP[gi].push_back(k);stab+=TOREP[gi].size();}
    fprintf(stderr,"grid orbits under them: %zu; symmetries to try per state: mean %.1f\n",orbits,(double)stab/G.size());}
  // BFS from the solved classes
  HSet seen(1u<<25);vector<uint64_t> fr;
  for(size_t gi=0;gi<G.size();gi++){State s;s.g=gi;for(int d=0;d<6;d++)for(int X=0;X<6;X++)s.s[d][X]=X;uint64_t k=canon(s,sym);if(seen.insert(k))fr.push_back(k);}
  printf("sym %d  level 0: %zu\n",sym,fr.size());
  for(int d=1;d<=maxd;d++){auto t0=chrono::steady_clock::now();vector<uint64_t> nx;size_t app=0;
    for(uint64_t k:fr){State s=unpack(k);for(const Move&m:MV[s.g]){app++;uint64_t c=canon(doMove(s,m),sym);if(seen.insert(c))nx.push_back(c);}}
    double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    printf("level %d: %zu   (%zu move applications in %.2fs: %.1f M/s, %.2f M states expanded/s)\n",d,nx.size(),app,sec,app/sec/1e6,fr.size()/sec/1e6);fr.swap(nx);}
  // throughput without the hash set, on the last level
  {auto t0=chrono::steady_clock::now();size_t app=0;uint64_t acc=0;size_t lim=min<size_t>(fr.size(),2000000);
    for(size_t i=0;i<lim;i++){State s=unpack(fr[i]);for(const Move&m:MV[s.g]){app++;acc^=canon(doMove(s,m),sym);}}
    double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    printf("expansion + canonicalisation only (no table): %zu applications in %.2fs: %.1f M/s  [%llx]\n",app,sec,app/sec/1e6,(unsigned long long)acc);}
}
