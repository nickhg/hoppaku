// Box-parameterized free-goal color BFS, generalizing research/check4.cpp.
// Build 4x4 gate:  g++ -O3 -std=c++17 -DNN=4 -DPP=2 -DQQ=2 sixbfs.cpp -o bfs4
// Build 6x6     :  g++ -O3 -std=c++17 -DNN=6 -DPP=2 -DQQ=3 sixbfs.cpp -o bfs6
// args: [maxdepth] [type]   type: "ex"=both-extreme only (6x6 smallest type). default no cap, no filter.
#include <bits/stdc++.h>
using namespace std;
#ifndef NN
#define NN 6
#endif
#ifndef PP
#define PP 2
#endif
#ifndef QQ
#define QQ 3
#endif
constexpr int N=NN, P=PP, Q=QQ;         // N x N grid, boxes P (rows) x Q (cols)
constexpr int BPB=N/Q;                   // boxes per band
inline int box(int i){int r=i/N,c=i%N;return (r/P)*BPB + c/Q;}
using Cell=uint8_t;                       // cell value = symbol*N+color, 0..N*N-1 (<=35, 6 bits)
struct Key{array<uint64_t,4> w; bool operator==(const Key&o)const{return w==o.w;}};
struct KeyHash{size_t operator()(const Key&k)const{uint64_t h=1469598103934665603ULL;
  for(uint64_t x:k.w){h^=x;h*=1099511628211ULL;} return (size_t)h;}};
Key pack(const array<Cell,N*N>&s){Key k{{0,0,0,0}};
  for(int i=0;i<N*N;i++){int bit=6*i; k.w[bit>>6]|=(uint64_t)s[i]<<(bit&63);
    int rem=64-(bit&63); if(rem<6) k.w[(bit>>6)+1]|=(uint64_t)s[i]>>rem;}
  return k;}
array<Cell,N*N> unpack(const Key&k){array<Cell,N*N> s;
  for(int i=0;i<N*N;i++){int bit=6*i; uint64_t v=k.w[bit>>6]>>(bit&63);
    int rem=64-(bit&63); if(rem<6) v|=k.w[(bit>>6)+1]<<rem; s[i]=(Cell)(v&63);}
  return s;}

// canonicalize: first-row symbol-fixed; if free, relabel colors by order of symbol-0's tiles
Key canon(array<Cell,N*N> s,bool freeGoal){
  int ps[N]; for(int i=0;i<N;i++) ps[s[i]/N]=i;                 // first row gives symbol map
  for(auto&x:s){int sym=x/N,col=x%N; x=(Cell)(ps[sym]*N+col);}
  if(freeGoal){int pc[N],j=0; for(auto x:s) if(x/N==0) pc[x%N]=j++;
    for(auto&x:s){int sym=x/N,col=x%N; x=(Cell)(sym*N+pc[col]);}}
  return pack(s);
}
// stack profile (k_1..k_{N/Q}); coordinate extreme iff 0 or P.  (symbol grid only)
array<int,N/Q> profile(const array<Cell,N*N>&s){
  array<int,N/Q> ks{};
  for(int st=0; st<N/Q; st++){int k=0;
    for(int d=0; d<N; d++){ vector<int> pos;
      for(int br=0; br<N/P; br++){int found=-1;
        for(int r=P*br;r<P*br+P;r++)for(int c=Q*st;c<Q*st+Q;c++) if((s[r*N+c]/N)==d) found=c-Q*st;
        pos.push_back(found);}
      int par=0; for(int a=0;a<(int)pos.size();a++)for(int b=a+1;b<(int)pos.size();b++) par^=pos[a]>pos[b];
      k+=!par;}
    assert(k%(N/P)==0); ks[st]=k/(N/P);}
  return ks;
}
bool bothExtreme(const array<int,N/Q>&ks){for(int k:ks) if(k!=0 && k!=P) return false; return true;}

// enumerate solved boards (box-monochromatic, home coloring=box), first row fixed; optional type filter
vector<Key> goals(bool freeGoal,bool exOnly){
  vector<Key> g; array<Cell,N*N> s{}; int r[16]={},c[16]={},b[16]={};
  function<void(int)> dfs=[&](int i){
    if(i==N*N){auto ks=profile(s); if(!exOnly||bothExtreme(ks)) g.push_back(canon(s,freeGoal)); return;}
    int rr=i/N,cc=i%N,bb=box(i); int used=r[rr]|c[cc]|b[bb]; int z=((1<<N)-1)&~used;
    if(i<N) z&=1<<i;                                  // first row fixed
    while(z){int j=__builtin_ctz(z),v=1<<j; z^=v;
      s[i]=(Cell)(j*N+bb); r[rr]^=v;c[cc]^=v;b[bb]^=v; dfs(i+1); r[rr]^=v;c[cc]^=v;b[bb]^=v;}};
  dfs(0);
  // dedup canon goals
  unordered_set<Key,KeyHash> seen2; vector<Key> u; for(auto&x:g) if(seen2.insert(x).second) u.push_back(x); return u;
}

// expand all neighbors of state s, calling f(canonKey) for each
template<class F> inline void expand(const array<Cell,N*N>&s,bool freeGoal,F f){
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
    int pa[3][16],pb[3][16],ad[64][3]; vector<int> cells;
    for(int i=0;i<N*N;i++){int sym=s[i]/N; if(sym==a||sym==b){cells.push_back(i);
      auto&p=(sym==a)?pa:pb; p[0][i/N]=i; p[1][i%N]=i; p[2][box(i)]=i;}}
    for(int i:cells){int sym=s[i]/N; auto&p=(sym==a)?pb:pa; ad[i][0]=p[0][i/N]; ad[i][1]=p[1][i%N]; ad[i][2]=p[2][box(i)];}
    vector<char> seen(N*N,0);
    for(int i:cells) if(!seen[i]){ vector<int> t={i}; seen[i]=1;
      for(size_t j=0;j<t.size();j++) for(int m=0;m<3;m++){int u=ad[t[j]][m]; if(!seen[u]){seen[u]=1;t.push_back(u);}}
      for(int m=0;m<3;m++){ auto y=s; for(int j:t) y[j]=s[ad[j][m]]; f(canon(y,freeGoal)); }
    }
  }
}
// --- index audit (small N only): (gridId, sigma_2..sigma_N ranks), colors relabeled so sigma_1=id ---
int perm_rank(const array<int,N>&p){ // Lehmer code rank in [0,N!)
  int used=0,r=0,f=1; for(int i=2;i<=N;i++) f*=i;        // f=N!
  for(int i=0;i<N;i++){ f/=(N-i); int sm=0;
    for(int j=0;j<p[i];j++) if(!(used>>j&1)) sm++;
    r+=sm*f; used|=1<<p[i]; }
  return r; }
int sgn_perm(const array<int,N>&p){ int s=1; for(int i=0;i<N;i++)for(int j=i+1;j<N;j++) if(p[i]>p[j]) s=-s; return s; }
// sigma_d(box)=color of symbol d's tile in that box
array<array<int,N>,N> sigmas(const array<Cell,N*N>&s){ array<array<int,N>,N> sg{};
  for(int i=0;i<N*N;i++){ int sym=s[i]/N,col=s[i]%N,b=box(i); sg[sym][b]=col; } return sg; }
// symbol-layout key (grid), for assigning a dense grid id
uint64_t gridKey(const array<Cell,N*N>&s){ uint64_t h=1469598103934665603ULL;
  for(int i=0;i<N*N;i++){ h^=(uint64_t)(s[i]/N); h*=1099511628211ULL; } return h; }

int main(int argc,char**argv){
  bool freeGoal=true;                                   // pilot: free goal
  int maxd   = (argc>1)? atoi(argv[1]) : 999;
  bool exOnly= (argc>2 && string(argv[2])=="ex");
  bool doIdx = false; for(int i=1;i<argc;i++) if(string(argv[i])=="idx") doIdx=true;
  // stop before a level once the visited set would exceed ~this many states (RAM guard)
  long long cap = (argc>3)? atoll(argv[3]) : (long long)4e18;
  auto t0=chrono::steady_clock::now();
  auto g0 = goals(freeGoal,exOnly);
  unordered_set<Key,KeyHash> vis; vis.reserve(1u<<24);
  vector<Key> cur; for(auto&x:g0){ if(vis.insert(x).second) cur.push_back(x); }
  long long cum=cur.size();
  auto stamp=[&](int d,long long sz){ double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    cout<<"LEVEL "<<d<<" size "<<sz<<" cum "<<cum<<" visited "<<vis.size()
        <<" sec "<<fixed<<setprecision(1)<<sec
        <<" states/sec "<<(long long)(vis.size()/max(sec,1e-9))<<endl; cout.flush(); };
  cout<<"RUN N="<<N<<" box "<<P<<"x"<<Q<<(exOnly?" [both-extreme]":"")<<" maxdepth "<<maxd<<" cap "<<cap<<endl;
  stamp(0,cur.size());
  for(int d=1; d<=maxd && !cur.empty(); d++){
    vector<Key> nxt; bool capped=false;
    for(auto&k:cur){ if((long long)vis.size()>=cap){ capped=true; break; } auto s=unpack(k);
      expand(s,freeGoal,[&](const Key&z){ if((long long)vis.size()<cap && vis.insert(z).second) nxt.push_back(z); }); }
    cum+=nxt.size(); cout<<(capped?"PARTIAL ":""); stamp(d,(long long)nxt.size()); cur.swap(nxt);
    if(capped){ cout<<"STOP: RAM cap reached during level "<<d<<" (level is a lower bound)"<<endl; break; }
  }
  cout<<"DONE visited "<<vis.size()<<endl;

  if(doIdx){
    // assign dense grid ids
    unordered_map<uint64_t,int> gid;
    long long fN=1; for(int i=2;i<=N;i++) fN*=i;               // N!
    long long perGrid=1; for(int d=1;d<N;d++) perGrid*=fN;      // (N!)^(N-1)
    unordered_set<long long> idxSeen; idxSeen.reserve(vis.size()*2);
    long long epsPlus=0, epsMinus=0, collisions=0, minI=LLONG_MAX, maxI=0;
    for(const auto&k:vis){ auto s=unpack(k);
      // grid id
      uint64_t gk=gridKey(s); auto it=gid.find(gk); int g;
      if(it==gid.end()){ g=gid.size(); gid.emplace(gk,g);} else g=it->second;
      // sigmas, relabel so sigma_1 == id  (tau = sigma_1^{-1}, applied as tau o sigma_d)
      auto sg=sigmas(s); array<int,N> inv1{}; for(int b=0;b<N;b++) inv1[sg[1][b]]=b;
      long long eps=1, code=0;
      for(int d=0;d<N;d++){ array<int,N> t; for(int b=0;b<N;b++) t[b]=inv1[sg[d][b]];
        eps*=sgn_perm(t);
        if(d!=1) code=code*fN+perm_rank(t);               // sigma_1 relabeled to id; encode the other N-1
      }
      if(eps>0) epsPlus++; else epsMinus++;
      long long I=(long long)g*perGrid+code;
      minI=min(minI,I); maxI=max(maxI,I);
      if(!idxSeen.insert(I).second) collisions++;
    }
    cout<<"IDX grids "<<gid.size()<<" perGrid(N!)^(N-1) "<<perGrid
        <<" labeledSpace "<<(long long)gid.size()*perGrid<<"\n";
    cout<<"IDX reached "<<vis.size()<<" distinctIndices "<<idxSeen.size()
        <<" collisions "<<collisions<<" epsPlus "<<epsPlus<<" epsMinus "<<epsMinus<<"\n";
    cout<<"IDX minIndex "<<minI<<" maxIndex "<<maxI<<endl;
  }
  return 0;
}
