// Staged (box-by-box) upper bound and one-color-projection lower bound for the free-goal trade puzzle.
// Build: g++ -O3 -march=native -DNN=6 -DPP=2 -DQQ=3 stage.cpp -o stage6 ; -DNN=4 -DPP=2 -DQQ=2 for 4x4
#include <bits/stdc++.h>
using namespace std;
#ifndef NN
#define NN 6
#define PP 2
#define QQ 3
#endif
const int N=NN, C=N*N, NB=N;
static inline int boxof(int r,int c){return (r/PP)*(N/QQ)+c/QQ;}
typedef array<uint8_t,NN*NN> Grid;
vector<Grid> grids; unordered_map<string,int> gid;
string key(const Grid&g){return string((const char*)g.data(),C);}
void gen(Grid&g,int pos,vector<int>&rm,vector<int>&cm,vector<int>&bm){
  if(pos==C){gid[key(g)]=grids.size();grids.push_back(g);return;}
  int r=pos/N,c=pos%N,b=boxof(r,c);
  for(int v=0;v<N;v++){int m=1<<v;if(rm[r]&m||cm[c]&m||bm[b]&m)continue;
    g[pos]=v;rm[r]|=m;cm[c]|=m;bm[b]|=m;gen(g,pos+1,rm,cm,bm);rm[r]^=m;cm[c]^=m;bm[b]^=m;}
}
struct Move{int ng;uint8_t a,b,moved;uint8_t na[NN],nb[NN];bool relab;};
vector<vector<Move>> moves; // per grid
void buildMoves(int id){
  const Grid&g=grids[id]; vector<Move>&out=moves[id];
  int cellOf[NN][NN]; // cellOf[symbol][box]
  for(int i=0;i<C;i++)cellOf[g[i]][boxof(i/N,i%N)]=i;
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
    int rowm[NN*NN],colm[NN*NN],boxm[NN*NN];
    int ra[NN],rb[NN],ca[NN],cb[NN];
    for(int i=0;i<C;i++){ if(g[i]==a){ra[i/N]=i;ca[i%N]=i;} if(g[i]==b){rb[i/N]=i;cb[i%N]=i;} }
    vector<int> cells;
    for(int i=0;i<C;i++) if(g[i]==a||g[i]==b){cells.push_back(i);int o=(g[i]==a)?b:a;
      rowm[i]=(o==b)?rb[i/N]:ra[i/N]; colm[i]=(o==b)?cb[i%N]:ca[i%N]; boxm[i]=cellOf[o][boxof(i/N,i%N)];}
    vector<char> seen(C,0);
    for(int s:cells) if(!seen[s]){
      vector<int> comp={s};seen[s]=1;
      for(size_t j=0;j<comp.size();j++){int x=comp[j];for(int y:{rowm[x],colm[x],boxm[x]})if(!seen[y]){seen[y]=1;comp.push_back(y);}}
      vector<char> in(C,0);for(int x:comp)in[x]=1;
      Grid h=g;for(int x:comp)h[x]=(g[x]==a)?b:a;
      bool relab=false; if(h[a]!=a){relab=true;for(int i=0;i<C;i++){if(h[i]==a)h[i]=b;else if(h[i]==b)h[i]=a;}}
      for(int i=0;i<N;i++)assert(h[i]==i);
      auto it=gid.find(key(h));assert(it!=gid.end());
      for(int mode=0;mode<3;mode++){
        Move m;m.ng=it->second;m.a=a;m.b=b;m.relab=relab;m.moved=0;
        for(int X=0;X<NB;X++){
          int xa=cellOf[a][X],xb=cellOf[b][X];
          int *mt=(mode==0)?rowm:(mode==1)?colm:boxm;
          m.na[X]=in[xa]?boxof(mt[xa]/N,mt[xa]%N):X;
          m.nb[X]=in[xb]?boxof(mt[xb]/N,mt[xb]%N):X;
          if(m.na[X]!=X||m.nb[X]!=X)m.moved|=1<<X;
        }
        out.push_back(m);
      }
    }
  }
}
int main(int argc,char**argv){
  int wantSize=argc>1?atoi(argv[1]):0;
  Grid g;for(int i=0;i<N;i++)g[i]=i;
  vector<int> rm(N,0),cm(N,0),bm(N,0);
  for(int i=0;i<N;i++){rm[0]|=1<<i;cm[i]|=1<<i;bm[boxof(0,i)]|=1<<i;}
  gen(g,N,rm,cm,bm);
  int G=grids.size();fprintf(stderr,"grids %d\n",G);
  moves.assign(G,{});for(int i=0;i<G;i++)buildMoves(i);
  // components
  vector<int> comp(G,-1);vector<vector<int>> comps;
  for(int s=0;s<G;s++)if(comp[s]<0){vector<int> q={s};comp[s]=comps.size();for(size_t j=0;j<q.size();j++)for(auto&m:moves[q[j]])if(comp[m.ng]<0){comp[m.ng]=comps.size();q.push_back(m.ng);}comps.push_back(q);}
  map<int,int> hist;for(auto&c:comps)hist[c.size()]++;
  for(auto&kv:hist)fprintf(stderr,"component size %d x %d\n",kv.first,kv.second);
  vector<int> use; for(auto&c:comps)if(wantSize==0||(int)c.size()==wantSize){use=c;break;}
  int L=use.size();vector<int> loc(G,-1);for(int i=0;i<L;i++)loc[use[i]]=i;
  size_t mavg=0;for(int x:use)mavg+=moves[x].size();
  fprintf(stderr,"using component of %d grids, avg moves %.1f\n",L,(double)mavg/L);
  if(getenv("CHECK")){
    size_t mxdeg=0; map<string,long> hist[3];
    for(int x:use){ mxdeg=max(mxdeg,moves[x].size()); for(size_t i=0;i<moves[x].size();i++){auto&m=moves[x][i];int mode=i%3;
        // cycle type of na as a permutation of boxes, plus whether nb is inverse of na
        vector<int> cyc;vector<char> sn(NB,0);for(int X=0;X<NB;X++)if(!sn[X]){int l=0,y=X;while(!sn[y]){sn[y]=1;y=m.na[y];l++;}if(l>1)cyc.push_back(l);}
        sort(cyc.begin(),cyc.end());string t="[";for(int l:cyc)t+=to_string(l)+",";t+="]";
        bool inv=true,same=true;for(int X=0;X<NB;X++){if(m.nb[m.na[X]]!=X)inv=false;if(m.nb[X]!=m.na[X])same=false;}
        t+=inv?" nb=na^-1":" nb!=na^-1"; t+=same?" nb=na":"";
        hist[mode][t]++; }}
    printf("max moves per grid %zu\n",mxdeg);
    const char*nm[3]={"Rows","Columns","Boxes"};
    for(int md=0;md<3;md++)for(auto&kv:hist[md])printf("%s  cycles %s : %ld\n",nm[md],kv.first.c_str(),kv.second);
    return 0; }
  int M=1;for(int i=0;i<N;i++)M*=N; int w[NN];w[0]=1;for(int i=1;i<N;i++)w[i]=w[i-1]*N;
  size_t S=(size_t)L*M;
  vector<uint8_t> best(S);
  vector<int> U(1<<NB,-1);
  // order masks by decreasing popcount
  vector<int> masks;for(int k=0;k<(1<<NB);k++)masks.push_back(k);
  sort(masks.begin(),masks.end(),[](int x,int y){int px=__builtin_popcount(x),py=__builtin_popcount(y);return px!=py?px>py:x<y;});
  map<int,pair<int,int>> stageRange; // popcount -> min/max of D(K)=max_state min_X dX
  for(int K:masks){
    int pc=__builtin_popcount(K);
    if(pc>=NB-1){U[K]=0;continue;}
    fill(best.begin(),best.end(),255);
    vector<uint8_t> mind; if(pc==0||true) mind.assign(S,255);
    vector<int> Xs;for(int X=0;X<NB;X++)if(!(K>>X&1))Xs.push_back(X);
    vector<vector<uint8_t>> dXs(Xs.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int xi=0;xi<(int)Xs.size();xi++){int X=Xs[xi];
      vector<uint8_t>&dX=dXs[xi];dX.assign(S,255);
      vector<uint32_t> fr,nx;
      int code=0;for(int d=0;d<N;d++)code+=X*w[d];
      for(int i=0;i<L;i++){size_t s=(size_t)i*M+code;dX[s]=0;fr.push_back(s);}
      int dist=0;
      while(!fr.empty()){
        nx.clear();
        for(uint32_t s:fr){int gi=s/M,cd=s%M;int p[NN];int t=cd;for(int d=0;d<N;d++){p[d]=t%N;t/=N;}
          for(auto&m:moves[use[gi]]){ if(m.moved&K)continue;
            int pa=m.na[p[m.a]],pb=m.nb[p[m.b]];
            int nc=cd-p[m.a]*w[m.a]-p[m.b]*w[m.b];
            if(m.relab)nc+=pa*w[m.b]+pb*w[m.a]; else nc+=pa*w[m.a]+pb*w[m.b];
            size_t ns=(size_t)loc[m.ng]*M+nc;
            if(dX[ns]==255){dX[ns]=dist+1;nx.push_back(ns);}
          }}
        fr.swap(nx);dist++;
      }
    }
    for(int xi=0;xi<(int)Xs.size();xi++){int X=Xs[xi];auto&dX=dXs[xi];
      int add=U[K|(1<<X)];
      for(size_t s=0;s<S;s++)if(dX[s]!=255){int v=min(254,dX[s]+add);if(v<best[s])best[s]=v;if(dX[s]<mind[s])mind[s]=dX[s];}
      vector<uint8_t>().swap(dX);
    }
    // max over valid states (digits not in K)
    int mx=0,dmx=0;size_t unreach=0,valid=0;
    for(int cd=0;cd<M;cd++){int t=cd;bool ok=true;for(int d=0;d<N;d++){if(K>>(t%N)&1){ok=false;break;}t/=N;}if(!ok)continue;
      for(int i=0;i<L;i++){size_t s=(size_t)i*M+cd;valid++;if(best[s]==255){unreach++;continue;}mx=max(mx,(int)best[s]);dmx=max(dmx,(int)mind[s]);}}
    size_t expectUn=(pc==NB-2)?valid/2:0; if(unreach>expectUn){mx=200;} U[K]=mx;
    auto&sr=stageRange[pc];if(sr.first==0&&sr.second==0)sr={dmx,dmx};else{sr.first=min(sr.first,dmx);sr.second=max(sr.second,dmx);}
    fprintf(stderr,"K=%02x done=%d  stageMax=%d  U=%d  valid=%zu unreachable=%zu\n",K,pc,dmx,mx,valid,unreach);
    if(pc==0)printf("LOWER BOUND (one-color projection, unrestricted): %d\n",dmx);
  }
  for(auto&kv:stageRange)printf("boxes done=%d: stage worst case ranges %d..%d over choices of finished boxes\n",kv.first,kv.second.first,kv.second.second);
  printf("UPPER BOUND (staged, restricted moves): %d\n",U[0]);
}
