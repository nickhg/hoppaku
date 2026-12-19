// Theorem (Extreme stratum): components of the trade graph on the all-even 9x9 profile,
// modulo symbol relabelling, via the table decomposition.
// Symbols are (x,y) in F_3^2, index i = 3x+y. A normalised grid is (f1,f2,g1,g2) with f0=x, g0=y and
// every pair (f_s,g_b) orthogonal (i -> (f_s(i),g_b(i)) a bijection onto F_3^2).
// Non-global trades for a symbol pair {u,v}: if f0,f1,f2 all agree on u,v, transpose g_b on {u,v}
// for one b; if g0,g1,g2 all agree, transpose f_s for one s. (b,s in {1,2} suffice for connectivity.)
// Expected output: total 15966720, components 23329, isolated 23328, largest 15943392.
// Rewritten 19 Dec 2026 (the original extreme.cpp of 18 Dec was not kept); shares no code with iso.c/tabs.h.
#include <bits/stdc++.h>
using namespace std;
int main(){
  int X[9],Y[9];for(int i=0;i<9;i++){X[i]=i/3;Y[i]=i%3;}
  auto orth=[](const int*f,const int*g){int s=0;for(int i=0;i<9;i++){int k=f[i]*3+g[i];if(s>>k&1)return false;s|=1<<k;}return true;};
  auto code=[](const int*f){int c=0;for(int i=0;i<9;i++)c=c*3+f[i];return c;};
  vector<array<int,9>> F,G; vector<int> Fi(19683,-1),Gi(19683,-1);
  for(int c=0;c<19683;c++){array<int,9> f;int t=c;for(int i=8;i>=0;i--){f[i]=t%3;t/=3;}
    if(orth(f.data(),Y)){Fi[c]=F.size();F.push_back(f);}
    if(orth(X,f.data())){Gi[c]=G.size();G.push_back(f);}}
  assert(F.size()==216&&G.size()==216);
  static char C[216][216];for(int a=0;a<216;a++)for(int b=0;b<216;b++)C[a][b]=orth(F[a].data(),G[b].data());
  // transposition tables: TF[f][pair] = index of f with values at u,v swapped (or -1 if it leaves the set)
  int PU[36],PV[36],np=0;for(int u=0;u<9;u++)for(int v=u+1;v<9;v++){PU[np]=u;PV[np]=v;np++;}
  static int TF[216][36],TG[216][36];static char EF[216][36],EG[216][36];
  for(int a=0;a<216;a++)for(int p=0;p<36;p++){auto f=F[a];EF[a][p]=f[PU[p]]==f[PV[p]];swap(f[PU[p]],f[PV[p]]);TF[a][p]=Fi[code(f.data())];
    auto g=G[a];EG[a][p]=g[PU[p]]==g[PV[p]];swap(g[PU[p]],g[PV[p]]);TG[a][p]=Gi[code(g.data())];}
  const uint64_t NS=216ull*216*216*216; vector<uint64_t> vis((NS+63)/64,0);
  auto idx=[](int a,int b,int c,int d){return (((uint64_t)a*216+b)*216+c)*216+d;};
  auto valid=[&](int a,int b,int c,int d){return C[a][c]&&C[a][d]&&C[b][c]&&C[b][d];};
  uint64_t total=0,comps=0,iso=0,largest=0; map<uint64_t,uint64_t> sizes; vector<uint32_t> q;
  for(int f1=0;f1<216;f1++)for(int f2=0;f2<216;f2++)for(int g1=0;g1<216;g1++){if(!C[f1][g1]||!C[f2][g1])continue;
   for(int g2=0;g2<216;g2++){if(!C[f1][g2]||!C[f2][g2])continue;total++;
    uint64_t s0=idx(f1,f2,g1,g2);if(vis[s0>>6]>>(s0&63)&1)continue;
    vis[s0>>6]|=1ull<<(s0&63);q.clear();q.push_back((uint32_t)s0);uint64_t sz=0;
    for(size_t h=0;h<q.size();h++){uint32_t s=q[h];sz++;int d=s%216,c=s/216%216,b=s/46656%216,a=s/10077696;
      for(int p=0;p<36;p++){int u=PU[p],v=PV[p];
        auto push=[&](int a2,int b2,int c2,int d2){if(a2<0||b2<0||c2<0||d2<0||!valid(a2,b2,c2,d2)){fprintf(stderr,"move leaves the valid set\n");exit(1);}
          uint64_t t=idx(a2,b2,c2,d2);if(!(vis[t>>6]>>(t&63)&1)){vis[t>>6]|=1ull<<(t&63);q.push_back((uint32_t)t);}};
        if(X[u]==X[v]&&EF[a][p]&&EF[b][p]){push(a,b,TG[c][p],d);push(a,b,c,TG[d][p]);}
        if(Y[u]==Y[v]&&EG[c][p]&&EG[d][p]){push(TF[a][p],b,c,d);push(a,TF[b][p],c,d);}}}
    comps++;if(sz==1)iso++;largest=max(largest,sz);sizes[sz]++;}}
  printf("total %llu components %llu isolated %llu largest %llu\n",(unsigned long long)total,(unsigned long long)comps,(unsigned long long)iso,(unsigned long long)largest);
  for(auto&kv:sizes)printf("  size %llu : %llu component(s)\n",(unsigned long long)kv.first,(unsigned long long)kv.second);
}
