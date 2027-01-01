// Handoff 90 check (cc, own program, no nauty): order of the full autotopism group of random
// trade-isolated affine p^2 x p^2 grids, by backtracking with propagation on (row, column, symbol)
// images. Usage: affaut p count seed.  Prints the group orders and whether the p-part is p^2.
#include <bits/stdc++.h>
using namespace std;
int p,N;typedef vector<int> V;V L,colOf,rowOf; // L[r*N+c]=s, colOf[r*N+s]=c, rowOf[c*N+s]=r
int md(int x){return ((x%p)+p)%p;}
struct St{V a,b,g,ai,bi,gi;};
bool setv(St&S,int kind,int x,int y,vector<pair<int,int>>&q){
    V&m=kind==0?S.a:kind==1?S.b:S.g;V&mi=kind==0?S.ai:kind==1?S.bi:S.gi;
    if(m[x]>=0)return m[x]==y;if(mi[y]>=0)return false;m[x]=y;mi[y]=x;q.push_back({kind,x});return true;}
bool prop(St&S,vector<pair<int,int>>&q){
    while(!q.empty()){auto [k,x]=q.back();q.pop_back();
        if(k==0){int r=x,i=S.a[r];
            for(int c=0;c<N;c++)if(S.b[c]>=0){if(!setv(S,2,L[r*N+c],L[i*N+S.b[c]],q))return false;}
            for(int s=0;s<N;s++)if(S.g[s]>=0){if(!setv(S,1,colOf[r*N+s],colOf[i*N+S.g[s]],q))return false;}}
        else if(k==1){int c=x,j=S.b[c];
            for(int r=0;r<N;r++)if(S.a[r]>=0){if(!setv(S,2,L[r*N+c],L[S.a[r]*N+j],q))return false;}
            for(int s=0;s<N;s++)if(S.g[s]>=0){if(!setv(S,0,rowOf[c*N+s],rowOf[j*N+S.g[s]],q))return false;}}
        else{int s=x,t=S.g[s];
            for(int r=0;r<N;r++)if(S.a[r]>=0){if(!setv(S,1,colOf[r*N+s],colOf[S.a[r]*N+t],q))return false;}
            for(int c=0;c<N;c++)if(S.b[c]>=0){if(!setv(S,0,rowOf[c*N+s],rowOf[S.b[c]*N+t],q))return false;}}}
    return true;}
long cnt(const St&S){int k=-1,x=-1;
    if(S.a[0]<0){k=0;x=0;}else if(S.b[0]<0){k=1;x=0;} // one row, one column, then rows
    for(int r=0;r<N&&k<0;r++)if(S.a[r]<0){k=0;x=r;}
    for(int c=0;c<N&&k<0;c++)if(S.b[c]<0){k=1;x=c;}
    if(k<0)return 1; // rows and columns all set => symbols set
    long n=0;for(int y=0;y<N;y++){St T=S;vector<pair<int,int>>q;if(setv(T,k,x,y,q)&&prop(T,q))n+=cnt(T);}
    return n;}
long order(){St S;S.a=S.b=S.g=S.ai=S.bi=S.gi=V(N,-1);return cnt(S);}
int dirn(int x,int y){if(x==0)return p;for(int z=0;z<p;z++)if(md(z*x-y)==0)return z;return -1;}
void build(const vector<array<int,2>>&f,const vector<array<int,2>>&g){L.assign(N*N,-1);colOf.assign(N*N,-1);rowOf.assign(N*N,-1);
    for(int b=0;b<p;b++)for(int s=0;s<p;s++)for(int x=0;x<p;x++)for(int y=0;y<p;y++){
        int r=p*b+md(s+g[b][0]*x+g[b][1]*y),c=p*s+md(b+f[s][0]*x+f[s][1]*y),d=x*p+y;
        if(L[r*N+c]>=0){puts("not a grid");exit(1);}L[r*N+c]=d;colOf[r*N+d]=c;rowOf[c*N+d]=r;}}
bool ham(const vector<array<int,2>>&f,const vector<array<int,2>>&g){
    for(int x=0;x<p;x++)for(int y=0;y<p;y++){if(!x&&!y)continue;int b=0,s=0,n=0;
        do{s=md(s+g[b][0]*x+g[b][1]*y);b=md(b-f[s][0]*x-f[s][1]*y);n++;}while(b||s);if(n!=N)return false;}
    return true;}
int main(int argc,char**argv){p=atoi(argv[1]);N=p*p;int T=atoi(argv[2]);mt19937 R(atoi(argv[3]));
    auto rnd=[&](int n){return (int)(R()%n);};map<long,int> hist;int bad=0,h=0,done=0;
    vector<array<int,2>> al;for(int x=0;x<p;x++)for(int y=0;y<p;y++)if(x||y)al.push_back({x,y});
    while(done<T){ // split the p+1 directions at random into stack side, band side, unused
        vector<int> side(p+1);for(auto&v:side)v=rnd(3);
        vector<array<int,2>> F,G;for(auto&w:al){int s=side[dirn(w[0],w[1])];if(s==0)F.push_back(w);if(s==1)G.push_back(w);}
        if(F.empty()||G.empty())continue;
        if(rnd(2)){shuffle(F.begin(),F.end(),R);shuffle(G.begin(),G.end(),R);F.resize(min<size_t>(F.size(),2+rnd(2)));G.resize(min<size_t>(G.size(),2+rnd(2)));}
        vector<array<int,2>> f(p),g(p);set<int> df,dg;
        for(auto&w:f){w=F[rnd(F.size())];df.insert(dirn(w[0],w[1]));}for(auto&w:g){w=G[rnd(G.size())];dg.insert(dirn(w[0],w[1]));}
        if(df.size()<2||dg.size()<2)continue;
        build(f,g);long o=order();hist[o]++;h+=ham(f,g);int e=0;long q=o;while(q%p==0){q/=p;e++;}bad+=e!=2;done++;}
    printf("p=%d: %d trade-isolated affine grids (%d symbol-Hamiltonian); p-part not p^2: %d; orders:",p,T,h,bad);
    for(auto&e:hist)printf(" %ld (x%d)",e.first,e.second);puts("");
    if(p==5){vector<array<int,2>> f(5,{1,0}),g={{0,1},{1,1},{0,1},{1,1},{2,1}};build(f,g);printf("control (one stack direction, p=5): order %ld\n",order());}
    if(p==3){vector<array<int,2>> f={{1,0},{1,0},{0,1}},g={{1,1},{1,1},{1,2}};build(f,g);printf("known symbol-Hamiltonian grid, p=3: order %ld (expect 18)\n",order());}}
