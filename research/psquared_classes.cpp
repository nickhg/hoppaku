// Own count of classes: grids with one exceptional stack and one exceptional band, symbol-Hamiltonian,
// up to row/column permutations, relabeling and transposition. Two tools: a canonical form, and the
// cycle-type invariant (a lower bound that uses no canonical form).
#include <bits/stdc++.h>
using namespace std;
int p,N;typedef vector<int> V;
int md(int x){return ((x%p)+p)%p;}
// grid in the paper's layout; forms (cx,cy); stack 0 and band 0 exceptional
bool grid(int f[2],int fe[2],int g[2],int ge[2],V&G){G.assign(N*N,-1);
    for(int b=0;b<p;b++)for(int s=0;s<p;s++)for(int x=0;x<p;x++)for(int y=0;y<p;y++){
        int*F=s?f:fe,*H=b?g:ge;int r=b*p+md(s+H[0]*x+H[1]*y),c=s*p+md(b+F[0]*x+F[1]*y);
        if(G[r*N+c]>=0)return false;G[r*N+c]=x*p+y;}
    return true;}
V bysym(const V&G,bool tr){V L(N*N);for(int r=0;r<N;r++)for(int c=0;c<N;c++){int d=G[r*N+c];if(tr)L[d*N+r]=c;else L[d*N+c]=r;}return L;} // L[sym][col]=row
bool rowham(const V&L){for(int i=0;i<N;i++)for(int j=0;j<i;j++){V q(N);for(int c=0;c<N;c++)q[L[i*N+c]]=c;int c=0,n=0;do{c=q[L[j*N+c]];n++;}while(c);if(n!=N)return false;}return true;}
V canon(const V&L){V best;V q(N),o(N),sy(N),t(N*N);
    for(int i=0;i<N;i++){for(int c=0;c<N;c++)q[L[i*N+c]]=c;
        for(int j=0;j<N;j++)if(j!=i)for(int c0=0;c0<N;c0++){
            int c=c0;for(int k=0;k<N;k++){o[k]=c;sy[L[i*N+c]]=k;c=q[L[j*N+c]];}
            for(int r=0;r<N;r++){int lead=sy[L[r*N+o[0]]];for(int m=0;m<N;m++)t[lead*N+m]=sy[L[r*N+o[m]]];}
            if(best.empty()||t<best)best=t;}}
    return best;}
V ctypes(const V&G,bool tr){map<V,int> cnt;   // cycle types of all pairs of lines (rows, or columns if tr)
    for(int i=0;i<N;i++)for(int j=0;j<i;j++){V q(N),seen(N,0),ty;
        auto at=[&](int l,int k){return tr?G[k*N+l]:G[l*N+k];};
        for(int k=0;k<N;k++)q[at(i,k)]=k;
        for(int k0=0;k0<N;k0++)if(!seen[k0]){int k=k0,n=0;while(!seen[k]){seen[k]=1;k=q[at(j,k)];n++;}ty.push_back(n);}
        sort(ty.begin(),ty.end());cnt[ty]++;}
    V out;for(auto&e:cnt){out.push_back(-1);out.insert(out.end(),e.first.begin(),e.first.end());out.push_back(-2);out.push_back(e.second);}return out;}
int main(int argc,char**argv){p=atoi(argv[1]);N=p*p;
    set<V> ours,theirs;set<pair<V,V>> oinv,tinv;long nd=0,nt=0;V G;
    int f[2]={1,0},g[2]={0,1};
    for(int b1=0;b1<p;b1++)for(int b2=0;b2<p;b2++)for(int d1=0;d1<p;d1++)for(int d2=0;d2<p;d2++){
        int fe[2]={b1,b2},ge[2]={d1,d2};
        if(!b1||!d2||!md(b1*d2-b2*d1))continue;             // independence of the four forms across the axes
        if(!grid(f,fe,g,ge,G)){puts("invalid");return 1;}
        V L=bysym(G,false);if(!rowham(L))continue;nd++;
        V c=min(canon(L),canon(bysym(G,true)));V a=ctypes(G,false),b=ctypes(G,true);pair<V,V> iv=minmax(a,b);
        ours.insert(c);oinv.insert(iv);
        // the Bryant-Maenhaut-Wanless members: exceptional stack x+beta*y... in these coordinates fe=(1,-alpha), ge=(-beta,1)
        if(b1==1&&d2==1&&b2&&d1){theirs.insert(c);tinv.insert(iv);nt++;}
    }
    bool sub=includes(ours.begin(),ours.end(),theirs.begin(),theirs.end());
    printf("p=%d: symbol-Hamiltonian designs %ld, classes %zu (distinct cycle-type invariants %zu); BMW members %ld, classes %zu (invariants %zu); BMW classes among ours: %s\n",p,nd,ours.size(),oinv.size(),nt,theirs.size(),tinv.size(),sub?"yes":"no");
}
