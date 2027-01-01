// Independent check for handoff 84. Works on the actual p^2 x p^2 grid, cell by cell.
#include <bits/stdc++.h>
using namespace std;
int p,N;
struct F{int a,b,c;};                       // form a*x+b*y+c on F_p^2
int ev(const F&f,int x,int y){return ((f.a*x+f.b*y+f.c)%p+p)%p;}
bool indep(const F&f,const F&g){return ((f.a*g.b-f.b*g.a)%p+p)%p!=0;}
vector<int> G,rc,cr;                        // G[r*N+c]=sym ; rc[r*N+sym]=col ; cr[c*N+sym]=row
bool build(const vector<F>&fs,const vector<F>&gb){   // fs per stack, gb per band
    G.assign(N*N,-1);rc.assign(N*N,-1);cr.assign(N*N,-1);
    for(int b=0;b<p;b++)for(int s=0;s<p;s++)for(int x=0;x<p;x++)for(int y=0;y<p;y++){
        int r=b*p+(s+ev(gb[b],x,y))%p, c=s*p+(b+ev(fs[s],x,y))%p, d=x*p+y;
        if(G[r*N+c]!=-1)return false; G[r*N+c]=d;
        if(rc[r*N+d]!=-1||cr[c*N+d]!=-1)return false; rc[r*N+d]=c;cr[c*N+d]=r;
    }
    // full Sudoku validity, checked from the grid itself
    for(int i=0;i<N;i++){vector<char>R(N),C(N),B(N);
        for(int j=0;j<N;j++){int a=G[i*N+j],b2=G[j*N+i],c2=G[((i/p)*p+j/p)*N+(i%p)*p+j%p];
            if(a<0||b2<0||c2<0||R[a]++||C[b2]++||B[c2]++)return false;}}
    return true;
}
bool hampair(int a,int d){int r=0,n=0,r0=0;do{int c=rc[r*N+d];r=cr[c*N+a];n++;}while(r!=r0);return n==N;}
bool ham(){for(int a=0;a<N;a++)for(int d=0;d<a;d++)if(!hampair(a,d))return false;return true;}
vector<int> uf;int fd(int x){while(uf[x]!=x)x=uf[x]=uf[uf[x]];return x;}
bool isolated(){
    vector<int> br(N*N);                    // br[box*N+sym]=row
    for(int r=0;r<N;r++)for(int c=0;c<N;c++)br[((r/p)*p+c/p)*N+G[r*N+c]]=r;
    for(int a=0;a<N;a++)for(int d=0;d<a;d++){
        uf.resize(2*N);iota(uf.begin(),uf.end(),0);int comp=2*N;   // node: a in row r = r ; d in row r = N+r
        auto un=[&](int x,int y){x=fd(x);y=fd(y);if(x!=y){uf[x]=y;comp--;}};
        for(int r=0;r<N;r++){un(r,N+r);                            // same row
            int c=rc[r*N+a];un(r,N+cr[c*N+d]);                     // same column
            int box=(r/p)*p+c/p;un(r,N+br[box*N+d]);}              // same box
        if(comp!=1)return false;}
    return true;
}
int main(int argc,char**argv){
    p=atoi(argv[1]);N=p*p;string mode=argv[2];mt19937 rng(12345+p);
    auto rnd=[&](){return (int)(rng()%p);};
    if(mode=="crit"){           // a=x,b=y, all c,d, 4 placements, random constants: criterion vs cycles
        long tot=0,hamc=0,bad=0;int pl[4][2]={{0,0},{p-1,1},{1,p-1},{p/2,p/2}};
        for(int c1=1;c1<p;c1++)for(int c2=1;c2<p;c2++)for(int d1=1;d1<p;d1++)for(int d2=1;d2<p;d2++)for(auto&q:pl){
            vector<F>fs(p),gb(p);
            for(int s=0;s<p;s++)fs[s]= s==q[0]?F{0,1,rnd()}:F{1,0,rnd()};
            for(int b=0;b<p;b++)gb[b]= b==q[1]?F{d1,d2,rnd()}:F{c1,c2,rnd()};
            if(!build(fs,gb)){puts("INVALID");return 1;}
            // Q=a d - b c = x(d1x+d2y) - y(c1x+c2y)
            bool aniso=true;for(int x=0;x<p;x++)for(int y=0;y<p;y++)if((x||y)&&((x*(d1*x+d2*y)-y*(c1*x+c2*y))%p+p)%p==0)aniso=false;
            bool h=ham();tot++;hamc+=h;bad+=(h!=aniso);}
        printf("p=%d criterion: designs %ld, symbol-Hamiltonian %ld, mismatches %ld\n",p,tot,hamc,bad);
    }else if(mode=="fam"){      // corollary family, every n
        for(int n=2;n<p;n++){bool res=false;for(int t=1;t<p;t++)if(t*t%p==n)res=true;
            vector<F>fs(p,F{1,0,0}),gb(p,F{1,n,0});fs[p-1]=F{0,1,0};gb[p-1]=F{1,1,0};
            bool v=build(fs,gb);bool iso=v&&isolated(),h=v&&ham();
            printf("p=%d n=%d %s: valid %d isolated %d symbol-Hamiltonian %d %s\n",p,n,res?"residue":"nonresidue",v,iso,h,(v&&iso&&h==!res)?"ok":"MISMATCH");
            if(argc>3&&n==atoi(argv[3])){for(int i=0;i<N*N;i++)printf("%d%s",G[i]+1,i%N==N-1?"\n":" ");}}
    }else if(mode=="rand"){     // random designs with independence and spanning: valid and isolated?
        int want=atoi(argv[3]),ok=0,done=0;
        while(done<want){vector<F>fs(p),gb(p);
            for(auto&f:fs)do f=F{rnd(),rnd(),rnd()};while(!f.a&&!f.b);
            for(auto&g:gb)do g=F{rnd(),rnd(),rnd()};while(!g.a&&!g.b);
            bool good=true,sf=false,sg=false;
            for(auto&f:fs)for(auto&g:gb)good&=indep(f,g);
            for(auto&f:fs)sf|=indep(f,fs[0]);for(auto&g:gb)sg|=indep(g,gb[0]);
            if(!good||!sf||!sg)continue;done++;
            if(build(fs,gb)&&isolated())ok++;}
        printf("p=%d random designs: %d of %d valid and trade-isolated\n",p,ok,done);
    }
}
