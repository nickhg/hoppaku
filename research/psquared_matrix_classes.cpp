// Own recount for handoff 86. Designs by the matrix M=[[a,b],[c,d]]: phi=x, psi=y, phi'=a x+b y, psi'=c x+d y.
// For every design (p<=5) or three designs per triple ({a,d},bc) (p=7): matrix criterion vs cycles, and classes by canonical form.
#include <bits/stdc++.h>
using namespace std;
int p,N;typedef vector<int> V;
int md(int x){return ((x%p)+p)%p;}
void grid(int a,int b,int c,int d,V&G){G.assign(N*N,-1);
    for(int B=0;B<p;B++)for(int s=0;s<p;s++)for(int x=0;x<p;x++)for(int y=0;y<p;y++){
        int f=s?x:a*x+b*y,g=B?y:c*x+d*y;int r=B*p+md(s+g),cc=s*p+md(B+f);
        if(G[r*N+cc]>=0){puts("invalid");exit(1);}G[r*N+cc]=x*p+y;}}
V bysym(const V&G,bool tr){V L(N*N);for(int r=0;r<N;r++)for(int c=0;c<N;c++){int d=G[r*N+c];if(tr)L[d*N+r]=c;else L[d*N+c]=r;}return L;}
bool rowham(const V&L){for(int i=0;i<N;i++)for(int j=0;j<i;j++){V q(N);for(int c=0;c<N;c++)q[L[i*N+c]]=c;int c=0,n=0;do{c=q[L[j*N+c]];n++;}while(c);if(n!=N)return false;}return true;}
V canon(const V&L){V best;V q(N),o(N),sy(N),t(N*N),rw(N);
    for(int i=0;i<N;i++){for(int c=0;c<N;c++)q[L[i*N+c]]=c;
        for(int j=0;j<N;j++)if(j!=i)for(int c0=0;c0<N;c0++){
            int c=c0;for(int k=0;k<N;k++){o[k]=c;sy[L[i*N+c]]=k;c=q[L[j*N+c]];}
            for(int r=0;r<N;r++)rw[sy[L[r*N+o[0]]]]=r;
            int cmp=best.empty()?-1:0;                       // rows in sorted order; stop as soon as larger
            for(int k=0;k<N&&cmp<=0;k++)for(int m=0;m<N;m++){int v=sy[L[rw[k]*N+o[m]]];t[k*N+m]=v;
                if(cmp==0){if(v<best[k*N+m])cmp=-1;else if(v>best[k*N+m]){cmp=1;break;}}}
            if(cmp<0)best=t;}}
    return best;}
int main(int argc,char**argv){p=atoi(argv[1]);N=p*p;bool all=p<=5;
    vector<bool> sq(p,false);for(int z=1;z<p;z++)sq[z*z%p]=true;
    map<V,set<array<int,3>>> cl;map<array<int,3>,set<V>> bytr;long tested=0,mism=0,hamn=0;V G;
    for(int a=1;a<p;a++)for(int d=1;d<p;d++)for(int b=0;b<p;b++)for(int c=0;c<p;c++){
        if(!md(a*d-b*c))continue;
        int D=md((d-a)*(d-a)+4*b*c);bool irr=D&&!sq[D];
        if(!all){ if(!irr){ if((a*7+d*3+b+c)%11)continue; }            // a sample of the reducible ones
                  else if(!(b==1||b==2||c==1))continue; }              // up to three designs per ordered (a,d,bc)
        grid(a,b,c,d,G);V L=bysym(G,false);bool h=rowham(L);tested++;mism+=(h!=irr);
        if(!h)continue;hamn++;
        V cn=min(canon(L),canon(bysym(G,true)));array<int,3> t={min(a,d),max(a,d),md(b*c)};
        cl[cn].insert(t);bytr[t].insert(cn);}
    int multi=0,split=0;for(auto&x:cl)if(x.second.size()>1)multi++;for(auto&x:bytr)if(x.second.size()>1)split++;
    printf("p=%d: designs tested %ld, symbol-Hamiltonian %ld, criterion mismatches %ld; classes %zu; triples %zu; classes holding two triples %d; triples split over two classes %d; p(p-1)^2/4=%d\n",
        p,tested,hamn,mism,cl.size(),bytr.size(),multi,split,p*(p-1)*(p-1)/4);}
