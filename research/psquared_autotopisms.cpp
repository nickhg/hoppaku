// Own count of the autotopism group of each class representative (handoff 87): the number of
// (row pair, start column) choices that give the canonical form equals the number of autotopisms.
#include <bits/stdc++.h>
using namespace std;
int p,N;typedef vector<int> V;
int md(int x){return ((x%p)+p)%p;}
void grid(int a,int b,int c,int d,V&G){G.assign(N*N,-1);
    for(int B=0;B<p;B++)for(int s=0;s<p;s++)for(int x=0;x<p;x++)for(int y=0;y<p;y++){
        int f=s?x:a*x+b*y,g=B?y:c*x+d*y;G[(B*p+md(s+g))*N+s*p+md(B+f)]=x*p+y;}}
long autos(const V&L){V best;long cnt=0;V q(N),o(N),sy(N),t(N*N),rw(N);
    for(int i=0;i<N;i++){for(int c=0;c<N;c++)q[L[i*N+c]]=c;
        for(int j=0;j<N;j++)if(j!=i)for(int c0=0;c0<N;c0++){
            int c=c0;for(int k=0;k<N;k++){o[k]=c;sy[L[i*N+c]]=k;c=q[L[j*N+c]];}
            for(int r=0;r<N;r++)rw[sy[L[r*N+o[0]]]]=r;
            int cmp=best.empty()?-1:0;
            for(int k=0;k<N&&cmp<=0;k++)for(int m=0;m<N;m++){int v=sy[L[rw[k]*N+o[m]]];t[k*N+m]=v;
                if(cmp==0){if(v<best[k*N+m])cmp=-1;else if(v>best[k*N+m]){cmp=1;break;}}}
            if(cmp<0){best=t;cnt=1;}else if(cmp==0)cnt++;}}
    return cnt;}
int main(int argc,char**argv){p=atoi(argv[1]);N=p*p;vector<bool> sq(p,false);for(int z=1;z<p;z++)sq[z*z%p]=true;
    map<long,int> hist;int n=0;V G;
    for(int a=1;a<p;a++)for(int d=a;d<p;d++)for(int m=1;m<p;m++){int D=md((d-a)*(d-a)+4*m);if(!D||sq[D])continue;
        grid(a,1,m,d,G);V L(N*N);for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[G[r*N+c]*N+c]=r;
        hist[autos(L)]++;n++;}
    printf("p=%d: %d classes; autotopism group orders:",p,n);for(auto&e:hist)printf(" %ld (x%d)",e.first,e.second);printf("; p^2(p-1)=%d\n",p*p*(p-1));}
