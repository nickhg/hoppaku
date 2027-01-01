#include <bits/stdc++.h>
using namespace std; typedef vector<vector<int>> M; typedef array<int,2> V; int p,N;
int md(int x){return ((x%p)+p)%p;}
M bmw(int al,int be){M L(N,vector<int>(N));for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++)for(int d=0;d<p;d++){int x,y;
 if(c==0){if(md(al*a+b+d)){x=a;y=al*a+b+d;}else{x=a+be*b;y=0;}}
 else if(md(b+d)==0){x=a+be*b+c;y=0;}else{x=a+c;y=b+d;}
 L[a*p+b][c*p+d]=md(x)*p+md(y);}return L;}
// sudoku: coords of symbol (x,u); stack forms x, exceptional(0) B; band forms u, exceptional(0) D. returns grid A[row][col]
M sud(V B,V D){M A(N,vector<int>(N,-1));for(int b=0;b<p;b++)for(int s=0;s<p;s++)for(int x=0;x<p;x++)for(int u=0;u<p;u++){
 int f=s?x:B[0]*x+B[1]*u,g=b?u:D[0]*x+D[1]*u;int r=b*p+md(s+g),c=s*p+md(b+f);if(A[r][c]>=0)return{};A[r][c]=x*p+u;}return A;}
bool rowham(const M&L){for(int i=0;i<N;i++)for(int j=0;j<i;j++){vector<int>q(N);for(int c=0;c<N;c++)q[L[i][c]]=c;int c=0,n=0;do{c=q[L[j][c]];n++;}while(c);if(n!=N)return false;}return true;}
vector<int> canon(const M&L){vector<int>best;for(int i=0;i<N;i++){vector<int>q(N);for(int c=0;c<N;c++)q[L[i][c]]=c;for(int j=0;j<N;j++)if(j!=i)for(int c0=0;c0<N;c0++){
 vector<int>o(N),sy(N);int c=c0;for(int k=0;k<N;k++){o[k]=c;sy[L[i][c]]=k;c=q[L[j][c]];}
 vector<int>rw(N);for(int r=0;r<N;r++)rw[sy[L[r][o[0]]]]=r;
 vector<int>t;bool less=best.empty();bool stop=false;t.reserve(N*N);for(int k=0;k<N&&!stop;k++)for(int m=0;m<N;m++){int v=sy[L[rw[k]][o[m]]];if(!less){int w=best[k*N+m];if(v>w){stop=true;break;}if(v<w)less=true;}t.push_back(v);}
 if(!stop&&less)best=t;}}return best;}
M c132(const M&L){M R=L;for(int r=0;r<N;r++)for(int c=0;c<N;c++)R[r][L[r][c]]=c;return R;}
M lat(const M&A){M L(N,vector<int>(N));for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[A[r][c]][c]=r;return L;}
// |autotopism group| = number of (row i,row j,start col) giving the same normal form as the first one
long autsize(const M&L){vector<int>ref;long cnt=0;for(int i=0;i<N;i++){vector<int>q(N);for(int c=0;c<N;c++)q[L[i][c]]=c;for(int j=0;j<N;j++)if(j!=i)for(int c0=0;c0<N;c0++){
 vector<int>o(N),sy(N);int c=c0;for(int k=0;k<N;k++){o[k]=c;sy[L[i][c]]=k;c=q[L[j][c]];}vector<int>rw(N);for(int r=0;r<N;r++)rw[sy[L[r][o[0]]]]=r;
 bool same=true;if(ref.empty()){for(int k=0;k<N;k++)for(int m=0;m<N;m++)ref.push_back(sy[L[rw[k]][o[m]]]);}else for(int k=0;k<N&&same;k++)for(int m=0;m<N;m++)if(ref[k*N+m]!=sy[L[rw[k]][o[m]]]){same=false;break;}
 cnt+=same;}}return cnt;}
int main(int ac,char**av){p=atoi(av[1]);N=p*p;int step=ac>2?atoi(av[2]):1;vector<bool>sq(p,false);for(int z=1;z<p;z++)sq[z*z%p]=true;map<long,int>h;int k=0;
 for(int a=1;a<p;a++)for(int d=a;d<p;d++)for(int m=1;m<p;m++){int D=md((a-d)*(a-d)+4*m);if(!D||sq[D])continue;if(k++%step)continue;M L=lat(sud({a,1},{m,d}));if(!rowham(L))puts("?");h[autsize(L)]++;}
 printf("p=%d, autotopism group orders:",p);for(auto&x:h)printf(" %ld=%d*%ld (x%d)",x.first,p*p,x.first/(p*p),x.second);puts("");}
