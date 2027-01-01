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
int main(){for(int P:{3,5,7,11}){p=P;N=p*p;int ok=0,bad=0;
 for(int al=1;al<p;al++)for(int be=1;be<p;be++){if(md(al*be)==1)continue;M L=bmw(al,be),A=sud({1,md(-al)},{md(-be),1});if(A.empty()){bad++;continue;}
  // BMW row (a,b) = symbol (u,-x); column (c,d) = column (s,j); BMW symbol (i,b) = row (b,i)
  bool e=true;for(int r=0;r<N;r++)for(int c=0;c<N;c++){int S=A[r][c],x=S/p,u=S%p;int br=u*p+md(-x);int bs=(r%p)*p+r/p;if(L[br][c]!=bs)e=false;}
  // rows, cols, boxes valid
  for(int k=0;k<N;k++){set<int>a,b,d;for(int m=0;m<N;m++){a.insert(A[k][m]);b.insert(A[m][k]);d.insert(A[k/p*p+m/p][k%p*p+m%p]);}if((int)a.size()<N||(int)b.size()<N||(int)d.size()<N)e=false;}
  bool nr=true;for(int z=1;z<p;z++)if(z*z%p==md(al*be))nr=false; if(p<11&&rowham(L)!=nr)e=false;
  e?ok++:bad++;}
 printf("p=%d: L(p,al,be) equals our Sudoku after renaming: %d, fails %d\n",p,ok,bad);fflush(stdout);}
 for(int P:{3,5}){p=P;N=p*p;map<vector<int>,int>cl;set<vector<int>>th;int n=0,oth=0;
  for(int al=1;al<p;al++)for(int be=1;be<p;be++){bool nr=true;for(int z=1;z<p;z++)if(z*z%p==md(al*be))nr=false;if(!nr)continue;M L=bmw(al,be);th.insert(min(canon(L),canon(c132(L))));}
  for(int b1=1;b1<p;b1++)for(int b2=0;b2<p;b2++)for(int d1=0;d1<p;d1++)for(int d2=1;d2<p;d2++){if(!md(b1*d2-b2*d1))continue;
   bool an=true;for(int x=0;x<p;x++)for(int u=0;u<p;u++)if(x||u)if(!md(d1*x*x+(d2-b1)*x*u-b2*u*u))an=false;if(!an)continue;
   M A=sud({b1,b2},{d1,d2});if(A.empty()){puts("bad");continue;}M L(N,vector<int>(N));for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[A[r][c]][c]=r;
   if(!rowham(L))puts("NOT HAM");n++;M T(N,vector<int>(N));for(int r=0;r<N;r++)for(int c=0;c<N;c++)T[c][r]=L[r][c];M U(N,vector<int>(N));for(int r=0;r<N;r++)for(int c=0;c<N;c++)U[L[r][c]][c]=r;oth+=rowham(T)||rowham(U);
   cl[min(canon(L),canon(c132(L)))]++;}
  int in=0;for(auto&t:th)in+=cl.count(t);printf("p=%d: one-exception Ham designs %d, inequivalent classes %zu, BMW classes %zu of which in ours %d; any other Ham conjugate %d\n",p,n,cl.size(),th.size(),in,oth);}
}
