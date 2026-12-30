// Every 9x9 Sudoku grid (mod relabelling) in which all 36 symbol pairs form one 18-cell component.
// A grid is 9 disjoint "templates" (cells of one symbol). Row/column permutations inside bands/stacks act
// regularly on the 6^6=46656 templates, so fix one template T1 and list all 9-sets containing it.
#include <bits/stdc++.h>
using namespace std;typedef unsigned __int128 B;typedef array<int,9> T; // T[box]=cell
static int P6[6][3];vector<T> tp;vector<B> mk;
B mask(const T&t){B m=0;for(int c:t)m|=(B)1<<c;return m;}
bool conn(const T&x,const T&y){int seen=1;int st[9],n=0;st[n++]=0;auto bx=[](int c){return c/27*3+c%9/3;};
 int ro[9],co[9];for(int c:y){ro[c/9]=bx(c);co[c%9]=bx(c);} // box X's x-cell -> y-cell in same row/col -> its box
 while(n){int b=st[--n];for(int d:{ro[x[b]/9],co[x[b]%9]})if(!(seen>>d&1)){seen|=1<<d;st[n++]=d;}}
 return seen==511;} // boxes joined by directed permutation edges: strongly connected iff connected
vector<vector<uint64_t>> adj;vector<int> nb;vector<array<int,8>> sol;int W;vector<vector<int>> bycell(81);
void rec(int k,B used,vector<uint64_t>&cand,array<int,8>&cur){if(k==8){sol.push_back(cur);return;}
 int c=0;while(used>>c&1)c++;for(int i:bycell[c])if(cand[i>>6]>>(i&63)&1){vector<uint64_t>n(W);for(int w=0;w<W;w++)n[w]=cand[w]&adj[i][w];cur[k]=i;rec(k+1,used|mk[nb[i]],n,cur);}}
int main(){int p[3]={0,1,2},k=0;do{copy(p,p+3,P6[k++]);}while(next_permutation(p,p+3));
 for(int v=0;v<46656;v++){int x=v,q[6];for(int&i:q){i=x%6;x/=6;}T t;for(int b=0;b<3;b++)for(int s=0;s<3;s++)t[3*b+s]=(3*b+P6[q[b]][s])*9+3*s+P6[q[3+s]][b];tp.push_back(t);mk.push_back(mask(t));}
 const T&t1=tp[0];for(int i=1;i<46656;i++)if(!(mk[i]&mk[0])&&conn(t1,tp[i]))nb.push_back(i);
 int n=nb.size();W=(n+63)/64;adj.assign(n,vector<uint64_t>(W));for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(!(mk[nb[i]]&mk[nb[j]])&&conn(tp[nb[i]],tp[nb[j]])){adj[i][j>>6]|=1ull<<(j&63);adj[j][i>>6]|=1ull<<(i&63);}
 for(int i=0;i<n;i++)for(int c:tp[nb[i]])bycell[c].push_back(i);
 vector<uint64_t>all(W,~0ull);array<int,8>cur;rec(0,mk[0],all,cur);
 fprintf(stderr,"neighbours of T1 %d, sets containing T1 %zu, isolated grids mod relabelling %zu (rem %zu)\n",n,sol.size(),sol.size()*46656/9,sol.size()*46656%9);
 for(auto&s:sol){string g(81,'.');for(int c:t1)g[c]='1';for(int k=0;k<8;k++)for(int c:tp[nb[s[k]]])g[c]='2'+k;puts(g.c_str());}}
