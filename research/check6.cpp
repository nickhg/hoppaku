#include <bits/stdc++.h>
using namespace std;
constexpr int N=6,H=2,W=3;
vector<string> grids; unordered_map<string,int> ids;
int row[N],col[N],box[N]; string s(N*N,'0');
int bx(int i){return (i/N/H)*(N/W)+(i%N/W);}
void dfs(int i){
 if(i==N*N){ids[s]=grids.size();grids.push_back(s);return;}
 int r=i/N,c=i%N,b=bx(i),m=63&~(row[r]|col[c]|box[b]);
 while(m){int bit=m&-m;m-=bit;s[i]='0'+__builtin_ctz(bit);row[r]^=bit;col[c]^=bit;box[b]^=bit;dfs(i+1);row[r]^=bit;col[c]^=bit;box[b]^=bit;}
}
string normalize(string s){char p[N];for(int j=0;j<N;j++)p[s[j]-'0']='0'+j;for(char& x:s)x=p[x-'0'];return s;}
int par(vector<char> v){int p=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)p^=v[i]>v[j];return p;}
int invariant(string const&s){int ans=0;for(int stack=0;stack<N/W;stack++){int p=0;for(int c=stack*W;c<(stack+1)*W;c++){vector<char> v;for(int r=0;r<N;r++)v.push_back(s[r*N+c]);p^=par(v);}for(int br=0;br<N/H;br++){vector<char> v;for(int r=br*H;r<(br+1)*H;r++)for(int c=stack*W;c<(stack+1)*W;c++)v.push_back(s[r*N+c]);p^=par(v);}ans|=p<<stack;}return ans;}
vector<int> neigh(string const&s){vector<int> out;for(char a='0';a<'0'+N;a++)for(char b=a+1;b<'0'+N;b++){
 int adj[36][3],pa[3][N],pb[3][N];vector<int> cells;
 for(int i=0;i<N*N;i++)if(s[i]==a||s[i]==b){cells.push_back(i);auto p=s[i]==a?pa:pb;p[0][i/N]=i;p[1][i%N]=i;p[2][bx(i)]=i;}
 for(int i:cells){auto p=s[i]==a?pb:pa;adj[i][0]=p[0][i/N];adj[i][1]=p[1][i%N];adj[i][2]=p[2][bx(i)];}
 bool seen[36]={};for(int i:cells)if(!seen[i]){vector<int> q={i};seen[i]=1;for(size_t j=0;j<q.size();j++)for(int t:adj[q[j]])if(!seen[t]){seen[t]=1;q.push_back(t);}string t=s;for(int j:q)t[j]=s[j]==a?b:a;out.push_back(ids.at(normalize(t)));}
 }return out;}
int profile(string const&s){int ans=0; for(int st=0;st<2;st++){int k=0;for(char d='0';d<'6';d++){vector<int> p;for(int br=0;br<3;br++){int found=-1;for(int r=2*br;r<2*br+2;r++)for(int c=3*st;c<3*st+3;c++)if(s[r*6+c]==d)found=c-3*st;p.push_back(found);}int parity=0;for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)parity^=p[i]>p[j];k+=!parity;}assert(k%3==0);ans|=(k/3)<<(2*st);}return ans;}
int main(){for(int j=0;j<N;j++){s[j]='0'+j;row[0]|=1<<j;col[j]|=1<<j;box[bx(j)]|=1<<j;}dfs(N);cerr<<"grids "<<grids.size()<<"\n";
vector<bool> seen(grids.size());for(size_t i=0;i<grids.size();i++)if(!seen[i]){vector<int> q={(int)i};seen[i]=1;int p=invariant(grids[i]);int k=profile(grids[i]);for(size_t j=0;j<q.size();j++){if(invariant(grids[q[j]])!=p||profile(grids[q[j]])!=k)abort();for(int k:neigh(grids[q[j]]))if(!seen[k]){seen[k]=1;q.push_back(k);}}cout<<q.size()<<" "<<q.size()*720<<" I "<<(p&1)<<","<<(p>>1)<<" K "<<(k&3)<<","<<(k>>2)<<" rep "<<grids[i]<<endl;}
}
