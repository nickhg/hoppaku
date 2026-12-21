#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;using A=array<int,16>;
int box(int i){return i/8*2+i%4/2;}
U pack(A s){U u=0;for(int i=0;i<16;i++)u|=U(s[i])<<(4*i);return u;}
A unpack(U u){A s;for(int i=0;i<16;i++)s[i]=(u>>(4*i))&15;return s;}
U canon(A s,bool color){int p[4],c[4];for(int i=0;i<4;i++)p[s[i]/4]=i;for(int &i:s)i=4*p[i/4]+i%4;if(color){int j=0;for(int i:s)if(i/4==0)c[i%4]=j++;for(int&i:s)i=4*(i/4)+c[i%4];}return pack(s);}
vector<U> goals(bool color){vector<U> g;A s;int r[4]={},c[4]={},b[4]={};function<void(int)> dfs=[&](int i){if(i==16){g.push_back(canon(s,color));return;}int z=15&~(r[i/4]|c[i%4]|b[box(i)]);if(i<4)z&=1<<i;while(z){int j=__builtin_ctz(z),v=1<<j;z^=v;s[i]=j*4+box(i);r[i/4]^=v;c[i%4]^=v;b[box(i)]^=v;dfs(i+1);r[i/4]^=v;c[i%4]^=v;b[box(i)]^=v;}};dfs(0);return g;}
vector<U> neighbors(U x){
 auto s=unpack(x);vector<U> ans;
 for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){
  int pa[3][4],pb[3][4],ad[16][3];vector<int> cells;
  for(int i=0;i<16;i++)if(s[i]/4==a||s[i]/4==b){
   cells.push_back(i);auto p=s[i]/4==a?pa:pb;p[0][i/4]=i;p[1][i%4]=i;p[2][box(i)]=i;
  }
  for(int i:cells){auto p=s[i]/4==a?pb:pa;ad[i][0]=p[0][i/4];ad[i][1]=p[1][i%4];ad[i][2]=p[2][box(i)];}
  bool seen[16]={};
  for(int i:cells)if(!seen[i]){
   vector<int> t={i};seen[i]=1;
   for(size_t j=0;j<t.size();j++)for(int u:ad[t[j]])if(!seen[u]){seen[u]=1;t.push_back(u);}
   for(int m=0;m<3;m++){A y=s;for(int j:t)y[j]=s[ad[j][m]];ans.push_back(canon(y,true));}
  }
 }
 sort(ans.begin(),ans.end());ans.erase(unique(ans.begin(),ans.end()),ans.end());
 return ans;
}
int rankof(U z){
 auto s=unpack(z);int col[4]={-1,-1,-1,-1};bool mono[4]={1,1,1,1};
 for(int i=0;i<16;i++){int b=box(i),c=s[i]%4;if(col[b]<0)col[b]=c;else if(col[b]!=c)mono[b]=false;}
 if(mono[0]&&mono[1]&&mono[2]&&mono[3])return 3;
 if(mono[0]&&mono[1])return 2;
 if(mono[0])return 1;
 return 0;
}
unsigned complete_mask(U z){
 auto s=unpack(z);int c[4]={-1,-1,-1,-1};unsigned mask=15;
 for(int i=0;i<16;i++){int b=box(i),v=s[i]%4;if(c[b]<0)c[b]=v;else if(c[b]!=v)mask&=~(1u<<b);}
 return mask;
}
int main(){
 vector<U> states=goals(true);
 unordered_map<U,int> idx;for(int i=0;i<(int)states.size();i++)idx.emplace(states[i],i);
 vector<vector<int>> adj;
 for(size_t i=0;i<states.size();i++){
  vector<int> nb;
  for(U z:neighbors(states[i])){auto [it,fresh]=idx.emplace(z,states.size());if(fresh)states.push_back(z);nb.push_back(it->second);}
  adj.push_back(nb);
 }
 int n=states.size();assert(n==82944);

 vector<unsigned> m(n);for(int i=0;i<n;i++)m[i]=complete_mask(states[i]);
 auto adjacent=[](unsigned m){return (m&3)==3||(m&5)==5||(m&10)==10||(m&12)==12;};
 auto diagonal=[](unsigned m){return m==6||m==9;};
 auto bfs=[&](auto target,auto allow){
   vector<int>d(n,-1),q;
   for(int x=0;x<n;x++)if(target(m[x])){d[x]=0;q.push_back(x);}
   for(size_t h=0;h<q.size();h++)for(int y:adj[q[h]])if(d[y]<0&&allow(m[y],m[q[h]])){d[y]=d[q[h]]+1;q.push_back(y);}
   return pair{d,q};};
 auto mono=[](unsigned x,unsigned y){return x&&(x&y)==x;};
 auto adjmono=[&](unsigned x,unsigned y){return adjacent(x)&&mono(x,y);};
 auto [d3,q3]=bfs([](unsigned x){return x==15;},adjmono);
 auto [d2,q2]=bfs(adjacent,mono);
 auto [d1,q1]=bfs([](unsigned x){return x!=0;},[](unsigned x,unsigned y){return true;});
 auto [d0,q0]=bfs([](unsigned x){return x==15;},[](unsigned x,unsigned y){return true;});
 auto hist=[&](vector<int> const& d,vector<int> const&q){map<int,int> h;for(int x:q)h[d[x]]++;for(auto [k,v]:h)cout<<k<<":"<<v<<" ";cout<<endl;};
 cout<<"stage3 ";hist(d3,q3);cout<<"stage2 ";hist(d2,q2);cout<<"stage1 ";hist(d1,q1);
 vector<int> lo=d3,hi=d3;
 for(int x:q2)if(d2[x]){
   lo[x]=1000;hi[x]=-1;
   for(int y:adj[x])if(mono(m[x],m[y])&&d2[y]==d2[x]-1){
     lo[x]=min(lo[x],1+lo[y]);hi[x]=max(hi[x],1+hi[y]);}
   assert(hi[x]>=0);
 }
 int worse=0,numdiag=0,diagMin=100,diagMax=0,diagMinOpt=100,diagMaxOpt=0;
 for(int x=0;x<n;x++)if(m[x]){
   if(diagonal(m[x])){
     ++numdiag;lo[x]=1000;hi[x]=-1;
     for(int y:adj[x])if((m[x]&m[y])!=0)for(int z:adj[y])if(adjacent(m[z])&&(m[x]&m[y]&m[z])!=0){
       lo[x]=min(lo[x],2+d3[z]);hi[x]=max(hi[x],2+d3[z]);}
     assert(hi[x]>=0);
     diagMin=min(diagMin,lo[x]);diagMax=max(diagMax,hi[x]);
     diagMinOpt=min(diagMinOpt,d0[x]);diagMaxOpt=max(diagMaxOpt,d0[x]);
   }else if(lo[x]!=d0[x])++worse;
 }
 cout<<"diagonal "<<numdiag<<" recovery cost "<<diagMin<<".."<<diagMax<<" optimum "<<diagMinOpt<<".."<<diagMaxOpt<<" favorable non-diagonal after first box worse "<<worse<<endl;
 int nearestdiag=0,nearestdiagmax=0;
 // Determine whether some shortest path to first box ends at diagonal case.
 vector<bool> hasdiag(n),forceddiag(n); vector<int> diagonly(n,-1); for(int x:q1)if(d1[x]==0){hasdiag[x]=forceddiag[x]=diagonal(m[x]);if(hasdiag[x])diagonly[x]=hi[x];}
 for(int x:q1)if(d1[x]){
   lo[x]=1000;hi[x]=-1;forceddiag[x]=true;
   for(int y:adj[x])if(d1[y]==d1[x]-1){
      lo[x]=min(lo[x],1+lo[y]);hi[x]=max(hi[x],1+hi[y]);hasdiag[x]=hasdiag[x]||hasdiag[y];forceddiag[x]=forceddiag[x]&&forceddiag[y]; if(diagonly[y]>=0)diagonly[x]=max(diagonly[x],1+diagonly[y]);}
   if(hasdiag[x]){nearestdiag++;nearestdiagmax=max(nearestdiagmax,hi[x]);}
 }
 auto stats=[&](string name,vector<int> const&ds){int m=*max_element(ds.begin(),ds.end());long long total=accumulate(ds.begin(),ds.end(),0LL);cout<<name<<" max "<<m<<" count "<<count(ds.begin(),ds.end(),m)<<" mean "<<double(total)/n<<endl;};
 int forced=0,forcedmax=0,somemax=0;for(int x:q1)if(d1[x]>0){if(forceddiag[x]){forced++;forcedmax=max(forcedmax,hi[x]);}if(hasdiag[x])somemax=max(somemax,diagonly[x]);} cout<<"forced diagonal "<<forced<<" max "<<forcedmax<<" any diagonal route recovery max "<<somemax<<endl; stats("favorable",lo);stats("adversarial",hi);cout<<"nearestdiag (not already diagonal) "<<nearestdiag<<" max across all routes "<<nearestdiagmax<<endl;
}
