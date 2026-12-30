#include <bits/stdc++.h>
using namespace std;typedef unsigned u;struct M{int h,a,b,ip,p;};
int S[24][4],mul_[24][24];vector<M> mv[288];int t1,t2,id;u pw[4]={13824,576,24,1};
vector<long> run(vector<u> src,bool keep0){vector<signed char>D(288u*331776u,-1);vector<long>c;for(u x:src)D[x]=0;
 while(src.size()){c.push_back(src.size());vector<u>n;for(u x:src){int g=x/331776;u r=x%331776;for(auto&m:mv[g]){if(keep0&&S[m.p][0]!=0)continue;int sa=r/pw[m.a]%24,sb=r/pw[m.b]%24;
  u y=m.h*331776u+r+(mul_[sa][m.ip]-sa)*(int)pw[m.a]+(mul_[sb][m.p]-sb)*(int)pw[m.b];if(D[y]<0){D[y]=D[x]+1;n.push_back(y);}}}src.swap(n);}return c;}
int main(){ifstream f("t.txt");for(auto&r:S)for(int&x:r)f>>x;for(auto&r:mul_)for(int&x:r)f>>x;for(auto&v:mv){int n;f>>n;v.resize(n);for(auto&m:v)f>>m.h>>m.a>>m.b>>m.ip>>m.p;}f>>t1>>t2>>id;
 auto st=[&](int g,int s){return g*331776u+s*(pw[0]+pw[1]+pw[2]+pw[3]);};auto pr=[&](const char*n,vector<long>c,long k){long t=0;printf("%s:",n);for(long x:c){printf(" %ld",x/k);t+=x;}printf("  total %ld max %zu\n",t/k,c.size()-1);fflush(stdout);};
 vector<u>a;for(int g=0;g<288;g++)a.push_back(st(g,id));pr("fixed",run(a,0),24);pr("picture A",run({st(t1,id)},0),1);pr("picture B",run({st(t2,id)},0),1);
 a.clear();for(int g=0;g<288;g++)for(int s=0;s<24;s++)if(S[s][0]==0)a.push_back(st(g,s));pr("Lemma 7(a) solved",run(a,1),1);}
