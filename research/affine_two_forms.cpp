// two stack forms (phi on S^c, phi' on S), two band forms (psi, psi' on B), S and B up to translation
#include <bits/stdc++.h>
using namespace std;int main(int c,char**a){int p=atoi(a[1]);vector<int>R;int M=(1<<p)-1;for(int S=1;S<M;S++){int m=S;for(int t=1;t<p;t++)m=min(m,((S<<t)|(S>>(p-t)))&M);if(m==S&&__builtin_popcount(S)<=p/2)R.push_back(S);}
 map<array<int,2>,long>h;map<array<int,2>,set<array<int,2>>>sets;long tot=0;
 #pragma omp parallel for schedule(dynamic)
 for(size_t i=0;i<R.size();i++)for(size_t j=0;j<R.size();j++){int S=R[i],B=R[j];long n=0;
  for(int m11=1;m11<p;m11++)for(int m21=0;m21<p;m21++)for(int m22=1;m22<p;m22++){const int m12=1;if((m11*m22-m12*m21)%p==0)continue;
   bool ok=true;for(int y=0;y<=p&&ok;y++){int X=y==p?0:1,Y=y==p?1:y;/*scalar multiples checked below*/
    for(int k=1;k<=p/2&&ok;k++){int x=X*k%p,yy=Y*k%p;int v=x,vv=(m11*x+m12*yy)%p,u=yy,uu=(m21*x+m22*yy)%p,b=0,s=0,q=0;do{s+=(B>>b&1)?uu:u;if(s>=p)s-=p;b-=(S>>s&1)?vv:v;if(b<0)b+=p;q++;}while(b||s);if(q!=p*p)ok=false;}}
   n+=ok;}
  if(n){
  #pragma omp critical
  {array<int,2>k={__builtin_popcount(S),__builtin_popcount(B)};h[k]+=n;sets[k].insert({S,B});tot+=n;}}}
 printf("p=%d: %ld\n",p,tot);for(auto&x:h){printf("  stacks %d bands %d: %ld  (%zu set pairs)",x.first[0],x.first[1],x.second,sets[x.first].size());int q=0;if(x.first[0]+x.first[1]>2)for(auto&z:sets[x.first]){if(q++>=3)break;printf("  S={");for(int i=0;i<p;i++)if(z[0]>>i&1)printf("%d ",i);printf("} B={");for(int i=0;i<p;i++)if(z[1]>>i&1)printf("%d ",i);printf("}");}puts("");}}
