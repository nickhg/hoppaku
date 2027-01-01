#include <bits/stdc++.h>
using namespace std; const int p=5; typedef array<int,2> V;
static bitset<3125*3125> full; int pw[6]={1,5,25,125,625,3125};
int main(){ // full[u][v]: T(b,s)=(b-v[s+u_b],s+u_b) single 25-cycle
 for(int U=0;U<3125;U++)for(int W=0;W<3125;W++){int u[5],v[5];for(int i=0;i<5;i++){u[i]=U/pw[i]%5;v[i]=W/pw[i]%5;}int b=0,s=0,n=0;do{s=(s+u[b])%5;b=(b-v[s]+5)%5;n++;}while(b||s);full[(size_t)U*3125+W]=n==25;}
 fprintf(stderr,"density %f\n",(double)full.count()/(3125.0*3125));
 vector<V>del;for(int x=0;x<5;x++)for(int y=0;y<5;y++)if((x||y)&&!(x>2||(x==0&&y>2)))del.push_back({x,y});
 vector<V>al;for(int x=0;x<5;x++)for(int y=0;y<5;y++)if(x||y)al.push_back({x,y});
 auto dir=[&](V a){if(a[0]==0)return 5;for(int k=1;k<5;k++)if(a[0]*k%5==1)return a[1]*k%5;return 9;};
 // F normalised by GL2: f0=(1,0); first form not parallel to it =(0,1)
 map<string,long>cnt;long tot=0,nF=0;map<string,string>ex;
 vector<array<V,5>>Fs;for(int c=0;c<24*24*24*24;c++){array<V,5>F;F[0]={1,0};int t=c;for(int i=1;i<5;i++){F[i]=al[t%24];t/=24;}int k=-1;for(int i=1;i<5;i++)if(dir(F[i])!=0){k=i;break;}if(k<0||F[k]!=V{0,1})continue;Fs.push_back(F);}
 fprintf(stderr,"F %zu\n",Fs.size());
 int nd=del.size();
 #pragma omp parallel for schedule(dynamic)
 for(size_t fi=0;fi<Fs.size();fi++){auto&F=Fs[fi];bool used[6]={0};for(V a:F)used[dir(a)]=true;vector<V>g;for(V a:al)if(!used[dir(a)])g.push_back(a);if(g.size()<8)continue;
  int W[12];for(int k=0;k<nd;k++){W[k]=0;for(int i=0;i<5;i++)W[k]+=pw[i]*((F[i][0]*del[k][0]+F[i][1]*del[k][1])%5);}
  int m=g.size();vector<array<int,12>>c(m);for(int j=0;j<m;j++)for(int k=0;k<nd;k++)c[j][k]=(g[j][0]*del[k][0]+g[j][1]*del[k][1])%5;
  auto type=[&](const V*a){map<V,int>h;for(int i=0;i<5;i++)h[a[i]]++;vector<int>q;set<int>d;for(auto&x:h){q.push_back(x.second);d.insert(dir(x.first));}sort(q.rbegin(),q.rend());string s;for(int x:q)s+=char('0'+x);return s+"/"+char('0'+d.size())+"dir";};
  map<string,long>lc;map<string,string>le;int N=1;for(int i=0;i<5;i++)N*=m;
  for(int j=0;j<N;j++){int t=j,q[5];for(int i=0;i<5;i++){q[i]=t%m;t/=m;}bool ok=true;for(int k=0;k<nd&&ok;k++){int U=c[q[0]][k]+5*c[q[1]][k]+25*c[q[2]][k]+125*c[q[3]][k]+625*c[q[4]][k];ok=full[(size_t)U*3125+W[k]];}
   if(!ok)continue;V G[5];for(int i=0;i<5;i++)G[i]=g[q[i]];string a=type(&F[0]),b=type(G);string z=a<b?b+" x "+a:a+" x "+b;lc[z]++;if(!le.count(z)){string e="F";for(V x:F)e+=" "+to_string(x[0])+to_string(x[1]);e+=" G";for(V x:G)e+=" "+to_string(x[0])+to_string(x[1]);le[z]=e;}}
  #pragma omp critical
  for(auto&x:lc){cnt[x.first]+=x.second;tot+=x.second;if(!ex.count(x.first))ex[x.first]=le[x.first];}
 }
 printf("total (F normalised) %ld\n",tot);for(auto&x:cnt)printf("%-28s %8ld   %s\n",x.first.c_str(),x.second,ex[x.first].c_str());}
