// Search for 9x9 grids in which every pair of symbols is "fully entwined" (single 18-cell component),
// by annealing over elementary trades (which preserve the stack/band profile).
#include <bits/stdc++.h>
using namespace std;
typedef array<int,81> G;
mt19937_64 rng;
static inline int bx(int i){return (i/9/3)*3+(i%9)/3;}
bool fillg(G&g,int pos,int rm[],int cm[],int bm[]){
  if(pos==81)return true; int r=pos/9,c=pos%9,b=bx(pos); int ord[9];iota(ord,ord+9,0);shuffle(ord,ord+9,rng);
  for(int k=0;k<9;k++){int v=ord[k],m=1<<v;if(rm[r]&m||cm[c]&m||bm[b]&m)continue;g[pos]=v;rm[r]|=m;cm[c]|=m;bm[b]|=m;if(fillg(g,pos+1,rm,cm,bm))return true;rm[r]^=m;cm[c]^=m;bm[b]^=m;}
  return false;}
struct Comp{int a,b;vector<int> cells;};
int analyse(const G&g,vector<Comp>*proper){ // returns # fully entwined pairs; lists proper components
  int full=0; int R[9][9],Cc[9][9],B[9][9];
  for(int i=0;i<81;i++){R[g[i]][i/9]=i;Cc[g[i]][i%9]=i;B[g[i]][bx(i)]=i;}
  for(int a=0;a<9;a++)for(int b=a+1;b<9;b++){
    bool seen[81]={};int ncomp=0;vector<Comp> loc;
    for(int z=0;z<9;z++){int s=R[a][z];if(seen[s])continue;ncomp++;Comp c;c.a=a;c.b=b;c.cells={s};seen[s]=1;
      for(size_t j=0;j<c.cells.size();j++){int x=c.cells[j];int o=(g[x]==a)?b:a;for(int y:{R[o][x/9],Cc[o][x%9],B[o][bx(x)]})if(!seen[y]){seen[y]=1;c.cells.push_back(y);}}
      loc.push_back(c);}
    if(ncomp==1)full++; else if(proper)for(auto&c:loc)proper->push_back(c);}
  return full;}
void profile(const G&g,int k[6]){
  auto par=[](int p[3]){return ((p[0]>p[1])+(p[0]>p[2])+(p[1]>p[2]))&1;};
  for(int s=0;s<3;s++){int e=0;for(int d=0;d<9;d++){int p[3];for(int i=0;i<81;i++)if(g[i]==d&&(i%9)/3==s)p[i/9/3]=(i%9)%3;e+=1-par(p);}k[s]=e/3;}
  for(int b=0;b<3;b++){int e=0;for(int d=0;d<9;d++){int p[3];for(int i=0;i<81;i++)if(g[i]==d&&(i/9)/3==b)p[(i%9)/3]=(i/9)%3;e+=1-par(p);}k[3+b]=e/3;}
}
bool refill(G&g,vector<int>&holes,size_t idx,int rm[],int cm[],int bm[]){
  if(idx==holes.size())return true; int pos=holes[idx],r=pos/9,c=pos%9,b=bx(pos); int ord[9];iota(ord,ord+9,0);shuffle(ord,ord+9,rng);
  for(int k=0;k<9;k++){int v=ord[k],m=1<<v;if(rm[r]&m||cm[c]&m||bm[b]&m)continue;g[pos]=v;rm[r]|=m;cm[c]|=m;bm[b]|=m;if(refill(g,holes,idx+1,rm,cm,bm))return true;rm[r]^=m;cm[c]^=m;bm[b]^=m;}
  return false;}
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1; double secs=argc>2?atof(argv[2]):60; rng.seed(seed);
  auto t0=chrono::steady_clock::now(); int found=0,restarts=0; set<string> seenG; map<int,int> besthist;
  while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){
    G g;{int rm[9]={},cm[9]={},bm[9]={};fillg(g,0,rm,cm,bm);}restarts++;
    int cur=analyse(g,nullptr),best=cur; double T=1.5;
    for(int it=0;it<6000&&cur<36;it++){
      G h=g; int ns=2+rng()%2; int sy[3];sy[0]=rng()%9;do{sy[1]=rng()%9;}while(sy[1]==sy[0]);sy[2]=-1;if(ns==3)do{sy[2]=rng()%9;}while(sy[2]==sy[0]||sy[2]==sy[1]);
      vector<int> holes;int rm[9]={},cm[9]={},bm[9]={};
      for(int i=0;i<81;i++){int v=g[i];if(v==sy[0]||v==sy[1]||v==sy[2])holes.push_back(i);else{rm[i/9]|=1<<v;cm[i%9]|=1<<v;bm[bx(i)]|=1<<v;}}
      shuffle(holes.begin(),holes.end(),rng);
      if(!refill(h,holes,0,rm,cm,bm))continue;
      int nv=analyse(h,nullptr);
      if(nv>=cur||exp((nv-cur)/T)>(rng()%1000000)/1e6){g=h;cur=nv;best=max(best,cur);}
      T=max(0.25,T*0.9993);
    }
    besthist[best]++;
    if(cur==36){int k[6];profile(g,k);int rel[9];for(int i=0;i<9;i++)rel[g[i]]=i;string n;for(int i=0;i<81;i++)n+=char('1'+rel[g[i]]);
      if(seenG.insert(n).second){found++;bool ext=true;for(int j=0;j<6;j++)if(k[j]==1||k[j]==2)ext=false;
        printf("FOUND profile (%d,%d,%d,%d,%d,%d) %s  %s\n",k[0],k[1],k[2],k[3],k[4],k[5],ext?"EXTREME":"MIXED",n.c_str());fflush(stdout);}}
  }
  fprintf(stderr,"seed %d restarts %d found %d best-per-restart:",seed,restarts,found);for(auto&kv:besthist)fprintf(stderr," %d:%d",kv.first,kv.second);fprintf(stderr,"\n");
}
