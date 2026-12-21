// Orbits of first-row-normalised 9x9 grids under the 3,359,232 geometric symmetries, modulo symbol relabelling.
#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
  vector<string> grids; {ifstream f(argv[1]); string line; while(getline(f,line)){ if(line.empty())continue; string s=line.substr(line.find_last_of(' ')+1); if(s.size()==81) grids.push_back(s);} }
  // all 1296 line permutations: band order p, then order within each band
  vector<array<int,9>> LP; int P[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
  for(int p=0;p<6;p++)for(int a=0;a<6;a++)for(int b=0;b<6;b++)for(int c=0;c<6;c++){ int q[3]={a,b,c}; array<int,9> L; for(int B=0;B<3;B++)for(int i=0;i<3;i++)L[3*B+i]=3*P[p][B]+P[q[B]][i]; LP.push_back(L);}
  int n=grids.size(); vector<string> canon(n); vector<long> stab(n);
  #pragma omp parallel for schedule(dynamic)
  for(int gi=0;gi<n;gi++){
    int g[2][81]; for(int i=0;i<81;i++){g[0][i]=grids[gi][i]-'1'; } for(int r=0;r<9;r++)for(int c=0;c<9;c++)g[1][9*r+c]=g[0][9*c+r];
    int self[81]; {int rel[9];for(int c=0;c<9;c++)rel[g[0][c]]=c;for(int i=0;i<81;i++)self[i]=rel[g[0][i]];}
    int best[81]; memcpy(best,self,sizeof best); long st=0;
    for(int t=0;t<2;t++)for(auto&R:LP)for(auto&C:LP){
      int rel[9]; const int*row0=g[t]+9*R[0]; for(int c=0;c<9;c++)rel[row0[C[c]]]=c;
      int cmpB=0,cmpS=0; int cur[81]; bool full=true;
      for(int r=1;r<9&&full;r++){ const int*row=g[t]+9*R[r];
        for(int c=0;c<9;c++){ int v=rel[row[C[c]]]; cur[9*r+c]=v;
          if(cmpB==0){ if(v<best[9*r+c])cmpB=-1; else if(v>best[9*r+c])cmpB=1; }
          if(cmpS==0){ if(v!=self[9*r+c])cmpS=1; }
          if(cmpB==1&&cmpS==1){full=false;break;} } }
      if(full&&cmpS==0)st++;
      if(full&&cmpB==-1){ for(int c=0;c<9;c++)best[c]=c; // need whole grid
        for(int r=1;r<9;r++){const int*row=g[t]+9*R[r];for(int c=0;c<9;c++)best[9*r+c]=rel[row[C[c]]];} }
    }
    string s; for(int i=0;i<81;i++)s+=char('1'+best[i]); canon[gi]=s; stab[gi]=st;
  }
  map<string,long> orb; long tot=0;
  for(int i=0;i<n;i++){ if(3359232%stab[i]){printf("bad stabiliser %ld\n",stab[i]);return 1;} if(!orb.count(canon[i])){orb[canon[i]]=3359232/stab[i];tot+=3359232/stab[i];} }
  map<long,int> sh; for(int i=0;i<n;i++)sh[stab[i]]++;
  printf("grids %d\ndistinct orbits %zu\nstabiliser orders (order:count):",n,orb.size()); for(auto&kv:sh)printf(" %ld:%d",kv.first,kv.second); printf("\ntotal isolated grids in the union of orbits (mod relabelling): %ld\n",tot);
  printf("lower bound 1,493,056 + 4,032 + %ld = %ld\n",tot,1493056+4032+tot);
  for(int i=0;i<n;i++) if(grids[i]=="123456789956178423478923615815347296397612854642895137584731962731269548269584371") printf("printed grid: stabiliser %ld orbit %ld\n",stab[i],3359232/stab[i]);
}
