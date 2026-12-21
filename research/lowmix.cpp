// Near-uniform sampler of first-row-normalised 9x9 sudoku solutions.
// Measures the fraction that are trade-isolated (all 36 symbol pairs form a
// single 18-cell conjugate component), and records a non-isolated witness per
// profile. Sampling method: fix row 0 = 123456789, fill remaining 72 cells by
// randomized backtracking (random value order, backtrack on dead ends).
// Bias: NOT exactly uniform over grids; the backtracking fill over-weights
// grids whose early rows admit many completions. Adequate for an
// order-of-magnitude density / confidence-bound estimate (bias noted in report).
#include <bits/stdc++.h>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std;
typedef array<int,81> G;
static inline int bx(int i){return (i/9/3)*3+(i%9)/3;}

// randomized backtracking fill from pos, first row pre-set
bool fillg(G&g,int pos,int rm[],int cm[],int bm[],mt19937_64&rng){
  if(pos==81)return true;
  int r=pos/9,c=pos%9,b=bx(pos);
  if(r==0){ // first row fixed to 0..8
    return fillg(g,pos+1,rm,cm,bm,rng);
  }
  int ord[9];iota(ord,ord+9,0);shuffle(ord,ord+9,rng);
  for(int k=0;k<9;k++){int v=ord[k],m=1<<v;
    if(rm[r]&m||cm[c]&m||bm[b]&m)continue;
    g[pos]=v;rm[r]|=m;cm[c]|=m;bm[b]|=m;
    if(fillg(g,pos+1,rm,cm,bm,rng))return true;
    rm[r]^=m;cm[c]^=m;bm[b]^=m;}
  return false;}

int entwined(const G&g){ // number of fully entwined pairs (single 18 component)
  int full=0;int R[9][9],Cc[9][9],B[9][9];
  for(int i=0;i<81;i++){R[g[i]][i/9]=i;Cc[g[i]][i%9]=i;B[g[i]][bx(i)]=i;}
  for(int a=0;a<9;a++)for(int b=a+1;b<9;b++){
    bool seen[81]={};int ncomp=0;
    for(int z=0;z<9;z++){int s=R[a][z];if(seen[s])continue;ncomp++;
      vector<int> st={s};seen[s]=1;
      for(size_t j=0;j<st.size();j++){int x=st[j];int o=(g[x]==a)?b:a;
        for(int y:{R[o][x/9],Cc[o][x%9],B[o][bx(x)]})if(!seen[y]){seen[y]=1;st.push_back(y);}}
    }
    if(ncomp==1)full++;}
  return full;}

void profile(const G&g,int k[6]){
  auto par=[](int p[3]){return ((p[0]>p[1])+(p[0]>p[2])+(p[1]>p[2]))&1;};
  for(int s=0;s<3;s++){int e=0;for(int d=0;d<9;d++){int p[3]={0,0,0};for(int i=0;i<81;i++)if(g[i]==d&&(i%9)/3==s)p[i/9/3]=(i%9)%3;e+=1-par(p);}k[s]=e/3;}
  for(int b=0;b<3;b++){int e=0;for(int d=0;d<9;d++){int p[3]={0,0,0};for(int i=0;i<81;i++)if(g[i]==d&&(i/9)/3==b)p[(i%9)/3]=(i/9)%3;e+=1-par(p);}k[3+b]=e/3;}
}
static inline int profkey(int k[6]){int v=0;for(int j=0;j<6;j++)v=v*4+k[j];return v;}


int main(int argc,char**argv){
  long long N=argc>1?atoll(argv[1]):10000000LL; int nth=argc>2?atoi(argv[2]):1; int quota=argc>3?atoi(argv[3]):12; int nrand=argc>4?atoi(argv[4]):300;
  int cnt[4][4]={}; int rnd=0; long long tally[7]={};
  #pragma omp parallel num_threads(nth)
  {
    int tid=0;
    #ifdef _OPENMP
    tid=omp_get_thread_num();
    #endif
    mt19937_64 rng(0x1234567ULL ^ (uint64_t)(tid*2654435761u));
    long long share=N/nth; long long lt[7]={};
    for(long long t=0;t<share;t++){
      G g;for(int c=0;c<9;c++)g[c]=c;
      int rm[9]={},cm[9]={},bm[9]={}; for(int c=0;c<9;c++){int m=1<<c;rm[0]|=m;cm[c]|=m;bm[bx(c)]|=m;}
      if(!fillg(g,9,rm,cm,bm,rng)){t--;continue;}
      int k[6];profile(g,k); int ms=0,mb=0; for(int j=0;j<3;j++){ms+=(k[j]==1||k[j]==2);mb+=(k[3+j]==1||k[3+j]==2);}
      lt[ms+mb]++;
      bool out=false; const char*tag="type";
      #pragma omp critical
      { if(tid==0&&rnd<nrand){rnd++;out=true;tag="random";} else if(cnt[ms][mb]<quota&&ms+mb<6){cnt[ms][mb]++;out=true;}
        if(out){ string n;for(int i=0;i<81;i++)n+=char('1'+g[i]);
          printf("%s stacks%d bands%d (%d,%d,%d,%d,%d,%d) iso%d\t%s\n",tag,ms,mb,k[0],k[1],k[2],k[3],k[4],k[5],entwined(g)==36,n.c_str()); } }
    }
    #pragma omp critical
    { for(int j=0;j<7;j++)tally[j]+=lt[j]; }
  }
  fprintf(stderr,"mixed-coordinate tally:");for(int j=0;j<7;j++)fprintf(stderr," %d:%lld",j,tally[j]);fprintf(stderr,"\n");
}
