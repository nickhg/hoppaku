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
  long long N=argc>1?atoll(argv[1]):10000000LL;
  int nth=argc>2?atoi(argv[2]):1;
  // load target profiles for witness capture
  set<int> targets;
  if(argc>3){ifstream f(argv[3]);string line;while(getline(f,line)){size_t p=line.find('(');if(p==string::npos)continue;size_t q=line.find(')',p);int k[6];sscanf(line.c_str()+p,"(%d,%d,%d,%d,%d,%d)",&k[0],&k[1],&k[2],&k[3],&k[4],&k[5]);targets.insert(profkey(k));}}
  long long iso_total=0, done=0;
  vector<long long> histcount(37,0);
  // per-thread accumulation
  #pragma omp parallel num_threads(nth)
  {
    int tid=0;
    #ifdef _OPENMP
    tid=omp_get_thread_num();
    #endif
    mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ (uint64_t)(tid*2654435761u) ^ 0xabcdef);
    long long local_iso=0; vector<long long> localhist(37,0);
    long long share=N/nth + (tid < (N%nth));
    for(long long t=0;t<share;t++){
      G g;for(int c=0;c<9;c++)g[c]=c;
      int rm[9]={},cm[9]={},bm[9]={}; for(int c=0;c<9;c++){int m=1<<c;rm[0]|=m;cm[c]|=m;bm[bx(c)]|=m;}
      if(!fillg(g,9,rm,cm,bm,rng)){t--;continue;}
      int e=entwined(g); localhist[e]++;
      if(e==36){ local_iso++; int k[6];profile(g,k); string n;for(int i=0;i<81;i++)n+=char('1'+g[i]);
        #pragma omp critical
        { printf("HIT profile (%d,%d,%d,%d,%d,%d) %s\n",k[0],k[1],k[2],k[3],k[4],k[5],n.c_str()); fflush(stdout); } }
    }
    #pragma omp critical
    { iso_total+=local_iso; for(int j=0;j<=36;j++) histcount[j]+=localhist[j]; }
  }
  for(long long j=0;j<37;j++) done+=histcount[j];
  printf("samples=%lld  trade-isolated(all-36-entwined)=%lld\n",done,iso_total);
  printf("fraction isolated = %.3e\n", done? (double)iso_total/done : 0.0);
  // entwined-count histogram tail
  printf("entwined-count histogram (count : #grids) for >=30:\n");
  for(int j=30;j<=36;j++) printf("  %d : %lld\n", j, histcount[j]);
  return 0;
}
