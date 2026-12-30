// Independent count of trade-isolated 9x9 grids (cc, 30 Dec 2026).
// A template is the set of nine cells of one symbol: one cell in each row, column and box.
// Two disjoint templates are "entwined" when their 18 cells form ONE component of the graph joining
// an a-cell to a b-cell in the same row, column or box. A grid is trade-isolated when all 36 pairs are entwined.
// Part 1 counts the grids whose first row is 123456789, symbol by symbol, by depth-first search:
// symbol s takes a template through cell (row 0, column s) that is entwined with every template chosen so far.
// Part 2 reads orbit representatives (an 81-digit grid at the end of each line of a file), checks that each is isolated,
// computes its canonical form and stabilizer under the 3,359,232 grid symmetries (with relabeling), and sums the orbit sizes.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <array>
#include <vector>
#include <string>
#include <algorithm>
#include <set>
#include <omp.h>
using namespace std;
typedef unsigned long long u64;
static vector<array<int8_t,9>> T;           // T[t][r] = column of the cell in row r
static vector<int> grp[9];                   // templates by their column in row 0
static vector<int> pos;                      // index of a template inside its group
static inline int boxOf(int r,int c){return (r/3)*3+c/3;}
static void gen(int r,array<int8_t,9>&a,int colmask,int boxmask){
  if(r==9){T.push_back(a);return;}
  for(int c=0;c<9;c++){int b=boxOf(r,c);if((colmask>>c&1)||(boxmask>>b&1))continue;a[r]=c;gen(r+1,a,colmask|1<<c,boxmask|1<<b);}
}
static int fnd(int*p,int x){while(p[x]!=x)x=p[x]=p[p[x]];return x;}
// are templates a and b disjoint, with their 18 cells in one component?
static bool entwined(const array<int8_t,9>&a,const array<int8_t,9>&b){
  for(int r=0;r<9;r++)if(a[r]==b[r])return false;
  int p[18];for(int i=0;i<18;i++)p[i]=i;            // node r: a's cell in row r; node 9+r: b's cell in row r
  int browOfCol[9],browOfBox[9];for(int r=0;r<9;r++){browOfCol[b[r]]=r;browOfBox[boxOf(r,b[r])]=r;}
  int comps=18;
  auto uni=[&](int x,int y){x=fnd(p,x);y=fnd(p,y);if(x!=y){p[x]=y;comps--;}};
  for(int r=0;r<9;r++){uni(r,9+r);uni(r,9+browOfCol[a[r]]);uni(r,9+browOfBox[boxOf(r,a[r])]);}
  return comps==1;
}
static const int W=81;                       // 5184 bits
static u64 *ENT;                             // ENT[(t*9+g)*W + w]: templates of group g entwined with t
int main(int argc,char**argv){
  array<int8_t,9> a{};gen(0,a,0,0);
  int n=T.size();printf("templates %d\n",n);
  pos.assign(n,0);for(int t=0;t<n;t++){int g=T[t][0];pos[t]=grp[g].size();grp[g].push_back(t);}
  for(int g=0;g<9;g++)if((int)grp[g].size()!=5184){printf("group size wrong\n");return 1;}
  ENT=(u64*)calloc((size_t)n*9*W,8);if(!ENT){printf("no memory\n");return 1;}
  long long pairs=0;
  #pragma omp parallel for schedule(dynamic,64) reduction(+:pairs)
  for(int t=0;t<n;t++)for(int u=0;u<n;u++)if(u!=t&&entwined(T[t],T[u])){ENT[((size_t)t*9+T[u][0])*W+(pos[u]>>6)]|=1ULL<<(pos[u]&63);pairs++;}
  {long long c0=-1;bool same=true;for(int t=0;t<n;t++){long long c=0;for(int g=0;g<9;g++)for(int w=0;w<W;w++)c+=__builtin_popcountll(ENT[((size_t)t*9+g)*W+w]);if(c0<0)c0=c;else if(c!=c0)same=false;}
   printf("ordered entwined pairs %lld ; partners of one template %lld ; the same for every template: %s\n",pairs,c0,same?"yes":"NO");}
  fflush(stdout);
  // The row permutations inside bands and column permutations inside stacks act regularly on the 46656 templates and keep
  // entwinement, so the number of isolated grids (modulo relabeling) through a template is the same for every template.
  // A grid with first row 123456789 has exactly one template through cell (0,0), so the total is 5184 times the count for one.
  // As a check the count is made for NT different templates through (0,0), which must all agree.
  const int NT=argc>2?atoi(argv[2]):24;vector<u64> per(NT,0);
  #pragma omp parallel for schedule(dynamic,1)
  for(int q=0;q<NT;q++){int i0=(int)((long long)q*5183/(NT>1?NT-1:1));
    static thread_local u64 cand[9][9][W];
    int t0=grp[0][i0];
    for(int g=1;g<9;g++)memcpy(cand[1][g],&ENT[((size_t)t0*9+g)*W],W*8);
    u64 cur[9];int wpos[9];int k=1;u64 sub=0;
    wpos[1]=0;cur[1]=cand[1][1][0];
    while(k>=1){
      while(cur[k]==0&&wpos[k]<W-1){wpos[k]++;cur[k]=cand[k][k][wpos[k]];}
      if(cur[k]==0){k--;continue;}
      int bit=__builtin_ctzll(cur[k]);cur[k]&=cur[k]-1;
      int t=grp[k][wpos[k]*64+bit];
      bool ok=true;
      for(int g=k+1;g<9&&ok;g++){const u64*e=&ENT[((size_t)t*9+g)*W];u64 any=0;for(int w=0;w<W;w++){u64 v=cand[k][g][w]&e[w];cand[k+1][g][w]=v;any|=v;}if(!any)ok=false;}
      if(!ok)continue;
      if(k==7){for(int w=0;w<W;w++)sub+=__builtin_popcountll(cand[8][8][w]);continue;}
      k++;wpos[k]=0;cur[k]=cand[k][k][0];
    }
    per[q]=sub;
  }
  bool agree=true;for(int q=0;q<NT;q++)if(per[q]!=per[0])agree=false;
  printf("grids through one template with first row fixed: %llu ; the same for %d templates: %s\n",per[0],NT,agree?"yes":"NO");
  u64 total=per[0]*5184;
  printf("isolated grids with first row 123456789: %llu\n",total);
  printf("  sets of nine through one fixed template (x 9 / 46656): %llu remainder %llu\n",total*9/46656,total*9%46656);
  fflush(stdout);
  if(argc<2)return 0;
  // ---- orbits
  vector<string> reps;{FILE*f=fopen(argv[1],"r");char line[1024];while(f&&fgets(line,sizeof line,f)){string s(line);while(!s.empty()&&(s.back()=='\n'||s.back()=='\r'||s.back()==' '))s.pop_back();if(s.size()<81||s[0]=='#')continue;string g=s.substr(s.size()-81);bool d=true;for(char ch:g)if(ch<'1'||ch>'9')d=false;if(d)reps.push_back(g);}if(f)fclose(f);}
  printf("representatives read: %zu\n",reps.size());
  // the 1296 maps of rows (bands permuted, rows permuted inside each band); the same list serves for columns
  vector<array<int,9>> PM;{int p3[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for(int B=0;B<6;B++)for(int x=0;x<6;x++)for(int y=0;y<6;y++)for(int z=0;z<6;z++){array<int,9> m;int in[3]={x,y,z};for(int bb=0;bb<3;bb++)for(int i=0;i<3;i++)m[bb*3+i]=p3[B][bb]*3+p3[in[bb]][i];PM.push_back(m);}}
  vector<string> canon(reps.size());vector<long long> stab(reps.size());vector<int> iso(reps.size());
  for(size_t q=0;q<reps.size();q++){
    const string&G=reps[q];
    {array<int8_t,9> tp[9];for(int r=0;r<9;r++)for(int c=0;c<9;c++)tp[G[r*9+c]-'1'][r]=c;bool ok=true;for(int x=0;x<9;x++)for(int y=x+1;y<9;y++)if(!entwined(tp[x],tp[y]))ok=false;iso[q]=ok;}
    string best(81,'9');long long ties=0;
    #pragma omp parallel
    {string lb(81,'9');long long lt=0;char img[81];
     #pragma omp for schedule(static) nowait
     for(int ri=0;ri<1296;ri++)for(int ci=0;ci<1296;ci++)for(int tr=0;tr<2;tr++){
       const array<int,9>&R=PM[ri],&C=PM[ci];char map[10]={0};int nxt=1;int cmp=0;
       for(int r=0;r<9&&cmp<=0;r++)for(int c=0;c<9;c++){int sr=R[r],sc=C[c];char v=tr?G[sc*9+sr]:G[sr*9+sc];int d=v-'0';if(!map[d])map[d]='0'+nxt++;char o=map[d];img[r*9+c]=o;
         if(cmp==0){char bch=lb[r*9+c];if(o<bch)cmp=-1;else if(o>bch){cmp=1;break;}}}
       if(cmp>0)continue;
       if(cmp<0){lb.assign(img,81);lt=1;}else lt++;}
     #pragma omp critical
     {if(lb<best){best=lb;ties=lt;}else if(lb==best)ties+=lt;}
    }
    canon[q]=best;stab[q]=ties;
  }
  set<string> distinct(canon.begin(),canon.end());long long sum=0;int allIso=1;
  for(size_t q=0;q<reps.size();q++){if(!iso[q])allIso=0;if(3359232%stab[q])printf("stabilizer does not divide\n");sum+=3359232/stab[q];}
  printf("all representatives isolated: %s ; distinct orbits among them: %zu ; sum of orbit sizes: %lld\n",allIso?"yes":"NO",distinct.size(),sum);
  printf("sum of orbit sizes equals the count: %s\n",(u64)sum==total?"YES":"NO");
  FILE*o=fopen("isolated_orbits_cc.txt","w");for(size_t q=0;q<reps.size();q++)fprintf(o,"%lld %lld %s\n",3359232/stab[q],stab[q],canon[q].c_str());fclose(o);
  return 0;
}
