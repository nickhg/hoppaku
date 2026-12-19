/* God's number for the PICTURE goal of the 4x4 Home-box puzzle (TRADE metric).
 * Picture = every frog back in its exact cell: a single solved state
 *   (one specific grid, home colouring col[cell]=boxof(cell)).
 * Single-source BFS from the picture state. Digit relabelling is a graph
 * automorphism, so eccentricity is constant on each of the 12 first-row-fixed
 * grid classes; we BFS from one representative of each (the 12 grids whose
 * first row is 1 2 3 4) and take the max = picture God's number.
 * State = grid_idx (0..287) * 331776 + colour_idx (as in gods4x4_f.c). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define NG 288
#define N 4
#define N2 16
#define COLSP 331776u            /* 24^4 */
#define NST (NG * COLSP)          /* 95,551,488 */
#define MAXM 48

static int grid[NG][N2];
static int cells_d[NG][N][N];
static int mcount[2][NG];
static int mgidx[2][NG][MAXM];
static int mperm[2][NG][MAXM][N2];
static int perms24[24][4];
static int rankof[256];
static uint32_t pow24[4] = {1u, 24u, 576u, 13824u};
static uint8_t *dist;
static uint32_t *q;

static int boxof(int cell){ int r=cell/N, c=cell%N; return (r/2)*2 + (c/2); }

static int next_perm(int *p, int n){
    int i=n-2; while(i>=0 && p[i]>=p[i+1]) i--;
    if(i<0) return 0;
    int j=n-1; while(p[j]<=p[i]) j--;
    int t=p[i]; p[i]=p[j]; p[j]=t;
    for(int a=i+1,b=n-1;a<b;a++,b--){ t=p[a];p[a]=p[b];p[b]=t; }
    return 1;
}
static void build_perms(void){
    int p[4]={0,1,2,3}, idx=0;
    do {
        for(int j=0;j<4;j++) perms24[idx][j]=p[j];
        int key=p[0]*64+p[1]*16+p[2]*4+p[3];
        rankof[key]=idx; idx++;
    } while(next_perm(p,4));
}
static inline uint32_t encode(int g, const int col[N2]){
    uint32_t ci=0;
    for(int d=0; d<N; d++){
        int k = col[cells_d[g][d][0]]*64 + col[cells_d[g][d][1]]*16
              + col[cells_d[g][d][2]]*4 + col[cells_d[g][d][3]];
        ci += (uint32_t)rankof[k] * pow24[d];
    }
    return ci;
}
static inline void decode(int g, uint32_t ci, int col[N2]){
    for(int d=0; d<N; d++){
        int r = (ci / pow24[d]) % 24;
        for(int j=0;j<4;j++) col[cells_d[g][d][j]] = perms24[r][j];
    }
}


static int gdist[NG];
static void griddist(int g0){
    for(int g=0;g<NG;g++) gdist[g]=-1;
    int qq[NG],h=0,t=0; gdist[g0]=0; qq[t++]=g0;
    while(h<t){ int g=qq[h++]; for(int k=0;k<mcount[0][g];k++){ int gp=mgidx[0][g][k]; if(gdist[gp]<0){gdist[gp]=gdist[g]+1;qq[t++]=gp;} } }
}

static uint8_t *bmin,*bmax;
/* greedy two-phase: phase 1 = optimal to a NEAREST colours-home state, phase 2 = grid distance.
   bmin/bmax = min/max over nearest home states of gdist. */
static uint32_t bfs(int g0, uint64_t *visited_out, uint64_t hist[256], uint32_t *anti_out){
    memset(dist, 0xFF, NST); griddist(g0);
    int col[N2]; for(int i=0;i<N2;i++) col[i]=boxof(i);
    size_t head=0, tail=0; uint64_t visited=0;
    for(int g=0;g<NG;g++){ uint32_t s=(uint32_t)g*COLSP+encode(g,col); dist[s]=0; bmin[s]=bmax[s]=gdist[g]; q[tail++]=s; }
    uint64_t hmin[32]={0},hmax[32]={0}; uint32_t wmin=0,wmax=0,p1=0;
    while(head<tail){
        uint32_t s=q[head++]; int g=s/COLSP; uint32_t ci=s%COLSP;
        uint8_t dcur=dist[s]; visited++;
        hmin[dcur+bmin[s]]++; hmax[dcur+bmax[s]]++;
        if((uint32_t)dcur+bmin[s]>wmin)wmin=dcur+bmin[s];
        if((uint32_t)dcur+bmax[s]>wmax)wmax=dcur+bmax[s];
        if(dcur>p1)p1=dcur;
        int c[N2], nc[N2]; decode(g,ci,c);
        for(int k=0;k<mcount[0][g];k++){
            int gp=mgidx[0][g][k]; const int *p=mperm[0][g][k];
            for(int x=0;x<N2;x++) nc[p[x]]=c[x];
            uint32_t ns=(uint32_t)gp*COLSP + encode(gp,nc);
            if(dist[ns]==0xFF){ dist[ns]=dcur+1; bmin[ns]=bmin[s]; bmax[ns]=bmax[s]; q[tail++]=ns; }
            else if(dist[ns]==dcur+1){ if(bmin[s]<bmin[ns])bmin[ns]=bmin[s]; if(bmax[s]>bmax[ns])bmax[ns]=bmax[s]; }
        }
    }
    printf("   phase-1 max %u; greedy two-phase worst: best tie-break %u, worst tie-break %u\n   best-tie hist:",p1,wmin,wmax);
    for(int d=0;d<=(int)wmin;d++)printf(" %llu",(unsigned long long)hmin[d]);
    printf("\n   worst-tie hist:"); for(int d=0;d<=(int)wmax;d++)printf(" %llu",(unsigned long long)hmax[d]); printf("\n");
    memset(hist,0,256*sizeof(uint64_t)); *visited_out=visited; *anti_out=0; return wmin;
}

int main(int argc,char**argv){
    FILE *f = fopen((argc>1?argv[1]:"moves_4x4.txt"),"r");
    if(!f){ perror("moves"); return 1; }
    int ng; if(fscanf(f,"%d",&ng)!=1||ng!=NG){ fprintf(stderr,"bad ng\n"); return 1; }
    for(int g=0; g<NG; g++) for(int i=0;i<N2;i++) fscanf(f,"%d",&grid[g][i]);
    for(int g=0; g<NG; g++){ int cnt[N]={0,0,0,0};
        for(int i=0;i<N2;i++){ int d=grid[g][i]-1; cells_d[g][d][cnt[d]++]=i; } }
    for(int m=0;m<2;m++) for(int g=0; g<NG; g++){
        int c; fscanf(f,"%d",&c); mcount[m][g]=c;
        for(int k=0;k<c;k++){ fscanf(f,"%d",&mgidx[m][g][k]);
            for(int i=0;i<N2;i++) fscanf(f,"%d",&mperm[m][g][k][i]); } }
    fclose(f);
    build_perms();

    dist = malloc(NST); bmin=malloc(NST); bmax=malloc(NST);
    q = malloc((size_t)48000000 * sizeof(uint32_t));
    if(!dist||!q){ fprintf(stderr,"oom\n"); return 1; }

    /* the 12 first-row-fixed representatives (first row = 1 2 3 4) */
    int reps[64], nreps=0;
    for(int g=0; g<NG; g++)
        if(grid[g][0]==1&&grid[g][1]==2&&grid[g][2]==3&&grid[g][3]==4) reps[nreps++]=g;
    printf("picture reps (first row 1234): %d grids:", nreps);
    for(int i=0;i<nreps;i++) printf(" %d", reps[i]); printf("\n");

    uint64_t hist[256], besthist[256]; uint32_t bestecc=0, bestg=0, bestanti=0; uint64_t bestvis=0;
    for(int i=0;i<nreps;i+=(argc>2?atoi(argv[2]):1)){
        uint64_t vis, anti_vis; uint32_t anti;
        uint32_t ecc=bfs(reps[i], &vis, hist, &anti);
        printf("  rep grid %3d : ecc %u, reachable %llu\n", reps[i], ecc,(unsigned long long)vis);
        if(ecc>bestecc){ bestecc=ecc; bestg=reps[i]; bestanti=anti; bestvis=vis;
            memcpy(besthist,hist,sizeof(hist)); }
    }
    printf("\n### PICTURE God's number (max over reps): %u ###\n", bestecc);
    printf("reachable from a picture state: %llu of %u (%.4f)\n",
           (unsigned long long)bestvis, NST, (double)bestvis/NST);
    printf("distance distribution (hardest rep, grid %u):\n", bestg);
    for(int d=0; d<=(int)bestecc; d++) printf("  %2d : %llu\n", d,(unsigned long long)besthist[d]);

    free(dist); free(q);
    return 0;
}
