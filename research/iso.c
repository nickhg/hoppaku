#include <stdio.h>
#include "tabs.h"
int X[9],Y[9];
int orth(int*f,int*g){int s=0;for(int i=0;i<9;i++){int k=f[i]*3+g[i];if(s>>k&1)return 0;s|=1<<k;}return 1;}
int main(){for(int i=0;i<9;i++){X[i]=i/3;Y[i]=i%3;}
 static char C[216][216];for(int a=0;a<216;a++)for(int b=0;b<216;b++)C[a][b]=orth(F[a],G[b]);
 long tot=0,iso=0;
 for(int f1=0;f1<216;f1++)for(int f2=0;f2<216;f2++)for(int g1=0;g1<216;g1++){if(!C[f1][g1]||!C[f2][g1])continue;
  for(int g2=0;g2<216;g2++){if(!C[f1][g2]||!C[f2][g2])continue;tot++;
   int*f[3]={X,F[f1],F[f2]};int*g[3]={Y,G[g1],G[g2]};int ok=1;
   for(int u=0;u<9&&ok;u++)for(int v=u+1;v<9;v++){int fe=1,ge=1;for(int s=0;s<3;s++){fe&=f[s][u]==f[s][v];ge&=g[s][u]==g[s][v];}if(fe||ge){ok=0;break;}}
   iso+=ok;}}
 printf("total %ld isolated %ld\n",tot,iso);}
