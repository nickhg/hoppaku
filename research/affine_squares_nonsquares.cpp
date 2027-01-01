// f constant on cosets of the index-e subgroup of F_p^*, f_0 free; same for g. Count symbol-Hamiltonian designs not of Theorem 8 type
#include <bits/stdc++.h>
using namespace std;int main(int c,char**a){int p=atoi(a[1]);const int e=2;vector<int>cls(p,0);for(int z=1;z<p;z++)cls[z]=2;for(int z=1;z<p;z++)cls[z*z%p]=1; //0:zero 1:QR 2:NQR
 vector<array<int,2>>de;for(int k=1;k<=p/2;k++)for(int y=0;y<=p;y++){int X=y==p?0:1,Y=y==p?1:y;de.push_back({X*k%p,Y*k%p});}
 long tot=0,t8=0;map<string,long>ty;string ex;
 // f1=(1,0), g1=(0,1); scaling lets the first nonzero of certain entries be 1: fix f0 or f2 second coordinate in {0,1}
 #pragma omp parallel for schedule(dynamic) collapse(2)
 for(int f0=1;f0<p*p;f0++)for(int f2=1;f2<p*p;f2++){int A[3][2]={{f0/p,f0%p},{1,0},{f2/p,f2%p}};if(!A[0][0]||!A[2][0])continue;int lead=A[0][1]?A[0][1]:A[2][1];if(lead!=1)continue;
  for(int g0=1;g0<p*p;g0++){int B0[2]={g0/p,g0%p};if(!B0[1])continue;bool bad=false;for(int i=0;i<3;i++)if((A[i][0]*B0[1]-A[i][1]*B0[0])%p==0)bad=true;if(bad)continue;
   for(int g2=1;g2<p*p;g2++){int B2[2]={g2/p,g2%p};if(!B2[1])continue;bad=false;for(int i=0;i<3;i++)if((A[i][0]*B2[1]-A[i][1]*B2[0])%p==0)bad=true;if(bad)continue;
    int G[3][2]={{B0[0],B0[1]},{0,1},{B2[0],B2[1]}};bool ok=true;
    for(auto&d:de){int v[3],u[3];for(int i=0;i<3;i++){v[i]=(A[i][0]*d[0]+A[i][1]*d[1])%p;u[i]=(G[i][0]*d[0]+G[i][1]*d[1])%p;}int b=0,s=0,q=0;do{s+=u[cls[b]];if(s>=p)s-=p;b-=v[cls[s]];if(b<0)b+=p;q++;}while(b||s);if(q!=p*p){ok=false;break;}}
    if(ok){bool t=(f2==p)&&(g2==1);
    #pragma omp critical
    {if(t)t8++;else{tot++;string k=string("f:")+(f2==p?"f1=f2":f0==f2?"f0=f2":f0==p?"f0=f1":"all different")+"  g:"+(g2==1?"g1=g2":g0==g2?"g0=g2":g0==1?"g0=g1":"all different");ty[k]++;if(ex.empty()){ex="f0="+to_string(A[0][0])+","+to_string(A[0][1])+" f2="+to_string(A[2][0])+","+to_string(A[2][1])+" g0="+to_string(B0[0])+","+to_string(B0[1])+" g2="+to_string(B2[0])+","+to_string(B2[1]);}}}}}}}
 printf("p=%d: Theorem 8 type %ld, others %ld  %s\n",p,t8,tot,ex.c_str());for(auto&x:ty)printf("    %s: %ld\n",x.first.c_str(),x.second);}
