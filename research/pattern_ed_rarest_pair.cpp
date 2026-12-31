// Exact counts up to symmetry of k-digit patterns with every pair fully entwined (each pair one 18-cell component).
// Every unordered pair has one of 105 classes, ordered rarest first. Each pattern is built only around a pair of its
// lowest class, moved to (T0, rep). Canonical form: the least image over all symmetries that send such a pair to (T0, rep).
// The number of images equal to the least one is |Stab|, so sum |G|/|Stab| must equal the fixed-board count N_k.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef array<int,9> T; typedef array<uint8_t,81> P; typedef unsigned __int128 U; typedef unsigned long long ull;
vector<T> t; vector<uint16_t> id;
int key(const T&a){int k=0;for(int r=0;r<8;r++)k=k*9+a[r];return k;}
bool one(const T&a,const T&b){for(int r=0;r<9;r++)if(a[r]==b[r])return false;int ra[9],ba[9],p[9];
 for(int x=0;x<9;x++){ra[a[x]]=x;ba[x/3*3+a[x]/3]=x;p[x]=x;}auto f=[&](int x){while(p[x]!=x)x=p[x];return x;};
 for(int q=0;q<9;q++){int u=f(q),v=f(ra[b[q]]);p[u]=v;u=f(q);v=f(ba[q/3*3+b[q]/3]);p[u]=v;}int c=0;for(int x=0;x<9;x++)c+=p[x]==x;return c==1;}
inline int act(const P&g,int x){T b;const T&a=t[x];for(int r=0;r<9;r++){int z=g[r*9+a[r]];b[z/9]=z%9;}return id[key(b)];}
bool tile(int*used,int m){ // can the free cells be split into m templates?
 if(m==0)return true; // rows/cols/boxes stay regular, so m==1 always works
 if(m==1)return true;
 int first=__builtin_ctz(~used[0]&511);int pick[9];
 function<bool(int,int,int)>f=[&](int r,int c,int b)->bool{if(r==9){int u[9];for(int i=0;i<9;i++)u[i]=used[i]|1<<pick[i];return tile(u,m-1);}
  for(int y=0;y<9;y++){if(r==0&&y!=first)continue;if((used[r]>>y&1)||(c>>y&1)||(b>>(y/3)&1))continue;pick[r]=y;if(f(r+1,c|1<<y,r%3==2?0:b|1<<y/3))return true;}return false;};
 return f(0,0,0);}
int main(int ac,char**av){const int K=atoi(av[1]);const ull G=3359232;T p;iota(p.begin(),p.end(),0);id.assign(43046721,0);
 do{bool ok=1;for(int i=0;i<9&&ok;i+=3){int m=0;for(int j=0;j<3;j++)m|=1<<p[i+j]/3;ok=m==7;}if(ok){id[key(p)]=t.size();t.push_back(p);}}while(next_permutation(p.begin(),p.end()));
 int N=t.size();vector<array<int,9>>L;{array<int,9>q;iota(q.begin(),q.end(),0);do{bool ok=1;for(int i=0;i<9;i+=3)ok&=q[i]/3==q[i+1]/3&&q[i]/3==q[i+2]/3;if(ok)L.push_back(q);}while(next_permutation(q.begin(),q.end()));}
 vector<P>st;for(auto&R:L)for(int tr=0;tr<2;tr++){int cm[9];bool ok=1;if(!tr)for(int r=0;r<9;r++)cm[t[0][r]]=t[0][R[r]];else{int inv[9];for(int r=0;r<9;r++)inv[t[0][r]]=r;for(int r=0;r<9;r++)cm[t[0][r]]=inv[R[r]];}
  for(int i=0;i<9;i+=3)ok&=cm[i]/3==cm[i+1]/3&&cm[i]/3==cm[i+2]/3;if(!ok)continue;P g;for(int r=0;r<9;r++)for(int q=0;q<9;q++)g[r*9+q]=tr?cm[q]*9+R[r]:R[r]*9+cm[q];if(act(g,0)==0)st.push_back(g);}
 vector<vector<uint16_t>>S(st.size(),vector<uint16_t>(N));for(size_t i=0;i<st.size();i++)for(int x=0;x<N;x++)S[i][x]=act(st[i],x);
 vector<P>to(N);{vector<P>gen,fr(N);for(auto&R:L){P g,h;for(int r=0;r<9;r++)for(int q=0;q<9;q++){g[r*9+q]=R[r]*9+q;h[r*9+q]=r*9+R[q];}gen.push_back(g);gen.push_back(h);}
  vector<char>seen(N);vector<int>Q{0};for(int z=0;z<81;z++)fr[0][z]=z;seen[0]=1;for(size_t h=0;h<Q.size();h++){int x=Q[h];for(auto&g:gen){int y=act(g,x);if(!seen[y]){seen[y]=1;for(int z=0;z<81;z++)fr[y][z]=g[fr[x][z]];Q.push_back(y);}}}
  for(int m=0;m<N;m++)for(int z=0;z<81;z++)to[m][fr[m][z]]=z;}
 vector<int>nb;for(int i=1;i<N;i++)if(one(t[0],t[i]))nb.push_back(i);int n=nb.size();
 vector<int>orb(N,-1);vector<int>rep,sz;for(int x:nb)if(orb[x]<0){int c=rep.size(),s=0;for(auto&g:S)if(orb[g[x]]<0){orb[g[x]]=c;s++;}rep.push_back(x);sz.push_back(s);}
 int O=rep.size();vector<int>rv(O);for(int c=0;c<O;c++)rv[c]=orb[act(to[rep[c]],0)]; // (T0,x)->(x',T0)
 vector<int>cl;for(int c=0;c<O;c++)if(rv[c]>=c)cl.push_back(c);sort(cl.begin(),cl.end(),[&](int a,int b){return sz[a]<sz[b];});
 vector<int>cls(O);for(size_t i=0;i<cl.size();i++)cls[cl[i]]=cls[rv[cl[i]]]=i;
 vector<vector<uint8_t>>sto(N);for(int x:nb)for(size_t s=0;s<S.size();s++)if(S[s][x]==rep[cl[cls[orb[x]]]])sto[x].push_back(s); // empty if x is only the reversed orientation
 vector<vector<uint8_t>>E(n,vector<uint8_t>(n));
 #pragma omp parallel for schedule(dynamic,16)
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j&&one(t[nb[i]],t[nb[j]]))E[i][j]=1+cls[orb[act(to[nb[i]],nb[j])]];
 printf("|G| %zu stab %zu partners %d ordered classes %d unordered %zu\n",L.size()*L.size()*2,S.size(),n,O,cl.size());fflush(stdout);
 // canonical form of T0,C[1..K-1] whose lowest pair class is c
 auto canon=[&](const int*C,int c,int&stab){U best=~(U)0;stab=0;int im[9];for(int a=0;a<K;a++){bool have=false;
   for(int b=0;b<K;b++){if(b==a)continue;if(!have){for(int d=0;d<K;d++)im[d]=d==a?0:(C[a]?act(to[C[a]],C[d]):C[d]);have=true;}
    if(cls[orb[im[b]]]!=c)continue;for(int s:sto[im[b]]){uint16_t v[8];int k=0;for(int d=0;d<K;d++)if(d!=a&&d!=b){uint16_t x=S[s][im[d]];int j=k++;while(j&&v[j-1]>x){v[j]=v[j-1];j--;}v[j]=x;}
     U z=0;for(int i=0;i<k;i++)z=z<<16|v[i];if(z<best)best=z,stab=1;else if(z==best)stab++;}}}return best;};
 ull ED=0,EX=0,raw=0;U SG=0,SX=0;
 for(size_t c=0;c<cl.size();c++){int r=rep[cl[c]],i=lower_bound(nb.begin(),nb.end(),r)-nb.begin();
  vector<int>V;for(int j=0;j<n;j++)if(E[i][j]>c&&cls[orb[nb[j]]]>=(int)c)V.push_back(j);int m=V.size(),w=(m+63)/64;
  vector<ull>B((size_t)m*w);
  #pragma omp parallel for
  for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)if(E[V[a]][V[b]]>c)B[(size_t)a*w+b/64]|=1ull<<b%64;
  int NT=omp_get_max_threads();vector<vector<U>>out(NT);
  #pragma omp parallel for schedule(dynamic,2)
  for(int a=0;a<m;a++){auto&o=out[omp_get_thread_num()];int C[9]={0,r,nb[V[a]]};vector<array<ull,180>>buf(K+1);
   auto emit=[&](){int s;o.push_back(canon(C,c,s));if(o.size()>=(1u<<26)){sort(o.begin(),o.end());o.erase(unique(o.begin(),o.end()),o.end());}};
   if(K==3){emit();continue;}
   function<void(int,int)>rec=[&](int d,int lo){for(int q=lo;q<w;q++){ull y=buf[d][q];while(y){int b=q*64+__builtin_ctzll(y);y&=y-1;C[d]=nb[V[b]];if(d==K-1){emit();continue;}
      ull any=0;const ull*Bb=&B[(size_t)b*w];for(int z=b/64;z<w;z++)any|=buf[d+1][z]=buf[d][z]&Bb[z];if(any)rec(d+1,b/64);}}};
   memcpy(buf[3].data(),&B[(size_t)a*w],w*8);rec(3,a/64);}
  vector<U>a;for(auto&o:out){raw+=o.size();a.insert(a.end(),o.begin(),o.end());vector<U>().swap(o);}sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());
  ull ex=0,sg=0,sx=0;
  #pragma omp parallel for schedule(dynamic,512) reduction(+:ex,sg,sx)
  for(size_t q=0;q<a.size();q++){int C[9]={0,r};U z=a[q];for(int j=K-1;j>1;j--){C[j]=(int)(z&65535);z>>=16;}int s;canon(C,c,s);sg+=G/s;
   int used[9]={};for(int j=0;j<K;j++)for(int x=0;x<9;x++)used[x]|=1<<t[C[j]][x];if(tile(used,9-K)){ex++;sx+=G/s;}}
  ED+=a.size();EX+=ex;SG+=sg;SX+=sx;if(K>=5&&c%10==0){fprintf(stderr,"class %zu size %d V %d ED so far %llu\n",c,sz[cl[c]],m,ED);}}
 printf("k=%d forms %llu ED %llu extend %llu not %llu\n  fixed board %llu extend %llu\n",K,raw,ED,EX,ED-EX,(ull)SG,(ull)SX);}
