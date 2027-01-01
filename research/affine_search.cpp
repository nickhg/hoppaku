// Own searches for handoff 88 (none of wc's code used).
// Affine grid: stack forms f_s, band forms g_b on F_p^2. For two symbols with difference delta, with
// v_s=f_s(delta), u_b=g_b(delta), the symbol cycles are the cycles of T(b,s)=(b-v_{s+u_b}, s+u_b).
//   ./aff P check            T-map against cycles on the full grid, random designs
//   ./aff 5 all OUT          every affine 25x25 design (normalized f_0=x, first form not parallel to it = y); classes
//   ./aff P two MODE         two stack forms and two band forms; MODE none|trans|agl = reduction of the index sets
//   ./aff P sq               forms depending on index 0 / nonzero square / nonsquare
#include <bits/stdc++.h>
using namespace std;
int p,N;typedef vector<int> V;
inline int md(int x){x%=p;return x<0?x+p:x;}
bool single(const int*v,const int*u){int b=0,s=0,n=0;do{s+=u[b];if(s>=p)s-=p;b-=v[s];if(b<0)b+=p;n++;}while((b||s)&&n<=N);return n==N&&!b&&!s;}
// full grid tools
void grid(const vector<array<int,2>>&f,const vector<array<int,2>>&g,V&G,bool&ok){G.assign(N*N,-1);ok=true;
    for(int b=0;b<p;b++)for(int s=0;s<p;s++)for(int x=0;x<p;x++)for(int y=0;y<p;y++){
        int r=b*p+md(s+g[b][0]*x+g[b][1]*y),c=s*p+md(b+f[s][0]*x+f[s][1]*y);if(G[r*N+c]>=0){ok=false;return;}G[r*N+c]=x*p+y;}}
bool gridham(const V&G){V rc(N*N),cr(N*N);for(int r=0;r<N;r++)for(int c=0;c<N;c++){rc[r*N+G[r*N+c]]=c;cr[c*N+G[r*N+c]]=r;}
    for(int a=0;a<N;a++)for(int d=0;d<a;d++){int r=0,n=0;do{r=cr[rc[r*N+d]*N+a];n++;}while(r);if(n!=N)return false;}return true;}
bool tham(const vector<array<int,2>>&f,const vector<array<int,2>>&g){int v[32],u[32];
    for(int x=0;x<p;x++)for(int y=0;y<p;y++)if(x||y){for(int i=0;i<p;i++){v[i]=md(f[i][0]*x+f[i][1]*y);u[i]=md(g[i][0]*x+g[i][1]*y);}if(!single(v,u))return false;}return true;}
V canon(const V&L){V best;V q(N),o(N),sy(N),t(N*N),rw(N);
    for(int i=0;i<N;i++){for(int c=0;c<N;c++)q[L[i*N+c]]=c;
        for(int j=0;j<N;j++)if(j!=i)for(int c0=0;c0<N;c0++){
            int c=c0;for(int k=0;k<N;k++){o[k]=c;sy[L[i*N+c]]=k;c=q[L[j*N+c]];}
            for(int r=0;r<N;r++)rw[sy[L[r*N+o[0]]]]=r;
            int cmp=best.empty()?-1:0;
            for(int k=0;k<N&&cmp<=0;k++)for(int m=0;m<N;m++){int w=sy[L[rw[k]*N+o[m]]];t[k*N+m]=w;
                if(cmp==0){if(w<best[k*N+m])cmp=-1;else if(w>best[k*N+m]){cmp=1;break;}}}
            if(cmp<0)best=t;}}
    return best;}
V classof(const V&G){V L1(N*N),L2(N*N);for(int r=0;r<N;r++)for(int c=0;c<N;c++){int d=G[r*N+c];L1[d*N+c]=r;L2[d*N+r]=c;}return min(canon(L1),canon(L2));}
int main(int argc,char**argv){p=atoi(argv[1]);N=p*p;string mode=argv[2];
 if(mode=="check"){mt19937 rng(7);long n=0,bad=0,h=0;
    for(int it=0;it<(p==5?20000:3000);it++){vector<array<int,2>>f(p),g(p);
        // bias to Theorem-8-like and random designs alike
        array<int,2> a={(int)(rng()%p),(int)(rng()%p)},b2={(int)(rng()%p),(int)(rng()%p)},c={(int)(rng()%p),(int)(rng()%p)},d={(int)(rng()%p),(int)(rng()%p)};
        for(int i=0;i<p;i++){f[i]=(rng()%p<2)?b2:a;g[i]=(rng()%p<2)?d:c;if(it%3==0){f[i]={(int)(rng()%p),(int)(rng()%p)};}}
        V G;bool ok;grid(f,g,G,ok);bool th=tham(f,g);
        if(!ok){ if(th)bad++; continue;}
        bool gh=gridham(G);n++;h+=gh;bad+=(gh!=th);}
    printf("p=%d T-map vs full grid: valid designs %ld, symbol-Hamiltonian %ld, mismatches %ld\n",p,n,h,bad);
 }else if(mode=="all"){ // p=5
    int P5=1;for(int i=0;i<p;i++)P5*=p;vector<char> C((size_t)P5*P5);
    {int v[8],u[8];for(int a=0;a<P5;a++){int t=a;for(int i=0;i<p;i++){v[i]=t%p;t/=p;}for(int b=0;b<P5;b++){t=b;for(int i=0;i<p;i++){u[i]=t%p;t/=p;}C[(size_t)a*P5+b]=single(v,u);}}}
    vector<array<int,2>> forms;for(int a=0;a<p;a++)for(int b=0;b<p;b++)if(a||b)forms.push_back({a,b});
    long found=0,t8=0;set<V> classes,t8classes;map<int,long> bynf;
    vector<array<int,2>> f(p),g(p);f[0]={1,0};
    function<void(int,bool)> rec=[&](int k,bool seen){
        if(k==p){ if(!seen)return;
            int V1=0,V2=0;for(int i=p-1;i>=0;i--){V1=V1*p+f[i][0];V2=V2*p+f[i][1];}
            vector<int> L1,L2;for(int u=0;u<P5;u++){if(C[(size_t)V1*P5+u])L1.push_back(u);if(C[(size_t)V2*P5+u])L2.push_back(u);}
            for(int u1:L1)for(int u2:L2){int d1[8],d2[8];int t=u1;for(int i=0;i<p;i++){d1[i]=t%p;t/=p;}t=u2;for(int i=0;i<p;i++){d2[i]=t%p;t/=p;}
                bool ok=true;
                for(int al=0;al<p&&ok;al++)for(int be=0;be<p;be++){if((!al&&!be)||(al==1&&!be)||(!al&&be==1))continue;
                    int vi=0,ui=0;for(int i=p-1;i>=0;i--){vi=vi*p+(al*f[i][0]+be*f[i][1])%p;ui=ui*p+(al*d1[i]+be*d2[i])%p;}
                    if(!C[(size_t)vi*P5+ui]){ok=false;break;}}
                if(!ok)continue;
                for(int i=0;i<p;i++)g[i]={d1[i],d2[i]};
                found++;V G;bool v;grid(f,g,G,v);if(!v||!gridham(G)){puts("ERROR: found design fails on the full grid");exit(1);}
                V cl=classof(G);classes.insert(cl);
                set<array<int,2>> sf(f.begin(),f.end()),sg(g.begin(),g.end());map<array<int,2>,int> cf,cg;for(auto&x:f)cf[x]++;for(auto&x:g)cg[x]++;
                bool is8=sf.size()==2&&sg.size()==2&&(cf.begin()->second==1||cf.begin()->second==p-1)&&(cg.begin()->second==1||cg.begin()->second==p-1);
                if(is8){t8++;t8classes.insert(cl);}
                bynf[sf.size()*10+sg.size()]++;}
            return;}
        for(auto&fm:forms){bool par=(fm[1]==0);
            if(!seen&&!par&&!(fm[0]==0&&fm[1]==1))continue;   // first form not parallel to x must be y
            f[k]=fm;rec(k+1,seen||!par);}};
    rec(1,false);
    printf("p=%d all affine designs (normalized): symbol-Hamiltonian %ld, classes %zu; of Theorem 8 type %ld, classes %zu\n",p,found,classes.size(),t8,t8classes.size());
    printf("by (number of different stack forms, band forms):");for(auto&e:bynf)printf(" (%d,%d):%ld",e.first/10,e.first%10,e.second);puts("");
 }else if(mode=="two"){string red=argv[3];
    // index sets up to the chosen reduction
    auto canonset=[&](int m)->int{int best=m;
        for(int mu=1;mu<p;mu++){if(red!="agl"&&mu>1)break;for(int t=0;t<p;t++){if(red=="none"&&t)break;int r=0;for(int i=0;i<p;i++)if(m>>i&1)r|=1<<((mu*i+t)%p);best=min(best,r);}}return best;};
    vector<int> reps;for(int m=1;m<(1<<p)-1;m++){int k=__builtin_popcount(m);if(red=="agl"&&k>(p-1)/2)continue;if(canonset(m)==m)reps.push_back(m);}
    long t8=0,other=0;map<string,long> kinds;map<pair<int,int>,long> ex;
    int v[32],u[32];
    for(int S:reps)for(int B:reps){
        for(int a=0;a<p;a++)for(int b=0;b<p;b++){if(a==1&&b==0)continue;for(int c=0;c<p;c++)for(int d=0;d<p;d++){if(c==0&&d==1)continue;
            bool ok=true;
            for(int x=0;x<p&&ok;x++)for(int y=0;y<p;y++){if(!x&&!y)continue;int f1=md(a*x+b*y),g1=md(c*x+d*y);
                for(int i=0;i<p;i++){v[i]=(S>>i&1)?f1:x;u[i]=(B>>i&1)?g1:y;}
                if(!single(v,u)){ok=false;break;}}
            if(!ok)continue;
            int ks=__builtin_popcount(S),kb=__builtin_popcount(B);
            bool is8=(ks==1||ks==p-1)&&(kb==1||kb==p-1);
            if(is8)t8++;else{other++;char buf[64];sprintf(buf,"%d exceptional stacks, %d exceptional bands",ks,kb);kinds[buf]++;ex[{S,B}]++;}}}}
    printf("p=%d two forms on each side, reduction %s: %zu index sets; Theorem 8 type %ld; other %ld\n",p,red.c_str(),reps.size(),t8,other);
    for(auto&e:kinds)printf("   %s: %ld\n",e.first.c_str(),e.second);
    if(other){set<int> Ss;for(auto&e:ex){Ss.insert(__builtin_popcount(e.first.first)>1&&__builtin_popcount(e.first.first)<p-1?e.first.first:e.first.second);}
        printf("   index sets that occur (as lists):");for(int m:Ss){printf(" {");for(int i=0;i<p;i++)if(m>>i&1)printf("%d ",i);printf("}");}puts("");}
 }else if(mode=="sq"){
    vector<int> cls(p,2);cls[0]=0;for(int z=1;z<p;z++)cls[z*z%p]=1;
    int P3=p*p*p;vector<char> C((size_t)P3*P3);int v[32],u[32];
    for(int a=0;a<P3;a++){int va[3]={a%p,a/p%p,a/p/p};for(int i=0;i<p;i++)v[i]=va[cls[i]];
        for(int b=0;b<P3;b++){int ub[3]={b%p,b/p%p,b/p/p};for(int i=0;i<p;i++)u[i]=ub[cls[i]];C[(size_t)a*P3+b]=single(v,u);}}
    // phi_0=x, psi_0=y. Values at e1: v=(1,vQ,vN), u=(0,uQ,uN); at e2: v=(0,vQ,vN), u=(1,uQ,uN).
    struct W{int vq,vn,uq,un;};vector<W> L1,L2;
    for(int vq=0;vq<p;vq++)for(int vn=0;vn<p;vn++)for(int uq=0;uq<p;uq++)for(int un=0;un<p;un++){
        if(C[(size_t)(1+vq*p+vn*p*p)*P3+(0+uq*p+un*p*p)])L1.push_back({vq,vn,uq,un});
        if(C[(size_t)(0+vq*p+vn*p*p)*P3+(1+uq*p+un*p*p)])L2.push_back({vq,vn,uq,un});}
    long t8=0,two=0,three=0;
    for(auto&w1:L1)for(auto&w2:L2){bool ok=true;
        for(int al=0;al<p&&ok;al++)for(int be=0;be<p;be++){if((!al&&!be)||(al==1&&!be)||(!al&&be==1))continue;
            int vi=al%p+((al*w1.vq+be*w2.vq)%p)*p+((al*w1.vn+be*w2.vn)%p)*p*p, ui=be%p+((al*w1.uq+be*w2.uq)%p)*p+((al*w1.un+be*w2.un)%p)*p*p;
            if(!C[(size_t)vi*P3+ui]){ok=false;break;}}
        if(!ok)continue;
        // forms: phi_0=(1,0), phi_Q=(w1.vq,w2.vq), phi_N=(w1.vn,w2.vn); psi_0=(0,1), psi_Q=(w1.uq,w2.uq), psi_N=(w1.un,w2.un)
        set<pair<int,int>> sf={{1,0},{w1.vq,w2.vq},{w1.vn,w2.vn}},sg={{0,1},{w1.uq,w2.uq},{w1.un,w2.un}};
        bool fqn=(w1.vq==w1.vn&&w2.vq==w2.vn),gqn=(w1.uq==w1.un&&w2.uq==w2.un);
        if(fqn&&gqn)t8++;else if(sf.size()<=2&&sg.size()<=2)two++;else three++;}
    printf("p=%d forms by square class: symbol-Hamiltonian designs %ld; Theorem 8 type %ld; other with at most two forms a side %ld; with three forms on a side %ld\n",p,t8+two+three,t8,two,three);
 }
else if(mode=="twoclasses"){ // classes of all designs with two stack forms and two band forms (translation classes of index sets)
    vector<int> reps;for(int m=1;m<(1<<p)-1;m++){int best=m;for(int t=0;t<p;t++){int r=0;for(int i=0;i<p;i++)if(m>>i&1)r|=1<<((i+t)%p);best=min(best,r);}if(best==m)reps.push_back(m);}
    set<V> all,t8;map<pair<int,int>,set<V>> bykind;long n=0;
    for(int S:reps)for(int B:reps)for(int a=0;a<p;a++)for(int b=0;b<p;b++){if(a==1&&b==0)continue;for(int c=0;c<p;c++)for(int d=0;d<p;d++){if(c==0&&d==1)continue;
        vector<array<int,2>> f(p),g(p);for(int i=0;i<p;i++){f[i]=(S>>i&1)?array<int,2>{a,b}:array<int,2>{1,0};g[i]=(B>>i&1)?array<int,2>{c,d}:array<int,2>{0,1};}
        if(!tham(f,g))continue;V G;bool ok;grid(f,g,G,ok);if(!ok||!gridham(G)){puts("ERROR");return 1;}
        n++;V cl=classof(G);all.insert(cl);int ks=__builtin_popcount(S),kb=__builtin_popcount(B);ks=min(ks,p-ks);kb=min(kb,p-kb);
        if(ks==1&&kb==1)t8.insert(cl);bykind[{min(ks,kb),max(ks,kb)}].insert(cl);}}
    printf("p=%d two forms a side: designs %ld, classes %zu, of Theorem 8 type %zu\n",p,n,all.size(),t8.size());
    for(auto&e:bykind)printf("   %d and %d exceptional: %zu classes\n",e.first.first,e.first.second,e.second.size());
 }else if(mode=="example"){ // p=7: bands y, except x+5y on band 0; stacks x, except 2x+y on stacks 0,1,3
    vector<array<int,2>> f(p,array<int,2>{1,0}),g(p,array<int,2>{0,1});g[0]={1,5};f[0]=f[1]=f[3]={2,1};
    V G;bool ok;grid(f,g,G,ok);printf("p=7 example: valid %d, symbol-Hamiltonian on the full grid %d, by the box map %d\n",(int)ok,(int)(ok&&gridham(G)),(int)tham(f,g));
 }
}
