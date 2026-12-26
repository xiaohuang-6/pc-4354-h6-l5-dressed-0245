// Moment matrices of operators on the infinite square lattice.
// stdin:  nblocks; per block: nchar g-list (indices of D4 elements with character), nops; per op: nterms; per term: coef k then k ops (type spin x y)
// Entry (i,j) = sum_g chi(g) omega(O_i^dagger g(O_j)), i<=j.  Output binary triplets block,i,j,id,coef (int32) and the monomial list.
#include <cstdio>
#include <vector>
#include <algorithm>
#include <unordered_map>
#include <cstdint>
#include <cstring>
#include <string>
#include <map>
#include <cstdlib>
using namespace std;
struct Op{int8_t t,s,x,y;};              // t=0 creation, 1 annihilation; s=0 up, 1 down
typedef vector<Op> Mon; struct Term{int c;Mon m;}; typedef vector<Term> Poly;
static inline int key(const Op&o){return (o.t<<20)|((o.x+64)<<12)|((o.y+64)<<4)|o.s;}   // creations first, then annihilations, each by site then spin
static int G[8][4]={{1,0,0,1},{-1,0,0,1},{1,0,0,-1},{-1,0,0,-1},{0,1,1,0},{0,-1,1,0},{0,1,-1,0},{0,-1,-1,0}};
static int NG=8;
static Op act(int g,Op o){int x=o.x,y=o.y;o.x=G[g][0]*x+G[g][1]*y;o.y=G[g][2]*x+G[g][3]*y;return o;}
struct K{uint64_t w[7];bool operator==(const K&o)const{return !memcmp(w,o.w,sizeof w);}};
struct HK{size_t operator()(const K&k)const{uint64_t h=1469598103934665603ull;for(int i=0;i<7;i++){h^=k.w[i];h*=1099511628211ull;h^=h>>29;}return h;}};
static K pack(const Mon&m){K k;memset(&k,0,sizeof k);uint8_t b[56]={0};int n=m.size();b[0]=n;for(int i=0;i<n;i++){b[1+3*i]=(m[i].t<<1|m[i].s)+1;b[2+3*i]=m[i].x+64;b[3+3*i]=m[i].y+64;}memcpy(k.w,b,56);return k;}
static int sortm(Mon&m){int s=1;for(size_t i=1;i<m.size();i++)for(size_t j=i;j>0&&key(m[j])<key(m[j-1]);j--){swap(m[j],m[j-1]);s=-s;}
  for(size_t i=1;i<m.size();i++)if(key(m[i])==key(m[i-1]))return 0;return s;}
static void shift(Mon&m){int a=99,b=99;for(auto&o:m){a=min<int>(a,o.x);b=min<int>(b,o.y);}for(auto&o:m){o.x-=a;o.y-=b;}}
unordered_map<K,pair<int,int>,HK> cache; unordered_map<K,int,HK> ids; vector<Mon> mons;
static pair<int,int> canon(Mon m){       // m sorted; returns (id,sign), sign 0 if the expectation vanishes by symmetry
  shift(m); K k0=pack(m); auto it=cache.find(k0); if(it!=cache.end())return it->second;
  Mon best;int bs=0;bool zero=false;vector<int> kb;
  for(int hc=0;hc<2;hc++)for(int g=0;g<NG;g++)for(int f=0;f<1;f++){
    Mon q=m; if(hc){reverse(q.begin(),q.end());for(auto&o:q)o.t^=1;} for(auto&o:q){o=act(g,o);o.s^=f;} shift(q);int s=sortm(q);
    vector<int> kk;for(auto&o:q)kk.push_back(key(o));
    if(best.empty()||kk<kb){best=q;bs=s;kb=kk;zero=false;}else if(kk==kb&&s!=bs)zero=true;}
  pair<int,int> r; if(m.empty()){best=m;bs=1;}
  if(zero)r={-1,0};else{K kq=pack(best);auto f=ids.find(kq);int id;if(f==ids.end()){id=mons.size();ids[kq]=id;mons.push_back(best);}else id=f->second;r={id,bs};}
  cache[k0]=r;return r;}
static void normal(Mon&m,int c,map<int,int>&out){  // Wick reordering
  for(size_t i=0;i+1<m.size();i++)if(m[i].t==1&&m[i+1].t==0){
    if(m[i].s==m[i+1].s&&m[i].x==m[i+1].x&&m[i].y==m[i+1].y){Mon q(m.begin(),m.begin()+i);q.insert(q.end(),m.begin()+i+2,m.end());normal(q,c,out);}
    Mon q=m;swap(q[i],q[i+1]);normal(q,-c,out);return;}
  Mon q=m;int s=sortm(q);if(!s)return;auto r=canon(q);if(r.second)out[r.first]+=c*s*r.second;}
int main(int argc,char**argv){if(getenv("GS")){static int H[8][4];memcpy(H,G,sizeof G);NG=0;char*e=strdup(getenv("GS"));for(char*t=strtok(e,",");t;t=strtok(0,","))memcpy(G[NG++],H[atoi(t)],sizeof G[0]);}int nb;if(scanf("%d",&nb)!=1)return 1;FILE*f=fopen(argv[1],"wb");
  canon(Mon());
  for(int b=0;b<nb;b++){int ty;scanf("%d",&ty);int ng;scanf("%d",&ng);vector<pair<int,int>> chi(ng);for(auto&c:chi)scanf("%d %d",&c.first,&c.second);int n;scanf("%d",&n);vector<Poly> O(ty==1?2*n:n);
    for(auto&p:O){int nt;scanf("%d",&nt);p.resize(nt);for(auto&t:p){int k;scanf("%d %d",&t.c,&k);t.m.resize(k);for(auto&o:t.m){int a,s,x,y;scanf("%d %d %d %d",&a,&s,&x,&y);o={(int8_t)a,(int8_t)s,(int8_t)x,(int8_t)y};}}}
    vector<int> buf;
    for(int i=0;i<n;i++)for(int j=i;j<n;j++){map<int,int> out;
      auto acc=[&](Poly&L,Poly&R,int f){for(auto&c:chi)for(auto&ta:L)for(auto&tb:R){Mon m(ta.m.rbegin(),ta.m.rend());for(auto&o:m)o.t^=1;
        if(ty==2){Mon q;for(auto&o:tb.m)q.push_back(act(c.first,o));q.insert(q.end(),m.begin(),m.end());m=q;}else for(auto&o:tb.m)m.push_back(act(c.first,o));normal(m,f*c.second*ta.c*tb.c,out);}};
      if(ty==1){acc(O[i],O[n+j],1);acc(O[j],O[n+i],1);}else acc(O[i],O[j],1);
      for(auto&e:out)if(e.second){int r[5]={b,i,j,e.first,e.second};buf.insert(buf.end(),r,r+5);}}
    fwrite(buf.data(),4,buf.size(),f);fprintf(stderr,"block %d n %d nnz %zu monomials %zu\n",b,n,buf.size()/5,mons.size());}
  fclose(f);
  // state with rotations about the z axis only; components of spin >= 2 set to zero: omega(ad_{S+}^2 A)=0 for every A with S_z=-2 obtained from a listed monomial
  FILE*r=fopen(argv[2],"w"); unordered_map<K,int,HK> seen;
  auto low=[](const Op&o){return (o.t==0&&o.s==0)||(o.t==1&&o.s==1);};      // S_z of this factor can be lowered
  for(size_t i=0;i<mons.size();i++){Mon m=mons[i];
    if(!getenv("NOREL"))for(size_t p=0;p<m.size();p++)if(low(m[p]))for(size_t p2=p+1;p2<m.size();p2++)if(low(m[p2])){Mon A=m;A[p].s^=1;A[p2].s^=1;Mon As=A;if(!sortm(As))continue;shift(As);K k=pack(As);if(seen.count(k))continue;seen[k]=1;
      map<int,int> rel;for(size_t q=0;q<As.size();q++)for(size_t q2=q+1;q2<As.size();q2++){int sg=1;for(size_t w:{q,q2}){if(As[w].t==0&&As[w].s==1);else if(As[w].t==1&&As[w].s==0)sg=-sg;else sg=0;}if(!sg)continue;Mon B=As;B[q].s^=1;B[q2].s^=1;int s=sortm(B);if(!s)continue;auto c=canon(B);if(c.second)rel[c.first]+=sg*s*c.second;}
      for(auto it=rel.begin();it!=rel.end();)if(!it->second)it=rel.erase(it);else ++it;
      if(rel.size()){fprintf(r,"%zu",rel.size());for(auto&e:rel)fprintf(r," %d %d",e.first,e.second);fprintf(r,"\n");}}}
  fclose(r);
  FILE*h=fopen(argv[3],"w");for(auto&m:mons){fprintf(h,"%zu",m.size());for(auto&o:m)fprintf(h," %d %d %d %d",o.t,o.s,o.x,o.y);fprintf(h,"\n");}fclose(h);
  fprintf(stderr,"monomials after closure %zu\n",mons.size());}
