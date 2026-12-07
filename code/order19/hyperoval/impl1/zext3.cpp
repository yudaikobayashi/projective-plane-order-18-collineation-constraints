// zext3: zext2 + fast pair test from precomputed single-orbit partitions (same pruning, same completeness).
//  - options kept as compact records; per-item inverted bitsets over options
//  - depth 1 handled with bitsets and a sampled MRV count (the choice of branching item never affects correctness)
//  - depth >= 2: hcyc-style explicit lists
//  - passant CSP (LCSP) with array-based items; Orb (translates as K_{p+1} edge masks) built only for chosen options
// usage: zext2 search p wk WK outdir [onlyClass] [sampleStride]
//   writes outdir/res_<class>.txt (one line) and outdir/done_<class> ; skips classes whose done file exists.
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64;
int p, ne, NORB, NIT, W;
int eid[64][64]; vector<pair<int,int>> E; vector<vector<int>> orb;
int ke2[40][40]; int NE2; const int W2=4;
struct Orb { u64 F[32][W2]; int T[32]; int nT; };
u64 F0[W2];
int KCL, CSZ; long long lcspNodes=0;
static inline bool disj(const u64*a,const u64*b){ for(int w=0;w<W2;w++) if(a[w]&b[w]) return false; return true; }
void makeOrb(const vector<pair<int,int>>& M, Orb& o){
  for(int t=0;t<p;t++){ for(int w=0;w<W2;w++) o.F[t][w]=0;
    auto setb=[&](int a,int b){int e=ke2[a][b]; o.F[t][e>>6]|=1ULL<<(e&63);};
    setb(p,t); for(auto [a,b]:M) setb((a+t)%p,(b+t)%p); }
  o.nT=0; for(int t=0;t<p;t++){ if(disj(o.F[t],F0)) o.T[o.nT++]=t; }
}
struct LCSP {
  int nV, nI; int pr[400], ps[400]; const u64* msk[400];
  vector<vector<int>> itemOf; vector<vector<pair<int,int>>> cand; vector<int> sol;
  int idt[20][20][32];
  struct St { vector<signed char> col; vector<uint32_t> allowed; vector<unsigned char> cov; vector<vector<int>> cls; int ncls; int ncov; };
  bool build(const vector<const Orb*>& orbs){
    int R=orbs.size(); nV=0;
    for(int r=0;r<R;r++) for(int k=0;k<orbs[r]->nT;k++){ pr[nV]=r; ps[nV]=orbs[r]->T[k]; msk[nV]=orbs[r]->F[orbs[r]->T[k]]; nV++; }
    nI=0;
    for(int r1=0;r1<R;r1++) for(int r2=r1;r2<R;r2++) for(int d=0;d<p;d++){ idt[r1][r2][d]=-1;
      if(d==0) continue; if(r1==r2 && d>p/2) continue;
      if(!disj(orbs[r1]->F[0],orbs[r2]->F[d])) continue;
      idt[r1][r2][d]=nI++; }
    if((int)cand.size()<nI) cand.resize(nI); for(int i=0;i<nI;i++) cand[i].clear();
    if((int)itemOf.size()<nV) itemOf.resize(nV); for(int x=0;x<nV;x++) itemOf[x].assign(nV,-2);
    for(int x=0;x<nV;x++) for(int y=x+1;y<nV;y++){
      int it=-1;
      if(disj(msk[x],msk[y])){
        int r1=pr[x],r2=pr[y],d=((ps[y]-ps[x])%p+p)%p;
        if(r1==r2){ if(d>p/2) d=p-d; }
        else if(r1>r2){ swap(r1,r2); d=(p-d)%p; }
        it=idt[r1][r2][d]; if(it<0){ fprintf(stderr,"BUG item\n"); exit(1);} cand[it].push_back({x,y}); }
      itemOf[x][y]=itemOf[y][x]=it; }
    for(int i=0;i<nI;i++) if(cand[i].empty()) return false;
    return true;
  }
  bool assign(St& s,int x,int c){
    if(s.col[x]>=0) return s.col[x]==c;
    if(!(s.allowed[x]>>c&1)) return false;
    if((int)s.cls[c].size()>=CSZ) return false;
    { int its[40],ni=0; for(int z:s.cls[c]){ int it=itemOf[x][z]; if(it<0||s.cov[it]) return false;
        for(int q=0;q<ni;q++) if(its[q]==it) return false; its[ni++]=it; } }
    for(int z:s.cls[c]){ int it=itemOf[x][z]; s.cov[it]=1; s.ncov++;
      for(auto [u,v]:cand[it]){
        if(s.col[u]>=0 && s.col[v]<0) s.allowed[v]&=~(1u<<s.col[u]);
        else if(s.col[v]>=0 && s.col[u]<0) s.allowed[u]&=~(1u<<s.col[v]); } }
    s.col[x]=c; s.cls[c].push_back(x); if(c==s.ncls) s.ncls++;
    for(int y=0;y<nV;y++) if(s.col[y]<0 && (s.allowed[y]>>c&1)){ int it=itemOf[x][y]; if(it<0||s.cov[it]) s.allowed[y]&=~(1u<<c); }
    return true;
  }
  int dfs(St& s){
    ++lcspNodes;
    uint32_t newc = (s.ncls<KCL)? (1u<<s.ncls):0;
    int unas=0;
    for(int x=0;x<nV;x++) if(s.col[x]<0){ unas++; uint32_t a=s.allowed[x]&((1u<<s.ncls)-1); if(!a && !newc) return 0; }
    if(s.ncov==nI){ if(unas<=KCL-s.ncls){ sol=vector<int>(s.col.begin(),s.col.end()); return 1; } return 0; }
    int best=INT_MAX,bi=-1;
    for(int it=0;it<nI;it++){ if(s.cov[it]) continue; int live=0;
      for(auto [x,y]:cand[it]){ int cx=s.col[x],cy=s.col[y];
        if(cx>=0&&cy>=0) continue;
        if(cx>=0){ if(s.allowed[y]>>cx&1) live++; }
        else if(cy>=0){ if(s.allowed[x]>>cy&1) live++; }
        else { uint32_t a=s.allowed[x]&s.allowed[y]&((1u<<s.ncls)-1); live+=__builtin_popcount(a)+(newc?1:0); }
        if(live>=best) break; }
      if(live<best){best=live;bi=it; if(best==0) return 0;} }
    if(bi<0) return 0;
    for(auto [x,y]:cand[bi]){ int cx=s.col[x],cy=s.col[y];
      int cs[40],nc=0;
      if(cx>=0&&cy>=0) continue;
      if(cx>=0){ if(s.allowed[y]>>cx&1) cs[nc++]=cx; }
      else if(cy>=0){ if(s.allowed[x]>>cy&1) cs[nc++]=cy; }
      else { for(int c=0;c<s.ncls;c++) if((s.allowed[x]&s.allowed[y])>>c&1) cs[nc++]=c; if(newc) cs[nc++]=s.ncls; }
      for(int q=0;q<nc;q++){ int c=cs[q]; St t=s; if(!assign(t,x,c)||!assign(t,y,c)) continue;
        if(dfs(t)==1) return 1; }
    }
    return 0;
  }
  int solve(const vector<const Orb*>& orbs){
    if(!build(orbs)) return 0;
    St s; s.col.assign(nV,-1); s.allowed.assign(nV,(1u<<KCL)-1); s.cov.assign(nI,0); s.cls.assign(KCL,{}); s.ncls=0; s.ncov=0;
    return dfs(s);
  }
} L;
// ===================== zext3 part (appended after the LCSP of zext2) =====================
// Fast pair test via precomputed single-orbit partitions.
static inline uint32_t FULLP(){ return (p>=32)?0xffffffffu:((1u<<p)-1); }
static inline uint32_t rotm(uint32_t m,int k){ k=((k%p)+p)%p; if(!k) return m; return ((m<<k)|(m>>(p-k)))&FULLP(); }
static inline int pmClass(int d){ d=((d%p)+p)%p; return d>p/2? p-d: d; }
struct Opt { u64 m[12]; uint16_t it[48]; uint8_t nit; uint8_t ed[10]; uint8_t es[10], ec[10]; uint32_t T; uint32_t poff; uint16_t np; uint8_t big; };
vector<Opt> opts; vector<char> edgeBan, orbBan; vector<int> curE; vector<uint32_t> Pst;
int HALF; // (p-1)/2 edges per matching
uint8_t st_es[10], st_ec[10];
vector<pair<int,int>> optM(const Opt& o){ vector<pair<int,int>> M; for(int k=0;k<HALF;k++) M.push_back(E[o.ed[k]]); return M; }
void orient(int x,int y,uint8_t& s,uint8_t& c){ int d=((y-x)%p+p)%p; if(d<=p/2){ s=x; c=d; } else { s=y; c=p-d; } }
// bad translation set: {d : edges of X (at 0) meet edges of Y translated by d} = {a-b : same class}
static inline uint32_t badShift(const uint8_t* xs,const uint8_t* xc,const uint8_t* ys,const uint8_t* yc){
  uint32_t bad=1; // d=0 (inf-edges coincide)
  for(int i=0;i<HALF;i++) for(int j=0;j<HALF;j++) if(xc[i]==yc[j]) bad|=1u<<(((xs[i]-ys[j])%p+p)%p);
  return bad; }
// block-size shapes and achievable cross counts
map<vector<int>,int> shapeId; vector<vector<int>> shapes; vector<vector<array<u64,2>>> ach; vector<vector<char>> achDone;
int shapeOf(const uint32_t* blk,int nb){ vector<int> v; for(int b=0;b<nb;b++) v.push_back(__builtin_popcount(blk[b])); sort(v.rbegin(),v.rend());
  auto it=shapeId.find(v); if(it!=shapeId.end()) return it->second; int id=shapes.size(); shapeId[v]=id; shapes.push_back(v);
  for(auto& r:ach) r.resize(id+1); ach.resize(id+1,vector<array<u64,2>>(id+1)); for(auto& r:achDone) r.resize(id+1,0); achDone.resize(id+1,vector<char>(id+1,0)); return id; }
const array<u64,2>& achOf(int sa,int sb){
  if(!achDone[sa][sb]){ const vector<int>&A=shapes[sa],&B=shapes[sb]; int na=A.size(),nb=B.size();
    // dp over A parts: map (usedB mask, matched) -> e-bitset
    map<pair<uint32_t,int>,array<u64,2>> cur; cur[{0,0}]={1,0};
    for(int i=0;i<na;i++){ map<pair<uint32_t,int>,array<u64,2>> nx;
      for(auto& [k,v]:cur){ auto& t=nx[k]; t[0]|=v[0]; t[1]|=v[1];
        for(int j=0;j<nb;j++) if(!(k.first>>j&1)){ int sh=A[i]*B[j]; array<u64,2> w={0,0};
          for(int e=0;e<128;e++) if((v[e>>6]>>(e&63))&1){ int f=e+sh; if(f<128) w[f>>6]|=1ULL<<(f&63);} 
          auto& t2=nx[{k.first|1u<<j,k.second+1}]; t2[0]|=w[0]; t2[1]|=w[1]; } }
      cur.swap(nx); }
    array<u64,2> r={0,0}; for(auto& [k,v]:cur) if(na+nb-k.second<=KCL){ r[0]|=v[0]; r[1]|=v[1]; }
    ach[sa][sb]=r; achDone[sa][sb]=1; }
  return ach[sa][sb]; }
// enumerate partitions of T into <=KCL blocks; within-block differences = D-classes exactly once
static int ep_n, ep_pts[32], ep_nb, ep_cnt, ep_limit; static uint32_t ep_Dm, ep_lastAt[32], ep_blk[16]; static vector<uint32_t>* ep_out; static int pmTab[64];
static void epRec(int i,uint32_t used){
  if(ep_cnt>=ep_limit) return;
  if(i==ep_n){ if(used==ep_Dm){ ep_out->push_back(ep_nb); ep_out->push_back(0); for(int b=0;b<ep_nb;b++) ep_out->push_back(ep_blk[b]); ep_cnt++; } return; }
  int s=ep_pts[i];
  for(int b=0;b<=ep_nb;b++){
    uint32_t nu=used;
    if(b==ep_nb){ if(ep_nb>=KCL) break; }
    else { uint32_t m=ep_blk[b]; bool ok=true; while(m){ int t=__builtin_ctz(m); m&=m-1; int c=pmTab[s-t+p]; if(!(ep_Dm>>c&1)||(nu>>c&1)){ok=false;break;} nu|=1u<<c; } if(!ok) continue; }
    if((ep_lastAt[i]&~nu)) continue;
    if(b==ep_nb){ ep_blk[ep_nb++]=1u<<s; epRec(i+1,nu); ep_nb--; }
    else { ep_blk[b]|=1u<<s; epRec(i+1,nu); ep_blk[b]&=~(1u<<s); }
  }
}
int enumParts(uint32_t T, uint32_t Dm, vector<uint32_t>& out, int limit){
  for(int x=0;x<2*p;x++) pmTab[x]=pmClass(x-p);
  ep_n=0; for(int t=0;t<p;t++) if(T>>t&1) ep_pts[ep_n++]=t;
  int last[32]; for(int c=0;c<32;c++) last[c]=-1;
  for(int i=0;i<ep_n;i++) for(int j=i+1;j<ep_n;j++){ int c=pmClass(ep_pts[j]-ep_pts[i]); if(Dm>>c&1) last[c]=max(last[c],j); }
  for(int c=1;c<=p/2;c++) if((Dm>>c&1) && last[c]<0) return 0;
  for(int j=0;j<ep_n;j++) ep_lastAt[j]=0; for(int c=1;c<=p/2;c++) if(Dm>>c&1) ep_lastAt[last[c]]|=1u<<c;
  ep_nb=0; ep_cnt=0; ep_limit=limit; ep_Dm=Dm; ep_out=&out;
  epRec(0,0);
  return ep_cnt;
}
long long rej[4]={0,0,0,0}; long long ptCalls=0, ptCombos=0, zeroPruned=0, brSum2=0, nBr2=0; double tPT=0,tL2=0,tS2=0,tMRV=0; long long l2size=0;
#define NOW() chrono::steady_clock::now()
#define SECS(a,b) chrono::duration<double>((b)-(a)).count()
// exact cover of I by acc[X][Y] with matching constraint
int nbA_, nbB_; uint32_t accT[16][16];
const uint32_t *gba,*gbb; uint32_t gI; uint32_t accDone[16];
static inline uint32_t getAcc(int X,int Y){
  if(accDone[X]>>Y&1) return accT[X][Y];
  uint32_t acc=0; bool ok=true; uint32_t m=gba[X];
  while(m){ int s=__builtin_ctz(m); m&=m-1; uint32_t r=rotm(gbb[Y],-s); if((r&acc)||(r&~gI)){ok=false;break;} acc|=r; }
  accT[X][Y]=ok?acc:0; accDone[X]|=1u<<Y; return accT[X][Y]; }
bool coverRec(uint32_t rem, uint32_t usedA, uint32_t usedB, int matched){
  if(!rem) return nbA_+nbB_-matched<=KCL;
  int d=__builtin_ctz(rem);
  for(int X=0;X<nbA_;X++){ if(usedA>>X&1) continue;
    for(int Y=0;Y<nbB_;Y++){ if(usedB>>Y&1) continue; uint32_t a=getAcc(X,Y); if(!a) continue;
      if(!(a>>d&1) || (a&~rem)) continue;
      if(coverRec(rem&~a,usedA|1u<<X,usedB|1u<<Y,matched+1)) return true; } }
  return false;
}
// pair test: options A,B (both non-starter) compatible w.r.t. passant structure
static inline uint32_t rotk(uint32_t m,int k){ return k? (((m<<k)|(m>>(p-k)))&FULLP()) : m; } // 0<=k<p
int nc_; uint32_t cAcc[256]; uint8_t cX[256], cY[256];
bool cover2(uint32_t rem, uint32_t usedA, uint32_t usedB, int matched){
  if(!rem) return nbA_+nbB_-matched<=KCL;
  // choose the uncovered difference with fewest usable candidates
  int bestd=-1,bc=1000;
  for(uint32_t m=rem;m;m&=m-1){ int d=__builtin_ctz(m); int c=0;
    for(int q=0;q<nc_;q++){ uint32_t a=cAcc[q]; if((a>>d&1) && !(a&~rem) && !(usedA>>cX[q]&1) && !(usedB>>cY[q]&1)) c++; }
    if(c<bc){bc=c;bestd=d; if(!c) return false;} }
  int d=bestd;
  for(int q=0;q<nc_;q++){ uint32_t a=cAcc[q]; if(!(a>>d&1) || (a&~rem) || (usedA>>cX[q]&1) || (usedB>>cY[q]&1)) continue;
    if(cover2(rem&~a,usedA|1u<<cX[q],usedB|1u<<cY[q],matched+1)) return true; }
  return false;
}
bool pairTest(const Opt& A,const Opt& B){
  ptCalls++;
  uint32_t I=FULLP() & ~badShift(A.es,A.ec,B.es,B.ec); // d with F_A(0) and F_B(d) disjoint
  { uint32_t m=I; while(m){ int d=__builtin_ctz(m); m&=m-1; if(!(rotk(A.T,d)&B.T)){ rej[0]++; return false; } } }
  // per-partition relaxations: every cross item must be realisable by a block of this partition
  uint32_t negI=0; for(int d=1;d<p;d++) if(I>>d&1) negI|=1u<<(p-d);
  static const uint32_t* okB[4096]; int nokB=0;
  { const uint32_t* pb=&Pst[B.poff];
    for(int ib=0;ib<B.np;ib++){ int nbb=pb[0]; const uint32_t* bb=pb+2; 
      uint32_t got=0;
      for(int Y=0;Y<nbb;Y++){ uint32_t G=FULLP(); for(uint32_t m=bb[Y];m;m&=m-1){ int u=__builtin_ctz(m); G&=rotk(negI,u); }
        uint32_t S=A.T&G; if(!S) continue; uint32_t negS=0; for(uint32_t m=S;m;m&=m-1){ int s=__builtin_ctz(m); negS|=1u<<(s?p-s:0); }
        for(uint32_t m=bb[Y];m;m&=m-1){ int u=__builtin_ctz(m); got|=rotk(negS,u); } }
      if((got&I)==I) okB[nokB++]=pb;
      pb+=nbb+2; } }
  if(!nokB){ rej[1]++; return false; }
  bool anyA=false;
  const uint32_t* pa=&Pst[A.poff];
  for(int ia=0;ia<A.np;ia++){ int na=pa[0]; const uint32_t* ba=pa+2; pa+=na+2;
    { uint32_t got=0;
      for(int X=0;X<na;X++){ uint32_t G=FULLP(); for(uint32_t m=ba[X];m;m&=m-1){ int s=__builtin_ctz(m); G&=rotk(I,s); }
        uint32_t U=B.T&G; if(!U) continue;
        for(uint32_t m=ba[X];m;m&=m-1){ int s=__builtin_ctz(m); got|=rotk(U,s?p-s:0); } }
      if((got&I)!=I) continue; anyA=true; }
    for(int ib=0;ib<nokB;ib++){ const uint32_t* pb=okB[ib]; int nbb=pb[0]; const uint32_t* bb=pb+2;
      ptCombos++;
      nc_=0; uint32_t uni=0;
      for(int X=0;X<na;X++){ uint32_t bx=ba[X];
        for(int Y=0;Y<nbb;Y++){ uint32_t acc=0; bool ok=true; uint32_t m=bx;
          while(m){ int s=__builtin_ctz(m); m&=m-1; uint32_t r=rotk(bb[Y],s?p-s:0); if((r&acc)||(r&~I)){ok=false;break;} acc|=r; }
          if(ok){ cAcc[nc_]=acc; cX[nc_]=X; cY[nc_]=Y; nc_++; uni|=acc; } } }
      if((uni&I)!=I) continue;
      nbA_=na; nbB_=nbb;
      if(cover2(I,0,0,0)) return true;
    }
  }
  if(!anyA) rej[2]++; else rej[3]++;
  return false;
}
void gen(unsigned mask){
  if(!mask){ Opt o; memset(&o,0,sizeof o); int k=0;
    for(int e:curE){ o.it[k++]=e; }
    for(size_t i=0;i<curE.size();i++)for(size_t j=i+1;j<curE.size();j++) o.it[k++]=ne+orb[curE[i]][curE[j]];
    o.nit=k; for(int q=0;q<k;q++) o.m[o.it[q]>>6]|=1ULL<<(o.it[q]&63);
    for(size_t i=0;i<curE.size();i++){ o.ed[i]=curE[i]; orient(E[curE[i]].first,E[curE[i]].second,o.es[i],o.ec[i]); }
    opts.push_back(o); return; }
  int a=__builtin_ctz(mask);
  for(int b=a+1;b<p;b++) if(mask>>b&1){ int e=eid[a][b]; if(edgeBan[e]) continue;
    bool ok=true; vector<int> added;
    for(int f:curE){int o=orb[e][f]; if(orbBan[o]){ok=false;break;} orbBan[o]=1; added.push_back(o);}
    if(ok){curE.push_back(e); gen(mask&~(1u<<a)&~(1u<<b)); curE.pop_back();}
    for(int o:added) orbBan[o]=0; }
}
vector<char> itemBan; int need; int NW; vector<vector<u64>> inv;
vector<int> chosen; vector<Orb> chOrb;
long long nodes, checks, passed, nsols, lcspCalls=0; vector<long long> depthNodes; vector<int> firstSol;
vector<vector<int>> lists; vector<int> cnt; int SAMPLE=64; int TOPKG=24; int SAMPLE2=16; int TOPK2=24; int PAIRLIM=4096; int CMP=0; long long cmpBad=0;
void setChosen(int d,int o){ if((int)chosen.size()<=d){ chosen.resize(d+1); chOrb.resize(d+1);} chosen[d]=o; makeOrb(optM(opts[o]),chOrb[d]); }
bool lcspCheck(int d){ vector<const Orb*> v; for(int i=0;i<=d;i++) v.push_back(&chOrb[i]); lcspCalls++; return L.solve(v)==1; }
bool passCheck(int d){ // chosen[0..d]
  checks++;
  const Opt& C=opts[chosen[d]];
  bool anyBig=C.big;
  for(int i=0;i<d;i++){ const Opt& A=opts[chosen[i]]; if(A.big||C.big){ anyBig=true; continue; } if(!pairTest(A,C)) return false; }
  bool r;
  if(d==1 && !anyBig){ r=true; if(CMP){ bool r2=lcspCheck(1); if(r2!=r){ cmpBad++; } } }
  else r=lcspCheck(d);
  if(r) passed++; return r;
}
void searchList(int d, vector<u64>& cov){
  nodes++; depthNodes[d]++;
  if(d==need){ nsols++; if(firstSol.empty()) firstSol.assign(chosen.begin(),chosen.begin()+d); return; }
  vector<int>& Ls=lists[d];
  { // quick test: some uncovered, unbanned item covered by no remaining option -> dead end
    u64 uni[12]={0}; for(int o:Ls){ const u64* m=opts[o].m; for(int w=0;w<W;w++) uni[w]|=m[w]; }
    for(int w=0;w<W;w++){ u64 need_=~(cov[w]|uni[w]); u64 lim=(w==W-1 && (NIT&63))? ((1ULL<<(NIT&63))-1) : ~0ULL; need_&=lim;
      while(need_){ int x=w*64+__builtin_ctzll(need_); need_&=need_-1; if(!itemBan[x]) { zeroPruned++; return; } } } }
  fill(cnt.begin(),cnt.end(),0);
  for(int o:Ls) for(int q=0;q<opts[o].nit;q++) cnt[opts[o].it[q]]++;
  int best=INT_MAX,bi=-1;
  for(int x=0;x<NIT;x++){ if(itemBan[x]) continue; if(cov[x>>6]>>(x&63)&1) continue; if(cnt[x]<best){best=cnt[x];bi=x;} }
  if(bi<0||best==0) return;
  vector<int> br; for(int o:Ls) if(opts[o].m[bi>>6]>>(bi&63)&1) br.push_back(o);
  if(d==2){ brSum2+=br.size(); nBr2++; }
  for(int o:br){
    setChosen(d,o);
    if(!passCheck(d)) continue;
    vector<int>& C=lists[d+1]; C.clear();
    for(int q:Ls){ bool ok=true; for(int w=0;w<W;w++) if(opts[q].m[w]&opts[o].m[w]){ok=false;break;} if(ok) C.push_back(q); }
    for(int w=0;w<W;w++) cov[w]|=opts[o].m[w];
    searchList(d+1,cov);
    for(int w=0;w<W;w++) cov[w]&=~opts[o].m[w];
  }
}
// sampled MRV on a bitset of live options (exact counts for the TOPK smallest sampled)
vector<u64> invS[2]; int NSs[2], SMP[2];
void buildInvS(){ SMP[0]=SAMPLE; SMP[1]=SAMPLE2;
  for(int k=0;k<2;k++){ int NS=(NW+SMP[k]-1)/SMP[k]; NSs[k]=NS; invS[k].assign((size_t)NIT*NS,0); for(int x=0;x<NIT;x++) for(int j=0;j<NS;j++) invS[k][(size_t)x*NS+j]=inv[x][j*SMP[k]]; } }
int mrvBits(const vector<u64>& lv, const vector<u64>& cov, int& bbOut, int lvl=0){
  int NS=NSs[lvl], SM=SMP[lvl]; const vector<u64>& IS=invS[lvl];
  static vector<pair<int,int>> sc; sc.clear(); static vector<u64> lvS; lvS.resize(NS); for(int j=0;j<NS;j++) lvS[j]=lv[j*SM];
  for(int x=0;x<NIT;x++){ if(itemBan[x]) continue; if(cov[x>>6]>>(x&63)&1) continue;
    const u64* iv=&IS[(size_t)x*NS]; int c=0; for(int j=0;j<NS;j++) c+=__builtin_popcountll(iv[j]&lvS[j]);
    sc.push_back({c,x}); }
  int bb=INT_MAX,y=-1; int TOPK=min((int)sc.size(),lvl?TOPK2:TOPKG); partial_sort(sc.begin(),sc.begin()+TOPK,sc.end());
  for(int q=0;q<TOPK;q++){ int x=sc[q].second; const vector<u64>& iv=inv[x]; int c=0;
    for(int w=0;w<NW;w++) c+=__builtin_popcountll(iv[w]&lv[w]);
    if(c<bb){bb=c;y=x; if(!c) break;} }
  bbOut=bb; return y; }
void depth2(const vector<u64>& lv, vector<u64>& cov){
  nodes++; depthNodes[2]++;
  int bb; int y=mrvBits(lv,cov,bb,1);
  if(y<0||bb==0) return;
  const vector<u64>& iv=inv[y];
  for(int w=0;w<NW;w++){ u64 b=iv[w]&lv[w]; while(b){ int C=w*64+__builtin_ctzll(b); b&=b-1;
    brSum2++;
    setChosen(2,C);
    if(!passCheck(2)) continue;
    vector<int>& L3=lists[3]; L3.clear();
    { static vector<u64> lv3; lv3=lv; for(int q=0;q<opts[C].nit;q++){ const vector<u64>& iv3=inv[opts[C].it[q]]; for(int w3=0;w3<NW;w3++) lv3[w3]&=~iv3[w3]; }
      for(int w3=0;w3<NW;w3++){ u64 b3=lv3[w3]; while(b3){ L3.push_back(w3*64+__builtin_ctzll(b3)); b3&=b3-1; } } }
    for(int ww=0;ww<W;ww++) cov[ww]|=opts[C].m[ww];
    searchList(3,cov);
    for(int ww=0;ww<W;ww++) cov[ww]&=~opts[C].m[ww];
  } }
  nBr2++;
}
int main(int argc,char**argv){
  string cmd=argv[1]; p=atoi(argv[2]);
  KCL=(p-1)/2-1; CSZ=p-1; HALF=(p-1)/2;
  NE2=0; for(int a=0;a<=p;a++)for(int b=a+1;b<=p;b++){ke2[a][b]=ke2[b][a]=NE2++;}
  int wk=atoi(argv[3]),WK=atoi(argv[4]); string outdir=argv[5];
  int onlyClass=argc>6?atoi(argv[6]):-1; if(argc>7) SAMPLE=atoi(argv[7]);
  if(getenv("ZCMP")) CMP=1;
  if(getenv("ZS1")) SAMPLE=atoi(getenv("ZS1")); if(getenv("ZK1")) TOPKG=atoi(getenv("ZK1")); if(getenv("ZS2")) SAMPLE2=atoi(getenv("ZS2")); if(getenv("ZK2")) TOPK2=atoi(getenv("ZK2"));
  for(int a=1;a<p;a++)for(int b=a+1;b<p;b++){eid[a][b]=eid[b][a]=E.size();E.push_back({a,b});}
  ne=E.size(); orb.assign(ne,vector<int>(ne,-1)); map<array<int,4>,int> ids;
  for(int e=0;e<ne;e++)for(int f=0;f<ne;f++){ auto [a,b]=E[e]; auto [c,d]=E[f];
    if(e==f||a==c||a==d||b==c||b==d) continue; array<int,4> best; bool have=false;
    for(int t=0;t<p;t++){ int x1=(a+t)%p,y1=(b+t)%p,x2=(c+t)%p,y2=(d+t)%p;
      pair<int,int> v1={min(x1,y1),max(x1,y1)},v2={min(x2,y2),max(x2,y2)}; if(v2<v1) swap(v1,v2);
      array<int,4> v={v1.first,v1.second,v2.first,v2.second}; if(!have||v<best){best=v;have=true;} }
    auto it=ids.find(best); int id; if(it==ids.end()){id=ids.size();ids[best]=id;} else id=it->second; orb[e][f]=id; }
  NORB=ids.size(); NIT=ne+NORB; W=(NIT+63)/64; cnt.assign(NIT,0);
  if(W>12){ fprintf(stderr,"W too big\n"); return 1; }
  vector<vector<int>> starters;
  { function<void(unsigned,unsigned,vector<int>&)> rec=[&](unsigned mask,unsigned used,vector<int>& cur){
      if(!mask){starters.push_back(cur);return;} int a=__builtin_ctz(mask);
      for(int b=a+1;b<p;b++) if(mask>>b&1){int dd=min((b-a+p)%p,(a-b+p)%p); if(used>>dd&1) continue;
        cur.push_back(eid[a][b]); rec(mask&~(1u<<a)&~(1u<<b),used|(1u<<dd),cur); cur.pop_back();}};
    unsigned mask=0; for(int v=1;v<p;v++)mask|=1u<<v; vector<int> cur; rec(mask,0,cur); }
  set<vector<int>> cls;
  for(auto& st:starters){ vector<int> best;
    for(int m=1;m<p;m++){ if(std::gcd(m,p)!=1) continue; vector<int> v; for(int e:st){int a=E[e].first*m%p,b=E[e].second*m%p; v.push_back(eid[a][b]);} sort(v.begin(),v.end()); if(best.empty()||v<best)best=v;}
    cls.insert(best);}
  vector<vector<int>> reps(cls.begin(),cls.end());
  fprintf(stderr,"p %d starters %zu classes %zu KCL %d\n",p,starters.size(),reps.size(),KCL);
  need=p-3; lists.assign(need+2,{});
  int maxA=getenv("ZMAXA")?atoi(getenv("ZMAXA")):INT_MAX;
  for(size_t k=0;k<reps.size();k++){
    if(onlyClass>=0 && (int)k!=onlyClass) continue;
    if(onlyClass<0 && (int)k%WK!=wk) continue;
    string donef=outdir+"/done_"+to_string(k); { ifstream t(donef); if(t.good()) continue; }
    auto t0=chrono::steady_clock::now();
    edgeBan.assign(ne,0); orbBan.assign(NORB,0); auto& st=reps[k];
    for(int e:st) edgeBan[e]=1; for(int a:st)for(int b:st) if(a!=b) orbBan[orb[a][b]]=1;
    itemBan.assign(NIT,0); for(int e=0;e<ne;e++) if(edgeBan[e]) itemBan[e]=1; for(int o=0;o<NORB;o++) if(orbBan[o]) itemBan[ne+o]=1;
    opts.clear(); unsigned mask=0; for(int v=1;v<p;v++)mask|=1u<<v; gen(mask);
    for(int i=0;i<HALF;i++) orient(E[st[i]].first,E[st[i]].second,st_es[i],st_ec[i]);
    { vector<pair<int,int>> M0; for(int e:st) M0.push_back(E[e]); Orb o0; for(int w=0;w<W2;w++)F0[w]=0; makeOrb(M0,o0); for(int w=0;w<W2;w++)F0[w]=o0.F[0][w]; }
    size_t nopt0=opts.size(); double tgen=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    long long nbig=0;
    { vector<Opt> keep; keep.reserve(opts.size()); Pst.clear(); vector<uint32_t> tmp;
      for(size_t o=0;o<opts.size();o++){ Opt& A=opts[o];
        // T: shifts t with F_A(t) disjoint from F0: bad t = {s - a}
        uint32_t badT=badShift(st_es,st_ec,A.es,A.ec); A.T=FULLP()&~badT;
        uint32_t badD=badShift(A.es,A.ec,A.es,A.ec); uint32_t Dm=0; for(int d=1;d<=p/2;d++) if(!(badD>>d&1)) Dm|=1u<<d;
        tmp.clear(); int np=enumParts(A.T,Dm,tmp,PAIRLIM);
        if(np==0) continue;
        if(np>=PAIRLIM){ A.big=1; A.np=0; A.poff=0; nbig++; }
        else { A.big=0; A.np=np; A.poff=Pst.size(); Pst.insert(Pst.end(),tmp.begin(),tmp.end()); }
        keep.push_back(A); }
      opts.swap(keep); }
    int N=opts.size(); NW=(N+63)/64; double tpart=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    if(getenv("ZTCHK")){ // check T and single-partition filter against makeOrb/LCSP on a sample
      int bad=0; Orb ob; for(int o=0;o<N;o+=max(1,N/3000)){ makeOrb(optM(opts[o]),ob); uint32_t T=0; for(int q=0;q<ob.nT;q++) T|=1u<<ob.T[q]; if(T!=opts[o].T) bad++; }
      fprintf(stderr,"T mismatches %d\n",bad); }
    inv.assign(NIT,vector<u64>(NW,0));
    for(int o=0;o<N;o++) for(int q=0;q<opts[o].nit;q++) inv[opts[o].it[q]][o>>6]|=1ULL<<(o&63);
    buildInvS();
    double tset=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    nodes=0; checks=0; passed=0; nsols=0; lcspCalls=0; ptCalls=0; ptCombos=0; cmpBad=0; depthNodes.assign(need+2,0); firstSol.clear(); chosen.clear(); chOrb.clear();
    vector<u64> cov(W,0);
    nodes++; depthNodes[0]++;
    fill(cnt.begin(),cnt.end(),0);
    for(int o=0;o<N;o++) for(int q=0;q<opts[o].nit;q++) cnt[opts[o].it[q]]++;
    int best=INT_MAX,y0=-1;
    for(int x=0;x<NIT;x++){ if(itemBan[x]) continue; if(cnt[x]<best){best=cnt[x];y0=x;} }
    vector<int> br0; if(y0>=0 && best>0) for(int o=0;o<N;o++) if(opts[o].m[y0>>6]>>(y0&63)&1) br0.push_back(o);
    vector<u64> live(NW); int ia=0;
    if(getenv("ZPROG")) fprintf(stderr,"class %zu gen %.1fs parts-done %.1fs setup %.1fs opts %d/%zu big %lld Pst %zu branch0 %zu\n",k,tgen,tpart,tset,N,nopt0,nbig,Pst.size(),br0.size());
    for(int A:br0){
      if(ia>=maxA) break;
      if(getenv("ZPROG") && ia%2000==0) fprintf(stderr,"  A %d/%zu t=%.1f nodes %lld checks %lld passed %lld pt %lld combos %lld lcsp %lld cmpBad %lld\n",ia,br0.size(),chrono::duration<double>(chrono::steady_clock::now()-t0).count(),nodes,checks,passed,ptCalls,ptCombos,lcspCalls,cmpBad);
      ia++;
      nodes++; depthNodes[1]++;
      setChosen(0,A);
      if(need==1){ nsols++; continue; }
      for(int w=0;w<W;w++) cov[w]|=opts[A].m[w];
      for(int w=0;w<NW;w++) live[w]=~0ULL; if(N&63) live[NW-1]=(1ULL<<(N&63))-1;
      for(int q=0;q<opts[A].nit;q++){ const vector<u64>& iv=inv[opts[A].it[q]]; for(int w=0;w<NW;w++) live[w]&=~iv[w]; }
      auto tm0=NOW(); int bb; int y1=mrvBits(live,cov,bb);
      tMRV+=SECS(tm0,NOW());
      if(y1>=0 && bb>0){
        const vector<u64>& iv=inv[y1];
        for(int w=0;w<NW;w++){ u64 b=iv[w]&live[w]; while(b){ int B=w*64+__builtin_ctzll(b); b&=b-1;
          chosen.resize(2); chOrb.resize(2); chosen[1]=B;
          // cheap path: pair test before building the Orb
          checks++;
          bool ok;
          auto tq0=NOW();
          if(!opts[A].big && !opts[B].big){ ok=pairTest(opts[A],opts[B]); if(CMP){ makeOrb(optM(opts[B]),chOrb[1]); if(lcspCheck(1)!=ok) cmpBad++; } }
          else { makeOrb(optM(opts[B]),chOrb[1]); ok=lcspCheck(1); }
          tPT+=SECS(tq0,NOW());
          if(!ok) continue;
          passed++; auto tq1=NOW();
          makeOrb(optM(opts[B]),chOrb[1]);
          auto tq2=NOW();
          for(int ww=0;ww<W;ww++) cov[ww]|=opts[B].m[ww];
          if(need==2){ nodes++; depthNodes[2]++; nsols++; if(firstSol.empty()) firstSol={A,B}; }
          else { static vector<u64> live2; live2=live; for(int q=0;q<opts[B].nit;q++){ const vector<u64>& iv2=inv[opts[B].it[q]]; for(int w2=0;w2<NW;w2++) live2[w2]&=~iv2[w2]; }
            depth2(live2,cov); }
          tS2+=SECS(tq2,NOW());
          for(int ww=0;ww<W;ww++) cov[ww]&=~opts[B].m[ww];
        } }
      }
      for(int w=0;w<W;w++) cov[w]&=~opts[A].m[w];
    }
    double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    if(getenv("ZPROG")) fprintf(stderr,"PT calls %lld rejects: cand %lld partB %lld partA %lld cover %lld\n",ptCalls,rej[0],rej[1],rej[2],rej[3]);
    if(getenv("ZPROG")) fprintf(stderr,"timers: pairTest(d1) %.1f list2 %.1f (avg size %.0f) search>=2 %.1f mrv1 %.1f zeroPruned %lld br2 %lld/%lld\n",tPT,tL2,passed?(double)l2size/max(1LL,passed):0.0,tS2,tMRV,zeroPruned,brSum2,nBr2);
    string resf=outdir+"/res_"+to_string(k)+".txt";
    FILE*f=fopen(resf.c_str(),"w");
    fprintf(f,"%zu opts %d/%zu big %lld nodes %lld checks %lld passed %lld lcsp %lld sols %lld setup %.1f time %.1f%s depth",k,N,nopt0,nbig,nodes,checks,passed,lcspCalls,nsols,tset,sec,(ia<(int)br0.size())?" PARTIAL":"");
    for(int d=0;d<=need;d++) fprintf(f," %lld",depthNodes[d]);
    if(CMP) fprintf(f," cmpBad %lld",cmpBad);
    if(!firstSol.empty()){ fprintf(f," | SOL start"); for(int e:st)fprintf(f," %d-%d",E[e].first,E[e].second); fprintf(f," sol");
      for(int o:firstSol){fprintf(f," |"); for(auto [a,b]:optM(opts[o])) fprintf(f," %d-%d",a,b);} }
    fprintf(f,"\n"); fclose(f);
    if(ia>=(int)br0.size()){ FILE*g=fopen(donef.c_str(),"w"); fprintf(g,"done\n"); fclose(g); }
    fprintf(stderr,"%zu opts %d/%zu nodes %lld checks %lld passed %lld lcsp %lld sols %lld setup %.1fs total %.1fs\n",k,N,nopt0,nodes,checks,passed,lcspCalls,nsols,tset,sec);
  }
}
