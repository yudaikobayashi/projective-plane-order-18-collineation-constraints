// ---------------- Method B: candidate matchings + exact-cover branching (edges and pair-orbits as items) ----------------
struct Cand { uint64_t E[3]; uint64_t O[10]; uint32_t T; int16_t el[16]; int16_t ol[64]; int8_t mt[32]; };
static vector<Cand> cands; static vector<uint32_t> blkList; static vector<int> blkRange, pidxRange; static vector<uint8_t> pidx; static bool slowPair=false; static long long pairUni=0;
static vector<uint64_t> BITS; static bool useG3=false;
#include "single.inc"
static vector<uint32_t> partData; static vector<pair<int,int>> partRange; // per cand: [begin,end) in partData; each partition = nb, blocks...
static double candSec=0; static long long gramFail2=0;
static long long pairChecks=0, pairPass=0, pairPre=0; static bool useFC=false;
static long long candRaw=0, candGram=0, candCsp=0, nodesB=0;
static void enumCandsRec(){
    int v=-1; for(int x=1;x<p;x++) if(mateM[1][x]<0){v=x;break;}
    if(v<0){
        candRaw++;
        Cand c; memset(&c,0,sizeof c);
        int ne=0,no=0;
        for(int e:cur[1]){ c.E[e>>6]|=1ULL<<(e&63); c.el[ne++]=e; }
        for(size_t a=0;a<cur[1].size();a++)for(size_t b=a+1;b<cur[1].size();b++){ int o=ORB(cur[1][a],cur[1][b]); c.O[o>>6]|=1ULL<<(o&63); c.ol[no++]=o; }
        for(int x=0;x<p;x++) c.mt[x]=mateM[1][x];
        c.T=0; for(int t=1;t<p;t++) if(inV(1,t)) c.T|=1u<<t;
        // single-orbit filters: Gram (rows 0,1) and CSP on orbit 1 alone
        if(useGram){ vector<vector<int>> Dm(2,vector<int>(p,0));
            for(int d=0;d<p;d++) Dm[0][d]=inV(1,md(-d));
            for(int d=0;d<p;d++) Dm[1][d]= d==0? HALF : (int)disjD(1,1,d);
            if(!gramAdd(1,Dm)) return; }
        candGram++;
        static bool noSingle=getenv("NOSINGLE")!=nullptr; if(noSingle) return;
        int pb=partData.size();
        static bool slowSingle=getenv("SLOWSINGLE")!=nullptr; if(slowSingle){
            fillD(1); CSP2 cs; if(!cs.build(1)) return; cs.enumerate=true; cs.solCap=1<<30; if(!cs.dfs()) return;
            for(auto&lb:cs.solLabels){ uint32_t bl[32]={0}; int nb=0; for(int q=0;q<cs.N;q++){ bl[lb[q]]|=1u<<cs.pts[q][1]; nb=max(nb,lb[q]+1);} partData.push_back(nb); for(int b=0;b<nb;b++) partData.push_back(bl[b]); }
        } else {
            if(!singleParts(c.T,c.mt,partData)) return;
        }
        partRange.push_back({pb,(int)partData.size()});
        candCsp++;
        cands.push_back(c);
        return;
    }
    for(int w=v+1;w<p;w++){ if(mateM[1][w]>=0)continue; int e=eid[v][w]; if(!validEdge(1,e))continue; addEdge(1,e); enumCandsRec(); remEdge(1,e); }
}
static bool chkD=getenv("CHKD")!=nullptr;
static vector<uint64_t> EBITS, OBITS; static vector<int> shE; // shE[e*32+d] = id of e+d // split: edges (3 words) and orbits (10 words)
static inline bool compatI(int ci,const uint64_t*E,const uint64_t*O){
    const uint64_t* e=&EBITS[(size_t)ci*3];
    if((e[0]&E[0])|(e[1]&E[1])|(e[2]&E[2])) return false;
    const uint64_t* b=&OBITS[(size_t)ci*10];
    for(int q=0;q<10;q++) if(b[q]&O[q]) return false;
    return true;
}
static inline bool compat(const Cand&a,const uint64_t*E,const uint64_t*O){
    for(int q=0;q<3;q++) if(a.E[q]&E[q]) return false;
    for(int q=0;q<10;q++) if(a.O[q]&O[q]) return false;
    return true;
}
static inline bool disjMates(const int8_t*A,const int8_t*B,int d){ // M_A cap (M_B + d) empty, d!=0
    if(d==0) return false;
    for(int x=1;x<p;x++){ int y=x-d; if(y<0)y+=p; if(y==0) continue; int z=B[y]+d; if(z>=p)z-=p; if(z!=0 && A[x]==z) return false; }
    return true;
}
#include "gram3.inc"
static uint32_t covMask[32][32]; static char okBB[32][32];
static int nb1g, nb2g; static uint32_t full12;
static bool pcRec(uint32_t covered, uint32_t used1, uint32_t used2, int matched){
    if(covered==full12) return nb1g+nb2g-matched<=K;
    if(nb1g+nb2g-matched-1 < 0) return false;
    int d=__builtin_ctz(~covered & full12);
    for(int a=0;a<nb1g;a++){ if(used1>>a&1) continue;
        for(int b=0;b<nb2g;b++){ if(used2>>b&1) continue; if(!okBB[a][b]) continue;
            uint32_t cm=covMask[a][b]; if(!(cm>>d&1)) continue; if(cm&covered) continue;
            if(pcRec(covered|cm, used1|1u<<a, used2|1u<<b, matched+1)) return true; } }
    return false;
}
static bool pairCheck(int c1,int c2){
    pairChecks++;
    const int8_t*A=cands[c1].mt; const int8_t*B=cands[c2].mt;
    char D[64]; full12=0;
    uint32_t T1=cands[c1].T, T2=cands[c2].T, PM=(1u<<p)-1;
    const uint64_t* EA=cands[c1].E; const int16_t* elB=cands[c2].el;
    D[0]=0;
    for(int d=1;d<p;d++){ bool dj=true; for(int q=0;q<HALF;q++){ int f=shE[elB[q]*32+d]; if(EA[f>>6]>>(f&63)&1){dj=false;break;} }
        D[d]=dj; if(D[d]!=0 && chkD && !disjMates(A,B,d)){fprintf(stderr,"D mismatch|");exit(5);} }
    for(int d=0;d<p;d++){ if(D[d]){ full12|=1u<<d;
        uint32_t sh=((T1<<d)|(T1>>(p-d)))&PM; if(!(sh&T2)){ pairPre++; return false; } } }
    bool g3= useG3? gram3(c1,c2,D) : true; if(!g3) g3rej++;
    if(!g3 && !getenv("G3TEST")) return false;
    if(!slowPair){
        // distinct blocks of c1, c2: ok/cov table once, then partition combinations
        int b1s=blkRange[c1], n1=blkRange[c1+1]-b1s, b2s=blkRange[c2], n2=blkRange[c2+1]-b2s;
        static uint32_t tcov[64][64]; static char tok[64][64];
        uint32_t uni=0;
        for(int a=0;a<n1;a++){ uint32_t xa0=blkList[b1s+a];
            for(int b=0;b<n2;b++){ uint32_t xb=blkList[b2s+b];
                uint32_t cm=0; bool ok=true;
                for(uint32_t xa=xa0; xa; xa&=xa-1){ int s=__builtin_ctz(xa);
                    uint32_t r=((xb>>s)|(xb<<(p-s)))&PM;
                    if((r&~full12) || (r&cm)){ ok=false; break; } cm|=r; }
                tok[a][b]=ok; tcov[a][b]=cm; if(ok) uni|=cm; } }
        if((uni&full12)!=full12){ pairUni++; return false; }
        for(int i1=pidxRange[c1];i1<pidxRange[c1+1];i1+=1+pidx[i1]){
            int nb1=pidx[i1]; const uint8_t* q1=&pidx[i1+1];
            for(int i2=pidxRange[c2];i2<pidxRange[c2+1];i2+=1+pidx[i2]){
                int nb2=pidx[i2]; const uint8_t* q2=&pidx[i2+1];
                uint32_t u2=0;
                for(int a=0;a<nb1;a++)for(int b=0;b<nb2;b++){ okBB[a][b]=tok[q1[a]][q2[b]]; covMask[a][b]=tcov[q1[a]][q2[b]]; if(okBB[a][b]) u2|=covMask[a][b]; }
                if((u2&full12)!=full12) continue;
                nb1g=nb1; nb2g=nb2;
                if(pcRec(0,0,0,0)){ pairPass++; if(!g3) g3wrong++; return true; }
            }
        }
        return false;
    }
    for(int i1=partRange[c1].first;i1<partRange[c1].second;i1+=1+partData[i1]){
        int nb1=partData[i1]; const uint32_t* bl1=&partData[i1+1];
        for(int i2=partRange[c2].first;i2<partRange[c2].second;i2+=1+partData[i2]){
            int nb2=partData[i2]; const uint32_t* bl2=&partData[i2+1];
            if(nb1+nb2 - min(nb1,nb2) > K) continue;
            for(int a=0;a<nb1;a++)for(int b=0;b<nb2;b++){
                uint32_t cm=0; bool ok=true; uint32_t xb=bl2[b];
                for(uint32_t xa=bl1[a]; xa; xa&=xa-1){ int s=__builtin_ctz(xa);
                    uint32_t r=((xb>>s)|(xb<<(p-s)))&PM;          // bits u-s mod p
                    if((r&~full12) || (r&cm)){ ok=false; break; } cm|=r; }
                okBB[a][b]=ok; covMask[a][b]=cm;
            }
            nb1g=nb1; nb2g=nb2;
            if(pcRec(0,0,0,0)){ pairPass++; if(!g3) g3wrong++; return true; }
        }
    }
    return false;
}
static int chosen[32];
static vector<vector<int>> idxE, idxO; static double tPair=0,tDeep=0,tSamp=0;
static bool useLazy=false; static int SAMP=16;
static void searchB(int m,const vector<int>& comp,const uint64_t*E,const uint64_t*O);
// depth 2 without filtering the whole list: branch on the uncovered edge with the fewest candidates (static index)
static void lazy2(int c1,const vector<int>& all,const uint64_t*E,const uint64_t*O){
    nodesB++;
    static long long l2=0; if(getenv("PROG") && (++l2%500)==0) fprintf(stderr,"lazy2 %lld pairs %lld/%lld pre %lld nodesB %lld csp %lld tPair %.1f tDeep %.1f|",l2,pairPass,pairChecks,pairPre,nodesB,cspCalls,tPair,tDeep);
    // approximate MRV: item counts over a fixed sample (every SAMP-th candidate) of the compatible candidates
    static vector<int> cntE, cntO; cntE.assign(NE,0); cntO.assign(NORB,0);
    int no=HALF*(HALF-1)/2;
    for(size_t ci=0; ci<cands.size(); ci+=SAMP){ const Cand&c=cands[ci]; if(!compat(c,E,O)) continue;
        for(int q=0;q<HALF;q++) cntE[c.el[q]]++; for(int q=0;q<no;q++) cntO[c.ol[q]]++; }
    int best=INT_MAX, bt=-1, bi=-1;
    for(int e=0;e<NE;e++){ if(ea[e]==0) continue; if(E[e>>6]>>(e&63)&1) continue; if(cntE[e]<best){best=cntE[e];bt=0;bi=e;} }
    for(int o=0;o<NORB;o++){ if(O[o>>6]>>(o&63)&1) continue; if(cntO[o]<best){best=cntO[o];bt=1;bi=o;} }
    if(bt<0) return;
    for(int c2=0;c2<(int)cands.size();c2++){ const Cand&c=cands[c2];
        bool has = bt==0 ? (c.E[bi>>6]>>(bi&63)&1) : (c.O[bi>>6]>>(bi&63)&1);
        if(!has) continue;
        if(!compat(c,E,O)) continue;
        auto tq0=chrono::steady_clock::now();
        bool pcok=pairCheck(c1,c2);
        tPair+=chrono::duration<double>(chrono::steady_clock::now()-tq0).count();
        if(!pcok) continue;
        for(int x=0;x<p;x++) mateM[2][x]=c.mt[x];
        chosen[2]=c2; skipCsp=true; bool okx=extCheck(2); skipCsp=false;
        if(!okx) continue;
        if(NM-1==2){ leavesA++; continue; }
        uint64_t E3[3],O3[10]; for(int q=0;q<3;q++)E3[q]=E[q]|c.E[q]; for(int q=0;q<10;q++)O3[q]=O[q]|c.O[q];
        vector<int> nc;
        for(int cj:all) if(compat(cands[cj],E3,O3)) nc.push_back(cj);
        auto tq1=chrono::steady_clock::now();
        searchB(3,nc,E3,O3);
        tDeep+=chrono::duration<double>(chrono::steady_clock::now()-tq1).count();
    }
}
// generic lazy search (no candidate lists): sampled MRV item choice, exact scan of the full list for that item,
// complete pair checks against all chosen matchings, then Gram + partial CSP (m>=3)
struct SampC { uint64_t E[3]; uint64_t O[10]; int16_t el[16]; int16_t ol[64]; };
static vector<SampC> sampleC;
static long long lzNodes[32]; static long long d1Size=0, d1Best=0; static long long seen1=0, maxD1=0; static int SAMP3=8;
static void searchL(int m,const uint64_t*E,const uint64_t*O){
    nodesB++; lzNodes[m]++;

    vector<int> cntE(NE,0), cntO(NORB,0);
    int no=HALF*(HALF-1)/2;
    auto tsa=chrono::steady_clock::now();
    if(m==1){
        for(size_t ci=0; ci<cands.size(); ci++){ if(!compatI(ci,E,O)) continue; const Cand&c=cands[ci];
            for(int q=0;q<HALF;q++) cntE[c.el[q]]++; for(int q=0;q<no;q++) cntO[c.ol[q]]++; }
    } else {
        for(const SampC& c: sampleC){
            if((c.E[0]&E[0])|(c.E[1]&E[1])|(c.E[2]&E[2])) continue;
            bool ok=true; for(int q=0;q<10;q++) if(c.O[q]&O[q]){ok=false;break;}
            if(!ok) continue;
            for(int q=0;q<HALF;q++) cntE[c.el[q]]++; for(int q=0;q<no;q++) cntO[c.ol[q]]++; }
    }
    int best=INT_MAX, bt=-1, bi=-1;
    for(int e=0;e<NE;e++){ if(ea[e]==0) continue; if(E[e>>6]>>(e&63)&1) continue; if(cntE[e]<best){best=cntE[e];bt=0;bi=e;} }
    for(int o=0;o<NORB;o++){ if(O[o>>6]>>(o&63)&1) continue; if(cntO[o]<best){best=cntO[o];bt=1;bi=o;} }
    tSamp+=chrono::duration<double>(chrono::steady_clock::now()-tsa).count();
    if(bt<0) return;
    int w=bi>>6; uint64_t bit=1ULL<<(bi&63);
    long long seen=0;
    (void)w; (void)bit;
    const vector<int>& L = bt==0? idxE[bi] : idxO[bi];
    if(m==1) d1Size=L.size(), d1Best=best;
    const int LN=L.size();
    for(int k=0;k<LN;k++){ int ci=L[k];
        if(k+16<LN){ __builtin_prefetch(&EBITS[(size_t)L[k+16]*3]); __builtin_prefetch(&OBITS[(size_t)L[k+8]*10]); }
        if(!compatI(ci,E,O)) continue;
        const Cand&c=cands[ci];
        if(m==1){ seen1++; if(maxD1 && seen1>maxD1) return; }
        if(m==1 && getenv("PROG") && (seen1%2000)==0) fprintf(stderr,"d1 %lld pairs %lld/%lld nodes %lld %lld %lld %lld csp %lld|",seen1,pairPass,pairChecks,lzNodes[2],lzNodes[3],lzNodes[4],lzNodes[5],cspCalls);
        bool ok=true;
        auto tq0=chrono::steady_clock::now();
        for(int j=1;j<m && ok;j++) if(!pairCheck(chosen[j],ci)) ok=false;
        tPair+=chrono::duration<double>(chrono::steady_clock::now()-tq0).count();
        if(!ok) continue;
        for(int x=0;x<p;x++) mateM[m][x]=c.mt[x];
        chosen[m]=ci;
        skipCsp=(m<=2);
        bool okx=extCheck(m); skipCsp=false;
        if(!okx) continue;
        if(m==NM-1){ leavesA++; continue; }
        uint64_t E2[3],O2[10]; for(int q=0;q<3;q++)E2[q]=E[q]|c.E[q]; for(int q=0;q<10;q++)O2[q]=O[q]|c.O[q];
        searchL(m+1,E2,O2);
    }
}
static void searchB(int m,const vector<int>& comp,const uint64_t*E,const uint64_t*O){
    nodesB++;
    // item counts
    static thread_local vector<int> ce, co;
    vector<int> cntE(NE,0), cntO(NORB,0);
    for(int ci:comp){ const Cand&c=cands[ci]; for(int q=0;q<HALF;q++) cntE[c.el[q]]++; int no=HALF*(HALF-1)/2; for(int q=0;q<no;q++) cntO[c.ol[q]]++; }
    int best=INT_MAX, bt=-1, bi=-1;
    for(int e=0;e<NE;e++){ if(ea[e]==0) continue; if(E[e>>6]>>(e&63)&1) continue; if(cntE[e]<best){best=cntE[e];bt=0;bi=e;} }
    for(int o=0;o<NORB;o++){ if(O[o>>6]>>(o&63)&1) continue; if(cntO[o]<best){best=cntO[o];bt=1;bi=o;} }
    if(bt<0){ return; } // should not happen (m<=NM-1)
    if(best==0) return;
    for(int ci:comp){ const Cand&c=cands[ci];
        bool has = bt==0 ? (c.E[bi>>6]>>(bi&63)&1) : (c.O[bi>>6]>>(bi&63)&1);
        if(!has) continue;
        if(m==2 && getenv("DBG")){ bool pc=pairCheck(chosen[1],ci); for(int x=0;x<p;x++) mateM[2][x]=c.mt[x]; fillD(1); fillD(2); CSP2 cc; bool r=cc.build(2)&&cc.dfs(); if(pc!=r){ fprintf(stderr,"MISMATCH pc=%d csp=%d c1=%d c2=%d|",pc,r,chosen[1],ci); } }
        if(m==2 && !useFC && !pairCheck(chosen[1],ci)) continue;
        for(int x=0;x<p;x++) mateM[m][x]=c.mt[x];
        chosen[m]=ci;
        skipCsp = (m==2);
        long long gf0=gramFail; bool okx=extCheck(m); skipCsp=false; if(m==2) gramFail2+=gramFail-gf0;
        if(!okx) continue;
        if(m==NM-1){ leavesA++; continue; }
        uint64_t E2[3],O2[10]; for(int q=0;q<3;q++)E2[q]=E[q]|c.E[q]; for(int q=0;q<10;q++)O2[q]=O[q]|c.O[q];
        if(m==1 && useLazy){ lazy2(ci,comp,E2,O2); continue; }
        vector<int> nc; nc.reserve(comp.size());
        for(int cj:comp) if(compat(cands[cj],E2,O2) && !(m==1 && useFC && !pairCheck(ci,cj))) nc.push_back(cj);
        searchB(m+1,nc,E2,O2);
    }
}
static void runB(){
    cands.clear(); partData.clear(); partRange.clear(); pairChecks=pairPass=pairPre=0; g3rej=g3wrong=0; gramFail2=0; useFC=getenv("FC")!=nullptr; candRaw=candGram=candCsp=nodesB=0;
    auto tq=chrono::steady_clock::now();
    enumCandsRec();
    candSec=chrono::duration<double>(chrono::steady_clock::now()-tq).count();
    if(getenv("PROG")) fprintf(stderr,"cands %lld/%lld/%lld parts %zu in %.1fs|",candRaw,candGram,candCsp,partData.size(),candSec);
    uint64_t E[3]={0,0,0},O[10]={0};
    for(int x=1;x<p;x++){ int y=mateM[0][x]; if(y>x){ int e=eid[x][y]; E[e>>6]|=1ULL<<(e&63);} }
    for(int o=0;o<NORB;o++) if(usedOrb[o]) O[o>>6]|=1ULL<<(o&63);
    if(getenv("CANDONLY")){ long long np=0; for(size_t ci=0;ci<cands.size();ci++) for(int i=partRange[ci].first;i<partRange[ci].second;i+=1+partData[i]) np++; fprintf(stderr,"avg partitions %.2f|",(double)np/cands.size()); return; }
    auto tg=chrono::steady_clock::now();
    useG3=getenv("G3")!=nullptr; slowPair=getenv("SLOWPAIR")!=nullptr; pairUni=0;
    blkList.clear(); blkRange.assign(1,0); pidx.clear(); pidxRange.assign(1,0);
    for(size_t ci=0;ci<cands.size();ci++){
        int base=blkList.size();
        for(int i=partRange[ci].first;i<partRange[ci].second;i+=1+partData[i]){
            int nb=partData[i]; pidx.push_back(nb);
            for(int b=0;b<nb;b++){ uint32_t m=partData[i+1+b]; int id=-1;
                for(int z=base;z<(int)blkList.size();z++) if(blkList[z]==m){id=z-base;break;}
                if(id<0){ id=blkList.size()-base; blkList.push_back(m); }
                if(id>63){ fprintf(stderr,"too many blocks|"); exit(3); }
                pidx.push_back(id); } }
        blkRange.push_back(blkList.size()); pidxRange.push_back(pidx.size());
    }
    candX.clear(); candY.clear(); if(useG3) for(auto&c:cands) candGramStore(c);
    shE.assign(NE*32,0); for(int e=0;e<NE;e++) for(int d=0;d<p;d++) shE[e*32+d]=eid[md(ea[e]+d)][md(eb[e]+d)];
    EBITS.assign(cands.size()*3,0); OBITS.assign(cands.size()*10,0);
    idxO.assign(NORB,{});
    for(size_t ci=0;ci<cands.size();ci++){ for(int q=0;q<3;q++) EBITS[ci*3+q]=cands[ci].E[q]; for(int q=0;q<10;q++) OBITS[ci*10+q]=cands[ci].O[q];
        for(int q=0;q<HALF*(HALF-1)/2;q++) idxO[cands[ci].ol[q]].push_back(ci); }
    candSec+=chrono::duration<double>(chrono::steady_clock::now()-tg).count();
    vector<int> comp(cands.size()); iota(comp.begin(),comp.end(),0);
    useLazy=getenv("LAZY")!=nullptr;
    idxE.assign(NE,{}); for(int ci=0;ci<(int)cands.size();ci++) for(int q=0;q<HALF;q++) idxE[cands[ci].el[q]].push_back(ci);
    for(int x=0;x<p;x++) mateM[1][x]=-1;
    if(getenv("SAMP")) SAMP=atoi(getenv("SAMP"));
    sampleC.clear();
    for(size_t ci=0; ci<cands.size(); ci+=SAMP){ SampC x; memcpy(x.E,cands[ci].E,sizeof x.E); memcpy(x.O,cands[ci].O,sizeof x.O); memcpy(x.el,cands[ci].el,sizeof x.el); memcpy(x.ol,cands[ci].ol,sizeof x.ol); sampleC.push_back(x); }
    memset(lzNodes,0,sizeof lzNodes); seen1=0; maxD1=getenv("MAXD1")?atoll(getenv("MAXD1")):0; SAMP3=getenv("SAMP3")?atoi(getenv("SAMP3")):SAMP;
    if(!getenv("OLDB")) searchL(1,E,O); else searchB(1,comp,E,O);
}
