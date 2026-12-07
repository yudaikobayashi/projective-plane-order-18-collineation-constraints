// z19ext2/zz.cpp -- independent second implementation (2026-12-05).
// Cyclic Z_p hyperoval H = {P} u Z_p in a plane of order n = p-1, sigma: x -> x+1.
// Unknowns: starter M_0, matchings M_1..M_{p-3} with M_0..M_{p-3} a 1-factorization of K on Z_p\{0},
// each translation orbit of disjoint edge pairs of K_p inside exactly one M_i (Kneser),
// plus exterior lines through Q=(0,0): partition of V into K=(p-3)/2 classes (labels) with
//  - points with a common edge (incl. same t) in different classes,
//  - every orbit (i,j,d) of disjoint pairs of V-type points: exactly one translate inside one class.
// Usage:
//   zz classes p                      -> number of starter classes (+ list with -v)
//   zz one p k [cspFrom]              -> run one class, print result line
//   zz work p w W outdir [cspFrom]    -> worker: classes k = w mod W, res_k.txt + done_k, restart-safe
#include <bits/stdc++.h>
using namespace std;

static int p, n, NE, NM, K, HALF; // NM = p-2 matchings incl M0, HALF = n/2 edges per matching
static int eid[64][64], ea[2048], eb[2048];
static vector<int16_t> orbT; // NE*NE
static int NORB;
static vector<vector<pair<int,int>>> orbPairs; // both edges avoid 0
static vector<int> units;

static inline int md(int x){ x%=p; if(x<0)x+=p; return x; }
static inline int ORB(int e,int f){ return orbT[e*NE+f]; }

static void setupGeom(){
    n=p-1; NM=p-2; K=(p-3)/2; HALF=n/2;
    NE=0; for(int a=0;a<p;a++)for(int b=a+1;b<p;b++){eid[a][b]=eid[b][a]=NE;ea[NE]=a;eb[NE]=b;NE++;}
    orbT.assign(NE*NE,-1);
    map<pair<int,int>,int> canon;
    NORB=0;
    for(int e=0;e<NE;e++)for(int f=0;f<NE;f++){
        if(e==f)continue;
        int a=ea[e],b=eb[e],c=ea[f],d=eb[f];
        if(a==c||a==d||b==c||b==d)continue;
        pair<int,int> best(INT_MAX,INT_MAX);
        for(int t=0;t<p;t++){
            int e2=eid[md(a+t)][md(b+t)], f2=eid[md(c+t)][md(d+t)];
            pair<int,int> q(min(e2,f2),max(e2,f2));
            best=min(best,q);
        }
        auto it=canon.find(best);
        int id; if(it==canon.end()){id=NORB++;canon[best]=id;} else id=it->second;
        orbT[e*NE+f]=id;
    }
    orbPairs.assign(NORB,{});
    for(int e=0;e<NE;e++)for(int f=0;f<NE;f++){
        int o=ORB(e,f); if(o<0)continue;
        if(ea[e]==0||ea[f]==0)continue; // vertex 0 is smallest -> ea
        orbPairs[o].push_back({e,f});
    }
    units.clear(); for(int a=1;a<p;a++) if(std::gcd(a,p)==1) units.push_back(a);
}

// ---------------- starters ----------------
static vector<vector<int>> classes; // mate arrays (index 0 unused = 0)
static long long totalStarters=0;
static void enumStarters(){
    vector<int> mate(p,-1); mate[0]=0;
    vector<char> dused(p,0);
    set<vector<int>> reps;
    function<void()> rec=[&](){
        int v=-1; for(int x=1;x<p;x++) if(mate[x]<0){v=x;break;}
        if(v<0){
            totalStarters++;
            vector<int> best;
            for(int a:units){
                vector<int> m2(p,0);
                for(int x=1;x<p;x++) m2[md(a*x)]=md(a*mate[x]);
                if(best.empty()||m2<best) best=m2;
            }
            reps.insert(best); return;
        }
        for(int w=v+1;w<p;w++) if(mate[w]<0){
            int d=md(w-v), dd=min(d,p-d);
            if(dused[dd])continue;
            // differences distinct up to sign: also need d != -d handled (p odd)
            dused[dd]=1; mate[v]=w; mate[w]=v; rec(); mate[v]=-1; mate[w]=-1; dused[dd]=0;
        }
    };
    rec();
    classes.assign(reps.begin(),reps.end());
}

// ---------------- state ----------------
static int mateM[32][64];
static vector<char> usedEdge, usedOrb;
static vector<vector<int>> forb; // per matching level
static vector<int> cur[32];
static vector<char> inCur;
static long long nodesA, leavesA, extPass, cspCalls, cspNodes, cspFail, solCount;
static int cspFrom;
static vector<string> solText;
static long long cspNodeCap = LLONG_MAX;

// ---------------- verification: build plane, check axioms ----------------
// classes given as label per V point list
static bool verifyPlane(const vector<array<int,2>>& vpts, const vector<int>& lab, string& why){
    int nP = 1 + p + NM*p;
    auto X=[&](int i,int t){return 1+p+i*p+md(t);};
    vector<vector<int>> lines;
    for(int x=0;x<p;x++){ vector<int> L={0,1+x}; for(int i=0;i<NM;i++) L.push_back(X(i,x)); lines.push_back(L);}
    for(int a=0;a<p;a++)for(int b=a+1;b<p;b++){
        vector<int> L={1+a,1+b};
        for(int i=0;i<NM;i++)for(int t=0;t<p;t++){
            if(t==a||t==b)continue;
            int a2=md(a-t), b2=md(b-t);
            if(mateM[i][a2]==b2) L.push_back(X(i,t));
        }
        lines.push_back(L);
    }
    { vector<int> L; for(int t=0;t<p;t++) L.push_back(X(0,t)); lines.push_back(L); }
    for(int k=0;k<K;k++)for(int r=0;r<p;r++){
        vector<int> L={X(0,r)};
        for(size_t q=0;q<vpts.size();q++) if(lab[q]==k) L.push_back(X(vpts[q][0],vpts[q][1]+r));
        lines.push_back(L);
    }
    if((int)lines.size()!=n*n+n+1){why="line count";return false;}
    if(nP!=n*n+n+1){why="point count";return false;}
    vector<unsigned char> cnt((size_t)nP*nP,0);
    for(auto&L:lines){
        if((int)L.size()!=n+1){why="line size";return false;}
        set<int> s(L.begin(),L.end()); if(s.size()!=L.size()){why="dup pt";return false;}
        int h=0; for(int x:L) if(x<=p) h++;
        if(h!=0&&h!=2){why="H meets line in "+to_string(h);return false;}
        for(size_t u=0;u<L.size();u++)for(size_t v=u+1;v<L.size();v++){
            int a=L[u],b=L[v]; if(a>b)swap(a,b); if(++cnt[(size_t)a*nP+b]>1){why="pair twice";return false;}
        }
    }
    for(int a=0;a<nP;a++)for(int b=a+1;b<nP;b++) if(cnt[(size_t)a*nP+b]!=1){why="pair missing";return false;}
    return true;
}

// ---------------- external-line CSP on orbits 1..m ----------------
// disjoint(i,s ; j,u) iff s!=u and (M_i+s) cap (M_j+u) empty
static bool disjD(int i,int j,int d){ // M_i vs M_j + d
    if(md(d)==0) return false;
    for(int x=1;x<p;x++){
        int y=md(x-d); if(y==0) continue;
        int z=md(mateM[j][y]+d);
        if(z!=0 && mateM[i][x]==z) return false;
    }
    return true;
}
static bool inV(int i,int t){ // F(i,t) disjoint from F(0,0)
    return md(t)!=0 && disjD(0,i,t) ;
}

struct CSP {
    int N=0, NO=0;
    vector<array<int,2>> pts;
    vector<int> rel; // N*N: -2 self, -1 conflict, >=0 orbit
    vector<int> cnt, poss, label;
    int maxUsed=-1;
    bool enumerate=false;
    long long nodes=0, sols=0;
    vector<vector<int>> solLabels;
    bool build(int m){
        pts.clear();
        for(int i=1;i<=m;i++)for(int t=1;t<p;t++) if(inV(i,t)) pts.push_back({i,t});
        N=pts.size();
        // per-t count <= K
        vector<int> ct(p,0); for(auto&q:pts) if(++ct[q[1]]>K) return false;
        // orbit keys for all disjoint orbits (i<=j)
        map<array<int,3>,int> key; NO=0;
        vector<int> cands;
        for(int i=1;i<=m;i++)for(int j=i;j<=m;j++)for(int d=1;d<p;d++){
            if(i==j && d>p-d) continue;
            if(disjD(i,j,d)){ key[{i,j,d}]=NO++; }
        }
        rel.assign(N*N,-1);
        cnt.assign(NO,0); poss.assign(NO,0);
        for(int x=0;x<N;x++){ rel[x*N+x]=-2;
            for(int y=x+1;y<N;y++){
                int i=pts[x][0],s=pts[x][1],j=pts[y][0],u=pts[y][1];
                int d; array<int,3> k;
                if(i<j){ d=md(u-s); k={i,j,d}; }
                else if(i>j){ d=md(s-u); k={j,i,d}; }
                else { d=md(u-s); d=min(d,p-d); k={i,i,d}; }
                auto it=key.find(k);
                int r=-1;
                if(it!=key.end()){ r=it->second; poss[r]++; }
                rel[x*N+y]=rel[y*N+x]=r;
            }
        }
        for(int o=0;o<NO;o++) if(poss[o]==0) return false;
        label.assign(N,-1); maxUsed=-1;
        return true;
    }
    // returns true if (some) solution found; when enumerate, continues to count all
    bool dfs(){
        nodes++;
        if(nodes>cspNodeCap) return true; // treat as "unknown -> do not prune"
        int bx=-1, bdom=0, bc=99;
        int allow = (maxUsed+2>=K)? ((1<<K)-1) : ((1<<(maxUsed+2))-1);
        for(int x=0;x<N;x++){ if(label[x]>=0)continue;
            int dom=allow;
            const int* R=&rel[x*N];
            for(int y=0;y<N;y++){ int ly=label[y]; if(ly<0)continue; int r=R[y];
                if(r<0 || cnt[r]>0) dom&=~(1<<ly);
                else if(poss[r]==1) dom&=(1<<ly);
            }
            int c=__builtin_popcount(dom);
            if(c==0) return false;
            if(c<bc){bc=c;bx=x;bdom=dom; if(c==1)break;}
        }
        if(bx<0){ sols++; if(enumerate && solLabels.size()<16) solLabels.push_back(label); return true; }
        bool any=false;
        for(int c=0;c<K;c++) if(bdom>>c&1){
            // assign
            vector<int> touched; bool ok=true;
            const int* R=&rel[bx*N];
            for(int y=0;y<N && ok;y++){ int ly=label[y]; if(ly<0)continue; int r=R[y];
                if(r<0){ if(ly==c) ok=false; continue; }
                if(ly==c){ cnt[r]++; touched.push_back(r*2+1); if(cnt[r]>1) ok=false; }
                else { poss[r]--; touched.push_back(r*2); if(poss[r]==0&&cnt[r]==0) ok=false; }
            }
            int oldMax=maxUsed;
            if(ok){ label[bx]=c; if(c>maxUsed)maxUsed=c;
                if(dfs()) { any=true; }
                label[bx]=-1; maxUsed=oldMax;
            }
            for(int q:touched){ if(q&1) cnt[q>>1]--; else poss[q>>1]++; }
            if(any && !enumerate) return true;
            if(nodes>cspNodeCap) return true;
        }
        return any;
    }
};

static string matchStr(int i){
    string s;
    for(int x=1;x<p;x++) if(mateM[i][x]>x){ if(!s.empty())s+=' '; s+=to_string(x)+"-"+to_string(mateM[i][x]); }
    return s;
}

#include "gram.inc"
#include "csp2.inc"
static long long verOK=0, verBad=0;
static bool useGram=true; static bool skipCsp=false;
static bool extCheck(int m){
    // cheap check: orbits (m,j,d) j<=m have candidates; per-t <= K
    bool full = (m==NM-1);
    if(useGram && m>=1){
        vector<vector<int>> Dm(m+1,vector<int>(p,0));
        for(int d=0;d<p;d++) Dm[0][d]=inV(m,md(-d));
        for(int j=1;j<=m;j++) for(int d=0;d<p;d++) Dm[j][d]= (j==m && d==0)? HALF : (int)disjD(m,j,d);
        if(!gramAdd(m,Dm)) return false;
    }
    if(!full && m<cspFrom){
        // cheap necessary conditions only
        vector<char> Tm(p,0); for(int t=1;t<p;t++) Tm[t]=inV(m,t);
        static vector<char> T[32];
        T[m]=Tm;
        // per t count
        for(int t=1;t<p;t++){ int c=0; for(int i=1;i<=m;i++) c+=T[i][t]; if(c>K) return false; }
        for(int j=1;j<=m;j++)for(int d=1;d<p;d++){
            if(j==m && d>p-d) continue;
            if(!disjD(m,j,d)) continue; // orbit (m,j): M_m vs M_j+d, points (m,s),(j,s+d)
            bool c=false; for(int s=1;s<p && !c;s++) if(T[m][s] && md(s+d)!=0 && T[j][md(s+d)]) c=true;
            if(!c) return false;
        }
        return true;
    }
    fillD(m);
    if(skipCsp && !full) return true;
    CSP2 c; cspCalls++;
    if(!c.build(m)){ cspFail++; return false; }
    c.enumerate=full;
    bool r=c.dfs();
    cspNodes+=c.nodes;
    if(!r){ cspFail++; return false; }
    if(full){
        solCount+=c.sols;
        for(auto&lab:c.solLabels){
            string why; bool ok=verifyPlane(c.pts,lab,why);
            if(ok) verOK++; else verBad++;
            if(solText.size()<4){
                string s="SOL start "+matchStr(0)+" |";
                for(int i=1;i<NM;i++) s+=" M"+to_string(i)+": "+matchStr(i)+" |";
                s+=" classes:"; for(int k=0;k<K;k++){ s+=" {"; bool f=1; for(int q=0;q<c.N;q++) if(lab[q]==k){ if(!f)s+=' '; f=0; s+="("+to_string(c.pts[q][0])+","+to_string(c.pts[q][1])+")"; } s+="}"; }
                s+= ok? " VERIFIED":" VERIFY-FAIL("+why+")";
                solText.push_back(s);
            }
        }
    }
    return true;
}

// ---------------- Stage A: Kneser 1-factorization search ----------------
static void addEdge(int m,int e){
    vector<int>& C=cur[m]; vector<int>& F=forb[m];
    for(int g:C){ int o=ORB(e,g); usedOrb[o]=1; for(auto&pr:orbPairs[o]) if(inCur[pr.second]==m+1) F[pr.first]++; }
    inCur[e]=m+1; C.push_back(e);
    for(int x=0;x<NE;x++){ int o=ORB(x,e); if(o>=0 && usedOrb[o]) F[x]++; }
    mateM[m][ea[e]]=eb[e]; mateM[m][eb[e]]=ea[e];
}
static void remEdge(int m,int e){
    vector<int>& C=cur[m]; vector<int>& F=forb[m];
    mateM[m][ea[e]]=-1; mateM[m][eb[e]]=-1;
    for(int x=0;x<NE;x++){ int o=ORB(x,e); if(o>=0 && usedOrb[o]) F[x]--; }
    C.pop_back(); inCur[e]=0;
    for(int q=(int)C.size()-1;q>=0;q--){ int g=C[q]; int o=ORB(e,g); for(auto&pr:orbPairs[o]) if(inCur[pr.second]==m+1) F[pr.first]--; usedOrb[o]=0; }
}
static inline bool validEdge(int m,int e){
    if(usedEdge[e] || forb[m][e]) return false;
    // new orbits pairwise distinct
    const vector<int>& C=cur[m];
    int os[32]; int k=0;
    for(int g:C){ int o=ORB(e,g); for(int q=0;q<k;q++) if(os[q]==o) return false; os[k++]=o; }
    return true;
}
static bool globalOrbitsRealizable(){
    for(int o=0;o<NORB;o++){ if(usedOrb[o])continue;
        bool ok=false; for(auto&pr:orbPairs[o]) if(!usedEdge[pr.first]&&!usedEdge[pr.second]){ok=true;break;}
        if(!ok) return false; }
    return true;
}
static void searchA(int m);
static void completeMatching(int m){
    for(int e:cur[m]) usedEdge[e]=1;
    bool go = globalOrbitsRealizable() && (getenv("NOEXT")? (m<NM-1 || (leavesA++,false)) : extCheck(m));
    if(go){
        if(m==NM-1){ leavesA++; }
        else searchA(m+1);
    }
    for(int e:cur[m]) usedEdge[e]=0;
}
static void searchA(int m){
    nodesA++;
    int c=cur[m].size();
    if(c==HALF){ completeMatching(m); return; }
    if(c==0){
        int w=-1; for(int x=2;x<p;x++) if(!usedEdge[eid[1][x]]){w=x;break;}
        int e=eid[1][w];
        if(!validEdge(m,e)) return;
        addEdge(m,e); searchA(m); remEdge(m,e); return;
    }
    // MRV over unmatched vertices
    int bv=-1, bc=99; int bl[64]; int bn=0;
    int tmp[64];
    for(int v=1;v<p;v++){ if(mateM[m][v]>=0)continue;
        int k=0;
        for(int w=1;w<p;w++){ if(w==v||mateM[m][w]>=0)continue; int e=eid[v][w]; if(validEdge(m,e)) tmp[k++]=e; }
        if(k<bc){bc=k;bv=v;bn=k;memcpy(bl,tmp,k*sizeof(int)); if(k==0)break;}
    }
    if(bc==0) return;
    for(int q=0;q<bn;q++){ int e=bl[q]; addEdge(m,e); searchA(m); remEdge(m,e); }
}

#include "methB.inc"
static string runClass(int k){
    auto t0=chrono::steady_clock::now();
    gramFail=0; nodesA=leavesA=extPass=cspCalls=cspNodes=cspFail=solCount=verOK=verBad=0; solText.clear();
    usedEdge.assign(NE,0); usedOrb.assign(NORB,0); inCur.assign(NE,0);
    forb.assign(NM,vector<int>(NE,0));
    for(int i=0;i<NM;i++){ cur[i].clear(); for(int x=0;x<p;x++) mateM[i][x]=-1; }
    const vector<int>& st=classes[k];
    for(int x=1;x<p;x++) mateM[0][x]=st[x];
    vector<int> E0; for(int x=1;x<p;x++) if(st[x]>x) E0.push_back(eid[x][st[x]]);
    for(int e:E0) usedEdge[e]=1;
    for(size_t a=0;a<E0.size();a++)for(size_t b=a+1;b<E0.size();b++){ int o=ORB(E0[a],E0[b]); if(usedOrb[o]){fprintf(stderr,"starter orbit clash\n");} usedOrb[o]=1; }
    gramInit(); useGram = !getenv("NOGRAM");
    if(NM>1){ if(getenv("METHA")) searchA(1); else runB(); } else { leavesA=1; extCheck(0); }
    double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    char buf[512];
    snprintf(buf,sizeof buf,"%d start %s | nodesA %lld leavesA %lld cspCalls %lld cspFail %lld cspNodes %lld sols %lld verOK %lld verBad %lld gramFail %lld cand %lld/%lld/%lld parts %zu pair %lld/%lld pre %lld uni %lld g3rej %lld g3wrong %lld nodesB %lld gf2 %lld d1 %lld/%lld candSec %.2f tPair %.1f tSamp %.1f time %.2f",
        k,matchStr(0).c_str(),nodesA,leavesA,cspCalls,cspFail,cspNodes,solCount,verOK,verBad,gramFail,candRaw,candGram,candCsp,partData.size(),pairPass,pairChecks,pairPre,pairUni,g3rej,g3wrong,nodesB,gramFail2,d1Best,d1Size,candSec,tPair,tSamp,sec);
    string s=buf;
    for(auto&t:solText) s+="\n"+t;
    return s;
}

int main(int argc,char**argv){
    if(argc<3){fprintf(stderr,"usage\n");return 1;}
    string mode=argv[1]; p=atoi(argv[2]);
    setupGeom(); enumStarters();
    int expectOrb = (p*(p-1)/2)*((p-2)*(p-3)/2)/2/p;
    if(mode=="classes"){
        // orbit-size check: sum over classes of |orbit| must equal the number of starters
        long long sumOrb=0;
        for(auto&c:classes){ set<vector<int>> orb; for(int a:units){ vector<int> m2(p,0); for(int x=1;x<p;x++) m2[md(a*x)]=md(a*c[x]); orb.insert(m2);} sumOrb+=orb.size(); }
        printf("p=%d orbits=%d (expect %d) starter classes=%zu starters=%lld sum|orbit|=%lld\n",p,NORB,expectOrb,classes.size(),totalStarters,sumOrb);
        if(argc>3) for(size_t k=0;k<classes.size();k++){ for(int i=0;i<1;i++){} mateM[0][0]=0; for(int x=1;x<p;x++) mateM[0][x]=classes[k][x]; printf("%zu %s\n",k,matchStr(0).c_str()); }
        return 0;
    }
    if(mode=="one"){
        int k=atoi(argv[3]); cspFrom = argc>4? atoi(argv[4]) : 99;
        if(argc>5) cspNodeCap=atoll(argv[5]);
        if(k<0){ for(size_t q=0;q<classes.size();q++){ printf("%s\n",runClass(q).c_str()); fflush(stdout);} }
        else printf("%s\n",runClass(k).c_str());
        return 0;
    }
    if(mode=="work"){
        int w=atoi(argv[3]), W=atoi(argv[4]); string od=argv[5]; cspFrom = argc>6? atoi(argv[6]) : 99;
        if(argc>7) cspNodeCap=atoll(argv[7]);
        for(int k=0;k<(int)classes.size();k++){ if(k%W!=w)continue;
            string done=od+"/done_"+to_string(k);
            if(FILE*f=fopen(done.c_str(),"r")){fclose(f);continue;}
            string r=runClass(k);
            string rf=od+"/res_"+to_string(k)+".txt";
            FILE*f=fopen(rf.c_str(),"w"); fprintf(f,"%s\n",r.c_str()); fclose(f);
            f=fopen(done.c_str(),"w"); fprintf(f,"ok\n"); fclose(f);
            printf("%s\n",r.substr(0,r.find('\n')).c_str()); fflush(stdout);
        }
        return 0;
    }
    return 1;
}
