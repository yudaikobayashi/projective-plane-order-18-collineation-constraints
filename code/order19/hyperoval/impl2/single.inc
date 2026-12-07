// fast single-orbit partition enumeration (same constraints as CSP2 on one orbit):
// points s in T; pair {s,u} in one block requires d=min(|u-s|) "disjoint" (Dself bit d) and each such d used at most once;
// at the end every disjoint d used exactly once; at most K blocks. Emits block masks (by first point order).
static int spPts[32], spN; static uint32_t spDself, spNeed; static uint32_t spBlk[32]; static int spNb;
static vector<uint32_t>* spOut; static long long spCount; static uint32_t spDead[33];
static void spRec(int q, uint32_t used){
    if(q==spN){ if(used==spNeed){ spCount++; spOut->push_back(spNb); for(int b=0;b<spNb;b++) spOut->push_back(spBlk[b]); } return; }
    if(spNeed & ~used & spDead[q]) return;
    int s=spPts[q];
    for(int b=0;b<spNb;b++){
        uint32_t add=0; bool ok=true;
        for(uint32_t x=spBlk[b]; x; x&=x-1){ int u=__builtin_ctz(x); int d=s-u; if(d<0)d=-d; if(d>p-d)d=p-d;
            uint32_t bit=1u<<d; if(!(spDself&bit) || (used&bit) || (add&bit)){ ok=false; break; } add|=bit; }
        if(!ok) continue;
        spBlk[b]|=1u<<s; spRec(q+1, used|add); spBlk[b]&=~(1u<<s);
    }
    if(spNb<K){ spBlk[spNb++]=1u<<s; spRec(q+1, used); spNb--; }
}
static bool singleParts(uint32_t T, const int8_t* mt, vector<uint32_t>& out){
    spN=0; for(int t=1;t<p;t++) if(T>>t&1) spPts[spN++]=t;
    spDself=0; for(int d=1;d<=(p-1)/2;d++) if(disjD(1,1,d)) spDself|=1u<<d;
    spNeed=spDself; spNb=0; spOut=&out; spCount=0;
    // lastClose[d] = largest index q such that some pair (i<q) with difference d closes at q
    int lastClose[33]; for(int d=0;d<33;d++) lastClose[d]=-1;
    for(int a=0;a<spN;a++)for(int b=a+1;b<spN;b++){ int d=spPts[b]-spPts[a]; if(d>p-d)d=p-d; lastClose[d]=max(lastClose[d],b); }
    for(int q=0;q<=spN;q++){ spDead[q]=0; for(int d=1;d<=(p-1)/2;d++) if(lastClose[d]<q) spDead[q]|=1u<<d; }
    spRec(0,0);
    return spCount>0;
}
