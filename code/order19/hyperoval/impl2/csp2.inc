// ---------------- CSP2: same constraints as CSP, incremental domain propagation ----------------
// Dt[i][j][d] = disjD(i,j,d) for j<=i (filled by fillD(i)); Tt[i][t] = inV(i,t)
static char Dt[32][32][64]; static char Tt[32][64];
static void fillD(int m){
    for(int t=0;t<p;t++) Tt[m][t]= t? inV(m,t):0;
    for(int j=1;j<=m;j++) for(int d=0;d<p;d++){ Dt[m][j][d]=disjD(m,j,d); Dt[j][m][md(-d)]=Dt[m][j][d]; }
}
struct CSP2 {
    int N=0, NO=0;
    vector<array<int,2>> pts;
    vector<int> rel;                 // N*N: -1 conflict, >=0 orbit, -2 self
    vector<vector<pair<int,int>>> opairs;
    vector<int> cnt, poss, lab, dom;
    vector<pair<int*,int>> trail;
    int maxUsed=-1; bool enumerate=false;
    long long nodes=0, sols=0; long long solCap=16;
    vector<vector<int>> solLabels;
    bool build(int m){
        pts.clear();
        for(int i=1;i<=m;i++)for(int t=1;t<p;t++) if(Tt[i][t]) pts.push_back({i,t});
        N=pts.size();
        int ct[64]={0}; for(auto&q:pts) if(++ct[q[1]]>K) return false;
        static int key[32][32][64];
        NO=0;
        for(int i=1;i<=m;i++)for(int j=i;j<=m;j++)for(int d=0;d<p;d++){
            key[i][j][d]=-1;
            if(d==0) continue;
            if(i==j && d>p-d) continue;
            if(Dt[i][j][d]) key[i][j][d]=NO++;
        }
        rel.assign(N*N,-1); opairs.assign(NO,{});
        cnt.assign(NO,0); poss.assign(NO,0);
        for(int x=0;x<N;x++){ rel[x*N+x]=-2;
            for(int y=x+1;y<N;y++){
                int i=pts[x][0],s=pts[x][1],j=pts[y][0],u=pts[y][1];
                int r;
                if(i<j) r=key[i][j][md(u-s)];
                else if(i>j) r=key[j][i][md(s-u)];
                else { int d=md(u-s); d=min(d,p-d); r=key[i][i][d]; }
                if(r>=0){ poss[r]++; opairs[r].push_back({x,y}); }
                rel[x*N+y]=rel[y*N+x]=r;
            }
        }
        for(int o=0;o<NO;o++) if(poss[o]==0) return false;
        lab.assign(N,-1); dom.assign(N,(1<<K)-1); maxUsed=-1; trail.clear();
        return true;
    }
    inline void setv(int* a,int v){ if(*a!=v){ trail.push_back({a,*a}); *a=v; } }
    inline bool restrictDom(int y,int mask){ int nd=dom[y]&mask; if(nd!=dom[y]) setv(&dom[y],nd); return nd!=0; }
    bool assign(int x,int c){
        setv(&lab[x],c);
        const int* R=&rel[x*N];
        // first: decided pairs with assigned y
        for(int y=0;y<N;y++){ if(y==x) continue; int ly=lab[y]; if(ly<0) continue; int r=R[y];
            if(r<0){ if(ly==c) return false; continue; }
            if(ly==c){ setv(&cnt[r],cnt[r]+1); if(cnt[r]>1) return false;
                for(auto&pr:opairs[r]){ int a=pr.first,b=pr.second; int la=lab[a], lb=lab[b];
                    if(la>=0&&lb<0){ if(!restrictDom(b,~(1<<la))) return false; }
                    else if(lb>=0&&la<0){ if(!restrictDom(a,~(1<<lb))) return false; } }
            } else { setv(&poss[r],poss[r]-1); if(poss[r]==0&&cnt[r]==0) return false;
                if(poss[r]==1&&cnt[r]==0){ for(auto&pr:opairs[r]){ int a=pr.first,b=pr.second; int la=lab[a], lb=lab[b];
                    if(la>=0&&lb>=0) continue;
                    if(la>=0){ if(!restrictDom(b,1<<la)) return false; }
                    else if(lb>=0){ if(!restrictDom(a,1<<lb)) return false; }
                    break; } }
            }
        }
        for(int y=0;y<N;y++){ if(lab[y]>=0) continue; int r=R[y];
            if(r<0 || cnt[r]>0){ if(!restrictDom(y,~(1<<c))) return false; }
            else if(poss[r]==1){ if(!restrictDom(y,1<<c)) return false; }
        }
        return true;
    }
    bool dfs(){
        nodes++;
        int allow = (maxUsed+2>=K)? ((1<<K)-1) : ((1<<(maxUsed+2))-1);
        int bx=-1,bc=99,bd=0;
        for(int x=0;x<N;x++){ if(lab[x]>=0) continue; int d=dom[x]&allow; int c=__builtin_popcount(d); if(c==0) return false; if(c<bc){bc=c;bx=x;bd=d; if(c==1)break;} }
        if(bx<0){ sols++; if(enumerate && (long long)solLabels.size()<solCap) solLabels.push_back(lab); return true; }
        bool any=false;
        for(int c=0;c<K;c++) if(bd>>c&1){
            size_t tp=trail.size(); int om=maxUsed;
            if(assign(bx,c)){ if(c>maxUsed) maxUsed=c; if(dfs()) any=true; }
            maxUsed=om;
            while(trail.size()>tp){ *trail.back().first=trail.back().second; trail.pop_back(); }
            if(any && !enumerate) return true;
        }
        return any;
    }
};
