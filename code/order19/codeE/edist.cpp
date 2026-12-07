// Angle B: minimum distance of the E-part (F_{2^18}-linear, length 18) forced by binary min weight 20.
// For a word c=(c_1..c_w) (nonzero coords) of E, every scalar multiple lambda*c is a binary word of the
// extended code with weight sum_j wt(lambda c_j) (each term an even number in 2..18). Need >= 20 for all lambda.
// mu(c) = min_lambda sum_j wt(lambda c_j). Question: for which w does some c have mu(c) >= 20 ?
// Usage: edist mode w [seed iters]
//  mode 0: exhaustive w=2,3 ; mode 1: w=4 exhaustive with pruning ; mode 2: random hill-climb for w.
#include <bits/stdc++.h>
using namespace std;
typedef unsigned int u32;
const int D=18; const u32 MASK=(1u<<D)-1; const int N=(1<<D)-1; const int M=N/19; // 13797
u32 mulx(u32 a){ // a*x mod Phi19
    a<<=1; if(a>>D&1){ a&=MASK; a^=MASK; } return a; } // x^18 = 1+x+..+x^17
u32 mul(u32 a,u32 b){ u32 r=0; while(b){ if(b&1) r^=a; a=mulx(a); b>>=1;} return r; }
u32 pw(u32 a,long long e){ u32 r=1; while(e){ if(e&1) r=mul(r,a); a=mul(a,a); e>>=1;} return r; }
int wt(u32 l){ int w=__builtin_popcount(l); return (w&1)?19-w:w; }
vector<u32> ex; vector<int> lg; vector<int> V; // V[r]: weight of g^r (r mod M), invariant
int main(int argc,char**argv){
    int mode=atoi(argv[1]); int w=atoi(argv[2]);
    u32 g=0; for(u32 c=2;;c++){ bool ok=true; for(int p:{3,7,19,73}) if(pw(c,N/p)==1){ok=false;break;} if(ok){g=c;break;} }
    ex.resize(N); lg.assign(1<<D,-1); u32 a=1; for(int i=0;i<N;i++){ ex[i]=a; lg[a]=i; a=mul(a,g);} 
    // check invariance under multiplication by x
    V.resize(M); for(int r=0;r<M;r++) V[r]=wt(ex[r]);
    for(int i=0;i<N;i+=997) if(wt(ex[i])!=V[i%M]){ printf("invariance FAIL\n"); return 1; }
    int hist[20]={0}; for(int r=0;r<M;r++) hist[V[r]]++;
    printf("g=%u  V histogram:",g); for(int k=0;k<20;k++) if(hist[k]) printf(" %d:%d",k,hist[k]); printf("\n");
    // positive control: weight of 1 (all coords) and x
    printf("wt(1)=%d wt(x)=%d\n",wt(1),wt(2));
    if(mode==0){
        if(w==2){ int best=0,bc=0; for(int c=0;c<M;c++){ int mn=99; for(int r=0;r<M;r++){int s=V[r]+V[(r+c)%M]; if(s<mn) mn=s;} if(mn>best){best=mn;bc=c;} }
            printf("w=2: max mu = %d (c2=%d)\n",best,bc); }
        if(w==3){ int best=0; long long cnt20=0; vector<int> ord(M); 
            for(int c2=0;c2<M;c2++){
                vector<pair<int,int>> s2(M); for(int r=0;r<M;r++) s2[r]={V[r]+V[(r+c2)%M],r}; sort(s2.begin(),s2.end());
                for(int c3=c2;c3<M;c3++){ int mn=99; for(int i=0;i<M;i++){ if(s2[i].first+2>=mn) break; int s=s2[i].first+V[(s2[i].second+c3)%M]; if(s<mn){ mn=s; if(mn<=best && mn<20) break;} }
                    if(mn>best) {best=mn; printf("  new best %d at (0,%d,%d)\n",best,c2,c3); fflush(stdout);} if(mn>=20) cnt20++; }
            }
            printf("w=3: max mu = %d, #(c2<=c3) with mu>=20: %lld\n",best,cnt20); }
    }
    if(mode==2){ // random restarts + hill climbing to maximize mu for weight w
        unsigned seed=argc>3?atoi(argv[3]):1; int iters=argc>4?atoi(argv[4]):200; mt19937 rng(seed);
        int gbest=0; vector<int> gc;
        auto mu=[&](const vector<int>&c){ int mn=999; for(int r=0;r<M;r++){ int s=0; for(int x:c) s+=V[(r+x)%M]; if(s<mn) mn=s;} return mn; };
        for(int it=0;it<iters;it++){
            vector<int> c(w); c[0]=0; for(int j=1;j<w;j++) c[j]=rng()%M; int cur=mu(c);
            for(int step=0;step<400;step++){ int j=1+rng()%(w-1); int old=c[j]; c[j]=rng()%M; int nv=mu(c); if(nv>=cur) cur=nv; else c[j]=old; }
            if(cur>gbest){ gbest=cur; gc=c; printf("  it %d: mu=%d\n",it,cur); fflush(stdout);} if(gbest>=20) break;
        }
        printf("w=%d: best mu found %d :",w,gbest); for(int x:gc) printf(" %d",x); printf("\n");
    }
    return 0;
}
