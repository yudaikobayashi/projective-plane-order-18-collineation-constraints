// pair Gram pre-filter: rows {0, a, b}, Schur complement w.r.t. row 0, every character
static vector<cd> candX, candY; // per candidate, per character a<NCH
static long long g3rej=0, g3wrong=0;
static void candGramStore(const Cand& c){
    char Ds[64]; for(int d=1;d<p;d++) Ds[d]=disjMates(c.mt,c.mt,d);
    for(int a=0;a<NCH;a++){
        cd x=0, y=HALF;
        for(int d=0;d<p;d++){ if(c.T>>(md(-d))&1) x+=W[a][d]; }      // G_{m0} = sum chi(d) T(-d)
        for(int d=1;d<p;d++){ if(Ds[d]) y+=W[a][d]; }
        candX.push_back(x); candY.push_back(y);
    }
}
static bool gram3(int c1,int c2,const char* D){
    const double eps=1e-7;
    for(int a=0;a<NCH;a++){
        cd x1=candX[(size_t)c1*NCH+a], x2=candX[(size_t)c2*NCH+a];
        double y1=candY[(size_t)c1*NCH+a].real(), y2=candY[(size_t)c2*NCH+a].real();
        cd z=0; for(int d=1;d<p;d++) if(D[d]) z+=W[a][d];         // G_{12} = sum chi(d) D_12(d)
        // vectors: G_ij = <b_i,b_j>; Schur w.r.t. row 0: G_ij - G_i0 G_0j / K
        double s1=y1-norm(x1)/K, s2=y2-norm(x2)/K;
        cd zz=z - x1*conj(x2)/(double)K;
        if(norm(zz) > s1*s2 + eps*(1+s1+s2)) return false;
    }
    return true;
}
