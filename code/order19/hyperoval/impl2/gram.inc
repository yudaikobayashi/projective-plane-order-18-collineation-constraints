// ---- Gram (Fourier) necessary condition ----
// For each character chi_a (a=0..(p-1)/2): G(chi) = [sum_d chi(d) D_ij(d)]_{i,j=0..m} must be Hermitian PSD of rank <= K,
// where D_00 = K*[d=0], D_0i(d)=T_i(d), D_i0(d)=T_i(-d), D_ij(d) = [M_i cap (M_j+d) empty, d!=0], D_ii(0)=|T_i|.
typedef complex<double> cd;
static int NCH;
static cd W[64][64];               // W[a][d] = omega^{a d}
static cd GC[32][32][32];          // GC[a][i][l] coordinates
static int GR[32][32];             // GR[level][a] rank after adding index level
static int GB[32][32];             // GB[a][l] basis index for dimension l
static long long gramFail=0;
static void gramInit(){
    NCH=(p-1)/2+1;
    for(int a=0;a<p;a++)for(int d=0;d<p;d++){ double th=2*3.14159265358979323846*(double)((a*d)%p)/p; W[a][d]=cd(cos(th),sin(th)); }
    for(int a=0;a<NCH;a++){ GC[a][0][0]=cd(sqrt((double)K),0); GR[0][a]=1; GB[a][0]=0; }
}
// D rows for new index m: Dm[j][d] for j<=m
static bool gramAdd(int m, const vector<vector<int>>& Dm){
    const double eps=1e-7;
    for(int a=0;a<NCH;a++){
        int r=GR[m-1][a];
        cd g[32];
        for(int j=0;j<=m;j++){ cd s=0; for(int d=0;d<p;d++) if(Dm[j][d]) s+=(double)Dm[j][d]*W[a][d]; g[j]=s; }
        cd* c=GC[a][m];
        for(int l=0;l<r;l++){
            int b=GB[a][l]; cd s=g[b];
            for(int q=0;q<l;q++) s-=conj(c[q])*GC[a][b][q];
            c[l]=conj(s/GC[a][b][l]);
        }
        double res=g[m].real(); for(int l=0;l<r;l++) res-=norm(c[l]);
        if(res< -eps){ gramFail++; return false; }
        for(int j=0;j<m;j++){ cd s=0; for(int l=0;l<r;l++) s+=conj(c[l])*GC[a][j][l]; if(abs(s-g[j])>eps*8){ gramFail++; return false; } }
        if(res>eps){ if(r+1>K){ gramFail++; return false; } c[r]=cd(sqrt(res),0); GB[a][r]=m; for(int j=0;j<m;j++) GC[a][j][r]=0; r++; }
        GR[m][a]=r;
    }
    return true;
}
