/* gen: classify multisets of N points of PG(R-1,3) with sum m_p v_p v_p^T = 0 (mod 3) that span, up to PGL(R,3).
   Method (projection from a point of maximal multiplicity m): with Q = e_R of multiplicity m, the other points are
   (d_j, g_j) where d = projection = a Gram-0 spanning multiset of N-m points of PG(R-2,3) (a class from the (R-1) list,
   up to PGL(R-1,3) acting on the first R-1 coordinates), and g in D^perp with g.g + m = 0, taken mod rowspace(D)
   (shears x_R += lambda.x).  Every class arises (take Q of max multiplicity); we only keep C whose max mult is m.
   Canonical form: individualization over ordered bases chosen by isomorphism-invariant scores + all 2^(R-1)
   diagonals; lexicographically smallest image; |Stab| = number of (basis, diagonal) attaining it.
   usage: gen R N outfile [mlo mhi dlo dhi]   (reads cls_R{R-1}_N{N-m}.txt; R=1 handled directly)
   output lines: m_0,...,m_{NP-1} stab      (+ final line "# done ..." when the run completed) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXP 121
static int R, NP, P3;
static int PV[MAXP][5], vidx[243];
static unsigned char dotz[MAXP][MAXP];   /* 1 if p.q == 0 */
static int enc(const int *v){ int c=0,pw=1; for(int i=0;i<R;i++){ c+=(((v[i]%3)+3)%3)*pw; pw*=3; } return c; }
static int nidx(const int *v){ /* projective index of nonzero vector */ return vidx[enc(v)]; }
static void init(int r){ R=r; P3=1; for(int i=0;i<R;i++) P3*=3; NP=0;
  for(int c=0;c<243;c++) vidx[c]=-1;
  for(int c=1;c<P3;c++){ int v[5],t=c; for(int i=0;i<R;i++){v[i]=t%3;t/=3;} int f=0; for(int i=0;i<R;i++) if(v[i]){f=v[i];break;}
    if(f==1){ memcpy(PV[NP],v,sizeof v); NP++; } }
  for(int p=0;p<NP;p++){ int w[5]; vidx[enc(PV[p])]=p; for(int i=0;i<R;i++) w[i]=(3-PV[p][i])%3; vidx[enc(w)]=p; }
  for(int a=0;a<NP;a++) for(int b=0;b<NP;b++){ int d=0; for(int i=0;i<R;i++) d+=PV[a][i]*PV[b][i]; dotz[a][b]=(d%3==0); } }
static uint64_t mix(uint64_t x){ x^=x>>31; x*=0x7fb5d329728ea185ULL; x^=x>>27; x*=0x81dadef4bc2dd44dULL; x^=x>>33; return x; }
/* ---------------- canonical form ---------------- */
static int S[MAXP], nS; static const unsigned char *MM; static uint64_t key[MAXP];
static unsigned char best[MAXP]; static long cnt; static int first;
static int bs[5];
static int spanv[6][243], nspan[6];   /* vectors (codes) of span(b_0..b_{k-1}) */
static int invR(int B[5][5], int Ri[5][5]){ int a[5][10]; for(int i=0;i<R;i++) for(int j=0;j<2*R;j++) a[i][j]= j<R?B[i][j]%3:(i==j-R);
  for(int c=0;c<R;c++){ int p=-1; for(int i=c;i<R;i++) if(a[i][c]){p=i;break;} if(p<0) return 0;
    for(int j=0;j<2*R;j++){int t=a[p][j];a[p][j]=a[c][j];a[c][j]=t;}
    int iv=a[c][c]; for(int j=0;j<2*R;j++) a[c][j]=(a[c][j]*iv)%3;
    for(int i=0;i<R;i++) if(i!=c&&a[i][c]){int f=a[i][c]; for(int j=0;j<2*R;j++) a[i][j]=((a[i][j]-f*a[c][j])%3+3)%3;} }
  for(int i=0;i<R;i++) for(int j=0;j<R;j++) Ri[i][j]=a[i][j+R]; return 1; }
static int addcode(int c1,int c2,int k){ /* c1 + k*c2 */ int c=0,pw=1; for(int i=0;i<R;i++){ c+=((c1%3+k*(c2%3))%3)*pw; c1/=3;c2/=3;pw*=3;} return c; }
static void leafbasis(void){
  int B[5][5],Bi[5][5]; for(int i=0;i<R;i++) for(int j=0;j<R;j++) B[i][j]=PV[bs[j]][i];
  if(!invR(B,Bi)){ fprintf(stderr,"singular\n"); exit(1); }
  int W0[MAXP][5]; for(int s=0;s<nS;s++){ int p=S[s]; for(int i=0;i<R;i++){ int t=0; for(int j=0;j<R;j++) t+=Bi[i][j]*PV[p][j]; W0[s][i]=t%3; } }
  unsigned char img[MAXP];
  for(int d=0; d<(1<<(R-1)); d++){ memset(img,0,NP);
    for(int s=0;s<nS;s++){ int w[5]; w[0]=W0[s][0]; for(int i=1;i<R;i++) w[i]=((d>>(i-1))&1)?(2*W0[s][i])%3:W0[s][i]; img[nidx(w)]=MM[S[s]]; }
    int c= first?-1:memcmp(img,best,NP);
    if(c<0){ memcpy(best,img,NP); cnt=1; first=0; } else if(c==0) cnt++; }
}
static void path(int k){
  if(k==R){ leafbasis(); return; }
  /* membership of support points in current span */
  static unsigned char inspan[6][MAXP]; memset(inspan[k],0,NP); for(int t=0;t<nspan[k];t++){ int c=spanv[k][t]; if(c) inspan[k][vidx[c]]=1; }
  uint64_t val[MAXP], bv=0; int have=0;
  for(int s=0;s<nS;s++){ int p=S[s]; if(inspan[k][p]) continue;
    /* invariant score: key(p), mass of span(b,p), masses of lines <b_i,p> in order */
    int pc=enc(PV[p]); long mass=0;
    for(int t=0;t<nspan[k];t++) for(int a=1;a<=2;a++){ int c=addcode(spanv[k][t],pc,a); /* nonzero */ mass+=MM[vidx[c]]; }
    for(int t=0;t<nspan[k];t++){ int c=spanv[k][t]; if(c) mass+=MM[vidx[c]]; }
    uint64_t h=mix(key[p]^((uint64_t)mass<<40));
    for(int i=0;i<k;i++){ int bc=enc(PV[bs[i]]); int lm=MM[vidx[addcode(bc,pc,1)]]+MM[vidx[addcode(bc,pc,2)]]; h=mix(h+(uint64_t)lm*0x9e3779b97f4a7c15ULL+i); }
    val[s]=h; if(!have||h>bv){bv=h;have=1;} }
  for(int s=0;s<nS;s++){ int p=S[s]; if(inspan[k][p]) continue; if(val[s]!=bv) continue;
    bs[k]=p; int pc=enc(PV[p]); nspan[k+1]=0;
    for(int t=0;t<nspan[k];t++) for(int a=0;a<3;a++) spanv[k+1][nspan[k+1]++]=addcode(spanv[k][t],pc,a);
    path(k+1); }
}
static long canon(const unsigned char *mm, unsigned char *out){
  MM=mm; nS=0; for(int p=0;p<NP;p++) if(mm[p]) S[nS++]=p;
  /* hyperplane sums and refined point keys */
  int sH[MAXP]; for(int h=0;h<NP;h++){ int t=0; for(int s=0;s<nS;s++) if(dotz[h][S[s]]) t+=mm[S[s]]; sH[h]=t; }
  for(int s=0;s<nS;s++){ int p=S[s]; uint64_t h=0; for(int H=0;H<NP;H++) if(dotz[H][p]) h+=mix((uint64_t)sH[H]+77); key[p]=mix(h^((uint64_t)mm[p]<<56)); }
  for(int round=0;round<2;round++){
    uint64_t hH[MAXP]; for(int H=0;H<NP;H++){ uint64_t t=0; for(int s=0;s<nS;s++) if(dotz[H][S[s]]) t+=mix(key[S[s]]); hH[H]=mix(t^((uint64_t)sH[H]<<50)); }
    uint64_t nk[MAXP]; for(int s=0;s<nS;s++){ int p=S[s]; uint64_t t=0; for(int H=0;H<NP;H++) if(dotz[H][p]) t+=hH[H]; nk[p]=mix(t^key[p]); }
    for(int s=0;s<nS;s++) key[S[s]]=nk[S[s]]; }
  first=1; cnt=0; nspan[0]=1; spanv[0][0]=0; path(0);
  memcpy(out,best,NP); return cnt; }
/* ---------------- hash set ---------------- */
#define HS (1<<20)
static unsigned char (*tab)[MAXP]; static long *tst; static char *used; static long ncls=0;
static int insert(const unsigned char *c,long st){ uint64_t h=1469598103934665603ULL; for(int i=0;i<NP;i++){h^=c[i];h*=1099511628211ULL;}
  size_t i=h&(HS-1); while(used[i]){ if(!memcmp(tab[i],c,NP)){ if(tst[i]!=st){fprintf(stderr,"STAB MISMATCH\n");exit(3);} return 0;} i=(i+1)&(HS-1); }
  used[i]=1; memcpy(tab[i],c,NP); tst[i]=st; ncls++; return 1; }
/* ---------------- generation ---------------- */
static long long ncand=0, ncanon=0;
static int readline_mult(FILE*f,int np,int *mult){ char line[1024]; if(!fgets(line,sizeof line,f)) return 0; if(line[0]=='#') return readline_mult(f,np,mult);
  char*q=line; for(int p=0;p<np;p++){ mult[p]=strtol(q,&q,10); if(*q==',') q++; } return 1; }
int main(int argc,char**argv){
  if(argv[1][0]=='c'){ /* canon mode: gen c R infile outfile  (lines of NP mults in this program's point order) */
    int rr=atoi(argv[2]); init(rr); FILE*fi=fopen(argv[3],"r"),*fo2=fopen(argv[4],"w"); int mult[MAXP];
    while(readline_mult(fi,NP,mult)){ unsigned char mm[MAXP],c[MAXP]; for(int p=0;p<NP;p++) mm[p]=mult[p]; long st=canon(mm,c);
      for(int p=0;p<NP;p++) fprintf(fo2,"%d%s",c[p],p<NP-1?",":""); fprintf(fo2," %ld\n",st); }
    fclose(fo2); return 0; }
  int r=atoi(argv[1]), N=atoi(argv[2]); const char*outf=argv[3];
  int mlo=1,mhi=N, dlo=0, dhi=1<<30; if(argc>=8){ mlo=atoi(argv[4]); mhi=atoi(argv[5]); dlo=atoi(argv[6]); dhi=atoi(argv[7]); }
  tab=malloc((size_t)HS*MAXP); tst=malloc(sizeof(long)*HS); used=calloc(HS,1);
  if(r==1){ init(1); if(N%3==0){ unsigned char m[MAXP]={0}; m[0]=N; unsigned char c[MAXP]; long st=canon(m,c); insert(c,st);} }
  else {
    /* lower-dimensional point table */
    init(r-1); int NPl=NP; int PVl[MAXP][5]; memcpy(PVl,PV,sizeof PV);
    init(r);
    int eR[5]={0,0,0,0,0}; eR[R-1]=1; int qidx=nidx(eR);
    for(int m=mlo;m<=mhi&&m<N;m++){
      int L=N-m; if(L<2*(R-1)) continue;
      char fn[256]; sprintf(fn,"cls_R%d_N%d.txt",R-1,L); FILE*f=fopen(fn,"r"); if(!f){ fprintf(stderr,"missing %s\n",fn); exit(4);}
      int mult[MAXP]; int di=0;
      while(readline_mult(f,NPl,mult)){
        if(di<dlo||di>=dhi){ di++; continue; }
        int d[17][5]; int nd=0; for(int p=0;p<NPl;p++) for(int k=0;k<mult[p];k++){ memcpy(d[nd],PVl[p],sizeof d[nd]); nd++; }
        if(nd!=L){ fprintf(stderr,"bad size\n"); exit(5); }
        /* basis of D^perp: rows of G (R-1 x L) first, then nullspace vectors; reduce to get complement */
        int G[5][17]; for(int i=0;i<R-1;i++) for(int j=0;j<L;j++) G[i][j]=d[j][i];
        /* nullspace of G */
        int A[5][17]; memcpy(A,G,sizeof A); int piv[5],rk=0;
        for(int c=0;c<L&&rk<R-1;c++){ int p=-1; for(int i=rk;i<R-1;i++) if(A[i][c]%3){p=i;break;} if(p<0) continue;
          for(int j=0;j<L;j++){int t=A[p][j];A[p][j]=A[rk][j];A[rk][j]=t;} int iv=A[rk][c]%3; for(int j=0;j<L;j++) A[rk][j]=(A[rk][j]*iv)%3;
          for(int i=0;i<R-1;i++) if(i!=rk&&A[i][c]%3){int f2=A[i][c]%3; for(int j=0;j<L;j++) A[i][j]=((A[i][j]-f2*A[rk][j])%3+3)%3;} piv[rk++]=c; }
        if(rk!=R-1){ fprintf(stderr,"D not spanning\n"); exit(6);}
        int isp[17]={0}; for(int i=0;i<rk;i++) isp[piv[i]]=1;
        int NS[17][17], nn=0; for(int c=0;c<L;c++) if(!isp[c]){ int v[17]={0}; v[c]=1; for(int i=0;i<rk;i++) v[piv[i]]=(3-A[i][c])%3; memcpy(NS[nn++],v,sizeof v); }
        /* echelon with G rows first, keep nullspace vectors independent of span so far */
        int E[17][17], ne=0, ep[17]; int comp[17][17], nc=0;
        int cand[17+5][17], ncd=0; for(int i=0;i<R-1;i++){ for(int j=0;j<L;j++) cand[ncd][j]=G[i][j]%3; ncd++; } for(int i=0;i<nn;i++){ memcpy(cand[ncd],NS[i],sizeof NS[i]); ncd++; }
        for(int t=0;t<ncd;t++){ int v[17]; memcpy(v,cand[t],sizeof v);
          for(int e=0;e<ne;e++){ int c=ep[e]; if(v[c]){ int f2=v[c]; for(int j=0;j<L;j++) v[j]=((v[j]-f2*E[e][j])%3+3)%3; } }
          int c=-1; for(int j=0;j<L;j++) if(v[j]){c=j;break;} if(c<0){ if(t<R-1){fprintf(stderr,"G dependent\n");exit(7);} continue; }
          int iv=v[c]; for(int j=0;j<L;j++) v[j]=(v[j]*iv)%3;
          for(int e=0;e<ne;e++) if(E[e][c]){ int f2=E[e][c]; for(int j=0;j<L;j++) E[e][j]=((E[e][j]-f2*v[j])%3+3)%3; }
          memcpy(E[ne],v,sizeof v); ep[ne]=c; ne++; if(t>=R-1){ memcpy(comp[nc++],cand[t],sizeof cand[t]); } }
        /* check self-orthogonality of D */
        for(int i=0;i<R-1;i++) for(int k=0;k<R-1;k++){ int s=0; for(int j=0;j<L;j++) s+=G[i][j]*G[k][j]; if(s%3){fprintf(stderr,"D not Gram0\n");exit(8);} }
        long ncomb=1; for(int i=0;i<nc;i++) ncomb*=3;
        for(long cmb=0;cmb<ncomb;cmb++){ int g[17]={0}; long t=cmb; for(int i=0;i<nc;i++){ int a=t%3; t/=3; if(a) for(int j=0;j<L;j++) g[j]=(g[j]+a*comp[i][j])%3; }
          int gg=m; for(int j=0;j<L;j++) gg+=g[j]*g[j]; if(gg%3) continue;
          ncand++;
          unsigned char mm[MAXP]; memset(mm,0,NP); mm[qidx]=m; int ok=1;
          for(int j=0;j<L;j++){ int v[5]; for(int i=0;i<R-1;i++) v[i]=d[j][i]; v[R-1]=g[j]; int p=nidx(v); if(++mm[p]>m){ ok=0; break; } }
          if(!ok) continue;
          ncanon++; unsigned char c[MAXP]; long st=canon(mm,c); insert(c,st); }
        di++; }
      fclose(f); }
  }
  FILE*fo=fopen(outf,"w"); double orb=0; long long pgl=1; for(int i=0;i<R;i++){ long long a=1; for(int k=0;k<R;k++) a*=3; long long b=1; for(int k=0;k<i;k++) b*=3; pgl*=(a-b);} pgl/=2;
  for(size_t i=0;i<HS;i++) if(used[i]){ for(int p=0;p<NP;p++) fprintf(fo,"%d%s",tab[i][p],p<NP-1?",":""); fprintf(fo," %ld\n",tst[i]); orb+=(double)pgl/tst[i]; }
  fprintf(fo,"# done R %d N %d m %d-%d d %d-%d cand %lld canon %lld classes %ld orbitsum %.0f\n",R,N,mlo,mhi,dlo,dhi,ncand,ncanon,ncls,orb);
  fclose(fo); printf("R %d N %d classes %ld orbitsum %.0f cand %lld canon %lld\n",R,N,ncls,orb,ncand,ncanon); return 0; }
