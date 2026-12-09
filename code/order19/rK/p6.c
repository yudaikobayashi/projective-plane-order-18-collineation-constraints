/* p6: stage 2 for r_K = R (R = 4..7), column side.  Same algorithm as o19rK5/p5.c (which it reproduces for R = 4, 5):
   for each projective class h of 17 column points in PG(R-1,3) (gen7 list) and each column signing delta with
   sum delta_j phi_j = 0 (number of minus signs per group of equal points, up to global sign), candidate rows =
   all integer lifts (lemma L) of residues f.phi_j delta_j (f in F3^R \ 0, valid residue type); all 17-cliques with
   pairwise dot 18 (column sum / square pruning, greedy-colouring bound, branching on the uncovered column).
   Differences to p5: R up to 7, vertex arrays dynamic.
   NOA=1 (env P6_NOA=1): only K without type-A words, i.e. no two columns and no two rows anti-congruent mod 3:
     signings constant on each group of equal points, and no edge between rows with V_a = -V_b mod 3.
     [proved: type A word on columns = K e_i + K e_j = 0 mod 3 = anti-congruent columns, same for rows]
   usage: p6 R classfile FROM TO out.txt ALLOW29 MAXMULT
   stdout: one 'cls i signings s cliques c nodes n drop29 d maxmult m nvmax v' line per finished class. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MR 7
#define MAXPP 1093
#define MAXV 65536
#define MAXW (MAXV/64)
static int R, NP, P3; static int PV[MAXPP][MR];
static int colpl[17], ngrp, gs[18], dl[17];
static signed char (*V)[17]; static int nV, nW, nVmax;
static uint64_t *adj; static size_t adjcap=0;
#define ADJ(v) (adj+(size_t)(v)*nW)
static long long nSign, nCliq, nodes, nDrop29; static FILE*fo; static int ALLOW29, MAXMULT, NOA=0, PROG=0, RM=0, LIM=99;
static int vptg[MAXV], *vpt=vptg, rowcnt[MAXPP], fpt[2187]; static uint64_t *ptmask; static size_t ptcap=0;
static int A_ok(int w,int t){ if(w==12) return t==0||t==3; if(w==9) return t==0||t==3||t==6||(ALLOW29&&t==9); return 0; }
static void addrow(const int *v){ if(nV>=MAXV){fprintf(stderr,"MAXV\n");exit(5);} for(int j=0;j<17;j++) V[nV][j]=(signed char)v[j]; nV++; }
static void gen_lifts(const int *base){ int Z[17],nz=0,O[17],no=0,v[17];
  for(int j=0;j<17;j++){ if(base[j]==0) Z[nz++]=j; else if(base[j]==1) O[no++]=j; }
  int w=17-nz,t=w-no; if(!A_ok(w,t)) return;
  if(w==12&&t==0){ for(int a=0;a<nz;a++) for(int b=0;b<no;b++){ memcpy(v,base,sizeof v); v[Z[a]]=3; v[O[b]]=4; addrow(v);} }
  else if(w==12&&t==3){ for(int b=0;b<no;b++){ memcpy(v,base,sizeof v); v[O[b]]=4; addrow(v);} }
  else if(w==9&&t==0){ for(int a=0;a<nz;a++) for(int b=a+1;b<nz;b++) for(int c=b+1;c<nz;c++){ memcpy(v,base,sizeof v); v[Z[a]]=v[Z[b]]=v[Z[c]]=3; addrow(v);} }
  else if(w==9&&t==3){ for(int a=0;a<nz;a++) for(int b=a+1;b<nz;b++){ memcpy(v,base,sizeof v); v[Z[a]]=v[Z[b]]=3; addrow(v);} }
  else if(w==9&&t==6){ for(int a=0;a<nz;a++){ memcpy(v,base,sizeof v); v[Z[a]]=3; addrow(v);} }
  else if(w==9&&t==9){ addrow(base); }
}
static int sel[17]; static signed char selrow[17][17]; static int csum[17], csq[17];
static void emit(void){ int K[17][17]; for(int i=0;i<17;i++) for(int j=0;j<17;j++) K[i][j]=selrow[i][j];
  for(int a=0;a<17;a++) for(int b=0;b<17;b++){ int s=0,t=0; for(int j=0;j<17;j++){ s+=K[a][j]*K[b][j]; t+=K[j][a]*K[j][b]; }
    int want=a==b?36:18; if(s!=want||t!=want){ fprintf(stderr,"VERIFY FAIL\n"); exit(2);} }
  if(!ALLOW29){ for(int j=0;j<17;j++){ int n2=0,n0=0; for(int i=0;i<17;i++){ if(K[i][j]==2) n2++; if(K[i][j]==0) n0++; } if(n2==9&&n0==8){ nDrop29++; return; } } }
  for(int i=0;i<17;i++){ for(int j=0;j<17;j++) fputc('0'+K[i][j],fo); fputc(i<16?',':'\n',fo); } nCliq++; }
static int colorbound(const uint64_t *P, int need){
  uint64_t U[MAXW], Q[MAXW]; memcpy(U,P,8*nW); int colors=0;
  for(;;){ int any=0; for(int w=0;w<nW;w++) if(U[w]){any=1;break;} if(!any) return colors;
    colors++; if(colors>=need) return colors;
    memcpy(Q,U,8*nW);
    for(int w=0;w<nW;w++) while(Q[w]){ int b=__builtin_ctzll(Q[w]); int v=w*64+b; Q[w]&=Q[w]-1; U[w]&=~(1ULL<<b);
      const uint64_t *av=ADJ(v); for(int u=w;u<nW;u++) Q[u]&=~av[u]; } }
}
static int bigc[17];
/* CT=1: exact column-type pruning. Every column of K has one of the types (counts of 0,1,2,3,4):
   (4,3,1^11) = 4,11,0,1,1; (4,2^3,1^8) = 5,8,3,0,1; (3^3,1^9) = 5,9,0,3,0; (3^2,2^3,1^6) = 6,6,3,2,0; (3,2^6,1^3) = 7,3,6,1,0;
   (2^9) = 8,0,9,0,0 (only with ALLOW29).  A partial column must be dominated by some type. */
static int CT=0, NT=5; static const int TY[6][5]={{4,11,0,1,1},{5,8,3,0,1},{5,9,0,3,0},{6,6,3,2,0},{7,3,6,1,0},{8,0,9,0,0}};
static int ccnt[17][5];
static int ct_ok(int v){ for(int j=0;j<17;j++){ int e=V[v][j], c=ccnt[j][e]+1, ok=0; for(int t=0;t<NT;t++){ if(TY[t][e]<c) continue; int dom=1; for(int x=0;x<5;x++){ int need=ccnt[j][x]+(x==e); if(need>TY[t][x]){dom=0;break;} } if(dom){ok=1;break;} } if(!ok) return 0; } return 1; }
/* LOC: at depth LOCD, re-index the candidate set P into a compact local graph (fewer bitset words below). */
static int LOCD=-1, inlocal=0, KC=-1;
static signed char (*Vl)[17]; static uint64_t *adjl; static int *vptl; static size_t adjlcap=0;
static void dfs(int d, const uint64_t *P);
static void dfs_local(int d, const uint64_t *P){
  int L[MAXV], k=0; for(int w=0;w<nW;w++){ uint64_t x=P[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; L[k++]=w*64+b; } }
  int nwl=(k+63)/64; if(nwl==0) nwl=1; size_t need=(size_t)k*nwl; if(need>adjlcap){ free(adjl); adjlcap=need+need/4+64; adjl=malloc(8*adjlcap); }
  memset(adjl,0,8*need);
  for(int a=0;a<k;a++){ memcpy(Vl[a],V[L[a]],17); vptl[a]=vpt[L[a]]; const uint64_t *ga=ADJ(L[a]); uint64_t *la=adjl+(size_t)a*nwl;
    for(int b=0;b<k;b++){ int g=L[b]; if(ga[g>>6]>>(g&63)&1) la[b>>6]|=1ULL<<(b&63); } }
  signed char (*V0)[17]=V; uint64_t *adj0=adj; int nW0=nW; int *vpt0=vpt;
  V=Vl; adj=adjl; nW=nwl; vpt=vptl; inlocal=1;
  uint64_t PL[MAXW]; memset(PL,0,8*nwl); for(int a=0;a<k;a++) PL[a>>6]|=1ULL<<(a&63);
  dfs(d,PL);
  V=V0; adj=adj0; nW=nW0; vpt=vpt0; inlocal=0;
}
static void dfs(int d, const uint64_t *P){
  if(d==LOCD && !inlocal){ dfs_local(d,P); return; }
  nodes++;
  if(d==17){ emit(); return; }
  uint64_t F[MAXW], Bset[MAXW], NP_[MAXW]; int cnt=0; int rem=16-d;
  for(int w=0;w<nW;w++){ uint64_t x=P[w], keep=0; while(x){ int b=__builtin_ctzll(x); x&=x-1; int v=w*64+b; int ok=1;
      for(int j=0;j<17;j++){ int s=csum[j]+V[v][j], q=csq[j]+V[v][j]*V[v][j]; if(s>18||q>36||18-s>4*rem||36-q>16*rem){ok=0;break;} }
      if(ok&&CT&&!ct_ok(v)) ok=0;
      if(ok){ keep|=1ULL<<b; cnt++; } } F[w]=keep; }
  if(cnt<17-d) return;
  if(d<=KC){ int need=16-d, ch=1; while(ch){ ch=0; for(int w=0;w<nW;w++){ uint64_t x=F[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int v=w*64+b; const uint64_t *av=ADJ(v); int dg=0; for(int u=0;u<nW;u++) dg+=__builtin_popcountll(F[u]&av[u]); if(dg<need){ F[w]&=~(1ULL<<b); cnt--; ch=1; } } } if(cnt<17-d) return; } }
  if(colorbound(F,17-d)<17-d) return;
  int bestj=-1, bestc=1<<30;
  for(int j=0;j<17;j++) if(!bigc[j]){ int c=0; for(int w=0;w<nW;w++){ uint64_t x=F[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; if(V[w*64+b][j]>=3) c++; } }
      if(c<bestc){bestc=c;bestj=j;} if(c==0) return; }
  if(bestj>=0){ for(int w=0;w<nW;w++){ uint64_t x=F[w],k=0; while(x){ int b=__builtin_ctzll(x); x&=x-1; if(V[w*64+b][bestj]>=3) k|=1ULL<<b; } Bset[w]=k; } }
  else memcpy(Bset,F,8*nW);
  for(int w=0;w<nW;w++){ uint64_t x=Bset[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int v=w*64+b;
      for(int j=0;j<17;j++){ csum[j]+=V[v][j]; csq[j]+=V[v][j]*V[v][j]; if(V[v][j]>=3) bigc[j]++; ccnt[j][V[v][j]]++; }
      const uint64_t *av=ADJ(v); for(int u=0;u<nW;u++) NP_[u]=F[u]&av[u];
      int pt=vpt[v]; rowcnt[pt]++; if(RM && rowcnt[pt]>=LIM){ const uint64_t *pm=ptmask+(size_t)pt*nW; for(int u=0;u<nW;u++) NP_[u]&=~pm[u]; }
      sel[d]=v; memcpy(selrow[d],V[v],17); dfs(d+1,NP_); rowcnt[pt]--;
      for(int j=0;j<17;j++){ csum[j]-=V[v][j]; csq[j]-=V[v][j]*V[v][j]; if(V[v][j]>=3) bigc[j]--; ccnt[j][V[v][j]]--; }
      F[w]&=~(1ULL<<b); } }
}
static int ORD=0; static int COUNTONLY=0, NVONLY=0; static double nvsum=0, nvsq=0;
static void process_sign(void){
  nSign++; nV=0; if(COUNTONLY) return;
  for(int c=1;c<P3;c++){ int f[MR],t=c; for(int k=0;k<R;k++){f[k]=t%3;t/=3;} int base[17];
    for(int j=0;j<17;j++){ int d=0; for(int k=0;k<R;k++) d+=f[k]*PV[colpl[j]][k]; base[j]=((d*dl[j])%3+3)%3; }
    int v0=nV; gen_lifts(base); for(int v=v0;v<nV;v++) vpt[v]=fpt[c]; }
  if(nV>nVmax) nVmax=nV; if(NVONLY){ printf("nv %d\n",nV); return; }
  nW=(nV+63)/64; if(nW==0) return;
  size_t need=(size_t)nV*nW; if(need>adjcap){ free(adj); adjcap=need+need/4; adj=malloc(8*adjcap); if(!adj){fprintf(stderr,"OOM\n");exit(6);} }
  memset(adj,0,8*need);
  for(int a=0;a<nV;a++) for(int b=a+1;b<nV;b++){ int s=0; for(int j=0;j<17;j++) s+=V[a][j]*V[b][j];
      if(s!=18) continue;
      if(NOA){ int anti=1; for(int j=0;j<17;j++) if(((V[a][j]+V[b][j])%3)!=0){anti=0;break;} if(anti) continue; }
      ADJ(a)[b>>6]|=1ULL<<(b&63); ADJ(b)[a>>6]|=1ULL<<(a&63); }
  if(ORD){ /* reorder vertices by degree (ORD=1 descending, 2 ascending) and rebuild adjacency; the clique set is unchanged */
    static int deg[MAXV], perm[MAXV], vpt2[MAXV]; static signed char V2[MAXV][17];
    for(int a=0;a<nV;a++){ int dg=0; for(int u=0;u<nW;u++) dg+=__builtin_popcountll(ADJ(a)[u]); deg[a]=dg; perm[a]=a; }
    for(int i=1;i<nV;i++){ int x=perm[i], j=i; while(j>0 && (ORD==1 ? deg[perm[j-1]]<deg[x] : deg[perm[j-1]]>deg[x])){ perm[j]=perm[j-1]; j--; } perm[j]=x; }
    for(int a=0;a<nV;a++){ memcpy(V2[a],V[perm[a]],17); vpt2[a]=vpt[perm[a]]; }
    for(int a=0;a<nV;a++){ memcpy(V[a],V2[a],17); vpt[a]=vpt2[a]; }
    memset(adj,0,8*need);
    for(int a=0;a<nV;a++) for(int b=a+1;b<nV;b++){ int s=0; for(int j=0;j<17;j++) s+=V[a][j]*V[b][j];
      if(s!=18) continue;
      if(NOA){ int anti=1; for(int j=0;j<17;j++) if(((V[a][j]+V[b][j])%3)!=0){anti=0;break;} if(anti) continue; }
      ADJ(a)[b>>6]|=1ULL<<(b&63); ADJ(b)[a>>6]|=1ULL<<(a&63); } }
  if((size_t)NP*nW>ptcap){ free(ptmask); ptcap=(size_t)NP*nW; ptmask=malloc(8*ptcap); }
  memset(ptmask,0,8*(size_t)NP*nW); for(int a=0;a<nV;a++) ptmask[(size_t)vpt[a]*nW+(a>>6)]|=1ULL<<(a&63);
  memset(rowcnt,0,sizeof rowcnt);
  uint64_t P[MAXW]; memset(P,0,8*nW); for(int a=0;a<nV;a++) P[a>>6]|=1ULL<<(a&63);
  memset(csum,0,sizeof csum); memset(csq,0,sizeof csq); memset(bigc,0,sizeof bigc); memset(ccnt,0,sizeof ccnt); long long n0=nodes, c0=nCliq; dfs(0,P);
  if(PROG){ fprintf(stderr,"sign %lld nV %d nodes %lld cliq %lld\n",nSign,nV,nodes-n0,nCliq-c0); fflush(stderr); }
}
static int kk[17];
/* AUT (env P6_AUT=file from 'gen7 a'): signings are first collected, then merged into orbits under the sampled
   automorphisms A of the column multiset (A phi_g = eps_g phi_{pi(g)}: k'_{pi(g)} = k_g or n_g - k_g), and only the
   first signing of each orbit is searched.  [proved] the K of a signing and of its image differ by a column
   permutation (rows f -> A^-T f), so no class is lost; any subset of Aut is safe (orbits only get finer). */
#define MAXSL 200000
static int AUTF=0, SL[MAXSL][17], nSL, uf[MAXSL], nAutC, autpi[64][17], auteps[64][17]; static long long nOrb;
static int ufind(int x){ while(uf[x]!=x){ uf[x]=uf[uf[x]]; x=uf[x]; } return x; }
static void normk(int *k){ for(int u=0;u<ngrp;u++){ int n=gs[u+1]-gs[u]; if(k[u]<n-k[u]) return; if(k[u]>n-k[u]) break; if(u==ngrp-1) return; }
  for(int u=0;u<ngrp;u++) k[u]=(gs[u+1]-gs[u])-k[u]; }
static int cmpk(const void*a,const void*b){ return memcmp(a,b,sizeof(int)*17); }

static void signs(int g,int *acc){
  if(g==ngrp){ for(int q=0;q<R;q++) if(acc[q]) return;
    for(int u=0;u<ngrp;u++){ int n=gs[u+1]-gs[u]; if(kk[u]<n-kk[u]) break; if(kk[u]>n-kk[u]) return; }
    if(AUTF){ if(nSL>=MAXSL){ fprintf(stderr,"MAXSL\n"); exit(13);} memcpy(SL[nSL++],kk,sizeof kk); return; }
    process_sign(); return; }
  int s=gs[g],e=gs[g+1],n=e-s;
  for(int k=0;k<=n;k++){ if(NOA && k!=0 && k!=n) continue;
    kk[g]=k; for(int r=s;r<e;r++) dl[r]=(r-s<k)?-1:1; int coef=((n-2*k)%3+3)%3; int na[MR]; for(int q=0;q<R;q++) na[q]=(acc[q]+coef*PV[colpl[s]][q])%3; signs(g+1,na); }
}
int main(int argc,char**argv){
  R=atoi(argv[1]); P3=1; for(int i=0;i<R;i++) P3*=3; NP=0;
  for(int c=1;c<P3;c++){ int v[MR]={0},t=c; for(int i=0;i<R;i++){v[i]=t%3;t/=3;} int f=0; for(int i=0;i<R;i++) if(v[i]){f=v[i];break;} if(f==1){ memcpy(PV[NP],v,sizeof v); NP++; } }
  V=malloc(sizeof(*V)*MAXV);
  FILE*fi=fopen(argv[2],"r"); int from=atoi(argv[3]),to=atoi(argv[4]); fo=fopen(argv[5],"a"); ALLOW29=atoi(argv[6]); NT=ALLOW29?6:5; MAXMULT=atoi(argv[7]);
  if(getenv("P6_NOA")&&atoi(getenv("P6_NOA"))) NOA=1;
  if(getenv("P6_PROG")) PROG=1;
  FILE*fa=NULL; if(getenv("P6_AUT")){ AUTF=1; fa=fopen(getenv("P6_AUT"),"r"); if(!fa){ fprintf(stderr,"no aut file\n"); exit(17);} }
  if(getenv("P6_LOC")) LOCD=atoi(getenv("P6_LOC"));
  if(getenv("P6_KC")) KC=atoi(getenv("P6_KC"));
  Vl=malloc(sizeof(*Vl)*MAXV); vptl=malloc(sizeof(int)*MAXV);
  if(getenv("P6_COUNT")) COUNTONLY=1;
  if(getenv("P6_NVONLY")) NVONLY=1;
  if(getenv("P6_ORD")) ORD=atoi(getenv("P6_ORD"));
  if(getenv("P6_CT")&&atoi(getenv("P6_CT"))) CT=1;
  if(getenv("P6_RM")&&atoi(getenv("P6_RM"))) RM=1;
  if(RM&&LOCD>0){ fprintf(stderr,"RM needs P6_LOC=-1\n"); exit(7); }
  for(int c=1;c<P3;c++){ int v[MR],t=c; for(int i=0;i<R;i++){v[i]=t%3;t/=3;} int f=0; for(int i=0;i<R;i++) if(v[i]){f=v[i];break;}
    for(int i=0;i<R;i++) v[i]=(v[i]*f)%3; int id=-1; for(int p=0;p<NP;p++){ int e=1; for(int i=0;i<R;i++) if(PV[p][i]!=v[i]){e=0;break;} if(e){id=p;break;} } fpt[c]=id; }
  static char line[16384]; int cls=0;
  static char al[1<<16];
  while(fgets(line,sizeof line,fi)){ if(line[0]=='#') continue;
    if(AUTF && !fgets(al,sizeof al,fa)){ fprintf(stderr,"aut file short\n"); exit(14);}   /* one aut line per class line */
    if(cls<from||cls>=to){cls++;continue;}
    char*q=line; static int h[MAXPP]; for(int p=0;p<NP;p++){ h[p]=strtol(q,&q,10); if(*q==',') q++; }
    int c=0, mx=0; ngrp=0; for(int p=0;p<NP;p++) if(h[p]){ if(h[p]>mx) mx=h[p]; gs[ngrp++]=c; for(int k=0;k<h[p];k++) colpl[c++]=p; } gs[ngrp]=17;
    if(c!=17){ fprintf(stderr,"bad class line\n"); exit(3); }
    nSign=nCliq=nodes=nDrop29=0; nVmax=0; LIM=mx;
    nOrb=0;
    if(AUTF){ char*ap=al; long st=strtol(ap,&ap,10); int na=strtol(ap,&ap,10); (void)st; nAutC=0;
      int gofp[MAXPP]; for(int p=0;p<NP;p++) gofp[p]=-1; for(int g=0;g<ngrp;g++) gofp[colpl[gs[g]]]=g;
      for(int a=0;a<na;a++){ while(*ap==' ') ap++; int A[MR][MR]; for(int i=0;i<R;i++) for(int j=0;j<R;j++) A[i][j]=*ap++-'0';
        if(nAutC>=64) continue;
        for(int g=0;g<ngrp;g++){ int w[MR],p=colpl[gs[g]]; for(int i=0;i<R;i++){ int t=0; for(int j=0;j<R;j++) t+=A[i][j]*PV[p][j]; w[i]=t%3; }
          int f=0; for(int i=0;i<R;i++) if(w[i]){f=w[i];break;} int v[MR]; for(int i=0;i<R;i++) v[i]=(w[i]*f)%3;
          int q2=-1; for(int pp=0;pp<NP;pp++){ int e=1; for(int i=0;i<R;i++) if(PV[pp][i]!=v[i]){e=0;break;} if(e){q2=pp;break;} }
          if(q2<0||gofp[q2]<0||gs[gofp[q2]+1]-gs[gofp[q2]]!=gs[g+1]-gs[g]){ fprintf(stderr,"bad aut cls %d\n",cls); exit(15);}
          autpi[nAutC][g]=gofp[q2]; auteps[nAutC][g]=(f==1)?1:-1; }
        nAutC++; } }
    if(mx<=MAXMULT){ int a0[MR]={0}; nSL=0; signs(0,a0);
      if(AUTF){ for(int i=0;i<nSL;i++) for(int u=ngrp;u<17;u++) SL[i][u]=0;
        qsort(SL,nSL,sizeof SL[0],cmpk); for(int i=0;i<nSL;i++) uf[i]=i;
        for(int i=0;i<nSL;i++) for(int a=0;a<nAutC;a++){ int k2[17]={0}; for(int g=0;g<ngrp;g++){ int n=gs[g+1]-gs[g]; k2[autpi[a][g]] = auteps[a][g]==1 ? SL[i][g] : n-SL[i][g]; }
          normk(k2); int *hit=bsearch(k2,SL,nSL,sizeof SL[0],cmpk); if(!hit){ fprintf(stderr,"image signing missing cls %d\n",cls); exit(16);}
          int j=(int)((hit-&SL[0][0])/17); int ri=ufind(i), rj=ufind(j); if(ri!=rj){ if(ri<rj) uf[rj]=ri; else uf[ri]=rj; } }
        long long tot=nSL; nSign=0;
        for(int i=0;i<nSL;i++) if(ufind(i)==i){ nOrb++; memcpy(kk,SL[i],sizeof kk); for(int g=0;g<ngrp;g++) for(int r=gs[g];r<gs[g+1];r++) dl[r]=(r-gs[g]<kk[g])?-1:1; process_sign(); }
        nSign=tot; } }
    printf("cls %d signings %lld cliques %lld nodes %lld drop29 %lld maxmult %d nvmax %d noa %d rm %d orbits %lld\n",cls,nSign,nCliq,nodes,nDrop29,mx,nVmax,NOA,RM,nOrb); fflush(stdout); fflush(fo); cls++; }
  fclose(fo); return 0; }
