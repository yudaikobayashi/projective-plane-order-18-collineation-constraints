/* p5: stage 2 for r_K = R (R = 4 or 5), column side (generalizes o19rK/p3.c).
   For each projective class h of 17 column points in PG(R-1,3) (gen.c list, sorted) and each column signing delta
   with sum delta_j phi_j = 0 (number of minus signs per group of equal points, up to global sign),
   candidate rows = all integer lifts (lemma L) of residues f.phi_j delta_j (f in F3^R \ 0, valid residue type),
   find all 17-cliques with pairwise dot 18 (column sums/squares pruning, greedy-colouring bound).
   Every K with K mod 3 = X Phi^T (Phi of class h) arises.
   flags: ALLOW29 = 1 allows (2^9) rows/cols (for the r=4 cross-check); 0 = only (2^9)-free K (rows pruned, cols checked).
   MAXMULT: skip classes with a point of multiplicity > MAXMULT (lemma Cong/Anti: 7 for (2^9)-free).
   usage: p5 R classfile FROM TO out.txt ALLOW29 MAXMULT
   stdout: one 'cls i signings s cliques c nodes n' line per finished class. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXV 16384
#define MAXW (MAXV/64)
static int R, NP, P3; static int PV[121][5];
static int colpl[17], ngrp, gs[18], dl[17];
static signed char V[MAXV][17]; static int nV, nW;
static uint64_t (*adj)[MAXW];
static long long nSign, nCliq, nodes, nDrop29; static FILE*fo; static int ALLOW29, MAXMULT;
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
static int sel[17]; static int csum[17], csq[17];
static void emit(void){ int K[17][17]; for(int i=0;i<17;i++) for(int j=0;j<17;j++) K[i][j]=V[sel[i]][j];
  for(int a=0;a<17;a++) for(int b=0;b<17;b++){ int s=0,t=0; for(int j=0;j<17;j++){ s+=K[a][j]*K[b][j]; t+=K[j][a]*K[j][b]; }
    int want=a==b?36:18; if(s!=want||t!=want){ fprintf(stderr,"VERIFY FAIL\n"); exit(2);} }
  if(!ALLOW29){ for(int j=0;j<17;j++){ int n2=0,n0=0; for(int i=0;i<17;i++){ if(K[i][j]==2) n2++; if(K[i][j]==0) n0++; } if(n2==9&&n0==8){ nDrop29++; return; } } }
  for(int i=0;i<17;i++){ for(int j=0;j<17;j++) fputc('0'+K[i][j],fo); fputc(i<16?',':'\n',fo); } nCliq++; }
static int colorbound(uint64_t *P, int need){
  uint64_t U[MAXW]; memcpy(U,P,8*nW); int colors=0;
  for(;;){ int any=0; for(int w=0;w<nW;w++) if(U[w]){any=1;break;} if(!any) return colors;
    colors++; if(colors>=need) return colors;
    uint64_t Q[MAXW]; memcpy(Q,U,8*nW);
    for(int w=0;w<nW;w++) while(Q[w]){ int b=__builtin_ctzll(Q[w]); int v=w*64+b; Q[w]&=Q[w]-1; U[w]&=~(1ULL<<b);
      for(int u=w;u<nW;u++) Q[u]&=~adj[v][u]; } }
}
static int bigc[17]; static int BRANCH=1;
static void dfs(int d, uint64_t *P){
  nodes++;
  if(d==17){ emit(); return; }
  uint64_t F[MAXW]; int cnt=0; int rem=16-d;
  for(int w=0;w<nW;w++){ uint64_t x=P[w], keep=0; while(x){ int b=__builtin_ctzll(x); x&=x-1; int v=w*64+b; int ok=1;
      for(int j=0;j<17;j++){ int s=csum[j]+V[v][j], q=csq[j]+V[v][j]*V[v][j]; if(s>18||q>36||18-s>4*rem||36-q>16*rem){ok=0;break;} }
      if(ok){ keep|=1ULL<<b; cnt++; } } F[w]=keep; }
  if(cnt<17-d) return;
  if(colorbound(F,17-d)<17-d) return;
  /* branching set: candidates covering the uncovered column (no entry >= 3 yet) with fewest options; else all of F */
  uint64_t Bset[MAXW]; int bestj=-1, bestc=1<<30;
  if(BRANCH) for(int j=0;j<17;j++) if(!bigc[j]){ int c=0; for(int w=0;w<nW;w++){ uint64_t x=F[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; if(V[w*64+b][j]>=3) c++; } }
      if(c<bestc){bestc=c;bestj=j;} if(c==0) return; }
  if(bestj>=0){ for(int w=0;w<nW;w++){ uint64_t x=F[w],k=0; while(x){ int b=__builtin_ctzll(x); x&=x-1; if(V[w*64+b][bestj]>=3) k|=1ULL<<b; } Bset[w]=k; } }
  else memcpy(Bset,F,8*nW);
  uint64_t NP_[MAXW];
  for(int w=0;w<nW;w++){ uint64_t x=Bset[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int v=w*64+b;
      for(int j=0;j<17;j++){ csum[j]+=V[v][j]; csq[j]+=V[v][j]*V[v][j]; if(V[v][j]>=3) bigc[j]++; }
      for(int u=0;u<nW;u++) NP_[u]=F[u]&adj[v][u];
      sel[d]=v; dfs(d+1,NP_);
      for(int j=0;j<17;j++){ csum[j]-=V[v][j]; csq[j]-=V[v][j]*V[v][j]; if(V[v][j]>=3) bigc[j]--; }
      F[w]&=~(1ULL<<b);   /* exclude v from later branches: branches partition the cliques */ } }
}
static void process_sign(void){
  nSign++; nV=0;
  for(int c=1;c<P3;c++){ int f[5],t=c; for(int k=0;k<R;k++){f[k]=t%3;t/=3;} int base[17];
    for(int j=0;j<17;j++){ int d=0; for(int k=0;k<R;k++) d+=f[k]*PV[colpl[j]][k]; base[j]=((d*dl[j])%3+3)%3; }
    gen_lifts(base); }
  nW=(nV+63)/64; if(nW==0) return;
  for(int a=0;a<nV;a++) memset(adj[a],0,8*nW);
  for(int a=0;a<nV;a++) for(int b=a+1;b<nV;b++){ int s=0; for(int j=0;j<17;j++) s+=V[a][j]*V[b][j]; if(s==18){ adj[a][b>>6]|=1ULL<<(b&63); adj[b][a>>6]|=1ULL<<(a&63);} }
  uint64_t P[MAXW]; memset(P,0,8*nW); for(int a=0;a<nV;a++) P[a>>6]|=1ULL<<(a&63);
  memset(csum,0,sizeof csum); memset(csq,0,sizeof csq); memset(bigc,0,sizeof bigc); dfs(0,P);
}
static int kk[17];
static void signs(int g,int *acc){
  if(g==ngrp){ for(int q=0;q<R;q++) if(acc[q]) return;
    for(int u=0;u<ngrp;u++){ int n=gs[u+1]-gs[u]; if(kk[u]<n-kk[u]) break; if(kk[u]>n-kk[u]) return; }
    process_sign(); return; }
  int s=gs[g],e=gs[g+1],n=e-s;
  for(int k=0;k<=n;k++){ kk[g]=k; for(int r=s;r<e;r++) dl[r]=(r-s<k)?-1:1; int coef=((n-2*k)%3+3)%3; int na[5]; for(int q=0;q<R;q++) na[q]=(acc[q]+coef*PV[colpl[s]][q])%3; signs(g+1,na); }
}
int main(int argc,char**argv){
  R=atoi(argv[1]); P3=1; for(int i=0;i<R;i++) P3*=3; NP=0;
  for(int c=1;c<P3;c++){ int v[5]={0,0,0,0,0},t=c; for(int i=0;i<R;i++){v[i]=t%3;t/=3;} int f=0; for(int i=0;i<R;i++) if(v[i]){f=v[i];break;} if(f==1){ memcpy(PV[NP],v,sizeof v); NP++; } }
  adj=malloc(sizeof(uint64_t)*MAXW*MAXV);
  FILE*fi=fopen(argv[2],"r"); int from=atoi(argv[3]),to=atoi(argv[4]); fo=fopen(argv[5],"a"); ALLOW29=atoi(argv[6]); MAXMULT=atoi(argv[7]); if(getenv("P5_NOBRANCH")) BRANCH=0;
  char line[1024]; int cls=0;
  while(fgets(line,sizeof line,fi)){ if(line[0]=='#') continue; if(cls<from||cls>=to){cls++;continue;}
    char*q=line; int h[121]; for(int p=0;p<NP;p++){ h[p]=strtol(q,&q,10); if(*q==',') q++; }
    int c=0, mx=0; ngrp=0; for(int p=0;p<NP;p++) if(h[p]){ if(h[p]>mx) mx=h[p]; gs[ngrp++]=c; for(int k=0;k<h[p];k++) colpl[c++]=p; } gs[ngrp]=17;
    if(c!=17){ fprintf(stderr,"bad class line\n"); exit(3); }
    nSign=nCliq=nodes=nDrop29=0;
    if(mx<=MAXMULT){ int a0[5]={0,0,0,0,0}; signs(0,a0); }
    printf("cls %d signings %lld cliques %lld nodes %lld drop29 %lld maxmult %d\n",cls,nSign,nCliq,nodes,nDrop29,mx); fflush(stdout); fflush(fo); cls++; }
  fclose(fo); return 0; }
