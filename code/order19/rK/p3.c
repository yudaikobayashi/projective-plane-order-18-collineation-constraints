/* p3: r_K = 4 classification, column side. For each projective class h of 17 column points (p1_17.txt, read as
   points of the dual PG(3,3)) and each column signing delta with sum delta_j phi_j = 0 (up to global sign),
   candidate rows = integer lifts of residues f.phi (f in F3^4\0, valid residue type), find all 17-cliques with
   pairwise dot 18. Every K with rank_3 K = 4 arises (K mod 3 = X Phi^T).  usage: p3 p1_17.txt FROM TO out.txt */
#include "pg.h"
#define MAXV 6000
#define WB ((MAXV+63)/64)
static int colpl[17], ngrp, gs[18];
static int dl[17];
static signed char V[MAXV][17]; static int nV; static int vres[MAXV];
static uint64_t (*adj)[WB];
static long long nSign, nCliq, nodes; static FILE*fo;
static int A_ok(int w,int t){ if(w==12) return t==0||t==3; if(w==9) return t==0||t==3||t==6||t==9; return 0; }
static void addrow(const int *v,int f){ if(nV>=MAXV){fprintf(stderr,"MAXV\n");exit(5);} for(int j=0;j<17;j++) V[nV][j]=(signed char)v[j]; vres[nV]=f; nV++; }
static void gen_lifts(const int *base,int f){ int Z[17],nz=0,O[17],no=0,v[17];
  for(int j=0;j<17;j++){ if(base[j]==0) Z[nz++]=j; else if(base[j]==1) O[no++]=j; }
  int w=17-nz,t=w-no; if(!A_ok(w,t)) return;
  if(w==12&&t==0){ for(int a=0;a<nz;a++) for(int b=0;b<no;b++){ memcpy(v,base,sizeof v); v[Z[a]]=3; v[O[b]]=4; addrow(v,f);} }
  else if(w==12&&t==3){ for(int b=0;b<no;b++){ memcpy(v,base,sizeof v); v[O[b]]=4; addrow(v,f);} }
  else if(w==9&&t==0){ for(int a=0;a<nz;a++) for(int b=a+1;b<nz;b++) for(int c=b+1;c<nz;c++){ memcpy(v,base,sizeof v); v[Z[a]]=v[Z[b]]=v[Z[c]]=3; addrow(v,f);} }
  else if(w==9&&t==3){ for(int a=0;a<nz;a++) for(int b=a+1;b<nz;b++){ memcpy(v,base,sizeof v); v[Z[a]]=v[Z[b]]=3; addrow(v,f);} }
  else if(w==9&&t==6){ for(int a=0;a<nz;a++){ memcpy(v,base,sizeof v); v[Z[a]]=3; addrow(v,f);} }
  else if(w==9&&t==9){ addrow(base,f); }
}
static int sel[17]; static int csum[17], csq[17];
static void emit(void){ int K[17][17]; for(int i=0;i<17;i++) for(int j=0;j<17;j++) K[i][j]=V[sel[i]][j];
  for(int a=0;a<17;a++) for(int b=0;b<17;b++){ int s=0,t=0; for(int j=0;j<17;j++){ s+=K[a][j]*K[b][j]; t+=K[j][a]*K[j][b]; }
    int want=a==b?36:18; if(s!=want||t!=want){ fprintf(stderr,"VERIFY FAIL\n"); exit(2);} }
  for(int i=0;i<17;i++){ for(int j=0;j<17;j++) fputc('0'+K[i][j],fo); fputc(i<16?',':'\n',fo); } nCliq++; }
static int colorbound(uint64_t *P, int need){ /* greedy coloring; returns number of colors (>= clique number), stops at need */
  uint64_t U[WB]; memcpy(U,P,sizeof U); int colors=0;
  for(;;){ int any=0; for(int w=0;w<WB;w++) if(U[w]){any=1;break;} if(!any) return colors;
    colors++; if(colors>=need) return colors;
    uint64_t Q[WB]; memcpy(Q,U,sizeof Q);
    for(int w=0;w<WB;w++) while(Q[w]){ int b=__builtin_ctzll(Q[w]); int v=w*64+b; Q[w]&=Q[w]-1; U[w]&=~(1ULL<<b);
      for(int u=0;u<WB;u++) Q[u]&=~adj[v][u]; } }
}
static void dfs(int d, uint64_t *P){
  nodes++;
  if(d==17){ emit(); return; }
  /* filter P by column feasibility */
  uint64_t F[WB]; int cnt=0; int rem=16-d;
  for(int w=0;w<WB;w++){ uint64_t x=P[w], keep=0; while(x){ int b=__builtin_ctzll(x); x&=x-1; int v=w*64+b; int ok=1;
      for(int j=0;j<17;j++){ int s=csum[j]+V[v][j], q=csq[j]+V[v][j]*V[v][j]; if(s>18||q>36||18-s>4*rem||36-q>16*rem){ok=0;break;} }
      if(ok){ keep|=1ULL<<b; cnt++; } } F[w]=keep; }
  if(cnt<17-d) return;
  if(colorbound(F,17-d)<17-d) return;
  uint64_t NP_[WB];
  for(int w=0;w<WB;w++){ uint64_t x=F[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int v=w*64+b;
      for(int j=0;j<17;j++){ csum[j]+=V[v][j]; csq[j]+=V[v][j]*V[v][j]; }
      for(int u=0;u<WB;u++) NP_[u]=F[u]&adj[v][u];
      for(int u=0;u<w;u++) NP_[u]=0; NP_[w]&=~((2ULL<<b)-1);
      sel[d]=v; dfs(d+1,NP_);
      for(int j=0;j<17;j++){ csum[j]-=V[v][j]; csq[j]-=V[v][j]*V[v][j]; } } }
}
static void process_sign(void){
  nSign++; nV=0;
  for(int c=1;c<81;c++){ int f[4]={c%3,(c/3)%3,(c/9)%3,(c/27)%3}; int base[17];
    for(int j=0;j<17;j++){ int d=0; for(int k=0;k<4;k++) d+=f[k]*PV[colpl[j]][k]; base[j]=((d*dl[j])%3+3)%3; }
    gen_lifts(base,c); }
  for(int a=0;a<nV;a++){ memset(adj[a],0,sizeof adj[a]); }
  for(int a=0;a<nV;a++) for(int b=a+1;b<nV;b++){ int s=0; for(int j=0;j<17;j++) s+=V[a][j]*V[b][j]; if(s==18){ adj[a][b>>6]|=1ULL<<(b&63); adj[b][a>>6]|=1ULL<<(a&63);} }
  uint64_t P[WB]; memset(P,0,sizeof P); for(int a=0;a<nV;a++) P[a>>6]|=1ULL<<(a&63);
  memset(csum,0,sizeof csum); memset(csq,0,sizeof csq); dfs(0,P);
}
static int kk[17];
static void signs(int g,int *acc){
  if(g==ngrp){ if(acc[0]||acc[1]||acc[2]||acc[3]) return;
    /* global sign: keep k <= n-k lexicographically */
    for(int u=0;u<ngrp;u++){ int n=gs[u+1]-gs[u]; if(kk[u]<n-kk[u]) break; if(kk[u]>n-kk[u]) return; }
    process_sign(); return; }
  int s=gs[g],e=gs[g+1],n=e-s;
  for(int k=0;k<=n;k++){ kk[g]=k; for(int r=s;r<e;r++) dl[r]=(r-s<k)?-1:1; int coef=((n-2*k)%3+3)%3; int na[4]; for(int q=0;q<4;q++) na[q]=(acc[q]+coef*PV[colpl[s]][q])%3; signs(g+1,na); }
}
int main(int argc,char**argv){ pg_init(); adj=malloc(sizeof(uint64_t)*WB*MAXV);
  FILE*fi=fopen(argv[1],"r"); int from=atoi(argv[2]),to=atoi(argv[3]); fo=fopen(argv[4],"a"); char line[512]; int cls=0;
  while(fgets(line,sizeof line,fi)){ if(cls<from||cls>=to){cls++;continue;} char*q=line; int h[NP]; for(int p=0;p<NP;p++){ h[p]=strtol(q,&q,10); if(*q==',') q++; }
    int c=0; ngrp=0; for(int p=0;p<NP;p++) if(h[p]){ gs[ngrp++]=c; for(int k=0;k<h[p];k++) colpl[c++]=p; } gs[ngrp]=17;
    nSign=nCliq=nodes=0; int a0[4]={0,0,0,0}; signs(0,a0);
    printf("cls %d signings %lld cliques %lld nodes %lld\n",cls,nSign,nCliq,nodes); fflush(stdout); fflush(fo); cls++; }
  fclose(fo); return 0; }
