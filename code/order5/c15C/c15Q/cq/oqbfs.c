/* c15Q: level-1 search for C15 case C with the orbit-quotient prune (OQ), C port of bfs6.py / est5.py children().
   modes:
     oqbfs bfs D                      : BFS from the root with the exact canonical dedup of bfs6.py (k <= 7), print class counts per level
     oqbfs dfs START.txt a b OUT DONE : DFS (no dedup) below start nodes a..b-1 of START.txt; leaves (9 row ids) appended to OUT,
                                        "a b nodes leaves" appended to DONE when finished.
   Tables from cq/export.py (tables.txt). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define NMAX 1944
static int n;
static int T[NMAX][9], O[NMAX][9], EE[NMAX][9], TYc[NMAX][9], BB[NMAX][9], NR[NMAX];
static uint64_t Cbits[NMAX][31];
static int NP; static signed char P[10000][12]; static int PN[10000];
static int *BYN[64]; static int BYNc[64];
static int *FIRST[64]; static int FIRSTc[64];

static void load(const char *fn){
  FILE *f=fopen(fn,"r"); if(!f){perror(fn);exit(1);}
  if(fscanf(f,"%d",&n)!=1) exit(1);
  for(int i=0;i<n;i++){
    for(int j=0;j<9;j++) fscanf(f,"%d",&T[i][j]);
    for(int j=0;j<9;j++) fscanf(f,"%d",&O[i][j]);
    for(int j=0;j<9;j++) fscanf(f,"%d",&EE[i][j]);
    for(int j=0;j<9;j++) fscanf(f,"%d",&TYc[i][j]);
    NR[i]=0; for(int j=0;j<9;j++){BB[i][j]=2*T[i][j]+O[i][j]; NR[i]+=BB[i][j]*BB[i][j];}
  }
  static char line[4096];
  for(int i=0;i<n;i++){ fscanf(f,"%s",line); memset(Cbits[i],0,sizeof(Cbits[i]));
    for(int j=0;j<n;j++) if(line[j]=='1') Cbits[i][j>>6]|=1ULL<<(j&63); }
  fscanf(f,"%d",&NP);
  for(int i=0;i<NP;i++){ PN[i]=0; for(int j=0;j<12;j++){int x; fscanf(f,"%d",&x); P[i][j]=(signed char)x; PN[i]+=x*x;} }
  for(int v=0;v<64;v++){BYNc[v]=0;}
  for(int i=0;i<NP;i++) BYNc[PN[i]]++;
  for(int v=0;v<64;v++){BYN[v]=malloc(sizeof(int)*(BYNc[v]+1)); BYNc[v]=0;}
  for(int i=0;i<NP;i++) BYN[PN[i]][BYNc[PN[i]]++]=i;
  int nk; fscanf(f,"%d",&nk);
  for(int v=0;v<64;v++) FIRSTc[v]=0;
  for(int t=0;t<nk;t++){int k,c; fscanf(f,"%d %d",&k,&c); FIRST[k]=malloc(sizeof(int)*c); FIRSTc[k]=c; for(int i=0;i<c;i++) fscanf(f,"%d",&FIRST[k][i]);}
  fclose(f);
}

/* ---------- symmetric eigenvalues (Jacobi) ---------- */
static void jacobi(int m, double A[9][9], double *ev){
  double a[9][9]; memcpy(a,A,sizeof(a));
  for(int sweep=0;sweep<100;sweep++){
    double off=0; for(int p=0;p<m;p++) for(int q=p+1;q<m;q++) off+=a[p][q]*a[p][q];
    if(off<1e-22) break;
    for(int p=0;p<m;p++) for(int q=p+1;q<m;q++){
      if(fabs(a[p][q])<1e-300) continue;
      double th=(a[q][q]-a[p][p])/(2*a[p][q]);
      double t=(th>=0?1:-1)/(fabs(th)+sqrt(th*th+1)); double c=1/sqrt(t*t+1), s=t*c;
      for(int k=0;k<m;k++){double akp=a[k][p],akq=a[k][q]; a[k][p]=c*akp-s*akq; a[k][q]=s*akp+c*akq;}
      for(int k=0;k<m;k++){double apk=a[p][k],aqk=a[q][k]; a[p][k]=c*apk-s*aqk; a[q][k]=s*apk+c*aqk;}
    }
  }
  for(int i=0;i<m;i++) ev[i]=a[i][i];
}
static double lmax(int m,double A[9][9]){double ev[9]; jacobi(m,A,ev); double x=-1e300; for(int i=0;i<m;i++) if(ev[i]>x) x=ev[i]; return x;}
static double lmin(int m,double A[9][9]){double ev[9]; jacobi(m,A,ev); double x=1e300; for(int i=0;i<m;i++) if(ev[i]<x) x=ev[i]; return x;}

/* ---------- rank mod 3 ---------- */
static int rank3(int r,int c,int M[9][9]){
  int a[9][9]; for(int i=0;i<r;i++) for(int j=0;j<c;j++){int x=M[i][j]%3; if(x<0)x+=3; a[i][j]=x;}
  int rk=0;
  for(int col=0;col<c&&rk<r;col++){
    int p=-1; for(int i=rk;i<r;i++) if(a[i][col]){p=i;break;}
    if(p<0) continue;
    if(p!=rk) for(int j=0;j<c;j++){int t=a[p][j];a[p][j]=a[rk][j];a[rk][j]=t;}
    int inv=a[rk][col]; /* 1->1, 2->2 */
    for(int j=0;j<c;j++) a[rk][j]=(a[rk][j]*inv)%3;
    for(int i=0;i<r;i++) if(i!=rk&&a[i][col]){int f=a[i][col]; for(int j=0;j<c;j++) a[i][j]=((a[i][j]-f*a[rk][j])%3+3)%3;}
    rk++;
  }
  return rk;
}

/* ---------- OQ solver ---------- */
#define LMAX 2600
static int oq_n, oq_G[9][9], oq_order[9], oq_complete;
static int alive[10][9][LMAX], alivec[10][9];
static long long oq_nodes;
static inline int dotP(int x,int y){int s=0; for(int t=0;t<12;t++) s+=P[x][t]*P[y][t]; return s;}
static int oq_rec(int t,int *S){
  oq_nodes++;
  int nn=oq_n;
  if(t==nn){ if(oq_complete){for(int q=0;q<12;q++) if(S[q]!=9) return 0;} return 1; }
  int j=oq_order[t]; int d=oq_G[j][j];
  int *lst; int cnt;
  if(t==0){ lst=FIRST[d]; cnt=FIRSTc[d]; } else { lst=alive[t][j]; cnt=alivec[t][j]; }
  for(int ci=0;ci<cnt;ci++){
    int x=lst[ci]; int S2[12]; int bad=0;
    for(int q=0;q<12;q++){S2[q]=S[q]+P[x][q]; if(S2[q]>9) bad=1;}
    if(bad) continue;
    int ok=1;
    for(int s=t+1;s<nn&&ok;s++){
      int jj=oq_order[s]; int *src=alive[t][jj]; int sc=alivec[t][jj]; int *dst=alive[t+1][jj]; int dc=0; int g=oq_G[j][jj];
      for(int u=0;u<sc;u++) if(dotP(src[u],x)==g) dst[dc++]=src[u];
      alivec[t+1][jj]=dc; if(!dc) ok=0;
    }
    if(!ok) continue;
    if(oq_rec(t+1,S2)) return 1;
  }
  return 0;
}
/* rows: k content-row ids; side: 0 = rows (d side, Gram of rows); complete flag */
static int oq_solve_gram(int k,int Gm[9][9],int complete){
  oq_n=k; oq_complete=complete;
  for(int a=0;a<k;a++) for(int b=0;b<k;b++) oq_G[a][b]=18*(a==b)+14-Gm[a][b];
  int len[9];
  for(int a=0;a<k;a++){ int d=oq_G[a][a]; if(d<0||d>=64||BYNc[d]==0) return 0; len[a]=BYNc[d]; }
  /* stable sort by candidate count */
  for(int a=0;a<k;a++) oq_order[a]=a;
  for(int a=1;a<k;a++){int v=oq_order[a],b=a-1; while(b>=0&&len[oq_order[b]]>len[v]){oq_order[b+1]=oq_order[b];b--;} oq_order[b+1]=v;}
  for(int a=0;a<k;a++){int d=oq_G[a][a]; if(BYNc[d]>LMAX){fprintf(stderr,"LMAX\n");exit(3);} memcpy(alive[0][a],BYN[d],sizeof(int)*BYNc[d]); alivec[0][a]=BYNc[d];}
  int S[12]={0};
  return oq_rec(0,S);
}
static int oq_rows(int k,const int *sel,int complete){
  int Gm[9][9];
  for(int a=0;a<k;a++) for(int b=0;b<k;b++){int s=0; for(int j=0;j<9;j++) s+=BB[sel[a]][j]*BB[sel[b]][j]; Gm[a][b]=s;}
  return oq_solve_gram(k,Gm,complete);
}

/* ---------- children (same rule as bfs6.py) ---------- */
static long long n_oqcalls=0,n_oqkill=0,n_mod3kill=0;
static int children(int k,const int *sel,int *out){
  uint64_t m[31]; for(int w=0;w<31;w++) m[w]=~0ULL;
  if(n&63) m[30]&=(1ULL<<(n&63))-1;
  int ct[9]={0},co[9]={0},ce[9]={0};
  for(int s=0;s<k;s++){ for(int w=0;w<31;w++) m[w]&=Cbits[sel[s]][w]; for(int j=0;j<9;j++){ct[j]+=T[sel[s]][j];co[j]+=O[sel[s]][j];ce[j]+=EE[sel[s]][j];} }
  static int idx[NMAX]; int ni=0;
  int Mp[9][9]; for(int a=0;a<9;a++) for(int b=0;b<9;b++){int s=0; for(int q=0;q<k;q++) s+=BB[sel[q]][a]*BB[sel[q]][b]; Mp[a][b]=s;}
  int Gp[9][9]; for(int a=0;a<k;a++) for(int b=0;b<k;b++){int s=0; for(int j=0;j<9;j++) s+=BB[sel[a]][j]*BB[sel[b]][j]; Gp[a][b]=s;}
  for(int r=0;r<n;r++){
    if(!((m[r>>6]>>(r&63))&1)) continue;
    int ok=1;
    for(int j=0;j<9&&ok;j++) if(T[r][j]+ct[j]>2||O[r][j]+co[j]>2||EE[r][j]+ce[j]>5) ok=0;
    if(!ok) continue;
    /* lambda_max(P9 M P9) <= 18 */
    double A[9][9]; int M[9][9];
    for(int a=0;a<9;a++) for(int b=0;b<9;b++) M[a][b]=Mp[a][b]+BB[r][a]*BB[r][b];
    double rs[9],tot=0; for(int a=0;a<9;a++){rs[a]=0; for(int b=0;b<9;b++) rs[a]+=M[a][b]; tot+=rs[a];}
    for(int a=0;a<9;a++) for(int b=0;b<9;b++) A[a][b]=M[a][b]-rs[a]/9-rs[b]/9+tot/81;
    if(lmax(9,A)>18+1e-9) continue;
    if(k>=1){
      double Bm[9][9]; int kk=k+1;
      for(int a=0;a<kk;a++) for(int b=0;b<kk;b++){
        int ra=(a<k)?sel[a]:r, rb=(b<k)?sel[b]:r; int s=0; for(int j=0;j<9;j++) s+=BB[ra][j]*BB[rb][j];
        Bm[a][b]=18.0*(a==b)+2.0-s; }
      if(lmin(kk,Bm)<-1e-9) continue;
    }
    idx[ni++]=r;
  }
  if(ni==0) return 0;
  /* branching: most constrained missing unit */
  int bestc=-1,bj=-1,bmat=-1;
  for(int j=0;j<9;j++) for(int mt=0;mt<2;mt++){
    int need=2-(mt==0?ct[j]:co[j]); if(need<=0) continue;
    int c=0; for(int u=0;u<ni;u++){int r=idx[u]; if((mt==0?T[r][j]:O[r][j])>0) c++;}
    if(bestc<0||c<bestc){bestc=c;bj=j;bmat=mt;}
  }
  if(bestc<=0) return 0;
  int no=0;
  for(int u=0;u<ni;u++){
    int r=idx[u]; if((bmat==0?T[r][bj]:O[r][bj])<=0) continue;
    int kk=k+1; int G[9][9];
    for(int a=0;a<kk;a++) for(int b=0;b<kk;b++){int ra=(a<k)?sel[a]:r, rb=(b<k)?sel[b]:r; int s=0; for(int j=0;j<9;j++) s+=BB[ra][j]*BB[rb][j]; G[a][b]=s;}
    if(kk>=5){ int H[9][9];
      for(int a=0;a<k;a++) for(int b=0;b<k;b++) H[a][b]=G[a][b]-G[a][k]-G[k][b]+G[k][k];
      if(rank3(k,k,H)>4) continue; }
    if(kk>=3){ int H[9][9]; for(int a=0;a<kk;a++) for(int b=0;b<kk;b++) H[a][b]=G[a][b]+1;
      if(rank3(kk,kk,H)>4){n_mod3kill++; continue;} }
    out[no++]=r;
  }
  return no;
}
static int oq_ok_child(int k,const int *sel,int r){
  if(k+1<3) return 1;
  int s2[9]; memcpy(s2,sel,sizeof(int)*k); s2[k]=r; n_oqcalls++;
  if(!oq_rows(k+1,s2,0)){n_oqkill++; return 0;}
  return 1;
}

/* ---------- canonical key (bfs6.py canon) ---------- */
static int perms[5040][7]; static int nperm;
static void genperm(int k){
  int a[7]; for(int i=0;i<k;i++) a[i]=i; nperm=0;
  /* lexicographic permutations */
  while(1){ memcpy(perms[nperm++],a,sizeof(int)*k);
    int i=k-2; while(i>=0&&a[i]>a[i+1]) i--; if(i<0) break;
    int j=k-1; while(a[j]<a[i]) j--; int t=a[i];a[i]=a[j];a[j]=t;
    for(int l=i+1,r=k-1;l<r;l++,r--){t=a[l];a[l]=a[r];a[r]=t;} }
}
static int cmp64(const void*a,const void*b){int64_t x=*(int64_t*)a,y=*(int64_t*)b; return x<y?-1:x>y;}
static void canon(int k,const int *sel,int64_t *key){
  int64_t best[9]; int have=0;
  for(int p=0;p<nperm;p++){
    int64_t c[9];
    for(int j=0;j<9;j++){int64_t s=0; for(int i=0;i<k;i++) s=s*7+TYc[sel[perms[p][i]]][j]; c[j]=s;}
    qsort(c,9,sizeof(int64_t),cmp64);
    int better=!have;
    if(have) for(int j=0;j<9;j++){ if(c[j]<best[j]){better=1;break;} if(c[j]>best[j]) break; }
    if(better){memcpy(best,c,sizeof(best));have=1;}
  }
  memcpy(key,best,sizeof(best));
}
/* hash set of keys */
typedef struct { int64_t k[9]; int sel[9]; int used; int alive; } Ent;
static int *ordlist; static size_t nord;
static Ent *H; static size_t Hcap;
static uint64_t hkey(const int64_t *k){uint64_t h=1469598103934665603ULL; for(int i=0;i<9;i++){h^=(uint64_t)k[i]; h*=1099511628211ULL; h^=h>>29;} return h;}
static Ent* hfind(const int64_t *k,int *isnew){
  size_t i=hkey(k)&(Hcap-1);
  while(H[i].used){ if(!memcmp(H[i].k,k,sizeof(int64_t)*9)){*isnew=0; return &H[i];} i=(i+1)&(Hcap-1); }
  *isnew=1; H[i].used=1; memcpy(H[i].k,k,sizeof(int64_t)*9); return &H[i];
}

static void mode_bfs(int D){
  int (*cur)[9]=malloc(sizeof(int[9])); int ncur=1; int curk=0;
  int out[NMAX];
  for(int lev=1;lev<=D;lev++){
    int k=lev-1; genperm(lev<=7?lev:1);
    Hcap=1u<<21;
    H=calloc(Hcap,sizeof(Ent)); size_t nent=0; ordlist=malloc(sizeof(int)*(Hcap/2+1)); nord=0;
    for(int c=0;c<ncur;c++){
      int no=children(k,cur[c],out);
      for(int u=0;u<no;u++){
        int s2[9]; memcpy(s2,cur[c],sizeof(int)*k); s2[k]=out[u]; int64_t key[9];
        if(lev<=7) canon(lev,s2,key); else { int t[9]; memcpy(t,s2,sizeof(int)*lev); for(int a=1;a<lev;a++){int v=t[a],b=a-1; while(b>=0&&t[b]>v){t[b+1]=t[b];b--;} t[b+1]=v;} for(int i=0;i<9;i++) key[i]=i<lev?t[i]:-1; }
        int isnew; Ent *e=hfind(key,&isnew);
        if(!isnew) continue;
        nent++; if(nent*2>Hcap){fprintf(stderr,"hash full\n");exit(4);}
        e->alive=oq_ok_child(k,cur[c],out[u]); ordlist[nord++]=(int)(e-H); memcpy(e->sel,s2,sizeof(int)*lev);
      }
    }
    int (*nx)[9]=malloc(sizeof(int[9])*(nent+1)); int nn=0;
    for(size_t t=0;t<nord;t++){Ent *e=&H[ordlist[t]]; if(e->alive) memcpy(nx[nn++],e->sel,sizeof(int)*9);} free(ordlist);
    free(H); free(cur); cur=nx; ncur=nn; curk=lev;
    printf("level %d classes %d oq_calls %lld oq_kill %lld mod3_kill %lld\n",lev,ncur,n_oqcalls,n_oqkill,n_mod3kill); fflush(stdout);
    char fn[64]; sprintf(fn,"cq/c_lev%d.txt",lev); FILE *f=fopen(fn,"w"); fprintf(f,"%d\n",ncur);
    for(int c=0;c<ncur;c++){for(int i=0;i<lev;i++) fprintf(f,"%d ",cur[c][i]); fprintf(f,"\n");} fclose(f);
  }
  (void)curk;
}

static long long dfs_nodes=0,dfs_leaves=0; static FILE *fout;
static void dfs(int k,int *sel){
  dfs_nodes++;
  if(k==9){ dfs_leaves++; for(int i=0;i<9;i++) fprintf(fout,"%d ",sel[i]); fprintf(fout,"\n"); return; }
  int out[NMAX]; int no=children(k,sel,out);
  for(int u=0;u<no;u++){ if(!oq_ok_child(k,sel,out[u])) continue; sel[k]=out[u]; dfs(k+1,sel); }
}
static void mode_dfs(const char *start,int a,int b,const char *outfn,const char *donefn){
  FILE *f=fopen(start,"r"); int ns; static char line[256];
  fscanf(f,"%d",&ns); fgets(line,256,f);
  int (*S)[9]=malloc(sizeof(int[9])*ns); int *len=malloc(sizeof(int)*ns);
  for(int i=0;i<ns;i++){ fgets(line,256,f); int c=0; char *p=line; int v,used; while(sscanf(p,"%d%n",&v,&used)==1){S[i][c++]=v;p+=used;} len[i]=c; }
  fclose(f);
  if(b>ns) b=ns;
  fout=fopen(outfn,"a");
  for(int i=a;i<b;i++){ int sel[9]; memcpy(sel,S[i],sizeof(int)*len[i]); dfs(len[i],sel); }
  fclose(fout);
  FILE *d=fopen(donefn,"a"); fprintf(d,"%d %d %lld %lld %lld %lld\n",a,b,dfs_nodes,dfs_leaves,n_oqcalls,n_oqkill); fclose(d);
  printf("dfs %d..%d nodes %lld leaves %lld oq_calls %lld oq_kill %lld\n",a,b,dfs_nodes,dfs_leaves,n_oqcalls,n_oqkill);
}
/* test mode: OQ on explicit 9x9 Bbar given on stdin (both sides, complete) */
static void mode_oqtest(void){
  int nb; if(scanf("%d",&nb)!=1) return;
  for(int t=0;t<nb;t++){ int B[9][9]; for(int i=0;i<9;i++) for(int j=0;j<9;j++) scanf("%d",&B[i][j]);
    int G1[9][9],G2[9][9];
    for(int a=0;a<9;a++) for(int b2=0;b2<9;b2++){int s1=0,s2=0; for(int j=0;j<9;j++){s1+=B[j][a]*B[j][b2]; s2+=B[a][j]*B[b2][j];} G1[a][b2]=s1; G2[a][b2]=s2;}
    int r1=oq_solve_gram(9,G1,1), r2=oq_solve_gram(9,G2,1); printf("%d %d\n",r1,r2); }
}
int main(int argc,char**argv){
  load("cq/tables.txt");
  if(argc>=3&&!strcmp(argv[1],"bfs")) mode_bfs(atoi(argv[2]));
  else if(argc>=7&&!strcmp(argv[1],"dfs")) mode_dfs(argv[2],atoi(argv[3]),atoi(argv[4]),argv[5],argv[6]);
  else if(argc>=2&&!strcmp(argv[1],"oqtest")) mode_oqtest();
  else fprintf(stderr,"usage\n");
  return 0;
}
