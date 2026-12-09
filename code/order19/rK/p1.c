/* p1: classify multisets m of 17 points of PG(3,3), spanning, with sum m_p v_p v_p^T = 0 (mod 3), up to PGL(4,3).
   usage: p1 TOTAL outfile   (TOTAL=17) */
#include "pg.h"
static int TOT;
static int Q[NP]; static int *addT[NP];
static int bnd[NP];
static uint64_t *reach; /* [(t-4)*(14)+c][NR/64+1] */
#define W ((NR+63)/64)
static uint64_t *RB(int t,int c){ return reach + ((size_t)(t-4)*(TOT+1)+c)*W; }
static int m[NP]; static long long leaves=0;
/* ---------- canonical form ---------- */
static int rank3(int (*v)[4], int n){ int a[8][4]; for(int i=0;i<n;i++) memcpy(a[i],v[i],sizeof a[i]);
  int r=0; for(int c=0;c<4&&r<n;c++){ int p=-1; for(int i=r;i<n;i++) if(a[i][c]%3){p=i;break;} if(p<0) continue;
    int t[4]; memcpy(t,a[p],sizeof t); memcpy(a[p],a[r],sizeof t); memcpy(a[r],t,sizeof t);
    int iv=a[r][c]%3; /* inverse of 1 is 1, 2 is 2 */ for(int k=0;k<4;k++) a[r][k]=(a[r][k]*iv)%3;
    for(int i=0;i<n;i++) if(i!=r && a[i][c]%3){ int f=a[i][c]%3; for(int k=0;k<4;k++) a[i][k]=((a[i][k]-f*a[r][k])%3+3)%3; }
    r++; } return r; }
static int inv4(int B[4][4], int R[4][4]){ int a[4][8]; for(int i=0;i<4;i++) for(int j=0;j<8;j++) a[i][j]= j<4?B[i][j]%3:(i==j-4);
  for(int c=0;c<4;c++){ int p=-1; for(int i=c;i<4;i++) if(a[i][c]){p=i;break;} if(p<0) return 0;
    for(int j=0;j<8;j++){int t=a[p][j];a[p][j]=a[c][j];a[c][j]=t;}
    int iv=a[c][c]; for(int j=0;j<8;j++) a[c][j]=(a[c][j]*iv)%3;
    for(int i=0;i<4;i++) if(i!=c&&a[i][c]){int f=a[i][c]; for(int j=0;j<8;j++) a[i][j]=((a[i][j]-f*a[c][j])%3+3)%3;} }
  for(int i=0;i<4;i++) for(int j=0;j<4;j++) R[i][j]=a[i][j+4]; return 1; }
typedef struct { int mult; uint64_t h; } Key;
static int keycmp(Key a, Key b){ if(a.mult!=b.mult) return a.mult<b.mult?-1:1; if(a.h!=b.h) return a.h<b.h?-1:1; return 0; }
static void keys(const int *mm, Key *K){
  int s[NP]; for(int pl=0;pl<NP;pl++){ int t=0; for(int k=0;k<13;k++) t+=mm[pointsOn[pl][k]]; s[pl]=t; }
  /* second-order: for each plane, sorted mults? keep simple: point key = mult + sorted plane sums through it */
  for(int p=0;p<NP;p++){ int a[13]; for(int k=0;k<13;k++) a[k]=s[planesThrough[p][k]];
    for(int i=1;i<13;i++){int x=a[i],j=i-1; while(j>=0&&a[j]>x){a[j+1]=a[j];j--;} a[j+1]=x;}
    uint64_t h=1469598103934665603ULL; for(int k=0;k<13;k++){ h^=(uint64_t)a[k]+1; h*=1099511628211ULL; }
    K[p].mult=mm[p]; K[p].h=h; }
}
static int onspan(int *bs,int nb,int p){ int v[5][4]; for(int i=0;i<nb;i++) memcpy(v[i],PV[bs[i]],sizeof v[i]); memcpy(v[nb],PV[p],sizeof v[nb]);
  return rank3(v,nb+1)==nb; }
/* returns stabilizer size; writes canonical mult vector */
static long canon(const int *mm, unsigned char *best){
  Key K[NP]; keys(mm,K); int first=1; long cnt=0; unsigned char img[NP];
  int bs[4];
  /* recursive admissible basis enumeration */
  int cand[4][NP], nc[4];
  for(int lev=0;lev<1;lev++){}
  /* level 0 */
  #define ARGMAX(level, cond) do{ Key bk={-1,0}; nc[level]=0; for(int p=0;p<NP;p++){ if(!mm[p]) continue; if(!(cond)) continue; \
      int c= nc[level]? keycmp(K[p],bk):1; if(c>0){ bk=K[p]; nc[level]=0; cand[level][nc[level]++]=p; } else if(c==0) cand[level][nc[level]++]=p; } }while(0)
  ARGMAX(0, 1);
  for(int i0=0;i0<nc[0];i0++){ bs[0]=cand[0][i0];
    ARGMAX(1, p!=bs[0]);
    for(int i1=0;i1<nc[1];i1++){ bs[1]=cand[1][i1];
      ARGMAX(2, !onspan(bs,2,p));
      for(int i2=0;i2<nc[2];i2++){ bs[2]=cand[2][i2];
        ARGMAX(3, !onspan(bs,3,p));
        for(int i3=0;i3<nc[3];i3++){ bs[3]=cand[3][i3];
          int B[4][4],Bi[4][4]; for(int i=0;i<4;i++) for(int j=0;j<4;j++) B[i][j]=PV[bs[j]][i];
          if(!inv4(B,Bi)) { fprintf(stderr,"singular\n"); exit(1);} 
          for(int d=0; d<8; d++){ int D[4]={1,(d&1)?2:1,(d&2)?2:1,(d&4)?2:1};
            memset(img,0,NP);
            for(int p=0;p<NP;p++) if(mm[p]){ int w[4]; for(int i=0;i<4;i++){ int t=0; for(int j=0;j<4;j++) t+=Bi[i][j]*PV[p][j]; w[i]=(t*D[i])%3; }
              img[vidx[enc(w)]]=(unsigned char)mm[p]; }
            int c = first?-1:memcmp(img,best,NP);
            if(c<0){ memcpy(best,img,NP); cnt=1; first=0; } else if(c==0) cnt++;
          } } } } }
  return cnt;
}
/* ---------- hash set ---------- */
#define HS (1<<22)
static unsigned char (*tab)[NP]; static long *tstab; static char *used; static long ncls=0;
static void insert(const unsigned char *c, long st){
  uint64_t h=1469598103934665603ULL; for(int i=0;i<NP;i++){ h^=c[i]; h*=1099511628211ULL; }
  size_t i=h&(HS-1); while(used[i]){ if(!memcmp(tab[i],c,NP)) return; i=(i+1)&(HS-1); }
  used[i]=1; memcpy(tab[i],c,NP); tstab[i]=st; ncls++; }
static int target;
static void leaf(void){ leaves++; unsigned char c[NP]; long st=canon(m,c); insert(c,st); }
static void dfs(int t,int c,int s){ /* s = residual sum so far of points >=4 */
  if(t==NP){ if(c==0 && s==target) leaf(); return; }
  int need = addc(target, negc(s));
  if(!((RB(t,c)[need>>6]>>(need&63))&1)) return;
  int ss=s; for(int k=0;k<=bnd[t]&&k<=c;k++){ m[t]=k; dfs(t+1,c-k,ss); ss=addT[t][ss]; }
  m[t]=0; }
static void build_dp(int M2,int M3,int M4, int cmax){
  for(int t=4;t<NP;t++) bnd[t]= t<6?M2:(t<14?M3:M4);
  memset(reach,0,sizeof(uint64_t)*W*(size_t)(NP-4+1)*(TOT+1));
  RB(NP,0)[0]|=1;
  for(int t=NP-1;t>=4;t--) for(int c=0;c<=cmax;c++){ uint64_t *dst=RB(t,c);
    for(int k=0;k<=bnd[t]&&k<=c;k++){ uint64_t *src=RB(t+1,c-k);
      for(int w=0;w<W;w++){ uint64_t x=src[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int r=w*64+b; int rr=r; for(int j=0;j<k;j++) rr=addT[t][rr]; dst[rr>>6]|=1ULL<<(rr&63);} } } }
}
int main(int argc,char**argv){
  TOT=atoi(argv[1]); pg_init();
  for(int p=0;p<NP;p++){ Q[p]=gram_code(p); addT[p]=malloc(sizeof(int)*NR); for(int r=0;r<NR;r++) addT[p][r]=addc(r,Q[p]); }
  reach=malloc(sizeof(uint64_t)*W*(size_t)(NP-4+1)*(TOT+1));
  tab=malloc((size_t)HS*NP); tstab=malloc(sizeof(long)*HS); used=calloc(HS,1);
  for(int M4=1;M4<=TOT;M4++) for(int M3=M4;M3<=TOT;M3++) for(int M2=M3;M2<=TOT;M2++){
    if(M2+M3+M4+M2>TOT) continue;   /* M1>=M2 */
    int cmax=TOT-(M2+M2+M3+M4); build_dp(M2,M3,M4,cmax);
    for(int M1=M2;M1+M2+M3+M4<=TOT;M1++){
      memset(m,0,sizeof m); m[0]=M1;m[1]=M2;m[2]=M3;m[3]=M4;
      int s=0; for(int e=0;e<4;e++) for(int j=0;j<m[e];j++) s=addT[e][s];
      target=negc(s);
      dfs(4,TOT-(M1+M2+M3+M4),0);
    }
    fprintf(stderr,"M2..4=%d,%d,%d leaves=%lld classes=%ld\n",M2,M3,M4,leaves,ncls);
  }
  FILE*f=fopen(argv[2],"w"); double orb=0;
  for(size_t i=0;i<HS;i++) if(used[i]){ for(int p=0;p<NP;p++) fprintf(f,"%d%s",tab[i][p],p<NP-1?",":""); fprintf(f," %ld\n",tstab[i]); orb+=12130560.0/tstab[i]; }
  fclose(f); printf("leaves %lld classes %ld orbit-sum %.0f\n",leaves,ncls,orb); return 0; }
