/* c15verify: independent enumeration of 9-subsets of {0..26}.
   mode M (modular, exact necessary condition): keep S with sum_{i,j in S} a1[i][j] == t1 (mod p1) and same for (a2,p2,t2).
   mode K (singular case): keep S with sum_{i in S} k[i] == 0 (exact int64) and sum_{i,j in S} m[i][j] <= thr (double).
   Partial row sums r[d][j] = sum_{s in S_d} a[s][j] are kept per depth, so q(S+x) = q(S) + 2 r[x] + a[x][x]. */
#include <stdint.h>
#define N 27
#define K 9
static int64_t P1,P2,T1,T2; static const int64_t *M1,*M2;
static int64_t R1[K+1][N],R2[K+1][N];
static int64_t *OUT; static int64_t CAP, CNT;
static void recM(int d,int start,int64_t q1,int64_t q2,int64_t mask){
  if(d==K){ if(q1==T1&&q2==T2){ if(CNT<CAP) OUT[CNT]=mask; CNT++; } return; }
  for(int x=start;x<=N-(K-d);x++){
    int64_t n1=(q1+2*R1[d][x]+M1[x*N+x])%P1, n2=(q2+2*R2[d][x]+M2[x*N+x])%P2; /* all terms in [0,p) */
    if(d+1<K) for(int j=0;j<N;j++){ int64_t u=R1[d][j]+M1[x*N+j]; if(u>=P1) u-=P1; R1[d+1][j]=u; int64_t w=R2[d][j]+M2[x*N+j]; if(w>=P2) w-=P2; R2[d+1][j]=w; }
    recM(d+1,x+1,n1,n2,mask|((int64_t)1<<x));
  }
}
__declspec(dllexport) int64_t enum_mod(const int64_t *a1,int64_t p1,int64_t t1,const int64_t *a2,int64_t p2,int64_t t2,int64_t *out,int64_t cap){
  M1=a1;M2=a2;P1=p1;P2=p2;T1=t1;T2=t2;OUT=out;CAP=cap;CNT=0;
  for(int j=0;j<N;j++){R1[0][j]=0;R2[0][j]=0;}
  recM(0,0,0,0,0); return CNT;
}
static const int64_t *KV; static const double *MD; static double THR; static double RD[K+1][N];
static void recK(int d,int start,int64_t ks,double q,int64_t mask){
  if(d==K){ if(ks==0&&q<=THR){ if(CNT<CAP) OUT[CNT]=mask; CNT++; } return; }
  for(int x=start;x<=N-(K-d);x++){
    double nq=q+2*RD[d][x]+MD[x*N+x];
    if(d+1<K) for(int j=0;j<N;j++) RD[d+1][j]=RD[d][j]+MD[x*N+j];
    recK(d+1,x+1,ks+KV[x],nq,mask|((int64_t)1<<x));
  }
}
__declspec(dllexport) int64_t enum_ker(const int64_t *k,const double *m,double thr,int64_t *out,int64_t cap){
  KV=k;MD=m;THR=thr;OUT=out;CAP=cap;CNT=0;
  for(int j=0;j<N;j++) RD[0][j]=0;
  recK(0,0,0,0.0,0); return CNT;
}
