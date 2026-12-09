/* count Gram-zero multisets of size TOT supported in all points / a plane / a line / a point; print N_span */
#include "pg.h"
int main(int argc,char**argv){ int TOT=atoi(argv[1]); pg_init();
  int Qc[NP]; for(int p=0;p<NP;p++) Qc[p]=gram_code(p);
  int *addT[NP]; for(int p=0;p<NP;p++){ addT[p]=malloc(sizeof(int)*NR); for(int r=0;r<NR;r++) addT[p][r]=addc(r,Qc[p]); }
  /* subsets: all; plane x4=0 (points 0..2 + 4..13); line x3=x4=0 (0,1,4,5); point e1 */
  int U[4][NP], nu[4]={0,0,0,0};
  for(int p=0;p<NP;p++){ U[0][nu[0]++]=p; if(PV[p][3]==0) U[1][nu[1]++]=p; if(PV[p][2]==0&&PV[p][3]==0) U[2][nu[2]++]=p; if(p==0) U[3][nu[3]++]=p; }
  unsigned long long N[4];
  for(int u=0;u<4;u++){ unsigned long long *A=calloc((size_t)(TOT+1)*NR,8), *B=calloc((size_t)(TOT+1)*NR,8);
    A[0]=1;
    for(int i=0;i<nu[u];i++){ int p=U[u][i]; memset(B,0,(size_t)(TOT+1)*NR*8);
      for(int c=0;c<=TOT;c++) for(int r=0;r<NR;r++){ unsigned long long v=A[(size_t)c*NR+r]; if(!v) continue; int rr=r;
        for(int k=0;c+k<=TOT;k++){ B[(size_t)(c+k)*NR+rr]+=v; rr=addT[p][rr]; } }
      unsigned long long *t=A;A=B;B=t; }
    N[u]=A[(size_t)TOT*NR+0]; printf("U%d (|U|=%d): %llu\n",u,nu[u],N[u]); free(A);free(B); }
  long long span = (long long)N[0] - 40LL*N[1] + 390LL*N[2] - 1080LL*N[3];
  printf("N_span %lld\n",span); return 0; }
