/* fourier: histogram of (n1,n2) = #projective points of PG(R-1,3) with q(v)=1 / q(v)=2, over ALL
   quadratic forms q(v) = sum_{i<=j} A_ij v_i v_j (A in F3^{R(R+1)/2}).  Used for the character-sum count
   N_R(N) = 3^{-D} sum_A [z^N] prod_p 1/(1 - z w^{q_A(p)}) of Gram-0 multisets (independent of gen.c).
   usage: fourier R > hist.txt   (lines: n1 n2 count) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int main(int argc,char**argv){ int R=atoi(argv[1]); int P3=1; for(int i=0;i<R;i++) P3*=3;
  int np=0; static int mono[121][15]; int D=R*(R+1)/2;
  for(int c=1;c<P3;c++){ int v[5],t=c; for(int i=0;i<R;i++){v[i]=t%3;t/=3;} int f=0; for(int i=0;i<R;i++) if(v[i]){f=v[i];break;} if(f!=1) continue;
    int k=0; for(int i=0;i<R;i++) for(int j=i;j<R;j++) mono[np][k++]=(v[i]*v[j])%3; np++; }
  static uint64_t hist[122][122]; int q[121]; memset(q,0,sizeof q); int dig[15]; memset(dig,0,sizeof dig);
  long long total=1; for(int i=0;i<D;i++) total*=3;
  for(long long it=0; it<total; it++){
    int n1=0,n2=0; for(int p=0;p<np;p++){ if(q[p]==1) n1++; else if(q[p]==2) n2++; } hist[n1][n2]++;
    /* odometer increment */
    for(int k=0;k<D;k++){ dig[k]++; if(dig[k]<3){ for(int p=0;p<np;p++) q[p]=(q[p]+mono[p][k])%3; break; }
      dig[k]=0; for(int p=0;p<np;p++) q[p]=(q[p]+mono[p][k])%3; /* 2->0: -2m = +m mod 3 */ }
  }
  printf("np %d D %d\n",np,D);
  for(int a=0;a<=np;a++) for(int b=0;b<=np;b++) if(hist[a][b]) printf("%d %d %llu\n",a,b,(unsigned long long)hist[a][b]);
  return 0; }
