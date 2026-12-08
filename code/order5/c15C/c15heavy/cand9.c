/* all 9-subsets S of 0..26 with |1_S^T Ai 1_S - target| < tol (float prefilter of z9z3B/cand.py candidates). returns count, masks in out */
#include <math.h>
static const double *AI; static double TG, TOL; static long long *OUT; static int MAXO, CNT; static int S[9];
static void rec(int k,int start,double q){
  if(k==9){ if(fabs(q-TG)<TOL){ if(CNT<MAXO){ long long m=0; for(int i=0;i<9;i++) m|=1LL<<S[i]; OUT[CNT]=m; } CNT++; } return; }
  for(int x=start;x<=27-(9-k);x++){ double d=AI[x*27+x]; for(int i=0;i<k;i++) d+=2*AI[x*27+S[i]]; S[k]=x; rec(k+1,x+1,q+d); }
}
__declspec(dllexport) int cand9(const double *ai,double target,double tol,long long *out,int maxo){
  AI=ai; TG=target; TOL=tol; OUT=out; MAXO=maxo; CNT=0; rec(0,0,0.0); return CNT;
}
