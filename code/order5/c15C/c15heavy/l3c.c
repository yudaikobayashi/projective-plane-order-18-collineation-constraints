/* c15heavy: C port of layers 2-3 of c15Q/lift2.py analyse() for one level-1 class.
   usage: l3c JOB.txt DONE.txt KEEPPREFIX [lo] [chunk_from chunk_to]
     JOB.txt from export.py.  The solution space F3^dim is enumerated in the same order as lift2.py
     (coef[0] most significant).  Chunk c = coefficient indices [c*3^lo, (c+1)*3^lo).
     For each finished chunk one line "c L2pts L2 L3nodes local L3 psd border sec" is appended to DONE
     (after the chunk's PSD survivors, if any, were written to KEEPPREFIX_<c>.txt, one B per line, 729 digits).
     Chunks already in DONE are skipped (resumable).
   Checks per layer-3 node (as lift2.py): delta<=5 both sides (off-diagonal of B^T B and B B^T),
     r<=13 both sides (rank mod 3 of U^T G U), r==13 => disc==1, then lambda_max(P1 B^T B P1) <= 18+1e-9. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static int nv, dim, nchk;
static int FI[32], FJ[32], IS21[32];
static int FIX[9][9][3];
static int OPTN[32][3], OPT[32][3][3][3];
static int NB[32][32];             /* nullspace basis rows: NB[r][v] */
static int CRHO[4], CD[4]; static int *CV[4];   /* CV[c][v*d*d + a*d + b] */

static void load(const char *fn){
  FILE *f=fopen(fn,"r"); if(!f){perror(fn);exit(1);}
  if(fscanf(f,"%d %d %d",&nv,&dim,&nchk)!=3){fprintf(stderr,"bad job\n");exit(1);}
  for(int v=0;v<nv;v++) fscanf(f,"%d %d",&FI[v],&FJ[v]);
  for(int v=0;v<nv;v++) fscanf(f,"%d",&IS21[v]);
  for(int i=0;i<9;i++)for(int j=0;j<9;j++)for(int s=0;s<3;s++) fscanf(f,"%d",&FIX[i][j][s]);
  for(int v=0;v<nv;v++)for(int x=0;x<3;x++){ fscanf(f,"%d",&OPTN[v][x]);
    for(int s=0;s<OPTN[v][x];s++) for(int e=0;e<3;e++) fscanf(f,"%d",&OPT[v][x][s][e]); }
  for(int r=0;r<dim;r++)for(int v=0;v<nv;v++) fscanf(f,"%d",&NB[r][v]);
  for(int c=0;c<nchk;c++){ fscanf(f,"%d %d",&CRHO[c],&CD[c]); int d=CD[c]; CV[c]=malloc(sizeof(int)*nv*d*d);
    for(int t=0;t<nv*d*d;t++) fscanf(f,"%d",&CV[c][t]); }
  fclose(f);
}

/* rank mod 3 of n x m matrix (destroys), returns rank; pivot columns into piv if non-null */
static int rank3(int n,int m,unsigned char *A,int *piv){
  int r=0;
  for(int c=0;c<m && r<n;c++){
    int p=-1; for(int i=r;i<n;i++) if(A[i*m+c]){p=i;break;}
    if(p<0) continue;
    if(p!=r) for(int k=0;k<m;k++){unsigned char t=A[r*m+k];A[r*m+k]=A[p*m+k];A[p*m+k]=t;}
    if(A[r*m+c]==2) for(int k=c;k<m;k++) A[r*m+k]=(unsigned char)((2*A[r*m+k])%3);
    for(int i=r+1;i<n;i++){ int f=A[i*m+c]; if(!f) continue; int g=3-f;
      for(int k=c;k<m;k++) A[i*m+k]=(unsigned char)((A[i*m+k]+g*A[r*m+k])%3); }
    if(piv) piv[r]=c; r++;
  }
  return r;
}
static int det3(int n,unsigned char *A){
  int d=1;
  for(int c=0;c<n;c++){
    int p=-1; for(int i=c;i<n;i++) if(A[i*n+c]){p=i;break;}
    if(p<0) return 0;
    if(p!=c){ for(int k=0;k<n;k++){unsigned char t=A[c*n+k];A[c*n+k]=A[p*n+k];A[p*n+k]=t;} d=3-d; }
    d=(d*A[c*n+c])%3; int inv=A[c*n+c];
    for(int i=c+1;i<n;i++){ int f=(A[i*n+c]*inv)%3; if(!f) continue; int g=3-f;
      for(int k=c;k<n;k++) A[i*n+k]=(unsigned char)((A[i*n+k]+g*A[c*n+k])%3); }
  }
  return d%3;
}

/* g[j][k][s]: entry ((j,0),(k,s)) of a block-circulant 27x27 matrix; full ((j,b),(k,c)) = g[j][k][(c-b)%3] */
#define GE(g,p,q) g[(p)/3][(q)/3][((q)%3-(p)%3+3)%3]

static int form_ok(int g[9][9][3], int *rout){
  static unsigned char H[26*26], H2[26*26], S[26*26]; int piv[26];
  int g26=GE(g,26,26);
  for(int p=0;p<26;p++){ int gp=GE(g,p,26);
    for(int q=0;q<26;q++){ int v=GE(g,p,q)-gp-GE(g,26,q)+g26; v%=3; if(v<0)v+=3; H[p*26+q]=(unsigned char)v; } }
  memcpy(H2,H,sizeof(H));
  int r=rank3(26,26,H2,piv); *rout=r;
  if(r>13) return 0;
  if(r==13){
    for(int a=0;a<r;a++)for(int b=0;b<r;b++) S[a*r+b]=H[piv[a]*26+piv[b]];
    if(det3(r,S)!=1) return 0;
  }
  return 1;
}

/* Jacobi eigenvalues, symmetric n x n */
static double lam_max(int n,double *A){
  for(int sweep=0;sweep<100;sweep++){
    double off=0,tot=0;
    for(int p=0;p<n;p++)for(int q=0;q<n;q++){ double x=A[p*n+q]*A[p*n+q]; tot+=x; if(p!=q) off+=x; }
    if(off<=1e-26*tot || off<1e-30) break;
    for(int p=0;p<n-1;p++)for(int q=p+1;q<n;q++){
      double apq=A[p*n+q]; if(fabs(apq)<1e-300) continue;
      double th=(A[q*n+q]-A[p*n+p])/(2*apq);
      double t=(th>=0?1.0:-1.0)/(fabs(th)+sqrt(th*th+1)); double c=1/sqrt(t*t+1), s=t*c;
      for(int k=0;k<n;k++){ double akp=A[k*n+p],akq=A[k*n+q]; A[k*n+p]=c*akp-s*akq; A[k*n+q]=s*akp+c*akq; }
      for(int k=0;k<n;k++){ double apk=A[p*n+k],aqk=A[q*n+k]; A[p*n+k]=c*apk-s*aqk; A[q*n+k]=s*apk+c*aqk; }
    }
  }
  double m=-1e300; for(int i=0;i<n;i++) if(A[i*n+i]>m) m=A[i*n+i]; return m;
}

static long long cnt_nodes,cnt_local,cnt_L3,cnt_psd,cnt_border;
static FILE *keepf; static char keepname[1024], keeptmp[1100];

static void eval(int c[9][9][3]){
  static int g1[9][9][3], g2[9][9][3];
  cnt_nodes++;
  /* g1 = B^T B first rows: g1[j][k][s] = sum_i sum_a c_ij[-a] c_ik[s-a] */
  int mx=0;
  for(int j=0;j<9;j++)for(int k=0;k<9;k++)for(int s=0;s<3;s++){
    int t=0; for(int i=0;i<9;i++){ const int *x=c[i][j],*y=c[i][k];
      t+=x[0]*y[s]+x[2]*y[(s+2)%3]+x[1]*y[(s+1)%3]; }   /* a=0: x[0]y[s]; a=1: x[2]y[s-1]; a=2: x[1]y[s-2] */
    g1[j][k][s]=t; if(!(j==k&&s==0) && t>mx) mx=t; }
  if(mx>5) { /* still need G2 for nothing: delta fails */ return; }
  /* g2 = B B^T first rows: g2[i][l][d] = sum_j sum_b c_ij[b] c_lj[b-d] */
  for(int i=0;i<9;i++)for(int l=0;l<9;l++)for(int d=0;d<3;d++){
    int t=0; for(int j=0;j<9;j++){ const int *x=c[i][j],*y=c[l][j];
      t+=x[0]*y[(3-d)%3]+x[1]*y[(4-d)%3]+x[2]*y[(5-d)%3]; }
    g2[i][l][d]=t; if(!(i==l&&d==0) && t>mx) mx=t; }
  if(mx>5) return;
  cnt_local++;
  int r1,r2;
  if(!form_ok(g1,&r1)) return;
  if(!form_ok(g2,&r2)) return;
  cnt_L3++;
  /* PSD: P1 G1 P1 */
  static double M[27*27]; double rm[27], tm=0;
  for(int p=0;p<27;p++){ rm[p]=0; for(int q=0;q<27;q++) rm[p]+=GE(g1,p,q); rm[p]/=27; tm+=rm[p]; }
  tm/=27;
  for(int p=0;p<27;p++)for(int q=0;q<27;q++) M[p*27+q]=GE(g1,p,q)-rm[p]-rm[q]+tm;
  double lm=lam_max(27,M);
  if(fabs(lm-18)<1e-6) cnt_border++;
  if(lm<=18+1e-9){
    cnt_psd++;
    if(!keepf){ keepf=fopen(keeptmp,"w"); if(!keepf){perror(keeptmp);exit(1);} }
    for(int p=0;p<27;p++)for(int q=0;q<27;q++){ int i=p/3,a=p%3,j=q/3,b=q%3; fputc('0'+c[i][j][(b-a+3)%3],keepf); }
    fputc('\n',keepf);
  }
}

int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage\n");return 1;}
  load(argv[1]);
  int lo=dim<9?dim:9; if(argc>4) lo=atoi(argv[4]); if(lo>dim) lo=dim;
  long long chunk=1; for(int i=0;i<lo;i++) chunk*=3;
  long long total=1; for(int i=0;i<dim;i++) total*=3;
  long long nch=total/chunk;
  long long c0=0,c1=nch; if(argc>6){c0=atoll(argv[5]); c1=atoll(argv[6]); if(c1>nch)c1=nch;}
  char *done=calloc(nch,1);
  FILE *df=fopen(argv[2],"r");
  if(df){ char line[512]; while(fgets(line,sizeof line,df)){ long long c; if(sscanf(line,"%lld",&c)==1 && c>=0 && c<nch) done[c]=1; } fclose(df); }
  int n21[32],m21=0,vfree[32],mf=0; for(int v=0;v<nv;v++){ if(IS21[v]) n21[m21++]=v; else vfree[mf++]=v; }
  int coef[32], x[32];
  for(long long ch=c0; ch<c1; ch++){
    if(done[ch]) continue;
    clock_t t0=clock();
    cnt_nodes=cnt_local=cnt_L3=cnt_psd=cnt_border=0; long long L2pts=0,L2=0;
    snprintf(keepname,sizeof keepname,"%s_%lld.txt",argv[3],ch); snprintf(keeptmp,sizeof keeptmp,"%s.tmp",keepname); keepf=NULL;
    for(long long idx=ch*chunk; idx<(ch+1)*chunk; idx++){
      long long t=idx; for(int r=dim-1;r>=0;r--){ coef[r]=(int)(t%3); t/=3; }
      for(int v=0;v<nv;v++){ int s=0; for(int r=0;r<dim;r++) s+=coef[r]*NB[r][v]; x[v]=s%3; }
      if(dim==0) for(int v=0;v<nv;v++) x[v]=0;
      int ok=1; for(int k=0;k<m21;k++) if(!x[n21[k]]){ok=0;break;}
      if(!ok) continue;
      L2pts++;
      for(int cc=0;cc<nchk && ok;cc++){
        int d=CD[cc]; static unsigned char Sk[32*32];
        for(int a=0;a<d;a++)for(int b=0;b<d;b++){ int s=0; for(int v=0;v<nv;v++) if(x[v]) s+=x[v]*CV[cc][v*d*d+a*d+b]; Sk[a*d+b]=(unsigned char)(s%3); }
        if(rank3(d,d,Sk,NULL)>CRHO[cc]) ok=0;
      }
      if(!ok) continue;
      L2++;
      int c[9][9][3]; memcpy(c,FIX,sizeof c);
      for(int k=0;k<mf;k++){ int v=vfree[k]; if(OPTN[v][x[v]]<1){fprintf(stderr,"missing opt\n");exit(1);}
        memcpy(c[FI[v]][FJ[v]],OPT[v][x[v]][0],sizeof(int)*3); }
      int sel[32]; for(int k=0;k<m21;k++) sel[k]=0;
      for(;;){
        for(int k=0;k<m21;k++){ int v=n21[k]; memcpy(c[FI[v]][FJ[v]],OPT[v][x[v]][sel[k]],sizeof(int)*3); }
        eval(c);
        int k=m21-1; while(k>=0){ sel[k]++; if(sel[k]<OPTN[n21[k]][x[n21[k]]]) break; sel[k]=0; k--; }
        if(k<0) break;
      }
    }
    if(keepf){ fclose(keepf); remove(keepname); if(rename(keeptmp,keepname)){perror("rename");exit(1);} }
    df=fopen(argv[2],"a"); if(!df){perror(argv[2]);exit(1);}
    fprintf(df,"%lld %lld %lld %lld %lld %lld %lld %lld %.1f\n",ch,L2pts,L2,cnt_nodes,cnt_local,cnt_L3,cnt_psd,cnt_border,(double)(clock()-t0)/CLOCKS_PER_SEC);
    fclose(df);
  }
  printf("FINISHED %lld chunks\n",nch);
  return 0;
}
