/* c15QV: double-lex DFS over rows of the 9x9 content matrix with d-side (OQ) labels carried along.
   usage: dfs MAXD PSD chunk_lo chunk_hi outdir TL
   chunks = depth-2 nodes in DFS order. Own implementation (independent of c15Q). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <windows.h>
#define NRMAX 2000
#define NLMAX 3800
static int NR, NL;
static int code[NRMAX][9], RT[NRMAX][9], RO[NRMAX][9], RV[NRMAX][9], rnorm[NRMAX];
static int lab[NLMAX][12], lnorm[NLMAX];
static signed char ip[NLMAX][NLMAX];
static int grp_of_norm[64]; static int gstart[6], gcnt[5];   /* labels sorted by norm groups */
static short *lst; static int *loff; /* loff[(l*5+g)*38+v] .. +1 */
static const int TT[7]={0,0,1,0,1,2,1}, OO[7]={0,1,0,2,1,0,2}, VV[7]={0,1,2,2,3,4,4};
typedef struct { short l[9]; unsigned char s[12]; unsigned char tw, tb; } Rec;
typedef struct { Rec *a; long n, cap; } Buf;
static Buf buf[10];
static int MAXD, PSD; static long long cnt[10]; static double TL; static clock_t t0; static int aborted=0;
static int sel[9]; static FILE *fout;
static void push(Buf *b, Rec *r){ if(b->n==b->cap){ b->cap=b->cap?b->cap*2:1024; b->a=realloc(b->a,b->cap*sizeof(Rec)); } b->a[b->n++]=*r; }
/* extend labels of depth k (buf[k]) by new row r into buf[k+1]; returns count */
static long extend(int k, int r){
  Buf *in=&buf[k], *out=&buf[k+1]; out->n=0;
  int q=32-rnorm[r]; if(q<0||q>=64||grp_of_norm[q]<0) return 0; int g=grp_of_norm[q];
  int tgt[9]; for(int i=0;i<k;i++){ int s=0; for(int j=0;j<9;j++) s+=RV[sel[i]][j]*RV[r][j]; tgt[i]=14-s; if(tgt[i]<0||tgt[i]>37) return 0; }
  for(long a=0;a<in->n;a++){
    Rec *p=&in->a[a]; const short *cl; int nc;
    if(k==0){ cl=NULL; nc=gcnt[g]; }
    else { int o=(p->l[0]*5+g)*38+tgt[0]; cl=lst+loff[o]; nc=loff[o+1]-loff[o]; }
    for(int ci=0;ci<nc;ci++){
      int c = cl? cl[ci] : gstart[g]+ci;
      int ok=1; for(int i=1;i<k;i++) if(ip[c][p->l[i]]!=tgt[i]){ok=0;break;} if(!ok) continue;
      const int *v=lab[c];
      for(int z=0;z<12;z++) if(p->s[z]+v[z]>9){ok=0;break;} if(!ok) continue;
      Rec nr; nr.tw=0; nr.tb=0;
      for(int kk=0;kk<4;kk++) for(int cc=0;cc<2;cc++){ int bit=kk*2+cc, x=3*kk+cc;
        if(p->tw>>bit&1){ if(v[x]<v[x+1]){ok=0;break;} if(v[x]==v[x+1]) nr.tw|=1<<bit; } }
      if(!ok) continue;
      for(int bb=0;bb<3&&ok;bb++) if(p->tb>>bb&1){ int cmp=0;
        for(int z=0;z<3;z++){ int A=v[3*bb+z], B=v[3*bb+3+z]; if(A!=B){cmp=A>B?1:-1;break;} }
        if(cmp<0) ok=0; else if(cmp==0) nr.tb|=1<<bb; }
      if(!ok) continue;
      memcpy(nr.l,p->l,sizeof nr.l); nr.l[k]=(short)c; for(int z=0;z<12;z++) nr.s[z]=p->s[z]+v[z];
      push(out,&nr);
    }
  }

  return out->n;
}
static double lmax(double G[9][9]){ /* largest eigenvalue of P1 G P1 (Jacobi) */
  double A[9][9], m[9]={0}, tot=0; for(int i=0;i<9;i++){ for(int j=0;j<9;j++) m[i]+=G[i][j]; tot+=m[i]; }
  for(int i=0;i<9;i++) for(int j=0;j<9;j++) A[i][j]=G[i][j]-m[i]/9-m[j]/9+tot/81;
  for(int sw=0;sw<60;sw++){ double off=0; for(int i=0;i<9;i++) for(int j=i+1;j<9;j++) off+=A[i][j]*A[i][j]; if(off<1e-22) break;
    for(int p=0;p<9;p++) for(int q=p+1;q<9;q++){ if(fabs(A[p][q])<1e-300) continue;
      double th=(A[q][q]-A[p][p])/(2*A[p][q]); double t=(th>=0?1:-1)/(fabs(th)+sqrt(th*th+1)); double c=1/sqrt(t*t+1), s=t*c;
      for(int k=0;k<9;k++){ double x=A[k][p], y=A[k][q]; A[k][p]=c*x-s*y; A[k][q]=s*x+c*y; }
      for(int k=0;k<9;k++){ double x=A[p][k], y=A[q][k]; A[p][k]=c*x-s*y; A[q][k]=s*x+c*y; } } }
  double mx=-1e9; for(int i=0;i<9;i++) if(A[i][i]>mx) mx=A[i][i]; return mx; }
static int chunk_lo, chunk_hi, chunk_id=-1;
static void dfs(int k, int start, int *colT, int *colO, int tie, double G[9][9]){
  cnt[k]++;
  if(k==2){ chunk_id++; if(chunk_id<chunk_lo||chunk_id>=chunk_hi){ cnt[k]--; return; } }
  if(k==MAXD){ if(fout){ for(int i=0;i<k;i++) fprintf(fout,"%d ",sel[i]); fprintf(fout,"%ld\n",buf[k].n);} return; }
  if(aborted) return;
  if((cnt[k]&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>TL){ aborted=1; return; }
  for(int r=start;r<NR;r++){
    int ok=1; for(int j=0;j<9;j++) if(colT[j]+RT[r][j]>2||colO[j]+RO[r][j]>2){ok=0;break;} if(!ok) continue;
    for(int p=0;p<8;p++) if((tie>>p&1)&&code[r][p]<code[r][p+1]){ok=0;break;} if(!ok) continue;
    double H[9][9]; for(int i=0;i<9;i++) for(int j=0;j<9;j++) H[i][j]=G[i][j]+RV[r][i]*RV[r][j];
    sel[k]=r;
    if(extend(k,r)==0) continue;
    if(PSD && k+1>=PSD && lmax(H)>18+1e-9) continue;
    int nT[9],nO[9],nt=0; for(int j=0;j<9;j++){nT[j]=colT[j]+RT[r][j]; nO[j]=colO[j]+RO[r][j];}
    for(int p=0;p<8;p++) if((tie>>p&1)&&code[r][p]==code[r][p+1]) nt|=1<<p;
    dfs(k+1,r,nT,nO,nt,H);
  }
}
int main(int argc,char**argv){
  SetPriorityClass(GetCurrentProcess(), BELOW_NORMAL_PRIORITY_CLASS);
  MAXD=atoi(argv[1]); PSD=atoi(argv[2]); chunk_lo=atoi(argv[3]); chunk_hi=atoi(argv[4]); const char*od=argv[5]; TL=atof(argv[6]);
  FILE*f=fopen("tables.txt","r"); if(fscanf(f,"%d",&NR)!=1) return 1;
  for(int r=0;r<NR;r++){ rnorm[r]=0; for(int j=0;j<9;j++){ if(fscanf(f,"%d",&code[r][j])!=1) return 1; RT[r][j]=TT[code[r][j]]; RO[r][j]=OO[code[r][j]]; RV[r][j]=VV[code[r][j]]; rnorm[r]+=RV[r][j]*RV[r][j]; } }
  if(fscanf(f,"%d",&NL)!=1) return 1;
  for(int l=0;l<NL;l++){ lnorm[l]=0; for(int z=0;z<12;z++){ if(fscanf(f,"%d",&lab[l][z])!=1) return 1; lnorm[l]+=lab[l][z]*lab[l][z]; } }
  fclose(f);
  for(int i=0;i<64;i++) grp_of_norm[i]=-1; int ns[5]={12,14,18,20,22}; int pos=0;
  for(int g=0;g<5;g++){ grp_of_norm[ns[g]]=g; gstart[g]=pos; gcnt[g]=0; while(pos<NL&&lnorm[pos]==ns[g]){pos++;gcnt[g]++;} }
  if(pos!=NL){ fprintf(stderr,"label order\n"); return 1; }
  for(int a=0;a<NL;a++) for(int b=0;b<NL;b++){ int s=0; for(int z=0;z<12;z++) s+=lab[a][z]*lab[b][z]; ip[a][b]=(signed char)s; }
  loff=calloc((size_t)NL*5*38+1,sizeof(int)); lst=malloc((size_t)NL*NL*sizeof(short)); long pp=0;
  for(int l=0;l<NL;l++) for(int g=0;g<5;g++) for(int v=0;v<38;v++){ loff[(l*5+g)*38+v]=pp; for(int c=gstart[g];c<gstart[g]+gcnt[g];c++) if(ip[l][c]==v) lst[pp++]=(short)c; }
  loff[NL*5*38]=pp;
  Rec root; memset(&root,0,sizeof root); root.tw=0xff; root.tb=7; push(&buf[0],&root);
  char fn[512]; sprintf(fn,"%s/leaves_%d_%d.txt",od,chunk_lo,chunk_hi); fout=fopen(fn,"w");
  int cT[9]={0},cO[9]={0}; double G[9][9]={{0}}; t0=clock();
  dfs(0,0,cT,cO,0xff,G);
  fclose(fout);
  printf("chunks %d..%d (total depth-2 nodes seen %d) aborted %d time %.1f nodes:",chunk_lo,chunk_hi,chunk_id+1,aborted,(double)(clock()-t0)/CLOCKS_PER_SEC);
  for(int k=0;k<=MAXD;k++) printf(" %lld",cnt[k]); printf("\n");
  if(!aborted){ sprintf(fn,"%s/done_%d_%d.txt",od,chunk_lo,chunk_hi); f=fopen(fn,"w"); fprintf(f,"ok\n"); fclose(f); }
  return 0; }
