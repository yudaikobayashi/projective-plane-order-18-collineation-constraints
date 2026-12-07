/* search pi_x in PGL(2,16), x in Z19^*, pi_1=id, all T_d = {pi_{x+d} pi_x^{-1}} sharply transitive.
   Uses lemma (ex.c): sharply transitive subsets of PGammaL(2,16) are cosets of Singer C17 (prune with it). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int N,R,reps[4096],P[4080][17],idx3[17][17][17],INV[4080],ID,der[4080],sing[4080];
static int *MUL;
#define M(a,b) MUL[(a)*4080+(b)]
static int pi[19]; static int T[19][20],tn[19]; static long nodes,sols,lvl[20];
static int comp(int a,int b){int c[17];for(int u=0;u<17;u++)c[u]=P[a][P[b][u]];return idx3[c[0]][c[1]][c[2]];}
static int ok_add(int d,int e){
  if(e==ID)return 0; /* lemma: no T_d is a subgroup */
  for(int i=0;i<tn[d];i++){int t=T[d][i]; if(!der[M(INV[t],e)])return 0;}
  if(tn[d]>=2){int a=T[d][0],b=T[d][1]; if(sing[M(INV[a],e)]!=sing[M(INV[a],b)])return 0;}
  return 1;}
static void rec(int k){
  nodes++; lvl[k]++; if(k==3&&lvl[3]%200000==0){fprintf(stderr,"L3=%ld:",lvl[3]);for(int q=4;q<20;q++)fprintf(stderr," %ld",lvl[q]);fprintf(stderr,"%c",10);}
  if(k==19){sols++; if(sols<=3){printf("SOL:");for(int x=1;x<19;x++)printf(" %d",pi[x]);printf("\n");} return;}
  int cand[4080],nc=0;
  if(tn[1]>=2){int a=T[1][0],g=M(INV[a],T[1][1]),s=ID;
    for(int i=0;i<17;i++){cand[nc++]=M(M(a,s),pi[k-1]);s=M(s,g);}}
  else if(k==2){for(int r=0;r<R;r++)cand[nc++]=reps[r];}
  else for(int c=0;c<N;c++)cand[nc++]=c;
  for(int ci=0;ci<nc;ci++){int c=cand[ci];
    int good=1,added[40],na=0;
    for(int j=1;j<k&&good;j++){int d=k-j,d2=19-d;int e=M(c,INV[pi[j]]),e2=INV[e];
      if(!ok_add(d,e)){good=0;break;}
      T[d][tn[d]++]=e;added[na++]=d;
      if(!ok_add(d2,e2)){good=0;break;}
      T[d2][tn[d2]++]=e2;added[na++]=d2;}
    if(good){pi[k]=c;rec(k+1);}
    for(int i=0;i<na;i++)tn[added[i]]--;
  }
}
int main(){FILE*f=fopen("pgl.txt","r");
  MUL=malloc(sizeof(int)*4080*4080);
  if(fscanf(f,"%d %d",&N,&R)!=2)return 1;for(int i=0;i<R;i++)fscanf(f,"%d",&reps[i]);
  for(int i=0;i<N;i++)for(int u=0;u<17;u++)fscanf(f,"%d",&P[i][u]);
  for(int i=0;i<N;i++)idx3[P[i][0]][P[i][1]][P[i][2]]=i;
  for(int i=0;i<N;i++){int id=1;for(int u=0;u<17;u++)if(P[i][u]!=u)id=0;if(id)ID=i;
    int d=1;for(int u=0;u<17;u++)if(P[i][u]==u)d=0;der[i]=d;}
  for(int a=0;a<N;a++)for(int b=0;b<N;b++)M(a,b)=comp(a,b);
  for(int a=0;a<N;a++)for(int b=0;b<N;b++)if(M(a,b)==ID)INV[a]=b;
  for(int a=0;a<N;a++){sing[a]=-1-a; if(der[a]){int m=a,g=a;for(int i=0;i<17;i++){g=M(g,a);if(g<m&&g!=ID)m=g;}sing[a]=m;}}
  fprintf(stderr,"init ok N=%d R=%d ID=%d\n",N,R,ID);
  memset(tn,0,sizeof tn);pi[1]=ID;rec(2);
  printf("nodes %ld sols %ld\n",nodes,sols);for(int k=2;k<20;k++)printf("lvl%d %ld\n",k,lvl[k]);
  return 0;
}
