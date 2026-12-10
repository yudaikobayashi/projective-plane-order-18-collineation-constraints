/* 4-row sub-configurations of K / K^T (rows+cols permutations), same canon as o19sub/classify.py:
   key = min over 24 row orders of (columns as 4-digit tuples sorted descending).
   usage: scan4 Kfile outprefix [skipfile]
   outputs: <prefix>_types.txt  (cover count, key, shape, mincubes, firstclasses) sorted by cover desc, all types with cover>=2 + top
            <prefix>_greedy.txt (greedy cover sequence)
            <prefix>_summary.txt */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>
typedef struct { uint64_t w[3]; } Key;
typedef struct { uint64_t w[3]; int cls; int pad; } Rec;
static int NK; static int (*Kall)[17][17];
static int perms[24][4];
static int cmpkey(const void*a,const void*b){const uint64_t*x=a,*y=b;for(int i=0;i<3;i++){if(x[i]<y[i])return -1;if(x[i]>y[i])return 1;}return 0;}
static int cmprec(const void*a,const void*b){int c=cmpkey(a,b); if(c) return c; return ((Rec*)a)->cls-((Rec*)b)->cls;}
static Key pack(int *c){Key k={{0,0,0}};for(int i=0;i<17;i++){int w=i/6;k.w[w]=(k.w[w]<<10)|c[i];}return k;}
static void canon(int M[17][17], int *r, Key *out){
  Key best; int have=0;
  for(int p=0;p<24;p++){
    int c[17];
    for(int j=0;j<17;j++){c[j]=M[r[perms[p][0]]][j]*125+M[r[perms[p][1]]][j]*25+M[r[perms[p][2]]][j]*5+M[r[perms[p][3]]][j];}
    for(int i=1;i<17;i++){int v=c[i],j=i-1;while(j>=0&&c[j]<v){c[j+1]=c[j];j--;}c[j+1]=v;}
    Key k=pack(c); if(!have||cmpkey(&k,&best)<0){best=k;have=1;}
  }
  *out=best;
}
static void unpack(Key k,int *c){for(int i=16;i>=0;i--){int w=i/6;int pos=(i%6);int n=(w==2)?5:6;c[i]=(k.w[w]>>(10*(n-1-pos)))&1023;}}
static void keystr(Key k,char*s){int c[17];unpack(k,c);char*p=s;for(int i=0;i<17;i++){if(i)*p++='|';p+=sprintf(p,"%d%d%d%d",c[i]/125,(c[i]/25)%5,(c[i]/5)%5,c[i]%5);}*p=0;}
/* row type: 0=43 1=333 2=4222 3=33222 4=3222222 5=other */
static const char*TN[6]={"43","333","4222","33222","3222222","?"};
static const double CAN[6]={56,4912,92016,1612744,-1,-1}, AL[6]={1008,88320,1656288,29029392,-1,-1};
static int rtype(int *v){int c4=0,c3=0,c2=0;for(int j=0;j<17;j++){if(v[j]==4)c4++;else if(v[j]==3)c3++;else if(v[j]==2)c2++;}
  if(c4==1&&c3==1&&c2==0)return 0; if(c3==3&&c4==0&&c2==0)return 1; if(c4==1&&c2==3&&c3==0)return 2; if(c3==2&&c2==3)return 3; if(c3==1&&c2==6)return 4; return 5;}
static void shape(Key k,char*s,double*cost){int c[17];unpack(k,c);int t[4];for(int a=0;a<4;a++){int v[17];for(int j=0;j<17;j++){int d=c[j];for(int q=0;q<3-a;q++)d/=5;v[j]=d%5;}t[a]=rtype(v);}
  double best=-1;for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(a!=b&&CAN[t[a]]>0&&AL[t[b]]>0){double n=CAN[t[a]]*AL[t[b]];if(best<0||n<best)best=n;}
  *cost=best; int ts[4];memcpy(ts,t,sizeof ts);for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(ts[j]<ts[i]){int x=ts[i];ts[i]=ts[j];ts[j]=x;}
  sprintf(s,"[%s,%s,%s,%s]",TN[ts[0]],TN[ts[1]],TN[ts[2]],TN[ts[3]]);}
int main(int argc,char**argv){
  int n=0,P[4]={0,1,2,3};
  /* perms */ for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++)if(a!=b&&a!=c&&a!=d&&b!=c&&b!=d&&c!=d){perms[n][0]=a;perms[n][1]=b;perms[n][2]=c;perms[n][3]=d;n++;}
  (void)P;
  FILE*f=fopen(argv[1],"r"); char line[4096]; int cap=20000; Kall=malloc(sizeof(*Kall)*cap); NK=0;
  while(fgets(line,sizeof line,f)){char*tok=NULL,*s=strtok(line," \t\r\n");while(s){tok=s;s=strtok(NULL," \t\r\n");} if(!tok)continue;
    int i=0,j=0;for(char*p=tok;*p;p++){if(*p==','){i++;j=0;}else{Kall[NK][i][j++]=*p-'0';}} NK++;}
  fclose(f);
  int *skip=calloc(NK,sizeof(int)); if(argc>3){FILE*g=fopen(argv[3],"r");int x;while(fscanf(g,"%d",&x)==1)if(x>=0&&x<NK)skip[x]=1;fclose(g);}
  int nsub=0; static int subs[2380][4]; for(int a=0;a<17;a++)for(int b=a+1;b<17;b++)for(int c=b+1;c<17;c++)for(int d=c+1;d<17;d++){subs[nsub][0]=a;subs[nsub][1]=b;subs[nsub][2]=c;subs[nsub][3]=d;nsub++;}
  Key **pk=malloc(sizeof(Key*)*NK); int *pn=calloc(NK,sizeof(int));
  #pragma omp parallel for schedule(dynamic,4)
  for(int i=0;i<NK;i++){ if(skip[i]){pk[i]=NULL;continue;}
    Key*buf=malloc(sizeof(Key)*2*nsub); int m=0; static int dummy; (void)dummy;
    int T[17][17]; for(int a=0;a<17;a++)for(int b=0;b<17;b++)T[a][b]=Kall[i][b][a];
    for(int s=0;s<nsub;s++){canon(Kall[i],subs[s],&buf[m++]);canon(T,subs[s],&buf[m++]);}
    qsort(buf,m,sizeof(Key),cmpkey); int u=0; for(int q=0;q<m;q++) if(u==0||cmpkey(&buf[q],&buf[u-1])) buf[u++]=buf[q];
    pk[i]=buf; pn[i]=u; }
  long tot=0; for(int i=0;i<NK;i++)tot+=pn[i];
  Rec*R=malloc(sizeof(Rec)*tot); long t=0; for(int i=0;i<NK;i++){for(int q=0;q<pn[i];q++){memcpy(R[t].w,pk[i][q].w,24);R[t].cls=i;t++;} free(pk[i]);}
  qsort(R,tot,sizeof(Rec),cmprec);
  /* group */
  long nt=0; long*start=malloc(sizeof(long)*(tot+1)); for(long q=0;q<tot;q++) if(q==0||cmpkey(&R[q],&R[q-1])) start[nt++]=q; start[nt]=tot;
  int nact=0; for(int i=0;i<NK;i++) if(!skip[i]) nact++;
  char fn[512]; sprintf(fn,"%s_summary.txt",argv[2]); FILE*S=fopen(fn,"w");
  fprintf(S,"classes %d active %d  (class,type) pairs %ld  distinct types %ld\n",NK,nact,tot,nt);
  /* coverage distribution */
  long hist[64]={0}; for(long k=0;k<nt;k++){long c=start[k+1]-start[k]; int b=0; while((1L<<(b+1))<=c)b++; hist[b]++;}
  fprintf(S,"coverage histogram (bucket [2^b,2^(b+1))):\n"); for(int b=0;b<64;b++) if(hist[b]) fprintf(S,"  >=%ld: %ld\n",1L<<b,hist[b]);
  /* sort types by coverage */
  long*ord=malloc(sizeof(long)*nt); for(long k=0;k<nt;k++)ord[k]=k;
  int cmpord(const void*a,const void*b){long x=*(long*)a,y=*(long*)b; long cx=start[x+1]-start[x],cy=start[y+1]-start[y]; return cx<cy?1:cx>cy?-1:0;}
  qsort(ord,nt,sizeof(long),cmpord);
  sprintf(fn,"%s_types.txt",argv[2]); FILE*TF=fopen(fn,"w");
  for(long z=0;z<nt;z++){long k=ord[z]; long c=start[k+1]-start[k]; if(z>=2000&&c<2)break; char ks[200],sh[64];double cost; keystr(*(Key*)&R[start[k]],ks); shape(*(Key*)&R[start[k]],sh,&cost);
    fprintf(TF,"%ld %s %s %.3g",c,ks,sh,cost); fprintf(TF," :"); for(long q=start[k];q<start[k+1]&&q<start[k]+40;q++)fprintf(TF," %d",R[q].cls); fprintf(TF,"\n");}
  fclose(TF);
  /* min cost per class and best-pair cheapest type hist */
  double*mc=malloc(sizeof(double)*NK); for(int i=0;i<NK;i++)mc[i]=-1;
  for(long k=0;k<nt;k++){char sh[64];double cost;shape(*(Key*)&R[start[k]],sh,&cost); if(cost<0)continue; for(long q=start[k];q<start[k+1];q++){int i=R[q].cls; if(mc[i]<0||cost<mc[i])mc[i]=cost;}}
  fprintf(S,"per-class min 4-row cube count (cheapest (A,B) pair):\n"); {double lv[]={56448,4945920,92752128,433827840,8.2e9,1.5e11,1e99}; long cnt[8]={0}; for(int i=0;i<NK;i++){if(skip[i])continue; int b=0; if(mc[i]<0){cnt[7]++;continue;} while(mc[i]>lv[b])b++; cnt[b]++;}
    for(int b=0;b<7;b++) fprintf(S,"  <=%.3g: %ld\n",lv[b],cnt[b]); fprintf(S,"  no modelled pair: %ld\n",cnt[7]);}
  /* query keys (file Qkey.txt style, one per line) */
  if(argc>4){FILE*qf=fopen(argv[4],"r");char qs[256];while(fscanf(qf,"%255s",qs)==1){int c[17];for(int i=0;i<17;i++){c[i]=(qs[i*5]-'0')*125+(qs[i*5+1]-'0')*25+(qs[i*5+2]-'0')*5+(qs[i*5+3]-'0');}
      Key qk=pack(c); long lo=0,hi=nt; while(lo<hi){long md=(lo+hi)/2; if(cmpkey(&R[start[md]],&qk)<0)lo=md+1; else hi=md;}
      fprintf(S,"query %s: ",qs); if(lo<nt&&!cmpkey(&R[start[lo]],&qk)){fprintf(S,"%ld classes:",start[lo+1]-start[lo]);for(long q=start[lo];q<start[lo+1];q++)fprintf(S," %d",R[q].cls);}else fprintf(S,"0 classes"); fprintf(S,"\n");}
    fclose(qf);}
  double ths[4]={1e99,4.34e8,9.28e7,4.95e6};
  long*gain=malloc(sizeof(long)*nt); char*cov=calloc(NK,1);
  double*tc=malloc(sizeof(double)*nt); for(long k=0;k<nt;k++){char sh[64];shape(*(Key*)&R[start[k]],sh,&tc[k]);}
  for(int th=0;th<4;th++){
  for(int i=0;i<NK;i++) cov[i]=skip[i];
  int left=0; for(int i=0;i<NK;i++) if(!cov[i]){ if(th>0 && (mc[i]<0||mc[i]>ths[th])) cov[i]=1; else left++; }
  int coverable=left;
  for(long k=0;k<nt;k++) gain[k]=(th>0&&(tc[k]<0||tc[k]>ths[th]))?0:start[k+1]-start[k];
  sprintf(fn,"%s_greedy%d.txt",argv[2],th); FILE*G=fopen(fn,"w"); int step=0; double sumcost=0; int nocost=0; int milestone[3]={0,0,0};
  while(left>0){ long bestk=-1,bg=0;
    for(long z=0;z<nt;z++){long k=ord[z]; if(start[k+1]-start[k]<=bg) break; if(gain[k]<=bg) continue;
      long g=0; for(long q=start[k];q<start[k+1];q++) if(!cov[R[q].cls]) g++; gain[k]=g; if(g>bg){bg=g;bestk=k;} }
    if(bg<=1){ fprintf(G,"... remaining %d classes need 1 type each\n",left); step+=left;
      for(int i=0;i<NK;i++) if(!cov[i]){ if(mc[i]>0) sumcost+=mc[i]; else nocost++; } left=0; break; }
    for(long q=start[bestk];q<start[bestk+1];q++) if(!cov[R[q].cls]){cov[R[q].cls]=1;left--;}
    char ks[200],sh[64];double cost; keystr(*(Key*)&R[start[bestk]],ks); shape(*(Key*)&R[start[bestk]],sh,&cost); if(cost>0)sumcost+=cost; else nocost++;
    step++; if(step<=2000) fprintf(G,"%d gain %ld left %d %s %.3g %s\n",step,bg,left,sh,cost,ks);
    for(int m=0;m<3;m++){double fr[3]={0.5,0.9,0.99}; if(!milestone[m] && coverable-left>=fr[m]*coverable) milestone[m]=step;}
  }
  fclose(G);
  fprintf(S,"greedy (type cost <= %.3g): coverable classes %d, cover size %d (50%%: %d, 90%%: %d, 99%%: %d), sum of cube counts %.4g, types w/o modelled pair %d\n",ths[th],coverable,step,milestone[0],milestone[1],milestone[2],sumcost,nocost);
  }
  /* per-class min cost sum */
  {double s=0; for(int i=0;i<NK;i++) if(!skip[i]&&mc[i]>0) s+=mc[i]; fprintf(S,"sum over classes of per-class min cube count: %.4g\n",s);}
  fclose(S); return 0;
}
