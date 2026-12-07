#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXN 6400
#define W ((MAXN+63)/64)
int N,R,reps[64],P[MAXN][17],inpgl[MAXN];
uint64_t cellset[289][W],conf[MAXN][W];
long nodes,sols,nonsub,without;int chosen[17];
int isgroup(){ /* check S={id}+chosen closed */
  int S[17][17];for(int u=0;u<17;u++)S[0][u]=u;
  for(int i=0;i<16;i++)for(int u=0;u<17;u++)S[i+1][u]=P[chosen[i]][u];
  for(int a=0;a<17;a++)for(int b=0;b<17;b++){int c[17];for(int u=0;u<17;u++)c[u]=S[a][S[b][u]];
    int f=0;for(int k=0;k<17&&!f;k++){if(!memcmp(c,S[k],sizeof c))f=1;} if(!f)return 0;}
  return 1;}
void rec(int depth,int*covered,uint64_t*allowed){
  nodes++;
  if(depth==16){sols++; if(!isgroup())nonsub++; int o=0;for(int i=0;i<16;i++)if(!inpgl[chosen[i]])o=1; without+=o; return;}
  int best=-1,bc=1<<30;
  for(int c=0;c<289;c++){ if(c/17==c%17||covered[c])continue;
    int k=0;for(int w=0;w<W;w++)k+=__builtin_popcountll(allowed[w]&cellset[c][w]);
    if(k<bc){bc=k;best=c;if(k<=1)break;}}
  if(bc==0)return;
  uint64_t a[W],na[W];for(int w=0;w<W;w++)a[w]=allowed[w]&cellset[best][w];
  for(int w=0;w<W;w++)while(a[w]){int b=__builtin_ctzll(a[w]);a[w]&=a[w]-1;int i=w*64+b;
    for(int u=0;u<17;u++)covered[17*u+P[i][u]]=1;
    for(int x=0;x<W;x++)na[x]=allowed[x]&~conf[i][x];
    chosen[depth]=i;rec(depth+1,covered,na);
    for(int u=0;u<17;u++)covered[17*u+P[i][u]]=0;}
}
int main(){FILE*f=fopen("der.txt","r");fscanf(f,"%d %d",&N,&R);for(int i=0;i<R;i++)fscanf(f,"%d",&reps[i]);
  for(int i=0;i<N;i++){for(int u=0;u<17;u++)fscanf(f,"%d",&P[i][u]);fscanf(f,"%d",&inpgl[i]);}
  for(int i=0;i<N;i++)for(int u=0;u<17;u++){int c=17*u+P[i][u];cellset[c][i/64]|=1ULL<<(i%64);}
  for(int i=0;i<N;i++)for(int u=0;u<17;u++){int c=17*u+P[i][u];for(int w=0;w<W;w++)conf[i][w]|=cellset[c][w];}
  for(int r=0;r<R;r++){int i0=reps[r];int covered[289]={0};uint64_t al[W];
    for(int w=0;w<W;w++)al[w]=0;for(int i=0;i<N;i++)al[i/64]|=1ULL<<(i%64);
    for(int w=0;w<W;w++)al[w]&=~conf[i0][w];
    for(int u=0;u<17;u++)covered[17*u+P[i0][u]]=1;
    nodes=sols=nonsub=without=0;chosen[0]=i0;rec(1,covered,al);
    printf("rep %d inPGL %d: sols %ld nonsubgroup %ld with-outside %ld nodes %ld\n",i0,inpgl[i0],sols,nonsub,without,nodes);fflush(stdout);}
}
