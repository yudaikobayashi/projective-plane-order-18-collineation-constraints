// Independent C implementation of the r4#0 filters (NOTES sec3, sec5): for each kept level-2 cube
// (row 12: A4 in col 4, A3 in col 8; row 13: B4 in col 5, B3 in col 9):
//  (a) enumerate all (12,13) pairings (y4, x5, matching of the remaining 10+10 one-cell labels, branching over
//      differences in increasing order);
//  (b) for each pairing and each choice u of the pair placed in the 4-column of a third [4,3] row r (r = 14,15,16),
//      decide whether rows 12,13,r admit labels with R2(12,r), R2(13,r) exact (column-free, the 9 other shared
//      columns are interchangeable for rows 12,13,r);
//  (c) a pairing survives iff >= 3 distinct u are feasible (rows 14,15,16 put different pairs in cols 10,14,12).
// usage: tri.exe CUBEFILE START END   -> lines "i:k npairings nsurvive"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define P 19
typedef unsigned int U;
static int md(int a){a%=P; return a<0?a+P:a;}
static U bit(int d){return 1u<<md(d);}
static int pc(U x){return __builtin_popcount(x);}
static const U ZS = ((1u<<P)-1) & ~1u;   // Z_19^*
static int nsk; static U skW[2000], skV[2000];
static void gen_skel(void){
  for(int a=1;a<P;a++)for(int b=a+1;b<P;b++)for(int c=b+1;c<P;c++)for(int d=c+1;d<P;d++){
    int w[4]={a,b,c,d}; U dw=0; int ok=1;
    for(int i=0;i<4&&ok;i++)for(int j=0;j<4;j++) if(i!=j){U t=bit(w[j]-w[i]); if(dw&t){ok=0;break;} dw|=t;}
    if(!ok) continue; U W=(1u<<a)|(1u<<b)|(1u<<c)|(1u<<d);
    for(int e=1;e<P;e++)for(int f=e+1;f<P;f++)for(int g=f+1;g<P;g++){
      U V=(1u<<e)|(1u<<f)|(1u<<g); if(V&W) continue;
      int v[3]={e,f,g}; U dv=dw; int ok2=1;
      for(int i=0;i<3&&ok2;i++)for(int j=0;j<3;j++) if(i!=j){U t=bit(v[j]-v[i]); if(dv&t){ok2=0;break;} dv|=t;}
      if(ok2 && dv==ZS){skW[nsk]=W; skV[nsk]=V; nsk++;}
    }
  }
}
static int el(U m, int *o){int n=0; for(int x=1;x<P;x++) if(m>>x&1) o[n++]=x; return n;}
// ---- pairings ----
#define MAXPR 4000
static int npr, prY4[MAXPR], prX5[MAXPR], prX[MAXPR][10], prY[MAXPR][10];
static int cx[10], cy[10];
static void pair_rec(int depth, U needd, U freeX, U freeY, int y4, int x5){
  if(!needd){ if(npr<MAXPR){prY4[npr]=y4; prX5[npr]=x5; memcpy(prX[npr],cx,sizeof cx); memcpy(prY[npr],cy,sizeof cy);} npr++; return; }
  int d=__builtin_ctz(needd);        // smallest needed difference
  for(int x=1;x<P;x++) if(freeX>>x&1){ int y=md(x+d); if(y && (freeY>>y&1)){
      cx[depth]=x; cy[depth]=y; pair_rec(depth+1, needd&~(1u<<d), freeX&~(1u<<x), freeY&~(1u<<y), y4, x5);} }
}
static void pairings(U A4,U A3,U B4,U B3){
  npr=0; U R12=ZS&~A4&~A3, R13=ZS&~B4&~B3; int a4[4],b4[4]; el(A4,a4); el(B4,b4);
  for(int y4=1;y4<P;y4++) if((R13>>y4&1) && !(A4>>y4&1)){
    U D1=0; for(int i=0;i<4;i++) D1|=bit(y4-a4[i]);
    for(int x5=1;x5<P;x5++) if((R12>>x5&1) && !(B4>>x5&1)){
      U D2=0; for(int i=0;i<4;i++) D2|=bit(b4[i]-x5);
      if(D1&D2) continue;
      pair_rec(0, ZS&~D1&~D2, R12&~(1u<<x5), R13&~(1u<<y4), y4, x5);
    }
  }
}
// ---- 3-row column-free test ----
static int rx[9], ry[9];
static int match(int t, U labs, U l1, U l2){
  if(t==9) return 1;
  for(int w=1;w<P;w++) if(labs>>w&1){ if(w==rx[t]||w==ry[t]) continue;
    U a=bit(w-rx[t]), b=bit(w-ry[t]); if((l1&a)||(l2&b)) continue;
    if(match(t+1, labs&~(1u<<w), l1|a, l2|b)) return 1; }
  return 0;
}
static int feasible(int q, U A4, U B4){ // pairing q, pair index u placed in the 4-column -> any solution?
  return 0;
}
int main(int argc,char**argv){
  gen_skel(); fprintf(stderr,"skeletons %d\n",nsk);
  FILE*f=fopen(argv[1],"r"); int st=atoi(argv[2]), en=atoi(argv[3]); char line[256]; int ln=0;
  while(fgets(line,sizeof line,f)){
    if(ln<st||ln>=en){ln++; continue;} ln++;
    char name[32], s[4][64]; sscanf(line,"%31s %63s %63s %63s %63s",name,s[0],s[1],s[2],s[3]);
    U m[4]={0,0,0,0}; for(int z=0;z<4;z++){ char*tok=strtok(s[z],","); while(tok){m[z]|=1u<<atoi(tok); tok=strtok(NULL,",");} }
    U A4=m[0],A3=m[1],B4=m[2],B3=m[3]; int a4[4],b4[4]; el(A4,a4); el(B4,b4);
    pairings(A4,A3,B4,B3); if(npr>MAXPR){fprintf(stderr,"overflow\n"); return 1;}
    int nsurv=0;
    for(int q=0;q<npr;q++){
      int y4=prY4[q], x5=prX5[q], good=0;
      for(int u=0;u<10 && (good<3 || argc>4);u++){
        int x10=prX[q][u], y10=prY[q][u], found=0;
        int n=0; for(int v=0;v<10;v++) if(v!=u){rx[n]=prX[q][v]; ry[n]=prY[q][v]; n++;}
        for(int s2=0;s2<nsk && !found;s2++){
          U W=skW[s2], V=skV[s2]; if((W>>x10&1)||(W>>y10&1)) continue;
          int w[4]; el(W,w); U D1=0,D2=0; for(int i=0;i<4;i++){D1|=bit(w[i]-x10); D2|=bit(w[i]-y10);}
          U lab=ZS&~W&~V;
          for(int w4=1;w4<P && !found;w4++) if((lab>>w4&1) && !(A4>>w4&1) && w4!=y4){
            U e1=0; for(int i=0;i<4;i++) e1|=bit(w4-a4[i]); U e2=bit(w4-y4);
            if(pc(e1)<4 || (e1&D1) || (e2&D2)) continue;
            for(int w5=1;w5<P && !found;w5++) if((lab>>w5&1) && w5!=w4 && !(B4>>w5&1) && w5!=x5){
              U f1=bit(w5-x5), f2=0; for(int i=0;i<4;i++) f2|=bit(b4[i]-w5);
              // note direction: R2(13,r) difference = (row r label) - (row 13 label) = w5 - b
              f2=0; for(int i=0;i<4;i++) f2|=bit(w5-b4[i]);
              if((f1&(D1|e1)) || pc(f2)<4 || (f2&(D2|e2))) continue;
              if(match(0, lab&~(1u<<w4)&~(1u<<w5), D1|e1|f1, D2|e2|f2)) found=1;
            }
          }
        }
        good+=found;
      }
      if(good>=3) nsurv++;
      if(argc>4 && good>0) printf("POS %s %d %d\n",name,q,good);
    }
    printf("%s %d %d\n",name,npr,nsurv); fflush(stdout);
  }
  return 0;
}
