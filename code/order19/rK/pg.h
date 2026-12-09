/* PG(3,3) helpers: 40 points (normalized: first nonzero = 1), planes = dual points. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define NP 40
static int PV[NP][4];          /* point vectors */
static int vidx[81];           /* vector code -> point index (normalized), -1 for 0 */
static int vsgn[81];           /* sign s.t. v = sgn * PV[idx] */
static int inc[NP][NP];        /* inc[plane][point] = 1 if dot==0 */
static int dotp[NP][NP];       /* dot mod 3 */
static int planesThrough[NP][13];
static int pointsOn[NP][13];
static int enc(const int *v){ return v[0]+3*v[1]+9*v[2]+27*v[3]; }
static void pg_init(void){
    int n=0; for(int c=0;c<81;c++){vidx[c]=-1;}
    for(int c=1;c<81;c++){ int v[4]={c%3,(c/3)%3,(c/9)%3,(c/27)%3}; int f=0; for(int i=0;i<4;i++) if(v[i]){f=v[i];break;}
        if(f==1){ memcpy(PV[n],v,sizeof v); n++; } }
    /* order: make e1..e4 indices 0..3 then rest */
    int ord[NP], m=0; int E[4][4]={{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}};
    int tmp[NP][4]; memcpy(tmp,PV,sizeof PV);
    for(int e=0;e<4;e++) for(int i=0;i<NP;i++) if(!memcmp(tmp[i],E[e],sizeof E[e])) ord[m++]=i;
    /* then the rest of line e1e2 (x3=x4=0), then plane x4=0, then rest */
    for(int pass=0;pass<3;pass++) for(int i=0;i<NP;i++){
        int isE=0; for(int k=0;k<4;k++) if(ord[k]==i) isE=1; if(isE) continue;
        int *v=tmp[i]; int cls = (v[2]==0&&v[3]==0)?0:(v[3]==0?1:2);
        if(cls==pass) ord[m++]=i; }
    for(int i=0;i<NP;i++) memcpy(PV[i],tmp[ord[i]],sizeof PV[i]);
    for(int i=0;i<NP;i++){ int c=enc(PV[i]); vidx[c]=i; vsgn[c]=1; int w[4]; for(int k=0;k<4;k++) w[k]=(3-PV[i][k])%3; c=enc(w); vidx[c]=i; vsgn[c]=-1; }
    for(int a=0;a<NP;a++) for(int b=0;b<NP;b++){ int d=0; for(int k=0;k<4;k++) d+=PV[a][k]*PV[b][k]; dotp[a][b]=d%3; inc[a][b]=(d%3==0); }
    for(int a=0;a<NP;a++){ int c1=0,c2=0; for(int b=0;b<NP;b++){ if(inc[b][a]) planesThrough[a][c1++]=b; if(inc[a][b]) pointsOn[a][c2++]=b; } }
}
/* Gram vector code of point p: 10 entries v_k v_l (k<=l) base 3 */
static int gram_code(int p){ int c=0,pw=1; for(int k=0;k<4;k++) for(int l=k;l<4;l++){ c+=((PV[p][k]*PV[p][l])%3)*pw; pw*=3; } return c; }
#define NR 59049
static int addc(int a,int b){ int c=0,pw=1; for(int i=0;i<10;i++){ c+=(((a%3)+(b%3))%3)*pw; a/=3;b/=3;pw*=3;} return c; }
static int negc(int a){ int c=0,pw=1; for(int i=0;i<10;i++){ c+=((3-a%3)%3)*pw; a/=3; pw*=3;} return c; }
