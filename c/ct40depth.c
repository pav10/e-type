/* MW128: depth of class-c*t height-40 points from ct40 output ("SOL" lines on stdin).
   x = X/D^2, X = (c t + p^2) D^2 + c^-2 D'^2;  y = Y/D^3, Y^2 + D^3 Y = X^3 + (t^65 + a6) D^6 (solved over F2);
   p_i = <P, Q_i> = 20 - deg gcd(X - x_Qi D^2, Y - y_Qi D^3) for the 128 minimal points of
   results/mw128_ct40_export.txt;  P in pi^k L*  <=>  N_k p == 0 mod 2^{e_k};  depth = 1 + max such k.
   One representative per F4-shift class (solutions differing only in g0) is processed.
   Usage: ct40depth results/mw128_ct40_export.txt < sols.txt   -> "DEPTH <sol fields> d" lines. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define MOD 0x1FFF
static int EXP[8190], LOG[4096]; static int A6=(1<<10)|(1<<9)|(1<<5)|(1<<4)|(1<<3);
static int mulraw(int x,int y){int r=0;while(y){if(y&1)r^=x;y>>=1;x<<=1;if(x&0x1000)x^=MOD;}return r;}
static inline int mul(int x,int y){return (x&&y)?EXP[LOG[x]+LOG[y]]:0;}
static inline int inv_(int x){return EXP[(4095-LOG[x])%4095];}
static inline int pw(int x,long e){if(!x)return e%4095?0:1;return EXP[(int)(((long)LOG[x]*(e%4095))%4095)];}
static void init(void){int gen;for(gen=2;gen<4096;gen++){int ok=1;int ps[4]={3,5,7,13};for(int i=0;i<4;i++){int r=1,b=gen;long e=4095/ps[i];while(e){if(e&1)r=mulraw(r,b);b=mulraw(b,b);e>>=1;}if(r==1)ok=0;}if(ok)break;}
 int v=1;for(int i=0;i<4095;i++){EXP[i]=EXP[i+4095]=v;LOG[v]=i;v=mulraw(v,gen);}}
#define MX 200
typedef struct{int c[MX];int n;}Poly;   /* n = number of coefficients (degree+1), trimmed */
static void trim(Poly*a){while(a->n>0&&a->c[a->n-1]==0)a->n--;}
static void pset(Poly*a,const int*c,int n){memset(a,0,sizeof(*a));memcpy(a->c,c,n*sizeof(int));a->n=n;trim(a);}
static void padd(const Poly*a,const Poly*b,Poly*r){Poly t;memset(&t,0,sizeof t);int n=a->n>b->n?a->n:b->n;for(int i=0;i<n;i++)t.c[i]=(i<a->n?a->c[i]:0)^(i<b->n?b->c[i]:0);t.n=n;trim(&t);*r=t;}
static void pmul(const Poly*a,const Poly*b,Poly*r){Poly t;memset(&t,0,sizeof t);if(!a->n||!b->n){*r=t;return;}for(int i=0;i<a->n;i++)if(a->c[i])for(int j=0;j<b->n;j++)if(b->c[j])t.c[i+j]^=mul(a->c[i],b->c[j]);t.n=a->n+b->n-1;trim(&t);*r=t;}
static int gcddeg(Poly a,Poly b){trim(&a);trim(&b);while(b.n>0){int lb=inv_(b.c[b.n-1]);for(int i=a.n-1;i>=b.n-1;i--){int q=mul(a.c[i],lb);if(q)for(int j=0;j<b.n;j++)a.c[i-b.n+1+j]^=mul(q,b.c[j]);}trim(&a);Poly t=a;a=b;b=t;}return a.n-1;}
static Poly QX[128],QY[128]; static int E_[6]; static uint64_t NK[6][128][128];
/* solve Y^2 + D3 Y = RHS, deg Y <= dy; returns 0 if no solution */
static int solveY(const Poly*D3,const Poly*RHS,int dy,Poly*Y){
  int nv=12*(dy+1), ne=12*RHS->n; if(ne<12*(2*dy+1))ne=12*(2*dy+1); int nw=(nv+1+63)/64;
  uint64_t *M=calloc((size_t)ne*nw,8);
  for(int i=0;i<=dy;i++)for(int b=0;b<12;b++){int col=12*i+b,e=1<<b;int e2=mul(e,e);
    for(int bb=0;bb<12;bb++)if(e2>>bb&1)M[(size_t)(12*(2*i)+bb)*nw+col/64]^=1ULL<<(col%64);
    for(int j=0;j<D3->n;j++){int v=mul(D3->c[j],e);for(int bb=0;bb<12;bb++)if(v>>bb&1)M[(size_t)(12*(i+j)+bb)*nw+col/64]^=1ULL<<(col%64);}}
  for(int n=0;n<RHS->n;n++)for(int bb=0;bb<12;bb++)if(RHS->c[n]>>bb&1)M[(size_t)(12*n+bb)*nw+nv/64]^=1ULL<<(nv%64);
  int *pivrow=malloc(nv*sizeof(int));int r=0;
  for(int col=0;col<nv&&r<ne;col++){int pr=-1;for(int i=r;i<ne;i++)if(M[(size_t)i*nw+col/64]>>(col%64)&1){pr=i;break;}
    pivrow[col]=-1;if(pr<0)continue;
    if(pr!=r)for(int w=0;w<nw;w++){uint64_t t=M[(size_t)r*nw+w];M[(size_t)r*nw+w]=M[(size_t)pr*nw+w];M[(size_t)pr*nw+w]=t;}
    for(int i=0;i<ne;i++)if(i!=r&&(M[(size_t)i*nw+col/64]>>(col%64)&1))for(int w=0;w<nw;w++)M[(size_t)i*nw+w]^=M[(size_t)r*nw+w];
    pivrow[col]=r;r++;}
  for(int i=r;i<ne;i++)if(M[(size_t)i*nw+nv/64]>>(nv%64)&1){free(M);free(pivrow);return 0;}
  int yc[MX]={0};for(int col=0;col<nv;col++)if(pivrow[col]>=0&&(M[(size_t)pivrow[col]*nw+nv/64]>>(nv%64)&1))yc[col/12]|=1<<(col%12);
  pset(Y,yc,dy+1);free(M);free(pivrow);return 1;}
int main(int argc,char**argv){
  init(); FILE*f=fopen(argv[1],"r"); int cnt; if(fscanf(f,"%d",&cnt)!=1)return 1;
  for(int i=0;i<128;i++)for(int w=0;w<2;w++){int n;if(fscanf(f,"%d",&n)!=1)return 1;int c[MX];for(int j=0;j<n;j++)if(fscanf(f,"%d",&c[j])!=1)return 1;pset(w?&QY[i]:&QX[i],c,n);}
  for(int k=0;k<6;k++){int kk;if(fscanf(f,"%d %d",&kk,&E_[k])!=2)return 1;for(int r=0;r<128;r++)for(int c=0;c<128;c++){unsigned long long v;if(fscanf(f,"%llu",&v)!=1)return 1;NK[k][r][c]=v;}}
  fclose(f);
  char line[1024]; int last[14]={-1}; long nproc=0;
  while(fgets(line,sizeof line,stdin)){
    if(strncmp(line,"SOL ",4))continue; int v[15]; if(sscanf(line+4,"%d %d %d %d %d %d %d %d %d %d %d %d %d %d %d",&v[0],&v[1],&v[2],&v[3],&v[4],&v[5],&v[6],&v[7],&v[8],&v[9],&v[10],&v[11],&v[12],&v[13],&v[14])!=15)continue;
    if(!memcmp(last,v,14*sizeof(int)))continue;  /* same apart from g0: F4-shift class already done */
    memcpy(last,v,14*sizeof(int));
    int g16=v[0],c=inv_(pw(g16,4)); int e1=v[1],e2=v[2],e3=v[3],e4=v[4];
    int pc[17]={0}; pc[16]=v[5];pc[10]=v[6];pc[9]=v[7];pc[8]=v[8];pc[6]=v[9];pc[5]=v[10];pc[4]=v[11];pc[2]=v[12];pc[1]=v[13];pc[0]=v[14];
    int dc[5]={e4,e3,e2,e1,1}; Poly D,p,Dp,D2,D3,D6,X,t1,t2,RHS,Y; pset(&D,dc,5); pset(&p,pc,17);
    int dpc[4]={e3,0,e1,0}; pset(&Dp,dpc,4);
    pmul(&D,&D,&D2); pmul(&D2,&D,&D3); pmul(&D3,&D3,&D6);
    pmul(&p,&p,&t1); int ct[2]={0,c}; Poly CT; pset(&CT,ct,2); padd(&t1,&CT,&t1); pmul(&t1,&D2,&X);
    pmul(&Dp,&Dp,&t2); int ic2=inv_(mul(c,c)); for(int i=0;i<t2.n;i++)t2.c[i]=mul(ic2,t2.c[i]); padd(&X,&t2,&X);
    pmul(&X,&X,&t1); pmul(&t1,&X,&t1); int tc[66]={0}; tc[0]=A6; tc[65]=1; Poly T65; pset(&T65,tc,66); pmul(&T65,&D6,&t2); padd(&t1,&t2,&RHS);
    if(!solveY(&D3,&RHS,(RHS.n-1)/2,&Y)){printf("NOY %s",line);continue;}
    int pv[128];
    for(int i=0;i<128;i++){Poly A,B,u; pmul(&QX[i],&D2,&u); padd(&X,&u,&A); pmul(&QY[i],&D3,&u); padd(&Y,&u,&B); pv[i]=20-gcddeg(A,B);}
    int depth=1;
    for(int k=1;k<6;k++){uint64_t m=(1ULL<<E_[k])-1; int ok=1; for(int r=0;r<128&&ok;r++){uint64_t s=0;for(int cc=0;cc<128;cc++)s+=NK[k][r][cc]*(uint64_t)(int64_t)pv[cc]; if(s&m)ok=0;} if(ok)depth=k+1; else break;}
    line[strlen(line)-1]=0; printf("DEPTH %s %d\n",line+4,depth); nproc++; if(nproc%2000==0)fflush(stdout);
  }
  return 0;}
