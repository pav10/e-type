/* MW128: class-c*t points of height 40 (four simple poles), branch e1 != 0, e2 = 0 (translation-normalised).
   C port of scripts/mw128_ct40_slice.py (PLAN 8.16).  For each slice (g16, e1, g9):
     stage 1: E25, E19, E21 are F2-affine in (g8, e3, g6, e4) -> affine space S;
     stage 2: E17, E13, E11, E9, E7 are exactly F2-affine in (g4, g2, g0) (no term of their chains contains two of
              x_0, x_4, x_8), columns computed incrementally;
     then all E_m (odd m <= 95), Tr F_0 = 0, D squarefree and D | (D^[2])^2 + c^2 Psi D'^2 are checked.
   Field: GF(2^12) with PARI's modulus a^12+...+1 (elements as 12-bit ints, same as scripts/_gf4096.py).
   Usage: ct40 g16 part nparts [e1]   (all cube e1 != 0 and all three g9, slices with index % nparts == part)
   Output: lines "SOL g16 e1 e2 e3 e4 g16 g10 g9 g8 g6 g5 g4 g2 g1 g0" and "SLICE g16 e1 g9 |S| nstage2 nsol". */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define MOD 0x1FFF
static int EXP[8190], LOG[4096], TRT[4096];
static int A6 = (1<<10)|(1<<9)|(1<<5)|(1<<4)|(1<<3);
static int mulraw(int x, int y){ int r=0; while(y){ if(y&1) r^=x; y>>=1; x<<=1; if(x&0x1000) x^=MOD; } return r; }
static inline int mul(int x,int y){ return (x&&y)? EXP[LOG[x]+LOG[y]] : 0; }
static inline int inv_(int x){ return EXP[(4095-LOG[x])%4095]; }
static inline int pw(int x,long e){ if(!x) return e%4095? 0:1; return EXP[(int)(((long)LOG[x]*(e%4095))%4095)]; }
static int R2K[13];  /* exponent for x^(1/2^k) = x^(2^(12-k)) */
static inline int root2k(int x,int k){ k%=12; if(!k||!x) return x; return EXP[(int)(((long)LOG[x]*R2K[k])%4095)]; }
static void init(void){
  int gen; for(gen=2;gen<4096;gen++){ int ok=1; int ps[4]={3,5,7,13}; for(int i=0;i<4;i++){ int r=1,b=gen; long e=4095/ps[i]; while(e){ if(e&1) r=mulraw(r,b); b=mulraw(b,b); e>>=1;} if(r==1) ok=0;} if(ok) break; }
  int v=1; for(int i=0;i<4095;i++){ EXP[i]=EXP[i+4095]=v; LOG[v]=i; v=mulraw(v,gen); }
  for(int k=1;k<12;k++){ long e=1; for(int i=0;i<12-k;i++) e=e*2%4095; R2K[k]=(int)e; }
  for(int x=0;x<4096;x++){ int s=0,y=x; for(int i=0;i<12;i++){ s^=y; y=mul(y,y);} TRT[x]=s&1; }
}
/* Laurent coefficients x_n, n in [-80, 32], stored at X[n+OFF] */
#define OFF 128
#define XS 300
#define TAILK 40
typedef struct { int x[XS]; int nz[XS]; int nnz; } Xc;
static void xbuild(Xc *X, int c, const int g[17], const int e[4]){
  memset(X->x,0,sizeof(X->x));
  int p[TAILK+1]; int e1=e[0],e2=e[1],e3=e[2],e4=e[3];
  p[0]=0; p[1]=e1; p[2]=mul(e1,e1); p[3]=mul(e1,p[2])^mul(e2,p[1])^e3; p[4]=mul(e1,p[3])^mul(e2,p[2])^mul(e3,p[1]);
  for(int k=5;k<=TAILK;k++) p[k]=mul(e1,p[k-1])^mul(e2,p[k-2])^mul(e3,p[k-3])^mul(e4,p[k-4]);
  int ic=inv_(c);
  for(int i=0;i<=16;i++) if(g[i]) X->x[2*i+OFF]=mul(g[i],g[i]);
  for(int k=2;k<=TAILK;k++){ int v=mul(ic,p[k-1]); if(v) X->x[-2*k+OFF]=mul(v,v); }
  X->x[1+OFF]^=c;
  X->nnz=0; for(int i=0;i<XS;i++) if(X->x[i]) X->nz[X->nnz++]=i-OFF;
}
static inline int xg(const Xc *X,int n){ int i=n+OFF; return (i>=0&&i<XS)? X->x[i]:0; }
static int Fco(const Xc *X,int n){
  int s=0; for(int t=0;t<X->nnz;t++){ int b=X->nz[t]; int a=n-2*b; int xa=xg(X,a); if(xa){ int xb=X->x[b+OFF]; s^=mul(xa,mul(xb,xb)); } }
  if(n==65) s^=1; if(n==0) s^=A6; return s;
}
static int Em(const Xc *X,int m){ int s=0; for(int k=0; m*(1<<k)<=96; k++) s^=root2k(Fco(X,m*(1<<k)),k); return s; }
/* affine solve over F2: cols[i] (nv bits unknowns), f0; returns number of solutions written to sols (cap) */
static int asolve(const uint64_t *cols,int nv,uint64_t f0,uint64_t *sols,int cap,int *dimnull){
  uint64_t pv[64]={0}, pc[64]={0}; uint64_t nul[64]; int nn=0;
  for(int i=0;i<nv;i++){ uint64_t v=cols[i], cb=1ULL<<i;
    for(int hb=63;hb>=0;hb--) if(pv[hb] && (v>>hb&1)){ v^=pv[hb]; cb^=pc[hb]; }
    if(!v) nul[nn++]=cb; else { int hb=63-__builtin_clzll(v); pv[hb]=v; pc[hb]=cb; } }
  uint64_t v=f0, cb=0; for(int hb=63;hb>=0;hb--) if(pv[hb] && (v>>hb&1)){ v^=pv[hb]; cb^=pc[hb]; }
  *dimnull=nn; if(v) return 0;
  if(nn>20){ fprintf(stderr,"null space too large %d\n",nn); exit(2); }
  int ns=1; sols[0]=cb;
  for(int j=0;j<nn;j++){ if(2*ns>cap){ fprintf(stderr,"cap\n"); exit(3);} for(int s=0;s<ns;s++) sols[ns+s]=sols[s]^nul[j]; ns*=2; }
  return ns;
}
/* --- polynomials mod D (degree 4, monic), arrays of length <= 300 --- */
static int pdeg(const int *a,int n){ while(n>0&&a[n-1]==0) n--; return n; }
static void pmodD(int *a,int n,const int D[5]){ for(int i=n-1;i>=4;i--){ int q=a[i]; if(q){ for(int j=0;j<=4;j++) a[i-4+j]^=mul(q,D[j]); } } }
static void mulmod(const int a[4],const int b[4],int r[4],const int D[5]){ int t[8]={0}; for(int i=0;i<4;i++) if(a[i]) for(int j=0;j<4;j++) if(b[j]) t[i+j]^=mul(a[i],b[j]); pmodD(t,8,D); for(int i=0;i<4;i++) r[i]=t[i]; }
static int gcd_is1(const int *A,int na,const int *B,int nb){
  int a[8]={0},b[8]={0}; memcpy(a,A,na*sizeof(int)); memcpy(b,B,nb*sizeof(int)); na=pdeg(a,na); nb=pdeg(b,nb);
  while(nb>0){ int lb=inv_(b[nb-1]); for(int i=na-1;i>=nb-1;i--){ int q=mul(a[i],lb); if(q) for(int j=0;j<nb;j++) a[i-nb+1+j]^=mul(q,b[j]); }
    na=pdeg(a,na); int t[8]; memcpy(t,a,8*sizeof(int)); memcpy(a,b,8*sizeof(int)); memcpy(b,t,8*sizeof(int)); int tn=na; na=nb; nb=tn; }
  return na==1;
}
static int pole_ok(int c,const int g[17],const int e[4]){
  int D[5]={e[3],e[2],e[1],e[0],1}; int Dp[4]={D[1],0,D[3],0};   /* derivative: odd coefficients */
  if(!gcd_is1(D,5,Dp,4)) return 0;
  int pm[20]={0}; for(int i=0;i<=16;i++) pm[i]=g[i]; pmodD(pm,17,D);
  int pd[20]={0}; for(int i=1;i<=16;i+=2) pd[i-1]=g[i]; pmodD(pd,16,D);
  int a[4],b[4],t[4]; memcpy(a,pm,16);
  int p2[4],p8[4]; mulmod(a,a,p2,D); mulmod(p2,p2,t,D); mulmod(t,t,p8,D);
  int q2[4],q4[4]; memcpy(a,pd,16); mulmod(a,a,q2,D); mulmod(q2,q2,q4,D);
  int t4[20]={0}; t4[4]=pw(c,4); pmodD(t4,5,D);
  int Psi[4]; int ic4=inv_(pw(c,4));
  for(int i=0;i<4;i++) Psi[i]=p8[i]^p2[i]^t4[i]^(i==1?c:0)^mul(ic4,q4[i]);
  int H[4]={0}; for(int k=2;k<=4;k++) if(((k*(k-1)/2)&1)) H[k-2]=D[k];   /* Hasse 2nd derivative */
  int H2[4],Dp2[4],cP[4],r2[4]; mulmod(H,H,H2,D); mulmod(Dp,Dp,Dp2,D); int c2=mul(c,c);
  for(int i=0;i<4;i++) cP[i]=mul(c2,Psi[i]); mulmod(cP,Dp2,r2,D);
  for(int i=0;i<4;i++) if(H2[i]^r2[i]) return 0;
  (void)b; return 1;
}
static int full_check(int c,const int g[17],const int e[4]){
  Xc X; xbuild(&X,c,g,e);
  for(int m=1;m<96;m+=2) if(Em(&X,m)) return 0;
  if(TRT[Fco(&X,0)]) return 0;
  return pole_ok(c,g,e);
}
static const int ST2[5]={17,13,11,9,7};
int main(int argc,char**argv){
  init();
  int g16=atoi(argv[1]), part=atoi(argv[2]), nparts=atoi(argv[3]); int onlye1 = argc>4? atoi(argv[4]) : -1;
  int c=inv_(pw(g16,4)), g16_6=pw(g16,6), i16_6=inv_(g16_6), i16_2=inv_(mul(g16,g16));
  long sliceidx=0;
  static uint64_t S1[1<<20]; static uint64_t S2[1<<12];
  for(int e1=1;e1<4096;e1++){
    if(onlye1>=0 && e1!=onlye1) continue;
    int a=mul(g16_6,pw(e1,4)); if(LOG[a]%3) continue;
    int r=EXP[LOG[a]/3], w=EXP[1365]; int roots[3]={r,mul(r,w),mul(r,mul(w,w))};
    for(int ri=0;ri<3;ri++){
      if((sliceidx++)%nparts!=part) continue;
      int g9=roots[ri], g10=root2k(mul(g9,g16_6),2), g5=mul(pw(g9,4),i16_6);
      /* stage 1: unknown bits: g8 (0..11), e3 (12..23), g6 (24..35), e4 (36..47) */
      #define ST1EVAL(V,OUT) { uint64_t _v=(V); int g8=_v&0xFFF, e3=(_v>>12)&0xFFF, g6=(_v>>24)&0xFFF, e4=(_v>>36)&0xFFF; \
        int g[17]={0}; g[16]=g16; g[10]=g10; g[9]=g9; g[5]=g5; g[8]=g8; g[1]=mul(mul(c,pw(g8,4)),i16_2); g[6]=g6; \
        int e[4]={e1,0,e3,e4}; Xc X; xbuild(&X,c,g,e); OUT=(uint64_t)Em(&X,25)|((uint64_t)Em(&X,19)<<12)|((uint64_t)Em(&X,21)<<24); }
      uint64_t f0; ST1EVAL(0,f0); uint64_t cols[48];
      for(int i=0;i<48;i++){ uint64_t y; ST1EVAL(1ULL<<i,y); cols[i]=y^f0; }
      int dn; int ns=asolve(cols,48,f0,S1,1<<20,&dn);
      long nst2=0, nsol=0;
      for(int s=0;s<ns;s++){
        uint64_t v=S1[s]; uint64_t chk; ST1EVAL(v,chk); if(chk){ fprintf(stderr,"stage-1 affinity failure\n"); exit(4); }
        int g8=v&0xFFF, e3=(v>>12)&0xFFF, g6=(v>>24)&0xFFF, e4=(v>>36)&0xFFF;
        int g[17]={0}; g[16]=g16; g[10]=g10; g[9]=g9; g[5]=g5; g[8]=g8; g[1]=mul(mul(c,pw(g8,4)),i16_2); g[6]=g6;
        int e[4]={e1,0,e3,e4}; Xc X; xbuild(&X,c,g,e);
        /* base values (g4 = g2 = g0 = 0) of the 5 equations, and incremental columns */
        int base[5][4]; int basef[5]; uint64_t b0=0;
        for(int q=0;q<5;q++){ int m=ST2[q], s2=0; for(int k=0;m*(1<<k)<=96;k++){ base[q][k]=Fco(&X,m*(1<<k)); s2^=root2k(base[q][k],k);} basef[q]=s2; b0|=(uint64_t)s2<<(12*q); }
        uint64_t c2[36]; const int idx[3]={8,4,0};          /* x indices for g4, g2, g0 */
        for(int u=0;u<3;u++) for(int bit=0;bit<12;bit++){
          int gv=1<<bit, xv=mul(gv,gv), xv2=mul(xv,xv), aI=idx[u]; uint64_t col=0;
          for(int q=0;q<5;q++){ int m=ST2[q], s2=0;
            for(int k=0;m*(1<<k)<=96;k++){ int n=m*(1<<k), d=0;
              if(((n-aI)&1)==0){ int bb=(n-aI)/2; int xb=xg(&X,bb); if(xb) d^=mul(xv,mul(xb,xb)); }
              { int xa=xg(&X,n-2*aI); if(xa) d^=mul(xa,xv2); }
              s2^=root2k(base[q][k]^d,k); }
            col|=(uint64_t)(s2^basef[q])<<(12*q); }
          c2[12*u+bit]=col; }
        int dn2; int n2=asolve(c2,36,b0,S2,1<<12,&dn2);
        for(int t=0;t<n2;t++){
          nst2++; uint64_t w2=S2[t]; int gg[17]; memcpy(gg,g,sizeof(gg)); gg[4]=w2&0xFFF; gg[2]=(w2>>12)&0xFFF; gg[0]=(w2>>24)&0xFFF;
          Xc X2; xbuild(&X2,c,gg,e); for(int q=0;q<5;q++) if(Em(&X2,ST2[q])){ fprintf(stderr,"stage-2 affinity failure\n"); exit(5); }
          if(getenv("DBG") && !full_check(c,gg,e)) printf("REJ %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d\n",g16,e1,0,e3,e4,gg[16],gg[10],gg[9],gg[8],gg[6],gg[5],gg[4],gg[2],gg[1],gg[0]);
          if(full_check(c,gg,e)){ nsol++;
            printf("SOL %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d\n",g16,e1,0,e3,e4,gg[16],gg[10],gg[9],gg[8],gg[6],gg[5],gg[4],gg[2],gg[1],gg[0]); }
        }
      }
      printf("SLICE %d %d %d %d %ld %ld\n",g16,e1,g9,ns,nst2,nsol); fflush(stdout);
    }
  }
  return 0;
}
