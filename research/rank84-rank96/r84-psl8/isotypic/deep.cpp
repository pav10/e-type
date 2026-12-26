// Exhaust all F8-module structures on a binary six-space and test the line (1, a, 1+a).
#include <cassert>
#include <iostream>
#include <cstdint>
#include <algorithm>
#include <vector>
using namespace std;
using word=uint64_t;
int X[64][6], spanV[64], imageV[64], G[64];
word seen[7], perpendicular[64];
int S[64][1<<15];
int full, partial, surviving, total;
word bit(int i){return word(1)<<i;}
void setup(){
  for(int d=1; d<64; d++){
    for(int v=0; v<64; v++) if(!__builtin_parity(d&v)) perpendicular[d]|=bit(v);
    int k=0;
    for(int i=1;i<64;i*=2)for(int j=1;j<i;j*=2){
      int v=((d&i)?j:0)^((d&j)?i:0);
      for(int n=0;n<(1<<k);n++) S[d][(1<<k)+n]=S[d][n]^v;
      k++;
    }
    assert(k==15);
  }
}
int dotcol(int d){
  int r=0;
  for(int i=1;i<64;i*=2)if(__builtin_parity(d&G[i]))r|=i;
  return r;
}
void test(){
  ++total;
  for(int i=0;i<64;i++) G[spanV[i]]=imageV[i];
  for(int i=1;i<64;i*=2)assert(G[G[G[i]]]==(i^G[i]));
  word ok[64]; int tight=1;
  for(int d=1;d<64;d++){
    int e=dotcol(d),f=d^e;
    assert(e&&f);
    int b[6],c[6];
    for(int i=0;i<6;i++){
      b[i]=G[X[e][i]];
      c[i]=G[X[f][i]]^X[f][i];
    }
    word forbidden=0;
    for(int x:X[d])for(int y:b){
      for(int z:c)forbidden|=bit(x^y^z);
    }
    assert((forbidden&~perpendicular[d])==0);
    ok[d]=perpendicular[d]^forbidden;
    if(!ok[d]){
      full++; return;
    }
    if(__builtin_popcountll(ok[d])<__builtin_popcountll(ok[tight])) tight=d;
  }
  // Check all alternating S if no single d forced a short word.
  vector<int> valid;
  for(int n=0;n<(1<<15);n++)if(ok[tight]&bit(S[tight][n]))valid.push_back(n);
  for(int d=1;d<64 && !valid.empty();d++){
    size_t q=0;
    for(int n:valid)if(ok[d]&bit(S[d][n]))valid[q++]=n;
    valid.resize(q);
  }
  if(valid.empty())partial++;
  else{
    if(surviving<10){
      cout<<"survivor G";
      for(int i=1;i<64;i*=2)cout<<" "<<G[i];
      cout<<" forms "<<valid.size()<<" first "<<valid[0]<<endl;
    }
    surviving++;
  }
}
void rec(int k){
  if(k==6){test(); return;}
  int t=1<<k;
  int v=1;
  for(;v<64;v++)if(!(seen[k]&bit(v)))break;
  for(int a=0;a<t;a++)spanV[t+a]=spanV[a]^v;
  word s=seen[k];
  for(int a=0;a<t;a++)s|=bit(spanV[t+a]);
  for(int b=1;b<64;b++)if(!(s&bit(b))){
    word sb=s;
    for(int a=0;a<2*t;a++){
      spanV[2*t+a]=spanV[a]^b;
      sb|=bit(spanV[2*t+a]);
    }
    for(int c=1;c<64;c++)if(!(sb&bit(c))){
      word sc=sb;
      for(int a=0;a<4*t;a++){
        spanV[4*t+a]=spanV[a]^c;
        sc|=bit(spanV[4*t+a]);
      }
      for(int i=0;i<t;i++) imageV[i+t]=imageV[i]^b;
      for(int i=0;i<2*t;i++) imageV[i+2*t]=imageV[i]^c;
      for(int i=0;i<4*t;i++) imageV[i+4*t]=imageV[i]^v^b;
      seen[k+3]=sc;
      rec(k+3);
    }
  }
}
int main(){
  setup();seen[0]=1;
  for(int r=0;r<2;r++){
    for(int i=1;i<64;i++)for(int&x:X[i]){cin>>x;assert(cin&&0<=x&&x<64);}
    full=partial=surviving=total=0;
    rec(0);
    assert(total==62*60*48*32 && full+partial==total && surviving==0);
    cout<<"orbit "<<r<<" total "<<total<<" full "<<full<<" partial "<<partial<<" surviving "<<surviving<<endl;
  }
}
