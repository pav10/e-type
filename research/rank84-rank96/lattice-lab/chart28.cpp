// The constant-coefficient case. Local constraints give a 7-bit allowed mask
// for the fourth difference of the scalar at t^3 on a chosen set of 5 blocks.
#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <cassert>
#include <ctime>
#include <fstream>
#include <iostream>
#include <array>
using namespace std;
using mask=array<uint64_t,6>;
constexpr int q=28,N5=q*q*q*q*q,N6=q*N5;
uint8_t occ[N5];
uint64_t seen[(N6+63)/64];
int group[336][29];
int lifts[q][12][q],cnt[q];
int pos[42][7],charts[21][5];
int red(int x){return (x%7+7)%7;}
mask allowed[21][128];mask all;
void init(){
 ifstream g("outputs/c28group.bin",ios::binary);g.read((char*) group,sizeof(group));assert(g.good());
 ifstream f("outputs/masks28.bin",ios::binary);f.read((char*)occ,sizeof(occ));assert(f.good());
 for(auto& A:group)for(int i=0;i<q;i++)if(A[i+1]==0){
   copy(A+1,A+q+1,lifts[i][cnt[i]++]);
 }
 for(int c:cnt)assert(c==12);
 int n=0;
 for(int a=1;a<=6;a++)for(int b=0;b<7;b++){
   for(int j=0;j<7;j++)pos[n][j]=(j*a+b)%7;
   n++;
 }
 n=0;
 for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){
   int *p=charts[n];
   for(int j=0;j<5;j++)p[j]=red(a+(j-5)*(b-a));
   for(int u=0;u<343;u++){
     int V[7]={0,0,0,0,u%7,u/7%7,u/49};
     int res=red(V[p[0]]-4*V[p[1]]+6*V[p[2]]-4*V[p[3]]+V[p[4]]);
     uint64_t bit=1ULL<<(u%64);
     for(int h=0;h<128;h++)if(!(h>>res&1))allowed[n][h][u/64]|=bit;
     all[u/64]|=bit;
   }
   n++;
 }
}
bool none(mask &M){return (M[0]|M[1]|M[2]|M[3]|M[4]|M[5])==0;}
int main(){
 ios_base::sync_with_stdio(false);
 init();int y[7]={};int reps=0,cols=0;long long todo=0,zero=0;
 for(int code=0;code<N6;code++){
  if(seen[code>>6]>>(code&63)&1)continue;
  for(int z=code,i=1;i<7;i++,z/=q)y[i]=z%q;
  for(auto& p:pos){
    for(auto &r:lifts[y[p[0]]]){
      int j=r[y[p[6]]];
      for(int i=5;i>=1;i--)j=j*q+r[y[p[i]]];
      seen[j>>6]|=1ULL<<(j&63);
    }
  }
  mask M=all;
  for(int i=0;i<21;i++){
    int *p=charts[i];int j=y[p[4]];
    for(int a=3;a>=0;a--)j=j*q+y[p[a]];
    auto &A=allowed[i][occ[j]];
    for(int a=0;a<6;a++)M[a]&=A[a];
    if(none(M))break;
  }
  reps++;
  if(!none(M)){
    zero+=(M[0]&1);cols++;
    for(auto c:M)todo+=__builtin_popcountll(c);
    for(int x:y)cout<<x<<" ";
    for(auto c:M)cout<<c<<" ";cout<<"\n";
  }
  if(reps%100000==0)cerr<<reps<<" cols "<<cols<<" left "<<todo<<" v0 "<<zero<<" time "<<1.*clock()/CLOCKS_PER_SEC<<endl;
 }
 cerr<<"total "<<reps<<" cols "<<cols<<" left "<<todo<<" v0 "<<zero<<" time "<<1.*clock()/CLOCKS_PER_SEC<<endl;
}
