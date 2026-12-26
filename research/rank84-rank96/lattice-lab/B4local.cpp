// Support on {0,...,4}. Find a short representative for each attainable
// two quadratic-coefficient residues and one cubic-coefficient residue.
#include <iostream>
#include <array>
#include <cassert>
#include <algorithm>
#include <vector>
using namespace std;
struct Item{int cost,id,shift;int a[2],b[2],c[2],d[2];};
int red(int i){return (i%7+7)%7;}
const int inv[7]={0,1,4,5,2,3,6};
vector<Item> choices[4][7][7][7];
using Lists=const vector<Item>*;
Lists cur[5];
const Item* X[5];
int base[6],scale[5],w[2],ix,sign,color,seen[343],num;
int f(int i){return red((i-5)*(i-6));}
void load(){
  for(int n=0;cin;n++){
    int cost;
    if(!(cin>>cost))break;
    for(int i=0;i<4;i++){
      Item h;h.cost=cost;h.id=n;
      for(auto row:{h.a,h.b,h.c,h.d})cin>>row[0]>>row[1];
      if(!h.a[0]&&!h.a[1])continue;
      int j=h.a[0]?0:1;
      int r=h.shift=red(-h.b[j]*inv[h.a[j]]);
      for(int k=0;k<2;k++){
        h.d[k]=red(h.d[k]+r*h.c[k]+4*r*r*h.b[k]+6*r*r*r*h.a[k]);
        h.c[k]=red(h.c[k]+r*h.b[k]+4*r*r*h.a[k]);
        h.b[k]=red(h.b[k]+r*h.a[k]);
      }
      choices[i][h.a[0]][h.a[1]][h.b[1-j]].push_back(h);
    }
  }
  for(auto &A:choices)for(auto &B:A)for(auto &C:B)for(auto &D:C)sort(D.begin(),D.end(),[](auto &u,auto &v){return u.cost<v.cost;});
}
void search(int j,int left){
 if(j==5){
   int c3[2],c4[2],d[2];
   for(int k=0;k<2;k++){
     int c[5],z[5];
     for(int l=0;l<5;l++){c[l]=X[l]->c[k]*scale[l];z[l]=X[l]->d[k]*scale[l];}
     c3[k]=red(c[3]-3*c[2]+3*c[1]-c[0]);
     c4[k]=red(c[4]-6*c[2]+8*c[1]-3*c[0]);
     d[k]=z[4]-4*z[3]+6*z[2]-4*z[1]+z[0];
   }
   int k=1-ix;
   int u3=red(c3[k]*sign*inv[w[ix]]),u4=red(c4[k]*sign*inv[w[ix]]);
   if(red(c3[ix]+u3*sign*w[k])||red(c4[ix]+u4*sign*w[k]))return;
   for(int l=0;l<2;l++)d[l]-=(2*l-1)*(u4*X[4]->b[1-l]*scale[4]-4*u3*X[3]->b[1-l]*scale[3]);
   int v4=red(d[ix]*inv[w[ix]]);
   if(red(d[k]-v4*w[k]))return;
   int z=u3+7*u4+49*v4;
   if(seen[z]==color)return;
   seen[z]=color;num++;
   cout<<color<<' '<<z;
   for(auto x:X)cout<<' '<<x->id*7+x->shift;
   cout<<'\n';
   return;
 }
 for(auto& y:*cur[j]){
   if(y.cost+base[j+1]>left)break;
   X[j]=&y;
   search(j+1,left-y.cost);
 }
}
int full=0,total=0;
int main(){
  ios_base::sync_with_stdio(false); cin.tie(nullptr);
  load();
  for(int i=0;i<5;i++)scale[i]=inv[f(i)];
  fill(seen,seen+343,-1);
  for(color=0;color<1024;color++){
    num=0;
    for(int v=1;v<49&&num<343;v++){
      w[0]=v%7;w[1]=v/7;ix=w[0]?0:1;sign=1-2*ix;
      if(w[ix]>3)continue;
      for(int b0=0;b0<7;b0++)for(int b1=0;b1<7;b1++){
        int mincost=0;
        for(int i=4;i>=0;i--){
          int r=f(i);
          cur[i]=&choices[(color>>(2*i))&3][w[0]*r%7][w[1]*r%7][red((b0+i*b1)*r)];
          if(cur[i]->empty()){mincost=999;break;}
          mincost+=cur[i]->front().cost;
          if(i)base[i]=mincost;
        }
        if(mincost<=98)search(0,98);
      }
    }
    total+=num;
    if(num==343)full++;
    if(color%128==127)cerr<<color+1<<" total "<<total<<" full "<<full<<endl;
  }
}
