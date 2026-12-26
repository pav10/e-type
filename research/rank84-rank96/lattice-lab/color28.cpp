// Short certificates supported on five blocks when the traceless coefficient vanishes.
#include <algorithm>
#include <cassert>
#include <array>
#include <iostream>
#include <fstream>
#include <vector>
#include <ctime>
#include <cstdint>
using namespace std;
constexpr int q=28,N5=q*q*q*q*q,inv[7]={0,1,4,5,2,3,6};
int mod(int x){return (x%7+7)%7;}
struct Item{int cost,id,c[2],d[2];};
using VI=vector<Item>;
VI lists[q][49][7];
int group[336][29];
int e5[5]={1,q,q*q,q*q*q,q*q*q*q};
int f[5],g[5];int seen[N5];uint8_t occ[N5];
int color[5];int lead[2],ix;
const VI *L[5];const Item* Y[5];
int low[6],mask,count0=0,nrec=0;
long long steps=0;
void load(){
 ifstream file("outputs/c28group.bin",ios::binary);
 file.read((char*)group,sizeof(group));assert(file.good());
 ifstream fp("outputs/c28short.bin",ios::binary);
 unsigned char data[1+8*q];
 for(int i=0;fp.read((char*)data,sizeof(data));i++){
   for(int j=0;j<q;j++){
     int a[2],b[2],c[2],d[2];auto t=data+1+8*j;
     for(auto p:{a,b,c,d})for(int k=0;k<2;k++)p[k]=*t++;
     if(!a[0]&&!a[1])continue;
     int s=a[0]?0:1,h=mod(-b[s]*inv[a[s]]);
     Item z;z.cost=data[0];z.id=7*i+h;
     for(int k=0;k<2;k++){
       z.d[k]=mod(d[k]+h*c[k]+4*h*h*b[k]+6*h*h*h*a[k]);
       z.c[k]=mod(c[k]+h*b[k]+4*h*h*a[k]);
       b[k]=mod(b[k]+h*a[k]);
     }
     lists[j][7*a[0]+a[1]][b[1-s]].push_back(z);
   }
 }
 for(auto &X:lists)for(auto &Z:X)for(auto &D:Z)sort(D.begin(),D.end(),[](auto&x,auto&y){return x.cost<y.cost;});
 for(int i=0;i<5;i++){
    f[i]=mod((i-5)*(i-6));g[i]=inv[f[i]];
 }
}
int orig;
void rec(int depth,int rem){
 if(depth==5){
   steps++;
   int d[2]={};
   for(int k=0;k<2;k++){
     int d0=Y[0]->d[k]*g[0],d1=Y[1]->d[k]*g[1],d2=Y[2]->d[k]*g[2],d3=Y[3]->d[k]*g[3],d4=Y[4]->d[k]*g[4];
     d[k]=mod(d4-4*d3+6*d2-4*d1+d0);
   }
   int v=d[ix];
   if((mask>>v)&1)return;
   if(mod(d[1-ix]-v*lead[1-ix]))return;
   mask|=1<<v;nrec++;
   cout<<orig<<" "<<v;
   for(auto z:Y)cout<<" "<<z->id;cout<<"\n";
   return;
 }
 for(auto& y:*L[depth]){
   if(y.cost+low[depth+1]>rem)break;
   if(depth>=3){
     bool ok=true;
     for(int k=0;k<2;k++){
       int x=Y[0]->c[k]*g[0],b=Y[1]->c[k]*g[1],a=Y[2]->c[k]*g[2];
       int z=depth==3?3*a-3*b+x:6*a-8*b+3*x;
       if(mod(y.c[k]*g[depth]-z)){ok=false;break;}
     }
     if(!ok)continue;
   }
   Y[depth]=&y;rec(depth+1,rem-y.cost);
   if(mask==127)break;
 }
}
int calc(){
 mask=0;
 for(int w=0;w<8;w++){
   lead[0]=w==7?0:1;lead[1]=w==7?1:w;ix=w==7;
   for(int a=0;a<7;a++)for(int b=0;b<7;b++){
     for(int i=4;i>=0;i--){
       int key=7*(lead[0]*f[i]%7)+lead[1]*f[i]%7;
       L[i]=&lists[color[i]][key][((a+i*b)*f[i])%7];
       low[i]=L[i]->empty()?120:low[i+1]+L[i]->front().cost;
     }
     if(low[0]<=98)rec(0,98);
     if(mask==127)return mask;
   }
 }
 return mask;
}
int main(){
 ios_base::sync_with_stdio(false);load();
 int full=0,covered=0;
 for(orig=0;orig<N5;orig++){
   if(seen[orig])continue;
   for(int i=0;i<5;i++)color[i]=orig/e5[i]%q;
   int m=calc();count0++;
   if(m==127)full++;
   for(auto& A:group){
     int h=A[0];int j=0;
     for(int i=0;i<5;i++)j+=A[1+color[i]]*e5[i];
     int b=0;
     for(int k=0;k<7;k++)if(m>>k&1)b|=1<<((k*h*h*h)%7);
     if(!seen[j]){
       occ[j]=b;seen[j]=1;covered++;
     }
     else occ[j]|=b;
   }
   if(count0%2000==0)cerr<<count0<<" full "<<full<<" sols "<<nrec<<" steps "<<steps<<" covered "<<covered<<" t "<<clock()*1./CLOCKS_PER_SEC<<endl;
 }
 cerr<<"reps "<<count0<<" full "<<full<<" sols "<<nrec<<" covered "<<covered<<endl;
 assert(covered==N5);ofstream a("outputs/masks28.bin",ios::binary);a.write((char*)occ,sizeof(occ));
}
