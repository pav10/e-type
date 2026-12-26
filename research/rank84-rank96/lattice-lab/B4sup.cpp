// Residue patterns for seven Coxeter-Todd blocks. All small coordinates mod seven.
#include <iostream>
#include <fstream>
#include <cstdio>
#include <array>
#include <vector>
#include <algorithm>
#include <cstdlib>
#include <cassert>
#include <ctime>
using namespace std;
using Row=array<int,7>;
constexpr int inv[7]={0,1,4,5,2,3,6},dim=823543,NU=2401,NV=343,N6=117649;
int mod(int x){return (x%7+7)%7;}
int pack(int *x,int n){int r=0;for(int j=n-1;j>=0;j--)r=7*r+mod(x[j]);return r;}
Row label(int n,int k){ Row x{};for(int j=k;j<7;j++){x[j]=n%7;n/=7;}return x;}
Row gauge(Row x,int k){
  // subtract the polynomial of degree less than k interpolating the first k values.
  for(int i=0;i<k;i++){
    int s=x[i];
    for(int j=0;j<i;j++)s=mod(s*inv[i-j]);
    for(int l=i;l<7;l++){
      int a=s;
      for(int j=0;j<i;j++)a=mod(a*(l-j));
      x[l]=mod(x[l]-a);
    }
  }
  return x;
}
Row U[NU],V[NV];
struct Action{Row p; int u[NU],v[NV];};
vector<Action> aff;
int leader[dim];string signs;
bool done[dim];
int reps=0,finished=0;
void init(){
  for(int i=0;i<NU;i++)U[i]=label(i,3);
  for(int i=0;i<NV;i++)V[i]=label(i,4);
  for(int i=0;i<dim;i++)leader[i]=i;
  for(int a=1;a<7;a++)for(int b=0;b<7;b++){
    Action F;
    bool ok=true;
    for(int i=0;i<7;i++){
      int h=(a*i+b)%7;
      F.p[i]=h;
      if(signs[i]!=signs[h])ok=false;
    }
    if(!ok)continue;
    for(int k=3;k<=4;k++){
      for(int i=0;i<(k==3?NU:NV);i++){
        Row x;
        for(int j=0;j<7;j++)x[j]=(k==3?U[i]:V[i])[F.p[j]];
        x=gauge(x,k);
        (k==3?F.u:F.v)[i]=pack(&x[k],7-k);
      }
    }
    aff.push_back(F);
    for(int i=0;i<NU;i++)for(int j=0;j<NV;j++){
      int k=i*NV+j,t=F.u[i]*NV+F.v[j];leader[k]=min(leader[k],t);
    }
  }
  for(int i=0;i<dim;i++)if(leader[i]==i)reps++;
  cerr<<"sign "<<signs<<" affine "<<aff.size()<<" targets "<<reps<<endl;
}
struct Short{int id,n;int a[2],b[2],c[2],d[2];};
vector<Short> lists[4][7][7];
const Short* choices[7];
void load(const string& fn){
  ifstream fs(fn);
  for(int id=0;fs;id++){
    Short z;z.id=id;
    if(!(fs>>z.n))break;
    for(int c=0;c<4;c++){
      for(int k=0;k<4;k++){
        int *v=k==0?z.a:k==1?z.b:k==2?z.c:z.d;
        fs>>v[0]>>v[1];
      }
      assert(mod(z.n/2-z.a[0]*z.b[1]+z.a[1]*z.b[0])==0);
      lists[c][z.a[0]][z.a[1]].push_back(z);
    }
  }
  for(auto& A:lists)for(auto& B:A)for(auto& L:B){
    assert(!L.empty());
    sort(L.begin(),L.end(),[](const Short& s,const Short& t){return s.n<t.n;});
  }
}
struct Sh{Row r;int next;};
Sh shifts[16807];int head[N6],nh;
int hu[NU],hv[49],nu[NU],nv[NV];
long long tries=0,nb=0,nsol=0;
int A[7][2];
void prep(){
  fill(head,head+N6,-1); fill(hu,hu+NU,-1); fill(hv,hv+49,-1);
  int m=1,k=0;
  for(int i=0;i<7;i++)if(A[i][0]+A[i][1]!=0 && k++>=2)m*=7;
  for(int t=0;t<m;t++){
    int j=0,w=t;Row r{};int q[6]={};
    for(int i=0;i<7;i++)if(A[i][0]+A[i][1]!=0 && j++>=2){
      r[i]=w%7;w/=7;
      for(int s=0;s<2;s++){
        int z=r[i]*A[i][s];
        q[s]-=z;q[s+2]-=i*z;q[s+4]-=i*i*z;
      }
    }
    int key=pack(q,6);
    shifts[t]={r,head[key]};head[key]=t;
  }
  for(int h=0;h<NU;h++){
    int a[4]={};
    for(int i=3;i<7;i++)for(int s=0;s<2;s++){
      int z=(2*s-1)*U[h][i]*A[i][1-s];
      a[s]+=z;a[s+2]+=i*z;
    }
    int key=pack(a,4);
    nu[h]=hu[key];hu[key]=h;
  }
  for(int h=0;h<NV;h++){
    int a[2]={};
    for(int i=4;i<7;i++)for(int s=0;s<2;s++)a[s]+=V[h][i]*A[i][s];
    int key=pack(a,2); nv[h]=hv[key];hv[key]=h;
  }
}
void witness(){
  tries++;
  int col[6]={};
  for(int i=0;i<7;i++)for(int s=0;s<2;s++){
    int w=choices[i]->b[s];
    col[s]+=w;col[s+2]+=w*i;col[s+4]+=w*i*i;
  }
  for(int t=head[pack(col,6)];t!=-1;t=shifts[t].next){
    nb++;int c[4]={},d[2]={},B[7][2]={};
    for(int i=0;i<7;i++){
      int r=shifts[t].r[i],r2=(4*r*r)%7,r3=(6*r2*r*2)%7;
      // 2! and 3! are invertible mod 7.
      const auto& w=*choices[i];
      for(int s=0;s<2;s++){
        B[i][s]=mod(w.b[s]+r*w.a[s]);
        int z=w.c[s]+r*w.b[s]+r2*w.a[s];
        c[s]+=z;c[s+2]+=i*z;
        d[s]+=w.d[s]+r*w.c[s]+r2*w.b[s]+r3*w.a[s];
      }
    }
    for(int h=hu[pack(c,4)];h!=-1;h=nu[h]){
      int e[2]={d[0],d[1]};
      for(int i=3;i<7;i++)for(int s=0;s<2;s++)e[s]-=U[h][i]*(2*s-1)*B[i][1-s];
      for(int j=hv[pack(e,2)];j!=-1;j=nv[j]){
        nsol++;
        int id=h*NV+j;
        if(done[leader[id]])continue;
        done[leader[id]]=true;finished++;
        if(id<0)return;
        cout<<id;
        for(int i=0;i<7;i++)cout<<' '<<choices[i]->id<<' '<<shifts[t].r[i];
        cout<<'\n';
      }
    }
  }
}
const vector<Short>* options[7];
int offset[8];Row pos;
void combine(int k,int v){
  if(k==7){if(v%14==0)witness();return;}
  int i=pos[k];
  for(auto& z:*options[i]){
    if(v+z.n+offset[k+1]>98)break;
    choices[i]=&z;
    combine(k+1,v+z.n);
  }
}
int leading(int x){
  int m=0;
  for(int i=0;i<7;i++)for(int s=0;s<2;s++){
    int u=s==0?x:x/343;
    A[i][s]=(u%7+i*(u/7%7)+i*i*(u/49%7))%7;
    m+=A[i][s];
  }
  return m;
}
using Lead=array<int,14>;
bool first(){
  Lead orig;
  for(int i=0;i<7;i++)for(int s=0;s<2;s++)orig[2*i+s]=A[i][s];
  for(const auto& f:aff)for(int c:{1,6}){
    for(int i=0;i<14;i++){
      int a=mod(A[f.p[i/2]][i%2]*(i%2?inv[c]:c));
      if(a<orig[i])return false;
      if(a>orig[i])break;
    }
  }
  return true;
}
int main(int argc,char** argv){
  assert(argc==4);
  signs=argv[1];load(argv[2]);init();
  fill(done,done+dim,true);reps=0;
  ifstream f(argv[3]);
  int id;while(f>>id)if(done[leader[id]]){done[leader[id]]=false;reps++;}
  cerr<<"request "<<reps<<endl;
  long long count=0;
  for(int nz : {1,2,0}){
  for(int code=1;code<N6;code++){
    leading(code);
    int zn=0;for(auto& r:A)if(r[0]+r[1]==0)zn++;
    if(zn!=nz||!first())continue;
    for(int i=0;i<7;i++){
      options[i]=&lists[signs[i]-'0'][A[i][0]][A[i][1]];
      pos[i]=i;
    }
    sort(pos.begin(),pos.end(),[](int i,int j){return options[i]->size()<options[j]->size();});
    offset[7]=0;
    for(int j=6;j>=0;j--)offset[j]=offset[j+1]+options[pos[j]]->front().n;
    prep();
    combine(0,0);count++;
    if(finished==reps)break;
  }
  cerr<<"nz "<<nz<<" leading "<<count<<" solutions "<<nsol<<" covered "<<finished<<" remaining "<<reps-finished<<" time "<<(double)clock()/CLOCKS_PER_SEC<<endl;
  if(finished==reps)break;
  }
  cerr<<"leading "<<count<<" tries "<<tries<<" second "<<nb<<" solutions "<<nsol<<" covered "<<finished<<" remaining "<<reps-finished<<" time "<<(double)clock()/CLOCKS_PER_SEC<<endl;
  for(int i=0;i<dim;i++)if(i==leader[i]&&!done[i])cout<<-1-i<<'\n';
}
