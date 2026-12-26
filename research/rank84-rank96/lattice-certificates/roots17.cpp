// Integral self-adjoint multiplication by sqrt(17) on the odd lattice D12+.
// The symmetric matrix Z below is twice that operator. D12+ and its other
// spinor extension are interchanged by an odd number of sign changes.
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <cassert>
#include <algorithm>
using namespace std;
constexpr int n=12;
using row=array<int,n>;using M=array<row,n>;
M Z{};row color{},res{},row_sum{};long long nodes[13]={},leaves,passes,tries;
int type,sep;
int md(int a,int b){return (a%b+b)%b;}
int av[12][12][10],num[12][12],cost[12][13];
struct Vect {row a{};};
vector<row> input[2];
bool dplus(row v,int spin){
    // Entries supplied in units of 1/8. Half-odd elements may have odd sum
    // for the second spinor extension.
    int p=md(v[0],8),s=0;
    if(p!=0&&p!=4)return false;
    for(int x:v){if(md(x,8)!=p)return false;s+=x;}
    return md(s,16)==(p?8*spin:0);
}
bool valid(int spin){
    for(const row& v: input[spin]){
        // Here v is 2 times a lattice vector.  R=(Z+2I)/4 acts on it.
        row w{};
        for(int i=0;i<n;i++){
            w[i]=2*v[i];
            for(int k=0;k<n;k++)w[i]+=Z[i][k]*v[k];
        }
        if(!dplus(w,spin))return false;
    }
    return true;
}
int trsum=0;
void search(int i);
inline bool equiv(int i,int j){
    if(j==i+1||color[j]!=color[j-1])return false;
    for(int k=0;k<i;k++)if(Z[k][j-1]!=Z[k][j])return false;
    return true;
}
void complete(int i,int j,int need){
    tries++;
    if(j==n){
        if(need)return;
        for(int k=0;k<i;k++){
            int w=0;for(int l=0;l<n;l++)w+=Z[k][l]*Z[i][l];
            if(w)return;
        }
        int total=0;for(int v:Z[i])total+=v;
        if(i>0){
            // For a fixed spin the sum of each row of Z+2I is constant
            // modulo 8 within a color. Across colors the difference is 0 or 4.
            if(type<0){
                if(md(total-row_sum[0],4))return;
            }else{
                int ref=(color[i]&&sep?sep:0);
                if(ref<i&&md(total-row_sum[ref],8))return;
                if(md(total-row_sum[0],4))return;
            }
        }
        row_sum[i]=total;
        if(i==n-1&&trsum+Z[i][i])return;
        trsum+=Z[i][i];
        for(int k=i+1;k<n;k++)res[k]-=Z[i][k]*Z[i][k];
        search(i+1);
        for(int k=i+1;k<n;k++)res[k]+=Z[i][k]*Z[i][k];
        trsum-=Z[i][i];
        return;
    }
    bool free=type>=0 && i<j;
    if(free)for(int k=0;k<i;k++)free&=Z[k][j]==0;
    bool same=i<j && equiv(i,j);
    for(int r=0;r<num[i][j];r++){
        int v=av[i][j][r];
        if(free&&v<0)continue;
        if(i==j && i && (sep==0 || i<sep) && v<Z[0][0])continue;
        if(i==j && abs(trsum+v)>(n-i-1)*8)continue;
        if(same&&v<Z[i][j-1])continue;
        int v2=v*v;
        if(v2+cost[i][j+1]>need)continue;
        if(i!=j && v2+cost[j][i+1]>res[j])continue;
        Z[i][j]=Z[j][i]=v;
        complete(i,j+1,need-v2);
    }
}
void search(int i){
    nodes[i]++;
    if(i==n){
        leaves++;
        for(int e=0;e<2;e++)if(valid(e)){
            ++passes;cout<<type<<' '<<sep<<' '<<e;
            for(int k=0;k<n;k++)for(int j=k;j<n;j++)cout<<' '<<Z[k][j];
            cout<<'\n';
        }
        return;
    }
    complete(i,i,res[i]);
}
void go(int a,int b){
    type=a;sep=b;
    for(int i=0;i<n;i++)color[i]=(sep&&i>=sep);
    for(int i=0;i<n;i++){
        res[i]=68;
        for(int j=n-1;j>=0;j--){
            num[i][j]=0;
            int c=999;
            for(int v=-8;v<=8;v++){
                int r=type<0? 1+2*(i==j):2*((i==j)^color[i]^color[j]^type);
                if(md(v-r,4))continue;
                av[i][j][num[i][j]++]=v;
                c=min(c,v*v);
            }
            cost[i][j]=c+cost[i][j+1];
        }
    }
    leaves=passes=tries=0;fill(nodes,nodes+13,0);
    search(0);
    cerr<<"case "<<type<<" sep "<<sep<<" passed "<<passes<<" / "<<leaves<<" calls "<<tries<<" nodes";
    for(long long x:nodes)cerr<<' '<<x;
    cerr<<endl;
}
int main(int argc,char**argv){
    for(int e=0;e<2;e++){
        for(int i=0;i<n-1;i++){
            row v{};v[i]=2;v[i+1]=-2;input[e].push_back(v);
        }
        row a{};a[0]=a[1]=2;input[e].push_back(a);
        a.fill(1);a[0]=1-2*e;input[e].push_back(a);
    }
    if(argc==3)go(atoi(argv[1]),atoi(argv[2]));
    else{
        go(-1,0);go(0,0);go(0,4);go(1,2);go(1,6);
    }
}
