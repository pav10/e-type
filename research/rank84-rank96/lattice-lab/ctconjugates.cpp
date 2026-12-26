// Conjugacy orbits for x^3=1 in GL(6,2). Matrices are packed by rows.
#include <cstdint>
#include <cstring>
#include <vector>
#include <iostream>
#include <algorithm>
#include <cassert>
using namespace std;
using word=uint64_t;
static word unit;
word product(word A,word B) {
    word C=0;
    for(int i=0;i<6;i++){
        word row=0;
        for(int j=0;j<6;j++) if((A>>(6*i+j))&1) row^=B>>(6*j);
        C|=(row&63)<<(6*i);
    }
    return C;
}
struct table {
    word g[3][4096]={};
    explicit table(word A) {
        word B=unit;
        for(int j=0;j<=100;j++){
            if(product(A,B)==unit)break;
            B=product(A,B);
        }
        assert(product(A,B)==unit);
        for(int k=0;k<3;k++)for(int j=0;j<4096;j++)g[k][j]=product(A,product(word(j)<<(12*k),B));
    }
    word operator()(word m)const { return g[0][m&4095]^g[1][(m>>12)&4095]^g[2][m>>24]; }
};
constexpr size_t size2=1<<25;
static word keys[size2];
static vector<word> q;
bool add(word a){
    size_t p=(a*0x9e3779b97f4a7c15ULL)>>(64-25);
    while(keys[p]) {
        if(keys[p]==a)return false;
        p=(p+1)&(size2-1);
    }
    keys[p]=a;q.push_back(a);return true;
}
vector<table> H;
void orbit(word a) {
    size_t j=q.size();
    if(!add(a))return;
    assert(product(a,product(a,a))==unit);
    for(size_t i=j;i<q.size();i++) {
        word m=q[i];
        for(auto& f:H)add(f(m));
    }
    cout<<"@@[";
    for(int k=0;k<6;k++)cout<<((a>>(6*k))&63)<<(k==5?"]\n":",");
}
int main(){
    for(int i=0;i<6;i++)unit|=1ULL<<(7*i);
    int t;cin>>t;
    assert(0<t&&t<20);
    for(int i=0;i<t;i++){
        word a=0;
        for(int k=0;k<6;k++){word x;cin>>x;a|=(x<<(6*k));}
        H.emplace_back(a);
    }
    table T(unit^2),P(((unit<<1)&((1ULL<<36)-1))|(1ULL<<30));
    q.reserve(20000000);
    word a=unit;
    for(int i=0;i<4;i++){
        if(i)a^=word(3+64)<<(14*(i-1));
        orbit(a);
    }
    for(size_t i=0;i<q.size();i++){
        auto m=q[i];orbit(T(m));orbit(P(m));
    }
    const size_t group=20158709760ULL;
    size_t expected=1+group/60480+group/1080+group/181440;
    assert(q.size()==expected);
    cout<<"covered "<<q.size()<<"\nDONE\n";
}
