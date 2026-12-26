// Enumerate the symplectic centralizer on W by binary 8 by 8 matrices.
#include <cstdint>
#include <iostream>
#include <vector>
#include <unordered_set>
#include <unordered_map>
#include <cassert>
using namespace std;
using M=uint64_t;
const M I=0x8040201008040201ULL;
int col(M x,int i){return (x>>(8*i))&255;}
M compose(M x,M y){
    M z=0;
    for(int i=0;i<8;++i){
        int v=col(y,i),w=0;
        while(v){w^=col(x,__builtin_ctz(v)); v&=v-1;}
        z|=M(w)<<(8*i);
    }
    return z;
}
M trans(M x){
    M z=0;
    for(int i=0;i<8;i++){
        int v=col(x,i);
        while(v){z|=M(1)<<(8*__builtin_ctz(v)+i); v&=v-1;}
    }
    return z;
}
int main(){
    M A,Ai,F;
    int n,k;
    cin>>A>>Ai>>F>>n>>k;
    assert(compose(A,Ai)==I && compose(F,F)==I);
    vector<M> T(n),U(k);
    for(M &g:T)cin>>g;
    for(M &g:U)cin>>g;
    unordered_set<M> all;
    all.reserve(1200000);
    all.insert(I);
    vector<M> gens,q;
    q.push_back(I);
    for(auto u:U){
        if(all.count(u))continue;
        gens.push_back(u);
        for(size_t j=0;j<q.size();++j){
            for(M g:gens){
                M y=compose(g,q[j]);
                if(all.insert(y).second)q.push_back(y);
            }
        }
        cerr<<"group "<<q.size()<<" generators "<<gens.size()<<endl;
        if(q.size()==979200)break;
    }
    assert(all.size()==979200);
    size_t nr=0;
    for(M z:q){
        if(!all.erase(z))continue;
        vector<M> work={z};
        auto process=[&](M v){if(all.erase(v))work.push_back(v);};
        for(size_t j=0;j<work.size();j++){
            M v=work[j];
            for(M t:T){process(compose(t,v));process(compose(v,t));}
            process(compose(F,compose(v,F)));
            process(compose(Ai,compose(trans(v),A)));
        }
        ++nr;cout<<z<<' '<<work.size()<<'\n';
    }
    cerr<<"representatives "<<nr<<endl;
}
