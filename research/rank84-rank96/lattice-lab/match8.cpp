// Incidence calculation specific to the mod-2 classes of the Leech lattice
// and the binary graph gluings of P48n.  All output pairs are checked again
// with exact integer arithmetic in the original integral basis of P48n.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <random>
#include <set>
#include <vector>
using namespace std;
using u=uint32_t;using big=uint64_t;
constexpr u N=1<<24, mask=N-1;
using V=array<int,24>;using M=array<V,24>;
using B=array<u,24>;using D=array<big,48>;
using P=pair<V,V>;
M H,A;
V add(V a,const V& b,int s=1){for(int i=0;i<24;++i)a[i]+=s*b[i];return a;}
V half(V a){for(int&x:a){assert(x%2==0);x/=2;}return a;}
V neg(V a){for(int&x:a)x=-x;return a;}
V act(const M& m,const V& v){
    V out{};
    for(int i=0;i<24;i++)for(int j=0;j<24;j++)out[i]+=m[i][j]*v[j];
    return out;
}
M prod(const M& m,const M& b){
    M c{};
    for(int i=0;i<24;i++)for(int j=0;j<24;j++)for(int k=0;k<24;k++)c[i][k]+=m[i][j]*b[j][k];
    return c;
}
int dot(const V& a,const V& b){int t=0;for(int i=0;i<24;i++)t+=a[i]*b[i];return t;}
int norm(const V& v){return dot(act(H,v),v);}
int normP(const P& v){V z=add(act(A,v.second),v.first,2);return (norm(z)+norm(v.second))/2;}
u code(const V& a){u t=0;for(int j=0;j<24;++j)t|=u(a[j]&1)<<j;return t;}
big code(const P& v){return code(v.first)|(big(code(v.second))<<24);}
B cols(const M& a){B b{};for(int j=0;j<24;j++)for(int i=0;i<24;i++)b[j]|=u(a[i][j]&1)<<i;return b;}
template<class T,size_t n> T actbits(const array<T,n>& a,T v){
    T t=0;
    while(v){t^=a[__builtin_ctzll(v)];v&=v-1;}
    return t;
}
struct Op{
    u tab[3][256];
    Op(const M& m){
        B g=cols(m);
        for(int k=0;k<3;k++)for(int i=0;i<256;i++)tab[k][i]=actbits(g,u(i)<<(8*k));
    }
    u apply(u v) const{return tab[0][v&255]^tab[1][(v>>8)&255]^tab[2][v>>16];}
};
struct Class{
    u y,z,delta;
    V Y,Z;
    vector<u> t,at;
};
vector<V> minimal(98280);
vector<u> mer;
vector<u> mp(N),orb(N);
vector<Class> data6;
vector<M> inverse_group;
vector<Op> ops,invops;
B Ab;
V six(u y,const vector<u>& T){
    const V &v=minimal[mp[T[0]]-1], &w=minimal[mp[T[0]^y]-1];
    V r=add(v,w);
    if(norm(r)!=6)r=add(v,w,-1);
    assert(norm(r)==6 && code(r)==y);
    return r;
}
vector<u> incidence(u y){
    vector<u> ans;ans.reserve(554);
    for(u a:mer)if(mp[a^y])ans.push_back(a);
    if(ans.size()!=552){cerr<<"size "<<ans.size()<<" y "<<y<<endl;assert(false);}
    return ans;
}
void build(){
    u total=0;
    // Parity of the Leech quadratic form on all 2^24 classes
    vector<uint8_t> odd(N);
    B h=cols(H);
    for(u y=1;y<N;y++){
        int j=__builtin_ctz(y);u r=y&(y-1);
        odd[y]=odd[r]^((H[j][j]/2)&1)^__builtin_parity(h[j]&r);
        if(!odd[y]||orb[y])continue;
        u z=actbits(Ab,y);
        Class c;c.y=y;c.z=z;
        c.t=incidence(y);c.Y=six(y,c.t);c.Z=six(z,incidence(z));
        c.delta=code(half(add(c.Z,act(A,c.Y),-1)));
        c.t.push_back(0);c.t.push_back(y);
        for(u t:c.t)c.at.push_back(actbits(Ab,t));
        data6.push_back(c);
        for(u j=0;j<ops.size();j++){
            u w=ops[j].apply(y);
            if(!orb[w]){orb[w]=(u(data6.size())<<11)|j;++total;}
            else assert((orb[w]>>11)==data6.size());
        }
    }
    cerr<<"odd cosets "<<total<<" orbits "<<data6.size()<<endl;
    assert(total==8386560);
}
V lift10(const V& Y,u t){
    if(!t)return Y;
    if(t==code(Y))return neg(Y);
    const V& w=minimal.at(mp[t]-1);
    V z=add(Y,w,2);if(norm(z)!=10)z=add(Y,w,-2);
    assert(norm(z)==10);
    return z;
}
vector<P> sources;
void makepool(){
    for(auto &r:data6)for(int s:{1,-1}){
        P w={half(add((s==1?r.Z:neg(r.Z)),act(A,r.Y),-1)),r.Y};
        assert(normP(w)==6);
        sources.push_back(w);
    }
    mt19937 rng(891243);
    shuffle(sources.begin(),sources.end(),rng);
}
void eights(){
    mt19937 rng(3255679);
    for(auto &r:data6){
        auto t=incidence(r.z);
        for(int k=0;k<32;k++){
            V z=lift10(r.Z,t[rng()%t.size()]);
            P w={half(add(z,act(A,r.Y),-1)),r.Y};
            assert(normP(w)==8);sources.push_back(w);
        }
    }
    shuffle(sources.begin(),sources.end(),rng);
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    auto readm=[](M& m){for(V& v:m)for(int& x:v)cin>>x;};
    readm(H);readm(A);Ab=cols(A);
    M gen[2],back[2];for(int j=0;j<2;j++){readm(gen[j]);readm(back[j]);}
    M I{};for(int j=0;j<24;++j)I[j][j]=1;
    vector<M> group={I};inverse_group={I};
    set<B> known={cols(I)};
    for(size_t i=0;i<group.size();i++)for(int k=0;k<2;k++){
        M g=prod(gen[k],group[i]);
        if(known.insert(cols(g)).second){
            M gi=prod(inverse_group[i],back[k]);assert(prod(g,gi)==I);
            group.push_back(g);inverse_group.push_back(gi);
        }
    }
    assert(group.size()==1092);
    for(auto &g:group)ops.emplace_back(g);
    for(auto &g:inverse_group)invops.emplace_back(g);
    for(u k=0;k<minimal.size();k++){
        auto& r=minimal[k];for(int& x:r)cin>>x;
        u a=code(r);assert(!mp[a] && norm(r)==4);
        mp[a]=k+1;mer.push_back(a);
    }
    int nt,nf;cin>>nt>>nf;
    vector<D> ts(nt),fs(nf);
    for(auto& g:ts)for(auto& v:g)cin>>v;
    for(auto& g:fs)for(auto& v:g)cin>>v;
    assert(cin && nt==3 && nf==7375);
    build();eights();
    set<int> leftovers={53,255,835,962,1054,1068,1265,1353,1497,1541,1614,1688,1986,2088,2091,2572,2801,2930,3343,5152,6014};
    M am=A;for(int j=0;j<24;j++)am[j][j]^=1;
    B Abi=cols(am);
    for(int j=0;j<24;j++)assert(actbits(Abi,Ab[j])==(1u<<j));
    big trials=0;
    int unresolved=0;
    for(int j=0;j<nf;j++){
        if(!leftovers.count(j))continue;bool found=false;
        for(const P& p:sources){
            big image=actbits(fs[j],code(p));
            for(int k=0;k<nt;k++){
                big v=actbits(ts[k],image);
                u u0=orb[v>>24];if(!u0)continue;
                int t=u0&2047;auto& r=data6[(u0>>11)-1];
                u x=invops[t].apply(v&mask);
                u a=x^r.delta;
                ++trials;
                for(int side:{0,1}){
                    u b=side?0:a;
                    u tt=side?actbits(Abi,a):0;
                    if(tt!=0 && tt!=r.y && (!mp[tt]||!mp[tt^r.y]))continue;
                    if(b!=0 && b!=r.z && (!mp[b]||!mp[b^r.z]))continue;
                    V Y=lift10(r.Y,tt),Z=lift10(r.Z,b);
                    P right={half(add(Z,act(A,Y),-1)),Y};
                    auto &h=inverse_group[t];
                    P left={act(h,p.first),act(h,p.second)};
                    assert(actbits(ts[k],actbits(fs[j],code(left)))==code(right));
                    assert(normP(left)==8 && normP(right)<=8);
                    cout<<j<<' '<<k<<' '<<normP(right);
                    for(const V* vec:{&left.first,&left.second,&right.first,&right.second})for(int z:*vec)cout<<' '<<z;
                    cout<<'\n';found=true;break;
                }
                if(found)break;
            }
            if(found)break;
        }
        if(!found){++unresolved;cerr<<"left "<<j<<endl;}
        if(j%500==499){cout.flush();cerr<<"through "<<j<<" trials "<<trials<<" unresolved "<<unresolved<<endl;}
    }
    cerr<<"finished "<<nf<<" trials "<<trials<<" unresolved "<<unresolved<<endl;
}
