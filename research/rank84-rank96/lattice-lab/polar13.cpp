// Rank-eight split orthogonal spaces over F13: W(B8), W(E8) orbits of maximal isotropic subspaces.
// Both components are represented by pure spinor lines in the exterior algebra of F13^4.
#include <array>
#include <cstdint>
#include <vector>
#include <cstdio>
#include <algorithm>
#include <cassert>
#include <random>
#include <string>
using namespace std;
using V = array<int,8>;
constexpr int p=13,flag=1<<27,base4=p*p*p*p,base7=base4*p*p*p;
constexpr int inv[]={0,1,7,9,10,8,11,2,5,3,4,6,12};
int masks[2][8],posi[16];
int mod(int x){return (x%13+13)%13;}
bool sing(const V &s){
    return (s[0]*s[7]-s[1]*s[6]+s[2]*s[5]-s[3]*s[4])%13==0;
}
V decode(int t){
    V s;
    for(int i=0;i<8;i++){s[i]=t%13;t/=13;}
    return s;
}
using B = array<uint8_t,8>;
struct Ref{
    int a[2][8][8]{};
    B *tab[2][2]{};
    Ref(const V &v){
        for(int e=0;e<2;e++)for(int j=0;j<8;j++){
            int m=masks[e][j];
            for(int i=0;i<4;i++){
                int neg=__builtin_parity(m & ((1<<i)-1));
                int z=v[i]+((m>>i)&1?-5:5)*v[i+4];
                a[e][j][posi[m^(1<<i)]]=mod(neg?-z:z);
            }
        }
        for(int e=0;e<2;e++)for(int h=0;h<2;h++){
            tab[e][h]=new B[base4];
            for(int t=0;t<base4;t++){
                V s=decode(t);
                for(int k=0;k<8;k++){
                    int u=0;
                    for(int j=0;j<4;j++)u+=a[e][j+4*h][k]*s[j];
                    tab[e][h][t][k]=u%13;
                }
            }
        }
    }
    int act(int z)const{
        int e=z>>27;z&=flag-1;
        const B& l=tab[e][0][z%base4];
        const B& h=tab[e][1][z/base4];
        int c=0,t=0;
        for(int j=7;j>=0;j--){
            int x=(l[j]+h[j])%13;
            if(!c)c=inv[x];
            t=t*13+x*c%13;
        }
        return t|((1-e)*flag);
    }
};
void go(bool even){
    vector<Ref> acts;
    for(int j=1;j<8;j++){
        V v{};v[j-1]=1;v[j]=-1;acts.emplace_back(v);
    }
    V v{};v[0]=1;v[1]=even?1:0;acts.emplace_back(v);
    if(even){v.fill(1);acts.emplace_back(v);}
    vector<uint8_t> seen(2*flag);
    mt19937 gen(324321);
    FILE* out=fopen(even?"inputs/E8-stab.txt":"inputs/I8-stab.txt","w");
    vector<int> q;
    int cnt=0,n=0;
    // All orbits meet the even component, since reflections switch components.
    for(int hi=1;hi<=base7;hi*=p)for(int z=hi;z<2*hi;z++){
        if(seen[z]||!sing(decode(z)))continue;
        q.clear();q.push_back(z);seen[z]=99;
        for(size_t j=0;j<q.size();j++){
            int y=q[j];
            for(const Ref &r:acts){
                int x=r.act(y);
                if(!seen[x]){
                    seen[x]=uint8_t((&r-&acts[0])+1);
                    assert(sing(decode(x&(flag-1))));
                    q.push_back(x);
                }
            }
        }
        auto path=[&](int a){
            string t;
            while(a!=z){
                int k=seen[a]-1;assert(0<=k&&k<(int)acts.size());
                t+=char('0'+k);a=acts[k].act(a);
            }
            return t;
        };
        for(int j=0;j<100;j++){
            int y=q[gen()%q.size()],k=gen()%acts.size(),x=acts[k].act(y);
            string a=path(y);reverse(a.begin(),a.end());a+=char('0'+k);a+=path(x);
            fprintf(out,"%d %s\n",n,a.c_str());
        }
        cnt+=q.size();
        printf("%s %d %zu",even?"E8":"I8",n++,q.size());
        for(int s:decode(z))printf(" %d",s);
        printf("\n");fflush(stdout);
    }
    fclose(out);
    assert(cnt==2*(p+1)*(p*p+1)*(p*p*p+1));
    fprintf(stderr,"%s total %d orbits %d\n",even?"E8":"I8",cnt,n);
    for(auto &r:acts)for(int j=0;j<2;j++)for(int k=0;k<2;k++)delete[]r.tab[j][k];
}
int main(){
    int ct[]={0,0};
    for(int i=0;i<16;i++){int a=__builtin_parity(i);masks[a][ct[a]]=i;posi[i]=ct[a]++;}
    go(false);go(true);
}
