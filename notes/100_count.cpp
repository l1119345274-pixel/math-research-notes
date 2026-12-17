// Exact coefficients for the two-colour K6 count. Standard C++17.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
using namespace std;
using Six = array<int,6>;
using Count = uint64_t;
int quadratic(int v) {return int(bool(v&3)) ^ int((v&12)==8);}
int phase(int v,int d) {
    switch(d) {
        case 1: return (v>>1)&1;
        case 3: return 0;
        case 6: return __builtin_parity(v&14);
        case 14:return __builtin_parity(v&6);
        default:return -1;
    }
}
Six digits(int value,int bits) {
    Six a{};
    for (int i=1;i<=5;++i) {a[i]=value% (1<<bits); value>>=bits;}
    return a;
}
// Hold the first label fixed. Linear changes of w and permutations preserve counts.
map<Six,int> orbits() {
    map<Six,int> weight;
    for(int t=0;t<32768;++t) {
        Six w=digits(t,3),best=w;
        for(int a=1;a<8;++a) for(int b=1;b<8;++b) for(int c=1;c<8;++c) {
            if(a==b || c==a || c==b || c==(a^b)) continue;
            Six h{};
            for(int i=1;i<6;++i)
                h[i]=((w[i]&1)?a:0)^((w[i]&2)?b:0)^((w[i]&4)?c:0);
            sort(h.begin()+1,h.end());
            best=min(best,h);
        }
        ++weight[best];
    }
    return weight;
}
int main() {
    Count red[10]{},blue[10]{};
    int parity[32]{};
    for(int t=0;t<32;++t) {
        Six a=digits(t,1);
        for(int j=1,e=0;j<6;++j)for(int i=0;i<j;++i,++e)
            parity[t]|=(a[i]^a[j])<<e;
    }
    for(auto [w,multiplicity]:orbits()) {
        array<int,32768> counts{};
        int external=0;
        for(int t=0;t<32768;++t){
            Six u=digits(t,3);int mask=0;
            for(int j=1,e=0;j<6;++j)for(int i=0;i<j;++i,++e) {
                int dw=w[i]^w[j];
                if(dw)external|=1<<e;
                mask|=__builtin_parity((u[i]^u[j])&dw)<<e;
            }
            ++counts[mask];
        }
        for(int z=0;z<(1<<20);++z){
            Six v=digits(z,4);
            int rhs=0,allowed=3,cross=0,flip=0;
            for(int j=1,e=0;j<6 && allowed;++j)for(int i=0;i<j;++i,++e){
                int d=v[i]^v[j], q=quadratic(d);
                if(w[i]!=w[j]) rhs |= q<<e;
                else {
                    int psi=phase(v[i],d);
                    if(psi<0)allowed &= q?1:2;
                    else {cross |= 1<<e;flip |= psi<<e;}
                }
            }
            Count r=(allowed&1)?Count(multiplicity)*counts[rhs^external]:0;
            Count b=(allowed&2)?Count(multiplicity)*counts[rhs]:0;
            if(!r && !b)continue;
            int full=__builtin_popcount(cross);
            assert(full<=9);
            for(int mask:parity) {
                int k=__builtin_popcount((mask^flip)&cross);
                red[k]+=r;
                if(k==full)blue[k]+=b;
            }
        }
    }
    for(int j=0;j<=9;++j) cout<<j<<" "<<red[j]<<" "<<blue[j]<<"\n";
}
