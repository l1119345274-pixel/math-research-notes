// Exact rooted K5 polynomial by decomposing the root into two parity orbits.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
using namespace std;
constexpr char hard[]="173e5ee876e8e880167c7ae06ec8a801173e5ee876e8e880e88181178117177e";
constexpr char frac[]="0040200008000001010204081020408000402000080000010000000000000000";
int bit(const char *s,int z) {
    char c=s[63-z/4];
    int v=c<='9'?c-'0':c-'a'+10;
    return (v>>(z%4))&1;
}
int dot(int x,int y){ return __builtin_parity(x&y); }
// 0 = blue, 1 = red, 2 = variable
int edge(int u,int v){
    int x=u%256,y=v%256,z=x^y;
    if(bit(hard,z))return 1;
    if(!bit(frac,z))return 0;
    assert(dot(z,73)==1);
    if(dot(x,73))swap(x,y);
    bool phase=(dot(x,142)&dot(y,135))^(dot(x,9)&dot(y,9));
    bool same=u/256==v/256;
    return same!=phase ? 1:2;
}
int main(){
    int e[512][512];
    for(int i=0;i<512;++i)for(int j=0;j<512;++j)e[i][j]=edge(i,j);
    for(int color=0;color<2;++color){
        uint64_t count[7]{};
        for(int root:{0,1}){
            for(int a=0;a<512;++a){
                if(e[root][a]==1-color)continue;
                for(int b=a;b<512;++b){
                    if(e[a][b]==1-color || e[root][b]==1-color)continue;
                    for(int c=b;c<512;++c){
                        if(e[root][c]==1-color || e[a][c]==1-color || e[b][c]==1-color)continue;
                        int first=(e[root][a]==2)+(e[root][b]==2)+(e[root][c]==2)
                                 +(e[a][b]==2)+(e[b][c]==2)+(e[c][a]==2);
                        for(int d=c;d<512;++d){
                            if(e[root][d]==1-color || e[a][d]==1-color ||
                               e[b][d]==1-color || e[c][d]==1-color)continue;
                            int k=first+(e[root][d]==2)+(e[a][d]==2)+(e[b][d]==2)+(e[c][d]==2);
                            assert(k<=6);
                            int denom=(1+(a==b))*(1+(a==c)+(b==c))*(1+(a==d)+(b==d)+(c==d));
                            count[k]+=24/denom;
                        }
                    }
                }
            }
        }
        for(int j=0;j<=6;++j)cout<<color<<" "<<j<<" "<<count[j]<<"\n";
    }
}
