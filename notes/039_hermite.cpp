// Integer residual and Taylor sums for 039. No floating point instructions are needed.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using I = __int128;
using L = int64_t;
constexpr int N = 16384, JET = 32, SCALE = 93, BITS = 59;
constexpr I ONE = I(1)<<SCALE;
I mag(I x) {return x < 0 ? -x : x;}
std::string decimal(I x){
    bool neg=x<0; x=mag(x);
    std::string s;
    do{s.push_back(char('0'+x%10)); x/=10;}while(x);
    if(neg)s.push_back('-');
    std::reverse(s.begin(),s.end());
    return s;
}
int main(){
    std::vector<std::array<L,N/2+1>> W(JET+1);
    for(auto &row:W){
        I weight=0;
        for(auto &v:row){if(!(std::cin>>v))return 2;weight+=mag(I(v));}
        assert(weight < (I(232)<<58));
    }
    std::vector<I> X(N+1);
    std::vector<int> exponent(N+1);
    std::vector<L> Z(2*N+1);
    I worst=0;
    for(int k=89;k<=16383;k+=2){
        // Center x = k/64. First propose a list of rescaled values.
        int exp=0;
        I prev=0,now=ONE;
        for(int j=0;j<=N;j++){
            X[j]=now;exponent[j]=exp;
            assert(mag(prev)<=ONE && mag(now)<=ONE);
            if(j==N)break;
            I next=((2*k*k-(4*j+1)*4096)*now-(2*j-1)*4096*prev)/((2*j+2)*4096);
            prev=now;
            while(mag(next)>ONE){prev/=2;next/=2;exp++;}
            now=next;
        }
        for(int j=0;j<=N;j++){
            int d=exp-exponent[j];
            X[j]=d>SCALE ? 0 : X[j]/(I(1)<<d);
            assert(mag(X[j])<=ONE);
        }
        // Only the following residual tests and bounds on X, Y are used in the proof.
        const int pivot=(k*k-4096)/16384+1;
        assert(1<=pivot && pivot<=N && X[pivot]>0);
        for(int j=0;j<=N;j++){
            I a=X[j],b=j==0?0:X[j-1];
            if(j<N) {
                I r=I((2*j+2)*4096)*X[j+1]-(2*k*k-(4*j+1)*4096)*a+(2*j-1)*4096*b;
                assert(mag(r)<(I(1)<<(SCALE+13-74)));
                worst=std::max(worst,mag(r));
            }
            Z[2*j]=L(a/(I(1)<<(SCALE-BITS)));
            if(j>0){
                I y=(2*j*a+(2*j-1)*b)/(I(4*k)<<(SCALE-BITS));
                assert(mag(y)<(I(2)<<BITS));
                Z[2*j-1]=L(y);
            }
        }
        std::cout<<k;
        for(int j=0;j<=JET;j++){
            I v=0;
            for(int i=(j+3)/4;i<=N/2;i++)
                v+=I(W[j][i])*Z[4*i-j];
            std::cout<<' '<<decimal(v);
        }
        std::cout<<'\n';
    }
    std::cerr<<"maximum residual numerator over 2^106: "<<decimal(worst)<<"\n";
}
