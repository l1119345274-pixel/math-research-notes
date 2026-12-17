// Build with clang++ -O3 -std=c++17 convolution.cpp -o convolution
// Run with ./convolution 61 < rebuilt_array (or 63).
// Input is a little-endian array of signed 64-bit heights.
#include <algorithm>
#include <fstream>
#include <limits>
#ifdef NDEBUG
#error This certificate requires assertions
#endif
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using u32 = uint32_t;
using u64 = uint64_t;
using wide = __int128_t;

std::string decimal(wide a) {
    if (a < 0) return "-" + decimal(-a);
    if (a < 10) return std::to_string(int(a));
    return decimal(a / 10) + char('0' + a % 10);
}
wide magnitude(wide x) {return x < 0 ? -x : x;}

template<u32 p>
u32 power(u32 x, u32 n) {
    u64 y = 1;
    while (n) {
        if (n & 1) y = y * x % p;
        x = u64(x) * x % p;
        n >>= 1;
    }
    return y;
}
template<u32 p>
void transform(std::vector<u32> &a, u32 root) {
    u32 n = a.size();
    for (u32 i = 1, j = 0; i < n; ++i) {
        u32 b = n >> 1;
        while (j & b) { j ^= b; b >>= 1; }
        j |= b;
        if (i < j) std::swap(a[i], a[j]);
    }
    std::vector<u32> w(n / 2);
    for (u32 m = 1; m < n; m *= 2) {
        u32 step = power<p>(root, n / (2*m));
        w[0] = 1;
        for (u32 j = 1; j < m; ++j) w[j] = u64(w[j-1])*step % p;
        for (u32 i = 0; i < n; i += 2*m) {
            for (u32 j = 0; j < m; ++j) {
                u32 x = a[i+j], y = u64(a[i+j+m])*w[j] % p;
                a[i+j] = u64(x)+y >= p ? u64(x)+y-p : u64(x)+y;
                a[i+j+m] = x >= y ? x - y : u64(x) + p - y;
            }
        }
    }
}
template<u32 p>
void append_modulus(const std::vector<int64_t> &v, std::vector<wide>& c, wide& modulus) {
    u32 n = 1;
    while (n < c.size()) n *= 2;
    assert((p-1)%n == 0);
    for (u32 d=2; d<=p/d; ++d) assert(p%d != 0);
    u32 g = 2;
    while (power<p>(g, (p-1)/2) == 1) ++g;
    u32 root = power<p>(g, (p-1)/n);
    assert(power<p>(root,n/2)==p-1);
    std::vector<u32> a(n);
    for (size_t i=0; i<v.size(); ++i) a[i] = (v[i]%int64_t(p)+p)%p;
    transform<p>(a,root);
    for (u32 &x:a) x = u64(x)*x % p;
    transform<p>(a,power<p>(root,p-2));
    u32 inverse_n=power<p>(n,p-2), inverse_mod=power<p>(modulus%p,p-2);
    assert(modulus%p);
    for (size_t i=0; i<c.size(); ++i) {
        u32 r=u64(a[i])*inverse_n % p;
        u32 t=((u64(r)+p-u32(c[i]%p))%p)*inverse_mod % p;
        assert(t<=((wide(1)<<126)-1-c[i])/modulus);
        c[i]+=modulus*t;
    }
    if constexpr(p!=2483027969u) modulus*=p;
    std::cerr << "checked modulus " << p << std::endl;
}
int main(int argc,char **argv) {
    assert((argc==2 || argc==3) && (std::string(argv[1])=="61" || std::string(argv[1])=="63"));
    bool positive=std::string(argv[1])=="61";
    size_t n=positive?33554432:13107200;
    std::vector<int64_t> v(n);
    std::cin.read((char*)v.data(), n*8);
    assert(size_t(std::cin.gcount())==n*8 && std::cin.peek()==EOF);
    wide S=0,squares=0;
    for(wide x:v) {
        S+=x;
        if(positive) assert(x>=0 && x<(wide(1)<<60));
        else {
            assert(magnitude(x)<(wide(1)<<56));
            assert(squares<(wide(1)<<124)-x*x);
            squares+=x*x;
        }
    }
    assert(S>0);
    std::vector<wide> c(2*n-1);
    wide mod=1;
    append_modulus<2013265921>(v,c,mod);
    append_modulus<1811939329>(v,c,mod);
    append_modulus<469762049>(v,c,mod);
    append_modulus<2281701377u>(v,c,mod);
    if(positive) {
        // c_true < 2^145 < P4 * 2483027969. No need to store P5 in a wide.
        assert(mod>(wide(1)<<121) && 2483027969u>(1u<<31));
        append_modulus<2483027969u>(v,c,mod);
    } else assert(2*squares < mod);
    wide peak=0, second=0;
    size_t k=0;
    for (size_t j=0; j<c.size(); ++j) {
        if(!positive && c[j]>mod/2)c[j]-=mod;
        wide b=magnitude(c[j]);
        assert(positive || b<=squares);
        if(b>peak) {second=peak; peak=b; k=j;}
        else second=std::max(second,b);
    }
    if(argc==3){
        std::ofstream out(argv[2],std::ios::binary);
        out.write((const char*)c.data(),c.size()*sizeof(wide));
        assert(out);
    }
    std::cout<<"n "<<n<<" S "<<decimal(S)<<" peak "<<decimal(peak)<<" k "<<k
             <<" second "<<decimal(second)<<std::endl;
}
