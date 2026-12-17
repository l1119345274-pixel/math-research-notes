#include <cstdint>
#include <vector>
#include <algorithm>
#include <limits>
using i64 = int64_t;
using i128 = __int128;
extern "C" i64 residual(int n, const i64 *r, const i64 *a, int shift) {
    if(n<1 || n>3890 || shift!=52) return -6;
    // Bound all intermediate integer dot products by Cauchy-Schwarz.
    for(int i=0;i<n;i++) {
        i128 norm = 0;
        for(int j=0;j<n;j++) {
            i64 q = r[n*i+j];
            if(q < -(1LL<<55) || q > (1LL<<55)) return -1;
            if(j>i && q) return -2;
            norm += i128(q)*q;
        }
        if(norm >= i128(1)<<112) return -3;
    }
    std::vector<i128> sum(n);
    for (int i=0;i<n;i++) {
        const i64 *x = r+n*i;
        for (int j=0;j<=i;j++) {
            const i64 *y = r+n*j;
            i128 dot=0;
            for(int k=0;k<=j;k++) dot += i128(x[k])*y[k];
            if(a[i*n+j]!=a[j*n+i]) return -4;
            i128 d = i128(a[i*n+j])*(i128(1)<<shift)-dot;
            if(d<0) d=-d;
            sum[i] += d;
            if(i!=j) sum[j]+=d;
        }
    }
    auto maxsum = *std::max_element(sum.begin(),sum.end());
    return maxsum>std::numeric_limits<i64>::max() ? -5 : static_cast<i64>(maxsum);
}
