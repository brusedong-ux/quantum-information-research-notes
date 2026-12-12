#ifndef TWO_ROW_PRICE_20261212_H
#define TWO_ROW_PRICE_20261212_H

// Monotone upper bounds for Phi_{i/20}(m), in units of 2^-26.
// GCC C++17. See two-row-price-20261212.md for the enclosure proof.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cmath>

namespace rowprice {
constexpr int COUNT = 15;

namespace detail {
using I = long long;
using Wide = __int128;
constexpr I S = I(1) << 26;
constexpr I DEN = 20 * S;
constexpr int GRID = 1 << 14;
constexpr I STEP = S / GRID;
constexpr I TOL = I(1) << 13;
constexpr I F = I(1) << 50;

struct Values { I v[COUNT]; };
inline Values prefix[GRID+1] = {};

inline I ceildiv(Wide n, Wide d) {
    return static_cast<I>((n + d - 1) / d);
}

// Floating point only seeds the search. The returned root is certified
// by exact integer comparisons for every argument, including zero.
inline I isqrt(Wide x) {
    if (x <= 0) return 0;
    I y = static_cast<I>(std::sqrt(static_cast<double>(x)));
    while (Wide(y)*y > x) --y;
    while (Wide(y+1)*(y+1) <= x) ++y;
    return y;
}

// floor or ceiling of S*n^2/w. Both arguments use scale S.
// The continuous formula is also used at upper endpoints outside the
// physical t interval, where it is still increasing in t.
template<bool Upper> inline I base(I n, I t) {
    const Wide a = Wide(n)*S*S;
    const Wide b = Wide(S+n)*t*t;
    Wide num, den;
    if (Wide(S+n)*t*(S+t) <= a) {
        num = Wide(n)*n*S*S;
        den = a-b;
    } else {
        num = Wide(n)*(Wide(S+n)*(S+t)*(S+t) - 2*a);
        den = Wide(S)*S*S + b;
    }
    return Upper ? ceildiv(num,den) : static_cast<I>(num/den);
}

// Enclose min(20, (C_min/n)^2). Values >=20 give zero positive part
// for every nonzero price. n>0 and t is feasible.
struct Range { I lo, hi; };
inline Range ratio(I n, I t) {
    if (!t) return {S,S};
    const I N = n*(F/S);
    const I d = static_cast<I>((Wide(S+n)*t*t) >> 28);
    const I v = F-N-d;
    const Wide disc = Wide(v)*v - Wide(8)*N*d;
    if (v <= 1 || disc < 0) std::abort();
    const I hi_root = isqrt(disc)+1;
    const I lo_root = isqrt(Wide(v-1)*(v-1) - Wide(8)*N*(d+1));
    const I lo = std::min(5*S,S+static_cast<I>(Wide(4)*d*S/(v+hi_root)));
    const I hi = std::min(5*S,S+ceildiv(Wide(4)*(d+1)*S,v-1+lo_root));
    return {std::min(DEN,lo*lo/S),std::min(DEN,(hi*hi+S-1)/S)};
}

// The supplied lower bounds are attainable at this n or an earlier
// grid point. Each accepted interval is charged only once, not summed.
inline bool test(I n, I left, I right, Values& best) {
    const I down = base<false>(n,left);
    const I up = base<true>(n,right);
    const Range r = ratio(n,left);
    bool ok = true;
    for (int i=0; i<COUNT; ++i) {
        I b = DEN-i*r.lo;
        if (b<=0) break;
        const I a = DEN-i*r.hi;
        if (a>0) best.v[i] = std::max(best.v[i],down*a/DEN);
        if (up*b > (best.v[i]+TOL)*DEN) ok = false;
    }
    return ok;
}

inline void cover(I n, I left, I right, Values& best) {
    if (test(n,left,right,best)) return;
    const I mid = (left+right)/2;
    if (mid<=left || mid>=right) std::abort();
    cover(n,left,mid,best);
    cover(n,mid,right,best);
}

inline bool build() {
    for (int j=1; j<GRID; ++j) {
        const I n=STEP*j;
        Values& best = prefix[j];
        best = prefix[j-1];
        // last is floor(S*t_max), with t_max=1-sqrt(2*n/(1+n)).
        const I last = S-1-isqrt((Wide(2)*n*S*S-1)/(S+n));
        if (last<0 || Wide(S+n)*(S-last)*(S-last)<Wide(2)*n*S*S ||
            Wide(S+n)*(S-last-1)*(S-last-1)>=Wide(2)*n*S*S)
            std::abort();
        cover(n,last,last+1,best);
        if (last) cover(n,0,last,best);
    }
    for (int i=0; i<COUNT; ++i) prefix[GRID].v[i] = (20-i)*S/20;
    return true;
}
} // namespace detail

inline void prepare() {
    static const bool ready = detail::build();
    (void)ready;
}

inline long long get(int i, long long m) {
    using namespace detail;
    if (i<0 || i>=COUNT) std::abort();
    if (m<=0) return 0;
    prepare();
    if (m>=S) return ((20-i)*S+19)/20;
    const I cap = ((20-i)*std::min(S,2*m)+19)/20;
    const I cost = prefix[m/STEP].v[i]+TOL+((20-i)*STEP+9)/10;
    return std::min(cap,cost);
}
} // namespace rowprice

#endif
