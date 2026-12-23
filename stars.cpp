// Integer upper bounds for the compact part of every two-endpoint star sum.
// Input and output in units 10^(-18). Requires unsigned __int128.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>

using u64 = std::uint64_t;
using wide = unsigned __int128;
using Four = std::array<u64,4>;
constexpr u64 unit = 1000000000000000000ULL;
constexpr int R=72, N=2*R+7;
constexpr int step[4]={1,-1,N,-N};
constexpr int pos(int x,int y) { return (R+3+x)*N+R+3+y; }
constexpr u64 c=64*(unit/1000);
constexpr u64 tail=30000000000ULL; // 3e-8
u64 H[N*N], D[N*N];
Four den[N*N], W[N*N];

void require(bool ok) {
    if (!ok) std::abort();
}
u64 down(wide a, u64 b) {
    require(b && a<wide(b)*(4*unit));
    return u64(a/b);
}
u64 up(wide a, u64 b) {
    return down(a+b-1,b);
}

// For outgoing amounts a_i on a star, the comparison matrix is
// diag(a) + sqrt(a)sqrt(a)^T. Alternate lower and upper secular bounds.
u64 star(const Four& a) {
    u64 sum=0, maximum=0;
    for (u64 z:a) {sum+=z; maximum=std::max(maximum,z);}
    if (sum==maximum) return 2*sum;
    u64 t=sum+maximum;
    for (int j=0;j<4;j++) {
        wide num=0;
        u64 deno=0;
        bool lower=(j%2==0);
        for (u64 z:a) {
            require(t>z);
            constexpr u64 scale=1ULL<<34;
            wide u=wide(z)*scale;
            u64 q=down(u,t-z);
            require(q<=scale*4);
            num+=wide(z)*(lower?q:q+1);
            deno+=lower?q+1:q;
        }
        t=sum+(lower?down(num,deno):up(num,deno));
    }
    return t;
}

u64 bond(int i,int p,int k) {
    return up(wide(H[i])*H[p],den[i][k]+den[p][k]);
}

u64 bound(int X,int Y) {
    // i codes b, j codes u-b. A nonzero edge joins b and b-v.
    // All four arguments b,u-b,b-v,u-b+v must avoid the origin.
    int lo=X-R-1, low=Y-R-1;
    for(int x=lo;x<=R+1;x++) for(int y=low;y<=R+1;y++){
        int i=pos(x,y),j=pos(X-x,Y-y);
        D[i]=0;
        for(int k=0;k<4;k++){
            int t=i-step[k], p=j+step[k];
            u64 w=0;
            if (i!=pos(0,0) && j!=pos(0,0) && t!=pos(0,0) && p!=pos(0,0)) {
                if (H[i] && H[p]) w+=bond(i,p,k);
                if (H[t] && H[j]) w+=bond(t,j,k^1);
            }
            D[i]=std::max(D[i],w);
            W[i][k]=w;
        }
    }
    wide result=0;
    for(int x=lo;x<=R+1;x++) for(int y=low;y<=R+1;y++){
        int i=pos(x,y);
        if (!D[i]) continue;
        Four a{};
        for(int k=0;k<4;k++){
            u64 w=W[i][k];
            if (!w) continue;
            int t=i-step[k];
            require(W[t][k^1]==w);
            a[k]=up(wide(D[i])*w,D[i]+D[t]);
        }
        result+=star(a);
    }
    require(result<unit);
    return u64(result);
}

int main() {
    for(int x=0;x<=R;x++) for(int y=0;y<=x;y++) {
        u64 z;
        require(bool(std::cin>>z) && z<=unit/10 && (z==0)==(x==0));
        for(int a:{-1,1}) for(int b:{-1,1})
            H[pos(a*x,b*y)]=H[pos(b*y,a*x)]=z;
    }
    u64 h1=H[pos(1,0)]+tail;
    // h1 upper bound in the negative part, lower in the positive.
    for(int x=-R;x<=R;x++) for(int y=-R;y<=R;y++) {
        int i=pos(x,y);
        if (!H[i]) continue;
        for(int k=0;k<4;k++){
            int j=i-step[k];
            int m=(std::abs(j/N-R-3)+std::abs(j%N-R-3)==1)?2:1;
            wide num=wide(m)*H[pos(1,0)]*H[j];
            u64 extra=(num>wide(H[i])*unit)?unit:down(num,H[i]);
            den[i][k]=unit/2-up(wide(h1)*c,unit)+extra;
            require(den[i][k]>unit*4/10);
        }
    }
    for(int x=1;x<=2*R+1;x++) for(int y=0;y<=x;y++)
        std::cout << bound(x,y) << '\n';
}
