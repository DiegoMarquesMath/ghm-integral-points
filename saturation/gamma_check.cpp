// g++ -std=c++17 -O3 gamma_check.cpp -o gamma_check && ./gamma_check
// No external libraries. Columns: a, Delta_2^*, and its square root.
// An exception outside a=5 is checked to have no valuation > 2 away from 3.
#ifdef NDEBUG
#error Assertions must remain enabled.
#endif
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using Z = __int128;
using L = long long;
constexpr int N = 1000000, K = 253000000;
Z value[N+1], part[N+1];
bool cube_free[N+1];

L power(L x, L n, L p) {
    L z=1;
    while(n) {
        if(n%2) z=z*x%p;
        x=x*x%p;
        n/=2;
    }
    return z;
}
// Tonelli-Shanks for the primes with 3 a quadratic residue.
L root3(L p) {
    if(p%4==3) return power(3,(p+1)/4,p);
    L q=p-1,k=0,z=2;
    while(q%2==0) {q/=2; ++k;}
    while(power(z,(p-1)/2,p)==1) ++z;
    L c=power(z,q,p), x=power(3,(q+1)/2,p), t=power(3,q,p);
    while(t!=1) {
        L i=0,u=t;
        while(u!=1) {u=u*u%p; ++i;}
        assert(i<k);
        L b=power(c,1LL<<(k-i-1),p);
        x=x*b%p; c=b*b%p; t=t*c%p; k=i;
    }
    return x;
}
void strip(L r,L p) {
    for(L a=r;a<=N;a+=p) {
        assert(value[a]%p==0);
        int e=0;
        Z full=1;
        while(value[a]%p==0) {value[a]/=p; full*=p; ++e;}
        if(e>=2) part[a]*=full;
        if(e>=3) cube_free[a]=false;
    }
}
L root(Z n) {
    L l=0,h=1LL<<54;
    assert(Z(h)*h>n);
    while(h-l>1) {
        L m=(l+h)/2;
        if(Z(m)*m<=n) l=m;
        else h=m;
    }
    return l;
}
// The residual integer has at most two prime factors counted with
// multiplicity: all exceed k and the integer is strictly below k^3.
void finish(int a,L k) {
    Z x=value[a];
    assert(x>0 && x<Z(k)*k*k);
    if(x==1) return;
    L b=root(x);
    if(Z(b)*b==x) part[a]*=x;
}
int main() {
    vector<bool> composite(K+1);
    for(int i=2;i*i<=K;i++) if(!composite[i])
        for(int j=i*i;j<=K;j+=i) composite[j]=true;
    // For b=4a^2 the two factors b-3 and b^2+3b+9 have gcd dividing
    // 27. Remove the 3-parts (3 and 9 respectively when 3 divides a).
    for(L a=1;a<=N;a++) {
        part[a]=1; cube_free[a]=true;
        value[a]=(4*a*a-3)/(a%3==0?3:1);
        assert(value[a]%3!=0);
    }
    // 4a^2=3 has roots only for p=1,-1 mod 12.
    for(L p=5;p<=20000;p++) if(!composite[p] && (p%12==1 || p%12==11)) {
        L r=root3(p)*(p+1)/2%p;
        assert(4*r*r%p==3);
        strip(r,p); strip(p-r,p);
    }
    for(int a=1;a<=N;a++) {
        finish(a,20000);
        Z b=4LL*a*a;
        value[a]=(b*b+3*b+9)/(a%3==0?9:1);
        assert(value[a]%3!=0);
    }
    // For p>=5 the quartic vanishes iff (2a)^2/3 is a primitive
    // cube root of unity. It is a square, so p=1 mod 12. If z is
    // such a root, the four roots in a are +/- sqrt(3) z^j/2, j=1,2.
    for(L p=13;p<=K;p+=12) if(!composite[p]) {
        L r=root3(p)*(p+1)/2%p,z=1;
        assert(4*r*r%p==3);
        for(L g=2;z==1;g++) z=power(g,(p-1)/3,p);
        assert(z>1 && power(z,3,p)==1);
        for(int j=0;j<2;j++) {
            r=r*z%p;
            strip(r,p); strip(p-r,p);
        }
    }
    for(int a=2;a<=N;a++) {
        finish(a,K);
        Z b=4LL*a*a,D=b*b*b-27,s=part[a];
        assert(D%s==0);
        // Avoid overflowing s^3. All intermediate products for D fit in 128 bits.
        if(s>D/s/s) {
            assert(cube_free[a]);
            L t=root(s);
            assert(Z(t)*t==s && s<(Z(1)<<63));
            cout<<a<<" "<<L(s)<<" "<<t<<'\n';
        }
    }
}
