// Integral points in the subgroup of the Hatley--Stack family.
// g++ -O3 -std=c++17 -fopenmp verify.cpp -lgmpxx -lgmp -o verify
// ./verify          (optional arguments: first and last m, inclusive)
// All enclosures and the final lattice certificate use integers only.
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <stdexcept>
#include <cstdlib>
#include <algorithm>
#include <cmath>
using Z=mpz_class;
using namespace std;
Z pow10(int n){Z x;mpz_ui_pow_ui(x.get_mpz_t(),10,n);return x;}
const Z F=pow10(82), C=pow10(53), B=pow10(12);
Z down(const Z& x,const Z& y){Z z; mpz_fdiv_q(z.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());return z;}
Z up(const Z& x,const Z& y){Z z; mpz_cdiv_q(z.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());return z;}
Z sqrti(const Z& x){Z z; mpz_sqrt(z.get_mpz_t(),x.get_mpz_t());return z;}
void check(bool v){if(!v)throw runtime_error("certificate check failed");}
// Intervals in units of 1/F. Products and quotients take nonnegative inputs.
struct I{ Z l,h; I():l(0),h(0){} I(const Z&a,const Z&b):l(a),h(b){check(a<=b);}
 explicit I(long n):l(F*n),h(l){} };
I operator+(const I&a,const I&b){return I(a.l+b.l,a.h+b.h);}
I operator-(const I&a,const I&b){return I(a.l-b.h,a.h-b.l);}
I operator*(const I&a,const I&b){check(a.l>=0&&b.l>=0);return I(down(a.l*b.l,F),up(a.h*b.h,F));}
I operator/(const I&a,const I&b){check(a.l>=0&&b.l>0);return I(down(a.l*F,b.h),up(a.h*F,b.l));}
I operator*(long k,const I&a){check(k>=0);return I(k*a.l,k*a.h);}
I operator/(const I&a,long k){check(k>0);return I(down(a.l,k),up(a.h,k));}
I root(const I&a){check(a.l>=0);return I(sqrti(a.l*F),sqrti(a.h*F)+1);}
I atan_inv(int n){
 I s(0);Z p=n;
 for(int k=0;k<110;k++){
  const Z d=p*(2*k+1);I v(down(F,d),up(F,d));
  s=k%2?s-v:s+v;p*=n*n;
 }
 check(p>F); return I(s.l-1,s.h+1);
}
const I PI=16*atan_inv(5)-4*atan_inv(239);
I period(const Z& m4,const I& e){
 // Cubic root: Newton's method only locates a candidate. Check both endpoints.
 Z r=F,ff=F*F;
 for(int j=0;j<9;j++){
  Z y=(2*m4*r*r*r+ff*F*m4)/(3*m4*r*r+ff);
  if(abs(y-r)<=1){r=y;break;}r=y;
 }
 I rho(r-3,r+3);
 auto signpoly=[&](const Z&x)->Z{return m4*x*x*x+ff*(x-m4*F);};
 check(signpoly(rho.l)<0&&signpoly(rho.h)>0);
 I d=root(3*rho*rho+e);
 I a(1),b=root((I(2)+(3*rho)/d)/4);
 for(int j=0;j<7;j++){I u=(a+b)/2;b=root(a*b);a=u;}
 I agm(min(a.l,b.l),max(a.h,b.h));
 return PI/(root(d)*agm);
}
// I(z) = integral from 0 to z of (1+e w^4-w^6)^(-1/2)dw.
// At w=z*t the perturbation is h*t^4-g*t^6, 0<=g<=h<=m^(-12).
I integral(const I& z,const I& e,const Z&m4){
 I z2=z*z,z4=z2*z2,h=e*z4,g=z2*z4;
 Z H=m4*m4*m4, power=H;
 int N=0;while(power<F){power*=H;++N;}
 I hpow[32]={I(1)},gpow[32]={I(1)};
 check(N<31);
 for(int i=1;i<=N;i++){hpow[i]=hpow[i-1]*h;gpow[i]=gpow[i-1]*g;}
 I ans(1),coef(1);
 for(int n=1;n<=N;n++){
   coef=((2*n-1)*coef)/(2*n);long bin=1;
   for(int j=0;j<=n;j++){
     I term=(bin*(coef*hpow[n-j]*gpow[j]))/(4*n+2*j+1);
     ans=((n+j)&1)?ans-term:ans+term;
     bin=bin*(n-j)/(j+1);
   }
 }
 // The alternating binomial remainder is at most 1/F.
 return z*I(ans.l-1,ans.h+1);
}
Z rounded(const I& u){
 Z a=down(C*(u.h+u.l)+F,2*F);
 check(abs(a*F-C*u.l)<=F&&abs(a*F-C*u.h)<=F);
 return a;
}
using Vec=array<Z,3>;
Z dot(const Vec&a,const Vec&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
Vec cross(const Vec&a,const Vec&b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
Z nearq(const Z&a,const Z&b){return down(2*a+b,2*b);}
void sub(Vec&a,const Vec&b,const Z&q){if(q!=0)for(int j=0;j<3;j++)a[j]-=q*b[j];}
void lattice(const Z& U,const Z& V){
 Vec x={1,0,U}, y={0,1,V}, z={0,0,C};
 // Integer LLL with delta=3/4. The proof uses only the independent
 // determinant and cross product checks below, not LLL correctness.
 for(int step=0;;step++){
  check(step<500);
  Z X=dot(x,x); sub(y,x,nearq(dot(y,x),X));
  Z Y=dot(y,y);
  if(4*Y<3*X){swap(x,y);continue;}
  Z W=dot(x,y),D=X*Y-W*W;
  sub(z,y,nearq(X*dot(y,z)-W*dot(x,z),D));
  sub(z,x,nearq(dot(x,z),X));
  Z T=dot(x,z);
  if(4*(X*dot(z,z)-T*T)<3*D){swap(y,z);continue;}
  break;
 }
 check(abs(dot(x,cross(y,z)))==C);
 for(auto &v:{x,y,z}) check((v[2]-v[0]*U-v[1]*V)%C==0);
 for(auto &w:{cross(x,y),cross(y,z),cross(z,x)})
  check(49*B*B*dot(w,w)<C*C);
}
void verify(long m){
 const Z m2=Z(m)*m,m4=m2*m2;
 I e(down(F,m4),up(F,m4));
 I omega=period(m4,e);
 I u=integral(I(1)/m/m,e,m4)/omega;
 I v=integral(I(1)/root(I(9)*I(m)*I(m)*I(m)*I(m)+I(4)),e,m4)/omega;
 lattice(rounded(u),rounded(v));
}
int main(int argc,char**argv){
 int first=argc>1?atoi(argv[1]):2,last=argc>2?atoi(argv[2]):199999;
 check(first>=2&&last>=first&&last<=199999);
 int failed=0,passed=0;
 #pragma omp parallel for schedule(dynamic,64) reduction(+:failed,passed)
 for(int m=first;m<=last;m++){
  try{verify(m);passed++;}
  catch(const exception& ex){
   failed++;
   #pragma omp critical
   cerr<<"FAILED m="<<m<<" "<<ex.what()<<"\n";
  }
 }
 cout<<first<<".."<<last<<"   passed="<<passed<<"   failed="<<failed<<endl;
 return failed||passed!=last-first+1;
}
