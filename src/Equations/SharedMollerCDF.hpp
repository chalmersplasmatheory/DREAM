#pragma once
// Experimental field-integrated spherical-cap construction for the
// constant Full gain. Inputs are signed physical pieces after orbit splitting.
// C++17. The returned masses are integrated over the pitch cells.
#include "DREAM/config.h"
#include <algorithm>
#include <array>
#include <map>
#include <tuple>
#include <cmath>
#include <vector>
#include <limits>
#include <stdexcept>
#include <numeric>
#include <utility>
#include <cstdint>

namespace DREAM::ko {
using std::vector;
using std::min;
using std::max;
using std::abs;
using std::sqrt;
constexpr real_t pi=3.1415926535897932384626433832795;
inline real_t sq(real_t x){return x*x;}
inline real_t perp(real_t x){return (1-x)*(1+x);}
inline real_t mix(real_t a,real_t b,real_t t){return t<.5?a+(b-a)*t:b-(b-a)*(1-t);}
struct Node {real_t t,w;};
struct Rule {
    vector<Node> q;
    explicit Rule(int n){
        if(n<1)throw std::invalid_argument("quadrature order");
        real_t sum=0;
        for(int i=0;i<n;++i){
            real_t x=-std::cos(pi*(i+.75)/(n+.5)),p=0,dp=0;
            for(int j=0;j<20;++j) {
                real_t old=0; p=1;
                for(int l=1;l<=n;++l) {
                    const real_t a=((2*l-1)*x*p-(l-1)*old)/l;
                    old=p; p=a;
                }
                dp=n*(old-x*p)/perp(x); x-=p/dp;
                if(abs(p/dp)<2e-16)break;
            }
            real_t a=(x+1)*pi/4;
            real_t w=pi/2*std::sin(2*a)/(perp(x)*dp*dp);
            sum+=w;
            q.push_back({sq(std::sin(a)),w});
        }
        for(auto& n0:q)n0.w/=sum;
    }
};
// t=2 asin(sqrt(beta/top))/pi. Construct a density on each uniform
// t interval from five neighboring cell averages. The antiderivative
// passes through every CDF knot. Reflect at smooth magnetic extrema.
// Optional literal linear-CDF integration splits at every single knot.
struct Field {
    struct Poly {real_t c,a,b,d,e;};
    real_t top;
    int n,limited=0;
    vector<real_t> F;
    vector<Poly> P;
    bool literal=false,uniform=true,rough=false;
    vector<Node> moments,two;
    Field(real_t bm,vector<real_t> knots,bool strict=false):
        top(bm),n(int(knots.size())-1),F(std::move(knots)),literal(strict) {
        if(!(top>=0 && top<1) || n<1 || F.front()!=0 || F.back()!=1)
            throw std::invalid_argument("field range or CDF");
        vector<real_t> slopes;
        for(int i=0;i<n;++i) {
            real_t s=(F[i+1]-F[i])*n;
            if(!(s>0))throw std::invalid_argument("CDF must be increasing");
            slopes.push_back(s); if(abs(s-1)>2.e-12)uniform=false;
        }
        auto s=[&](int i){return slopes[i<0?-1-i:(i>=n?2*n-1-i:i)];};
        // Smoothness alarm for unresolved angular structure and noisy knots.
        // On rough input honor the piecewise-linear CDF bin by bin. A caller
        // can instead dispatch to the ordinary CDF operator if cost matters.
        if(n>=3)for(int j=0;j<n;++j){
            real_t d4=s(j-2)-4*s(j-1)+6*s(j)-4*s(j+1)+s(j+2);
            if(abs(d4)>1.e-4)rough=true;
        }
        if(rough)literal=true;
        for(int j=0;j<n;++j) {
            real_t c=s(j),a=0,b=0,d=0,e=0;
            if(n>=3 && !literal && !uniform) {
                a=(s(j+1)-s(j-1))*.5;
                b=(s(j+1)+s(j-1)-2*c)*.5;
                d=((s(j+2)-s(j-2))*.25-a)/3;
                e=((s(j+2)+s(j-2)-2*c)*.125-b)/3;
                a-=1.25*d; b-=1.5*e;
                // Bound the deviation on [-1/2,1/2] and scale it down
                // without changing the mean if positivity is at risk.
                real_t bound=.5*abs(a)+abs(b)/6+.125*abs(d)+.05*abs(e);
                if(bound>.99*c){real_t r=.99*c/bound;a*=r;b*=r;d*=r;e*=r;++limited;}
            }
            P.push_back({c-b/12-e/80,a,b,d,e});
        }
        if(limited || n<3)literal=true;
        // Fejer-I quadrature for the entire field. Integrate the first
        // six cosine modes of the field measure once per surface.
        if(top<1.e-5 && top>0 && !literal){
            constexpr int N=6;
            real_t m[N]={1};
            if(!uniform){
                Rule integ(6);
                for(int i=0;i<n;++i)for(auto p:integ.q){
                    real_t t=(i+p.t)/n;
                    for(int j=1;j<N;++j)m[j]+=p.w/n*density(t)*std::cos(pi*t*j);
                }
            }
            for(int i=0;i<N;++i){
                real_t t=(i+.5)/N,v=1;
                for(int j=1;j<N;++j)v+=2*m[j]*std::cos(pi*t*j);
                if(v<=0){moments.clear();break;}
                moments.push_back({beta(t),v/N});
            }
            // Two-node Gaussian rule on beta/top from the first three moments.
            if(!moments.empty()){
                real_t mean=0,v=0,q=0;
                for(auto p:moments)mean+=p.w*p.t/top;
                for(auto p:moments){
                    real_t x=p.t/top-mean;
                    v+=p.w*x*x;q+=p.w*x*x*x;
                }
                if(v>1e-14){
                    real_t z=.5*q/v,r=sqrt(z*z+v);
                    real_t a=z-r,b=z+r;
                    if(mean+a>0 && mean+b<1)two={{top*(mean+a),b/(b-a)},{top*(mean+b),-a/(b-a)}};
                }
            }
        }
    }
    inline real_t density(real_t t) const {
        if(uniform)return 1;
        real_t v=n*t;
        int i=std::clamp(int(v),0,n-1);
        if(literal)return n*(F[i+1]-F[i]);
        real_t x=v-i-.5;
        auto p=P[i];
        return p.c+x*(p.a+x*(p.b+x*(p.d+x*p.e)));
    }
    inline real_t cumulative(real_t t) const {
        if(t<=0 || t>=1 || uniform)return t;
        real_t v=n*t;
        int i=min(n-1,int(v));
        if(literal)return mix(F[i],F[i+1],v-i);
        auto p=P[i];
        auto anti=[&](real_t x){
            return x*(p.c+x*(p.a/2+x*(p.b/3+x*(p.d/4+x*p.e/5))));
        };
        return F[i]+(anti(v-i-.5)-anti(-.5))/n;
    }
    inline real_t beta(real_t t) const {return top*sq(std::sin(pi*.5*t));}
    inline real_t coord(real_t b) const {
        if(b<=0)return 0;
        if(b>=top)return 1;
        return b<=top*.5?2/pi*std::asin(sqrt(b/top)):1-2/pi*std::asin(sqrt((top-b)/top));
    }
    // Linear lookup for the comparison implementation.
    inline real_t cdf(real_t b)const{
        real_t v=n*coord(b); int i=min(n-1,int(v));
        return mix(F[i],F[i+1],v-i);
    }
    inline real_t inv(real_t z)const{
        if(z<=0)return 0;
        if(z>=1)return top;
        int i=int(std::upper_bound(F.begin(),F.end(),z)-F.begin())-1;
        return beta((i+(z-F[i])/(F[i+1]-F[i]))/n);
    }
};
struct Band {real_t l,h;};
struct Piece {Band b; int sign,row;}; // sign=0 denotes both trapped directions
struct Grid {int rows=0; vector<Piece> pieces;};
struct Stats {
    long long faces=0,active=0,repair=0;
};
struct Cuts {
    real_t edge[112]={}; int n=0;
    inline void push(real_t a){if(n==112)throw std::overflow_error("too many field cuts");edge[n++]=a;}
    inline void sort(){
        std::sort(edge,edge+n);n=int(std::unique(edge,edge+n)-edge);
    }
};
// Compute the contact levels of a pair of faces in reference coordinates.
// A stable expression for a small difference of perpendicular momenta
// avoids spurious roots near chi=1. Extra roots cost only a split.
inline void contacts(Cuts& c,real_t top,real_t u,real_t v,real_t k) {
    real_t U=perp(u),V=perp(v),p=sqrt(U),q=sqrt(V),r=p*q;
    if(abs(k)<1 && p+q>0){
        real_t dif=(v-u)*(v+u)/(p+q);
        for(real_t s:{-1.,1.}) {
            real_t z=1-(dif*dif+2*(1+s*k)*r)/perp(k);
            if(z>0 && z<top && z<min(sq(u),sq(v)))c.push(z);
        }
    }
    if(k!=0){
        real_t z=1-min(U,V)/sq(k);
        if(z>min(sq(u),sq(v)) && z<top)c.push(z);
    }
}
inline real_t xloc(real_t u,real_t beta) {
    if(!beta)return u;
    return sqrt(max(0.,(u*u-beta)/(1-beta)));
}
inline real_t delta(real_t u,real_t beta) { // 1 - local pitch, rationalized
    return u*u<=beta?1:perp(u)/((1-beta)*(1+xloc(u,beta)));
}
inline real_t width(Band b,real_t beta) {
    if(beta>=sq(b.h))return 0;
    real_t h=xloc(b.h,beta);
    if(beta>=sq(b.l))return h;
    return ((b.h-b.l)*(b.h+b.l))/((1-beta)*(h+xloc(b.l,beta)));
}
// Weighted upper cap area. One of the two perpendicular components
// can be tiny even though its corresponding local pitch rounds to one.
inline real_t cap(real_t u,real_t v,real_t k,real_t beta) {
    if(u>=1 || v>=1)return 0;
    real_t w=1-beta;
    real_t U=(u*u<=beta)?w:perp(u), V=(v*v<=beta)?w:perp(v);
    real_t a=sqrt(max(0.,u*u-beta)), b=sqrt(max(0.,v*v-beta));
    real_t sw=sqrt(w), X=U/(1+a/sw),Y=V/(1+b/sw);
    real_t g,f,disc;
    if(abs(k)>.8){
        real_t dif=(k>0 && a*b>0)?(v-u)*(v+u)/(a+b):b-a;
        g=sw*((1-k)*a+dif);
        f=sw*((1-k)*b-dif);
        disc=U<V?perp(k)*w*U-g*g:perp(k)*w*V-f*f;
    }else{
        real_t h=w*k-a*b;
        disc=U*V-h*h;g=sw*(b-k*a);f=sw*(a-k*b);
    }
    if(disc<=0)return w*k>a*b?min(X,Y):0;
    real_t D=sqrt(disc);
    real_t A=std::atan2(D,g), B=std::atan2(D,f);
    real_t E=2*std::atan2(D,w*(1+k)+sw*(a+b));
    return (X*A+Y*B-w*E)/pi;
}
// Fold the sign into k first. Only call for -1<k<1.
// The largest attainable separation is at the last common field.
// For disjoint pitch bands the smallest separation is at the first field.
inline bool support(Band x,Band y,real_t k,real_t top){
    real_t end=min({top,sq(x.h),sq(y.h)});
    real_t a=xloc(x.l,end),b=xloc(y.l,end);
    if(k<-.9) {
        real_t r=sqrt(perp(a))+sqrt(perp(b));
        if((1+k)<=.5*(sq(a+b)+sq((b-a)*(b+a)/max(r,1e-300))))return false;
    }else if(k>.9){
        real_t r=sqrt(min(1.,perp(x.l)/(1-end)))+sqrt(min(1.,perp(y.l)/(1-end)));
        if((1-k)>=.5*(sq(a-b)+sq(r)))return false;
    }else if(k<=a*b-sqrt(perp(a)*perp(b)))return false;
    if(y.h<x.l)std::swap(x,y);
    if(x.h>=y.l)return true;
    real_t u=x.h,v=y.l;
    real_t d=v-u, r=sqrt(perp(u))+sqrt(perp(v));
    return (1-k)>.5*sq(d)*(1+sq((u+v)/r));
}
template<class Fn>
inline real_t integrate(const Field& f,const Rule& rule,Cuts& c,const Fn& fn) {
    if(f.top==0)return fn(0.);
    c.sort();
    real_t total=0;
    auto panel=[&](real_t l,real_t h){
        real_t s=0,ws=0;
        for(auto q:rule.q){
            real_t t=mix(l,h,q.t);
            real_t w=q.w*f.density(t);ws+=w;s+=w*fn(f.beta(t));
        }
        if(f.uniform || f.literal || h-l<1e-9)return s*(h-l);
        return (s/ws)*(f.cumulative(h)-f.cumulative(l));
    };
    real_t l=0;
    for(int i=1;i<c.n;++i){
        real_t h=f.coord(c.edge[i]);
        if(f.literal && !f.uniform){
            for(int j=int(f.n*l)+1;j<f.n && real_t(j)/f.n<h;++j){
                real_t m=real_t(j)/f.n;
                if(m>l){total+=panel(l,m);l=m;}
            }
        }
        if(h>l)total+=panel(l,h);
        l=h;
    }
    return total;
}
inline void bounce(Cuts& c,real_t stop,real_t u){
    if(u*u>0 && u*u<stop)c.push(u*u);
}
// Resolve both sides of the separatrix. A root just beyond a panel
// can create a layer as sharp as a bounce inside the panel.
inline void layers(Cuts& c,real_t end,real_t u){
    if(end<=0)return;
    for(real_t d=abs(end-u*u)*12;d>0 && d<end*.85;d*=64)
        c.push(end-d);
}
inline real_t marginal(const Field& f,const Rule& r,Band x){
    if(x.h<=x.l)return 0.;
    if(f.top==0)return x.h-x.l;
    real_t end=min(sq(x.h),f.top);
    Cuts c;c.push(0);c.push(end);bounce(c,end,x.l);layers(c,end,x.l);layers(c,end,x.h);
    return integrate(f,r,c,[&](real_t b){return (1-b)*width(x,b);});
}
inline real_t face(const Field& f,const Rule& r,real_t u,real_t v,real_t k){
    if(u>=1 || v>=1)return 0.;
    if(f.top==0)return cap(u,v,k,0);
    real_t x=xloc(u,f.top),y=xloc(v,f.top);
    if(abs(k)<.9 && k<=x*y-sqrt(perp(x)*perp(y)))return 0.;
    if(!f.moments.empty() && sq(min(u,v))>100*f.top){
        // No singularity within a generous extension of the field domain.
        real_t d=sqrt(perp(u)*perp(v));
        real_t gap=abs(abs(k-u*v)-d);
        if(gap>16*f.top/min(u,v)){
            real_t mass=0;
            bool smooth=!f.two.empty() && sq(min(u,v))>2048*f.top && gap>512*f.top/min(u,v);
            for(auto p:(smooth?f.two:f.moments))mass+=p.w*cap(u,v,k,p.t);
            return mass;
        }
    }
    Cuts c;c.push(0);c.push(f.top);bounce(c,f.top,u);bounce(c,f.top,v);
    contacts(c,f.top,u,v,k);layers(c,f.top,u);layers(c,f.top,v);
    return integrate(f,r,c,[&](real_t b){return cap(u,v,k,b);});
}
// Positive, contact-split, narrow-band fallback. Use the smaller band as
// the independent integration variable and d=1-x near the pole. Unlike
// squaring x directly, d preserves a thin cone even when x rounds to 1.
inline real_t quadrature(Band x,Band y,real_t k,real_t beta,const Rule& r){
    real_t dx=width(x,beta),dy=width(y,beta);
    if(!(dx>0 && dy>0))return 0;
    if(dy<dx){std::swap(x,y);std::swap(dx,dy);}
    real_t a=xloc(y.l,beta),b=xloc(y.h,beta);
    real_t L=delta(x.h,beta),U=L+dx;
    real_t yL=delta(y.h,beta),yH=delta(y.l,beta);
    real_t cut[6]={0,dx};
    int n=2;
    for(real_t d:{yL,yH}){
        real_t rad=sqrt(perp(k)*d*(2-d));
        real_t base=(1-k)+k*d;
        for(real_t z:{base-rad,base+rad})if(z>L && z<U)cut[n++]=z-L;
    }
    for(int i=1;i<n;++i)for(int j=i;j>0 && cut[j-1]>cut[j];--j)std::swap(cut[j-1],cut[j]);
    real_t total=0;
    for(int i=1;i<n;++i) {
        real_t s=0;
        for(auto p:r.q){
            real_t t=mix(cut[i-1],cut[i],p.t),d=L+t;
            real_t m=xloc(x.h,beta)-t;
            real_t v=sqrt(max(0.,perp(k)*d*(2-d)));
            real_t lo=a>.8?(1-k)+k*d-yH:a-k*m;
            real_t hi=b>.8?(1-k)+k*d-yL:b-k*m;
            if(hi<=-v || lo>=v)continue;
            real_t A=lo<=-v?-pi*.5:std::asin(std::clamp(lo/v,-1.,1.));
            real_t B=hi>=v?pi*.5:std::asin(std::clamp(hi/v,-1.,1.));
            s+=p.w*max(0.,B-A)/pi;
        }
        total+=s*(cut[i]-cut[i-1]);
    }
    return total*(1-beta);
}
// Independently split a single rectangle instead of subtracting
// field-integrated caps. A numerical-only mode is used for validation.
inline real_t direct(const Field& f,const Rule& r,const Rule& inner,Band x,Band y,
                     real_t k,bool numerical=false){
    if(abs(k)==1)return k>0?marginal(f,r,{max(x.l,y.l),min(x.h,y.h)}):0;
    if(!support(x,y,k,f.top))return 0.;
    const real_t end=min({sq(x.h),sq(y.h),f.top});
    Cuts c;c.push(0);c.push(end);
    for(real_t a:{x.l,y.l})bounce(c,end,a);
    for(real_t v:{x.l,x.h,y.l,y.h})layers(c,end,v);
    for(real_t a:{x.l,x.h})for(real_t b:{y.l,y.h})contacts(c,end,a,b,k);
    auto eval=[&](real_t beta) {
        if(numerical || min(x.h-x.l,y.h-y.l)<1e-10)
            return quadrature(x,y,k,beta,inner);
        real_t A=cap(x.l,y.l,k,beta),B=cap(x.h,y.l,k,beta);
        real_t C=cap(x.l,y.h,k,beta),D=cap(x.h,y.h,k,beta);
        real_t w=(A-B)-(C-D);
        if(w>2.e-13*(A+B+C+D))return w;
        if(A==0)return 0.;
        return quadrature(x,y,k,beta,inner);
    };
    return integrate(f,r,c,eval);
}
// For small nonpolar cells, take the first difference BEFORE integrating
// over field. Use the same field nodes for both sides, so unrelated errors
// in two large tails cannot be amplified by a tiny primary width.
// A strip with endpoints x.l and x.h and other threshold v is reused on
// both sides of that receiving face, also in the transposed orientation.
inline bool narrow(Band x){
    // A central trapped band also loses a factor of order h/xi_T
    // through its short accessible orbit. Detect small phase volume,
    // while keeping the well-conditioned graded polar caps on the fast path.
    return (x.h-x.l)*min(1.,x.h*12)<5.e-5 && (x.h-x.l)<.02*(1-x.l);
}
inline real_t strip(const Field& f,const Rule& rule,Band x,real_t v,real_t k){
    if(v>=1)return 0;
    real_t end=min(f.top,sq(x.h));
    Cuts c;c.push(0);c.push(end);
    for(real_t u:{x.l,x.h,v}){
        bounce(c,end,u);layers(c,end,u);
    }
    for(real_t u:{x.l,x.h})contacts(c,end,u,v,k);
    auto eval=[&](real_t beta){
        real_t dx=width(x,beta);
        if(dx<=0)return 0.;
        if(dx<1.e-9 && (1-x.l)>1.e-6)
            return quadrature(x,{v,1.},k,beta,rule);
        real_t L=xloc(x.l,beta),H=xloc(x.h,beta),y=xloc(v,beta);
        real_t m=L+dx*.5;
        real_t rad=sqrt(perp(k)*perp(m)),z=y-k*m;
        // An inexpensive smooth interior rule away from either cone edge.
        // On nearby edges use the exact two-cap difference.
        real_t variation=dx*(abs(k)+perp(k)*H/max(rad,1e-200));
        real_t mass=(1-beta)*dx;
        if(abs(abs(z)-rad)>128*variation && H<.99999){
            if(z>=rad)return 0.;
            if(z<=-rad)return mass;
            auto at=[&](real_t p){
                real_t a=(y-k*p)/sqrt(perp(k)*perp(p));
                return std::acos(std::clamp(a,-1.,1.))/pi;
            };
            if(abs(abs(z)-rad)>10000*variation)return mass*std::acos(z/rad)/pi;
            real_t d=dx*.2886751345948129;
            return .5*mass*(at(m-d)+at(m+d));
        }
        real_t a=cap(x.l,v,k,beta), b=cap(x.h,v,k,beta);
        return std::clamp(a-b,0.,mass);
    };
    return integrate(f,rule,c,eval);
}
// Precompute a sparse list of sign channels for rectangular grids. Identical
// absolute faces are reused in either orientation but never approximately merged.
struct Plan {
    struct Entry {Band x,y; int out,mult;bool minus; int id[4]; int s0=-1,s1=-1;};
    struct Edge {real_t a,b;bool minus;};
    struct Strip{Band x;real_t y;bool minus;};
    vector<Strip> strips;
    Grid in,out;
    vector<Entry> rec;
    vector<Edge> keys;
    explicit Plan(const Grid& I,const Grid& O):in(I),out(O) {
        vector<real_t> s;
        for(auto g:{&I,&O})for(auto p:g->pieces) {
            if(!(p.b.l>=0 && p.b.h<=1 && p.b.h>p.b.l && p.row>=0 && p.row<g->rows && abs(p.sign)<=1))
                throw std::invalid_argument("invalid orbit piece");
            s.push_back(p.b.l);s.push_back(p.b.h);
        }
        std::sort(s.begin(),s.end());
        s.erase(std::unique(s.begin(),s.end()),s.end());
        int n=int(s.size());
        vector<int> idx(2*n*n,-1);
        auto id=[&](real_t x,real_t y,bool minus){
            if(x>y)std::swap(x,y);
            int i=int(std::lower_bound(s.begin(),s.end(),x)-s.begin());
            int j=int(std::lower_bound(s.begin(),s.end(),y)-s.begin());
            int& v=idx[2*(i*n+j)+int(minus)];
            if(v<0){v=int(keys.size());keys.push_back({x,y,minus});}
            return v;
        };
        std::map<std::tuple<real_t,real_t,real_t,bool>,int> lookup;
        auto getStrip=[&](Band x,real_t y,bool neg){
            auto it=lookup.emplace(std::make_tuple(x.l,x.h,y,neg),int(strips.size()));
            if(it.second)strips.push_back({x,y,neg});
            return it.first->second;
        };
        for(auto p:I.pieces)for(auto q:O.pieces){
            Band x=p.b,y=q.b;
            for(int sign:{1,-1}){
                if(p.sign*q.sign!=0 && sign!=p.sign*q.sign)continue;
                bool neg=sign<0;
                rec.push_back({x,y,p.row*out.rows+q.row,p.sign==0 && q.sign==0?2:1,neg,
                    {id(x.l,y.l,neg),id(x.h,y.l,neg),id(x.l,y.h,neg),id(x.h,y.h,neg)}});
                if(narrow(x)!=narrow(y)){
                    Band a=narrow(x)?x:y,b=narrow(x)?y:x;
                    rec.back().s0=getStrip(a,b.l,neg);
                    rec.back().s1=getStrip(a,b.h,neg);
                }
            }
        }
    }
};
struct Engine {
    const Plan& plan;
    const Field& f;
    Rule outer,precise,inner;
    vector<real_t> cache,sc;
    Stats stats;
    Engine(const Plan& P,const Field& F,int n=22,int m=32,int h=16):
       plan(P),f(F),outer(n),precise(m),inner(h),cache(P.keys.size()),sc(P.strips.size()){}
    vector<real_t> run(real_t chi){
        if(!std::isfinite(chi) || abs(chi)>1)throw std::invalid_argument("chi");
        vector<real_t> out(size_t(plan.in.rows)*plan.out.rows,0.);
        if(abs(chi)==1){
            for(const auto& t:plan.rec){
                if((chi>0)==t.minus)continue;
                Band r{max(t.x.l,t.y.l),min(t.x.h,t.y.h)};
                if(r.l<r.h)out[t.out]+=t.mult*marginal(f,precise,r);
            }
            return out;
        }
        // A stamp is unnecessary. NaN denotes an unevaluated upper tail.
        std::fill(cache.begin(),cache.end(),std::numeric_limits<real_t>::quiet_NaN());
        std::fill(sc.begin(),sc.end(),std::numeric_limits<real_t>::quiet_NaN());
        auto tail=[&](int i){
            real_t& v=cache[i];
            if(std::isnan(v)){
                const auto& e=plan.keys[i];
                v=face(f,outer,e.a,e.b,e.minus?-chi:chi);
                ++stats.faces;
            }
            return v;
        };
        auto line=[&](int i){
            real_t& v=sc[i];
            if(std::isnan(v)){
                const auto& e=plan.strips[i];
                v=strip(f,outer,e.x,e.y,e.minus?-chi:chi);
            }
            return v;
        };
        for(const auto& t:plan.rec){
            real_t k=t.minus?-chi:chi;
            if(!support(t.x,t.y,k,f.top))continue;
            ++stats.active;
            real_t v=0;
            bool fallback=false;
            // Below this field contrast, separated interior bands use the
            // low-moment rule. A small positive tail is then often physical.
            bool regularTinyField=f.top<1.e-7 && min(t.x.h-t.x.l,t.y.h-t.y.l)>1.e-7
                && min(t.x.h,t.y.h)>sqrt(f.top)*.05;
            if(min(t.x.h-t.x.l,t.y.h-t.y.l)<1.e-10 &&
               ((narrow(t.x) && t.x.h-t.x.l<1.e-10)||(narrow(t.y) && t.y.h-t.y.l<1.e-10))){
                fallback=true;
            }else if(t.s0>=0 && !regularTinyField){
                real_t a=line(t.s0),b=line(t.s1);
                v=a-b;
                fallback=!(v>1.e-10*(a+b));
            }else if(narrow(t.x) && narrow(t.y) && !regularTinyField){
                fallback=true;
            }else{
                auto p=t.id;
                real_t A=tail(p[0]),B=tail(p[1]),C=tail(p[2]),D=tail(p[3]);
                v=(A-B)-(C-D);
                fallback=!(v>(regularTinyField?1.e-14:1.e-11)*(A+B+C+D));
            }
            if(fallback){
                ++stats.repair;
                v=direct(f,precise,inner,t.x,t.y,k);
            }
            if(!(v>=0 && std::isfinite(v)))throw std::runtime_error("invalid rectangle");
            out[t.out]+=t.mult*v;
        }
        return out;
    }
};
} // namespace ko
