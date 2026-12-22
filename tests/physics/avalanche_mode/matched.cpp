// Compile with c++ -O2 -std=c++17 tests/physics/avalanche_mode/matched.cpp
#include "../../../src/Equations/MatchedAvalanche.hpp"
#include <iostream>

using namespace DREAM::MatchedAvalanche;

static void check(bool valid) {
    if (!valid)
        throw std::runtime_error("Matched avalanche regression failed.");
}

int main() {
    // Smooth artificial collision law. Independently evaluated reference values.
    const auto rates = [](double p) {
        return Collision{95*std::pow(p,.12),26*std::pow(p,.15)};
    };
    const Background b = {.12,5,.22,.31,.43,.52,.987,586.6792094962939,16*.19384858312969158};
    const double K = 2., E0 = marginal(b,rates(b.pm).S,K).E0;
    const Point join(.5,b,rates);
    auto eval = [&](double E,double N) {
        double lo = .06, hi = .5;
        for (int i=0; i<55; ++i) {
            double mid = (lo+hi)/2;
            if (Point(mid,b,rates).E>std::abs(E))
                lo = mid;
            else
                hi = mid;
        }
        return evaluate(E,(lo+hi)/2,b,N,rates);
    };

    check(std::abs(E0-.11443081978193409)<1e-12);
    check(std::abs(eval(.22,K).gamma-1.8337531031101624)<1e-9);
    check(std::abs(eval(join.E,K).gamma-7.66474049051095)<1e-10);
    check(eval(E0,K).gamma==0 && eval(0,K).dE==0 && eval(0,K).gamma<0);
    for (double E : {.8*E0,E0,E0*1.1,.22,.9*join.E,join.E,join.E*1.2,15*join.E}) {
        const auto z = eval(E,K), w = eval(-E,K);
        check(z.gamma==w.gamma && z.dE==-w.dE && z.dE>0);
        const double h = 1.e-6;
        const double fd = (eval(E*(1+h),K).gamma-eval(E*(1-h),K).gamma)/(2*h*E);
        const double fn = (eval(E,K*(1+h)).gamma-eval(E,K*(1-h)).gamma)/(2*h);
        check(std::abs(fd/z.dE-1)<2e-5);
        check(std::abs(fn-z.dLogK)<2e-5*(1+std::abs(fn)));
    }

    // Exercise the common weight rescaling with unusually steep endpoint slopes.
    const Marginal steep = {1,100,.32};
    const High high = {1.5,1,25};
    for (int i=0; i<=2000; ++i)
        check(connect(1+i/4000.,b,steep,high).slope>0);

    Background cylinder = b;
    cylinder.gb = cylinder.fp = 1;
    cylinder.xiT = 0;
    const auto exact = evaluate(.2,.6,cylinder,K,rates);
    cylinder.fp = 1.0000000000000921;
    const auto rounded = evaluate(.2,.6,cylinder,K,rates);
    check(exact.zero==rounded.zero && exact.gamma==rounded.gamma && exact.dE==rounded.dE);
    cylinder.fp = 1.0001;
    bool invalid = false;
    try {
        evaluate(.2,.6,cylinder,K,rates);
    } catch (const std::domain_error&) {
        invalid = true;
    }
    check(invalid);

    bool rejected = false;
    try {
        evaluate(100.,.04,b,K,rates);
    } catch (const std::domain_error&) {
        rejected = true;
    }
    check(rejected);
    std::cout << "Matched rate, derivative and domain tests passed.\n";
}
