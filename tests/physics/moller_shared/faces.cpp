// c++ -std=c++17 -O2 -Ibuild/include tests/physics/moller_shared/faces.cpp -o check-faces
// Exercise the shared path directly. Check raw mass before column normalization.
#include "../../../src/Equations/SharedMollerCDF.hpp"
#include <iostream>

using namespace DREAM::ko;

// A single positive row represents the two directions of a trapped orbit.
static Grid grid(const vector<real_t>& faces, real_t xiT) {
    Grid g;
    for (size_t j=1; j<faces.size(); ++j) {
        const Band b{faces[j-1],faces[j]};
        if (b.h<=xiT)
            g.pieces.push_back({b,0,g.rows++});
        else {
            if (b.l<xiT) throw std::invalid_argument("split at the trapped boundary");
            for (int sign:{-1,1})
                g.pieces.push_back({b,sign,g.rows++});
        }
    }
    return g;
}

int main() {
    const Rule outer(48), inner(48);
    real_t maxLoss=0, maxTV=0;
    for (real_t xiT: {0.,.4}) {
        const auto in=grid({0,.16,.4,.85,.997,1},xiT);
        const auto out=grid({0,.22,.4,.61,.89,.999,1},xiT);
        vector<real_t> knots;
        for (int i=0; i<=64; ++i) {
            const real_t x=i/64.;
            knots.push_back(x+.03*std::sin(pi*x));
        }
        const Field f(xiT*xiT,knots);
        if (f.literal) throw std::runtime_error("expected a smooth test measure");
        const Plan plan(in,out);
        Engine engine(plan,f);
        for (real_t chi: {-1.,-.999,-.36,0.,.74,.999,1.}) {
            const auto v=engine.run(chi);
            for (const Piece& x: in.pieces) {
                const real_t expected=(x.sign==0?2.:1.)*marginal(f,outer,x.b);
                real_t sum=0, distance=0;
                for (const Piece& y: out.pieces) {
                    const real_t mass=v[x.row*out.rows+y.row];
                    if (!(mass>=0 && std::isfinite(mass)))
                        throw std::runtime_error("invalid mass");
                    sum+=mass;
                    // Independent numerical rectangle integral. Count physical
                    // signs explicitly without consulting the lookup plan.
                    real_t ref=0;
                    for (int a: {-1,1}) for (int b: {-1,1})
                        if ((!x.sign || x.sign==a) && (!y.sign || y.sign==b))
                            ref+=direct(f,outer,inner,x.b,y.b,chi*a*b,true);
                    distance+=abs(ref-mass);
                }
                maxLoss=max(maxLoss,abs(sum/expected-1));
                maxTV=max(maxTV,.5*distance/expected);
            }
        }
        if (!engine.stats.faces) throw std::runtime_error("shared path unused");
    }
    std::cout << "max relative mass discrepancy " << maxLoss
              << ", max normalized half-L1 " << maxTV << '\n';
    return !(maxLoss<1e-6 && maxTV<1e-6);
}
