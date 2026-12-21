// ================================
// CBS3D
// ANALYTICAL P1 CONTINUITY AND EXTERIOR-FLUX VERIFICATION.
// ================================

#include "cbs/assembly/ContinuityDiagnostics.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

int main()
{
    cbs::CBSStateSI s;
    s.set_problem_sizes(1, 4, 4, 0);
    s.detJ(1) = 1.0;
    s.mat_elem(1) = 0;
    const double p[4][3] = {{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    const double grad[3][4] = {{-1,1,0,0},{-1,0,1,0},{-1,0,0,1}};
    const int face[4][3] = {{2,3,4},{1,3,4},{1,2,4},{1,2,3}};
    const double normals[4][3] = {{.5,.5,.5},{-.5,0,0},{0,-.5,0},{0,0,-.5}};
    for (int a = 1; a <= 4; ++a)
    {
        s.intma(a,1) = a;
        for (int d = 1; d <= 3; ++d)
            s.dNkdx((d-1)*4+a) = grad[d-1][a-1];
        s.iside(s.cfg.nsidpe,a) = 1;
        for (int j = 1; j <= 3; ++j)
        {
            s.iside(j,a) = face[a-1][j-1];
            s.face_norm(j,a) = normals[a-1][j-1];
        }
    }
    auto check = [](double x, double expected)
    {
        if (!std::isfinite(x) || std::abs(x-expected) > 1e-12)
            throw std::runtime_error("Continuity diagnostic analytical mismatch");
    };
    for (int a=1; a<=4; ++a)
    {
        s.unkno(1,a)=2;
        s.unkno(2,a)=0;
        s.unkno(3,a)=0;
    }
    auto m=cbs::continuity::evaluateLocal(s);
    check(m[0],1.0/6); check(m[1],0); check(m[2],0);
    check(m[3],0); check(m[4],1); check(m[5],1);

    // u = (x,y,z): div(u)=3, outward flux=3V=1/2.
    for (int a=1; a<=4; ++a)
        for (int d=1; d<=3; ++d)
            s.unkno(d,a)=p[a-1][d-1];
    m=cbs::continuity::evaluateLocal(s);
    check(m[1],.5); check(m[2],.5); check(m[3],1.5);
    check(m[4],0); check(m[5],.5);

    // u = (x,-y,0): nonconstant but divergence free.
    for (int a=1; a<=4; ++a)
        s.unkno(2,a)=-p[a-1][1], s.unkno(3,a)=0;
    m=cbs::continuity::evaluateLocal(s);
    check(m[1],0); check(m[2],0); check(m[3],0);
    check(m[5]-m[4],0);

    // Solid must contribute to neither volume nor flux.
    s.mat_elem(1)=1;
    m=cbs::continuity::evaluateLocal(s);
    for (double value:m) check(value,0);
    std::cout << "POST-CORRECTION CONTINUITY ANALYTICAL TESTS: PASS\n";
}
