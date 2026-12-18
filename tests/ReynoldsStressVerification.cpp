// ================================
// CBS3D
//
// VERIFICATION OF THE SSG/LRR-OMEGA CLOSURE, THE GENERIC CBS SCALAR-TRANSPORT
// RESIDUAL AND THE REYNOLDS-STRESS DIVERGENCE OF STEP 1.
//
// EVERY EXPECTED VALUE IS OBTAINED INDEPENDENTLY OF THE PRODUCTION KERNELS:
//
//   1. CONSTANTS        TMR omega-SET C4, C5 FROM C2_LRR = 0.52; THE ORIGINAL
//                       SSG NORMALISATION (C1 = 3.4, ...) HALVED (C2
//                       QUARTERED) GIVES THE TMR eps SET; D_SD = (2/3) D_GGD.
//   2. PRODUCTION       SIMPLE SHEAR dU/dy: P11 = -2 R12 S, P12 = -R22 S,
//                       P22 = P33 = 0; TRACE P_kk = -2 R_ik du_i/dx_k.
//   3. PRESSURE-STRAIN  TRACELESS FOR ANY GRADIENT; ZERO FOR ISOTROPIC R AND
//                       ZERO GRADIENT; LRR LOG-LAYER EQUILIBRIUM
//                       P_ij + PI_ij - eps_ij = 0 AT THE ROOT FOUND BY AN
//                       INDEPENDENT NEWTON SOLVE (a11 = 0.23973063973063979,
//                       a22 = -0.22895622895622891, a12 = -0.3054805540029093,
//                       S k/eps = 1/|a12|).
//   4. F1               HAND-EVALUATED tanh(zeta^4).
//   5. REALIZABILITY    A TENSOR THAT PASSES ALL 2 x 2 TESTS BUT HAS A NEGATIVE
//                       EIGENVALUE IS PROJECTED TO A POSITIVE SEMI-DEFINITE
//                       ONE; THE EIGEN-DECOMPOSITION RECONSTRUCTS R.
//   6. SCALAR RESIDUAL  CONVECTION, STABILISATION AND ANISOTROPIC DIFFUSION
//                       AGAINST DIRECT FORMULAE ON A SKEW TETRAHEDRON.
//   7. STEP 1           R = 0 WITH MODEL 2 REPRODUCES MODEL 0 BIT FOR BIT;
//                       WITH LINEAR R AND ALL FACES ON THE BOUNDARY THE ADDED
//                       RESIDUAL EQUALS -(V/4) dR_ij/dx_j (DIVERGENCE THEOREM).
//   8. WALL FUNCTION    LOG-LAYER STATE: -R12 = u_tau^2, k = u_tau^2/|a12|,
//                       P_ij + PI_ij - eps_ij = 0 WITH dU/dy = u_tau/(kappa y)
//                       AND THE WALL omega; FRAME COVARIANCE R' = Q R Q^T;
//                       POSITIVE DEFINITE; ZERO SLIP GIVES R = 0 AND THE
//                       VISCOUS omega = 6 nu/(beta1 y^2).
// ================================

#include "cbs/assembly/MomentumAssembly.hpp"
#include "cbs/assembly/ScalarTransportAssembly.hpp"
#include "cbs/turbulence/SSGLRROmega.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace
{
    using cbs::CBSStateSI;
    using cbs::Int;
    using cbs::Real;
    namespace tb = cbs::turbulence;

    int failures = 0;

    void check(const char* what, const Real got, const Real expected, const Real tolerance)
    {
        const Real scale = std::max({ Real(1.0), std::abs(expected) });
        if (!(std::abs(got - expected) <= tolerance * scale))
        {
            std::printf("FAIL %-48s got % .17e expected % .17e\n", what, got, expected);
            ++failures;
        }
    }

    void check_true(const char* what, const bool condition)
    {
        if (!condition)
        {
            std::printf("FAIL %s\n", what);
            ++failures;
        }
    }

    // --------------------------------------------------------------
    // 1. CONSTANTS
    // --------------------------------------------------------------
    void verify_constants()
    {
        const tb::SSGLRROmegaConstants c;
        check("C4 omega set", c.c4_w(), 0.5 * (18.0 * 0.52 + 12.0) / 11.0, 1e-15);
        check("C5 omega set", c.c5_w(), 0.5 * (-14.0 * 0.52 + 20.0) / 11.0, 1e-15);
        check("C4 omega set value", c.c4_w(), 0.97090909090909090, 1e-15);
        check("C5 omega set value", c.c5_w(), 0.57818181818181818, 1e-15);

        // ORIGINAL SSG NORMALISATION (b_ij = a_ij/2).
        check("SSG C1 = 3.4/2", c.c1_e, 3.4 / 2.0, 1e-15);
        check("SSG C1* = 1.8/2", c.c1s_e, 1.8 / 2.0, 1e-15);
        check("SSG C2 = 4.2/4", c.c2_e, 4.2 / 4.0, 1e-15);
        check("SSG C3* = 1.3/2", c.c3s_e, 1.3 / 2.0, 1e-15);
        check("SSG C4 = 1.25/2", c.c4_e, 1.25 / 2.0, 1e-15);
        check("SSG C5 = 0.4/2", c.c5_e, 0.4 / 2.0, 1e-15);
        check("LRR C1 = 3.6/2", c.c1_w, 3.6 / 2.0, 1e-15);

        const tb::SSGLRROmegaCoefficients w = tb::blendedCoefficients(1.0, c);
        const tb::SSGLRROmegaCoefficients e = tb::blendedCoefficients(0.0, c);
        check("D_SD omega set = 0.5 C_mu", w.d_sd, 0.5 * 0.09, 1e-15);
        check("D_SD eps set = (2/3) 0.22", e.d_sd, (2.0 / 3.0) * 0.22, 1e-15);
        const tb::SSGLRROmegaCoefficients h = tb::blendedCoefficients(0.3, c);
        check("blend beta at F1 = 0.3", h.beta, 0.3 * 0.075 + 0.7 * 0.0828, 1e-15);
    }

    // --------------------------------------------------------------
    // 2. PRODUCTION
    // --------------------------------------------------------------
    void verify_production()
    {
        const Real shear = 7.3;
        Real r[4][4] = {};
        r[1][1] = 1.1; r[2][2] = 0.6; r[3][3] = 0.8;
        r[1][2] = r[2][1] = -0.35;
        r[1][3] = r[3][1] = 0.05;
        r[2][3] = r[3][2] = -0.02;
        Real g[4][4] = {};
        g[1][2] = shear;

        Real p[4][4] = {};
        tb::production(r, g, p);
        check("simple shear P11", p[1][1], -2.0 * r[1][2] * shear, 1e-14);
        check("simple shear P12", p[1][2], -r[2][2] * shear, 1e-14);
        check("simple shear P13", p[1][3], -r[2][3] * shear, 1e-14);
        check("simple shear P22", p[2][2], 0.0, 1e-14);
        check("simple shear P33", p[3][3], 0.0, 1e-14);

        Real g2[4][4] = {};
        Real value = 0.37;
        for (Int i = 1; i <= 3; ++i)
        {
            for (Int j = 1; j <= 3; ++j)
            {
                g2[i][j] = value;
                value = std::fmod(value * 3.71 + 0.13, 2.0) - 1.0;
            }
        }
        tb::production(r, g2, p);
        Real trace = 0.0;
        for (Int i = 1; i <= 3; ++i)
        {
            for (Int k = 1; k <= 3; ++k)
            {
                trace -= 2.0 * r[i][k] * g2[i][k];
            }
        }
        check("general P_kk = -2 R_ik G_ik", p[1][1] + p[2][2] + p[3][3], trace, 1e-13);
        check("general P symmetric", p[1][3], p[3][1], 1e-15);
    }

    // --------------------------------------------------------------
    // 3. PRESSURE-STRAIN
    // --------------------------------------------------------------
    void verify_pressure_strain()
    {
        const tb::SSGLRROmegaConstants c;

        Real r[4][4] = {};
        r[1][1] = 1.1; r[2][2] = 0.6; r[3][3] = 0.8;
        r[1][2] = r[2][1] = -0.35;
        r[1][3] = r[3][1] = 0.05;
        r[2][3] = r[3][2] = -0.02;
        Real g[4][4] = {};
        Real value = 0.41;
        for (Int i = 1; i <= 3; ++i)
        {
            for (Int j = 1; j <= 3; ++j)
            {
                g[i][j] = value;
                value = std::fmod(value * 2.93 + 0.27, 2.0) - 1.0;
            }
        }

        for (const Real f1 : { 0.0, 0.4, 1.0 })
        {
            const tb::SSGLRROmegaCoefficients b = tb::blendedCoefficients(f1, c);
            Real pi[4][4] = {};
            tb::pressureStrain(r, g, 13.0, c.c_mu, b, pi);
            check("PI traceless", pi[1][1] + pi[2][2] + pi[3][3], 0.0, 1e-12);
            check("PI symmetric", pi[2][3], pi[3][2], 1e-14);
        }

        // ISOTROPIC STRESS AND ZERO GRADIENT: NO REDISTRIBUTION.
        Real iso[4][4] = {};
        iso[1][1] = iso[2][2] = iso[3][3] = 0.4;
        Real zero[4][4] = {};
        Real pi[4][4] = {};
        tb::pressureStrain(iso, zero, 5.0, c.c_mu, tb::blendedCoefficients(0.5, c), pi);
        for (Int i = 1; i <= 3; ++i)
        {
            for (Int j = 1; j <= 3; ++j)
            {
                check("PI isotropic zero", pi[i][j], 0.0, 1e-15);
            }
        }

        // LRR LOG-LAYER EQUILIBRIUM (F1 = 1), k = 1, eps = 1.
        const Real k = 1.0;
        const Real omega = 1.0 / (c.c_mu * k);
        const Real a11 = 0.23973063973063979;
        const Real a22 = -0.22895622895622891;
        const Real a12 = -0.3054805540029093;
        const Real a33 = -a11 - a22;
        Real req[4][4] = {};
        req[1][1] = k * (a11 + 2.0 / 3.0);
        req[2][2] = k * (a22 + 2.0 / 3.0);
        req[3][3] = k * (a33 + 2.0 / 3.0);
        req[1][2] = req[2][1] = k * a12;
        Real geq[4][4] = {};
        geq[1][2] = 1.0 / std::abs(a12);

        Real p[4][4] = {};
        tb::production(req, geq, p);
        const tb::SSGLRROmegaCoefficients b = tb::blendedCoefficients(1.0, c);
        tb::pressureStrain(req, geq, omega, c.c_mu, b, pi);
        const Real eps = c.c_mu * k * omega;
        check("log layer P = eps", 0.5 * (p[1][1] + p[2][2] + p[3][3]), eps, 1e-13);
        for (Int i = 1; i <= 3; ++i)
        {
            for (Int j = 1; j <= 3; ++j)
            {
                const Real balance =
                    p[i][j] + pi[i][j] - (i == j ? (2.0 / 3.0) * eps : 0.0);
                check("log layer P + PI - eps = 0", balance, 0.0, 1e-12);
            }
        }
        check("log layer R22 < R33", req[2][2] < req[3][3] ? 1.0 : 0.0, 1.0, 0.0);
    }

    // --------------------------------------------------------------
    // 4. F1
    // --------------------------------------------------------------
    void verify_f1()
    {
        const tb::SSGLRROmegaConstants c;
        const Real k = 0.02;
        const Real omega = 350.0;
        const Real d = 0.004;
        const Real nu = 1.5e-5;
        const Real gkw = 2.7;

        const Real a1 = std::sqrt(k) / (0.09 * omega * d);
        const Real a2 = 500.0 * nu / (omega * d * d);
        const Real cd = std::max(1.712 * gkw / omega, 1.0e-20);
        const Real a3 = 4.0 * 0.856 * k / (cd * d * d);
        const Real zeta = std::min(std::max(a1, a2), a3);
        check("F1 hand value", tb::blendingF1(k, omega, d, nu, gkw, c),
              std::tanh(std::pow(zeta, 4.0)), 1e-15);

        // NEGATIVE CROSS PRODUCT: CD AT ITS FLOOR, THIRD ARGUMENT INACTIVE.
        const Real zeta_neg = std::max(a1, a2);
        check("F1 with CD floor", tb::blendingF1(k, omega, d, nu, -1.0, c),
              std::tanh(std::pow(zeta_neg, 4.0)), 1e-15);
    }

    // --------------------------------------------------------------
    // 5. REALIZABILITY
    // --------------------------------------------------------------
    void verify_realizability()
    {
        // ALL 2 x 2 MINORS NON-NEGATIVE, YET det R = -2.888 < 0.
        Real r[7] = { 0.0, 1.0, 1.0, 1.0, 0.9, 0.9, -0.9 };
        const Real det =
            r[1] * (r[2] * r[3] - r[6] * r[6])
            - r[4] * (r[4] * r[3] - r[6] * r[5])
            + r[5] * (r[4] * r[6] - r[2] * r[5]);
        check_true("example has negative determinant", det < 0.0);

        Real lambda[4] = {};
        Real v[4][4] = {};
        tb::symmetricEigen(r, lambda, v);
        for (Int i = 1; i <= 3; ++i)
        {
            for (Int j = i; j <= 3; ++j)
            {
                Real value = 0.0;
                for (Int m = 1; m <= 3; ++m)
                {
                    value += v[i][m] * lambda[m] * v[j][m];
                }
                check("eigen reconstruction", value, r[tb::rsm_index(i, j)], 1e-13);
            }
        }
        check("eigen product = det", lambda[1] * lambda[2] * lambda[3], det, 1e-13);

        Int clips[3] = { 0, 0, 0 };
        Real only_components[7];
        std::copy(r, r + 7, only_components);
        tb::realize(only_components, false, clips);
        check_true("component checks pass the example", clips[0] == 0 && clips[1] == 0);

        tb::realize(r, true, clips);
        check_true("eigenvalue clip counted", clips[2] == 1);
        tb::symmetricEigen(r, lambda, v);
        for (Int m = 1; m <= 3; ++m)
        {
            check_true("projected eigenvalue >= 0", lambda[m] >= -1.0e-14);
        }

        Real bad[7] = { 0.0, -0.1, 0.5, 0.2, 0.9, 0.0, 0.1 };
        Int c2[3] = { 0, 0, 0 };
        tb::realize(bad, false, c2);
        check_true("negative normal clipped", c2[0] == 1 && bad[1] == 0.0);
        check_true("shear bound applied", c2[1] >= 1 && std::abs(bad[4]) <= std::sqrt(bad[1] * bad[2]));
    }

    // --------------------------------------------------------------
    // SKEW TETRAHEDRON
    // --------------------------------------------------------------
    struct Tet
    {
        Real xyz[5][4] = {};
        Real grad[5][4] = {};
        Real det_j = 0.0;
        Real volume = 0.0;
    };

    Tet make_tet()
    {
        Tet t;
        const Real xyz[5][4] =
        {
            { 0, 0, 0, 0 },
            { 0, 0.10, -0.03, 0.02 },
            { 0, 1.27, 0.11, -0.07 },
            { 0, 0.23, 0.91, 0.17 },
            { 0, 0.31, 0.19, 1.13 }
        };
        Real j[4][4] = {};
        for (Int i = 1; i <= 4; ++i)
        {
            for (Int d = 1; d <= 3; ++d)
            {
                t.xyz[i][d] = xyz[i][d];
            }
        }
        for (Int row = 1; row <= 3; ++row)
        {
            j[row][1] = xyz[2][row] - xyz[1][row];
            j[row][2] = xyz[3][row] - xyz[1][row];
            j[row][3] = xyz[4][row] - xyz[1][row];
        }
        t.det_j =
            j[1][1] * (j[2][2] * j[3][3] - j[2][3] * j[3][2])
          - j[1][2] * (j[2][1] * j[3][3] - j[2][3] * j[3][1])
          + j[1][3] * (j[2][1] * j[3][2] - j[2][2] * j[3][1]);
        t.volume = t.det_j / 6.0;

        Real inv[4][4] = {};
        inv[1][1] =  (j[2][2] * j[3][3] - j[2][3] * j[3][2]) / t.det_j;
        inv[1][2] = -(j[1][2] * j[3][3] - j[1][3] * j[3][2]) / t.det_j;
        inv[1][3] =  (j[1][2] * j[2][3] - j[1][3] * j[2][2]) / t.det_j;
        inv[2][1] = -(j[2][1] * j[3][3] - j[2][3] * j[3][1]) / t.det_j;
        inv[2][2] =  (j[1][1] * j[3][3] - j[1][3] * j[3][1]) / t.det_j;
        inv[2][3] = -(j[1][1] * j[2][3] - j[1][3] * j[2][1]) / t.det_j;
        inv[3][1] =  (j[2][1] * j[3][2] - j[2][2] * j[3][1]) / t.det_j;
        inv[3][2] = -(j[1][1] * j[3][2] - j[1][2] * j[3][1]) / t.det_j;
        inv[3][3] =  (j[1][1] * j[2][2] - j[1][2] * j[2][1]) / t.det_j;
        for (Int d = 1; d <= 3; ++d)
        {
            t.grad[2][d] = inv[1][d];
            t.grad[3][d] = inv[2][d];
            t.grad[4][d] = inv[3][d];
            t.grad[1][d] = -t.grad[2][d] - t.grad[3][d] - t.grad[4][d];
        }
        return t;
    }

    // --------------------------------------------------------------
    // 6. SCALAR RESIDUAL
    // --------------------------------------------------------------
    void verify_scalar_residual()
    {
        const Tet t = make_tet();
        cbs::ScalarTransportElement e;
        e.volume = t.volume;
        e.dt = 0.013;
        const Real u[5][4] =
        {
            { 0, 0, 0, 0 },
            { 0, 1.3, -0.2, 0.4 },
            { 0, 0.7, 0.5, -0.1 },
            { 0, -0.4, 0.9, 0.3 },
            { 0, 0.2, -0.6, 1.1 }
        };
        for (Int a = 1; a <= 4; ++a)
        {
            for (Int d = 1; d <= 3; ++d)
            {
                e.grad_n[a][d] = t.grad[a][d];
                e.velocity[a][d] = u[a][d];
            }
        }
        cbs::ScalarTransportAssembly::completeKinematics(e);

        const Real q[5] = { 0, 0.37, -0.12, 0.81, 0.05 };
        const Real kt[4][4] =
        {
            { 0, 0, 0, 0 },
            { 0, 0.30, 0.04, -0.02 },
            { 0, 0.04, 0.21, 0.03 },
            { 0, -0.02, 0.03, 0.17 }
        };

        Real r[5] = {};
        cbs::ScalarTransportAssembly::residual(e, q, kt, r);

        // INDEPENDENT EVALUATION BY FOUR-POINT DEGREE-2 QUADRATURE (KEAST),
        // WHICH IS EXACT FOR THE QUADRATIC INTEGRANDS N_a div(u q) AND
        // div(u N_a) div(u q).
        const Real alpha = 0.5854101966249685;
        const Real beta = 0.1381966011250105;
        Real gq[4] = {};
        Real div_u = 0.0;
        for (Int d = 1; d <= 3; ++d)
        {
            for (Int a = 1; a <= 4; ++a)
            {
                gq[d] += q[a] * t.grad[a][d];
                div_u += u[a][d] * t.grad[a][d];
            }
        }

        for (Int a = 1; a <= 4; ++a)
        {
            Real expected = 0.0;
            for (Int p = 1; p <= 4; ++p)
            {
                Real n[5] = {};
                for (Int b = 1; b <= 4; ++b)
                {
                    n[b] = b == p ? alpha : beta;
                }
                Real up[4] = {};
                Real qp = 0.0;
                for (Int b = 1; b <= 4; ++b)
                {
                    qp += n[b] * q[b];
                    for (Int d = 1; d <= 3; ++d)
                    {
                        up[d] += n[b] * u[b][d];
                    }
                }
                Real div_uq = qp * div_u;
                Real div_una = n[a] * div_u;
                for (Int d = 1; d <= 3; ++d)
                {
                    div_uq += up[d] * gq[d];
                    div_una += up[d] * t.grad[a][d];
                }
                const Real w = t.volume / 4.0;
                expected += w * (-n[a] * div_uq - 0.5 * e.dt * div_una * div_uq);
            }
            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = 1; j <= 3; ++j)
                {
                    expected -= t.volume * t.grad[a][i] * kt[i][j] * gq[j];
                }
            }
            check("scalar residual vs quadrature", r[a], expected, 1e-13);
        }

        // DIFFUSION ALONE CONSERVES: SUM OVER NODES IS ZERO.
        cbs::ScalarTransportElement still = e;
        for (Int a = 1; a <= 4; ++a)
        {
            for (Int d = 1; d <= 3; ++d)
            {
                still.velocity[a][d] = 0.0;
            }
        }
        cbs::ScalarTransportAssembly::completeKinematics(still);
        cbs::ScalarTransportAssembly::residual(still, q, kt, r);
        check("diffusion sums to zero", r[1] + r[2] + r[3] + r[4], 0.0, 1e-14);
    }

    // --------------------------------------------------------------
    // 7. STEP 1 REYNOLDS-STRESS DIVERGENCE
    // --------------------------------------------------------------
    CBSStateSI make_momentum_state(const Tet& t, const Int model)
    {
        CBSStateSI s;
        s.cfg.turbulence_on = 1;
        s.cfg.turbulence_model = model;
        s.cfg.dimensional_mode = 0;
        s.cfg.material_properties_enabled = 0;
        s.cfg.ani = 1.7e-3;
        s.cfg.dtreal = 0.01;
        s.cfg.rsm_momentum_split = 0;

        s.initialise_local_topology();
        s.set_problem_sizes(1, 4, 0, 0);
        s.ncolor = 1;
        s.color_ptr = { 0, 1 };
        s.color_elem = { 1 };

        const Real u[5][4] =
        {
            { 0, 0, 0, 0 },
            { 0, 0.9, 0.1, -0.2 },
            { 0, 1.2, -0.3, 0.05 },
            { 0, 0.4, 0.6, 0.2 },
            { 0, -0.1, 0.25, 0.7 }
        };
        for (Int a = 1; a <= 4; ++a)
        {
            s.intma(a, 1) = a;
            for (Int d = 1; d <= 3; ++d)
            {
                s.coord(d, a) = t.xyz[a][d];
                s.unkn1(d, a) = u[a][d];
                s.unkno(d, a) = u[a][d];
            }
        }
        s.mat_elem(1) = 0;
        s.detJ(1) = t.det_j;
        s.delte(1) = 0.01;
        for (Int d = 1; d <= 3; ++d)
        {
            for (Int a = 1; a <= 4; ++a)
            {
                s.dNkdx((d - 1) * 4 + a) = t.grad[a][d];
            }
        }

        // EVERY FACE ON THE BOUNDARY; AREA-WEIGHTED OUTWARD NORMAL OF THE FACE
        // OPPOSITE NODE f IS -3 V grad(N_f).
        s.fedge.fill(1);
        for (Int f = 1; f <= 4; ++f)
        {
            for (Int d = 1; d <= 3; ++d)
            {
                s.annxf(d, f, 1) = -3.0 * t.volume * t.grad[f][d];
            }
        }

        s.rsm.resize(6, 4);
        s.rsm.fill(0.0);
        s.nu_t_e.fill(0.0);
        s.rsm_strain_bar_e.resize(6, 1);
        s.rsm_strain_bar_e.fill(0.0);
        return s;
    }

    void verify_step1()
    {
        const Tet t = make_tet();

        CBSStateSI s0 = make_momentum_state(t, 0);
        CBSStateSI s2 = make_momentum_state(t, 2);
        cbs::MomentumAssembly::assembleStep1Rhs(s0);
        cbs::MomentumAssembly::assembleStep1Rhs(s2);
        bool identical = true;
        for (Int a = 1; a <= 4; ++a)
        {
            for (Int i = 1; i <= 3; ++i)
            {
                identical = identical && (s0.rhs(i, a) == s2.rhs(i, a));
            }
        }
        check_true("model 2 with R = 0 equals model 0 bit for bit", identical);

        // LINEAR R: R_c(x) = c0 + c . x FOR EACH COMPONENT.
        Real gradient[7][4] = {};
        Real base[7] = {};
        for (Int comp = 1; comp <= 6; ++comp)
        {
            base[comp] = 0.1 * comp;
            for (Int d = 1; d <= 3; ++d)
            {
                gradient[comp][d] = 0.07 * comp - 0.11 * d + 0.013 * comp * d;
            }
        }
        for (Int a = 1; a <= 4; ++a)
        {
            for (Int comp = 1; comp <= 6; ++comp)
            {
                Real value = base[comp];
                for (Int d = 1; d <= 3; ++d)
                {
                    value += gradient[comp][d] * t.xyz[a][d];
                }
                s2.rsm(comp, a) = value;
            }
        }
        cbs::MomentumAssembly::assembleStep1Rhs(s2);

        for (Int a = 1; a <= 4; ++a)
        {
            for (Int i = 1; i <= 3; ++i)
            {
                Real divergence = 0.0;
                for (Int j = 1; j <= 3; ++j)
                {
                    divergence += gradient[tb::rsm_index(i, j)][j];
                }
                const Real expected = -(t.volume / 4.0) * divergence;
                check("Step 1 Reynolds-stress divergence",
                      s2.rhs(i, a) - s0.rhs(i, a), expected, 1e-13);
            }
        }
    }
}

namespace
{
    // --------------------------------------------------------------
    // 8. WALL FUNCTION
    // --------------------------------------------------------------
    void verify_wall_function()
    {
        const tb::SSGLRROmegaConstants c;
        const Real u_tau = 0.7;
        const Real kappa = 0.41;
        const Real y = 0.01;
        const Real nu = 1.0e-12;

        // CANONICAL FRAME: t = x, n = y.
        const Real t0[3] = {1.0, 0.0, 0.0};
        const Real n0[3] = {0.0, 1.0, 0.0};
        Real r[7] = {};
        tb::wallFunctionStress(u_tau, t0, n0, r);
        const Real k = 0.5 * (r[1] + r[2] + r[3]);
        check("wall R12 = -u_tau^2", r[tb::rsm_index(1, 2)], -u_tau * u_tau, 1e-14);
        check("wall k/u_tau^2 = 1/|a12|", k / (u_tau * u_tau), 1.0 / 0.3054805540029093, 1e-13);
        check("wall R11/u_tau^2", r[1] / (u_tau * u_tau), (0.23973063973063979 + 2.0 / 3.0) / 0.3054805540029093, 1e-13);
        check("wall R13 = R23 = 0", std::abs(r[5]) + std::abs(r[6]), 0.0, 1e-15);

        // THE STATE IS THE LRR LOG-LAYER EQUILIBRIUM: WITH dU/dy = u_tau/(kappa y)
        // AND omega = wallFunctionOmega, P_ij + PI_ij - eps_ij = 0.
        const Real omega = tb::wallFunctionOmega(u_tau, y, nu, kappa, c);
        check("wall omega log limit", omega,
              u_tau / (c.c_mu / 0.3054805540029093 * kappa * y), 1e-10);
        Real rr[4][4] = {};
        for (Int i = 1; i <= 3; ++i)
        {
            for (Int j = 1; j <= 3; ++j)
            {
                rr[i][j] = r[tb::rsm_index(i, j)];
            }
        }
        Real g[4][4] = {};
        g[1][2] = u_tau / (kappa * y);
        Real p[4][4] = {};
        Real pi[4][4] = {};
        tb::production(rr, g, p);
        tb::pressureStrain(rr, g, omega, c.c_mu, tb::blendedCoefficients(1.0, c), pi);
        const Real eps = c.c_mu * k * omega;
        check("wall eps = u_tau^3/(kappa y)", eps, u_tau * u_tau * u_tau / (kappa * y), 1e-9);
        for (Int i = 1; i <= 3; ++i)
        {
            for (Int j = 1; j <= 3; ++j)
            {
                const Real balance =
                    p[i][j] + pi[i][j] - (i == j ? (2.0 / 3.0) * eps : 0.0);
                check("wall state P + PI - eps = 0", balance / eps, 0.0, 1e-9);
            }
        }

        // ROTATED FRAME: R' = Q R Q^T WITH Q = [t n b] (COLUMNS), AND A
        // NON-UNIT, NON-ORTHOGONAL INPUT TANGENT (RE-ORTHOGONALISED).
        const Real th = 0.37;
        const Real ph = -1.1;
        const Real tq[3] = {std::cos(th) * std::cos(ph), std::sin(th) * std::cos(ph), std::sin(ph)};
        const Real nq[3] = {-std::sin(th), std::cos(th), 0.0};
        const Real bq[3] =
        {
            tq[1] * nq[2] - tq[2] * nq[1],
            tq[2] * nq[0] - tq[0] * nq[2],
            tq[0] * nq[1] - tq[1] * nq[0]
        };
        const Real t_in[3] = {3.0 * tq[0] + 0.4 * nq[0], 3.0 * tq[1] + 0.4 * nq[1], 3.0 * tq[2] + 0.4 * nq[2]};
        Real rq[7] = {};
        tb::wallFunctionStress(u_tau, t_in, nq, rq);
        const Real* q[3] = {tq, nq, bq};
        for (Int i = 1; i <= 3; ++i)
        {
            for (Int j = i; j <= 3; ++j)
            {
                Real expected = 0.0;
                for (Int a = 1; a <= 3; ++a)
                {
                    for (Int b = 1; b <= 3; ++b)
                    {
                        expected += q[a - 1][i - 1] * rr[a][b] * q[b - 1][j - 1];
                    }
                }
                check("wall rotated frame R' = Q R Q^T", rq[tb::rsm_index(i, j)], expected, 1e-13);
            }
        }

        Real lambda[4] = {};
        Real v[4][4] = {};
        tb::symmetricEigen(rq, lambda, v);
        check("wall state positive semi-definite",
              std::min({lambda[1], lambda[2], lambda[3]}) > 0.0 ? 1.0 : 0.0, 1.0, 0.0);

        // NO SLIP VELOCITY: NO STRESS; omega -> VISCOUS SUBLAYER VALUE.
        Real r0[7] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
        tb::wallFunctionStress(0.0, t0, n0, r0);
        check("wall R = 0 at u_tau = 0",
              std::abs(r0[1]) + std::abs(r0[2]) + std::abs(r0[3]) +
              std::abs(r0[4]) + std::abs(r0[5]) + std::abs(r0[6]), 0.0, 0.0);
        check("wall omega viscous limit", tb::wallFunctionOmega(0.0, 1e-3, 1e-6, kappa, c),
              6.0e-6 / (0.075 * 1e-6), 1e-9);
    }
}

int main()
{
    verify_constants();
    verify_production();
    verify_pressure_strain();
    verify_f1();
    verify_realizability();
    verify_scalar_residual();
    verify_step1();
    verify_wall_function();

    if (failures != 0)
    {
        std::printf("reynolds_stress_verification: %d FAILURE(S)\n", failures);
        return 1;
    }
    std::printf("reynolds_stress_verification: PASS\n");
    return 0;
}
