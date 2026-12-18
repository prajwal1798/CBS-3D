// ================================
// CBS3D
//
// SSG/LRR-OMEGA DIFFERENTIAL REYNOLDS-STRESS MODEL: POINTWISE CLOSURE.
//
//     F1     = tanh(zeta^4)
//     P_ij   = -R_ik du_j/dx_k - R_jk du_i/dx_k
//     PI_ij  = SSG/LRR PRESSURE-STRAIN (SEE THE HEADER)
//     R      <- REALIZABLE R
//
// THE FUNCTIONS ARE MESH-AGNOSTIC SO THAT EACH TERM IS VERIFIED ON ITS OWN BY
// THE ELEMENT TESTS BEFORE IT IS ASSEMBLED.
// ================================

#include "cbs/turbulence/SSGLRROmega.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cbs
{
    namespace turbulence
    {
        Real blendingF1(
            const Real k,
            const Real omega,
            const Real d,
            const Real nu,
            const Real grad_k_dot_grad_w,
            const SSGLRROmegaConstants& c)
        {
            if (!(k > 0.0) || !(omega > 0.0) || !(d > 0.0) || !(nu > 0.0))
            {
                throw std::runtime_error(
                    "SSGLRROmega::blendingF1 - k, omega, d and nu must be positive");
            }

            // CD = sigma_d_eps max(grad k . grad omega, 0) / omega, FLOORED SO
            // THAT THE THIRD ARGUMENT OF zeta NEVER DIVIDES BY ZERO.
            const Real cd = std::max(
                c.sigma_d_e * std::max(grad_k_dot_grad_w, 0.0) / omega,
                c.cd_floor);

            const Real arg_viscous = 500.0 * nu / (omega * d * d);
            const Real arg_turbulent = std::sqrt(k) / (c.c_mu * omega * d);
            const Real arg_cross = 4.0 * c.sigma_e * k / (cd * d * d);

            const Real zeta = std::min(
                std::max(arg_turbulent, arg_viscous),
                arg_cross);

            const Real zeta2 = zeta * zeta;
            return std::tanh(zeta2 * zeta2);
        }

        SSGLRROmegaCoefficients blendedCoefficients(
            const Real f1,
            const SSGLRROmegaConstants& c)
        {
            const Real g = 1.0 - f1;
            SSGLRROmegaCoefficients b;

            b.alpha = f1 * c.alpha_w + g * c.alpha_e;
            b.beta = f1 * c.beta_w + g * c.beta_e;
            b.sigma_w = f1 * c.sigma_w + g * c.sigma_e;
            b.sigma_d = f1 * c.sigma_d_w + g * c.sigma_d_e;
            b.c1 = f1 * c.c1_w + g * c.c1_e;
            b.c1s = f1 * c.c1s_w + g * c.c1s_e;
            b.c2 = f1 * c.c2_w + g * c.c2_e;
            b.c3 = f1 * c.c3_w + g * c.c3_e;
            b.c3s = f1 * c.c3s_w + g * c.c3s_e;
            b.c4 = f1 * c.c4_w() + g * c.c4_e;
            b.c5 = f1 * c.c5_w() + g * c.c5_e;
            b.d_ggd = f1 * c.d_ggd_w() + g * c.d_ggd_e;
            b.d_sd = (2.0 / 3.0) * b.d_ggd;

            return b;
        }

        void production(
            const Real r[4][4],
            const Real g[4][4],
            Real p[4][4])
        {
            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = 1; j <= 3; ++j)
                {
                    Real value = 0.0;
                    for (Int k = 1; k <= 3; ++k)
                    {
                        value -= r[i][k] * g[j][k] + r[j][k] * g[i][k];
                    }
                    p[i][j] = value;
                }
            }
        }

        void pressureStrain(
            const Real r[4][4],
            const Real g[4][4],
            const Real omega,
            const Real c_mu,
            const SSGLRROmegaCoefficients& b,
            Real pi[4][4])
        {
            const Real k = 0.5 * (r[1][1] + r[2][2] + r[3][3]);
            if (!(k > 0.0) || !std::isfinite(k))
            {
                throw std::runtime_error(
                    "SSGLRROmega::pressureStrain - k must be positive");
            }

            const Real eps = c_mu * k * omega;

            Real a[4][4] = {};
            Real s[4][4] = {};
            Real w[4][4] = {};
            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = 1; j <= 3; ++j)
                {
                    a[i][j] = r[i][j] / k - (i == j ? 2.0 / 3.0 : 0.0);
                    s[i][j] = 0.5 * (g[i][j] + g[j][i]);
                    w[i][j] = 0.5 * (g[i][j] - g[j][i]);
                }
            }

            const Real div_u = s[1][1] + s[2][2] + s[3][3];

            Real p[4][4] = {};
            production(r, g, p);
            const Real p_kk = p[1][1] + p[2][2] + p[3][3];

            Real aa = 0.0;
            Real as = 0.0;
            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = 1; j <= 3; ++j)
                {
                    aa += a[i][j] * a[i][j];
                    as += a[i][j] * s[i][j];
                }
            }

            const Real slow = b.c1 * eps + 0.5 * b.c1s * p_kk;
            const Real rapid_iso = b.c3 - b.c3s * std::sqrt(aa);

            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = 1; j <= 3; ++j)
                {
                    const Real delta = i == j ? 1.0 : 0.0;

                    Real a_a = 0.0;
                    Real a_s = 0.0;
                    Real a_w = 0.0;
                    for (Int m = 1; m <= 3; ++m)
                    {
                        a_a += a[i][m] * a[m][j];
                        a_s += a[i][m] * s[j][m] + a[j][m] * s[i][m];
                        a_w += a[i][m] * w[j][m] + a[j][m] * w[i][m];
                    }

                    const Real s_star = s[i][j] - delta * div_u / 3.0;

                    pi[i][j] =
                        -slow * a[i][j]
                        + b.c2 * eps * (a_a - aa * delta / 3.0)
                        + rapid_iso * k * s_star
                        + b.c4 * k * (a_s - (2.0 / 3.0) * as * delta)
                        + b.c5 * k * a_w;
                }
            }
        }

        Real stressImplicitCoefficient(
            const Real k,
            const Real omega,
            const Real p_kk,
            const Real c_mu,
            const SSGLRROmegaCoefficients& b,
            const bool diagonal_component)
        {
            Real coefficient = b.c1 * c_mu * omega;
            if (k > 0.0)
            {
                coefficient += 0.5 * b.c1s * std::max(p_kk, 0.0) / k;
            }
            if (diagonal_component)
            {
                coefficient += c_mu * omega / 3.0;
            }
            return std::max(coefficient, 0.0);
        }

        void symmetricEigen(
            const Real r[7],
            Real lambda[4],
            Real v[4][4])
        {
            Real a[4][4] = {};
            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = 1; j <= 3; ++j)
                {
                    a[i][j] = r[rsm_index(i, j)];
                    v[i][j] = i == j ? 1.0 : 0.0;
                }
            }

            // CYCLIC JACOBI ROTATIONS.  FOR A 3 x 3 SYMMETRIC MATRIX THE
            // OFF-DIAGONAL NORM CONVERGES QUADRATICALLY; 50 SWEEPS IS A
            // GENEROUS BOUND THAT IS NEVER APPROACHED IN PRACTICE.
            for (Int sweep = 0; sweep < 50; ++sweep)
            {
                const Real off =
                    a[1][2] * a[1][2] + a[1][3] * a[1][3] + a[2][3] * a[2][3];
                const Real diag =
                    a[1][1] * a[1][1] + a[2][2] * a[2][2] + a[3][3] * a[3][3];
                if (off <= 1.0e-30 * diag || off == 0.0)
                {
                    break;
                }

                for (Int p = 1; p <= 2; ++p)
                {
                    for (Int q = p + 1; q <= 3; ++q)
                    {
                        if (a[p][q] == 0.0)
                        {
                            continue;
                        }

                        const Real theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                        const Real t = (theta >= 0.0 ? 1.0 : -1.0)
                            / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                        const Real c = 1.0 / std::sqrt(t * t + 1.0);
                        const Real s = t * c;

                        for (Int m = 1; m <= 3; ++m)
                        {
                            const Real amp = a[m][p];
                            const Real amq = a[m][q];
                            a[m][p] = c * amp - s * amq;
                            a[m][q] = s * amp + c * amq;
                        }
                        for (Int m = 1; m <= 3; ++m)
                        {
                            const Real apm = a[p][m];
                            const Real aqm = a[q][m];
                            a[p][m] = c * apm - s * aqm;
                            a[q][m] = s * apm + c * aqm;
                        }
                        for (Int m = 1; m <= 3; ++m)
                        {
                            const Real vmp = v[m][p];
                            const Real vmq = v[m][q];
                            v[m][p] = c * vmp - s * vmq;
                            v[m][q] = s * vmp + c * vmq;
                        }
                    }
                }
            }

            for (Int i = 1; i <= 3; ++i)
            {
                lambda[i] = a[i][i];
            }
        }

        void realize(
            Real r[7],
            const bool project_psd,
            Int clips[3])
        {
            // R_aa >= 0 (NO SUM).
            for (Int c = 1; c <= 3; ++c)
            {
                if (r[c] < 0.0)
                {
                    r[c] = 0.0;
                    ++clips[0];
                }
            }

            // |R_ab| <= sqrt(R_aa R_bb) (NO SUM).
            for (Int i = 1; i <= 2; ++i)
            {
                for (Int j = i + 1; j <= 3; ++j)
                {
                    const Int c = rsm_index(i, j);
                    const Real bound = std::sqrt(r[i] * r[j]);
                    if (std::abs(r[c]) > bound)
                    {
                        r[c] = r[c] > 0.0 ? bound : -bound;
                        ++clips[1];
                    }
                }
            }

            if (!project_psd)
            {
                return;
            }

            Real lambda[4] = {};
            Real v[4][4] = {};
            symmetricEigen(r, lambda, v);

            bool negative = false;
            for (Int m = 1; m <= 3; ++m)
            {
                if (lambda[m] < 0.0)
                {
                    lambda[m] = 0.0;
                    negative = true;
                }
            }

            if (!negative)
            {
                return;
            }

            ++clips[2];
            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = i; j <= 3; ++j)
                {
                    Real value = 0.0;
                    for (Int m = 1; m <= 3; ++m)
                    {
                        value += v[i][m] * lambda[m] * v[j][m];
                    }
                    r[rsm_index(i, j)] = value;
                }
            }
        }

        // ================================
        // WALL-FUNCTION STATE
        // ================================
        void wallFunctionStress(
            const Real u_tau,
            const Real t[3],
            const Real n[3],
            Real r[7])
        {
            if (!(u_tau >= 0.0) || !std::isfinite(u_tau))
            {
                throw std::runtime_error(
                    "wallFunctionStress - u_tau must be non-negative and finite");
            }

            // ORTHONORMAL FRAME (t, n, b): n IS KEPT, t IS RE-ORTHOGONALISED.
            Real nn[3] = {n[0], n[1], n[2]};
            const Real n_norm = std::sqrt(nn[0] * nn[0] + nn[1] * nn[1] + nn[2] * nn[2]);
            if (!(n_norm > 0.0))
            {
                throw std::runtime_error("wallFunctionStress - zero wall normal");
            }
            for (Real& v : nn)
            {
                v /= n_norm;
            }

            const Real tn = t[0] * nn[0] + t[1] * nn[1] + t[2] * nn[2];
            Real tt[3] = {t[0] - tn * nn[0], t[1] - tn * nn[1], t[2] - tn * nn[2]};
            const Real t_norm = std::sqrt(tt[0] * tt[0] + tt[1] * tt[1] + tt[2] * tt[2]);

            for (Int c = 1; c <= 6; ++c)
            {
                r[c] = 0.0;
            }
            if (u_tau == 0.0 || !(t_norm > 1.0e-12))
            {
                // NO TANGENTIAL SLIP: NO WALL SHEAR AND NO WALL TURBULENCE.
                return;
            }
            for (Real& v : tt)
            {
                v /= t_norm;
            }
            const Real bb[3] =
            {
                tt[1] * nn[2] - tt[2] * nn[1],
                tt[2] * nn[0] - tt[0] * nn[2],
                tt[0] * nn[1] - tt[1] * nn[0]
            };

            const LogLayerEquilibrium eq;
            const Real k = eq.k_plus() * u_tau * u_tau;
            const Real r_tt = k * (eq.a11 + 2.0 / 3.0);
            const Real r_nn = k * (eq.a22 + 2.0 / 3.0);
            const Real r_bb = k * (eq.a33() + 2.0 / 3.0);
            const Real r_tn = k * eq.a12;

            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = i; j <= 3; ++j)
                {
                    const Size a = static_cast<Size>(i - 1);
                    const Size b = static_cast<Size>(j - 1);
                    r[rsm_index(i, j)] =
                        r_tt * tt[a] * tt[b] +
                        r_nn * nn[a] * nn[b] +
                        r_bb * bb[a] * bb[b] +
                        r_tn * (tt[a] * nn[b] + nn[a] * tt[b]);
                }
            }
        }

        Real wallFunctionOmega(
            const Real u_tau,
            const Real y,
            const Real nu,
            const Real kappa,
            const SSGLRROmegaConstants& c)
        {
            if (!(y > 0.0) || !(nu > 0.0) || !(kappa > 0.0) ||
                !(u_tau >= 0.0) || !std::isfinite(u_tau))
            {
                throw std::runtime_error(
                    "wallFunctionOmega - invalid u_tau, y, nu or kappa");
            }

            const LogLayerEquilibrium eq;
            const Real omega_vis = 6.0 * nu / (c.beta_w * y * y);
            const Real omega_log = u_tau / (c.c_mu * eq.k_plus() * kappa * y);
            return std::sqrt(omega_vis * omega_vis + omega_log * omega_log);
        }
    }
}
