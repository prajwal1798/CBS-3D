// ================================
// CBS3D
//
// CBS Step-1 MOMENTUM ASSEMBLY FOLLOWING CHUN-BIN LIU (2005), CHAPTER 4 AND
// APPENDIX B FOR THE THREE-DIMENSIONAL P1/TET4 RANS CBS FORMULATION.
//
// SOURCE EQUATIONS USED HERE:
//
//   Eq. (4.20)  CHARACTERISTIC Step-1 INTERMEDIATE MOMENTUM EQUATION
//   Eq. (B.3)   CONSERVATIVE MOMENTUM CONVECTION MATRIX C_u
//   Eq. (B.5)   DEVIATORIC molecular+turbulent DIFFUSION MATRIX K_tau
//   Eq. (B.9)   viscous/turbulent TRACTION VECTOR
//   Eq. (B.13)  CBS STABILISATION MATRIX K_u
//
// TWO DETAILS ARE INTENTIONALLY DIFFERENT FROM THE HISTORICAL C++ PORT:
//
//   1. CONVECTION IS ASSEMBLED AS THE STRONG CONSERVATIVE OPERATOR
//        INTEGRAL N_a div(u u_i) dV,
//      RATHER THAN BY LINEARLY INTERPOLATING THE NODAL PRODUCTS u_j u_i;
//
//   2. DIFFUSION USES THE FULL DEVIATORIC RANS STRESS
//        nu_eff [grad(u)+grad(u)^T-(2/3)div(u)I],
//      RATHER THAN THREE INDEPENDENT SCALAR LAPLACIANS.
//
// THE CBS CHARACTERISTIC TERM IS THE APPENDIX-B MATRIX
//
//   -dt/2 INTEGRAL div(u N_a) div(u N_b) dV,
//
// APPLIED TO EACH MOMENTUM COMPONENT.  NO SEPARATE advective/characteristic
// BOUNDARY CORRECTION IS ADDED: APPENDIX B REPRESENTS THOSE TERMS BY THE
// VOLUME MATRICES C_u AND K_u, WHILE THE EXPLICIT BOUNDARY VECTOR IN THIS PART
// OF THE FORMULATION IS THE STRESS TRACTION f_u.
// ================================

#include "cbs/assembly/MomentumAssembly.hpp"
#include "cbs/assembly/LiuNithiarasuKernels.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace cbs
{
    namespace
    {
        Int dNkdx_index(
            const CBSStateSI& s,
            const Int ie,
            const Int dim,
            const Int local_node)
        {
            return (ie - 1) * s.cfg.ndim * s.cfg.nep
                + (dim - 1) * s.cfg.nep
                + local_node;
        }

        Real grad(
            const CBSStateSI& s,
            const Int ie,
            const Int dim,
            const Int local_node)
        {
            return s.dNkdx(dNkdx_index(s, ie, dim, local_node));
        }


        void validate_step1_dimensions(const CBSStateSI& s)
        {
            if (s.cfg.ndim != 3 || s.cfg.nep != 4 ||
                s.cfg.nsid != 4 || s.cfg.nsidp != 3 || s.cfg.gdim != 13)
            {
                throw std::runtime_error(
                    "MomentumAssembly - Liu/Nithiarasu Step 1 requires "
                    "ndim=3, nep=4, nsid=4, nsidp=3, gdim=13");
            }
        }

        Real momentum_diffusivity(const CBSStateSI& s, const Int ie)
        {
            if (s.cfg.dimensional_mode > 0 &&
                s.cfg.material_properties_enabled > 0)
            {
                const Real rho = s.rho_e(ie);
                if (!(rho > 0.0) || !std::isfinite(rho))
                {
                    throw std::runtime_error(
                        "MomentumAssembly - invalid fluid density at element "
                        + std::to_string(ie));
                }

                Real mu = s.mu_e(ie);
                if (s.cfg.turbulence_on > 0)
                {
                    mu = s.mu_eff_e(ie);
                }

                // SSG/LRR-OMEGA WITHOUT THE BOUSSINESQ SPLIT: THE ISOTROPIC
                // EDDY VISCOSITY ONLY BOUNDS THE TIMESTEP, AND MOMENTUM
                // DIFFUSES WITH THE MOLECULAR VISCOSITY PLUS -div(R).
                if (s.cfg.turbulence_on > 0 &&
                    s.cfg.turbulence_model == 2 &&
                    s.cfg.rsm_momentum_split == 0)
                {
                    mu = s.mu_e(ie);
                }

                if (mu < 0.0 || !std::isfinite(mu))
                {
                    throw std::runtime_error(
                        "MomentumAssembly - invalid effective viscosity at element "
                        + std::to_string(ie));
                }

                return mu / rho;
            }

            if (!(s.cfg.ani >= 0.0) || !std::isfinite(s.cfg.ani))
            {
                throw std::runtime_error(
                    "MomentumAssembly - invalid non-dimensional viscosity");
            }
            return s.cfg.ani;
        }

        void velocity_gradient_and_divergence(
            const CBSStateSI& s,
            const Int ie,
            const Real velocity[5][4],
            Real velocity_gradient[4][4],
            Real& div_u)
        {
            for (Int i = 1; i <= 3; ++i)
            {
                for (Int a = 1; a <= 4; ++a)
                {
                    for (Int j = 1; j <= 3; ++j)
                    {
                        velocity_gradient[i][j] +=
                            velocity[a][i] * grad(s, ie, j, a);
                    }
                }
            }

            div_u =
                velocity_gradient[1][1]
                + velocity_gradient[2][2]
                + velocity_gradient[3][3];
        }

        // LIU APPENDIX B Eq. (B.3):
        //
        //   C_u = INTEGRAL N_u^T div(u N_u) dV.
        //
        // FOR EACH MOMENTUM COMPONENT q=u_i,
        //
        //   div(u q) = u.grad(q) + q div(u).
        //
        // WITH P1 u AND q THIS IS A P1 SCALAR, SO THE V/20 CONSISTENT-LOAD
        // IDENTITY INTEGRATES N_a div(u q) EXACTLY.
        void step1_conservative_convection(
            const CBSStateSI& s,
            const Int ie,
            const Real velocity[5][4],
            const Real velocity_gradient[4][4],
            const Real div_u,
            Real lrhs[4][5])
        {
            const Real volume = s.detJ(ie) / 6.0;

            for (Int i = 1; i <= 3; ++i)
            {
                Real q[5] = {};
                Real grad_q[4] = {};
                Real div_uq[5] = {};

                for (Int a = 1; a <= 4; ++a)
                {
                    q[a] = velocity[a][i];
                }
                for (Int j = 1; j <= 3; ++j)
                {
                    grad_q[j] = velocity_gradient[i][j];
                }

                liu_nithiarasu::conservative_scalar_divergence_nodes(
                    velocity,
                    q,
                    grad_q,
                    div_u,
                    div_uq);

                for (Int a = 1; a <= 4; ++a)
                {
                    lrhs[i][a] -=
                        liu_nithiarasu::consistent_linear_load(
                            volume,
                            div_uq,
                            a);
                }
            }
        }

        // LIU APPENDIX B Eq. (B.13):
        //
        //   K_u = -1/2 INTEGRAL div(u N)^T div(u N) dV.
        //
        // MULTIPLICATION BY THE OLD NODAL MOMENTUM GIVES, COMPONENT BY
        // COMPONENT,
        //
        //   -dt/2 INTEGRAL div(u N_a) div(u u_i) dV.
        //
        // BOTH FACTORS ARE P1 SCALARS, SO THE PRODUCT INTEGRAL IS EXACT.
        void step1_characteristic_stabilisation(
            const CBSStateSI& s,
            const Int ie,
            const Real velocity[5][4],
            const Real velocity_gradient[4][4],
            const Real div_u,
            Real lrhs[4][5])
        {
            const Real dt = s.delte(ie);
            if (!(dt > 0.0) || !std::isfinite(dt))
            {
                throw std::runtime_error(
                    "MomentumAssembly - invalid element timestep at element "
                    + std::to_string(ie));
            }

            const Real volume = s.detJ(ie) / 6.0;
            Real div_momentum[4][5] = {};

            for (Int i = 1; i <= 3; ++i)
            {
                Real q[5] = {};
                Real grad_q[4] = {};

                for (Int b = 1; b <= 4; ++b)
                {
                    q[b] = velocity[b][i];
                }
                for (Int j = 1; j <= 3; ++j)
                {
                    grad_q[j] = velocity_gradient[i][j];
                }

                liu_nithiarasu::conservative_scalar_divergence_nodes(
                    velocity,
                    q,
                    grad_q,
                    div_u,
                    div_momentum[i]);
            }

            for (Int a = 1; a <= 4; ++a)
            {
                Real grad_na[4] = {};
                Real div_u_na[5] = {};
                for (Int j = 1; j <= 3; ++j)
                {
                    grad_na[j] = grad(s, ie, j, a);
                }

                liu_nithiarasu::test_function_divergence_nodes(
                    velocity,
                    grad_na,
                    div_u,
                    a,
                    div_u_na);

                for (Int i = 1; i <= 3; ++i)
                {
                    lrhs[i][a] -= 0.5 * dt *
                        liu_nithiarasu::p1_product_integral(
                            volume,
                            div_u_na,
                            div_momentum[i]);
                }
            }
        }

        // Liu Appendix B Eqs. (B.5), (B.9)-(B.12).
        //
        //   tau_ij = nu_eff [du_i/dx_j + du_j/dx_i
        //                    - (2/3) div(u) delta_ij].
        //
        // SINCE A P1/TET4 VELOCITY HAS A CONSTANT ELEMENT GRADIENT, TAU IS
        // CONSTANT WITHIN THE ELEMENT WHEN nu_eff IS REPRESENTED ELEMENTWISE.
        void step1_deviatoric_diffusion(
            const CBSStateSI& s,
            const Int ie,
            const Real velocity_gradient[4][4],
            const Real nu_eff,
            Real lrhs[4][5])
        {
            Real tau[4][4] = {};
            liu_nithiarasu::deviatoric_stress(
                velocity_gradient,
                nu_eff,
                tau);

            const Real volume = s.detJ(ie) / 6.0;

            // VOLUME WEAK TERM: -INTEGRAL grad(N_a)_j tau_ij dV.
            for (Int a = 1; a <= 4; ++a)
            {
                for (Int i = 1; i <= 3; ++i)
                {
                    Real value = 0.0;
                    for (Int j = 1; j <= 3; ++j)
                    {
                        value += grad(s, ie, j, a) * tau[i][j];
                    }
                    lrhs[i][a] -= volume * value;
                }
            }

            // NATURAL TRACTION VECTOR f_u.  ANNXF IS AREA-WEIGHTED OUTWARD
            // NORMAL AND fdif[2]=1/3 INTEGRATES A CONSTANT TRACTION AGAINST A
            // TRI3 FACE SHAPE FUNCTION.
            for (Int is = 1; is <= 4; ++is)
            {
                if (s.fedge(is, ie) == 0)
                {
                    continue;
                }

                Real traction_area[4] = {};
                for (Int i = 1; i <= 3; ++i)
                {
                    for (Int j = 1; j <= 3; ++j)
                    {
                        traction_area[i] +=
                            tau[i][j] * s.annxf(j, is, ie);
                    }
                }

                for (Int face_node = 1; face_node <= 3; ++face_node)
                {
                    const Int a = s.ippn1(is, face_node);
                    for (Int i = 1; i <= 3; ++i)
                    {
                        lrhs[i][a] +=
                            traction_area[i] * s.cfg.fdif[2];
                    }
                }
            }
        }

        // SSG/LRR-OMEGA REYNOLDS-STRESS DIVERGENCE IN STEP 1.
        //
        // THE TOTAL KINEMATIC STRESS IS tau = 2 nu_m S* - R (+ THE SPLIT),
        // WITH R_ij = +<u_i' u_j'> NODAL AND LINEAR IN THE ELEMENT.  THE
        // ADDITIONAL STRESS
        //
        //     tau^R_ij = -R_ij - 2 nu_t Sbar*_ij   (SECOND TERM ONLY FOR SPLIT 1)
        //
        // ENTERS EXACTLY LIKE THE VISCOUS STRESS:
        //
        //     VOLUME   -INTEGRAL grad(N_a)_j tau^R_ij dV
        //              = V grad(N_a)_j (Rbar_ij + 2 nu_t Sbar*_ij)
        //              EXACT, Rbar THE MEAN OF THE FOUR NODAL VALUES;
        //
        //     FACE     +INTEGRAL N_a tau^R_ij n_j dGAMMA, WITH THE FACE-LINEAR R:
        //              INTEGRAL N_a R dGAMMA = A_f (SUM_{b IN f} R_b + R_a)/12.
        //
        // THE FUNCTION IS CALLED ONLY FOR turbulence_model = 2, SO THE
        // FLOATING-POINT SEQUENCE OF EVERY OTHER MODEL IS UNCHANGED.
        void step1_reynolds_stress(
            const CBSStateSI& s,
            const Int ie,
            Real lrhs[4][5])
        {
            static constexpr Int component[4][4] =
            {
                { 0, 0, 0, 0 },
                { 0, 1, 4, 5 },
                { 0, 4, 2, 6 },
                { 0, 5, 6, 3 }
            };

            Real nodal[5][4][4] = {};
            Real mean[4][4] = {};
            for (Int a = 1; a <= 4; ++a)
            {
                const Int ip = s.intma(a, ie);
                for (Int i = 1; i <= 3; ++i)
                {
                    for (Int j = 1; j <= 3; ++j)
                    {
                        nodal[a][i][j] = s.rsm(component[i][j], ip);
                        mean[i][j] += 0.25 * nodal[a][i][j];
                    }
                }
            }

            Real split[4][4] = {};
            if (s.cfg.rsm_momentum_split == 1)
            {
                const Real nu_t = s.nu_t_e(ie);
                for (Int i = 1; i <= 3; ++i)
                {
                    for (Int j = 1; j <= 3; ++j)
                    {
                        split[i][j] = 2.0 * nu_t * s.rsm_strain_bar_e(component[i][j], ie);
                    }
                }
            }

            const Real volume = s.detJ(ie) / 6.0;
            for (Int a = 1; a <= 4; ++a)
            {
                for (Int i = 1; i <= 3; ++i)
                {
                    Real value = 0.0;
                    for (Int j = 1; j <= 3; ++j)
                    {
                        value += grad(s, ie, j, a) * (mean[i][j] + split[i][j]);
                    }
                    lrhs[i][a] += volume * value;
                }
            }

            for (Int is = 1; is <= 4; ++is)
            {
                if (s.fedge(is, ie) == 0)
                {
                    continue;
                }

                Real face_sum[4][4] = {};
                for (Int face_node = 1; face_node <= 3; ++face_node)
                {
                    const Int b = s.ippn1(is, face_node);
                    for (Int i = 1; i <= 3; ++i)
                    {
                        for (Int j = 1; j <= 3; ++j)
                        {
                            face_sum[i][j] += nodal[b][i][j];
                        }
                    }
                }

                for (Int face_node = 1; face_node <= 3; ++face_node)
                {
                    const Int a = s.ippn1(is, face_node);
                    for (Int i = 1; i <= 3; ++i)
                    {
                        Real value = 0.0;
                        for (Int j = 1; j <= 3; ++j)
                        {
                            const Real stress_integral =
                                (face_sum[i][j] + nodal[a][i][j]) / 12.0
                                + split[i][j] * s.cfg.fdif[2];
                            value += stress_integral * s.annxf(j, is, ie);
                        }
                        lrhs[i][a] -= value;
                    }
                }
            }
        }
    }

    void MomentumAssembly::assembleStep1Rhs(CBSStateSI& s)
    {
        validate_step1_dimensions(s);
        s.rhs.fill(0.0);

        if (!(s.cfg.dtreal > 0.0) || !std::isfinite(s.cfg.dtreal))
        {
            throw std::runtime_error(
                "MomentumAssembly - dtreal must be positive before Step 1");
        }

        int bad_detj = 0;

        for (Int colour = 0; colour < s.ncolor; ++colour)
        {
            const Int cbeg = s.color_ptr[static_cast<Size>(colour)];
            const Int cend = s.color_ptr[static_cast<Size>(colour) + 1];

#ifdef CBS3D_USE_OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (Int k = cbeg; k < cend; ++k)
            {
                const Int ie = s.color_elem[static_cast<Size>(k)];
                if (!is_fluid_element(s, ie))
                {
                    continue;
                }

                if (!(s.detJ(ie) > 0.0) || !std::isfinite(s.detJ(ie)))
                {
#ifdef CBS3D_USE_OPENMP
#pragma omp atomic write
#endif
                    bad_detj = 1;
                    continue;
                }

                Real velocity[5][4] = {};
                Real velocity_gradient[4][4] = {};
                Real lrhs[4][5] = {};
                Int ipn[5] = {};

                for (Int a = 1; a <= 4; ++a)
                {
                    const Int ip = s.intma(a, ie);
                    ipn[a] = ip;
                    for (Int i = 1; i <= 3; ++i)
                    {
                        velocity[a][i] = s.unkn1(i, ip);
                    }
                }

                Real div_u = 0.0;
                velocity_gradient_and_divergence(
                    s,
                    ie,
                    velocity,
                    velocity_gradient,
                    div_u);

                step1_conservative_convection(
                    s,
                    ie,
                    velocity,
                    velocity_gradient,
                    div_u,
                    lrhs);

                step1_characteristic_stabilisation(
                    s,
                    ie,
                    velocity,
                    velocity_gradient,
                    div_u,
                    lrhs);

                step1_deviatoric_diffusion(
                    s,
                    ie,
                    velocity_gradient,
                    momentum_diffusivity(s, ie),
                    lrhs);

                if (s.cfg.turbulence_on > 0 && s.cfg.turbulence_model == 2)
                {
                    step1_reynolds_stress(s, ie, lrhs);
                }

                for (Int a = 1; a <= 4; ++a)
                {
                    const Int ip = ipn[a];
                    for (Int i = 1; i <= 3; ++i)
                    {
                        s.rhs(i, ip) += lrhs[i][a];
                    }
                }
            }
        }

        if (bad_detj != 0)
        {
            throw std::runtime_error(
                "MomentumAssembly - invalid detJ at one or more fluid elements");
        }
    }

}
